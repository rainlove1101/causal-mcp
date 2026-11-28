import asyncio
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from mr_analysis_mcp import server
from mr_analysis_mcp.engine.iv_selection import select_instruments


@pytest.fixture
def isolated(tmp_path,monkeypatch):
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    monkeypatch.setattr(server,'SESSION_DIR',str(tmp_path/'sessions'))
    monkeypatch.setattr(server,'sessions',{})
    monkeypatch.setattr(server,'loaded_gwas',{})
    frame=pd.DataFrame({'rsid':[f'rs{i}' for i in range(8)],'ea':'A','oa':'G',
        'beta':np.linspace(.1,.3,8),'se':.01,'pval':1e-12,'chr':1,
        'pos':np.arange(8)*2000000+1})
    frame.to_csv(tmp_path/'X.csv',index=False)
    frame.assign(beta=.3*frame.beta,se=.02).to_csv(tmp_path/'Y.csv',index=False)
    return tmp_path


async def call(name,args,error=False):
    result=await server.protocol_call_tool(name,args)
    payload=json.loads(result.content[0].text)
    assert bool(result.isError)==error,payload
    return payload


def import_args(folder,key,mode):
    args=dict(path=str(folder/f'{key}.csv'),dataset_id=key,accession='SYNTHETIC-IMPORT' if mode=='marker' else 'fixture-input',
              source_url='urn:test',genome_build='GRCh37',effect_scale='linear')
    if mode!='marker':args['data_mode']=mode
    return args


@pytest.mark.parametrize('mode',['synthetic-demo','simulation','marker'])
@pytest.mark.parametrize('language',['en','zh'])
def test_formal_import_to_report_preserves_synthetic_scope(isolated,mode,language):
    async def run():
        for key in ['X','Y']:
            imported=await call('import_summary_statistics',dict(import_args(isolated,key,mode),allow_demo=True))
            assert server.loaded_gwas[key].attrs['provenance']['data_mode'] in ['synthetic-demo','simulation','synthetic-declared']
        sid=(await call('create_session',{'study_title':'Declared synthetic software check'}))['session_id']
        selected=await call('select_instruments',dict(session_id=sid,exposure_gwas_id='X',clumping='distance',ld_clump_kb=1))
        await call('run_mr',dict(session_id=sid,exposure_gwas_id='X',outcome_gwas_id='Y',selection_id=selected['selection_id'],instrument_snps=[v['rsid'] for v in selected['instruments']],methods=['ivw']))
        result=await call('generate_report',dict(session_id=sid,language=language,format='md'))
        text=Path(result['report_path']).read_text(encoding='utf8')
        assert ('Synthetic/demo software check' if language=='en' else '合成/演示数据软件检查') in text[:550]
        assert 'genetic evidence is consistent with a causal effect' not in text
        assert 'Results generalise only to populations' not in text
        primary=next(c for c in result['interpretation']['claims'] if c['claim_id']=='primary_effect')
        assert primary['confidence_score']==0 and 'no biological evidence' in primary['claim_text']
    asyncio.run(run())


@pytest.mark.parametrize('mode',['simulation','marker'])
def test_synthetic_import_requires_explicit_permission(isolated,mode):
    async def run():
        result=await call('import_summary_statistics',import_args(isolated,'X',mode),True)
        assert 'requires allow_demo=true' in result['error']
        assert 'X' not in server.loaded_gwas
    asyncio.run(run())


def test_unknown_import_origin_stays_unknown(isolated):
    async def run():
        args=import_args(isolated,'X','unknown')
        result=await call('import_summary_statistics',args)
        assert server.loaded_gwas['X'].attrs['provenance']['data_mode']=='unknown'
        assert server.loaded_gwas['X'].attrs['provenance']['retrieval_kind']=='local-association-file'
    asyncio.run(run())


def test_real_declaration_conflicting_with_synthetic_accession_fails(isolated):
    async def run():
        args=import_args(isolated,'X','marker');args.update(data_mode='real-declared',allow_demo=True)
        result=await call('import_summary_statistics',args,True)
        assert 'Conflicting source metadata' in result['error'] and 'X' not in server.loaded_gwas
    asyncio.run(run())


@pytest.mark.parametrize('threshold,expected',[ (10,25.0),(100,None)])
def test_f_summary_uses_only_final_retained_instruments(threshold,expected):
    frame=pd.DataFrame({'rsid':['weak','strong'],'beta':[.025,.05],'se':.01,
        'pval':[.01241933065,5.733031437e-7],'chr':[1,2],'pos':[100,100],'ea':'A','oa':'G'})
    result=select_instruments(frame,p_threshold=.05,f_stat_threshold=threshold,clumping='distance')
    d=result['diagnostic']
    assert d['mean_f_statistic']==expected and d['min_f_statistic']==expected
    assert d['pre_f_filter_min_f_statistic']==6.25
