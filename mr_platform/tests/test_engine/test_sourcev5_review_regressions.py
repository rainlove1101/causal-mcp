"""Adversarial tool/report checks for independent-review counterexamples."""
import asyncio,gzip,json
import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm,chi2
from mr_analysis_mcp import server


@pytest.fixture
def environment(tmp_path,monkeypatch):
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    monkeypatch.setattr(server,'SESSION_DIR',str(tmp_path/'sessions'))
    monkeypatch.setattr(server,'loaded_gwas',{})
    monkeypatch.setattr(server,'loaded_qtl',{})
    monkeypatch.setattr(server,'sessions',{})
    x=pd.DataFrame({'rsid':['r1','r2','r3','r4'],'ea':'A','oa':'G','eaf':.2,
       'beta':[.1,.2,.3,.4],'se':.01,'pval':[1e-12,1e-9,2e-9,3e-9],
       'chr':[1,2,3,4],'pos':1000000})
    server.loaded_gwas['X']=x
    server.loaded_gwas['Y']=x.assign(beta=.3*x.beta+.06,se=.03)
    return tmp_path


async def call(name,args,error=False):
    response=await server.protocol_call_tool(name,args)
    payload=json.loads(response.content[0].text)
    assert bool(response.isError)==error,payload
    return payload


def test_immutable_selection_links_old_result_after_reselection(environment):
    async def run():
        sid=(await call('create_session',{'study_title':'selection lineage'}))['session_id']
        args=dict(session_id=sid,exposure_gwas_id='X',clumping='distance',steiger_filter=False)
        first=await call('select_instruments',dict(args,p_threshold=1e-8))
        second=await call('select_instruments',dict(args,p_threshold=1e-10))
        assert len(first['instruments'])==4 and len(second['instruments'])==1
        assert first['selection_id']!=second['selection_id']
        mrargs=dict(session_id=sid,exposure_gwas_id='X',outcome_gwas_id='Y',
           instrument_snps=['r1','r2','r3','r4'],selection_id=first['selection_id'],methods=['ivw'])
        await call('run_mr',mrargs)
        report=await call('generate_report',{'session_id':sid})
        context=report['evidence']['context']
        assert context['selection']['selection_id']==first['selection_id']
        assert context['selection']['call_id']==first['_audit']['call_id']
        assert set(context['used_snps'])<=set(context['selection']['selected_snps'])
        assert context['selection']['arguments']['p_threshold']==1e-8
        await call('run_mr',dict(mrargs,selection_id=second['selection_id']),True)
    asyncio.run(run())


@pytest.mark.parametrize('mutation',['values','provenance','direct_metadata'])
def test_reloaded_source_cannot_reuse_selection_identity(environment,mutation):
    async def run():
        sid=(await call('create_session',{'study_title':'reload'}))['session_id']
        sel=await call('select_instruments',dict(session_id=sid,exposure_gwas_id='X',clumping='distance',steiger_filter=False))
        replacement=server.loaded_gwas['X'].copy()
        if mutation=='values':replacement['beta']*=2
        elif mutation=='provenance':replacement.attrs['provenance']={'sha256':'different-original-input'}
        else:replacement.attrs['genome_build']='GRCh38'
        server.loaded_gwas['X']=replacement
        p=await call('run_mr',dict(session_id=sid,exposure_gwas_id='X',outcome_gwas_id='Y',selection_id=sel['selection_id'],instrument_snps=['r1'],methods=['ivw']),True)
        assert 'fingerprint changed' in p['error']
        assert not server.sessions[sid].get('mr_results')
    asyncio.run(run())


def test_direct_preselected_input_does_not_inherit_latest_selection(environment):
    async def run():
        sid=(await call('create_session',{'study_title':'preselected'}))['session_id']
        await call('select_instruments',dict(session_id=sid,exposure_gwas_id='X',clumping='distance',steiger_filter=False,p_threshold=1e-10))
        await call('run_mr',dict(session_id=sid,exposure_gwas_id='X',outcome_gwas_id='Y',instrument_snps=['r1','r2','r3','r4'],methods=['ivw']),True)
        fresh=(await call('create_session',{'study_title':'explicit preselection, no prior server selection'}))['session_id']
        await call('run_mr',dict(session_id=fresh,exposure_gwas_id='X',outcome_gwas_id='Y',instrument_snps=['r1','r2','r3','r4'],methods=['ivw']))
        report=await call('generate_report',{'session_id':fresh})
        assert report['evidence']['context']['selection'] is None
        assert report['evidence']['context']['selection_status']=='preselected_without_linked_server_selection'
    asyncio.run(run())


@pytest.mark.parametrize('method',['mr_egger','weighted_median'])
def test_non_ivw_primary_has_independent_correct_ivw_q_in_report(environment,method):
    async def run():
        sid=(await call('create_session',{'study_title':'diagnostic center'}))['session_id']
        mr=await call('run_mr',dict(session_id=sid,exposure_gwas_id='X',outcome_gwas_id='Y',instrument_snps=['r1','r2','r3','r4'],methods=[method],n_bootstrap=50))
        q=mr['heterogeneity']
        assert q['center_beta']==pytest.approx(.5)
        assert q['Q_statistic']==pytest.approx(8/3)
        assert q['df']==3 and q['I2']==0
        assert q['Q_pval']==pytest.approx(chi2.sf(8/3,3))
        if method=='mr_egger':assert mr['primary_beta']==pytest.approx(.3)
        report=await call('generate_report',{'session_id':sid})
        claim=next(c for c in report['interpretation']['claims'] if c['claim_id']=='heterogeneity')
        assert 'No significant heterogeneity' in claim['claim_text']
        assert "IVW Cochran's Q" in claim['claim_text']
        assert claim['evidence_fields']['Q_pval']==q['Q_pval']
    asyncio.run(run())


@pytest.mark.parametrize('extension,sep',[('.csv',','),('.tsv','\t'),('.csv.gz',','),('.tsv.gz','\t')])
@pytest.mark.parametrize('column',['eaf','beta','ea'])
def test_raw_file_duplicate_headers_rejected_without_replacing_valid_state(environment,extension,sep,column):
    columns=['rsid','ea','oa','beta','se','pval','eaf']
    values=['rs1','A','T','.2','.01','1e-12','.1']
    path=environment/('DUP'+extension)
    original=pd.DataFrame([values],columns=columns)
    if extension.endswith('.gz'):
        with gzip.open(path,'wt') as f:f.write(sep.join(columns)+'\n'+sep.join(values)+'\n')
    else:original.to_csv(path,index=False,sep=sep)
    async def run():
        args=dict(qtl_dir=str(environment),feature_id='DUP',source='GTEx')
        await call('fetch_qtl',args)
        previous=server.loaded_gwas['qtl:DUP'].copy(deep=True)
        contents=sep.join(columns+[column])+'\n'+sep.join(values+['.9'])+'\n'
        if extension.endswith('.gz'):
            with gzip.open(path,'wt') as f:f.write(contents)
        else:path.write_text(contents)
        bad=await call('fetch_qtl',args,True)
        assert 'raw file header' in bad['error']
        pd.testing.assert_frame_equal(server.loaded_gwas['qtl:DUP'],previous)
        args=dict(path=str(path),dataset_id='X',accession='synthetic',source_url='https://example.org',genome_build='GRCh37',effect_scale='linear')
        old=server.loaded_gwas['X'].copy(deep=True)
        await call('import_summary_statistics',args,True)
        pd.testing.assert_frame_equal(server.loaded_gwas['X'],old)
    asyncio.run(run())


def test_case_insensitive_raw_header_duplicates_fail(environment):
    from mr_analysis_mcp.data.table_io import read_association_table
    path=environment/'mixed.csv';path.write_text('eaf,EAF\n.1,.9\n')
    with pytest.raises(ValueError,match='Duplicate'):read_association_table(path)


def test_single_snp_tool_tail_probability_remains_positive(environment):
    server.loaded_gwas['X']=server.loaded_gwas['X'].iloc[:1].copy()
    server.loaded_gwas['Y']=server.loaded_gwas['Y'].iloc[:1].assign(beta=.2,se=.02)
    p=asyncio.run(call('sensitivity_analysis',dict(exposure_gwas_id='X',outcome_gwas_id='Y',instrument_snps=['r1'],run_presso=False)))
    assert p['single_snp'][0]['pval']==pytest.approx(2*norm.sf(10),rel=1e-12,abs=0)
    assert p['single_snp'][0]['pval']>0
