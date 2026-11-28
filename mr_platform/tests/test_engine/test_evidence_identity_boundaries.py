import asyncio,json
import numpy as np
import pandas as pd
import pytest
from mr_analysis_mcp import server


@pytest.fixture
def setup(tmp_path,monkeypatch):
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    monkeypatch.setattr(server,'SESSION_DIR',str(tmp_path/'sessions'))
    monkeypatch.setattr(server,'loaded_gwas',{})
    monkeypatch.setattr(server,'sessions',{})
    return tmp_path


async def call(name,args,error=False):
    result=await server.protocol_call_tool(name,args);p=json.loads(result.content[0].text)
    assert bool(result.isError)==error,p
    return p


def data(two_chromosomes=True):
    x=pd.DataFrame({'rsid':[f'a{i}' for i in range(5)]+[f'b{i}' for i in range(5)],
      'ea':'A','oa':'G','eaf':.2,'beta':np.tile(np.linspace(.12,.28,5),2),'se':.01,'pval':1e-12,
      'chr':[1]*5+([2]*5 if two_chromosomes else [1]*5),
      'pos':list(range(10000,60000,10000))+list(range(2010000,2060000,10000))})
    return x,x.assign(beta=.3*x.beta,se=.02)


async def store_inputs_and_mr(folder,two_chromosomes=True):
    x,y=data(two_chromosomes)
    for key,frame in [('X',x),('Y',y)]:
        path=folder/f'{key}.csv';frame.to_csv(path,index=False)
        await call('import_summary_statistics',dict(path=str(path),dataset_id=key,accession='SYNTHETIC',allow_demo=True,source_url='urn:test',genome_build='GRCh37',effect_scale='linear'))
    sid=(await call('create_session',{'study_title':'locus evidence'}))['session_id']
    selected=await call('select_instruments',dict(session_id=sid,exposure_gwas_id='X',clumping='distance',ld_clump_kb=1,steiger_filter=False))
    await call('run_mr',dict(session_id=sid,exposure_gwas_id='X',outcome_gwas_id='Y',instrument_snps=[f'a{i}' for i in range(5)],selection_id=selected['selection_id'],methods=['ivw']))
    return sid,dict(session_id=sid,analysis_id='mr_0',trait1_gwas_id='X',trait2_gwas_id='Y')


@pytest.mark.parametrize('two_chromosomes',[True,False])
def test_unrelated_locus_cannot_supply_current_mr_evidence(setup,two_chromosomes):
    async def run():
        sid,args=await store_inputs_and_mr(setup,two_chromosomes)
        bad=await call('run_colocalization',dict(args,region={'chromosome':2 if two_chromosomes else 1,'start':2000000,'end':2100000}),True)
        assert 'all MR-used variants' in bad['error']
        assert not server.sessions[sid].get('coloc_results')
        report=await call('generate_report',dict(session_id=sid))
        assert report['evidence']['colocalization_status']=='not_performed'
        assert not any(c['claim_id']=='colocalization' for c in report['interpretation']['claims'])
    asyncio.run(run())


def test_same_locus_repeated_binding_preserves_identity_and_provenance(setup):
    async def run():
        sid,args=await store_inputs_and_mr(setup)
        args['region']={'chromosome':1,'start':1,'end':100000}
        first=await call('run_colocalization',args);second=await call('run_colocalization',args)
        assert first['coloc_result_id']==second['coloc_result_id']
        report=await call('generate_report',dict(session_id=sid,coloc_result_id=first['coloc_result_id']))
        record=report['evidence']['colocalization'];context=report['evidence']['context']
        assert set(record['covered_mr_snps'])==set(context['used_snps'])
        assert len(context['used_variant_coordinates'])==5
        assert record['data_fingerprints']==context['data_fingerprints']
        assert record['data_provenance']==context['data_provenance']
        assert record['call_ids']==[first['_audit']['call_id'],second['_audit']['call_id']]
    asyncio.run(run())


@pytest.mark.parametrize('field,value',[('accession','DIFFERENT-SOURCE'),('source_url','urn:different'),('genome_build','GRCh38'),('effect_scale','log_odds')])
def test_same_table_with_changed_scientific_metadata_cannot_bind_old_mr(setup,field,value):
    async def run():
        sid,args=await store_inputs_and_mr(setup)
        imp=dict(path=str(setup/'Y.csv'),dataset_id='Y',accession='SYNTHETIC',allow_demo=True,source_url='urn:test',genome_build='GRCh37',effect_scale='linear');imp[field]=value
        await call('import_summary_statistics',imp)
        await call('run_colocalization',dict(args,region={'chromosome':1,'start':1,'end':100000}),True)
        assert not server.sessions[sid].get('coloc_results')
        assert server.sessions[sid]['analysis_contexts']['mr_0']['data_provenance']['Y']['provenance'][field]!=value
    asyncio.run(run())


@pytest.mark.parametrize('apply_steiger',[True,False])
def test_unavailable_steiger_does_not_create_an_outcome_specific_selection(setup,apply_steiger):
    x,_=data();x=x.iloc[:5].assign(pos=np.arange(5)*2000000+10000)
    server.loaded_gwas.update(X=x,A=x.assign(beta=.3*x.beta),B=x.assign(beta=3*x.beta))
    async def run():
        sid=(await call('create_session',{'study_title':'Steiger identity'}))['session_id']
        args=dict(session_id=sid,exposure_gwas_id='X',outcome_gwas_id='A',clumping='distance',ld_clump_kb=1,steiger_filter=apply_steiger,sample_size_exposure=20000,sample_size_outcome=20000)
        first=await call('select_instruments',args)
        assert len(first['instruments'])==5 and first['diagnostic']['steiger_applied'] is False
        if apply_steiger:
            own=await call('select_instruments',dict(args,outcome_gwas_id='B'))
            assert len(own['instruments'])==5 and own['diagnostic']['steiger_applied'] is False
            assert own['diagnostic']['steiger_results'] is None
        mr=await call('run_mr',dict(session_id=sid,exposure_gwas_id='X',outcome_gwas_id='B',selection_id=first['selection_id'],instrument_snps=x.rsid.tolist(),methods=['ivw']))
        assert mr['primary_beta']==pytest.approx(3)
    asyncio.run(run())


def test_initial_declared_build_mismatch_is_visible_failure(setup):
    x,y=data();x.attrs['provenance']={'genome_build':'GRCh37'};y.attrs['provenance']={'genome_build':'GRCh38'}
    server.loaded_gwas.update(X=x,Y=y)
    p=asyncio.run(call('run_mr',dict(exposure_gwas_id='X',outcome_gwas_id='Y',instrument_snps=['a0'],methods=['ivw']),True))
    assert 'genome builds differ' in p['error']
