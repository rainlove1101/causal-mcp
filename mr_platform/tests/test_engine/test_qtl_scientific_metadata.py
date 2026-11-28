"""Formal source-to-report checks for resolved feature N and coordinate scope."""
import asyncio
import json
import numpy as np
import pandas as pd
import pytest
from mr_analysis_mcp import server
from mr_analysis_mcp.data.local_ld import LocalLDClumper


def call(name, args):
    result=asyncio.run(server.protocol_call_tool(name,args))
    return result, json.loads(result.content[0].text)


@pytest.fixture
def workspace(tmp_path,monkeypatch):
    for name in ['loaded_gwas','loaded_qtl','sessions']:
        monkeypatch.setattr(server,name,{})
    monkeypatch.setattr(server,'SESSION_DIR',tmp_path/'sessions')
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    x=pd.DataFrame(dict(rsid=['rs1','rs2','rs3'],chr=1,pos=[100,2000000,4000000],
                        ea='A',oa='G',beta=[.1,.2,.3],se=.01,pval=1e-12))
    x.to_csv(tmp_path/'X.csv',index=False)
    x.assign(beta=[.03,.061,.089]).to_csv(tmp_path/'Y.csv',index=False)
    return tmp_path


def load(path,feature='X',**options):
    return call('fetch_qtl',dict(qtl_dir=str(path),feature_id=feature,source='UKB-PPP',**options))


@pytest.mark.parametrize('explicit',[None,34090])
def test_sidecar_feature_n_retained_through_saved_analysis_and_reports(workspace,explicit):
    for feature in ['X','Y']:
        (workspace/(feature+'.csv.metadata.json')).write_text(json.dumps({'sample_size':34090,'source':'ukb_ppp'}))
        options={} if explicit is None else {'sample_size':explicit}
        result,body=load(workspace,feature,**options)
        assert not result.isError and body['sample_size']==34090
        qtl=server.loaded_qtl[feature];frame=server.loaded_gwas['qtl:'+feature]
        assert qtl.sample_size==frame.attrs['sample_size']==frame.attrs['provenance']['sample_size']==34090
        assert qtl.source==frame.attrs['provenance']['source']=='ukb-ppp'
        assert qtl.metadata['provenance']==frame.attrs['provenance']
        assert frame.attrs['retrieval']['adapter']=='UKB-PPP'
    _,session=call('create_session',{'study_title':'Feature N contract fixture'})
    sid=session['session_id']
    result,mr=call('run_qtl_mr',dict(feature_id='X',outcome_gwas_id='qtl:Y',session_id=sid,
                                  instrument_snps=['rs1','rs2','rs3'],methods=['ivw']))
    assert not result.isError
    for language in ['en','zh']:
        result,report=call('generate_report',dict(session_id=sid,analysis_id=mr['_audit']['analysis_id'],language=language,format='md'))
        assert not result.isError
        for value in report['evidence']['context']['data_provenance'].values():
            assert value['sample_size']==value['provenance']['sample_size']==34090
            assert value['provenance']['source']=='ukb-ppp'


@pytest.mark.parametrize('metadata,options',[
 ({'sample_size':34090},{'sample_size':50000}),
 ({'source':'GTEx'},{}),
 ({'source_family':'GTEx'},{}),
 ({'source':'UKB-PPP','source_family':'GTEx'},{}),
 ({'sample_size':34090},{'provenance':{'sample_size':50000}}),
 ({'qtl_type':'eqtl'},{}),
 ({'sample_size':0},{}),
 ({'sample_size':34090.5},{}),
 ({'sample_size':True},{}),
])
def test_conflicting_or_invalid_science_fails_before_either_state_replaced(workspace,metadata,options):
    (workspace/'X.metadata.json').write_text(json.dumps(metadata))
    before_qtl=object();before_frame=pd.DataFrame({'marker':[1]})
    server.loaded_qtl['X']=before_qtl;server.loaded_gwas['qtl:X']=before_frame
    result,body=load(workspace,**options)
    assert result.isError
    assert server.loaded_qtl['X'] is before_qtl and server.loaded_gwas['qtl:X'] is before_frame


def test_missing_feature_n_is_unknown_without_resource_total(workspace):
    result,body=load(workspace)
    assert not result.isError and body['sample_size'] is None
    assert server.loaded_qtl['X'].sample_size is None
    assert server.loaded_gwas['qtl:X'].attrs.get('sample_size') is None
    assert 'sample_size' not in body['provenance']


@pytest.mark.parametrize('label',[1,'1','chr1','CHR1',1.0])
def test_autosomal_aliases_compose_cis_selection_and_mr(workspace,label):
    x=pd.read_csv(workspace/'X.csv');x['chr']=label;x.to_csv(workspace/'X.csv',index=False)
    result,body=load(workspace,cis_window_kb=5000,tss=2000000,gene_chromosome='chr1')
    assert not result.isError and body['cis_filter']['gene_chromosome']=='1'
    assert server.loaded_gwas['qtl:X']['chr'].tolist()==[1,1,1]
    result,selected=call('select_instruments',dict(exposure_gwas_id='qtl:X',clumping='distance',ld_clump_kb=1))
    assert not result.isError and [r['rsid'] for r in selected['instruments']]==['rs1','rs2','rs3']
    assert not load(workspace,'Y')[0].isError
    result,mr=call('run_qtl_mr',dict(feature_id='X',outcome_gwas_id='qtl:Y',instrument_snps=['rs1','rs2','rs3'],methods=['ivw']))
    assert not result.isError and mr['diagnostics']['n_snp']==3


@pytest.mark.parametrize('label',['X','chrY','MT','chrM',23,'1.5'])
def test_unsupported_coordinates_fail_at_import_before_state_replacement(workspace,label):
    x=pd.read_csv(workspace/'X.csv');x['chr']=label;x.to_csv(workspace/'X.csv',index=False)
    q=object();g=pd.DataFrame({'marker':[1]});server.loaded_qtl['X']=q;server.loaded_gwas['qtl:X']=g
    result,body=load(workspace)
    assert result.isError and 'autosomes 1-22' in body['error']
    assert server.loaded_qtl['X'] is q and server.loaded_gwas['qtl:X'] is g


def test_local_ld_and_coloc_use_same_autosomal_coordinate_convention(workspace):
    for feature in ['X','Y']:assert not load(workspace,feature,provenance={'genome_build':'GRCh37'})[0].isError
    x=server.loaded_gwas['qtl:X']
    metadata={'population':'EUR','genome_build':'GRCh37','source_url':'urn:test:ld-reference','sample_count':10}
    np.savez(workspace/'ld.npz',variant_ids=x.rsid.to_numpy(dtype=str),chromosomes=['chr1']*3,
             positions=x.pos.to_numpy(),effect_alleles=['A']*3,other_alleles=['G']*3,
             r2=np.eye(3),metadata=json.dumps(metadata))
    clumper=LocalLDClumper(workspace/'ld.npz',x,'EUR',100,0.001)
    assert set(clumper(x.rsid.tolist(),x.pval.tolist()))==set(x.rsid)
    result,body=call('run_colocalization',dict(trait1_gwas_id='qtl:X',trait2_gwas_id='qtl:Y',
                                    region={'chromosome':'chr1','start':1,'end':5000000}))
    assert not result.isError
