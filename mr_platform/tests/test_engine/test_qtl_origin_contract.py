"""Exercise source declarations through formal QTL loading and both reports."""
import asyncio
import json
from copy import deepcopy
from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from mr_analysis_mcp import server


def frame(chromosome=1):
    bx=np.array([.10,.15,.20,.25,.30,.35])
    return pd.DataFrame(dict(rsid=[f'rs{i}' for i in range(6)],chr=chromosome,pos=np.arange(6)*200000+100,
                             ea='A',oa='G',beta=bx,se=.01,pval=1e-12))


@pytest.fixture
def setup(tmp_path,monkeypatch):
    monkeypatch.setattr(server,'loaded_gwas',{})
    monkeypatch.setattr(server,'loaded_qtl',{})
    monkeypatch.setattr(server,'sessions',{})
    monkeypatch.setattr(server,'SESSION_DIR',tmp_path/'sessions')
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    frame().to_csv(tmp_path/'X.csv',index=False)
    frame().assign(beta=lambda d:.3*d.beta+np.array([.001,-.001,.001,-.001,.002,-.002])).to_csv(tmp_path/'Y.csv',index=False)
    return tmp_path


def call(name,args):
    r=asyncio.run(server.protocol_call_tool(name,args))
    return r,json.loads(r.content[0].text)


def load(tmp_path,feature='X',**options):
    return call('fetch_qtl',dict(qtl_dir=str(tmp_path),feature_id=feature,source='UKB-PPP',**options))


@pytest.mark.parametrize('mode',['synthetic-demo','simulation-development','demo','synthetic'])
def test_explicit_simulation_without_permission_preserves_state(setup,mode):
    marker=object();before=frame();server.loaded_qtl['X']=marker;server.loaded_gwas['qtl:X']=before
    r,p=load(setup,data_mode=mode)
    assert r.isError and 'allow_demo' in p['error']
    assert server.loaded_qtl['X'] is marker and server.loaded_gwas['qtl:X'] is before


@pytest.mark.parametrize('mode',['synthetic-demo','simulation-development','demo'])
def test_known_synthetic_survives_context_and_both_report_languages(setup,mode):
    for feature in ['X','Y']:
        r,p=load(setup,feature,data_mode=mode,allow_demo=True)
        assert not r.isError and p['data_mode']==mode
        assert p['retrieval_kind']=='local-qtl-association-file'
        assert server.loaded_gwas['qtl:'+feature].attrs['provenance']['data_mode']==mode
    _,session=call('create_session',{'study_title':'QTL source software check'})
    sid=session['session_id']
    r,result=call('run_qtl_mr',dict(feature_id='X',outcome_gwas_id='qtl:Y',instrument_snps=frame().rsid.tolist(),session_id=sid,methods=['ivw','mr_egger','weighted_median']))
    assert not r.isError
    aid=result['_audit']['analysis_id']
    for name in ['interpret_results','generate_report']:
        for language in ['en','zh']:
            args=dict(session_id=sid,analysis_id=aid)
            if name=='generate_report':args.update(language=language,format='md')
            r,p=call(name,args)
            assert not r.isError
            text=json.dumps(p,ensure_ascii=False)
            assert 'genetic evidence is consistent with a causal effect' not in text
            assert 'synthetic' in text.lower() or '合成' in text
            if name=='generate_report':
                assert p['evidence']['context']['data_provenance']['qtl:X']['provenance']['data_mode']==mode


def test_unknown_origin_remains_unknown_in_saved_report(setup):
    for feature in ['X','Y']:
        r,p=load(setup,feature)
        assert not r.isError and p['data_mode']=='unknown'
    _,session=call('create_session',{'study_title':'Unknown origin check'})
    sid=session['session_id']
    _,result=call('run_qtl_mr',dict(feature_id='X',outcome_gwas_id='qtl:Y',instrument_snps=frame().rsid.tolist(),session_id=sid,methods=['ivw']))
    r,p=call('generate_report',dict(session_id=sid,analysis_id=result['_audit']['analysis_id'],format='md'))
    assert not r.isError and 'origin is unknown' in Path(p['report_path']).read_text(encoding='utf8').lower()


@pytest.mark.parametrize('declaration',[{'data_mode':'synthetic-demo'},{'accession':'SYNTHETIC-QTL'},{'source_url':'urn:causal-mcp:simulation:qtl'}])
def test_sidecar_source_is_kept_and_requires_permission(setup,declaration):
    (setup/'X.metadata.json').write_text(json.dumps({'provenance':declaration}))
    r,p=load(setup)
    assert r.isError and 'allow_demo' in p['error']
    r,p=load(setup,allow_demo=True)
    assert not r.isError and 'synthetic' in p['data_mode']


def test_conflicting_origin_rejected_without_state_change(setup):
    r,_=load(setup)
    assert not r.isError
    before=server.loaded_gwas['qtl:X'];qtl_before=server.loaded_qtl['X']
    r,p=load(setup,data_mode='synthetic-demo',provenance={'data_mode':'real'},allow_demo=True)
    assert r.isError and 'Conflicting' in p['error']
    assert server.loaded_gwas['qtl:X'] is before and server.loaded_qtl['X'] is qtl_before


@pytest.mark.parametrize('chromosome',[1,22])
def test_gene_name_does_not_create_cis_identity_or_priority(setup,chromosome):
    x=frame(chromosome);y=x.assign(beta=.3*x.beta)
    x.attrs={'provenance':{'data_mode':'synthetic-demo'}};y.attrs=deepcopy(x.attrs)
    server.loaded_gwas.update(X=x,Y=y)
    r,p=call('drug_target_mr',dict(protein_qtl_gwas_id='X',disease_gwas_id='Y',gene_name='PCSK9',instrument_snps=x.rsid.tolist(),methods=['ivw']))
    assert not r.isError
    assert p['cis_status']=='unverified' and p['prioritization_score'] is None
    assert 'cis_mr_result' not in p and p['druggability_status']=='not_assessed'
    assert p['association_mr_result']['primary_beta']==pytest.approx(.3)


def test_recommendation_conditions_and_units_are_explicit(setup):
    r,p=call('recommend_methods',dict(expected_n_instruments=10,known_pleiotropy_risk='moderate'))
    assert not r.isError
    by={x['method']:x for x in p['recommendations']}
    assert '50% of the total weight' in by['Weighted Median']['why']
    assert '90%' in by['MR-Egger']['limitations']
    assert 'no SNP-count threshold guarantees' in by['Weighted Median']['limitations']


def dual_accessions(field, marker):
    return {field:marker, 'source_accession' if field=='accession' else 'accession':'syn51468818'}


@pytest.mark.parametrize('field',['accession','source_accession'])
@pytest.mark.parametrize('marker',['SYNTHETIC-QTL','SIMULATION-FIXTURE','DEMO-QTL'])
def test_either_accession_marker_requires_permission_before_state_change(setup,field,marker):
    (setup/'X.metadata.json').write_text(json.dumps({'provenance':dual_accessions(field,marker)}))
    q=object();g=frame();server.loaded_qtl['X']=q;server.loaded_gwas['qtl:X']=g
    r,p=load(setup)
    assert r.isError and 'allow_demo' in p['error']
    assert server.loaded_qtl['X'] is q and server.loaded_gwas['qtl:X'] is g


@pytest.mark.parametrize('field',['accession','source_accession'])
@pytest.mark.parametrize('marker',['SYNTHETIC-QTL','SIMULATION-FIXTURE','DEMO-QTL'])
def test_normal_accession_cannot_mask_a_synthetic_real_mode_conflict(setup,field,marker):
    declaration=dict(dual_accessions(field,marker),data_mode='real')
    (setup/'X.metadata.json').write_text(json.dumps({'provenance':declaration}))
    q=object();g=frame();server.loaded_qtl['X']=q;server.loaded_gwas['qtl:X']=g
    r,p=load(setup,allow_demo=True)
    assert r.isError and 'Conflicting' in p['error']
    assert server.loaded_qtl['X'] is q and server.loaded_gwas['qtl:X'] is g


@pytest.mark.parametrize('field',['accession','source_accession'])
@pytest.mark.parametrize('marker',['SYNTHETIC-QTL','SIMULATION-FIXTURE','DEMO-QTL'])
def test_dual_accession_synthetic_origin_survives_formal_mr_and_reports(setup,field,marker):
    declaration=dual_accessions(field,marker)
    for feature in ['X','Y']:
        (setup/(feature+'.metadata.json')).write_text(json.dumps({'provenance':declaration}))
        r,p=load(setup,feature,allow_demo=True)
        assert not r.isError and p['data_mode']=='synthetic-declared'
    _,session=call('create_session',{'study_title':'Dual accession origin fixture'})
    sid=session['session_id']
    r,result=call('run_qtl_mr',dict(feature_id='X',outcome_gwas_id='qtl:Y',instrument_snps=frame().rsid.tolist(),session_id=sid,methods=['ivw']))
    assert not r.isError
    for route in ['generate_report','interpret_results']:
        for language in ['en','zh']:
            args=dict(session_id=sid,analysis_id=result['_audit']['analysis_id'])
            if route=='generate_report':args.update(language=language,format='md')
            r,p=call(route,args)
            assert not r.isError
            text=json.dumps(p,ensure_ascii=False).lower()
            assert 'synthetic' in text or '合成' in text
            assert 'genetic evidence is consistent with a causal effect' not in text
            if route=='generate_report':
                for origin in p['evidence']['context']['data_provenance'].values():
                    assert origin['provenance']['data_mode']=='synthetic-declared'
                    assert origin['provenance'][field]==marker


@pytest.mark.parametrize('key,value',[('accession',[]),('source_accession',{}),('source_url',{}),
                                     ('accession',123),('source_accession',False),('source_url',['urn:test:synthetic'])])
def test_nonstring_source_identifiers_cannot_hide_origin_markers(setup,key,value):
    r,p=load(setup,provenance={key:value},allow_demo=True)
    assert r.isError and 'must be a string' in p['error']


def test_two_normal_accessions_are_preserved_without_implied_synthetic_origin(setup):
    declared={'accession':'syn51468818','source_accession':'FILE-FEATURE-1'}
    r,p=load(setup,provenance=declared)
    assert not r.isError and p['data_mode']=='unknown'
    assert all(p['provenance'][k]==v for k,v in declared.items())


@pytest.mark.parametrize('field',['accession','source_accession'])
def test_either_marked_alias_alone_requires_permission(setup,field):
    r,p=load(setup,provenance={field:'SYNTHETIC-QTL'})
    assert r.isError and 'allow_demo' in p['error']


@pytest.mark.parametrize('field',['accession','source_accession'])
@pytest.mark.parametrize('empty',[None,''])
@pytest.mark.parametrize('placement',['sidecar','split','explicit'])
def test_empty_alias_does_not_mask_marker_across_declaration_sources(setup,field,empty,placement):
    other='source_accession' if field=='accession' else 'accession'
    marked={field:'SYNTHETIC-QTL'};neutral={other:empty}
    options={}
    if placement=='sidecar':
        (setup/'X.metadata.json').write_text(json.dumps({'provenance':dict(marked,**neutral)}))
    elif placement=='split':
        (setup/'X.metadata.json').write_text(json.dumps({'provenance':marked}));options['provenance']=neutral
    else:options['provenance']=dict(marked,**neutral)
    q=object();g=frame();server.loaded_qtl['X']=q;server.loaded_gwas['qtl:X']=g
    r,p=load(setup,**options)
    assert r.isError and 'allow_demo' in p['error']
    assert server.loaded_qtl['X'] is q and server.loaded_gwas['qtl:X'] is g
    r,p=load(setup,allow_demo=True,**options)
    assert not r.isError and p['data_mode']=='synthetic-declared'
