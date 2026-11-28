"""Exercise source selection at the formal fetch tool, not only its API client."""
import asyncio
import json
from types import SimpleNamespace

import pandas as pd
import pytest

from mr_analysis_mcp import server
from mr_analysis_mcp.data.gwas_data import GWASDataCache
from mr_analysis_mcp.data.local_gwas_db import LocalGWASDB


def frame(ids, p=.92):
    return pd.DataFrame({'rsid':ids,'chr':[1]*len(ids),'pos':list(range(1,len(ids)+1)),
        'ea':['A']*len(ids),'oa':['G']*len(ids),'beta':[.1]*len(ids),
        'se':[.03]*len(ids),'pval':[p]*len(ids)})


@pytest.fixture
def stores(tmp_path,monkeypatch):
    cache=GWASDataCache(str(tmp_path/'cache'))
    local=LocalGWASDB(tmp_path/'local')
    monkeypatch.setattr(server,'gwas_cache',cache)
    monkeypatch.setattr(server,'_get_local_gwas_db',lambda:local)
    monkeypatch.setattr(server,'_get_opengwas_client',lambda:None)
    monkeypatch.setattr(server,'loaded_gwas',{})
    monkeypatch.setattr(server,'sessions',{})
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    return cache,local


def call(**arguments):
    result=asyncio.run(server.protocol_call_tool('fetch_gwas',{'gwas_id':'outcome',**arguments}))
    return result,json.loads(result.content[0].text)


def local_table(local,data,scope='unfiltered-associations'):
    local.db_dir.mkdir(exist_ok=True)
    if scope is not None:
        data.attrs.setdefault('provenance',{})['association_scope']=scope
    data.to_parquet(local.db_dir/'outcome.parquet',index=False)


@pytest.mark.parametrize('route',['local','legacy-cache','prior-request-cache'])
@pytest.mark.parametrize('allow_demo',[False,True])
@pytest.mark.parametrize('failure',['exception','empty'])
def test_live_failure_cannot_substitute_any_local_or_cache(stores,monkeypatch,route,allow_demo,failure):
    cache,local=stores
    unrelated=frame(['rsTopA','rsTopB'],1e-12)
    unrelated.attrs['retrieval_query']={'kind':'top-hits'}
    if route=='local':local_table(local,unrelated)
    elif route=='legacy-cache':cache.save_gwas_data('outcome',unrelated,{})
    else:
        monkeypatch.setattr(server,'_get_opengwas_client',lambda:SimpleNamespace(jwt='test',fetch_full_gwas=lambda *a,**k:unrelated.copy()))
        primed,_=call(snp_list=['rsTopA','rsTopB'])
        assert not primed.isError
    def failed(*a,**k):
        if failure=='exception':raise RuntimeError('requested association endpoint failed')
        return frame([])
    monkeypatch.setattr(server,'_get_opengwas_client',lambda:SimpleNamespace(jwt='test',fetch_full_gwas=failed))
    sentinel=frame(['rsPreviouslyLoaded'])
    server.loaded_gwas['outcome']=sentinel
    result,payload=call(snp_list=['rsWanted'],use_api=True,allow_demo=allow_demo)
    assert result.isError is True and 'no local/cache substitution' in payload['error']
    assert server.loaded_gwas['outcome'] is sentinel


def test_live_request_without_credential_cannot_use_local_source(stores):
    _,local=stores;local_table(local,frame(['rsWanted']))
    result,payload=call(snp_list=['rsWanted'],use_api=True)
    assert result.isError is True and 'no credential' in payload['error']
    assert 'outcome' not in server.loaded_gwas


def test_requested_snps_do_not_use_dataset_only_cache(stores):
    cache,_=stores;cache.save_gwas_data('outcome',frame(['rsTopA','rsTopB']),{})
    result,_=call(snp_list=['rsWanted'])
    assert result.isError is True and 'outcome' not in server.loaded_gwas


def test_offline_local_source_is_subset_and_records_missing_variants(stores):
    _,local=stores;local_table(local,frame(['rsWanted','rsUnrequested']))
    result,payload=call(snp_list=['rsWanted','rsMissing'])
    assert not result.isError
    assert list(server.loaded_gwas['outcome'].rsid)==['rsWanted']
    assert list(server.loaded_gwas['outcome'].pval)==[.92]
    query=payload['retrieval']['query']
    assert query['snp_status']=={'rsWanted':'retrieved','rsMissing':'not_returned'}
    assert query['outcome_pvalue_filter_applied'] is False


@pytest.mark.parametrize('scope',[None,'top-hits'])
def test_local_table_without_unfiltered_scope_cannot_answer_requested_snps(stores,scope):
    _,local=stores;local_table(local,frame(['rsWanted']),scope=scope)
    result,payload=call(snp_list=['rsWanted'])
    assert result.isError is True and 'unfiltered' in payload['error']
    assert 'outcome' not in server.loaded_gwas


def test_declared_unfiltered_table_with_top_hit_query_is_rejected(stores):
    _,local=stores;data=frame(['rsWanted'])
    data.attrs['retrieval_query']={'query_mode':'top_hits'}
    local_table(local,data)
    result,_=call(snp_list=['rsWanted'])
    assert result.isError is True and 'outcome' not in server.loaded_gwas


@pytest.mark.parametrize('requested',[[],['rsAbsent']])
def test_empty_or_unrepresented_request_fails_before_state_replacement(stores,requested):
    _,local=stores;local_table(local,frame(['rsUnrequested']))
    result,_=call(snp_list=requested)
    assert result.isError is True and 'outcome' not in server.loaded_gwas


@pytest.mark.parametrize('changed',[{'snp_list':['rsOther']},{'population':'EAS'}])
def test_formal_query_cache_requires_complete_identity(stores,monkeypatch,changed):
    calls=[]
    def fetch(gwas_id,**kwargs):
        calls.append(kwargs);return frame(kwargs['snp_list'])
    monkeypatch.setattr(server,'_get_opengwas_client',lambda:SimpleNamespace(jwt='test',fetch_full_gwas=fetch))
    result,_=call(snp_list=['rsWanted'])
    assert not result.isError and len(calls)==1
    monkeypatch.setattr(server,'_get_opengwas_client',lambda:None)
    result,_=call(**dict({'snp_list':['rsWanted']},**changed))
    assert result.isError is True
    assert list(server.loaded_gwas['outcome'].rsid)==['rsWanted']


def test_exact_query_cache_reused_with_reordered_same_set(stores,monkeypatch):
    monkeypatch.setattr(server,'_get_opengwas_client',lambda:SimpleNamespace(jwt='test',fetch_full_gwas=lambda _,**k:frame(k['snp_list'])))
    result,_=call(snp_list=['rsA','rsB'])
    assert not result.isError
    monkeypatch.setattr(server,'_get_opengwas_client',lambda:None)
    result,payload=call(snp_list=['rsB','rsA'])
    assert not result.isError
    assert payload['retrieval']['query']['requested_snps']==['rsB','rsA']
    assert payload['retrieval']['query']['snp_status']=={'rsB':'retrieved','rsA':'retrieved'}


def test_discovery_cache_does_not_answer_another_threshold(stores,monkeypatch):
    monkeypatch.setattr(server,'_get_opengwas_client',lambda:SimpleNamespace(jwt='test',fetch_full_gwas=lambda _,**k:frame(['rsTop'],1e-12)))
    result,_=call(p_threshold=1e-8)
    assert not result.isError
    monkeypatch.setattr(server,'_get_opengwas_client',lambda:None)
    result,_=call(p_threshold=1e-6)
    assert result.isError is True


def test_old_api_query_is_not_treated_as_unqueried_offline_table(stores):
    cache,_=stores;data=frame(['rsTop'])
    data.attrs['retrieval_query']={'kind':'top-hits','p_threshold':1e-12}
    cache.save_gwas_data('outcome',data,{})
    result,_=call()
    assert result.isError is True and 'outcome' not in server.loaded_gwas


def test_explicit_discovery_threshold_applies_to_offline_local_table(stores):
    _,local=stores;data=frame(['rsStrict','rsLoose']);data['pval']=[1e-12,1e-5]
    local_table(local,data)
    result,payload=call(p_threshold=1e-8)
    assert not result.isError and payload['n_snp_total']==1
    assert list(server.loaded_gwas['outcome'].rsid)==['rsStrict']


@pytest.mark.parametrize('contains_requested',[False,True])
def test_formal_boundary_never_returns_unrequested_api_rows(stores,monkeypatch,contains_requested):
    ids=['rsUnrequested']+(['rsWanted'] if contains_requested else [])
    monkeypatch.setattr(server,'_get_opengwas_client',lambda:SimpleNamespace(jwt='test',fetch_full_gwas=lambda _,**k:frame(ids)))
    result,_=call(snp_list=['rsWanted'],use_api=True)
    assert bool(result.isError) is not contains_requested
    if contains_requested:assert list(server.loaded_gwas['outcome'].rsid)==['rsWanted']
    else:assert 'outcome' not in server.loaded_gwas


def test_http_shared_handler_does_not_return_legacy_cache_after_live_failure(stores,monkeypatch):
    from mr_analysis_mcp import http_bridge
    cache,_=stores;cache.save_gwas_data('outcome',frame(['rsTop']),{})
    def failed(*a,**k):raise RuntimeError('offline mocked endpoint')
    monkeypatch.setattr(server,'_get_opengwas_client',lambda:SimpleNamespace(jwt='test',fetch_full_gwas=failed))
    status,body=asyncio.run(http_bridge._call_tool_json({'method':'tools/call','id':1,
        'params':{'name':'fetch_gwas','arguments':{'gwas_id':'outcome','snp_list':['rsWanted'],'use_api':True}}}))
    payload=json.loads(body)
    assert status==200 and payload['isError'] is True
    assert 'outcome' not in server.loaded_gwas
