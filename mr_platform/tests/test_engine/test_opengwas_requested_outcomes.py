"""Outcome acquisition must not select SNPs on outcome significance."""
import asyncio
import json
from types import SimpleNamespace

import pandas as pd
import pytest

from mr_analysis_mcp.data.opengwas_client import OpenGWASClient


def rows(ids, p=0.8):
    return [dict(rsid=s, chr=1, position=i*2000000+1, ea='A', oa='G',
                 eaf=0.2, beta=0.01*(i+1), se=0.03, p=p, n=10000)
            for i,s in enumerate(ids)]


class FakeHttp:
    def __init__(self): self.calls=[]
    def post(self,url,**kwargs):
        args=kwargs['json'];self.calls.append((url,args))
        data=rows(args.get('variant',['rsTop']),p=0.8 if 'variant' in args else args['pval']/2)
        if 'variant' in args:
            for i,row in enumerate(data): row['p']=[0.92,0.2,1e-12][i%3]
        return SimpleNamespace(raise_for_status=lambda:None,json=lambda:data)


def client(tmp_path):
    c=OpenGWASClient(jwt='test-only',cache_dir=str(tmp_path));c._http=FakeHttp();return c


def test_requested_outcomes_keep_nonsignificant_associations(tmp_path):
    c=client(tmp_path)
    result=c.fetch_full_gwas('outcome',['rs1','rs2','rs3'])
    assert list(result.rsid)==['rs1','rs2','rs3']
    assert list(result.p)==[0.92,0.2,1e-12]
    assert result.attrs['retrieval_query']['snp_status']==dict.fromkeys(['rs1','rs2','rs3'],'retrieved')
    assert len(c._http.calls)==1 and c._http.calls[0][0].endswith('/associations')


@pytest.mark.parametrize('failure',['empty','error'])
def test_failed_requested_query_never_uses_top_hits(tmp_path,monkeypatch,failure):
    c=client(tmp_path)
    def missing(*args,**kwargs):
        if failure=='error': raise RuntimeError('association endpoint failed')
        return pd.DataFrame(columns=['rsid','p'])
    monkeypatch.setattr(c,'associations',missing)
    with pytest.raises(RuntimeError): c.fetch_full_gwas('outcome',['rsMissing'])
    assert c._http.calls==[]


def test_explicit_empty_snp_request_stops(tmp_path):
    c=client(tmp_path)
    with pytest.raises(ValueError,match='empty'):c.fetch_full_gwas('outcome',[])
    assert c._http.calls==[]


def test_discovery_keeps_its_separate_threshold(tmp_path):
    c=client(tmp_path)
    result=c.fetch_full_gwas('exposure',pval_threshold=1e-10)
    assert list(result.p)==[5e-11]
    assert c._http.calls[0][0].endswith('/tophits')


def test_association_cache_distinguishes_full_variant_sets(tmp_path):
    c=client(tmp_path)
    prefix=[f'rs123456789{i}' for i in range(8)]
    first=c.associations('outcome',prefix+['rsA'])
    second=c.associations('outcome',prefix+['rsB'])
    assert set(first.rsid)==set(prefix+['rsA'])
    assert set(second.rsid)==set(prefix+['rsB'])
    assert len(c._http.calls)==2


@pytest.mark.parametrize('changed',[{'population':'EAS'},{'proxies':True}])
def test_association_cache_distinguishes_query_options(tmp_path,changed):
    c=client(tmp_path)
    c.associations('outcome',['rs1'])
    c.associations('outcome',['rs1'],**changed)
    assert len(c._http.calls)==2


def test_top_hit_cache_distinguishes_thresholds(tmp_path):
    c=client(tmp_path)
    strict=c.tophits('exposure',pval_threshold=1e-12)
    loose=c.tophits('exposure',pval_threshold=5e-8)
    assert strict.p.iloc[0]==5e-13 and loose.p.iloc[0]==2.5e-8
    assert len(c._http.calls)==2


def test_fetch_tool_preserves_requested_nonsignificant_outcomes(tmp_path,monkeypatch):
    from mr_analysis_mcp import server
    c=client(tmp_path)
    monkeypatch.setattr(server,'_get_opengwas_client',lambda:c)
    monkeypatch.setattr(server,'gwas_cache',SimpleNamespace(save_gwas_data=lambda *a:None,cache_stats=lambda:{}))
    monkeypatch.setattr(server,'loaded_gwas',{})
    result=asyncio.run(server.handle_fetch_gwas({'gwas_id':'outcome','snp_list':['rs1','rs2','rs3'],'use_api':True}))
    assert json.loads(result[0].text)['n_snp_total']==3
    assert list(server.loaded_gwas['outcome'].pval)==[0.92,0.2,1e-12]
    assert server.loaded_gwas['outcome'].attrs['retrieval']['query']['outcome_pvalue_filter_applied'] is False


def test_association_cache_reuses_reordered_same_set(tmp_path):
    c=client(tmp_path)
    c.associations('outcome',['rs1','rs2'])
    c.associations('outcome',['rs2','rs1'])
    assert len(c._http.calls)==1


def test_requested_query_records_missing_variants_without_significance_filter(tmp_path,monkeypatch):
    c=client(tmp_path)
    monkeypatch.setattr(c,'associations',lambda *a,**k:pd.DataFrame(rows(['rs1'],p=.92)))
    result=c.fetch_full_gwas('outcome',['rs1','rsMissing'])
    assert result.p.iloc[0]==.92
    assert result.attrs['retrieval_query']['snp_status']=={'rs1':'retrieved','rsMissing':'not_returned'}
