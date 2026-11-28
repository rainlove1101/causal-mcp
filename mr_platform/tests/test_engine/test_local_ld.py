import json
import numpy as np
import pandas as pd
import pytest
from mr_analysis_mcp.data.local_ld import LocalLDClumper
from mr_analysis_mcp.engine.iv_selection import select_instruments


def fixture(tmp_path, matrix=None, **metadata):
    p=tmp_path/'ld.npz'
    meta=dict(genome_build='GRCh37',population='EUR',sample_count=503,source_url='https://example.org/reference')
    meta.update(metadata)
    np.savez(p,variant_ids=['a','b','c'],chromosomes=['1','1','2'],positions=[100,200,100],
             effect_alleles=['A']*3,other_alleles=['G']*3,
             r2=np.array([[1,.8,.8],[.8,1,.8],[.8,.8,1]]) if matrix is None else matrix,
             metadata=np.array(json.dumps(meta)))
    d=pd.DataFrame(dict(rsid=['a','b','c','missing'],chr=['1','1','2','1'],pos=[100,200,100,400],
                        ea=['A']*4,oa=['G']*4,beta=[.1]*4,se=[.01]*4,pval=[1e-9,1e-12,1e-10,1e-15]))
    d.attrs['genome_build']='GRCh37'
    return p,d


def test_ld_prioritizes_p_not_row_order_and_records_absent(tmp_path):
    p,d=fixture(tmp_path);c=LocalLDClumper(p,d,'EUR',10000,.001)
    r=select_instruments(d,clumping='local_reference',clumper=c,steiger_filter=False)
    assert {v['rsid'] for v in r['instruments']}=={'b','c'}
    assert c.diagnostics['reference_unavailable_ids']==['missing']
    assert c.diagnostics['reference_available_count']==3


@pytest.mark.parametrize('change',[{'population':'EAS'},{'genome_build':'GRCh38'},{'sample_count':2}])
def test_mismatched_reference_rejected(tmp_path,change):
    p,d=fixture(tmp_path,**change)
    with pytest.raises(ValueError):LocalLDClumper(p,d,'EUR',10000,.001)


@pytest.mark.parametrize('matrix',[
    [[1,.8,0],[.1,1,0],[0,0,1]],
    [[1,np.nan,0],[np.nan,1,0],[0,0,1]],
    [[1,1.2,0],[1.2,1,0],[0,0,1]],
])
def test_invalid_matrix_rejected(tmp_path,matrix):
    p,d=fixture(tmp_path,matrix=matrix)
    with pytest.raises(ValueError,match='Invalid LD'):LocalLDClumper(p,d,'EUR',10000,.001)


def test_variant_allele_or_position_mismatch_rejected(tmp_path):
    p,d=fixture(tmp_path);d.loc[0,'oa']='T'
    with pytest.raises(ValueError,match='identity mismatch'):LocalLDClumper(p,d,'EUR',10000,.001)


def test_explicit_local_reference_never_distance_fallback(tmp_path):
    p,d=fixture(tmp_path);c=LocalLDClumper(p,d,'EUR',10000,.001)
    with pytest.raises(ValueError,match='No candidate'):
        select_instruments(d[d.rsid=='missing'],clumping='local_reference',clumper=c,steiger_filter=False)


def test_ld_window_boundary_and_equal_threshold(tmp_path):
    p,d=fixture(tmp_path,matrix=[[1,.001,0],[.001,1,0],[0,0,1]])
    c=LocalLDClumper(p,d,'EUR',.1,.001)
    assert c(['a','b'],[1e-10,1e-9])==['a','b']
    p,d=fixture(tmp_path);d.loc[1,'pos']=200 # 100-bp window inclusive
    c=LocalLDClumper(p,d,'EUR',.1,.001)
    assert c(['a','b'],[1e-10,1e-9])==['a']
    c=LocalLDClumper(p,d,'EUR',.099,.001)
    assert c(['a','b'],[1e-10,1e-9])==['a','b']
