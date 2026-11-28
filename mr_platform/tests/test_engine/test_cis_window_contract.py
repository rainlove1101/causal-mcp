"""A cis window is a chromosome-and-coordinate contract, not a distance alone."""
import asyncio
import json
import numpy as np
import pandas as pd
import pytest
from mr_analysis_mcp import server
from mr_analysis_mcp.data.qtl_schema import qtl_from_dataframe


def frame():
    return pd.DataFrame({'rsid':['rsLocal','rsOtherChrom','rsDistant'],
                         'chr':['chr1','2','1.0'],'pos':[1000,1050,2000000],
                         'ea':['A']*3,'oa':['G']*3,'beta':[.1,.2,.3],
                         'se':[.01]*3,'pval':[1e-10]*3})


def call(tmp_path, monkeypatch, df=None, **options):
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    (frame() if df is None else df).to_csv(tmp_path/'CIS_WINDOW.csv',index=False)
    args={'qtl_dir':str(tmp_path),'feature_id':'CIS_WINDOW','source':'GTEx',
          'cis_window_kb':1,'tss':1000,'gene_chromosome':1,**options}
    args={k:v for k,v in args.items() if v is not None}
    result=asyncio.run(server.protocol_call_tool('fetch_qtl',args))
    return result,json.loads(result.content[0].text)


@pytest.mark.parametrize('target',[1,'chr1','1.0'])
def test_formal_cis_window_excludes_other_chromosome_and_distant_position(tmp_path,monkeypatch,target):
    monkeypatch.setitem(server.loaded_qtl,'CIS_WINDOW',None)
    monkeypatch.setitem(server.loaded_gwas,'qtl:CIS_WINDOW',None)
    result,payload=call(tmp_path,monkeypatch,gene_chromosome=target)
    assert not result.isError
    assert server.loaded_qtl['CIS_WINDOW'].rsids==['rsLocal']
    scope=payload['cis_filter']
    assert scope['applied'] and scope['coordinate_window_applied']
    assert (scope['gene_chromosome'],scope['start_inclusive'],scope['end_inclusive'])==('1',1,2000)
    assert (scope['n_before'],scope['n_after'])==(3,1)
    assert server.loaded_gwas['qtl:CIS_WINDOW'].attrs['provenance']['cis_filter']==scope


@pytest.mark.parametrize('failure',['missing_tss','missing_target','missing_chr','missing_pos',
                                   'bad_chr','nan_pos','negative_pos','fractional_pos','zero_tss','negative_window'])
def test_unsatisfied_cis_request_is_error_and_preserves_loaded_state(tmp_path,monkeypatch,failure):
    sentinel_qtl=object();sentinel_frame=frame()
    monkeypatch.setitem(server.loaded_qtl,'CIS_WINDOW',sentinel_qtl)
    monkeypatch.setitem(server.loaded_gwas,'qtl:CIS_WINDOW',sentinel_frame)
    df=frame();options={}
    if failure=='missing_tss':options['tss']=None
    if failure=='missing_target':options['gene_chromosome']=None
    if failure=='missing_chr':df=df.drop(columns='chr')
    if failure=='missing_pos':df=df.drop(columns='pos')
    if failure=='bad_chr':df.loc[1,'chr']='unknown'
    if failure=='nan_pos':df.loc[0,'pos']=np.nan
    if failure=='negative_pos':df.loc[0,'pos']=-10
    if failure=='fractional_pos':df['pos']=df['pos'].astype(float);df.loc[0,'pos']=1000.5
    if failure=='zero_tss':options['tss']=0
    if failure=='negative_window':options['cis_window_kb']=-1
    result,payload=call(tmp_path,monkeypatch,df,**options)
    assert result.isError and payload['error']
    assert server.loaded_qtl['CIS_WINDOW'] is sentinel_qtl
    assert server.loaded_gwas['qtl:CIS_WINDOW'] is sentinel_frame


def test_unrequested_cis_filter_is_explicitly_unapplied(tmp_path,monkeypatch):
    monkeypatch.setitem(server.loaded_qtl,'CIS_WINDOW',None)
    monkeypatch.setitem(server.loaded_gwas,'qtl:CIS_WINDOW',None)
    result,payload=call(tmp_path,monkeypatch,cis_window_kb=None,tss=None,gene_chromosome=None)
    assert not result.isError and payload['n_variants']==3
    assert payload['cis_filter']['applied'] is False
    assert payload['cis_filter']['reason']=='not_requested'


def test_source_cis_flags_cannot_override_an_explicit_coordinate_window():
    qtl=qtl_from_dataframe(frame(),'X','eqtl','test')
    qtl.is_cis=np.array([True,True,True])
    assert qtl.cis_only(window_kb=1,tss=1000,gene_chromosome='1').rsids==['rsLocal']
    with pytest.raises(ValueError,match='gene_chromosome'):
        qtl.cis_only(window_kb=1,tss=1000)
