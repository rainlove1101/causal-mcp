import asyncio,json
import numpy as np,pandas as pd,pytest
from mr_analysis_mcp import server
from mr_analysis_mcp.data.qtl_schema import QTLAssociation


@pytest.mark.parametrize('failure',['zero_se','duplicate_id'])
def test_invalid_qtl_is_tool_error_without_overwriting_loaded_feature(tmp_path,monkeypatch,failure):
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    feature='QTL_GUARD_CASE';sentinel=object()
    monkeypatch.setitem(server.loaded_qtl,feature,sentinel)
    d=pd.DataFrame(dict(rsid=['rs1','rs2'],ea=['A','C'],oa=['G','T'],beta=[.1,.2],se=[.01,.02],pval=[1e-9,1e-10]))
    if failure=='zero_se':d.loc[0,'se']=0
    else:d.loc[1,'rsid']='rs1'
    d.to_csv(tmp_path/(feature+'.csv'),index=False)
    result=asyncio.run(server.protocol_call_tool('fetch_qtl',dict(qtl_dir=str(tmp_path),feature_id=feature,source='UKB-PPP')))
    assert result.isError
    assert json.loads(result.content[0].text)['error']
    assert server.loaded_qtl[feature] is sentinel
    assert 'qtl:'+feature not in server.loaded_gwas


def test_qtl_optional_arrays_cannot_silently_misalign():
    args=dict(feature_id='X',qtl_type='pqtl',source='test',rsids=['rs1','rs2'],beta=np.array([.1,.2]),se=np.array([.01,.02]),ea=np.array([' a ','c']),oa=np.array(['g','t']))
    with pytest.raises(ValueError,match='eaf length'):
        QTLAssociation(**args,eaf=np.array([.1]))
    valid=QTLAssociation(**args,eaf=np.array([.1,.2]))
    assert valid.ea.tolist()==['A','C'] and valid.oa.tolist()==['G','T']
