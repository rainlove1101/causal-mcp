import numpy as np
import pandas as pd
import pytest
import subprocess,sys,os,json,asyncio
from pathlib import Path

from mr_analysis_mcp.data.qtl_schema import qtl_from_dataframe
from mr_analysis_mcp.data.harmonise import harmonise_alleles


def frame():
    return pd.DataFrame({'rsid':['rs1'], 'ea':['A'], 'oa':['T'],
                         'beta':[.2], 'se':[.03], 'pval':[1e-10]})


def test_minor_frequency_does_not_supply_effect_frequency_or_resolve_palindrome():
    exposure=frame().assign(maf=.2)
    qtl=qtl_from_dataframe(exposure,'GENE','eqtl','local')
    assert qtl.eaf is None
    outcome=frame().assign(eaf=.8)
    result=harmonise_alleles(qtl.to_dataframe(),outcome)
    assert result['n_harmonised']==0 and result['n_ambiguous']==1


def test_canonical_columns_take_precedence_over_equivalent_aliases_and_maf():
    data=frame().assign(effect=.2,a1='A',eaf=.8,af=.8,maf=.2)
    qtl=qtl_from_dataframe(data,'GENE','eqtl','local')
    np.testing.assert_array_equal(qtl.beta,[.2])
    np.testing.assert_array_equal(qtl.ea,['A'])
    np.testing.assert_array_equal(qtl.eaf,[.8])
    assert qtl.metadata['column_mapping']['eaf']=='eaf'
    outcome=frame().assign(eaf=.8)
    assert harmonise_alleles(qtl.to_dataframe(),outcome)['n_harmonised']==1


def test_allele_specific_frequency_alias_remains_available():
    qtl=qtl_from_dataframe(frame().assign(effect_allele_frequency=.8),'GENE','eqtl','local')
    np.testing.assert_array_equal(qtl.eaf,[.8])


def test_conflicting_frequency_columns_fail_without_a_source_declaration():
    with pytest.raises(ValueError,match='Conflicting QTL columns for eaf'):
        qtl_from_dataframe(frame().assign(eaf=.8,af=.2),'GENE','eqtl','local')


def test_source_dependent_af_is_only_used_with_an_explicit_map():
    data=frame().assign(af=.8)
    assert qtl_from_dataframe(data,'GENE','eqtl','local').eaf is None
    qtl=qtl_from_dataframe(data,'GENE','eqtl','local',column_map={'eaf':'af'})
    np.testing.assert_array_equal(qtl.eaf,[.8])
    assert qtl.metadata['explicit_column_map']=={'eaf':'af'}


def test_explicit_frequency_declaration_can_resolve_conflicting_source_columns():
    qtl=qtl_from_dataframe(frame().assign(eaf=.8,af=.2),'GENE','eqtl','local',column_map={'eaf':'af'})
    np.testing.assert_array_equal(qtl.eaf,[.2])
    assert qtl.metadata['column_mapping']['eaf']=='af'
    with pytest.raises(ValueError,match='MAF requires allele orientation'):
        qtl_from_dataframe(frame().assign(maf=.2),'GENE','eqtl','local',column_map={'eaf':'maf'})


def test_effect_orientation_is_identical_across_python_hash_seeds():
    code="""
import pandas as pd,json
from mr_analysis_mcp.data.qtl_schema import qtl_from_dataframe
from mr_analysis_mcp.data.harmonise import harmonise_alleles
x=pd.DataFrame({'rsid':['rs1'],'ea':['A'],'oa':['T'],'beta':[.2],'se':[.03],'pval':[1e-9],'eaf':[.1],'maf':[.1]})
y=x.assign(eaf=.9,maf=.1)
a=qtl_from_dataframe(x,'X','eqtl','test');b=qtl_from_dataframe(y,'Y','eqtl','test')
r=harmonise_alleles(a.to_dataframe(),b.to_dataframe())
print(json.dumps([a.eaf.tolist(),b.eaf.tolist(),r['harmonised_snps'][0]['beta_out']]))
"""
    import mr_analysis_mcp.data.qtl_schema as schema
    base=dict(os.environ,PYTHONPATH=str(Path(schema.__file__).resolve().parents[2]))
    outputs=[]
    for seed in ['0','1']:
        p=subprocess.run([sys.executable,'-c',code],env=dict(base,PYTHONHASHSEED=seed),capture_output=True,text=True,check=True)
        outputs.append(json.loads(p.stdout))
    assert outputs[0]==outputs[1]==[[.1],[.9],-.2]


def test_mcp_qtl_loader_exposes_explicit_column_and_frequency_semantics(tmp_path,monkeypatch):
    from mr_analysis_mcp import server
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    frame().assign(AF=.8).to_csv(tmp_path/'FREQ_MAPPING.csv',index=False)
    response=asyncio.run(server.protocol_call_tool('fetch_qtl',{'qtl_dir':str(tmp_path),'feature_id':'FREQ_MAPPING','source':'GTEx','column_map':{'eaf':'AF'}}))
    assert not response.isError
    payload=json.loads(response.content[0].text)
    assert payload['column_mapping']['eaf']=='AF'
    assert payload['frequency_semantics']=='effect_allele_frequency'
    assert payload['explicit_column_map']=={'eaf':'AF'}
