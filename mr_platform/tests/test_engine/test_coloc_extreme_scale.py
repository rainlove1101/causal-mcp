import asyncio,json
import numpy as np
import pandas as pd
import pytest
from mr_analysis_mcp import server
from mr_analysis_mcp.engine.coloc import coloc_abf


@pytest.mark.parametrize('se',[1e-10,1e-20])
def test_tiny_valid_effect_scale_does_not_turn_strong_shared_signal_into_h0(tmp_path,monkeypatch,se):
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    d=pd.DataFrame({'rsid':['a','b'],'ea':'A','oa':'G','eaf':.2,'beta':np.array([10,20])*se,'se':se,'pval':1e-12})
    monkeypatch.setattr(server,'loaded_gwas',{'X':d,'Y':d.copy()})
    r=asyncio.run(server.protocol_call_tool('run_colocalization',dict(trait1_gwas_id='X',trait2_gwas_id='Y')))
    assert not r.isError
    p=json.loads(r.content[0].text)
    assert p['PP.H4']>1-1e-10 and p['PP.H0']<1e-100
    assert np.isfinite(p['best_snp_PP.H4'])
    assert sum(p[f'PP.H{i}'] for i in range(5))==pytest.approx(1)


def test_coloc_posterior_is_invariant_to_consistent_change_of_effect_units():
    b1=np.array([.1,.2,.03]);b2=np.array([.12,.18,.02]);s=np.full(3,.01)
    first=coloc_abf(b1,s,b2,s,sd_prior1=.15,sd_prior2=.2).to_dict()
    scale=1e-100
    second=coloc_abf(b1*scale,s*scale,b2*scale,s*scale,sd_prior1=.15*scale,sd_prior2=.2*scale).to_dict()
    np.testing.assert_allclose([first[f'PP.H{i}'] for i in range(5)],[second[f'PP.H{i}'] for i in range(5)],atol=1e-12,rtol=0)


@pytest.mark.parametrize('beta,se',[(np.array([np.inf,1]),np.ones(2)),(np.array([1e200,1e200]),np.full(2,1e-300))])
def test_nonfinite_or_unrepresentable_abf_is_a_visible_failure(beta,se):
    with pytest.raises(ValueError):coloc_abf(beta,se,beta,se)
