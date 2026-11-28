import asyncio,json
import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm
from mr_analysis_mcp import server
from mr_analysis_mcp.engine.advanced_mr import multivariable_mr
from mr_analysis_mcp.engine.mr_methods import MRInput


@pytest.fixture
def setup(tmp_path,monkeypatch):
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    monkeypatch.setattr(server,'loaded_gwas',{})
    return tmp_path


def frame(beta):
    return pd.DataFrame({'rsid':[f'rs{i}' for i in range(len(beta))],'ea':'A','oa':'G',
        'eaf':.2,'beta':beta,'se':.01,'pval':1e-12})


async def call(name,args,error=False):
    response=await server.protocol_call_tool(name,args);p=json.loads(response.content[0].text)
    assert bool(response.isError)==error,p
    return p


@pytest.mark.parametrize('counts',[(2,2),(2,3)])
def test_phenome_outcomes_keep_their_own_snp_identified_exposure_pairs(setup,counts):
    x=frame(np.array([.1,.2,.4,.8,1.2]));a=x.iloc[:counts[0]].assign(beta=lambda t:.5*t.beta)
    b=x.iloc[-counts[1]:].assign(beta=lambda t:.5*t.beta).iloc[::-1]
    server.loaded_gwas.update(X=x,A=a,B=b)
    async def run():
        scan=await call('phenome_wide_mr',dict(exposure_gwas_id='X',instrument_snps=x.rsid.tolist(),methods=['ivw']))
        assert scan['n_outcomes']==scan['n_successful']==2
        for row in scan['results']:
            pair=await call('run_mr',dict(exposure_gwas_id='X',outcome_gwas_id=row['trait_id'],instrument_snps=x.rsid.tolist(),methods=['ivw']))
            assert row['beta']==pytest.approx(.5)==pytest.approx(pair['primary_beta'])
            assert row['n_instruments']==(counts[0] if row['trait_id']=='A' else counts[1])
            assert set(row['snps_used'])==set(server.loaded_gwas[row['trait_id']].rsid)
    asyncio.run(run())


@pytest.mark.parametrize('tool',['multivariable_mr','multi_exposure_mr'])
def test_mvmr_is_invariant_to_exposure_and_outcome_allele_relabelling(setup,tool):
    a=frame(np.array([.1,.2,.3,.4,.5]));b=frame(np.array([.4,.1,-.3*4/7,.2,.3]))
    y=frame(.4*a.beta+.7*b.beta)
    server.loaded_gwas.update(A=a,B=b,Y=y)
    async def run():
        args=dict(exposure_gwas_ids=['A','B'],outcome_gwas_id='Y',instrument_snps=a.rsid.tolist())
        base=await call(tool,args)
        np.testing.assert_allclose([r['beta'] for r in base['results']],[.4,.7],rtol=1e-12)
        changed=b.copy();changed.loc[[1,2],['ea','oa']]=['G','A'];changed.loc[[1,2],'beta']*=-1
        server.loaded_gwas['B']=changed.iloc[::-1]
        flipped_y=y.copy();flipped_y.loc[[0,2],['ea','oa']]=['G','A'];flipped_y.loc[[0,2],'beta']*=-1
        server.loaded_gwas['Y']=flipped_y
        result=await call(tool,args)
        np.testing.assert_allclose([r['beta'] for r in result['results']],[.4,.7],rtol=1e-12)
        assert result['snps_used']==sorted(a.rsid)
        assert result['conditional_f_stats']==[None,None]
        assert 'unavailable' in result['conditional_strength_status']
    asyncio.run(run())


def test_mvmr_engine_rejects_inconsistently_oriented_outcome_arrays(setup):
    x=np.array([.1,.2,.3,.4]);y=np.array([.05,.1,.15,.2]);ids=list('abcd')
    a=MRInput(x,np.full(4,.01),y,np.full(4,.02),ids)
    b=MRInput(x[::-1],np.full(4,.01),-y,np.full(4,.02),ids)
    assert 'allele-aligned outcome' in multivariable_mr([a,b],[ids,ids])['error']


@pytest.mark.parametrize('tool,field',[('multi_outcome_mr','fdr_bh'),('phenome_wide_mr','fdr_adjusted_pval')])
def test_multi_outcome_bh_values_have_correct_reverse_cumulative_minimum(setup,tool,field):
    x=frame(np.array([.1]));server.loaded_gwas['X']=x
    for key,p in zip(['A','B','C'],[.01,.011,.03]):
        server.loaded_gwas[key]=x.assign(beta=float(norm.isf(p/2)*.02),se=.02)
    args=dict(exposure_gwas_id='X',instrument_snps=x.rsid.tolist(),methods=['ivw'])
    if tool=='multi_outcome_mr':args['outcome_gwas_ids']=['A','B','C']
    result=asyncio.run(call(tool,args))
    np.testing.assert_allclose([r[field] for r in result['results']],[.0165,.0165,.03],rtol=1e-12)


def test_failed_phenome_outcome_remains_in_scan_denominator_and_all_failure_is_error(setup):
    x=frame(np.array([.1,.2]));server.loaded_gwas.update(X=x,A=x.assign(beta=.5*x.beta),B=x.assign(rsid=['other1','other2']))
    result=asyncio.run(call('phenome_wide_mr',dict(exposure_gwas_id='X',instrument_snps=x.rsid.tolist(),methods=['ivw'])))
    assert result['n_outcomes']==2 and result['n_successful']==1 and result['n_failed']==1
    assert next(r for r in result['results'] if r['trait_id']=='B')['error']
    del server.loaded_gwas['A']
    asyncio.run(call('phenome_wide_mr',dict(exposure_gwas_id='X',instrument_snps=x.rsid.tolist(),methods=['ivw']),True))
