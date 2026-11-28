"""Valid-input regressions for unavailable inference and exposure heterogeneity."""
import asyncio
import json
import numpy as np
import pandas as pd
import pytest
from mr_analysis_mcp import server
from mr_analysis_mcp.engine.mr_methods import MRInput, run_mr_analysis, simple_median, weighted_mode, mr_egger
from mr_analysis_mcp.engine.grounding import build_claims


def data(delta=0.):
    bx = np.array([.125, .25, .5, 1.])
    return MRInput(bx, np.full(4, .02), 2*bx+np.arange(4)*delta*bx, np.full(4, .04), ['rs1','rs2','rs3','rs4'])


@pytest.mark.parametrize('method', [simple_median, weighted_mode])
@pytest.mark.parametrize('delta', [0., 1e-16])
def test_collapsed_bootstrap_is_unavailable(method, delta):
    with pytest.raises(ValueError, match='uncertainty unavailable'):
        method(data(delta), n_bootstrap=100, seed=23)


@pytest.mark.parametrize('method', [simple_median, weighted_mode])
@pytest.mark.parametrize('draws', [0, 1, True, 2.5])
def test_invalid_bootstrap_count_is_rejected(method, draws):
    with pytest.raises(ValueError, match='integer bootstrap'):
        method(data(), n_bootstrap=draws)


def test_resolvable_near_equal_ratios_remain_finite():
    result = run_mr_analysis(data(1e-7), methods=['ivw','simple_median'], n_bootstrap=200, seed=23)
    assert len(result.diagnostics['methods_run']) == 2
    assert result.results[1].se > 0


def test_mixed_results_exclude_unavailable_methods():
    result = run_mr_analysis(data(), methods=['ivw','simple_median','weighted_mode'], n_bootstrap=100, seed=23)
    assert result.diagnostics['consistent_across_methods'] is None
    assert result.diagnostics['methods_run'] == ['IVW (fixed effects)']
    assert len(result.diagnostics['method_errors']) == 2
    assert all(np.isnan(r.beta) and np.isnan(r.pval) for r in result.results[1:])


def test_only_collapsed_methods_cannot_succeed():
    with pytest.raises(ValueError, match='No valid MR estimate'):
        run_mr_analysis(data(), methods=['simple_median','weighted_mode'], n_bootstrap=100, seed=23)


@pytest.mark.parametrize('alias', ['ml','maximum_likelihood'])
def test_likelihood_not_substituted_for_single_snp(alias):
    x = data()
    x = MRInput(x.beta_exposure[:1], x.se_exposure[:1], x.beta_outcome[:1], x.se_outcome[:1], x.snp_ids[:1])
    with pytest.raises(ValueError, match='No valid MR estimate'):
        run_mr_analysis(x, methods=[alias])


def test_grounding_rejects_old_zero_se_results():
    good = dict(method='ivw', beta=2., se=.1, pval=.001, ci_lower=1.8, ci_upper=2.2)
    bad = dict(method='median', beta=2., se=0., pval=1., ci_lower=2., ci_upper=2.)
    result = dict(primary_method='ivw', primary_beta=2., primary_pval=.001, primary_ci=[1.8,2.2],
                  results=[good,bad], diagnostics={'n_snp':4,'consistent_across_methods':True})
    claim = next(c for c in build_claims(result) if c.claim_id == 'method_consistency')
    assert claim.evidence_fields['direction_consistent'] is None
    assert claim.evidence_fields['n_methods'] == 1


@pytest.mark.parametrize('sx', [[.001,.02,.02],[.02,.02,.02]])
@pytest.mark.parametrize('order', [[0,1,2],[2,0,1]])
@pytest.mark.parametrize('sign', [[1,1,1],[-1,1,-1]])
def test_i2gx_weighted_positive_coding(sx, order, sign):
    order = np.array(order)
    bx = np.array([.1,.11,.12])*sign
    by = np.array([.031,.031,.037])*sign
    sx = np.array(sx)
    x = MRInput(bx[order], sx[order], by[order], np.full(3,.02), ['a','b','c'])
    weights = 1/sx**2
    center = np.average(abs(bx), weights=weights)
    q = np.sum(weights*(abs(bx)-center)**2)
    result = mr_egger(x)
    assert result.per_snp_stats['i2_gx'] == pytest.approx(max(0.,(q-2)/q)*100, abs=1e-10)
    assert result.per_snp_stats['i2_gx_unit'] == 'percent'


def test_formal_tools_report_and_failed_state(tmp_path, monkeypatch):
    monkeypatch.setattr(server, 'loaded_gwas', {})
    monkeypatch.setattr(server, 'sessions', {})
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR', str(tmp_path/'audit'))
    monkeypatch.setenv('SESSION_DIR', str(tmp_path/'sessions'))
    x = data()
    for key,beta,se in [('X',x.beta_exposure,x.se_exposure),('Y',x.beta_outcome,x.se_outcome)]:
        server.loaded_gwas[key] = pd.DataFrame(dict(rsid=x.snp_ids,ea=['A']*4,oa=['G']*4,beta=beta,se=se,pval=[1e-12]*4))
    async def call(name, args):
        response = await server.protocol_call_tool(name, args)
        return response, json.loads(response.content[0].text)
    _,session = asyncio.run(call('create_session', {'study_title':'Synthetic inference boundary'}))
    sid = session['session_id']
    args = dict(exposure_gwas_id='X',outcome_gwas_id='Y',instrument_snps=x.snp_ids,session_id=sid,n_bootstrap=100,seed=23)
    response,result = asyncio.run(call('run_mr', {**args,'methods':['ivw','simple_median','weighted_mode']}))
    assert not response.isError
    assert result['diagnostics']['consistent_across_methods'] is None
    assert result['results'][1]['beta'] is None and result['results'][2]['se'] is None
    response,report = asyncio.run(call('generate_report', {'session_id':sid,'analysis_id':result['_audit']['analysis_id'],'format':'md'}))
    assert not response.isError
    claim = next(c for c in report['interpretation']['claims'] if c['claim_id']=='method_consistency')
    assert claim['evidence_fields']['direction_consistent'] is None
    assert claim['evidence_fields']['n_methods'] == 1
    before = list(server.sessions[sid]['mr_results'])
    for methods in [['simple_median','weighted_mode'],['maximum_likelihood'],['ml']]:
        failed,_ = asyncio.run(call('run_mr', {**args,'methods':methods}))
        assert failed.isError
        assert list(server.sessions[sid]['mr_results']) == before
    for key,beta,se in [('I2X',[.1,.11,.12],[.001,.02,.02]),('I2Y',[.031,.031,.037],[.02]*3)]:
        server.loaded_gwas[key] = pd.DataFrame(dict(rsid=x.snp_ids[:3],ea=['A']*3,oa=['G']*3,beta=beta,se=se,pval=[1e-12]*3))
    response,result = asyncio.run(call('run_mr', dict(exposure_gwas_id='I2X',outcome_gwas_id='I2Y',instrument_snps=x.snp_ids[:3],methods=['mr_egger'],session_id=sid)))
    assert not response.isError
    assert result['pleiotropy']['i2_gx'] == pytest.approx(0.)


def test_positive_i2gx_is_reported_in_percent():
    x = MRInput(np.array([.1,.2,.3]), np.full(3,.01), np.array([.031,.059,.092]), np.full(3,.02), list('abc'))
    result = mr_egger(x)
    assert result.per_snp_stats['i2_gx'] == pytest.approx(99.)
    assert result.per_snp_stats['i2_gx_unit'] == 'percent'
