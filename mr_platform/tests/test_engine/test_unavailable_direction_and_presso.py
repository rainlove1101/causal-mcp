import asyncio
import json

import numpy as np
import pandas as pd
import pytest

from mr_analysis_mcp import server
from mr_analysis_mcp.engine import mr_presso
from mr_analysis_mcp.engine.mr_methods import MRInput, steiger_directionality_test


def frame(n=3):
    return pd.DataFrame({'rsid': [f'rs{i}' for i in range(n)], 'chr': 1,
                        'pos': np.arange(n)*2000000+100, 'ea': 'A', 'oa': 'C',
                        'eaf': .2, 'beta': np.linspace(.2, .4, n),
                        'se': .01, 'pval': 1e-12})


@pytest.fixture
def setup(tmp_path, monkeypatch):
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR', str(tmp_path/'audit'))
    monkeypatch.setattr(server, 'SESSION_DIR', str(tmp_path/'sessions'))
    monkeypatch.setattr(server, 'sessions', {})
    monkeypatch.setattr(server, 'loaded_gwas', {})


@pytest.mark.parametrize('scale', ['linear', 'log_odds', 'log_rate', None])
@pytest.mark.parametrize('screen_request', [None, False, True])
def test_steiger_never_claims_available_or_filters_for_any_declared_scale(setup, scale, screen_request):
    x = frame()
    y = x.assign(beta=5*x.beta)
    if scale is not None:
        x.attrs = {'provenance': {'effect_scale': 'linear'}}
        y.attrs = {'provenance': {'effect_scale': scale}}
    server.loaded_gwas.update(X=x, Y=y)
    args = dict(exposure_gwas_id='X', outcome_gwas_id='Y', clumping='distance',
                ld_clump_kb=500, sample_size_exposure=10000, sample_size_outcome=10000)
    if screen_request is not None:
        args['steiger_filter'] = screen_request
    result = asyncio.run(server.protocol_call_tool('select_instruments', args))
    assert not result.isError
    payload = json.loads(result.content[0].text)
    assert {v['rsid'] for v in payload['instruments']} == set(x.rsid)
    assert all(v['steiger_correct'] is None for v in payload['instruments'])
    assert payload['diagnostic']['steiger_applied'] is False
    assert payload['diagnostic']['steiger_results'] is None
    if screen_request:
        assert 'unavailable' in payload['diagnostic']['steiger_skip_reason']


def test_tool_schema_defaults_to_no_steiger_screen():
    tool = next(t for t in asyncio.run(server.list_tools()) if t.name == 'select_instruments')
    assert tool.inputSchema['properties']['steiger_filter']['default'] is False
    assert 'unavailable' in tool.description


def test_withdrawn_ad_hoc_steiger_pvalue_cannot_be_called_as_a_standard_test():
    with pytest.raises(NotImplementedError, match='withdrawn'):
        steiger_directionality_test(np.array([.2]), np.array([.01]),
                                    np.array([.1]), np.array([.01]), 10000, 10000)


def test_historical_steiger_derived_selection_must_be_regenerated(setup):
    x = frame()
    server.loaded_gwas.update(X=x, Y=x.assign(beta=.3*x.beta))
    async def call(name, args):
        result = await server.protocol_call_tool(name, args)
        return result, json.loads(result.content[0].text)
    async def run():
        _, session = await call('create_session', {'study_title': 'withdrawn screen'})
        sid = session['session_id']
        _, selected = await call('select_instruments', dict(session_id=sid,
            exposure_gwas_id='X', clumping='distance', ld_clump_kb=500))
        server.sessions[sid]['instrument_selections'][selected['selection_id']]['diagnostic']['steiger_applied'] = True
        result, payload = await call('run_mr', dict(session_id=sid, exposure_gwas_id='X',
            outcome_gwas_id='Y', selection_id=selected['selection_id'], methods=['ivw']))
        assert result.isError and 'withdrawn Steiger' in payload['error']
        assert not server.sessions[sid].get('mr_results')
    asyncio.run(run())


@pytest.mark.parametrize('n', [1, 2])
def test_presso_unavailable_before_backend_or_simulation(n, monkeypatch):
    def forbidden():
        raise AssertionError('No diagnostic backend should run with insufficient instruments')
    monkeypatch.setattr(mr_presso, 'r_available', forbidden)
    x = frame(n)
    inp = MRInput(x.beta.to_numpy(), x.se.to_numpy(), .3*x.beta.to_numpy(), x.se.to_numpy(), x.rsid.tolist())
    result = mr_presso.run_mr_presso(inp, n_sim=20, seed=42)
    assert result['available'] is False and result['n_outliers'] is None
    assert result['global_pval'] is None and result['outlier_indices'] is None


@pytest.mark.parametrize('n', [1, 2])
def test_formal_sensitivity_distinguishes_presso_unavailable_from_zero_outliers(setup, n):
    x = frame(n)
    server.loaded_gwas.update(X=x, Y=x.assign(beta=.3*x.beta))
    result = asyncio.run(server.protocol_call_tool('sensitivity_analysis', dict(
        exposure_gwas_id='X', outcome_gwas_id='Y', instrument_snps=x.rsid.tolist(),
        run_presso=True, presso_n_sim=20)))
    assert not result.isError
    payload = json.loads(result.content[0].text)
    assert payload['mr_presso']['available'] is False
    assert payload['mr_presso']['n_outliers'] is None
    assert 'mr_presso' in payload['summary']['unavailable_diagnostics']
    assert payload['summary']['overall_robustness'] != 'robust'


def test_computed_python_presso_is_distinct_from_unavailable(monkeypatch):
    monkeypatch.setattr(mr_presso, 'r_available', lambda: False)
    x = frame(4)
    inp = MRInput(x.beta.to_numpy(), x.se.to_numpy(), .3*x.beta.to_numpy(), x.se.to_numpy(), x.rsid.tolist())
    result = mr_presso.run_mr_presso(inp, n_sim=50, seed=42)
    assert result['available'] is True and result['n_outliers'] == 0
    assert isinstance(result['global_pval'], float)
