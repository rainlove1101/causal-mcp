"""Estimation consumes loaded tables and cannot silently acquire new inputs."""
import asyncio
import json

import pandas as pd
import pytest

from mr_analysis_mcp import server


@pytest.mark.parametrize('tool', ['run_mr', 'sensitivity_analysis'])
@pytest.mark.parametrize('failure', ['no_overlap', 'incompatible_alleles', 'ambiguous_palindrome'])
@pytest.mark.parametrize('linked', [False, True])
def test_empty_harmonisation_never_fetches_or_replaces_inputs(tmp_path, monkeypatch, tool, failure, linked):
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR', str(tmp_path / 'audit'))
    monkeypatch.setattr(server, 'SESSION_DIR', str(tmp_path / 'sessions'))
    monkeypatch.setattr(server, 'sessions', {})
    x = pd.DataFrame({'rsid': ['rs1', 'rs2', 'rs3'], 'chr': [1]*3,
                     'pos': [100, 2000100, 4000100], 'ea': ['A']*3, 'oa': ['G']*3,
                     'eaf': [.2]*3, 'beta': [.2, .3, .4], 'se': [.01]*3, 'pval': [1e-12]*3})
    x.attrs = {'provenance': {'genome_build': 'GRCh37', 'effect_scale': 'linear',
                             'accession': 'synthetic-exposure'}}
    y = x.copy(deep=True)
    y.attrs = {'provenance': {'genome_build': 'GRCh37', 'effect_scale': 'linear',
                             'accession': 'original-dense-outcome'}}
    y.beta *= .3
    if failure == 'no_overlap':
        y.rsid = ['other1', 'other2', 'other3']
    elif failure == 'incompatible_alleles':
        y.oa = 'C'
    else:
        x.oa = y.oa = 'T'
        x.eaf = y.eaf = .5
    original_id = id(y)
    original_fingerprint = server._selection_fingerprint(y)
    monkeypatch.setattr(server, 'loaded_gwas', {'X': x, 'Y': y})
    def forbidden_provider():
        raise AssertionError('An estimator must not acquire or replace its inputs')
    monkeypatch.setattr(server, '_get_opengwas_client', forbidden_provider)
    async def call(name, args, error=False):
        result = await server.protocol_call_tool(name, args)
        payload = json.loads(result.content[0].text)
        assert bool(result.isError) == error, payload
        return payload
    async def run():
        sid = (await call('create_session', {'study_title': 'immutable estimator inputs'}))['session_id']
        args = {'session_id': sid, 'exposure_gwas_id': 'X', 'outcome_gwas_id': 'Y'}
        if tool == 'run_mr':
            args['methods'] = ['ivw']
        if linked:
            selection = await call('select_instruments', {'session_id': sid, 'exposure_gwas_id': 'X',
                         'clumping': 'distance', 'ld_clump_kb': 500, 'steiger_filter': False})
            args['selection_id'] = selection['selection_id']
        else:
            args['instrument_snps'] = x.rsid.tolist()
        failed = await call(tool, args, True)
        assert 'error' in failed and 'AssertionError' not in failed['error']
        assert id(server.loaded_gwas['Y']) == original_id
        assert server._selection_fingerprint(server.loaded_gwas['Y']) == original_fingerprint
        assert not server.sessions[sid].get('mr_results')
    asyncio.run(run())
