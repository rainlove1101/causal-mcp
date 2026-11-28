import asyncio
import json

import pandas as pd
import pytest

from mr_analysis_mcp import server
from mr_analysis_mcp.data.gwas_data import GWASDataCache
from mr_analysis_mcp.data.local_gwas_db import LocalGWASDB


def table():
    return pd.DataFrame({'rsid': ['rs1', 'rs2', 'rs3'], 'chr': [1]*3,
                         'pos': [100, 200, 300], 'ea': ['A']*3, 'oa': ['C']*3,
                         'eaf': [.2]*3, 'beta': [.2, .3, .4], 'se': [.01]*3,
                         'pval': [1e-12]*3})


@pytest.fixture
def stores(tmp_path, monkeypatch):
    cache = GWASDataCache(str(tmp_path / 'cache'))
    local = LocalGWASDB(tmp_path / 'local')
    monkeypatch.setattr(server, '_get_opengwas_client', lambda: None)
    monkeypatch.setattr(server, '_get_local_gwas_db', lambda: local)
    monkeypatch.setattr(server, 'gwas_cache', cache)
    monkeypatch.setattr(server, 'loaded_gwas', {})
    monkeypatch.setattr(server, 'sessions', {})
    monkeypatch.setattr(server, 'SESSION_DIR', str(tmp_path / 'sessions'))
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR', str(tmp_path / 'audit'))
    return cache, local


def store(stores, route, frame, metadata):
    cache, local = stores
    if route == 'cache':
        # Deliberately independent sources: the table has no attrs, so this
        # exercises legacy sidecar-only declarations, not just Parquet attrs.
        frame.to_parquet(cache.get_cache_path('fixture'), index=False)
        cache.get_metadata_path('fixture').write_text(json.dumps(metadata), encoding='utf8')
    else:
        local.db_dir.mkdir(exist_ok=True)
        frame.to_parquet(local.db_dir / 'fixture.parquet', index=False)
        local._manifest = {'datasets': {'fixture': metadata}}


def fetch(**args):
    result = asyncio.run(server.handle_fetch_gwas({'gwas_id': 'fixture', **args}))
    return json.loads(result[0].text)


@pytest.mark.parametrize('route',['cache','local'])
@pytest.mark.parametrize('mode,allow,error',[('unknown',False,True),('unknown',True,False),('real',True,True)])
def test_both_accession_declarations_participate_in_formal_gwas_origin_guard(stores,route,mode,allow,error):
    metadata={'data_mode':mode,'accession':'syn51468818','source_accession':'SYNTHETIC-QTL'}
    store(stores,route,table(),metadata)
    before=table();server.loaded_gwas['fixture']=before
    result=asyncio.run(server.protocol_call_tool('fetch_gwas',{'gwas_id':'fixture','allow_demo':allow}))
    payload=json.loads(result.content[0].text)
    assert bool(result.isError)==error
    if error:assert server.loaded_gwas['fixture'] is before
    else:
        assert payload['data_mode']=='synthetic-declared'
        assert server.loaded_gwas['fixture'].attrs['provenance']['source_accession']=='SYNTHETIC-QTL'


@pytest.mark.parametrize('route', ['cache', 'local'])
@pytest.mark.parametrize('mode', ['synthetic-demo', 'simulation'])
@pytest.mark.parametrize('allow', [False, True])
def test_cached_and_local_synthetic_inputs_require_explicit_permission(stores, route, mode, allow):
    metadata = {'data_mode': mode, 'genome_build': 'GRCh38', 'effect_scale': 'log_rate',
                'source_accession': 'fixture-accession', 'source_url': 'https://example.org/fixture'}
    store(stores, route, table(), metadata)
    if not allow:
        sentinel = table()
        server.loaded_gwas['fixture'] = sentinel
        with pytest.raises(ValueError, match='requires allow_demo=true'):
            fetch(allow_demo=False)
        assert server.loaded_gwas['fixture'] is sentinel
    else:
        payload = fetch(allow_demo=True)
        assert payload['data_mode'] == mode
        assert all(payload['provenance'][k] == v for k, v in metadata.items())
        assert server.loaded_gwas['fixture'].attrs['provenance']['genome_build'] == 'GRCh38'


@pytest.mark.parametrize('route', ['cache', 'local'])
def test_unknown_origin_is_explicit_and_not_promoted_to_real(stores, route):
    store(stores, route, table(), {'id': 'fixture'})
    payload = fetch(allow_demo=False)
    assert payload['data_mode'] == 'unknown' and payload['warnings']
    assert payload['retrieval']['identity_certified'] is False


@pytest.mark.parametrize('route', ['cache', 'local'])
def test_retained_build_declaration_reaches_pair_guard(stores, route):
    frame = table()
    frame.attrs['custom_source_details'] = {'lab': 'fixture'}
    store(stores, route, frame, {'provenance': {'data_mode': 'real-declared',
          'genome_build': 'GRCh38', 'effect_scale': 'log_rate'}})
    fetch()
    assert server.loaded_gwas['fixture'].attrs['custom_source_details'] == {'lab': 'fixture'}
    other = table()
    other.attrs['genome_build'] = 'GRCh37'
    server.loaded_gwas['outcome'] = other
    with pytest.raises(ValueError, match='build'):
        asyncio.run(server.handle_run_mr({'exposure_gwas_id': 'fixture',
           'outcome_gwas_id': 'outcome', 'instrument_snps': ['rs1', 'rs2', 'rs3'], 'methods': ['ivw']}))


@pytest.mark.parametrize('route', ['cache', 'local'])
@pytest.mark.parametrize('field,first,second', [('data_mode', 'synthetic-demo', 'real'),
 ('genome_build', 'GRCh37', 'GRCh38'), ('effect_scale', 'log_rate', 'log_odds')])
def test_conflicting_table_and_external_declarations_fail(stores, route, field, first, second):
    frame = table()
    frame.attrs['provenance'] = {field: first}
    store(stores, route, frame, {field: second})
    with pytest.raises(ValueError, match='Conflicting source metadata'):
        fetch(allow_demo=True)
    assert 'fixture' not in server.loaded_gwas


def test_cache_roundtrip_preserves_full_attrs_and_sidecar(stores):
    cache, _ = stores
    frame = table()
    frame.attrs = {'genome_build': 'GRCh38', 'provenance': {'data_mode': 'synthetic-demo',
                   'source_url': 'https://example.org/fixture'}, 'custom': {'nested': [1, 2]}}
    cache.save_gwas_data('fixture', frame, {'effect_scale': 'log_rate'})
    payload = fetch(allow_demo=True)
    assert payload['provenance']['effect_scale'] == 'log_rate'
    assert server.loaded_gwas['fixture'].attrs['custom'] == {'nested': [1, 2]}
    assert server.loaded_gwas['fixture'].attrs['genome_build'] == 'GRCh38'


def test_missing_sidecar_does_not_certify_cache_origin(stores):
    cache, _ = stores
    table().to_parquet(cache.get_cache_path('fixture'), index=False)
    assert fetch()['data_mode'] == 'unknown'


def test_malformed_sidecar_fails_without_state_change(stores):
    cache, _ = stores
    table().to_parquet(cache.get_cache_path('fixture'), index=False)
    cache.get_metadata_path('fixture').write_text('{malformed', encoding='utf8')
    with pytest.raises(ValueError):
        fetch(allow_demo=True)
    assert not server.loaded_gwas


@pytest.mark.parametrize('route', ['cache', 'local'])
def test_formal_tool_path_retains_source_in_saved_analysis_and_rejects_build_conflict(stores, route, tmp_path):
    metadata = {'data_mode': 'synthetic-demo', 'genome_build': 'GRCh38',
                'effect_scale': 'log_rate', 'accession': 'review-fixture',
                'source_url': 'https://example.org/fixture', 'sha256': 'declared-fixture-hash'}
    store(stores, route, table(), metadata)
    async def call(name, args, error=False):
        result = await server.protocol_call_tool(name, args)
        payload = json.loads(result.content[0].text)
        assert bool(result.isError) == error, payload
        return payload
    async def run():
        await call('fetch_gwas', {'gwas_id': 'fixture', 'allow_demo': False}, True)
        fetched = await call('fetch_gwas', {'gwas_id': 'fixture', 'allow_demo': True})
        assert all(fetched['provenance'][k] == v for k, v in metadata.items())
        outcome = table()
        outcome.beta *= .3
        path = tmp_path / 'outcome.csv'
        outcome.to_csv(path, index=False)
        imp = {'path': str(path), 'dataset_id': 'outcome', 'accession': 'synthetic-outcome',
               'source_url': 'https://example.org/outcome', 'effect_scale': 'linear', 'genome_build': 'GRCh37'}
        await call('import_summary_statistics', dict(imp,allow_demo=True))
        sid = (await call('create_session', {'study_title': 'cache lineage regression'}))['session_id']
        args = {'session_id': sid, 'exposure_gwas_id': 'fixture', 'outcome_gwas_id': 'outcome',
                'instrument_snps': ['rs1', 'rs2', 'rs3'], 'methods': ['ivw']}
        failed = await call('run_mr', args, True)
        assert 'build' in failed['error'].lower()
        await call('import_summary_statistics', dict(imp, genome_build='GRCh38',allow_demo=True))
        passed = await call('run_mr', args)
        context = server.sessions[sid]['analysis_contexts'][passed['_audit']['analysis_id']]
        assert all(context['data_provenance']['fixture']['provenance'][k] == v for k, v in metadata.items())
    asyncio.run(run())
