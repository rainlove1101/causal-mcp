"""Real stdio MCP integration check. This is not an LLM-agent benchmark."""
from __future__ import annotations
import asyncio
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'src'))
import numpy as np
import pandas as pd
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
from mcp.shared.exceptions import McpError
from mr_analysis_mcp.engine.mr_methods import MRInput, run_mr_analysis


async def validate_protocol(out: Path):
    out.mkdir(parents=True, exist_ok=True)
    fixture = out/'fixtures'
    fixture.mkdir(exist_ok=True)
    rng = np.random.default_rng(20261114)
    bx = np.linspace(0.08, 0.25, 20)
    by = .3 * bx + rng.normal(0, .008, len(bx))
    for name, beta, se in [('exposure', bx, .01), ('outcome', by, .02)]:
        pd.DataFrame({'rsid':[f'rs{i}' for i in range(20)], 'ea':'A', 'oa':'G',
                      'beta':beta, 'se':se, 'pval':1e-12,
                      'chr':1, 'pos':np.arange(20)*2000000+1}).to_csv(fixture/f'{name}.csv', index=False)
    pd.DataFrame({'gene':['CYP2C19'], 'sample_1':[1]}).to_csv(fixture/'expression.csv', index=False)
    env = dict(os.environ, PYTHONPATH=str(ROOT/'src'),
               CAUSAL_MCP_AUDIT_DIR=str(out/'audit'), SESSION_DIR=str(out/'sessions'),
               GWAS_CACHE_DIR=str(out/'cache'), PYTHONUTF8='1')
    env.pop('OPENGWAS_JWT', None)
    records = []
    checks = {}
    params = StdioServerParameters(command=sys.executable,
                                  args=['-m','mr_analysis_mcp.server'], env=env)
    async with stdio_client(params) as (read, write):
        async with ClientSession(read, write) as client:
            init = await client.initialize()
            checks['initialization'] = bool(init.serverInfo.name)
            tools = (await client.list_tools()).tools
            checks['discovery_24_tools'] = len(tools)==24
            (out/'tool_manifest.json').write_text(json.dumps([x.model_dump() for x in tools], indent=2), encoding='utf-8')

            async def call(name, args, error=False, protocol_error=False):
                start = time.perf_counter()
                if protocol_error:
                    try:
                        await client.call_tool(name, args)
                    except McpError as exc:
                        assert exc.error.code == -32602
                        payload = {'error':exc.error.message, '_audit':exc.error.data}
                        records.append({'tool':name,'arguments':args,'isError':False,
                            'protocol_error':exc.error.code,'result':payload,
                            'elapsed_seconds':time.perf_counter()-start})
                        return payload
                    raise AssertionError('Unknown tool did not produce a JSON-RPC error')
                result = await client.call_tool(name, args)
                payload = json.loads(result.content[0].text)
                records.append({'tool':name, 'arguments':args, 'isError':result.isError,
                                'result':payload, 'elapsed_seconds':time.perf_counter()-start})
                assert bool(result.isError)==error, payload
                return payload

            session = (await call('create_session', {'study_title':'Synthetic protocol validation'}))['session_id']
            common = {'session_id':session}
            await call('search_gwas', dict(common, trait_keyword='body mass index'))
            for name in ['exposure','outcome']:
                await call('import_summary_statistics', dict(common, path=str(fixture/f'{name}.csv'),
                    dataset_id=name, accession='SYNTHETIC-PROTOCOL-FIXTURE',
                    source_url='urn:causal-mcp:synthetic-fixture', genome_build='GRCh37', effect_scale='linear',
                    data_mode='synthetic-demo', allow_demo=True))
            selected = await call('select_instruments', dict(common, exposure_gwas_id='exposure',
                                  clumping='distance', ld_clump_kb=500, steiger_filter=False))
            snps = [v['rsid'] for v in selected['instruments']]
            args = dict(common, exposure_gwas_id='exposure', outcome_gwas_id='outcome',
                        instrument_snps=snps, selection_id=selected['selection_id'], methods=['ivw'], n_bootstrap=50)
            first = await call('run_mr', args)
            second = await call('run_mr', args)
            direct = run_mr_analysis(MRInput(beta_exposure=bx, se_exposure=np.full(20,.01),
                beta_outcome=by, se_outcome=np.full(20,.02), snp_ids=snps), methods=['ivw'], seed=20260615)
            checks['numerical_parity_direct_engine'] = abs(first['primary_beta']-direct.primary_result.beta)<1e-12
            checks['repeat_result_hash_equal'] = first['_audit']['result_sha256']==second['_audit']['result_sha256']
            subset = await call('run_mr', dict(args, instrument_snps=snps[:5]))
            checks['explicit_instrument_subset'] = subset['results'][0]['n_snp']==5
            await call('generate_report', dict(common, format='md'))
            await call('export_session', dict(common, format='json'))
            await call('not_a_tool', {}, protocol_error=True)
            await call('run_mr', {}, error=True)
            await call('run_mr', dict(args, exposure_gwas_id='not-loaded'), error=True)
            await call('fetch_gwas', {'gwas_id':'unavailable-protocol-check'}, error=True)
            await call('import_summary_statistics', dict(path=str(fixture/'expression.csv'),
                dataset_id='raw', accession='SYNTHETIC', source_url='urn:fixture',
                genome_build='GRCh37', effect_scale='linear'), error=True)
            checks['four_tool_errors_one_protocol_error'] = (sum(r['isError'] for r in records)==4 and
                sum(r.get('protocol_error') == -32602 for r in records)==1)
            saved = [json.loads(x) for x in (out/'audit/tool_calls.jsonl').read_text(encoding='utf-8').splitlines()]
            ids = {r['call_id'] for r in saved}
            checks['all_calls_durably_recorded'] = all(r['result']['_audit']['call_id'] in ids for r in records)
            checks['import_checksum_recorded'] = all('sha256' in r['result'] for r in records if r['tool']=='import_summary_statistics' and not r['isError'])
            checks['schema_contracts_present'] = all(t.inputSchema.get('type')=='object' for t in tools)
            summary = {'kind':'scripted MCP client integration; no LLM', 'checks':checks,
                'all_passed':all(checks.values()), 'tool_count':len(tools), 'call_count':len(records),
                'mcp_sdk':importlib.metadata.version('mcp'), 'protocol_version':init.protocolVersion,
                'python':sys.version, 'platform':platform.platform()}
    (out/'protocol_transcript.json').write_text(json.dumps(records,indent=2), encoding='utf-8')
    (out/'protocol_summary.json').write_text(json.dumps(summary,indent=2), encoding='utf-8')
    print(json.dumps(summary, indent=2))
    assert summary['all_passed']
    return summary


if __name__=='__main__':
    asyncio.run(validate_protocol(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else ROOT/'revision/qa/protocol'))
