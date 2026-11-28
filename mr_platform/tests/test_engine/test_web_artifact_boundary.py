import asyncio
import hashlib
import json

import pytest
from mcp.types import TextContent
from mr_analysis_mcp import http_bridge as bridge
from mr_analysis_mcp import server


def test_discovery_does_not_advertise_withdrawn_steiger_test():
    tools = asyncio.run(server.list_tools())
    description = next(t.description for t in tools if t.name == 'bidirectional_mr')
    assert 'Steiger screening is unavailable' in description
    assert 'with Steiger testing' not in description


@pytest.mark.parametrize('kind,suffix,key', [('generate_report','md','report_path'), ('export_session','json','export_path')])
def test_http_delivers_exact_saved_bytes_without_changing_audited_result(tmp_path, monkeypatch, kind, suffix, key):
    sid, aid = 'mr_test', 'immutable01'
    path = tmp_path / f'{sid}_{aid}_export.{suffix}'
    raw = '真实 evidence\nUnicode and saved bytes\n'.encode('utf-8')
    path.write_bytes(raw)
    original = {key: str(path), 'artifact_id': aid,
                ('report_sha256' if kind == 'generate_report' else 'sha256'): hashlib.sha256(raw).hexdigest(),
                '_audit': {'result_sha256': 'original-audited-result'}}
    async def invoke(name, arguments):
        assert 'opengwas_jwt' not in arguments
        return [TextContent(type='text', text=json.dumps(original))]
    monkeypatch.setattr(bridge, 'SESSION_DIR', str(tmp_path))
    monkeypatch.setattr(bridge, 'call_tool', invoke)
    status, body = asyncio.run(bridge._call_tool_json({'method':'tools/call','params':{'name':kind,'arguments':{'session_id':sid,'opengwas_jwt':'transport-only'}}}))
    result = json.loads(body)
    assert status == 200 and result['artifact']['content_utf8'].encode('utf8') == raw
    assert json.loads(result['content'][0]['text']) == original
    assert result['artifact']['sha256'] == hashlib.sha256(raw).hexdigest()
    assert 'transport-only' not in body.decode()


@pytest.mark.parametrize('bad', ['outside', 'other_session', 'checksum'])
def test_artifact_boundary_fails_closed(tmp_path, monkeypatch, bad):
    root = tmp_path / 'sessions'; root.mkdir()
    path = (tmp_path if bad == 'outside' else root) / ('mr_other_a01_export.json' if bad == 'other_session' else 'mr_self_a01_export.json')
    path.write_bytes(b'{}')
    original = {'export_path':str(path),'artifact_id':'a01','sha256':'bad' if bad == 'checksum' else hashlib.sha256(b'{}').hexdigest()}
    monkeypatch.setattr(bridge, 'SESSION_DIR', str(root))
    with pytest.raises(ValueError):
        bridge._download_artifact('export_session', {'session_id':'mr_self'}, [TextContent(type='text',text=json.dumps(original))])


def test_browser_cannot_dispatch_local_file_import(monkeypatch):
    async def forbidden(*args):
        raise AssertionError('Local-file importer must not be dispatched by the public adapter')
    monkeypatch.setattr(bridge, 'call_tool', forbidden)
    status, body = asyncio.run(bridge._call_tool_json({'method':'tools/call','params':{'name':'import_summary_statistics','arguments':{'path':'private.csv'}}}))
    assert status == 403 and json.loads(body)['isError'] is True


@pytest.mark.parametrize('language,fmt', [('en','md'),('zh','md'),('en','html'),('zh','html')])
def test_declared_synthetic_report_has_prominent_scope_and_no_biological_primary_claim(language,fmt):
    from mr_analysis_mcp.engine.reporting import render_report
    result={'primary_method':'IVW','primary_beta':.3,'primary_pval':1e-8,'primary_ci':[.2,.4],
            'results':[{'beta':.3}], 'diagnostics':{'n_snp':4,'mean_f_statistic':30},
            'analysis_evidence':{'context':{'data_provenance':{'X':{'provenance':{'data_mode':'synthetic-demo'}}}}}}
    report, interpretation=render_report({'study_title':'synthetic fixture'},'mr_0',result,language=language,fmt=fmt)
    primary=next(c for c in interpretation['claims'] if c['claim_id']=='primary_effect')
    assert primary['confidence_score']==0
    assert primary['evidence_fields']['primary_beta']==.3
    assert 'provide no biological evidence' in primary['claim_text']
    assert ('Synthetic/demo software check' if language=='en' else '合成/演示数据软件检查') in report[:550]
