import asyncio
import json
import numpy as np
import pandas as pd
import pytest
from mr_analysis_mcp import server
from mr_analysis_mcp.protocol_support import import_summary, redact


def test_import_rejects_raw_expression(tmp_path):
    path = tmp_path/'raw.csv'
    pd.DataFrame({'gene':['CYP2C19'], 'sample':[1]}).to_csv(path,index=False)
    with pytest.raises(ValueError, match='upstream QTL mapping'):
        import_summary({'path':str(path)})


def test_secret_redaction_is_recursive():
    assert redact({'nested':{'api_key':'secret'},'n':2})=={'nested':{'api_key':'[REDACTED]'},'n':2}


def test_no_implicit_demo(monkeypatch, tmp_path):
    from mr_analysis_mcp.data.local_gwas_db import LocalGWASDB
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    monkeypatch.setattr(server,'_get_opengwas_client',lambda:None)
    monkeypatch.setattr(server,'_get_local_gwas_db',lambda:LocalGWASDB(db_dir=str(tmp_path/'none')))
    monkeypatch.setattr(server.gwas_cache,'load_gwas_data',lambda _: (_ for _ in ()).throw(FileNotFoundError()))
    result=asyncio.run(server.protocol_call_tool('fetch_gwas',{'gwas_id':'ieu-a-2'}))
    assert result.isError
    assert 'allow_demo=true' in json.loads(result.content[0].text)['error']


def test_protocol_marks_unknown_tool_error(monkeypatch,tmp_path):
    monkeypatch.setenv('CAUSAL_MCP_AUDIT_DIR',str(tmp_path/'audit'))
    from mcp.shared.exceptions import McpError
    with pytest.raises(McpError) as exc:
        asyncio.run(server.protocol_call_tool('unknown',{}))
    assert exc.value.error.code == -32602
    assert exc.value.error.data['call_id']
    assert len((tmp_path/'audit/tool_calls.jsonl').read_text().splitlines())==1
