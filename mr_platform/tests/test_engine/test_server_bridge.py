import asyncio
import json

from mcp.types import TextContent

from mr_analysis_mcp import http_bridge
from mr_analysis_mcp import server as mcp_server


def test_server_registers_expected_tool_surface():
    tools = asyncio.run(mcp_server.list_tools())
    names = {tool.name for tool in tools}

    assert len(tools) == 24
    assert {
        "search_gwas",
        "fetch_gwas",
        "run_mr",
        "run_colocalization",
        "search_qtl",
        "mediation_mr",
        "multi_outcome_mr",
    }.issubset(names)


def test_call_tool_unknown_returns_structured_error():
    content = asyncio.run(mcp_server.call_tool("not_a_tool", {}))
    payload = json.loads(content[0].text)

    assert payload["error"] == "Unknown tool: not_a_tool"


def test_safe_dict_converts_non_finite_values_to_null():
    payload = {
        "python_nan": float("nan"),
        "python_inf": float("inf"),
        "nested": [{"np_nan": mcp_server.np.float64("nan")}],
    }

    text = json.dumps(mcp_server._safe_dict(payload), allow_nan=False)
    parsed = json.loads(text)

    assert parsed == {
        "python_nan": None,
        "python_inf": None,
        "nested": [{"np_nan": None}],
    }


def test_search_gwas_uses_builtin_catalog_without_opengwas(monkeypatch):
    monkeypatch.setattr(mcp_server, "_get_opengwas_client", lambda: None)

    content = asyncio.run(mcp_server.call_tool("search_gwas", {"trait_keyword": "bmi"}))
    payload = json.loads(content[0].text)

    assert payload["source"].startswith("Built-in catalog")
    assert payload["results"][0]["id"] == "ieu-b-40"
    assert payload["n_results"] >= 2


def test_fetch_gwas_falls_back_to_demo_data_without_opengwas(monkeypatch):
    monkeypatch.setattr(mcp_server, "_get_opengwas_client", lambda: None)
    # Also disable local GWAS DB so the fallback reaches demo data
    from mr_analysis_mcp.data.local_gwas_db import LocalGWASDB
    monkeypatch.setattr(
        mcp_server, "_get_local_gwas_db",
        lambda: LocalGWASDB(db_dir="/nonexistent/path")
    )

    content = asyncio.run(mcp_server.call_tool("fetch_gwas", {"gwas_id": "ieu-a-2", "allow_demo": True}))
    payload = json.loads(content[0].text)

    assert payload["id"] == "ieu-a-2"
    assert payload["n_snp_total"] == 50
    assert "demo data" in payload["source"]
    assert "ieu-a-2" in mcp_server.loaded_gwas


def test_fetch_gwas_from_local_db_without_opengwas(monkeypatch):
    """A local association file remains usable without an online token."""
    monkeypatch.setattr(mcp_server, "_get_opengwas_client", lambda: None)
    class LocalFixture:
        def load(self, _):
            return mcp_server.pd.DataFrame({"rsid": ["rs1"], "beta": [0.1], "se": [0.01]})
    monkeypatch.setattr(mcp_server, "_get_local_gwas_db", lambda: LocalFixture())
    content = asyncio.run(mcp_server.call_tool("fetch_gwas", {"gwas_id": "ieu-a-300"}))
    payload = json.loads(content[0].text)

    assert payload["id"] == "ieu-a-300"
    assert payload["n_snp_total"] > 0
    assert "local GWAS database" in payload["source"]
    assert "ieu-a-300" in mcp_server.loaded_gwas


def test_http_bridge_rejects_unsupported_method():
    status, body = asyncio.run(http_bridge._call_tool_json({"method": "ping", "id": 1}))
    payload = json.loads(body.decode("utf-8"))

    assert status == 400
    assert payload["isError"] is True
    assert "Unsupported method" in payload["content"][0]["text"]


def test_http_bridge_rejects_missing_tool_name():
    status, body = asyncio.run(http_bridge._call_tool_json({
        "method": "tools/call",
        "params": {"arguments": {}},
        "id": 1,
    }))
    payload = json.loads(body.decode("utf-8"))

    assert status == 400
    assert payload["isError"] is True
    assert "Missing tool name" in payload["content"][0]["text"]


def test_http_bridge_routes_tool_calls(monkeypatch):
    async def fake_call_tool(name, arguments):
        return [TextContent(type="text", text=json.dumps({
            "name": name,
            "arguments": arguments,
        }))]

    monkeypatch.setattr(http_bridge, "call_tool", fake_call_tool)
    status, body = asyncio.run(http_bridge._call_tool_json({
        "jsonrpc": "2.0",
        "method": "tools/call",
        "params": {"name": "search_gwas", "arguments": {"trait_keyword": "bmi"}},
        "id": 123,
    }))
    payload = json.loads(body.decode("utf-8"))
    content = json.loads(payload["content"][0]["text"])

    assert status == 200
    assert payload["id"] == 123
    assert payload["isError"] is False
    assert content["name"] == "search_gwas"
    assert content["arguments"] == {"trait_keyword": "bmi"}


def test_http_bridge_scopes_user_token_to_one_request(monkeypatch):
    seen = {}

    async def fake_call_tool(name, arguments):
        seen["arguments"] = arguments
        seen["token"] = mcp_server._request_opengwas_jwt.get()
        return [TextContent(type="text", text="ok")]

    monkeypatch.setattr(http_bridge, "call_tool", fake_call_tool)
    status, _ = asyncio.run(http_bridge._call_tool_json({
        "method": "tools/call",
        "id": 1,
        "params": {
            "name": "search_gwas",
            "arguments": {"trait_keyword": "BMI", "opengwas_jwt": "user-token"},
        },
    }))

    assert status == 200
    assert seen == {"arguments": {"trait_keyword": "BMI"}, "token": "user-token"}
    assert mcp_server._request_opengwas_jwt.get() == ""
