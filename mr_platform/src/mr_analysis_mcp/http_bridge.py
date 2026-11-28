"""Lightweight HTTP bridge for the Causal-MCP web app.

The canonical MCP server still runs over stdio. The React development UI uses
HTTP, so this bridge accepts a small JSON-RPC subset and routes calls to the
same tool handlers registered in server.py.
"""

from __future__ import annotations

import argparse
import asyncio
import json
import hashlib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any

from mr_analysis_mcp.server import call_tool, opengwas_jwt_context, SESSION_DIR

WEB_TOOLS = frozenset({'search_gwas', 'fetch_gwas', 'select_instruments', 'run_mr',
    'sensitivity_analysis', 'recommend_methods', 'create_session',
    'get_session_summary', 'generate_report', 'export_session'})


def _download_artifact(name: str, arguments: dict, content: list) -> dict | None:
    """Carry a saved artifact in an HTTP-only envelope without changing the MCP result."""
    if name not in {'generate_report', 'export_session'} or not content:
        return None
    result = json.loads(content[0].text)
    if 'error' in result:
        return None
    key = 'report_path' if name == 'generate_report' else 'export_path'
    path = Path(result[key]).resolve(strict=True)
    root = Path(SESSION_DIR).resolve(strict=True)
    session_id = str(arguments.get('session_id', ''))
    artifact_id = str(result.get('artifact_id', ''))
    if (not path.is_relative_to(root) or not path.is_file() or not session_id or
            not artifact_id or not path.name.startswith(session_id + '_') or artifact_id not in path.name):
        raise ValueError('Artifact is outside this saved session')
    raw = path.read_bytes()
    expected = result.get('report_sha256') if name == 'generate_report' else result.get('sha256')
    checksum = hashlib.sha256(raw).hexdigest()
    if expected != checksum:
        raise ValueError('Saved artifact checksum mismatch')
    return {'filename': path.name, 'content_utf8': raw.decode('utf-8'), 'sha256': checksum}


def _response(status: int, payload: dict[str, Any]) -> tuple[int, bytes]:
    return status, json.dumps(payload, default=str).encode("utf-8")


def _is_tool_error(item: Any) -> bool:
    try:
        payload = json.loads(item.text)
        return isinstance(payload, dict) and "error" in payload
    except (ValueError, AttributeError):
        return False


async def _call_tool_json(payload: dict[str, Any]) -> tuple[int, bytes]:
    if payload.get("method") != "tools/call":
        return _response(400, {"isError": True, "content": [{"type": "text", "text": "Unsupported method"}]})

    params = payload.get("params") or {}
    name = params.get("name")
    arguments = dict(params.get("arguments") or {})
    # This field is transport-only: never forward it to a tool, persist it, or
    # include it in an error response.
    opengwas_jwt = str(arguments.pop("opengwas_jwt", ""))
    if not name:
        return _response(400, {"isError": True, "content": [{"type": "text", "text": "Missing tool name"}]})
    if name not in WEB_TOOLS:
        return _response(403, {"isError": True, "content": [{"type": "text", "text": "Tool unavailable in the browser adapter; use the documented trusted stdio workflow"}]})

    with opengwas_jwt_context(opengwas_jwt):
        content = await call_tool(name, arguments)
    artifact = _download_artifact(name, arguments, content)
    return _response(
        200,
        {
            "jsonrpc": "2.0",
            "id": payload.get("id"),
            "content": [item.model_dump() if hasattr(item, "model_dump") else item.__dict__ for item in content],
            "isError": any(_is_tool_error(item) for item in content),
            **({"artifact": artifact} if artifact is not None else {}),
        },
    )


class CausalMcpHandler(BaseHTTPRequestHandler):
    server_version = "CausalMCPHTTP/0.1"

    def _send_json(self, status: int, body: bytes) -> None:
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Access-Control-Allow-Headers", "Content-Type")
        self.send_header("Access-Control-Allow-Methods", "GET,POST,OPTIONS")
        self.end_headers()
        self.wfile.write(body)

    def do_OPTIONS(self) -> None:
        self._send_json(204, b"")

    def do_GET(self) -> None:
        if self.path not in {"/health", "/mcp/health"}:
            self._send_json(404, json.dumps({"status": "not_found"}).encode("utf-8"))
            return
        self._send_json(200, json.dumps({"status": "ok", "service": "causal-mcp-http"}).encode("utf-8"))

    def do_POST(self) -> None:
        if self.path != "/mcp":
            self._send_json(404, json.dumps({"isError": True, "content": []}).encode("utf-8"))
            return

        try:
            length = int(self.headers.get("Content-Length", "0"))
            payload = json.loads(self.rfile.read(length).decode("utf-8") or "{}")
            status, body = asyncio.run(_call_tool_json(payload))
        except Exception as exc:
            status, body = _response(
                500,
                {"isError": True, "content": [{"type": "text", "text": str(exc)}]},
            )
        self._send_json(status, body)

    def log_message(self, fmt: str, *args: Any) -> None:
        print(f"[causal-mcp-http] {self.address_string()} - {fmt % args}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the Causal-MCP HTTP bridge")
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()

    httpd = ThreadingHTTPServer((args.host, args.port), CausalMcpHandler)
    print(f"Causal-MCP HTTP bridge listening at http://{args.host}:{args.port}/mcp")
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("Stopping Causal-MCP HTTP bridge")
    finally:
        httpd.server_close()


if __name__ == "__main__":
    main()
