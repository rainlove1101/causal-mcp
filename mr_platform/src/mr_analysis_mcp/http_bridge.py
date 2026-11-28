"""Lightweight HTTP bridge for the Causal-MCP web app.

The canonical MCP server still runs over stdio. The React development UI uses
HTTP, so this bridge accepts a small JSON-RPC subset and routes calls to the
same tool handlers registered in server.py.
"""

from __future__ import annotations

import argparse
import asyncio
import json
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from typing import Any

from mr_analysis_mcp.server import call_tool, opengwas_jwt_context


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

    with opengwas_jwt_context(opengwas_jwt):
        content = await call_tool(name, arguments)
    return _response(
        200,
        {
            "jsonrpc": "2.0",
            "id": payload.get("id"),
            "content": [item.model_dump() if hasattr(item, "model_dump") else item.__dict__ for item in content],
            "isError": any(_is_tool_error(item) for item in content),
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
