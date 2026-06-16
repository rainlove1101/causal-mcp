#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
WEB_DIR="$ROOT/web"

export GWAS_CACHE_DIR="${GWAS_CACHE_DIR:-$ROOT/.causal_mcp/gwas_cache}"
export SESSION_DIR="${SESSION_DIR:-$ROOT/.causal_mcp/sessions}"
export PYTHONPATH="$ROOT/src${PYTHONPATH:+:$PYTHONPATH}"

mkdir -p "$GWAS_CACHE_DIR" "$SESSION_DIR"

echo "Starting Causal-MCP HTTP bridge on http://127.0.0.1:8765"
(cd "$ROOT" && python -m mr_analysis_mcp.http_bridge --host 127.0.0.1 --port 8765) &
BRIDGE_PID=$!

echo "Starting Web UI on http://localhost:3000"
(cd "$WEB_DIR" && npm run dev -- --host 127.0.0.1 --port 3000) &
WEB_PID=$!

trap 'kill $BRIDGE_PID $WEB_PID 2>/dev/null || true' INT TERM EXIT
wait
