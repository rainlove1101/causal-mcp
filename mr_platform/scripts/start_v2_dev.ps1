$ErrorActionPreference = "Stop"

$Root = Split-Path -Parent $PSScriptRoot
$WebDir = Join-Path $Root "web"

Write-Host "Starting Causal-MCP v2 development services..." -ForegroundColor Cyan
Write-Host "Project: $Root"

$env:GWAS_CACHE_DIR = if ($env:GWAS_CACHE_DIR) { $env:GWAS_CACHE_DIR } else { Join-Path $Root ".causal_mcp\gwas_cache" }
$env:SESSION_DIR = if ($env:SESSION_DIR) { $env:SESSION_DIR } else { Join-Path $Root ".causal_mcp\sessions" }
$env:PYTHONPATH = if ($env:PYTHONPATH) { "$Root\src;$env:PYTHONPATH" } else { "$Root\src" }

New-Item -ItemType Directory -Force -Path $env:GWAS_CACHE_DIR | Out-Null
New-Item -ItemType Directory -Force -Path $env:SESSION_DIR | Out-Null

Start-Process powershell -WindowStyle Hidden -ArgumentList @(
  "-NoExit",
  "-Command",
  "`$env:PYTHONPATH='$env:PYTHONPATH'; `$env:GWAS_CACHE_DIR='$env:GWAS_CACHE_DIR'; `$env:SESSION_DIR='$env:SESSION_DIR'; cd '$Root'; python -m mr_analysis_mcp.http_bridge --host 127.0.0.1 --port 8765"
)

Start-Process powershell -WindowStyle Hidden -ArgumentList @(
  "-NoExit",
  "-Command",
  "cd '$WebDir'; npm run dev -- --host 127.0.0.1 --port 3000"
)

Write-Host "Causal-MCP HTTP bridge: http://127.0.0.1:8765/health" -ForegroundColor Green
Write-Host "Web UI: http://localhost:3000" -ForegroundColor Green
Write-Host "Use OPENGWAS_JWT for real OpenGWAS mode; otherwise the UI may use demo fallback." -ForegroundColor Yellow
