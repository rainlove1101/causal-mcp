# Causal-MCP Quick Start

This guide gets a new user from a clean checkout to the first demo MR analysis.

## 1. Start the local services

From the project root:

```powershell
.\scripts\start_v2_dev.ps1
```

The script opens two local services:

- Causal-MCP HTTP bridge: `http://127.0.0.1:8765/mcp`
- Web interface: `http://localhost:3000`

If `OPENGWAS_JWT` is not configured, the platform remains usable in demo mode. The Web UI shows a banner whenever it falls back to simulated results.

## 2. Run the first example

1. Open `http://localhost:3000`.
2. Search exposure: `body mass index`.
3. Select `ieu-b-40` or `ieu-a-2`.
4. Search outcome: `coronary heart disease`.
5. Select `ieu-a-7`.
6. Start the analysis.
7. Review IV selection, MR estimates, sensitivity checks, and the report.

## 3. Real data mode

To use IEU OpenGWAS:

```powershell
$env:OPENGWAS_JWT = "your-token"
.\scripts\start_v2_dev.ps1
```

The runtime banner should switch to `Real MCP data mode` after the first successful tool call.

## 4. What to cite in internal notes

For v2 experiments, record:

- Causal-MCP version
- configuration file
- dataset IDs
- analysis date
- whether the run used demo, OpenGWAS, or local cache mode

