# Causal-MCP Paper Release Manifest

Release folder: `release/causal-mcp-paper-release-2026-06-29`

## Included

- `manuscript/`: current v3.4 English manuscript in Markdown and Word formats, plus earlier traceable drafts.
- `docs/`: English project documentation, user manual, pQTL access notes, reviewer-update tracker and reproducible casebook.
- `docs/MCP_CLIENT_INSTALLATION_GUIDE.md` and `docs/mcp_client_configs/`: Claude Code, Codex, Gemini CLI and Gemini Code Assist MCP installation guide with secret-free config templates.
- `reproducibility/`: experiment manifest and one-command reproduction runners.
- `mr_platform/src/`: Python package source.
- `mr_platform/tests/`: backend test suite.
- `mr_platform/configs/`: default, real-data and benchmark configurations.
- `mr_platform/benchmark/`: benchmark scripts, pair definitions and frozen benchmark results.
- `mr_platform/results/`: manuscript tables, figures, reviewer-driven evidence outputs, expert-review pack and per-pair JSON outputs.
- `mr_platform/data/external_pqtl/pqtl_download_manifest.csv`: pQTL access manifest only, excluding controlled-access raw pQTL files.
- `mr_platform/results/tables/ukbppp_opengwas_pqtl_mr_*.csv`: aggregate real UKB-PPP/OpenGWAS MR/coloc result tables only, excluding variant-level controlled pQTL derivatives.
- `mr_platform/case_studies/`: worked target-prioritisation case studies.
- `mr_platform/web/`: frontend source and package lock, excluding generated dependencies.
- `mr_platform/.github/`: CI workflow.
- `mr_platform/run_metadata.json`: frozen seed, validation and environment metadata.

## Excluded

- `.git/`
- `.venv/`
- `node_modules/`
- `web/dist/`
- `__pycache__/`
- `.pytest_cache/`
- `.ruff_cache/`
- `*_Token.txt`
- `synapase_token.txt`
- controlled-access pQTL tar files, OpenGWAS regional extracts and extracted/harmonised pQTL CSVs under `mr_platform/data/external_pqtl/ukb_ppp/` and `mr_platform/data/external_pqtl/processed/`
- Office lock files such as `~$*.docx`
- earlier proposal and planning drafts not needed for reproduction.

## Validation Commands

From the release folder:

```powershell
cd mr_platform
pip install -e ".[dev,benchmark]"
python -m pytest tests -q
.\.venv\Scripts\ruff.exe check src tests
python -m json.tool run_metadata.json
cd web
npm ci
npm audit --audit-level=moderate
npm run build
```

From the release folder root:

```powershell
python reproducibility/run_paper_experiments.py --profile smoke
python reproducibility/run_paper_experiments.py --profile evidence
```
