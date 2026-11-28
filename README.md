# Causal-MCP 0.1.12

Causal-MCP exposes 24 Mendelian-randomization and QTL analysis tools through the Model Context Protocol (MCP) over stdio. The optional browser interface uses a separate HTTP adapter; it is not an MCP HTTP transport.

## Install and run

```sh
cd mr_platform
python -m venv .venv
# Activate the environment for your operating system.
python -m pip install -e ".[dev]"
python -m pytest -q
python -m mr_analysis_mcp.server --help
python benchmark/scripts/validate_mcp_protocol.py revision/v5/offline_run
```

See [the software README](mr_platform/README.md) and [reproduction instructions](mr_platform/revision/v5/REPRODUCING.md) for the frozen inputs, runner order, external data access, numerical comparisons and stated limitations. The synthetic protocol workflow discovers all 24 tools and makes 15 calls with 9 checks; it is not a live-LLM experiment.

## Browser interface

[The hosted interface](https://mr.deeptools.top) is optional. For local use:

```sh
cd mr_platform/web
npm ci
npm run build
```

From `mr_platform`, `docker compose up --build -d` starts the HTTP adapter and browser client on 127.0.0.1:18080. An optional local GWAS collection may be mounted separately; no undocumented data are bundled. Each user supplies their own OpenGWAS JWT when required. Server-owner credentials are not shared with public users. OpenGWAS account access and quotas are governed by [OpenGWAS](https://api.opengwas.io/api/); a JWT is valid for 14 days and must be renewed through the official account page.

## Version and evidence

The reviewed analysis backend is version 0.1.12. Its source and tests are byte-identical to the fixed Supplementary Software 1 attachment (SHA-256 `4714312c719758538d5c61ecbbeb2735df80b685dc813a3401c8feb7ec8acba3`); this repository additionally includes the optional browser client and container packaging. The original attachment retains its preparation-time metadata. `mr_platform/publication_manifest.json` records current hashes and the mapping to that attachment.

Earlier manuscript drafts, plans and software are preserved in Git history and branch `archive/pre-0.1.12-20261128`; they do not describe the current analysis. Older repository tags use historical release numbering. This release uses the Python package version 0.1.12. Packaging revision `v0.1.12-r1` fixes the source manifest to include only tracked release files; the original `v0.1.12` tag is preserved. The analysis source and tests are unchanged. No DOI is assigned or claimed for this release.

## Data and interpretation

Controlled UKB-PPP association files, individual-level LD files, credentials, full restricted-input transcripts, unpublished manuscript drafts and peer-review correspondence are excluded. Replaying controlled-input analyses requires authorized original inputs. Included summary results do not establish new target discovery, drug efficacy or prescribing validity. PCSK9 is a selected positive-control example; IL6R is nonsignificant in the primary reference-LD analysis and is sensitive to pruning. No live-agent, independent-human, broad-host or independent biological validation is claimed.

All four figures retain matching editable sources: [Figure 1 native PowerPoint](mr_platform/manuscript/figures/Figure1_sourcev5_editable.pptx), and [scripts plus exact data for Figures 2–4](mr_platform/manuscript/figure_sources/statistical_figures/). AI-assisted drafting and figure development were used; final figures have reproducible or editable sources and require author review. See [CITATION.cff](CITATION.cff). The MIT software license does not relicense third-party data or dependencies.
