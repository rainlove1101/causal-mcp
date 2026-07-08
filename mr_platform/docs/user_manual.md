# Causal-MCP User Manual

Version: 2026-06-29  
Audience: genetic epidemiology researchers, bioinformaticians, translational scientists, and LLM-agent developers.

## 1. What Causal-MCP Does

Causal-MCP is a reproducible Mendelian randomization (MR) analysis platform with two interfaces:

- a Python MCP server exposing 23 structured tools;
- a React/Vite web interface connected through a lightweight HTTP bridge.

It supports standard two-sample MR, instrument selection, allele harmonisation, sensitivity analysis, MR-PRESSO, MR-RAPS, colocalisation, QTL-MR, mediation MR, multivariable MR, drug-target prioritisation, report generation, and grounded interpretation with over-claim auditing.

Use Causal-MCP for research-grade causal evidence generation. Do not use demo/mock results as manuscript evidence.

## 2. Repository Layout

Important paths are relative to `mr_platform/`.

| Path | Purpose |
|---|---|
| `src/mr_analysis_mcp/server.py` | MCP tool registry and tool handlers |
| `src/mr_analysis_mcp/http_bridge.py` | HTTP bridge for the web app |
| `src/mr_analysis_mcp/engine/` | MR estimators, sensitivity tools, coloc, mediation and grounding |
| `src/mr_analysis_mcp/data/` | OpenGWAS client, GWAS catalog/cache, harmonisation and QTL adapters |
| `web/` | React/Vite frontend |
| `benchmark/scripts/` | Reproduction scripts for manuscript experiments |
| `benchmark/datasets/` | Benchmark pair definitions |
| `benchmark/results/` | Frozen benchmark inputs and method-consistency outputs |
| `results/tables/` | Manuscript tables |
| `results/figures/` | Manuscript figures |
| `run_metadata.json` | Frozen seed, environment notes and validation status |

## 3. Installation

### 3.1 Python Backend

From the repository root:

```powershell
cd mr_platform
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -e ".[dev,benchmark]"
```

Linux/macOS equivalent:

```bash
cd mr_platform
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -e ".[dev,benchmark]"
```

### 3.2 Optional R Support

R is optional. If present, Causal-MCP can call reference R implementations for MRPRESSO, mr.raps and comparator workflows.

Set the Rscript path if it is not on `PATH`:

```powershell
$env:CAUSALMCP_RSCRIPT="D:\ProgramData\R-4.6.0\bin\Rscript.exe"
```

If R is absent, Python fallbacks are used where implemented and R-only benchmarks are skipped or reported as unavailable.

### 3.3 Frontend

```powershell
cd mr_platform\web
npm ci
npm run build
```

Development server:

```powershell
npm run dev
```

## 4. Data Modes

The web banner and tool outputs identify the active data mode.

| Mode | Meaning | Manuscript Use |
|---|---|---|
| Real MCP data mode | Python bridge is reachable; tools can use OpenGWAS/local data | Suitable if real GWAS/QTL inputs were used |
| Demo fallback mode | Web UI could not reach the bridge; deterministic mock data are used | Demonstration only |
| Offline benchmark mode | Fixed seeds and frozen inputs are used | Suitable for reproducibility smoke tests and simulations |

Never cite demo fallback outputs as scientific results.

### 4.1 Importing Your Own GWAS Data

You can bring your own GWAS summary statistics into Causal-MCP without modifying any code. Save your data as a Parquet file with the required columns and place it in `data/gwas_db/` — Causal-MCP discovers and loads it automatically.

Full step-by-step guide: **[Custom GWAS Import Guide](custom_gwas_import_guide.md)**.

Quick checklist for your Parquet file:
- Required columns: `rsid`, `chr`, `position`, `ea`, `oa`, `beta`, `se`, `p`
- Recommended: `eaf`, `n`
- File extension: `.parquet`
- Location: `data/gwas_db/<your-id>.parquet`
- Verify: `LocalGWASDB().load("your-id")`

## 5. Credentials and Data Privacy

For IEU OpenGWAS real-data access, set:

```powershell
$env:OPENGWAS_JWT="your-token"
```

Alternatively place the token in a local `*_Token.txt` file. Token files are git-ignored and must not be copied into release archives. Causal-MCP reads credentials from the environment or ignored local files and does not write tokens to logs, result tables or reports.

## 6. Starting the System

### 6.1 MCP Server

For MCP clients:

```powershell
cd mr_platform
mr-analysis-mcp
```

A client configuration can launch this command as a stdio MCP server.

### 6.2 HTTP Bridge for Web UI

```powershell
cd mr_platform
causal-mcp-http --host 127.0.0.1 --port 8765
```

Then start the web app:

```powershell
cd mr_platform\web
npm run dev
```

Open the local URL printed by Vite, usually `http://localhost:3000` or `http://localhost:5173`.

## 7. Standard Two-Sample MR Workflow

1. Define the exposure and outcome question.
2. Search GWAS datasets with `search_gwas`.
3. Fetch exposure instruments with `fetch_gwas_data`.
4. Fetch outcome associations for selected SNPs.
5. Harmonise alleles with `harmonise_data`.
6. Select instruments using p-value thresholding, LD clumping, F-statistics and optional Steiger filtering.
7. Run MR estimators with `run_mr`.
8. Run `sensitivity_analysis` for heterogeneity, pleiotropy, leave-one-out, single-SNP estimates, MR-PRESSO and robustness flags.
9. Use `interpret_results` for grounded text.
10. Use `generate_report` and `export_session` for manuscript records.

Recommended defaults:

| Setting | Recommended Value |
|---|---|
| Instrument p-value threshold | `5e-8` |
| Weak-instrument threshold | mean/per-SNP F > 10 |
| Primary model | IVW fixed effects unless heterogeneity supports random effects |
| Robust estimators | MR-Egger, weighted median, weighted mode, MR-RAPS |
| Pleiotropy checks | MR-Egger intercept and MR-PRESSO |
| Drug-target claims | Require cis instruments and colocalisation support |

## 8. Colocalisation

Use `run_colocalization` when exposure and outcome signals come from the same locus, especially for cis-pQTL, cis-eQTL and drug-target claims.

Interpretation guide:

| PP.H4 | Meaning |
|---|---|
| >= 0.8 | Strong support for a shared causal variant |
| 0.5-0.8 | Suggestive support |
| < 0.5 | Weak support; avoid strong target claims |
| High PP.H3 | Evidence for distinct variants in LD |

Do not claim target causality from cis-MR alone when colocalisation is absent or weak.

## 9. Multi-omics and Drug-target Workflows

QTL tools support local-file adapters for pQTL/eQTL/mQTL-style data. The usual workflow is:

1. Prepare local QTL summary statistics using the expected schema.
2. Use `search_qtl` or `fetch_qtl` to retrieve feature-specific associations.
3. Run `run_qtl_mr`.
4. Run `run_colocalization` at the same locus.
5. Use `drug_target_mr` for prioritisation when the exposure is a druggable gene/protein.
6. Use `mediation_mr` for two-step exposure-mediator-outcome analysis.

Drug-target outputs should be described as genetic support or prioritisation evidence, not as clinical efficacy.

## 10. Grounded Interpretation

`interpret_results` converts structured MR results into natural language using three safeguards:

- every claim is attached to evidence fields;
- confidence is derived from instrument strength, heterogeneity, pleiotropy, consistency and colocalisation;
- causal language is gated by quantitative evidence.

The audit output includes:

| Field | Meaning |
|---|---|
| `grounding.grounded_fraction` | Fraction of claims with required evidence fields |
| `overclaim.overclaim_detected` | Whether unsupported causal/clinical language was detected |
| `strobe_mr` | STROBE-MR-derived reporting checklist status |

For manuscripts, include limitations even when the primary result is significant.

## 11. Batch and Manuscript Experiments

Manuscript experiments are reproduced through `reproducibility/` in the repository root and scripts under `benchmark/scripts/`.

Common commands from `mr_platform/`:

```powershell
python benchmark/scripts/run_simulations.py --n-repeats 1000 --seed 20260615
python benchmark/scripts/run_method_consistency.py --limit 16
python benchmark/scripts/compare_consistency.py
python benchmark/scripts/run_batch_pairs.py --mode demo --limit 5
python benchmark/scripts/summarize_batch_results.py
python benchmark/scripts/run_llm_eval.py
python benchmark/scripts/run_target_prioritization.py
python benchmark/scripts/run_usability_benchmark.py --n-warm 3 --seed 20260615
```

Real-data commands require `OPENGWAS_JWT`.

## 12. Exporting Results

Use `export_session` to export JSON, Python or R reproduction files. For paper use, keep:

- raw JSON tool outputs;
- harmonised input CSVs;
- final tables under `results/tables/`;
- figures under `results/figures/`;
- `run_metadata.json`;
- the exact command log.

Do not edit generated result tables by hand. Regenerate them from scripts.

## 13. Quality Checklist Before Reporting a Result

A result is not publication-ready if any of the following are true:

- demo fallback mode was used;
- fewer than 3 instruments support a multi-SNP estimate;
- mean F-statistic is below 10;
- strong heterogeneity is present and not discussed;
- MR-Egger intercept or MR-PRESSO suggests pleiotropy and no robust interpretation is provided;
- effect directions disagree across core methods;
- cis-MR/drug-target claims lack colocalisation;
- exposure/outcome ancestry mismatch is not discussed;
- no frozen input or command record is available.

## 14. Troubleshooting

| Symptom | Likely Cause | Action |
|---|---|---|
| Web app shows demo fallback | HTTP bridge is not running or wrong port | Start `causal-mcp-http` and refresh |
| OpenGWAS calls fail | Missing/expired JWT or network issue | Set `OPENGWAS_JWT`; rerun in demo/offline mode if needed |
| R benchmarks skipped | Rscript unavailable | Set `CAUSALMCP_RSCRIPT` or install R packages |
| Different SNP counts vs TwoSampleMR | Different clumping/proxy/harmonisation settings | Check `clumping_method` and frozen harmonised inputs |
| Strong significant MR but low confidence | Heterogeneity, pleiotropy, weak IVs or no coloc | Report as suggestive and include limitations |
| npm audit/build fails | Node dependency drift | Run `npm ci`; use Node.js 24 as in CI |

## 15. Citation and Reporting

When using Causal-MCP in a manuscript, report:

- Causal-MCP version/date;
- global seed;
- data mode and OpenGWAS/local data source;
- GWAS IDs and ancestries;
- instrument selection threshold and clumping method;
- harmonisation and palindromic SNP handling;
- all MR methods used;
- sensitivity analyses;
- colocalisation for cis-QTL/drug-target claims;
- grounded interpretation audit status;
- path to reproduction commands and generated result files.
