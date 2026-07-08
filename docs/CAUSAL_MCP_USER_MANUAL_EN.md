# Causal-MCP Detailed User Manual (English)

Version: 2026-07-01  
Project root: `R:\project\Mendelian_randomization`  
Core package: `mr_platform/`  
Audience: genetic epidemiologists, bioinformaticians, translational scientists, manuscript authors, reproducibility auditors, and LLM-agent/MCP developers.

---

## 1. Purpose

Causal-MCP is a reproducible Mendelian randomization (MR) and multi-omics causal inference platform. It packages a research-grade MR workflow into:

- an MCP server for Claude, Codex and other MCP-capable agents;
- a lightweight HTTP bridge between the Python backend and the web interface;
- a React/Vite web application for guided analysis;
- command-line scripts for manuscript experiments, peer-review updates and release reproduction.

The platform supports:

- standard two-sample MR;
- instrument selection, LD clumping, F-statistics and Steiger directionality filtering;
- allele harmonisation;
- IVW, MR-Egger, weighted median, weighted mode, MR-RAPS and MR-PRESSO;
- Bayesian colocalisation using coloc.abf;
- pQTL/eQTL/mQTL/sQTL workflows;
- mediation MR, multivariable MR, multi-exposure MR, multi-outcome MR, bidirectional MR and Phe-MR;
- drug-target prioritisation;
- grounded interpretation, over-claim auditing and STROBE-MR-style reporting checks;
- manuscript-level reproducibility bundles, result tables, figures and clean release packages.

Important boundary: demo fallback output, mock data and fixed-seed synthetic examples are for software demonstration and testing only. Manuscript-level biological claims must use OpenGWAS data, authorised local QTL data or frozen real harmonised inputs.

---

## 2. Repository Layout

Repository root:

```text
R:\project\Mendelian_randomization
```

Key paths:

| Path | Purpose |
|---|---|
| `mr_platform/` | Python package, web frontend, benchmark scripts and main outputs |
| `mr_platform/src/mr_analysis_mcp/` | MCP server, HTTP bridge, data layer and analysis engine |
| `mr_platform/src/mr_analysis_mcp/engine/` | MR, coloc, mediation, grounding and R bridge modules |
| `mr_platform/src/mr_analysis_mcp/data/` | OpenGWAS client, GWAS cache, harmonisation, QTL schema and source adapters |
| `mr_platform/web/` | React/Vite web frontend |
| `mr_platform/benchmark/scripts/` | Manuscript and review-response experiment scripts |
| `mr_platform/benchmark/datasets/` | Curated gene-disease pair definitions |
| `mr_platform/benchmark/results/` | Benchmark intermediates and frozen inputs |
| `mr_platform/results/tables/` | Manuscript result tables |
| `mr_platform/results/figures/` | Manuscript figures |
| `mr_platform/data/external_pqtl/` | pQTL access manifests, authorised downloads and local intermediates |
| `manuscript/` | Manuscript Markdown and Word files |
| `docs/` | Project documentation, data-access notes, review-update tracker and user manuals |
| `reproducibility/` | Paper experiment manifest and one-command reproduction runner |
| `release/causal-mcp-paper-release-2026-06-29/` | Clean release package |

---

## 3. Installation

### 3.1 Requirements

Recommended environment:

- Python 3.10 or newer;
- Node.js 24 or a compatible version;
- PowerShell on Windows;
- Git;
- optional: R 4.0+ for R reference checks;
- optional: plink2 or an LD reference panel for stricter LD clumping.

### 3.2 Install the Python Backend

From the repository root:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -e ".[dev,benchmark]"
```

Without a virtual environment:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
pip install -e ".[dev,benchmark]"
```

### 3.3 Install the Web Frontend

```powershell
cd R:\project\Mendelian_randomization\mr_platform\web
npm ci
npm run build
```

Development server:

```powershell
npm run dev
```

### 3.4 Optional R Support

Set `CAUSALMCP_RSCRIPT` if Rscript is not on `PATH`:

```powershell
$env:CAUSALMCP_RSCRIPT="D:\ProgramData\R-4.6.0\bin\Rscript.exe"
```

If R is unavailable, Causal-MCP uses Python fallbacks where available and reports R-only benchmarks as skipped or unavailable.

---

## 4. Credentials and Data Access

### 4.1 OpenGWAS JWT

Real GWAS retrieval requires an OpenGWAS JWT.

Steps:

1. Visit `https://api.opengwas.io/profile`;
2. sign in or register;
3. generate a JWT;
4. set the token in the shell:

```powershell
$env:OPENGWAS_JWT="your-opengwas-token"
```

Alternatively, place it in a git-ignored token file at the repository root, for example:

```text
openGWAS_Token.txt
```

Security rules:

- never commit token files;
- never paste tokens into code, logs, manuscripts or release archives;
- refresh the token when it expires;
- scripts should report authentication status and record counts, not token content.

### 4.2 Synapse Token for UKB-PPP pQTL

UKB-PPP pQTL files are hosted on Synapse and require download permission. If a local token file is available:

```text
synapase_token.txt
```

use it only through an environment variable:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
$env:SYNAPSE_AUTH_TOKEN=(Get-Content -Raw '..\synapase_token.txt').Trim()
python benchmark/scripts/download_pqtl_data.py --source ukb-ppp --genes PCSK9 IL6R --analysis "European discovery"
Remove-Item Env:SYNAPSE_AUTH_TOKEN -ErrorAction SilentlyContinue
```

The current project uses the spelling `synapase_token.txt`. The file is git-ignored and excluded from the release package.

### 4.3 Custom GWAS Data (Your Own Summary Statistics)

You can import your own GWAS summary statistics without any code changes. Save your data as a Parquet file with the standard columns and place it under `data/gwas_db/` — Causal-MCP discovers and loads it on the next call.

Required columns: `rsid`, `chr`, `position`, `ea`, `oa`, `beta`, `se`, `p`. Recommended: `eaf`, `n`.

```python
import pandas as pd
df = pd.read_csv("my_gwas.csv")
# ... rename columns to match the schema ...
df.to_parquet("data/gwas_db/my-gwas-id.parquet", index=False)
```

For a complete walkthrough with examples, see: **[Custom GWAS Import Guide](mr_platform/docs/custom_gwas_import_guide.md)**.

### 4.4 deCODE Data

deCODE summary statistics should be obtained through the official data portal:

- `https://www.decode.com/summarydata/`
- 2021 proteomics form: `https://download.decode.is/form/folder/proteomics`
- 2023 large-scale plasma proteomics form: `https://download.decode.com/form/largescaleplasma-2023`

Causal-MCP does not bypass official forms or reCAPTCHA. Download permitted files through the official portal and then analyse them locally with the generic pQTL template.

---

## 5. Starting the System

### 5.1 MCP Server

For MCP clients:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
mr-analysis-mcp
```

Fallback module entry point:

```powershell
python -m mr_analysis_mcp.server
```

### 5.2 HTTP Bridge

The web app needs the HTTP bridge to call the Python backend:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
causal-mcp-http --host 127.0.0.1 --port 8765
```

### 5.3 Web Frontend

In another terminal:

```powershell
cd R:\project\Mendelian_randomization\mr_platform\web
npm run dev
```

Open the local URL printed by Vite, commonly:

```text
http://localhost:3000
http://localhost:5173
```

### 5.4 Development Startup Script

```powershell
cd R:\project\Mendelian_randomization\mr_platform
.\scripts\start_v2_dev.ps1
```

---

## 6. Data Modes

Causal-MCP labels the active data mode in the web banner and tool outputs.

| Mode | Meaning | Manuscript use |
|---|---|---|
| Real MCP data mode | Backend is reachable; OpenGWAS or local data can be used | Yes, if source IDs and parameters are recorded |
| Demo fallback mode | The web app cannot reach the backend and uses mock/demo data | No, demonstration only |
| Offline benchmark mode | Fixed seeds and frozen inputs are used | Yes for reproducibility and simulation claims |
| Licensed local QTL mode | Authorised local pQTL/eQTL files are used | Yes, but raw and controlled derivative files must not be redistributed |

Always distinguish real data, frozen benchmark data, simulation data and demo data in manuscripts.

---

## 7. Web UI Workflow

### 7.1 Study Design

In the web interface:

1. enter the study question, such as `BMI -> coronary heart disease`;
2. search exposure GWAS datasets;
3. search outcome GWAS datasets;
4. choose datasets;
5. review the recommended method set;
6. create the analysis session.

Record:

- GWAS ID;
- trait name;
- sample size;
- ancestry;
- publication year;
- PMID;
- whether the source was live OpenGWAS data or local cache.

### 7.2 Instrument Selection

Default process:

1. p-value filtering, usually `p < 5e-8`;
2. LD clumping;
3. F-statistic filtering, usually F > 10;
4. optional Steiger filtering;
5. record retained and removed SNP counts at every stage.

Pay special attention to:

- whether clumping used a reference panel or distance fallback;
- how palindromic SNPs were handled;
- how many SNPs were absent from the outcome;
- harmonisation actions: matched, flipped, ambiguous and incompatible.

### 7.3 MR Analysis

Supported estimators include:

- IVW fixed effects;
- IVW multiplicative random effects;
- Wald ratio;
- MR-Egger;
- weighted median;
- weighted mode;
- maximum likelihood;
- MR-RAPS.

For multi-SNP analyses, IVW is usually the primary estimate. If heterogeneity is substantial, random-effects or robust estimates should be highlighted.

### 7.4 Sensitivity Analysis

Check at minimum:

- Cochran Q;
- I2;
- MR-Egger intercept;
- MR-PRESSO global test;
- leave-one-out;
- single-SNP Wald ratios;
- direction consistency across methods;
- weak instruments.

### 7.5 Advanced Analysis

Advanced workflows include:

- bidirectional MR;
- Phe-MR;
- drug-target MR;
- multivariable MR;
- multi-exposure MR;
- multi-outcome MR;
- mediation MR;
- colocalisation.

Drug-target conclusions should report:

- cis instruments;
- MR estimates;
- coloc PP.H4;
- pleiotropy and heterogeneity checks;
- druggability annotation;
- safety or Phe-MR scan;
- limitations.

### 7.6 Report Export

Causal-MCP can export:

- Markdown reports;
- JSON results;
- Python reproduction scripts;
- R reproduction scripts;
- STROBE-MR-style checklist information.

Human review is still required before manuscript use. Check whether the interpretation overstates causality, omits limitations, or treats demo/synthetic results as real evidence.

---

## 8. MCP Tool Reference

The MCP server exposes 23 tools.

| Category | Tool | Purpose |
|---|---|---|
| Data | `search_gwas` | Search GWAS datasets |
| Data | `fetch_gwas` | Fetch GWAS summary statistics |
| Data | `search_qtl` | Search local QTL features |
| Data | `fetch_qtl` | Load local QTL data |
| Processing | `harmonise_data` | Harmonise exposure/outcome alleles |
| IV selection | `select_instruments` | p-value filtering, LD clumping, F-statistics and Steiger filtering |
| MR | `run_mr` | Run core MR estimators |
| MR | `sensitivity_analysis` | Heterogeneity, pleiotropy, leave-one-out and MR-PRESSO |
| Advanced | `run_colocalization` | coloc.abf colocalisation |
| Advanced | `run_qtl_mr` | QTL-to-outcome MR |
| Advanced | `mediation_mr` | Two-step or chained mediation MR |
| Advanced | `multi_exposure_mr` | Multiple exposures to one outcome |
| Advanced | `multi_outcome_mr` | One exposure to multiple outcomes |
| Advanced | `multivariable_mr` | Multivariable MR |
| Advanced | `bidirectional_mr` | Forward and reverse MR |
| Advanced | `phenome_wide_mr` | Phenome-wide scan |
| Advanced | `drug_target_mr` | Drug-target MR and prioritisation |
| Methods | `recommend_methods` | Recommend MR methods from data features |
| Session | `create_session` | Create analysis session |
| Session | `get_session_summary` | Retrieve session summary |
| Session | `export_session` | Export JSON/R/Python artifacts |
| Reporting | `generate_report` | Generate STROBE-MR-style report |
| Reporting | `interpret_results` | Grounded interpretation and over-claim audit |

---

## 9. Command-Line MR Workflow

Set the OpenGWAS token:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
$env:OPENGWAS_JWT=(Get-Content -Raw '..\openGWAS_Token.txt').Trim()
```

Check OpenGWAS:

```powershell
python benchmark/scripts/check_opengwas.py
```

Run a small demo batch:

```powershell
python benchmark/scripts/run_batch_pairs.py --mode demo --limit 5 --out benchmark/results/smoke_batch_pairs
python benchmark/scripts/summarize_batch_results.py --in benchmark/results/smoke_batch_pairs --out benchmark/results/smoke_real_world_validation_summary.csv
```

Run the real batch workflow:

```powershell
python benchmark/scripts/run_batch_pairs.py --mode auto
python benchmark/scripts/summarize_batch_results.py
python benchmark/scripts/plot_batch_results.py
python benchmark/scripts/diagnose_positive_controls.py
```

---

## 10. Real UKB-PPP pQTL plus OpenGWAS CHD Workflow

### 10.1 Write the pQTL Access Manifest

```powershell
cd R:\project\Mendelian_randomization\mr_platform
python benchmark/scripts/download_pqtl_data.py --manifest-only
```

Output:

```text
data/external_pqtl/pqtl_download_manifest.csv
```

### 10.2 Download Authorised PCSK9 and IL6R Files

```powershell
$env:SYNAPSE_AUTH_TOKEN=(Get-Content -Raw '..\synapase_token.txt').Trim()
python benchmark/scripts/download_pqtl_data.py --source ukb-ppp --genes PCSK9 IL6R --analysis "European discovery"
Remove-Item Env:SYNAPSE_AUTH_TOKEN -ErrorAction SilentlyContinue
```

Local raw files:

```text
mr_platform/data/external_pqtl/ukb_ppp/PCSK9_Q8NBP7_OID20235_v1_Cardiometabolic.tar
mr_platform/data/external_pqtl/ukb_ppp/IL6R_P08887_OID20385_v1_Cardiometabolic.tar
```

These files are excluded from git and the release package.

### 10.3 Extract cis-pQTL Files

```powershell
python benchmark/scripts/extract_ukbppp_cis_pqtl.py --gene PCSK9
python benchmark/scripts/extract_ukbppp_cis_pqtl.py --gene IL6R
```

Aggregate summaries:

```text
mr_platform/results/tables/pcsk9_ukbppp_pqtl_extraction_summary.csv
mr_platform/results/tables/il6r_ukbppp_pqtl_extraction_summary.csv
```

Processed pQTL files are written under:

```text
mr_platform/data/external_pqtl/processed/
```

This directory is excluded from the release.

### 10.4 Run Real MR and Colocalisation

```powershell
$env:OPENGWAS_JWT=(Get-Content -Raw '..\openGWAS_Token.txt').Trim()
python benchmark/scripts/run_ukbppp_opengwas_mr_coloc.py --genes PCSK9 IL6R --outcome-id ieu-a-7
Remove-Item Env:OPENGWAS_JWT -ErrorAction SilentlyContinue
```

Aggregate outputs:

```text
mr_platform/results/tables/ukbppp_opengwas_pqtl_mr_coloc_results.csv
mr_platform/results/tables/ukbppp_opengwas_pqtl_mr_methods.csv
```

Current results:

| Gene | Outcome | Harmonised IVs | Coloc variants | Primary MR beta | Primary OR | P | PP.H4 |
|---|---|---:|---:|---:|---:|---:|---:|
| PCSK9 | CHD (`ieu-a-7`) | 2 | 6,755 | 0.197 | 1.218 | 4.27e-7 | 0.823 |
| IL6R | CHD (`ieu-a-7`) | 4 | 3,713 | -0.060 | 0.941 | 3.85e-3 | 0.611 |

Interpretation:

- PCSK9 has PP.H4 > 0.8, supporting a shared signal in this run, but still requires sensitivity analyses and alternative CAD/CHD outcomes for stronger claims.
- IL6R has PP.H4 around 0.61, which is suggestive/moderate rather than definitive.
- These results should be described as genetic evidence or target-prioritisation evidence, not as clinical efficacy.

---

## 11. Reproducing Manuscript Experiments

The main runner is:

```text
reproducibility/run_paper_experiments.py
```

### 11.1 Smoke Profile

```powershell
cd R:\project\Mendelian_randomization
python reproducibility/run_paper_experiments.py --profile smoke
```

### 11.2 Offline Profile

Fixed-seed, network-free analyses:

```powershell
python reproducibility/run_paper_experiments.py --profile offline
```

### 11.3 Evidence Profile

Reviewer-driven evidence additions:

```powershell
python reproducibility/run_paper_experiments.py --profile evidence
```

This includes:

- platform comparison;
- instrument retention audit;
- coloc formula validation;
- blinded expert review pack.

### 11.4 Quality Profile

```powershell
python reproducibility/run_paper_experiments.py --profile quality
```

This runs:

- pytest;
- ruff;
- JSON validation;
- npm ci;
- npm audit;
- npm build.

### 11.5 Real Profile

Requires OpenGWAS authentication:

```powershell
$env:OPENGWAS_JWT=(Get-Content -Raw 'openGWAS_Token.txt').Trim()
python reproducibility/run_paper_experiments.py --profile real
```

If processed UKB-PPP pQTL files are available locally, the real profile also runs the UKB-PPP/OpenGWAS pQTL MR/coloc script. Otherwise it skips that licensed-data step.

---

## 12. Interpreting Outputs

### 12.1 MR Results

| Field | Meaning |
|---|---|
| `beta` | Change in outcome per genetically predicted exposure unit |
| `OR` | `exp(beta)` for binary outcomes |
| `pval` | Statistical evidence, not proof of causality |
| `n_snp` | Number of instruments |
| `mean_f_statistic` | Instrument strength, usually should exceed 10 |
| `heterogeneity_i2` | Cross-instrument heterogeneity |
| `egger_intercept_pval` | Evidence related to directional pleiotropy |

### 12.2 Colocalisation

| PP.H4 | Interpretation |
|---:|---|
| >= 0.8 | Strong support for colocalisation |
| 0.5-0.8 | Suggestive support |
| < 0.5 | Insufficient support |
| high PP.H3 | Distinct causal variants may explain the two traits |

Recommended wording:

- acceptable: genetically supported target evidence;
- acceptable: prioritisation evidence;
- cautious: consistent with a shared locus signal;
- avoid: proof of drug efficacy;
- avoid: direct clinical recommendation;
- always discuss ancestry, sample overlap, pleiotropy and LD confounding.

### 12.3 Grounded Interpretation

Check:

- grounded fraction;
- overclaim flag;
- STROBE-MR checklist;
- missing limitations;
- whether causal language is supported by evidence.

Automatic interpretation should be treated as a draft for expert review.

---

## 13. Release Package and Data Boundaries

Release folder:

```text
release/causal-mcp-paper-release-2026-06-29/
```

Included:

- manuscript Markdown and Word files;
- documentation;
- reproducibility runner;
- source code;
- tests;
- benchmark scripts;
- tables and figures;
- pQTL access manifest;
- aggregate pQTL MR/coloc results.

Excluded:

- `.git/`;
- `.venv/`;
- `node_modules/`;
- `web/dist/`;
- `__pycache__/`;
- `.pytest_cache/`;
- `.ruff_cache/`;
- `*_Token.txt`;
- `synapase_token.txt`;
- UKB-PPP tar files;
- extracted or harmonised variant-level pQTL files under `data/external_pqtl/processed/`;
- OpenGWAS regional extracts;
- Office lock files.

Check ignored credentials:

```powershell
git check-ignore openGWAS_Token.txt synapase_token.txt
```

---

## 14. Pre-Submission Checklist

### 14.1 Methods

- GWAS ID, trait, sample size, ancestry and year are recorded;
- exposure and outcome units are clear;
- instrument threshold is documented;
- LD clumping method is documented;
- F-statistics are reported;
- harmonisation rules are documented;
- palindromic SNP handling is documented;
- primary and robust MR methods are reported;
- heterogeneity and pleiotropy checks are reported;
- leave-one-out or single-SNP analyses are available;
- cis-QTL claims include colocalisation;
- exploratory versus confirmatory status is clear;
- data-use boundaries are stated.

### 14.2 Wording

- Do not turn genetic evidence into clinical efficacy.
- Do not treat demo or synthetic output as real biological evidence.
- Do not hide skipped pairs.
- Do not omit failed-analysis explanations.
- Use suggestive or moderate language for PP.H4 between 0.5 and 0.8.
- State that a single outcome dataset requires external validation.
- State that the current LLM interpretation audit is template-based/internal unless expert review has been completed.

### 14.3 Reproducibility

- Every result table is script-generated.
- Global seed is `20260615`.
- `run_metadata.json` is current.
- `reproducibility/paper_experiments_manifest.yml` maps each experiment.
- Release package contains no tokens or controlled data.
- Manuscript-referenced tables and figures exist.
- Word manuscript is regenerated from Markdown.

---

## 15. Troubleshooting

| Symptom | Likely cause | Action |
|---|---|---|
| OpenGWAS 401 | Expired or invalid JWT | Generate a new JWT and set `OPENGWAS_JWT` |
| OpenGWAS disconnect | API temporarily closed a large request | Retry with smaller batches or use the retry-enabled script |
| Web app shows demo fallback | HTTP bridge is not running | Start `causal-mcp-http` |
| npm build fails | Node or dependency drift | Use `npm ci` and confirm Node version |
| R benchmark skipped | Rscript or R packages unavailable | Set `CAUSALMCP_RSCRIPT` and install packages |
| pQTL download returns 403 | Synapse token lacks download permission | Check Synapse project access |
| pQTL files cannot be released | UKB-PPP/deCODE data are controlled | Release only scripts and aggregate outputs |
| Low coloc PP.H4 | Distinct causal variants or limited power | Report PP.H3/PP.H4 and add sensitivity checks |
| SNP count differs from TwoSampleMR | Different clumping, proxy or harmonisation settings | Check retention audit and `clumping_method` |
| DOCX images missing | Pandoc was run from the wrong directory | Run pandoc from `manuscript/` |

---

## 16. Suggested Reporting Language

### 16.1 Software Description

```text
MR analyses were performed using Causal-MCP version dated 2026-07-01, with
global random seed 20260615. GWAS summary statistics were retrieved from IEU
OpenGWAS using recorded study identifiers. Instrument selection used genome-wide
significance threshold p < 5e-8, LD clumping, F-statistic filtering and allele
harmonisation with conservative palindromic-SNP handling.
```

### 16.2 pQTL Data Boundary

```text
UKB-PPP pQTL summary statistics were accessed locally under the applicable
data-use terms. Controlled-access raw tar files, extracted pQTL tables and
variant-level harmonised derivatives are not redistributed; only aggregate
MR/coloc result tables and executable scripts are included in the release.
```

---

## 17. Quick Command Index

```powershell
# Backend installation
cd R:\project\Mendelian_randomization\mr_platform
pip install -e ".[dev,benchmark]"

# OpenGWAS check
$env:OPENGWAS_JWT=(Get-Content -Raw '..\openGWAS_Token.txt').Trim()
python benchmark/scripts/check_opengwas.py

# Web
causal-mcp-http --host 127.0.0.1 --port 8765
cd web
npm run dev

# Paper smoke reproduction
cd R:\project\Mendelian_randomization
python reproducibility/run_paper_experiments.py --profile smoke

# Reviewer evidence profile
python reproducibility/run_paper_experiments.py --profile evidence

# UKB-PPP pQTL download, extraction and real MR/coloc
cd mr_platform
$env:SYNAPSE_AUTH_TOKEN=(Get-Content -Raw '..\synapase_token.txt').Trim()
python benchmark/scripts/download_pqtl_data.py --source ukb-ppp --genes PCSK9 IL6R --analysis "European discovery"
Remove-Item Env:SYNAPSE_AUTH_TOKEN -ErrorAction SilentlyContinue
python benchmark/scripts/extract_ukbppp_cis_pqtl.py --gene PCSK9
python benchmark/scripts/extract_ukbppp_cis_pqtl.py --gene IL6R
$env:OPENGWAS_JWT=(Get-Content -Raw '..\openGWAS_Token.txt').Trim()
python benchmark/scripts/run_ukbppp_opengwas_mr_coloc.py --genes PCSK9 IL6R --outcome-id ieu-a-7
Remove-Item Env:OPENGWAS_JWT -ErrorAction SilentlyContinue
```

