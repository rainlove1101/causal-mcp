# Causal-MCP Project Documentation Record

Version 0.6, manuscript-engineering state updated on 2026-07-02  
Repository: `R:\project\Mendelian_randomization`  
Core package: `mr_platform/`  
Related documents: `plan_v3.md`, `CODE_EXECUTION_PLAN.md`, `proposal_v2.md`, `docs/MCP_CLIENT_INSTALLATION_GUIDE.md`

This document is the engineering and research record for Causal-MCP. It summarizes what the system contains, how each result can be reproduced, and which evidence artifacts support the current manuscript.

## 1. One-sentence Positioning

Causal-MCP wraps Mendelian randomization, sensitivity analysis, colocalisation, multi-omics QTL causal analysis, batch drug-target prioritisation and STROBE-MR-style reporting into an MCP-compatible toolchain with auditable grounded interpretation, making the same analysis callable from an LLM agent, web UI or reproducible script.

## 2. System Architecture

```text
Web UI (React/Vite)  --HTTP-->  http_bridge.py
                                  |
                            MCP server.py
                            23 stdio tools
                                  |
      -------------------------------------------------------------
      | data/        | engine/      | engine/       | engine/     |
      | OpenGWAS     | MR methods   | advanced MR   | grounding   |
      | harmonise    | IV selection | coloc/QTL     | audit       |
      -------------------------------------------------------------
                                  |
       Reproducibility layer: configs, fixed seeds, run_metadata,
       frozen inputs, CI, release manifest and reproduction scripts
```

Data provenance is explicit at runtime. Demo mode uses fixed-seed synthetic data and is suitable for tutorials and tests. Real mode uses IEU OpenGWAS and authorised local QTL files. Every user-facing workflow should state which data mode was used.

## 3. Engine Modules

| Module | Purpose | Key capabilities |
|---|---|---|
| `mr_methods.py` | Core MR estimators | IVW fixed/random effects, MR-Egger, weighted median, weighted mode, simple median, maximum likelihood, Wald ratio, Steiger test and heterogeneity tests |
| `iv_selection.py` | Instrument selection | p-value filtering, LD clumping backend injection, F-statistics, Steiger filtering and traceable removal reasons |
| `advanced_mr.py` | Advanced causal designs | multivariable MR, bidirectional MR, phenome-wide MR and drug-target prioritisation |
| `coloc.py` | Bayesian colocalisation | pure-Python coloc.abf implementation with PP.H0-PP.H4 |
| `mr_presso.py` | Pleiotropy outlier analysis | R `MRPRESSO` bridge with Python fallback |
| `mr_raps.py` | Weak-instrument robustness | R `mr.raps` bridge with Python robust-profile-score fallback |
| `mediation.py` | Mediation MR | two-step delta-method mediation and chained mediation |
| `grounding.py` | Auditable interpretation | claim construction, confidence scoring, over-claim detection and STROBE-MR compliance checks |
| `r_bridge.py` | R interoperability | Rscript discovery, data marshaling and graceful degradation |

The data layer includes `opengwas_client.py` for IEU OpenGWAS API v4 access, `gwas_data.py` for the built-in catalog/cache, `harmonise.py` for strand-aware allele alignment, `qtl_schema.py` for a unified QTL schema and `qtl_sources.py` for deCODE, UKB-PPP, GTEx, eQTLGen and GoDMC file adapters.

## 4. MCP Tool Surface

Causal-MCP exposes 23 tools:

- Data access: `search_gwas`, `fetch_gwas`, `search_qtl`, `fetch_qtl`
- Core analysis: `harmonise_data`, `select_instruments`, `run_mr`, `sensitivity_analysis`
- Advanced analysis: `run_colocalization`, `run_qtl_mr`, `mediation_mr`, `multi_exposure_mr`, `multi_outcome_mr`, `multivariable_mr`, `bidirectional_mr`, `phenome_wide_mr`, `drug_target_mr`
- Method guidance: `recommend_methods`
- Sessions and outputs: `create_session`, `get_session_summary`, `export_session`, `generate_report`, `interpret_results`

The same tool definitions are available to LLM agents, command-line workflows and the web interface, which is the main interoperability claim of the project.

## 5. Reproducibility System

- Configuration files: `configs/default.yaml`, `configs/benchmark.yaml`, `configs/real_data.yaml`
- Global seed: `20260615`
- Metadata: `mr_platform/run_metadata.json`
- CI: Python 3.10-3.12 backend matrix, Node.js 24 frontend build/audit checks, `ruff check src tests`
- Token safety: OpenGWAS and Synapse credentials are read from environment variables or git-ignored token files and are not written to outputs.
- Test status at the current manuscript state: 110 backend tests were reported as passing in the project record when R was available.

## 6. Current Evidence Summary

### 6.1 Numerical Agreement with R

On 16 frozen real exposure-outcome pairs, Causal-MCP was compared against the MendelianRandomization R package on identical harmonised inputs.

| Method | beta Pearson r | Direction concordance | Significance concordance |
|---|---:|---:|---:|
| IVW | 1.000 | 100% | 87.5% |
| Weighted median | 0.999 | 93.8% | 87.5% |
| MR-Egger | 1.000 | 100% | 93.8% |

MR-PRESSO and MR-RAPS were additionally cross-checked against their R reference implementations on planted-outlier and weak-instrument scenarios.

For upstream harmonisation, a new live OpenGWAS comparison against TwoSampleMR was run on 16 attempted exposure-outcome pairs. Twelve completed end-to-end; two high-instrument pairs were skipped by a tractability guard and two OpenGWAS calls returned transient timeout/502 errors. Among completed pairs, Causal-MCP and TwoSampleMR retained 529 and 534 harmonised SNPs respectively, mean harmonised-set Jaccard was 0.979, and common outcome-beta sign concordance was 100%.

### 6.2 Simulation Evidence

Seven simulation scenarios with 1,000 replicates each support the expected statistical behaviour:

- null type-I error: IVW 0.049, MR-RAPS 0.033, MR-Egger 0.054 and weighted median 0.075;
- weak instruments: MR-RAPS reduced bias from 0.117 for IVW to 0.014;
- directional pleiotropy: MR-Egger intercept and MR-PRESSO global tests showed high sensitivity in the planted scenarios;
- empirical FDR: MR-RAPS 0.032 and IVW 0.047 for the null-versus-true-effect simulation.

### 6.3 Real-data Batch

The curated batch contains 56 gene/risk-factor-disease pairs. Of these, 21 were directly analysable through OpenGWAS in the current run. The evaluable set recovered 92% of expected effect directions. Examples include LDL-C to CHD, BMI to CHD and BMI to type 2 diabetes.

Skipped pairs were primarily pQTL or eQTL analyses that require external controlled-access files or datasets not available directly from OpenGWAS.

### 6.4 Cross-ancestry and Multivariable Evidence

The current cross-ancestry chain focuses on LDL-C to coronary artery disease in European and East Asian data. Direction was concordant across ancestries, while lead-variant transferability was low, consistent with expected ancestry-specific LD and GWAS architecture.

The multivariable lipid analysis conditions LDL-C, HDL-C and triglycerides jointly and is used as a reproducible demonstration of the MVMR engine.

### 6.5 Grounded Interpretation

The current interpretation-safety evidence is a template-based internal audit, not a definitive live-LLM safety proof. In 100 cases, grounded output preserved factual accuracy while reducing over-claiming relative to a deliberately unconstrained narrative control and improving STROBE-MR compliance. Independent expert review and live-LLM evaluation remain required for a stronger claim.

### 6.6 Target Prioritisation and Case Studies

The target-prioritisation score integrates MR strength, method consistency, colocalisation, instrument strength, cross-ancestry support, phenome-wide safety and druggability. LDL-C to CHD and smoking to lung cancer are high-priority positive-control examples. The LDL-C to CHD case study is intentionally phrased as genetically supported evidence, not clinical proof.

The real UKB-PPP/OpenGWAS pQTL case has now been stress-tested. For PCSK9 and IL6R, coloc prior sensitivity over p12 values from 1e-6 to 1e-4 and prior-SD grids produced PP.H4 ranges of 0.222-0.984 for PCSK9 and 0.135-0.940 for IL6R, with medians matching the default analysis (0.823 and 0.611). Instrument sensitivity across p-value thresholds (5e-8, 1e-10, 1e-20) and distance-pruning windows (100, 250, 500, 1000 kb) preserved the MR direction for all tested PCSK9 and IL6R settings. Regional pQTL/outcome plots are available under `mr_platform/results/figures/`.

## 7. Reproduction Commands

```bash
cd mr_platform
python -m pip install -e ".[dev,benchmark]"
pytest -q
ruff check src tests
cd web && npm ci && npm audit --audit-level=moderate && npm run build
```

Real-data and manuscript pipelines:

```bash
cd mr_platform
python benchmark/scripts/check_opengwas.py
python benchmark/scripts/run_batch_pairs.py --mode real --max-workers 4
python benchmark/scripts/summarize_batch_results.py
python benchmark/scripts/run_simulations.py
python benchmark/scripts/run_method_consistency.py --limit 20
Rscript benchmark/scripts/r/run_r_tools.R benchmark/results/frozen_inputs
python benchmark/scripts/compare_consistency.py
python benchmark/scripts/run_twosamplemr_snp_match.py --limit 16
python benchmark/scripts/run_llm_eval.py
python benchmark/scripts/run_target_prioritization.py
python benchmark/scripts/run_pqtl_sensitivity.py --genes PCSK9 IL6R
python benchmark/scripts/generate_case_study.py
```

One-command reproduction profiles:

```powershell
python reproducibility/run_paper_experiments.py --profile smoke
python reproducibility/run_paper_experiments.py --profile evidence
```

## 8. Artifact Map

| Artifact type | Path |
|---|---|
| Result tables | `mr_platform/results/tables/` |
| Manuscript figures | `mr_platform/results/figures/` and `mr_platform/results/figures/paper_figures/` |
| Benchmark intermediates | `mr_platform/benchmark/results/` |
| Case studies | `mr_platform/case_studies/` |
| Pair definitions | `mr_platform/benchmark/datasets/gene_disease_pairs.tsv` |
| Client installation guide | `docs/MCP_CLIENT_INSTALLATION_GUIDE.md` |
| Client config templates | `docs/mcp_client_configs/` |
| Reproducible analysis cases | `docs/REPRODUCIBLE_ANALYSIS_CASES.md` |
| pQTL access notes | `docs/PQTL_DATA_ACCESS.md` |
| Release package | `release/causal-mcp-paper-release-2026-06-29/` |

## 9. Known Limitations and Pending Work

- The real pQTL/eQTL evidence depends on controlled local downloads from UKB-PPP, deCODE, GTEx or related sources.
- Current interpretation-safety results are template-based and require independent expert scoring plus live-LLM evaluation.
- The platform comparison is source-traceable but qualitative, not a timed usability benchmark.
- Direct validation against the R `coloc` package remains pending because the package is not installed locally.
- The new TwoSampleMR SNP-retention comparison covers live harmonisation on matched inputs, but not a complete timed user-workflow comparison against MR-Base/TwoSampleMR.
- Web advanced-analysis screens include some demonstration interactions; manuscript claims should rely on scripts and result tables.

## 10. Version Milestones

- v1: core MR engine and web MVP.
- v2: publishable proposal and study positioning.
- v3: LD clumping, coloc, grounded interpretation, R bridge, PRESSO/RAPS, real-data batch, cross-ancestry analysis, QTL tools, LLM evaluation and target case studies.
- v3 manuscript-engineering state: production frontend build, npm audit cleanup, CI coverage, ruff gating, data-layer tests, MCP/HTTP smoke tests and a clean release package.
- v3.4 English documentation update: all materials under `docs/` are converted to English, with updated client-installation and reproducible-case documentation.
