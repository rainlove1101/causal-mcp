# Causal-MCP Paper Reproducibility Package

Version: 2026-06-29

This directory maps every manuscript experiment to executable code, inputs and expected outputs. Commands are designed to be run from the repository root.

## Quick Start

Install the backend first:

```powershell
cd mr_platform
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -e ".[dev,benchmark]"
```

Run a fast local check:

```powershell
cd ..
python reproducibility/run_paper_experiments.py --profile smoke
```

Run deterministic offline experiments:

```powershell
python reproducibility/run_paper_experiments.py --profile offline
```

Run quality checks:

```powershell
python reproducibility/run_paper_experiments.py --profile quality
```

Run reviewer-driven evidence additions:

```powershell
python reproducibility/run_paper_experiments.py --profile evidence
```

Run real-data experiments:

```powershell
$env:OPENGWAS_JWT="your-token"
python reproducibility/run_paper_experiments.py --profile real
```

## Profiles

| Profile | Network | Expected runtime | Purpose |
|---|---:|---:|---|
| `smoke` | No | minutes | Fast sanity check of tests and a small demo batch |
| `offline` | No | tens of minutes | Reproduce deterministic simulations, LLM evaluation and local summaries |
| `quality` | No | minutes | Run test, lint, JSON and frontend build checks |
| `evidence` | No | minutes | Reproduce reviewer-driven comparison, retention, coloc-reference and expert-pack artifacts |
| `real` | Yes | variable | Re-run OpenGWAS-dependent real-data analyses |
| `all` | Mixed | long | Run smoke, offline, quality and then real if a token is configured |

## Outputs

Primary outputs are written under:

- `mr_platform/benchmark/results/`
- `mr_platform/results/tables/`
- `mr_platform/results/figures/`
- `mr_platform/results/benchmark_50_pairs/`

The global seed is `20260615` and is recorded in `mr_platform/run_metadata.json`.

## Important Boundaries

Demo and smoke outputs are for software verification only. Manuscript claims about real traits should rely on real OpenGWAS/local QTL inputs or frozen real harmonised inputs already released with the package.

R-based comparator steps require R and relevant packages. If R is missing, Causal-MCP degrades gracefully and the quality checks still validate the Python backend.

Real pQTL/coloc drug-target claims require licensed or locally downloaded
summary-statistic files. The project now includes a real UKB-PPP/OpenGWAS
entry point for PCSK9 and IL6R, plus a generic template for other deCODE,
UKB-PPP or equivalent files.

To locate the official UKB-PPP/deCODE PCSK9 and IL6R pQTL files:

```powershell
cd mr_platform
python benchmark/scripts/download_pqtl_data.py --manifest-only
```

To download UKB-PPP files after obtaining Synapse download permission:

```powershell
$env:SYNAPSE_AUTH_TOKEN="your-synapse-token"
python benchmark/scripts/download_pqtl_data.py --source ukb-ppp --genes PCSK9 IL6R --analysis "European discovery"
```

Then extract local cis-pQTL files:

```powershell
python benchmark/scripts/extract_ukbppp_cis_pqtl.py --gene PCSK9
python benchmark/scripts/extract_ukbppp_cis_pqtl.py --gene IL6R
```

The resulting pQTL exposure files are controlled-access derivatives and are
ignored by git/release packaging.

To run the completed UKB-PPP pQTL + OpenGWAS CHD analysis:

```powershell
$env:OPENGWAS_JWT="your-opengwas-token"
python benchmark/scripts/run_ukbppp_opengwas_mr_coloc.py --genes PCSK9 IL6R --outcome-id ieu-a-7
```

Publication-safe aggregate outputs:

- `results/tables/ukbppp_opengwas_pqtl_mr_coloc_results.csv`
- `results/tables/ukbppp_opengwas_pqtl_mr_methods.csv`

Detailed harmonised pQTL/outcome variant files are written under
`data/external_pqtl/processed/` and are excluded from the release package.
