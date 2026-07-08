# Causal-MCP

Reproducible Mendelian randomization and QTL colocalization platform.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21259851.svg)](https://doi.org/10.5281/zenodo.21259851)

## Quick Start

```bash
cd mr_platform
pip install -e .
python -m pytest -q
```

## Key Scripts

| Script | Purpose |
|---|---|
| `benchmark/scripts/run_method_consistency.py` | Estimator agreement vs MendelianRandomization |
| `benchmark/scripts/run_twosamplemr_snp_match.py` | TwoSampleMR SNP retention comparison |
| `benchmark/scripts/run_simulations.py` | 7-scenario × 1000-rep simulations |
| `benchmark/scripts/run_cross_ancestry_extended.py` | Cross-ancestry EUR/EAS analysis |
| `benchmark/scripts/run_mvmr_lipids.py` | Multivariable lipid MR |
| `benchmark/scripts/run_pqtl_sensitivity.py` | PCSK9/IL6R coloc sensitivity |
| `benchmark/scripts/run_target_prioritization.py` | 120-point target scoring |
| `benchmark/scripts/make_paper_figures.py` | Paper Figures 1-10 |

## Data

- `data/gwas_db/` — 24 real GWAS datasets (offline-capable)
- `results/tables/` — all result tables (CSV)
- `results/figures/paper_figures/` — manuscript figures (PNG+PDF)
- `benchmark/results/frozen_inputs/` — 16 frozen harmonised input pairs

## External Dependencies

- **OpenGWAS JWT** required for real-time GWAS retrieval
- **UKB-PPP data** controlled-access (Synapse IDs in `data/external_pqtl/pqtl_download_manifest.csv`)
- **R + MendelianRandomization/MRPRESSO/mr.raps/TwoSampleMR** for R-dependent benchmarks

## Web Interface

```bash
cd web
npm install
npm run dev
```

A local prototype for development validation; not a deployed public service.
