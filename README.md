# Causal-MCP

Causal-MCP is a reproducible workflow for Mendelian randomization (MR),
QTL colocalization, and related sensitivity analyses. It keeps the inputs,
analysis settings, intermediate diagnostics, and report claims together so
that a result can be reviewed and rerun.

This repository accompanies the Causal-MCP study. It contains the analysis
service, web client, benchmark scripts, frozen inputs, result tables, and
figure-generation code.

## Repository

- `mr_platform/` — Python analysis service, web client, tests, and benchmark
  scripts.
- `docs/` — installation, data-access, and reproducible-case documentation.
- `reproducibility/` — manifests and scripts used to rerun the paper analyses.
- `manuscript/` — manuscript versions included with the release.
- `release/` — the archived paper-release package.

## Quick start

```bash
cd mr_platform
python -m venv .venv

# Linux/macOS
source .venv/bin/activate

# Windows PowerShell
# .\.venv\Scripts\Activate.ps1

pip install -e .
pytest -q
```

The browser client can be started separately:

```bash
cd mr_platform/web
npm install
npm run dev
```

The public deployment is available at [mr.deeptools.top](https://mr.deeptools.top).
The hosted site is an access layer for the documented analysis service; it is
not a replacement for the fixed scripts and inputs used in the study.

## Data and external services

The repository includes a compact local GWAS database and frozen harmonized
inputs for offline development and selected examples. Other analyses require
live OpenGWAS access and a personal JWT. UKB-PPP pQTL data are controlled
access and are not redistributed here; the repository records the relevant
access information and expected input structure.

Results produced by the demonstration fallback mode must not be used as
evidence in a manuscript. For scientific reporting, record the dataset
identifiers, data-access date, instrument settings, harmonization decisions,
diagnostics, and software versions.

## Reproducibility

Start with [`reproducibility/README.md`](reproducibility/README.md) and the
release manifest. The main analysis scripts are under
`mr_platform/benchmark/scripts/`. Comparisons with R implementations require
the corresponding R packages and a compatible R environment.

## AI-assisted tools

The authors used generative-AI-assisted tools during preparation for limited
language drafting, document formatting, and code review. The authors reviewed
the scientific interpretation, analytical results, figures, and final text and
remain responsible for the contents of this repository. The figures were not
created or altered with an image-generation tool.

## Citation and license

See [`CITATION.cff`](CITATION.cff), [`LICENSE`](LICENSE), and the Zenodo
release record for citation and archival information.
