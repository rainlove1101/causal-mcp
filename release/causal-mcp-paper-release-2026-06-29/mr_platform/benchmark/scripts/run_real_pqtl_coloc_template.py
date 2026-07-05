#!/usr/bin/env python
"""Run real cis-pQTL drug-target MR/coloc from user-provided local files.

This template replaces the synthetic PCSK9 exemplar when deCODE, UKB-PPP or
another licensed pQTL file is available locally. Inputs must already be scoped
to the target cis region and aligned to a common genome build.

Required columns for both files:
    rsid, ea, oa, beta, se, pval

Optional columns:
    eaf, chr, pos

Usage from mr_platform/:
    python benchmark/scripts/run_real_pqtl_coloc_template.py ^
        --gene PCSK9 ^
        --pqtl data/local/pcsk9_pqtl.csv ^
        --outcome data/local/chd_locus.csv
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from mr_analysis_mcp.data.harmonise import harmonise_alleles, extract_harmonised_arrays  # noqa: E402
from mr_analysis_mcp.engine.coloc import coloc_abf  # noqa: E402
from mr_analysis_mcp.engine.mr_methods import MRInput, ivw_random_effects, mr_egger, weighted_median  # noqa: E402


TABLES = ROOT / "results" / "tables"


def read_stats(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    required = {"rsid", "ea", "oa", "beta", "se", "pval"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"{path} is missing required columns: {sorted(missing)}")
    return df


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gene", required=True)
    parser.add_argument("--pqtl", type=Path, required=True)
    parser.add_argument("--outcome", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=TABLES / "real_pqtl_coloc_results.csv")
    args = parser.parse_args()

    pqtl = read_stats(args.pqtl)
    outcome = read_stats(args.outcome)
    harm = harmonise_alleles(pqtl, outcome)
    arrays = extract_harmonised_arrays(harm)
    if len(arrays["snp_ids"]) < 2:
        raise SystemExit("At least two harmonised variants are required for coloc.")

    mr_input = MRInput(
        beta_exposure=arrays["beta_exposure"],
        se_exposure=arrays["se_exposure"],
        beta_outcome=arrays["beta_outcome"],
        se_outcome=arrays["se_outcome"],
        snp_ids=arrays["snp_ids"],
    )
    ivw = ivw_random_effects(mr_input)
    egger = mr_egger(mr_input)
    median = weighted_median(mr_input, seed=20260615)
    coloc = coloc_abf(
        beta1=arrays["beta_exposure"],
        se1=arrays["se_exposure"],
        beta2=arrays["beta_outcome"],
        se2=arrays["se_outcome"],
        snp_ids=arrays["snp_ids"],
    )

    row = {
        "gene": args.gene,
        "pqtl_file": str(args.pqtl),
        "outcome_file": str(args.outcome),
        "n_harmonised": len(arrays["snp_ids"]),
        "n_removed": harm["n_removed"],
        "ivw_beta": ivw.beta,
        "ivw_se": ivw.se,
        "ivw_pval": ivw.pval,
        "egger_beta": egger.beta,
        "egger_se": egger.se,
        "egger_pval": egger.pval,
        "weighted_median_beta": median.beta,
        "weighted_median_se": median.se,
        "weighted_median_pval": median.pval,
        "coloc_pp_h3": coloc.pp_h3,
        "coloc_pp_h4": coloc.pp_h4,
        "best_snp": coloc.best_snp,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([row]).to_csv(args.out, index=False)
    print(f"Wrote {args.out}")
    print(pd.DataFrame([row]).to_string(index=False))


if __name__ == "__main__":
    main()
