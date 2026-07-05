#!/usr/bin/env python
"""RP-4: Distribution-level validation of Python PRESSO fallback vs R MRPRESSO.

Runs ≥200 simulated datasets per scenario through both Python and R MRPRESSO,
then compares the distributions of global_pval, n_outliers, and corrected_beta.

Usage:
    python benchmark/scripts/validate_presso_vs_r.py [--n-reps 200] [--seed 42]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from mr_analysis_mcp.engine.mr_methods import MRInput              # noqa: E402
from mr_analysis_mcp.engine.mr_presso import run_mr_presso, _python_presso  # noqa: E402
from mr_analysis_mcp.engine.r_bridge import r_available            # noqa: E402

RESULTS_DIR = ROOT / "results" / "tables"
FIGURES_DIR = ROOT / "results" / "figures"


# ---------------------------------------------------------------------------
# Scenario generators (subset relevant for PRESSO)
# ---------------------------------------------------------------------------

def _make_data(scenario: str, rng: np.random.Generator) -> MRInput:
    n_snp = 20
    alpha = np.abs(rng.normal(0.12, 0.02, n_snp)) + 0.03
    se_x = alpha / np.sqrt(80)
    se_y = np.full(n_snp, 0.02)
    beta_true = 0.3

    if scenario == "null_no_pleiotropy":
        pleio = np.zeros(n_snp)
    elif scenario == "directional_pleiotropy":
        pleio = np.full(n_snp, 0.06)
    elif scenario == "balanced_pleiotropy":
        pleio = rng.normal(0.0, 0.08, n_snp)
    elif scenario == "outlier_snps":
        pleio = np.zeros(n_snp)
        pleio[2] = 0.40
        pleio[9] = 0.45
    else:
        pleio = np.zeros(n_snp)

    bx = alpha + rng.normal(0.0, se_x)
    by = beta_true * alpha + pleio + rng.normal(0.0, se_y)
    return MRInput(
        beta_exposure=bx, se_exposure=se_x,
        beta_outcome=by, se_outcome=se_y,
        snp_ids=[f"rs{i}" for i in range(n_snp)],
    )


SCENARIOS = ["null_no_pleiotropy", "directional_pleiotropy",
             "balanced_pleiotropy", "outlier_snps"]


def run_validation(n_reps: int, seed: int) -> pd.DataFrame:
    rng_main = np.random.default_rng(seed)
    use_r = r_available()
    if not use_r:
        print("WARNING: R not available — comparing Python fallback vs itself (forced).")

    rows = []
    for scenario in SCENARIOS:
        print(f"  Scenario: {scenario} ({n_reps} reps) ...")
        for rep in range(n_reps):
            rng = np.random.default_rng(rng_main.integers(0, 2**31))
            data = _make_data(scenario, rng)

            # Python path (always)
            py_res = _python_presso(data, n_sim=500, seed=int(rng_main.integers(0, 2**31)),
                                    outlier_test=True)

            # R path (if available); fall back to "na" so rows stay aligned
            r_res = {"global_pval": np.nan, "n_outliers": np.nan, "corrected_beta": np.nan}
            if use_r:
                r_full = run_mr_presso(data, n_sim=500,
                                       seed=int(rng_main.integers(0, 2**31)))
                if r_full.get("available") and r_full.get("method", "").startswith("MR-PRESSO (R"):
                    r_res = {
                        "global_pval": r_full.get("global_pval"),
                        "n_outliers": r_full.get("n_outliers", 0),
                        "corrected_beta": r_full.get("corrected_beta"),
                    }

            rows.append({
                "scenario": scenario, "rep": rep,
                "py_global_pval": py_res.get("global_pval"),
                "r_global_pval": r_res["global_pval"],
                "py_n_outliers": py_res.get("n_outliers", 0),
                "r_n_outliers": r_res["n_outliers"],
                "py_corrected_beta": py_res.get("corrected_beta"),
                "r_corrected_beta": r_res["corrected_beta"],
            })

    return pd.DataFrame(rows)


def summarise(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for scenario, g in df.groupby("scenario"):
        # Detection rate (global p < 0.05)
        py_detect = float(np.mean(g["py_global_pval"].dropna() < 0.05))
        r_detect = float(np.mean(g["r_global_pval"].dropna() < 0.05)) if g["r_global_pval"].notna().any() else np.nan

        # Pearson r of global p-values (paired)
        paired = g[["py_global_pval", "r_global_pval"]].dropna()
        if len(paired) >= 10:
            r_pval_corr = float(np.corrcoef(paired["py_global_pval"], paired["r_global_pval"])[0, 1])
        else:
            r_pval_corr = np.nan

        # Outlier count agreement
        paired_out = g[["py_n_outliers", "r_n_outliers"]].dropna()
        exact_outlier_agree = float(np.mean(paired_out["py_n_outliers"] == paired_out["r_n_outliers"])) \
            if len(paired_out) > 0 else np.nan

        rows.append({
            "scenario": scenario,
            "py_detection_rate": round(py_detect, 3),
            "r_detection_rate": round(r_detect, 3) if not np.isnan(r_detect) else None,
            "py_r_pval_pearson": round(r_pval_corr, 4) if not np.isnan(r_pval_corr) else None,
            "outlier_count_exact_agree": round(exact_outlier_agree, 3) if not np.isnan(exact_outlier_agree) else None,
            "n_reps": len(g),
        })
    return pd.DataFrame(rows)


def explain_semantics():
    """Print a clear explanation of what PRESSO global test measures vs Egger intercept."""
    print("""
=== PRESSO GLOBAL TEST vs MR-EGGER INTERCEPT: Semantic Clarification ===

MR-PRESSO Global Test:
  - H0: All Wald ratios are homogeneous (no outlier SNPs)
  - Detects: HETEROGENEITY across Wald ratios (Cochran Q-equivalent)
  - High power for: Balanced pleiotropy (random, mean-zero per-SNP pleiotropic effects)
  - Low power for: Directional pleiotropy (all SNPs shifted uniformly → low Q → EXPECTED)
  - Role in paper: Outlier detection + global heterogeneity flagging

MR-Egger Intercept Test:
  - H0: Intercept = 0 (no average directional pleiotropy)
  - Detects: DIRECTIONAL pleiotropy (InSIDE violation)
  - High power for: Directional pleiotropy scenarios
  - Low power for: Balanced pleiotropy (mean-zero shifts → intercept ≈ 0)
  - Role in paper: Directional pleiotropy / InSIDE assumption testing

Key implication for simulation (Table 2):
  - PRESSO global = 1.000 for balanced_pleiotropy: CORRECT (high Q)
  - PRESSO global = 0.339 for directional_pleiotropy: EXPECTED (low Q despite bias)
  - This is a LIMITATION of PRESSO, not a calibration error
  - The two tests are COMPLEMENTARY, not redundant
""")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-reps", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20260618)
    ap.add_argument("--skip-validation", action="store_true",
                    help="Only print semantics explanation, skip simulation")
    args = ap.parse_args()

    explain_semantics()

    if args.skip_validation:
        return

    print(f"\nRunning {args.n_reps} replicates × {len(SCENARIOS)} scenarios ...")
    df = run_validation(args.n_reps, args.seed)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(RESULTS_DIR / "presso_vs_r_raw.csv", index=False)

    summary = summarise(df)
    summary.to_csv(RESULTS_DIR / "presso_vs_r_summary.csv", index=False)

    print("\n=== Distribution-level comparison: Python fallback vs R MRPRESSO ===")
    print(summary.to_string(index=False))
    print(f"\nRaw data -> {RESULTS_DIR}/presso_vs_r_raw.csv")
    print(f"Summary  -> {RESULTS_DIR}/presso_vs_r_summary.csv")

    # Optional figure
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        FIGURES_DIR.mkdir(parents=True, exist_ok=True)
        fig, axes = plt.subplots(1, len(SCENARIOS), figsize=(5 * len(SCENARIOS), 4))
        for ax, scenario in zip(axes, SCENARIOS):
            g = df[df["scenario"] == scenario]
            ax.scatter(g["py_global_pval"], g["r_global_pval"], alpha=0.3, s=10)
            ax.plot([0, 1], [0, 1], "r--", linewidth=0.8)
            ax.set_xlabel("Python global p")
            ax.set_ylabel("R global p")
            ax.set_title(scenario.replace("_", " "), fontsize=9)
        fig.suptitle("PRESSO global p: Python fallback vs R MRPRESSO", fontsize=11)
        fig.tight_layout()
        fig.savefig(FIGURES_DIR / "presso_py_vs_r.png", dpi=120)
        print(f"Figure -> {FIGURES_DIR}/presso_py_vs_r.png")
    except Exception as e:
        print(f"Figure skipped: {e}")


if __name__ == "__main__":
    main()
