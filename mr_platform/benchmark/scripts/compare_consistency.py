#!/usr/bin/env python
"""WP-7 — Compare Causal-MCP vs R MR estimates on identical frozen inputs.

Reads method_consistency_raw.csv (Causal-MCP rows always present; R rows added
by run_r_tools.R). Computes, per method, the Pearson correlation of betas, the
direction-concordance rate, and the significance-concordance rate between tools,
plus Bland-Altman style agreement. Writes a summary CSV and (if matplotlib is
available) correlation + Bland-Altman figures.

If R rows are absent (R not installed), reports Causal-MCP internal stats and
exits cleanly with a note — the cross-tool comparison is filled in once R runs.

Usage:
    python benchmark/scripts/compare_consistency.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "benchmark" / "results" / "method_consistency_raw.csv"
SUMMARY = ROOT / "benchmark" / "results" / "method_consistency_summary.csv"
FIGURES = ROOT / "results" / "figures"

MCP_TOOL = "causal_mcp"
R_TOOL = "R_MendelianRandomization"


def main():
    if not RAW.exists():
        print(f"{RAW} not found. Run run_method_consistency.py first.")
        return 1

    df = pd.read_csv(RAW)
    df["beta"] = pd.to_numeric(df["beta"], errors="coerce")
    df["pval"] = pd.to_numeric(df["pval"], errors="coerce")
    df = df.dropna(subset=["beta"])

    methods = sorted(df["method"].unique())
    has_r = R_TOOL in df["tool"].unique()

    rows = []
    merged_for_plot = []
    for method in methods:
        mcp = df[(df.tool == MCP_TOOL) & (df.method == method)][["pair_id", "beta", "pval"]]
        mcp = mcp.rename(columns={"beta": "beta_mcp", "pval": "pval_mcp"})
        row = {"method": method, "n_pairs_mcp": len(mcp)}

        if has_r:
            r = df[(df.tool == R_TOOL) & (df.method == method)][["pair_id", "beta", "pval"]]
            r = r.rename(columns={"beta": "beta_r", "pval": "pval_r"})
            m = mcp.merge(r, on="pair_id", how="inner")
            n = len(m)
            row["n_pairs_compared"] = n
            if n >= 2:
                row["beta_pearson_r"] = round(float(np.corrcoef(m["beta_mcp"], m["beta_r"])[0, 1]), 4)
                row["direction_concordance"] = round(float(np.mean(
                    np.sign(m["beta_mcp"]) == np.sign(m["beta_r"]))), 4)
                sig_mcp = m["pval_mcp"] < 0.05
                sig_r = m["pval_r"] < 0.05
                row["significance_concordance"] = round(float(np.mean(sig_mcp == sig_r)), 4)
                row["mean_abs_beta_diff"] = round(float(np.mean(np.abs(m["beta_mcp"] - m["beta_r"]))), 5)
                m = m.assign(method=method)
                merged_for_plot.append(m)
        rows.append(row)

    summary = pd.DataFrame(rows)
    SUMMARY.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(SUMMARY, index=False)

    print("=== Method consistency: Causal-MCP vs R ===")
    print(summary.to_string(index=False))
    print(f"\nSummary -> {SUMMARY}")

    if not has_r:
        print("\nNote: no R rows present. Run:")
        print("  Rscript benchmark/scripts/r/run_r_tools.R benchmark/results/frozen_inputs")
        print("then re-run this script to fill in cross-tool correlations.")
        return 0

    _plots(pd.concat(merged_for_plot, ignore_index=True) if merged_for_plot else None)
    return 0


def _plots(merged):
    if merged is None or len(merged) == 0:
        return
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed — skipping figures.")
        return
    FIGURES.mkdir(parents=True, exist_ok=True)

    # Correlation scatter
    fig, ax = plt.subplots(figsize=(6, 6))
    for method, g in merged.groupby("method"):
        ax.scatter(g["beta_r"], g["beta_mcp"], label=method, alpha=0.7)
    lim = [merged[["beta_r", "beta_mcp"]].min().min(), merged[["beta_r", "beta_mcp"]].max().max()]
    ax.plot(lim, lim, "k--", linewidth=0.8, label="y=x")
    ax.set_xlabel("R estimate (beta)")
    ax.set_ylabel("Causal-MCP estimate (beta)")
    ax.set_title("Method consistency: Causal-MCP vs R (frozen inputs)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES / "method_beta_correlation.pdf")
    fig.savefig(FIGURES / "method_beta_correlation.png", dpi=150)
    plt.close(fig)

    # Bland-Altman
    fig, ax = plt.subplots(figsize=(7, 5))
    mean_b = (merged["beta_mcp"] + merged["beta_r"]) / 2
    diff_b = merged["beta_mcp"] - merged["beta_r"]
    ax.scatter(mean_b, diff_b, alpha=0.7)
    md, sd = float(np.mean(diff_b)), float(np.std(diff_b))
    ax.axhline(md, color="blue", label=f"mean diff {md:.4f}")
    ax.axhline(md + 1.96 * sd, color="red", linestyle="--", label="+1.96 SD")
    ax.axhline(md - 1.96 * sd, color="red", linestyle="--", label="-1.96 SD")
    ax.set_xlabel("Mean of the two estimates")
    ax.set_ylabel("Causal-MCP - R")
    ax.set_title("Bland-Altman agreement")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES / "method_bland_altman.pdf")
    fig.savefig(FIGURES / "method_bland_altman.png", dpi=150)
    plt.close(fig)
    print(f"Figures -> {FIGURES}")


if __name__ == "__main__":
    raise SystemExit(main())
