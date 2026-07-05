#!/usr/bin/env python
"""WP-9 — Plot real-world batch MR results.

Reads results/tables/real_world_validation_summary.csv and produces:
    results/figures/batch_volcano.png       beta vs -log10(p), coloured by expected direction
    results/figures/batch_forest.png        forest plot of significant pairs
    results/figures/batch_direction.png     direction-concordance bar

Usage:
    python benchmark/scripts/plot_batch_results.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SUMMARY = ROOT / "results" / "tables" / "real_world_validation_summary.csv"
FIGURES = ROOT / "results" / "figures"


def main():
    if not SUMMARY.exists():
        print(f"{SUMMARY} not found. Run summarize_batch_results.py first.")
        return 1
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed (pip install -e '.[benchmark]') — skipping.")
        return 1

    df = pd.read_csv(SUMMARY)
    ok = df[df["status"] == "ok"].copy()
    ok["beta"] = pd.to_numeric(ok["beta"], errors="coerce")
    ok["pval"] = pd.to_numeric(ok["pval"], errors="coerce")
    ok = ok.dropna(subset=["beta", "pval"])
    if ok.empty:
        print("No analysable pairs to plot.")
        return 1

    FIGURES.mkdir(parents=True, exist_ok=True)

    # Volcano
    fig, ax = plt.subplots(figsize=(8, 6))
    colors = {"positive": "tab:red", "protective": "tab:blue",
              "null": "gray", "uncertain": "orange"}
    for direction, g in ok.groupby("expected_direction"):
        ax.scatter(g["beta"], -np.log10(g["pval"].clip(lower=1e-300)),
                   label=str(direction), alpha=0.75,
                   color=colors.get(str(direction), "black"))
    ax.axhline(-np.log10(0.05), color="k", linestyle="--", linewidth=0.8, label="p=0.05")
    ax.axvline(0, color="k", linewidth=0.5)
    ax.set_xlabel("Causal estimate (beta)")
    ax.set_ylabel("-log10(p)")
    ax.set_title("Real-world MR batch: volcano plot")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES / "batch_volcano.png", dpi=150)
    plt.close(fig)

    # Forest plot of significant pairs
    sig = ok[ok["pval"] < 0.05].copy()
    if not sig.empty:
        sig = sig.sort_values("beta")
        fig, ax = plt.subplots(figsize=(8, max(3, 0.4 * len(sig))))
        y = np.arange(len(sig))
        lo = pd.to_numeric(sig.get("ci_lower"), errors="coerce")
        hi = pd.to_numeric(sig.get("ci_upper"), errors="coerce")
        ax.errorbar(sig["beta"], y,
                    xerr=[sig["beta"] - lo, hi - sig["beta"]],
                    fmt="o", color="tab:red", ecolor="gray", capsize=3)
        ax.axvline(0, color="k", linestyle="--", linewidth=0.8)
        ax.set_yticks(y)
        ax.set_yticklabels(sig["pair_id"] + " (" + sig["exposure_dataset"].astype(str) + ")", fontsize=7)
        ax.set_xlabel("Causal estimate (beta, 95% CI)")
        ax.set_title("Significant pairs (p < 0.05)")
        fig.tight_layout()
        fig.savefig(FIGURES / "batch_forest.png", dpi=150)
        plt.close(fig)

    # Direction concordance bar
    dir_known = ok[ok["direction_matches_expected"].isin([True, False, "True", "False"])].copy()
    if not dir_known.empty:
        dir_known["match"] = dir_known["direction_matches_expected"].astype(str) == "True"
        n_ok = int(dir_known["match"].sum())
        n_tot = len(dir_known)
        fig, ax = plt.subplots(figsize=(4, 5))
        ax.bar(["concordant", "discordant"], [n_ok, n_tot - n_ok],
               color=["tab:green", "tab:red"])
        ax.set_ylabel("n pairs")
        ax.set_title(f"Direction concordance: {n_ok}/{n_tot} ({100*n_ok/n_tot:.0f}%)")
        fig.tight_layout()
        fig.savefig(FIGURES / "batch_direction.png", dpi=150)
        plt.close(fig)

    print(f"Figures written to {FIGURES}")
    print(f"  analysable pairs: {len(ok)}, significant: {int((ok['pval']<0.05).sum())}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
