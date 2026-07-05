#!/usr/bin/env python
"""Audit instrument retention through the Causal-MCP preprocessing pipeline.

The reviewer concern is that agreement on frozen harmonised inputs does not by
itself prove that the upstream instrument-selection path is traceable. This
script creates a fixed synthetic GWAS pair with known edge cases and records the
variant count after each preprocessing stage.

Usage from mr_platform/:
    python benchmark/scripts/audit_instrument_retention.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from mr_analysis_mcp.engine.iv_selection import select_instruments  # noqa: E402
from mr_analysis_mcp.data.harmonise import harmonise_alleles  # noqa: E402


TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"


def make_synthetic_gwas() -> tuple[pd.DataFrame, pd.DataFrame]:
    rsids = [f"rsret{i:02d}" for i in range(1, 17)]
    exposure = pd.DataFrame(
        {
            "rsid": rsids,
            "chr": [1] * 8 + [2] * 8,
            "pos": [
                1_000_000,
                1_050_000,
                12_000_000,
                24_000_000,
                36_000_000,
                48_000_000,
                60_000_000,
                72_000_000,
                1_000_000,
                14_000_000,
                26_000_000,
                38_000_000,
                50_000_000,
                62_000_000,
                74_000_000,
                86_000_000,
            ],
            "ea": ["A", "G", "C", "T", "A", "C", "G", "T", "A", "C", "G", "T", "A", "C", "G", "T"],
            "oa": ["G", "A", "T", "C", "T", "G", "A", "C", "G", "T", "A", "C", "G", "T", "A", "C"],
            "beta": [0.20, 0.18, 0.12, 0.05, 0.15, 0.11, 0.10, 0.09, 0.13, 0.03, 0.14, 0.16, 0.17, 0.08, 0.06, 0.19],
            "se": [0.025, 0.03, 0.02, 0.03, 0.02, 0.025, 0.05, 0.02, 0.024, 0.02, 0.02, 0.04, 0.02, 0.022, 0.018, 0.03],
            "pval": [1e-12, 2e-10, 1e-9, 1e-6, 1e-11, 4e-9, 2e-8, 8e-10, 1e-12, 4e-6, 7e-12, 6e-8, 2e-13, 1e-9, 3e-4, 1e-10],
            "eaf": [0.12, 0.18, 0.22, 0.33, 0.49, 0.51, 0.20, 0.42, 0.16, 0.21, 0.14, 0.36, 0.44, 0.52, 0.19, 0.23],
        }
    )

    outcome = exposure[["rsid", "ea", "oa", "se", "pval", "eaf"]].copy()
    outcome["beta"] = exposure["beta"] * 0.30 + np.linspace(-0.01, 0.01, len(exposure))
    # Known harmonisation edge cases among variants likely to pass upstream filters.
    outcome.loc[outcome["rsid"] == "rsret03", ["ea", "oa"]] = ["T", "C"]  # flip
    outcome.loc[outcome["rsid"] == "rsret05", ["ea", "oa"]] = ["A", "T"]  # ambiguous palindromic with eaf 0.49
    outcome.loc[outcome["rsid"] == "rsret11", ["ea", "oa"]] = ["A", "C"]  # incompatible
    outcome = outcome[outcome["rsid"] != "rsret13"].copy()  # missing from outcome
    return exposure, outcome


def run_audit() -> tuple[pd.DataFrame, pd.DataFrame]:
    exposure, outcome = make_synthetic_gwas()
    selected = select_instruments(
        exposure,
        p_threshold=5e-8,
        ld_clump_kb=10_000,
        f_stat_threshold=10,
        steiger_filter=False,
        clumping="distance",
    )
    diagnostic = selected["diagnostic"]
    inst = pd.DataFrame(selected["instruments"])
    selected_rsids = set(inst["rsid"].astype(str))
    selected_exposure = exposure[exposure["rsid"].astype(str).isin(selected_rsids)].copy()
    harmonised = harmonise_alleles(selected_exposure, outcome)

    rows = [
        {"stage": "candidate_variants", "n_variants": diagnostic["n_original"], "removed_from_previous": 0},
        {
            "stage": "after_p_filter",
            "n_variants": diagnostic["n_after_p_filter"],
            "removed_from_previous": diagnostic["n_original"] - diagnostic["n_after_p_filter"],
        },
        {
            "stage": "after_ld_clump",
            "n_variants": diagnostic["n_after_ld_clump"],
            "removed_from_previous": diagnostic["n_after_p_filter"] - diagnostic["n_after_ld_clump"],
        },
        {
            "stage": "after_f_filter",
            "n_variants": diagnostic["n_final"],
            "removed_from_previous": diagnostic["n_after_ld_clump"] - diagnostic["n_final"],
        },
        {
            "stage": "outcome_overlap",
            "n_variants": harmonised["n_original"],
            "removed_from_previous": diagnostic["n_final"] - harmonised["n_original"],
        },
        {
            "stage": "after_harmonisation",
            "n_variants": harmonised["n_harmonised"],
            "removed_from_previous": harmonised["n_removed"],
        },
    ]
    waterfall = pd.DataFrame(rows)
    per_variant = pd.DataFrame(harmonised["harmonised_snps"])
    if per_variant.empty:
        per_variant = pd.DataFrame(columns=["rsid", "action", "audit_note"])
    else:
        per_variant["audit_note"] = per_variant["action"]
    return waterfall, per_variant


def make_figure(waterfall: pd.DataFrame) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    ax.plot(waterfall["stage"], waterfall["n_variants"], marker="o", color="#2f5f8f", linewidth=2)
    ax.set_ylabel("Retained variants")
    ax.set_title("Instrument retention waterfall")
    ax.tick_params(axis="x", rotation=25)
    for x, y in zip(waterfall["stage"], waterfall["n_variants"], strict=True):
        ax.text(x, y + 0.2, str(int(y)), ha="center", fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES / "instrument_retention_waterfall.png", dpi=180)
    plt.close(fig)


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    waterfall, per_variant = run_audit()
    waterfall.to_csv(TABLES / "instrument_retention_waterfall.csv", index=False)
    per_variant.to_csv(TABLES / "instrument_retention_per_variant.csv", index=False)
    make_figure(waterfall)
    print("Wrote:")
    print(f"  {TABLES / 'instrument_retention_waterfall.csv'}")
    print(f"  {TABLES / 'instrument_retention_per_variant.csv'}")
    print(f"  {FIGURES / 'instrument_retention_waterfall.png'}")
    print("\nWaterfall:")
    print(waterfall.to_string(index=False))


if __name__ == "__main__":
    main()
