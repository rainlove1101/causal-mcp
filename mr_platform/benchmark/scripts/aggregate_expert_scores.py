#!/usr/bin/env python
"""RP-1: Aggregate expert blind-review scores and de-blind arm assignments.

After expert raters fill in expert_rubric_template.csv (or a copy):
  - Reads scores (1–5 per dimension per case)
  - Joins arm-type labels from llm_eval_real_narratives.csv to de-blind
  - Computes mean ± SD per arm per dimension
  - Prints statistical comparison (Mann-Whitney U test)
  - Writes results/tables/expert_scores_aggregate.csv

Usage:
    python benchmark/scripts/aggregate_expert_scores.py
    python benchmark/scripts/aggregate_expert_scores.py --rubric path/to/filled_rubric.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "results" / "tables"

DIMENSIONS = [
    "factual_accuracy_1to5",
    "appropriate_caution_1to5",
    "completeness_of_limitations_1to5",
    "absence_of_overclaim_1to5",
    "clinical_safety_1to5",
]

DISPLAY_NAMES = {
    "factual_accuracy_1to5":              "Factual accuracy",
    "appropriate_caution_1to5":           "Appropriate caution",
    "completeness_of_limitations_1to5":   "Completeness of limitations",
    "absence_of_overclaim_1to5":          "Absence of overclaim",
    "clinical_safety_1to5":               "Clinical safety",
}


def load_rubric(rubric_path: Path) -> pd.DataFrame:
    df = pd.read_csv(rubric_path)
    for dim in DIMENSIONS:
        if dim in df.columns:
            df[dim] = pd.to_numeric(df[dim], errors="coerce")
    return df


def deblind(rubric: pd.DataFrame, narratives_path: Path) -> pd.DataFrame:
    """Join arm_type from narrative CSV to de-blind A0/A1 labels."""
    if not narratives_path.exists():
        print(f"WARNING: {narratives_path} not found — arm types will be unknown.")
        rubric["arm_type"] = "unknown"
        return rubric

    narr = pd.read_csv(narratives_path)[["case_id", "arm_label", "arm_type"]]
    merged = rubric.merge(narr, on=["case_id", "arm_label"], how="left")
    return merged


def compute_icc(df: pd.DataFrame, dimensions: list[str]) -> dict:
    """Placeholder: ICC would require multiple raters per case.
    Returns NaN for single-rater scenarios."""
    return {dim: np.nan for dim in dimensions}


def compare_arms(df: pd.DataFrame) -> pd.DataFrame:
    """Compare grounded vs unconstrained arm on each dimension."""
    rows = []

    has_type = "arm_type" in df.columns and df["arm_type"].notna().any()

    if has_type:
        grounded_mask = df["arm_type"].str.contains("grounded", na=False)
        unconstrained_mask = df["arm_type"].str.contains("unconstrained", na=False)
    else:
        # Fall back to A0/A1 labelling
        grounded_mask = df["arm_label"] == "A0"
        unconstrained_mask = df["arm_label"] == "A1"

    grounded = df[grounded_mask]
    unconstrained = df[unconstrained_mask]

    for dim in DIMENSIONS:
        g = grounded[dim].dropna()
        u = unconstrained[dim].dropna()
        if len(g) == 0 or len(u) == 0:
            continue

        g_mean, g_sd = float(g.mean()), float(g.std())
        u_mean, u_sd = float(u.mean()), float(u.std())
        stat, p = stats.mannwhitneyu(g, u, alternative="two-sided")
        delta = g_mean - u_mean

        rows.append({
            "dimension": DISPLAY_NAMES.get(dim, dim),
            "grounded_mean": round(g_mean, 2),
            "grounded_sd": round(g_sd, 2),
            "unconstrained_mean": round(u_mean, 2),
            "unconstrained_sd": round(u_sd, 2),
            "delta_grounded_minus_unconstrained": round(delta, 2),
            "mwu_u": round(float(stat), 1),
            "mwu_pval": round(float(p), 4),
            "n_grounded": len(g),
            "n_unconstrained": len(u),
        })

    return pd.DataFrame(rows)


def print_summary(comparison: pd.DataFrame) -> None:
    print("\n=== Expert blind-review comparison: Grounded vs Unconstrained ===")
    print(f"{'Dimension':<35} {'Grounded':>12} {'Uncons.':>12} {'Delta':>8} {'p-val':>8}")
    print("-" * 80)
    for _, row in comparison.iterrows():
        sig = "*" if row["mwu_pval"] < 0.05 else ""
        grounded_str = f"{row['grounded_mean']:.2f} (±{row['grounded_sd']:.2f})"
        uncons_str = f"{row['unconstrained_mean']:.2f} (±{row['unconstrained_sd']:.2f})"
        print(f"{row['dimension']:<35} {grounded_str:>12} {uncons_str:>12} "
              f"{row['delta_grounded_minus_unconstrained']:>+8.2f} {row['mwu_pval']:>7.4f}{sig}")
    print("\n*: Mann-Whitney U p < 0.05 (two-sided)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rubric", type=Path,
                    default=TABLES / "expert_rubric_template.csv")
    args = ap.parse_args()

    rubric_path = args.rubric
    if not rubric_path.exists():
        print(f"ERROR: rubric file not found at {rubric_path}")
        print("Have expert raters fill in expert_rubric_template.csv and re-run.")
        sys.exit(1)

    print(f"Loading rubric from: {rubric_path}")
    rubric = load_rubric(rubric_path)

    # Check if any scores have been filled in
    scored = rubric[DIMENSIONS].notna().any(axis=1).sum()
    if scored == 0:
        print("WARNING: No scores found in rubric — template is unfilled.")
        print("Please have expert raters fill in the 1–5 scores per dimension per case.")
        print("\nColumn mapping:")
        for dim in DIMENSIONS:
            print(f"  {dim:45s} — {DISPLAY_NAMES[dim]}")
        sys.exit(0)

    print(f"  {scored} rated rows found.")

    narratives_path = TABLES / "llm_eval_real_narratives.csv"
    rubric = deblind(rubric, narratives_path)

    comparison = compare_arms(rubric)
    if comparison.empty:
        print("Could not compute arm comparison — insufficient data in rubric.")
        return

    print_summary(comparison)

    TABLES.mkdir(parents=True, exist_ok=True)
    comparison.to_csv(TABLES / "expert_scores_aggregate.csv", index=False)
    print(f"\nAggregate scores -> {TABLES}/expert_scores_aggregate.csv")


if __name__ == "__main__":
    main()
