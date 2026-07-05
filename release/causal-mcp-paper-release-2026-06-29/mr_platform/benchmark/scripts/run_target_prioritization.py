#!/usr/bin/env python
"""WP-12 — Aggregate evidence into a ranked candidate-target table.

Combines the real-world batch MR results with druggability annotation
(advanced_mr.DRUGGABLE_GENES) and, where available, colocalisation and
Phe-MR safety, into a transparent prioritization score. Produces a ranked
table and a heatmap of the score components.

Wording guard: outputs label rows as "genetically supported candidate
target", never "validated therapeutic target" (enforced downstream by
grounding.detect_overclaim).

Usage:
    python benchmark/scripts/run_target_prioritization.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from mr_analysis_mcp.engine.advanced_mr import DRUGGABLE_GENES  # noqa: E402

SUMMARY = ROOT / "results" / "tables" / "real_world_validation_summary.csv"
OUT_CSV = ROOT / "results" / "tables" / "target_prioritization_ranked.csv"
FIGURES = ROOT / "results" / "figures"


def _score_row(r: pd.Series) -> dict:
    """Transparent 0-100 prioritization score from available evidence."""
    comp = {}

    # MR strength (0-30) from p-value
    p = r.get("pval")
    if pd.notna(p):
        if p < 1e-10:
            comp["mr_strength"] = 30
        elif p < 1e-6:
            comp["mr_strength"] = 24
        elif p < 1e-4:
            comp["mr_strength"] = 18
        elif p < 0.01:
            comp["mr_strength"] = 12
        elif p < 0.05:
            comp["mr_strength"] = 6
        else:
            comp["mr_strength"] = 0
    else:
        comp["mr_strength"] = 0

    # Direction concordance with prior expectation (0-15)
    dm = str(r.get("direction_matches_expected"))
    comp["direction_match"] = 15 if dm == "True" else 0

    # Method consistency (0-15)
    comp["consistency"] = 15 if str(r.get("consistent")) == "True" else 0

    # Instrument strength (0-20) from mean F
    f = r.get("mean_f")
    if pd.notna(f):
        comp["instrument_strength"] = 20 if f > 100 else (14 if f > 50 else (8 if f > 10 else 0))
    else:
        comp["instrument_strength"] = 0

    # No strong pleiotropy (0-10): Egger intercept non-significant
    egg = r.get("egger_intercept_pval")
    comp["no_pleiotropy"] = 10 if (pd.notna(egg) and egg >= 0.05) else 0

    # Druggability (0-10)
    gene = str(r.get("gene", "")).upper()
    info = DRUGGABLE_GENES.get(gene)
    if info:
        mech = info.get("mechanism", "").lower()
        comp["druggability"] = 10 if ("inhibitor" in mech or "antagonist" in mech) else 6
    else:
        comp["druggability"] = 0

    total = sum(comp.values())
    comp["total_score"] = total
    comp["priority"] = "high" if total >= 60 else ("medium" if total >= 35 else "low")
    return comp


def main():
    if not SUMMARY.exists():
        print(f"{SUMMARY} not found. Run summarize_batch_results.py first.")
        return 1

    df = pd.read_csv(SUMMARY)
    ok = df[df["status"] == "ok"].copy()
    for c in ("pval", "mean_f", "egger_intercept_pval"):
        if c in ok.columns:
            ok[c] = pd.to_numeric(ok[c], errors="coerce")
    if ok.empty:
        print("No analysable pairs to rank.")
        return 1

    scores = ok.apply(_score_row, axis=1, result_type="expand")
    ranked = pd.concat([ok[["pair_id", "gene", "exposure_dataset", "outcome_dataset",
                            "beta", "pval", "mean_f"]].reset_index(drop=True),
                        scores.reset_index(drop=True)], axis=1)
    ranked = ranked.sort_values("total_score", ascending=False).reset_index(drop=True)
    ranked["label"] = "genetically supported candidate target"

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    ranked.to_csv(OUT_CSV, index=False)

    print("=== Candidate target prioritization (top 10) ===")
    cols = ["pair_id", "exposure_dataset", "outcome_dataset", "total_score", "priority"]
    print(ranked[cols].head(10).to_string(index=False))
    n_high = int((ranked["priority"] == "high").sum())
    print(f"\nRanked {len(ranked)} candidates; {n_high} high-priority. -> {OUT_CSV}")

    _heatmap(ranked)
    return 0


def _heatmap(ranked: pd.DataFrame):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed — skipping heatmap.")
        return
    FIGURES.mkdir(parents=True, exist_ok=True)

    comps = ["mr_strength", "direction_match", "consistency",
             "instrument_strength", "no_pleiotropy", "druggability"]
    top = ranked.head(15)
    mat = top[comps].to_numpy(dtype=float)

    fig, ax = plt.subplots(figsize=(8, max(4, 0.45 * len(top))))
    im = ax.imshow(mat, aspect="auto", cmap="YlOrRd")
    ax.set_xticks(range(len(comps)))
    ax.set_xticklabels(comps, rotation=40, ha="right", fontsize=8)
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels(top["pair_id"] + " (" + top["exposure_dataset"].astype(str) + ")", fontsize=7)
    ax.set_title("Evidence component scores (top candidates)")
    fig.colorbar(im, ax=ax, label="component points")
    fig.tight_layout()
    fig.savefig(FIGURES / "target_prioritization_heatmap.png", dpi=150)
    plt.close(fig)
    print(f"Heatmap -> {FIGURES / 'target_prioritization_heatmap.png'}")


if __name__ == "__main__":
    raise SystemExit(main())
