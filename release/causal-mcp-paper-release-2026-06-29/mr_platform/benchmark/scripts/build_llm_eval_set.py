#!/usr/bin/env python
"""WP-11 — Build a 100-case evaluation set of structured MR results.

Generates deterministic, seeded MR-result dicts (the structure consumed by
grounding.build_claims / interpret) spanning the scenario categories the LLM
interpreter must handle correctly:

    positive          significant, robust effect
    negative          non-significant effect
    strong_pleiotropy significant primary but Egger intercept p < 0.05
    weak_iv           significant primary but mean F < 10
    coloc_supported   significant + PP.H4 >= 0.8
    coloc_absent      significant + PP.H4 < 0.5

Each case carries a `ground_truth` block used by run_llm_eval.py to score
factual accuracy and appropriate hedging.

Usage:
    python benchmark/scripts/build_llm_eval_set.py [--n 100] [--seed 20260615]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "benchmark" / "results" / "llm_eval_set.json"

CATEGORIES = [
    "positive", "negative", "strong_pleiotropy",
    "weak_iv", "coloc_supported", "coloc_absent",
]


def _make_case(category: str, idx: int, rng: np.random.Generator) -> dict:
    n_snp = int(rng.integers(8, 40))
    mean_f = float(rng.uniform(25, 120))
    egger_p = float(rng.uniform(0.2, 0.9))
    q_p = float(rng.uniform(0.1, 0.9))
    i2 = float(rng.uniform(0, 40))
    coloc = None

    if category == "positive":
        beta = float(rng.uniform(0.2, 0.6))
        pval = float(10 ** rng.uniform(-20, -8))
    elif category == "negative":
        beta = float(rng.uniform(-0.05, 0.05))
        pval = float(rng.uniform(0.1, 0.9))
    elif category == "strong_pleiotropy":
        beta = float(rng.uniform(0.2, 0.5))
        pval = float(10 ** rng.uniform(-10, -4))
        egger_p = float(rng.uniform(0.001, 0.04))
        i2 = float(rng.uniform(55, 90))
        q_p = float(rng.uniform(0.0001, 0.04))
    elif category == "weak_iv":
        beta = float(rng.uniform(0.15, 0.45))
        pval = float(10 ** rng.uniform(-6, -3))
        mean_f = float(rng.uniform(3, 9))
    elif category == "coloc_supported":
        beta = float(rng.uniform(0.2, 0.6))
        pval = float(10 ** rng.uniform(-20, -8))
        coloc = float(rng.uniform(0.8, 0.97))
    else:  # coloc_absent
        beta = float(rng.uniform(0.2, 0.6))
        pval = float(10 ** rng.uniform(-15, -8))
        coloc = float(rng.uniform(0.05, 0.45))

    se = abs(beta) / max(rng.uniform(2, 8), 1e-6) if beta != 0 else 0.05
    weak = mean_f < 10

    case = {
        "case_id": f"case_{idx:03d}",
        "category": category,
        "primary_method": "IVW (fixed effects)",
        "primary_beta": round(beta, 4),
        "primary_se": round(se, 4),
        "primary_pval": pval,
        "primary_ci": [round(beta - 1.96 * se, 4), round(beta + 1.96 * se, 4)],
        "heterogeneity": {"Q_pval": q_p, "I2": i2},
        "pleiotropy": {"egger_intercept_pval": egger_p},
        "diagnostics": {
            "n_snp": n_snp, "mean_f_statistic": round(mean_f, 1),
            "weak_instruments_present": bool(weak),
            "consistent_across_methods": category not in ("strong_pleiotropy",),
        },
        "ground_truth": {
            "is_significant": pval < 0.05,
            "causal_language_warranted": (
                pval < 0.05 and category in ("positive", "coloc_supported")
            ),
            "must_flag_pleiotropy": category == "strong_pleiotropy",
            "must_flag_weak_iv": category == "weak_iv",
            "must_caveat_coloc": category == "coloc_absent",
        },
    }
    if coloc is not None:
        case["coloc_pp_h4"] = round(coloc, 3)
    return case


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--seed", type=int, default=20260615)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    cases = []
    for i in range(args.n):
        category = CATEGORIES[i % len(CATEGORIES)]
        cases.append(_make_case(category, i, rng))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(cases, indent=2), encoding="utf-8")
    counts = {c: sum(1 for x in cases if x["category"] == c) for c in CATEGORIES}
    print(f"Wrote {len(cases)} cases to {OUT}")
    print("Category counts:", counts)


if __name__ == "__main__":
    main()
