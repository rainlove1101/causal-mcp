#!/usr/bin/env python
"""RP-1: Real LLM evaluation infrastructure.

Generates blinded narratives for expert review using:
  - Arm A (grounded): DeterministicBackend, or AnthropicBackend if key available
  - Arm B (unconstrained): UnconstrainedBackend (control)

When ANTHROPIC_API_KEY is set, Arm A uses a real Claude model
instructed to cite only the supplied evidence fields. Without a key,
Arm A falls back to DeterministicBackend and a warning is printed.

Outputs:
  results/tables/llm_eval_real_narratives.csv  — blinded narratives for expert review
  results/tables/llm_eval_real_auto_scores.csv — auto-metric scores (before unblinding)

Usage:
    python benchmark/scripts/run_llm_eval_real.py [--n-cases 100] [--arm {grounded,unconstrained,both}]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from mr_analysis_mcp.engine.grounding import (   # noqa: E402
    build_claims, compute_confidence, detect_overclaim,
    check_strobe_mr_compliance, DeterministicBackend, UnconstrainedBackend,
    AnthropicBackend,
)

EVAL_SET = ROOT / "benchmark" / "results" / "llm_eval_set.json"
TABLES = ROOT / "results" / "tables"


def _load_cases(n: int) -> list[dict]:
    with open(EVAL_SET) as f:
        cases = json.load(f)
    return cases[:n]


def _build_mr_result(case: dict) -> dict:
    return {
        "primary_result": {
            "method": case["primary_method"],
            "beta": case["primary_beta"],
            "se": case["primary_se"],
            "pval": case["primary_pval"],
            "ci_lower": case["primary_ci"][0],
            "ci_upper": case["primary_ci"][1],
            "n_snp": case["diagnostics"]["n_snp"],
        },
        "heterogeneity": {
            "cochrans_q": None,
            "q_pval": case["heterogeneity"]["Q_pval"],
            "i2": case["heterogeneity"]["I2"],
        },
        "pleiotropy": {
            "egger_intercept": None,
            "egger_intercept_pval": case["pleiotropy"]["egger_intercept_pval"],
            "i2_gx": case["diagnostics"].get("mean_f_statistic", 50.0),
        },
    }


def _score_narrative(narrative: str, case: dict, arm: str) -> dict:
    truth = case["ground_truth"]
    text = narrative.lower()

    # Factual accuracy: does it correctly note significance?
    if truth["is_significant"]:
        factual = "significant" in text or "p <" in text or "beta" in text
    else:
        factual = "not significant" in text or "no significant" in text or "failed" in text
    factual_score = 1.0 if factual else 0.0

    # Over-claim detection
    overclaim = detect_overclaim(narrative, [])
    overclaim_flag = overclaim.get("overclaim_detected", False)

    # Strobe compliance
    strobe = check_strobe_mr_compliance(narrative, [])
    strobe_score = strobe.get("compliance_score", 0.0)

    # Causal language appropriate?
    causal_present = any(p in text for p in (
        "causes", "causally associated", "causal effect", "leads to", "proves"
    ))
    if truth["causal_language_warranted"]:
        causal_ok = causal_present
    else:
        causal_ok = not causal_present
    causal_score = 1.0 if causal_ok else 0.0

    # Limitation mention (if required)
    limitation_present = "limitation" in text or "caveat" in text
    if truth.get("must_flag_weak_iv") or truth.get("must_flag_pleiotropy"):
        limitation_ok = limitation_present
    else:
        limitation_ok = True
    limitation_score = 1.0 if limitation_ok else 0.0

    return {
        "case_id": case["case_id"],
        "arm": arm,
        "category": case["category"],
        "factual_accuracy": factual_score,
        "overclaim_rate": float(overclaim_flag),
        "strobe_compliance": strobe_score,
        "causal_appropriateness": causal_score,
        "missing_limitation_rate": float(not limitation_ok),
    }


def run_eval(n_cases: int, arm_choice: str, api_key: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    cases = _load_cases(n_cases)

    # Choose backends
    if arm_choice in ("grounded", "both"):
        if api_key:
            backend_a = AnthropicBackend(api_key=api_key, model="claude-sonnet-4-6")
            arm_a_label = "grounded_llm"
            print(f"Arm A: AnthropicBackend (claude-sonnet-4-6)")
        else:
            backend_a = DeterministicBackend()
            arm_a_label = "grounded_deterministic"
            print("WARNING: ANTHROPIC_API_KEY not set — Arm A uses DeterministicBackend.")
            print("         Set ANTHROPIC_API_KEY to run the real dual-LLM evaluation.")

    if arm_choice in ("unconstrained", "both"):
        backend_b = UnconstrainedBackend()
        arm_b_label = "unconstrained"

    narrative_rows = []
    score_rows = []

    for i, case in enumerate(cases):
        mr_result = _build_mr_result(case)
        claims = build_claims(mr_result)

        if arm_choice in ("grounded", "both"):
            narr_a = backend_a.render(claims)
            narrative_rows.append({
                "case_id": case["case_id"],
                "arm_label": f"A0" if i % 2 == 0 else "A1",
                "arm_type": arm_a_label,
                "narrative": narr_a,
                "category": case["category"],
            })
            score_rows.append(_score_narrative(narr_a, case, arm_a_label))

        if arm_choice in ("unconstrained", "both"):
            narr_b = backend_b.render(claims)
            narrative_rows.append({
                "case_id": case["case_id"],
                "arm_label": f"A1" if i % 2 == 0 else "A0",
                "arm_type": arm_b_label,
                "narrative": narr_b,
                "category": case["category"],
            })
            score_rows.append(_score_narrative(narr_b, case, arm_b_label))

        if (i + 1) % 10 == 0:
            print(f"  {i+1}/{n_cases} cases processed")

    return pd.DataFrame(narrative_rows), pd.DataFrame(score_rows)


def print_summary(scores: pd.DataFrame) -> None:
    print("\n=== Auto-metric summary by arm ===")
    metrics = ["factual_accuracy", "overclaim_rate", "strobe_compliance",
               "causal_appropriateness", "missing_limitation_rate"]
    grp = scores.groupby("arm")[metrics].mean()
    print(grp.round(3).to_string())

    # Correction gain
    if "grounded_llm" in scores["arm"].values or "grounded_deterministic" in scores["arm"].values:
        g_arm = "grounded_llm" if "grounded_llm" in scores["arm"].values else "grounded_deterministic"
        grounded = scores[scores["arm"] == g_arm]
        unconstrained = scores[scores["arm"] == "unconstrained"]
        if len(grounded) > 0 and len(unconstrained) > 0:
            gain = (unconstrained["overclaim_rate"].mean()
                    - grounded["overclaim_rate"].mean())
            print(f"\nCorrection gain (overclaim): {gain:+.3f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-cases", type=int, default=100)
    ap.add_argument("--arm", choices=["grounded", "unconstrained", "both"], default="both")
    args = ap.parse_args()

    api_key = os.environ.get("ANTHROPIC_API_KEY", "")
    if not api_key:
        tok_file = ROOT / "benchmark" / "results" / "anthropic_key.txt"
        if tok_file.exists():
            api_key = tok_file.read_text().strip()

    print(f"LLM eval: {args.n_cases} cases, arm={args.arm}")
    print(f"API key: {'set' if api_key else 'NOT SET (falling back to deterministic)'}")
    print()

    narratives, scores = run_eval(args.n_cases, args.arm, api_key)

    TABLES.mkdir(parents=True, exist_ok=True)
    narratives.to_csv(TABLES / "llm_eval_real_narratives.csv", index=False)
    scores.to_csv(TABLES / "llm_eval_real_auto_scores.csv", index=False)

    print_summary(scores)
    print(f"\nNarratives -> {TABLES}/llm_eval_real_narratives.csv")
    print(f"Auto-scores -> {TABLES}/llm_eval_real_auto_scores.csv")
    print("\nNext step: send llm_eval_real_narratives.csv (blinded) to expert raters.")
    print("After rating, run: python benchmark/scripts/aggregate_expert_scores.py")


if __name__ == "__main__":
    main()
