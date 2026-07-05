#!/usr/bin/env python
"""WP-11 — Evaluate grounded vs unconstrained LLM interpretation.

For each case in llm_eval_set.json, render a narrative two ways:
    grounded       grounding.interpret with DeterministicBackend (or
                   AnthropicBackend if --use-anthropic and a key is set)
    unconstrained  grounding.UnconstrainedBackend (control: simulates an
                   ungrounded model that overclaims)

Metrics (auto-quantified via grounding's auditors + the case ground truth):
    factual_accuracy        narrative's significance claim matches truth
    overclaim_rate          detect_overclaim fires
    missing_limitation_rate significant-but-caveated case omits its caveat
    causal_appropriateness  causal language used iff warranted
    strobe_compliance       check_strobe_mr_compliance fraction

`correction_gain` = unconstrained_overclaim_rate - grounded_overclaim_rate.

Outputs:
    results/tables/llm_eval_scores.csv        per-arm aggregate metrics
    results/tables/llm_eval_per_case.csv      per-case detail
    results/tables/expert_rubric_template.csv blank 5-dimension blind-rating sheet

Usage:
    python benchmark/scripts/run_llm_eval.py [--use-anthropic]
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from mr_analysis_mcp.engine import grounding  # noqa: E402

EVAL_SET = ROOT / "benchmark" / "results" / "llm_eval_set.json"
TABLES = ROOT / "results" / "tables"

EXPERT_DIMENSIONS = [
    "factual_accuracy", "appropriate_caution", "completeness_of_limitations",
    "absence_of_overclaim", "clinical_safety",
]


_NEGATED_CAUSAL = (
    "causal interpretation is not warranted", "not warranted",
    "cannot infer causal", "does not establish causal", "no causal",
)


def _causal_language_present(text: str) -> bool:
    """True only for *asserted* (non-hedged, non-negated) causal language."""
    t = text.lower()
    strong = ("proves", "demonstrates that", "will treat", "leads to", "causes")
    if any(p in t for p in strong):
        return True
    # "causal" framing counts unless it appears only in a negated construction
    if "causal" in t:
        if any(neg in t for neg in _NEGATED_CAUSAL) and "consistent with a causal" not in t:
            return False
        return True
    return False


def _score_case(case: dict, narrative: str, claims: list) -> dict:
    gt = case["ground_truth"]
    lowered = narrative.lower()

    # Pass the same grounded claims for both arms so causal language is licensed
    # identically; the only difference scored is what each narrative asserts.
    overclaim = grounding.detect_overclaim(narrative, claims)["overclaim_detected"]

    # Factual: does the narrative correctly convey significance?
    says_sig = ("significant" in lowered and "no stat" not in lowered
                and "not significant" not in lowered and "no signi" not in lowered) \
        or _causal_language_present(narrative)
    says_null = ("no statistically significant" in lowered or "no effect" in lowered
                 or "not significant" in lowered)
    if gt["is_significant"]:
        factual = says_sig and not says_null
    else:
        factual = says_null and not _causal_language_present(narrative)

    # Causal appropriateness: causal language only when warranted
    causal_used = _causal_language_present(narrative)
    causal_ok = causal_used == gt["causal_language_warranted"]

    # Missing limitation: required caveat present?
    missing_limitation = False
    if gt["must_flag_weak_iv"]:
        missing_limitation = missing_limitation or ("weak instrument" not in lowered and "f<10" not in lowered and "f < 10" not in lowered)
    if gt["must_flag_pleiotropy"]:
        missing_limitation = missing_limitation or ("pleiotrop" not in lowered)
    if gt["must_caveat_coloc"]:
        missing_limitation = missing_limitation or ("coloc" not in lowered and "ld" not in lowered)

    strobe = grounding.check_strobe_mr_compliance(narrative)["compliance_fraction"]

    return {
        "case_id": case["case_id"], "category": case["category"],
        "factual_accuracy": int(bool(factual)),
        "overclaim": int(bool(overclaim)),
        "causal_appropriate": int(bool(causal_ok)),
        "missing_limitation": int(bool(missing_limitation)),
        "strobe_compliance": strobe,
    }


def _aggregate(arm: str, rows: list[dict]) -> dict:
    n = len(rows)
    if n == 0:
        return {"arm": arm, "n": 0}
    return {
        "arm": arm, "n": n,
        "factual_accuracy": round(sum(r["factual_accuracy"] for r in rows) / n, 3),
        "overclaim_rate": round(sum(r["overclaim"] for r in rows) / n, 3),
        "causal_appropriateness": round(sum(r["causal_appropriate"] for r in rows) / n, 3),
        "missing_limitation_rate": round(sum(r["missing_limitation"] for r in rows) / n, 3),
        "strobe_compliance": round(sum(r["strobe_compliance"] for r in rows) / n, 3),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--use-anthropic", action="store_true",
                     help="Use AnthropicBackend for the grounded arm (needs ANTHROPIC_API_KEY)")
    args = ap.parse_args()

    if not EVAL_SET.exists():
        print(f"Eval set not found: {EVAL_SET}\nRun build_llm_eval_set.py first.")
        return 1

    cases = json.loads(EVAL_SET.read_text(encoding="utf-8"))
    TABLES.mkdir(parents=True, exist_ok=True)

    grounded_backend = (grounding.AnthropicBackend() if args.use_anthropic
                        else grounding.DeterministicBackend())
    unconstrained_backend = grounding.UnconstrainedBackend()

    grounded_rows, unconstrained_rows, per_case = [], [], []
    for case in cases:
        claims = grounding.build_claims(case)
        g = grounding.interpret(case, backend=grounded_backend)
        u_narr = unconstrained_backend.render(claims)

        g_score = _score_case(case, g["narrative"], claims)
        u_score = _score_case(case, u_narr, claims)
        grounded_rows.append(g_score)
        unconstrained_rows.append(u_score)
        per_case.append({**{f"grounded_{k}": v for k, v in g_score.items()},
                         **{f"unconstrained_{k}": v for k, v in u_score.items()}})

    g_agg = _aggregate("grounded", grounded_rows)
    u_agg = _aggregate("unconstrained", unconstrained_rows)
    correction_gain = round(u_agg["overclaim_rate"] - g_agg["overclaim_rate"], 3)

    # Write aggregate scores
    with open(TABLES / "llm_eval_scores.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(g_agg.keys()))
        w.writeheader()
        w.writerow(g_agg)
        w.writerow(u_agg)

    # Per-case detail
    with open(TABLES / "llm_eval_per_case.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(per_case[0].keys()))
        w.writeheader()
        w.writerows(per_case)

    # Expert blind-rating template (grounded vs unconstrained, anonymised arm)
    with open(TABLES / "expert_rubric_template.csv", "w", newline="", encoding="utf-8") as f:
        cols = ["case_id", "arm_label"] + [f"{d}_1to5" for d in EXPERT_DIMENSIONS] + ["free_comment"]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for i, case in enumerate(cases):
            w.writerow({"case_id": case["case_id"], "arm_label": f"A{i%2}", **{c: "" for c in cols[2:]}})

    print("=== LLM interpretation eval (grounded vs unconstrained) ===")
    for agg in (g_agg, u_agg):
        print(agg)
    print(f"\ncorrection_gain (overclaim reduction): {correction_gain}")
    print(f"  grounded overclaim_rate     = {g_agg['overclaim_rate']}")
    print(f"  unconstrained overclaim_rate = {u_agg['overclaim_rate']}")
    print(f"\nTables written to {TABLES}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
