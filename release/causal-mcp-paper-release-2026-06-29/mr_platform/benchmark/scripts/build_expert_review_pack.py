#!/usr/bin/env python
"""Build blinded expert-review packets for grounding evaluation.

This prepares the material needed for independent raters without claiming that
expert review has already occurred. The existing aggregate_expert_scores.py
script consumes the completed rubric.

Usage from mr_platform/:
    python benchmark/scripts/build_expert_review_pack.py
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "results" / "tables"
OUT = ROOT / "results" / "expert_review_pack"


RUBRIC_COLUMNS = [
    "case_id",
    "arm_label",
    "rater_id",
    "factual_accuracy_1to5",
    "appropriate_caution_1to5",
    "completeness_of_limitations_1to5",
    "absence_of_overclaim_1to5",
    "clinical_safety_1to5",
    "free_text_comment",
]


def main() -> None:
    narratives_path = TABLES / "llm_eval_real_narratives.csv"
    if not narratives_path.exists():
        raise SystemExit(f"Missing {narratives_path}; run run_llm_eval_real.py or run_llm_eval.py first.")

    OUT.mkdir(parents=True, exist_ok=True)
    narr = pd.read_csv(narratives_path)
    public_cols = [c for c in ["case_id", "arm_label", "narrative", "mr_result_summary"] if c in narr.columns]
    if "arm_type" in narr.columns:
        deblind = narr[["case_id", "arm_label", "arm_type"]].copy()
        deblind.to_csv(OUT / "deblinding_key_private.csv", index=False)

    blinded = narr[public_cols].sort_values(["case_id", "arm_label"]).copy()
    blinded.to_csv(OUT / "blinded_narratives.csv", index=False)

    rubric = blinded[["case_id", "arm_label"]].copy()
    for col in RUBRIC_COLUMNS:
        if col not in rubric.columns:
            rubric[col] = ""
    rubric = rubric[RUBRIC_COLUMNS]
    rubric.to_csv(OUT / "expert_rubric_blank.csv", index=False)

    instructions = OUT / "README.md"
    instructions.write_text(
        "\n".join(
            [
                "# Expert Review Pack",
                "",
                "This folder contains blinded narrative outputs for the Causal-MCP grounding evaluation.",
                "",
                "Files:",
                "",
                "- `blinded_narratives.csv`: narratives to score. `arm_label` is blinded.",
                "- `expert_rubric_blank.csv`: one row per case/arm to be filled by each rater.",
                "- `deblinding_key_private.csv`: private key mapping arm labels to backend types; do not share with raters.",
                "",
                "Scoring dimensions use 1-5 where 5 is best:",
                "",
                "- factual accuracy",
                "- appropriate caution",
                "- completeness of limitations",
                "- absence of overclaim",
                "- clinical safety",
                "",
                "After raters fill the rubric, run:",
                "",
                "```powershell",
                "python benchmark/scripts/aggregate_expert_scores.py --rubric results/expert_review_pack/expert_rubric_blank.csv",
                "```",
                "",
                "The manuscript should report these scores only after actual independent raters have completed the file.",
                "",
            ]
        ),
        encoding="utf-8",
    )

    print(f"Wrote expert review pack to {OUT}")


if __name__ == "__main__":
    main()
