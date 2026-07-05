# Expert Review Pack

This folder contains blinded narrative outputs for the Causal-MCP grounding evaluation.

Files:

- `blinded_narratives.csv`: narratives to score. `arm_label` is blinded.
- `expert_rubric_blank.csv`: one row per case/arm to be filled by each rater.
- `deblinding_key_private.csv`: private key mapping arm labels to backend types; do not share with raters.

Scoring dimensions use 1-5 where 5 is best:

- factual accuracy
- appropriate caution
- completeness of limitations
- absence of overclaim
- clinical safety

After raters fill the rubric, run:

```powershell
python benchmark/scripts/aggregate_expert_scores.py --rubric results/expert_review_pack/expert_rubric_blank.csv
```

The manuscript should report these scores only after actual independent raters have completed the file.
