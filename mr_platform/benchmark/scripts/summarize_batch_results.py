#!/usr/bin/env python3
"""Summarise batch MR results into a CSV table + headline statistics.

Reads the per-pair JSON files written by run_batch_pairs.py and produces:
  * results/tables/real_world_validation_summary.csv
  * a printed summary (n analysed, % significant, positive-control recovery,
    direction-concordance among pairs with an expected direction).

Usage (from mr_platform/):
    python benchmark/scripts/summarize_batch_results.py
"""

import argparse
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_IN = ROOT / "results" / "benchmark_50_pairs"
DEFAULT_OUT = ROOT / "results" / "tables" / "real_world_validation_summary.csv"

COLUMNS = [
    "pair_id", "gene", "exposure_dataset", "outcome_dataset", "population",
    "expected_direction", "positive_control", "status", "data_source",
    "primary_method", "beta", "se", "pval", "ci_lower", "ci_upper",
    "n_snp", "mean_f", "weak_iv", "consistent", "I2", "Q_pval",
    "egger_intercept_pval", "direction_matches_expected", "runtime_sec", "note",
]


def _is_sig(r, alpha=0.05):
    p = r.get("pval")
    return isinstance(p, (int, float)) and p < alpha


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="in_dir", default=str(DEFAULT_IN))
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    args = ap.parse_args()

    in_dir = Path(args.in_dir)
    recs = []
    summ = in_dir / "_summary.json"
    if summ.exists():
        recs = json.loads(summ.read_text(encoding="utf-8"))
    else:
        for fp in sorted(in_dir.glob("*.json")):
            if fp.name.startswith("_"):
                continue
            recs.append(json.loads(fp.read_text(encoding="utf-8")))

    if not recs:
        print(f"No result JSONs found in {in_dir}. Run run_batch_pairs.py first.")
        return

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, extrasaction="ignore")
        w.writeheader()
        for r in recs:
            w.writerow(r)

    analysed = [r for r in recs if r.get("status") == "ok"]
    sig = [r for r in analysed if _is_sig(r)]
    pos_controls = [r for r in analysed if str(r.get("positive_control")).lower() == "true"]
    pos_recovered = [r for r in pos_controls if _is_sig(r)]
    dir_known = [r for r in analysed if r.get("direction_matches_expected") is not None]
    dir_ok = [r for r in dir_known if r.get("direction_matches_expected")]

    print(f"CSV written: {out_path}")
    print(f"Pairs total            : {len(recs)}")
    print(f"Analysed (status=ok)   : {len(analysed)}")
    print(f"Skipped/error          : {len(recs) - len(analysed)}")
    print(f"Significant (p<0.05)   : {len(sig)} / {len(analysed)}")
    if pos_controls:
        print(f"Positive-control recall: {len(pos_recovered)}/{len(pos_controls)} "
              f"({100*len(pos_recovered)/len(pos_controls):.0f}%)")
    if dir_known:
        print(f"Direction concordance  : {len(dir_ok)}/{len(dir_known)} "
              f"({100*len(dir_ok)/len(dir_known):.0f}%) among pairs with an expected direction")


if __name__ == "__main__":
    main()
