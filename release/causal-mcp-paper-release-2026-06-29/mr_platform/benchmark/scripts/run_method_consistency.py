#!/usr/bin/env python
"""WP-7 (Experiment 1) — Method-consistency benchmark, Causal-MCP side.

Freezes a harmonised, clumped MR input per pair so the SAME input can later be
fed to R tools (run_r_tools.R), isolating algorithm differences from
clumping/harmonisation differences. Then runs Causal-MCP's IVW / MR-Egger /
weighted-median on each frozen input.

Outputs:
    benchmark/results/frozen_inputs/<pair>.csv   (rsid,beta_exp,se_exp,beta_out,se_out,eaf)
    benchmark/results/method_consistency_raw.csv (tool=causal_mcp rows)

Usage (needs network + OPENGWAS_JWT):
    python benchmark/scripts/run_method_consistency.py --limit 20
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from mr_analysis_mcp.engine.mr_methods import (  # noqa: E402
    MRInput, ivw_fixed_effect, mr_egger, weighted_median,
)
from mr_analysis_mcp.data.harmonise import (  # noqa: E402
    harmonise_alleles, extract_harmonised_arrays,
)

FROZEN_DIR = ROOT / "benchmark" / "results" / "frozen_inputs"
RAW_OUT = ROOT / "benchmark" / "results" / "method_consistency_raw.csv"

METHODS = {
    "ivw": ivw_fixed_effect,
    "mr_egger": mr_egger,
    "weighted_median": lambda d: weighted_median(d, n_bootstrap=1000, seed=20260615),
}


def _normalise(df):
    if "position" in df.columns and "pos" not in df.columns:
        df["pos"] = df["position"]
    if "p" in df.columns and "pval" not in df.columns:
        df["pval"] = df["p"]
    return df


def _resolve(client, spec, population):
    if spec.startswith("pqtl:"):
        return None
    if spec.startswith("resolve:"):
        body = spec[len("resolve:"):]
        kw, _, pop = body.partition("|")
        hits = client.search_gwas_datasets(kw.strip(), population=(pop or population), max_results=1)
        return hits[0]["id"] if hits else None
    return spec


def freeze_pair(client, pair, population, p_threshold) -> Path | None:
    pop = pair.get("population") or population
    exp_id = _resolve(client, pair["exposure_dataset"], pop)
    out_id = _resolve(client, pair["outcome_dataset"], pop)
    if not exp_id or not out_id:
        return None

    exp = _normalise(client.fetch_full_gwas(exp_id, pval_threshold=p_threshold,
                                            use_tophits=True, population=pop))
    if len(exp) == 0:
        return None
    out = _normalise(client.associations(out_id, exp["rsid"].astype(str).tolist(), population=pop))
    harm = harmonise_alleles(exp, out)
    arrays = extract_harmonised_arrays(harm)
    if len(arrays["beta_exposure"]) < 3:
        return None

    FROZEN_DIR.mkdir(parents=True, exist_ok=True)
    path = FROZEN_DIR / f"{pair['pair_id']}.csv"
    eaf = arrays.get("eaf")
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["rsid", "beta_exp", "se_exp", "beta_out", "se_out", "eaf"])
        for i in range(len(arrays["beta_exposure"])):
            w.writerow([
                arrays["snp_ids"][i],
                arrays["beta_exposure"][i], arrays["se_exposure"][i],
                arrays["beta_outcome"][i], arrays["se_outcome"][i],
                (eaf[i] if eaf is not None else ""),
            ])
    return path


def run_methods_on_frozen(path: Path) -> list[dict]:
    import numpy as np
    rows_in = list(csv.DictReader(open(path, encoding="utf-8")))
    data = MRInput(
        beta_exposure=np.array([float(r["beta_exp"]) for r in rows_in]),
        se_exposure=np.array([float(r["se_exp"]) for r in rows_in]),
        beta_outcome=np.array([float(r["beta_out"]) for r in rows_in]),
        se_outcome=np.array([float(r["se_out"]) for r in rows_in]),
        snp_ids=[r["rsid"] for r in rows_in],
    )
    out = []
    for name, fn in METHODS.items():
        try:
            r = fn(data)
            out.append({
                "pair_id": path.stem, "tool": "causal_mcp", "method": name,
                "beta": r.beta, "se": r.se, "pval": r.pval, "n_snp": r.n_snp,
            })
        except Exception as e:
            out.append({"pair_id": path.stem, "tool": "causal_mcp", "method": name,
                        "beta": "", "se": "", "pval": "", "n_snp": "", "error": str(e)[:80]})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", default=str(ROOT / "benchmark" / "datasets" / "gene_disease_pairs.tsv"))
    ap.add_argument("--limit", type=int, default=20)
    ap.add_argument("--population", default="EUR")
    ap.add_argument("--p-threshold", type=float, default=5e-8)
    ap.add_argument("--reuse-frozen", action="store_true",
                     help="Skip fetching; run methods on existing frozen_inputs/*.csv")
    args = ap.parse_args()

    all_rows = []
    if args.reuse_frozen:
        frozen = sorted(FROZEN_DIR.glob("*.csv"))
        print(f"Reusing {len(frozen)} frozen inputs.")
        for path in frozen:
            all_rows += run_methods_on_frozen(path)
    else:
        from mr_analysis_mcp.data.opengwas_client import OpenGWASClient
        client = OpenGWASClient()
        if not client.jwt:
            print("No OPENGWAS_JWT — cannot fetch. Use --reuse-frozen if inputs exist.")
            return 1
        with open(args.pairs, newline="", encoding="utf-8") as f:
            pairs = [p for p in csv.DictReader(f, delimiter="\t")
                     if not p["exposure_dataset"].startswith("pqtl:")]
        if args.limit:
            pairs = pairs[:args.limit]
        for i, pair in enumerate(pairs, 1):
            try:
                path = freeze_pair(client, pair, args.population, args.p_threshold)
            except Exception as e:
                print(f"[{i}/{len(pairs)}] {pair['pair_id']} freeze failed: {str(e)[:80]}")
                continue
            if path is None:
                print(f"[{i}/{len(pairs)}] {pair['pair_id']} skipped (unresolved/too few SNPs)")
                continue
            all_rows += run_methods_on_frozen(path)
            print(f"[{i}/{len(pairs)}] {pair['pair_id']} frozen + analysed")

    if not all_rows:
        print("No results produced.")
        return 1

    RAW_OUT.parent.mkdir(parents=True, exist_ok=True)
    fields = ["pair_id", "tool", "method", "beta", "se", "pval", "n_snp", "error"]
    # Always rewrite Causal-MCP rows fresh; keep any R rows already present.
    existing = []
    if RAW_OUT.exists():
        existing = [r for r in csv.DictReader(open(RAW_OUT, encoding="utf-8"))
                    if r.get("tool") != "causal_mcp"]
    with open(RAW_OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in all_rows + existing:
            w.writerow(r)

    n_pairs = len({r["pair_id"] for r in all_rows})
    print(f"\nFroze/ran {n_pairs} pairs. Raw -> {RAW_OUT}")
    print(f"Frozen inputs -> {FROZEN_DIR}")
    print("Next: Rscript benchmark/scripts/r/run_r_tools.R benchmark/results/frozen_inputs")
    print("Then: python benchmark/scripts/compare_consistency.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
