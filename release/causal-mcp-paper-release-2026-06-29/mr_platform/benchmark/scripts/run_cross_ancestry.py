#!/usr/bin/env python
"""WP-9 — Cross-ancestry MR comparison (EUR vs EAS).

For a pair, run the same exposure->outcome MR in two ancestries and report
direction concordance, IV transferability (fraction of EUR instruments present
in EAS), and the post-harmonisation retention rate.

Pairs are resolved per ancestry: the TSV's exposure/outcome specs may use
`resolve:keyword|EAS` to pick an EAS dataset. For direct ids the same id is
used in both arms (population only affects LD/proxy reference).

Outputs:
    results/tables/cross_ancestry_summary.csv
    results/figures/cross_ancestry_beta.png  (if matplotlib present)

Usage:
    python benchmark/scripts/run_cross_ancestry.py --pairs pair_055,pair_056
    python benchmark/scripts/run_cross_ancestry.py --exposure ieu-a-2 --outcome ieu-a-7
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from mr_analysis_mcp.engine.mr_methods import MRInput, run_mr_analysis  # noqa: E402
from mr_analysis_mcp.data.harmonise import harmonise_alleles, extract_harmonised_arrays  # noqa: E402

TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"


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


def _run_arm(client, exp_id, out_id, population, p_threshold):
    exp = _normalise(client.fetch_full_gwas(exp_id, pval_threshold=p_threshold,
                                            use_tophits=True, population=population))
    if len(exp) == 0:
        return None
    exp_rsids = exp["rsid"].astype(str).tolist()
    out = _normalise(client.associations(out_id, exp_rsids, population=population))
    harm = harmonise_alleles(exp, out)
    arrays = extract_harmonised_arrays(harm)
    if len(arrays["beta_exposure"]) < 2:
        return None
    mr_in = MRInput(
        beta_exposure=arrays["beta_exposure"], se_exposure=arrays["se_exposure"],
        beta_outcome=arrays["beta_outcome"], se_outcome=arrays["se_outcome"],
        snp_ids=arrays["snp_ids"],
    )
    analysis = run_mr_analysis(mr_in, methods=["ivw", "weighted_median"])
    p = analysis.primary_result
    return {
        "exp_rsids": set(exp_rsids), "kept_rsids": set(arrays["snp_ids"]),
        "n_exposure_iv": len(exp_rsids), "n_harmonised": len(arrays["beta_exposure"]),
        "beta": p.beta, "se": p.se, "pval": p.pval,
    }


def run_cross_ancestry(client, label, exp_eur, out_eur, exp_eas, out_eas, p_threshold):
    eur = _run_arm(client, exp_eur, out_eur, "EUR", p_threshold)
    eas = _run_arm(client, exp_eas, out_eas, "EAS", p_threshold)
    rec = {"pair": label, "exp_eur": exp_eur, "out_eur": out_eur,
           "exp_eas": exp_eas, "out_eas": out_eas}
    if eur is None or eas is None:
        rec["status"] = "incomplete"
        rec["note"] = f"EUR={'ok' if eur else 'fail'} EAS={'ok' if eas else 'fail'}"
        return rec

    transfer = len(eur["exp_rsids"] & eas["exp_rsids"]) / max(1, len(eur["exp_rsids"]))
    rec.update({
        "status": "ok",
        "beta_eur": round(eur["beta"], 4), "pval_eur": eur["pval"],
        "beta_eas": round(eas["beta"], 4), "pval_eas": eas["pval"],
        "direction_concordant": bool(np.sign(eur["beta"]) == np.sign(eas["beta"])),
        "iv_transferability": round(transfer, 3),
        "n_iv_eur": eur["n_exposure_iv"], "n_iv_eas": eas["n_exposure_iv"],
        "harmonise_retention_eur": round(eur["n_harmonised"] / max(1, eur["n_exposure_iv"]), 3),
        "harmonise_retention_eas": round(eas["n_harmonised"] / max(1, eas["n_exposure_iv"]), 3),
    })
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", default="", help="Comma-separated pair_ids from the TSV")
    ap.add_argument("--exposure", default="", help="EUR exposure id (also EAS unless --exposure-eas)")
    ap.add_argument("--outcome", default="", help="EUR outcome id (also EAS unless --outcome-eas)")
    ap.add_argument("--exposure-eas", default="", help="EAS exposure id (distinct EAS-ancestry study)")
    ap.add_argument("--outcome-eas", default="", help="EAS outcome id (distinct EAS-ancestry study)")
    ap.add_argument("--tsv", default=str(ROOT / "benchmark" / "datasets" / "gene_disease_pairs.tsv"))
    ap.add_argument("--p-threshold", type=float, default=5e-8)
    args = ap.parse_args()

    from mr_analysis_mcp.data.opengwas_client import OpenGWASClient
    client = OpenGWASClient()
    if not client.jwt:
        print("No OPENGWAS_JWT — cannot run cross-ancestry.")
        return 1

    jobs = []
    if args.exposure and args.outcome:
        jobs.append(("manual", args.exposure, args.outcome,
                     args.exposure_eas or args.exposure,
                     args.outcome_eas or args.outcome))
    if args.pairs:
        want = set(args.pairs.split(","))
        with open(args.tsv, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if row["pair_id"] in want:
                    exp_eur = _resolve(client, row["exposure_dataset"], "EUR")
                    out_eur = _resolve(client, row["outcome_dataset"], "EUR")
                    # EAS arm: prefer an EAS-resolved dataset, else same id
                    exp_eas = _resolve(client, row["exposure_dataset"], "EAS") or exp_eur
                    out_eas = _resolve(client, row["outcome_dataset"], "EAS") or out_eur
                    if exp_eur and out_eur:
                        jobs.append((row["pair_id"], exp_eur, out_eur, exp_eas, out_eas))

    if not jobs:
        print("No jobs. Provide --exposure/--outcome or --pairs.")
        return 1

    recs = []
    for label, ee, oe, ea, oa in jobs:
        print(f"Running cross-ancestry for {label} ...")
        try:
            recs.append(run_cross_ancestry(client, label, ee, oe, ea, oa, args.p_threshold))
        except Exception as e:
            recs.append({"pair": label, "status": "error", "note": str(e)[:120]})

    TABLES.mkdir(parents=True, exist_ok=True)
    out_csv = TABLES / "cross_ancestry_summary.csv"
    fields = sorted({k for r in recs for k in r.keys()})
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(recs)

    print(f"\nCross-ancestry summary -> {out_csv}")
    for r in recs:
        print(r)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
