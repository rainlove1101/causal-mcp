#!/usr/bin/env python3
"""Batch MR runner over benchmark/datasets/gene_disease_pairs.tsv.

For each gene/exposure-disease pair this performs the full two-sample MR path
(fetch -> harmonise -> IVW/Egger/weighted-median + sensitivity) and writes a
per-pair JSON plus a QC record. Run summarize_batch_results.py afterwards.

Dataset-id conventions in the TSV:
  * "ieu-a-7"                  -> resolved directly via the OpenGWAS API
  * "resolve:keyword|POP"      -> resolved by searching OpenGWAS (largest N)
  * "pqtl:GENE"                -> external pQTL (deCODE/UKB-PPP); not in OpenGWAS,
                                  marked skipped_external unless a local file is
                                  provided via --pqtl-dir GENE.tsv

Usage (from mr_platform/, requires network + OPENGWAS_JWT for real mode):
    python benchmark/scripts/run_batch_pairs.py --mode auto
    python benchmark/scripts/run_batch_pairs.py --mode demo --limit 5
"""

import argparse
import csv
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]          # mr_platform/
sys.path.insert(0, str(ROOT / "src"))

from mr_analysis_mcp.engine.mr_methods import MRInput, run_mr_analysis  # noqa: E402
from mr_analysis_mcp.data.harmonise import (                            # noqa: E402
    harmonise_alleles, extract_harmonised_arrays,
)

DEFAULT_PAIRS = ROOT / "benchmark" / "datasets" / "gene_disease_pairs.tsv"
DEFAULT_OUT = ROOT / "results" / "benchmark_50_pairs"


def _normalise_cols(df):
    """Map OpenGWAS column names to those harmonise expects."""
    if "position" in df.columns and "pos" not in df.columns:
        df["pos"] = df["position"]
    if "p" in df.columns and "pval" not in df.columns:
        df["pval"] = df["p"]
    return df


def _get_client():
    from mr_analysis_mcp.data.opengwas_client import OpenGWASClient
    client = OpenGWASClient()
    return client if client.jwt else None


def _resolve_id(client, spec, population, p_threshold):
    """Resolve a dataset spec to an OpenGWAS id (or None if not resolvable)."""
    if spec.startswith("pqtl:"):
        return None, "skipped_external"        # external pQTL not in OpenGWAS
    if spec.startswith("resolve:"):
        body = spec[len("resolve:"):]
        keyword, _, pop = body.partition("|")
        hits = client.search_gwas_datasets(keyword.strip(), population=(pop or population),
                                           max_results=1)
        if not hits:
            return None, "unresolved"
        return hits[0]["id"], "resolved_by_search"
    return spec, "direct"


def _fetch_exposure(client, gwas_id, population, p_threshold):
    df = client.fetch_full_gwas(gwas_id, pval_threshold=p_threshold,
                                use_tophits=True, population=population)
    return _normalise_cols(df)


def _fetch_outcome(client, gwas_id, snps, population):
    df = client.associations(gwas_id, snps, population=population)
    return _normalise_cols(df)


def _demo_pair(pair):
    """Deterministic synthetic data so the pipeline can run without network."""
    import numpy as np
    rng = np.random.default_rng(abs(hash(pair["pair_id"])) % (2**32))
    n = 20
    bx = rng.normal(0.1, 0.02, n)
    true_effect = {"positive": 0.4, "protective": -0.4, "null": 0.0,
                   "uncertain": 0.1}.get(pair["expected_direction"], 0.2)
    by = true_effect * bx + rng.normal(0, 0.02, n)
    return MRInput(
        beta_exposure=bx, se_exposure=np.full(n, 0.01),
        beta_outcome=by, se_outcome=np.full(n, 0.02),
        snp_ids=[f"rs{i}" for i in range(n)],
        sample_size_exposure=100000, sample_size_outcome=100000,
    )


def run_pair(pair, client, mode, p_threshold, population):
    pid = pair["pair_id"]
    rec = {"pair_id": pid, "gene": pair.get("gene"),
           "exposure_dataset": pair["exposure_dataset"],
           "outcome_dataset": pair["outcome_dataset"],
           "population": pair.get("population", population),
           "expected_direction": pair.get("expected_direction"),
           "positive_control": pair.get("positive_control"),
           "status": "ok", "note": ""}
    pop = pair.get("population", population) or population
    t0 = time.time()

    try:
        if mode == "demo" or client is None:
            mr_in = _demo_pair(pair)
            rec["data_source"] = "demo"
        else:
            exp_id, exp_kind = _resolve_id(client, pair["exposure_dataset"], pop, p_threshold)
            out_id, out_kind = _resolve_id(client, pair["outcome_dataset"], pop, p_threshold)
            if exp_id is None:
                rec.update(status="skipped", note=f"exposure {exp_kind}: {pair['exposure_dataset']}")
                return rec
            if out_id is None:
                rec.update(status="skipped", note=f"outcome {out_kind}: {pair['outcome_dataset']}")
                return rec
            exp = _fetch_exposure(client, exp_id, pop, p_threshold)
            if len(exp) == 0:
                rec.update(status="skipped", note="no exposure instruments")
                return rec
            out = _fetch_outcome(client, out_id, exp["rsid"].astype(str).tolist(), pop)
            harm = harmonise_alleles(exp, out)
            arrays = extract_harmonised_arrays(harm)
            if len(arrays["beta_exposure"]) == 0:
                rec.update(status="skipped", note="no SNPs after harmonisation")
                return rec
            mr_in = MRInput(
                beta_exposure=arrays["beta_exposure"], se_exposure=arrays["se_exposure"],
                beta_outcome=arrays["beta_outcome"], se_outcome=arrays["se_outcome"],
                snp_ids=arrays["snp_ids"],
            )
            rec["data_source"] = "opengwas"
            rec["resolved_exposure_id"] = exp_id
            rec["resolved_outcome_id"] = out_id
            rec["n_harmonised"] = harm["n_harmonised"]

        analysis = run_mr_analysis(mr_in, methods=["ivw", "mr_egger", "weighted_median"])
        p = analysis.primary_result
        rec.update({
            "primary_method": p.method,
            "beta": p.beta, "se": p.se, "pval": p.pval,
            "ci_lower": p.ci_lower, "ci_upper": p.ci_upper,
            "n_snp": analysis.diagnostics.get("n_snp"),
            "mean_f": analysis.diagnostics.get("mean_f_statistic"),
            "weak_iv": analysis.diagnostics.get("weak_instruments_present"),
            "consistent": analysis.diagnostics.get("consistent_across_methods"),
            "I2": analysis.heterogeneity.get("I2"),
            "Q_pval": analysis.heterogeneity.get("Q_pval"),
            "egger_intercept_pval": analysis.pleiotropy.get("egger_intercept_pval"),
            "direction_matches_expected": _direction_match(p.beta, pair.get("expected_direction")),
        })
    except Exception as e:
        rec.update(status="error", note=str(e)[:200])
    finally:
        rec["runtime_sec"] = round(time.time() - t0, 3)
    return rec


def _direction_match(beta, expected):
    if beta is None or expected in (None, "null", "uncertain"):
        return None
    import math
    if isinstance(beta, float) and math.isnan(beta):
        return None
    if expected == "positive":
        return beta > 0
    if expected == "protective":
        return beta < 0
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", default=str(DEFAULT_PAIRS))
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    ap.add_argument("--mode", choices=["auto", "real", "demo"], default="auto")
    ap.add_argument("--p-threshold", type=float, default=5e-8)
    ap.add_argument("--population", default="EUR")
    ap.add_argument("--limit", type=int, default=0, help="run only the first N pairs")
    args = ap.parse_args()

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    client = None if args.mode == "demo" else _get_client()
    mode = "demo" if (args.mode == "demo" or (args.mode == "auto" and client is None)) else "real"
    print(f"Mode: {mode} (client={'yes' if client else 'no'})")

    with open(args.pairs, newline="", encoding="utf-8") as f:
        pairs = list(csv.DictReader(f, delimiter="\t"))
    if args.limit:
        pairs = pairs[:args.limit]

    summary = []
    for i, pair in enumerate(pairs, 1):
        rec = run_pair(pair, client, mode, args.p_threshold, args.population)
        with open(out_dir / f"{pair['pair_id']}.json", "w", encoding="utf-8") as fh:
            json.dump(rec, fh, indent=2, default=str)
        summary.append(rec)
        print(f"[{i}/{len(pairs)}] {pair['pair_id']:9s} {rec['status']:8s} "
              f"beta={rec.get('beta')} p={rec.get('pval')} {rec.get('note','')}")

    with open(out_dir / "_summary.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, default=str)
    n_ok = sum(1 for r in summary if r["status"] == "ok")
    print(f"\nDone: {n_ok}/{len(summary)} pairs analysed. Output: {out_dir}")


if __name__ == "__main__":
    main()
