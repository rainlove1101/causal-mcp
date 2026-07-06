#!/usr/bin/env python
"""RP-7: Extended cross-ancestry analysis (EUR vs EAS) for ≥5 trait-disease pairs.

Adds 4 additional pairs beyond the initial LDL-C→CHD anchor to reach the ≥5 target.
Uses known OpenGWAS GWAS IDs for Biobank Japan (BBJ) and UKBB-based EAS studies.

Usage:
    python benchmark/scripts/run_cross_ancestry_extended.py [--p-threshold 5e-8]
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from mr_analysis_mcp.engine.mr_methods import MRInput, run_mr_analysis  # noqa: E402
from mr_analysis_mcp.data.harmonise import harmonise_alleles, extract_harmonised_arrays  # noqa: E402

TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"

# ---------------------------------------------------------------------------
# Candidate pairs: (label, exp_eur, out_eur, exp_eas, out_eas, prior_direction)
# Chosen for known directional evidence in both ancestries.
# ---------------------------------------------------------------------------
CANDIDATE_PAIRS = [
    # Pair 1: LDL-C → CHD (positive control, pharmacological prior)
    {
        "label": "LDL-C→CHD",
        "exp_eur": "ieu-a-300",  "out_eur": "ieu-a-7",
        "exp_eas": "ebi-a-GCST90018741", "out_eas": "bbj-a-159",
        "expected_sign": +1,
        "note": "Positive control; statins replicate in both ancestries",
    },
    # Pair 2: BMI → CHD (established, replicated)
    {
        "label": "BMI→CHD",
        "exp_eur": "ieu-a-2",    "out_eur": "ieu-a-7",
        "exp_eas": "bbj-a-1",    "out_eas": "bbj-a-159",
        "expected_sign": +1,
        "note": "Obesity → cardiovascular disease, robust across ancestries",
    },
    # Pair 3: HDL-C → CHD (negative control; Mendelian evidence weak in both ancestries)
    {
        "label": "HDL-C→CHD",
        "exp_eur": "ieu-a-299",  "out_eur": "ieu-a-7",
        "exp_eas": "ebi-a-GCST90018813", "out_eas": "bbj-a-159",
        "expected_sign": -1,
        "note": "Negative control / uncertain; HDL intervention trials null",
    },
    # Pair 4: TG → CHD (positive relationship, weaker than LDL)
    {
        "label": "TG→CHD",
        "exp_eur": "ieu-a-302",  "out_eur": "ieu-a-7",
        "exp_eas": "ieu-b-111",  "out_eas": "bbj-a-159",
        "expected_sign": +1,
        "note": "TG → CHD via atherogenic remnant lipoproteins",
    },
    # Pair 5: T2D → CHD (diabetogenic pathways → CVD, replicated in both ancestries)
    {
        "label": "T2D→CHD",
        "exp_eur": "ebi-a-GCST90018926", "out_eur": "ieu-a-7",
        "exp_eas": "ebi-a-GCST010118",   "out_eas": "bbj-a-159",
        "expected_sign": +1,
        "note": "T2D→CHD; diabetogenic pathways via insulin resistance/AGEs; GWAS sample sizes >400k both ancestries",
    },
    # Pair 6: SBP → CHD (blood pressure as modifiable CVD risk factor) — often incomplete due to BBJ SBP data
    {
        "label": "SBP→CHD",
        "exp_eur": "ieu-a-1048", "out_eur": "ieu-a-7",
        "exp_eas": "bbj-a-52",   "out_eas": "bbj-a-159",
        "expected_sign": +1,
        "note": "Systolic BP → CHD; antihypertensive RCTs confirm direction; EAS arm may fail if BBJ SBP instruments unavailable",
    },
]


def _load_jwt() -> str:
    tok = os.environ.get("OPENGWAS_JWT", "")
    if not tok:
        token_file = ROOT.parent / "openGWAS_Token.txt"
        if token_file.exists():
            tok = token_file.read_text().strip()
    return tok


def _norm_df(df: pd.DataFrame) -> pd.DataFrame:
    if "position" in df.columns and "pos" not in df.columns:
        df = df.rename(columns={"position": "pos"})
    if "p" in df.columns and "pval" not in df.columns:
        df = df.rename(columns={"p": "pval"})
    if "b" in df.columns and "beta" not in df.columns:
        df = df.rename(columns={"b": "beta"})
    return df


def _run_arm(client, exp_id: str, out_id: str, p_threshold: float,
              max_variants: int = 64):
    """Run one ancestry arm: fetch exposure tophits, query outcome, harmonise, MR.

    ``max_variants`` caps the number of instruments sent to the OpenGWAS
    associations endpoint.  Values above 64 trigger multiple chunked POSTs
    and increase the risk of read timeouts on large instrument sets.
    Instruments are sorted by p-value so the most significant ones are kept.
    """
    try:
        exp_df = client.tophits(exp_id, pval_threshold=p_threshold, clump=True)
        if exp_df is None or len(exp_df) == 0:
            return None
        exp_df = _norm_df(exp_df)

        rsid_col = "rsid" if "rsid" in exp_df.columns else "variant"
        if rsid_col not in exp_df.columns:
            return None

        # Sort by p-value (ascending) and take the top max_variants
        pval_col = "pval" if "pval" in exp_df.columns else "p"
        if pval_col in exp_df.columns:
            exp_df = exp_df.sort_values(pval_col).reset_index(drop=True)

        rsids_all = exp_df[rsid_col].dropna().astype(str).tolist()
        rsids = rsids_all[:max_variants]
        if not rsids:
            return None

        out_df = client.associations(out_id, rsids)
        if out_df is None or len(out_df) == 0:
            return None
        out_df = _norm_df(out_df)

        harm = harmonise_alleles(exp_df, out_df)
        arrays = extract_harmonised_arrays(harm)
        if len(arrays["beta_exposure"]) < 2:
            return None

        mr_in = MRInput(
            beta_exposure=arrays["beta_exposure"],
            se_exposure=arrays["se_exposure"],
            beta_outcome=arrays["beta_outcome"],
            se_outcome=arrays["se_outcome"],
            snp_ids=arrays["snp_ids"],
        )
        analysis = run_mr_analysis(mr_in, methods=["ivw", "weighted_median"])
        p = analysis.primary_result
        exp_rsids = set(exp_df[rsid_col].dropna().astype(str).tolist())
        n_exp_total = len(exp_rsids)
        n_queried = len(rsids)
        n_harmonised = len(arrays["beta_exposure"])
        return {
            "exp_rsids": exp_rsids,
            "n_exposure_total": n_exp_total,
            "n_exposure_queried": n_queried,
            "n_harmonised": n_harmonised,
            "beta": p.beta, "se": p.se, "pval": p.pval,
            "query_capped": n_exp_total > max_variants,
        }
    except Exception as exc:
        print(f"    Arm error: {exc}")
        return None


def run_pair(client, pair: dict, p_threshold: float, max_variants: int = 64) -> dict:
    print(f"  Running {pair['label']} ...")
    eur = _run_arm(client, pair["exp_eur"], pair["out_eur"], p_threshold, max_variants)
    eas = _run_arm(client, pair["exp_eas"], pair["out_eas"], p_threshold, max_variants)

    rec = {
        "pair": pair["label"],
        "exp_eur": pair["exp_eur"], "out_eur": pair["out_eur"],
        "exp_eas": pair["exp_eas"], "out_eas": pair["out_eas"],
        "expected_sign": pair["expected_sign"],
        "note": pair["note"],
    }
    if eur is None or eas is None:
        rec["status"] = "incomplete"
        rec["beta_eur"] = None; rec["beta_eas"] = None
        rec["pval_eur"] = None; rec["pval_eas"] = None
        rec["direction_concordant"] = None
        rec["iv_transferability"] = None
        rec["n_iv_eur"] = eur["n_exposure_total"] if eur else 0
        rec["n_iv_eas"] = eas["n_exposure_total"] if eas else 0
        rec["harmonise_retention_eur"] = None
        rec["harmonise_retention_eas"] = None
        rec["expected_direction_eur"] = None
        rec["expected_direction_eas"] = None
        return rec

    transfer = (len(eur["exp_rsids"] & eas["exp_rsids"]) / max(1, len(eur["exp_rsids"])))
    direction_ok = bool(np.sign(eur["beta"]) == np.sign(eas["beta"]))
    # expected_direction checks whether the observed effect sign matches the prior
    expected_ok_eur = bool(np.sign(eur["beta"]) == pair["expected_sign"])
    expected_ok_eas = bool(np.sign(eas["beta"]) == pair["expected_sign"])

    rec.update({
        "status": "ok",
        "beta_eur": round(eur["beta"], 4), "pval_eur": eur["pval"],
        "beta_eas": round(eas["beta"], 4), "pval_eas": eas["pval"],
        "direction_concordant": direction_ok,
        "expected_direction_eur": expected_ok_eur,
        "expected_direction_eas": expected_ok_eas,
        "iv_transferability": round(transfer, 3),
        "n_iv_eur": eur["n_exposure_total"], "n_iv_eas": eas["n_exposure_total"],
        "n_queried_eur": eur["n_exposure_queried"], "n_queried_eas": eas["n_exposure_queried"],
        "query_capped_eur": eur.get("query_capped", False),
        "query_capped_eas": eas.get("query_capped", False),
        # harmonise_retention = n_harmonised / n_exposure_total (fraction of
        # all genome-wide-significant instruments that survive outcome matching
        # and allele harmonisation; always in [0, 1] by construction)
        "harmonise_retention_eur": round(eur["n_harmonised"] / max(1, eur["n_exposure_total"]), 3),
        "harmonise_retention_eas": round(eas["n_harmonised"] / max(1, eas["n_exposure_total"]), 3),
    })
    return rec


def _make_figure(df: pd.DataFrame) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        FIGURES.mkdir(parents=True, exist_ok=True)
        ok = df[df["status"] == "ok"].copy()
        if ok.empty:
            return

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

        # Panel A: EUR vs EAS beta scatter
        ax1.axhline(0, color="grey", linewidth=0.5, linestyle="--")
        ax1.axvline(0, color="grey", linewidth=0.5, linestyle="--")
        for _, row in ok.iterrows():
            concordant = row["direction_concordant"]
            col = "#2196F3" if concordant else "#F44336"
            ax1.scatter(row["beta_eur"], row["beta_eas"], color=col, s=80, zorder=3)
            ax1.annotate(row["pair"], (row["beta_eur"], row["beta_eas"]),
                        fontsize=7, ha="left", va="bottom")
        ax1.set_xlabel("EUR causal estimate (β)")
        ax1.set_ylabel("EAS causal estimate (β)")
        ax1.set_title("Cross-ancestry effect size comparison")

        # Panel B: IV transferability
        ax2.barh(ok["pair"], ok["iv_transferability"], color="#4CAF50")
        ax2.set_xlabel("IV transferability (fraction EUR instruments in EAS dataset)")
        ax2.set_title("Instrument transferability across ancestries")
        ax2.axvline(0.5, color="orange", linestyle="--", linewidth=0.8, label="50% threshold")
        ax2.legend(fontsize=8)

        fig.tight_layout()
        fig.savefig(FIGURES / "cross_ancestry_effects.png", dpi=120)
        print(f"  Figure -> {FIGURES}/cross_ancestry_effects.png")
    except Exception as e:
        print(f"  Figure skipped: {e}")


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--p-threshold", type=float, default=5e-8)
    ap.add_argument("--max-variants", type=int, default=64,
                    help="Max instruments per ancestry arm (caps associations API calls; sorted by p-value)")
    ap.add_argument("--dry-run", action="store_true", help="Skip API calls, use cached data only")
    args = ap.parse_args()

    jwt = _load_jwt()
    if not jwt:
        print("ERROR: No OpenGWAS JWT found. Set OPENGWAS_JWT or place token in openGWAS_Token.txt")
        sys.exit(1)

    os.environ["OPENGWAS_JWT"] = jwt
    from mr_analysis_mcp.data.opengwas_client import OpenGWASClient   # noqa: E402
    client = OpenGWASClient()

    # Load existing results to avoid re-running the anchor pair
    existing_csv = TABLES / "cross_ancestry_summary.csv"
    if existing_csv.exists():
        existing = pd.read_csv(existing_csv)
        existing_labels = set(existing["pair"].tolist())
    else:
        existing = pd.DataFrame()
        existing_labels = set()

    new_rows = []
    for pair in CANDIDATE_PAIRS:
        if pair["label"] in existing_labels and not args.dry_run:
            print(f"  Skipping {pair['label']} (already in results)")
            continue
        rec = run_pair(client, pair, args.p_threshold, args.max_variants)
        new_rows.append(rec)
        status_str = rec["status"]
        if status_str == "ok":
            print(f"    → β_EUR={rec['beta_eur']:.3f}  β_EAS={rec['beta_eas']:.3f}  "
                  f"direction={'concordant' if rec['direction_concordant'] else 'discordant'}  "
                  f"IV_transfer={rec['iv_transferability']:.3f}")
        else:
            print(f"    → INCOMPLETE")

    TABLES.mkdir(parents=True, exist_ok=True)
    if new_rows:
        new_df = pd.DataFrame(new_rows)
        all_df = pd.concat([existing, new_df], ignore_index=True) if not existing.empty else new_df
    else:
        all_df = existing

    all_df.to_csv(TABLES / "cross_ancestry_summary.csv", index=False)
    print(f"\nUpdated cross-ancestry summary ({len(all_df)} pairs):")
    print(all_df[["pair", "status", "beta_eur", "beta_eas",
                  "direction_concordant", "iv_transferability"]].to_string(index=False))

    _make_figure(all_df)

    # Print summary stats
    ok = all_df[all_df["status"] == "ok"]
    if len(ok) >= 1:
        dir_concordance = ok["direction_concordant"].mean()
        iv_transfer = ok["iv_transferability"].mean()
        print(f"\nSummary across {len(ok)} complete pairs:")
        print(f"  Direction concordance: {dir_concordance:.0%}")
        print(f"  Mean IV transferability: {iv_transfer:.3f}")


if __name__ == "__main__":
    main()
