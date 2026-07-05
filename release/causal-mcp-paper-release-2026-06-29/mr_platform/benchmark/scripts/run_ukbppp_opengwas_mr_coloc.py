#!/usr/bin/env python
"""Run real UKB-PPP cis-pQTL MR and coloc against an OpenGWAS outcome.

Inputs are produced by ``extract_ukbppp_cis_pqtl.py``. The script fetches
regional outcome summary statistics from OpenGWAS, aligns variants by
GRCh37-like ``chr:pos`` coordinates and alleles, then writes reproducible
MR/coloc result tables.

Usage from mr_platform/:
    python benchmark/scripts/run_ukbppp_opengwas_mr_coloc.py --genes PCSK9 IL6R
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from mr_analysis_mcp.data.harmonise import harmonise_alleles, extract_harmonised_arrays  # noqa: E402
from mr_analysis_mcp.data.opengwas_client import OpenGWASClient  # noqa: E402
from mr_analysis_mcp.engine.coloc import coloc_abf  # noqa: E402
from mr_analysis_mcp.engine.mr_methods import MRInput, run_mr_analysis  # noqa: E402


PQTLS = ROOT / "data" / "external_pqtl" / "processed"
TABLES = ROOT / "results" / "tables"
DEFAULT_OUTCOME = "ieu-a-7"


def _normalise_gene(gene: str) -> str:
    gene = gene.upper().strip()
    if gene not in {"PCSK9", "IL6R"}:
        raise ValueError(f"Unsupported gene {gene!r}; expected PCSK9 or IL6R")
    return gene


def _variant_key(chr_value: object, pos_value: object) -> str:
    return f"{str(chr_value).replace('chr', '')}:{int(float(pos_value))}"


def _prepare_pqtl(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    if "oa" not in out.columns:
        if "oa_y" in out.columns:
            out["oa"] = out["oa_y"]
        elif "ALLELE0" in out.columns:
            out["oa"] = out["ALLELE0"]
    out["variant_key"] = [_variant_key(c, p) for c, p in zip(out["chr"], out["pos"])]
    out["rsid"] = out["variant_key"]
    out["ea"] = out["ea"].astype(str).str.upper()
    out["oa"] = out["oa"].astype(str).str.upper()
    out["pval"] = pd.to_numeric(out["pval"], errors="coerce")
    for col in ["beta", "se", "eaf", "n"]:
        if col in out.columns:
            out[col] = pd.to_numeric(out[col], errors="coerce")
    return out


def _prepare_outcome(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["variant_key"] = [_variant_key(c, p) for c, p in zip(out["chr"], out["position"])]
    out["opengwas_rsid"] = out["rsid"].astype(str)
    out["rsid"] = out["variant_key"]
    out["ea"] = out["ea"].astype(str).str.upper()
    out["oa"] = out["oa"].astype(str).str.upper()
    out["pval"] = pd.to_numeric(out["p"], errors="coerce")
    for col in ["beta", "se", "eaf", "n"]:
        if col in out.columns:
            out[col] = pd.to_numeric(out[col], errors="coerce")
    return out


def _fetch_region_with_retry(
    client: OpenGWASClient,
    outcome_id: str,
    region: str,
    retries: int = 3,
) -> pd.DataFrame:
    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            return client.associations_in_region(outcome_id, region)
        except Exception as exc:  # OpenGWAS occasionally closes long requests.
            last_error = exc
            if attempt < retries:
                time.sleep(3 * attempt)
    raise RuntimeError(f"OpenGWAS region fetch failed for {region}: {last_error}") from last_error


def _harmonise(exposure: pd.DataFrame, outcome: pd.DataFrame) -> tuple[dict, dict]:
    harm = harmonise_alleles(
        exposure[["rsid", "ea", "oa", "beta", "se", "pval", "eaf"]].copy(),
        outcome[["rsid", "ea", "oa", "beta", "se", "pval", "eaf"]].copy(),
    )
    arrays = extract_harmonised_arrays(harm)
    return harm, arrays


def _mr_rows(gene: str, arrays: dict, exposure_n: int | None, outcome_id: str) -> tuple[list[dict], dict]:
    if len(arrays["snp_ids"]) == 0:
        return [], {}
    mr_input = MRInput(
        beta_exposure=arrays["beta_exposure"],
        se_exposure=arrays["se_exposure"],
        beta_outcome=arrays["beta_outcome"],
        se_outcome=arrays["se_outcome"],
        snp_ids=arrays["snp_ids"],
        sample_size_exposure=exposure_n,
    )
    result = run_mr_analysis(
        mr_input,
        methods=["ivw", "mr_egger", "weighted_median", "weighted_mode"],
        n_bootstrap=1000,
        outcome_is_binary=True,
        seed=20260615,
    )
    rows = []
    for method in result.results:
        rows.append({
            "gene": gene,
            "outcome_id": outcome_id,
            "method": method.method,
            "beta": method.beta,
            "se": method.se,
            "pval": method.pval,
            "ci_lower": method.ci_lower,
            "ci_upper": method.ci_upper,
            "or": method.or_,
            "or_ci_lower": method.or_ci_lower,
            "or_ci_upper": method.or_ci_upper,
            "n_snp": method.n_snp,
        })
    return rows, {
        "primary_method": result.primary_result.method if result.primary_result else None,
        "primary_beta": result.primary_result.beta if result.primary_result else np.nan,
        "primary_se": result.primary_result.se if result.primary_result else np.nan,
        "primary_pval": result.primary_result.pval if result.primary_result else np.nan,
        "primary_or": result.primary_result.or_ if result.primary_result else np.nan,
        "primary_or_ci_lower": result.primary_result.or_ci_lower if result.primary_result else np.nan,
        "primary_or_ci_upper": result.primary_result.or_ci_upper if result.primary_result else np.nan,
        "mean_f_statistic": result.diagnostics.get("mean_f_statistic"),
        "min_f_statistic": result.diagnostics.get("min_f_statistic"),
        "heterogeneity_q": result.heterogeneity.get("Q_statistic"),
        "heterogeneity_p": result.heterogeneity.get("Q_pval"),
        "heterogeneity_i2": result.heterogeneity.get("I2"),
        "egger_intercept_pval": result.pleiotropy.get("egger_intercept_pval"),
    }


def run_gene(gene: str, client: OpenGWASClient, outcome_id: str) -> tuple[dict, list[dict]]:
    gene = _normalise_gene(gene)
    cis_path = PQTLS / f"{gene.lower()}_ukbppp_cis_pqtl.csv"
    inst_path = PQTLS / f"{gene.lower()}_ukbppp_cis_instruments.csv"
    if not cis_path.exists() or not inst_path.exists():
        raise FileNotFoundError(f"Missing extracted UKB-PPP files for {gene}; run extract_ukbppp_cis_pqtl.py first")

    cis = _prepare_pqtl(pd.read_csv(cis_path))
    inst = _prepare_pqtl(pd.read_csv(inst_path))
    region = f"{int(cis['chr'].iloc[0])}:{int(cis['pos'].min())}-{int(cis['pos'].max())}"

    outcome_raw = _fetch_region_with_retry(client, outcome_id, region)
    outcome = _prepare_outcome(outcome_raw)
    outcome_path = PQTLS / f"{gene.lower()}_{outcome_id}_opengwas_region.csv"
    outcome.to_csv(outcome_path, index=False)

    inst_harm, inst_arrays = _harmonise(inst, outcome)
    coloc_harm, coloc_arrays = _harmonise(cis, outcome)

    inst_detail = pd.DataFrame(inst_harm["harmonised_snps"])
    inst_detail_path = PQTLS / f"{gene.lower()}_ukbppp_{outcome_id}_harmonised_instruments.csv"
    inst_detail.to_csv(inst_detail_path, index=False)

    coloc_detail = pd.DataFrame(coloc_harm["harmonised_snps"])
    coloc_detail_path = PQTLS / f"{gene.lower()}_ukbppp_{outcome_id}_coloc_variants.csv"
    coloc_detail.to_csv(coloc_detail_path, index=False)

    exposure_n = int(pd.to_numeric(cis.get("n"), errors="coerce").dropna().median()) if "n" in cis.columns else None
    mr_method_rows, mr_primary = _mr_rows(gene, inst_arrays, exposure_n, outcome_id)

    coloc = None
    if len(coloc_arrays["snp_ids"]) > 0:
        coloc = coloc_abf(
            beta1=coloc_arrays["beta_exposure"],
            se1=coloc_arrays["se_exposure"],
            beta2=coloc_arrays["beta_outcome"],
            se2=coloc_arrays["se_outcome"],
            snp_ids=coloc_arrays["snp_ids"],
            sd_prior1=0.15,
            sd_prior2=0.20,
        )

    summary = {
        "gene": gene,
        "outcome_id": outcome_id,
        "outcome_trait": str(outcome_raw["trait"].iloc[0]) if "trait" in outcome_raw.columns and len(outcome_raw) else "",
        "region": region,
        "pqtl_cis_variants": len(cis),
        "outcome_region_variants": len(outcome),
        "instrument_candidates": len(inst),
        "instrument_overlap_variants": inst_harm["n_original"],
        "harmonised_instruments": len(inst_arrays["snp_ids"]),
        "instrument_unmatched_in_outcome": len(inst) - inst_harm["n_original"],
        "instrument_removed": inst_harm["n_removed"],
        "coloc_overlap_variants": coloc_harm["n_original"],
        "coloc_harmonised_variants": len(coloc_arrays["snp_ids"]),
        "coloc_removed": coloc_harm["n_removed"],
        **mr_primary,
        "coloc_pp_h0": coloc.pp_h0 if coloc else np.nan,
        "coloc_pp_h1": coloc.pp_h1 if coloc else np.nan,
        "coloc_pp_h2": coloc.pp_h2 if coloc else np.nan,
        "coloc_pp_h3": coloc.pp_h3 if coloc else np.nan,
        "coloc_pp_h4": coloc.pp_h4 if coloc else np.nan,
        "coloc_pp_h4_conditional": coloc.pp_h4_conditional if coloc else np.nan,
        "coloc_best_variant": coloc.best_snp if coloc else None,
        "coloc_best_variant_pp_h4": coloc.best_snp_pp_h4 if coloc else np.nan,
        "outcome_region_file": str(outcome_path),
        "harmonised_instrument_file": str(inst_detail_path),
        "coloc_variant_file": str(coloc_detail_path),
    }
    return summary, mr_method_rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--genes", nargs="+", default=["PCSK9", "IL6R"])
    parser.add_argument("--outcome-id", default=DEFAULT_OUTCOME)
    parser.add_argument("--out", type=Path, default=TABLES / "ukbppp_opengwas_pqtl_mr_coloc_results.csv")
    parser.add_argument("--methods-out", type=Path, default=TABLES / "ukbppp_opengwas_pqtl_mr_methods.csv")
    args = parser.parse_args()

    TABLES.mkdir(parents=True, exist_ok=True)
    PQTLS.mkdir(parents=True, exist_ok=True)

    summaries: list[dict] = []
    methods: list[dict] = []
    with OpenGWASClient() as client:
        for gene in args.genes:
            summary, method_rows = run_gene(gene, client, args.outcome_id)
            summaries.append(summary)
            methods.extend(method_rows)
            print(
                f"{summary['gene']}: MR n={summary['harmonised_instruments']}, "
                f"coloc n={summary['coloc_harmonised_variants']}, "
                f"PP.H4={summary['coloc_pp_h4']:.4g}"
            )

    pd.DataFrame(summaries).to_csv(args.out, index=False)
    pd.DataFrame(methods).to_csv(args.methods_out, index=False)
    print(f"Wrote {args.out}")
    print(f"Wrote {args.methods_out}")


if __name__ == "__main__":
    main()
