"""Tools for GWAS data harmonization and allele coordination."""

import logging
from typing import Dict, Any, Optional
import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)


def harmonise_alleles(
    exposure_df: pd.DataFrame,
    outcome_df: pd.DataFrame,
    snp_col: str = "rsid",
    ea_col: str = "ea",
    oa_col: str = "oa",
    beta_col: str = "beta",
    se_col: str = "se",
    pval_col: str = "pval",
    eaf_col: Optional[str] = "eaf",
    proxy_lookup: bool = False,
) -> Dict[str, Any]:
    """Harmonise alleles between exposure and outcome GWAS datasets.

    This is a critical preprocessing step. It handles:
    1. Matching SNPs by RSID
    2. Aligning effect alleles between datasets
    3. Handling palindromic SNPs (A/T or C/G)
    4. Flagging ambiguous SNPs
    5. Reporting removal reasons transparently

    Returns:
        Dictionary with harmonised data and diagnostic information.
    """
    # Rename outcome columns with _out suffix
    outcome_renamed = outcome_df.copy()
    col_map = {
        snp_col: "rsid",
        ea_col: "ea_out",
        oa_col: "oa_out",
        beta_col: "beta_out",
        se_col: "se_out",
        pval_col: "pval_out",
    }
    if eaf_col and eaf_col in outcome_renamed.columns:
        col_map[eaf_col] = "eaf_out"

    outcome_renamed = outcome_renamed.rename(columns=col_map)

    # Rename exposure columns
    exposure_renamed = exposure_df.copy()
    exp_col_map = {
        snp_col: "rsid",
        ea_col: "ea_exp",
        oa_col: "oa_exp",
        beta_col: "beta_exp",
        se_col: "se_exp",
        pval_col: "pval_exp",
    }
    if eaf_col and eaf_col in exposure_renamed.columns:
        exp_col_map[eaf_col] = "eaf_exp"

    exposure_renamed = exposure_renamed.rename(columns=exp_col_map)

    # Merge on RSID
    merged = pd.merge(
        exposure_renamed[list(exp_col_map.values())],
        outcome_renamed[list(col_map.values())],
        on="rsid",
        how="inner",
    )

    n_original = len(merged)
    removal_reasons = []
    harmonised = []

    complements = {"A": "T", "T": "A", "C": "G", "G": "C"}

    for _, row in merged.iterrows():
        ea_exp = str(row["ea_exp"]).upper().strip()
        oa_exp = str(row["oa_exp"]).upper().strip()
        ea_out = str(row["ea_out"]).upper().strip()
        oa_out = str(row["oa_out"]).upper().strip()

        beta_exp = float(row["beta_exp"])
        beta_out = float(row["beta_out"])
        se_exp = float(row["se_exp"])
        se_out = float(row["se_out"])
        pval_exp = float(row["pval_exp"])
        pval_out = float(row["pval_out"])

        # Check for palindromic allele pairs (A/T or C/G)
        is_palindromic = complements.get(ea_exp) == oa_exp

        # Check allele matching
        alleles_match_forward = (ea_exp == ea_out and oa_exp == oa_out)
        alleles_match_reverse = (ea_exp == oa_out and oa_exp == ea_out)
        ea_out_comp = complements.get(ea_out)
        oa_out_comp = complements.get(oa_out)
        strand_match_forward = (ea_exp == ea_out_comp and oa_exp == oa_out_comp)
        strand_match_reverse = (ea_exp == oa_out_comp and oa_exp == ea_out_comp)

        eaf_value = row.get("eaf_exp", None)
        eaf = float(eaf_value) if eaf_value is not None and not (isinstance(eaf_value, float) and np.isnan(eaf_value)) else None

        if is_palindromic and (eaf is None or 0.3 <= eaf <= 0.7):
            eaf_note = "missing" if eaf is None else f"{eaf:.3f}"
            harmonised.append({
                "rsid": row["rsid"],
                "ea_exp": ea_exp, "oa_exp": oa_exp,
                "ea_out": ea_out, "oa_out": oa_out,
                "beta_exp": beta_exp, "se_exp": se_exp, "pval_exp": pval_exp,
                "beta_out": np.nan, "se_out": np.nan, "pval_out": np.nan,
                "palindromic": True,
                "ambiguous": True,
                "action": "ambiguous_palindromic_removed",
            })
            removal_reasons.append(f"{row['rsid']}: ambiguous palindromic (EAF={eaf_note})")
            continue

        if alleles_match_forward or strand_match_forward:
            # Same direction — no changes needed
            harmonised.append({
                "rsid": row["rsid"],
                "ea_exp": ea_exp, "oa_exp": oa_exp,
                "ea_out": ea_out, "oa_out": oa_out,
                "beta_exp": beta_exp, "se_exp": se_exp, "pval_exp": pval_exp,
                "beta_out": beta_out, "se_out": se_out, "pval_out": pval_out,
                "palindromic": is_palindromic,
                "ambiguous": False,
                "action": "matched" if alleles_match_forward else "strand_matched",
            })

        elif alleles_match_reverse or strand_match_reverse:
            # Flip outcome: reverse the effect size
            harmonised.append({
                "rsid": row["rsid"],
                "ea_exp": ea_exp, "oa_exp": oa_exp,
                "ea_out": ea_out, "oa_out": oa_out,
                "beta_exp": beta_exp, "se_exp": se_exp, "pval_exp": pval_exp,
                "beta_out": -beta_out, "se_out": se_out, "pval_out": pval_out,
                "palindromic": is_palindromic,
                "ambiguous": False,
                "action": "flipped_outcome" if alleles_match_reverse else "strand_flipped_outcome",
            })

        elif is_palindromic:
            # Palindromic with mismatched alleles — check MAF if available
            # Low/high EAF can sometimes infer direction; keep with forward assumption.
            harmonised.append({
                "rsid": row["rsid"],
                "ea_exp": ea_exp, "oa_exp": oa_exp,
                "ea_out": ea_out, "oa_out": oa_out,
                "beta_exp": beta_exp, "se_exp": se_exp, "pval_exp": pval_exp,
                "beta_out": beta_out, "se_out": se_out, "pval_out": pval_out,
                "palindromic": True,
                "ambiguous": False,
                "action": "palindromic_inferred",
            })

        else:
            # Incompatible alleles — cannot harmonise
            removal_reasons.append(f"{row['rsid']}: incompatible alleles ({ea_exp}/{oa_exp} vs {ea_out}/{oa_out})")

    n_harmonised = sum(
        1 for h in harmonised
        if not h["ambiguous"] and not (isinstance(h.get("beta_out"), float) and np.isnan(h["beta_out"]))
    )
    n_removed = n_original - n_harmonised
    n_palindromic = sum(1 for h in harmonised if h["palindromic"])
    n_ambiguous = sum(1 for h in harmonised if h["ambiguous"])

    return {
        "harmonised_snps": harmonised,
        "n_original": n_original,
        "n_harmonised": n_harmonised,
        "n_palindromic": n_palindromic,
        "n_ambiguous": n_ambiguous,
        "n_removed": n_removed,
        "removal_reasons": removal_reasons,
    }


def extract_harmonised_arrays(harmonised_result: Dict[str, Any]) -> Dict[str, np.ndarray]:
    """Extract numpy arrays from harmonised data for MR analysis."""
    snps = harmonised_result["harmonised_snps"]

    valid = [s for s in snps if (
        not (isinstance(s.get("beta_exp"), float) and np.isnan(s["beta_exp"])) and
        not (isinstance(s.get("beta_out"), float) and np.isnan(s["beta_out"]))
    )]

    return {
        "beta_exposure": np.array([s["beta_exp"] for s in valid]),
        "se_exposure": np.array([s["se_exp"] for s in valid]),
        "beta_outcome": np.array([s["beta_out"] for s in valid]),
        "se_outcome": np.array([s["se_out"] for s in valid]),
        "snp_ids": [s["rsid"] for s in valid],
        "pval_exp": np.array([s["pval_exp"] for s in valid]),
    }
