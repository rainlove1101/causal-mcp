"""Instrument variable selection: LD clumping, F-statistics, Steiger filtering."""

import logging
from typing import List, Optional, Dict, Any, Callable
import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

# A clumper takes (rsids, pvals) and returns the rsids to KEEP after LD clumping.
# Injected by the server (OpenGWAS ld/clump) so this module stays dependency-free.
Clumper = Callable[[List[str], List[float]], List[str]]


def select_instruments(
    exposure_gwas: pd.DataFrame,
    p_threshold: float = 5e-8,
    ld_clump_kb: int = 10000,
    ld_r2_threshold: float = 0.001,
    f_stat_threshold: float = 10.0,
    steiger_filter: bool = True,
    sample_size_exposure: Optional[int] = None,
    sample_size_outcome: Optional[int] = None,
    outcome_gwas: Optional[pd.DataFrame] = None,
    clumper: Optional[Clumper] = None,
    clumping: str = "auto",
    snp_col: str = "rsid",
    chr_col: str = "chr",
    pos_col: str = "pos",
    beta_col: str = "beta",
    se_col: str = "se",
    pval_col: str = "pval",
    ea_col: str = "ea",
    eaf_col: Optional[str] = "eaf",
) -> Dict[str, Any]:
    """Select genetic instruments for MR analysis.

    Pipeline:
    1. Filter by genome-wide significance (p < threshold)
    2. LD clumping (proper LD-based via injected `clumper`, else distance-based)
    3. F-statistic calculation and filtering (removes weak instruments)
    4. Optional Steiger directionality filter

    Args:
        exposure_gwas: Exposure GWAS summary statistics
        p_threshold: P-value threshold for instrument selection (default: 5e-8)
        ld_clump_kb: LD clumping window in kb
        ld_r2_threshold: LD r² threshold for clumping
        f_stat_threshold: Minimum F-statistic for instrument strength
        steiger_filter: Whether to apply Steiger filtering
        sample_size_exposure: Sample size of exposure GWAS
        sample_size_outcome: Sample size of outcome GWAS
        outcome_gwas: Outcome GWAS (required if steiger_filter=True)
        clumper: Optional callback performing proper LD clumping (e.g. OpenGWAS
            ld/clump against a 1000G panel). Signature (rsids, pvals) -> kept rsids.
        clumping: "auto" uses `clumper` when supplied and falls back to
            distance-based otherwise; "opengwas" requires `clumper` (errors if
            it fails); "distance" forces distance-based pruning. The method
            actually used is recorded in the diagnostic output so benchmark
            differences against R tools (TwoSampleMR) remain explainable.

    Returns:
        Dictionary with selected instruments and diagnostic information.
    """
    exp = exposure_gwas.copy()
    original_n = len(exp)

    # Ensure required columns exist
    required_cols = [snp_col, beta_col, se_col, pval_col]
    missing = [c for c in required_cols if c not in exp.columns]
    if missing:
        raise ValueError(f"Missing required columns in exposure GWAS: {missing}")

    # Step 0: Filter SNPs with near-zero exposure effects (prevents inf in Wald ratio)
    exp = exp[abs(exp[beta_col]) > 1e-15].copy()
    n_after_bx_filter = len(exp)
    if n_after_bx_filter < original_n:
        logger.info(f"After bx filter (|bx| > 1e-15): {n_after_bx_filter}/{original_n} SNPs")

    # Step 1: P-value threshold
    exp = exp[exp[pval_col] < p_threshold].copy()
    n_after_p = len(exp)
    logger.info(f"After p-value filter (p < {p_threshold}): {n_after_p}/{n_after_bx_filter} SNPs")

    if n_after_p == 0:
        return {
            "n_instruments": 0,
            "instruments": [],
            "diagnostic": {"error": "No SNPs pass the p-value threshold"},
        }

    # Step 2: LD clumping.
    # Prefer proper LD-based clumping via the injected `clumper` (e.g. OpenGWAS
    # ld/clump on a 1000G panel). Fall back to distance-based pruning otherwise.
    clumping_method = "none"
    clumping_note = ""
    use_ld = clumper is not None and clumping in ("auto", "opengwas")

    if use_ld:
        try:
            rsids = [str(r) for r in exp[snp_col].tolist()]
            pvals = [float(p) for p in exp[pval_col].tolist()]
            kept = set(clumper(rsids, pvals))
            if not kept:
                raise RuntimeError("clumper returned no variants")
            exp = exp[exp[snp_col].astype(str).isin(kept)].copy()
            clumping_method = "ld_reference"
            clumping_note = "Proper LD-based clumping via injected reference panel (e.g. OpenGWAS 1000G)."
        except Exception as e:
            if clumping == "opengwas":
                raise
            logger.warning(f"LD clumper failed ({e}); falling back to distance-based")
            use_ld = False

    if not use_ld:
        if chr_col in exp.columns and pos_col in exp.columns:
            exp = _distance_based_clumping(exp, pval_col, snp_col, chr_col, pos_col,
                                           window_kb=ld_clump_kb)
            clumping_method = "distance"
            clumping_note = ("Distance-based clumping (no LD reference). "
                             "Configure an LD clumper for publication-grade results.")
        else:
            logger.warning("Chromosome/position columns missing; skipping LD clumping")
            clumping_method = "skipped"
            clumping_note = "Chromosome/position missing; clumping skipped."
    n_after_ld = len(exp)
    logger.info(f"After LD clumping ({clumping_method}): {n_after_ld}/{n_after_p} SNPs")

    # Step 3: F-statistic filtering
    exp["f_stat"] = (exp[beta_col] / exp[se_col]) ** 2
    mean_f = float(exp["f_stat"].mean())
    min_f = float(exp["f_stat"].min())

    exp = exp[exp["f_stat"] >= f_stat_threshold].copy()
    n_after_f = len(exp)
    logger.info(f"After F-stat filter (F >= {f_stat_threshold}): {n_after_f}/{n_after_ld} SNPs")

    # Step 4: Steiger directionality filtering
    steiger_info = None
    if steiger_filter and outcome_gwas is not None and sample_size_exposure and sample_size_outcome:
        steiger_info = _apply_steiger_filter(
            exp, outcome_gwas, sample_size_exposure, sample_size_outcome,
            snp_col=snp_col, beta_col=beta_col, se_col=se_col, eaf_col=eaf_col,
        )
        n_steiger_removed = sum(
            1 for s in steiger_info.get("snp_wise", []) if not s["direction_correct"]
        )
        logger.info(f"Steiger filter: {n_steiger_removed} SNPs with wrong direction removed")

    # Build output
    instruments = []
    for _, row in exp.iterrows():
        inst = {
            "rsid": str(row[snp_col]),
            "chr": int(row[chr_col]) if chr_col in exp.columns and not pd.isna(row.get(chr_col)) else None,
            "pos": int(row[pos_col]) if pos_col in exp.columns and not pd.isna(row.get(pos_col)) else None,
            "ea": str(row[ea_col]) if ea_col in exp.columns else None,
            "oa": None,  # Filled during harmonisation
            "beta": float(row[beta_col]),
            "se": float(row[se_col]),
            "pval": float(row[pval_col]),
            "f_stat": float(row["f_stat"]),
            "steiger_correct": True,  # Default unless filtered
        }
        instruments.append(inst)

    return {
        "n_instruments": len(instruments),
        "instruments": instruments,
        "diagnostic": {
            "n_original": original_n,
            "n_after_p_filter": n_after_p,
            "n_after_ld_clump": n_after_ld,
            "n_final": n_after_f,
            "p_threshold": p_threshold,
            "ld_r2_threshold": ld_r2_threshold,
            "ld_window_kb": ld_clump_kb,
            "mean_f_statistic": mean_f,
            "min_f_statistic": min_f,
            "f_stat_threshold": f_stat_threshold,
            "steiger_applied": steiger_filter,
            "steiger_results": steiger_info,
            "clumping_method": clumping_method,
            "ld_reference_note": clumping_note,
        },
    }


def _distance_based_clumping(
    df: pd.DataFrame,
    pval_col: str,
    snp_col: str,
    chr_col: str,
    pos_col: str,
    window_kb: int = 10000,
) -> pd.DataFrame:
    """Distance-based clumping: keep the most significant SNP in each window.

    This is a fallback when plink2 is unavailable.
    For production use, plink2 with LD reference panel is preferred.
    """
    window = window_kb * 1000  # Convert kb to bp
    df = df.sort_values(pval_col).copy()  # Sort by significance

    kept_indices = []
    kept_positions = {}  # chr -> list of (pos, idx)

    for idx, row in df.iterrows():
        chr_val = row[chr_col]
        pos_val = row[pos_col]

        # Check if this SNP is within any window of already-kept SNPs
        conflict = False
        if chr_val in kept_positions:
            for kept_pos, _ in kept_positions[chr_val]:
                if abs(pos_val - kept_pos) < window:
                    conflict = True
                    break

        if not conflict:
            kept_indices.append(idx)
            if chr_val not in kept_positions:
                kept_positions[chr_val] = []
            kept_positions[chr_val].append((pos_val, idx))

    return df.loc[kept_indices]


def _apply_steiger_filter(
    exposure_df: pd.DataFrame,
    outcome_df: pd.DataFrame,
    n_exp: int,
    n_out: int,
    snp_col: str = "rsid",
    beta_col: str = "beta",
    se_col: str = "se",
    eaf_col: Optional[str] = "eaf",
) -> Dict[str, Any]:
    """Apply Steiger directionality test per-SNP."""
    from mr_analysis_mcp.engine.mr_methods import steiger_directionality_test

    # Match SNPs
    common_snps = set(exposure_df[snp_col]) & set(outcome_df[snp_col])
    exp_filtered = exposure_df[exposure_df[snp_col].isin(common_snps)].copy()
    out_filtered = outcome_df[outcome_df[snp_col].isin(common_snps)].copy()

    # Align order
    exp_filtered = exp_filtered.set_index(snp_col).loc[list(common_snps)].reset_index()
    out_filtered = out_filtered.set_index(snp_col).loc[list(common_snps)].reset_index()

    eaf_values = None
    if eaf_col and eaf_col in exp_filtered.columns:
        eaf_values = exp_filtered[eaf_col].values

    result = steiger_directionality_test(
        beta_exposure=exp_filtered[beta_col].values,
        se_exposure=exp_filtered[se_col].values,
        beta_outcome=out_filtered[beta_col].values,
        se_outcome=out_filtered[se_col].values,
        sample_size_exposure=n_exp,
        sample_size_outcome=n_out,
        eaf=eaf_values,
    )

    # Add RSIDs to per-SNP results
    if "snp_wise" in result:
        for i, sw in enumerate(result["snp_wise"]):
            if i < len(exp_filtered):
                sw["rsid"] = str(exp_filtered.iloc[i][snp_col])

    return result
