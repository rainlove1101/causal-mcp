"""Instrument variable selection: LD clumping, F-statistics, Steiger filtering."""

import logging
from typing import List, Optional, Dict, Any, Callable
import pandas as pd
from mr_analysis_mcp.data.chromosomes import normalize_autosome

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
    steiger_filter: bool = False,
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
    4. Record optional Steiger request as unavailable (no filtering)

    Args:
        exposure_gwas: Exposure GWAS summary statistics
        p_threshold: P-value threshold for instrument selection (default: 5e-8)
        ld_clump_kb: LD clumping window in kb
        ld_r2_threshold: LD r² threshold for clumping
        f_stat_threshold: Minimum F-statistic for instrument strength
        steiger_filter: Reserved request; currently unavailable, no variants are filtered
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
    if chr_col in exp:
        exp[chr_col] = exp[chr_col].map(lambda c: normalize_autosome(c) if not pd.isna(c) else None)
    original_n = len(exp)
    if clumping not in {"auto", "opengwas", "local_reference", "distance"}:
        raise ValueError("Unknown clumping mode")
    if clumping == "opengwas" and clumper is None:
        raise ValueError("OpenGWAS LD clumping was explicitly requested but no authenticated backend is available")
    if clumping == "local_reference" and clumper is None:
        raise ValueError("Explicit local reference LD clumping requires an available backend")
    if ld_clump_kb <= 0 or not 0 < ld_r2_threshold <= 1:
        raise ValueError("LD window must be positive and r2 must be in (0, 1]")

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
            "diagnostic": {"error": "No SNPs pass the p-value threshold",
                           "steiger_requested": steiger_filter, "steiger_applied": False,
                           "steiger_results": None,
                           "steiger_skip_reason": "No qualifying instruments; standard Steiger screening is unavailable"},
        }

    # Step 2: LD clumping.
    # Prefer proper LD-based clumping via the injected `clumper` (e.g. OpenGWAS
    # ld/clump on a 1000G panel). Fall back to distance-based pruning otherwise.
    clumping_method = "none"
    clumping_note = ""
    use_ld = clumper is not None and clumping in ("auto", "opengwas", "local_reference")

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
            if clumping in {"opengwas", "local_reference"}:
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
    pre_f_mean = float(exp["f_stat"].mean()) if len(exp) else None
    pre_f_min = float(exp["f_stat"].min()) if len(exp) else None

    exp = exp[exp["f_stat"] >= f_stat_threshold].copy()
    n_after_f = len(exp)
    mean_f = float(exp["f_stat"].mean()) if len(exp) else None
    min_f = float(exp["f_stat"].min()) if len(exp) else None
    logger.info(f"After F-stat filter (F >= {f_stat_threshold}): {n_after_f}/{n_after_ld} SNPs")

    # The former continuous-R2 approximation and cross-SNP P value were not
    # reference-validated and do not support binary/log-rate traits. Keep this
    # optional operation explicitly unavailable instead of altering IV sets.
    steiger_info = None
    steiger_applied = False
    steiger_skip_reason = ('Standard Steiger screening is unavailable: trait-scale-specific R2 and matched reference validation are not implemented'
                           if steiger_filter else 'Not requested')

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
            "steiger_correct": True if steiger_applied else None,
        }
        instruments.append(inst)

    return {
        "n_instruments": len(instruments),
        "instruments": instruments,
        "diagnostic": {
            "n_original": original_n,
            "n_after_p_filter": n_after_p,
            "n_after_ld_clump": n_after_ld,
            "n_after_f_filter": n_after_f,
            "n_final": len(instruments),
            "p_threshold": p_threshold,
            "ld_r2_threshold": ld_r2_threshold,
            "ld_window_kb": ld_clump_kb,
            "mean_f_statistic": mean_f,
            "min_f_statistic": min_f,
            "pre_f_filter_mean_f_statistic": pre_f_mean,
            "pre_f_filter_min_f_statistic": pre_f_min,
            "f_stat_threshold": f_stat_threshold,
            "steiger_requested": steiger_filter,
            "steiger_applied": steiger_applied,
            "steiger_skip_reason": steiger_skip_reason,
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


