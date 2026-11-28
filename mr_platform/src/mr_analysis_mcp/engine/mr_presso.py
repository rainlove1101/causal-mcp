"""MR-PRESSO: Mendelian Randomization Pleiotropy RESidual Sum and Outlier test.

Primary path: R package MRPRESSO via r_bridge.
Fallback: pure-Python vectorised implementation (Verbanck 2018, Nat Genet).
"""

from __future__ import annotations

import logging
from typing import Any, Optional

import numpy as np
import pandas as pd

from mr_analysis_mcp.engine.mr_methods import MRInput, ivw_fixed_effect
from mr_analysis_mcp.engine.r_bridge import r_available, run_r

logger = logging.getLogger(__name__)


def _insufficient_instruments(n_snp):
    reason = f'Too few instruments ({n_snp}); need at least 3 for the Python fallback.'
    return {'available': False, 'method': 'MR-PRESSO unavailable',
            'global_pval': None, 'n_outliers': None, 'outlier_indices': None,
            'distortion_pval': None, 'corrected_beta': None, 'corrected_se': None,
            'reason': reason, 'note': reason, 'status': 'not_assessed'}

_R_SCRIPT = r"""
suppressMessages(library(MRPRESSO))
set.seed(seed)

# MRPRESSO reports p-values that hit the simulation resolution as strings
# like "<0.002"; parse to a numeric upper bound.
parse_p <- function(x) {
  if (is.null(x)) return(NA_real_)
  x <- as.character(x)[1]
  suppressWarnings(as.numeric(sub("^<", "", x)))
}

presso <- tryCatch(
  mr_presso(
    BetaOutcome   = "beta_outcome",
    BetaExposure  = "beta_exposure",
    SdOutcome     = "se_outcome",
    SdExposure    = "se_exposure",
    OUTLIERtest   = TRUE,
    DISTORTIONtest = TRUE,
    data          = mr_data,
    NbDistribution = n_sim,
    SignifThreshold = 0.05
  ),
  error = function(e) list(error = conditionMessage(e))
)

if (!is.null(presso$error)) {
  out <- data.frame(
    error_msg = presso$error, global_pval = NA_real_, n_outliers = NA_integer_,
    outlier_indices = NA_character_, distortion_pval = NA_real_,
    corrected_beta = NA_real_, corrected_se = NA_real_
  )
} else {
  gtest <- presso[["MR-PRESSO results"]][["Global Test"]]
  dtest <- presso[["MR-PRESSO results"]][["Distortion Test"]]
  main  <- presso[["Main MR results"]]

  # Outlier indices come from the Distortion Test (1-based); convert to 0-based.
  outlier_idx <- integer(0)
  if (!is.null(dtest) && !is.null(dtest[["Outliers Indices"]])) {
    oi <- dtest[["Outliers Indices"]]
    if (length(oi) > 0 && !identical(oi, "No significant outliers")) {
      outlier_idx <- as.integer(oi) - 1L
    }
  }

  corr_beta <- NA_real_; corr_se <- NA_real_
  if (!is.null(main) && is.data.frame(main)) {
    cr <- main[grepl("Outlier-corrected", main[["MR Analysis"]], fixed = TRUE), ]
    if (nrow(cr) > 0) {
      corr_beta <- as.numeric(cr[["Causal Estimate"]][1])
      corr_se   <- as.numeric(cr[["Sd"]][1])
    }
  }

  out <- data.frame(
    error_msg       = NA_character_,
    global_pval     = parse_p(gtest$Pvalue),
    n_outliers      = length(outlier_idx),
    outlier_indices = paste(outlier_idx, collapse = ","),
    distortion_pval = if (!is.null(dtest)) parse_p(dtest$Pvalue) else NA_real_,
    corrected_beta  = corr_beta,
    corrected_se    = corr_se
  )
}

write.csv(out, "presso_output.csv", row.names = FALSE)
"""


def run_mr_presso(
    data: MRInput,
    n_sim: int = 1000,
    seed: Optional[int] = None,
    outlier_test: bool = True,
) -> dict[str, Any]:
    """Global test and outlier detection via MR-PRESSO.

    Returns
    -------
    dict with keys:
        available (bool), method (str), global_pval (float),
        n_outliers (int), outlier_indices (list[int]),
        distortion_pval (float|None), corrected_beta (float|None),
        corrected_se (float|None).

    When R is unavailable or MRPRESSO is not installed, falls back to a
    pure-Python implementation of the Verbanck 2018 global RSS test with
    vectorised Monte Carlo simulation.
    """
    if len(data.beta_exposure) < 3:
        return _insufficient_instruments(len(data.beta_exposure))
    if r_available():
        result = _try_r_presso(data, n_sim, seed if seed is not None else 20260615)
        if result is not None:
            return result

    return _python_presso(data, n_sim, seed, outlier_test)


# ---------------------------------------------------------------------------
# R path
# ---------------------------------------------------------------------------

def _try_r_presso(data: MRInput, n_sim: int, seed: int) -> dict[str, Any] | None:
    mr_df = pd.DataFrame({
        "beta_exposure": data.beta_exposure,
        "se_exposure":   data.se_exposure,
        "beta_outcome":  data.beta_outcome,
        "se_outcome":    data.se_outcome,
    })
    script = f"seed <- {seed}\nn_sim <- {n_sim}\n" + _R_SCRIPT

    out = run_r(script, inputs={"mr_data": mr_df}, outputs=["presso_output"])
    if out.get("error") or out.get("presso_output") is None:
        logger.warning("R MRPRESSO failed: %s — falling back to Python", out.get("reason", ""))
        return None

    row = out["presso_output"].iloc[0]
    if pd.notna(row.get("error_msg", None)):
        logger.warning("MRPRESSO R error: %s — falling back", row["error_msg"])
        return None

    indices_str = str(row.get("outlier_indices", ""))
    outlier_indices = (
        [int(x) for x in indices_str.split(",") if x.strip().lstrip("-").isdigit()]
        if indices_str.strip() else []
    )

    return {
        "available": True,
        "method": "MR-PRESSO (R/MRPRESSO)",
        "global_pval": float(row["global_pval"]) if pd.notna(row["global_pval"]) else None,
        "n_outliers": int(row["n_outliers"]) if pd.notna(row["n_outliers"]) else 0,
        "outlier_indices": outlier_indices,
        "distortion_pval": float(row["distortion_pval"]) if pd.notna(row.get("distortion_pval")) else None,
        "corrected_beta": float(row["corrected_beta"]) if pd.notna(row.get("corrected_beta")) else None,
        "corrected_se": float(row["corrected_se"]) if pd.notna(row.get("corrected_se")) else None,
    }


# ---------------------------------------------------------------------------
# Python fallback
# ---------------------------------------------------------------------------

def _python_presso(
    data: MRInput,
    n_sim: int,
    seed: Optional[int],
    outlier_test: bool,
) -> dict[str, Any]:
    """Vectorised Python reimplementation of the MR-PRESSO global test.

    Global statistic: Cochran Q (observed RSS from IVW fit).
    Null distribution: Monte Carlo under H0 (by_sim ~ N(beta_ivw * bx, se_y²)).
    Outlier test: leave-one-out ΔRSS with empirical p (Bonferroni-corrected).
    """
    bx = data.beta_exposure
    by = data.beta_outcome
    by_se = data.se_outcome
    n_snp = len(bx)

    if n_snp < 3:
        return _insufficient_instruments(n_snp)

    # Weights and observed IVW
    weights = (bx ** 2) / (by_se ** 2)
    w_sum = float(np.sum(weights))
    beta_ivw = float(np.sum(weights * by / bx) / w_sum)
    wald_obs = by / bx
    rss_obs = float(np.sum(weights * (wald_obs - beta_ivw) ** 2))

    # Vectorised Monte Carlo: shape (n_sim, n_snp)
    rng = np.random.default_rng(seed)
    noise = rng.normal(0.0, 1.0, (n_sim, n_snp)) * by_se[None, :]
    by_sim = beta_ivw * bx[None, :] + noise        # (n_sim, n_snp)
    wald_sim = by_sim / bx[None, :]                 # (n_sim, n_snp)
    beta_sim = np.sum(weights[None, :] * wald_sim, axis=1) / w_sum  # (n_sim,)
    rss_sim = np.sum(weights[None, :] * (wald_sim - beta_sim[:, None]) ** 2, axis=1)

    global_pval = float(max(np.mean(rss_sim >= rss_obs), 1.0 / n_sim))

    result: dict[str, Any] = {
        "available": True,
        "method": "MR-PRESSO (Python fallback)",
        "global_pval": global_pval,
        "global_rss_obs": rss_obs,
        "n_outliers": 0,
        "outlier_indices": [],
        "distortion_pval": None,
        "corrected_beta": None,
        "corrected_se": None,
    }

    if not outlier_test or n_snp < 4:
        return result

    # Leave-one-out RSS for observed data
    rss_loo_obs = np.empty(n_snp)
    for j in range(n_snp):
        mask = np.arange(n_snp) != j
        w_s, bx_s, by_s = weights[mask], bx[mask], by[mask]
        b_s = np.sum(w_s * by_s / bx_s) / np.sum(w_s)
        rss_loo_obs[j] = np.sum(w_s * (by_s / bx_s - b_s) ** 2)

    delta_obs = rss_obs - rss_loo_obs  # (n_snp,)

    # Simulated leave-one-out RSS (reuse the by_sim already generated)
    rss_loo_sim = np.empty((n_sim, n_snp))
    for j in range(n_snp):
        mask = np.arange(n_snp) != j
        w_s = weights[mask]
        bx_s = bx[mask]
        bys = by_sim[:, mask]
        b_s = np.sum(w_s[None, :] * bys / bx_s[None, :], axis=1) / np.sum(w_s)
        rss_loo_sim[:, j] = np.sum(w_s[None, :] * (bys / bx_s[None, :] - b_s[:, None]) ** 2, axis=1)

    delta_sim = rss_sim[:, None] - rss_loo_sim  # (n_sim, n_snp)
    pvals = np.maximum(np.mean(delta_sim >= delta_obs[None, :], axis=0), 1.0 / n_sim)  # (n_snp,)

    # Bonferroni correction at 5 %
    outlier_indices = [int(j) for j in np.where(pvals * n_snp < 0.05)[0]]
    result["outlier_indices"] = outlier_indices
    result["n_outliers"] = len(outlier_indices)
    result["outlier_pvals"] = pvals.tolist()

    if outlier_indices:
        clean = np.ones(n_snp, dtype=bool)
        for j in outlier_indices:
            clean[j] = False
        clean_input = MRInput(
            beta_exposure=bx[clean],
            se_exposure=data.se_exposure[clean],
            beta_outcome=by[clean],
            se_outcome=by_se[clean],
            snp_ids=[data.snp_ids[i] for i in range(n_snp) if clean[i]],
        )
        clean_ivw = ivw_fixed_effect(clean_input)
        result["corrected_beta"] = float(clean_ivw.beta)
        result["corrected_se"] = float(clean_ivw.se)

        # Distortion test: |corrected - full| vs null distribution
        dist_obs = abs(clean_ivw.beta - beta_ivw)
        # Simulated corrected betas (use same outlier mask)
        w_c, bx_c = weights[clean], bx[clean]
        by_c_sim = by_sim[:, clean]
        beta_c_sim = np.sum(w_c[None, :] * by_c_sim / bx_c[None, :], axis=1) / np.sum(w_c)
        dist_sim = np.abs(beta_c_sim - beta_sim)
        result["distortion_pval"] = float(max(np.mean(dist_sim >= dist_obs), 1.0 / n_sim))

    return result
