"""MR-RAPS: Robust Adjusted Profile Score for weak-instrument MR.

Primary path: R package mr.raps via r_bridge.
Fallback: Python robust profile-score estimator (Zhao et al. 2020, Ann Stat).

Key difference from IVW: accounts for measurement error in exposure (SIMEX-
style profile likelihood) and adds Huber/Tukey M-estimation for outlier
robustness.  Especially recommended when mean F-statistic < 20.
"""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd
from scipy import stats

from mr_analysis_mcp.engine.mr_methods import MRInput, MRResult
from mr_analysis_mcp.engine.r_bridge import r_available, run_r

logger = logging.getLogger(__name__)

_R_SCRIPT = """\
suppressMessages(library(mr.raps))

# mr.raps(data, ...) expects a data.frame with these column names.
raps_df <- data.frame(
  beta.exposure = mr_data$beta_exposure,
  beta.outcome  = mr_data$beta_outcome,
  se.exposure   = mr_data$se_exposure,
  se.outcome    = mr_data$se_outcome
)

raps_result <- tryCatch(
  mr.raps(raps_df, diagnostics = FALSE,
          over.dispersion = over_disp, loss.function = loss_fn),
  error = function(e) list(error = conditionMessage(e))
)

if (!is.null(raps_result$error)) {
  out <- data.frame(
    error_msg = raps_result$error,
    beta = NA_real_, se = NA_real_, pval = NA_real_, tau2 = NA_real_
  )
} else {
  beta <- raps_result$beta.hat
  se   <- raps_result$beta.se
  pval <- 2 * pnorm(-abs(beta / se))
  tau2 <- if (!is.null(raps_result$tau2.hat)) raps_result$tau2.hat else NA_real_
  out  <- data.frame(
    error_msg = NA_character_,
    beta = beta, se = se, pval = pval, tau2 = tau2
  )
}
write.csv(out, "raps_output.csv", row.names = FALSE)
"""


def run_mr_raps(
    data: MRInput,
    over_dispersion: bool = True,
    loss: str = "huber",
) -> MRResult:
    """Robust adjusted profile score MR estimator.

    Parameters
    ----------
    data: MRInput
    over_dispersion:
        Estimate an overdispersion parameter τ² (recommended; handles
        balanced pleiotropy).
    loss:
        Robust loss function: "huber" (default) or "tukey".
        "normal" reverts to the standard profile-likelihood (no robustness).
    """
    if r_available():
        result = _try_r_raps(data, over_dispersion, loss)
        if result is not None:
            return result

    return _python_raps(data, over_dispersion, loss)


# ---------------------------------------------------------------------------
# R path
# ---------------------------------------------------------------------------

def _try_r_raps(
    data: MRInput, over_dispersion: bool, loss: str
) -> MRResult | None:
    mr_df = pd.DataFrame({
        "beta_exposure": data.beta_exposure,
        "se_exposure":   data.se_exposure,
        "beta_outcome":  data.beta_outcome,
        "se_outcome":    data.se_outcome,
    })
    over_disp_r = "TRUE" if over_dispersion else "FALSE"
    loss_r = {"huber": "huber", "tukey": "tukey", "normal": "l2"}.get(loss, "huber")
    script = f"over_disp <- {over_disp_r}\nloss_fn <- '{loss_r}'\n" + _R_SCRIPT

    out = run_r(script, inputs={"mr_data": mr_df}, outputs=["raps_output"])
    if out.get("error") or out.get("raps_output") is None:
        logger.warning("R mr.raps failed: %s — falling back", out.get("reason", ""))
        return None

    row = out["raps_output"].iloc[0]
    if pd.notna(row.get("error_msg")):
        logger.warning("mr.raps R error: %s — falling back", row["error_msg"])
        return None

    beta = float(row["beta"])
    se   = float(row["se"])
    pval = float(row["pval"])
    return MRResult(
        method=f"MR-RAPS (R, over_disp={over_dispersion}, loss={loss})",
        beta=beta, se=se, pval=pval,
        ci_lower=beta - 1.96 * se,
        ci_upper=beta + 1.96 * se,
        n_snp=len(data.beta_exposure),
        per_snp_stats={
            "tau2": float(row["tau2"]) if pd.notna(row.get("tau2")) else None,
            "over_dispersion": over_dispersion,
            "loss": loss,
        },
    )


# ---------------------------------------------------------------------------
# Python fallback
# ---------------------------------------------------------------------------

def _huber_psi(r: np.ndarray, k: float = 1.345) -> np.ndarray:
    """Huber ψ-function (influence function)."""
    return np.where(np.abs(r) <= k, r, k * np.sign(r))


def _tukey_psi(r: np.ndarray, c: float = 4.685) -> np.ndarray:
    """Tukey bisquare ψ-function."""
    return np.where(np.abs(r) <= c, r * (1 - (r / c) ** 2) ** 2, 0.0)


def _huber_weight(r: np.ndarray, k: float = 1.345) -> np.ndarray:
    """IRLS weight from Huber ψ: w = ψ(r)/r  (avoid div-by-zero)."""
    abs_r = np.abs(r)
    return np.where(abs_r < 1e-10, 1.0, _huber_psi(r, k) / np.where(abs_r < 1e-10, 1.0, r))


def _tukey_weight(r: np.ndarray, c: float = 4.685) -> np.ndarray:
    return np.where(np.abs(r) <= c, (1 - (r / c) ** 2) ** 2, 0.0)


def _python_raps(
    data: MRInput,
    over_dispersion: bool,
    loss: str,
) -> MRResult:
    """Profile-score MR-RAPS via iteratively reweighted regression.

    Solves the robust profile score equation:
        Σ_j ψ(r_j) · b̂_xj / σ̃_j = 0
    where r_j = (b̂_yj - β · b̂_xj) / σ̃_j,
          σ̃_j² = σ_yj² + β² σ_xj²  [+τ² when over_dispersion=True].

    Converges via Newton-Raphson with IRLS weights.
    """
    bx     = data.beta_exposure
    bx_se  = data.se_exposure
    by     = data.beta_outcome
    by_se  = data.se_outcome
    n_snp  = len(bx)

    if n_snp == 0:
        raise ValueError("No instruments provided")

    psi_fn = {"huber": _huber_psi, "tukey": _tukey_psi}.get(loss, _huber_psi)
    w_fn   = {"huber": _huber_weight, "tukey": _tukey_weight}.get(loss, _huber_weight)

    # Start from IVW
    w0 = bx ** 2 / by_se ** 2
    beta = float(np.sum(w0 * by / bx) / np.sum(w0))
    tau2 = 0.0

    def _sigma2(b: float) -> np.ndarray:
        return by_se ** 2 + b ** 2 * bx_se ** 2 + tau2

    for _ in range(200):
        sig2  = _sigma2(beta)
        sig   = np.sqrt(sig2)
        resid = by - beta * bx
        r     = resid / sig

        if over_dispersion:
            # Method-of-moments estimate for τ²
            # E[r²] ≈ 1 + τ²/σ² → τ² = max(0, mean(r²) - 1) * mean(σ²)
            tau2 = float(max(0.0, np.mean(r ** 2) - 1.0) * np.mean(sig2))
            sig2 = _sigma2(beta)
            sig  = np.sqrt(sig2)
            resid = by - beta * bx
            r     = resid / sig

        rob_w = w_fn(r)                          # IRLS weights
        wts   = rob_w * bx ** 2 / sig2           # combined weights

        beta_new = float(np.sum(wts * by / bx) / np.sum(wts))
        if abs(beta_new - beta) < 1e-8:
            beta = beta_new
            break
        beta = beta_new

    # Sandwich SE
    sig2 = _sigma2(beta)
    sig  = np.sqrt(sig2)
    r    = (by - beta * bx) / sig
    rob_w = w_fn(r)
    meat = float(np.sum((rob_w * bx / sig) ** 2 * sig2 / sig2))
    # Sensitivity (bread)
    h    = 1e-5
    def _score(b: float) -> float:
        s2 = _sigma2(b)
        s  = np.sqrt(s2)
        rv = (by - b * bx) / s
        return float(np.sum(psi_fn(rv) * bx / s))

    bread = (_score(beta + h) - _score(beta - h)) / (2 * h)
    se = float(np.sqrt(max(meat, 0.0)) / abs(bread)) if bread != 0 else float("nan")

    z    = beta / se if se > 0 else 0.0
    pval = float(2 * stats.norm.sf(abs(z)))

    return MRResult(
        method=f"MR-RAPS (Python, over_disp={over_dispersion}, loss={loss})",
        beta=float(beta),
        se=se,
        pval=pval,
        ci_lower=float(beta - 1.96 * se),
        ci_upper=float(beta + 1.96 * se),
        n_snp=n_snp,
        per_snp_stats={
            "tau2": float(tau2),
            "over_dispersion": over_dispersion,
            "loss": loss,
        },
    )
