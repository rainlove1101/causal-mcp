# MR Analysis MCP Server - Core Engine
# Mendelian Randomization computational methods

import numpy as np
from scipy import stats, optimize
from typing import Optional, Dict, List, Tuple
from dataclasses import dataclass, field
import logging

logger = logging.getLogger(__name__)


@dataclass
class MRInput:
    """Standardized input for MR analysis."""
    beta_exposure: np.ndarray
    se_exposure: np.ndarray
    beta_outcome: np.ndarray
    se_outcome: np.ndarray
    snp_ids: List[str]
    sample_size_exposure: Optional[int] = None
    sample_size_outcome: Optional[int] = None
    eaf: Optional[np.ndarray] = None  # effect allele frequency


@dataclass
class MRResult:
    """Container for a single MR method result."""
    method: str
    beta: float
    se: float
    pval: float
    ci_lower: float
    ci_upper: float
    n_snp: int
    # For binary outcomes
    or_: Optional[float] = None
    or_ci_lower: Optional[float] = None
    or_ci_upper: Optional[float] = None
    # Per-SNP stats for diagnostics
    per_snp_stats: Optional[Dict] = None


@dataclass
class MRAnalysisResult:
    """Complete MR analysis output."""
    results: List[MRResult]
    heterogeneity: Dict[str, float]
    pleiotropy: Dict[str, float]
    primary_result: Optional[MRResult] = None
    diagnostics: Dict = field(default_factory=dict)


def ivw_fixed_effect(data: MRInput) -> MRResult:
    """Inverse-variance weighted MR with fixed effects.

    The IVW method is the most widely used MR method. Under the assumption
    that all instruments are valid (no horizontal pleiotropy), it provides
    the most efficient estimate.

    β_ivw = Σ(w_j * β_j) / Σ(w_j)
    where w_j = β_xj² / se_yj²  (first-order weights)

    Reference: Burgess et al. (2013) Genetic Epidemiology
    """
    bx = data.beta_exposure
    bx_se = data.se_exposure
    by = data.beta_outcome
    by_se = data.se_outcome
    n_snp = len(bx)

    if n_snp == 0:
        raise ValueError("No instruments provided")

    # Wald ratio for each SNP: β_y / β_x
    wald_ratios = by / bx

    # First-order weights (simplification: assumes no measurement error in exposure)
    weights = (bx ** 2) / (by_se ** 2)

    # Weighted estimate
    beta = np.sum(weights * wald_ratios) / np.sum(weights)
    se = np.sqrt(1 / np.sum(weights))

    # Cochran's Q for heterogeneity
    q_stat = np.sum(weights * (wald_ratios - beta) ** 2)
    q_pval = 1 - stats.chi2.cdf(q_stat, n_snp - 1)
    i2 = max(0, (q_stat - (n_snp - 1)) / q_stat * 100) if q_stat > 0 else 0

    # P-value (two-sided)
    z = beta / se
    pval = 2 * (1 - stats.norm.cdf(abs(z)))

    # 95% CI
    ci_lower = beta - 1.96 * se
    ci_upper = beta + 1.96 * se

    return MRResult(
        method="IVW (fixed effects)",
        beta=float(beta),
        se=float(se),
        pval=float(pval),
        ci_lower=float(ci_lower),
        ci_upper=float(ci_upper),
        n_snp=n_snp,
        per_snp_stats={
            "wald_ratios": wald_ratios.tolist(),
            "weights": weights.tolist(),
        },
    )


def wald_ratio(data: MRInput) -> MRResult:
    """Single-instrument Wald ratio estimate.

    For a single instrument the causal effect is the ratio of coefficients
    with a first-order (delta-method) standard error that ignores uncertainty
    in the exposure coefficient:

        β = β_outcome / β_exposure
        se = |se_outcome / β_exposure|

    Reference: Burgess et al. (2017) Eur J Epidemiol

    With more than one instrument the same ratios are combined via inverse-
    variance weighting (numerically identical to IVW fixed effects), but the
    method is only labelled "Wald ratio" when a single instrument is supplied.
    """
    bx = data.beta_exposure
    by = data.beta_outcome
    by_se = data.se_outcome
    n_snp = len(bx)

    if n_snp == 0:
        raise ValueError("No instruments provided")

    if n_snp == 1:
        beta = float(by[0] / bx[0])
        se = float(abs(by_se[0] / bx[0]))
        method = "Wald ratio"
    else:
        weights = (bx ** 2) / (by_se ** 2)
        beta = float(np.sum(weights * (by / bx)) / np.sum(weights))
        se = float(np.sqrt(1 / np.sum(weights)))
        method = "Wald ratio (IVW-equivalent)"

    z = beta / se if se > 0 else 0.0
    pval = float(2 * (1 - stats.norm.cdf(abs(z))))

    return MRResult(
        method=method,
        beta=beta,
        se=se,
        pval=pval,
        ci_lower=float(beta - 1.96 * se),
        ci_upper=float(beta + 1.96 * se),
        n_snp=n_snp,
        per_snp_stats={"single_instrument": n_snp == 1},
    )


def ivw_multiplicative_random_effects(data: MRInput) -> MRResult:
    """IVW with multiplicative random effects.

    Use when there is significant heterogeneity (Cochran's Q p < 0.05 or I² > 50%).
    The multiplicative random effects model inflates standard errors by sqrt(Q/(n-1))
    rather than assuming a fixed additive variance component.

    Reference: Bowden et al. (2018) IJE
    """
    bx = data.beta_exposure
    bx_se = data.se_exposure
    by = data.beta_outcome
    by_se = data.se_outcome
    n_snp = len(bx)

    if n_snp <= 1:
        raise ValueError("Need at least 2 instruments for random effects")

    wald_ratios = by / bx
    weights = (bx ** 2) / (by_se ** 2)

    beta = np.sum(weights * wald_ratios) / np.sum(weights)

    # Standard error under fixed effects
    se_fe = np.sqrt(1 / np.sum(weights))

    # Cochran's Q
    q_stat = np.sum(weights * (wald_ratios - beta) ** 2)

    # Multiplicative inflation factor
    inflation = np.sqrt(q_stat / (n_snp - 1)) if n_snp > 1 else 1.0
    se = se_fe * max(inflation, 1.0)  # never shrink below FE SE

    q_pval = 1 - stats.chi2.cdf(q_stat, n_snp - 1)
    i2 = max(0, (q_stat - (n_snp - 1)) / q_stat * 100) if q_stat > 0 else 0

    z = beta / se
    pval = 2 * (1 - stats.norm.cdf(abs(z)))

    return MRResult(
        method="IVW (multiplicative random effects)",
        beta=float(beta),
        se=float(se),
        pval=float(pval),
        ci_lower=float(beta - 1.96 * se),
        ci_upper=float(beta + 1.96 * se),
        n_snp=n_snp,
        per_snp_stats={"wald_ratios": wald_ratios.tolist(), "i2": float(i2)},
    )


def mr_egger(data: MRInput) -> MRResult:
    """MR-Egger regression.

    Allows all instruments to have pleiotropic effects, under the InSIDE
    (Instrument Strength Independent of Direct Effect) assumption.
    The intercept provides a test for directional pleiotropy.

    β_outcome = intercept + β_egger * β_exposure + ε

    Reference: Bowden et al. (2015) IJE
    """
    bx = data.beta_exposure
    bx_se = data.se_exposure
    by = data.beta_outcome
    by_se = data.se_outcome
    n_snp = len(bx)

    if n_snp < 3:
        return MRResult(
            method="MR-Egger",
            beta=float('nan'), se=float('nan'), pval=float('nan'),
            ci_lower=float('nan'), ci_upper=float('nan'),
            n_snp=n_snp,
        )

    # Inverse-variance weights (from outcome precision)
    weights = 1.0 / (by_se ** 2)

    # Weighted linear regression: by ~ bx
    # y = β₀ + β₁*x, with weights w
    w_sum = np.sum(weights)
    x_mean = np.sum(weights * bx) / w_sum
    y_mean = np.sum(weights * by) / w_sum

    # Slope
    numerator = np.sum(weights * (bx - x_mean) * (by - y_mean))
    denominator = np.sum(weights * (bx - x_mean) ** 2)

    if denominator <= 0:
        return MRResult(
            method="MR-Egger",
            beta=float('nan'), se=float('nan'), pval=float('nan'),
            ci_lower=float('nan'), ci_upper=float('nan'),
            n_snp=n_snp,
        )

    beta = numerator / denominator

    # Intercept
    intercept = y_mean - beta * x_mean

    # Standard error of slope
    residuals = by - (intercept + beta * bx)
    sigma2 = np.sum(weights * residuals ** 2) / (n_snp - 2)
    se = np.sqrt(sigma2 / denominator)

    # Standard error of intercept
    intercept_se = np.sqrt(sigma2 * (1 / w_sum + x_mean ** 2 / denominator))

    if se <= 0:
        pval = 1.0
    else:
        t_stat = beta / se
        pval = 2 * (1 - stats.t.cdf(abs(t_stat), n_snp - 2))

    intercept_pval = 2 * (1 - stats.t.cdf(abs(intercept / intercept_se), n_snp - 2)) if intercept_se > 0 else 1.0

    # I²_GX statistic (heterogeneity in instrument-exposure effects)
    # Lower I²_GX indicates regression dilution bias in MR-Egger
    q_exposure = np.sum((bx - np.mean(bx)) ** 2 / (bx_se ** 2))
    i2_gx = max(0, (q_exposure - (n_snp - 1)) / q_exposure * 100) if q_exposure > 0 else 0

    return MRResult(
        method="MR-Egger",
        beta=float(beta),
        se=float(se),
        pval=float(pval),
        ci_lower=float(beta - 1.96 * se) if not np.isnan(beta) else float('nan'),
        ci_upper=float(beta + 1.96 * se) if not np.isnan(beta) else float('nan'),
        n_snp=n_snp,
        per_snp_stats={
            "intercept": float(intercept),
            "intercept_se": float(intercept_se),
            "intercept_pval": float(intercept_pval),
            "i2_gx": float(i2_gx),
        },
    )


def weighted_median(data: MRInput, n_bootstrap: int = 1000, seed: Optional[int] = None) -> MRResult:
    """Weighted median estimator.

    Consistent when at least 50% of the weight comes from valid instruments.
    Robust to up to 50% invalid instruments.

    Reference: Bowden et al. (2016) IJE
    """
    bx = data.beta_exposure
    bx_se = data.se_exposure
    by = data.beta_outcome
    by_se = data.se_outcome
    n_snp = len(bx)

    if n_snp == 0:
        raise ValueError("No instruments")

    # Wald ratios
    wr = by / bx

    # Weights: inverse-variance of Wald ratio
    # var(wr) ≈ se_y² / β_x² + β_y² * se_x² / β_x⁴  (delta method, ignoring covariance)
    var_wr = (by_se ** 2) / (bx ** 2) + (by ** 2) * (bx_se ** 2) / (bx ** 4)
    var_wr = np.maximum(var_wr, 1e-16)
    weights = 1.0 / var_wr

    # Sort by Wald ratio
    sort_idx = np.argsort(wr)
    wr_sorted = wr[sort_idx]
    weights_sorted = weights[sort_idx]

    # Normalize weights
    weights_norm = weights_sorted / np.sum(weights_sorted)
    cum_weights = np.cumsum(weights_norm)

    # Find the median: the Wald ratio where cumulative weight crosses 0.5
    median_idx = np.searchsorted(cum_weights, 0.5)
    if median_idx >= n_snp:
        median_idx = n_snp - 1

    # Interpolated weighted median
    if median_idx == 0:
        beta = wr_sorted[0]
    else:
        # Interpolation between two values straddling 50% weight
        w_below = cum_weights[median_idx - 1]
        w_above = cum_weights[median_idx]
        frac = (0.5 - w_below) / (w_above - w_below) if w_above > w_below else 0.5
        beta = wr_sorted[median_idx - 1] + frac * (wr_sorted[median_idx] - wr_sorted[median_idx - 1])

    # Bootstrap SE
    rng = np.random.default_rng(seed)
    bootstrap_estimates = []
    for _ in range(n_bootstrap):
        idx = rng.choice(n_snp, size=n_snp, replace=True)
        wr_boot = wr[idx]
        w_boot = weights[idx]
        sort_idx_boot = np.argsort(wr_boot)
        cum_w_boot = np.cumsum(w_boot[sort_idx_boot] / np.sum(w_boot))
        med_idx_boot = np.searchsorted(cum_w_boot, 0.5)
        if med_idx_boot >= len(wr_boot):
            med_idx_boot = len(wr_boot) - 1
        if med_idx_boot == 0:
            bootstrap_estimates.append(wr_boot[sort_idx_boot[0]])
        else:
            w_bl = cum_w_boot[med_idx_boot - 1]
            w_ab = cum_w_boot[med_idx_boot]
            f = (0.5 - w_bl) / (w_ab - w_bl) if w_ab > w_bl else 0.5
            bootstrap_estimates.append(
                wr_boot[sort_idx_boot[med_idx_boot - 1]]
                + f * (wr_boot[sort_idx_boot[med_idx_boot]] - wr_boot[sort_idx_boot[med_idx_boot - 1]])
            )

    se = float(np.std(bootstrap_estimates))
    z = beta / se if se > 0 else 0.0
    pval = 2 * (1 - stats.norm.cdf(abs(z)))

    return MRResult(
        method="Weighted Median",
        beta=float(beta),
        se=float(se),
        pval=float(pval),
        ci_lower=float(beta - 1.96 * se),
        ci_upper=float(beta + 1.96 * se),
        n_snp=n_snp,
        per_snp_stats={"n_bootstrap": n_bootstrap},
    )


def weighted_mode(data: MRInput, n_bootstrap: int = 1000, seed: Optional[int] = None) -> MRResult:
    """Weighted mode-based estimator.

    Consistent when the largest group of instruments with similar
    causal estimates are the valid instruments (ZEMPA assumption).

    Reference: Hartwig et al. (2017) IJE
    """
    bx = data.beta_exposure
    bx_se = data.se_exposure
    by = data.beta_outcome
    by_se = data.se_outcome
    n_snp = len(bx)

    if n_snp < 3:
        return MRResult(
            method="Weighted Mode",
            beta=float('nan'), se=float('nan'), pval=float('nan'),
            ci_lower=float('nan'), ci_upper=float('nan'),
            n_snp=n_snp,
        )

    wald_ratios = by / bx
    # Weights for mode estimation
    var_wr = (by_se ** 2) / (bx ** 2)
    var_wr = np.maximum(var_wr, 1e-16)
    weights = 1.0 / var_wr

    # Kernel density estimation for weighted mode
    # Bandwidth using Silverman's rule, adapted for weighted data
    sigma = np.sqrt(np.average((wald_ratios - np.average(wald_ratios, weights=weights)) ** 2, weights=weights))
    bw = 1.06 * sigma * n_snp ** (-0.2) if sigma > 0 else 0.1

    # Evaluate density at each Wald ratio
    densities = np.zeros(n_snp)
    for i in range(n_snp):
        z = (wald_ratios - wald_ratios[i]) / bw
        densities[i] = np.sum(weights * np.exp(-0.5 * z ** 2))

    best_idx = np.argmax(densities)
    beta = float(wald_ratios[best_idx])

    # Bootstrap SE
    rng = np.random.default_rng(seed)
    boot_estimates = []
    for _ in range(n_bootstrap):
        idx = rng.choice(n_snp, size=n_snp, replace=True)
        wr_boot = wr = data.beta_outcome[idx] / data.beta_exposure[idx]
        w_boot = weights[idx]
        dens_boot = np.zeros(len(idx))
        for i in range(len(idx)):
            z = (wr - wr[i]) / bw
            dens_boot[i] = np.sum(w_boot * np.exp(-0.5 * z ** 2))
        boot_estimates.append(wr[np.argmax(dens_boot)])

    se = float(np.std(boot_estimates))
    z = beta / se if se > 0 else 0.0
    pval = 2 * (1 - stats.norm.cdf(abs(z)))

    return MRResult(
        method="Weighted Mode",
        beta=beta,
        se=se,
        pval=float(pval),
        ci_lower=float(beta - 1.96 * se),
        ci_upper=float(beta + 1.96 * se),
        n_snp=n_snp,
        per_snp_stats={"bandwidth": float(bw), "n_bootstrap": n_bootstrap},
    )


def simple_median(data: MRInput, n_bootstrap: int = 1000, seed: Optional[int] = None) -> MRResult:
    """Simple (unweighted) median estimator.

    Takes the median of per-SNP Wald ratios, giving equal weight to all
    instruments.  Consistent when ≥50 % of instruments are valid.
    Standard error via non-parametric bootstrap.

    Reference: Bowden et al. (2016) IJE (companion to weighted median)
    """
    bx = data.beta_exposure
    by = data.beta_outcome
    n_snp = len(bx)

    if n_snp < 3:
        return MRResult(
            method="Simple Median",
            beta=float("nan"), se=float("nan"), pval=float("nan"),
            ci_lower=float("nan"), ci_upper=float("nan"),
            n_snp=n_snp,
        )

    wald_ratios = by / bx
    beta = float(np.median(wald_ratios))

    rng = np.random.default_rng(seed)
    boot = [
        float(np.median(data.beta_outcome[idx] / data.beta_exposure[idx]))
        for idx in (rng.choice(n_snp, size=n_snp, replace=True) for _ in range(n_bootstrap))
    ]
    se = float(np.std(boot, ddof=1))
    z = beta / se if se > 0 else 0.0
    pval = float(2 * (1 - stats.norm.cdf(abs(z))))

    return MRResult(
        method="Simple Median",
        beta=beta,
        se=se,
        pval=pval,
        ci_lower=float(beta - 1.96 * se),
        ci_upper=float(beta + 1.96 * se),
        n_snp=n_snp,
        per_snp_stats={"n_bootstrap": n_bootstrap},
    )


def maximum_likelihood(data: MRInput) -> MRResult:
    """Maximum likelihood MR estimator (profile likelihood).

    Minimises the negative profile log-likelihood obtained by profiling
    out the true exposure effects α_j:

        ℓ(β) = Σ_j -(β̂_y_j - β·β̂_x_j)² / [2(σ_y_j² + β²·σ_x_j²)]
               - ½ Σ_j log(σ_y_j² + β²·σ_x_j²)

    This accounts for measurement error in the exposure association
    estimates (SIMEX-style).  Standard error from the inverse of the
    observed Hessian at the MLE.

    Reference: Burgess et al. (2013) Genetic Epidemiology
    """
    bx = data.beta_exposure
    bx_se = data.se_exposure
    by = data.beta_outcome
    by_se = data.se_outcome
    n_snp = len(bx)

    if n_snp == 0:
        raise ValueError("No instruments provided")

    var_y = by_se ** 2
    var_x = bx_se ** 2

    def neg_loglik(b: np.ndarray) -> float:
        beta_val = b[0]
        denom = var_y + beta_val ** 2 * var_x
        denom = np.maximum(denom, 1e-300)
        resid = by - beta_val * bx
        return float(0.5 * np.sum(resid ** 2 / denom + np.log(denom)))

    # Start from IVW estimate as initial guess
    weights_init = bx ** 2 / var_y
    beta0 = float(np.sum(weights_init * (by / bx)) / np.sum(weights_init))

    opt = optimize.minimize(neg_loglik, x0=[beta0], method="Brent"
                            if n_snp == 1 else "L-BFGS-B")
    beta = float(opt.x[0])

    # SE from numerical Hessian (observed information, central difference)
    hess_val = (neg_loglik([beta + 1e-5]) - 2 * neg_loglik([beta]) + neg_loglik([beta - 1e-5])) / (1e-5 ** 2)
    se = float(1.0 / np.sqrt(max(hess_val, 1e-300)))

    z = beta / se if se > 0 else 0.0
    pval = float(2 * (1 - stats.norm.cdf(abs(z))))

    return MRResult(
        method="Maximum Likelihood",
        beta=beta,
        se=se,
        pval=pval,
        ci_lower=float(beta - 1.96 * se),
        ci_upper=float(beta + 1.96 * se),
        n_snp=n_snp,
        per_snp_stats={"converged": bool(opt.success), "n_iter": int(opt.nit)},
    )


def calculate_f_statistics(beta_exposure: np.ndarray, se_exposure: np.ndarray,
                           sample_size: int) -> np.ndarray:
    """Calculate F-statistics for instrument strength.

    F = (β / se)²

    F < 10 is conventionally considered a "weak instrument."
    Reference: Staiger & Stock (1997), Stock & Yogo (2005)
    """
    return (beta_exposure / se_exposure) ** 2


def steiger_directionality_test(
    beta_exposure: np.ndarray, se_exposure: np.ndarray,
    beta_outcome: np.ndarray, se_outcome: np.ndarray,
    sample_size_exposure: int, sample_size_outcome: int,
    eaf: Optional[np.ndarray] = None,
) -> Dict:
    """Steiger directionality test.

    Tests whether the assumed causal direction (exposure → outcome) is correct
    by comparing the variance explained in each trait.

    Reference: Hemani et al. (2017) eLife
    """
    n_snp = len(beta_exposure)

    # Variance explained in exposure
    # For continuous trait with standardized genotype:
    # R² ≈ 2 * EAF * (1 - EAF) * β² / (2 * EAF * (1 - EAF) * β² + 2 * EAF * (1 - EAF) * n * se²)
    # Simplified: R² ≈ β² / (β² + n * se²)
    if eaf is not None:
        # Full formula with allele frequency
        var_geno = 2 * eaf * (1 - eaf)
        r2_exp = (var_geno * beta_exposure ** 2) / (
            var_geno * beta_exposure ** 2 + var_geno * sample_size_exposure * se_exposure ** 2
        )
        r2_out = (var_geno * beta_outcome ** 2) / (
            var_geno * beta_outcome ** 2 + var_geno * sample_size_outcome * se_outcome ** 2
        )
    else:
        # Approximate without EAF
        r2_exp = (beta_exposure ** 2) / (
            beta_exposure ** 2 + sample_size_exposure * se_exposure ** 2
        )
        r2_out = (beta_outcome ** 2) / (
            beta_outcome ** 2 + sample_size_outcome * se_outcome ** 2
        )

    r2_exp_mean = np.mean(r2_exp)
    r2_out_mean = np.mean(r2_out)

    # Test: exposure should explain more variance than outcome
    correct_direction = r2_exp_mean > r2_out_mean

    # Z-test for difference in R²
    # Using approximate paired test
    diffs = r2_exp - r2_out
    mean_diff = np.mean(diffs)
    se_diff = np.std(diffs, ddof=1) / np.sqrt(n_snp) if n_snp > 1 else np.nan

    steiger_pval = 2 * (1 - stats.norm.cdf(abs(mean_diff / se_diff))) if not np.isnan(se_diff) and se_diff > 0 else np.nan

    snp_wise = []
    for i in range(n_snp):
        snp_wise.append({
            "snp_index": int(i),
            "r2_exposure": float(r2_exp[i]),
            "r2_outcome": float(r2_out[i]),
            "direction_correct": bool(r2_exp[i] > r2_out[i]),
        })

    return {
        "correct_direction": bool(correct_direction),
        "steiger_pval": float(steiger_pval) if not np.isnan(steiger_pval) else None,
        "r2_exposure_mean": float(r2_exp_mean),
        "r2_outcome_mean": float(r2_out_mean),
        "n_correct_snps": int(np.sum(r2_exp > r2_out)),
        "n_total_snps": n_snp,
        "snp_wise": snp_wise,
    }


def heterogeneity_test(data: MRInput, ivw_beta: float) -> Dict[str, float]:
    """Cochran's Q test for heterogeneity across instruments."""
    bx = data.beta_exposure
    by = data.beta_outcome
    by_se = data.se_outcome

    wald_ratios = by / bx
    weights = (bx ** 2) / (by_se ** 2)
    n_snp = len(bx)

    q_stat = np.sum(weights * (wald_ratios - ivw_beta) ** 2)
    q_pval = 1 - stats.chi2.cdf(q_stat, n_snp - 1)
    i2 = max(0, (q_stat - (n_snp - 1)) / q_stat * 100) if q_stat > 0 else 0

    return {
        "Q_statistic": float(q_stat),
        "Q_pval": float(q_pval),
        "I2": float(i2),
        "df": n_snp - 1,
    }


def run_mr_analysis(
    data: MRInput,
    methods: List[str] = None,
    n_bootstrap: int = 1000,
    outcome_is_binary: bool = False,
    outcome_prevalence: Optional[float] = None,
    seed: Optional[int] = None,
) -> MRAnalysisResult:
    """Execute multiple MR methods and return combined results.

    Args:
        data: Standardized MR input data
        methods: List of methods to run. Default: IVW + MR-Egger + Weighted Median
        n_bootstrap: Number of bootstrap iterations
        outcome_is_binary: Whether outcome is binary (for OR calculation)
        outcome_prevalence: Disease prevalence (for OR → liability scale)

    Returns:
        MRAnalysisResult with all method results, heterogeneity, and pleiotropy tests
    """
    single_instrument = len(data.beta_exposure) == 1

    if methods is None:
        methods = ["ivw", "mr_egger", "weighted_median", "weighted_mode"]

    # A single instrument only supports the Wald ratio; the regression- and
    # bootstrap-based methods are undefined with one SNP.
    if single_instrument:
        methods = ["wald_ratio"]

    results: List[MRResult] = []

    for method in methods:
        method_lower = method.lower().strip()
        try:
            if method_lower in ("wald_ratio", "wald"):
                r = wald_ratio(data)
            elif method_lower in ("ivw", "ivw_fe", "ivw_fixed_effects"):
                r = ivw_fixed_effect(data)
            elif method_lower in ("ivw_mre", "ivw_random_effects"):
                r = ivw_multiplicative_random_effects(data)
            elif method_lower == "mr_egger":
                r = mr_egger(data)
            elif method_lower == "weighted_median":
                r = weighted_median(data, n_bootstrap=n_bootstrap, seed=seed)
            elif method_lower in ("simple_median", "median"):
                r = simple_median(data, n_bootstrap=n_bootstrap, seed=seed)
            elif method_lower == "weighted_mode":
                r = weighted_mode(data, n_bootstrap=n_bootstrap, seed=seed)
            elif method_lower in ("maximum_likelihood", "ml"):
                r = maximum_likelihood(data)
            elif method_lower in ("mr_raps", "raps"):
                from mr_analysis_mcp.engine.mr_raps import run_mr_raps
                r = run_mr_raps(data)
            else:
                logger.warning(f"Unknown method: {method}")
                continue

            # Calculate OR for binary outcomes
            if outcome_is_binary and not np.isnan(r.beta):
                # For logistic regression outcomes, exp(beta) ≈ OR
                r.or_ = float(np.exp(r.beta))
                r.or_ci_lower = float(np.exp(r.ci_lower))
                r.or_ci_upper = float(np.exp(r.ci_upper))

            results.append(r)
        except Exception as e:
            logger.error(f"Error running {method}: {e}")
            results.append(MRResult(
                method=method, beta=float('nan'), se=float('nan'),
                pval=float('nan'), ci_lower=float('nan'), ci_upper=float('nan'),
                n_snp=len(data.beta_exposure),
            ))

    # Primary result: Wald ratio for a single instrument, otherwise IVW
    # fixed effects, falling back to the first available result.
    if single_instrument:
        primary = next((r for r in results if r.method == "Wald ratio"), None)
    else:
        primary = next((r for r in results if "IVW (fixed" in r.method), None)
    if primary is None:
        primary = results[0] if results else None

    # Heterogeneity from IVW result (undefined for a single instrument)
    het_result = None
    if not single_instrument and primary is not None and not np.isnan(primary.beta):
        het_result = heterogeneity_test(data, primary.beta)

        # Automatic switching: if I² > 50% and only fixed-effects IVW was run,
        # trigger multiplicative random effects and upgrade primary result
        i2_val = het_result.get("I2", 0)
        if i2_val > 50:
            try:
                mre_result = ivw_multiplicative_random_effects(data)
                # Replace fixed-effects IVW with MRE in results list
                for i, r in enumerate(results):
                    if "IVW (fixed" in r.method:
                        results[i] = mre_result
                        break
                else:
                    results.insert(0, mre_result)
                primary = mre_result
                logger.info(f"Switched primary to IVW (MRE) due to I²={i2_val:.1f}%")
                # Recalculate heterogeneity with MRE estimate
                het_result = heterogeneity_test(data, mre_result.beta)
            except Exception as e:
                logger.warning(f"Could not compute MRE: {e}")
    else:
        het_result = {"Q_statistic": float('nan'), "Q_pval": float('nan'), "I2": float('nan'), "df": 0}

    # Pleiotropy from MR-Egger
    egger_result = next((r for r in results if "Egger" in r.method), None)
    pleio_result = {}
    if egger_result and egger_result.per_snp_stats:
        pleio_result = {
            "egger_intercept": egger_result.per_snp_stats.get("intercept", float('nan')),
            "egger_intercept_se": egger_result.per_snp_stats.get("intercept_se", float('nan')),
            "egger_intercept_pval": egger_result.per_snp_stats.get("intercept_pval", float('nan')),
            "i2_gx": egger_result.per_snp_stats.get("i2_gx", float('nan')),
        }

    # Assess result consistency
    consistent = True
    if len(results) >= 2:
        valid_results = [r for r in results if not np.isnan(r.beta)]
        if len(valid_results) >= 2:
            signs = [np.sign(r.beta) for r in valid_results]
            consistent = len(set(signs)) == 1  # All same direction

    n_snp_used = len(data.beta_exposure)
    f_stats = calculate_f_statistics(data.beta_exposure, data.se_exposure, data.sample_size_exposure or 1)
    weak_ivs = bool(np.any(f_stats < 10))

    return MRAnalysisResult(
        results=results,
        heterogeneity=het_result,
        pleiotropy=pleio_result,
        primary_result=primary,
        diagnostics={
            "n_snp": n_snp_used,
            "single_instrument": single_instrument,
            "consistent_across_methods": consistent,
            "weak_instruments_present": weak_ivs,
            "mean_f_statistic": float(np.mean(f_stats)),
            "min_f_statistic": float(np.min(f_stats)) if n_snp_used > 0 else None,
            "methods_run": [r.method for r in results],
        },
    )
