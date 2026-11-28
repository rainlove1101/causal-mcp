# MR Analysis MCP Server - Core Engine
# Mendelian Randomization computational methods

import numpy as np
from scipy import stats
from typing import Optional, Dict, List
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
    input_evidence: Dict = field(default_factory=dict)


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

    # P-value (two-sided)
    z = beta / se
    pval = 2 * stats.norm.sf(abs(z))

    # 95% CI
    ci_lower = beta - stats.norm.ppf(.975) * se
    ci_upper = beta + stats.norm.ppf(.975) * se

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
    pval = float(2 * stats.norm.sf(abs(z)))

    return MRResult(
        method=method,
        beta=beta,
        se=se,
        pval=pval,
        ci_lower=float(beta - stats.norm.ppf(.975) * se),
        ci_upper=float(beta + stats.norm.ppf(.975) * se),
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

    i2 = max(0, (q_stat - (n_snp - 1)) / q_stat * 100) if q_stat > 0 else 0

    z = beta / se
    pval = 2 * stats.norm.sf(abs(z))

    return MRResult(
        method="IVW (multiplicative random effects)",
        beta=float(beta),
        se=float(se),
        pval=float(pval),
        ci_lower=float(beta - stats.norm.ppf(.975) * se),
        ci_upper=float(beta + stats.norm.ppf(.975) * se),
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

    # Sign-harmonise: MR-Egger convention requires all exposure effects to be
    # positive. SNPs with bx < 0 have both bx and by flipped (Bowden 2015).
    sign = np.sign(bx)
    bx = np.abs(bx)
    by = sign * by
    # bx_se is always positive; no flip needed for I²_GX computation below.

    # Inverse-variance weights (from outcome precision)
    weights = 1.0 / (by_se ** 2)

    # Weighted linear regression: by ~ bx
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

    # Multiplicative random-effects SE (Bowden 2015 / R MendelianRandomization default)
    residuals = by - (intercept + beta * bx)
    sigma2 = np.sum(weights * residuals ** 2) / (n_snp - 2)
    rse = np.sqrt(sigma2)
    se = np.sqrt(max(1.0, sigma2) / denominator)

    # Standard error of intercept
    intercept_se = np.sqrt(max(1.0, sigma2) * (1 / w_sum + x_mean ** 2 / denominator))

    # Match MendelianRandomization's t-dist policy: underdispersion cannot
    # produce narrower intervals than fixed-effect normal inference.
    def egger_p(value, stderr):
        t_p = 2 * stats.t.sf(abs(value / stderr) / rse, n_snp - 2) if rse > 0 else (1.0 if value == 0 else 0.0)
        return max(2 * stats.norm.sf(abs(value / stderr)), t_p) if rse < 1 else 2 * stats.t.sf(abs(value / stderr), n_snp - 2)
    pval = egger_p(beta, se)
    intercept_pval = egger_p(intercept, intercept_se)
    critical = max(stats.norm.ppf(.975), stats.t.ppf(.975,n_snp-2)*rse) if rse < 1 else stats.t.ppf(.975,n_snp-2)

    # I²_GX on the 0--100 percent scale, with positive exposure coding and
    # an inverse-exposure-variance centre (Bowden et al., 2016).
    gx_weights = 1.0 / (bx_se ** 2)
    gx_center = np.average(bx, weights=gx_weights)
    q_exposure = np.sum(gx_weights * (bx - gx_center) ** 2)
    i2_gx = max(0, (q_exposure - (n_snp - 1)) / q_exposure * 100) if q_exposure > 0 else 0

    return MRResult(
        method="MR-Egger",
        beta=float(beta),
        se=float(se),
        pval=float(pval),
        ci_lower=float(beta - critical * se) if not np.isnan(beta) else float('nan'),
        ci_upper=float(beta + critical * se) if not np.isnan(beta) else float('nan'),
        n_snp=n_snp,
        per_snp_stats={
            "intercept": float(intercept),
            "intercept_se": float(intercept_se),
            "intercept_pval": float(intercept_pval),
            "i2_gx": float(i2_gx),
            "i2_gx_unit": "percent",
            "i2_gx_definition": "positive exposure coding; inverse-exposure-variance weighted Q",
            "residual_standard_error": float(rse),
            "inference": "t distribution with fixed-normal underdispersion lower bound",
        },
    )


def _weighted_quantile_median(ratios, weights):
    """Bowden/R weighted-median interpolation at centred cumulative weights."""
    order = np.argsort(ratios, kind="stable")
    values = np.asarray(ratios, dtype=float)[order]
    w = np.asarray(weights, dtype=float)[order]
    if not len(w) or not np.all(np.isfinite(w)) or np.any(w <= 0):
        raise ValueError("Weighted median requires finite positive weights")
    positions = (np.cumsum(w) - .5 * w) / np.sum(w)
    return float(np.interp(.5, positions, values))


def weighted_median(data: MRInput, n_bootstrap: int = 1000, seed: Optional[int] = None) -> MRResult:
    """First-order weighted median with a parametric association bootstrap.

    Uses weights (beta_X / SE_Y)^2, centred cumulative-weight interpolation,
    independent normal draws for beta_X/beta_Y, fixed original weights, and
    sample SD (ddof=1), matching MendelianRandomization's weighted estimator.
    Different R/Python random streams need not produce identical bootstrap SEs.
    """
    bx, sx = data.beta_exposure, data.se_exposure
    by, sy = data.beta_outcome, data.se_outcome
    n = len(bx)
    if n == 0 or np.any(bx == 0):
        raise ValueError("Weighted median requires nonzero exposure associations")
    if n_bootstrap < 2:
        raise ValueError("At least two bootstrap draws are required")
    weights = (bx / sy) ** 2
    beta = _weighted_quantile_median(by / bx, weights)
    rng = np.random.default_rng(seed)
    estimates = []
    for _ in range(n_bootstrap):
        draw_x = rng.normal(bx, sx)
        draw_y = rng.normal(by, sy)
        ratios = draw_y / draw_x
        if not np.all(np.isfinite(ratios)):
            raise ValueError("Nonfinite association-bootstrap ratio")
        estimates.append(_weighted_quantile_median(ratios, weights))
    se = float(np.std(estimates, ddof=1))
    pval = float(2 * stats.norm.sf(abs(beta / se))) if se > 0 else (1.0 if beta == 0 else 0.0)
    return MRResult(method="Weighted Median", beta=beta, se=se, pval=pval,
        ci_lower=float(beta - stats.norm.ppf(.975) * se), ci_upper=float(beta + stats.norm.ppf(.975) * se), n_snp=n,
        per_snp_stats={"n_bootstrap": n_bootstrap, "bootstrap": "parametric-normal-fixed-weights",
                       "weights": "first-order", "interpolation": "centred-cumulative", "seed": seed})


def _check_bootstrap_count(n_bootstrap):
    if isinstance(n_bootstrap, (bool, np.bool_)) or not isinstance(n_bootstrap, (int, np.integer)) or n_bootstrap < 2:
        raise ValueError("At least two integer bootstrap draws are required")


def _bootstrap_se(estimates, beta):
    se = float(np.std(estimates, ddof=1))
    # Reject collapsed or floating-point-only variability. Resampling identical
    # ratios cannot quantify association uncertainty and is not a valid zero SE.
    if not np.isfinite(se) or se <= 16 * np.finfo(float).eps * max(1.0, abs(beta)):
        raise ValueError("Bootstrap uncertainty unavailable: degenerate or nonfinite standard error")
    return se


def _valid_inference(result):
    return (all(np.isfinite(v) for v in [result.beta, result.se, result.pval, result.ci_lower, result.ci_upper])
            and result.se > 0 and 0 <= result.pval <= 1
            and result.ci_lower < result.ci_upper
            and result.ci_lower <= result.beta <= result.ci_upper)


def weighted_mode(data: MRInput, n_bootstrap: int = 1000, seed: Optional[int] = None) -> MRResult:
    """Weighted mode-based estimator.

    Consistent when the largest group of instruments with similar
    causal estimates are the valid instruments (ZEMPA assumption).

    Reference: Hartwig et al. (2017) IJE
    """
    _check_bootstrap_count(n_bootstrap)
    bx = data.beta_exposure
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
        wr = data.beta_outcome[idx] / data.beta_exposure[idx]
        w_boot = weights[idx]
        dens_boot = np.zeros(len(idx))
        for i in range(len(idx)):
            z = (wr - wr[i]) / bw
            dens_boot[i] = np.sum(w_boot * np.exp(-0.5 * z ** 2))
        boot_estimates.append(wr[np.argmax(dens_boot)])

    se = _bootstrap_se(boot_estimates, beta)
    z = beta / se
    pval = 2 * stats.norm.sf(abs(z))

    return MRResult(
        method="Weighted Mode",
        beta=beta,
        se=se,
        pval=float(pval),
        ci_lower=float(beta - stats.norm.ppf(.975) * se),
        ci_upper=float(beta + stats.norm.ppf(.975) * se),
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
    _check_bootstrap_count(n_bootstrap)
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
    se = _bootstrap_se(boot, beta)
    z = beta / se
    pval = float(2 * stats.norm.sf(abs(z)))

    return MRResult(
        method="Simple Median",
        beta=beta,
        se=se,
        pval=pval,
        ci_lower=float(beta - stats.norm.ppf(.975) * se),
        ci_upper=float(beta + stats.norm.ppf(.975) * se),
        n_snp=n_snp,
        per_snp_stats={"n_bootstrap": n_bootstrap},
    )


def maximum_likelihood(data: MRInput) -> MRResult:
    """Unavailable pending independently validated profile-likelihood inference.

    The previous objective included an extra log-variance term and was not
    the stated nuisance-profile likelihood. The legacy aliases are retained
    only to return an explicit unavailable-method error, never an estimate.
    """
    raise NotImplementedError(
        "Maximum likelihood is unavailable: the previous objective did not "
        "match the stated profile model; beta, SE and interval validation is pending"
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
    """Unavailable: the former R2 approximation was not a validated Steiger test."""
    raise NotImplementedError('Standard Steiger directionality requires trait-scale-specific correlations and matched reference validation; the former approximation is withdrawn')


def heterogeneity_test(data: MRInput, ivw_beta: float) -> Dict[str, float]:
    """Zero-intercept, first-order IVW Cochran's Q across instruments."""
    bx = data.beta_exposure
    by = data.beta_outcome
    by_se = data.se_outcome

    wald_ratios = by / bx
    weights = (bx ** 2) / (by_se ** 2)
    n_snp = len(bx)

    q_stat = np.sum(weights * (wald_ratios - ivw_beta) ** 2)
    q_pval = stats.chi2.sf(q_stat, n_snp - 1)
    i2 = max(0, (q_stat - (n_snp - 1)) / q_stat * 100) if q_stat > 0 else 0

    return {
        "Q_statistic": float(q_stat),
        "Q_pval": float(q_pval),
        "I2": float(i2),
        "df": n_snp - 1,
        "method": "IVW Cochran's Q (zero intercept, first-order weights)",
        "center_beta": float(ivw_beta),
    }


def run_mr_analysis(
    data: MRInput,
    methods: List[str] = None,
    n_bootstrap: int = 1000,
    outcome_is_binary: bool = False,
    outcome_prevalence: Optional[float] = None,
    seed: Optional[int] = 20260615,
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
    allowed = {"wald_ratio", "wald", "ivw", "ivw_fe", "ivw_fixed_effects", "ivw_mre",
               "ivw_random_effects", "mr_egger", "weighted_median", "simple_median", "median",
               "weighted_mode", "maximum_likelihood", "ml", "mr_raps", "raps"}
    if methods is not None:
        if not methods or any(str(m).lower().strip() not in allowed for m in methods):
            raise ValueError("Unknown or empty MR method request")
    if len(data.beta_exposure) == 0:
        raise ValueError("No instruments")
    requested_methods = list(methods) if methods is not None else None
    single_instrument = len(data.beta_exposure) == 1

    if methods is None:
        methods = ["ivw", "mr_egger", "weighted_median", "weighted_mode"]

    # A single instrument only supports the Wald ratio; the regression- and
    # bootstrap-based methods are undefined with one SNP.
    if single_instrument:
        unavailable = [m for m in methods if m.lower().strip() in ("maximum_likelihood", "ml")]
        methods = (["wald_ratio"] if len(unavailable) < len(methods) else []) + unavailable

    results: List[MRResult] = []
    method_errors = []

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

            if not _valid_inference(r):
                raise ValueError("Method inference unavailable: finite beta, positive SE, P and ordered interval required")

            # Calculate OR for binary outcomes
            if outcome_is_binary and not np.isnan(r.beta):
                # For logistic regression outcomes, exp(beta) ≈ OR
                r.or_ = float(np.exp(r.beta))
                r.or_ci_lower = float(np.exp(r.ci_lower))
                r.or_ci_upper = float(np.exp(r.ci_upper))

            results.append(r)
        except Exception as e:
            logger.error(f"Error running {method}: {e}")
            method_errors.append({"method": method, "error": str(e)})
            results.append(MRResult(
                method=method, beta=float('nan'), se=float('nan'),
                pval=float('nan'), ci_lower=float('nan'), ci_upper=float('nan'),
                n_snp=len(data.beta_exposure),
            ))

    valid_results = [r for r in results if _valid_inference(r)]
    if not valid_results:
        raise ValueError("No valid MR estimate: " + str(method_errors))

    # Primary result: Wald ratio for a single instrument, otherwise IVW
    # fixed effects, falling back to the first available result.
    if single_instrument:
        primary = next((r for r in valid_results if r.method == "Wald ratio"), None)
    else:
        primary = next((r for r in valid_results if "IVW (fixed" in r.method), None)
    if primary is None:
        primary = valid_results[0]

    # Heterogeneity from IVW result (undefined for a single instrument)
    het_result = None
    if not single_instrument and primary is not None and not np.isnan(primary.beta):
        # Q is an IVW residual diagnostic even when IVW was not requested as
        # an estimator. An Egger/median slope cannot serve as its center.
        ivw_center = ivw_fixed_effect(data).beta
        het_result = heterogeneity_test(data, ivw_center)

        # Automatic switching: if I² > 50% and only fixed-effects IVW was run,
        # trigger multiplicative random effects and upgrade primary result
        i2_val = het_result.get("I2", 0)
        if i2_val > 50 and "IVW (fixed" in primary.method:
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

    # Unknown agreement is distinct from agreement between >=2 estimators.
    valid_distinct = {r.method:r for r in results if _valid_inference(r)}
    consistent = None
    if len(valid_distinct) >= 2:
        consistent = len({np.sign(r.beta) for r in valid_distinct.values()}) == 1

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
            "methods_run": [r.method for r in results if _valid_inference(r)],
            "methods_unavailable": [e["method"] for e in method_errors],
            "methods_requested": requested_methods,
            "method_errors": method_errors,
            "model_selection": "IVW fixed switches to MRE if I2 > 50%; actual method returned",
        },
    )
