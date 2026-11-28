"""Mediation MR: two-step MR with delta-method indirect effects.

Estimates how much of an exposure's total effect on an outcome is mediated
through an intermediate trait (e.g. methylation -> expression -> protein ->
disease, or a single mediator).

Two-step framework (VanderWeele 2016; Carter et al. 2021):
    step 1:  exposure -> mediator        (beta_em)
    step 2:  mediator -> outcome         (beta_mo, adjusted for exposure when
                                           possible; here estimated by MR which
                                           is already confounding-robust)
    indirect (mediated) effect = beta_em * beta_mo       (product method)
    total effect               = beta_eo                 (direct MR)
    proportion mediated        = indirect / total

Standard error of the product via the delta method (Sobel):
    SE(ab) = sqrt(a^2 * SE_b^2 + b^2 * SE_a^2)
"""

from __future__ import annotations

from typing import Any, Optional

import numpy as np
from scipy import stats

from mr_analysis_mcp.engine.mr_methods import MRInput, run_mr_analysis


def _primary_estimate(data: MRInput, methods: Optional[list[str]] = None) -> tuple[float, float, float]:
    analysis = run_mr_analysis(data, methods=methods or ["ivw", "weighted_median"])
    p = analysis.primary_result
    return float(p.beta), float(p.se), float(p.pval)


def mediation_analysis(
    exposure_outcome: MRInput,
    exposure_mediator: MRInput,
    mediator_outcome: MRInput,
    methods: Optional[list[str]] = None,
) -> dict[str, Any]:
    """Two-step MR mediation with delta-method (Sobel) inference.

    Parameters
    ----------
    exposure_outcome:
        Harmonised instruments for the total effect exposure -> outcome.
    exposure_mediator:
        Harmonised instruments for exposure -> mediator (step 1).
    mediator_outcome:
        Harmonised instruments for mediator -> outcome (step 2).

    Returns
    -------
    dict with total / direct / indirect effects, proportion mediated, and
    a Sobel test of the indirect effect.
    """
    beta_eo, se_eo, p_eo = _primary_estimate(exposure_outcome, methods)
    beta_em, se_em, p_em = _primary_estimate(exposure_mediator, methods)
    beta_mo, se_mo, p_mo = _primary_estimate(mediator_outcome, methods)

    # Indirect (mediated) effect: product method
    indirect = beta_em * beta_mo
    se_indirect = float(np.sqrt(beta_em ** 2 * se_mo ** 2 + beta_mo ** 2 * se_em ** 2))

    # Direct effect (difference method): total - indirect
    direct = beta_eo - indirect
    se_direct = float(np.sqrt(se_eo ** 2 + se_indirect ** 2))

    # Sobel z-test for the indirect effect
    sobel_z = indirect / se_indirect if se_indirect > 0 else 0.0
    sobel_p = float(2 * stats.norm.sf(abs(sobel_z)))

    prop_mediated = float(indirect / beta_eo) if beta_eo != 0 else None
    # Proportion mediated is only interpretable when total & indirect agree in sign
    prop_valid = (
        prop_mediated is not None
        and np.sign(indirect) == np.sign(beta_eo)
        and 0 <= prop_mediated <= 1.5
    )

    return {
        "total_effect": {"beta": beta_eo, "se": se_eo, "pval": p_eo},
        "exposure_to_mediator": {"beta": beta_em, "se": se_em, "pval": p_em},
        "mediator_to_outcome": {"beta": beta_mo, "se": se_mo, "pval": p_mo},
        "indirect_effect": {
            "beta": float(indirect), "se": se_indirect,
            "sobel_z": float(sobel_z), "sobel_pval": sobel_p,
        },
        "direct_effect": {"beta": float(direct), "se": se_direct},
        "proportion_mediated": prop_mediated if prop_valid else None,
        "proportion_mediated_raw": prop_mediated,
        "proportion_mediated_valid": bool(prop_valid),
        "interpretation": _interpret(prop_mediated, prop_valid, sobel_p),
        "causal_mediation_established":False,
        "uncertainty_scope":"Working delta/Sobel approximation assumes independent component estimates; covariance and overlapping-sample calibration are not implemented",
        "proportion_validity_scope":"Arithmetic sign/range heuristic only; not verification of mediation identification",
    }


def _interpret(prop: Optional[float], valid: bool, sobel_p: float) -> str:
    if sobel_p >= 0.05:
        return "The working Sobel product test is not nominally significant; causal mediation is not established."
    if not valid or prop is None:
        return ("The working product test is nominally significant, but the product/total ratio is inconsistent in sign or outside the heuristic range; causal mediation is not established.")
    pct = prop * 100
    return f"The model-implied product/total ratio is {pct:.0f}% under the working independence and valid-instrument assumptions; this calculation does not establish mediation."


def chain_mediation(
    links: list[MRInput],
    total: MRInput,
    methods: Optional[list[str]] = None,
) -> dict[str, Any]:
    """Multi-step mediation chain (e.g. mQTL -> eQTL -> pQTL -> disease).

    `links` are the sequential single-step MRInputs along the chain; `total`
    is the direct first->last MR. The chain (indirect) effect is the product
    of the per-link estimates with delta-method SE propagation.
    """
    if len(links) < 2:
        raise ValueError("chain_mediation needs at least 2 links")

    betas, ses = [], []
    per_link = []
    for i, link in enumerate(links):
        b, s, p = _primary_estimate(link, methods)
        betas.append(b)
        ses.append(s)
        per_link.append({"step": i + 1, "beta": b, "se": s, "pval": p})

    betas = np.array(betas)
    ses = np.array(ses)
    product = float(np.prod(betas))

    # Delta method for a product of independent estimates:
    # Var(prod) ≈ prod^2 * sum( (se_i / beta_i)^2 )  (when all beta_i != 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        rel_var = np.where(betas != 0, (ses / betas) ** 2, np.inf)
    se_product = float(abs(product) * np.sqrt(np.sum(rel_var))) if np.all(np.isfinite(rel_var)) else float("nan")

    beta_total, se_total, p_total = _primary_estimate(total, methods)
    z = product / se_product if se_product > 0 else 0.0
    chain_p = float(2 * stats.norm.sf(abs(z)))

    return {
        "per_link": per_link,
        "chain_indirect_effect": {"beta": product, "se": se_product, "pval": chain_p},
        "total_effect": {"beta": beta_total, "se": se_total, "pval": p_total},
        "proportion_through_chain": (float(product / beta_total)
                                     if beta_total != 0 else None),
    }
