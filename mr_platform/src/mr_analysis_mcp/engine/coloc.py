"""Bayesian colocalisation analysis (coloc.abf).

Minimal, self-contained implementation of the Giambartolomei et al. (2014)
approximate Bayes factor colocalisation method. No R dependency.

Given two sets of GWAS/QTL summary statistics over the SAME set of variants in
a locus, it returns posterior probabilities for five hypotheses:

    H0: no association with either trait
    H1: association with trait 1 only
    H2: association with trait 2 only
    H3: both traits associated, *distinct* causal variants
    H4: both traits associated, *shared* causal variant   <- colocalisation

PP.H4 (and the ratio PP.H4 / (PP.H3 + PP.H4)) is the quantity of interest for
drug-target MR: it tests whether the exposure (e.g. cis-pQTL) and the disease
share a single causal variant, guarding against LD-confounded MR signals.

Reference: Giambartolomei C, et al. PLoS Genet. 2014;10(5):e1004383.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, Optional, Sequence

import numpy as np

# Default priors, matching the coloc R package defaults.
DEFAULT_P1 = 1e-4    # prior prob a SNP is associated with trait 1
DEFAULT_P2 = 1e-4    # prior prob a SNP is associated with trait 2
DEFAULT_P12 = 1e-5   # prior prob a SNP is associated with both traits

# Default prior SD on the log-OR / standardised effect (Wakefield W = sd**2).
DEFAULT_SD_PRIOR_QUANT = 0.15
DEFAULT_SD_PRIOR_CC = 0.20


@dataclass
class ColocResult:
    """Posterior probabilities from a coloc.abf analysis."""

    n_snps: int
    pp_h0: float
    pp_h1: float
    pp_h2: float
    pp_h3: float
    pp_h4: float
    # Conditional probability of colocalisation given association with both:
    # PP.H4 / (PP.H3 + PP.H4)
    pp_h4_conditional: float
    # rsID with the largest contribution to H4 (best shared-variant candidate)
    best_snp: Optional[str] = None
    best_snp_pp_h4: Optional[float] = None
    priors: Dict[str, float] = field(default_factory=dict)

    def colocalises(self, threshold: float = 0.7) -> bool:
        return self.pp_h4 >= threshold

    def to_dict(self) -> Dict[str, object]:
        return {
            "n_snps": self.n_snps,
            "PP.H0": self.pp_h0,
            "PP.H1": self.pp_h1,
            "PP.H2": self.pp_h2,
            "PP.H3": self.pp_h3,
            "PP.H4": self.pp_h4,
            "PP.H4_conditional": self.pp_h4_conditional,
            "best_snp": self.best_snp,
            "best_snp_PP.H4": self.best_snp_pp_h4,
            "priors": self.priors,
            "interpretation": _interpret_coloc(self.pp_h4, self.pp_h3),
        }


def _interpret_coloc(pp_h4: float, pp_h3: float) -> str:
    if pp_h4 >= 0.8:
        return "Strong evidence of colocalisation (shared causal variant)."
    if pp_h4 >= 0.5:
        return "Suggestive evidence of colocalisation."
    if pp_h3 >= 0.5:
        return "Evidence of distinct causal variants (no colocalisation)."
    return "Inconclusive: insufficient association signal to distinguish hypotheses."


def _logsumexp(values: np.ndarray) -> float:
    """Numerically stable log(sum(exp(values)))."""
    if len(values) == 0:
        return -math.inf
    m = float(np.max(values))
    if not math.isfinite(m):
        return m
    return m + float(np.log(np.sum(np.exp(values - m))))


def _logdiff(x: float, y: float) -> float:
    """Numerically stable log(exp(x) - exp(y)) for x > y."""
    if x <= y:
        # Numerical floor; H3 contribution effectively zero.
        return -math.inf
    return x + math.log(-math.expm1(y - x))


def approx_bayes_factors(
    beta: np.ndarray,
    se: np.ndarray,
    sd_prior: float = DEFAULT_SD_PRIOR_QUANT,
) -> np.ndarray:
    """Per-SNP log approximate Bayes factor (Wakefield) for association.

    lABF_i = 0.5 * ( log(1 - r) + r * z_i^2 ),  r = W / (V + W)
    where z = beta/se, V = se^2, W = sd_prior^2.
    """
    beta = np.asarray(beta, dtype=float)
    se = np.asarray(se, dtype=float)
    if not (np.isfinite(beta).all() and np.isfinite(se).all() and np.all(se>0)
            and np.isfinite(sd_prior) and sd_prior>0):
        raise ValueError("ABF requires finite effects, positive finite SEs and prior SD")
    log_v = 2*np.log(se)
    log_w = 2*math.log(sd_prior)
    log_total = np.logaddexp(log_v,log_w)
    r = np.exp(log_w-log_total)
    with np.errstate(over='ignore',invalid='ignore',divide='ignore'):
        labf = .5*((log_v-log_total)+r*(beta/se)**2)
    if not np.isfinite(labf).all():
        raise ValueError("ABF numerical range exceeded; no posterior can be returned")
    return labf


def coloc_abf(
    beta1: Sequence[float],
    se1: Sequence[float],
    beta2: Sequence[float],
    se2: Sequence[float],
    snp_ids: Optional[Sequence[str]] = None,
    p1: float = DEFAULT_P1,
    p2: float = DEFAULT_P2,
    p12: float = DEFAULT_P12,
    sd_prior1: float = DEFAULT_SD_PRIOR_QUANT,
    sd_prior2: float = DEFAULT_SD_PRIOR_QUANT,
) -> ColocResult:
    """Run coloc.abf over a locus.

    Inputs must be aligned: element i of every array refers to the same variant,
    on the same effect allele, for both traits.

    Args:
        beta1, se1: trait 1 (e.g. exposure / QTL) effect sizes and SEs.
        beta2, se2: trait 2 (e.g. disease GWAS) effect sizes and SEs.
        snp_ids: optional aligned variant identifiers.
        p1, p2, p12: colocalisation priors.
        sd_prior1, sd_prior2: Wakefield prior SDs per trait.
    """
    b1 = np.asarray(beta1, dtype=float)
    s1 = np.asarray(se1, dtype=float)
    b2 = np.asarray(beta2, dtype=float)
    s2 = np.asarray(se2, dtype=float)

    n = len(b1)
    if not (len(s1) == len(b2) == len(s2) == n):
        raise ValueError("beta1, se1, beta2, se2 must all have the same length")
    if n == 0:
        raise ValueError("No variants provided for colocalisation")
    if np.any(s1 <= 0) or np.any(s2 <= 0):
        raise ValueError("Standard errors must be positive")
    if not all(math.isfinite(p) and 0<p<1 for p in (p1,p2,p12)):
        raise ValueError("Colocalization priors must be finite and strictly between zero and one")

    l1 = approx_bayes_factors(b1, s1, sd_prior1)
    l2 = approx_bayes_factors(b2, s2, sd_prior2)

    lsum1 = _logsumexp(l1)
    lsum2 = _logsumexp(l2)
    lsum12 = _logsumexp(l1 + l2)          # shared-variant term (H4)

    # H3 term: sum over i != j of exp(l1_i + l2_j)
    #        = exp(lsum1) * exp(lsum2) - sum_i exp(l1_i + l2_i)
    # Sum off-diagonal terms directly in log space rather than subtracting
    # two nearly equal exponentials dominated by the same lead variant.
    left=np.concatenate(([-np.inf],np.logaddexp.accumulate(l2)[:-1]))
    right=np.concatenate((np.logaddexp.accumulate(l2[::-1])[:-1][::-1],[-np.inf]))
    lsum3 = _logsumexp(l1+np.logaddexp(left,right))

    # Combine with priors (log space).
    l_h0 = 0.0
    l_h1 = math.log(p1) + lsum1
    l_h2 = math.log(p2) + lsum2
    l_h3 = math.log(p1) + math.log(p2) + lsum3 if math.isfinite(lsum3) else -math.inf
    l_h4 = math.log(p12) + lsum12

    all_l = np.array([l_h0, l_h1, l_h2, l_h3, l_h4], dtype=float)
    denom = _logsumexp(all_l)
    posteriors = np.exp(all_l - denom)
    if not (np.isfinite(posteriors).all() and np.all((posteriors>=0)&(posteriors<=1))
            and np.isclose(posteriors.sum(),1,rtol=0,atol=1e-10)):
        raise ValueError("Nonfinite or invalid colocalization posterior; computation failed")
    pp_h0, pp_h1, pp_h2, pp_h3, pp_h4 = (float(x) for x in posteriors)

    pp_h4_cond = pp_h4 / (pp_h3 + pp_h4) if (pp_h3 + pp_h4) > 0 else 0.0

    # Best shared-variant candidate: largest per-SNP H4 contribution.
    shared = l1 + l2
    best_idx = int(np.argmax(shared))
    shared_post = np.exp(shared - _logsumexp(shared))
    if not np.isfinite(shared_post).all():
        raise ValueError("Nonfinite shared-variant posterior")
    best_snp = None
    if snp_ids is not None and len(snp_ids) == n:
        best_snp = str(snp_ids[best_idx])

    return ColocResult(
        n_snps=n,
        pp_h0=pp_h0,
        pp_h1=pp_h1,
        pp_h2=pp_h2,
        pp_h3=pp_h3,
        pp_h4=pp_h4,
        pp_h4_conditional=pp_h4_cond,
        best_snp=best_snp,
        best_snp_pp_h4=float(shared_post[best_idx]),
        priors={"p1": p1, "p2": p2, "p12": p12},
    )
