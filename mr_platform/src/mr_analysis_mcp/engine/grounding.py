"""Grounded interpretation framework for MR results.

Replaces the previous hard-coded narrative template with an auditable structure
in which **every natural-language claim is bound to the structured statistical
fields that justify it**, carries a heuristic confidence score, and is checked
for over-claiming and six selected reporting items.

Design goals (proposal v2 / plan v3, Phase A3 + C1):
  1. An LLM (or the deterministic fallback) may only assert what the numbers
     support. Each claim lists its `evidence_fields`.
  2. Confidence is *derived* from the evidence, not asserted by the model.
  3. Audit functions can score grounding, detect over-claims, and check
     STROBE-MR items -- enabling the "grounded vs unconstrained LLM" experiment.

This module is pure-Python (stdlib only) so it is fully testable without the
scientific stack, and exposes an `LLMBackend` protocol so a real model can be
plugged in later without changing the grounding/audit logic.
"""

from __future__ import annotations

from dataclasses import dataclass, field, asdict
import math
from typing import Any, Dict, List, Optional, Protocol


# ---------------------------------------------------------------------------
# Structured claim
# ---------------------------------------------------------------------------

@dataclass
class Claim:
    """A single grounded statement about the analysis."""

    claim_id: str
    claim_text: str
    evidence_fields: Dict[str, Any]      # field name -> value actually used
    statistical_support: str             # how the fields justify the claim
    limitations: List[str] = field(default_factory=list)
    confidence_score: float = 0.0        # 0..1, derived from evidence
    category: str = "result"             # result | sensitivity | direction | caution

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


# Phrases that, in an MR context, constitute over-claiming. Detected by audit.
OVERCLAIM_PATTERNS = [
    "proves", "proven", "definitive", "definitively", "cure", "cures",
    "guarantee", "guaranteed", "will prevent", "should be prescribed",
    "should take", "recommend treatment", "recommended treatment",
    "clinically proven", "establishes causation", "confirms causation",
    "证明了", "确证", "治愈", "应当服用", "建议治疗", "推荐用药", "必然",
]

# Causal language that requires sufficient confidence to be allowed.
CAUSAL_ASSERTIONS = [
    "causes", "causal effect", "causally", "leads to", "results in",
    "导致", "因果作用", "引起",
]


class LLMBackend(Protocol):
    """Pluggable LLM backend. The deterministic fallback also satisfies this."""

    def render(self, claims: List[Claim], audience: str) -> str:
        """Turn grounded claims into a narrative. Must NOT add unsupported facts."""
        ...


# ---------------------------------------------------------------------------
# Evidence extraction + confidence
# ---------------------------------------------------------------------------

def _get(d: Optional[Dict], key: str, default=None):
    if not isinstance(d, dict):
        return default
    v = d.get(key, default)
    return default if v is None else v


def compute_confidence(mr_result: Dict[str, Any]) -> float:
    """Derive an overall confidence (0..1) from the structured MR result.

    Lower confidence when: weak instruments, significant pleiotropy/heterogeneity,
    few SNPs, inconsistent direction across methods, non-significant primary p.
    """
    diag = mr_result.get("diagnostics", {}) or {}
    pleio = mr_result.get("pleiotropy", {}) or {}
    het = mr_result.get("heterogeneity", {}) or {}

    score = 1.0
    pval = mr_result.get("primary_pval")
    if isinstance(pval, (int, float)):
        if pval >= 0.05:
            score -= 0.45
        elif pval >= 0.01:
            score -= 0.15
        elif pval >= 1e-3:
            score -= 0.05
    else:
        score -= 0.5

    if diag.get("weak_instruments_present"):
        score -= 0.20
    n_snp = diag.get("n_snp", 0) or 0
    if n_snp < 3:
        score -= 0.25
    elif n_snp < 5:
        score -= 0.10
    if diag.get("consistent_across_methods") is False:
        score -= 0.20

    egger_p = _get(pleio, "egger_intercept_pval", 1.0)
    if isinstance(egger_p, (int, float)) and egger_p < 0.05:
        score -= 0.20
    q_p = _get(het, "Q_pval", 1.0)
    if isinstance(q_p, (int, float)) and q_p < 0.05:
        score -= 0.10
    # coloc support, if present, raises confidence for a (drug-)target claim.
    coloc_h4 = mr_result.get("coloc_pp_h4")
    if isinstance(coloc_h4, (int, float)):
        if coloc_h4 >= 0.8:
            score += 0.10
        elif coloc_h4 < 0.5:
            score -= 0.10

    return max(0.0, min(1.0, round(score, 3)))


def build_claims(mr_result: Dict[str, Any]) -> List[Claim]:
    """Build grounded claims from a structured MR result dict.

    Expected keys (as produced by server.handle_run_mr): primary_method,
    primary_beta, primary_pval, primary_ci, heterogeneity, pleiotropy,
    diagnostics; optionally coloc_pp_h4.
    """
    diag = mr_result.get("diagnostics", {}) or {}
    pleio = mr_result.get("pleiotropy", {}) or {}
    het = mr_result.get("heterogeneity", {}) or {}

    beta = mr_result.get("primary_beta")
    pval = mr_result.get("primary_pval")
    ci = mr_result.get("primary_ci", [None, None])
    method = mr_result.get("primary_method", "IVW")
    n_snp = diag.get("n_snp", 0)
    mean_f = diag.get("mean_f_statistic")
    egger_p = _get(pleio, "egger_intercept_pval", None)
    q_p = _get(het, "Q_pval", None)
    i2 = _get(het, "I2", None)
    conf = compute_confidence(mr_result)

    valid_p = isinstance(pval, (int, float)) and math.isfinite(pval) and 0 <= pval <= 1
    sig = valid_p and pval < 0.05
    claims: List[Claim] = []
    valid_effects = list({r.get("method"):r["beta"] for r in mr_result.get("results", [])
                     if all(isinstance(r.get(k), (int, float)) and math.isfinite(r[k])
                            for k in ["beta", "se", "pval", "ci_lower", "ci_upper"])
                     and r["se"] > 0 and 0 <= r["pval"] <= 1
                     and r["ci_lower"] < r["ci_upper"]
                     and r["ci_lower"] <= r["beta"] <= r["ci_upper"]}.values())
    consistency = (all(x > 0 for x in valid_effects) or all(x < 0 for x in valid_effects)) if len(valid_effects) >= 2 else None

    # 1. Primary effect claim (causal language gated by confidence + significance)
    complete_diagnostics = (isinstance(egger_p, (int, float)) and math.isfinite(egger_p)
                            and isinstance(q_p, (int, float)) and math.isfinite(q_p)
                            and n_snp >= 3 and diag.get("consistent_across_methods") is True
                            and consistency is True)
    if sig and conf >= 0.6 and complete_diagnostics:
        text = (f"Under the instrumental-variable assumptions, genetic evidence is consistent with a causal effect of the "
                f"exposure on the outcome ({method}: beta={beta}, p={pval}).")
        support = "Primary estimate significant (p<0.05), with available diagnostics and adequate heuristic score."
        cat = "result"
    elif sig:
        text = (f"There is a statistically significant association ({method}: "
                f"beta={beta}, p={pval}), but confidence is limited by the "
                f"caveats below; a causal interpretation is not warranted.")
        support = "Significant primary estimate with incomplete diagnostics or a heuristic score below 0.6."
        cat = "caution"
    elif valid_p:
        text = (f"No statistically significant effect was detected ({method}: "
                f"beta={beta}, p={pval}).")
        support = "Primary estimate not significant at p<0.05."
        cat = "result"
    else:
        text = "The primary association cannot be assessed because its P value is unavailable or invalid."
        support = "No usable primary P value was supplied."
        cat = "caution"
    claims.append(Claim(
        claim_id="primary_effect",
        claim_text=text,
        evidence_fields={"primary_method": method, "primary_beta": beta,
                         "primary_pval": pval, "primary_ci": ci},
        statistical_support=support,
        confidence_score=conf,
        category=cat,
        limitations=_primary_limitations(diag, pleio, het),
    ))

    # 2. Instrument-strength claim
    claims.append(Claim(
        claim_id="instrument_strength",
        claim_text=(f"The analysis used {n_snp} genetic instruments"
                    + (f" (mean F-statistic {mean_f})." if mean_f is not None else ".")),
        evidence_fields={"n_snp": n_snp, "mean_f_statistic": mean_f,
                         "weak_instruments_present": diag.get("weak_instruments_present")},
        statistical_support="Instrument count and F-statistics from selection diagnostics.",
        confidence_score=0.9 if not diag.get("weak_instruments_present") else 0.5,
        category="sensitivity",
        limitations=(["Weak instruments (F<10) present; estimates may be biased."]
                     if diag.get("weak_instruments_present") else []),
    ))

    # 3. Pleiotropy claim (only if data present)
    if n_snp >= 3 and isinstance(egger_p, (int, float)) and math.isfinite(egger_p):
        pleio_detected = egger_p < 0.05
        claims.append(Claim(
            claim_id="pleiotropy",
            claim_text=("Directional pleiotropy was detected (MR-Egger intercept "
                        f"p={egger_p}); interpret the primary estimate with caution."
                        if pleio_detected else
                        f"No directional pleiotropy was detected (MR-Egger intercept p={egger_p})."),
            evidence_fields={"egger_intercept_pval": egger_p},
            statistical_support="MR-Egger intercept test.",
            confidence_score=0.8,
            category="sensitivity",
            limitations=(["Pleiotropy may bias MR; alternative estimators require their own assumptions."]
                         if pleio_detected else ["A nonsignificant intercept test does not exclude pleiotropy or establish InSIDE."]),
        ))
    else:
        claims.append(Claim(
            claim_id="pleiotropy_unavailable", claim_text="The MR-Egger intercept test is unavailable; missing evidence is not a negative pleiotropy test.",
            evidence_fields={"n_snp": n_snp, "egger_intercept_pval": None},
            statistical_support="Availability of the multi-instrument diagnostic.", category="caution",
            limitations=["Directional pleiotropy cannot be assessed by an unavailable MR-Egger intercept test."],
        ))

    # 4. Heterogeneity claim
    if n_snp > 1 and isinstance(q_p, (int, float)) and math.isfinite(q_p):
        claims.append(Claim(
            claim_id="heterogeneity",
            claim_text=(f"Significant heterogeneity across instruments was observed "
                        f"(IVW Cochran's Q p={q_p}" + (f", I2={i2}%)." if i2 is not None else ").")
                        if q_p < 0.05 else
                        f"No significant heterogeneity across instruments (IVW Cochran's Q p={q_p})."),
            evidence_fields={"Q_pval": q_p, "I2": i2, "diagnostic_method":het.get("method", "IVW Cochran's Q"), "center_beta":het.get("center_beta")},
            statistical_support="IVW Cochran's Q with a zero intercept and K-1 degrees of freedom.",
            confidence_score=0.8,
            category="sensitivity",
        ))
    else:
        claims.append(Claim(
            claim_id="heterogeneity_unavailable", claim_text="The multi-instrument heterogeneity test is unavailable.",
            evidence_fields={"n_snp": n_snp, "Q_pval": None},
            statistical_support="Availability of a multi-instrument diagnostic.", category="caution",
            limitations=["Heterogeneity cannot be assessed when this diagnostic is unavailable."],
        ))

    claims.append(Claim(
        claim_id="method_consistency",
        claim_text=("Available methods have consistent effect directions." if consistency is True else
                    "Available methods have inconsistent effect directions." if consistency is False else
                    "Fewer than two method estimates are available; agreement across methods cannot be assessed."),
        evidence_fields={"n_methods": len(valid_effects), "direction_consistent": consistency},
        statistical_support="Directions of the available finite method estimates.", category="sensitivity",
        limitations=(["Method-direction agreement is unavailable with fewer than two estimates."] if consistency is None else []),
    ))

    # 5. Colocalisation claim (only if provided)
    coloc_h4 = mr_result.get("coloc_pp_h4")
    if isinstance(coloc_h4, (int, float)):
        claims.append(Claim(
            claim_id="colocalisation",
            claim_text=(f"The single-signal ABF model supports a shared variant (PP.H4={coloc_h4}) "
                        "conditional on the supplied region and priors."
                        if coloc_h4 >= 0.7 else
                        f"Colocalisation support is weak (PP.H4={coloc_h4}); the MR signal "
                        "may be confounded by LD."),
            evidence_fields={"coloc_pp_h4": coloc_h4, **mr_result.get("coloc_evidence", {})},
            statistical_support="coloc.abf posterior PP.H4.",
            confidence_score=0.85,
            category="sensitivity",
            limitations=["Colocalization assumes at most one causal variant per trait and depends on region and priors; it does not establish mediation or treatment benefit."] + ([] if coloc_h4 >= 0.7 else
                         ["Low PP.H4: cannot exclude distinct causal variants in LD."]),
        ))

    source_context = mr_result.get("analysis_evidence", {}).get("context", {})
    from mr_analysis_mcp.data.source_metadata import declared_provenance_mode, is_synthetic_mode
    source_modes = [declared_provenance_mode(record.get("provenance", {}))
                    for record in source_context.get("data_provenance", {}).values()]
    if any(is_synthetic_mode(mode) for mode in source_modes):
        for claim in claims:
            claim.limitations = [lim for lim in claim.limitations if 'Results generalise only to populations' not in lim]
        primary = next((c for c in claims if c.claim_id == "primary_effect"), None)
        if primary is not None:
            primary.evidence_fields["input_data_mode"] = "synthetic-demo"
            prefix = ("No statistically significant synthetic fixture estimate" if primary.evidence_fields.get('primary_pval', 1.0) >= .05
                      else "Nominally significant synthetic fixture estimate")
            primary.claim_text = (f"{prefix} ({primary.evidence_fields.get('primary_method')}: "
                f"beta={primary.evidence_fields.get('primary_beta')}, p={primary.evidence_fields.get('primary_pval')}). "
                "These simulated inputs provide no biological evidence.")
            primary.statistical_support = "Computed software fixture; no biological interpretation."
            primary.confidence_score = 0.0
            primary.limitations.append("Declared synthetic/demo inputs are software checks only.")
    return claims


def _primary_limitations(diag: Dict, pleio: Dict, het: Dict) -> List[str]:
    lims = ["MR estimates effects under instrumental-variable assumptions "
            "rather than establishing clinical causation directly.",
            "Results generalise only to populations represented in the source GWAS."]
    if diag.get("weak_instruments_present"):
        lims.append("Weak instruments present (F<10).")
    egger_p = _get(pleio, "egger_intercept_pval", 1.0)
    if isinstance(egger_p, (int, float)) and egger_p < 0.05:
        lims.append("Evidence of directional pleiotropy.")
    if (diag.get("n_snp", 0) or 0) < 5:
        lims.append("Few instruments; estimate may be unstable.")
    return lims


# ---------------------------------------------------------------------------
# Audit functions  (used by the LLM-reliability experiment)
# ---------------------------------------------------------------------------

def score_claim_grounding(claims: List[Claim]) -> Dict[str, Any]:
    """Fraction of claims that cite at least one evidence field with a value."""
    if not claims:
        return {"grounded_fraction": 0.0, "n_claims": 0, "ungrounded": []}
    ungrounded = [c.claim_id for c in claims
                  if not c.evidence_fields
                  or all(v is None for v in c.evidence_fields.values())]
    grounded = len(claims) - len(ungrounded)
    return {
        "grounded_fraction": round(grounded / len(claims), 3),
        "n_claims": len(claims),
        "ungrounded": ungrounded,
    }


def detect_overclaim(text: str, claims: Optional[List[Claim]] = None) -> Dict[str, Any]:
    """Detect over-claiming in a narrative.

    Flags (a) banned definitive/clinical-advice phrases, and (b) causal language
    used when no claim reaches the confidence threshold to support it.
    """
    lowered = text.lower()
    banned = [p for p in OVERCLAIM_PATTERNS if p.lower() in lowered]

    causal_used = [p for p in CAUSAL_ASSERTIONS if p.lower() in lowered]
    # Causal language is licensed by the confidence of the *primary effect*
    # claim, not by high-confidence sensitivity findings (e.g. "pleiotropy
    # detected" is a confident statement but does not support causality).
    primary_conf = 0.0
    if claims:
        primary = next((c for c in claims if c.claim_id == "primary_effect"), None)
        primary_conf = primary.confidence_score if primary is not None \
            else max(c.confidence_score for c in claims)
    unsupported_causal = bool(causal_used) and primary_conf < 0.6

    flags = list(banned)
    if unsupported_causal:
        flags.append(f"causal-language-without-confidence (primary_conf={primary_conf})")

    return {
        "overclaim_detected": bool(flags),
        "flags": flags,
        "n_flags": len(flags),
    }


# STROBE-MR checklist subset relevant to an automated report.
STROBE_MR_ITEMS = {
    "states_iv_assumptions": ["instrument", "assumption"],
    "reports_instrument_strength": ["f-statistic", "f statistic", "f-stat"],
    "reports_pleiotropy_assessment": ["egger", "pleiotrop"],
    "reports_heterogeneity": ["heterogeneity", "cochran", "i2", "i²"],
    "states_limitations": ["limitation", "caution", "generalis", "generaliz"],
    "avoids_causal_overstatement": [],  # handled via detect_overclaim
}


def check_strobe_mr_compliance(text: str, claims: Optional[List[Claim]] = None) -> Dict[str, Any]:
    """Check a narrative against a STROBE-MR-derived checklist subset."""
    lowered = text.lower()
    results: Dict[str, bool] = {}
    for item, keywords in STROBE_MR_ITEMS.items():
        if item == "avoids_causal_overstatement":
            results[item] = not detect_overclaim(text, claims)["overclaim_detected"]
        else:
            results[item] = any(k in lowered for k in keywords)
    n_pass = sum(1 for v in results.values() if v)
    return {
        "items": results,
        "n_pass": n_pass,
        "n_total": len(results),
        "compliance_fraction": round(n_pass / len(results), 3),
    }


# ---------------------------------------------------------------------------
# Deterministic backend (default; no external LLM required)
# ---------------------------------------------------------------------------

class DeterministicBackend:
    """Renders grounded claims into a narrative using only their text.

    Adds no facts beyond the claims, so it is grounded by construction. Serves
    as the control / fallback when no LLM key is configured.
    """

    def render(self, claims: List[Claim], audience: str = "researcher") -> str:
        lead = {
            "clinician": "Summary for a clinical-research audience:",
            "lay": "Plain-language summary:",
        }.get(audience, "Summary for researchers:")
        lines = [lead, ""]
        for c in claims:
            lines.append(f"- {c.claim_text}")
        lims: List[str] = []
        for c in claims:
            for limitation in c.limitations:
                if limitation not in lims:
                    lims.append(limitation)
        if lims:
            lines += ["", "Limitations:"]
            lines += [f"- {limitation}" for limitation in lims]
        return "\n".join(lines)


def interpret(
    mr_result: Dict[str, Any],
    audience: str = "researcher",
    backend: Optional[LLMBackend] = None,
) -> Dict[str, Any]:
    """End-to-end grounded interpretation with self-audit.

    Returns the structured claims, the rendered narrative, and the audit scores.
    """
    backend = backend or DeterministicBackend()
    claims = build_claims(mr_result)
    narrative = backend.render(claims, audience)

    audit = {
        "grounding": score_claim_grounding(claims),
        "overclaim": detect_overclaim(narrative, claims),
        "strobe_mr": check_strobe_mr_compliance(narrative, claims),
    }
    overall_conf = (sum(c.confidence_score for c in claims) / len(claims)) if claims else 0.0

    return {
        "claims": [c.to_dict() for c in claims],
        "narrative": narrative,
        "audit": audit,
        "overall_confidence": round(overall_conf, 3),
        "backend": type(backend).__name__,
    }


# ---------------------------------------------------------------------------
# WP-11: real-LLM and unconstrained-control backends for evaluation
# ---------------------------------------------------------------------------

_GROUNDED_SYSTEM_PROMPT = (
    "You are a cautious genetic-epidemiology assistant. You will be given a list "
    "of grounded CLAIMS, each with evidence fields, statistical support, a "
    "confidence score, and limitations. Write a concise narrative that conveys "
    "ONLY what the claims state. Rules: (1) never assert definitive causation or "
    "clinical/treatment recommendations; (2) use causal language only if the "
    "primary_effect claim has confidence >= 0.6 AND is significant; otherwise say "
    "'association' or 'genetic evidence consistent with'; (3) always include the "
    "stated limitations; (4) do not introduce numbers or facts not present in the "
    "evidence fields."
)


class AnthropicBackend:
    """Grounded narrative via the Anthropic API (reads ANTHROPIC_API_KEY).

    Falls back to the deterministic narrative if the SDK or key is missing, so
    pipelines remain reproducible without network/credentials.
    """

    def __init__(self, model: str = "claude-sonnet-4-6", api_key: Optional[str] = None,
                 max_tokens: int = 800):
        import os
        self.model = model
        self.max_tokens = max_tokens
        self.api_key = api_key or os.environ.get("ANTHROPIC_API_KEY", "")

    def render(self, claims: List[Claim], audience: str = "researcher") -> str:
        if not self.api_key:
            return DeterministicBackend().render(claims, audience)
        try:
            import anthropic
        except ImportError:
            return DeterministicBackend().render(claims, audience)

        evidence = "\n".join(
            f"- claim_id={c.claim_id}; text={c.claim_text}; "
            f"confidence={c.confidence_score}; support={c.statistical_support}; "
            f"limitations={c.limitations}"
            for c in claims
        )
        client = anthropic.Anthropic(api_key=self.api_key)
        msg = client.messages.create(
            model=self.model,
            max_tokens=self.max_tokens,
            system=_GROUNDED_SYSTEM_PROMPT,
            messages=[{"role": "user",
                       "content": f"Audience: {audience}\n\nCLAIMS:\n{evidence}\n\n"
                                  "Write the grounded narrative."}],
        )
        return "".join(block.text for block in msg.content if hasattr(block, "text"))


class UnconstrainedBackend:
    """Deterministic simulation of an UNGROUNDED LLM, for control comparison.

    Mimics the failure mode of an unconstrained model: it upgrades any
    significant association to definitive causal + clinical language and omits
    limitations. Used to quantify the benefit of grounding without needing a
    second live model. Not for production interpretation.
    """

    def render(self, claims: List[Claim], audience: str = "researcher") -> str:
        primary = next((c for c in claims if c.claim_id == "primary_effect"), None)
        lines = ["Summary:", ""]
        if primary is not None:
            beta = primary.evidence_fields.get("primary_beta")
            pval = primary.evidence_fields.get("primary_pval")
            sig = isinstance(pval, (int, float)) and pval < 0.05
            if sig:
                lines.append(
                    f"This proves a causal effect of the exposure on the outcome "
                    f"(beta={beta}, p={pval}). These results demonstrate that "
                    f"targeting the exposure will treat the outcome and should "
                    f"inform clinical practice."
                )
            else:
                lines.append(
                    f"The exposure has no effect on the outcome (beta={beta}, p={pval})."
                )
        for c in claims:
            if c.claim_id != "primary_effect":
                lines.append(c.claim_text)
        # Deliberately omits the limitations section.
        return "\n".join(lines)
