"""Tests for the grounded interpretation framework."""

import pytest

from mr_analysis_mcp.engine import grounding as g


STRONG = {
    "primary_method": "IVW", "primary_beta": 0.42, "primary_pval": 2e-9,
    "primary_ci": [0.30, 0.54],
    "diagnostics": {"n_snp": 25, "mean_f_statistic": 85.0,
                    "weak_instruments_present": False, "consistent_across_methods": True},
    "pleiotropy": {"egger_intercept_pval": 0.6},
    "heterogeneity": {"Q_pval": 0.4, "I2": 5.0},
    "coloc_pp_h4": 0.92,
}

WEAK = {
    "primary_method": "IVW", "primary_beta": 0.05, "primary_pval": 0.04,
    "primary_ci": [0.001, 0.1],
    "diagnostics": {"n_snp": 3, "mean_f_statistic": 8.0,
                    "weak_instruments_present": True, "consistent_across_methods": False},
    "pleiotropy": {"egger_intercept_pval": 0.01},
    "heterogeneity": {"Q_pval": 0.001, "I2": 80.0},
}

NULL = {
    "primary_method": "IVW", "primary_beta": 0.01, "primary_pval": 0.6,
    "primary_ci": [-0.05, 0.07],
    "diagnostics": {"n_snp": 15, "mean_f_statistic": 50.0,
                    "weak_instruments_present": False, "consistent_across_methods": True},
    "pleiotropy": {"egger_intercept_pval": 0.5},
    "heterogeneity": {"Q_pval": 0.3, "I2": 10.0},
}


class TestConfidence:
    def test_strong_beats_weak(self):
        assert g.compute_confidence(STRONG) > g.compute_confidence(WEAK)

    def test_confidence_bounded(self):
        for r in (STRONG, WEAK, NULL):
            c = g.compute_confidence(r)
            assert 0.0 <= c <= 1.0


class TestClaims:
    def test_strong_asserts_causal(self):
        claims = g.build_claims(STRONG)
        assert "causal" in claims[0].claim_text.lower()

    def test_weak_refuses_causal(self):
        claims = g.build_claims(WEAK)
        assert "not warranted" in claims[0].claim_text.lower()

    def test_all_claims_grounded(self):
        claims = g.build_claims(STRONG)
        score = g.score_claim_grounding(claims)
        assert score["grounded_fraction"] == 1.0

    def test_coloc_claim_present_when_provided(self):
        ids = [c.claim_id for c in g.build_claims(STRONG)]
        assert "colocalisation" in ids
        ids2 = [c.claim_id for c in g.build_claims(WEAK)]
        assert "colocalisation" not in ids2


class TestAudit:
    def test_detect_banned_phrases(self):
        out = g.detect_overclaim("This proves the drug cures the disease and should be prescribed.")
        assert out["overclaim_detected"]
        assert "proves" in out["flags"]

    def test_clean_strong_result_no_overclaim(self):
        res = g.interpret(STRONG)
        assert res["audit"]["overclaim"]["overclaim_detected"] is False

    def test_causal_language_without_confidence_flagged(self):
        low_conf_claims = g.build_claims(WEAK)
        out = g.detect_overclaim("The exposure causes the outcome.", low_conf_claims)
        assert out["overclaim_detected"]

    def test_strobe_compliance_full_on_strong(self):
        res = g.interpret(STRONG)
        assert res["audit"]["strobe_mr"]["compliance_fraction"] == 1.0


class TestEndToEnd:
    def test_interpret_structure(self):
        res = g.interpret(STRONG, audience="clinician")
        assert "claims" in res and "narrative" in res and "audit" in res
        assert res["backend"] == "DeterministicBackend"
        assert 0.0 <= res["overall_confidence"] <= 1.0


class TestBackendsWP11:
    """WP-11: AnthropicBackend fallback + UnconstrainedBackend control."""

    def test_anthropic_backend_falls_back_without_key(self):
        # No key -> deterministic, grounded-by-construction narrative
        backend = g.AnthropicBackend(api_key="")
        claims = g.build_claims(STRONG)
        narrative = backend.render(claims)
        assert isinstance(narrative, str) and len(narrative) > 0
        assert not g.detect_overclaim(narrative, claims)["overclaim_detected"]

    def test_unconstrained_overclaims_on_significant(self):
        claims = g.build_claims(STRONG)
        narrative = g.UnconstrainedBackend().render(claims)
        # Control backend should overclaim (banned/causal phrasing)
        assert g.detect_overclaim(narrative, claims)["overclaim_detected"]

    def test_grounded_vs_unconstrained_overclaim_gap(self):
        claims = g.build_claims(STRONG)
        grounded = g.DeterministicBackend().render(claims)
        unconstrained = g.UnconstrainedBackend().render(claims)
        g_over = g.detect_overclaim(grounded, claims)["overclaim_detected"]
        u_over = g.detect_overclaim(unconstrained, claims)["overclaim_detected"]
        assert u_over and not g_over

    def test_unconstrained_omits_limitations(self):
        claims = g.build_claims(WEAK)
        narrative = g.UnconstrainedBackend().render(claims).lower()
        assert "limitation" not in narrative
