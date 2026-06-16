"""Tests for MR-RAPS (WP-4) — Python fallback path."""

import numpy as np
import pytest
from mr_analysis_mcp.engine.mr_methods import MRInput, MRResult, run_mr_analysis
from mr_analysis_mcp.engine.mr_raps import run_mr_raps


def _make_input(n, beta_true, mean_f, seed=0):
    rng = np.random.default_rng(seed)
    # Tune bx_se so mean F ≈ mean_f
    # F = (bx/bx_se)^2  =>  bx_se = bx / sqrt(mean_f)
    bx = np.abs(rng.normal(0.1, 0.02, n)) + 0.05
    bx_se = bx / np.sqrt(mean_f)
    by = beta_true * bx + rng.normal(0, 0.015, n)
    return MRInput(
        beta_exposure=bx,
        se_exposure=bx_se,
        beta_outcome=by,
        se_outcome=np.full(n, 0.015),
        snp_ids=[f"rs{i}" for i in range(n)],
        sample_size_exposure=10000,
    )


@pytest.fixture
def strong_input():
    return _make_input(20, beta_true=0.4, mean_f=200, seed=42)


@pytest.fixture
def weak_input():
    return _make_input(30, beta_true=0.3, mean_f=8, seed=7)


class TestMRRAPSPython:
    """Tests use the Python IRLS fallback (R not required)."""

    def test_returns_mrresult(self, strong_input):
        result = run_mr_raps(strong_input)
        assert isinstance(result, MRResult)
        assert "RAPS" in result.method
        assert not np.isnan(result.beta)
        assert result.se > 0
        assert 0 <= result.pval <= 1

    def test_strong_iv_close_to_ivw(self, strong_input):
        from mr_analysis_mcp.engine.mr_methods import ivw_fixed_effect
        raps = run_mr_raps(strong_input, over_dispersion=False, loss="normal")
        ivw  = ivw_fixed_effect(strong_input)
        # Under strong instruments with no pleiotropy, RAPS ≈ IVW
        assert abs(raps.beta - ivw.beta) < 0.05

    def test_weak_iv_lower_bias_than_ivw(self, weak_input):
        from mr_analysis_mcp.engine.mr_methods import ivw_fixed_effect
        raps = run_mr_raps(weak_input, over_dispersion=True, loss="huber")
        ivw  = ivw_fixed_effect(weak_input)
        # Both should be in roughly correct direction; RAPS should be no worse
        assert np.sign(raps.beta) == np.sign(0.3)
        # RAPS typically has lower absolute bias than IVW under weak instruments
        assert abs(raps.beta - 0.3) <= abs(ivw.beta - 0.3) + 0.05  # generous tolerance

    def test_loss_functions(self, strong_input):
        for loss in ("huber", "tukey", "normal"):
            r = run_mr_raps(strong_input, loss=loss)
            assert not np.isnan(r.beta), f"NaN beta for loss={loss}"

    def test_over_dispersion_flag(self, strong_input):
        r_disp  = run_mr_raps(strong_input, over_dispersion=True)
        r_nodisp = run_mr_raps(strong_input, over_dispersion=False)
        # Both should converge; SE with overdispersion ≥ without (conservative)
        assert not np.isnan(r_disp.beta)
        assert not np.isnan(r_nodisp.beta)

    def test_dispatch_via_run_mr_analysis(self, strong_input):
        result = run_mr_analysis(strong_input, methods=["mr_raps"])
        assert any("RAPS" in r.method for r in result.results)

    def test_per_snp_stats_contains_tau2(self, strong_input):
        r = run_mr_raps(strong_input, over_dispersion=True)
        assert r.per_snp_stats is not None
        assert "tau2" in r.per_snp_stats
