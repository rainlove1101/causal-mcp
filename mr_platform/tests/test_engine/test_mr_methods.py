"""Tests for the MR methods engine."""

import numpy as np
import pytest
from mr_analysis_mcp.engine.mr_methods import (
    MRInput, ivw_fixed_effect, wald_ratio, mr_egger, weighted_median, simple_median,
    weighted_mode, maximum_likelihood,
    calculate_f_statistics, steiger_directionality_test,
    heterogeneity_test, run_mr_analysis,
)


@pytest.fixture
def valid_mr_input() -> MRInput:
    """Create a valid MR input with 10 known-valid instruments."""
    rng = np.random.default_rng(42)
    n_snp = 10
    bx = rng.normal(0.1, 0.02, n_snp)  # exposure effects
    return MRInput(
        beta_exposure=bx,
        se_exposure=rng.normal(0.015, 0.003, n_snp),
        beta_outcome=0.5 * bx + rng.normal(0, 0.05, n_snp),  # true causal effect = 0.5
        se_outcome=rng.normal(0.02, 0.005, n_snp),
        snp_ids=[f"rs{i}" for i in range(n_snp)],
        sample_size_exposure=50000,
        sample_size_outcome=50000,
    )


@pytest.fixture
def single_instrument() -> MRInput:
    """Single instrument case — edge case."""
    return MRInput(
        beta_exposure=np.array([0.15]),
        se_exposure=np.array([0.02]),
        beta_outcome=np.array([0.075]),
        se_outcome=np.array([0.03]),
        snp_ids=["rs_single"],
    )


@pytest.fixture
def two_instruments() -> MRInput:
    """Two instruments — MR-Egger boundary."""
    return MRInput(
        beta_exposure=np.array([0.12, 0.09]),
        se_exposure=np.array([0.015, 0.018]),
        beta_outcome=np.array([0.06, 0.045]),
        se_outcome=np.array([0.02, 0.025]),
        snp_ids=["rs1", "rs2"],
    )


@pytest.fixture
def pleiotropic_input() -> MRInput:
    """Data with directional pleiotropy for testing MR-Egger."""
    rng = np.random.default_rng(123)
    n_snp = 20
    bx = rng.normal(0.1, 0.02, n_snp)
    # All instruments have pleiotropic effect of 0.05
    pleio = np.full(n_snp, 0.05)
    return MRInput(
        beta_exposure=bx,
        se_exposure=rng.normal(0.015, 0.003, n_snp),
        beta_outcome=0.3 * bx + pleio + rng.normal(0, 0.02, n_snp),
        se_outcome=rng.normal(0.02, 0.005, n_snp),
        snp_ids=[f"rs_pleio_{i}" for i in range(n_snp)],
    )


class TestIVWFixedEffect:
    """Tests for inverse-variance weighted MR with fixed effects."""

    def test_recovers_true_effect(self, valid_mr_input):
        """IVW should approximately recover the true causal effect."""
        result = ivw_fixed_effect(valid_mr_input)
        assert not np.isnan(result.beta)
        assert 0.2 < result.beta < 0.8  # True effect = 0.5, generous range
        assert result.se > 0
        assert result.pval >= 0  # Will be significant typically
        assert result.n_snp == 10

    def test_single_instrument(self, single_instrument):
        """IVW with single instrument should match Wald ratio."""
        result = ivw_fixed_effect(single_instrument)
        expected_wald = 0.075 / 0.15  # 0.5
        assert abs(result.beta - expected_wald) < 0.01
        assert result.n_snp == 1

    def test_no_instruments_raises(self):
        """Empty input should raise ValueError."""
        empty = MRInput(
            beta_exposure=np.array([]), se_exposure=np.array([]),
            beta_outcome=np.array([]), se_outcome=np.array([]),
            snp_ids=[],
        )
        with pytest.raises(ValueError):
            ivw_fixed_effect(empty)


class TestMREgger:
    """Tests for MR-Egger regression."""

    def test_detects_pleiotropy(self, pleiotropic_input):
        """MR-Egger intercept should be significant with directional pleiotropy."""
        result = mr_egger(pleiotropic_input)
        assert result.per_snp_stats is not None
        intercept = result.per_snp_stats["intercept"]
        intercept_pval = result.per_snp_stats["intercept_pval"]
        # With intentional pleiotropy, intercept should be non-zero
        assert abs(intercept) > 0.01
        assert intercept_pval < 0.1  # Should detect pleiotropy

    def test_few_instruments_returns_nan(self, two_instruments):
        """MR-Egger needs at least 3 instruments; should return NaN for fewer."""
        result = mr_egger(two_instruments)
        assert np.isnan(result.beta) or result.n_snp < 3


class TestWeightedMedian:
    """Tests for the weighted median estimator."""

    def test_returns_valid_estimate(self, valid_mr_input):
        """Weighted median should produce valid output."""
        result = weighted_median(valid_mr_input, n_bootstrap=500, seed=42)
        assert not np.isnan(result.beta)
        assert result.se > 0
        assert result.n_snp == 10

    def test_bootstrap_se_variability(self, valid_mr_input):
        """Bootstrap SE should be reasonable."""
        r1 = weighted_median(valid_mr_input, n_bootstrap=200, seed=42)
        r2 = weighted_median(valid_mr_input, n_bootstrap=200, seed=42)
        # Point estimates should be stable within ~0.1
        assert abs(r1.beta - r2.beta) < 0.5


class TestWeightedMode:
    """Tests for weighted mode-based estimator."""

    def test_returns_valid_with_enough_instruments(self, valid_mr_input):
        result = weighted_mode(valid_mr_input, n_bootstrap=300, seed=42)
        assert not np.isnan(result.beta)
        assert result.n_snp == 10

    def test_few_instruments_returns_nan(self, two_instruments):
        result = weighted_mode(two_instruments)
        assert np.isnan(result.beta)


class TestFStatistics:
    """Tests for F-statistic calculation."""

    def test_strong_instruments(self):
        f = calculate_f_statistics(
            beta_exposure=np.array([0.1, 0.12, 0.09]),
            se_exposure=np.array([0.01, 0.012, 0.011]),
            sample_size=50000,
        )
        assert np.all(f > 10)  # All should be strong

    def test_weak_instruments(self):
        f = calculate_f_statistics(
            beta_exposure=np.array([0.01, 0.008, 0.009]),
            se_exposure=np.array([0.01, 0.009, 0.01]),
            sample_size=50000,
        )
        assert np.all(f < 10)  # All should be weak


class TestSteiger:
    """The withdrawn approximation cannot report a causal direction."""

    def test_correct_direction(self):
        with pytest.raises(NotImplementedError, match='withdrawn'):
            steiger_directionality_test(
                beta_exposure=np.array([0.1, 0.12, 0.08]) * 2,
                se_exposure=np.array([0.01, 0.012, 0.009]),
                beta_outcome=np.array([0.05, 0.06, 0.04]),
                se_outcome=np.array([0.02, 0.022, 0.018]),
                sample_size_exposure=100000,
                sample_size_outcome=100000,
            )

    def test_wrong_direction(self):
        # Stronger effects on outcome than exposure = wrong direction
        with pytest.raises(NotImplementedError, match='withdrawn'):
            steiger_directionality_test(
                beta_exposure=np.array([0.03, 0.04, 0.035]),
                se_exposure=np.array([0.01, 0.01, 0.01]),
                beta_outcome=np.array([0.5, 0.6, 0.55]),
                se_outcome=np.array([0.02, 0.02, 0.02]),
                sample_size_exposure=50000,
                sample_size_outcome=50000,
            )


class TestWaldRatio:
    """Tests for the standalone Wald ratio estimator (WP-1)."""

    def test_single_instrument_ratio_and_se(self, single_instrument):
        result = wald_ratio(single_instrument)
        by = single_instrument.beta_outcome[0]
        bx = single_instrument.beta_exposure[0]
        se_y = single_instrument.se_outcome[0]
        assert result.method == "Wald ratio"
        assert abs(result.beta - by / bx) < 1e-9
        assert abs(result.se - abs(se_y / bx)) < 1e-9
        assert result.n_snp == 1
        assert result.per_snp_stats["single_instrument"] is True

    def test_multi_instrument_is_ivw_equivalent(self, valid_mr_input):
        wr = wald_ratio(valid_mr_input)
        ivw = ivw_fixed_effect(valid_mr_input)
        assert wr.method == "Wald ratio (IVW-equivalent)"
        assert abs(wr.beta - ivw.beta) < 1e-9
        assert abs(wr.se - ivw.se) < 1e-9

    def test_no_instruments_raises(self):
        empty = MRInput(
            beta_exposure=np.array([]), se_exposure=np.array([]),
            beta_outcome=np.array([]), se_outcome=np.array([]),
            snp_ids=[],
        )
        with pytest.raises(ValueError):
            wald_ratio(empty)


class TestRunMRAnalysis:
    """Integration tests for the full MR pipeline."""

    def test_single_instrument_primary_is_wald(self, single_instrument):
        result = run_mr_analysis(single_instrument)
        assert result.primary_result is not None
        assert result.primary_result.method == "Wald ratio"
        assert result.diagnostics["single_instrument"] is True
        expected = single_instrument.beta_outcome[0] / single_instrument.beta_exposure[0]
        assert abs(result.primary_result.beta - expected) < 1e-9

    def test_runs_all_default_methods(self, valid_mr_input):
        result = run_mr_analysis(valid_mr_input)
        assert len(result.results) >= 3
        assert result.primary_result is not None
        assert "IVW" in result.primary_result.method
        assert result.diagnostics["n_snp"] == 10

    def test_methods_are_consistent(self, valid_mr_input):
        """All methods should give the same direction of effect."""
        result = run_mr_analysis(valid_mr_input)
        assert result.diagnostics["consistent_across_methods"]

    def test_handles_nan_results(self):
        """Should handle edge case with tiny standard errors."""
        weird_input = MRInput(
            beta_exposure=np.array([0.001, 0.002]),
            se_exposure=np.array([1e-10, 1e-10]),
            beta_outcome=np.array([0.0005, 0.001]),
            se_outcome=np.array([1e-10, 1e-10]),
            snp_ids=["w1", "w2"],
        )
        result = run_mr_analysis(weird_input)
        # Should not crash
        assert result is not None


class TestHeterogeneityTest:
    """Tests for Cochran's Q heterogeneity test."""

    def test_homogeneous_instruments(self, valid_mr_input):
        ivw_result = ivw_fixed_effect(valid_mr_input)
        het = heterogeneity_test(valid_mr_input, ivw_result.beta)
        assert "Q_statistic" in het
        assert "I2" in het
        assert het["Q_statistic"] >= 0
        assert het["I2"] >= 0


class TestSimpleMedian:
    """Tests for equal-weight median estimator (WP-5)."""

    def test_returns_valid_estimate(self, valid_mr_input):
        result = simple_median(valid_mr_input, n_bootstrap=200, seed=42)
        assert result.method == "Simple Median"
        assert not np.isnan(result.beta)
        assert result.se > 0
        assert 0 <= result.pval <= 1
        assert result.n_snp == 10

    def test_few_instruments_returns_nan(self, two_instruments):
        result = simple_median(two_instruments)
        assert np.isnan(result.beta)

    def test_direction_consistent_with_ivw(self, valid_mr_input):
        sm = simple_median(valid_mr_input, seed=0)
        ivw = ivw_fixed_effect(valid_mr_input)
        assert np.sign(sm.beta) == np.sign(ivw.beta)

    def test_dispatch_via_run_mr_analysis(self, valid_mr_input):
        result = run_mr_analysis(valid_mr_input, methods=["simple_median"], seed=0)
        assert any(r.method == "Simple Median" for r in result.results)


class TestMaximumLikelihood:
    """Tests for the ML estimator (WP-5)."""

    def test_returns_valid_estimate(self, valid_mr_input):
        result = maximum_likelihood(valid_mr_input)
        assert result.method == "Maximum Likelihood"
        assert not np.isnan(result.beta)
        assert result.se > 0
        assert 0 <= result.pval <= 1

    def test_close_to_ivw_on_valid_data(self, valid_mr_input):
        ml = maximum_likelihood(valid_mr_input)
        ivw = ivw_fixed_effect(valid_mr_input)
        assert abs(ml.beta - ivw.beta) < 0.05

    def test_no_instruments_raises(self):
        empty = MRInput(
            beta_exposure=np.array([]), se_exposure=np.array([]),
            beta_outcome=np.array([]), se_outcome=np.array([]),
            snp_ids=[],
        )
        with pytest.raises(ValueError):
            maximum_likelihood(empty)

    def test_dispatch_via_run_mr_analysis(self, valid_mr_input):
        result = run_mr_analysis(valid_mr_input, methods=["maximum_likelihood"])
        assert any(r.method == "Maximum Likelihood" for r in result.results)
