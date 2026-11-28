"""Tests for MR-PRESSO (WP-3) — Python fallback path."""

import numpy as np
import pytest
from mr_analysis_mcp.engine.mr_methods import MRInput
from mr_analysis_mcp.engine.mr_presso import run_mr_presso


def _make_input(bx, bx_se, by, by_se, prefix="rs"):
    n = len(bx)
    return MRInput(
        beta_exposure=np.array(bx),
        se_exposure=np.array(bx_se),
        beta_outcome=np.array(by),
        se_outcome=np.array(by_se),
        snp_ids=[f"{prefix}{i}" for i in range(n)],
    )


@pytest.fixture
def null_input():
    """20 valid instruments with no pleiotropy. True causal beta = 0.3."""
    rng = np.random.default_rng(42)
    n = 20
    bx = rng.normal(0.10, 0.02, n)
    by = 0.3 * bx + rng.normal(0, 0.015, n)
    return _make_input(bx, [0.01] * n, by, [0.015] * n)


@pytest.fixture
def outlier_input():
    """20 instruments, 2 planted directional-pleiotropic outliers."""
    rng = np.random.default_rng(123)
    n = 20
    bx = np.abs(rng.normal(0.12, 0.02, n)) + 0.05
    by = 0.3 * bx + rng.normal(0, 0.015, n)
    # Plant 2 outliers at indices 3 and 7 with large pleiotropic shift
    by[3] += 0.45
    by[7] -= 0.40
    return _make_input(bx, [0.01] * n, by, [0.02] * n), [3, 7]


class TestMRPRESSOPython:
    """Tests use the Python fallback (R not required)."""

    def test_null_global_pval_not_significant(self, null_input):
        result = run_mr_presso(null_input, n_sim=500, seed=42)
        assert result["available"] is True
        # With no real outliers, global test should be non-significant
        assert result["global_pval"] > 0.05

    def test_outlier_global_pval_significant(self, outlier_input):
        data, _ = outlier_input
        result = run_mr_presso(data, n_sim=1000, seed=0)
        assert result["available"] is True
        assert result["global_pval"] < 0.05, (
            f"Expected significant global test for data with planted outliers, got p={result['global_pval']}"
        )

    def test_outlier_indices_detected(self, outlier_input):
        data, true_outliers = outlier_input
        result = run_mr_presso(data, n_sim=2000, seed=0)
        detected = set(result["outlier_indices"])
        # At least one of the two planted outliers should be caught
        assert len(detected & set(true_outliers)) >= 1, (
            f"Planted outliers {true_outliers} not found in detected {detected}"
        )

    def test_corrected_beta_available_when_outliers_found(self, outlier_input):
        data, _ = outlier_input
        result = run_mr_presso(data, n_sim=1000, seed=0)
        if result["n_outliers"] > 0:
            assert result["corrected_beta"] is not None
            assert result["corrected_se"] is not None
            assert result["distortion_pval"] is not None

    def test_no_outlier_test_skips_loo(self, null_input):
        result = run_mr_presso(null_input, n_sim=200, seed=1, outlier_test=False)
        assert result["outlier_indices"] == []
        assert result["corrected_beta"] is None

    def test_too_few_instruments(self):
        tiny = _make_input([0.1, 0.2], [0.01, 0.01], [0.05, 0.08], [0.02, 0.02])
        result = run_mr_presso(tiny, n_sim=100)
        assert result["available"] is False
        assert result["global_pval"] is None
        assert result["n_outliers"] is None

    def test_result_structure(self, null_input):
        result = run_mr_presso(null_input, n_sim=200, seed=7)
        for key in ("available", "method", "global_pval", "n_outliers",
                    "outlier_indices", "distortion_pval", "corrected_beta", "corrected_se"):
            assert key in result, f"Missing key: {key}"
