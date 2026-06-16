"""Tests for coloc.abf colocalisation."""

import numpy as np
import pytest

from mr_analysis_mcp.engine.coloc import coloc_abf, approx_bayes_factors


def _locus(n=8, se=0.05):
    return [se] * n


class TestColocAbf:
    def test_shared_causal_variant_high_h4(self):
        """Same SNP strongly associated with both traits -> high PP.H4."""
        n = 8
        b1 = [0.5] + [0.01] * (n - 1)
        b2 = [0.45] + [0.01] * (n - 1)
        r = coloc_abf(b1, _locus(n), b2, _locus(n), snp_ids=[f"rs{i}" for i in range(n)])
        assert r.pp_h4 > 0.8
        assert r.colocalises(0.7)
        assert r.best_snp == "rs0"

    def test_distinct_causal_variants_high_h3(self):
        """Different SNPs drive each trait -> high PP.H3, not colocalised."""
        n = 8
        b1 = [0.5] + [0.01] * (n - 1)
        b2 = [0.01] * n
        b2[4] = 0.5
        r = coloc_abf(b1, _locus(n), b2, _locus(n))
        assert r.pp_h3 > 0.8
        assert not r.colocalises(0.7)

    def test_null_signal_high_h0(self):
        n = 8
        b = [0.01] * n
        r = coloc_abf(b, _locus(n), b, _locus(n))
        assert r.pp_h0 > 0.8

    def test_posteriors_sum_to_one(self):
        n = 6
        b1 = [0.4, 0.02, 0.01, 0.3, 0.01, 0.02]
        b2 = [0.35, 0.01, 0.02, 0.25, 0.01, 0.01]
        r = coloc_abf(b1, _locus(n), b2, _locus(n))
        total = r.pp_h0 + r.pp_h1 + r.pp_h2 + r.pp_h3 + r.pp_h4
        assert abs(total - 1.0) < 1e-9

    def test_h4_conditional(self):
        n = 8
        b1 = [0.5] + [0.01] * (n - 1)
        b2 = [0.45] + [0.01] * (n - 1)
        r = coloc_abf(b1, _locus(n), b2, _locus(n))
        assert 0.0 <= r.pp_h4_conditional <= 1.0
        assert r.pp_h4_conditional >= r.pp_h4 - 1e-9  # conditional >= marginal

    def test_validation_errors(self):
        with pytest.raises(ValueError):
            coloc_abf([], [], [], [])
        with pytest.raises(ValueError):
            coloc_abf([0.1], [0.0], [0.1], [0.1])  # zero SE
        with pytest.raises(ValueError):
            coloc_abf([0.1, 0.2], [0.1], [0.1], [0.1])  # length mismatch

    def test_abf_monotonic_in_z(self):
        """Larger |z| should give a larger approximate Bayes factor."""
        labf = approx_bayes_factors(np.array([0.05, 0.5]), np.array([0.05, 0.05]))
        assert labf[1] > labf[0]
