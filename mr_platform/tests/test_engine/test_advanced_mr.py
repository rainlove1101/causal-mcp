"""Tests for advanced MR methods — WP-6: coloc-integrated drug-target scoring."""

import numpy as np
import pytest
from mr_analysis_mcp.engine.mr_methods import MRInput
from mr_analysis_mcp.engine.coloc import ColocResult
from mr_analysis_mcp.engine.advanced_mr import drug_target_mr_analysis


def _make_coloc_result(pp_h4: float) -> ColocResult:
    pp_h3 = 1.0 - pp_h4 - 0.01
    return ColocResult(
        pp_h0=0.005, pp_h1=0.005, pp_h2=0.0,
        pp_h3=max(pp_h3, 0.0),
        pp_h4=pp_h4,
        pp_h4_conditional=pp_h4 / (max(pp_h3, 0.0) + pp_h4) if (max(pp_h3, 0.0) + pp_h4) > 0 else 0.0,
        n_snps=50,
        best_snp_pp_h4=pp_h4 * 0.4,
    )


@pytest.fixture
def strong_pqtl_input() -> MRInput:
    """cis-pQTL data with strong instruments (mean F >> 100) and clear MR signal."""
    rng = np.random.default_rng(20260615)
    n = 8
    bx = rng.normal(0.25, 0.02, n)
    return MRInput(
        beta_exposure=bx,
        se_exposure=np.full(n, 0.01),
        beta_outcome=0.4 * bx + rng.normal(0, 0.01, n),
        se_outcome=np.full(n, 0.015),
        snp_ids=[f"rs_pqtl_{i}" for i in range(n)],
        sample_size_exposure=50000,
        sample_size_outcome=80000,
    )


class TestDrugTargetMRScoring:
    """Tests for the 100-point C2 scoring system."""

    def test_high_pp_h4_yields_high_priority(self, strong_pqtl_input):
        coloc = _make_coloc_result(0.9)
        result = drug_target_mr_analysis(
            protein_qtl_data=strong_pqtl_input,
            disease_gwas_data=strong_pqtl_input,
            gene_name="PCSK9",
            coloc_result=coloc,
        )
        assert result["prioritization_priority"] == "high"
        assert result["score_breakdown"]["colocalization"] == 20
        assert result["coloc_pp_h4"] == pytest.approx(0.9)

    def test_low_pp_h4_lowers_score_and_priority(self, strong_pqtl_input):
        coloc_high = _make_coloc_result(0.9)
        coloc_low = _make_coloc_result(0.1)
        r_high = drug_target_mr_analysis(
            protein_qtl_data=strong_pqtl_input,
            disease_gwas_data=strong_pqtl_input,
            gene_name="PCSK9",
            coloc_result=coloc_high,
        )
        r_low = drug_target_mr_analysis(
            protein_qtl_data=strong_pqtl_input,
            disease_gwas_data=strong_pqtl_input,
            gene_name="PCSK9",
            coloc_result=coloc_low,
        )
        assert r_low["prioritization_score"] < r_high["prioritization_score"]
        assert r_low["prioritization_priority"] in ("medium", "low")
        assert r_high["prioritization_priority"] == "high"
        assert r_low["score_breakdown"]["colocalization"] == 0

    def test_no_coloc_scores_zero_for_colocalization(self, strong_pqtl_input):
        result = drug_target_mr_analysis(
            protein_qtl_data=strong_pqtl_input,
            disease_gwas_data=strong_pqtl_input,
            gene_name="PCSK9",
            coloc_result=None,
        )
        assert result["score_breakdown"]["colocalization"] == 0
        assert "coloc_pp_h4" not in result

    def test_score_breakdown_sums_to_total(self, strong_pqtl_input):
        coloc = _make_coloc_result(0.85)
        result = drug_target_mr_analysis(
            protein_qtl_data=strong_pqtl_input,
            disease_gwas_data=strong_pqtl_input,
            gene_name="PCSK9",
            coloc_result=coloc,
        )
        assert sum(result["score_breakdown"].values()) == result["prioritization_score"]

    def test_phe_mr_safety_adds_points(self, strong_pqtl_input):
        r_safe = drug_target_mr_analysis(
            protein_qtl_data=strong_pqtl_input,
            disease_gwas_data=strong_pqtl_input,
            gene_name="PCSK9",
            phe_mr_safety={"safe": True},
        )
        r_none = drug_target_mr_analysis(
            protein_qtl_data=strong_pqtl_input,
            disease_gwas_data=strong_pqtl_input,
            gene_name="PCSK9",
        )
        assert r_safe["score_breakdown"]["phe_mr_safety"] == 10
        assert r_none["score_breakdown"]["phe_mr_safety"] == 0
        assert r_safe["prioritization_score"] == r_none["prioritization_score"] + 10

    def test_cross_ancestry_adds_points(self, strong_pqtl_input):
        r_yes = drug_target_mr_analysis(
            protein_qtl_data=strong_pqtl_input,
            disease_gwas_data=strong_pqtl_input,
            gene_name="PCSK9",
            cross_ancestry_consistent=True,
        )
        r_no = drug_target_mr_analysis(
            protein_qtl_data=strong_pqtl_input,
            disease_gwas_data=strong_pqtl_input,
            gene_name="PCSK9",
            cross_ancestry_consistent=None,
        )
        assert r_yes["score_breakdown"]["cross_ancestry"] == 10
        assert r_no["score_breakdown"]["cross_ancestry"] == 0

    def test_score_total_max_100(self, strong_pqtl_input):
        coloc = _make_coloc_result(0.95)
        result = drug_target_mr_analysis(
            protein_qtl_data=strong_pqtl_input,
            disease_gwas_data=strong_pqtl_input,
            gene_name="PCSK9",
            coloc_result=coloc,
            phe_mr_safety={"safe": True},
            cross_ancestry_consistent=True,
        )
        assert result["prioritization_score"] <= 100
