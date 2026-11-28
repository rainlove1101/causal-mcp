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


class TestMolecularAssociationScope:
    """Unverified gene labels and supplied flags cannot produce target scores."""
    @pytest.mark.parametrize('options', [dict(coloc_result=_make_coloc_result(.9)),dict(coloc_result=_make_coloc_result(.1)),dict(coloc_result=None),dict(phe_mr_safety={'safe':True}),dict(cross_ancestry_consistent=True),dict(druggable_genome_filter=False),dict(coloc_result=_make_coloc_result(.95),phe_mr_safety={'safe':True},cross_ancestry_consistent=True)])
    def test_unverified_gene_has_no_cis_label_or_score(self, strong_pqtl_input, options):
        result=drug_target_mr_analysis(strong_pqtl_input,strong_pqtl_input,'PCSK9',**options)
        assert result['cis_status']=='unverified'
        assert result['gene_identity_status']=='caller_supplied_unverified'
        assert result['prioritization_score'] is None and result['prioritization_priority'] is None
        assert 'cis_mr_result' not in result and 'score_breakdown' not in result
        assert result['association_mr_result']['primary_beta'] is not None
