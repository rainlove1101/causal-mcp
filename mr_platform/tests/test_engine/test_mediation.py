"""Tests for WP-10 multi-omics: QTL schema, source adapters, mediation."""

import numpy as np
import pandas as pd
import pytest

from mr_analysis_mcp.engine.mr_methods import MRInput
from mr_analysis_mcp.engine.mediation import mediation_analysis, chain_mediation
from mr_analysis_mcp.data.qtl_schema import (
    QTLAssociation, qtl_from_dataframe,
)
from mr_analysis_mcp.data.qtl_sources import load_qtl, list_available_features


def _mr_input(n, beta_true, seed, exp_mean=0.15):
    rng = np.random.default_rng(seed)
    bx = np.abs(rng.normal(exp_mean, 0.02, n)) + 0.05
    by = beta_true * bx + rng.normal(0, 0.01, n)
    return MRInput(
        beta_exposure=bx, se_exposure=np.full(n, 0.01),
        beta_outcome=by, se_outcome=np.full(n, 0.015),
        snp_ids=[f"rs{i}" for i in range(n)],
        sample_size_exposure=30000, sample_size_outcome=30000,
    )


class TestQTLSchema:
    def test_construct_and_subset(self):
        n = 10
        q = QTLAssociation(
            feature_id="PCSK9", qtl_type="pqtl", source="deCODE",
            rsids=[f"rs{i}" for i in range(n)],
            beta=np.linspace(0.1, 0.5, n), se=np.full(n, 0.02),
            ea=np.array(["A"] * n), oa=np.array(["G"] * n),
            pos=np.arange(n) * 1000 + 55_000_000,
            is_cis=np.array([True] * 5 + [False] * 5),
        )
        assert q.n_variants == 10
        cis = q.cis_only()
        assert cis.n_variants == 5

    def test_invalid_qtl_type_raises(self):
        with pytest.raises(ValueError):
            QTLAssociation(
                feature_id="X", qtl_type="bogus", source="s",
                rsids=["rs1"], beta=np.array([0.1]), se=np.array([0.01]),
                ea=np.array(["A"]), oa=np.array(["G"]),
            )

    def test_from_dataframe_alias_resolution(self):
        df = pd.DataFrame({
            "SNP": ["rs1", "rs2"], "Effect": [0.2, 0.3],
            "StandardError": [0.01, 0.02], "A1": ["A", "C"], "A2": ["G", "T"],
            "P": [1e-9, 1e-5],
        })
        q = qtl_from_dataframe(df, feature_id="IL6R", qtl_type="pqtl", source="UKB-PPP")
        assert q.n_variants == 2
        assert q.feature_id == "IL6R"
        np.testing.assert_allclose(q.beta, [0.2, 0.3])
        assert q.pval is not None

    def test_from_dataframe_missing_columns_raises(self):
        df = pd.DataFrame({"SNP": ["rs1"], "Effect": [0.2]})
        with pytest.raises(ValueError):
            qtl_from_dataframe(df, feature_id="X", qtl_type="eqtl", source="GTEx")

    def test_to_dataframe_roundtrip_for_harmonise(self):
        q = QTLAssociation(
            feature_id="G", qtl_type="eqtl", source="GTEx",
            rsids=["rs1", "rs2"], beta=np.array([0.1, 0.2]), se=np.array([0.01, 0.02]),
            ea=np.array(["A", "C"]), oa=np.array(["G", "T"]),
            pval=np.array([1e-8, 1e-6]),
        )
        df = q.to_dataframe()
        assert {"rsid", "beta", "se", "ea", "oa", "p"}.issubset(df.columns)


class TestQTLSources:
    def test_load_qtl_from_dir(self, tmp_path):
        df = pd.DataFrame({
            "rsid": ["rs1", "rs2", "rs3"], "beta": [0.3, 0.4, 0.2],
            "se": [0.01, 0.02, 0.015], "effect_allele": ["A", "C", "T"],
            "other_allele": ["G", "T", "A"], "pval": [1e-10, 1e-8, 1e-6],
        })
        df.to_csv(tmp_path / "PCSK9.tsv", sep="\t", index=False)
        q = load_qtl(tmp_path, "PCSK9", source="deCODE")
        assert q.qtl_type == "pqtl"
        assert q.n_variants == 3
        assert q.sample_size is None  # Resource totals cannot establish this feature's N.

    def test_missing_file_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            load_qtl(tmp_path, "NOPE", source="deCODE")

    def test_list_available_features(self, tmp_path):
        (tmp_path / "PCSK9.tsv").write_text("rsid\tbeta\n")
        (tmp_path / "IL6R.txt").write_text("rsid\tbeta\n")
        feats = list_available_features(tmp_path)
        assert set(feats) == {"PCSK9", "IL6R"}


class TestMediation:
    def test_full_mediation_detected(self):
        # exposure -> mediator (0.6), mediator -> outcome (0.5)
        # indirect = 0.30; set total = 0.30 so proportion mediated ~ 1.0
        em = _mr_input(20, 0.6, seed=1)
        mo = _mr_input(20, 0.5, seed=2)
        eo = _mr_input(20, 0.30, seed=3)
        res = mediation_analysis(eo, em, mo)
        assert res["indirect_effect"]["beta"] == pytest.approx(0.30, abs=0.05)
        assert res["indirect_effect"]["sobel_pval"] < 0.05
        assert res["proportion_mediated"] is not None
        assert 0.6 < res["proportion_mediated"] < 1.4

    def test_no_mediation(self):
        # mediator -> outcome is null, so indirect ~ 0
        em = _mr_input(20, 0.6, seed=4)
        mo = _mr_input(20, 0.0, seed=5)
        eo = _mr_input(20, 0.4, seed=6)
        res = mediation_analysis(eo, em, mo)
        assert abs(res["indirect_effect"]["beta"]) < 0.05
        assert res["indirect_effect"]["sobel_pval"] >= 0.05

    def test_chain_mediation(self):
        links = [_mr_input(20, 0.5, seed=10), _mr_input(20, 0.6, seed=11),
                 _mr_input(20, 0.7, seed=12)]
        total = _mr_input(20, 0.21, seed=13)  # 0.5*0.6*0.7 = 0.21
        res = chain_mediation(links, total)
        assert res["chain_indirect_effect"]["beta"] == pytest.approx(0.21, abs=0.05)
        assert len(res["per_link"]) == 3

    def test_chain_requires_two_links(self):
        with pytest.raises(ValueError):
            chain_mediation([_mr_input(10, 0.5, seed=1)], _mr_input(10, 0.5, seed=2))
