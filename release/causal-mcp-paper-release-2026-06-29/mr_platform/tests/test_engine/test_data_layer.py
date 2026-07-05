import numpy as np
import pandas as pd

from mr_analysis_mcp.data.gwas_data import GWASDataCache, search_gwas
from mr_analysis_mcp.data.harmonise import extract_harmonised_arrays, harmonise_alleles
from mr_analysis_mcp.data.opengwas_client import OpenGWASClient


def test_search_gwas_abbreviation_sorted_by_sample_size():
    results = search_gwas("bmi")

    assert [r["id"] for r in results[:2]] == ["ieu-b-40", "ieu-a-2"]
    assert all("Body mass index" in r["trait"] for r in results)


def test_gwas_cache_roundtrip(tmp_path):
    cache = GWASDataCache(str(tmp_path))
    data = pd.DataFrame({
        "rsid": ["rs1"],
        "beta": [0.1],
        "se": [0.02],
        "pval": [1e-8],
    })

    cache.save_gwas_data("ieu-test", data, {"id": "ieu-test", "source": "unit-test"})

    assert cache.has_cache("ieu-test")
    pd.testing.assert_frame_equal(cache.load_gwas_data("ieu-test"), data)
    assert cache.load_metadata("ieu-test")["source"] == "unit-test"


def test_harmonise_handles_strand_forward_and_reverse_matches():
    exposure = pd.DataFrame({
        "rsid": ["rs_forward", "rs_reverse"],
        "ea": ["A", "A"],
        "oa": ["G", "G"],
        "beta": [0.2, 0.3],
        "se": [0.01, 0.02],
        "pval": [1e-9, 2e-9],
        "eaf": [0.2, 0.2],
    })
    outcome = pd.DataFrame({
        "rsid": ["rs_forward", "rs_reverse"],
        "ea": ["T", "C"],
        "oa": ["C", "T"],
        "beta": [0.1, 0.4],
        "se": [0.03, 0.04],
        "pval": [0.01, 0.02],
    })

    result = harmonise_alleles(exposure, outcome)
    actions = {s["rsid"]: s["action"] for s in result["harmonised_snps"]}
    beta_out = {s["rsid"]: s["beta_out"] for s in result["harmonised_snps"]}

    assert result["n_harmonised"] == 2
    assert actions["rs_forward"] == "strand_matched"
    assert actions["rs_reverse"] == "strand_flipped_outcome"
    assert beta_out["rs_forward"] == 0.1
    assert beta_out["rs_reverse"] == -0.4


def test_harmonise_removes_ambiguous_palindromic_from_counts_and_arrays():
    exposure = pd.DataFrame({
        "rsid": ["rs_pal"],
        "ea": ["A"],
        "oa": ["T"],
        "beta": [0.2],
        "se": [0.01],
        "pval": [1e-9],
        "eaf": [0.5],
    })
    outcome = pd.DataFrame({
        "rsid": ["rs_pal"],
        "ea": ["T"],
        "oa": ["A"],
        "beta": [0.1],
        "se": [0.03],
        "pval": [0.01],
    })

    result = harmonise_alleles(exposure, outcome)
    arrays = extract_harmonised_arrays(result)

    assert result["n_original"] == 1
    assert result["n_harmonised"] == 0
    assert result["n_removed"] == 1
    assert result["n_ambiguous"] == 1
    assert result["harmonised_snps"][0]["action"] == "ambiguous_palindromic_removed"
    assert len(arrays["beta_exposure"]) == 0


def test_opengwas_parse_dict_and_alias_search(monkeypatch, tmp_path):
    client = OpenGWASClient(jwt="token", cache_dir=str(tmp_path))

    class Response:
        def raise_for_status(self):
            return None

        def json(self):
            return {
                "ieu-a-test": {
                    "trait": "Coronary artery disease",
                    "sample_size": 12345,
                    "nsnp": 99,
                    "population": "EUR",
                    "author": "Unit",
                    "year": 2026,
                }
            }

    class FakeHttp:
        def get(self, *args, **kwargs):
            return Response()

    client._http = FakeHttp()
    results = client.search_gwas_datasets("cad")

    assert len(results) == 1
    assert results[0]["id"] == "ieu-a-test"
    assert results[0]["trait"] == "Coronary artery disease"


def test_opengwas_parse_response_normalizes_columns(tmp_path):
    client = OpenGWASClient(jwt="token", cache_dir=str(tmp_path))
    data = [{
        "rsid": "rs1",
        "chromosome": "1",
        "pos": "123",
        "effect_allele": "A",
        "other_allele": "G",
        "effect_allele_frequency": "0.42",
        "beta": "0.1",
        "standard_error": "0.02",
        "p_value": "1e-8",
        "sample_size": "1000",
    }]

    df = client._parse_response_to_df(data)

    assert list(df[["rsid", "chr", "position", "ea", "oa"]].iloc[0]) == ["rs1", "1", "123", "A", "G"]
    assert np.isclose(df.loc[0, "beta"], 0.1)
    assert np.isclose(df.loc[0, "se"], 0.02)
    assert np.isclose(df.loc[0, "p"], 1e-8)
    assert np.isclose(df.loc[0, "n"], 1000)
