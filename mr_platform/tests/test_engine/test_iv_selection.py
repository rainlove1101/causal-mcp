"""Tests for instrument selection, focusing on LD-clumping integration."""

import numpy as np
import pandas as pd
import pytest

from mr_analysis_mcp.engine.iv_selection import select_instruments


def _exposure_df(n=20, seed=1):
    rng = np.random.default_rng(seed)
    # Strong, genome-wide significant SNPs on distinct chromosomes/positions.
    return pd.DataFrame({
        "rsid": [f"rs{i}" for i in range(n)],
        "chr": rng.integers(1, 23, n),
        "pos": rng.integers(1, 250_000_000, n),
        "ea": rng.choice(list("ACGT"), n),
        "beta": rng.normal(0.1, 0.02, n),
        "se": np.full(n, 0.01),
        "pval": np.full(n, 1e-12),
    })


class TestClumpingMethod:
    def test_distance_fallback_when_no_clumper(self):
        df = _exposure_df()
        res = select_instruments(df, steiger_filter=False, clumping="distance")
        assert res["diagnostic"]["clumping_method"] == "distance"
        assert res["n_instruments"] > 0

    def test_injected_clumper_used(self):
        df = _exposure_df()
        keep = ["rs0", "rs1", "rs2"]

        def fake_clumper(rsids, pvals):
            assert set(keep).issubset(set(rsids))
            return keep

        res = select_instruments(df, steiger_filter=False,
                                 clumper=fake_clumper, clumping="auto")
        assert res["diagnostic"]["clumping_method"] == "ld_reference"
        kept_ids = {inst["rsid"] for inst in res["instruments"]}
        assert kept_ids.issubset(set(keep))

    def test_auto_falls_back_when_clumper_fails(self):
        df = _exposure_df()

        def broken_clumper(rsids, pvals):
            raise RuntimeError("network down")

        res = select_instruments(df, steiger_filter=False,
                                 clumper=broken_clumper, clumping="auto")
        assert res["diagnostic"]["clumping_method"] == "distance"

    def test_opengwas_mode_raises_on_failure(self):
        df = _exposure_df()

        def broken_clumper(rsids, pvals):
            raise RuntimeError("network down")

        with pytest.raises(RuntimeError):
            select_instruments(df, steiger_filter=False,
                               clumper=broken_clumper, clumping="opengwas")

    def test_clumping_method_recorded_in_diagnostic(self):
        df = _exposure_df()
        res = select_instruments(df, steiger_filter=False, clumping="distance")
        assert "clumping_method" in res["diagnostic"]
        assert "ld_reference_note" in res["diagnostic"]
