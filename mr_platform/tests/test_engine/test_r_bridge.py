"""Tests for the R subprocess bridge (WP-2)."""

from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest

from mr_analysis_mcp.engine.r_bridge import r_available, run_r


class TestRAvailable:
    def test_returns_false_when_rscript_absent(self):
        with patch("mr_analysis_mcp.engine.r_bridge._resolve_rscript", return_value=None):
            assert r_available() is False

    def test_returns_true_when_rscript_found(self):
        with patch("mr_analysis_mcp.engine.r_bridge._resolve_rscript",
                   return_value="/usr/bin/Rscript"):
            assert r_available() is True


class TestRunRNoR:
    """run_r degrades gracefully when Rscript is absent."""

    def test_returns_available_false(self):
        with patch("mr_analysis_mcp.engine.r_bridge._resolve_rscript", return_value=None):
            result = run_r("cat('hello')")
        assert result["available"] is False
        assert "reason" in result
        assert "Rscript" in result["reason"]

    def test_no_exception_with_inputs(self):
        df = pd.DataFrame({"x": [1, 2, 3]})
        with patch("mr_analysis_mcp.engine.r_bridge._resolve_rscript", return_value=None):
            result = run_r("cat('hi')", inputs={"df": df}, outputs=["out"])
        assert result["available"] is False


@pytest.mark.skipif(not r_available(), reason="Rscript not available on this machine")
class TestRunRWithR:
    """Smoke tests that require a real R installation.

    On Windows, Rscript may be found by directory glob but fail to execute
    with WinError 50 ("The request is not supported"). In that case the
    tests skip rather than fail, since the failure is environmental.
    """

    @pytest.fixture(autouse=True)
    def _require_working_r(self):
        """Skip the class if Rscript is found but cannot execute."""
        try:
            result = run_r("cat('ok')")
            if result.get("error") and "WinError" in str(result.get("reason", "")):
                pytest.skip("Rscript found but cannot execute (WinError 50)")
        except Exception:
            pass  # run_r should not raise; fall through to test

    def test_simple_arithmetic(self):
        script = 'write.csv(data.frame(result = 1 + 1), "out.csv", row.names = FALSE)'
        result = run_r(script, outputs=["out"])
        if result.get("error") and "WinError" in str(result.get("reason", "")):
            pytest.skip("Rscript cannot execute on this Windows configuration")
        assert result["available"] is True
        assert result["error"] is False
        df = result["out"]
        assert isinstance(df, pd.DataFrame)
        assert int(df["result"].iloc[0]) == 2

    def test_input_roundtrip(self):
        df_in = pd.DataFrame({"a": [1.0, 2.0, 3.0], "b": [4.0, 5.0, 6.0]})
        script = (
            'df_out <- data.frame(sum_ab = df_in$a + df_in$b)\n'
            'write.csv(df_out, "df_out.csv", row.names = FALSE)'
        )
        result = run_r(script, inputs={"df_in": df_in}, outputs=["df_out"])
        if result.get("error") and "WinError" in str(result.get("reason", "")):
            pytest.skip("Rscript cannot execute on this Windows configuration")
        assert result["error"] is False
        out = result["df_out"]
        expected = np.array([5.0, 7.0, 9.0])
        np.testing.assert_allclose(out["sum_ab"].values, expected)

    def test_r_error_returns_error_flag(self):
        result = run_r("stop('deliberate error')")
        if result.get("error") and "WinError" in str(result.get("reason", "")):
            pytest.skip("Rscript cannot execute on this Windows configuration")
        assert result["available"] is True
        assert result["error"] is True
        assert "deliberate error" in result["reason"]

    def test_json_output(self):
        script = (
            'library(jsonlite)\n'
            'writeLines(toJSON(list(val = 42)), "res.json")'
        )
        # Only run if jsonlite is available; skip silently otherwise
        result = run_r(script, outputs=["res"])
        if result["error"] and "jsonlite" in result.get("reason", ""):
            pytest.skip("jsonlite not installed in R")
        if result["error"] is False:
            assert result["res"] is not None
