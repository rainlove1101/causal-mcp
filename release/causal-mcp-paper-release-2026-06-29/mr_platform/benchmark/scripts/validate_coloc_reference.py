#!/usr/bin/env python
"""Validate Python coloc.abf against an independent reference calculation.

If the R package `coloc` is installed, this script also records that fact and
can be extended to call R coloc.abf. The default benchmark uses a separate
Python implementation of the coloc approximate-Bayes-factor equations so the
experiment remains executable in minimal environments.

Usage from mr_platform/:
    python benchmark/scripts/validate_coloc_reference.py
"""

from __future__ import annotations

import math
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from mr_analysis_mcp.engine.coloc import coloc_abf  # noqa: E402


TABLES = ROOT / "results" / "tables"


def _logsumexp(values: np.ndarray) -> float:
    m = float(np.max(values))
    return m + float(np.log(np.sum(np.exp(values - m))))


def independent_coloc(beta1, se1, beta2, se2, p1=1e-4, p2=1e-4, p12=1e-5, sd=0.15) -> dict:
    b1 = np.asarray(beta1, dtype=float)
    s1 = np.asarray(se1, dtype=float)
    b2 = np.asarray(beta2, dtype=float)
    s2 = np.asarray(se2, dtype=float)

    def labf(beta, se):
        v = se**2
        w = sd**2
        r = w / (v + w)
        return 0.5 * (np.log1p(-r) + r * (beta / se) ** 2)

    l1 = labf(b1, s1)
    l2 = labf(b2, s2)
    lsum1 = _logsumexp(l1)
    lsum2 = _logsumexp(l2)
    lsum12 = _logsumexp(l1 + l2)
    # log(exp(lsum1+lsum2)-exp(lsum12))
    total = lsum1 + lsum2
    lsum3 = -math.inf if total <= lsum12 else total + math.log1p(-math.exp(lsum12 - total))
    vals = np.array(
        [
            0.0,
            math.log(p1) + lsum1,
            math.log(p2) + lsum2,
            math.log(p1) + math.log(p2) + lsum3,
            math.log(p12) + lsum12,
        ]
    )
    denom = _logsumexp(vals)
    pp = np.exp(vals - denom)
    return {f"PP.H{i}": float(pp[i]) for i in range(5)}


def scenario(seed: int, kind: str, n: int = 120) -> dict:
    rng = np.random.default_rng(seed)
    se1 = np.full(n, 0.04)
    se2 = np.full(n, 0.04)
    beta1 = rng.normal(0, 0.01, n)
    beta2 = rng.normal(0, 0.01, n)
    if kind == "shared":
        idx = n // 2
        beta1[idx] = 0.32
        beta2[idx] = 0.30
    elif kind == "distinct":
        beta1[n // 3] = 0.32
        beta2[2 * n // 3] = 0.30
    elif kind == "trait1_only":
        beta1[n // 2] = 0.32
    elif kind == "null":
        pass
    else:
        raise ValueError(kind)
    return {"beta1": beta1, "se1": se1, "beta2": beta2, "se2": se2}


def has_r_coloc() -> bool:
    if shutil.which("Rscript") is None:
        return False
    cmd = ["Rscript", "-e", "quit(status=ifelse(requireNamespace('coloc', quietly=TRUE), 0, 1))"]
    return subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode == 0


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    r_available = has_r_coloc()
    rows = []
    for kind in ["shared", "distinct", "trait1_only", "null"]:
        data = scenario(20260615, kind)
        py = coloc_abf(**data).to_dict()
        ref = independent_coloc(**data)
        row = {
            "scenario": kind,
            "reference": "independent_python_formula",
            "r_coloc_available": r_available,
        }
        for key in ["PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4"]:
            row[f"python_{key}"] = py[key]
            row[f"reference_{key}"] = ref[key]
            row[f"absdiff_{key}"] = abs(py[key] - ref[key])
        row["max_absdiff"] = max(row[f"absdiff_PP.H{i}"] for i in range(5))
        rows.append(row)

    out = pd.DataFrame(rows)
    out.to_csv(TABLES / "coloc_reference_benchmark.csv", index=False)
    print(f"R coloc available: {r_available}")
    print(f"Wrote {TABLES / 'coloc_reference_benchmark.csv'}")
    print(out[["scenario", "max_absdiff", "python_PP.H4", "reference_PP.H4"]].to_string(index=False))


if __name__ == "__main__":
    main()
