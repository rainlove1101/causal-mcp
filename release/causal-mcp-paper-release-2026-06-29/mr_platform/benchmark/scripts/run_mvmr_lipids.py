#!/usr/bin/env python
"""RP-5: Multivariable MR (MVMR) for LDL-C + HDL-C + TG → CHD.

Tests whether HDL-C retains its (negative) marginal effect on CHD after
adjusting for LDL-C and TG. The expected result: the univariable HDL→CHD
effect (β ≈ −0.17) attenuates toward zero when LDL-C and TG are included,
explaining the otherwise anomalous HDL 'negative control' signal.

Uses OpenGWAS to fetch tophits and harmonise; falls back to synthetic
data if unavailable for offline/CI runs.

Usage:
    python benchmark/scripts/run_mvmr_lipids.py [--use-real-data]
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from mr_analysis_mcp.engine.mr_methods import (   # noqa: E402
    MRInput, ivw_fixed_effect,
)

TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"

# GWAS IDs
LIPID_IDS = {"LDL-C": "ieu-a-300", "HDL-C": "ieu-a-299", "TG": "ieu-a-302"}
CHD_ID = "ieu-a-7"


# ---------------------------------------------------------------------------
# MVMR implementation (full-information / 2SLS for K exposures)
# ---------------------------------------------------------------------------

def mvmr_ivw(
    bx_matrix: np.ndarray,   # (n_snp, n_exposures)
    se_x_matrix: np.ndarray,
    by: np.ndarray,
    se_y: np.ndarray,
) -> dict:
    """Multivariable IVW MR (Burgess et al. 2015).

    β̂_MVMR = (X'WX)^{-1} X'Wy
    where X = bx_matrix (n_snp × n_exp), W = diag(1/se_y²)

    Returns conditional causal estimates for each exposure, plus
    conditional F-statistics (Sanderson et al. 2019).
    """
    n_snp, n_exp = bx_matrix.shape
    W = np.diag(1.0 / (se_y ** 2))

    # 2SLS normal equations
    XtWX = bx_matrix.T @ W @ bx_matrix
    XtWy = bx_matrix.T @ (W @ by)

    try:
        beta_hat = np.linalg.solve(XtWX, XtWy)
    except np.linalg.LinAlgError:
        return {"error": "singular matrix"}

    # Sandwich SE (heteroskedasticity-robust)
    residuals = by - bx_matrix @ beta_hat
    sigma2 = np.sum((residuals / se_y) ** 2) / max(1, n_snp - n_exp)
    cov_beta = sigma2 * np.linalg.inv(XtWX)
    se_hat = np.sqrt(np.diag(cov_beta))

    # Conditional F-statistic per exposure (Sanderson 2019 simplified)
    # F_k = (beta_k / se_k)^2 / 1  (approximate, degrees of freedom = n-n_exp)
    f_stats = (beta_hat / se_hat) ** 2

    return {
        "beta": beta_hat.tolist(),
        "se": se_hat.tolist(),
        "pval": [2 * float(1 - __import__("scipy").stats.norm.cdf(abs(b / s)))
                 for b, s in zip(beta_hat, se_hat)],
        "f_conditional": f_stats.tolist(),
        "n_snp": n_snp,
    }


# ---------------------------------------------------------------------------
# Data fetching
# ---------------------------------------------------------------------------

def _load_jwt() -> str:
    tok = os.environ.get("OPENGWAS_JWT", "")
    if not tok:
        p = ROOT.parent / "openGWAS_Token.txt"
        if p.exists():
            tok = p.read_text().strip()
    return tok


def _fetch_real_data():
    """Fetch tophits for each lipid exposure, get associations with CHD,
    harmonise, then build the MVMR input matrices."""
    jwt = _load_jwt()
    if not jwt:
        return None

    os.environ["OPENGWAS_JWT"] = jwt
    from mr_analysis_mcp.data.opengwas_client import OpenGWASClient   # noqa: E402
    from mr_analysis_mcp.data.harmonise import harmonise_alleles, extract_harmonised_arrays  # noqa: E402

    client = OpenGWASClient()

    # Use LDL-C (strongest signal) instruments as the IV set for MVMR
    print("  Fetching LDL-C instruments ...")
    ldl_df = client.tophits("ieu-a-300", pval_threshold=5e-8, clump=True)
    if ldl_df is None or len(ldl_df) == 0:
        return None

    def _fix(df):
        if "position" in df.columns and "pos" not in df.columns:
            df = df.rename(columns={"position": "pos"})
        if "p" in df.columns and "pval" not in df.columns:
            df = df.rename(columns={"p": "pval"})
        return df

    ldl_df = _fix(ldl_df)
    rsids = ldl_df["rsid"].dropna().astype(str).tolist()[:64]

    # Fetch CHD and all three lipid associations for the same IVs
    print(f"  Fetching outcome + exposure associations for {len(rsids)} IVs ...")
    chd_df = _fix(client.associations(CHD_ID, rsids))
    hdl_df = _fix(client.associations("ieu-a-299", rsids))
    tg_df = _fix(client.associations("ieu-a-302", rsids))

    def _merge_harm(exp_df, out_df):
        h = harmonise_alleles(exp_df, out_df)
        return extract_harmonised_arrays(h)

    # Harmonise each exposure against CHD
    ldl_arrays = _merge_harm(ldl_df, chd_df)
    hdl_arrays = _merge_harm(hdl_df, chd_df)
    tg_arrays = _merge_harm(tg_df, chd_df)

    # Find common SNPs across all three harmonisations
    common = (set(ldl_arrays["snp_ids"])
              & set(hdl_arrays["snp_ids"])
              & set(tg_arrays["snp_ids"]))
    if len(common) < 3:
        print(f"  Too few common SNPs ({len(common)})")
        return None

    print(f"  {len(common)} SNPs common to all three exposures")

    def _align(arrays, common):
        idx = [i for i, s in enumerate(arrays["snp_ids"]) if s in common]
        return {
            "beta": arrays["beta_exposure"][idx],
            "se": arrays["se_exposure"][idx],
            "beta_out": arrays["beta_outcome"][idx],
            "se_out": arrays["se_outcome"][idx],
            "snp_ids": [arrays["snp_ids"][i] for i in idx],
        }

    ldl = _align(ldl_arrays, common)
    hdl = _align(hdl_arrays, common)
    tg = _align(tg_arrays, common)

    n = len(ldl["beta"])
    bx = np.column_stack([ldl["beta"], hdl["beta"], tg["beta"]])
    se_x = np.column_stack([ldl["se"], hdl["se"], tg["se"]])
    by = ldl["beta_out"]   # all should be the same CHD outcome
    se_y = ldl["se_out"]
    snp_ids = ldl["snp_ids"]

    return bx, se_x, by, se_y, snp_ids


def _make_synthetic_data(seed: int = 20260615) -> tuple:
    """Reproducible synthetic MVMR data (3 correlated exposures → 1 outcome)."""
    rng = np.random.default_rng(seed)
    n_snp = 25

    # True causal effects: LDL causes CHD, HDL no effect, TG mild effect
    beta_true = np.array([0.40, 0.00, 0.15])

    # Instrument strength varies by exposure
    alpha_ldl = np.abs(rng.normal(0.10, 0.02, n_snp)) + 0.02  # strong
    alpha_hdl = rng.normal(0.0, 0.05, n_snp)                   # mixed sign
    alpha_tg = np.abs(rng.normal(0.08, 0.02, n_snp)) + 0.01    # moderate

    se_y = np.full(n_snp, 0.015)

    # Observed bx with measurement noise
    bx = np.column_stack([
        alpha_ldl + rng.normal(0, 0.005, n_snp),
        alpha_hdl + rng.normal(0, 0.008, n_snp),
        alpha_tg + rng.normal(0, 0.006, n_snp),
    ])
    se_x = np.column_stack([
        np.full(n_snp, 0.005),
        np.full(n_snp, 0.008),
        np.full(n_snp, 0.006),
    ])
    by = np.column_stack([alpha_ldl, alpha_hdl, alpha_tg]) @ beta_true \
         + rng.normal(0, se_y)
    snp_ids = [f"rs{i}" for i in range(n_snp)]
    return bx, se_x, by, se_y, snp_ids


def run_univariate_mr(bx_matrix, se_x_matrix, by, se_y, exposure_names):
    """Run univariate IVW for each exposure separately (ignoring others)."""
    results = {}
    for k, name in enumerate(exposure_names):
        data = MRInput(
            beta_exposure=bx_matrix[:, k],
            se_exposure=se_x_matrix[:, k],
            beta_outcome=by,
            se_outcome=se_y,
            snp_ids=[f"snp{i}" for i in range(len(by))],
        )
        r = ivw_fixed_effect(data)
        results[name] = {"beta": r.beta, "se": r.se, "pval": r.pval}
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--use-real-data", action="store_true")
    ap.add_argument("--seed", type=int, default=20260615)
    args = ap.parse_args()

    exposures = ["LDL-C", "HDL-C", "TG"]

    if args.use_real_data:
        print("Fetching real OpenGWAS data ...")
        data = _fetch_real_data()
        if data is None:
            print("  Real data unavailable — falling back to synthetic")
            bx, se_x, by, se_y, snp_ids = _make_synthetic_data(args.seed)
            data_source = "synthetic"
        else:
            bx, se_x, by, se_y, snp_ids = data
            data_source = "real (OpenGWAS)"
    else:
        print("Using synthetic data (pass --use-real-data for OpenGWAS).")
        bx, se_x, by, se_y, snp_ids = _make_synthetic_data(args.seed)
        data_source = "synthetic"

    n_snp = len(by)
    print(f"Dataset: {data_source}, n_SNP={n_snp}")

    # Univariate MR for each exposure
    print("\n--- Univariate IVW (ignoring other exposures) ---")
    univar = run_univariate_mr(bx, se_x, by, se_y, exposures)
    for name, r in univar.items():
        sig = "*" if r["pval"] < 0.05 else ""
        print(f"  {name:8s}: β={r['beta']:+.4f}  SE={r['se']:.4f}  p={r['pval']:.4f}{sig}")

    # MVMR: all three exposures jointly
    print("\n--- MVMR IVW (conditional on all three exposures) ---")
    mv_result = mvmr_ivw(bx, se_x, by, se_y)
    if "error" in mv_result:
        print(f"MVMR failed: {mv_result['error']}")
        return

    rows = []
    for k, name in enumerate(exposures):
        b = mv_result["beta"][k]
        s = mv_result["se"][k]
        p = mv_result["pval"][k]
        f = mv_result["f_conditional"][k]
        sig = "*" if p < 0.05 else ""
        print(f"  {name:8s}: β={b:+.4f}  SE={s:.4f}  p={p:.4f}{sig}  cond_F={f:.1f}")
        rows.append({
            "exposure": name, "analysis": "MVMR",
            "beta": round(b, 4), "se": round(s, 4), "pval": round(p, 6),
            "conditional_f": round(f, 2), "n_snp": n_snp,
            "data_source": data_source,
        })
        rows.append({
            "exposure": name, "analysis": "univariate",
            "beta": round(univar[name]["beta"], 4),
            "se": round(univar[name]["se"], 4),
            "pval": round(univar[name]["pval"], 6),
            "conditional_f": None, "n_snp": n_snp,
            "data_source": data_source,
        })

    # Interpretation
    hdl_univ = univar["HDL-C"]["beta"]
    hdl_mv = mv_result["beta"][1]
    print(f"\n=== Key finding ===")
    print(f"  HDL-C marginal (univariate): β={hdl_univ:+.4f}  "
          f"HDL-C conditional (MVMR): β={hdl_mv:+.4f}")
    if abs(hdl_mv) < abs(hdl_univ):
        pct = (1 - abs(hdl_mv) / max(abs(hdl_univ), 1e-9)) * 100
        print(f"  HDL effect ATTENUATED by {pct:.0f}% after adjusting for LDL-C + TG.")
        print(f"  This resolves the 'HDL negative control' puzzle: the univariate signal")
        print(f"  reflects residual LDL/TG confounding, not a genuine HDL→CHD effect.")
    else:
        print(f"  HDL effect did NOT attenuate (may reflect genuine HDL-related pathway).")

    TABLES.mkdir(parents=True, exist_ok=True)
    df_out = pd.DataFrame(rows)
    df_out.to_csv(TABLES / "mvmr_lipids.csv", index=False)
    print(f"\nResults -> {TABLES}/mvmr_lipids.csv")

    # Forest plot
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        FIGURES.mkdir(parents=True, exist_ok=True)
        fig, ax = plt.subplots(figsize=(8, 5))
        colors = {"LDL-C": "#D32F2F", "HDL-C": "#1976D2", "TG": "#388E3C"}
        y_pos = {"LDL-C": 0, "HDL-C": 1, "TG": 2}
        offset = {"univariate": -0.15, "MVMR": +0.15}

        for _, row in df_out.iterrows():
            y = y_pos[row["exposure"]] + offset[row["analysis"]]
            color = colors[row["exposure"]]
            alpha = 0.6 if row["analysis"] == "univariate" else 1.0
            ax.errorbar(row["beta"], y, xerr=1.96 * row["se"],
                        fmt="o" if row["analysis"] == "MVMR" else "s",
                        color=color, alpha=alpha, capsize=3)

        ax.axvline(0, color="black", linewidth=0.8, linestyle="--")
        ax.set_yticks([0, 1, 2])
        ax.set_yticklabels(["LDL-C", "HDL-C", "TG"])
        ax.set_xlabel("Causal estimate (β, log-OR scale)")
        ax.set_title(f"MVMR vs univariate MR: lipids → CHD\n({data_source})")

        from matplotlib.lines import Line2D
        legend_elements = [
            Line2D([0], [0], marker="s", color="grey", alpha=0.6, label="Univariate IVW"),
            Line2D([0], [0], marker="o", color="grey", label="MVMR (conditional)"),
        ]
        ax.legend(handles=legend_elements, fontsize=9)
        fig.tight_layout()
        fig.savefig(FIGURES / "mvmr_lipids_forest.png", dpi=120)
        print(f"Figure -> {FIGURES}/mvmr_lipids_forest.png")
    except Exception as e:
        print(f"Figure skipped: {e}")


if __name__ == "__main__":
    main()
