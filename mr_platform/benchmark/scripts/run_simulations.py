#!/usr/bin/env python
"""WP-8 — Simulation study: type I error, power, bias, RMSE, CI coverage, FDR.

Scenarios (fixed per-SNP true effects + se's; only sampling noise varies
across replicates, seeded for reproducibility):
    null_effect            beta_true=0,   strong IVs, no pleiotropy
    true_effect             beta_true=0.3, strong IVs, no pleiotropy
    directional_pleiotropy beta_true=0.3, strong IVs, constant pleiotropic shift
    balanced_pleiotropy     beta_true=0.3, strong IVs, mean-zero pleiotropic shift
    weak_iv                 beta_true=0.3, mean F ≈ 5
    few_snps                beta_true=0.3, n_snp=4
    sample_overlap          beta_true=0.3, correlated exposure/outcome noise (rho=0.6)

Point-estimate methods: IVW (fixed effects), MR-Egger, Weighted Median, MR-RAPS.
Pleiotropy-detection methods (binary flag, not a point estimate): MR-Egger
intercept test, MR-PRESSO global test.

Usage:
    python benchmark/scripts/run_simulations.py [--n-repeats 1000] [--seed 20260615]
"""

from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]          # mr_platform/
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from mr_analysis_mcp.engine.mr_methods import (   # noqa: E402
    MRInput, ivw_fixed_effect, mr_egger, weighted_median,
)
from mr_analysis_mcp.engine.mr_raps import run_mr_raps      # noqa: E402
from mr_analysis_mcp.engine.mr_presso import run_mr_presso  # noqa: E402

BENCHMARK_RESULTS = ROOT / "benchmark" / "results"
FIGURES_DIR = ROOT / "results" / "figures"

SCENARIOS: dict[str, dict] = {
    "null_effect":            dict(beta_true=0.0, n_snp=20, f_target=80, pleio="none"),
    "true_effect":             dict(beta_true=0.3, n_snp=20, f_target=80, pleio="none"),
    "directional_pleiotropy": dict(beta_true=0.3, n_snp=20, f_target=80, pleio="directional"),
    "balanced_pleiotropy":     dict(beta_true=0.3, n_snp=20, f_target=80, pleio="balanced"),
    # Weak instruments (mean F≈5) PLUS a few mildly pleiotropic SNPs — the
    # realistic challenge MR-RAPS targets (Zhao et al. 2020): weak IVs make
    # IVW more sensitive to the leverage of a small same-direction
    # contamination, whereas RAPS's Huber loss downweights it.
    "weak_iv":                 dict(beta_true=0.3, n_snp=20, f_target=5,  pleio="weak_iv_contam"),
    "few_snps":                dict(beta_true=0.3, n_snp=4,  f_target=80, pleio="none"),
    "sample_overlap":          dict(beta_true=0.3, n_snp=20, f_target=80, pleio="none", overlap_rho=0.6),
}

METHODS = ["ivw", "mr_egger", "weighted_median", "mr_raps"]


def _scenario_design(name: str, cfg: dict, design_seed: int = 999999):
    """Fix true per-SNP exposure effects + SEs once per scenario (shared
    across all replicates — only measurement noise, and for "balanced"
    pleiotropy the per-SNP direct effects themselves, vary between reps)."""
    rng = np.random.default_rng(design_seed + int.from_bytes(hashlib.sha256(name.encode()).digest()[:4], "big") % 10_000)
    n_snp = cfg["n_snp"]
    alpha = np.abs(rng.normal(0.12, 0.02, n_snp)) + 0.03
    se_x = alpha / np.sqrt(cfg["f_target"])
    se_y = np.full(n_snp, 0.02)

    pleio_mode = cfg["pleio"]
    if pleio_mode == "directional":
        # Constant direct effect violates exclusion restriction, but does not
        # violate InSIDE: direct effects do not covary with instrument strength.
        pleio = np.full(n_snp, 0.06)
    elif pleio_mode == "weak_iv_contam":
        # A few mildly pleiotropic instruments in a consistent direction,
        # combined with weak instruments (f_target=5): the realistic
        # scenario MR-RAPS's robust loss targets (Zhao et al. 2020).
        pleio = np.zeros(n_snp)
        for idx in (2, 9, 15):
            pleio[idx] = 0.20
    else:
        pleio = np.zeros(n_snp)

    overlap_rho = cfg.get("overlap_rho", 0.0)
    return alpha, se_x, se_y, pleio, overlap_rho, pleio_mode


def _simulate_replicate(beta_true, alpha, se_x, se_y, pleio, overlap_rho, pleio_mode, rng) -> MRInput:
    n_snp = len(alpha)
    if overlap_rho:
        z = rng.normal(size=(n_snp, 2))
        eps_x = z[:, 0] * se_x
        eps_y = (overlap_rho * z[:, 0] + np.sqrt(1 - overlap_rho ** 2) * z[:, 1]) * se_y
    else:
        eps_x = rng.normal(0.0, se_x)
        eps_y = rng.normal(0.0, se_y)

    if pleio_mode == "balanced":
        # Redrawn each replicate: represents independent draws of mean-zero
        # per-SNP direct effects, so the IVW point estimate is unbiased when
        # averaged across many such draws (textbook balanced pleiotropy),
        # while within any single dataset it still inflates heterogeneity.
        pleio = rng.normal(0.0, 0.08, n_snp)

    bx_hat = alpha + eps_x
    by_hat = beta_true * alpha + pleio + eps_y

    return MRInput(
        beta_exposure=bx_hat, se_exposure=se_x,
        beta_outcome=by_hat, se_outcome=se_y,
        snp_ids=[f"rs{i}" for i in range(n_snp)],
        sample_size_exposure=20000, sample_size_outcome=20000,
    )


def _run_methods(data: MRInput, n_bootstrap: int, presso_n_sim: int, seed: int) -> dict:
    out = {}
    out["ivw"] = ivw_fixed_effect(data)
    out["mr_egger"] = mr_egger(data)
    out["weighted_median"] = weighted_median(data, n_bootstrap=n_bootstrap, seed=seed)
    out["mr_raps"] = run_mr_raps(data, over_dispersion=True, loss="huber")

    egger_intercept_p = None
    if out["mr_egger"].per_snp_stats:
        egger_intercept_p = out["mr_egger"].per_snp_stats.get("intercept_pval")

    presso = run_mr_presso(data, n_sim=presso_n_sim, seed=seed, outlier_test=False)
    presso_global_p = presso.get("global_pval")

    return out, egger_intercept_p, presso_global_p


def run_scenario(name: str, cfg: dict, n_repeats: int, seed0: int,
                  n_bootstrap: int, presso_n_sim: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    alpha, se_x, se_y, pleio, overlap_rho, pleio_mode = _scenario_design(name, cfg)
    beta_true = cfg["beta_true"]

    rows = []
    detect_rows = []
    for rep in range(n_repeats):
        rng = np.random.default_rng(seed0 + rep)
        data = _simulate_replicate(beta_true, alpha, se_x, se_y, pleio, overlap_rho, pleio_mode, rng)
        results, egger_p, presso_p = _run_methods(
            data, n_bootstrap=n_bootstrap, presso_n_sim=presso_n_sim, seed=seed0 + rep
        )
        for method, r in results.items():
            rows.append({
                "scenario": name, "method": method, "rep": rep,
                "beta_true": beta_true,
                "beta_hat": r.beta, "se_hat": r.se, "pval": r.pval,
                "ci_lower": r.ci_lower, "ci_upper": r.ci_upper,
            })
        detect_rows.append({
            "scenario": name, "rep": rep,
            "egger_intercept_pval": egger_p,
            "presso_global_pval": presso_p,
        })

    return pd.DataFrame(rows), pd.DataFrame(detect_rows)


def summarize(raw: pd.DataFrame) -> pd.DataFrame:
    summaries = []
    for (scenario, method), g in raw.groupby(["scenario", "method"]):
        g = g.dropna(subset=["beta_hat", "pval"])
        n = len(g)
        if n == 0:
            continue
        beta_true = g["beta_true"].iloc[0]
        bias = float(g["beta_hat"].mean() - beta_true)
        rmse = float(np.sqrt(np.mean((g["beta_hat"] - beta_true) ** 2)))
        coverage = float(np.mean((g["ci_lower"] <= beta_true) & (beta_true <= g["ci_upper"])))
        reject_rate = float(np.mean(g["pval"] < 0.05))
        row = {
            "scenario": scenario, "method": method, "n_valid_reps": n,
            "bias": bias, "rmse": rmse, "ci_coverage": coverage,
        }
        if beta_true == 0:
            row["type1_error"] = reject_rate
            row["power"] = None
        else:
            row["type1_error"] = None
            row["power"] = reject_rate
        summaries.append(row)
    return pd.DataFrame(summaries)


def summarize_detection(detect: pd.DataFrame) -> pd.DataFrame:
    """Compute detection rates for both heterogeneity/outlier (PRESSO) and
    directional pleiotropy (MR-Egger intercept) tests.

    IMPORTANT: PRESSO global test detects *any* source of heterogeneity
    (balanced pleiotropy, directional pleiotropy, weak instruments), NOT
    directional pleiotropy specifically.  MR-Egger intercept is the proper
    test for directional pleiotropy under the InSIDE assumption.  Keeping
    both in one table for convenience but reporting them in separate
    columns to avoid conflation.
    """
    rows = []
    for scenario, g in detect.groupby("scenario"):
        egger_vals = g["egger_intercept_pval"].dropna()
        presso_vals = g["presso_global_pval"].dropna()

        egger_rate = float(np.mean(egger_vals < 0.05)) if len(egger_vals) else None
        presso_rate = float(np.mean(presso_vals < 0.05)) if len(presso_vals) else None

        rows.append({
            "scenario": scenario,
            "egger_directional_pleiotropy_detection": egger_rate,
            "presso_heterogeneity_outlier_detection": presso_rate,
            "n_valid_egger": len(egger_vals),
            "n_valid_presso": len(presso_vals),
        })
    return pd.DataFrame(rows)


def compute_fdr(summary: pd.DataFrame) -> pd.DataFrame:
    """Simplified FDR: pool null_effect (truly negative) vs true_effect (truly
    positive) significant calls per method — a standard two-scenario
    classification proxy, not a per-scenario metric."""
    rows = []
    for method in summary["method"].unique():
        null_row = summary[(summary["scenario"] == "null_effect") & (summary["method"] == method)]
        true_row = summary[(summary["scenario"] == "true_effect") & (summary["method"] == method)]
        if null_row.empty or true_row.empty:
            continue
        fp_rate = null_row["type1_error"].iloc[0]
        tp_rate = true_row["power"].iloc[0]
        if fp_rate is None or tp_rate is None or (fp_rate + tp_rate) == 0:
            continue
        fdr = fp_rate / (fp_rate + tp_rate)
        rows.append({"method": method, "fdr_null_vs_true": float(fdr)})
    return pd.DataFrame(rows)


def make_plots(summary: pd.DataFrame, detection: pd.DataFrame) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed (pip install -e '.[benchmark]') — skipping figures.")
        return

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    # Fig 1: type1/power by scenario & method
    pivot = summary.copy()
    pivot["rate"] = pivot["type1_error"].fillna(pivot["power"])
    fig, ax = plt.subplots(figsize=(10, 5))
    scenarios = pivot["scenario"].unique()
    methods = pivot["method"].unique()
    width = 0.8 / len(methods)
    x = np.arange(len(scenarios))
    for i, method in enumerate(methods):
        sub = pivot[pivot["method"] == method].set_index("scenario").reindex(scenarios)
        ax.bar(x + i * width, sub["rate"], width=width, label=method)
    ax.axhline(0.05, color="red", linestyle="--", linewidth=0.8, label="alpha=0.05")
    ax.set_xticks(x + width * len(methods) / 2)
    ax.set_xticklabels(scenarios, rotation=30, ha="right")
    ax.set_ylabel("Type I error / Power")
    ax.set_title("Type I error (null_effect) and power (other scenarios) by method")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "simulation_type1_power.png", dpi=150)
    plt.close(fig)

    # Fig 2: bias/RMSE by scenario & method
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, col, title in zip(axes, ["bias", "rmse"], ["Bias", "RMSE"]):
        for method in methods:
            sub = summary[summary["method"] == method].set_index("scenario").reindex(scenarios)
            ax.plot(scenarios, sub[col], marker="o", label=method)
        ax.set_title(title)
        ax.tick_params(axis="x", rotation=30)
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "simulation_bias_rmse.png", dpi=150)
    plt.close(fig)

    # Fig 3: heterogeneity & pleiotropy detection rates
    # NOTE: MR-Egger intercept tests directional pleiotropy; PRESSO global
    # test detects any source of heterogeneity (balanced/directional pleiotropy,
    # weak instruments, outliers).  They answer different questions.
    fig, ax = plt.subplots(figsize=(9, 5.5))
    det_scenarios = detection["scenario"].unique()
    egger_col = "egger_directional_pleiotropy_detection"
    presso_col = "presso_heterogeneity_outlier_detection"
    width = 0.35
    x = np.arange(len(det_scenarios))
    egger_vals = [detection[detection["scenario"] == s][egger_col].iloc[0] if s in detection["scenario"].values else 0 for s in det_scenarios]
    presso_vals = [detection[detection["scenario"] == s][presso_col].iloc[0] if s in detection["scenario"].values else 0 for s in det_scenarios]
    ax.bar(x - width/2, egger_vals, width, label="MR-Egger intercept\n(directional pleiotropy)", color="#2196F3")
    ax.bar(x + width/2, presso_vals, width, label="MR-PRESSO global\n(heterogeneity / outliers)", color="#FF9800")
    ax.axhline(0.05, color="red", linestyle="--", linewidth=0.8, alpha=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(det_scenarios, rotation=30, ha="right")
    ax.set_ylabel("Detection rate (p < 0.05)")
    ax.set_title("Heterogeneity & directional pleiotropy detection rates\n(Egger intercept vs PRESSO global — different constructs)")
    ax.legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "simulation_pleiotropy_detection.png", dpi=150)
    plt.close(fig)

    print(f"Figures written to {FIGURES_DIR}")


def main():
    parser = argparse.ArgumentParser(description="WP-8 simulation study")
    parser.add_argument("--n-repeats", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=20260615)
    parser.add_argument("--n-bootstrap", type=int, default=500,
                         help="Bootstrap reps for weighted median (per replicate)")
    parser.add_argument("--presso-n-sim", type=int, default=500,
                         help="Internal Monte Carlo sims for MR-PRESSO global test")
    parser.add_argument("--scenarios", type=str, default=None,
                         help="Comma-separated subset of scenario names (default: all)")
    parser.add_argument("--no-plots", action="store_true")
    args = parser.parse_args()

    scenario_names = (
        args.scenarios.split(",") if args.scenarios else list(SCENARIOS.keys())
    )

    BENCHMARK_RESULTS.mkdir(parents=True, exist_ok=True)

    all_raw = []
    all_detect = []
    for name in scenario_names:
        cfg = SCENARIOS[name]
        print(f"Running scenario '{name}' ({args.n_repeats} reps)...")
        raw, detect = run_scenario(
            name, cfg, args.n_repeats, args.seed,
            n_bootstrap=args.n_bootstrap, presso_n_sim=args.presso_n_sim,
        )
        all_raw.append(raw)
        all_detect.append(detect)

    raw_df = pd.concat(all_raw, ignore_index=True)
    detect_df = pd.concat(all_detect, ignore_index=True)

    summary = summarize(raw_df)
    detection_summary = summarize_detection(detect_df)
    fdr = compute_fdr(summary)

    raw_df.to_csv(BENCHMARK_RESULTS / "simulation_raw.csv", index=False)
    summary.to_csv(BENCHMARK_RESULTS / "simulation_type1_power.csv", index=False)
    detection_summary.to_csv(BENCHMARK_RESULTS / "simulation_pleiotropy_detection.csv", index=False)
    fdr.to_csv(BENCHMARK_RESULTS / "simulation_fdr.csv", index=False)

    print("\n=== Summary (type1_error / power) ===")
    print(summary.to_string(index=False))
    print("\n=== Pleiotropy detection rate ===")
    print(detection_summary.to_string(index=False))
    print("\n=== FDR (null_effect vs true_effect, pooled) ===")
    print(fdr.to_string(index=False))

    if not args.no_plots:
        make_plots(summary, detection_summary)

    print(f"\nResults written to {BENCHMARK_RESULTS}")


if __name__ == "__main__":
    main()
