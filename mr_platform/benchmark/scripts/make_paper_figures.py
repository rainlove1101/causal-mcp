#!/usr/bin/env python
"""Generate SCI-style figures for the Causal-MCP manuscript.

The script deliberately uses only local result tables and fixed static metadata,
so figure generation is reproducible and does not require network access.

Usage from mr_platform/:
    python benchmark/scripts/make_paper_figures.py
"""

from __future__ import annotations

import textwrap
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import patches  # noqa: E402


ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "results" / "tables"
BENCH = ROOT / "benchmark" / "results"
OUT = ROOT / "results" / "figures" / "paper_figures"

BLUE = "#2f5f8f"
TEAL = "#2a9d8f"
GREEN = "#4c956c"
ORANGE = "#e76f51"
GOLD = "#e9c46a"
RED = "#b94747"
PURPLE = "#6d597a"
GRAY = "#5f6872"
LIGHT = "#eef4f7"
GRID = "#d9e2e8"
INK = "#203040"


def _setup() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.titlesize": 11,
            "axes.labelsize": 9,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.color": GRID,
            "grid.linewidth": 0.6,
            "figure.dpi": 150,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
        }
    )


def _save(fig: plt.Figure, name: str) -> None:
    fig.savefig(OUT / f"{name}.png")
    fig.savefig(OUT / f"{name}.pdf")
    plt.close(fig)


def _box(ax, xy, wh, text, fc=LIGHT, ec=BLUE, fontsize=9, weight="normal"):
    x, y = xy
    w, h = wh
    rect = patches.FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.02,rounding_size=0.02",
        linewidth=1.2,
        edgecolor=ec,
        facecolor=fc,
    )
    ax.add_patch(rect)
    wrap_width = max(10, int(w * 12))
    lines: list[str] = []
    for part in str(text).splitlines():
        wrapped = textwrap.wrap(part, width=wrap_width) or [""]
        lines.extend(wrapped)
    ax.text(
        x + w / 2,
        y + h / 2,
        "\n".join(lines),
        ha="center",
        va="center",
        color=INK,
        fontsize=fontsize,
        weight=weight,
    )


def _arrow(ax, start, end, color=GRAY):
    ax.annotate(
        "",
        xy=end,
        xytext=start,
        arrowprops=dict(arrowstyle="->", lw=1.4, color=color, shrinkA=4, shrinkB=4),
    )


def fig01_overall_workflow() -> None:
    fig, ax = plt.subplots(figsize=(11.5, 6.4))
    ax.set_axis_off()
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6)

    stages = [
        ("Research question\nexposure -> outcome", 0.3, 4.4, BLUE),
        ("GWAS/QTL data\nOpenGWAS or local files", 2.2, 4.4, TEAL),
        ("Instrument pipeline\nclump, harmonise, F-stat, Steiger", 4.1, 4.4, GREEN),
        ("MR engine\n8 estimators + sensitivity", 6.1, 4.4, PURPLE),
        ("Evidence synthesis\ncoloc, mediation, drug target score", 8.0, 4.4, ORANGE),
    ]
    for text, x, y, color in stages:
        _box(ax, (x, y), (1.55, 0.85), text, fc="#f7fbfd", ec=color, fontsize=8)
    for i in range(len(stages) - 1):
        _arrow(ax, (stages[i][1] + 1.55, 4.82), (stages[i + 1][1], 4.82))

    lower = [
        ("Grounded interpretation\nclaim-evidence binding", 1.0, 2.5, BLUE),
        ("Audit layer\noverclaim + STROBE-MR", 3.0, 2.5, TEAL),
        ("Reproducibility\nfrozen inputs + scripts + CI", 5.0, 2.5, GREEN),
        ("Manuscript outputs\ntables, figures, reports, release", 7.0, 2.5, ORANGE),
    ]
    for text, x, y, color in lower:
        _box(ax, (x, y), (1.7, 0.9), text, fc="#fbfcf7", ec=color, fontsize=8)
    _arrow(ax, (6.9, 4.35), (1.85, 3.42), color=BLUE)
    for i in range(len(lower) - 1):
        _arrow(ax, (lower[i][1] + 1.7, 2.95), (lower[i + 1][1], 2.95))

    _box(
        ax,
        (2.0, 0.65),
        (6.0, 0.85),
        "Study evidence: numerical agreement vs R, simulation calibration, real-data validation, exploratory cross-ancestry workflow portability, template-based reporting audit, target prioritisation",
        fc="#ffffff",
        ec=GRAY,
        fontsize=8,
        weight="bold",
    )
    ax.text(0.15, 5.75, "Figure 1. End-to-end study and analysis workflow", weight="bold", fontsize=13, color=INK)
    _save(fig, "fig01_overall_workflow")


def fig02_system_architecture() -> None:
    fig, ax = plt.subplots(figsize=(12.5, 6.2))
    ax.set_axis_off()
    ax.set_xlim(0, 11)
    ax.set_ylim(0, 6)

    _box(ax, (0.35, 4.6), (2.0, 0.8), "Researcher\nWeb UI / CLI / LLM agent", ec=BLUE, fc="#eff7ff", weight="bold")
    _box(ax, (3.1, 4.6), (2.0, 0.8), "MCP server\n23 structured tools", ec=PURPLE, fc="#f4eff8", weight="bold")
    _box(ax, (6.0, 4.6), (2.0, 0.8), "HTTP bridge\nsame handlers for Web", ec=TEAL, fc="#edf9f7")
    _box(ax, (8.55, 4.6), (1.85, 0.8), "React/Vite\nfrontend", ec=ORANGE, fc="#fff5ed")
    _arrow(ax, (2.35, 5.0), (3.0, 5.0))
    _arrow(ax, (5.1, 5.0), (6.0, 5.0))
    _arrow(ax, (8.0, 5.0), (8.55, 5.0))

    modules = [
        ("Data layer\nOpenGWAS client\nGWAS cache\nQTL adapters\nharmonise", 0.55, 2.75, TEAL),
        ("MR engine\nIVW, Egger\nmedian, mode\nMR-PRESSO/RAPS\nSteiger/LOO", 2.65, 2.75, BLUE),
        ("Advanced inference\ncoloc.abf\nMVMR\nmediation\nphenome-wide", 4.75, 2.75, GREEN),
        ("Translation layer\ndrug-target score\ndruggability\ncase reports", 6.85, 2.75, ORANGE),
        ("Grounding layer\nclaims\naudit\nSTROBE-MR", 8.95, 2.75, PURPLE),
    ]
    for text, x, y, color in modules:
        _box(ax, (x, y), (1.65, 1.05), text, ec=color, fc="#ffffff", fontsize=7.8)
        _arrow(ax, (4.1, 4.55), (x + 0.82, y + 1.05), color=GRAY)

    _box(
        ax,
        (0.7, 0.75),
        (9.6, 0.85),
        "Reproducibility substrate: configs, global seed 20260615, frozen harmonised inputs, pytest/ruff, npm audit/build, run_metadata.json, release manifest",
        ec=GRAY,
        fc="#f8fafb",
        fontsize=8,
    )
    ax.text(0.15, 5.75, "Figure 2. Causal-MCP software architecture", weight="bold", fontsize=13, color=INK)
    _save(fig, "fig02_system_architecture")


def fig03_agent_toolchain() -> None:
    fig, ax = plt.subplots(figsize=(11.2, 5.8))
    ax.set_axis_off()
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 5.5)
    steps = [
        ("1. Search GWAS/QTL", 0.4, 3.8, BLUE),
        ("2. Fetch summary stats", 2.2, 3.8, TEAL),
        ("3. Harmonise alleles", 4.0, 3.8, GREEN),
        ("4. Select IVs", 5.8, 3.8, GOLD),
        ("5. Run MR + sensitivity", 7.6, 3.8, ORANGE),
        ("6. Coloc / mediation", 1.4, 1.8, PURPLE),
        ("7. Ground claims", 3.4, 1.8, BLUE),
        ("8. Audit report", 5.4, 1.8, TEAL),
        ("9. Export session", 7.4, 1.8, GREEN),
    ]
    for text, x, y, color in steps:
        _box(ax, (x, y), (1.45, 0.75), text, ec=color, fc="#ffffff", fontsize=8, weight="bold")
    for i in range(4):
        _arrow(ax, (steps[i][1] + 1.45, 4.18), (steps[i + 1][1], 4.18))
    _arrow(ax, (8.3, 3.78), (2.1, 2.6))
    for i in range(5, 8):
        _arrow(ax, (steps[i][1] + 1.45, 2.18), (steps[i + 1][1], 2.18))
    _box(ax, (0.45, 0.45), (9.0, 0.65), "All steps are explicit MCP tool calls with JSON inputs, JSON outputs and session provenance.", ec=GRAY, fc=LIGHT, fontsize=8)
    ax.text(0.15, 5.15, "Figure 2. Agent-compatible MR toolchain", weight="bold", fontsize=13, color=INK)
    _save(fig, "fig03_agent_toolchain")


def fig04_related_work_positioning() -> None:
    tools = ["Causal-MCP", "MRAgent", "MRanalysis", "BioWinfordMR", "MR-KG", "MR-MoE"]
    features = [
        "MCP-native",
        "LLM/agent use",
        "Live MR execution",
        "Web/no-code UI",
        "Coloc/QTL/mediation",
        "Grounded audit",
        "Release reproducibility",
    ]
    values = np.array(
        [
            [1.0, 1.0, 1.0, 0.8, 1.0, 1.0, 1.0],
            [0.0, 1.0, 0.8, 0.2, 0.4, 0.2, 0.5],
            [0.0, 0.1, 1.0, 1.0, 0.8, 0.1, 0.5],
            [0.0, 0.1, 1.0, 1.0, 1.0, 0.1, 0.4],
            [0.0, 0.4, 0.0, 0.5, 0.3, 0.3, 0.6],
            [0.0, 0.0, 0.0, 0.0, 0.1, 0.0, 0.2],
        ]
    )
    fig, ax = plt.subplots(figsize=(10.6, 5.4))
    im = ax.imshow(values, cmap="YlGnBu", vmin=0, vmax=1)
    ax.set_xticks(np.arange(len(features)))
    ax.set_yticks(np.arange(len(tools)))
    ax.set_xticklabels(features, rotation=30, ha="right")
    ax.set_yticklabels(tools)
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            label = "high" if values[i, j] >= 0.75 else ("some" if values[i, j] >= 0.25 else "-")
            ax.text(j, i, label, ha="center", va="center", color="white" if values[i, j] > 0.55 else INK, fontsize=7)
    ax.set_title("Positioning against adjacent MR automation and evidence resources", weight="bold")
    cbar = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.03)
    cbar.set_label("Coverage (curated qualitative assessment)")
    _save(fig, "fig04_related_work_positioning")


def fig05_simulation_dashboard() -> None:
    sim = pd.read_csv(BENCH / "simulation_type1_power.csv")
    fdr = pd.read_csv(BENCH / "simulation_fdr.csv")
    det = pd.read_csv(BENCH / "simulation_pleiotropy_detection.csv")
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))
    ax = axes[0, 0]
    sub = sim[sim["scenario"].isin(["null_effect", "true_effect"])].copy()
    pivot = sub.pivot(index="method", columns="scenario", values="type1_error")
    if "null_effect" in pivot:
        ax.bar(pivot.index, pivot["null_effect"], color=BLUE)
        ax.axhline(0.05, ls="--", color=RED, lw=1, label="alpha=0.05")
    ax.set_ylabel("Type-I error")
    ax.set_title("A. Null calibration")
    ax.tick_params(axis="x", rotation=25)
    ax.legend(frameon=False, fontsize=8)

    ax = axes[0, 1]
    true_power = sub[sub["scenario"] == "true_effect"]
    ax.bar(true_power["method"], true_power["power"], color=TEAL)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Power")
    ax.set_title("B. Power under true effect")
    ax.tick_params(axis="x", rotation=25)

    ax = axes[1, 0]
    weak = sim[sim["scenario"] == "weak_iv"].sort_values("bias")
    ax.barh(weak["method"], weak["bias"], color=[RED if v > 0.05 else GREEN for v in weak["bias"]])
    ax.axvline(0, color=INK, lw=0.8)
    ax.set_xlabel("Bias")
    ax.set_title("C. Weak-instrument bias")

    ax = axes[1, 1]
    for scenario, grp in det.groupby("scenario"):
        if scenario in ["directional_pleiotropy", "balanced_pleiotropy", "null_effect"]:
            ax.plot(grp["detector"], grp["pleiotropy_detection_rate"], marker="o", label=scenario.replace("_", " "))
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Detection rate")
    ax.set_title("D. Pleiotropy detection")
    ax.tick_params(axis="x", rotation=20)
    ax.legend(frameon=False, fontsize=8)

    fig.suptitle("Figure 3. Simulation performance dashboard", weight="bold", x=0.02, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    _save(fig, "fig05_simulation_dashboard")


def fig06_real_world_dashboard() -> None:
    df = pd.read_csv(TABLES / "real_world_validation_summary.csv")
    ok = df[df["status"] == "ok"].copy()
    ok["neglog10p"] = -np.log10(ok["pval"].clip(lower=1e-300))
    top = ok.reindex(ok["beta"].abs().sort_values(ascending=False).index).head(12)
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))
    ax = axes[0, 0]
    counts = df["status"].fillna("missing").value_counts()
    ax.pie(counts.values, labels=counts.index, autopct="%1.0f%%", startangle=90, colors=[GREEN, GOLD, RED, GRAY][: len(counts)])
    ax.set_title("A. Pair disposition")

    ax = axes[0, 1]
    y = np.arange(len(top))
    ax.errorbar(top["beta"], y, xerr=1.96 * top["se"], fmt="o", color=BLUE, ecolor=GRID, capsize=2)
    ax.axvline(0, color=INK, lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(top["pair_id"])
    ax.invert_yaxis()
    ax.set_xlabel("MR beta (95% CI)")
    ax.set_title("B. Largest real-data effects")

    ax = axes[1, 0]
    ax.scatter(ok["mean_f"], ok["I2"], s=45, c=ok["neglog10p"], cmap="viridis", edgecolor="white", linewidth=0.5)
    ax.axvline(10, color=RED, ls="--", lw=1)
    ax.set_xlabel("Mean F-statistic")
    ax.set_ylabel("I2 heterogeneity (%)")
    ax.set_title("C. Instrument strength vs heterogeneity")

    ax = axes[1, 1]
    if "direction_matches_expected" in ok:
        vals = ok["direction_matches_expected"].dropna().astype(bool).value_counts()
        ax.bar(["concordant", "discordant"], [vals.get(True, 0), vals.get(False, 0)], color=[GREEN, RED])
    ax.set_ylabel("Pairs")
    ax.set_title("D. Expected-direction recovery")
    fig.suptitle("Figure 6. Systematic real-data validation", weight="bold", x=0.02, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    _save(fig, "fig06_real_world_dashboard")


def fig07_cross_ancestry_mvmr() -> None:
    ca = pd.read_csv(TABLES / "cross_ancestry_summary.csv")
    ca = ca[ca["status"] == "ok"].drop_duplicates(subset=["pair", "beta_eur", "beta_eas"])
    mv = pd.read_csv(TABLES / "mvmr_lipids.csv")
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.3))
    ax = axes[0]
    ax.scatter(ca["beta_eur"], ca["beta_eas"], s=65, color=BLUE, edgecolor="white")
    lo = min(ca["beta_eur"].min(), ca["beta_eas"].min()) - 0.1
    hi = max(ca["beta_eur"].max(), ca["beta_eas"].max()) + 0.1
    ax.plot([lo, hi], [lo, hi], ls="--", color=GRAY)
    for _, r in ca.iterrows():
        ax.text(r["beta_eur"], r["beta_eas"], str(r["pair"]).split("→")[0], fontsize=7, ha="left", va="bottom")
    ax.set_xlabel("EUR beta")
    ax.set_ylabel("EAS beta")
    ax.set_title("A. Cross-ancestry effects")

    ax = axes[1]
    ax.barh(ca["pair"], ca["iv_transferability"], color=TEAL)
    ax.set_xlabel("Lead-IV transferability")
    ax.set_title("B. Instrument transferability")

    ax = axes[2]
    for analysis, color, offset in [("univariate", GRAY, -0.08), ("MVMR", ORANGE, 0.08)]:
        sub = mv[mv["analysis"] == analysis]
        y = np.arange(len(sub)) + offset
        ax.errorbar(sub["beta"], y, xerr=1.96 * sub["se"], fmt="o", color=color, capsize=2, label=analysis)
    ax.axvline(0, color=INK, lw=0.8)
    ax.set_yticks(np.arange(mv["exposure"].nunique()))
    ax.set_yticklabels(mv[mv["analysis"] == "MVMR"]["exposure"].tolist())
    ax.set_xlabel("Beta (95% CI)")
    ax.set_title("C. Lipid MVMR")
    ax.legend(frameon=False, fontsize=8)
    fig.suptitle("Figure 4. Exploratory cross-ancestry workflow portability and multivariable lipid MR", weight="bold", x=0.02, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    _save(fig, "fig07_cross_ancestry_mvmr")


def fig08_grounding_dashboard() -> None:
    df = pd.read_csv(TABLES / "llm_eval_scores.csv")
    metrics = ["factual_accuracy", "overclaim_rate", "missing_limitation_rate", "strobe_compliance"]
    labels = ["Factual\naccuracy", "Overclaim\nrate", "Missing\nlimitations", "STROBE-MR\ncompliance"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    ax = axes[0]
    x = np.arange(len(metrics))
    width = 0.35
    for i, (_, row) in enumerate(df.iterrows()):
        ax.bar(x + (i - 0.5) * width, [row[m] for m in metrics], width=width, label=row["arm"], color=[GREEN, RED][i])
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Rate / score")
    ax.set_title("A. Grounded vs unconstrained narratives")
    ax.legend(frameon=False)

    ax = axes[1]
    grounded = df[df["arm"] == "grounded"].iloc[0]
    uncon = df[df["arm"] == "unconstrained"].iloc[0]
    gains = {
        "Overclaim\nreduction": uncon["overclaim_rate"] - grounded["overclaim_rate"],
        "Limitation\nrecovery": uncon["missing_limitation_rate"] - grounded["missing_limitation_rate"],
        "STROBE-MR\ngain": grounded["strobe_compliance"] - uncon["strobe_compliance"],
    }
    ax.bar(gains.keys(), gains.values(), color=[GREEN, TEAL, BLUE])
    ax.axhline(0, color=INK, lw=0.8)
    ax.set_ylim(0, max(gains.values()) + 0.15)
    ax.set_ylabel("Absolute improvement")
    ax.set_title("B. Template-based reporting improvement")
    fig.suptitle("Figure 5. Template-based grounded interpretation audit", weight="bold", x=0.02, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    _save(fig, "fig08_grounding_dashboard")


def fig09_target_prioritization() -> None:
    df = pd.read_csv(TABLES / "target_prioritization_ranked.csv").head(12)
    comps = ["mr_strength", "direction_match", "consistency", "instrument_strength",
             "no_pleiotropy", "colocalization", "druggability"]
    # Build human-readable labels: prefer gene name, else map GWAS ID to trait
    _trait_map = {
        "ieu-a-300": "LDL-C", "ieu-a-2": "BMI", "ieu-a-299": "HDL-C",
        "ieu-a-302": "TG", "ieu-a-7": "CHD", "ieu-a-25": "T2D (SBP GWAS)",
        "ieu-b-25": "Smoking", "ieu-b-40": "BMI (Yengo)", "ieu-a-89": "Height",
        "ieu-a-23": "T2D",
    }
    labels = []
    for _, r in df.iterrows():
        gene = str(r.get("gene", "")).strip()
        if gene and gene != "nan":
            labels.append(f"{gene} (pQTL)")
        else:
            exp = str(r.get("exposure_dataset", ""))
            labels.append(_trait_map.get(exp, exp[:25]))
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.4), gridspec_kw={"width_ratios": [1.1, 1.4]})
    ax = axes[0]
    ax.barh(labels, df["total_score"], color=[GREEN if p == "high" else GOLD for p in df["priority"]])
    ax.invert_yaxis()
    ax.set_xlim(0, 120)
    ax.set_xlabel("Priority score (max 120)")
    ax.set_title("A. Top-ranked candidates")
    ax.axvline(70, color=RED, ls="--", lw=1, label="high-priority threshold (70)")

    ax = axes[1]
    avail_comps = [c for c in comps if c in df.columns]
    mat = df[avail_comps].to_numpy(dtype=float)
    im = ax.imshow(mat, aspect="auto", cmap="YlGnBu")
    ax.set_yticks(np.arange(len(df)))
    ax.set_yticklabels(labels, fontsize=7)
    ax.set_xticks(np.arange(len(avail_comps)))
    ax.set_xticklabels([c.replace("_", "\n") for c in avail_comps], rotation=0, fontsize=7)
    ax.set_title("B. Score components")
    fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02, label="Component points")
    fig.suptitle("Figure 6. Transparent candidate-target prioritisation", weight="bold", x=0.02, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    _save(fig, "fig09_target_prioritization")


def fig10_reproducibility_release() -> None:
    fig, ax = plt.subplots(figsize=(11.3, 5.8))
    ax.set_axis_off()
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 5.5)
    checks = [
        ("Source code\nsrc/ + tests/", 0.5, 3.8, BLUE),
        ("Backend QA\n110 pytest\nruff clean", 2.4, 3.8, GREEN),
        ("Frontend QA\nnpm ci\naudit 0\nbuild", 4.3, 3.8, TEAL),
        ("Repro package\nmanifest + profiles", 6.2, 3.8, GOLD),
        ("Release folder\n227 files\n5.27 MB", 8.1, 3.8, ORANGE),
    ]
    for text, x, y, color in checks:
        _box(ax, (x, y), (1.45, 0.9), text, ec=color, fc="#ffffff", fontsize=8, weight="bold")
    for i in range(len(checks) - 1):
        _arrow(ax, (checks[i][1] + 1.45, 4.25), (checks[i + 1][1], 4.25))
    excludes = [".git", ".venv", "node_modules", "web/dist", "tokens", "caches", "Word locks"]
    for i, item in enumerate(excludes):
        _box(ax, (0.8 + i * 1.25, 1.65), (1.0, 0.45), item, ec=RED, fc="#fff5f3", fontsize=7)
    ax.text(0.8, 2.35, "Excluded from clean release", color=RED, weight="bold")
    _box(ax, (1.2, 0.55), (7.6, 0.65), "Reproducibility command: python reproducibility/run_paper_experiments.py --profile smoke|offline|quality|real", ec=GRAY, fc=LIGHT, fontsize=8)
    ax.text(0.15, 5.15, "Figure 10. Reproducibility and release quality gate", weight="bold", fontsize=13, color=INK)
    _save(fig, "fig10_reproducibility_release")


def write_inventory() -> None:
    rows = [
        ("Figure 1", "fig01_overall_workflow.png", "Overall study and analysis workflow", "Static schematic"),
        ("Figure 2", "fig02_system_architecture.png", "Causal-MCP software architecture", "Static schematic"),
        ("Figure 3", "fig03_agent_toolchain.png", "Agent-compatible MR toolchain", "Static schematic"),
        ("Figure 4", "fig04_related_work_positioning.png", "Related-work positioning", "Curated qualitative feature matrix"),
        ("Figure 5", "fig05_simulation_dashboard.png", "Simulation performance dashboard", "benchmark/results/simulation_*.csv"),
        ("Figure 6", "fig06_real_world_dashboard.png", "Systematic real-data validation", "results/tables/real_world_validation_summary.csv"),
        ("Figure 7", "fig07_cross_ancestry_mvmr.png", "Cross-ancestry and MVMR", "cross_ancestry_summary.csv; mvmr_lipids.csv"),
        ("Figure 8", "fig08_grounding_dashboard.png", "Grounded interpretation audit", "results/tables/llm_eval_scores.csv"),
        ("Figure 9", "fig09_target_prioritization.png", "Target prioritisation", "results/tables/target_prioritization_ranked.csv"),
        ("Figure 10", "fig10_reproducibility_release.png", "Reproducibility and release quality gate", "run_metadata.json; release manifest"),
    ]
    pd.DataFrame(rows, columns=["figure", "file", "title", "source"]).to_csv(OUT / "paper_figure_inventory.csv", index=False)


def main() -> None:
    _setup()
    fig01_overall_workflow()
    fig02_system_architecture()
    fig03_agent_toolchain()
    fig04_related_work_positioning()
    fig05_simulation_dashboard()
    fig06_real_world_dashboard()
    fig07_cross_ancestry_mvmr()
    fig08_grounding_dashboard()
    fig09_target_prioritization()
    fig10_reproducibility_release()
    write_inventory()
    print(f"Wrote figures to {OUT}")


if __name__ == "__main__":
    main()
