#!/usr/bin/env python
"""Create an auditable comparison table against adjacent MR platforms.

This is not a performance benchmark. It is a source-traceable feature and
workflow-positioning table used to answer the reviewer question: where does
Causal-MCP overlap with MRAgent, MRanalysis, BioWinfordMR, MR-KG and MR-MoE,
and where is it distinct?

Usage from mr_platform/:
    python benchmark/scripts/run_platform_comparison.py
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"


FEATURES = [
    "live_mr_execution",
    "llm_agent_orchestration",
    "mcp_native_protocol",
    "web_no_code_ui",
    "qtl_coloc_mediation",
    "knowledge_graph_or_literature_mining",
    "claim_level_grounding_audit",
    "frozen_reproducibility_bundle",
]


ROWS = [
    {
        "platform": "Causal-MCP",
        "primary_role": "Protocol-level MR execution and auditable reporting layer",
        "live_mr_execution": 1,
        "llm_agent_orchestration": 1,
        "mcp_native_protocol": 1,
        "web_no_code_ui": 1,
        "qtl_coloc_mediation": 1,
        "knowledge_graph_or_literature_mining": 0,
        "claim_level_grounding_audit": 1,
        "frozen_reproducibility_bundle": 1,
        "overlap_with_causal_mcp": "Self",
        "main_difference": "MCP-native tool protocol with explicit claim-evidence binding and release reproducibility.",
        "source": "This repository",
    },
    {
        "platform": "MRAgent",
        "primary_role": "LLM agent for literature-driven MR knowledge discovery",
        "live_mr_execution": 1,
        "llm_agent_orchestration": 1,
        "mcp_native_protocol": 0,
        "web_no_code_ui": 0,
        "qtl_coloc_mediation": 0.5,
        "knowledge_graph_or_literature_mining": 1,
        "claim_level_grounding_audit": 0,
        "frozen_reproducibility_bundle": 0.5,
        "overlap_with_causal_mcp": "High at the MR automation layer",
        "main_difference": "Focuses on PubMed mining, hypothesis discovery and orchestration of existing MR tools; it could use Causal-MCP as an execution backend.",
        "source": "Briefings in Bioinformatics 2025;26(2):bbaf140",
    },
    {
        "platform": "MRanalysis",
        "primary_role": "Comprehensive web platform for MR analysis",
        "live_mr_execution": 1,
        "llm_agent_orchestration": 0,
        "mcp_native_protocol": 0,
        "web_no_code_ui": 1,
        "qtl_coloc_mediation": 1,
        "knowledge_graph_or_literature_mining": 0,
        "claim_level_grounding_audit": 0,
        "frozen_reproducibility_bundle": 0.5,
        "overlap_with_causal_mcp": "High for human-operated MR workflows",
        "main_difference": "No-code Shiny-style interface; not designed as a reusable agent protocol with grounded narrative audits.",
        "source": "GigaScience 2025; doi:10.1093/gigascience/giaf131",
    },
    {
        "platform": "BioWinfordMR",
        "primary_role": "Web platform for TS-MR, MVMR, mediation, SMR and colocalisation",
        "live_mr_execution": 1,
        "llm_agent_orchestration": 0,
        "mcp_native_protocol": 0,
        "web_no_code_ui": 1,
        "qtl_coloc_mediation": 1,
        "knowledge_graph_or_literature_mining": 0,
        "claim_level_grounding_audit": 0,
        "frozen_reproducibility_bundle": 0.5,
        "overlap_with_causal_mcp": "High for web-based MR functionality",
        "main_difference": "Broad no-code MR/SMR web workflow; not an MCP execution substrate or claim-grounding system.",
        "source": "Frontiers in Immunology 2026; doi:10.3389/fimmu.2025.1695146",
    },
    {
        "platform": "MR-KG",
        "primary_role": "Knowledge graph for MR and literature evidence",
        "live_mr_execution": 0,
        "llm_agent_orchestration": 0.5,
        "mcp_native_protocol": 0,
        "web_no_code_ui": 0.5,
        "qtl_coloc_mediation": 0.25,
        "knowledge_graph_or_literature_mining": 1,
        "claim_level_grounding_audit": 0.25,
        "frozen_reproducibility_bundle": 0.5,
        "overlap_with_causal_mcp": "Moderate as an upstream evidence source",
        "main_difference": "Organises evidence rather than executing a new end-to-end MR workflow.",
        "source": "MR-KG publication and project documentation",
    },
    {
        "platform": "MR-MoE",
        "primary_role": "Machine-learning method selector for MR estimators",
        "live_mr_execution": 0,
        "llm_agent_orchestration": 0,
        "mcp_native_protocol": 0,
        "web_no_code_ui": 0,
        "qtl_coloc_mediation": 0,
        "knowledge_graph_or_literature_mining": 0,
        "claim_level_grounding_audit": 0,
        "frozen_reproducibility_bundle": 0.25,
        "overlap_with_causal_mcp": "Low; component-level overlap only",
        "main_difference": "A method-recommendation component, not a complete platform; could be wrapped by Causal-MCP in future.",
        "source": "MR-MoE method documentation used by MRAgent",
    },
]


def make_tables() -> tuple[pd.DataFrame, pd.DataFrame]:
    TABLES.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(ROWS)
    df["feature_coverage_score"] = df[FEATURES].sum(axis=1)
    df["max_score"] = len(FEATURES)
    df["coverage_fraction"] = df["feature_coverage_score"] / len(FEATURES)

    summary = df[
        [
            "platform",
            "primary_role",
            "feature_coverage_score",
            "max_score",
            "coverage_fraction",
            "overlap_with_causal_mcp",
            "main_difference",
            "source",
        ]
    ].copy()

    df.to_csv(TABLES / "platform_comparison_features.csv", index=False)
    summary.to_csv(TABLES / "platform_comparison_summary.csv", index=False)
    return df, summary


def make_figure(summary: pd.DataFrame) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(9, 4.8))
    ordered = summary.sort_values("feature_coverage_score")
    colors = ["#2f5f8f" if p == "Causal-MCP" else "#9bb8c8" for p in ordered["platform"]]
    ax.barh(ordered["platform"], ordered["feature_coverage_score"], color=colors)
    ax.set_xlim(0, len(FEATURES))
    ax.set_xlabel("Curated feature coverage score (0-8)")
    ax.set_title("Related-work feature coverage, not a performance benchmark")
    for idx, value in enumerate(ordered["feature_coverage_score"]):
        ax.text(value + 0.05, idx, f"{value:g}", va="center", fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES / "platform_comparison_features.png", dpi=180)
    plt.close(fig)


def main() -> None:
    df, summary = make_tables()
    make_figure(summary)
    print("Wrote:")
    print(f"  {TABLES / 'platform_comparison_features.csv'}")
    print(f"  {TABLES / 'platform_comparison_summary.csv'}")
    print(f"  {FIGURES / 'platform_comparison_features.png'}")
    print("\nSummary:")
    print(summary[["platform", "feature_coverage_score", "overlap_with_causal_mcp"]].to_string(index=False))


if __name__ == "__main__":
    main()
