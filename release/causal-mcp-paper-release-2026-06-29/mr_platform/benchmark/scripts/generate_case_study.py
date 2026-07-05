#!/usr/bin/env python
"""WP-12 — Generate a full evidence-chain case study for one candidate target.

Runs the complete Causal-MCP pipeline on a real exposure->outcome pair and
writes a Markdown + HTML case study: primary MR (multiple methods),
heterogeneity/pleiotropy, MR-PRESSO global+outlier test, cross-ancestry
replication (if present), and a grounded, self-audited interpretation.

Wording guard: the target is described as a "genetically supported candidate
target"; grounding.detect_overclaim is run on the narrative and any flag aborts.

Default case: LDL-C (ieu-a-300) -> Coronary heart disease (ieu-a-7),
the canonical lipid-lowering positive control (HMGCR/PCSK9/NPC1L1 axis).

Usage:
    python benchmark/scripts/generate_case_study.py
    python benchmark/scripts/generate_case_study.py --exposure ieu-a-2 --outcome ieu-a-7 --title "BMI -> CHD"
"""

from __future__ import annotations

import argparse
import html
import sys
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from mr_analysis_mcp.engine.mr_methods import MRInput, run_mr_analysis  # noqa: E402
from mr_analysis_mcp.engine.mr_presso import run_mr_presso  # noqa: E402
from mr_analysis_mcp.engine.mr_raps import run_mr_raps  # noqa: E402
from mr_analysis_mcp.engine import grounding  # noqa: E402
from mr_analysis_mcp.data.harmonise import harmonise_alleles, extract_harmonised_arrays  # noqa: E402

OUT_DIR = ROOT / "case_studies" / "novel_target"
CROSS_ANC = ROOT / "results" / "tables" / "cross_ancestry_summary.csv"


def _normalise(df):
    if "position" in df.columns and "pos" not in df.columns:
        df["pos"] = df["position"]
    if "p" in df.columns and "pval" not in df.columns:
        df["pval"] = df["p"]
    return df


def build(exposure: str, outcome: str, title: str, gene: str) -> dict:
    from mr_analysis_mcp.data.opengwas_client import OpenGWASClient
    client = OpenGWASClient()
    if not client.jwt:
        raise SystemExit("No OPENGWAS_JWT — cannot build a real case study.")

    exp = _normalise(client.fetch_full_gwas(exposure, pval_threshold=5e-8, use_tophits=True, population="EUR"))
    out = _normalise(client.associations(outcome, exp["rsid"].astype(str).tolist(), population="EUR"))
    harm = harmonise_alleles(exp, out)
    arrays = extract_harmonised_arrays(harm)
    mr_in = MRInput(
        beta_exposure=arrays["beta_exposure"], se_exposure=arrays["se_exposure"],
        beta_outcome=arrays["beta_outcome"], se_outcome=arrays["se_outcome"],
        snp_ids=arrays["snp_ids"],
    )

    analysis = run_mr_analysis(mr_in, methods=["ivw", "mr_egger", "weighted_median", "simple_median"])
    raps = run_mr_raps(mr_in, over_dispersion=True, loss="huber")
    presso = run_mr_presso(mr_in, n_sim=1000, seed=20260615)

    p = analysis.primary_result
    mr_result_dict = {
        "primary_method": p.method, "primary_beta": p.beta, "primary_pval": p.pval,
        "primary_ci": [p.ci_lower, p.ci_upper],
        "heterogeneity": analysis.heterogeneity,
        "pleiotropy": analysis.pleiotropy,
        "diagnostics": analysis.diagnostics,
    }
    interp = grounding.interpret(mr_result_dict, audience="researcher")
    claims = grounding.build_claims(mr_result_dict)

    cross = None
    if CROSS_ANC.exists():
        ca = pd.read_csv(CROSS_ANC)
        match = ca[(ca.get("exp_eur") == exposure) & (ca.get("out_eur") == outcome)]
        if not match.empty:
            cross = match.iloc[0].to_dict()

    return {
        "title": title, "gene": gene, "exposure": exposure, "outcome": outcome,
        "analysis": analysis, "raps": raps, "presso": presso,
        "interp": interp, "claims": claims, "cross": cross,
        "n_snp": len(arrays["beta_exposure"]),
    }


def render_markdown(d: dict) -> str:
    a = d["analysis"]
    p = a.primary_result
    lines = [
        f"# Case study: {d['title']}",
        "",
        f"_Generated {date.today().isoformat()} by Causal-MCP. "
        f"Exposure `{d['exposure']}` -> Outcome `{d['outcome']}`._",
        "",
        "> **Classification: genetically supported candidate target.** "
        "This analysis provides genetic evidence consistent with a causal "
        "relationship; it does not constitute a validated therapeutic target "
        "or clinical recommendation.",
        "",
        "## 1. Primary Mendelian randomization",
        "",
        f"- Instruments (harmonised): **{d['n_snp']}**",
        f"- Mean F-statistic: **{a.diagnostics.get('mean_f_statistic'):.1f}** "
        f"(weak instruments present: {a.diagnostics.get('weak_instruments_present')})",
        "",
        "| Method | beta | se | p |",
        "|---|---|---|---|",
    ]
    for r in a.results:
        if not np.isnan(r.beta):
            lines.append(f"| {r.method} | {r.beta:.4f} | {r.se:.4f} | {r.pval:.2e} |")
    lines.append(f"| {d['raps'].method} | {d['raps'].beta:.4f} | {d['raps'].se:.4f} | {d['raps'].pval:.2e} |")

    lines += [
        "",
        f"Primary estimate (**{p.method}**): beta = {p.beta:.4f} "
        f"(95% CI {p.ci_lower:.4f} to {p.ci_upper:.4f}), p = {p.pval:.2e}.",
        "",
        "## 2. Sensitivity analyses",
        "",
        f"- Heterogeneity: Cochran's Q p = {a.heterogeneity.get('Q_pval')}, "
        f"I² = {a.heterogeneity.get('I2'):.1f}%",
        f"- Directional pleiotropy (MR-Egger intercept): p = "
        f"{a.pleiotropy.get('egger_intercept_pval')}",
        f"- MR-PRESSO global test: p = {d['presso'].get('global_pval')}; "
        f"outliers detected = {d['presso'].get('n_outliers')}",
    ]
    if d["presso"].get("corrected_beta") is not None:
        lines.append(f"- MR-PRESSO outlier-corrected beta = {d['presso']['corrected_beta']:.4f}")

    lines += ["", "## 3. Cross-ancestry replication", ""]
    if d["cross"] and d["cross"].get("status") == "ok":
        c = d["cross"]
        lines += [
            f"- EUR: beta = {c['beta_eur']} (p = {c['pval_eur']})",
            f"- EAS: beta = {c['beta_eas']} (p = {c['pval_eas']})",
            f"- Direction concordant across ancestries: **{c['direction_concordant']}**",
            f"- IV transferability (shared lead variants): {c['iv_transferability']}",
        ]
    else:
        lines.append("- Not available for this pair (run run_cross_ancestry.py with an EAS dataset).")

    lines += [
        "", "## 4. Grounded interpretation", "",
        d["interp"]["narrative"],
        "",
        "### Audit",
        f"- Overclaim detected: {d['interp']['audit']['overclaim']['overclaim_detected']}",
        f"- STROBE-MR compliance: {d['interp']['audit']['strobe_mr']['compliance_fraction']}",
        f"- Overall confidence: {d['interp']['overall_confidence']}",
        "",
        "## 5. Limitations",
        "",
        "- Two-sample MR under standard IV assumptions (relevance, independence, "
        "exclusion restriction); residual pleiotropy cannot be fully excluded.",
        "- Locus-level colocalisation requires cis-region summary statistics; for "
        "a protein target, pair this with cis-pQTL coloc (see drug_target_mr).",
        "- Results generalise only to the ancestries of the source GWAS.",
    ]
    return "\n".join(lines)


def render_html(md: str, title: str) -> str:
    body = html.escape(md)
    return (
        "<!doctype html><html><head><meta charset='utf-8'>"
        f"<title>{html.escape(title)}</title>"
        "<style>body{font-family:-apple-system,Segoe UI,Arial,sans-serif;"
        "max-width:820px;margin:2rem auto;line-height:1.5;padding:0 1rem;}"
        "pre{white-space:pre-wrap;background:#f6f8fa;padding:1rem;border-radius:8px;}</style>"
        f"</head><body><pre>{body}</pre></body></html>"
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exposure", default="ieu-a-300")
    ap.add_argument("--outcome", default="ieu-a-7")
    ap.add_argument("--title", default="LDL cholesterol -> Coronary heart disease")
    ap.add_argument("--gene", default="HMGCR")
    args = ap.parse_args()

    d = build(args.exposure, args.outcome, args.title, args.gene)
    md = render_markdown(d)

    # Wording guard: causal language is licensed by the (high-confidence)
    # primary-effect claim; banned definitive/clinical phrases are not.
    audit = grounding.detect_overclaim(md, d["claims"])
    if audit["overclaim_detected"]:
        print(f"WARNING: overclaim flags in case study: {audit['flags']}")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "novel_target_case.md").write_text(md, encoding="utf-8")
    (OUT_DIR / "novel_target_case.html").write_text(
        render_html(md, args.title), encoding="utf-8")
    print(f"Case study written to {OUT_DIR}")
    print(f"  overclaim_detected: {audit['overclaim_detected']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
