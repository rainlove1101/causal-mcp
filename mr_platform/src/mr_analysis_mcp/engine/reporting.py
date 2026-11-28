"""Reports and interpretation share the same evidence-linked claim builder."""
from __future__ import annotations

import html
import json
import re
from . import grounding
from mr_analysis_mcp import __version__


def select_analysis(session: dict, analysis_id: str | None = None) -> tuple[str, dict]:
    results = session.get("mr_results", {})
    if not results:
        raise ValueError("No MR results in session. Run run_mr first.")
    if analysis_id is None:
        analysis_id = session.get("latest_analysis_id")
        if analysis_id not in results:
            numeric = [(int(k[3:]), k) for k in results if re.fullmatch(r"mr_\d+", k)]
            analysis_id = max(numeric)[1] if numeric else next(reversed(results))
    if analysis_id not in results:
        raise ValueError(f"Analysis not found in session: {analysis_id}")
    return analysis_id, results[analysis_id]


def _zh(claim: dict) -> str:
    f = claim["evidence_fields"]
    key = claim["claim_id"]
    if key == "primary_effect":
        if f.get("input_data_mode") == "synthetic-demo":
            return f"合成数据软件检查（β={f.get('primary_beta')}，P={f.get('primary_pval')}）；这些模拟输入不提供生物学证据。"
        p = f.get("primary_pval")
        prefix = "主要关联在名义水平达到统计显著" if isinstance(p, (int, float)) and p < .05 else "主要关联未达到名义显著水平"
        return f"{prefix}（{f.get('primary_method')}，β={f.get('primary_beta')}，P={p}）。结果依赖工具变量假设，不能单独证明因果或用药获益。"
    if key == "instrument_strength":
        return f"分析使用 {f.get('n_snp')} 个工具变量，平均 F={f.get('mean_f_statistic')}。"
    if key.startswith("pleiotropy"):
        p = f.get("egger_intercept_pval")
        if p is None:
            return "MR-Egger 截距检验不可用；缺失检验不能解释为未发现多效性。"
        return f"MR-Egger 截距检验 P={p}；" + ("提示方向性多效性，需谨慎解释。" if p < .05 else "未检出显著方向性多效性，不能排除其他违反假设的情形。")
    if key.startswith("heterogeneity"):
        p = f.get("Q_pval")
        return "异质性检验不可用。" if p is None else f"IVW Cochran Q 检验 P={p}；" + ("提示异质性。" if p < .05 else "未达到名义显著水平。")
    if key == "method_consistency":
        value = f.get("direction_consistent")
        return {True: "可用方法的效应方向一致。", False: "可用方法的效应方向不一致。", None: "可用方法少于两个，不能评估方法间方向一致性。"}[value]
    return claim["claim_text"]


def render_report(session: dict, analysis_id: str, result: dict, *, language="en", fmt="md") -> tuple[str, dict]:
    interpretation = grounding.interpret(result)
    zh = language == "zh"
    label = lambda en, cn: cn if zh else en
    context = session.get("analysis_contexts", {}).get(analysis_id, {})
    lines = ["# " + label("Mendelian randomization analysis report", "孟德尔随机化分析报告"), "",
             f"- {label('Study', '研究')}: {session.get('study_title', 'Untitled')}",
             f"- {label('Session', '会话')}: {session.get('session_id', 'not recorded')}",
             f"- {label('Analysis', '分析')}: {analysis_id}",
             f"- {label('Exposure / outcome', '暴露 / 结局')}: {context.get('exposure_gwas_id', 'not recorded')} / {context.get('outcome_gwas_id', 'not recorded')}", "",
             "## " + label("Primary result", "主要结果"), "",
             "| " + label("Metric | Value", "指标 | 数值") + " |", "|---|---|"]
    for key in ("primary_method", "primary_beta", "primary_se", "primary_pval", "primary_ci"):
        lines.append(f"| {key} | {result.get(key)} |")
    source_records = result.get("analysis_evidence", {}).get("context", {}).get("data_provenance", {})
    from mr_analysis_mcp.data.source_metadata import declared_provenance_mode, is_synthetic_mode
    modes = [declared_provenance_mode(record.get("provenance", {})) for record in source_records.values()]
    if any(is_synthetic_mode(mode) for mode in modes):
        lines.insert(2, "**" + label("Synthetic/demo software check. These outputs provide no biological evidence.", "合成/演示数据软件检查。这些输出不提供生物学证据。") + "**\n")
    elif not modes or any(mode == "unknown" for mode in modes):
        lines.insert(2, "**" + label("Input origin is unknown; source identity has not been certified.", "输入来源未知；数据源身份尚未认证。") + "**\n")
    lines += ["", "## " + label("Evidence-linked interpretation", "依据结构化证据的解释"), ""]
    if zh:
        lines.extend("- " + _zh(c) for c in interpretation["claims"])
    else:
        lines.append(interpretation["narrative"])
    evidence = result.get("analysis_evidence", {})
    lines += ["", "## " + label("Analysis evidence", "分析依据"), "", "```json",
              json.dumps(evidence, ensure_ascii=False, indent=2), "```", ""]
    lines += ["", "## " + label("Limitations and unavailable diagnostics", "局限与不可用诊断"), ""]
    limitations = list(dict.fromkeys(lim for c in interpretation["claims"] for lim in c["limitations"]))
    lines.extend("- " + lim for lim in limitations)
    lines += ["- " + label("Instrument selection and its actual LD backend must be checked against the call records; this report does not infer that clumping was performed.",
                            "工具筛选和实际 LD 后端应依据调用记录核对，本报告不推断已执行 clumping。"),
              "- " + label("The confidence values and six text checks are heuristic diagnostics, not calibrated probabilities or complete STROBE-MR adherence.",
                            "置信评分和六项文字检查是启发式诊断，不是校准概率，也不代表完整 STROBE-MR 合规。"), "",
              "## " + label("Claim evidence", "声明依据"), "",
              "```json", json.dumps(interpretation["claims"], ensure_ascii=False, indent=2), "```", "",
              f"Generated by Causal-MCP {__version__}."]
    markdown = "\n".join(lines)
    if fmt == "html":
        text = '<!doctype html><html lang="' + language + '"><meta charset="utf-8"><title>MR analysis report</title><body><pre style="white-space:pre-wrap;font:16px/1.5 sans-serif">' + html.escape(markdown) + '</pre></body></html>'
    else:
        text = markdown
    return text, interpretation
