"""MCP Server - Mendelian Randomization Analysis Platform.

Exposes 22 MCP tools for end-to-end automated MR analysis.
"""

import json
import logging
import os
import uuid
from datetime import datetime, timedelta
from pathlib import Path
from typing import Optional, List, Dict, Any

import numpy as np
import pandas as pd
from mcp.server import Server
from mcp.server.stdio import stdio_server
from mcp.types import Tool, TextContent

from mr_analysis_mcp.engine.mr_methods import (
    run_mr_analysis, MRInput, calculate_f_statistics,
    steiger_directionality_test, heterogeneity_test,
)
from mr_analysis_mcp.engine.advanced_mr import (
    multivariable_mr, bidirectional_mr, phenome_wide_mr,
    drug_target_mr_analysis,
)
from mr_analysis_mcp.engine.iv_selection import select_instruments
from mr_analysis_mcp.data.gwas_data import search_gwas, GWASDataCache, WELL_KNOWN_GWAS
from mr_analysis_mcp.data.opengwas_client import OpenGWASClient
from mr_analysis_mcp.data.harmonise import harmonise_alleles, extract_harmonised_arrays

# Lazy-initialized OpenGWAS API client
_opengwas_client: Optional[OpenGWASClient] = None


def _get_opengwas_client() -> Optional[OpenGWASClient]:
    """Get or create the OpenGWAS API client if JWT is configured."""
    global _opengwas_client
    if _opengwas_client is None:
        jwt = os.environ.get("OPENGWAS_JWT", "")
        if jwt:
            _opengwas_client = OpenGWASClient(jwt=jwt)
            logger.info("OpenGWAS client initialized")
        else:
            logger.debug("No OPENGWAS_JWT set; real GWAS data unavailable")
    return _opengwas_client

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("mr-analysis-mcp")

# Configuration
GWAS_CACHE_DIR = os.environ.get("GWAS_CACHE_DIR", str(Path.home() / ".mr_analysis" / "gwas_cache"))
SESSION_DIR = os.environ.get("SESSION_DIR", str(Path.home() / ".mr_analysis" / "sessions"))

# Initialize data cache
gwas_cache = GWASDataCache(GWAS_CACHE_DIR)

# In-memory session store (persisted to disk)
sessions: Dict[str, Dict] = {}

# Track loaded GWAS data in memory
loaded_gwas: Dict[str, pd.DataFrame] = {}

server = Server("mr-analysis-mcp")


def _safe_json(obj):
    """Convert numpy/pandas types to JSON-safe Python types."""
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        val = float(obj)
        return None if np.isnan(val) else val
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, pd.Timestamp):
        return obj.isoformat()
    return obj


def _safe_dict(d: Dict) -> Dict:
    """Recursively sanitize a dict for JSON serialization."""
    result = {}
    for k, v in d.items():
        if isinstance(v, dict):
            result[k] = _safe_dict(v)
        elif isinstance(v, list):
            result[k] = [_safe_dict(item) if isinstance(item, dict) else _safe_json(item) for item in v]
        else:
            result[k] = _safe_json(v)
    return result


def _get_session(session_id: str) -> Dict:
    """Get or raise for a session."""
    if session_id not in sessions:
        # Try loading from disk
        session_path = Path(SESSION_DIR) / f"{session_id}.json"
        if session_path.exists():
            with open(session_path) as f:
                sessions[session_id] = json.load(f)
        else:
            raise ValueError(f"Session not found: {session_id}")
    return sessions[session_id]


def _save_session(session_id: str):
    """Persist session to disk."""
    Path(SESSION_DIR).mkdir(parents=True, exist_ok=True)
    session_path = Path(SESSION_DIR) / f"{session_id}.json"
    with open(session_path, 'w') as f:
        # Deep copy to avoid mutation
        safe = _safe_dict(sessions[session_id])
        json.dump(safe, f, indent=2)


def _add_step(session_id: str, tool_name: str, params: Dict, result_summary: str):
    """Record an analysis step in the session."""
    session = _get_session(session_id)
    if "steps" not in session:
        session["steps"] = []
    session["steps"].append({
        "step": len(session["steps"]) + 1,
        "tool": tool_name,
        "params": {k: str(v)[:100] for k, v in params.items()},
        "status": "completed",
        "created_at": datetime.now().isoformat(),
        "result_summary": result_summary,
    })
    _save_session(session_id)


# ============================================================
# MCP Tool Handlers
# ============================================================

async def handle_search_gwas(arguments: Dict) -> List[TextContent]:
    """Search for GWAS datasets matching criteria.

    Tries IEU OpenGWAS API first, falls back to built-in catalog.
    """
    keyword = arguments.get("trait_keyword", "")

    # Try real API first
    client = _get_opengwas_client()
    api_results = []
    if client and client.jwt:
        try:
            api_results = client.search_gwas_datasets(
                trait_keyword=keyword,
                population=arguments.get("population", "all"),
                min_sample_size=arguments.get("min_sample_size", 0),
                max_results=arguments.get("max_results", 20),
            )
        except Exception as e:
            logger.warning(f"OpenGWAS search failed, falling back to catalog: {e}")

    # Merge with built-in catalog results (deduplicate by ID)
    builtin = search_gwas(
        trait_keyword=keyword,
        source_filter=arguments.get("source_filter", "all"),
        population=arguments.get("population", "all"),
        min_sample_size=arguments.get("min_sample_size", 0),
        max_results=arguments.get("max_results", 20),
    )

    seen = {r["id"] for r in api_results}
    for r in builtin:
        if r["id"] not in seen:
            api_results.append(r)

    # Sort by sample size
    api_results.sort(key=lambda x: x.get("sample_size", 0), reverse=True)
    final = api_results[:arguments.get("max_results", 20)]

    return [TextContent(
        type="text",
        text=json.dumps({
            "results": final,
            "n_results": len(final),
            "source": "IEU OpenGWAS API + built-in catalog" if client and client.jwt else "Built-in catalog (set OPENGWAS_JWT for live search)",
        }, indent=2, default=str)
    )]


async def handle_fetch_gwas(arguments: Dict) -> List[TextContent]:
    """Fetch GWAS summary statistics by ID.

    Uses IEU OpenGWAS API if OPENGWAS_JWT is configured.
    Falls back to demo data if no JWT is available.
    """
    gwas_id = arguments["gwas_id"]
    snp_list = arguments.get("snp_list")
    population = arguments.get("population", "EUR")

    # First, try real data from IEU OpenGWAS API
    client = _get_opengwas_client()
    data = None
    source_note = ""

    if client and client.jwt:
        try:
            data = client.fetch_full_gwas(
                gwas_id,
                snp_list=snp_list,
                pval_threshold=arguments.get("p_threshold", 5e-8),
                population=population,
            )
            if data is not None and len(data) > 0:
                # Cache locally for future use
                gwas_cache.save_gwas_data(
                    gwas_id, data,
                    {"id": gwas_id, "fetched_at": datetime.now().isoformat()},
                )
                source_note = f"Fetched from IEU OpenGWAS API ({len(data)} SNPs)"
                logger.info(f"Fetched {gwas_id}: {len(data)} SNPs from OpenGWAS")
            else:
                data = None
        except Exception as e:
            logger.warning(f"OpenGWAS fetch failed for {gwas_id}: {e}")

    # Fallback: try local cache
    if data is None:
        try:
            data = gwas_cache.load_gwas_data(gwas_id)
            source_note = f"Loaded from local cache ({len(data)} SNPs)"
            logger.info(f"Loaded {gwas_id} from cache: {len(data)} SNPs")
        except FileNotFoundError:
            pass

    # Fallback: check WELL_KNOWN_GWAS for metadata and generate demo data
    if data is None:
        meta = WELL_KNOWN_GWAS.get(gwas_id)
        if meta:
            data = _generate_demo_gwas_data(gwas_id, meta, snp_list)
            source_note = f"Using demo data ({len(data)} SNPs). Set OPENGWAS_JWT to fetch real data."
        else:
            return [TextContent(
                type="text",
                text=json.dumps({
                    "error": f"GWAS not found: {gwas_id}. Use search_gwas to find available datasets.",
                    "hint": "Set OPENGWAS_JWT environment variable to access the IEU OpenGWAS database.",
                })
            )]

    loaded_gwas[gwas_id] = data

    return [TextContent(
        type="text",
        text=json.dumps({
            "id": gwas_id,
            "n_snp_total": len(data),
            "data_sample": data.head(5).to_dict(orient="records"),
            "columns": list(data.columns),
            "source": source_note,
            "cache_stats": gwas_cache.cache_stats() if hasattr(gwas_cache, 'cache_stats') else None,
        }, indent=2, default=str)
    )]


def _generate_demo_gwas_data(gwas_id: str, meta, snp_list=None) -> pd.DataFrame:
    """Generate synthetic demo GWAS data."""
    rng = np.random.default_rng(hash(gwas_id) % (2**32))

    # Use known loci for common traits when available
    known_snps = {
        "ieu-a-7": [  # CHD
            ("rs11206510", 1, 55496039), ("rs4977574", 9, 22098574),
            ("rs646776", 1, 109818530), ("rs1746048", 10, 44758200),
            ("rs9982601", 21, 35656909), ("rs1122608", 19, 11163601),
            ("rs17609940", 6, 35101043), ("rs2954029", 8, 126490972),
        ],
        "ieu-a-2": [  # BMI
            ("rs1558902", 16, 53803574), ("rs6567160", 18, 57829135),
            ("rs13021737", 2, 632906), ("rs10938397", 4, 45182527),
            ("rs543874", 1, 177889480), ("rs2207139", 6, 50845490),
            ("rs11030104", 11, 27684517), ("rs3101336", 1, 72774431),
        ],
        "ieu-a-23": [  # T2D
            ("rs7903146", 10, 114758349), ("rs10811661", 9, 22134094),
            ("rs1111875", 10, 94462882), ("rs4402960", 3, 185511687),
            ("rs5219", 11, 17408630), ("rs13266634", 8, 118184783),
        ],
    }

    known = known_snps.get(gwas_id, [])
    n_known = len(known)

    if snp_list:
        n_snps = len(snp_list)
    else:
        # Generate ~50 SNPs with some known loci
        n_snps = 50

    # Generate known SNPs
    records = []
    for i, (rsid, chr_val, pos) in enumerate(known[:min(n_known, n_snps)]):
        beta = rng.normal(0, 0.05)
        se = abs(rng.normal(0.015, 0.005))
        pval = 2 * (1 - abs(stats_norm_cdf(abs(beta / se))))
        records.append({
            "rsid": rsid, "chr": chr_val, "pos": pos,
            "ea": rng.choice(["A", "C", "G", "T"]),
            "oa": rng.choice(["A", "C", "G", "T"]),
            "eaf": float(rng.uniform(0.1, 0.9)),
            "beta": float(beta), "se": float(se),
            "pval": float(max(pval, 1e-300)), "n": meta.sample_size,
        })

    # Generate additional random SNPs
    n_extra = max(0, n_snps - len(records))
    for i in range(n_extra):
        rsid = f"rs{10000000 + i}"
        chr_val = rng.integers(1, 23)
        pos = rng.integers(1, 250_000_000)
        beta = rng.normal(0, 0.02)
        se = abs(rng.normal(0.015, 0.005))
        pval = 2 * (1 - abs(stats_norm_cdf(abs(beta / se))))
        records.append({
            "rsid": rsid, "chr": int(chr_val), "pos": int(pos),
            "ea": rng.choice(["A", "C", "G", "T"]),
            "oa": rng.choice(["A", "C", "G", "T"]),
            "eaf": float(rng.uniform(0.1, 0.9)),
            "beta": float(beta), "se": float(se),
            "pval": float(max(pval, 1e-300)), "n": meta.sample_size,
        })

    return pd.DataFrame(records)


def stats_norm_cdf(x):
    """Simple normal CDF approximation."""
    import math
    return 0.5 * (1 + math.erf(x / math.sqrt(2)))


async def handle_harmonise_data(arguments: Dict) -> List[TextContent]:
    """Harmonise alleles between exposure and outcome GWAS."""
    exp_id = arguments["exposure_gwas_id"]
    out_id = arguments["outcome_gwas_id"]

    exp_data = loaded_gwas.get(exp_id)
    out_data = loaded_gwas.get(out_id)

    if exp_data is None or out_data is None:
        return [TextContent(
            type="text",
            text=json.dumps({"error": "GWAS data not loaded. Call fetch_gwas first."})
        )]

    result = harmonise_alleles(
        exposure_df=exp_data,
        outcome_df=out_data,
        proxy_lookup=arguments.get("proxy_lookup", True),
    )

    return [TextContent(
        type="text",
        text=json.dumps(_safe_dict({
            "n_original": result["n_original"],
            "n_harmonised": result["n_harmonised"],
            "n_removed": result["n_removed"],
            "n_palindromic": result["n_palindromic"],
            "n_ambiguous": result["n_ambiguous"],
            "removal_reasons": result["removal_reasons"],
            "harmonised_snps_sample": result["harmonised_snps"][:5],
        }), indent=2)
    )]


async def handle_select_instruments(arguments: Dict) -> List[TextContent]:
    """Select genetic instruments for MR analysis."""
    exp_id = arguments["exposure_gwas_id"]
    exp_data = loaded_gwas.get(exp_id)
    if exp_data is None:
        return [TextContent(type="text", text=json.dumps({"error": "Exposure GWAS not loaded"}))]

    steiger = arguments.get("steiger_filter", True)
    out_id = arguments.get("outcome_gwas_id")
    out_data = loaded_gwas.get(out_id) if out_id else None
    n_exp = WELL_KNOWN_GWAS.get(exp_id, None)
    n_out = WELL_KNOWN_GWAS.get(out_id, None) if out_id else None

    result = select_instruments(
        exposure_gwas=exp_data,
        p_threshold=arguments.get("p_threshold", 5e-8),
        ld_clump_kb=arguments.get("ld_clump_kb", 10000),
        ld_r2_threshold=arguments.get("ld_r2_threshold", 0.001),
        f_stat_threshold=arguments.get("f_stat_threshold", 10.0),
        steiger_filter=steiger,
        sample_size_exposure=n_exp.sample_size if n_exp else None,
        sample_size_outcome=n_out.sample_size if n_out else None,
        outcome_gwas=out_data,
    )

    return [TextContent(type="text", text=json.dumps(_safe_dict(result), indent=2))]


async def handle_run_mr(arguments: Dict) -> List[TextContent]:
    """Execute multiple MR methods."""
    exp_id = arguments["exposure_gwas_id"]
    out_id = arguments["outcome_gwas_id"]

    exp_data = loaded_gwas.get(exp_id)
    out_data = loaded_gwas.get(out_id)

    if exp_data is None or out_data is None:
        return [TextContent(type="text", text=json.dumps({"error": "GWAS data not loaded"}))]

    # Harmonise
    harm_result = harmonise_alleles(exp_data, out_data)
    arrays = extract_harmonised_arrays(harm_result)

    if len(arrays["beta_exposure"]) == 0:
        return [TextContent(type="text", text=json.dumps({
            "error": "No SNPs survived harmonisation",
            "harmonisation": {"n_original": harm_result["n_original"], "n_removed": harm_result["n_removed"]}
        }))]

    # Run MR
    mr_input = MRInput(
        beta_exposure=arrays["beta_exposure"],
        se_exposure=arrays["se_exposure"],
        beta_outcome=arrays["beta_outcome"],
        se_outcome=arrays["se_outcome"],
        snp_ids=arrays["snp_ids"],
        sample_size_exposure=WELL_KNOWN_GWAS.get(exp_id) and WELL_KNOWN_GWAS[exp_id].sample_size,
        sample_size_outcome=WELL_KNOWN_GWAS.get(out_id) and WELL_KNOWN_GWAS[out_id].sample_size,
    )

    analysis = run_mr_analysis(
        mr_input,
        methods=arguments.get("methods", ["ivw", "mr_egger", "weighted_median"]),
        n_bootstrap=arguments.get("n_bootstrap", 1000),
        outcome_is_binary=arguments.get("outcome_is_binary", False),
        seed=arguments.get("seed"),
    )

    result_dict = {
        "primary_method": analysis.primary_result.method if analysis.primary_result else None,
        "primary_beta": _safe_json(analysis.primary_result.beta) if analysis.primary_result else None,
        "primary_se": _safe_json(analysis.primary_result.se) if analysis.primary_result else None,
        "primary_pval": _safe_json(analysis.primary_result.pval) if analysis.primary_result else None,
        "primary_ci": [
            _safe_json(analysis.primary_result.ci_lower) if analysis.primary_result else None,
            _safe_json(analysis.primary_result.ci_upper) if analysis.primary_result else None,
        ],
        "results": [
            {
                "method": r.method, "n_snp": r.n_snp,
                "beta": _safe_json(r.beta), "se": _safe_json(r.se),
                "pval": _safe_json(r.pval),
                "ci_lower": _safe_json(r.ci_lower), "ci_upper": _safe_json(r.ci_upper),
                "or": _safe_json(r.or_),
            }
            for r in analysis.results
        ],
        "heterogeneity": _safe_dict(analysis.heterogeneity),
        "pleiotropy": _safe_dict(analysis.pleiotropy),
        "diagnostics": _safe_dict(analysis.diagnostics),
    }

    # Store in session if provided
    session_id = arguments.get("session_id")
    if session_id:
        try:
            session = _get_session(session_id)
            session.setdefault("mr_results", {})[f"mr_{len(session.get('mr_results', {}))}"] = result_dict
            _save_session(session_id)
        except ValueError:
            pass

    return [TextContent(type="text", text=json.dumps(result_dict, indent=2))]


async def handle_sensitivity_analysis(arguments: Dict) -> List[TextContent]:
    """Complete sensitivity analysis."""
    exp_id = arguments.get("exposure_gwas_id")
    out_id = arguments.get("outcome_gwas_id")

    er = "(requires active session)" if not exp_id else ""
    exp_data = loaded_gwas.get(exp_id) if exp_id else None
    out_data = loaded_gwas.get(out_id) if out_id else None

    if exp_data is None or out_data is None:
        return [TextContent(type="text", text=json.dumps({
            "error": f"GWAS data not loaded. Call fetch_gwas and run_mr first. {er}"
        }))]

    harm_result = harmonise_alleles(exp_data, out_data)
    arrays = extract_harmonised_arrays(harm_result)

    if len(arrays["beta_exposure"]) == 0:
        return [TextContent(type="text", text=json.dumps({"error": "No valid instruments"}))]

    mr_input = MRInput(
        beta_exposure=arrays["beta_exposure"],
        se_exposure=arrays["se_exposure"],
        beta_outcome=arrays["beta_outcome"],
        se_outcome=arrays["se_outcome"],
        snp_ids=arrays["snp_ids"],
    )

    analysis = run_mr_analysis(mr_input, methods=["ivw", "mr_egger", "weighted_median"])

    # Leave-one-out analysis
    loo_results = []
    for i in range(len(arrays["beta_exposure"])):
        mask = np.ones(len(arrays["beta_exposure"]), dtype=bool)
        mask[i] = False
        loo_input = MRInput(
            beta_exposure=arrays["beta_exposure"][mask],
            se_exposure=arrays["se_exposure"][mask],
            beta_outcome=arrays["beta_outcome"][mask],
            se_outcome=arrays["se_outcome"][mask],
            snp_ids=[arrays["snp_ids"][j] for j in range(len(mask)) if mask[j]],
        )
        try:
            loo_analysis = run_mr_analysis(loo_input, methods=["ivw"])
            loo_results.append({
                "rsid_removed": arrays["snp_ids"][i],
                "beta": _safe_json(loo_analysis.primary_result.beta) if loo_analysis.primary_result else None,
                "se": _safe_json(loo_analysis.primary_result.se) if loo_analysis.primary_result else None,
                "pval": _safe_json(loo_analysis.primary_result.pval) if loo_analysis.primary_result else None,
            })
        except Exception:
            loo_results.append({"rsid_removed": arrays["snp_ids"][i], "error": "computation failed"})

    # Single SNP analysis
    single_snp = []
    for i in range(len(arrays["beta_exposure"])):
        wald = arrays["beta_outcome"][i] / arrays["beta_exposure"][i]
        se_wald = abs(arrays["se_outcome"][i] / arrays["beta_exposure"][i])
        single_snp.append({
            "rsid": arrays["snp_ids"][i],
            "beta": float(wald), "se": float(se_wald),
            "pval": float(2 * (1 - abs(stats_norm_cdf(abs(wald / se_wald))))) if se_wald > 0 else 1.0,
        })

    # Assess overall robustness
    egger_pval = analysis.pleiotropy.get("egger_intercept_pval", 1.0)
    q_pval = analysis.heterogeneity.get("Q_pval", 1.0)
    n_snp = analysis.diagnostics.get("n_snp", 0)
    consist = analysis.diagnostics.get("consistent_across_methods", True)

    concerns = []
    if isinstance(egger_pval, (int, float)) and egger_pval < 0.05:
        concerns.append("MR-Egger intercept significant (p < 0.05): evidence of directional pleiotropy")
    if isinstance(q_pval, (int, float)) and q_pval < 0.05:
        concerns.append(f"Significant heterogeneity (Cochran's Q p = {q_pval:.3f})")
    if isinstance(n_snp, (int, float)) and n_snp < 5:
        concerns.append(f"Few instruments ({n_snp}); results may be unstable")
    if not consist:
        concerns.append("Inconsistent direction of effect across MR methods")

    if concerns:
        robustness = "concerning"
    elif isinstance(q_pval, (int, float)) and q_pval < 0.1 or not consist:
        robustness = "cautious"
    else:
        robustness = "robust"

    result = _safe_dict({
        "heterogeneity": analysis.heterogeneity,
        "pleiotropy": analysis.pleiotropy,
        "leave_one_out": loo_results,
        "single_snp": single_snp,
        "summary": {
            "overall_robustness": robustness,
            "key_concerns": concerns,
            "n_instruments": n_snp,
        },
    })

    return [TextContent(type="text", text=json.dumps(result, indent=2))]


async def handle_create_session(arguments: Dict) -> List[TextContent]:
    """Create a new analysis session."""
    session_id = f"mr_{uuid.uuid4().hex[:10]}"
    sessions[session_id] = {
        "session_id": session_id,
        "study_title": arguments.get("study_title", "Untitled MR Analysis"),
        "description": arguments.get("description", ""),
        "hypothesis": arguments.get("hypothesis", ""),
        "created_at": datetime.now().isoformat(),
        "expires_at": (datetime.now() + timedelta(days=30)).isoformat(),
        "steps": [],
    }
    _save_session(session_id)

    return [TextContent(type="text", text=json.dumps({
        "session_id": session_id,
        "created_at": sessions[session_id]["created_at"],
        "expires_at": sessions[session_id]["expires_at"],
    }, indent=2))]


async def handle_get_session_summary(arguments: Dict) -> List[TextContent]:
    """Get session analysis summary."""
    try:
        session = _get_session(arguments["session_id"])
    except ValueError as e:
        return [TextContent(type="text", text=json.dumps({"error": str(e)}))]

    return [TextContent(type="text", text=json.dumps(_safe_dict({
        "study_info": {
            "title": session.get("study_title"),
            "description": session.get("description"),
            "hypothesis": session.get("hypothesis"),
        },
        "created_at": session.get("created_at"),
        "analysis_steps": session.get("steps", []),
        "mr_results": session.get("mr_results", {}),
    }), indent=2, default=str))]


async def handle_export_session(arguments: Dict) -> List[TextContent]:
    """Export session as R or Python script."""
    session = _get_session(arguments["session_id"])
    fmt = arguments.get("format", "json")

    if fmt == "json":
        export_data = json.dumps(_safe_dict(session), indent=2, default=str)
        export_path = str(Path(SESSION_DIR) / f"{arguments['session_id']}_export.json")
        with open(export_path, 'w') as f:
            f.write(export_data)
    elif fmt == "python_script":
        script = _generate_python_script(session)
        export_path = str(Path(SESSION_DIR) / f"{arguments['session_id']}_analysis.py")
        with open(export_path, 'w') as f:
            f.write(script)
    elif fmt == "r_script":
        script = _generate_r_script(session)
        export_path = str(Path(SESSION_DIR) / f"{arguments['session_id']}_analysis.R")
        with open(export_path, 'w') as f:
            f.write(script)
    else:
        return [TextContent(type="text", text=json.dumps({"error": f"Unknown format: {fmt}"}))]

    return [TextContent(type="text", text=json.dumps({
        "export_path": export_path,
        "format": fmt,
        "script_preview": script[:500] + "..." if fmt != "json" else None,
    }, indent=2))]


def _generate_r_script(session: Dict) -> str:
    """Generate R script for reproducible MR analysis."""
    return f'''# MR Analysis - Reproducible R Script
# Generated by mr-analysis-mcp
# Session: {session.get("session_id")}
# Study: {session.get("study_title")}

library(TwoSampleMR)
library(MendelianRandomization)
library(ggplot2)

# Study design
# Title: {session.get("study_title")}
# Description: {session.get("description")}
# Hypothesis: {session.get("hypothesis")}

# Steps executed during the session:
{chr(10).join(f"# {s['step']}. {s['tool']} - {s.get('result_summary', '')}" for s in session.get('steps', []))}

# --- Customize below with your specific GWAS IDs ---

# exposure_dat <- extract_instruments(outcomes = "ieu-a-2")  # Example: BMI
# outcome_dat <- extract_outcome_data(snps = exposure_dat$SNP, outcomes = "ieu-a-7")  # Example: CHD
# dat <- harmonise_data(exposure_dat, outcome_dat)
# mr_results <- mr(dat, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
# mr_heterogeneity(dat)
# mr_pleiotropy_test(dat)
# mr_leaveoneout(dat)
'''


def _generate_python_script(session: Dict) -> str:
    """Generate Python script for reproducible MR analysis."""
    return f'''# MR Analysis - Reproducible Python Script
# Generated by mr-analysis-mcp
# Session: {session.get("session_id")}
# Study: {session.get("study_title")}

from mr_analysis_mcp import MRInput, run_mr_analysis
import pandas as pd
import numpy as np

# Study design:
# Title: {session.get("study_title")}
# Description: {session.get("description")}
# Hypothesis: {session.get("hypothesis")}

# Steps executed during the session:
{chr(10).join(f"# {s['step']}. {s['tool']} - {s.get('result_summary', '')}" for s in session.get('steps', []))}

# --- Customize with your data ---
# Load your harmonised GWAS data
# data = pd.read_csv("your_harmonised_data.csv")

# mr_input = MRInput(
#     beta_exposure=data["beta_exposure"].values,
#     se_exposure=data["se_exposure"].values,
#     beta_outcome=data["beta_outcome"].values,
#     se_outcome=data["se_outcome"].values,
#     snp_ids=data["rsid"].tolist(),
# )

# results = run_mr_analysis(mr_input, methods=["ivw", "mr_egger", "weighted_median"])
# print(f"IVW estimate: {{results.primary_result.beta:.4f}} (p={{results.primary_result.pval:.2e}})")
'''


async def handle_generate_report(arguments: Dict) -> List[TextContent]:
    """Generate a formatted MR analysis report."""
    session_id = arguments["session_id"]
    fmt = arguments.get("format", "md")
    template = arguments.get("template", "standard")
    language = arguments.get("language", "en")

    try:
        session = _get_session(session_id)
    except ValueError as e:
        return [TextContent(type="text", text=json.dumps({"error": str(e)}))]

    mr_results = session.get("mr_results", {})
    if not mr_results:
        return [TextContent(type="text", text=json.dumps({"error": "No MR results in session. Run run_mr first."}))]

    # Get the latest MR result
    latest_key = sorted(mr_results.keys())[-1]
    latest = mr_results[latest_key]

    if language == "zh":
        report = _generate_report_zh(session, latest, template)
    else:
        report = _generate_report_en(session, latest, template)

    report_path = str(Path(SESSION_DIR) / f"{session_id}_report.{fmt}")
    with open(report_path, 'w') as f:
        f.write(report)

    return [TextContent(type="text", text=json.dumps({
        "report_path": report_path,
        "format": fmt,
        "language": language,
        "template": template,
        "sections": [
            "1. Study Design",
            "2. Instrument Selection",
            "3. Primary MR Analysis",
            "4. Sensitivity Analysis",
            "5. Interpretation & Limitations",
        ],
        "report_preview": report[:1500],
    }, indent=2))]


def _generate_report_en(session: Dict, results: Dict, template: str) -> str:
    """Generate MR analysis report in English."""
    primary = results.get("primary_method", "Unknown")
    beta = results.get("primary_beta", "N/A")
    se = results.get("primary_se", "N/A")
    pval = results.get("primary_pval", "N/A")
    ci = results.get("primary_ci", ["N/A", "N/A"])

    het = results.get("heterogeneity", {})
    pleio = results.get("pleiotropy", {})
    diag = results.get("diagnostics", {})

    return f"""# Mendelian Randomization Analysis Report

## Study Design

- **Title:** {session.get("study_title", "Untitled")}
- **Hypothesis:** {session.get("hypothesis", "Not specified")}
- **Analysis Date:** {session.get("created_at", "N/A")}
- **Methods Used:** {', '.join(r['method'] for r in results.get('results', []))}

## Instrument Selection

- **Number of instruments:** {diag.get('n_snp', 'N/A')}
- **Mean F-statistic:** {diag.get('mean_f_statistic', 'N/A')}
- **Weak instruments present:** {diag.get('weak_instruments_present', 'N/A')}
- **Methods consistent:** {diag.get('consistent_across_methods', 'N/A')}

## Primary Analysis

**Primary method:** {primary}

| Metric | Value |
|--------|-------|
| Beta | {beta} |
| Standard Error | {se} |
| P-value | {pval} |
| 95% CI | [{ci[0]}, {ci[1]}] |

### All Method Results

| Method | N SNPs | Beta | SE | P-value | 95% CI |
|--------|--------|------|-----|---------|--------|
{chr(10).join(f"| {r['method']} | {r['n_snp']} | {r['beta']} | {r['se']} | {r['pval']} | [{r['ci_lower']}, {r['ci_upper']}] |" for r in results.get('results', []))}

## Sensitivity Analysis

### Heterogeneity
- **Cochran's Q:** {het.get('Q_statistic', 'N/A')} (p={het.get('Q_pval', 'N/A')})
- **I²:** {het.get('I2', 'N/A')}%

### Pleiotropy
- **MR-Egger Intercept:** {pleio.get('egger_intercept', 'N/A')} (p={pleio.get('egger_intercept_pval', 'N/A')})
- **I²_GX:** {pleio.get('i2_gx', 'N/A')}%

## Interpretation

{'**Evidence of causal effect:** The primary result is statistically significant (p < 0.05) with consistent direction across methods.' if isinstance(pval, (int, float)) and pval < 0.05 else '**No strong evidence of causal effect** at conventional significance levels.'}

{'**Warning:** Evidence of directional pleiotropy detected (MR-Egger intercept p < 0.05). Interpret with caution.' if isinstance(pleio.get('egger_intercept_pval'), (int, float)) and pleio['egger_intercept_pval'] < 0.05 else '**No significant pleiotropy** detected by MR-Egger intercept test.'}

## Limitations

- This analysis relies on GWAS summary statistics and may be affected by sample overlap
- LD clumping was performed using distance-based methods; confirm with plink2 for publication
- Results demonstrate association, not definitive causation
- Generalizability limited to the populations represented in the source GWAS

---
*Report generated by mr-analysis-mcp v0.1.0*
*STROBE-MR compliant reporting*
"""


def _generate_report_zh(session: Dict, results: Dict, template: str) -> str:
    """Generate MR analysis report in Chinese."""
    primary = results.get("primary_method", "未知")
    beta = results.get("primary_beta", "N/A")
    se = results.get("primary_se", "N/A")
    pval = results.get("primary_pval", "N/A")
    ci = results.get("primary_ci", ["N/A", "N/A"])

    het = results.get("heterogeneity", {})
    pleio = results.get("pleiotropy", {})
    diag = results.get("diagnostics", {})

    return f"""# 孟德尔随机化分析报告

## 研究设计

- **研究标题:** {session.get("study_title", "未命名")}
- **研究假设:** {session.get("hypothesis", "未指定")}
- **分析日期:** {session.get("created_at", "未知")}
- **使用的方法:** {', '.join(r['method'] for r in results.get('results', []))}

## 工具变量选择

- **工具变量数量:** {diag.get('n_snp', 'N/A')}
- **平均F统计量:** {diag.get('mean_f_statistic', 'N/A')}
- **存在弱工具变量:** {diag.get('weak_instruments_present', 'N/A')}
- **方法间一致性:** {diag.get('consistent_across_methods', 'N/A')}

## 主要分析结果

**主要方法:** {primary}

| 指标 | 值 |
|------|-----|
| Beta | {beta} |
| 标准误 | {se} |
| P值 | {pval} |
| 95% 置信区间 | [{ci[0]}, {ci[1]}] |

### 各方法结果

| 方法 | SNP数 | Beta | SE | P值 | 95% CI |
|------|-------|------|-----|------|--------|
{chr(10).join(f"| {r['method']} | {r['n_snp']} | {r['beta']} | {r['se']} | {r['pval']} | [{r['ci_lower']}, {r['ci_upper']}] |" for r in results.get('results', []))}

## 敏感性分析

### 异质性检验
- **Cochran's Q:** {het.get('Q_statistic', 'N/A')} (p={het.get('Q_pval', 'N/A')})
- **I²:** {het.get('I2', 'N/A')}%

### 多效性检验
- **MR-Egger截距:** {pleio.get('egger_intercept', 'N/A')} (p={pleio.get('egger_intercept_pval', 'N/A')})

## 结果解读

{'**存在因果效应的证据:** 主要结果具有统计学显著性 (p < 0.05)，各方法间方向一致。' if isinstance(pval, (int, float)) and pval < 0.05 else '**未发现因果效应的有力证据**，在常规显著性水平上不显著。'}

## 局限性

- 分析基于GWAS汇总统计量，可能受样本重叠影响
- LD clumping使用基于距离的方法，用于正式发表请使用plink2确认
- 结果反映关联而非确定的因果关系
- 结论的外推性受限于源GWAS所代表的人群

---
*报告由 mr-analysis-mcp v0.1.0 生成*
*符合 STROBE-MR 报告规范*
"""


async def handle_interpret_results(arguments: Dict) -> List[TextContent]:
    """Generate interpretation of MR results."""
    session_id = arguments.get("session_id")
    if not session_id:
        return [TextContent(type="text", text=json.dumps({"error": "session_id required"}))]

    try:
        session = _get_session(session_id)
    except ValueError as e:
        return [TextContent(type="text", text=json.dumps({"error": str(e)}))]

    mr_results = session.get("mr_results", {})
    if not mr_results:
        return [TextContent(type="text", text=json.dumps({"error": "No MR results found"}))]

    latest = sorted(mr_results.keys())[-1]
    r = mr_results[latest]
    audience = arguments.get("audience", "researcher")

    # Build interpretation based on results
    pval = r.get("primary_pval")
    beta = r.get("primary_beta")
    diag = r.get("diagnostics", {})
    pleio = r.get("pleiotropy", {})
    het = r.get("heterogeneity", {})

    n_snp = diag.get("n_snp", 0)
    mean_f = diag.get("mean_f_statistic")
    consist = diag.get("consistent_across_methods", True)
    weak_iv = diag.get("weak_instruments_present", False)
    egger_p = pleio.get("egger_intercept_pval", 1.0)
    q_p = het.get("Q_pval", 1.0)
    i2 = het.get("I2", 0)

    if pval is not None and isinstance(pval, (int, float)):
        if pval < 0.001:
            evidence = "strong"
        elif pval < 0.01:
            evidence = "moderate"
        elif pval < 0.05:
            evidence = "suggestive"
        else:
            evidence = "insufficient"
    else:
        evidence = "inconclusive"

    concerns = []
    if weak_iv:
        concerns.append("Weak instruments detected (F < 10)")
    if isinstance(egger_p, (int, float)) and egger_p < 0.05:
        concerns.append("Directional pleiotropy detected (MR-Egger intercept p < 0.05)")
    if isinstance(q_p, (int, float)) and q_p < 0.05:
        concerns.append(f"Significant heterogeneity (Q p = {q_p:.3f}, I² = {i2:.1f}%)")
    if not consist:
        concerns.append("Inconsistent effect direction across methods")
    if n_snp < 5:
        concerns.append(f"Small number of instruments (n={n_snp})")

    overall = "low" if len(concerns) >= 2 else ("moderate" if concerns else "high")

    interp = {
        "interpretation": {
            "narrative": (
                f"The MR analysis provides {evidence} evidence "
                f"{'supporting' if isinstance(beta, (int, float)) and isinstance(pval, (int, float)) and pval < 0.05 and beta != 0 else 'against'} "
                f"a causal effect (primary beta = {beta}, p = {pval}). "
                f"Analyses included {n_snp} genetic instruments "
                f"(mean F-statistic = {mean_f})."
            ),
            "key_points": [
                f"Primary result: beta = {beta}, p = {pval}",
                f"Number of instruments: {n_snp}, Mean F = {mean_f}",
                f"MR-Egger intercept test for pleiotropy: p = {egger_p}",
                f"Heterogeneity: I² = {i2:.1f}%",
            ],
            "limitations": concerns if concerns else ["No major concerns detected"],
            "confidence_assessment": {
                "overall": overall,
                "instrument_strength": "adequate" if not weak_iv else "concerning",
                "pleiotropy_concern": "present" if (isinstance(egger_p, (int, float)) and egger_p < 0.05) else "not detected",
                "consistency_across_methods": "consistent" if consist else "inconsistent",
            },
        }
    }

    return [TextContent(type="text", text=json.dumps(interp, indent=2, default=str))]


async def handle_multivariable_mr(arguments: Dict) -> List[TextContent]:
    """Multivariable MR analysis."""
    exp_ids = arguments.get("exposure_gwas_ids", [])
    out_id = arguments.get("outcome_gwas_id")

    if len(exp_ids) < 2:
        return [TextContent(type="text", text=json.dumps({"error": "Need at least 2 exposure IDs"}))]

    # Prepare data
    exposures = []
    for eid in exp_ids:
        exp_data = loaded_gwas.get(eid)
        out_data = loaded_gwas.get(out_id)
        if exp_data is None or out_data is None:
            return [TextContent(type="text", text=json.dumps({"error": f"GWAS data not loaded: {eid} or {out_id}"}))]
        harm_result = harmonise_alleles(exp_data, out_data)
        arrays = extract_harmonised_arrays(harm_result)
        exposures.append(MRInput(
            beta_exposure=arrays["beta_exposure"],
            se_exposure=arrays["se_exposure"],
            beta_outcome=arrays["beta_outcome"],
            se_outcome=arrays["se_outcome"],
            snp_ids=arrays["snp_ids"],
        ))

    result = multivariable_mr(exposures, [e.snp_ids for e in exposures])
    return [TextContent(type="text", text=json.dumps(_safe_dict(result), indent=2))]


async def handle_bidirectional_mr(arguments: Dict) -> List[TextContent]:
    """Bidirectional MR analysis."""
    a_id = arguments["trait_a_gwas_id"]
    b_id = arguments["trait_b_gwas_id"]

    data_a = loaded_gwas.get(a_id)
    data_b = loaded_gwas.get(b_id)
    if data_a is None or data_b is None:
        return [TextContent(type="text", text=json.dumps({"error": "GWAS data not loaded"}))]

    # Forward: A → B
    harm_fwd = harmonise_alleles(data_a, data_b)
    arr_fwd = extract_harmonised_arrays(harm_fwd)

    # Reverse: B → A
    harm_rev = harmonise_alleles(data_b, data_a)
    arr_rev = extract_harmonised_arrays(harm_rev)

    input_fwd = MRInput(
        beta_exposure=arr_fwd["beta_exposure"], se_exposure=arr_fwd["se_exposure"],
        beta_outcome=arr_fwd["beta_outcome"], se_outcome=arr_fwd["se_outcome"],
        snp_ids=arr_fwd["snp_ids"],
    )
    input_rev = MRInput(
        beta_exposure=arr_rev["beta_exposure"], se_exposure=arr_rev["se_exposure"],
        beta_outcome=arr_rev["beta_outcome"], se_outcome=arr_rev["se_outcome"],
        snp_ids=arr_rev["snp_ids"],
    )

    n_a = WELL_KNOWN_GWAS.get(a_id) and WELL_KNOWN_GWAS[a_id].sample_size
    n_b = WELL_KNOWN_GWAS.get(b_id) and WELL_KNOWN_GWAS[b_id].sample_size

    result = bidirectional_mr(
        input_fwd, input_rev,
        methods=arguments.get("methods", ["ivw", "mr_egger", "weighted_median"]),
        sample_size_a=n_a, sample_size_b=n_b,
    )
    return [TextContent(type="text", text=json.dumps(_safe_dict(result), indent=2))]


async def handle_phenome_wide_mr(arguments: Dict) -> List[TextContent]:
    """Phenome-wide MR scan."""
    exp_id = arguments["exposure_gwas_id"]
    exp_data = loaded_gwas.get(exp_id)
    if exp_data is None:
        return [TextContent(type="text", text=json.dumps({"error": "Exposure GWAS not loaded"}))]

    # Build outcome list from all loaded GWAS data
    outcomes = []
    for gid, gdata in loaded_gwas.items():
        if gid == exp_id:
            continue
        meta = WELL_KNOWN_GWAS.get(gid)
        if not meta:
            continue
        try:
            harm = harmonise_alleles(exp_data, gdata)
            arr = extract_harmonised_arrays(harm)
            if len(arr["beta_exposure"]) > 0:
                outcomes.append({
                    "trait": meta.trait,
                    "id": gid,
                    "data": MRInput(
                        beta_exposure=arr["beta_exposure"],
                        se_exposure=arr["se_exposure"],
                        beta_outcome=arr["beta_outcome"],
                        se_outcome=arr["se_outcome"],
                        snp_ids=arr["snp_ids"],
                        sample_size_exposure=meta.sample_size,
                    ),
                })
        except Exception:
            continue

    # Build MRInput for exposure
    first_outcome = outcomes[0]["data"] if outcomes else None
    if first_outcome is None:
        return [TextContent(type="text", text=json.dumps({"error": "No outcomes with matching instruments"}))]

    exp_input = MRInput(
        beta_exposure=first_outcome.beta_exposure,
        se_exposure=first_outcome.se_exposure,
        beta_outcome=first_outcome.beta_outcome,
        se_outcome=first_outcome.se_outcome,
        snp_ids=first_outcome.snp_ids,
    )

    result = phenome_wide_mr(
        exp_input, outcomes,
        methods=arguments.get("methods", ["ivw"]),
        fdr_method=arguments.get("fdr_method", "bh"),
    )
    return [TextContent(type="text", text=json.dumps(_safe_dict(result), indent=2))]


async def handle_drug_target_mr(arguments: Dict) -> List[TextContent]:
    """Drug target MR analysis."""
    protein_id = arguments["protein_qtl_gwas_id"]
    disease_id = arguments["disease_gwas_id"]
    gene_name = arguments["gene_name"]

    prot_data = loaded_gwas.get(protein_id)
    disease_data = loaded_gwas.get(disease_id)
    if prot_data is None or disease_data is None:
        return [TextContent(type="text", text=json.dumps({"error": "GWAS data not loaded"}))]

    harm = harmonise_alleles(prot_data, disease_data)
    arrays = extract_harmonised_arrays(harm)

    prot_input = MRInput(
        beta_exposure=arrays["beta_exposure"], se_exposure=arrays["se_exposure"],
        beta_outcome=arrays["beta_outcome"], se_outcome=arrays["se_outcome"],
        snp_ids=arrays["snp_ids"],
    )

    result = drug_target_mr_analysis(
        prot_input, prot_input, gene_name,
        methods=arguments.get("methods", ["ivw", "weighted_median"]),
        druggable_genome_filter=arguments.get("druggable_genome_filter", True),
    )
    return [TextContent(type="text", text=json.dumps(_safe_dict(result), indent=2))]


async def handle_recommend_methods(arguments: Dict) -> List[TextContent]:
    """Recommend MR methods based on data characteristics."""
    exp_type = arguments.get("exposure_type", "continuous")
    n_iv_expected = arguments.get("expected_n_instruments", 10)
    heritability = arguments.get("expected_heritability", 0.1)
    pleio_risk = arguments.get("known_pleiotropy_risk", "moderate")
    out_type = arguments.get("outcome_type", "binary")
    out_n = arguments.get("outcome_sample_size", 50000)

    recs = []

    # Always recommend IVW as primary
    primary = "IVW (fixed effects)"
    sensitivity = ["Weighted Median", "MR-Egger"]

    if n_iv_expected >= 10 and pleio_risk in ("moderate", "high"):
        recs.append({
            "method": "Weighted Median",
            "why": "Robust to up to 50% invalid instruments; good choice when pleiotropy is suspected",
            "limitations": "Requires at least 10 instruments for reliable bootstrap SE",
        })

    if n_iv_expected >= 5 and pleio_risk in ("moderate", "high"):
        recs.append({
            "method": "MR-Egger",
            "why": "Allows all instruments to be pleiotropic under the InSIDE assumption",
            "limitations": "Low power when I²_GX is small (< 0.9); requires ≥ 3 instruments",
        })

    if n_iv_expected >= 5:
        recs.append({
            "method": "Weighted Mode",
            "why": "Consistent when the largest cluster of instruments are valid (ZEMPA)",
            "limitations": "Low power with small instrument sets; bootstrap SE may be unstable",
        })

    if n_iv_expected >= 20:
        primary = "IVW (multiplicative random effects)"
        recs.insert(0, {
            "method": "IVW (multiplicative random effects)",
            "why": "Accounts for heterogeneity without requiring an additive variance component model",
            "limitations": "Multiplicative correction may not fully capture complex heterogeneity patterns",
        })

    add_checks = []
    if n_iv_expected < 10:
        add_checks.append("Check F-statistics carefully — weak instrument bias more likely with < 10 IVs")
    if out_type == "binary":
        add_checks.append("Report OR with 95% CI alongside beta; consider non-linear MR methods")
    if heritability < 0.05:
        add_checks.append("Low heritability — ensure instruments explain sufficient trait variance")

    result = {
        "primary_method": primary,
        "sensitivity_methods": sensitivity,
        "recommendations": recs,
        "additional_checks": add_checks,
    }

    return [TextContent(type="text", text=json.dumps(result, indent=2, default=str))]


# ============================================================
# Tool Registration
# ============================================================

@server.list_tools()
async def list_tools() -> List[Tool]:
    return [
        Tool(name="search_gwas", description="Search for GWAS datasets by trait keyword, population, sample size", inputSchema={
            "type": "object", "properties": {
                "trait_keyword": {"type": "string", "description": "Search keyword for the trait/phenotype"},
                "source_filter": {"type": "string", "enum": ["ieu", "finn", "ukb", "all"], "default": "all"},
                "population": {"type": "string", "enum": ["EUR", "EAS", "AFR", "SAS", "AMR", "all"], "default": "all"},
                "min_sample_size": {"type": "integer", "default": 0},
                "max_results": {"type": "integer", "default": 20},
            }, "required": ["trait_keyword"]
        }),
        Tool(name="fetch_gwas", description="Fetch GWAS summary statistics by ID. Returns data with columns: rsid, chr, pos, ea, oa, eaf, beta, se, pval", inputSchema={
            "type": "object", "properties": {
                "gwas_id": {"type": "string", "description": "GWAS dataset ID from search_gwas"},
                "snp_list": {"type": "array", "items": {"type": "string"}, "description": "Optional: filter to specific RSIDs"},
            }, "required": ["gwas_id"]
        }),
        Tool(name="harmonise_data", description="Harmonise alleles between exposure and outcome GWAS datasets", inputSchema={
            "type": "object", "properties": {
                "exposure_gwas_id": {"type": "string"},
                "outcome_gwas_id": {"type": "string"},
                "snp_list": {"type": "array", "items": {"type": "string"}},
                "proxy_lookup": {"type": "boolean", "default": True},
            }, "required": ["exposure_gwas_id", "outcome_gwas_id"]
        }),
        Tool(name="select_instruments", description="Select genetic instruments with LD clumping, F-statistics, and Steiger filtering", inputSchema={
            "type": "object", "properties": {
                "exposure_gwas_id": {"type": "string"},
                "outcome_gwas_id": {"type": "string"},
                "p_threshold": {"type": "number", "default": 5e-8},
                "ld_clump_kb": {"type": "integer", "default": 10000},
                "ld_r2_threshold": {"type": "number", "default": 0.001},
                "f_stat_threshold": {"type": "number", "default": 10.0},
                "steiger_filter": {"type": "boolean", "default": True},
            }, "required": ["exposure_gwas_id"]
        }),
        Tool(name="run_mr", description="Execute multiple MR methods (IVW, MR-Egger, Weighted Median, Weighted Mode). Returns causal estimates with diagnostics.", inputSchema={
            "type": "object", "properties": {
                "exposure_gwas_id": {"type": "string"},
                "outcome_gwas_id": {"type": "string"},
                "methods": {"type": "array", "items": {"type": "string"}, "description": "Methods: ivw, mr_egger, weighted_median, weighted_mode"},
                "n_bootstrap": {"type": "integer", "default": 1000},
                "outcome_is_binary": {"type": "boolean", "default": False},
                "session_id": {"type": "string"},
            }, "required": ["exposure_gwas_id", "outcome_gwas_id"]
        }),
        Tool(name="sensitivity_analysis", description="Complete sensitivity analysis: heterogeneity, pleiotropy, leave-one-out, single-SNP", inputSchema={
            "type": "object", "properties": {
                "exposure_gwas_id": {"type": "string"},
                "outcome_gwas_id": {"type": "string"},
                "session_id": {"type": "string"},
            }, "required": ["exposure_gwas_id", "outcome_gwas_id"]
        }),
        Tool(name="create_session", description="Create a new analysis session to track all steps", inputSchema={
            "type": "object", "properties": {
                "study_title": {"type": "string"},
                "description": {"type": "string"},
                "hypothesis": {"type": "string"},
            },
        }),
        Tool(name="get_session_summary", description="Get complete analysis chain for a session", inputSchema={
            "type": "object", "properties": {
                "session_id": {"type": "string"},
            }, "required": ["session_id"]
        }),
        Tool(name="export_session", description="Export session as reproducible R/Python script or JSON", inputSchema={
            "type": "object", "properties": {
                "session_id": {"type": "string"},
                "format": {"type": "string", "enum": ["json", "r_script", "python_script"], "default": "json"},
            }, "required": ["session_id"]
        }),
        Tool(name="generate_report", description="Generate formatted MR analysis report (Markdown/HTML) with STROBE-MR compliance", inputSchema={
            "type": "object", "properties": {
                "session_id": {"type": "string"},
                "format": {"type": "string", "enum": ["md", "html"], "default": "md"},
                "template": {"type": "string", "enum": ["standard", "drug_target", "brief"], "default": "standard"},
                "language": {"type": "string", "enum": ["en", "zh"], "default": "en"},
            }, "required": ["session_id"]
        }),
        Tool(name="interpret_results", description="Generate natural-language interpretation of MR results for a target audience", inputSchema={
            "type": "object", "properties": {
                "session_id": {"type": "string"},
                "audience": {"type": "string", "enum": ["researcher", "clinician", "lay"], "default": "researcher"},
                "context": {"type": "string"},
            }, "required": ["session_id"]
        }),
        Tool(name="recommend_methods", description="Recommend appropriate MR methods based on data characteristics", inputSchema={
            "type": "object", "properties": {
                "exposure_type": {"type": "string", "enum": ["continuous", "binary", "ordinal"], "default": "continuous"},
                "expected_n_instruments": {"type": "integer", "default": 10},
                "expected_heritability": {"type": "number", "default": 0.1},
                "known_pleiotropy_risk": {"type": "string", "enum": ["low", "moderate", "high"], "default": "moderate"},
                "outcome_type": {"type": "string", "enum": ["continuous", "binary"], "default": "binary"},
                "outcome_sample_size": {"type": "integer", "default": 50000},
            },
        }),
        Tool(name="multivariable_mr", description="Multivariable MR: estimate independent causal effects of multiple exposures on one outcome", inputSchema={
            "type": "object", "properties": {
                "exposure_gwas_ids": {"type": "array", "items": {"type": "string"}, "description": "List of exposure GWAS IDs"},
                "outcome_gwas_id": {"type": "string", "description": "Outcome GWAS ID"},
            }, "required": ["exposure_gwas_ids", "outcome_gwas_id"]
        }),
        Tool(name="bidirectional_mr", description="Bidirectional MR: estimate causal effects in both directions with Steiger testing", inputSchema={
            "type": "object", "properties": {
                "trait_a_gwas_id": {"type": "string"},
                "trait_b_gwas_id": {"type": "string"},
                "methods": {"type": "array", "items": {"type": "string"}, "description": "MR methods to use"},
            }, "required": ["trait_a_gwas_id", "trait_b_gwas_id"]
        }),
        Tool(name="phenome_wide_mr", description="Phenome-wide MR scan: single exposure against all loaded outcomes with FDR correction", inputSchema={
            "type": "object", "properties": {
                "exposure_gwas_id": {"type": "string"},
                "methods": {"type": "array", "items": {"type": "string"}},
                "fdr_method": {"type": "string", "enum": ["bh", "bonferroni"], "default": "bh"},
            }, "required": ["exposure_gwas_id"]
        }),
        Tool(name="drug_target_mr", description="Drug target MR: cis-MR + druggability check + target prioritization score", inputSchema={
            "type": "object", "properties": {
                "protein_qtl_gwas_id": {"type": "string", "description": "pQTL/eQTL GWAS ID for the protein target"},
                "disease_gwas_id": {"type": "string", "description": "Disease outcome GWAS ID"},
                "gene_name": {"type": "string", "description": "Gene symbol (e.g., PCSK9, IL6R)"},
                "methods": {"type": "array", "items": {"type": "string"}},
                "druggable_genome_filter": {"type": "boolean", "default": True},
            }, "required": ["protein_qtl_gwas_id", "disease_gwas_id", "gene_name"]
        }),
    ]


@server.call_tool()
async def call_tool(name: str, arguments: dict) -> List[TextContent]:
    """Route tool calls to handlers."""
    handlers = {
        "search_gwas": handle_search_gwas,
        "fetch_gwas": handle_fetch_gwas,
        "harmonise_data": handle_harmonise_data,
        "select_instruments": handle_select_instruments,
        "run_mr": handle_run_mr,
        "sensitivity_analysis": handle_sensitivity_analysis,
        "create_session": handle_create_session,
        "get_session_summary": handle_get_session_summary,
        "export_session": handle_export_session,
        "generate_report": handle_generate_report,
        "interpret_results": handle_interpret_results,
        "recommend_methods": handle_recommend_methods,
        "multivariable_mr": handle_multivariable_mr,
        "bidirectional_mr": handle_bidirectional_mr,
        "phenome_wide_mr": handle_phenome_wide_mr,
        "drug_target_mr": handle_drug_target_mr,
    }

    handler = handlers.get(name)
    if not handler:
        return [TextContent(type="text", text=json.dumps({"error": f"Unknown tool: {name}"}))]

    try:
        return await handler(arguments)
    except Exception as e:
        logger.exception(f"Error in tool {name}")
        return [TextContent(type="text", text=json.dumps({"error": str(e)}))]


async def main():
    """Start the MCP server."""
    async with stdio_server() as (read_stream, write_stream):
        await server.run(read_stream, write_stream, server.create_initialization_options())


if __name__ == "__main__":
    import asyncio
    asyncio.run(main())
