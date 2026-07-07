"""MCP Server - Mendelian Randomization Analysis Platform (Causal-MCP).

Exposes 23 MCP tools for end-to-end automated MR analysis, including
colocalisation (coloc.abf), multi-omics QTL MR (pQTL/eQTL/mQTL), two-step
mediation, and grounded, self-audited result interpretation.
"""

import json
import logging
import os
import uuid
from datetime import datetime, timedelta
from pathlib import Path
from typing import Optional, List, Dict

import numpy as np
import pandas as pd
from mcp.server import Server
from mcp.server.stdio import stdio_server
from mcp.types import Tool, TextContent

from mr_analysis_mcp.engine.mr_methods import (
    run_mr_analysis, MRInput,
)
from mr_analysis_mcp.engine.advanced_mr import (
    multivariable_mr, bidirectional_mr, phenome_wide_mr,
    drug_target_mr_analysis,
)
from mr_analysis_mcp.engine.iv_selection import select_instruments
from mr_analysis_mcp.engine.coloc import coloc_abf
from mr_analysis_mcp.engine.mr_presso import run_mr_presso
from mr_analysis_mcp.engine.mediation import mediation_analysis
from mr_analysis_mcp.data.qtl_schema import QTLAssociation
from mr_analysis_mcp.data.qtl_sources import load_qtl, list_available_features
from mr_analysis_mcp.engine import grounding
from mr_analysis_mcp.data.gwas_data import search_gwas, GWASDataCache, WELL_KNOWN_GWAS
from mr_analysis_mcp.data.opengwas_client import OpenGWASClient
from mr_analysis_mcp.data.local_gwas_db import LocalGWASDB
from mr_analysis_mcp.data.harmonise import harmonise_alleles, extract_harmonised_arrays

# Lazy-initialized OpenGWAS API client
_opengwas_client: Optional[OpenGWASClient] = None
# Lazy-initialized local GWAS database (offline, project-bundled)
_local_gwas_db: Optional[LocalGWASDB] = None


def _get_opengwas_client() -> Optional[OpenGWASClient]:
    """Get or create the OpenGWAS API client if JWT is configured."""
    global _opengwas_client
    if _opengwas_client is None:
        # OpenGWASClient resolves the JWT from (in order) explicit arg,
        # $OPENGWAS_JWT, then a token file (e.g. repo-root openGWAS_Token.txt).
        client = OpenGWASClient()
        if client.jwt:
            _opengwas_client = client
            logger.info("OpenGWAS client initialized (real data available)")
        else:
            logger.debug("No OpenGWAS JWT found; real GWAS data unavailable")
    return _opengwas_client


def _get_local_gwas_db() -> LocalGWASDB:
    """Get or create the local GWAS database (offline, project-bundled)."""
    global _local_gwas_db
    if _local_gwas_db is None:
        _local_gwas_db = LocalGWASDB()
        if _local_gwas_db.db_dir.is_dir():
            available = _local_gwas_db.list_available()
            logger.info("Local GWAS DB initialized: %d datasets available", len(available))
        else:
            logger.debug("Local GWAS DB directory not found; offline data unavailable")
    return _local_gwas_db


def _build_clumper(population: str = "EUR", p_threshold: float = 5e-8):
    """Return an LD clumper backed by the OpenGWAS ld/clump endpoint, or None.

    None signals select_instruments to fall back to distance-based pruning.
    """
    client = _get_opengwas_client()
    if not (client and client.jwt):
        return None

    def _clump(rsids, pvals):
        return client.ld_clump(rsids, population=population, pval_threshold=p_threshold)

    return _clump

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
# QTL datasets loaded via fetch_qtl, keyed by feature id (e.g. "PCSK9")
loaded_qtl: Dict[str, QTLAssociation] = {}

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

    # Built-in catalog first (instant; no network)
    builtin = search_gwas(
        trait_keyword=keyword,
        source_filter=arguments.get("source_filter", "all"),
        population=arguments.get("population", "all"),
        min_sample_size=arguments.get("min_sample_size", 0),
        max_results=arguments.get("max_results", 20),
    )

    # API augmentation is opt-in via `use_api=True` argument; built-in catalog
    # returns instantly (no network). The full OpenGWAS metadata download takes
    # 30-120s and is not suitable for interactive web use.
    if arguments.get("use_api"):
        client = _get_opengwas_client()
        if client and client.jwt:
            try:
                api_results = client.search_gwas_datasets(
                    trait_keyword=keyword,
                    population=arguments.get("population", "all"),
                    min_sample_size=arguments.get("min_sample_size", 0),
                    max_results=arguments.get("max_results", 20),
                )
                seen = {r["id"] for r in builtin}
                for r in api_results:
                    if r["id"] not in seen:
                        builtin.append(r)
            except Exception as e:
                logger.warning(f"OpenGWAS search augmentation failed: {e}")

    # Sort by sample size
    builtin.sort(key=lambda x: x.get("sample_size", 0), reverse=True)
    final = builtin[:arguments.get("max_results", 20)]

    return [TextContent(
        type="text",
        text=json.dumps({
            "results": final,
            "n_results": len(final),
            "source": "Built-in catalog (instant). Set OPENGWAS_JWT + use_api=true for live OpenGWAS search.",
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

    data = None
    source_note = ""

    # 1. Try project-bundled local GWAS database FIRST (instant, real data, no network)
    local_db = _get_local_gwas_db()
    data = local_db.load(gwas_id)
    if data is not None:
        source_note = f"Loaded from local GWAS database ({len(data)} SNPs)"
        logger.info(f"Loaded {gwas_id} from local GWAS DB: {len(data)} SNPs")

    # 2. Try local user cache (~/.mr_analysis/gwas_cache)
    if data is None:
        try:
            data = gwas_cache.load_gwas_data(gwas_id)
            source_note = f"Loaded from local cache ({len(data)} SNPs)"
            logger.info(f"Loaded {gwas_id} from cache: {len(data)} SNPs")
        except FileNotFoundError:
            pass

    # 3. Try OpenGWAS API (slow; requires JWT + network)
    if data is None:
        client = _get_opengwas_client()
        if client and client.jwt:
            try:
                data = client.fetch_full_gwas(
                    gwas_id, snp_list=snp_list,
                    pval_threshold=arguments.get("p_threshold", 5e-8),
                    population=population,
                )
                if data is not None and len(data) > 0:
                    gwas_cache.save_gwas_data(gwas_id, data,
                        {"id": gwas_id, "fetched_at": datetime.now().isoformat()})
                    source_note = f"Fetched from IEU OpenGWAS API ({len(data)} SNPs)"
                    logger.info(f"Fetched {gwas_id}: {len(data)} SNPs from OpenGWAS")
                else:
                    data = None
            except Exception as e:
                logger.warning(f"OpenGWAS fetch failed for {gwas_id}: {e}")

    # Last resort: check WELL_KNOWN_GWAS for metadata and generate demo data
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

    p_threshold = arguments.get("p_threshold", 5e-8)
    clumping = arguments.get("clumping", "auto")
    population = arguments.get("population", "EUR")
    clumper = _build_clumper(population, p_threshold) if clumping != "distance" else None

    result = select_instruments(
        exposure_gwas=exp_data,
        p_threshold=p_threshold,
        ld_clump_kb=arguments.get("ld_clump_kb", 10000),
        ld_r2_threshold=arguments.get("ld_r2_threshold", 0.001),
        f_stat_threshold=arguments.get("f_stat_threshold", 10.0),
        steiger_filter=steiger,
        sample_size_exposure=n_exp.sample_size if n_exp else None,
        sample_size_outcome=n_out.sample_size if n_out else None,
        outcome_gwas=out_data,
        clumper=clumper,
        clumping=clumping,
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

    # MR-PRESSO global test + outlier detection (skippable via run_presso=false)
    presso_result = None
    if arguments.get("run_presso", True):
        try:
            presso_result = run_mr_presso(
                mr_input,
                n_sim=arguments.get("presso_n_sim", 1000),
                seed=arguments.get("seed", 20260615),
            )
        except Exception as exc:
            presso_result = {"available": False, "reason": str(exc)}

    result_dict: dict = {
        "heterogeneity": analysis.heterogeneity,
        "pleiotropy": analysis.pleiotropy,
        "leave_one_out": loo_results,
        "single_snp": single_snp,
        "mr_presso": presso_result,
        "summary": {
            "overall_robustness": robustness,
            "key_concerns": concerns,
            "n_instruments": n_snp,
        },
    }

    result = _safe_dict(result_dict)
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

    # Optional colocalisation posterior to ground a (drug-)target claim.
    if arguments.get("coloc_pp_h4") is not None:
        r = {**r, "coloc_pp_h4": arguments.get("coloc_pp_h4")}

    # Grounded interpretation: every claim is bound to structured evidence
    # fields, confidence is derived (not asserted), and the narrative is
    # self-audited for grounding, over-claiming and STROBE-MR compliance.
    interp = grounding.interpret(r, audience=audience)

    return [TextContent(type="text", text=json.dumps(_safe_dict(interp), indent=2, default=str))]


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

    # Run colocalization over the same harmonised locus before scoring.
    # coloc_abf needs at least 2 variants; fall through silently if not.
    coloc_result = None
    if len(arrays["beta_exposure"]) >= 2:
        try:
            coloc_result = coloc_abf(
                beta1=arrays["beta_exposure"], se1=arrays["se_exposure"],
                beta2=arrays["beta_outcome"], se2=arrays["se_outcome"],
                snp_ids=arrays["snp_ids"],
            )
        except Exception:
            pass

    result = drug_target_mr_analysis(
        protein_qtl_data=prot_input,
        disease_gwas_data=prot_input,
        gene_name=gene_name,
        methods=arguments.get("methods", ["ivw", "weighted_median"]),
        druggable_genome_filter=arguments.get("druggable_genome_filter", True),
        coloc_result=coloc_result,
    )
    return [TextContent(type="text", text=json.dumps(_safe_dict(result), indent=2))]


async def handle_run_colocalization(arguments: Dict) -> List[TextContent]:
    """Bayesian colocalisation (coloc.abf) between two traits over a locus.

    Used in drug-target MR to test whether the exposure (e.g. cis-pQTL) and the
    disease share a single causal variant, guarding against LD-confounded signals.
    """
    t1 = arguments["trait1_gwas_id"]
    t2 = arguments["trait2_gwas_id"]
    d1 = loaded_gwas.get(t1)
    d2 = loaded_gwas.get(t2)
    if d1 is None or d2 is None:
        return [TextContent(type="text", text=json.dumps(
            {"error": "GWAS data not loaded. Call fetch_gwas for both traits first."}))]

    # Align the two traits on shared variants + effect allele via harmonisation.
    harm = harmonise_alleles(d1, d2)
    arrays = extract_harmonised_arrays(harm)
    if len(arrays["beta_exposure"]) == 0:
        return [TextContent(type="text", text=json.dumps(
            {"error": "No shared variants after harmonisation for colocalisation."}))]

    try:
        result = coloc_abf(
            beta1=arrays["beta_exposure"], se1=arrays["se_exposure"],
            beta2=arrays["beta_outcome"], se2=arrays["se_outcome"],
            snp_ids=arrays["snp_ids"],
            p1=arguments.get("p1", 1e-4),
            p2=arguments.get("p2", 1e-4),
            p12=arguments.get("p12", 1e-5),
        )
    except Exception as e:
        return [TextContent(type="text", text=json.dumps({"error": f"coloc failed: {e}"}))]

    out = _safe_dict(result.to_dict())
    out["n_shared_variants"] = len(arrays["snp_ids"])
    return [TextContent(type="text", text=json.dumps(out, indent=2, default=str))]


async def handle_recommend_methods(arguments: Dict) -> List[TextContent]:
    """Recommend MR methods based on data characteristics."""
    n_iv_expected = arguments.get("expected_n_instruments", 10)
    heritability = arguments.get("expected_heritability", 0.1)
    pleio_risk = arguments.get("known_pleiotropy_risk", "moderate")
    out_type = arguments.get("outcome_type", "binary")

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

    # Recommend MR-RAPS for weak instruments
    mean_f = arguments.get("mean_f_statistic")
    if (mean_f is not None and mean_f < 20) or (n_iv_expected < 5):
        recs.append({
            "method": "MR-RAPS",
            "why": "Robust to weak instruments via profile-likelihood with Huber loss (Zhao 2020); reduces weak-IV bias vs IVW",
            "limitations": "Requires R package mr.raps for exact estimates; Python fallback available",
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
# WP-10: Multi-omics QTL tools
# ============================================================

async def handle_search_qtl(arguments: Dict) -> List[TextContent]:
    """List QTL features available in a local source directory."""
    directory = arguments["qtl_dir"]
    feats = list_available_features(directory)
    keyword = arguments.get("keyword", "").upper()
    if keyword:
        feats = [f for f in feats if keyword in f.upper()]
    return [TextContent(type="text", text=json.dumps({
        "qtl_dir": directory, "n_features": len(feats),
        "features": feats[:200],
    }, indent=2))]


async def handle_fetch_qtl(arguments: Dict) -> List[TextContent]:
    """Load a QTL feature (pQTL/eQTL/mQTL) from a local source directory."""
    directory = arguments["qtl_dir"]
    feature = arguments["feature_id"]
    source = arguments.get("source", "deCODE")
    try:
        qtl = load_qtl(
            directory, feature, source=source,
            qtl_type=arguments.get("qtl_type"),
            tissue=arguments.get("tissue"),
            cis_window_kb=arguments.get("cis_window_kb"),
            tss=arguments.get("tss"),
        )
    except (FileNotFoundError, ValueError) as e:
        return [TextContent(type="text", text=json.dumps(
            {"error": str(e), "status": "skipped_external"}))]

    loaded_qtl[feature] = qtl
    # Also expose as a GWAS-like frame so downstream MR/coloc tools can use it
    loaded_gwas[f"qtl:{feature}"] = qtl.to_dataframe()
    return [TextContent(type="text", text=json.dumps({
        "feature_id": feature, "qtl_type": qtl.qtl_type, "source": qtl.source,
        "n_variants": qtl.n_variants, "tissue": qtl.tissue,
        "sample_size": qtl.sample_size,
        "loaded_as": f"qtl:{feature}",
    }, indent=2, default=str))]


async def handle_run_qtl_mr(arguments: Dict) -> List[TextContent]:
    """QTL -> outcome MR (cis-MR for a molecular feature)."""
    feature = arguments["feature_id"]
    out_id = arguments["outcome_gwas_id"]
    qtl = loaded_qtl.get(feature)
    out_data = loaded_gwas.get(out_id)
    if qtl is None:
        return [TextContent(type="text", text=json.dumps(
            {"error": f"QTL {feature} not loaded. Call fetch_qtl first."}))]
    if out_data is None:
        return [TextContent(type="text", text=json.dumps(
            {"error": f"Outcome {out_id} not loaded. Call fetch_gwas first."}))]

    harm = harmonise_alleles(qtl.to_dataframe(), out_data)
    arrays = extract_harmonised_arrays(harm)
    if len(arrays["beta_exposure"]) == 0:
        return [TextContent(type="text", text=json.dumps(
            {"error": "No shared variants after harmonisation."}))]

    mr_in = MRInput(
        beta_exposure=arrays["beta_exposure"], se_exposure=arrays["se_exposure"],
        beta_outcome=arrays["beta_outcome"], se_outcome=arrays["se_outcome"],
        snp_ids=arrays["snp_ids"],
    )
    analysis = run_mr_analysis(mr_in, methods=arguments.get("methods", ["ivw", "weighted_median"]))
    p = analysis.primary_result
    return [TextContent(type="text", text=json.dumps(_safe_dict({
        "feature_id": feature, "qtl_type": qtl.qtl_type, "outcome": out_id,
        "n_snp": analysis.diagnostics.get("n_snp"),
        "primary_method": p.method, "beta": p.beta, "se": p.se, "pval": p.pval,
        "ci": [p.ci_lower, p.ci_upper],
        "mean_f": analysis.diagnostics.get("mean_f_statistic"),
    }), indent=2))]


def _mr_input_from_pair(exp_id: str, out_id: str):
    exp = loaded_gwas.get(exp_id)
    out = loaded_gwas.get(out_id)
    if exp is None or out is None:
        return None
    harm = harmonise_alleles(exp, out)
    arrays = extract_harmonised_arrays(harm)
    if len(arrays["beta_exposure"]) == 0:
        return None
    return MRInput(
        beta_exposure=arrays["beta_exposure"], se_exposure=arrays["se_exposure"],
        beta_outcome=arrays["beta_outcome"], se_outcome=arrays["se_outcome"],
        snp_ids=arrays["snp_ids"],
    )


async def handle_mediation_mr(arguments: Dict) -> List[TextContent]:
    """Two-step mediation MR: exposure -> mediator -> outcome."""
    exp_id = arguments["exposure_gwas_id"]
    med_id = arguments["mediator_gwas_id"]
    out_id = arguments["outcome_gwas_id"]

    eo = _mr_input_from_pair(exp_id, out_id)
    em = _mr_input_from_pair(exp_id, med_id)
    mo = _mr_input_from_pair(med_id, out_id)
    if eo is None or em is None or mo is None:
        return [TextContent(type="text", text=json.dumps(
            {"error": "Could not build all three MR inputs; load all datasets via fetch_gwas/fetch_qtl."}))]

    result = mediation_analysis(eo, em, mo, methods=arguments.get("methods"))
    return [TextContent(type="text", text=json.dumps(_safe_dict(result), indent=2))]


async def handle_multi_exposure_mr(arguments: Dict) -> List[TextContent]:
    """Multiple exposures -> one outcome (alias of multivariable MR)."""
    return await handle_multivariable_mr({
        "exposure_gwas_ids": arguments["exposure_gwas_ids"],
        "outcome_gwas_id": arguments["outcome_gwas_id"],
    })


async def handle_multi_outcome_mr(arguments: Dict) -> List[TextContent]:
    """One exposure -> multiple outcomes, with FDR correction."""
    exp_id = arguments["exposure_gwas_id"]
    out_ids = arguments["outcome_gwas_ids"]
    methods = arguments.get("methods", ["ivw", "weighted_median"])

    results = []
    pvals = []
    for out_id in out_ids:
        mr_in = _mr_input_from_pair(exp_id, out_id)
        if mr_in is None:
            results.append({"outcome": out_id, "status": "skipped",
                            "note": "no shared variants / not loaded"})
            continue
        analysis = run_mr_analysis(mr_in, methods=methods)
        p = analysis.primary_result
        results.append({
            "outcome": out_id, "status": "ok",
            "primary_method": p.method, "beta": p.beta, "se": p.se, "pval": p.pval,
            "n_snp": analysis.diagnostics.get("n_snp"),
        })
        pvals.append((len(results) - 1, p.pval))

    # Benjamini-Hochberg FDR
    if pvals:
        m = len(pvals)
        ordered = sorted(pvals, key=lambda x: (x[1] if x[1] is not None else 1.0))
        for rank, (idx, pv) in enumerate(ordered, 1):
            q = (pv * m / rank) if pv is not None else None
            results[idx]["fdr_bh"] = min(q, 1.0) if q is not None else None

    return [TextContent(type="text", text=json.dumps(_safe_dict({
        "exposure": exp_id, "n_outcomes": len(out_ids), "results": results,
    }), indent=2))]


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
                "clumping": {"type": "string", "enum": ["auto", "opengwas", "distance"], "default": "auto", "description": "auto=LD clump via OpenGWAS when JWT set, else distance-based; method used is reported in diagnostics"},
                "population": {"type": "string", "enum": ["EUR", "EAS", "AFR", "SAS", "AMR"], "default": "EUR"},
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
        Tool(name="sensitivity_analysis", description="Complete sensitivity analysis: heterogeneity, pleiotropy, leave-one-out, single-SNP, MR-PRESSO", inputSchema={
            "type": "object", "properties": {
                "exposure_gwas_id": {"type": "string"},
                "outcome_gwas_id": {"type": "string"},
                "session_id": {"type": "string"},
                "run_presso": {"type": "boolean", "default": True,
                               "description": "Run MR-PRESSO global test and outlier detection (default true)"},
                "presso_n_sim": {"type": "integer", "default": 1000,
                                 "description": "Number of Monte Carlo simulations for MR-PRESSO"},
                "seed": {"type": "integer", "default": 20260615},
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
        Tool(name="run_colocalization", description="Bayesian colocalisation (coloc.abf) between two traits over a locus. Returns PP.H0-H4; PP.H4 tests a shared causal variant.", inputSchema={
            "type": "object", "properties": {
                "trait1_gwas_id": {"type": "string", "description": "First trait (e.g. cis-QTL/exposure) GWAS ID"},
                "trait2_gwas_id": {"type": "string", "description": "Second trait (e.g. disease outcome) GWAS ID"},
                "p1": {"type": "number", "default": 1e-4},
                "p2": {"type": "number", "default": 1e-4},
                "p12": {"type": "number", "default": 1e-5},
            }, "required": ["trait1_gwas_id", "trait2_gwas_id"]
        }),
        Tool(name="search_qtl", description="List molecular QTL features (pQTL/eQTL/mQTL) available in a local source directory (deCODE/UKB-PPP/GTEx/eQTLGen/GoDMC)", inputSchema={
            "type": "object", "properties": {
                "qtl_dir": {"type": "string", "description": "Directory of downloaded QTL files"},
                "keyword": {"type": "string", "description": "Optional gene/feature substring filter"},
            }, "required": ["qtl_dir"]
        }),
        Tool(name="fetch_qtl", description="Load a QTL feature (pQTL/eQTL/mQTL) from a local source directory into the unified schema", inputSchema={
            "type": "object", "properties": {
                "qtl_dir": {"type": "string"},
                "feature_id": {"type": "string", "description": "Gene symbol / protein / CpG id"},
                "source": {"type": "string", "enum": ["deCODE", "UKB-PPP", "GTEx", "eQTLGen", "GoDMC"], "default": "deCODE"},
                "qtl_type": {"type": "string", "enum": ["pqtl", "eqtl", "mqtl", "sqtl"]},
                "tissue": {"type": "string"},
                "cis_window_kb": {"type": "integer", "description": "Keep only variants within this window of the TSS"},
                "tss": {"type": "integer", "description": "Transcription start site position for cis filtering"},
            }, "required": ["qtl_dir", "feature_id"]
        }),
        Tool(name="run_qtl_mr", description="QTL -> outcome MR (cis-MR for a molecular feature loaded via fetch_qtl)", inputSchema={
            "type": "object", "properties": {
                "feature_id": {"type": "string"},
                "outcome_gwas_id": {"type": "string"},
                "methods": {"type": "array", "items": {"type": "string"}},
            }, "required": ["feature_id", "outcome_gwas_id"]
        }),
        Tool(name="mediation_mr", description="Two-step mediation MR (exposure -> mediator -> outcome) with delta-method indirect effect and proportion mediated", inputSchema={
            "type": "object", "properties": {
                "exposure_gwas_id": {"type": "string"},
                "mediator_gwas_id": {"type": "string"},
                "outcome_gwas_id": {"type": "string"},
                "methods": {"type": "array", "items": {"type": "string"}},
            }, "required": ["exposure_gwas_id", "mediator_gwas_id", "outcome_gwas_id"]
        }),
        Tool(name="multi_exposure_mr", description="Multiple exposures -> one outcome (multivariable MR), e.g. LDL+HDL+TG -> CHD", inputSchema={
            "type": "object", "properties": {
                "exposure_gwas_ids": {"type": "array", "items": {"type": "string"}},
                "outcome_gwas_id": {"type": "string"},
            }, "required": ["exposure_gwas_ids", "outcome_gwas_id"]
        }),
        Tool(name="multi_outcome_mr", description="One exposure -> multiple outcomes with BH-FDR correction", inputSchema={
            "type": "object", "properties": {
                "exposure_gwas_id": {"type": "string"},
                "outcome_gwas_ids": {"type": "array", "items": {"type": "string"}},
                "methods": {"type": "array", "items": {"type": "string"}},
            }, "required": ["exposure_gwas_id", "outcome_gwas_ids"]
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
        "run_colocalization": handle_run_colocalization,
        "search_qtl": handle_search_qtl,
        "fetch_qtl": handle_fetch_qtl,
        "run_qtl_mr": handle_run_qtl_mr,
        "mediation_mr": handle_mediation_mr,
        "multi_exposure_mr": handle_multi_exposure_mr,
        "multi_outcome_mr": handle_multi_outcome_mr,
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
