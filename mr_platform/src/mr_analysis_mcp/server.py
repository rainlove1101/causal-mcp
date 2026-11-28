"""MCP Server - Mendelian Randomization Analysis Platform (Causal-MCP).

Exposes 24 MCP tools for end-to-end automated MR analysis, including
colocalisation (coloc.abf), multi-omics QTL MR (pQTL/eQTL/mQTL), two-step
mediation, and grounded, self-audited result interpretation.
"""

import json
import hashlib
import time
import logging
import math
import os
import uuid
from copy import deepcopy
from contextlib import contextmanager
from contextvars import ContextVar
from datetime import datetime, timedelta
from pathlib import Path
from typing import Optional, List, Dict

import numpy as np
import pandas as pd
from scipy.stats import norm
from mcp.server import Server
from mcp.server.stdio import stdio_server
from mcp.types import Tool, TextContent, CallToolResult, CallToolRequest, ServerResult, ErrorData, INVALID_PARAMS
from mcp.shared.exceptions import McpError
from jsonschema import validate, ValidationError
from mr_analysis_mcp.protocol_support import digest, redact, write_record, import_summary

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
from mr_analysis_mcp.engine.reporting import select_analysis, render_report
from mr_analysis_mcp.engine.analysis_evidence import compose_evidence
from mr_analysis_mcp.data.gwas_data import search_gwas, GWASDataCache, WELL_KNOWN_GWAS
from mr_analysis_mcp.data.opengwas_client import OpenGWASClient
from mr_analysis_mcp.data.local_gwas_db import LocalGWASDB
from mr_analysis_mcp.data.harmonise import harmonise_alleles, extract_harmonised_arrays

# Lazy-initialized OpenGWAS API client
_opengwas_client: Optional[OpenGWASClient] = None
# The HTTP bridge sets this for the lifetime of one request.  It deliberately
# never enters the session store, disk cache metadata, or process environment.
_request_opengwas_jwt: ContextVar[str] = ContextVar("request_opengwas_jwt", default="")
# Lazy-initialized local GWAS database (offline, project-bundled)
_local_gwas_db: Optional[LocalGWASDB] = None


@contextmanager
def opengwas_jwt_context(jwt: str):
    """Make a user-provided OpenGWAS JWT available during one HTTP request."""
    token = _request_opengwas_jwt.set(jwt.strip())
    try:
        yield
    finally:
        _request_opengwas_jwt.reset(token)


def _get_opengwas_client() -> Optional[OpenGWASClient]:
    """Get an OpenGWAS client for the token supplied with this request.

    The deployed web service does not read a server-wide token. This prevents
    one user's API entitlement from being shared with other users.
    """
    global _opengwas_client
    request_jwt = _request_opengwas_jwt.get()
    if request_jwt:
        return OpenGWASClient(jwt=request_jwt)

    # Preserve the original stdio MCP behaviour for local integrations only.
    if os.environ.get("CAUSAL_MCP_ALLOW_SERVER_TOKEN") != "1":
        return None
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


def _build_clumper(population: str = "EUR", p_threshold: float = 5e-8,
                   clump_kb: int = 10000, clump_r2: float = 0.001):
    """Return an LD clumper backed by the OpenGWAS ld/clump endpoint, or None.

    None signals select_instruments to fall back to distance-based pruning.
    """
    client = _get_opengwas_client()
    if not (client and client.jwt):
        return None

    def _clump(rsids, pvals):
        return client.ld_clump(rsids, population=population, pval_threshold=p_threshold,
                               pvals=pvals, clump_kb=clump_kb, clump_r2=clump_r2)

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
    """Convert numpy/pandas types and non-finite floats to JSON-safe values."""
    if isinstance(obj, dict):
        return {k: _safe_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_safe_json(item) for item in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        val = float(obj)
        return val if math.isfinite(val) else None
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, np.ndarray):
        return _safe_json(obj.tolist())
    if isinstance(obj, pd.Timestamp):
        return obj.isoformat()
    if pd.isna(obj) and obj is not None:
        return None
    return obj


def _safe_dict(d: Dict) -> Dict:
    """Recursively sanitize a dict for JSON serialization."""
    return _safe_json(d)


def _normalise_gwas_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Normalize common GWAS column aliases to the platform convention."""
    rename_map = {}
    if "p" in df.columns and "pval" not in df.columns:
        rename_map["p"] = "pval"
    if "position" in df.columns and "pos" not in df.columns:
        rename_map["position"] = "pos"
    if "b" in df.columns and "beta" not in df.columns:
        rename_map["b"] = "beta"
    return df.rename(columns=rename_map) if rename_map else df


def _get_session(session_id: str) -> Dict:
    """Get or raise for a session."""
    if session_id not in sessions:
        # Try loading from disk
        session_path = Path(SESSION_DIR) / f"{session_id}.json"
        if session_path.exists():
            with open(session_path, encoding="utf-8") as f:
                sessions[session_id] = json.load(f)
        else:
            raise ValueError(f"Session not found: {session_id}")
    return sessions[session_id]


def _save_session(session_id: str):
    """Persist session to disk."""
    Path(SESSION_DIR).mkdir(parents=True, exist_ok=True)
    session_path = Path(SESSION_DIR) / f"{session_id}.json"
    with open(session_path, 'w', encoding='utf-8') as f:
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

    Explicit live requests fail rather than substituting an archived table.
    Offline tables and query caches remain separate sources.
    """
    gwas_id = arguments["gwas_id"]
    snp_list = arguments.get("snp_list")
    population = arguments.get("population", "EUR")
    if snp_list is not None:
        if not snp_list:
            raise ValueError('An explicit SNP list must not be empty')
        snp_list = list(dict.fromkeys(snp_list))
    requested_query = {
        'kind': 'requested-associations' if snp_list is not None else 'top-hits',
        'dataset_id': gwas_id, 'population': population, 'proxies': False,
    }
    if snp_list is not None:
        requested_query['requested_snps'] = sorted(snp_list)
    else:
        requested_query['p_threshold'] = arguments.get('p_threshold', 5e-8)
    # The legacy dataset-only cache is not a query cache. New API results are
    # isolated by the complete request, including discovery parameters.
    query_cache_id = 'fetch-query-v3:' + json.dumps(requested_query, sort_keys=True)

    data = None
    source_note = ""
    retrieval_kind = None
    from .data.source_metadata import with_source_metadata, declared_data_mode, is_synthetic_mode

    # A user-supplied token explicitly asks for live data. Otherwise the
    # bundled database remains the fast, offline-first default.
    client = _get_opengwas_client()
    live_requested = bool(arguments.get('use_api') or _request_opengwas_jwt.get())
    prefer_api = bool(client and client.jwt and live_requested)
    if live_requested and not prefer_api:
        raise ValueError('Live OpenGWAS data requested but no credential is available; no local/cache substitution was made.')

    if prefer_api:
        try:
            data = client.fetch_full_gwas(
                gwas_id, snp_list=snp_list,
                pval_threshold=arguments.get("p_threshold", 5e-8),
                population=population,
            )
            if data is not None and len(data) > 0:
                source_note = f"Fetched from IEU OpenGWAS API ({len(data)} SNPs)"
                retrieval_kind = 'opengwas-client'
            else:
                raise ValueError('No requested OpenGWAS associations returned')
        except Exception as exc:
            raise ValueError('Requested OpenGWAS acquisition failed; no local/cache substitution was made.') from exc

    # 1. Explicit offline tables can be used only when live data was not requested.
    if data is None:
        data = _get_local_gwas_db().load(gwas_id)
    if data is not None and not source_note:
        source_note = f"Loaded from local GWAS database ({len(data)} SNPs)"
        retrieval_kind = 'local-database'
        logger.info(f"Loaded {gwas_id} from local GWAS DB: {len(data)} SNPs")

    # 2. API query caches must match the whole request. A legacy, dataset-only
    # table is retained solely as an offline unqueried input; it cannot answer
    # an explicit SNP/threshold/population request or impersonate an API result.
    if data is None:
        try:
            data = gwas_cache.load_gwas_data(query_cache_id)
            if data.attrs.get('fetch_request') != requested_query:
                raise ValueError('Cached request identity does not match the complete query')
            source_note = f"Loaded from local cache ({len(data)} SNPs)"
            retrieval_kind = 'local-cache'
        except FileNotFoundError:
            pass
        if data is None and snp_list is None and not any(k in arguments for k in ('p_threshold', 'population')):
            try:
                legacy = gwas_cache.load_gwas_data(gwas_id)
                if not legacy.attrs.get('retrieval_query') and legacy.attrs.get('retrieval', {}).get('kind') != 'opengwas-client':
                    data = legacy
                    source_note = f"Loaded archived local table ({len(data)} SNPs); query coverage is unverified"
                    retrieval_kind = 'local-cache'
            except FileNotFoundError:
                pass

    # 3. Try OpenGWAS API (slow; requires JWT + network)
    if data is None:
        if client and client.jwt:
            try:
                data = client.fetch_full_gwas(
                    gwas_id, snp_list=snp_list,
                    pval_threshold=arguments.get("p_threshold", 5e-8),
                    population=population,
                )
                if data is not None and len(data) > 0:
                    source_note = f"Fetched from IEU OpenGWAS API ({len(data)} SNPs)"
                    retrieval_kind = 'opengwas-client'
                    logger.info(f"Fetched {gwas_id}: {len(data)} SNPs from OpenGWAS")
                else:
                    data = None
            except Exception as exc:
                if snp_list is not None:
                    raise ValueError('Requested OpenGWAS associations unavailable; no local/cache substitution was made.') from exc
                logger.warning("OpenGWAS fetch failed for %s: %s", gwas_id, exc)

    # Last resort: check WELL_KNOWN_GWAS for metadata and generate demo data
    if data is None and not arguments.get("allow_demo", False):
        raise ValueError("Real summary statistics unavailable. Import a local association file or configure OpenGWAS. Synthetic data require allow_demo=true.")
    if data is None:
        meta = WELL_KNOWN_GWAS.get(gwas_id)
        if meta:
            data = _generate_demo_gwas_data(gwas_id, meta, snp_list)
            source_note = f"Using demo data ({len(data)} SNPs). Set OPENGWAS_JWT to fetch real data."
            retrieval_kind = 'generated-demo'
        else:
            return [TextContent(
                type="text",
                text=json.dumps({
                    "error": f"GWAS not found: {gwas_id}. Use search_gwas to find available datasets.",
                    "hint": "Set OPENGWAS_JWT environment variable to access the IEU OpenGWAS database.",
                })
            )]

    data = with_source_metadata(_normalise_gwas_columns(data))
    if snp_list is not None:
        if retrieval_kind == 'local-database':
            previous_query = data.attrs.get('retrieval_query', {})
            previous_kind = str(previous_query.get('kind', previous_query.get('query_mode', ''))).replace('_', '-').lower()
            scope = data.attrs['provenance'].get('association_scope')
            if scope != 'unfiltered-associations' or previous_kind in {'top-hits', 'tophits'}:
                raise ValueError('Requested SNPs require a declared unfiltered local association table; top-hit or unknown-coverage tables cannot substitute for the request.')
        if 'rsid' not in data:
            raise ValueError('Requested association table has no variant identifiers')
        data = data[data['rsid'].isin(snp_list)].drop_duplicates('rsid').copy()
        if data.empty:
            raise ValueError('No requested SNPs are present in the chosen association source')
        returned = set(data['rsid'].astype(str))
        data.attrs['retrieval_query'] = dict(requested_query,
            requested_snps=snp_list,
            snp_status={s: 'retrieved' if s in returned else 'not_returned' for s in snp_list},
            outcome_pvalue_filter_applied=False)
    elif retrieval_kind == 'opengwas-client':
        data.attrs['retrieval_query'] = deepcopy(requested_query)
    elif 'p_threshold' in arguments:
        if 'pval' not in data:
            raise ValueError('An explicit discovery P threshold requires association P values')
        data = data[data['pval'] < arguments['p_threshold']].copy()
        if data.empty:
            raise ValueError('No associations pass the explicit discovery threshold')
        data.attrs['retrieval_query'] = deepcopy(requested_query)
    provenance = data.attrs['provenance']
    if retrieval_kind == 'generated-demo':
        provenance['data_mode'] = 'synthetic-demo'
    elif retrieval_kind == 'opengwas-client':
        provenance.setdefault('data_mode', 'api-response-origin-unverified')
        provenance.setdefault('source_url', 'https://api.opengwas.io/api/')
    mode = declared_data_mode(data)
    if is_synthetic_mode(mode) and not arguments.get('allow_demo', False):
        raise ValueError('Declared synthetic/demo input requires allow_demo=true, including cached and local tables.')
    provenance['data_mode'] = mode
    provenance.setdefault('dataset_id', gwas_id)
    data.attrs['retrieval'] = {'kind': retrieval_kind, 'description': source_note,
                               'requested_dataset_id': gwas_id,
                               'query': deepcopy(data.attrs.get('retrieval_query', {})),
                               'identity_certified': False}
    if retrieval_kind == 'opengwas-client':
        data.attrs['fetch_request'] = deepcopy(requested_query)
        gwas_cache.save_gwas_data(query_cache_id, data, {})
    loaded_gwas[gwas_id] = data

    return [TextContent(
        type="text",
        text=json.dumps({
            "id": gwas_id,
            "n_snp_total": len(data),
            "data_sample": data.head(5).to_dict(orient="records"),
            "columns": list(data.columns),
            "source": source_note,
            "data_mode": data.attrs["provenance"]["data_mode"],
            "provenance": deepcopy(data.attrs['provenance']),
            "retrieval": deepcopy(data.attrs['retrieval']),
            "warnings": (["Source origin is unknown; local availability does not establish real-data identity."]
                         if mode == 'unknown' else []),
            "cache_stats": gwas_cache.cache_stats() if hasattr(gwas_cache, 'cache_stats') else None,
        }, indent=2, default=str)
    )]


def _generate_demo_gwas_data(gwas_id: str, meta, snp_list=None) -> pd.DataFrame:
    """Generate synthetic demo GWAS data."""
    rng = np.random.default_rng(int.from_bytes(hashlib.sha256(gwas_id.encode()).digest()[:4], "big"))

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

    _check_declared_builds(exp_data,out_data)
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

    steiger = arguments.get("steiger_filter", False)
    out_id = arguments.get("outcome_gwas_id")
    out_data = loaded_gwas.get(out_id) if out_id else None
    if out_data is not None:_check_declared_builds(exp_data,out_data)
    n_exp = WELL_KNOWN_GWAS.get(exp_id, None)
    n_out = WELL_KNOWN_GWAS.get(out_id, None) if out_id else None

    p_threshold = arguments.get("p_threshold", 5e-8)
    clumping = arguments.get("clumping", "auto")
    population = arguments.get("population", "EUR")
    if clumping == "local_reference":
        from mr_analysis_mcp.data.local_ld import LocalLDClumper
        if not arguments.get("ld_reference_path"):
            raise ValueError("local_reference clumping requires ld_reference_path")
        clumper = LocalLDClumper(arguments["ld_reference_path"], exp_data, population,
                                arguments.get("ld_clump_kb",10000),arguments.get("ld_r2_threshold",.001))
    else:
        clumper = _build_clumper(population, p_threshold,
                            arguments.get("ld_clump_kb", 10000),
                            arguments.get("ld_r2_threshold", .001)) if clumping != "distance" else None

    result = select_instruments(
        exposure_gwas=exp_data,
        p_threshold=p_threshold,
        ld_clump_kb=arguments.get("ld_clump_kb", 10000),
        ld_r2_threshold=arguments.get("ld_r2_threshold", 0.001),
        f_stat_threshold=arguments.get("f_stat_threshold", 10.0),
        steiger_filter=steiger,
        sample_size_exposure=arguments.get("sample_size_exposure") or (n_exp.sample_size if n_exp else exp_data.attrs.get("sample_size")),
        sample_size_outcome=arguments.get("sample_size_outcome") or (n_out.sample_size if n_out else (out_data.attrs.get("sample_size") if out_data is not None else None)),
        outcome_gwas=out_data,
        clumper=clumper,
        clumping=clumping,
    )

    if clumping == "local_reference":
        result["diagnostic"]["local_ld_reference"] = clumper.diagnostics

    selection_id = "selection_" + uuid.uuid4().hex
    result["selection_id"] = selection_id
    result["selection_persisted"] = bool(arguments.get("session_id"))
    if arguments.get("session_id"):
        session = _get_session(arguments["session_id"])
        session.setdefault("instrument_selections", {})[selection_id] = {"selection_id":selection_id,"arguments":dict(arguments),
            "data_fingerprints":{exp_id:_selection_fingerprint(exp_data),
                **({out_id:_selection_fingerprint(out_data)} if result["diagnostic"].get("steiger_applied") and out_data is not None else {})},
            "selected_snps":[i["rsid"] for i in result["instruments"]],"diagnostic":result["diagnostic"]}
        _save_session(arguments["session_id"])
    return [TextContent(type="text", text=json.dumps(_safe_dict(result), indent=2))]


def _selection_fingerprint(frame):
    return digest({"table_sha256":hashlib.sha256(frame.to_csv(index=False).encode()).hexdigest(),
                   "metadata":frame.attrs})


def _resolve_selection(arguments, session):
    selection_id = arguments.get("selection_id")
    if selection_id is None:
        return None
    record = (session or {}).get("instrument_selections",{}).get(selection_id)
    if record is None or record.get("selection_id") != selection_id:
        raise ValueError("Unknown or legacy selection_id; select instruments in this session")
    if record["arguments"]["exposure_gwas_id"] != arguments["exposure_gwas_id"]:
        raise ValueError("selection_id belongs to a different exposure")
    if record.get("diagnostic",{}).get("steiger_applied"):
        raise ValueError("Saved selection used the withdrawn Steiger approximation; repeat selection with the current release")
    for key,fingerprint in record["data_fingerprints"].items():
        if key not in loaded_gwas or _selection_fingerprint(loaded_gwas[key]) != fingerprint:
            raise ValueError("Selection input fingerprint changed; repeat selection")
    requested = arguments.get("instrument_snps")
    if not requested or not set(requested).issubset(record["selected_snps"]):
        raise ValueError("instrument_snps must be an explicit subset of this selection_id")
    return record


def _check_declared_builds(frame1, frame2):
    def declared(frame):
        direct=frame.attrs.get('genome_build');source=frame.attrs.get('provenance',{}).get('genome_build')
        if direct and source and direct!=source:
            raise ValueError('Conflicting genome build declarations in one input')
        return source or direct
    a=declared(frame1);b=declared(frame2)
    if a and b and a != b:
        raise ValueError("Declared genome builds differ; perform upstream coordinate harmonization")


def _resolve_pair_instruments(exp_id, out_id, arguments):
    """Resolve an explicit set/reference; never infer instruments from dense rows."""
    exp=loaded_gwas.get(exp_id);out=loaded_gwas.get(out_id)
    if exp is None or out is None:
        raise ValueError('Both association datasets must be loaded')
    _check_declared_builds(exp,out)
    session=_get_session(arguments['session_id']) if arguments.get('session_id') else None
    selection_id=arguments.get('selection_id');requested=arguments.get('instrument_snps')
    if not selection_id and session and any(r.get('arguments',{}).get('exposure_gwas_id')==exp_id for r in session.get('instrument_selections',{}).values()):
        raise ValueError('This session has a saved selection for the exposure; reference its selection_id explicitly rather than overriding it with a dense or unlinked set')
    if selection_id and requested is None:
        record=(session or {}).get('instrument_selections',{}).get(selection_id)
        requested=record.get('selected_snps') if record else None
    if not isinstance(requested,list) or not requested:
        raise ValueError('Explicit nonempty instrument_snps or a nonempty persisted selection_id is required; dense inputs are never automatically instruments')
    if any(not isinstance(s,str) or not s for s in requested) or len(set(requested))!=len(requested):
        raise ValueError('Instrument identifiers must be nonempty unique strings')
    if not set(requested).issubset(set(exp.rsid.astype(str))):
        raise ValueError('Requested instruments are missing from the exposure input')
    record=_resolve_selection(dict(arguments,exposure_gwas_id=exp_id,outcome_gwas_id=out_id,instrument_snps=requested),session)
    return exp[exp.rsid.isin(requested)].copy(),record,list(requested)


def _pair_evidence(exp_id,out_id,requested,used,selection):
    return {'exposure_gwas_id':exp_id,'outcome_gwas_id':out_id,'requested_snps':list(requested),'used_snps':list(used),
       'selection':deepcopy(selection),'selection_status':'linked_by_id_and_fingerprint' if selection else 'explicit_preselected_without_server_selection_link',
       'data_fingerprints':{key:_selection_fingerprint(loaded_gwas[key]) for key in [exp_id,out_id]},
       'data_provenance':{key:deepcopy(loaded_gwas[key].attrs) for key in [exp_id,out_id]}}


async def handle_run_mr(arguments: Dict) -> List[TextContent]:
    """Execute multiple MR methods."""
    exp_id = arguments["exposure_gwas_id"]
    out_id = arguments["outcome_gwas_id"]

    exp_data = loaded_gwas.get(exp_id)
    out_data = loaded_gwas.get(out_id)

    if exp_data is None or out_data is None:
        return [TextContent(type="text", text=json.dumps({"error": "GWAS data not loaded"}))]

    session_before = _get_session(arguments["session_id"]) if arguments.get("session_id") else None
    exp_data,selection,requested = _resolve_pair_instruments(exp_id,out_id,arguments)
    harm_result = harmonise_alleles(exp_data, out_data)
    arrays = extract_harmonised_arrays(harm_result)
    if selection is not None:
        _resolve_selection(dict(arguments,instrument_snps=requested), session_before)
        if not set(arrays["snp_ids"]).issubset(selection["selected_snps"]):
            raise ValueError("Used instruments do not belong to the referenced selection")

    if len(arrays["beta_exposure"]) == 0:
        return [TextContent(type="text", text=json.dumps({
            "error": (
                "No SNPs survived harmonisation. The local exposure and outcome files "
                "have no overlapping usable SNPs. Fetch or import the required outcome "
                "associations explicitly, then revalidate inputs and selections."
            ),
            "harmonisation": {
                "n_original": harm_result["n_original"],
                "n_removed": harm_result["n_removed"],
                "hint": "No automatic fetch or loaded-table replacement occurs during estimation.",
            }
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
        seed=arguments.get("seed", 20260615),
    )

    if analysis.primary_result is None or not np.isfinite(analysis.primary_result.beta):
        raise ValueError("No valid primary MR estimate")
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
            stored = session.setdefault("mr_results", {})
            next_index = max((int(k[3:]) for k in stored if k.startswith("mr_") and k[3:].isdigit()), default=-1) + 1
            analysis_id = f"mr_{next_index}"
            stored[analysis_id] = result_dict
            session["latest_analysis_id"] = analysis_id
            session.setdefault("analysis_contexts", {})[analysis_id] = {
                "exposure_gwas_id": exp_id, "outcome_gwas_id": out_id,
                "used_snps": arrays["snp_ids"], "arguments": dict(arguments),
                "requested_snps":requested,
                "data_fingerprints": {key:_selection_fingerprint(loaded_gwas[key]) for key in [exp_id,out_id]},
                "data_provenance": {key:deepcopy(loaded_gwas[key].attrs) for key in [exp_id,out_id]},
                "used_variant_coordinates": [{"rsid":row["rsid"],"chromosome":row.get("chr"),"position":row.get("pos",row.get("position"))} for row in exp_data.to_dict("records") if row["rsid"] in arrays["snp_ids"]],
                "selection": selection,
                "selection_status": "linked_by_id_and_fingerprint" if selection is not None else "preselected_without_linked_server_selection",
                "harmonisation": {k:v for k,v in harm_result.items() if k != "harmonised_snps"},
                "coloc_result_ids": [],
            }
            _save_session(session_id)
        except ValueError:
            pass

    return [TextContent(type="text", text=json.dumps(_safe_dict(result_dict), indent=2))]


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

    exp_data,selection,requested = _resolve_pair_instruments(exp_id,out_id,arguments)
    harm_result = harmonise_alleles(exp_data, out_data)
    arrays = extract_harmonised_arrays(harm_result)
    if selection:
        _resolve_pair_instruments(exp_id,out_id,dict(arguments,instrument_snps=requested))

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
            "pval": float(2 * norm.sf(abs(wald / se_wald))) if se_wald > 0 else 1.0,
        })

    # Assess overall robustness
    egger_pval = analysis.pleiotropy.get("egger_intercept_pval", 1.0)
    q_pval = analysis.heterogeneity.get("Q_pval", 1.0)
    n_snp = analysis.diagnostics.get("n_snp", 0)
    consist = analysis.diagnostics.get("consistent_across_methods")

    concerns = []
    if isinstance(egger_pval, (int, float)) and egger_pval < 0.05:
        concerns.append("MR-Egger intercept significant (p < 0.05): evidence of directional pleiotropy")
    if isinstance(q_pval, (int, float)) and q_pval < 0.05:
        concerns.append(f"Significant heterogeneity (Cochran's Q p = {q_pval:.3f})")
    if isinstance(n_snp, (int, float)) and n_snp < 5:
        concerns.append(f"Few instruments ({n_snp}); results may be unstable")
    if consist is False:
        concerns.append("Inconsistent direction of effect across MR methods")

    if concerns:
        robustness = "concerning"
    elif (isinstance(q_pval, (int, float)) and q_pval < 0.1) or consist is None:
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

    unavailable = ["method_direction_agreement"] if consist is None else []
    if presso_result is not None and not presso_result.get('available', False):
        unavailable.append('mr_presso')
        concerns.append('MR-PRESSO unavailable: ' + presso_result.get('reason', 'diagnostic could not be computed'))
        if robustness == 'robust': robustness = 'cautious'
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
            "method_direction_agreement":consist,
            "unavailable_diagnostics":unavailable,
            "overall_robustness_scope":"heuristic summary of available diagnostics; not calibrated IV validity",
        },
        "input_evidence":_pair_evidence(exp_id,out_id,requested,arrays['snp_ids'],selection),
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
    session = _get_session(arguments["session_id"])
    fmt = arguments.get("format", "json")
    suffix = {"json":"json", "python_script":"py", "r_script":"R"}.get(fmt)
    if suffix is None:
        raise ValueError("Unknown export format")
    content = (json.dumps(_safe_dict(session),ensure_ascii=False,indent=2,default=str) if fmt == "json" else
               _generate_python_script(session) if fmt == "python_script" else _generate_r_script(session))
    artifact_id = uuid.uuid4().hex
    path = Path(SESSION_DIR) / f"{arguments['session_id']}_{artifact_id}_export.{suffix}"
    with path.open("xb") as handle:
        handle.write(content.encode("utf-8"))
    return [TextContent(type="text", text=json.dumps({"export_path":str(path),"format":fmt,
        "artifact_id":artifact_id,"sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
        "script_preview":content[:500] if fmt != "json" else None},ensure_ascii=False))]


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
    """Render the same evidence-linked claims exposed by interpret_results."""
    session = _get_session(arguments["session_id"])
    analysis_id, result = select_analysis(session, arguments.get("analysis_id"))
    if "coloc_pp_h4" in arguments:
        raise ValueError("Use a persisted coloc_result_id, not a free posterior")
    result, evidence = compose_evidence(session, analysis_id, result, arguments.get("coloc_result_id"))
    fmt = arguments.get("format", "md")
    language = arguments.get("language", "en")
    report, interpretation = render_report(session, analysis_id, result, language=language, fmt=fmt)
    artifact_id = uuid.uuid4().hex
    report_path = Path(SESSION_DIR) / f"{arguments['session_id']}_{analysis_id}_{language}_{artifact_id}_report.{fmt}"
    report_path.parent.mkdir(parents=True, exist_ok=True)
    with report_path.open("xb") as handle:
        handle.write(report.encode("utf-8"))
    artifact = {"artifact_id":artifact_id,"analysis_id":analysis_id,"language":language,
        "format":fmt,"path":str(report_path),"sha256":hashlib.sha256(report_path.read_bytes()).hexdigest()}
    session.setdefault("report_artifacts",[]).append(artifact)
    _save_session(arguments["session_id"])
    return [TextContent(type="text", text=json.dumps({
        "analysis_id": analysis_id, "artifact_id":artifact_id, "evidence":evidence, "report_path": str(report_path), "format": fmt,
        "language": language, "report_preview": report[:1500],
        "report_sha256": hashlib.sha256(report.encode("utf-8")).hexdigest(),
        "interpretation": interpretation,
        "reporting_checks_scope": "six text checks; not complete STROBE-MR adherence",
    }, ensure_ascii=False))]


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

    analysis_id, r = select_analysis(session, arguments.get("analysis_id"))
    audience = arguments.get("audience", "researcher")

    if "coloc_pp_h4" in arguments:
        raise ValueError("Use a persisted coloc_result_id, not a free posterior")
    r, evidence = compose_evidence(session, analysis_id, r, arguments.get("coloc_result_id"))

    # Grounded interpretation: every claim is bound to structured evidence
    # fields, confidence is derived (not asserted), and the narrative is
    # self-audited for grounding, over-claiming and STROBE-MR compliance.
    interp = grounding.interpret(r, audience=audience)
    interp["analysis_id"] = analysis_id
    interp["evidence"] = evidence

    return [TextContent(type="text", text=json.dumps(_safe_dict(interp), indent=2, default=str))]


async def handle_multivariable_mr(arguments: Dict) -> List[TextContent]:
    """Multivariable MR analysis."""
    exp_ids = arguments.get("exposure_gwas_ids", [])
    out_id = arguments.get("outcome_gwas_id")

    if len(exp_ids) < 2:
        return [TextContent(type="text", text=json.dumps({"error": "Need at least 2 exposure IDs"}))]

    requested=arguments.get('instrument_snps');selection_records=[]
    if not requested:raise ValueError('Multivariable MR requires an explicit common instrument_snps union')
    session=_get_session(arguments['session_id']) if arguments.get('session_id') else None
    ids=arguments.get('selection_ids',[])
    if ids:
        union=set()
        for sid in ids:
            record=(session or {}).get('instrument_selections',{}).get(sid)
            if not record or record.get('arguments',{}).get('exposure_gwas_id') not in exp_ids or not record.get('selected_snps'):
                raise ValueError('Multivariable union requires nonempty selections for the specified exposures')
            _resolve_selection(dict(exposure_gwas_id=record['arguments']['exposure_gwas_id'],outcome_gwas_id=out_id,selection_id=sid,instrument_snps=record['selected_snps']),session)
            selection_records.append(deepcopy(record));union.update(record['selected_snps'])
        if not set(requested).issubset(union):raise ValueError('Multivariable instruments are outside the explicit selected union')
    elif session and any(r.get('arguments',{}).get('exposure_gwas_id') in exp_ids for r in session.get('instrument_selections',{}).values()):
        raise ValueError('Reference explicit selection_ids for the multivariable union in this session')
    exposures = [];evidence={}
    for eid in exp_ids:
        exp_data = loaded_gwas.get(eid)
        out_data = loaded_gwas.get(out_id)
        if exp_data is None or out_data is None:
            return [TextContent(type="text", text=json.dumps({"error": f"GWAS data not loaded: {eid} or {out_id}"}))]
        # Union validity was resolved above. Each X must supply associations for
        # the same caller-specified union, not only its own marginal hits.
        exp_data,selection,requested=_resolve_pair_instruments(eid,out_id,{'instrument_snps':requested})
        # Anchor every X and the shared Y to the outcome's effect allele.
        harm_result = harmonise_alleles(out_data, exp_data)
        arrays = extract_harmonised_arrays(harm_result)
        exposures.append(MRInput(
            beta_exposure=arrays["beta_outcome"],
            se_exposure=arrays["se_outcome"],
            beta_outcome=arrays["beta_exposure"],
            se_outcome=arrays["se_exposure"],
            snp_ids=arrays["snp_ids"],
        ))
        evidence[eid]=_pair_evidence(eid,out_id,requested,arrays['snp_ids'],selection)

    result = multivariable_mr(exposures, [e.snp_ids for e in exposures])
    result['input_evidence']=evidence
    result['instrument_definition']={'requested_snps':requested,'selection_records':selection_records,'status':'explicit_validated_selection_union' if ids else 'explicit_preselected_union_without_server_selection_link'}
    return [TextContent(type="text", text=json.dumps(_safe_dict(result), indent=2))]


async def handle_bidirectional_mr(arguments: Dict) -> List[TextContent]:
    """Bidirectional MR analysis."""
    a_id = arguments["trait_a_gwas_id"]
    b_id = arguments["trait_b_gwas_id"]

    data_a = loaded_gwas.get(a_id)
    data_b = loaded_gwas.get(b_id)
    if data_a is None or data_b is None:
        return [TextContent(type="text", text=json.dumps({"error": "GWAS data not loaded"}))]

    _check_declared_builds(data_a,data_b)
    session=_get_session(arguments['session_id'])
    records=session.get('instrument_selections',{})
    forward=records.get(arguments['forward_selection_id'])
    reverse=records.get(arguments['reverse_selection_id'])
    if not forward or not reverse:
        raise ValueError('Both direction-specific selection IDs must exist in this session')
    for record in [forward,reverse]:
        if not record.get('selected_snps'):
            raise ValueError('A direction has no selected instruments; bidirectional interpretation is unavailable')
    _resolve_selection(dict(exposure_gwas_id=a_id,outcome_gwas_id=b_id,selection_id=arguments['forward_selection_id'],instrument_snps=forward['selected_snps']),session)
    _resolve_selection(dict(exposure_gwas_id=b_id,outcome_gwas_id=a_id,selection_id=arguments['reverse_selection_id'],instrument_snps=reverse['selected_snps']),session)
    # Each direction consumes its own explicitly selected exposure instruments.
    harm_fwd = harmonise_alleles(data_a[data_a.rsid.isin(forward['selected_snps'])], data_b)
    arr_fwd = extract_harmonised_arrays(harm_fwd)

    # Reverse: B → A
    harm_rev = harmonise_alleles(data_b[data_b.rsid.isin(reverse['selected_snps'])], data_a)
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
    result['selection_evidence']={'forward':deepcopy(forward),'reverse':deepcopy(reverse),
        'forward_used_snps':arr_fwd['snp_ids'],'reverse_used_snps':arr_rev['snp_ids']}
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
        try:
            pair_args=dict(arguments)
            if arguments.get('selection_ids_by_outcome',{}).get(gid):pair_args['selection_id']=arguments['selection_ids_by_outcome'][gid]
            pair=_mr_input_from_pair(exp_id,gid,pair_args)
            pair.sample_size_exposure=exp_data.attrs.get('sample_size')
            pair.sample_size_outcome=meta.sample_size if meta else gdata.attrs.get('sample_size')
            outcomes.append({
                    "trait": meta.trait if meta else gid,
                    "id": gid,
                    "data": pair,
                })
        except Exception as exc:
            outcomes.append({'id':gid,'trait':meta.trait if meta else gid,'error':str(exc)})
    if not outcomes:
        return [TextContent(type="text", text=json.dumps({"error":"No loaded outcomes"}))]

    result = phenome_wide_mr(
        None, outcomes,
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

    _check_declared_builds(prot_data,disease_data)
    chromosomes=set()
    for frame in [prot_data,disease_data]:
        if 'chr' in frame:chromosomes.update(frame['chr'].dropna().astype(str))
    if len(chromosomes)>1:
        raise ValueError('Drug-target coloc requires locus-restricted inputs; mixed chromosomes are not one locus')
    harm = harmonise_alleles(prot_data, disease_data)
    arrays = extract_harmonised_arrays(harm)

    prot_input = _mr_input_from_pair(protein_id,disease_id,arguments)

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
    result['input_evidence']=prot_input.input_evidence
    result['colocalization_scope']='Preserved dense locus, distinct from the explicit MR subset'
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

    from mr_analysis_mcp.data.chromosomes import normalize_autosome
    def normalized_coordinates(frame):
        frame = frame.copy()
        if 'chr' in frame:
            frame['chr'] = frame['chr'].map(normalize_autosome)
        return frame
    d1, d2 = normalized_coordinates(d1), normalized_coordinates(d2)
    region = arguments.get("region")
    if region:
        for key in ("chromosome", "start", "end"):
            if key not in region:
                raise ValueError("Region requires chromosome, start and end")
        if region["start"] > region["end"]:
            raise ValueError("Region start must not exceed end")
        def subset_region(frame):
            pos = "pos" if "pos" in frame else "position"
            if "chr" not in frame or pos not in frame:
                raise ValueError("Region filtering requires chromosome and position columns")
            return frame[(frame["chr"] == normalize_autosome(region["chromosome"])) &
                         frame[pos].between(region["start"],region["end"])].copy()
        d1,d2 = subset_region(d1),subset_region(d2)
    chromosomes = set()
    for frame in (d1,d2):
        if "chr" in frame:
            chromosomes.update(frame["chr"].dropna().astype(str).unique())
    if len(chromosomes) > 1:
        raise ValueError("Colocalization requires one chromosome/locus; supply region or locus-restricted inputs")
    _check_declared_builds(d1,d2)
    fingerprints = {t:_selection_fingerprint(loaded_gwas[t]) for t in (t1,t2)}
    session = _get_session(arguments["session_id"]) if arguments.get("session_id") else None
    analysis_id = None
    if session and session.get("mr_results"):
        analysis_id,_ = select_analysis(session,arguments.get("analysis_id"))
        context = session.get("analysis_contexts",{}).get(analysis_id,{})
        if {t1,t2} != {context.get("exposure_gwas_id"),context.get("outcome_gwas_id")}:
            raise ValueError("Colocalization datasets do not match the selected analysis")
        if any(context.get("data_fingerprints",{}).get(t) != fingerprints[t] for t in (t1,t2)):
            raise ValueError("Datasets changed since MR: start a new analysis before binding coloc")
    elif arguments.get("analysis_id"):
        raise ValueError("Analysis not found for colocalization binding")
    # Align the two traits on shared variants + effect allele via harmonisation.
    harm = harmonise_alleles(d1, d2)
    arrays = extract_harmonised_arrays(harm)
    covered_mr_snps = []
    if analysis_id:
        covered_mr_snps = list(context.get("used_snps",[]))
        if not covered_mr_snps or not set(covered_mr_snps).issubset(arrays["snp_ids"]):
            raise ValueError("Colocalization locus does not contain all MR-used variants; keep unrelated loci as standalone results outside this analysis")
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
            sd_prior1=arguments.get("sd_prior1", .15),
            sd_prior2=arguments.get("sd_prior2", .15),
        )
    except Exception as e:
        return [TextContent(type="text", text=json.dumps({"error": f"coloc failed: {e}"}))]

    out = _safe_dict(result.to_dict())
    out["n_shared_variants"] = len(arrays["snp_ids"])
    out["effect_prior_sd"] = {"trait1":arguments.get("sd_prior1",.15),"trait2":arguments.get("sd_prior2",.15)}
    out["analysis_id"] = analysis_id
    out["coloc_result_id"] = "coloc_" + digest({"result":out,"datasets":[t1,t2],"fingerprints":fingerprints,"region":region})[:16]
    if session:
        previous_calls = session.get("coloc_results",{}).get(out["coloc_result_id"],{}).get("call_ids",[])
        session.setdefault("coloc_results",{})[out["coloc_result_id"]] = {"coloc_result_id":out["coloc_result_id"],
            "analysis_id":analysis_id,"trait1_gwas_id":t1,"trait2_gwas_id":t2,"result":dict(out),
            "region":region,"data_fingerprints":fingerprints,"data_provenance":{t:deepcopy(loaded_gwas[t].attrs) for t in (t1,t2)},"covered_mr_snps":covered_mr_snps,"binding_scope":"all_MR_used_variants_in_harmonized_locus" if analysis_id else "standalone","call_ids":list(previous_calls)}
        if analysis_id:
            ids = session["analysis_contexts"][analysis_id].setdefault("coloc_result_ids",[])
            if out["coloc_result_id"] not in ids: ids.append(out["coloc_result_id"])
        _save_session(arguments["session_id"])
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
            "why": "Consistency requires more than 50% of the total weight to come from valid instruments",
            "limitations": "Bootstrap precision depends on instrument strength, weight concentration and instrument count; no SNP-count threshold guarantees reliability",
        })

    if n_iv_expected >= 5 and pleio_risk in ("moderate", "high"):
        recs.append({
            "method": "MR-Egger",
            "why": "Allows all instruments to be pleiotropic under the InSIDE assumption",
            "limitations": "Low power when I²_GX is small (< 90% on the engine percent scale); requires ≥ 3 instruments",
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
        add_checks.append("Inspect F-statistics and weight concentration; a small instrument count alone does not establish weak instruments")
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
            gene_chromosome=arguments.get("gene_chromosome"),
            data_mode=arguments.get("data_mode"),
            provenance=arguments.get("provenance"),
            allow_demo=arguments.get("allow_demo", False),
            sample_size=arguments.get("sample_size"),
            column_map=arguments.get("column_map"),
        )
    except (FileNotFoundError, ValueError) as e:
        return [TextContent(type="text", text=json.dumps(
            {"error": str(e), "status": "skipped_external"}))]

    # Also expose as a GWAS-like frame so downstream MR/coloc tools can use it
    qtl_frame = qtl.to_dataframe()
    from mr_analysis_mcp.data.qtl_sources import _find_feature_file
    source_path = _find_feature_file(Path(directory), feature)
    if qtl.sample_size is not None:
        qtl_frame.attrs["sample_size"] = qtl.sample_size
    from mr_analysis_mcp.data.source_metadata import with_source_metadata
    qtl_frame.attrs["provenance"] = deepcopy(qtl.metadata.get("provenance", {}))
    scientific = {k:arguments[k] for k in ["genome_build", "effect_scale"] if arguments.get(k) is not None}
    qtl_frame = with_source_metadata(qtl_frame, scientific)
    qtl_frame = with_source_metadata(qtl_frame, {"feature_id":feature,"path":str(source_path),
        "sha256":hashlib.sha256(source_path.read_bytes()).hexdigest()})
    qtl_frame.attrs["provenance"].update({k:v for k,v in qtl.metadata.items() if k!="provenance"})
    qtl_frame.attrs["retrieval"] = {"kind":"local-qtl-association-file","adapter":source,"identity_certified":False}
    qtl.metadata['provenance'] = deepcopy(qtl_frame.attrs['provenance'])
    loaded_qtl[feature] = qtl
    loaded_gwas[f"qtl:{feature}"] = qtl_frame
    return [TextContent(type="text", text=json.dumps({
        "feature_id": feature, "qtl_type": qtl.qtl_type, "source": qtl.source,
        "n_variants": qtl.n_variants, "tissue": qtl.tissue,
        "sample_size": qtl.sample_size,
        "loaded_as": f"qtl:{feature}",
        "column_mapping": qtl.metadata.get("column_mapping", {}),
        "frequency_semantics": qtl.metadata.get("frequency_semantics"),
        "explicit_column_map": qtl.metadata.get("explicit_column_map", {}),
        "cis_filter": qtl.metadata.get("cis_filter"),
        "data_mode": qtl_frame.attrs["provenance"]["data_mode"],
        "provenance": qtl_frame.attrs["provenance"],
        "retrieval_kind": "local-qtl-association-file",
    }, indent=2, default=str))]


async def handle_run_qtl_mr(arguments: Dict) -> List[TextContent]:
    feature = arguments["feature_id"]
    if not arguments.get("instrument_snps"):
        raise ValueError("run_qtl_mr requires explicit selected instrument_snps")
    if feature not in loaded_qtl:
        raise ValueError(f"QTL {feature} not loaded. Call fetch_qtl first.")
    forwarded = dict(arguments)
    forwarded["exposure_gwas_id"] = f"qtl:{feature}"
    return await handle_run_mr(forwarded)


def _mr_input_from_pair(exp_id: str, out_id: str, arguments):
    exp = loaded_gwas.get(exp_id)
    out = loaded_gwas.get(out_id)
    exp,selection,requested=_resolve_pair_instruments(exp_id,out_id,arguments)
    harm = harmonise_alleles(exp, out)
    arrays = extract_harmonised_arrays(harm)
    if len(arrays["beta_exposure"]) == 0:
        raise ValueError('No explicit instruments survived pair harmonization')
    return MRInput(
        beta_exposure=arrays["beta_exposure"], se_exposure=arrays["se_exposure"],
        beta_outcome=arrays["beta_outcome"], se_outcome=arrays["se_outcome"],
        snp_ids=arrays["snp_ids"],
        input_evidence=_pair_evidence(exp_id,out_id,requested,arrays['snp_ids'],selection),
    )


async def handle_mediation_mr(arguments: Dict) -> List[TextContent]:
    """Two-step mediation MR: exposure -> mediator -> outcome."""
    exp_id = arguments["exposure_gwas_id"]
    med_id = arguments["mediator_gwas_id"]
    out_id = arguments["outcome_gwas_id"]

    sets=arguments.get('instrument_sets',{})
    ids=arguments.get('selection_ids',{})
    def step(exp,out,key):
        return _mr_input_from_pair(exp,out,{'instrument_snps':sets.get(key),'selection_id':ids.get(key),'session_id':arguments.get('session_id')})
    eo = step(exp_id,out_id,'exposure_outcome')
    em = step(exp_id,med_id,'exposure_mediator')
    mo = step(med_id,out_id,'mediator_outcome')

    result = mediation_analysis(eo, em, mo, methods=arguments.get("methods"))
    result['input_evidence']={key:x.input_evidence for key,x in [('exposure_outcome',eo),('exposure_mediator',em),('mediator_outcome',mo)]}
    return [TextContent(type="text", text=json.dumps(_safe_dict(result), indent=2))]


async def handle_multi_exposure_mr(arguments: Dict) -> List[TextContent]:
    """Multiple exposures -> one outcome (alias of multivariable MR)."""
    return await handle_multivariable_mr(dict(arguments))


async def handle_multi_outcome_mr(arguments: Dict) -> List[TextContent]:
    """One exposure -> multiple outcomes, with FDR correction."""
    exp_id = arguments["exposure_gwas_id"]
    out_ids = arguments["outcome_gwas_ids"]
    methods = arguments.get("methods", ["ivw", "weighted_median"])

    results = []
    pvals = []
    for out_id in out_ids:
        try:
            pair_args=dict(arguments)
            if arguments.get('selection_ids_by_outcome',{}).get(out_id):pair_args['selection_id']=arguments['selection_ids_by_outcome'][out_id]
            mr_in = _mr_input_from_pair(exp_id, out_id,pair_args)
            analysis = run_mr_analysis(mr_in, methods=methods)
        except Exception as exc:
            results.append({"outcome":out_id,"status":"error","error":str(exc)})
            continue
        p = analysis.primary_result
        results.append({
            "outcome": out_id, "status": "ok",
            "primary_method": p.method, "beta": p.beta, "se": p.se, "pval": p.pval,
            "n_snp": analysis.diagnostics.get("n_snp"),
            "input_evidence":mr_in.input_evidence,
        })
        pvals.append((len(results) - 1, p.pval))

    # Benjamini-Hochberg FDR
    if pvals:
        m = len(pvals)
        ordered = sorted(pvals, key=lambda x: (x[1] if x[1] is not None else 1.0))
        previous=1.0
        for rank in range(m,0,-1):
            idx,pv=ordered[rank-1]
            previous=min(previous,pv*m/rank)
            results[idx]["fdr_bh"]=float(previous)

    payload={
        "exposure": exp_id, "n_outcomes": len(out_ids), "results": results,
        "n_successful":len(pvals),"n_failed":len(out_ids)-len(pvals),'correction_denominator':len(pvals)}
    if not pvals:payload['error']='No valid outcome MR estimate'
    return [TextContent(type="text", text=json.dumps(_safe_dict(payload), indent=2))]


# ============================================================
# Tool Registration
# ============================================================

@server.list_tools()
async def list_tools() -> List[Tool]:
    tools = [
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
        Tool(name="select_instruments", description="Select genetic instruments with LD clumping and F-statistics. Steiger screening is unavailable pending trait-scale and matched-reference validation.", inputSchema={
            "type": "object", "properties": {
                "exposure_gwas_id": {"type": "string"},
                "outcome_gwas_id": {"type": "string"},
                "p_threshold": {"type": "number", "default": 5e-8},
                "ld_clump_kb": {"type": "integer", "default": 10000},
                "ld_r2_threshold": {"type": "number", "default": 0.001},
                "f_stat_threshold": {"type": "number", "default": 10.0},
                "steiger_filter": {"type": "boolean", "default": False, "description": "Reserved request; current release reports Steiger unavailable and does not filter by it"},
                "clumping": {"type": "string", "enum": ["auto", "opengwas", "local_reference", "distance"], "default": "auto", "description": "Explicit reference modes fail without their backend; auto may fall back to distance pruning, reported in diagnostics"},
                "ld_reference_path": {"type":"string", "description":"Local NPZ r2 reference with variant identities and JSON provenance; required for local_reference mode"},
                "population": {"type": "string", "enum": ["EUR", "EAS", "AFR", "SAS", "AMR"], "default": "EUR"},
            }, "required": ["exposure_gwas_id"]
        }),
        Tool(name="run_mr", description="Execute multiple MR methods (IVW, MR-Egger, Weighted Median, Weighted Mode). Returns causal estimates with diagnostics.", inputSchema={
            "type": "object", "properties": {
                "exposure_gwas_id": {"type": "string"},
                "outcome_gwas_id": {"type": "string"},
                "methods": {"type": "array", "items": {"type": "string"}, "description": "Methods: ivw, mr_egger, weighted_median, weighted_mode, simple_median; maximum_likelihood/ml are unavailable pending validation"},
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
        Tool(name="export_session", description="Export the exact session JSON or an editable R/Python script scaffold requiring data and parameter completion", inputSchema={
            "type": "object", "properties": {
                "session_id": {"type": "string"},
                "format": {"type": "string", "enum": ["json", "r_script", "python_script"], "default": "json"},
            }, "required": ["session_id"]
        }),
        Tool(name="generate_report", description="Generate an evidence-linked MR report for an explicit analysis or the latest stored analysis. Missing diagnostics remain unavailable; six text checks do not establish full STROBE-MR compliance.", inputSchema={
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
        Tool(name="bidirectional_mr", description="Compare nominal MR associations in both directions using separate persisted selections. Steiger screening is unavailable; these patterns do not identify causal direction.", inputSchema={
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
        Tool(name="drug_target_mr", description="General molecular-association MR with a caller-supplied gene label. Gene/cis identity is unverified; target scoring and druggability conclusions are unavailable", inputSchema={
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
                "cis_window_kb": {"type": "integer", "minimum":0, "description": "Keep only variants on gene_chromosome within this TSS window; requires chromosome/position columns, tss and gene_chromosome"},
                "tss": {"type": "integer", "minimum":1, "description": "Transcription start site position for cis filtering"},
                "gene_chromosome": {"type":["string","integer"], "description":"Explicit target autosome 1-22, e.g. 1 or chr1; X/Y/MT are unsupported"},
                "data_mode": {"type":"string", "description":"Declared input origin; unknown if absent. Synthetic/demo/simulation requires allow_demo=true."},
                "provenance": {"type":"object", "description":"Source declarations including accession, source_url, data_mode, genome_build and effect_scale; conflicts with sidecars or explicit arguments fail."},
                "allow_demo": {"type":"boolean", "default":False},
                "genome_build": {"type":"string", "enum":["GRCh37","GRCh38"]},
                "effect_scale": {"type":"string", "enum":["linear","log_odds","log_rate"]},
                "column_map": {"type":"object", "additionalProperties":{"type":"string"}, "description":"Canonical QTL field to source column. AF/freq require an explicit effect-allele-frequency declaration; MAF must first be converted using known allele identity."},
            }, "required": ["qtl_dir", "feature_id"]
        }),
        Tool(name="run_qtl_mr", description="QTL -> outcome MR for a molecular feature loaded via fetch_qtl; cis restriction applies only when explicitly requested and recorded", inputSchema={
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


    tools.append(Tool(name="import_summary_statistics",
        description="Import a server-local CSV/TSV SNP association file with accession and checksum provenance. Accepts processed GEO-derived QTL/GWAS associations, not raw expression or genotype matrices. Beta must already be on the declared scale.",
        inputSchema={"type": "object", "properties": {
            "path": {"type": "string"}, "dataset_id": {"type": "string"},
            "accession": {"type": "string", "minLength": 1},
            "source_url": {"type": "string", "minLength": 1},
            "genome_build": {"type": "string", "enum": ["GRCh37", "GRCh38"]},
            "effect_scale": {"type": "string", "enum": ["linear", "log_odds", "log_rate"]},
            "data_mode": {"type": "string", "description": "Declared input origin; unknown by default. Synthetic/demo/simulation inputs require allow_demo=true."},
            "allow_demo": {"type": "boolean", "default": False},
            "column_map": {"type": "object", "additionalProperties": {"type": "string"}}
        }, "required": ["path", "dataset_id", "accession", "source_url", "genome_build", "effect_scale"]}))
    for tool in tools:
        tool.inputSchema["properties"].setdefault("session_id", {"type": "string"})
        if tool.name in {"generate_report", "interpret_results"}:
            tool.inputSchema["properties"]["analysis_id"] = {"type": "string", "description": "Stored analysis key such as mr_10; omit to select the latest analysis"}
    fetch = next(t for t in tools if t.name == "fetch_gwas")
    fetch.inputSchema["properties"].update({
        "allow_demo": {"type": "boolean", "default": False},
        "use_api": {"type": "boolean", "default": False},
        "p_threshold": {"type": "number", "default": 5e-8},
        "population": {"type": "string", "default": "EUR"}})
    for tool in tools:
        if tool.name in {"run_mr", "sensitivity_analysis"}:
            tool.inputSchema["properties"]["instrument_snps"] = {
                "type": "array", "items": {"type": "string"}, "minItems": 1,
                "description": "Explicit retained rsIDs returned by select_instruments. Omit only for already selected input."}
    methods = ["wald_ratio","wald","ivw","ivw_fe","ivw_fixed_effects","ivw_mre","ivw_random_effects",
               "mr_egger","weighted_median","simple_median","median","weighted_mode","maximum_likelihood","ml","mr_raps","raps"]
    for tool in tools:
        props = tool.inputSchema["properties"]
        if "methods" in props:
            props["methods"] = {"type":"array","minItems":1,"uniqueItems":True,"items":{"type":"string","enum":methods}}
        if tool.name in {"run_mr","run_qtl_mr"}:
            props["selection_id"] = {"type":"string","description":"Immutable select_instruments result ID in this session. Explicitly links selection parameters and fingerprints; omitted IDs are recorded as unlinked preselected input."}
            props.update({"instrument_snps":{"type":"array","minItems":1,"items":{"type":"string"}},
                "seed":{"type":"integer","default":20260615},"n_bootstrap":{"type":"integer","minimum":2,"default":1000},
                "outcome_is_binary":{"type":"boolean","default":False}})
            if tool.name == "run_qtl_mr":
                tool.inputSchema["required"].append("instrument_snps")
        if tool.name in {"generate_report","interpret_results"}:
            props["coloc_result_id"] = {"type":"string","description":"Persisted coloc record bound to this analysis"}
            tool.inputSchema["additionalProperties"] = False
        if tool.name == "generate_report":
            props["template"] = {"type":"string","enum":["standard"],"default":"standard"}
        if tool.name == "select_instruments":
            for key in ["sample_size_exposure","sample_size_outcome"]:
                props[key] = {"type":"integer","minimum":3}
        if tool.name == 'bidirectional_mr':
            props.update({'forward_selection_id':{'type':'string','description':'Persisted selection with trait A as exposure'},
                          'reverse_selection_id':{'type':'string','description':'Persisted independent selection with trait B as exposure'}})
            tool.inputSchema['required']+=['session_id','forward_selection_id','reverse_selection_id']
        if tool.name == "fetch_qtl":
            props.update({"sample_size":{"type":"integer","minimum":3},
                "genome_build":{"type":"string","enum":["GRCh37","GRCh38"]},
                "effect_scale":{"type":"string","enum":["linear","log_odds","log_rate"],"default":"linear"}})
        if tool.name == "run_colocalization":
            props.update({"analysis_id":{"type":"string"},
                "region":{"type":"object","required":["chromosome","start","end"],"properties":{
                    "chromosome":{"type":["string","integer"]},"start":{"type":"integer","minimum":1},"end":{"type":"integer","minimum":1}}},
                "sd_prior1":{"type":"number","exclusiveMinimum":0,"default":.15},
                "sd_prior2":{"type":"number","exclusiveMinimum":0,"default":.15}})
            for key in ["p1","p2","p12"]:
                props[key].update(exclusiveMinimum=0,exclusiveMaximum=1)
    snp_schema={'type':'array','minItems':1,'uniqueItems':True,'items':{'type':'string','minLength':1}}
    pair_tools={'run_mr','sensitivity_analysis','drug_target_mr','multi_outcome_mr','phenome_wide_mr'}
    for tool in tools:
        props=tool.inputSchema['properties']
        if tool.name in pair_tools:
            props['instrument_snps']=dict(snp_schema,description='Explicit preselected variant IDs; dense rows are never inferred as instruments. When this session has a saved selection, selection_id is required.')
            props['selection_id']={'type':'string','description':'Persisted selection reference in session_id; an empty selection cannot be estimated'}
            tool.inputSchema['anyOf']=[{'required':['instrument_snps']},{'required':['selection_id']}]
            if tool.name in {'multi_outcome_mr','phenome_wide_mr'}:
                props['selection_ids_by_outcome']={'type':'object','minProperties':1,'additionalProperties':{'type':'string'}}
                tool.inputSchema['anyOf'].append({'required':['selection_ids_by_outcome']})
        if tool.name in {'multivariable_mr','multi_exposure_mr'}:
            props['instrument_snps']=dict(snp_schema,description='Explicit common instrument union available in every exposure association table')
            props['selection_ids']={'type':'array','minItems':1,'uniqueItems':True,'items':{'type':'string'},'description':'Nonempty persisted selections defining the union; required if this session has recorded exposure selections'}
            tool.inputSchema['required'].append('instrument_snps')
        if tool.name=='mediation_mr':
            keys=['exposure_outcome','exposure_mediator','mediator_outcome']
            props['instrument_sets']={'type':'object','properties':{k:dict(snp_schema) for k in keys},'required':keys,'additionalProperties':False}
            props['selection_ids']={'type':'object','properties':{k:{'type':'string'} for k in keys},'required':keys,'additionalProperties':False}
            tool.inputSchema['anyOf']=[{'required':['instrument_sets']},{'required':['selection_ids']}]
    return tools


async def handle_import_summary_statistics(arguments):
    frame, provenance = import_summary(arguments)
    loaded_gwas[arguments["dataset_id"]] = frame
    return [TextContent(type="text", text=json.dumps(provenance))]


async def protocol_call_tool(name: str, arguments: dict) -> CallToolResult:
    content = await call_tool(name, arguments)
    payload = json.loads(content[0].text)
    if name not in {tool.name for tool in await list_tools()}:
        raise McpError(ErrorData(code=INVALID_PARAMS, message=payload["error"], data=payload["_audit"]))
    return CallToolResult(content=content, isError="error" in payload)


async def call_tool(name: str, arguments: dict) -> List[TextContent]:
    """Route tool calls to handlers."""
    handlers = {
        "import_summary_statistics": handle_import_summary_statistics,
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

    started = time.perf_counter()
    call_id = uuid.uuid4().hex
    try:
        specs = {tool.name: tool for tool in await list_tools()}
        if name not in handlers:
            raise ValueError(f"Unknown tool: {name}")
        validate(arguments, specs[name].inputSchema)
        if arguments.get("session_id"):
            _get_session(arguments["session_id"])
        content = await handlers[name](arguments)
        payload = json.loads(content[0].text)
    except Exception as exc:
        logger.error("Tool %s failed (%s)", name, type(exc).__name__)
        payload = {"error": ("Invalid arguments: " + exc.message if isinstance(exc, ValidationError) else str(exc))}
    payload = redact(_safe_dict(payload))
    record = {
        "schema_version": "sourcev3.1", "call_id": call_id, "tool": name,
        "timestamp": datetime.now().astimezone().isoformat(),
        "arguments": redact(arguments), "result": payload,
        "result_sha256": digest(payload), "elapsed_seconds": time.perf_counter() - started,
        "status": "error" if "error" in payload else "ok",
        "analysis_id": (sessions.get(arguments.get("session_id"), {}).get("latest_analysis_id") if name in {"run_mr","run_qtl_mr"} and "error" not in payload else payload.get("analysis_id")),
        "datasets": {key: {
            "sha256": hashlib.sha256(frame.to_csv(index=False).encode()).hexdigest(),
            "provenance": frame.attrs.get("provenance", {})}
            for key, frame in loaded_gwas.items()},
    }
    audit_path = write_record(record)
    session_id = arguments.get("session_id")
    if session_id and session_id in sessions:
        session = sessions[session_id]
        if "error" not in payload:
            if name == "select_instruments":
                session["instrument_selections"][payload["selection_id"]]["call_id"] = call_id
            if name in {"run_mr","run_qtl_mr"}:
                session["analysis_contexts"][session["latest_analysis_id"]]["mr_call_id"] = call_id
            if name == "run_colocalization":
                session["coloc_results"][payload["coloc_result_id"]]["call_ids"].append(call_id)
        sessions[session_id].setdefault("audit_call_ids", []).append(call_id)
        _save_session(session_id)
    payload["_audit"] = {"call_id": call_id, "result_sha256": record["result_sha256"],
                         "record_path": audit_path, "analysis_id": record.get("analysis_id")}
    return [TextContent(type="text", text=json.dumps(payload, allow_nan=False, default=str))]


async def _handle_protocol_tool_request(request: CallToolRequest) -> ServerResult:
    # SDK 1.x's convenience decorator converts every exception into a tool
    # result. Register the low-level boundary so unknown tools retain the
    # protocol-level error required by the tested 2025-11-25 specification.
    return ServerResult(await protocol_call_tool(request.params.name, request.params.arguments or {}))


server.request_handlers[CallToolRequest] = _handle_protocol_tool_request


async def main():
    """Start the MCP server."""
    async with stdio_server() as (read_stream, write_stream):
        await server.run(read_stream, write_stream, server.create_initialization_options())


def cli():
    """Synchronous console entry point for the async stdio service."""
    import asyncio
    asyncio.run(main())


if __name__ == "__main__":
    cli()
