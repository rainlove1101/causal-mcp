"""IEU OpenGWAS API Client.

Authenticates via JWT, fetches GWAS summary statistics from the
IEU OpenGWAS database, and caches results locally as Parquet.

Required:
    1. Register at https://api.opengwas.io/profile to get a JWT token
    2. Set environment variable: OPENGWAS_JWT=<your_token>
       Or pass token explicitly to the client.

API docs: https://api.opengwas.io/api/docs
"""

import json
import logging
import os
from pathlib import Path
from typing import Optional, List, Dict, Any, Tuple

import httpx
import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

# Base URL for IEU OpenGWAS API
API_BASE = "https://api.opengwas.io/api"

# Candidate token-file locations searched when OPENGWAS_JWT is not set.
# Keeps the live credential out of code and shell history.
_TOKEN_FILENAMES = ("openGWAS_Token.txt", "opengwas_token.txt", ".opengwas_jwt")


def _read_token_from_file() -> str:
    """Best-effort load of the OpenGWAS JWT from a token file.

    Order: $OPENGWAS_JWT_FILE, then known filenames walked up from this module
    toward the repository root. Returns "" if none found.
    """
    explicit = os.environ.get("OPENGWAS_JWT_FILE", "")
    candidates = [Path(explicit)] if explicit else []
    here = Path(__file__).resolve()
    for parent in list(here.parents)[:6]:
        for name in _TOKEN_FILENAMES:
            candidates.append(parent / name)
    for path in candidates:
        try:
            if path and path.is_file():
                token = path.read_text(encoding="utf-8").strip()
                if token:
                    logger.info("Loaded OpenGWAS token from %s", path.name)
                    return token
        except Exception:
            continue
    return ""

# Standard columns we want from GWAS data
STANDARD_COLS = ["rsid", "chr", "position", "ea", "oa", "eaf", "beta", "se", "p", "n"]


class OpenGWASClient:
    """HTTP client for the IEU OpenGWAS API.

    Usage:
        client = OpenGWASClient()  # reads JWT from OPENGWAS_JWT env var
        client = OpenGWASClient(jwt="<your_token>")

        # Search for GWAS datasets
        results = client.search("body mass index")

        # Get metadata for specific GWAS
        info = client.gwas_info(["ieu-a-2", "ieu-b-40"])

        # Fetch top hits
        data = client.tophits("ieu-a-2")

        # Fetch associations for specific SNPs
        data = client.associations("ieu-a-7", ["rs11206510", "rs4977574"])
    """

    def __init__(
        self,
        jwt: Optional[str] = None,
        cache_dir: Optional[str] = None,
        timeout: float = 120.0,
    ):
        self.jwt = jwt or os.environ.get("OPENGWAS_JWT", "") or _read_token_from_file()
        self.timeout = timeout

        if cache_dir is None:
            cache_dir = os.environ.get("GWAS_CACHE_DIR", str(Path.home() / ".mr_analysis" / "gwas_cache"))
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)

        self._http = httpx.Client(timeout=timeout)

    # ------------------------------------------------------------------
    # Authentication
    # ------------------------------------------------------------------

    @property
    def headers(self) -> Dict[str, str]:
        """Request headers with JWT auth."""
        h = {"Accept": "application/json"}
        if self.jwt:
            h["Authorization"] = f"Bearer {self.jwt}"
        return h

    def check_auth(self) -> Dict[str, Any]:
        """Validate JWT token by calling /user endpoint."""
        resp = self._http.get(f"{API_BASE}/user", headers=self.headers)
        resp.raise_for_status()
        return resp.json()

    # ------------------------------------------------------------------
    # GWAS Metadata
    # ------------------------------------------------------------------

    def gwas_info(self, ids: Optional[List[str]] = None) -> List[Dict[str, Any]]:
        """Get metadata for all or specific GWAS datasets.

        Args:
            ids: List of GWAS IDs. If None, returns all available.

        Returns:
            List of dicts with keys: id, trait, category, subcategory,
            sample_size, ncase, ncontrol, nsnp, author, year, pmid, etc.
        """
        params: Dict[str, Any] = {}
        if ids:
            params["id"] = ",".join(ids)

        resp = self._http.get(f"{API_BASE}/gwasinfo", headers=self.headers, params=params)
        resp.raise_for_status()

        raw = resp.json()
        # Modern API (v4) returns a dict keyed by GWAS id: {id: {meta...}}.
        if isinstance(raw, dict):
            out = []
            for gid, meta in raw.items():
                if isinstance(meta, dict):
                    entry = {"id": gid, **meta}
                else:
                    entry = {"id": gid}
                out.append(entry)
            return out
        # Legacy: list of lists with a header row.
        if isinstance(raw, list) and len(raw) > 0 and isinstance(raw[0], list):
            return [dict(zip(raw[0], row)) for row in raw[1:]]
        return raw

    def search_gwas_datasets(
        self,
        trait_keyword: str,
        population: str = "all",
        min_sample_size: int = 0,
        max_results: int = 20,
    ) -> List[Dict[str, Any]]:
        """Search GWAS datasets by trait keyword.

        Downloads full gwasinfo and filters client-side.
        """
        try:
            all_info = self.gwas_info()
        except Exception:
            logger.warning("Failed to fetch GWAS info; returning empty results")
            return []

        keyword_lower = trait_keyword.lower().strip()
        results = []

        for entry in all_info:
            trait_name = str(entry.get("trait", "")).lower()
            gwas_id = str(entry.get("id", "")).lower()

            # Match trait name or ID or known abbreviations
            match = keyword_lower in trait_name or keyword_lower in gwas_id
            if not match:
                # Check abbreviations
                abbr_map = {
                    "bmi": "body mass index", "t2d": "type 2 diabetes",
                    "hdl": "hdl cholesterol", "ldl": "ldl cholesterol",
                    "cad": "coronary artery", "chd": "coronary", "sbp": "systolic blood",
                    "af": "atrial fibrillation", "ra": "rheumatoid",
                    "crp": "c-reactive protein",
                }
                expanded = abbr_map.get(keyword_lower, "")
                if expanded and expanded in trait_name:
                    match = True

            if not match:
                continue

            # Population filter
            pop = str(entry.get("population", "")).upper()
            if population != "all" and population.upper() not in pop:
                continue

            # Sample size
            n = int(entry.get("sample_size", 0) or 0)
            if n < min_sample_size:
                continue

            results.append({
                "id": str(entry.get("id", "")),
                "trait": str(entry.get("trait", "")),
                "author": str(entry.get("author", "")),
                "year": int(entry.get("year", 0) or 0),
                "sample_size": n,
                "n_snp": int(entry.get("nsnp", 0) or 0),
                "population": str(entry.get("population", "")),
                "source": "ieu",
                "unit": str(entry.get("unit", "")),
                "build": str(entry.get("build", "")),
                "pmid": str(entry.get("pmid", "")) or None,
                "url": None,
                "category": str(entry.get("category", "")),
            })

        # Sort by sample size descending
        results.sort(key=lambda x: x["sample_size"], reverse=True)
        return results[:max_results]

    # ------------------------------------------------------------------
    # GWAS Data Retrieval
    # ------------------------------------------------------------------

    def tophits(
        self,
        gwas_id: str,
        pval_threshold: Optional[float] = None,
        clump: bool = True,
        population: str = "EUR",
    ) -> pd.DataFrame:
        """Get top hits from a GWAS.

        Args:
            gwas_id: GWAS dataset ID
            pval_threshold: P-value threshold (e.g. 5e-8)
            clump: Whether to perform LD clumping on server side
            population: LD reference population (EUR/EAS/AMR/SAS/AFR)

        Returns:
            DataFrame with columns: rsid, chr, position, ea, oa, eaf, beta, se, p, n
        """
        # Check cache first
        cache_key = f"v2_{gwas_id}_tophits_{clump}_{population}_{pval_threshold!r}"
        cached = self._load_cache(cache_key)
        if cached is not None:
            return cached

        # The modern OpenGWAS API requires POST with a JSON body and `id`
        # supplied as a list (GET returns 405 Method Not Allowed).
        payload: Dict[str, Any] = {
            "id": [gwas_id],
            "clump": 1 if clump else 0,
            "pop": population,
        }
        if pval_threshold is not None:
            payload["pval"] = pval_threshold

        resp = self._http.post(
            f"{API_BASE}/tophits",
            headers={**self.headers, "Content-Type": "application/json"},
            json=payload,
        )
        resp.raise_for_status()

        df = self._parse_response_to_df(resp.json())
        self._save_cache(cache_key, df)
        return df

    def associations(
        self,
        gwas_id: str,
        variants: List[str],
        proxies: bool = False,
        population: str = "EUR",
    ) -> pd.DataFrame:
        """Get variant-trait associations for specific SNPs.

        Args:
            gwas_id: GWAS dataset ID
            variants: List of rsIDs (e.g. ["rs11206510", "rs4977574"])
            proxies: Whether to include LD proxies for missing variants
            population: LD reference population

        Returns:
            DataFrame with association results
        """
        # Hash the complete query in _cache_path. A truncated variant prefix
        # can alias different instrument sets; population/proxy settings are
        # also part of the identity. v2 avoids reusing historical collisions.
        cache_key = 'v2_associations_' + json.dumps(
            [gwas_id, sorted(set(variants)), bool(proxies), population],
            separators=(',', ':'),
        )
        cached = self._load_cache(cache_key)
        if cached is not None:
            return cached

        # Modern OpenGWAS API: POST only, `id` as a list, variants under the
        # `variant` key (accepts rsid / chr:pos / chr:pos1-pos2).
        # The API enforces N(id) * N(variant) <= 64 per request, so chunk.
        max_variants = max(1, 64 // max(1, 1))  # 1 id -> 64 variants per call
        frames: List[pd.DataFrame] = []
        for start in range(0, len(variants), max_variants):
            chunk = variants[start:start + max_variants]
            payload = {
                "id": [gwas_id],
                "variant": chunk,
                "proxies": 1 if proxies else 0,
                "pop": population,
            }
            resp = self._http.post(
                f"{API_BASE}/associations",
                headers={**self.headers, "Content-Type": "application/json"},
                json=payload,
            )
            resp.raise_for_status()
            chunk_df = self._parse_response_to_df(resp.json())
            if len(chunk_df) > 0:
                frames.append(chunk_df)

        df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=STANDARD_COLS)
        self._save_cache(cache_key, df)
        return df

    def associations_by_chrpos(
        self,
        gwas_id: str,
        chr_pos_pairs: List[Tuple[int, int]],
    ) -> pd.DataFrame:
        """Get associations by chromosome:position pairs.

        Args:
            gwas_id: GWAS dataset ID
            chr_pos_pairs: List of (chromosome, position) tuples

        Returns:
            DataFrame with association results
        """
        chrpos_list = [f"{c}:{p}" for c, p in chr_pos_pairs]
        payload = {
            "id": [gwas_id],
            "variant": chrpos_list,
        }
        resp = self._http.post(
            f"{API_BASE}/associations",
            headers={**self.headers, "Content-Type": "application/json"},
            json=payload,
        )
        resp.raise_for_status()
        return self._parse_response_to_df(resp.json())

    def associations_in_region(
        self,
        gwas_id: str,
        region: str,  # "chr:start-end", e.g. "1:55000000-56000000"
    ) -> pd.DataFrame:
        """Get all associations within a genomic region.

        Args:
            gwas_id: GWAS dataset ID
            region: Genomic region string "chr:start-end"

        Returns:
            DataFrame with association results in the region
        """
        payload = {
            "id": [gwas_id],
            "variant": [region],
        }
        resp = self._http.post(
            f"{API_BASE}/associations",
            headers={**self.headers, "Content-Type": "application/json"},
            json=payload,
        )
        resp.raise_for_status()
        return self._parse_response_to_df(resp.json())

    def phewas(
        self,
        variants: Optional[List[str]] = None,
        chr_pos_pairs: Optional[List[Tuple[int, int]]] = None,
        regions: Optional[List[str]] = None,
        pval_threshold: Optional[float] = None,
    ) -> List[Dict[str, Any]]:
        """Phenome-wide scan: find all trait associations for given variants.

        Args:
            variants: List of rsIDs
            chr_pos_pairs: List of (chr, pos) tuples
            regions: List of region strings
            pval_threshold: Filter by p-value

        Returns:
            List of association dicts across all GWAS in the database
        """
        payload: Dict[str, Any] = {}
        if variants:
            payload["rsid"] = variants
        if chr_pos_pairs:
            payload["chrpos"] = [f"{c}:{p}" for c, p in chr_pos_pairs]
        if regions:
            payload["cprange"] = regions
        if pval_threshold is not None:
            payload["pval"] = pval_threshold

        resp = self._http.post(
            f"{API_BASE}/phewas",
            headers={**self.headers, "Content-Type": "application/json"},
            json=payload,
        )
        resp.raise_for_status()
        return resp.json()

    def ld_clump(
        self,
        variants: List[str],
        population: str = "EUR",
        pval_threshold: Optional[float] = None,
        pvals: Optional[List[float]] = None,
        clump_kb: int = 10000,
        clump_r2: float = 0.001,
    ) -> List[str]:
        """Perform LD clumping via 1000 Genomes reference.

        Args:
            variants: List of rsIDs
            population: Reference population
            pval_threshold: Only return variants with p < threshold
            pvals: One association P value for each variant, in the same order
            clump_kb: Requested LD clumping window, in kilobases
            clump_r2: Requested reference-panel correlation threshold

        Returns:
            List of pruned rsIDs
        """
        if pvals is None or len(pvals) != len(variants):
            raise ValueError("LD clumping requires one association P value per variant")
        if clump_kb <= 0 or not 0 < clump_r2 <= 1:
            raise ValueError("Invalid LD clumping window or r2")
        payload = {
            "rsid": variants,
            "pval": [float(p) for p in pvals],
            "kb": clump_kb,
            "r2": clump_r2,
            "pop": population,
        }
        if pval_threshold is not None:
            payload["pthresh"] = pval_threshold

        resp = self._http.post(
            f"{API_BASE}/ld/clump",
            headers={**self.headers, "Content-Type": "application/json"},
            json=payload,
        )
        resp.raise_for_status()

        # Response format varies; typical is a list of rsids
        result = resp.json()
        if isinstance(result, list):
            return result
        if isinstance(result, dict):
            return result.get("rsid", result.get("clumped_variants", []))
        return []

    def ld_matrix(
        self,
        variants: List[str],
        population: str = "EUR",
    ) -> Tuple[np.ndarray, List[str]]:
        """Get LD correlation matrix for a list of variants.

        Args:
            variants: List of rsIDs (max ~500)
            population: Reference population

        Returns:
            (LD matrix as numpy array, ordered list of rsIDs)
        """
        if len(variants) > 500:
            raise ValueError(f"LD matrix supports max 500 variants, got {len(variants)}")

        payload = {
            "rsid": variants,
            "pop": population,
        }
        resp = self._http.post(
            f"{API_BASE}/ld/matrix",
            headers={**self.headers, "Content-Type": "application/json"},
            json=payload,
        )
        resp.raise_for_status()

        result = resp.json()
        # Response is typically {"variants": [...], "matrix": [[...]]}
        if isinstance(result, dict):
            ordered_variants = result.get("variants", variants)
            matrix = np.array(result.get("matrix", []))
            return matrix, ordered_variants
        return np.array([]), variants

    # ------------------------------------------------------------------
    # Convenience: full GWAS download
    # ------------------------------------------------------------------

    def fetch_full_gwas(
        self,
        gwas_id: str,
        snp_list: Optional[List[str]] = None,
        pval_threshold: float = 5e-8,
        use_tophits: bool = True,
        population: str = "EUR",
    ) -> pd.DataFrame:
        """Download GWAS summary statistics for MR analysis.

        This is the main entry point for fetching data to feed into
        the MR pipeline. Explicit variant queries retain associations regardless
        of outcome significance; top-hit discovery is a separate path.

        Args:
            gwas_id: GWAS dataset ID
            snp_list: Specific SNPs to include (optional)
            pval_threshold: P-value threshold for top hits
            use_tophits: Use tophits endpoint (clumped) vs full associations
            population: LD reference population

        Returns:
            DataFrame with columns: rsid, chr, position, ea, oa, eaf, beta, se, p, n
        """
        if snp_list is not None:
            if not snp_list:
                raise ValueError('An explicit SNP list must not be empty')
            # Do not select instruments again on the outcome. Do not replace a
            # failed requested-association query with unrelated top hits.
            assoc = self.associations(gwas_id, snp_list, population=population)
            assoc = assoc[assoc['rsid'].isin(snp_list)].drop_duplicates('rsid')
            if assoc.empty:
                raise RuntimeError(f'No requested associations retrieved for {gwas_id}')
            assoc = assoc.reset_index(drop=True)
            returned = set(assoc['rsid'].astype(str))
            assoc.attrs['retrieval_query'] = {
                'kind':'requested-associations', 'dataset_id':gwas_id,
                'requested_snps':list(dict.fromkeys(snp_list)),
                'snp_status':{s:('retrieved' if s in returned else 'not_returned') for s in dict.fromkeys(snp_list)},
                'population':population, 'proxies':False,
                'outcome_pvalue_filter_applied':False,
            }
            return assoc

        dfs = []

        # Get top hits (genome-wide significant, optionally clumped)
        if use_tophits:
            try:
                th = self.tophits(gwas_id, pval_threshold=pval_threshold, population=population)
                if len(th) > 0:
                    dfs.append(th)
            except Exception as e:
                logger.warning(f"tophits failed for {gwas_id}: {e}")

        if not dfs:
            raise RuntimeError(f"No data retrieved for {gwas_id}")

        # Concatenate and deduplicate
        df = pd.concat(dfs, ignore_index=True)
        df = df.drop_duplicates(subset=["rsid"], keep="first")
        df = df[df["p"] < pval_threshold] if "p" in df.columns else df

        return df

    # ------------------------------------------------------------------
    # Caching
    # ------------------------------------------------------------------

    def _cache_path(self, key: str) -> Path:
        import hashlib
        h = hashlib.sha256(key.encode()).hexdigest()[:16]
        return self.cache_dir / f"{h}.parquet"

    def _load_cache(self, key: str) -> Optional[pd.DataFrame]:
        path = self._cache_path(key)
        if path.exists():
            try:
                df = pd.read_parquet(path)
                logger.debug(f"Cache hit: {key}")
                return df
            except Exception:
                pass
        return None

    def _save_cache(self, key: str, df: pd.DataFrame):
        path = self._cache_path(key)
        try:
            df.to_parquet(path, index=False)
            logger.debug(f"Cached: {key}")
        except Exception as e:
            logger.warning(f"Cache write failed: {e}")

    def cache_stats(self) -> Dict[str, Any]:
        """Return cache statistics."""
        files = list(self.cache_dir.glob("*.parquet"))
        total_size = sum(f.stat().st_size for f in files)
        return {
            "cache_dir": str(self.cache_dir),
            "n_files": len(files),
            "total_size_mb": round(total_size / (1024 * 1024), 2),
        }

    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------

    def _parse_response_to_df(self, data: Any) -> pd.DataFrame:
        """Parse API response into standardized DataFrame.

        The OpenGWAS API returns tabular data in various formats.
        This normalizes to our standard column set.
        """
        if isinstance(data, pd.DataFrame):
            return data

        if isinstance(data, str):
            # Sometimes API returns raw text/CSV
            try:
                return pd.read_csv(pd.StringIO(data), sep="\t")
            except Exception:
                return pd.DataFrame()

        if isinstance(data, list):
            if len(data) == 0:
                return pd.DataFrame(columns=STANDARD_COLS)
            if isinstance(data[0], list):
                # [header_row, ...data_rows] format
                cols = [c.lower() for c in data[0]]
                rows = data[1:]
                df = pd.DataFrame(rows, columns=cols)
            elif isinstance(data[0], dict):
                df = pd.DataFrame(data)
            else:
                return pd.DataFrame(columns=STANDARD_COLS)
        elif isinstance(data, dict):
            # Nested response
            if "results" in data:
                df = pd.DataFrame(data["results"])
            elif "data" in data:
                return self._parse_response_to_df(data["data"])
            else:
                return pd.DataFrame([data])
        else:
            return pd.DataFrame(columns=STANDARD_COLS)

        # Normalize column names
        col_map = {
            "chr": "chr", "chromosome": "chr",
            "position": "position", "pos": "position", "bp": "position",
            "effect_allele": "ea", "ea": "ea",
            "other_allele": "oa", "oa": "oa", "nea": "oa",
            "eaf": "eaf", "effect_allele_frequency": "eaf",
            "beta": "beta", "effect": "beta",
            "se": "se", "standard_error": "se",
            "p": "p", "pval": "p", "p_value": "p",
            "n": "n", "sample_size": "n", "samplesize": "n",
        }
        df = df.rename(columns={k: v for k, v in col_map.items() if k in df.columns})

        # Ensure required columns exist
        for col in ["rsid", "beta", "se", "p"]:
            if col not in df.columns:
                logger.warning(f"Column {col} missing in GWAS response")
                df[col] = np.nan if col != "rsid" else ""

        # Convert numeric columns
        for col in ["beta", "se", "p", "eaf", "n"]:
            if col in df.columns:
                df[col] = pd.to_numeric(df[col], errors="coerce")

        return df

    def close(self):
        """Close the HTTP client."""
        self._http.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()
