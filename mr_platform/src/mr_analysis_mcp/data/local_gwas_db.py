"""Local GWAS database — persistent, project-bundled GWAS summary statistics.

Provides high-confidence MR analysis without network access by reading from
a local directory of pre-fetched GWAS data (Parquet format). Sits in the
fallback chain between the user cache and the demo/synthetic data.

Usage::

    from mr_analysis_mcp.data.local_gwas_db import LocalGWASDB
    db = LocalGWASDB()
    df = db.load("ieu-a-300")       # -> DataFrame or None
    ids = db.list_available()       # -> ["ieu-a-2", "ieu-a-7", ...]
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Optional, List, Dict, Any

import pandas as pd

logger = logging.getLogger(__name__)

# Candidate directories searched for the local GWAS database.
# Ordered by priority: explicit env var, then relative to this file
# (works for editable installs and deployed packages).
def _default_db_dir() -> Path:
    import os
    env = os.environ.get("LOCAL_GWAS_DB")
    if env:
        return Path(env)
    # Walk up from this file to find mr_platform/data/gwas_db
    here = Path(__file__).resolve()
    for parent in here.parents:
        candidate = parent / "data" / "gwas_db"
        if candidate.is_dir():
            return candidate
    # Fallback: relative to repo root from source tree
    repo_root = here.parents[3]  # src/mr_analysis_mcp/data -> mr_platform
    return repo_root / "data" / "gwas_db"


class LocalGWASDB:
    """Read-only local database of GWAS summary statistics.

    The database is a directory of Parquet files with a JSON manifest::

        data/gwas_db/
            manifest.json
            ieu-a-2.parquet
            ieu-a-7.parquet
            ...

    Each Parquet file must contain at least the standard GWAS columns
    (rsid, chr, position, ea, oa, eaf, beta, se, p, n).
    """

    def __init__(self, db_dir: Optional[str | Path] = None):
        self.db_dir = Path(db_dir) if db_dir else _default_db_dir()
        self._manifest: Optional[Dict[str, Any]] = None

    # ------------------------------------------------------------------
    # Manifest
    # ------------------------------------------------------------------

    @property
    def manifest_path(self) -> Path:
        return self.db_dir / "manifest.json"

    @property
    def manifest(self) -> Dict[str, Any]:
        if self._manifest is None:
            if self.manifest_path.is_file():
                self._manifest = json.loads(self.manifest_path.read_text("utf-8"))
            else:
                self._manifest = {"datasets": {}, "meta": {}}
        return self._manifest

    def _save_manifest(self) -> None:
        self.db_dir.mkdir(parents=True, exist_ok=True)
        self.manifest_path.write_text(
            json.dumps(self.manifest, indent=2, default=str), "utf-8"
        )

    # ------------------------------------------------------------------
    # Query
    # ------------------------------------------------------------------

    def list_available(self) -> List[str]:
        """Return sorted list of GWAS IDs available in the local database."""
        ids = set()
        for entry in self.manifest.get("datasets", {}).values():
            ids.add(entry.get("id", ""))
        # Also scan directory for parquet files not in manifest
        if self.db_dir.is_dir():
            for path in self.db_dir.glob("*.parquet"):
                ids.add(path.stem)
        return sorted(ids - {""})

    def has(self, gwas_id: str) -> bool:
        """Check whether a GWAS dataset is available locally."""
        parquet_path = self.db_dir / f"{gwas_id}.parquet"
        return parquet_path.is_file()

    def load(self, gwas_id: str) -> Optional[pd.DataFrame]:
        """Load GWAS summary statistics from the local database.

        Returns None if the dataset is not found.
        Column names are normalised to the platform convention
        (p -> pval, position -> pos) on load.
        """
        parquet_path = self.db_dir / f"{gwas_id}.parquet"
        if not parquet_path.is_file():
            return None
        try:
            df = pd.read_parquet(parquet_path)
            from .source_metadata import with_source_metadata
            df = with_source_metadata(df, self.manifest.get('datasets', {}).get(gwas_id))
            # Normalise columns to platform convention
            if "p" in df.columns and "pval" not in df.columns:
                df = df.rename(columns={"p": "pval"})
            if "position" in df.columns and "pos" not in df.columns:
                df = df.rename(columns={"position": "pos"})
            if "b" in df.columns and "beta" not in df.columns:
                df = df.rename(columns={"b": "beta"})
            logger.info("Loaded %s from local GWAS DB (%d rows)", gwas_id, len(df))
            return df
        except ValueError:
            # Invalid or conflicting scientific declarations must not trigger
            # a fallback to another dataset or synthetic rows.
            raise
        except Exception as exc:
            logger.warning("Failed to load %s from local DB: %s", gwas_id, exc)
            return None

    def search(self, keyword: str) -> List[Dict[str, Any]]:
        """Search local database by trait keyword.

        Matches against the manifest's trait field.
        """
        keyword_lower = keyword.lower()
        results = []
        for gid, entry in self.manifest.get("datasets", {}).items():
            trait = str(entry.get("trait", "")).lower()
            if keyword_lower in trait or keyword_lower in gid.lower():
                results.append({**entry, "source": "local_db"})
        return results

    # ------------------------------------------------------------------
    # Import (populate from cache or external file)
    # ------------------------------------------------------------------

    def import_from_cache(
        self,
        cache_dir: Optional[str | Path] = None,
        id_list: Optional[List[str]] = None,
    ) -> int:
        """Import GWAS data from the OpenGWAS cache into the local database.

        Reads cached tophits/associations from ``cache_dir`` (default
        ``~/.mr_analysis/gwas_cache``), deduplicates by GWAS ID, and stores
        one Parquet file per GWAS in the local database directory.

        Args:
            cache_dir: Path to the OpenGWAS cache directory.
            id_list: If given, only import these GWAS IDs.
        Returns:
            Number of GWAS datasets imported.
        """
        if cache_dir is None:
            cache_dir = Path.home() / ".mr_analysis" / "gwas_cache"
        cache_dir = Path(cache_dir)
        if not cache_dir.is_dir():
            logger.warning("Cache directory not found: %s", cache_dir)
            return 0

        # Gather all parquet files, group by GWAS ID
        groups: Dict[str, List[pd.DataFrame]] = {}
        for parquet_path in cache_dir.glob("*.parquet"):
            try:
                df = pd.read_parquet(parquet_path)
            except Exception:
                continue
            if "id" not in df.columns or len(df) == 0:
                continue
            gid = str(df["id"].iloc[0])
            if id_list and gid not in id_list:
                continue
            groups.setdefault(gid, []).append(df)

        imported = 0
        for gid, frames in groups.items():
            combined = pd.concat(frames, ignore_index=True)
            # Deduplicate by rsid + position
            if "rsid" in combined.columns:
                combined = combined.drop_duplicates(subset=["rsid"])
            combined = combined.sort_values("p" if "p" in combined.columns else combined.columns[-1])
            combined = combined.reset_index(drop=True)

            dest = self.db_dir / f"{gid}.parquet"
            combined.to_parquet(dest, index=False)

            # Update manifest
            trait = str(combined["trait"].iloc[0]) if "trait" in combined.columns else gid
            sample_size = 0
            if "n" in combined.columns and len(combined) > 0:
                n_val = combined["n"].iloc[0]
                try:
                    sample_size = int(n_val) if pd.notna(n_val) else 0
                except (ValueError, TypeError):
                    sample_size = 0
            self.manifest.setdefault("datasets", {})[gid] = {
                "id": gid,
                "trait": trait,
                "n_rows": len(combined),
                "sample_size": sample_size,
                "columns": list(combined.columns),
            }
            imported += 1
            logger.info("Imported %s: %d rows -> %s", gid, len(combined), dest)

        self._save_manifest()
        return imported

    def import_from_dataframe(
        self, gwas_id: str, df: pd.DataFrame, trait: str = "", sample_size: int = 0
    ) -> None:
        """Import a single GWAS dataset from a DataFrame."""
        dest = self.db_dir / f"{gwas_id}.parquet"
        self.db_dir.mkdir(parents=True, exist_ok=True)
        df.to_parquet(dest, index=False)
        self.manifest.setdefault("datasets", {})[gwas_id] = {
            "id": gwas_id,
            "trait": trait,
            "n_rows": len(df),
            "sample_size": sample_size,
            "columns": list(df.columns),
        }
        self._save_manifest()

    def stats(self) -> Dict[str, Any]:
        """Return summary statistics about the local database."""
        datasets = self.manifest.get("datasets", {})
        total_rows = sum(d.get("n_rows", 0) for d in datasets.values())
        total_size = sum(
            (self.db_dir / f"{gid}.parquet").stat().st_size
            for gid in datasets
            if (self.db_dir / f"{gid}.parquet").is_file()
        )
        return {
            "db_dir": str(self.db_dir),
            "n_datasets": len(datasets),
            "total_rows": total_rows,
            "total_size_mb": round(total_size / (1024 * 1024), 2),
            "ids": sorted(datasets.keys()),
        }
