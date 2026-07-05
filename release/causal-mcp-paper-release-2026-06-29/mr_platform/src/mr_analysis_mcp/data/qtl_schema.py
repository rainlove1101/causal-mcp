"""Unified QTL schema for multi-omics MR (pQTL / eQTL / mQTL).

A single dataclass normalises the heterogeneous column conventions of
deCODE, UKB-PPP, GTEx, eQTLGen and GoDMC into one representation that the
MR engine can consume directly.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import numpy as np
import pandas as pd

# QTL molecular layers
QTL_TYPES = ("pqtl", "eqtl", "mqtl", "sqtl")


@dataclass
class QTLAssociation:
    """One QTL dataset for a single molecular feature (protein/gene/CpG).

    Arrays are aligned by index (one entry per variant).
    """
    feature_id: str                 # gene symbol, protein UniProt, or CpG id
    qtl_type: str                   # one of QTL_TYPES
    source: str                     # deCODE / UKB-PPP / GTEx / eQTLGen / GoDMC
    rsids: list[str]
    beta: np.ndarray
    se: np.ndarray
    ea: np.ndarray                  # effect allele
    oa: np.ndarray                  # other allele
    eaf: Optional[np.ndarray] = None
    pval: Optional[np.ndarray] = None
    chr: Optional[np.ndarray] = None
    pos: Optional[np.ndarray] = None
    sample_size: Optional[int] = None
    tissue: Optional[str] = None    # for eQTL/sQTL (e.g. "Liver")
    is_cis: Optional[np.ndarray] = None  # per-variant cis/trans flag
    metadata: dict = field(default_factory=dict)

    def __post_init__(self):
        if self.qtl_type not in QTL_TYPES:
            raise ValueError(f"qtl_type must be one of {QTL_TYPES}, got {self.qtl_type!r}")
        n = len(self.rsids)
        for name in ("beta", "se", "ea", "oa"):
            arr = getattr(self, name)
            if len(arr) != n:
                raise ValueError(f"{name} length {len(arr)} != n_rsids {n}")

    @property
    def n_variants(self) -> int:
        return len(self.rsids)

    def cis_only(self, window_kb: int = 500, tss: Optional[int] = None) -> "QTLAssociation":
        """Return a copy keeping only cis variants.

        If `is_cis` is populated, uses it directly; otherwise, if a TSS and
        positions are available, keeps variants within ``window_kb`` of the TSS.
        """
        if self.is_cis is not None:
            mask = np.asarray(self.is_cis, dtype=bool)
        elif tss is not None and self.pos is not None:
            mask = np.abs(self.pos - tss) <= window_kb * 1000
        else:
            return self
        return self._subset(mask)

    def to_dataframe(self) -> pd.DataFrame:
        data = {
            "rsid": self.rsids, "beta": self.beta, "se": self.se,
            "ea": self.ea, "oa": self.oa,
        }
        if self.eaf is not None:
            data["eaf"] = self.eaf
        if self.pval is not None:
            data["pval"] = self.pval
            data["p"] = self.pval
        if self.chr is not None:
            data["chr"] = self.chr
        if self.pos is not None:
            data["pos"] = self.pos
            data["position"] = self.pos
        return pd.DataFrame(data)

    def _subset(self, mask: np.ndarray) -> "QTLAssociation":
        def sel(arr):
            return None if arr is None else np.asarray(arr)[mask]
        return QTLAssociation(
            feature_id=self.feature_id, qtl_type=self.qtl_type, source=self.source,
            rsids=[r for r, m in zip(self.rsids, mask) if m],
            beta=self.beta[mask], se=self.se[mask],
            ea=self.ea[mask], oa=self.oa[mask],
            eaf=sel(self.eaf), pval=sel(self.pval),
            chr=sel(self.chr), pos=sel(self.pos),
            sample_size=self.sample_size, tissue=self.tissue,
            is_cis=sel(self.is_cis), metadata=dict(self.metadata),
        )


# Column-name aliases per source -> canonical schema field.
_COLUMN_ALIASES = {
    "rsid": {"rsid", "rsids", "snp", "variant_id", "snpid", "rs_id"},
    "beta": {"beta", "effect", "b", "slope", "estimate"},
    "se": {"se", "standard_error", "standarderror", "slope_se", "sebeta"},
    "ea": {"ea", "effect_allele", "effectallele", "a1", "alt", "assessed_allele"},
    "oa": {"oa", "other_allele", "otherallele", "a2", "ref", "nea"},
    "eaf": {"eaf", "effect_allele_frequency", "maf", "freq", "af"},
    "pval": {"pval", "p", "pvalue", "p_value", "pval_nominal"},
    "chr": {"chr", "chromosome", "chrom", "#chrom"},
    "pos": {"pos", "position", "bp", "base_pair_location"},
}


def _resolve_columns(df: pd.DataFrame) -> dict[str, str]:
    """Map a DataFrame's actual columns to canonical field names."""
    lower = {c.lower(): c for c in df.columns}
    mapping: dict[str, str] = {}
    for field_name, aliases in _COLUMN_ALIASES.items():
        for alias in aliases:
            if alias in lower:
                mapping[field_name] = lower[alias]
                break
    return mapping


def qtl_from_dataframe(
    df: pd.DataFrame,
    feature_id: str,
    qtl_type: str,
    source: str,
    sample_size: Optional[int] = None,
    tissue: Optional[str] = None,
) -> QTLAssociation:
    """Build a QTLAssociation from an arbitrary summary-stat DataFrame.

    Column names are matched case-insensitively against known aliases for
    each supported source, so deCODE/UKB-PPP/GTEx/eQTLGen files load without
    manual renaming.
    """
    cols = _resolve_columns(df)
    missing = [f for f in ("rsid", "beta", "se", "ea", "oa") if f not in cols]
    if missing:
        raise ValueError(
            f"DataFrame missing required QTL columns {missing}; "
            f"available columns: {list(df.columns)}"
        )

    def col(name):
        return df[cols[name]].to_numpy() if name in cols else None

    return QTLAssociation(
        feature_id=feature_id, qtl_type=qtl_type, source=source,
        rsids=df[cols["rsid"]].astype(str).tolist(),
        beta=np.asarray(df[cols["beta"]], dtype=float),
        se=np.asarray(df[cols["se"]], dtype=float),
        ea=df[cols["ea"]].astype(str).to_numpy(),
        oa=df[cols["oa"]].astype(str).to_numpy(),
        eaf=col("eaf").astype(float) if "eaf" in cols else None,
        pval=col("pval").astype(float) if "pval" in cols else None,
        chr=col("chr") if "chr" in cols else None,
        pos=col("pos").astype(float) if "pos" in cols else None,
        sample_size=sample_size, tissue=tissue,
    )
