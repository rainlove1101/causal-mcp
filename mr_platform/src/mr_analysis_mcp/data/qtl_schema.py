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
        for name in ("eaf", "pval", "chr", "pos", "is_cis"):
            arr = getattr(self, name)
            if arr is not None and len(arr) != n:
                raise ValueError(f"{name} length {len(arr)} != n_rsids {n}")
        self.rsids = [str(v).strip() for v in self.rsids]
        if len(set(self.rsids)) != n or any(v.lower() in {'','nan','none'} for v in self.rsids):
            raise ValueError("QTL variant IDs must be nonempty and unique")
        self.beta = np.asarray(self.beta,dtype=float)
        self.se = np.asarray(self.se,dtype=float)
        if not np.isfinite(self.beta).all() or not np.isfinite(self.se).all() or (self.se <= 0).any():
            raise ValueError("QTL effects must be finite and standard errors strictly positive")
        self.ea = np.char.upper(np.char.strip(np.asarray(self.ea,dtype=str)))
        self.oa = np.char.upper(np.char.strip(np.asarray(self.oa,dtype=str)))
        if (not np.isin(self.ea,list('ACGT')).all() or not np.isin(self.oa,list('ACGT')).all()
                or (self.ea == self.oa).any()):
            raise ValueError("QTL inputs require distinct biallelic SNP alleles")
        for name in ("pval", "eaf"):
            arr = getattr(self,name)
            if arr is not None:
                arr = np.asarray(arr,dtype=float)
                if not np.isfinite(arr).all() or ((arr < 0) | (arr > 1)).any():
                    raise ValueError(f"QTL {name} must be finite and within [0,1]")
                setattr(self,name,arr)

    @property
    def n_variants(self) -> int:
        return len(self.rsids)

    def cis_only(self, window_kb: Optional[int] = None, tss: Optional[int] = None,
                 gene_chromosome: Optional[str | int] = None) -> "QTLAssociation":
        """Filter by an explicit chromosome/TSS window or declared source flags.

        Source flags are a separate mode, used only when no coordinate window
        is requested. A requested window never falls back to flags or all rows.
        """
        if window_kb is None:
            if self.is_cis is None:
                raise ValueError("cis filtering requires source flags or an explicit chromosome/TSS window")
            mask = np.asarray(self.is_cis, dtype=bool)
            scope = {"method":"declared-source-flags", "coordinate_window_applied":False}
        else:
            if isinstance(window_kb, bool) or int(window_kb) != window_kb or window_kb < 0:
                raise ValueError("cis_window_kb must be a nonnegative integer")
            if tss is None or isinstance(tss, bool) or int(tss) != tss or tss < 1 or gene_chromosome is None:
                raise ValueError("cis window requires a positive integer tss and explicit gene_chromosome")
            if self.chr is None or self.pos is None:
                raise ValueError("cis window requires chromosome and position for every variant")
            def chromosome(value):
                label = str(value).strip().upper()
                if label.startswith('CHR'): label = label[3:]
                if label.endswith('.0'): label = label[:-2]
                if label == 'M': label = 'MT'
                if label not in {str(i) for i in range(1,23)} | {'X','Y','MT'}:
                    raise ValueError("Invalid chromosome for cis window")
                return label
            target = chromosome(gene_chromosome)
            chromosomes = np.asarray([chromosome(c) for c in self.chr])
            positions = np.asarray(self.pos, dtype=float)
            if not np.isfinite(positions).all() or (positions < 1).any() or (positions != np.floor(positions)).any():
                raise ValueError("cis window requires finite positive integer variant positions")
            start, end = max(1, int(tss)-int(window_kb)*1000), int(tss)+int(window_kb)*1000
            mask = (chromosomes == target) & (positions >= start) & (positions <= end)
            scope = {"method":"chromosome-and-TSS-window", "coordinate_window_applied":True,
                     "gene_chromosome":target,"tss":int(tss),"window_kb":int(window_kb),
                     "start_inclusive":start,"end_inclusive":end}
        result = self._subset(mask)
        result.metadata['cis_filter'] = dict(scope, requested=True, applied=True,
                                             n_before=self.n_variants, n_after=result.n_variants)
        return result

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
    # Tuples make canonical-column precedence stable across Python hash seeds.
    "rsid": ("rsid", "rsids", "snp", "variant_id", "snpid", "rs_id"),
    "beta": ("beta", "effect", "b", "slope", "estimate"),
    "se": ("se", "standard_error", "standarderror", "slope_se", "sebeta"),
    "ea": ("ea", "effect_allele", "effectallele", "a1", "alt", "assessed_allele"),
    "oa": ("oa", "other_allele", "otherallele", "a2", "ref", "nea"),
    # MAF has no effect-allele orientation and cannot resolve a palindrome.
    "eaf": ("eaf", "effect_allele_frequency"),
    "pval": ("pval", "p", "pvalue", "p_value", "pval_nominal"),
    "chr": ("chr", "chromosome", "chrom", "#chrom"),
    "pos": ("pos", "position", "bp", "base_pair_location"),
}


def _resolve_columns(df: pd.DataFrame, column_map: Optional[dict[str, str]] = None) -> dict[str, str]:
    """Map columns deterministically, with canonical names before aliases.

    A minor-allele frequency alone does not identify the effect-allele
    frequency; callers must supply an allele-specific frequency explicitly.
    """
    lower = {str(c).lower(): c for c in df.columns}
    if len(lower) != len(df.columns):
        raise ValueError("Case-insensitive duplicate QTL column names require normalization")
    column_map = column_map or {}
    if any(k not in _COLUMN_ALIASES for k in column_map):
        raise ValueError("Unknown canonical QTL field in column_map")

    def equivalent(first, second, field_name):
        a, b = df[first], df[second]
        if field_name in {"beta", "se", "eaf", "pval", "pos"}:
            try:
                return bool(np.allclose(pd.to_numeric(a), pd.to_numeric(b), rtol=1e-12, atol=0, equal_nan=True))
            except (TypeError, ValueError):
                return False
        a, b = a.astype(str).str.strip(), b.astype(str).str.strip()
        if field_name in {"ea", "oa"}:a, b = a.str.upper(), b.str.upper()
        return bool(a.equals(b))

    mapping: dict[str, str] = {}
    for field_name, aliases in _COLUMN_ALIASES.items():
        if field_name in column_map:
            column = column_map[field_name]
            if column not in df.columns:
                raise ValueError(f"QTL column_map source column not found: {column}")
            if field_name == "eaf" and str(column).lower() == "maf":
                raise ValueError("MAF requires allele orientation; supply a converted effect-allele frequency column")
            mapping[field_name] = column
            continue
        candidates = [lower[alias] for alias in aliases if alias in lower]
        if not candidates:continue
        # AF/freq are source-dependent. They never supply EAF implicitly, and
        # conflicting values require an explicit declaration even beside EAF.
        comparison = candidates + ([lower[x] for x in ("af", "freq") if x in lower] if field_name == "eaf" else [])
        if any(not equivalent(candidates[0], other, field_name) for other in comparison[1:]):
            raise ValueError(f"Conflicting QTL columns for {field_name}: {comparison}; supply an explicit column_map")
        mapping[field_name] = candidates[0]
    return mapping


def qtl_from_dataframe(
    df: pd.DataFrame,
    feature_id: str,
    qtl_type: str,
    source: str,
    sample_size: Optional[int] = None,
    tissue: Optional[str] = None,
    column_map: Optional[dict[str, str]] = None,
) -> QTLAssociation:
    """Build a QTLAssociation from an arbitrary summary-stat DataFrame.

    Column names are matched case-insensitively against known aliases for
    each supported source, so deCODE/UKB-PPP/GTEx/eQTLGen files load without
    manual renaming.
    """
    cols = _resolve_columns(df, column_map=column_map)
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
        metadata={"column_mapping":dict(cols),
                  "frequency_semantics":"effect_allele_frequency" if "eaf" in cols else "unavailable; MAF/AF/freq not inferred",
                  "explicit_column_map":dict(column_map or {})},
    )
