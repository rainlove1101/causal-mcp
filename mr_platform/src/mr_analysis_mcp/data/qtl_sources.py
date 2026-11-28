"""Adapters that read locally-downloaded QTL files into the unified schema.

Each source ships idiosyncratic column names and file layouts; these
adapters normalise them via qtl_schema.qtl_from_dataframe. Files are read
from a directory passed at call time (e.g. --pqtl-dir), keeping large
external datasets out of the repository.

Supported source layouts (auto-detected by directory/file naming):
    deCODE      <dir>/<GENE>.txt|.tsv|.gz   (Ferkingstad 2021 pQTL)
    UKB-PPP     <dir>/<GENE>.tsv|.gz        (Sun 2023 pQTL)
    GTEx        <dir>/<GENE>.tsv            (eQTL, per-tissue)
    eQTLGen     <dir>/<GENE>.tsv            (blood eQTL)
    GoDMC       <dir>/<CPG>.tsv             (mQTL)
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional
from copy import deepcopy
import json
from numbers import Real

import pandas as pd

from mr_analysis_mcp.data.qtl_schema import QTLAssociation, qtl_from_dataframe
from mr_analysis_mcp.data.table_io import read_association_table
from mr_analysis_mcp.data.source_metadata import with_source_metadata, declared_data_mode, is_synthetic_mode

_SOURCE_QTL_TYPE = {
    "decode": "pqtl",
    "ukb-ppp": "pqtl",
    "ukb_ppp": "pqtl",
    "gtex": "eqtl",
    "eqtlgen": "eqtl",
    "godmc": "mqtl",
}

def _scientific_declarations(metadata):
    """Normalize equivalent source names and validate feature-level declarations."""
    metadata = deepcopy(metadata)
    if not isinstance(metadata, dict):
        raise ValueError('Source metadata must be an object')
    if 'provenance' in metadata:
        metadata['provenance'] = _scientific_declarations(metadata['provenance'])
    for key in ['source', 'source_family']:
        if metadata.get(key) is not None:
            if not isinstance(metadata[key], str) or not metadata[key].strip():
                raise ValueError(f'Declared {key} must be a nonempty string')
            metadata[key] = str(metadata[key]).strip().lower().replace('_', '-')
    if metadata.get('source_family') is not None:
        family = metadata.pop('source_family')
        if metadata.get('source') is not None and metadata['source'] != family:
            raise ValueError('Conflicting source metadata field: source/source_family')
        metadata['source'] = family
    if metadata.get('sample_size') is not None:
        n = metadata['sample_size']
        if isinstance(n, bool) or not isinstance(n, Real) or not float(n).is_integer() or n < 3:
            raise ValueError('Declared sample_size must be an integer >= 3')
        metadata['sample_size'] = int(n)
    # Missing values are unknown, not a contradictory scientific declaration.
    return {k:v for k,v in metadata.items() if v is not None}


def _read_table(path: Path) -> pd.DataFrame:
    return read_association_table(path)


def _find_feature_file(directory: Path, feature_id: str) -> Optional[Path]:
    """Locate a feature's file by stem (case-insensitive), any extension."""
    target = feature_id.lower()
    for path in directory.iterdir():
        if path.is_file() and path.suffix.lower() in ('.csv', '.tsv', '.txt', '.gz') and path.stem.lower().split(".")[0] == target:
            return path
    return None


def load_qtl(
    directory: str | Path,
    feature_id: str,
    source: str,
    qtl_type: Optional[str] = None,
    tissue: Optional[str] = None,
    sample_size: Optional[int] = None,
    cis_window_kb: Optional[int] = None,
    tss: Optional[int] = None,
    column_map: Optional[dict[str, str]] = None,
    gene_chromosome: Optional[str | int] = None,
    data_mode: Optional[str] = None,
    provenance: Optional[dict] = None,
    allow_demo: bool = False,
) -> QTLAssociation:
    """Load one feature's QTL summary stats from a local source directory.

    Raises FileNotFoundError if the directory or feature file is absent, so
    callers can fall back to ``skipped_external`` cleanly.
    """
    directory = Path(directory)
    if not directory.is_dir():
        raise FileNotFoundError(f"QTL directory not found: {directory}")

    src_key = source.strip().lower().replace('_', '-')
    qtl_type = qtl_type or _SOURCE_QTL_TYPE.get(src_key)
    if qtl_type is None:
        raise ValueError(f"Unknown source {source!r}; pass qtl_type explicitly")

    path = _find_feature_file(directory, feature_id)
    if path is None:
        raise FileNotFoundError(
            f"No file for feature {feature_id!r} in {directory} "
            f"(expected {feature_id}.tsv/.txt/.csv[.gz])"
        )

    df = _read_table(path)
    df.attrs = _scientific_declarations(df.attrs)
    # Origin declarations must survive this entry point just as they do the
    # general importer. File location/source-adapter names are not origins.
    for sidecar in dict.fromkeys([path.with_name(path.name + '.metadata.json'), path.with_suffix('.metadata.json')]):
        if sidecar.is_file():
            df = with_source_metadata(df, _scientific_declarations(json.loads(sidecar.read_text(encoding='utf8'))))
    df = with_source_metadata(df, _scientific_declarations(provenance or {}))
    declarations = _scientific_declarations({'source':src_key,'qtl_type':qtl_type,
                                             'sample_size':sample_size,'tissue':tissue,'feature_id':feature_id})
    df = with_source_metadata(df, declarations)
    if data_mode is not None:
        df = with_source_metadata(df, {'data_mode': data_mode})
    mode = declared_data_mode(df)
    if is_synthetic_mode(mode) and not allow_demo:
        raise ValueError('Declared synthetic/demo/simulation QTL inputs require allow_demo=true')
    df.attrs['provenance']['data_mode'] = mode
    qtl = qtl_from_dataframe(
        df, feature_id=feature_id, qtl_type=qtl_type, source=df.attrs['provenance']['source'],
        sample_size=df.attrs['provenance'].get('sample_size'),
        tissue=df.attrs['provenance'].get('tissue'), column_map=column_map,
    )
    qtl.metadata['provenance'] = deepcopy(df.attrs['provenance'])
    if cis_window_kb is not None:
        qtl = qtl.cis_only(window_kb=cis_window_kb, tss=tss, gene_chromosome=gene_chromosome)
    else:
        qtl.metadata['cis_filter'] = {'requested':False,'applied':False,'reason':'not_requested',
                                      'n_before':qtl.n_variants,'n_after':qtl.n_variants}
    return qtl


def list_available_features(directory: str | Path) -> list[str]:
    """List feature ids (file stems) available in a QTL directory."""
    directory = Path(directory)
    if not directory.is_dir():
        return []
    feats = set()
    for path in directory.iterdir():
        if path.is_file() and path.suffix.lower() in (".tsv", ".txt", ".csv", ".gz"):
            feats.add(path.stem.split(".")[0])
    return sorted(feats)
