"""Validated local summary-statistic imports and durable tool-call records."""
from __future__ import annotations

import hashlib
import json
import os
import threading
from pathlib import Path

import numpy as np
import pandas as pd

_audit_lock = threading.Lock()


def digest(value) -> str:
    return hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=False,
                                     allow_nan=False, default=str).encode("utf-8")).hexdigest()


def redact(value):
    if isinstance(value, dict):
        return {k: "[REDACTED]" if any(s in k.lower() for s in
                ("token", "password", "secret", "api_key", "jwt")) else redact(v)
                for k, v in value.items()}
    if isinstance(value, list):
        return [redact(v) for v in value]
    return value


def write_record(record: dict) -> str:
    directory = Path(os.environ.get("CAUSAL_MCP_AUDIT_DIR",
                                   str(Path.home() / ".mr_analysis" / "audit")))
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / "tool_calls.jsonl"
    line = json.dumps(record, ensure_ascii=False, allow_nan=False, default=str)
    with _audit_lock, path.open("a", encoding="utf-8") as handle:
        handle.write(line + "\n")
        handle.flush()
    return str(path.resolve())


def import_summary(arguments: dict) -> tuple[pd.DataFrame, dict]:
    """Read server-local CSV/TSV SNP associations, never raw expression matrices."""
    path = Path(arguments["path"]).expanduser().resolve(strict=True)
    from mr_analysis_mcp.data.table_io import read_association_table
    frame = read_association_table(path, sep="\t" if ".tsv" in path.suffixes or ".txt" in path.suffixes else ",")
    mapping = arguments.get("column_map", {})  # canonical name -> input name
    frame = frame.rename(columns={v: k for k, v in mapping.items()})
    if len({str(c).strip().casefold() for c in frame.columns}) != len(frame.columns):
        raise ValueError("Column mapping creates duplicate association columns")
    required = {"rsid", "ea", "oa", "beta", "se", "pval"}
    if missing := required - set(frame.columns):
        raise ValueError("Summary association columns missing: " + ", ".join(sorted(missing)) +
                         ". Raw GEO expression/count matrices require upstream QTL mapping.")
    if frame.empty or frame["rsid"].isna().any() or frame["rsid"].duplicated().any():
        raise ValueError("Input must contain nonempty, unique variant identifiers")
    for column in ("beta", "se", "pval"):
        frame[column] = pd.to_numeric(frame[column], errors="raise")
        if not np.isfinite(frame[column]).all():
            raise ValueError(f"Nonfinite values in {column}")
    if (frame.se <= 0).any() or ((frame.pval < 0) | (frame.pval > 1)).any():
        raise ValueError("SE must be positive and P values must be in [0, 1]")
    for column in ("ea", "oa"):
        frame[column] = frame[column].astype(str).str.upper()
        if not frame[column].isin(["A", "C", "G", "T"]).all():
            raise ValueError("Only biallelic single nucleotide variants are supported")
    if (frame.ea == frame.oa).any():
        raise ValueError("Effect and other alleles must differ")
    if "eaf" in frame:
        frame["eaf"] = pd.to_numeric(frame.eaf, errors="raise")
        if (~np.isfinite(frame.eaf) | (frame.eaf < 0) | (frame.eaf > 1)).any():
            raise ValueError("EAF must be finite and in [0, 1]")
    frame["id"] = arguments["dataset_id"]
    provenance = {k: arguments[k] for k in
                  ("dataset_id", "accession", "source_url", "genome_build", "effect_scale")}
    from mr_analysis_mcp.data.source_metadata import declared_provenance_mode, is_synthetic_mode
    provenance['data_mode'] = arguments.get('data_mode', 'unknown')
    provenance['data_mode'] = declared_provenance_mode(provenance)
    if is_synthetic_mode(provenance['data_mode']) and not arguments.get('allow_demo',False):
        raise ValueError('Declared synthetic/demo input requires allow_demo=true, including local imports.')
    provenance.update(path=str(path), sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                      retrieval_kind="local-association-file", n_variants=len(frame),column_map=dict(mapping),
                      frequency_semantics="effect_allele_frequency" if "eaf" in frame else "not_supplied")
    frame.attrs["provenance"] = provenance
    return frame, provenance
