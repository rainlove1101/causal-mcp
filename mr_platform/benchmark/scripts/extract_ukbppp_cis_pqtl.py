#!/usr/bin/env python
"""Extract cis-pQTL rows and distance-pruned instruments from UKB-PPP tar files.

The UKB-PPP discovery files are distributed as one tar per protein, containing
one gzipped file per chromosome. The summary-statistic `ID` field uses
chr:pos:allele0:allele1:... coordinates; this script uses that position for
OpenGWAS-compatible downstream matching.

Usage from mr_platform/:
    python benchmark/scripts/extract_ukbppp_cis_pqtl.py --gene PCSK9
    python benchmark/scripts/extract_ukbppp_cis_pqtl.py --gene IL6R
"""

from __future__ import annotations

import argparse
import gzip
import sys
import tarfile
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from mr_analysis_mcp.engine.iv_selection import select_instruments  # noqa: E402


RAW = ROOT / "data" / "external_pqtl" / "ukb_ppp"
OUT = ROOT / "data" / "external_pqtl" / "processed"
TABLES = ROOT / "results" / "tables"


GENES = {
    "PCSK9": {
        "tar": "PCSK9_Q8NBP7_OID20235_v1_Cardiometabolic.tar",
        "member_prefix": "discovery_chr1_",
        "chr": 1,
        "start": 54_500_000,
        "end": 56_500_000,
    },
    "IL6R": {
        "tar": "IL6R_P08887_OID20385_v1_Cardiometabolic.tar",
        "member_prefix": "discovery_chr1_",
        "chr": 1,
        "start": 153_400_000,
        "end": 155_500_000,
    },
}


def _p_from_log10(logp: float) -> float:
    if logp >= 300:
        return 1e-300
    return 10 ** (-logp)


def extract_gene(gene: str) -> pd.DataFrame:
    spec = GENES[gene]
    tar_path = RAW / spec["tar"]
    if not tar_path.exists():
        raise FileNotFoundError(f"Missing {tar_path}; run download_pqtl_data.py first.")

    rows = []
    with tarfile.open(tar_path) as tf:
        members = [m for m in tf.getmembers() if spec["member_prefix"] in m.name]
        if not members:
            raise FileNotFoundError(f"No {spec['member_prefix']} member found in {tar_path}")
        member = members[0]
        with gzip.GzipFile(fileobj=tf.extractfile(member)) as gz:
            header = gz.readline().decode("utf-8").split()
            idx = {name: i for i, name in enumerate(header)}
            for raw in gz:
                parts = raw.decode("utf-8").split()
                variant_id = parts[idx["ID"]]
                fields = variant_id.split(":")
                if len(fields) < 4:
                    continue
                chrom = int(fields[0])
                pos = int(fields[1])
                if chrom != spec["chr"] or not (spec["start"] <= pos <= spec["end"]):
                    continue
                allele0 = fields[2].upper()
                allele1 = fields[3].upper()
                logp = float(parts[idx["LOG10P"]])
                rows.append(
                    {
                        "rsid": f"{chrom}:{pos}",
                        "variant_id": variant_id,
                        "chr": chrom,
                        "pos": pos,
                        "ea": allele1,
                        "oa": allele0,
                        "eaf": float(parts[idx["A1FREQ"]]),
                        "beta": float(parts[idx["BETA"]]),
                        "se": float(parts[idx["SE"]]),
                        "pval": _p_from_log10(logp),
                        "log10p": logp,
                        "n": int(float(parts[idx["N"]])),
                        "info": float(parts[idx["INFO"]]),
                        "source": "UKB-PPP European discovery",
                        "gene": gene,
                    }
                )

    if not rows:
        raise RuntimeError(f"No cis rows extracted for {gene}")
    df = pd.DataFrame(rows).sort_values("pval").reset_index(drop=True)
    return df


def make_instruments(df: pd.DataFrame, p_threshold: float, clump_kb: int) -> pd.DataFrame:
    selected = select_instruments(
        df,
        p_threshold=p_threshold,
        ld_clump_kb=clump_kb,
        f_stat_threshold=10,
        steiger_filter=False,
        clumping="distance",
        chr_col="chr",
        pos_col="pos",
        pval_col="pval",
    )
    inst = pd.DataFrame(selected["instruments"])
    if inst.empty:
        return inst
    return inst.merge(df[["rsid", "variant_id", "oa", "eaf", "n", "log10p", "source", "gene"]], on="rsid", how="left")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gene", choices=sorted(GENES), required=True)
    parser.add_argument("--p-threshold", type=float, default=5e-8)
    parser.add_argument("--clump-kb", type=int, default=250)
    args = parser.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)

    cis = extract_gene(args.gene)
    inst = make_instruments(cis, args.p_threshold, args.clump_kb)

    cis_path = OUT / f"{args.gene.lower()}_ukbppp_cis_pqtl.csv"
    inst_path = OUT / f"{args.gene.lower()}_ukbppp_cis_instruments.csv"
    cis.to_csv(cis_path, index=False)
    inst.to_csv(inst_path, index=False)

    summary = {
        "gene": args.gene,
        "source": "UKB-PPP European discovery",
        "n_cis_variants": len(cis),
        "n_p_5e_8": int((cis["pval"] < 5e-8).sum()),
        "n_distance_pruned_instruments": len(inst),
        "top_variant": cis.iloc[0]["variant_id"],
        "top_log10p": float(cis.iloc[0]["log10p"]),
        "top_beta": float(cis.iloc[0]["beta"]),
        "top_se": float(cis.iloc[0]["se"]),
        "cis_csv": str(cis_path),
        "instrument_csv": str(inst_path),
    }
    summary_path = TABLES / f"{args.gene.lower()}_ukbppp_pqtl_extraction_summary.csv"
    pd.DataFrame([summary]).to_csv(summary_path, index=False)

    print(f"cis -> {cis_path}")
    print(f"instruments -> {inst_path}")
    print(f"summary -> {summary_path}")
    print(pd.DataFrame([summary]).to_string(index=False))


if __name__ == "__main__":
    main()
