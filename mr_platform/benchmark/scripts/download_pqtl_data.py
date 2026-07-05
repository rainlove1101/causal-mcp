#!/usr/bin/env python
"""Locate and download pQTL data needed for the drug-target case study.

The script records public metadata for UKB-PPP PCSK9/IL6R files and can
download them when a Synapse personal access token is supplied. deCODE's public
download portal uses a form and reCAPTCHA, so this script records the official
access URLs but does not bypass the form.

Usage from mr_platform/:
    python benchmark/scripts/download_pqtl_data.py --manifest-only
    $env:SYNAPSE_AUTH_TOKEN="..."
    python benchmark/scripts/download_pqtl_data.py --source ukb-ppp --genes PCSK9 IL6R
"""

from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path

import requests


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "external_pqtl"
MANIFEST = OUT / "pqtl_download_manifest.csv"
SYNAPSE_API = "https://repo-prod.prod.sagebase.org/repo/v1"


UKB_PPP_TARGETS = [
    {
        "source": "UKB-PPP",
        "analysis": "European discovery",
        "gene": "PCSK9",
        "synapse_id": "syn51468818",
        "file_name": "PCSK9_Q8NBP7_OID20235_v1_Cardiometabolic.tar",
        "official_url": "https://www.synapse.org/Synapse:syn51468818",
    },
    {
        "source": "UKB-PPP",
        "analysis": "European discovery",
        "gene": "IL6R",
        "synapse_id": "syn51470461",
        "file_name": "IL6R_P08887_OID20385_v1_Cardiometabolic.tar",
        "official_url": "https://www.synapse.org/Synapse:syn51470461",
    },
    {
        "source": "UKB-PPP",
        "analysis": "Combined",
        "gene": "PCSK9",
        "synapse_id": "syn51476160",
        "file_name": "PCSK9_Q8NBP7_OID20235_v1_Cardiometabolic.tar",
        "official_url": "https://www.synapse.org/Synapse:syn51476160",
    },
    {
        "source": "UKB-PPP",
        "analysis": "Combined",
        "gene": "IL6R",
        "synapse_id": "syn51484294",
        "file_name": "IL6R_P08887_OID20385_v1_Cardiometabolic.tar",
        "official_url": "https://www.synapse.org/Synapse:syn51484294",
    },
]

DECODE_ACCESS = [
    {
        "source": "deCODE",
        "analysis": "2021 plasma proteomics summary data",
        "gene": "PCSK9/IL6R",
        "synapse_id": "",
        "file_name": "access via deCODE form",
        "official_url": "https://download.decode.is/form/folder/proteomics",
    },
    {
        "source": "deCODE",
        "analysis": "2023 large-scale plasma proteomics",
        "gene": "PCSK9/IL6R",
        "synapse_id": "",
        "file_name": "access via deCODE form",
        "official_url": "https://download.decode.com/form/largescaleplasma-2023",
    },
]


def write_manifest(rows: list[dict[str, str]]) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    with MANIFEST.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["source", "analysis", "gene", "synapse_id", "file_name", "official_url", "status"],
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({**row, "status": row.get("status", "")})


def get_entity(synapse_id: str, token: str | None = None) -> dict:
    headers = {"Authorization": f"Bearer {token}"} if token else {}
    response = requests.get(f"{SYNAPSE_API}/entity/{synapse_id}", headers=headers, timeout=60)
    response.raise_for_status()
    return response.json()


def download_synapse_file(target: dict[str, str], token: str, out_dir: Path) -> Path:
    headers = {"Authorization": f"Bearer {token}"}
    out_dir.mkdir(parents=True, exist_ok=True)
    dest = out_dir / target["file_name"]
    url = f"{SYNAPSE_API}/entity/{target['synapse_id']}/file"
    with requests.get(url, headers=headers, stream=True, allow_redirects=True, timeout=120) as response:
        response.raise_for_status()
        with dest.open("wb") as handle:
            for chunk in response.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    handle.write(chunk)
    return dest


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", choices=["ukb-ppp", "all"], default="all")
    parser.add_argument("--genes", nargs="*", default=["PCSK9", "IL6R"])
    parser.add_argument("--analysis", choices=["European discovery", "Combined", "all"], default="European discovery")
    parser.add_argument("--manifest-only", action="store_true")
    parser.add_argument("--token-env", default="SYNAPSE_AUTH_TOKEN")
    args = parser.parse_args()

    genes = {g.upper() for g in args.genes}
    rows = []
    for target in UKB_PPP_TARGETS:
        if target["gene"].upper() not in genes:
            continue
        if args.analysis != "all" and target["analysis"] != args.analysis:
            continue
        entity = get_entity(target["synapse_id"])
        rows.append(
            {
                **target,
                "status": f"metadata readable; dataFileHandleId={entity.get('dataFileHandleId')}",
            }
        )
    if args.source == "all":
        rows.extend({**row, "status": "requires deCODE web form/reCAPTCHA"} for row in DECODE_ACCESS)

    write_manifest(rows)
    print(f"Manifest -> {MANIFEST}")
    for row in rows:
        print(f"{row['source']}: {row['analysis']} {row['gene']} {row['official_url']} [{row['status']}]")

    if args.manifest_only:
        return

    token = os.environ.get(args.token_env)
    if not token:
        print(
            f"\nNo {args.token_env} found. UKB-PPP metadata are public, but file download requires "
            "a Synapse account/token with DOWNLOAD permission."
        )
        return

    downloadable = [row for row in rows if row["source"] == "UKB-PPP"]
    for row in downloadable:
        try:
            dest = download_synapse_file(row, token, OUT / "ukb_ppp")
            print(f"Downloaded {row['synapse_id']} -> {dest}")
        except requests.HTTPError as exc:
            print(f"Download failed for {row['synapse_id']} ({row['gene']}): {exc}")


if __name__ == "__main__":
    main()
