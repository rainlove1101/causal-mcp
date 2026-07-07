#!/usr/bin/env python
"""Run Causal-MCP paper reproduction profiles.

The script is intentionally dependency-light: it uses only the Python standard
library and delegates all scientific work to benchmark scripts under
mr_platform/benchmark/scripts.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path


REPO = Path(__file__).resolve().parents[1]
PLATFORM = REPO / "mr_platform"


def run(command: str, *, cwd: Path = PLATFORM, env: dict[str, str] | None = None) -> None:
    print(f"\n[run] {cwd}> {command}", flush=True)
    completed = subprocess.run(command, cwd=str(cwd), shell=True, env=env)
    if completed.returncode != 0:
        raise SystemExit(completed.returncode)


def has_opengwas_token() -> bool:
    if os.environ.get("OPENGWAS_JWT"):
        return True
    for path in REPO.glob("*_Token.txt"):
        if path.is_file():
            return True
    return False


def has_ukbppp_processed_pqtl() -> bool:
    processed = PLATFORM / "data" / "external_pqtl" / "processed"
    return (
        (processed / "pcsk9_ukbppp_cis_pqtl.csv").exists()
        and (processed / "il6r_ukbppp_cis_pqtl.csv").exists()
    )


def has_ukbppp_outcome_regions() -> bool:
    processed = PLATFORM / "data" / "external_pqtl" / "processed"
    return (
        (processed / "pcsk9_ieu-a-7_opengwas_region.csv").exists()
        and (processed / "il6r_ieu-a-7_opengwas_region.csv").exists()
    )


def ruff_command() -> str:
    local = PLATFORM / ".venv" / "Scripts" / "ruff.exe"
    if local.exists():
        return f'"{local}" check src tests'
    return "python -m ruff check src tests"


def profile_smoke() -> None:
    run("python -m pytest tests/test_engine/test_data_layer.py tests/test_engine/test_server_bridge.py -q")
    run("python benchmark/scripts/run_batch_pairs.py --mode demo --limit 5 --out benchmark/results/smoke_batch_pairs")
    run(
        "python benchmark/scripts/summarize_batch_results.py "
        "--in benchmark/results/smoke_batch_pairs "
        "--out benchmark/results/smoke_real_world_validation_summary.csv"
    )
    run("python benchmark/scripts/run_usability_benchmark.py --n-warm 1 --seed 20260615")


def profile_offline() -> None:
    run("python benchmark/scripts/run_simulations.py --n-repeats 1000 --seed 20260615")
    run("python benchmark/scripts/build_llm_eval_set.py")
    run("python benchmark/scripts/run_llm_eval.py")
    run("python benchmark/scripts/compare_consistency.py")
    run("python benchmark/scripts/run_target_prioritization.py")
    run("python benchmark/scripts/generate_case_study.py")
    run("python benchmark/scripts/run_usability_benchmark.py --n-warm 3 --seed 20260615")
    profile_evidence()


def profile_quality() -> None:
    run("python -m pytest tests -q")
    run(ruff_command())
    run("python -m json.tool run_metadata.json")
    run("npm ci", cwd=PLATFORM / "web")
    run("npm audit --audit-level=moderate", cwd=PLATFORM / "web")
    run("npm run build", cwd=PLATFORM / "web")


def profile_evidence() -> None:
    run("python benchmark/scripts/run_platform_comparison.py")
    run("python benchmark/scripts/audit_instrument_retention.py")
    run("python benchmark/scripts/validate_coloc_reference.py")
    run("python benchmark/scripts/build_expert_review_pack.py")
    if has_ukbppp_processed_pqtl() and has_ukbppp_outcome_regions():
        run("python benchmark/scripts/run_pqtl_sensitivity.py --genes PCSK9 IL6R")
    else:
        print("\n[skip] pQTL sensitivity skipped because processed pQTL/outcome region files are absent.")


def profile_real() -> None:
    if not has_opengwas_token():
        raise SystemExit("Real-data profile requires OPENGWAS_JWT or a local *_Token.txt file.")
    run("python benchmark/scripts/run_method_consistency.py --limit 16")
    run("python benchmark/scripts/compare_consistency.py")
    run("python benchmark/scripts/run_twosamplemr_snp_match.py --limit 16")
    run("python benchmark/scripts/run_batch_pairs.py --mode auto")
    run("python benchmark/scripts/summarize_batch_results.py")
    run("python benchmark/scripts/plot_batch_results.py")
    run("python benchmark/scripts/diagnose_positive_controls.py")
    run("python benchmark/scripts/run_cross_ancestry.py")
    run("python benchmark/scripts/run_cross_ancestry_extended.py")
    run("python benchmark/scripts/run_mvmr_lipids.py")
    if has_ukbppp_processed_pqtl():
        run("python benchmark/scripts/run_ukbppp_opengwas_mr_coloc.py --genes PCSK9 IL6R --outcome-id ieu-a-7")
        if has_ukbppp_outcome_regions():
            run("python benchmark/scripts/run_pqtl_sensitivity.py --genes PCSK9 IL6R")
    else:
        print("\n[skip] UKB-PPP pQTL MR/coloc skipped because processed licensed pQTL files are absent.")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--profile",
        choices=["smoke", "offline", "quality", "evidence", "real", "all"],
        default="smoke",
        help="Reproduction profile to run.",
    )
    args = parser.parse_args(argv)

    if args.profile == "smoke":
        profile_smoke()
    elif args.profile == "offline":
        profile_offline()
    elif args.profile == "quality":
        profile_quality()
    elif args.profile == "evidence":
        profile_evidence()
    elif args.profile == "real":
        profile_real()
    elif args.profile == "all":
        profile_smoke()
        profile_offline()
        profile_quality()
        if has_opengwas_token():
            profile_real()
        else:
            print("\n[skip] Real-data profile skipped because no OpenGWAS token was found.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
