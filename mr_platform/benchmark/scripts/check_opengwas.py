#!/usr/bin/env python3
"""OpenGWAS authentication + real-data smoke test.

Run this on a machine WITH network access to api.opengwas.io to confirm the
JWT works and the full real-data MR path runs end to end.

Usage (from mr_platform/):
    python benchmark/scripts/check_opengwas.py

Token resolution order: $OPENGWAS_JWT, then repo-root openGWAS_Token.txt.

Steps:
  1. Validate the JWT via /user.
  2. Fetch BMI top hits (real instruments) + CHD associations for those SNPs.
  3. Harmonise and run IVW / MR-Egger / weighted median.
  4. Print the key numbers and exit non-zero on failure.
"""

import sys
from pathlib import Path

# Make src importable when run from the repo.
SRC = Path(__file__).resolve().parents[2] / "src"
sys.path.insert(0, str(SRC))

from mr_analysis_mcp.data.opengwas_client import OpenGWASClient
from mr_analysis_mcp.data.harmonise import harmonise_alleles, extract_harmonised_arrays
from mr_analysis_mcp.engine.mr_methods import MRInput, run_mr_analysis

# Example exposure/outcome (IEU OpenGWAS IDs).
EXPOSURE = "ieu-a-2"   # Body mass index (Locke 2015)
OUTCOME = "ieu-a-7"    # Coronary heart disease (CARDIoGRAMplusC4D 2015)


def main() -> int:
    client = OpenGWASClient()
    if not client.jwt:
        print("FAIL: no JWT found (set OPENGWAS_JWT or place openGWAS_Token.txt at repo root)")
        return 2

    # 1) Auth
    try:
        user = client.check_auth()
        print(f"[1/4] Auth OK — user: {user.get('user', user)}")
    except Exception as e:
        print(f"FAIL: auth/check failed: {e}")
        return 2

    # 2) Fetch real instruments + outcome associations
    try:
        exp = client.fetch_full_gwas(EXPOSURE, pval_threshold=5e-8, population="EUR")
        print(f"[2/4] {EXPOSURE} top hits: {len(exp)} SNPs")
        snps = exp["rsid"].astype(str).tolist()
        out = client.associations(OUTCOME, snps, population="EUR")
        print(f"      {OUTCOME} associations for those SNPs: {len(out)}")
    except Exception as e:
        print(f"FAIL: data fetch failed: {e}")
        return 1

    # Normalise column names expected by harmonise (position->pos, p->pval).
    for df in (exp, out):
        if "position" in df.columns and "pos" not in df.columns:
            df["pos"] = df["position"]
        if "p" in df.columns and "pval" not in df.columns:
            df["pval"] = df["p"]

    # 3) Harmonise + MR
    try:
        harm = harmonise_alleles(exp, out)
        arrays = extract_harmonised_arrays(harm)
        n = len(arrays["beta_exposure"])
        print(f"[3/4] Harmonised SNPs: {n} (removed {harm['n_removed']}, "
              f"palindromic {harm['n_palindromic']})")
        if n == 0:
            print("FAIL: no SNPs survived harmonisation")
            return 1
        mr_in = MRInput(
            beta_exposure=arrays["beta_exposure"], se_exposure=arrays["se_exposure"],
            beta_outcome=arrays["beta_outcome"], se_outcome=arrays["se_outcome"],
            snp_ids=arrays["snp_ids"],
        )
        res = run_mr_analysis(mr_in, methods=["ivw", "mr_egger", "weighted_median"])
    except Exception as e:
        print(f"FAIL: MR computation failed: {e}")
        return 1

    # 4) Report
    p = res.primary_result
    print(f"[4/4] Primary {p.method}: beta={p.beta:.4f}, se={p.se:.4f}, p={p.pval:.2e}")
    print(f"      heterogeneity I2={res.heterogeneity.get('I2'):.1f}%, "
          f"Egger intercept p={res.pleiotropy.get('egger_intercept_pval')}")
    print("\nSMOKE TEST PASSED — real OpenGWAS path is working.")
    print("(BMI->CHD is a known positive control; expect a positive, significant effect.)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
