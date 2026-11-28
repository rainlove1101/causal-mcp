# Reproducing the Causal MCP validation

The proposed software archive contains the server, tests, benchmark code, frozen numerical inputs, aggregate current evidence and synthetic reporting fixtures. It excludes peer-review correspondence, manuscript drafts, controlled molecular association inputs, complete real-input transcripts and individual-level reference working files. No repository or DOI has been published by preparation of this archive.

Install `.[dev,benchmark]` in an isolated Python environment. Tested versions are recorded in `revision/v4/runtime_environment.json`. Python 3.13.5/MCP SDK 1.27.2 and protocol 2025-11-25 are the measured combination. Set `PYTEST_DISABLE_PLUGIN_AUTOLOAD=1` if unrelated environment plugins interfere; run `python -m pytest tests -q`. The recorded full suite passes 159 tests.

## Synthetic and frozen statistical checks

Run `benchmark/scripts/validate_mcp_protocol.py revision/v4/qa/protocol` to generate the synthetic fixtures and execute actual stdio calls. Run `revision/v4/audit_reporting.py` for the 128 computed cases and `revision/v4/run_simulations_v4.py` for seven complete settings and the separate weak F-filter arm. These do not require LLM credentials. The reporting bundle has no human ratings.

Install the reference R packages separately: MendelianRandomization 0.10.0 and coloc 5.2.3 with their dependencies (tested R 4.6.0). The estimator and coloc scripts check these package versions. The coloc script prepends `revision/v4/qa/r_library` to the R library search path; installed libraries are excluded from the release. Package session information is supplied. Run `revision/v4/compare_reference.py` for the 64 frozen-input comparisons, three Egger edge cases and common bootstrap draws. Run `compare_harmonisation.py` for the twelve official-source-function cases; this does not install or benchmark the complete TwoSampleMR package.

## Controlled molecular inputs and reference LD

Prepare the named local inputs under the sibling `../mr_platform/data/external_pqtl` layout. Raw UKB-PPP tar archives are in `ukb_ppp`; regional processed association files are in `processed`. Gene/accession/raw/prepared hashes and filtering counts are in the supplied molecular and input-identity manifests. Original access conditions remain applicable. The outcome associations are archived ieu-a-7 CHD regional files; they were not independently reacquired. Source hashes identify those exact archived files, not a guarantee that a future upstream download is identical.

1. Run `verify_real_inputs.py` to compare all local processed UKB-PPP rows with their local raw archive member.
2. Run `prepare_local_ld.py`. It acquires the official IGSR Tabix index, VCF header/population panel and only required locus byte ranges, checks 206 responses/BGZF checksums, and derives EUR-503 common-variant r². It writes private working files outside the source tree. It never downloads a whole chromosome when a range response is unavailable.
3. Run `validate_molecular_stdio.py`. It prepares/QCs the association files, uses explicit local reference selection, preserves dense coloc inputs, and executes the SDK MR/coloc/report/export workflow.
4. Run `compare_ld.py`, `compare_coloc.py` and `molecular_sensitivity.py` on those same prepared inputs. These produce R correlation checks, full R coloc posterior comparisons and the pruning/prior grids.
5. Set `CAUSAL_MCP_PYTHON` to the chosen Python executable if needed, then run `node revision/v4/validate_raw_client.mjs`. The independent raw JSON-RPC client requires the protocol fixtures and fresh SDK molecular summary.

The common-reference MAF>1% rule was adopted after an all-polymorphic pilot. The pilot and primary are distinct; the primary IL6R result is nonsignificant. Higher-r² sensitivity settings are not independent biological replications. No molecular causal assumption is certified by matching the R calculations.

## Public GEO-derived inputs

Run `range_probe.py`, then `inspect_remote_zip.py`, `fetch_geo_chunks.py` and `validate_geo.py` from `revision/v4`. The helpers acquire the remote ZIP tail/central directory and both exact CD4_NC chromosome-1 parquet members (chunks 33 and 34), plus the frozen README. The full 20.9-GB ZIP is not downloaded or its whole-file MD5 certified. Member CRC32 and SHA-256 are recorded.

Follow the archived README: a0 is the alternative/effect allele, a1 the reference, and effects are negative-binomial log transcription rates. This differs from current library documentation. Both selected examples lack qualifying instruments and stop without an MR estimate. It is a real association-input test, not raw GEO QTL mapping or biological null proof.

`update_plots.py` regenerates the measured result figures with Matplotlib after the corresponding QA tables are available. Figure 1 is supplied separately as editable native PowerPoint objects; it is an explanatory diagram rather than an output of a statistical model.
