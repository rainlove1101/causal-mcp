# Application 0.1.20, published packaging v0.1.20-r1 and frozen scientific baselines

The fixed source release is [v0.1.20-r1](https://github.com/rainlove1101/causal-mcp/releases/tag/v0.1.20-r1). Application code, tests and frontend assets are identical to v0.1.20, which remains available. The public website runs application 0.1.20. This documentation-only packaging change adds no scientific validation.

Version 0.1.19 reconciles explicit, table-attribute and sidecar feature sample sizes and source-family declarations before replacing either QTL or GWAS state. Missing feature N stays unknown; resource-wide N is not substituted. Equivalent source names are normalized, while conflicting declarations fail. Coordinate-based QTL, instrument selection, local LD and regional coloc use normalized autosomes 1-22; X/Y/MT are explicitly unsupported. Previous origin, inference, acquisition and report-binding repairs are retained. Frozen scientific outputs keep their recorded versions; no new biological validation is claimed.

Version 0.1.20 checks both accession and source_accession independently; a normal or empty primary identifier cannot mask a synthetic marker in another declaration. Any known synthetic/demo/simulation declaration triggers the shared permission/report path, and a conflicting real-data declaration fails before state replacement. Nonstring source identifiers fail explicitly. Forty-five added regressions cover sidecars, explicit provenance, cached/local GWAS, both alias orders, empty values, formal QTL-to-MR and both report languages. These are software checks, not new biological validation.

Current validation comprises 509 regressions, 15 synthetic stdio calls / 9 checks, 16 TypeScript request/download checks and 128 computed report cases / 7 invariants. From the software root run `python -m pytest tests -q`, `python benchmark/scripts/validate_mcp_protocol.py revision/v9/offline_run`, `python revision/v9/audit_reporting.py` and, with Node.js 24, `node --experimental-strip-types revision/v9/test_web_client.mjs`. The synthetic browser launcher in revision/v9 is localhost-only and must not be deployed publicly.

The QTL loader now validates and retains declared source modes and sidecar/provenance declarations, requires explicit permission for known synthetic inputs, preserves unknown origin and saves retrieval location separately. Formal QTL-to-MR/report regressions cover both languages and failure-state preservation. The legacy drug_target_mr entry now provides only general molecular-association MR: caller-supplied gene labels remain unverified, no cis_mr_result is returned, and target priority scores and druggability conclusions are unavailable. Same-chromosome inputs and arbitrary gene names cannot establish gene-specific cis identity. Recommendation text states the weighted-median total-weight condition and I2_GX percent units. Version 0.1.17 inference corrections are retained; frozen scientific outputs keep their original versions.

The sections below retain the 0.1.12 scientific baseline and its historical counts. The frozen scientific outputs are retained. The selected IVW and weighted-median functions are unchanged; Egger effect/interval inference is rechecked after its I2_GX correction. Likelihood is unavailable and degenerate ratio-bootstrap inference is rejected. Allele harmonization, colocalization and frozen selected/used variants are unchanged. They do not add biological, live-LLM or human validation.

# Reproducing Causal MCP 0.1.12

Install `.[dev,benchmark]` in a dedicated Python environment. The measured runtime is Python 3.13.5/MCP SDK 1.27.2 with protocol 2025-11-25. Run `python -m pytest tests -q`; 318 tests pass. Run `python benchmark/scripts/validate_mcp_protocol.py revision/v5/offline_run` for the offline synthetic 15-call/9-check workflow.

## Current input contract and replays

QTL canonical names have stable precedence. Equivalent aliases are permitted; conflicting recognized aliases require an explicit `column_map`. MAF alone is not EAF. AF/freq are not inferred; use an explicit source mapping only when frequency refers to the named effect allele. MAF must first be converted using known allele identity. The fetch_qtl response and provenance record the resolved columns and frequency semantics. Eight regressions include process-hash-seed stability, unresolved MAF-only palindromes, conflicting columns and the MCP mapping response.

Current protocol, molecular, raw-client, sensitivity and reporting outputs are under `revision/v5/qa`. The primary PCSK9/IL6R MR estimates and all 12 pruning configurations are unchanged from the frozen version 0.1.4 outputs. Stable-ABF prior-grid posteriors differ by at most 1.710e-12. All 90 current settings match installed-R coloc within the stated 1e-10 numerical tolerance; maximum observed difference is 1.710e-12. Individual estimator function hashes match the frozen core, while the combined-analysis diagnostic code has changed. Current selection IDs, input fingerprints, IVW-centered diagnostics and raw-file headers have tool/report regressions. R-estimator, full simulation, R-coloc, reference-LD identity and GEO results from version 0.1.4 are retained under `revision/v4/qa`, clearly as frozen outputs rather than new independent biological replication.

## Frozen numerical checks

`revision/v4/compare_reference.py` uses the 16 supplied frozen inputs, MendelianRandomization 0.10.0 and tested R 4.6.0. It reruns 64 estimator/native-interval comparisons, three Egger edge cases and common bootstrap draws. `revision/v4/run_simulations_v4.py` defines all seven 1000-replicate settings and the F-filtered sensitivity. Complete model definitions and all metric denominators are in Supplementary S2.1/Tables S2-S4; all 37,661 recorded estimates are supplied.

`revision/v5/compare_harmonisation.py` uses the bundled official harmonise.R source, its upstream license notice, immutable commit URL and SHA-256. It runs 12 cases in base R; this is not the full installed TwoSampleMR package.

## Authorized molecular replay

Place authorized UKB-PPP raw tar archives under the sibling `../mr_platform/data/external_pqtl/ukb_ppp` and processed regional protein/outcome files under `processed`. The outcome is the archived ieu-a-7 CHD/CAD meta-analysis (mixed ancestry, 77% European); file hashes identify local archives without certifying the entire upstream registry. Protein coefficients use the published inverse-rank-normalized Olink NPX phenotype, not a concentration unit. Follow original access conditions.

1. `revision/v5/verify_real_inputs.py` checks local processed UKB-PPP rows against raw archive members.
2. `revision/v5/prepare_local_ld.py` retrieves the indexed IGSR EUR503 loci, checks coordinates/alleles/frequencies, and writes private reference matrices. The common-variant rule was adopted after an all-polymorphic pilot, not preregistered. The EUR reference is an ancestry proxy for the mixed outcome.
3. `revision/v5/validate_molecular_stdio.py` prepares canonical inputs and runs the SDK molecular workflow; full real-input traces remain in sibling private outputs `mr_platform/results/sourcev5_v0112_validation_20261128`.
4. `revision/v5/molecular_sensitivity.py` repeats the pruning and prior grids. `compare_ld.py` and `compare_coloc.py` run independent R calculations; install coloc 5.2.3 separately with its dependencies. R libraries are not bundled.
5. Set `CAUSAL_MCP_PYTHON` to the chosen Python executable and run `node revision/v5/validate_raw_client.mjs`. It requires the protocol fixtures and current SDK molecular summary.

## Public processed GEO inputs

Run the v5 helpers in order: `range_probe.py`, `inspect_remote_zip.py`, `fetch_geo_chunks.py`, `validate_geo.py`. They obtain the exact remote ZIP members (CD4_NC chr1 chunks 33 and 34) and frozen README, check per-member CRC32/SHA-256 and retain log-rate effects. In this frozen source version a0 is ALT/effect, unlike later library documentation. Both selected examples lack qualifying instruments; no MR result is forced. This is processed-association input coverage, not raw GEO QTL mapping or biological null validation.

## Figure sources and excluded material

The native Figure 1 PPTX and all Figure 2-4 scripts, exact data and editable-text SVGs are supplied, with a source/export manifest. Controlled association tables, individual-level reference working files, full real-input transcripts, installed R libraries and peer-review correspondence are excluded. Each archive has a per-file hash manifest. Public code is available at https://github.com/rainlove1101/causal-mcp. No release DOI, independent human rating, live-LLM performance, novel-target or prescribing validation is asserted.

Bound colocalization must cover all MR-used variants in the harmonized locus. MR and coloc fingerprints include provenance, build, effect scale and sample/frequency metadata. Selections produced by the withdrawn Steiger approximation must be regenerated; the current screen is unavailable and does not alter instruments. Standalone coloc remains separate from MR evidence.

Version 0.1.12 adds per-outcome harmonized SNP pairs, common-outcome allele anchoring for MVMR, monotone BH correction and stable log-ABFs. Conditional strength is unavailable; no historical correlation statistic is interpreted as conditional F.

Bidirectional MCP calls require session_id plus forward_selection_id and reverse_selection_id from separate select_instruments calls. Empty directional sets stop the result. Output direction labels describe nominal associations, not identified causal direction or strength. All paired routes reject conflicting declared builds.

Run compare_coloc_grid.py after molecular_sensitivity.py and compare_coloc.py for all 90 prior settings. It uses installed R coloc.abf with equivalent beta/SE unit rescaling to match requested effect-prior SDs; z scores are unchanged. These configurations include the six default-effect-prior cases and are not independent biological replicates.

All scalar, sensitivity, Phe-MR, multi-outcome and drug-target MCP estimators require instrument_snps or selection_id. Once a session records an exposure selection, use the intended selection_id; a referenced empty selection fails. Batch tools can use selection_ids_by_outcome. MVMR uses an explicit common instrument_snps union, with selection_ids when that session has selection records. Mediation requires all three instrument_sets or selection_ids (exposure_outcome, exposure_mediator, mediator_outcome). Preselected lists are allowed only without conflicting prior selection state and do not certify IV validity. Default combined-engine bootstrap seed is 20260615.


Cached/local GWAS loads retain table attrs and sidecar/manifest declarations, reject conflicting metadata, and record retrieval location separately. Known synthetic origins require allow_demo=true even when cached. Absent origin is explicitly unknown with a warning, not a real-data certification; source declarations are not upstream authentication. Twenty-three regressions cover these contracts, including formal tool dispatch, persisted analysis provenance and cross-build rejection.


MR and sensitivity tools never perform implicit outcome acquisition or replace a loaded dense outcome on empty harmonization. Acquire associations explicitly, then validate and repeat affected selections. Standard Steiger screening is unavailable: the former variance approximation and across-SNP P value are withdrawn. The default flag is false; even explicit requests do not filter variants, direction flags/P values remain unavailable, and historical Steiger-derived selections are rejected. Scale-specific correlations and matched-reference Steiger validation are unperformed. PRESSO with one or two SNPs returns available=false and missing outlier counts, and the sensitivity summary records its unavailability. Thirty-two further regressions cover these boundaries.
