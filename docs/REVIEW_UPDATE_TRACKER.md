# Causal-MCP Reviewer-driven Update Tracker

Date started: 2026-06-30

This document tracks updates made in response to an independent bioinformatics/genetic-epidemiology review of the Causal-MCP manuscript.

## Reviewer Decision Simulated

Major revision. The work is considered promising and publishable after strengthening evidence for interpretation safety, real omics/drug-target analysis and comparisons with adjacent platforms.

## Completed Text Updates

| Issue | Reviewer Concern | Update Made | File |
|---|---|---|---|
| LLM grounding claim too strong | Template-based audit was written as if it proved real LLM safety | Abstract, author summary and Discussion now state that the audit is template-based/internal and that live-LLM plus expert validation remain required | `manuscript/Causal-MCP_manuscript_v3_2_figures.md` |
| "No existing MR tool" overclaim | Claim was too broad given MRAgent and MR platforms | Introduction now says no known platform combines MCP-native execution with claim-level evidence binding, over-claim audit and STROBE-MR checks | `manuscript/Causal-MCP_manuscript_v3_2_figures.md` |
| Test count inconsistency | One section still reported 97 tests while current suite has 110 | Evaluation design now reports 110 backend tests | `manuscript/Causal-MCP_manuscript_v3_2_figures.md` |
| Synthetic PCSK9 pQTL overinterpreted | Synthetic target example should not be treated as real biological evidence | PCSK9 section retitled as a synthetic workflow exemplar and explicitly downgraded to workflow demonstration | `manuscript/Causal-MCP_manuscript_v3_2_figures.md` |
| Real-data batch overstated | Only 21/56 pairs were directly analysable through OpenGWAS | Discussion now calls this a recall benchmark with 21 evaluable pairs rather than a complete multi-omics validation | `manuscript/Causal-MCP_manuscript_v3_2_figures.md` |
| Figure 4 could look like performance proof | Qualitative heatmap may be interpreted as measured superiority | Figure 4 caption now labels it as a curated qualitative landscape map, not a performance benchmark | `manuscript/Causal-MCP_manuscript_v3_2_figures.md` |
| Novelty/redundancy with adjacent platforms | Reviewer requested clearer comparison against MRAgent, MRanalysis, BioWinfordMR, MR-KG and MR-MoE | Added executable platform-comparison script, output tables, Figure 11, and revised Results/Discussion text | `benchmark/scripts/run_platform_comparison.py`; `results/tables/platform_comparison_summary.csv`; manuscript |
| Upstream SNP-retention traceability | Frozen-input agreement does not show where variants are lost | Added fixed-seed instrument-retention waterfall and per-variant harmonisation audit, plus Figure 12 | `benchmark/scripts/audit_instrument_retention.py`; `results/tables/instrument_retention_waterfall.csv`; manuscript |
| Coloc implementation validation | Python coloc should be checked beyond unit scenarios | Added independent coloc.abf formula validation across shared, distinct, trait1-only and null scenarios | `benchmark/scripts/validate_coloc_reference.py`; `results/tables/coloc_reference_benchmark.csv` |
| Expert grounding evaluation readiness | Expert review should be executable, not just promised | Added blinded narrative pack, blank rubric and private deblinding key generator | `benchmark/scripts/build_expert_review_pack.py`; `results/expert_review_pack/` |
| Real pQTL case blocked by data availability | deCODE/UKB-PPP files are licensed/local and not bundled | Added real-pQTL MR/coloc template with required columns and command-line entry point | `benchmark/scripts/run_real_pqtl_coloc_template.py` |
| pQTL data acquisition and real CHD outcome analysis | Reviewer requested trying to download deCODE/UKB-PPP data and replacing synthetic-only pQTL evidence | Located official UKB-PPP Synapse PCSK9/IL6R file IDs and deCODE form endpoints; after local Synapse token was provided, downloaded European discovery PCSK9/IL6R tar files and extracted cis-pQTL/instrument CSVs. After the OpenGWAS JWT was refreshed, fetched CHD outcome regions from `ieu-a-7` and completed real UKB-PPP pQTL MR/coloc for PCSK9 and IL6R | `benchmark/scripts/download_pqtl_data.py`; `benchmark/scripts/extract_ukbppp_cis_pqtl.py`; `benchmark/scripts/run_ukbppp_opengwas_mr_coloc.py`; `docs/PQTL_DATA_ACCESS.md`; `results/tables/ukbppp_opengwas_pqtl_mr_coloc_results.csv`; `results/tables/ukbppp_opengwas_pqtl_mr_methods.csv` |
| Live TwoSampleMR SNP-retention comparison | Reviewer requested live SNP matching rather than only fixed-seed internal retention audit | Added a live OpenGWAS benchmark comparing Causal-MCP harmonisation against TwoSampleMR `harmonise_data` on matched exposure/outcome inputs. In the current run, 12/16 pairs completed; mean harmonised-set Jaccard was 0.979 and common outcome-beta sign concordance was 1.00. Two high-instrument pairs were skipped by the tractability guard and two OpenGWAS calls had transient errors. | `benchmark/scripts/run_twosamplemr_snp_match.py`; `results/tables/twosamplemr_snp_match.csv`; `results/tables/twosamplemr_snp_match_summary.csv`; `results/figures/twosamplemr_snp_match_retention.png` |
| Real pQTL sensitivity analysis | Reviewer requested sensitivity checks for the UKB-PPP/OpenGWAS drug-target case | Added coloc prior/SD grid, instrument p-threshold and distance-pruning sensitivity, plus regional pQTL/outcome signal plots for PCSK9 and IL6R. MR direction was stable across all tested instrument settings; PCSK9 median PP.H4 remained strong at the default prior grid centre, while IL6R remained more prior-sensitive/suggestive. | `benchmark/scripts/run_pqtl_sensitivity.py`; `results/tables/ukbppp_pqtl_coloc_prior_sensitivity.csv`; `results/tables/ukbppp_pqtl_instrument_sensitivity.csv`; `results/figures/ukbppp_pqtl_coloc_prior_sensitivity.png`; `results/figures/ukbppp_pqtl_regional_coloc.png` |

## Still Required Before Strong Submission

| Priority | Required Work | Why It Matters | Suggested Output |
|---|---|---|---|
| High | Actual expert blinded review or live-LLM grounding evaluation | Turns prepared materials into externally credible interpretation-safety evidence | expert score table; inter-rater agreement; updated Figure 8 |
| Medium | Additional pQTL robustness beyond the new sensitivity grid | The new analysis covers coloc priors, prior SDs, p-value thresholds and distance pruning; reviewers may still ask for alternative CAD/CHD outcomes or LD-aware clumping against a reference panel | alternate-outcome MR/coloc table; LD-reference clumping comparison |
| Medium | Measured live workflow comparison against MRAgent, MRanalysis and BioWinfordMR | Current comparison is source-traceable but qualitative, not a timed user study | runtime/user-step table; revised platform benchmark |
| Medium | Python coloc vs R `coloc` package benchmark | Independent formula validation passed, but local R `coloc` was unavailable | PP.H4 agreement table against installed R coloc |
| Medium | Real mediation MR example | Supports the multi-omics mediation claim with a real case | mediation result table and path diagram |

## Recommended Next Order

1. Send `results/expert_review_pack/` to at least two independent raters and aggregate with `aggregate_expert_scores.py`.
2. If the target journal expects software usability evidence, run a measured comparison against MRAgent/MRanalysis/BioWinfordMR.
3. Install R `coloc` in a controlled environment for direct R-package coloc validation.
4. Add alternative CAD/CHD outcomes or LD-reference clumping for the UKB-PPP pQTL case if requested.
5. Regenerate manuscript Word and release package after each completed evidence block.
