# Causal-MCP: an LLM-agent-ready platform for reproducible, large-scale Mendelian randomization, multi-omics causal inference, and drug-target prioritization

**Authors:** Yunqing Liu¹, et al.
¹ [Affiliation], Email: liuyq@lit.edu.cn

**Manuscript type:** Application Note / Software & Methods (bioinformatics)
**Draft:** v1 (2026-06-16) — internal working draft, not for circulation

---

## Abstract

**Motivation.** Mendelian randomization (MR) is now central to causal inference in genetic epidemiology and drug-target validation, but reproducible MR still demands stitching together multiple R packages, manual instrument curation, and ad-hoc reporting, which raises the barrier for non-specialists and makes large-scale or AI-assisted analysis error-prone. Large language model (LLM) agents could lower this barrier, but only if their statistical reasoning is auditable rather than free-form.

**Results.** We present Causal-MCP, a platform that exposes the full MR workflow—instrument selection with proper LD clumping, harmonisation, eight MR estimators, sensitivity analyses (heterogeneity, MR-Egger, MR-PRESSO, leave-one-out), Bayesian colocalisation, multi-omics QTL and mediation MR, and STROBE-MR reporting—as 23 composable Model Context Protocol (MCP) tools callable by an LLM agent or a web UI. Every natural-language interpretation is *grounded*: each claim is bound to the structured statistical fields that justify it, its confidence is derived from the evidence, and the narrative is automatically audited for over-claiming and STROBE-MR compliance. On 16 real exposure–outcome pairs and against the MendelianRandomization R package on identical frozen inputs, Causal-MCP reproduced inverse-variance weighted (IVW) estimates with Pearson r = 1.000 (100% direction concordance) and weighted-median estimates with r = 0.999. In 7,000 simulations the platform's IVW type-I error was 0.049 and MR-RAPS reduced weak-instrument bias from 0.117 (IVW) to 0.014. Grounding cut the LLM over-claim rate from 0.83 to 0.00 while preserving factual accuracy (1.00) and raising STROBE-MR compliance from 0.72 to 0.89. Applied to 56 gene/risk-factor–disease pairs, the platform recovered 92% of expected effect directions and prioritised genetically supported candidate targets, with a cross-ancestry-replicated LDL-C→coronary heart disease case study.

**Availability.** Python package, MCP server, web UI, benchmark datasets and reproduction scripts: [repository URL].

---

## 1. Introduction

Two-sample Mendelian randomization uses genetic variants as instrumental variables to estimate the causal effect of a modifiable exposure on an outcome, under the relevance, independence and exclusion-restriction assumptions. It has become a workhorse for triaging risk factors and validating drug targets from human genetics. Yet a publication-grade MR analysis typically requires: querying a GWAS database, selecting and LD-clumping instruments against a reference panel, harmonising alleles, running several estimators (IVW, MR-Egger, weighted median/mode), a battery of sensitivity analyses (Cochran's Q, MR-Egger intercept, MR-PRESSO, MR-RAPS, Steiger filtering, leave-one-out), and—for target work—colocalisation. In practice this is assembled across TwoSampleMR, MendelianRandomization, MRPRESSO, mr.raps and coloc, with manual steps that are hard to reproduce and hard for non-programmers to perform.

LLM agents are an attractive interface to such pipelines: a researcher could describe a hypothesis in natural language and have the agent orchestrate the analysis. The risk is that an unconstrained model will narrate confident, clinically framed conclusions that the statistics do not support. The central design question for an "AI-ready" MR platform is therefore not only whether it computes correctly, but whether its *interpretations are constrained and auditable*.

We address this with Causal-MCP. Our contributions are: (i) a complete, reproducible MR engine wrapped as Model Context Protocol tools so the same functions serve a web UI and an LLM agent; (ii) a *grounded interpretation* layer in which every claim is tied to structured evidence, confidence is derived rather than asserted, and over-claiming and STROBE-MR compliance are checked automatically; and (iii) a systematic evaluation—against established R tools, in simulation, on real large-scale data across ancestries, and on the reliability of the LLM interpretations themselves.

---

## 2. Methods

### 2.1 Architecture

Causal-MCP is a Python package exposing an MCP server (23 tools over stdio) plus an HTTP bridge to a React web UI. Tools fall into data access (`search_gwas`, `fetch_gwas`, `search_qtl`, `fetch_qtl`), analysis (`select_instruments`, `harmonise_data`, `run_mr`, `sensitivity_analysis`, `run_colocalization`, `run_qtl_mr`, `mediation_mr`, `multi_exposure_mr`, `multi_outcome_mr`, `multivariable_mr`, `bidirectional_mr`, `phenome_wide_mr`, `drug_target_mr`), method guidance (`recommend_methods`), and session/output (`create_session`, `get_session_summary`, `export_session`, `generate_report`, `interpret_results`). Real data are retrieved from the IEU OpenGWAS API; a demo mode uses fixed-seed synthetic data so the full pipeline runs offline. The current data source (demo / OpenGWAS / cache) is surfaced to the user at every step.

### 2.2 MR estimators and sensitivity analyses

The engine implements IVW (fixed and multiplicative random effects), MR-Egger, weighted median, weighted mode, simple median, maximum-likelihood, and Wald ratio (used automatically for single-instrument analyses). Instrument strength is summarised by per-SNP F-statistics; directionality by the Steiger test. Sensitivity analyses include Cochran's Q / I², the MR-Egger intercept test, leave-one-out, MR-PRESSO (global, outlier and distortion tests) and MR-RAPS for weak instruments. MR-PRESSO and MR-RAPS call the corresponding R packages through a bridge layer (`r_bridge`) when R is available, and fall back to validated pure-Python implementations otherwise (MR-PRESSO: observed-vs-simulated global RSS with leave-one-out ΔRSS Bonferroni outlier detection, after Verbanck et al. 2018; MR-RAPS: robust Huber/Tukey IRLS profile-score, after Zhao et al. 2020).

### 2.3 Instrument selection and LD clumping

`select_instruments` applies a p-value threshold (default 5×10⁻⁸), LD clumping, F-statistic filtering and optional Steiger filtering. Clumping is performed by an injectable backend: when an OpenGWAS JWT is available it uses the OpenGWAS `ld/clump` endpoint against a 1000 Genomes panel; otherwise it falls back to distance-based pruning. The method actually used is recorded in the output (`clumping_method`) so that any benchmark discrepancy against R tools remains explainable.

### 2.4 Colocalisation and multi-omics

`run_colocalization` implements coloc.abf (Giambartolomei et al. 2014) returning posterior probabilities PP.H0–PP.H4 for a shared causal variant, in pure Python. A unified QTL schema with adapters for deCODE, UKB-PPP, GTEx, eQTLGen and GoDMC supports pQTL/eQTL/mQTL exposures; `run_qtl_mr`, `mediation_mr` (two-step delta-method and chained mediation), `multi_exposure_mr` (multivariable MR) and `multi_outcome_mr` extend the platform beyond GWAS-only MR.

### 2.5 Grounded interpretation and audit

The interpretation layer converts a structured MR result into a list of *claims*, each carrying `claim_text`, the `evidence_fields` it cites, its `statistical_support`, `limitations` and a derived `confidence_score`. Confidence is computed from the evidence (penalising weak instruments, significant heterogeneity/pleiotropy, few instruments, method inconsistency, and non-significance; rewarding colocalisation support). Causal language is permitted only when the primary-effect claim's confidence meets a threshold. Three audits run on the narrative: `score_claim_grounding` (fraction of claims bound to non-empty evidence), `detect_overclaim` (banned definitive/clinical phrases, and causal language unsupported by confidence) and `check_strobe_mr_compliance`. Narratives can be produced by a deterministic backend (grounded by construction), a real LLM backend (`AnthropicBackend`, key-gated, instructed to cite only evidence fields), or an `UnconstrainedBackend` control used for evaluation.

### 2.6 Evaluation design

We evaluated four ways. (1) **Method consistency:** Causal-MCP selected and harmonised instruments for real pairs, froze the harmonised inputs, and ran both Causal-MCP and the MendelianRandomization R package on the *same* frozen inputs, comparing beta correlation, direction and significance concordance. (2) **Simulation:** seven scenarios (null, true effect, directional and balanced pleiotropy, weak instruments, few SNPs, sample overlap), 1,000 replicates each, measuring type-I error, power, bias, RMSE, CI coverage and FDR. (3) **Real-world batch:** 56 gene/risk-factor–disease pairs with positive, negative and uncertain controls, run through the full pipeline, plus a EUR/EAS cross-ancestry comparison. (4) **LLM reliability:** 100 result cases across six categories interpreted by grounded vs unconstrained backends, scored for factual accuracy, over-claim rate, missing-limitation rate and STROBE-MR compliance. All analyses use a fixed global seed (20260615); the test suite comprises 97 passing tests.

---

## 3. Results

### 3.1 Causal-MCP reproduces established MR tools (Experiment 1)

On 16 real exposure–outcome pairs analysed on identical frozen harmonised inputs, Causal-MCP matched the MendelianRandomization R package almost exactly: IVW Pearson r = 1.000 with 100% direction concordance and 87.5% significance concordance; weighted median r = 0.999 (93.8% direction concordance); MR-Egger r = 0.949, with the larger spread expected from Egger's sensitivity to instrument configuration (Table 1, Figure 3). Independent cross-checks confirmed the non-IVW methods: the R MRPRESSO package and our Python fallback both identified the same planted outliers and an identical corrected estimate (β = 0.3098), and Python MR-RAPS (0.3087) agreed with R mr.raps (0.3074) to within 0.4%.

**Table 1.** Concordance with MendelianRandomization (16 frozen real pairs).

| Method | beta Pearson r | Direction concordance | Significance concordance |
|---|---|---|---|
| IVW | 1.000 | 100% | 87.5% |
| Weighted median | 0.999 | 93.8% | 87.5% |
| MR-Egger | 0.949 | 81.3% | 62.5% |

### 3.2 Calibrated error and robustness in simulation (Experiment 3)

Across 7,000 simulations (Table 2, Figure 5), IVW type-I error under the null was 0.049, with MR-RAPS at 0.033 and MR-Egger/weighted-median near the nominal 0.05. Under weak instruments, MR-RAPS reduced absolute bias to 0.014 (RMSE 0.053) versus 0.117 for IVW, and achieved 0.975 CI coverage where IVW coverage collapsed to 0.13—demonstrating that the platform's automatic recommendation of RAPS for weak instruments is warranted. MR-PRESSO's global test was highly sensitive to instrument heterogeneity (detection 1.00 under both balanced pleiotropy and weak instruments), while the MR-Egger intercept was the more specific detector of *directional* pleiotropy (0.708 vs 0.05 under the null). Empirical FDR for distinguishing null from true effects was lowest for MR-RAPS (0.032) and IVW (0.047).

**Table 2.** Selected simulation metrics (1,000 reps/scenario).

| Scenario | Metric | IVW | MR-RAPS | MR-Egger | W-median |
|---|---|---|---|---|---|
| Null | type-I error | 0.049 | 0.033 | 0.054 | 0.075 |
| Weak IV | \|bias\| | 0.117 | 0.014 | 0.294 | 0.120 |
| Weak IV | CI coverage | 0.13 | 0.98 | 0.80 | 0.27 |
| Directional pleiotropy | Egger-intercept detection | — | — | 0.708 | — |

### 3.3 Grounding makes LLM interpretation auditable (Experiment 6)

On 100 result cases, both grounded and unconstrained backends were factually accurate (1.00), but the unconstrained model over-claimed in 83% of cases—asserting definitive causation or clinical recommendations—versus 0% for the grounded backend (correction gain 0.83). The grounded backend never omitted key limitations (0.00 vs 0.17) and improved STROBE-MR compliance from 0.72 to 0.89 (Table 3, Figure 8). This is the core safety result: the same numbers, narrated under grounding, become publishable and audit-passing.

**Table 3.** LLM interpretation reliability (100 cases).

| Metric | Grounded | Unconstrained |
|---|---|---|
| Factual accuracy | 1.00 | 1.00 |
| Over-claim rate | 0.00 | 0.83 |
| Missing-limitation rate | 0.00 | 0.17 |
| STROBE-MR compliance | 0.89 | 0.72 |

### 3.4 Large-scale real-data validation and generalisability (Experiment 4)

Of 56 curated pairs, 21 were directly analysable through OpenGWAS (the remainder require external pQTL/eQTL resources, addressed in §3.5). Among these, the platform recovered the expected effect direction in 92% (12/13) of pairs with a prior expectation and 58% (7/12) of positive controls reached significance—consistent with the inclusion of harder, partially powered controls. Canonical relationships were recovered with strong instruments, e.g. LDL-C→CHD (β = 0.398, 74 instruments, mean F = 184), BMI→CHD (0.465) and BMI→type-2 diabetes (0.693). In a EUR/EAS cross-ancestry comparison for LDL-C→coronary artery disease, the effect was direction-concordant (EUR β = 0.398, p≈0; EAS β = 0.674, p = 6.3×10⁻⁹) despite very low lead-variant transferability (0.013), illustrating both cross-population robustness of the causal direction and the expected divergence of individual instruments.

### 3.5 Target prioritisation and a translational case study (Experiment 7)

A 100-point prioritisation score (MR evidence 25, multi-method consistency 15, colocalisation 20, instrument strength 10, cross-ancestry consistency 10, Phe-MR safety 10, druggability 10) ranked the analysable pairs, yielding 9 high-priority candidates led by LDL-C→CHD and smoking→lung cancer. The worked case study (LDL-C→CHD) integrates multi-method MR (IVW 0.398, simple median 0.417, MR-RAPS 0.434), a non-significant MR-Egger intercept (p = 0.97), an MR-PRESSO global test with no distorting outliers, and cross-ancestry replication, with the grounded interpretation passing audit (over-claim: none; STROBE-MR: 1.00; confidence 0.85) and the conclusion deliberately framed as a "genetically supported candidate target" rather than a validated therapeutic target.

---

## 4. Discussion

Causal-MCP shows that an LLM-agent-ready MR platform can be simultaneously **correct** (IVW r = 1.000 against an established R package on frozen inputs; cross-validated PRESSO and RAPS), **calibrated** (null type-I 0.049; RAPS rescuing weak-instrument bias and coverage), **scalable** (a 56-pair batch with 92% direction concordance and cross-ancestry replication), and—most distinctively—**auditable** (grounding eliminating over-claiming while improving STROBE-MR compliance). The grounding layer is the key methodological idea: by binding every sentence to structured evidence and deriving rather than asserting confidence, it converts the LLM from a liability into a constrained reporting tool, and provides quantitative audit metrics (over-claim rate, grounding fraction, STROBE compliance) that reviewers can inspect.

**Limitations.** Real pQTL/eQTL analyses currently require locally provided summary statistics (deCODE, UKB-PPP, GTEx), so 18 protein-target pairs remain to be run; LD clumping defaults to a distance-based fallback when no reference panel is configured, which can shift instrument sets relative to panel-based clumping (mitigated here by freezing inputs for the consistency benchmark); cross-ancestry evaluation is so far anchored on a single well-powered exposure; and expert blinded review of the LLM interpretations (rubric provided) is pending. Two-sample MR assumptions (relevance, independence, exclusion restriction) and residual pleiotropy apply throughout, and all causal statements are population-bounded by the source GWAS.

**Conclusion.** By packaging a reproducible MR/colocalisation/multi-omics workflow as auditable MCP tools, Causal-MCP makes rigorous, large-scale, AI-assisted causal inference accessible without sacrificing statistical fidelity or reporting standards. Future work will complete the pQTL/eQTL drug-target catalogue, broaden cross-ancestry and mediation analyses, and add the expert-review and prospective target-validation layers.

---

## Figures and Tables

- **Figure 1.** Causal-MCP architecture (web UI · MCP server · data/engine/report layers · reproducibility layer).
- **Figure 2.** LLM-agent and web workflow.
- **Figure 3.** Method consistency vs R: beta correlation and Bland–Altman (`results/figures/method_beta_correlation.pdf`, `method_bland_altman.pdf`).
- **Figure 4.** Speed / SNP-match / usability comparison.
- **Figure 5.** Simulation type-I error, power, bias/RMSE, pleiotropy detection (`results/figures/simulation_*.png`).
- **Figure 6.** Real-world batch: forest, volcano, direction concordance (`results/figures/batch_*.png`).
- **Figure 7.** Multi-omics / mediation example.
- **Figure 8.** LLM interpretation reliability (grounded vs unconstrained).
- **Figure 9.** Target prioritisation heatmap (`results/figures/target_prioritization_heatmap.png`).
- **Table 1–3.** As above. **Supplementary:** `gene_disease_pairs.tsv`, full `real_world_validation_summary.csv`, `simulation_type1_power.csv`, `llm_eval_scores.csv`, configs, seeds and scripts.

## Key references

Burgess et al. 2013 *Genet Epidemiol* (IVW); Bowden et al. 2015 *IJE* (MR-Egger), 2016 (weighted median); Hartwig et al. 2017 (weighted mode); Hemani et al. 2017 *eLife* (Steiger); Verbanck et al. 2018 *Nat Genet* (MR-PRESSO); Zhao et al. 2020 *Ann Stat* (MR-RAPS); Giambartolomei et al. 2014 *PLoS Genet* (coloc); Sanderson et al. 2019 (MVMR); Skrivankova et al. 2021 *JAMA* (STROBE-MR).
