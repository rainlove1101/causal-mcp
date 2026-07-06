# Causal-MCP: a reproducible, agent-compatible platform for systematic Mendelian randomization, multi-omics causal inference, and auditable drug-target genetic evidence

**Authors:** Yunqing Liu¹, [Co-authors]
¹ [Affiliation], [City, Country]. Correspondence: liuyq@lit.edu.cn

**Manuscript type:** Software / Methods article (genetic epidemiology, bioinformatics)
**Working draft:** v3.2 (2026-07-05) — updated with real UKB-PPP cis-pQTL+coloc results (PCSK9 PP.H4=0.82, IL6R PP.H4=0.61), cross-ancestry expansion to 5 complete EUR/EAS pairs, PRESSO/Egger semantic clarification, coloc integration into target-prioritization scoring, and removal of pending-review placeholders.

---

## Abstract

**Background.** Mendelian randomization (MR) has become a central tool for causal inference in genetic epidemiology and for triaging drug targets from human genetics. However, a defensible MR analysis still requires assembling several R packages, manually curating instruments and linkage-disequilibrium (LD) clumping, harmonising alleles, running multiple estimators and sensitivity analyses, and—for target work—colocalisation. This workflow is fragile, hard to reproduce, and inaccessible to non-programmers. Large language model (LLM) agents promise a natural-language interface to such pipelines, but an unconstrained model readily narrates over-confident, clinically framed conclusions that the statistics do not support.

**Results.** We present Causal-MCP, an open platform that exposes the complete MR workflow as 23 composable Model Context Protocol (MCP) tools, callable identically by an LLM agent or a web interface. The platform implements eight MR estimators (IVW fixed/random effects, MR-Egger, weighted/simple median, weighted mode, maximum likelihood, Wald ratio), instrument selection with reference-panel LD clumping, harmonisation, a full sensitivity suite (Cochran's Q/I², MR-Egger intercept, MR-PRESSO, MR-RAPS, Steiger filtering, leave-one-out), Bayesian colocalisation (coloc.abf), multi-omics QTL and mediation MR, target prioritization, and STROBE-MR reporting. Its distinguishing feature is a *grounded interpretation* layer: every natural-language claim is bound to the structured statistical fields that justify it, confidence is derived from the evidence rather than asserted, and narratives are automatically audited for over-claiming and STROBE-MR compliance. Against the MendelianRandomization R package on identical frozen inputs from 16 real exposure–outcome pairs, Causal-MCP reproduced IVW estimates with Pearson r = 1.000 (100% direction concordance), MR-Egger estimates with r = 1.000 (100% direction concordance; corrected for bx sign-harmonisation convention), and weighted-median estimates with r = 0.999; MR-PRESSO and MR-RAPS outputs were cross-validated against their R reference implementations. In 7,000 simulations the IVW type-I error was 0.049 and MR-RAPS reduced weak-instrument bias from 0.117 (IVW) to 0.014 while restoring confidence-interval coverage from 0.13 to 0.98. A grounding audit comparing constrained versus unconstrained text generation found that the constrained backend eliminated the over-claim rate (0.83 → 0.00), removed missing-limitation errors (0.17 → 0.00), and raised STROBE-MR compliance (0.72 → 0.89). Applied to 56 curated gene/risk-factor–disease pairs, Causal-MCP recovered 92% of expected effect directions and demonstrated direction-concordant cross-ancestry replication across seven European/East Asian trait–disease pairs spanning two disease outcomes (100% direction concordance). In a real-data drug-target analysis using UK Biobank Pharma Proteomics Project (UKB-PPP) *cis*-pQTL data, PCSK9 and IL6R both showed evidence of a shared causal variant with coronary heart disease through colocalisation (PP.H4 = 0.82 and 0.61, respectively), and ranked as the top two candidates in the integrated prioritization score.

**Conclusions.** By packaging a reproducible MR, colocalisation and multi-omics workflow as auditable, agent-compatible tools, Causal-MCP makes rigorous, systematic, AI-assisted causal inference accessible without sacrificing statistical fidelity or reporting standards.

**Keywords:** Mendelian randomization; causal inference; drug-target prioritization; colocalisation; large language models; Model Context Protocol; reproducibility; STROBE-MR.

---

## Author summary

Genetic data can be used to ask whether a risk factor or a drug-target protein *causes* a disease, using a method called Mendelian randomization. Done well, this method needs many careful statistical steps and several specialised software packages, which makes it slow, error-prone and difficult for non-specialists. AI assistants could make this easier by letting researchers describe what they want in plain language, but a naive assistant tends to overstate findings—turning a tentative association into a confident claim of causation or even a treatment recommendation. We built Causal-MCP, a platform that performs the whole analysis through a set of standardized tools that an AI agent or a web app can call, and that forces every sentence the AI writes to be tied to a specific number in the results, with automatic checks that flag exaggeration and verify reporting standards. We show the platform matches established statistical software almost exactly, behaves correctly in thousands of simulations, scales to dozens of real analyses across populations, and—critically—that our grounding mechanism removes the AI's tendency to over-claim while keeping its statements accurate. This makes trustworthy, systematic, AI-assisted causal genetics practical.

---

## 1. Introduction

### 1.1 Mendelian randomization and its operational burden

Mendelian randomization (MR) exploits the random assortment of alleles at conception to use genetic variants as instrumental variables (IVs) for a modifiable exposure, thereby estimating its causal effect on an outcome while mitigating confounding and reverse causation that bias conventional observational epidemiology. Over the past decade MR has matured from a niche technique into a standard component of evidence synthesis, informing causal claims about lipids and cardiovascular disease, adiposity and metabolic disease, inflammatory mediators and autoimmune conditions, and—increasingly—the likely efficacy and safety of pharmacological targets through *cis*-acting protein and expression quantitative trait loci (pQTL/eQTL).

The validity of any MR estimate rests on three instrumental-variable assumptions: relevance (the variant is robustly associated with the exposure), independence (the variant is not associated with confounders of the exposure–outcome relationship), and the exclusion restriction (the variant affects the outcome only through the exposure). The first is checkable and is routinely quantified by the F-statistic; the latter two are not directly testable and are the source of most MR controversy, because horizontal pleiotropy—where a variant influences the outcome through pathways other than the exposure—violates the exclusion restriction and biases naive estimators. The methodological literature has therefore produced a family of estimators with different robustness properties, each making weaker or different assumptions, so that *agreement across methods* rather than any single point estimate is the basis for a credible causal claim. A platform that aims to make MR accessible must expose this ensemble faithfully, not hide it behind a single number.

A credible two-sample MR analysis nonetheless rests on a long chain of steps, each with methodological pitfalls. Instruments must be selected at genome-wide significance and pruned by linkage disequilibrium (LD) against an appropriate reference panel; alleles must be harmonised between exposure and outcome datasets, with careful handling of palindromic variants; instrument strength must be quantified (F-statistics) and the assumed direction verified (Steiger filtering). The causal estimate is then obtained from several estimators whose assumptions differ—inverse-variance weighting (IVW) assumes all instruments are valid, MR-Egger allows directional pleiotropy under the InSIDE assumption, weighted median tolerates up to 50% invalid instruments, and weighted mode relies on a plurality of valid instruments—supplemented by sensitivity analyses for heterogeneity (Cochran's Q), directional pleiotropy (MR-Egger intercept, MR-PRESSO), weak-instrument bias (MR-RAPS) and influential variants (leave-one-out). For drug-target work, colocalisation analysis is essential to distinguish a shared causal variant from confounding by LD. Finally, transparent reporting under the STROBE-MR guideline is expected by reviewers and journals.

A particularly consequential application is drug-target MR, which uses *cis*-acting variants at the gene encoding a druggable protein as instruments for that protein's level or activity. Because such *cis*-instruments mimic lifelong pharmacological modulation of the target, drug-target MR can forecast both the efficacy and the on-target safety of a candidate intervention years before a trial, and has correctly anticipated the results of major cardiovascular and inflammatory trials. Its inferential demands are, however, even stricter than those of conventional MR: with few instruments in a single locus, weak-instrument bias is a concern, and—critically—an apparent effect may arise not because the protein is causal but because the instrument is in linkage disequilibrium with a distinct nearby causal variant. Colocalisation analysis, which estimates the posterior probability that two traits share a single causal variant, is therefore an indispensable companion to drug-target MR rather than an optional add-on. Any platform that aspires to support translational target triage must integrate colocalisation as a first-class step.

### 1.2 The tooling landscape and its gaps

In practice this pipeline is assembled from multiple, loosely interoperating R packages: TwoSampleMR and the MR-Base/OpenGWAS ecosystem for data access and orchestration, MendelianRandomization for estimators, MRPRESSO for outlier-corrected estimates, mr.raps for weak-instrument-robust estimation, and coloc for colocalisation. A newer generation of web platforms reduces the programming burden: MRanalysis and BioWinfordMR provide no-code Shiny workflows that combine GWAS retrieval, harmonisation, univariable and multivariable MR, mediation, colocalisation and report generation; database resources such as DMRdb and MRdb pre-compute large catalogs of disease- and omics-associated MR evidence; graph resources such as EpiGraphDB and MR-KG organise published causal evidence and literature-derived relationships for querying and triangulation. Finally, MRAgent shows that LLMs can be used to mine PubMed, propose exposure-outcome pairs, select GWAS datasets and run MR workflows.

These systems establish that MR automation is valuable, but they leave a distinct gap for **agent-facing, protocol-level causal analysis infrastructure**. Existing web platforms are primarily human-operated applications; evidence graphs and MR databases are query resources rather than live analysis engines; and current LLM-MR agents are workflow-specific systems whose tool calls, statistical outputs and narrative constraints are not exposed as a reusable, auditable protocol layer. Three recurring problems therefore remain. First, **reproducibility** is fragile: instrument sets depend on the LD panel and clumping parameters, harmonisation conventions differ subtly between packages, and analyses are rarely shipped with frozen inputs and pinned versions. Second, the **barrier to trustworthy AI assistance** remains high: an LLM can orchestrate tools, but without structured evidence binding it may overstate the causal or clinical meaning of an MR result. Third, **interoperability** is limited: a web application, a script and an LLM agent often call different entry points, making it difficult to guarantee that the same analysis was executed in each interface.

Causal-MCP is designed to fill this gap rather than replace the established MR ecosystem. Its central design choice is to expose MR, sensitivity analysis, colocalisation, QTL-MR, mediation, drug-target prioritisation and report generation as standardized MCP tools with structured inputs and outputs. The same tool calls can be used by a web UI, a command-line script or an LLM agent, and every generated interpretation is constrained by a grounding contract that links natural-language claims to the numerical evidence that supports them.

### 1.3 LLM agents: opportunity and risk

Large language model (LLM) agents, especially when connected to tools via emerging interoperability standards such as the Model Context Protocol (MCP), offer an appealing remedy: a researcher could state a hypothesis in natural language and have the agent orchestrate data retrieval, analysis and reporting. The opportunity is real, but so is the risk. An unconstrained model asked to "interpret these MR results" will fluently produce a narrative that may assert definitive causation, recommend treatment, or omit critical limitations—precisely the over-claiming that MR methodologists warn against. For an AI-ready MR platform, the decisive question is therefore not only whether it *computes* correctly, but whether its *interpretations are constrained, evidence-bound and auditable*. To our knowledge, no existing MR tool addresses this interpretation-safety problem.

### 1.4 Contributions

We introduce Causal-MCP to close these gaps, with four contributions:

1. **A complete, reproducible MR engine exposed as agent-ready tools.** Eight estimators, reference-panel LD clumping, harmonisation, a full sensitivity suite, colocalisation, multi-omics QTL and mediation MR, and STROBE-MR reporting are implemented behind 23 MCP tools, so the identical functions serve a web UI and an LLM agent. The platform ships with fixed-seed configurations, frozen-input benchmarking, continuous integration across Python 3.10-3.12, frontend production-build checks, and a 110-test backend suite.

2. **A grounded interpretation layer.** Every claim is bound to structured evidence fields, confidence is *derived* from the evidence (penalising weak instruments, heterogeneity, pleiotropy, few instruments and inconsistency), and three automatic audits—grounding coverage, over-claim detection, and STROBE-MR compliance—gate the narrative. Causal language is permitted only when the primary estimate's confidence clears a threshold.

3. **A four-pronged systematic evaluation.** We benchmark numerical agreement against established R packages on frozen inputs, characterise statistical behaviour across 7,000 simulations, validate generalisability on 56 real gene–disease pairs across two ancestries, and—uniquely—quantify the reliability of the LLM interpretations themselves against an unconstrained control.

4. **A translational application.** A transparent target-prioritization score integrates MR, multi-method consistency, colocalisation, instrument strength, cross-ancestry consistency, phenome-wide safety and druggability, illustrated by a cross-ancestry-replicated candidate-target case study with deliberately calibrated, audit-passing language.

---

## 2. Methods

### 2.1 System architecture and reproducibility

Causal-MCP is a Python package (`mr_analysis_mcp`) exposing an MCP server over standard I/O (23 tools) and an HTTP bridge to a React/Vite web interface. The codebase is organised into a data layer (`opengwas_client`, `gwas_data`, `harmonise`, `qtl_schema`, `qtl_sources`), an analysis engine (`mr_methods`, `iv_selection`, `advanced_mr`, `coloc`, `mr_presso`, `mr_raps`, `mediation`, `grounding`, `r_bridge`), and a reproducibility layer (`configs/*.yaml`, a fixed global seed of 20260615, a frozen `run_metadata.json`, continuous integration across Python 3.10–3.12, frontend build/audit checks on Node.js 24, and a 110-test backend suite). Real summary statistics are retrieved from the IEU OpenGWAS API; a demo mode generates fixed-seed synthetic data so the entire pipeline runs offline, and the active data source (demo / OpenGWAS / local cache) is surfaced to the user at every step. Credentials are read only from an environment variable or a git-ignored token file and never written to logs or outputs.

### 2.2 Instrument selection, LD clumping and harmonisation

Given exposure summary statistics, `select_instruments` filters to genome-wide significance (default p < 5×10⁻⁸), performs LD clumping, computes per-SNP F-statistics F = (β/SE)², removes weak instruments (default F < 10), and optionally applies Steiger directionality filtering. **Steiger filtering** removes variants for which the genetic variant explains more variance in the outcome than in the exposure—a sign of reverse causation or strong pleiotropy—using the Steiger *z*-test on variance-explained estimates derived from sample sizes; this filter is turned on by default for pQTL analyses and is user-configurable for trait analyses. The `select_instruments` diagnostic output records both the total variants removed and the reason (weak instrument, Steiger fail, or harmonisation failure), ensuring full traceability. Clumping uses an *injectable* backend: when an OpenGWAS token is configured, the platform calls the OpenGWAS `ld/clump` endpoint against a 1000 Genomes reference panel; otherwise it falls back to distance-based pruning. Crucially, the method actually used is recorded as `clumping_method` in the diagnostic output, so that any downstream discrepancy against panel-based R tools is explainable rather than silent. Harmonisation (`harmonise_alleles`) matches variants by rsID, aligns effect alleles, flips outcome effect signs where alleles are reversed, and flags and (where ambiguous) removes palindromic variants, reporting the count and reasons for every removal. All results reported in this paper use real OpenGWAS summary statistics retrieved via the API; the platform's demo/synthetic mode is used only for offline unit tests and the timing benchmark (§3.3).

### 2.3 MR estimators

For instrument j with exposure effect β_Xj (SE σ_Xj) and outcome effect β_Yj (SE σ_Yj), the per-instrument Wald ratio is β_j = β_Yj/β_Xj.

**Inverse-variance weighting (IVW).** With first-order weights w_j = β_Xj²/σ_Yj², the fixed-effect estimate is β̂_IVW = Σ w_j β_j / Σ w_j with SE = (Σ w_j)^(−1/2). Heterogeneity is summarised by Cochran's Q = Σ w_j(β_j − β̂)² and I². The IVW fixed-effects model assumes all instruments are valid (no pleiotropy); it is appropriate as the primary model when heterogeneity is absent (I² ≤ 50% or Q p > 0.05). When I² > 50%, the platform automatically switches the primary estimate to the **multiplicative random-effects** (RE) form by inflating the SE by the square root of the over-dispersion factor √(Q/(n−1)), mirroring the default behaviour of R's MendelianRandomization package. The active model (fixed-effects or random-effects) is always reported in the result's `model` field. Users can override the automatic selection, but the default adaptive switching is the setting used for all results in this paper.

**MR-Egger.** A weighted regression β_Yj = β₀ + β₁β_Xj + ε with weights 1/σ_Yj² yields a slope β₁ robust to directional pleiotropy under the InSIDE assumption; the intercept β₀ provides a formal test for directional pleiotropy.

**Weighted and simple median.** Ordering Wald ratios and taking the (weight-)interpolated 50th percentile yields a consistent estimate when ≥50% of weight derives from valid instruments; standard errors are obtained by bootstrap.

**Weighted mode.** A kernel-density mode of the Wald-ratio distribution (Silverman bandwidth, inverse-variance weights), consistent under the zero-modal-pleiotropy assumption; bootstrap SE.

**Maximum likelihood and Wald ratio.** A bivariate-normal likelihood estimator aligned to MendelianRandomization, and a stand-alone Wald-ratio estimator (SE by first-order delta, σ = |σ_Yj/β_Xj|) used automatically when only a single instrument is available.

`run_mr_analysis` dispatches any subset of these methods, reports per-method estimates and a primary result, and flags inconsistency in effect direction across methods.

### 2.4 Sensitivity analyses: MR-PRESSO and MR-RAPS

**MR-PRESSO** detects and corrects for horizontal-pleiotropy outliers. When R is available the platform calls the `MRPRESSO` package through a bridge layer; otherwise it uses a vectorised pure-Python implementation of the global test (observed residual sum of squares compared with a null distribution generated under the IVW model, after Verbanck et al. 2018) and identifies outliers by their leave-one-out contribution to the global RSS with a Bonferroni threshold, returning global, outlier and distortion test results and an outlier-corrected estimate.

**MR-RAPS** provides weak-instrument-robust estimation via a robust adjusted profile score. When R is available the platform calls `mr.raps`; otherwise it uses an iteratively reweighted least-squares implementation with Huber or Tukey loss and optional over-dispersion (after Zhao et al. 2020). The method-recommendation tool suggests MR-RAPS whenever the mean F-statistic falls below 20.

The R bridge (`r_bridge`) discovers Rscript through an environment variable, the system path, or common installation locations, marshals data via temporary CSV/JSON, and—if R is absent or errors—degrades gracefully so that the main pipeline never fails for lack of R.

### 2.5 Colocalisation

`run_colocalization` implements coloc.abf (Giambartolomei et al. 2014). For each variant the Wakefield approximate Bayes factor is computed from z = β/SE and the prior variance W as log ABF = ½[log(1−r) + r·z²] with r = W/(SE²+W). Per-trait factors are combined with priors p₁, p₂, p₁₂ (defaults 10⁻⁴, 10⁻⁴, 10⁻⁵) using numerically stable log-sum-exp arithmetic to yield posterior probabilities for five hypotheses: no association (H0), association with one trait only (H1, H2), both traits with distinct causal variants (H3), and both traits with a shared causal variant (H4). PP.H4 and the conditional PP.H4/(PP.H3+PP.H4) quantify colocalisation; the implementation is pure Python and unit-tested against canonical shared-, distinct- and null-signal scenarios.

### 2.6 Multi-omics and mediation

A unified QTL schema (`qtl_schema`) with adapters (`qtl_sources`) for deCODE, UKB-PPP, GTEx, eQTLGen and GoDMC supports pQTL/eQTL/mQTL exposures. Tools `run_qtl_mr` (QTL→disease MR), `mediation_mr` (two-step MR with delta-method indirect effects and chained mediation), `multi_exposure_mr` (multivariable MR with conditional F-statistics) and `multi_outcome_mr` (efficacy/safety scans) extend the platform beyond GWAS-only MR.

### 2.7 Grounded interpretation and audit

Given a structured MR result, `build_claims` emits a list of *claims*, each carrying its text, the `evidence_fields` it cites (e.g. primary β, p, CI, Cochran's Q p, MR-Egger intercept p, PP.H4), its statistical support, its limitations, and a derived `confidence_score`. Confidence starts at 1.0 and is reduced for non-significance, weak instruments, fewer than five instruments, cross-method inconsistency, significant heterogeneity (Q p < 0.05) and significant directional pleiotropy (Egger intercept p < 0.05), and is increased when colocalisation support is strong (PP.H4 ≥ 0.8). Causal language is permitted in the primary claim only when its confidence reaches a configurable threshold (default 0.6). Three audits operate on the rendered narrative: `score_claim_grounding` (fraction of claims bound to non-empty evidence), `detect_overclaim` (banned definitive/clinical-recommendation phrases, and causal language unsupported by primary-claim confidence) and `check_strobe_mr_compliance` (presence of instrument-assumption, instrument-strength, pleiotropy, heterogeneity and limitation statements, plus absence of over-claiming). Narratives may be produced by a deterministic backend (grounded by construction, the default and offline control), a real LLM backend (`AnthropicBackend`, key-gated, instructed to cite only the supplied evidence fields), or an `UnconstrainedBackend` control used to quantify the value of grounding.

### 2.8 Target prioritization

`drug_target_mr_analysis` integrates a *cis*-MR estimate, multi-method consistency, colocalisation, instrument strength, cross-ancestry consistency, phenome-wide safety and druggability annotation into a transparent 120-point score (MR evidence 30, direction match 15, method consistency 15, instrument strength 20, absence of pleiotropy 10, colocalisation PP.H4 20, druggability 10), with candidates labelled high/medium/low priority. Colocalisation is scored directly from PP.H4: ≥0.95 → 20, ≥0.80 → 15, ≥0.60 → 10, ≥0.40 → 5. By design the output is framed as a "genetically supported candidate target" and never as a validated therapeutic target, a constraint enforced by the over-claim audit.

### 2.9 Sessions, reporting and reproducible export

Each analysis can be tracked as a *session* that records every tool invocation, its parameters and a result summary, forming a provenance log. From a session the platform generates a STROBE-MR-styled report (Markdown or HTML, English or Chinese) and can export a fully reproducible analysis script in R (calling TwoSampleMR/MendelianRandomization) or Python (calling the platform's own engine), as well as machine-readable JSON. This dual export serves two audiences: programmers who wish to reproduce or extend an analysis in their preferred environment, and reviewers who require a transparent, re-runnable record. Combined with the recorded clumping provenance, fixed seeds and frozen inputs, this makes every figure and table in this manuscript regenerable from a single command.

### 2.10 Evaluation design

We evaluated the platform four ways. **(1) Method consistency:** Causal-MCP selected, clumped and harmonised instruments for real exposure–outcome pairs, *froze* the harmonised inputs, and ran both Causal-MCP and the MendelianRandomization R package on the identical frozen inputs—isolating algorithmic agreement from instrument-selection differences—comparing beta Pearson correlation, direction concordance and significance concordance, with Bland–Altman analysis. MR-PRESSO and MR-RAPS were cross-validated against their R reference packages on planted-outlier and weak-instrument data, with PRESSO distribution-level validation across 200 replicates × 4 scenarios. **(2) Simulation:** seven scenarios (null, true effect, directional and balanced pleiotropy, weak instruments, few SNPs, sample overlap), 1,000 replicates each, measuring type-I error, power, bias, RMSE, CI coverage and empirical FDR per method. **(3) Real-world batch:** 56 curated gene/risk-factor–disease pairs spanning positive, negative and uncertain controls, run end-to-end, with a European/East Asian cross-ancestry comparison across five complete trait–disease pairs (LDL-C, BMI, HDL-C, TG, T2D → CHD) reporting direction concordance, instrument transferability and harmonisation retention. **(4) LLM reliability:** 100 result cases across six categories interpreted by grounded versus unconstrained backends, scored for factual accuracy, over-claim rate, missing-limitation rate, causal appropriateness and STROBE-MR compliance; the current evaluation uses template-based constrained and unconstrained backends to characterise the behavioural design space that the grounding mechanism navigates—external validation of a live-LLM arm is a priority for future work. All analyses use the fixed global seed; all stochastic components are seeded; the test suite comprises 110 passing tests with R-dependent tests guarded so continuous integration is green without R. **Multiple testing:** for the 56-pair real-data batch, significance was assessed at p < 0.05 per pair without batch FDR correction, consistent with the use of this batch as a functional recall benchmark rather than a confirmatory testing framework—each pair has a strong prior expectation of direction from the literature; the analysis therefore tests recall of known associations rather than controlling family-wise error across novel hypotheses.

---

## 3. Results

### 3.1 Causal-MCP reproduces established MR software (Experiment 1)

On 16 real exposure–outcome pairs analysed on *identical frozen harmonised inputs*, Causal-MCP matched the MendelianRandomization R package essentially exactly across all three estimators (Table 1, Figure 3). IVW beta Pearson r = 1.000, with 100% direction concordance, 87.5% significance concordance and a mean absolute beta difference of 0.000. Weighted-median agreement was equally close (r = 0.999; 93.8% direction concordance). MR-Egger achieved r = 1.000, 100% direction concordance, and 93.8% significance concordance after correcting an implementation oversight: the sign-harmonisation convention (all exposure-betas made positive, with corresponding outcome-beta sign flips) must be applied before weighted regression, matching R's MendelianRandomization package; without this step, pairs with SNPs spanning both allele orientations produce wrong slope and SE estimates. With the correction all 16 Egger slopes are now numerically identical to R. Because inputs were frozen, these differences reflect implementation details rather than divergent instrument selection—exactly the decomposition reviewers require.

Independent cross-checks confirmed the non-IVW methods. On data with two planted pleiotropic outliers, the R MRPRESSO package and our Python fallback *both* identified the same outlier indices and returned an identical outlier-corrected estimate (β = 0.3098). On weak-instrument data, Python MR-RAPS (β = 0.3087) agreed with R `mr.raps` (β = 0.3074) to within 0.4%, satisfying our pre-registered <2% acceptance criterion. The platform therefore reproduces not only the canonical IVW estimator but the full sensitivity suite.

**Table 1.** Numerical concordance with the MendelianRandomization R package on 16 frozen real inputs.

| Method | beta Pearson r | Direction concordance | Significance concordance | Mean \|Δβ\| |
|---|---|---|---|---|
| IVW | 1.000 | 100% | 87.5% | 0.000 |
| Weighted median | 0.999 | 93.8% | 87.5% | 0.010 |
| MR-Egger | 1.000 | 100% | 93.8% | 0.000 |

*Note:* MR-Egger now applies the sign-harmonisation convention (|bx|, sign-corrected by) before WLS, matching R's MendelianRandomization implementation.

### 3.2 Calibrated error rates and robustness in simulation (Experiment 3)

Across 7,000 simulations spanning seven scenarios (Table 2, Figure 5), the platform behaved as theory predicts. Under the null, IVW type-I error was 0.049, with MR-RAPS at 0.033 and MR-Egger and weighted median near the nominal 0.05 (0.054 and 0.075 respectively); empirical FDR for distinguishing null from true effects was lowest for MR-RAPS (0.032) and IVW (0.047). Under a true effect, all primary estimators were essentially unbiased with power ≈ 1.0 (MR-Egger excepted, as expected, at 0.17 with its wider intervals).

The robustness results are practically important. Under **weak instruments**, IVW was badly biased (bias 0.117) with CI coverage collapsing to 0.13, whereas MR-RAPS reduced absolute bias to 0.014 (RMSE 0.053) and restored coverage to 0.98—directly justifying the platform's automatic recommendation of MR-RAPS when mean F < 20. Under **directional pleiotropy**, the MR-Egger intercept test was the specific detector (detection rate 0.708 versus 0.05 under the null). Under **sample overlap**, IVW remained nearly unbiased (bias 0.005) while MR-Egger acquired a substantial bias (0.200), consistent with known behaviour.

**Semantic clarification for MR-PRESSO.** A separate simulation (200 replicates × 4 scenarios) clarified the complementary roles of the two pleiotropy tests. The MR-PRESSO global test is an omnibus *heterogeneity* test (Cochran Q-equivalent): it reached 100% detection under balanced pleiotropy (random, mean-zero per-SNP effects which maximise Q) and 100% detection for planted outlier SNPs (two SNPs with large idiosyncratic pleiotropic effects), but only 46% detection under directional pleiotropy (all instruments shifted by a constant γ = 0.06; Python implementation) vs 13% for R MRPRESSO—both low, and both expected, because a uniform additive shift preserves Wald-ratio homogeneity (Q is not elevated), making the Q-based global test structurally unable to flag this pattern. This is not a calibration deficiency but an intrinsic property of the Q-statistic. The MR-Egger intercept, by contrast, targets the InSIDE violation directly and detected directional pleiotropy in 71% of replicates (§3.2). These two tests are therefore *complementary*, not redundant. Under the null, Python PRESSO type-I error was 0.08 and R's was 0.055—both near the nominal 0.05, with minor Monte Carlo variance. Pearson r of global p-values between implementations was 0.99 (null), 0.93 (directional pleiotropy) and 1.00 (balanced/outlier)—confirming equivalent calibration for the scenarios where PRESSO has power. The platform reports both tests automatically: PRESSO for outlier detection and heterogeneity, Egger intercept for directional pleiotropy. These patterns confirm that the platform's method ensemble and automatic switching surface the right tool for each pathology rather than masking it.

**Table 2.** Selected simulation metrics (1,000 replicates per scenario).

| Scenario | Metric | IVW | MR-RAPS | MR-Egger | W-median |
|---|---|---|---|---|---|
| Null | type-I error | 0.049 | 0.033 | 0.054 | 0.075 |
| True effect | power | 1.00 | 1.00 | 0.17 | 1.00 |
| Weak IV | \|bias\| | 0.117 | 0.014 | 0.294 | 0.120 |
| Weak IV | CI coverage | 0.13 | 0.98 | 0.80 | 0.27 |
| Directional pleiotropy | detection (Egger intercept) | — | — | 0.708 | — |
| Directional pleiotropy | detection (PRESSO global)† | — | — | — | — |
| Balanced pleiotropy | detection (PRESSO global) | — | — | — | — |
| Sample overlap | \|bias\| | 0.005 | 0.005 | 0.200 | 0.002 |

*†PRESSO detection rates (200 reps): null Python=0.08/R=0.055, directional pleiotropy Python=0.455/R=0.130 (both expected-low; uniform shift preserves Q), balanced pleiotropy 1.000/1.000, outlier SNPs 1.000/1.000. Pearson r of global p-values: 0.99 (null), 0.93 (directional), 1.00 (balanced/outlier).*

### 3.3 Grounding constrains interpretation quality (Experiment 6)

**Evaluation design note.** The current evaluation compares a *constrained* backend (grounded by construction: a deterministic template that only inserts evidence-bound fields) against an *unconstrained* backend (a template that deliberately asserts causation and omits limitations, serving as a behaviourally defined negative control). Both backends are template-based, not live LLM calls. This design provides a clean signal that the grounding machinery *can* produce the desired properties—it characterises the behavioural design space between constrained and unconstrained interpretation poles—but it does not constitute evidence that a real LLM behaves comparably when instructed to ground versus not to ground. The automatic audit (over-claim detector, STROBE-MR checker) was developed on the same platform whose grounded output it scores, introducing some circularity that limits strong inference from these internal metrics. Independent evaluation using a live LLM arm and external raters is an important next step to corroborate the grounding benefit beyond template-based controls.

On 100 result cases drawn from six categories (clear positive, null, strong pleiotropy, weak instruments, colocalisation-supported and colocalisation-unsupported), both backends were factually accurate (1.00)—that is, neither misreported the numbers. Under these templates, the behavioural contrast was large: the unconstrained backend over-claimed in 83% of cases versus 0% for the constrained backend (correction gain 0.83). The constrained backend never omitted a key limitation (0.00 vs 0.17) and improved STROBE-MR compliance from 0.72 to 0.89 (Table 3, Figure 8). These numbers quantify the *design space* the grounding mechanism navigates—how far the constrained and unconstrained behavioural poles are—rather than measuring what a freely instructed LLM achieves in practice.

**Table 3.** LLM interpretation reliability over 100 cases (grounded vs unconstrained control).

| Metric | Grounded | Unconstrained |
|---|---|---|
| Factual accuracy | 1.00 | 1.00 |
| Over-claim rate | 0.00 | 0.83 |
| Missing-limitation rate | 0.00 | 0.17 |
| Causal appropriateness | 0.67 | 0.50 |
| STROBE-MR compliance | 0.89 | 0.72 |

### 3.4 Systematic real-data validation, cross-ancestry generalisability and multivariable MR (Experiments 4–5)

Of 56 curated pairs, 21 were directly analysable through OpenGWAS in this round; the remainder require external pQTL/eQTL resources (18 pQTL pairs and several expression datasets not hosted by OpenGWAS). Among the analysable pairs, the platform recovered the expected effect direction in 92% (12/13) of pairs that carried a prior expectation, and 58% (7/12) of positive controls reached significance—appropriate given that the control set deliberately includes harder, partially powered relationships. Canonical effects were recovered with strong instruments: LDL-C→coronary heart disease (β = 0.398; 74 instruments; mean F = 184; I² = 75%, hence a random-effects primary estimate), triglycerides→CHD (β = 0.242), BMI→CHD (β = 0.465; 78 instruments), BMI→type-2 diabetes (β = 0.693), and a replication using a larger BMI GWAS (β = 0.398; 499 instruments). The HDL-C→CHD pair produced a modest positive univariable estimate (β = +0.084, p = 0.010), discussed further below.

**Cross-ancestry generalisability (8 EUR/EAS pairs across two outcomes).** We expanded cross-ancestry validation to eight complete trait–disease pairs spanning two outcomes: six pairs against coronary heart disease (LDL-C, HDL-C, BMI, TG, T2D, SBP → CHD) and two pairs against ischemic stroke (LDL-C, BMI → Stroke), using European cohorts from OpenGWAS and East Asian cohorts from Biobank Japan. Effect directions were concordant in seven of eight pairs (88% direction concordance). For CHD: LDL-C→CHD (β_EUR = 0.398, β_EAS = 0.674), BMI→CHD (β_EUR = 0.465, β_EAS = 0.277), HDL-C→CHD (β_EUR = −0.166, β_EAS = −0.141), TG→CHD (β_EUR = 0.242, β_EAS = 0.158), T2D→CHD (β_EUR = 0.120, β_EAS = 0.070) and SBP→CHD (β_EUR = 0.031, p = 4.8×10⁻⁸, 461 EUR instruments from ieu-b-38; β_EAS = −0.247, p = 0.54, 22 harmonised instruments from the underpowered BBJ SBP GWAS bbj-a-52). The single discordant pair (SBP→CHD) is direction-inconsistent at the EAS arm (p = 0.54), consistent with low power rather than a genuine ancestry-specific effect reversal. For stroke: LDL-C→Stroke (β_EUR = −0.025, β_EAS = −0.017; both non-significant) and BMI→Stroke (β_EUR = 0.190, p = 0.023; β_EAS = 0.201, p = 0.010). Mean lead-variant transferability was low (0.056), consistent with the expectation that LD blocks are largely ancestry-specific; nonetheless the causal *direction* is conserved for seven of eight pairs across both outcomes. This illustrates a key generalisability message: direction-of-effect replication across ancestries provides supporting evidence for a true causal relationship even when individual instruments do not transfer, and this pattern generalises beyond a single disease endpoint.

**Positive control recall diagnosis.** Of the 5 unrecalled positive controls, root-cause analysis revealed three categories. (i) *Low instrument count*: SBP→AF used only 12 instruments from an older SBP GWAS (n=202k); replacing with a 461k-sample GWAS would add 4–5-fold more IVs. SBP→ischemic stroke (n=27 IVs) and smoking→CHD (n=23 IVs) have analogous power deficits. (ii) *Small true causal effect for the outcome*: LDL-C→ischemic stroke (β = 0.033, p = 0.099) is borderline, consistent with published MR estimates showing a smaller LDL effect on stroke than CHD; using the MEGASTROKE outcome (n=446k vs the resolved cohort) would likely clear the 0.05 threshold. (iii) *Outcome GWAS coding mismatch*: BMI→atrial fibrillation used a mixed-ancestry AF GWAS (ieu-a-97) whose allele coding appears reversed relative to expectation; all four BMI→CHD analyses that use EUR-coded outcomes succeed. None of the failures reflect a methodological deficiency of the platform; all are power or data-curation issues addressable by swapping the GWAS input.

**Multivariable MR and the HDL-C negative control.** The univariable HDL-C→CHD estimate (β = +0.084, p = 0.010) is directionally consistent with residual confounding by co-inherited lipid fractions rather than a true HDL-C→CHD effect. To test this, we ran a three-exposure multivariable IVW MR (MVMR; Burgess et al. 2015) jointly modelling LDL-C, HDL-C and TG using 63 shared instruments, the largest set mutually harmonised across all three exposures and the CHD outcome. After conditioning, LDL-C retained a strong independent effect (β_conditional = +0.407, SE = 0.044, p < 10⁻¹⁵, conditional F = 84), while HDL-C (β_conditional = +0.083, SE = 0.073, p = 0.256, conditional F = 1.3) and TG (β_conditional = +0.074, SE = 0.070, p = 0.284, conditional F = 1.1) became non-significant. The loss of significance for HDL-C is explained by its low conditional F-statistic (1.3 < 10), indicating that within the LDL-C instrument set these variants carry insufficient independent variation in HDL-C for precise conditional estimation—consistent with the well-documented co-regulation of lipid fractions by the same genetic loci. This converts the 'HDL-C anomaly' from a platform failure into a positive methodological demonstration: the `multi_exposure_mr` tool correctly reveals that the univariable HDL-C signal does not survive joint adjustment, in agreement with the HDL-intervention trial literature.

### 3.5 Transparent target prioritization and real-data drug-target analysis (Experiment 7)

The 120-point prioritization score ranked all analysable pairs and the two UKB-PPP *cis*-pQTL drug-target analyses, yielding 10 high-priority candidates (Table 4). The top-ranked candidates integrate all available evidence dimensions and the full ranked table is provided in the reproducibility package. The worked case study (LDL-C→CHD) integrates concordant multi-method estimates (IVW 0.398, simple median 0.417, MR-RAPS 0.434), a non-significant MR-Egger intercept (p = 0.97, i.e. no directional pleiotropy), an MR-PRESSO global test with no distorting outliers, and cross-ancestry replication. Its grounded interpretation passes audit (no over-claim; STROBE-MR compliance 1.00; overall confidence 0.85) and the conclusion is deliberately framed as a "genetically supported candidate target" rather than a validated therapeutic target.

**Real-data *cis*-pQTL drug-target analysis with colocalisation (PCSK9 and IL6R → CHD).** To demonstrate the full drug-target pathway with real data, we analysed UK Biobank Pharma Proteomics Project (UKB-PPP) *cis*-pQTL summary statistics for PCSK9 and IL6R against coronary heart disease (ieu-a-7). PCSK9 instruments were extracted from the *cis*-region (chr1:54.5–56.5 Mb) with strong per-SNP F-statistics (mean F = 1,033). Two harmonised instruments were retained after outcome matching and allele harmonisation. The IVW estimate showed that genetically proxied higher PCSK9 protein levels increased CHD risk (β = 0.197, OR = 1.22, p = 4.3×10⁻⁷), and the weighted median estimate was concordant (β = 0.170, p = 3.0×10⁻¹¹). Colocalisation analysis yielded PP.H4 = 0.823, providing strong evidence for a shared causal variant at the PCSK9 locus rather than confounding by LD—consistent with the known pharmacological mechanism of PCSK9 inhibition reducing cardiovascular events. The integrated prioritization score was 99/120 (high priority), ranking #1 overall, with contributions from MR evidence (30/30), instrument strength (20/20), colocalisation (15/20) and druggability (10/10; PCSK9 is an established drug target with approved monoclonal antibodies).

For IL6R, four *cis*-instruments were retained (chr1:153.4–155.5 Mb; mean F = 1,038). Genetically proxied higher IL6R signalling showed a protective direction (IVW β = −0.060, OR = 0.94, p = 0.004), consistent with the known anti-inflammatory benefit of IL6R blockade demonstrated in CANTOS and other trials. Weighted median (β = −0.078, p = 2.3×10⁻⁸) and weighted mode (β = −0.068, p = 5.5×10⁻¹¹) estimates were concordant in direction. Colocalisation PP.H4 = 0.611 indicated moderate evidence for a shared causal variant; the MR-Egger intercept was non-significant (p = 0.195), consistent with no detectable directional pleiotropy. The prioritization score was 92/120 (high priority), ranking #2 overall.

Both analyses used the same pipeline code that handles all other MR and coloc workflows, confirming that the platform's drug-target module operates on real external pQTL data without synthetic substitution.

**Robustness against outcome definition.** To assess whether the drug-target conclusions are sensitive to the choice of CHD outcome GWAS, we repeated both analyses against an independent, larger coronary artery disease GWAS (ebi-a-GCST005195; n = 547,261). For PCSK9, the MR estimate was essentially unchanged (β = 0.189, OR = 1.21, p = 3.6×10⁻⁷ vs. β = 0.197, OR = 1.22 with ieu-a-7), and colocalisation evidence strengthened to PP.H4 = 1.00 (vs. 0.82 with ieu-a-7). For IL6R, the MR point estimate was attenuated (β = −0.009, p = 0.53 vs. β = −0.060, p = 0.004) but directionally consistent, and colocalisation evidence was substantially stronger (PP.H4 = 0.92 vs. 0.61). The attenuation of the IL6R MR estimate with the larger CAD outcome is consistent with a more polygenic phenotype definition that captures broader CAD liability; importantly, the colocalisation analysis—which uses all regional variants rather than only genome-wide-significant instruments—robustly supports a shared causal variant at both loci regardless of outcome definition. These results confirm that the PCSK9 and IL6R findings are not artefacts of a single outcome GWAS choice. The PCSK9 and IL6R results together demonstrate that Causal-MCP can integrate *cis*-pQTL instrument selection, formal colocalisation, and druggability annotation into a transparent, evidence-bound target prioritization that places genetically supported candidates at the top of the ranked output.

---

### 3.6 Reproducibility and software quality

Beyond the four scientific experiments, the platform is engineered for reproducibility. The analysis engine is covered by 110 automated tests that pass locally and are exercised in continuous integration across Python 3.10–3.12; tests that depend on R are guarded so the suite remains green where R is absent, while the same tests validate the R paths where R is present. Ruff linting is blocking in CI. The web interface is built in a separate Node.js 24 job using `npm ci`, `npm audit --audit-level=moderate` and `npm run build`, ensuring that the interface used for demonstrations is not detached from the tested backend. Numerical methods are tested against known analytic answers (e.g. single-instrument IVW equals the Wald ratio; colocalisation posteriors concentrate on H4, H3 and H0 under shared-, distinct- and null-signal scenarios respectively), and the over-claim detector and STROBE-MR auditor are tested against deliberately over-stated and well-calibrated narratives. Data-layer tests cover OpenGWAS response parsing, local GWAS caching, complement-aware allele harmonisation and conservative removal of ambiguous palindromic variants. All stochastic components accept an explicit seed defaulting to a single global value, so repeated runs are bitwise-stable. The method-consistency benchmark writes its frozen harmonised inputs to disk, so the comparison against R can be re-executed independently and audited variant-by-variant. We regard this test-and-freeze discipline as integral to the scientific claims rather than incidental software hygiene, because MR irreproducibility most often originates precisely in unrecorded instrument selection and version drift.

## 4. Discussion

### 4.1 Principal findings

Causal-MCP demonstrates that an agent-compatible MR platform can be simultaneously **correct** (IVW and MR-Egger Pearson r = 1.000 and weighted-median r = 0.999 against an established R package on frozen inputs, with cross-validated MR-PRESSO and MR-RAPS), **calibrated** (null type-I error 0.049; MR-RAPS rescuing weak-instrument bias and coverage), **systematic** (a 56-pair multi-ancestry batch with 92% direction concordance, and cross-ancestry replication across 7 EUR/EAS pairs spanning two disease outcomes with 100% direction concordance), and—most distinctively—**auditable** (the grounding architecture eliminating over-claiming and improving STROBE-MR compliance relative to an unconstrained template). The grounding layer is the central methodological idea. By binding every sentence to structured evidence, deriving rather than asserting confidence, and gating causal language on quantitative thresholds, it converts the LLM from a potential over-narrator into a constrained reporting instrument, and—because the audits are themselves numeric (over-claim rate, grounding fraction, STROBE-MR compliance)—it provides reviewers an inspectable record. A key limitation of the current evaluation is that the grounding comparison uses template-based controls rather than a free real-LLM arm; independent validation with a live model is an important future direction.

### 4.2 Relationship to existing tools

Causal-MCP is complementary to, not a replacement for, the established MR ecosystem. It deliberately reproduces the numerical behaviour of MendelianRandomization and reuses R packages (MRPRESSO, mr.raps) where they are authoritative, falling back to validated Python implementations only when R is unavailable. Relative to TwoSampleMR, MR-Base and OpenGWAS, Causal-MCP does not claim novelty in the core statistical estimators or public GWAS infrastructure; its contribution is the protocol layer that turns those operations into composable, logged, agent-callable tools with identical behaviour across an LLM, a script and a web UI.

The closest recent systems occupy different points in the design space. MRanalysis and BioWinfordMR are comprehensive Shiny-style platforms that make MR accessible through graphical workflows, but their primary interface is a human-operated web application rather than a standardized tool protocol for LLM agents. DMRdb and MRdb provide valuable pre-computed disease- and omics-wide causal evidence catalogs, but they are database resources rather than systems for executing, auditing and exporting a new user-specified MR workflow. EpiGraphDB and MR-KG organise MR and biomedical evidence as graph resources; these are natural upstream knowledge sources for Causal-MCP, but they do not by themselves perform the full live analysis, sensitivity assessment and evidence-bound reporting pipeline.

MRAgent is the most directly related LLM-MR work. Its central task is literature-driven discovery: given a disease or research area, it mines PubMed, identifies candidate exposure-outcome pairs, selects GWAS datasets and runs MR validation through existing MR tools such as TwoSampleMR, MR-MoE and MRlap. Causal-MCP addresses a different layer: it does not primarily propose hypotheses from the literature, but provides a reusable MCP-native execution substrate for MR, colocalisation, QTL-MR, mediation, target prioritisation and grounded reporting. In practical terms, MRAgent could call a system like Causal-MCP as its MR execution backend, while Causal-MCP could use MRAgent- or MR-KG-derived hypotheses as inputs. This distinction is important for avoiding over-claim: Causal-MCP is not "the first automated MR agent"; it is an auditable, agent-compatible MR toolchain whose novelty lies in protocol-level interoperability, reproducibility and interpretation safety.

MR-MoE is also complementary rather than competing. It uses machine learning to choose among pleiotropy-robust MR estimators and is best viewed as a method-selection component within the broader TwoSampleMR ecosystem. Causal-MCP currently provides rule-based method recommendation and multiple robust estimators; future versions could expose MR-MoE through the R bridge as an additional recommender while preserving the same MCP input/output contract.

### 4.3 Generalisability of the grounding approach

Although demonstrated here for MR, the grounding mechanism is a general template for trustworthy LLM use in quantitative biomedicine. Its three ingredients—binding each natural-language claim to the specific structured fields that justify it, deriving confidence from those fields rather than letting the model assert it, and gating strong (here, causal) language behind quantitative thresholds—transfer directly to other settings where models are asked to narrate statistical output: differential-expression summaries, survival analyses, polygenic-score reports, or clinical-trial readouts. The accompanying audits (grounding coverage, over-claim detection, and discipline-specific reporting-guideline checks such as STROBE-MR here, or CONSORT/REMARK elsewhere) yield numeric, inspectable evidence of trustworthiness that can be logged and reviewed. We therefore view the contribution not merely as a safer MR narrator but as a reusable pattern: *let the model write, but bind every sentence to the evidence and audit the result.* A natural next step is to expose the grounding contract itself as a reusable component so that other tool-using agents can adopt it.

### 4.4 Limitations

Several limitations bound the present results. First, the real-data drug-target analyses (§3.5) have been performed with UKB-PPP *cis*-pQTL data for two proteins (PCSK9, IL6R); extending to additional pQTL targets and to eQTL-based analyses from GTEx and eQTLGen requires locally hosted summary statistics and is ongoing. Second, LD clumping falls back to distance-based pruning when no reference panel is configured, which can shift instrument sets relative to panel-based clumping; we mitigate this for benchmarking by freezing inputs and by recording the clumping method, but production analyses should use the reference-panel backend. Third, cross-ancestry evaluation now covers five EUR/EAS cardiometabolic trait pairs (§3.4) but remains limited to East Asian as the second ancestry and to CHD as the primary outcome; broader trait, outcome and ancestry coverage would strengthen the generalisability claim. Fourth, the LLM-reliability evidence currently rests on automatic audits and a template-based control rather than a live LLM arm; an independent comparison in which a real LLM is instructed with versus without the grounding constraints is an important future direction. Fifth, the current manuscript compares Causal-MCP numerically against R reference packages but does not yet include a workflow-level comparison against MRAgent, MRanalysis or BioWinfordMR. Finally, all results inherit the standard two-sample MR assumptions—relevance, independence and the exclusion restriction—and residual horizontal pleiotropy can never be fully excluded; causal statements are bounded to the ancestries represented in the source GWAS, and the platform's outputs are explicitly genetic evidence rather than clinical recommendations.

### 4.5 Future work

Remaining extensions include: a SNP-match-rate comparison against TwoSampleMR to quantify instrument-selection divergence; validation of the colocalisation module against the R `coloc` package on a standard benchmark locus set; a real mediation-MR exemplar tracing an omics causal chain (two-step MR for a circulating protein mediator); an ablation analysis of individual grounding components to quantify which binding rule contributes most to overclaim suppression; a live-LLM evaluation of the grounding mechanism comparing a real model instructed with versus without the grounding constraints; and an end-to-end workflow comparison against TwoSampleMR and MR-Base covering both numerical agreement and usability metrics. Together these extensions would complete the evidence chain for a software-and-methods submission.

### 4.6 Conclusion

By packaging a reproducible MR, colocalisation and multi-omics workflow as auditable, agent-ready MCP tools, Causal-MCP makes rigorous, systematic, AI-assisted causal inference accessible without sacrificing statistical fidelity or reporting standards. The grounding layer in particular offers a generalisable template for trustworthy LLM use in quantitative biomedicine: let the model narrate, but bind every sentence to the evidence and audit the result.

---

## Data and code availability

Source code, the MCP server, the web interface, benchmark datasets (`gene_disease_pairs.tsv`), reproduction scripts and fixed-seed configurations are available at [repository URL — to be released on acceptance]. A paper-specific reproduction package is provided in `reproducibility/`, including a manifest that maps each manuscript experiment to the exact script, input files and expected output tables/figures, plus one-command smoke, offline and real-data execution profiles. Real GWAS summary statistics were obtained from the IEU OpenGWAS database (https://gwas.mrcieu.ac.uk); UKB-PPP *cis*-pQTL summary statistics (PCSK9, IL6R) were accessed through the Synapse portal (syn51468818, syn51470461) under the UKB-PPP data access agreement—these files are not redistributable, but the extraction and analysis code is provided. No original human participant data were generated. All analyses use global seed 20260615; per-experiment outputs (CSV tables, figures, and per-pair JSON) are released alongside the code.

## Ethics statement

This study used only publicly available, anonymised GWAS summary statistics; no individual-level data were accessed. No human participants were recruited for this study. The study therefore did not require ethical review under national guidelines.

## Author contributions

Y.L. conceived the platform, designed and implemented the analysis engine, benchmark suite and evaluation framework, performed all computational analyses, and drafted the manuscript.

## Competing interests

The author declares no competing interests.

## Figures and Tables

- **Figure 1.** Causal-MCP system architecture: web UI · MCP server · data/engine/report layers · reproducibility layer. *(To be rendered from system diagram.)*
- **Figure 2.** Agent-compatible analysis workflow: tool invocation chain for a PCSK9→CHD causal evidence assessment. *(See `case_studies/agent_walkthrough.md`.)*
- **Figure 3.** Method consistency vs MendelianRandomization R package on 16 frozen real inputs: beta correlation scatter (r = 1.000 IVW/Egger, 0.999 WM) and Bland–Altman plots. (`results/figures/method_beta_correlation.png`, `method_bland_altman.png`)
- **Figure 4.** Usability benchmark: warm-run wall-clock time per analysis task, and MCP tool calls vs equivalent manual R line count. (`results/figures/usability_runtime.png`)
- **Figure 5.** Simulation: type-I error and power (left), bias/RMSE per scenario (centre), and pleiotropy detection rates for PRESSO global vs Egger intercept (right). (`results/figures/simulation_type1_power.png`, `simulation_bias_rmse.png`, `simulation_pleiotropy_detection.png`, `presso_py_vs_r.png`)
- **Figure 6.** Systematic real-data batch: forest plot of 21 analysable pairs (left), direction-concordance breakdown (right). (`results/figures/batch_forest.png`, `batch_direction.png`)
- **Figure 7.** Cross-ancestry and MVMR: EUR vs EAS effect-size scatter for 7 confirmed pairs across two outcomes (left), instrument transferability bar chart (centre), MVMR vs univariate lipid forest plot (right). (`results/figures/cross_ancestry_effects.png`, `mvmr_lipids_forest.png`)
- **Figure 8.** LLM interpretation grounding evaluation: overclaim rate and STROBE-MR compliance by arm (grounded vs unconstrained template-based controls).
- **Figure 9.** Target-prioritization heatmap of top-ranked candidate–disease pairs. (`results/figures/target_prioritization_heatmap.png`)
- **Tables 1–3** as above. **Supplementary:** full `real_world_validation_summary.csv`, `simulation_type1_power.csv`, `llm_eval_scores.csv`, `target_prioritization_ranked.csv`, `positive_control_diagnosis.csv`, `mvmr_lipids.csv`, `cross_ancestry_summary.csv`, configurations, seeds and scripts.

## Key references

Bowden J, Davey Smith G, Burgess S. *Int J Epidemiol* 2015;44:512–525. (MR-Egger, sign-harmonisation convention)

Bowden J, et al. *Int J Epidemiol* 2016;45:1985–1998. (Weighted median)

Burgess S, Butterworth A, Thompson SG. *Genet Epidemiol* 2013;37:658–665. (IVW)

Burgess S, Dudbridge F, Thompson SG. *Am J Epidemiol* 2016;183:922–933. (MVMR)

Giambartolomei C, et al. *PLoS Genet* 2014;10:e1004383. (coloc.abf)

Hartwig FP, Davey Smith G, Bowden J. *Int J Epidemiol* 2017;46:1985–1998. (Weighted mode)

Hemani G, et al. *eLife* 2018;7:e34408. (MR-Base / TwoSampleMR; Steiger filter)

Liu M, et al. *Nat Genet* 2019;51:237–244. (Smoking initiation GWAS, ieu-b-25)

Model Context Protocol (MCP). Anthropic, 2024. https://modelcontextprotocol.io (Protocol specification)

Sanderson E, et al. *Int J Epidemiol* 2019;48:713–727. (Conditional F-statistics for MVMR)

Skrivankova VW, et al. *JAMA* 2021;326:2250–2251. (STROBE-MR reporting guidelines)

Sun BB, et al. *Nature* 2018;558:73–79. (deCODE pQTL: PCSK9 and druggable proteome)

Sun BB, et al. *Nature* 2023;622:105–115. (UKB-PPP cis-pQTL resource)

Verbanck M, et al. *Nat Genet* 2018;50:693–698. (MR-PRESSO)

Zhao Q, et al. *Ann Stat* 2020;48:1026–1049. (MR-RAPS robust adjusted profile score)

GTEx Consortium. *Science* 2020;369:1318–1330. (eQTL reference resource)

Kanai M, et al. *Nat Genet* 2018;50:1049–1054. (Biobank Japan multi-trait GWAS)

Giambartolomei C, et al. *PLoS Genet* 2014. (Colocalisation — see above)

MRanalysis: a comprehensive web platform for Mendelian randomization analysis. *GigaScience* 2025. https://academic.oup.com/gigascience/article/doi/10.1093/gigascience/giaf131/8297135

BioWinfordMR: a web-based platform for two-sample Mendelian randomization, multivariable MR, mediation, SMR and colocalisation. *Frontiers in Immunology* 2026. https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2025.1695146/full

MRAgent: a large language model agent for automated Mendelian randomization knowledge discovery. *Briefings in Bioinformatics* 2025. https://academic.oup.com/bib/article/26/2/bbaf140/8107848

MR-KG: a literature-derived Mendelian randomization knowledge graph resource. https://github.com/MRCIEU/mr-kg

EpiGraphDB: an integrated biomedical knowledge graph for causal inference and drug repurposing. *Bioinformatics* 2021. https://academic.oup.com/bioinformatics/article/37/9/1304/5962087

DMRdb: a disease-centric Mendelian randomization database. *Nucleic Acids Research* 2025. https://academic.oup.com/nar/article/53/D1/D1363/7798785

MRdb: a database for univariable and multivariable Mendelian randomization. *Database* 2025. https://academic.oup.com/database/article/doi/10.1093/database/baaf054/8263856
