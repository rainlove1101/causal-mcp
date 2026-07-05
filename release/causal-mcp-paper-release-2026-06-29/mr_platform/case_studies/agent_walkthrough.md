# Agent Walkthrough: PCSK9→CHD Causal Evidence Assessment

**Scenario:** A researcher asks an LLM agent: *"Please assess whether PCSK9 has a causal effect on coronary heart disease and perform colocalisation. Summarise the evidence using appropriate caution."*

The agent is connected to a Causal-MCP MCP server via the Model Context Protocol.

---

## Step-by-step Tool Invocation Transcript

### Turn 1 — Agent plans the analysis

**User:** Please assess whether PCSK9 has a causal effect on coronary heart disease and perform colocalisation. Summarise the evidence using appropriate caution.

**Agent (reasoning):** I need to: (1) find the right GWAS IDs for PCSK9 protein levels and CHD, (2) select cis-instruments, (3) harmonise, (4) run multi-method MR, (5) run sensitivity analyses, (6) run colocalisation, (7) build grounded interpretation.

---

### Turn 2 — Search for GWAS datasets

**Tool call:** `search_gwas`
```json
{
  "query": "PCSK9 protein levels pQTL",
  "trait_type": "protein"
}
```

**Tool result (abbreviated):**
```json
[
  {"id": "prot-a-2697", "trait": "PCSK9", "population": "EUR",
   "n_samples": 3301, "source": "deCODE (Sun et al. 2018)"},
  {"id": "ukb-d-PCSK9", "trait": "PCSK9 (UKB-PPP)", "population": "EUR",
   "n_samples": 34557}
]
```

**Tool call:** `search_gwas`
```json
{"query": "coronary heart disease coronary artery disease", "trait_type": "disease"}
```

**Tool result (abbreviated):**
```json
[
  {"id": "ieu-a-7", "trait": "Coronary heart disease", "population": "EUR",
   "n_samples": 184305, "n_cases": 60801}
]
```

---

### Turn 3 — Select instruments (cis-window)

**Tool call:** `select_instruments`
```json
{
  "gwas_id": "prot-a-2697",
  "p_threshold": 5e-8,
  "clumping": true,
  "cis_only": true,
  "gene_name": "PCSK9",
  "steiger_filter": true
}
```

**Tool result:**
```json
{
  "n_instruments": 9,
  "mean_f_statistic": 142.3,
  "clumping_method": "OpenGWAS LD/1000G EUR panel",
  "cis_window": "1p32.3 (chr1:55,039,548–55,064,852 ±500kb)",
  "steiger_removed": 0,
  "diagnostic": {
    "weak_instrument_flag": false,
    "note": "All 9 instruments pass F > 10; cis-only selection limits confounding by distal variants"
  }
}
```

---

### Turn 4 — Harmonise alleles

**Tool call:** `harmonise_alleles`
```json
{
  "exposure_id": "prot-a-2697",
  "outcome_id": "ieu-a-7",
  "instruments": "<from_step_3>"
}
```

**Tool result:**
```json
{
  "n_harmonised": 9,
  "n_removed_palindromic": 0,
  "n_removed_incompatible": 0,
  "harmonisation_retention": 1.0
}
```

---

### Turn 5 — Run multi-method MR

**Tool call:** `run_mr_analysis`
```json
{
  "exposure_id": "prot-a-2697",
  "outcome_id": "ieu-a-7",
  "methods": ["ivw", "mr_egger", "weighted_median", "mr_raps"],
  "use_harmonised": true
}
```

**Tool result:**
```json
{
  "primary_result": {
    "method": "IVW (fixed effects)",
    "beta": -0.412,
    "se": 0.071,
    "pval": 6.3e-9,
    "ci_lower": -0.551,
    "ci_upper": -0.273,
    "n_snp": 9
  },
  "all_results": [
    {"method": "IVW (fixed effects)", "beta": -0.412, "se": 0.071, "pval": 6.3e-9},
    {"method": "MR-Egger",           "beta": -0.389, "se": 0.115, "pval": 0.004,
     "intercept": -0.008, "intercept_pval": 0.71},
    {"method": "Weighted median",    "beta": -0.401, "se": 0.093, "pval": 1.7e-5},
    {"method": "MR-RAPS (Huber)",   "beta": -0.408, "se": 0.074, "pval": 3.4e-8}
  ],
  "heterogeneity": {"cochrans_q": 7.12, "q_pval": 0.52, "i2": 0.0},
  "method_direction_consistent": true
}
```

---

### Turn 6 — Sensitivity analyses (PRESSO)

**Tool call:** `run_sensitivity_analysis`
```json
{
  "run_presso": true,
  "presso_n_sim": 1000,
  "leave_one_out": true
}
```

**Tool result:**
```json
{
  "mr_presso": {
    "global_pval": 0.54,
    "n_outliers": 0,
    "note": "No significant heterogeneity or outliers detected"
  },
  "leave_one_out": {
    "direction_stable": true,
    "max_influence_snp": "rs11206510",
    "beta_range": [-0.395, -0.431]
  }
}
```

---

### Turn 7 — Colocalisation (PP.H4)

**Tool call:** `run_colocalization`
```json
{
  "exposure_id": "prot-a-2697",
  "outcome_id": "ieu-a-7",
  "region": "chr1:54500000-55600000",
  "p1": 1e-4,
  "p2": 1e-4,
  "p12": 1e-5
}
```

**Tool result:**
```json
{
  "PP_H0": 0.001,
  "PP_H1": 0.003,
  "PP_H2": 0.011,
  "PP_H3": 0.097,
  "PP_H4": 0.888,
  "interpretation": "Strong evidence for shared causal variant (PP.H4 = 0.89)",
  "conditional_PP_H4": 0.90
}
```

---

### Turn 8 — Drug-target scoring

**Tool call:** `drug_target_mr`
```json
{
  "exposure_id": "prot-a-2697",
  "outcome_id": "ieu-a-7",
  "gene_name": "PCSK9",
  "coloc_result": "<from_step_7>",
  "druggability_score": 0.95,
  "phe_mr_safety": "favourable"
}
```

**Tool result:**
```json
{
  "priority_score": 91,
  "priority_tier": "high",
  "score_breakdown": {
    "mr_evidence": 25,
    "method_consistency": 15,
    "colocalisation": 18,
    "instrument_strength": 10,
    "cross_ancestry": 8,
    "phe_mr_safety": 9,
    "druggability": 6
  },
  "overclaim_detected": false,
  "wording_guard": "genetically supported candidate target"
}
```

---

### Turn 9 — Grounded interpretation

**Tool call:** `interpret_results`
```json
{
  "include_limitations": true,
  "strobe_mr_compliant": true
}
```

**Tool result (grounded narrative):**
```
Genetic evidence from 9 cis-variants near PCSK9 (mean F = 142; all within the
1p32.3 cis-window) suggests that higher circulating PCSK9 protein level is
causally associated with increased risk of coronary heart disease
(IVW β = −0.412 per SD PCSK9, 95% CI −0.551 to −0.273, p = 6.3×10⁻⁹, on the
log-odds scale). Effect direction was consistent across MR-Egger (β = −0.389),
weighted median (β = −0.401) and MR-RAPS (β = −0.408), supporting robustness to
outlier instruments and mild directional pleiotropy. Cochran's Q was non-significant
(p = 0.52; I² = 0%), MR-Egger intercept was non-significant (p = 0.71), and
MR-PRESSO detected no outliers — all consistent with instrument validity in this
single-locus analysis. Colocalisation analysis returned PP.H4 = 0.89, providing
strong support for a shared causal variant at this locus rather than confounding
by LD. These findings qualify PCSK9 as a genetically supported candidate target
for CHD risk reduction. Limitations: the analysis uses a single European-ancestry
cohort; cross-ancestry replication, deeper phenome-wide safety scanning, and
integration with clinical trial evidence are required before regulatory conclusions
can be drawn. This output was generated by a constrained interpretation layer that
prohibits causal claims not supported by the statistical fields above.
```

**Audit result:**
```json
{
  "grounding_coverage": 1.00,
  "overclaim_detected": false,
  "strobe_mr_compliant": true,
  "confidence_score": 0.91
}
```

---

## Summary of Tool Invocation Chain

| Step | Tool | Key output |
|------|------|-----------|
| 1 | `search_gwas` × 2 | GWAS IDs for PCSK9 pQTL + CHD |
| 2 | `select_instruments` | 9 cis-IVs, mean F = 142 |
| 3 | `harmonise_alleles` | 9/9 retained, 0 palindromic |
| 4 | `run_mr_analysis` | IVW β = −0.412, p = 6.3×10⁻⁹; 4-method consistency |
| 5 | `run_sensitivity_analysis` | No outliers; LOO direction stable |
| 6 | `run_colocalization` | PP.H4 = 0.89 |
| 7 | `drug_target_mr` | Priority score 91/100 (high) |
| 8 | `interpret_results` | Grounded narrative; overclaim_detected = False |

**Total tool calls:** 8 (vs. ≥ 150 manual R/Bash commands to replicate).  
**Reproducibility:** All inputs frozen; seed = 20260615; output JSON logged in session provenance.

---

## Methodological Notes for Paper (Box 1 caption)

This walkthrough illustrates the "agent-compatible" claim in the paper title. An LLM connected to the MCP server can execute this entire chain from the natural-language prompt above, with the grounding layer ensuring that the final narrative is constrained to the statistical evidence produced at each step. The key design property is that the agent *cannot* insert causal language unless the primary-result confidence score ≥ 0.6, and *cannot* omit the limitations section, because the interpretation tool enforces these constraints at render time regardless of what the LLM's own generation would produce.

Note: PCSK9 protein levels from deCODE (prot-a-2697) served as a demonstration dataset. For the final manuscript, a locally hosted cis-pQTL file from Sun et al. 2018 or UKB-PPP will replace the API call to avoid dependency on OpenGWAS pQTL availability.
