# Case study: LDL cholesterol -> Coronary heart disease

_Generated 2026-06-16 by Causal-MCP. Exposure `ieu-a-300` -> Outcome `ieu-a-7`._

> **Classification: genetically supported candidate target.** This analysis provides genetic evidence consistent with a causal relationship; it does not constitute a validated therapeutic target or clinical recommendation.

## 1. Primary Mendelian randomization

- Instruments (harmonised): **74**
- Mean F-statistic: **183.7** (weak instruments present: False)

| Method | beta | se | p |
|---|---|---|---|
| IVW (multiplicative random effects) | 0.3979 | 0.0414 | 0.00e+00 |
| MR-Egger | 0.3979 | 0.0417 | 2.13e-14 |
| Weighted Median | 0.3428 | 0.1306 | 8.66e-03 |
| Simple Median | 0.4173 | 0.0372 | 0.00e+00 |
| MR-RAPS (Python, over_disp=True, loss=huber) | 0.4339 | 0.0397 | 0.00e+00 |

Primary estimate (**IVW (multiplicative random effects)**): beta = 0.3979 (95% CI 0.3167 to 0.4791), p = 0.00e+00.

## 2. Sensitivity analyses

- Heterogeneity: Cochran's Q p = 0.0, I² = 75.0%
- Directional pleiotropy (MR-Egger intercept): p = 0.9731140087920538
- MR-PRESSO global test: p = 0.001; outliers detected = 0

## 3. Cross-ancestry replication

- EUR: beta = 0.3979 (p = 0.0)
- EAS: beta = 0.6735 (p = 6.2562359737228235e-09)
- Direction concordant across ancestries: **True**
- IV transferability (shared lead variants): 0.013

## 4. Grounded interpretation

Summary for researchers:

- Genetic evidence is consistent with a causal effect of the exposure on the outcome (IVW (multiplicative random effects): beta=0.39791078226870424, p=0.0).
- The analysis used 74 genetic instruments (mean F-statistic 183.67140837814156).
- No directional pleiotropy was detected (MR-Egger intercept p=0.9731140087920538).
- Significant heterogeneity across instruments was observed (Cochran's Q p=0.0, I2=75.04800114020172%).

Limitations:
- MR estimates effects under instrumental-variable assumptions rather than establishing clinical causation directly.
- Results generalise only to populations represented in the source GWAS.

### Audit
- Overclaim detected: False
- STROBE-MR compliance: 1.0
- Overall confidence: 0.85

## 5. Limitations

- Two-sample MR under standard IV assumptions (relevance, independence, exclusion restriction); residual pleiotropy cannot be fully excluded.
- Locus-level colocalisation requires cis-region summary statistics; for a protein target, pair this with cis-pQTL coloc (see drug_target_mr).
- Results generalise only to the ancestries of the source GWAS.