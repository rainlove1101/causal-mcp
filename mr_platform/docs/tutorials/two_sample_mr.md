# Tutorial: BMI to Coronary Heart Disease

This tutorial is the default smoke test for the Web UI.

## Research question

Does genetically predicted body mass index increase coronary heart disease risk?

## Dataset choices

| Role | Search term | Example dataset |
|------|-------------|-----------------|
| Exposure | body mass index | `ieu-b-40` |
| Outcome | coronary heart disease | `ieu-a-7` |

## Steps

1. Open the Web UI.
2. Select the exposure and outcome datasets.
3. Start analysis.
4. Confirm the runtime banner is not in demo fallback mode for publication-grade runs.
5. Review the primary IVW estimate and sensitivity methods.
6. Export the report.

## Expected interpretation

The result should be interpreted as genetic evidence for the effect of BMI liability on CHD risk. The report must still discuss pleiotropy, sample overlap, ancestry, and LD clumping assumptions.

