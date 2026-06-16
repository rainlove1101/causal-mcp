# Causal-MCP User Manual

## Purpose

Causal-MCP helps researchers run reproducible Mendelian randomization workflows through a Web interface or LLM-agent callable MCP tools.

The platform is designed for:

- standard two-sample MR;
- instrument selection and harmonisation;
- sensitivity analysis;
- report generation;
- batch benchmarking;
- future pQTL, mQTL, mediation, and drug-target workflows.

## Data mode banner

The top banner tells you which runtime mode is active.

| Mode | Meaning | Can it support publication results? |
|------|---------|-------------------------------------|
| Connection not tested | No tool call has been made yet | No |
| Real MCP data mode | Web UI reached the local Python bridge | Yes, if real GWAS/QTL data were used |
| Demo fallback mode | Python bridge failed and mock data were used | No; training and UI review only |

Never use demo fallback results in manuscripts.

## Standard two-sample MR workflow

1. Define the biological question.
2. Search and select exposure GWAS.
3. Search and select outcome GWAS.
4. Fetch GWAS data.
5. Harmonise alleles.
6. Select instruments using genome-wide significance, clumping, F-statistics, and Steiger filtering.
7. Run IVW, MR-Egger, weighted median, and weighted mode.
8. Review heterogeneity, pleiotropy, leave-one-out, and single-SNP checks.
9. Generate a report.
10. Export the session for reproduction.

## Quality warnings

Treat a result as preliminary if any of the following occur:

- fewer than 3 instruments;
- mean F-statistic below 10;
- strong heterogeneity;
- significant MR-Egger intercept;
- inconsistent method directions;
- no coloc support for cis-QTL or drug-target claims;
- demo fallback mode.

## Recommended publication workflow

For any manuscript figure or table:

1. Use real data mode.
2. Save the configuration file.
3. Export raw JSON and CSV.
4. Re-run with at least one comparator tool.
5. Include sensitivity and limitation text in the report.

