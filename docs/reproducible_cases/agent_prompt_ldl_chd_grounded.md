# Agent Prompt: LDL-C to CHD Grounded MR Case Study

Act as a Causal-MCP agent. Evaluate genetic causal evidence for LDL-C and coronary heart disease, then generate an auditable grounded interpretation.

Requirements:

1. Use LDL-C exposure dataset OpenGWAS `ieu-a-300`.
2. Use coronary heart disease outcome dataset OpenGWAS `ieu-a-7`.
3. Complete instrument selection, harmonisation, primary MR analysis and sensitivity analysis.
4. Report IVW, robust methods, heterogeneity, pleiotropy and overall confidence.
5. Use `interpret_results` to generate the interpretation, but keep limitations explicit.
6. Generate case-study Markdown/HTML and report the output paths.
7. Do not write that clinical efficacy has been proven. Use wording such as genetically supported candidate target or genetic evidence.

Equivalent reproducible command:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
python benchmark/scripts/run_target_prioritization.py
python benchmark/scripts/generate_case_study.py --exposure ieu-a-300 --outcome ieu-a-7 --title "LDL-C to CHD grounded MR case study"
```
