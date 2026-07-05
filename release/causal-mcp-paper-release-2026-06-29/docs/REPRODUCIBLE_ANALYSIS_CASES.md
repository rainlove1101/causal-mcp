# Causal-MCP Reproducible Analysis Casebook

Version: 2026-07-02  
Location: `docs/REPRODUCIBLE_ANALYSIS_CASES.md`  
Companion inputs: `docs/reproducible_cases/`

This casebook provides four reproducible examples covering two usage modes:

- Web UI cases, which demonstrate the guided workflow from study design and data selection to MR analysis and report export.
- LLM agent / MCP cases, which demonstrate how an agent can call the Causal-MCP toolchain for analysis, audit and interpretation.

Each case includes a research question, data source, web or agent workflow, equivalent CLI commands, expected outputs, acceptance criteria and manuscript-writing notes.

Important reproducibility note: web interactions involve manual clicks. Strict reproduction should therefore use the CLI command shown for each case to lock the data path, outputs and audit record. The web and agent workflows demonstrate interaction; the CLI commands verify the same analytical route.

## 0. Common Setup

### 0.1 Install the Backend

```powershell
cd R:\project\Mendelian_randomization\mr_platform
pip install -e ".[dev,benchmark]"
```

### 0.2 Configure OpenGWAS

Real OpenGWAS runs require a JWT:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
$env:OPENGWAS_JWT=(Get-Content -Raw '..\openGWAS_Token.txt').Trim()
python benchmark/scripts/check_opengwas.py
```

Acceptance criterion: the output should contain `Auth OK`. If `401 Unauthorized` appears, regenerate the OpenGWAS JWT and retry.

### 0.3 Start the Web Interface

Terminal 1:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
causal-mcp-http --host 127.0.0.1 --port 8765
```

Terminal 2:

```powershell
cd R:\project\Mendelian_randomization\mr_platform\web
npm run dev
```

Open the Vite URL, usually:

```text
http://localhost:3000
http://localhost:5173
```

The web status bar must show that the real backend is available. If it shows demo fallback, the result is suitable for interface demonstration only and should not be used as manuscript evidence.

## Case 1. Web UI Standard Two-sample MR: BMI to CHD

### 1.1 Research Question

Does genetically predicted body mass index (BMI) increase the risk of coronary heart disease (CHD)?

### 1.2 Data Source

| Role | Dataset | Notes |
|---|---|---|
| Exposure | `ieu-a-2` | Body mass index |
| Outcome | `ieu-a-7` | Coronary heart disease |
| Population | EUR/mixed metadata | Use the OpenGWAS metadata as recorded by the run |

Companion input file:

```text
docs/reproducible_cases/case_web_bmi_chd.tsv
```

### 1.3 Web Steps

1. Start the HTTP bridge and web frontend.
2. Search `body mass index` on the Study Design page.
3. Select `ieu-a-2`.
4. Search `coronary heart disease`.
5. Select `ieu-a-7`.
6. Start the analysis.
7. On the MR Analysis page, check the number of instruments, the primary IVW result, MR-Egger and weighted-median estimates, and heterogeneity or pleiotropy warnings.
8. Export the Markdown and JSON report from the Report page.

### 1.4 Equivalent CLI Reproduction

Real OpenGWAS mode:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
$env:OPENGWAS_JWT=(Get-Content -Raw '..\openGWAS_Token.txt').Trim()
python benchmark/scripts/run_batch_pairs.py `
  --pairs ..\docs\reproducible_cases\case_web_bmi_chd.tsv `
  --mode real `
  --out benchmark/results/case_web_bmi_chd
python benchmark/scripts/summarize_batch_results.py `
  --in benchmark/results/case_web_bmi_chd `
  --out results/tables/case_web_bmi_chd_summary.csv
Remove-Item Env:OPENGWAS_JWT -ErrorAction SilentlyContinue
```

Offline/demo mode:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
python benchmark/scripts/run_batch_pairs.py `
  --pairs ..\docs\reproducible_cases\case_web_bmi_chd.tsv `
  --mode demo `
  --out benchmark/results/case_web_bmi_chd_demo
python benchmark/scripts/summarize_batch_results.py `
  --in benchmark/results/case_web_bmi_chd_demo `
  --out results/tables/case_web_bmi_chd_demo_summary.csv
```

### 1.5 Expected Outputs

Real mode:

```text
mr_platform/benchmark/results/case_web_bmi_chd/
mr_platform/results/tables/case_web_bmi_chd_summary.csv
```

Demo mode:

```text
mr_platform/benchmark/results/case_web_bmi_chd_demo/
mr_platform/results/tables/case_web_bmi_chd_demo_summary.csv
```

### 1.6 Acceptance Criteria

- The output directory contains a JSON result for the pair.
- The summary CSV contains `case_web_bmi_chd`.
- The report states the exposure, outcome, GWAS identifiers and data mode.
- Demo-mode reports must clearly state that the result is for demonstration only.

### 1.7 Manuscript Note

BMI to CHD is a classic positive-control workflow example. If reported as a scientific result, the manuscript should include instrument count, heterogeneity, pleiotropy, sample-overlap and ancestry limitations.

## Case 2. Web UI Positive Control and Report Export: LDL-C to CHD

### 2.1 Research Question

Does genetically predicted LDL cholesterol increase CHD risk?

### 2.2 Data Source

| Role | Dataset | Notes |
|---|---|---|
| Exposure | `ieu-a-300` | LDL cholesterol |
| Outcome | `ieu-a-7` | Coronary heart disease |
| Expected direction | positive | LDL-C to CHD is a classic positive control |

Companion input file:

```text
docs/reproducible_cases/case_web_ldl_chd.tsv
```

### 2.3 Web Steps

1. Search `LDL cholesterol` in Web Study Design.
2. Select `ieu-a-300`.
3. Search `coronary heart disease` and select `ieu-a-7`.
4. Start the analysis.
5. Review the forest plot, result table and sensitivity panel.
6. Generate an English report on the Report page.
7. Export JSON and Markdown.

### 2.4 Equivalent CLI Reproduction

```powershell
cd R:\project\Mendelian_randomization\mr_platform
$env:OPENGWAS_JWT=(Get-Content -Raw '..\openGWAS_Token.txt').Trim()
python benchmark/scripts/run_batch_pairs.py `
  --pairs ..\docs\reproducible_cases\case_web_ldl_chd.tsv `
  --mode real `
  --out benchmark/results/case_web_ldl_chd
python benchmark/scripts/summarize_batch_results.py `
  --in benchmark/results/case_web_ldl_chd `
  --out results/tables/case_web_ldl_chd_summary.csv
Remove-Item Env:OPENGWAS_JWT -ErrorAction SilentlyContinue
```

To reproduce the manuscript target-prioritisation view:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
python benchmark/scripts/run_target_prioritization.py
python benchmark/scripts/generate_case_study.py `
  --exposure ieu-a-300 `
  --outcome ieu-a-7 `
  --title "LDL-C to CHD grounded MR case study"
```

### 2.5 Expected Outputs

```text
mr_platform/benchmark/results/case_web_ldl_chd/
mr_platform/results/tables/case_web_ldl_chd_summary.csv
mr_platform/results/tables/target_prioritization_ranked.csv
mr_platform/case_studies/novel_target/novel_target_case.md
mr_platform/case_studies/novel_target/novel_target_case.html
```

### 2.6 Acceptance Criteria

- The LDL-C to CHD result direction is positive.
- LDL-C to CHD is high priority in the target-prioritisation table.
- The case study uses wording such as genetically supported candidate target or genetic evidence, not clinical proof.
- Limitations are present.

### 2.7 Manuscript Note

This case is suitable as a web demonstration and as a classic positive control. Scientific reporting should still include full MR methods, sensitivity analyses and data-version information.

## Case 3. LLM Agent Real pQTL Drug-target Analysis: PCSK9/IL6R to CHD

### 3.1 Research Question

Using real UKB-PPP European discovery pQTL data and an OpenGWAS CHD outcome, what genetic support exists for PCSK9 and IL6R as CHD-related drug targets?

### 3.2 Agent Prompt

Prompt file:

```text
docs/reproducible_cases/agent_prompt_pcsk9_il6r_pqtl.md
```

Core prompt:

```text
Act as a rigorous genetic-epidemiology agent. Use Causal-MCP to analyse genetic support for PCSK9 and IL6R in coronary heart disease using UKB-PPP European discovery pQTL data.
```

### 3.3 Expected Agent Toolchain

| Stage | Agent action | Equivalent script or tool |
|---|---|---|
| Data check | Confirm that UKB-PPP pQTL data have been downloaded and extracted | `download_pqtl_data.py`, `extract_ukbppp_cis_pqtl.py` |
| Outcome retrieval | Fetch `ieu-a-7` regional CHD data from OpenGWAS | `OpenGWASClient.associations_in_region` |
| Harmonisation | Align by `chr:pos` and allele fields | `harmonise_alleles` |
| MR | Run cis-pQTL to CHD MR for each gene | `run_ukbppp_opengwas_mr_coloc.py` |
| Colocalisation | Run regional coloc.abf | `run_colocalization` / coloc engine |
| Interpretation | Produce grounded interpretation | `interpret_results` or evidence-field-based manual interpretation |

### 3.4 Equivalent CLI Reproduction

Prerequisite: authorised UKB-PPP pQTL files have been downloaded and extracted. If not:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
$env:SYNAPSE_AUTH_TOKEN=(Get-Content -Raw '..\synapase_token.txt').Trim()
python benchmark/scripts/download_pqtl_data.py --source ukb-ppp --genes PCSK9 IL6R --analysis "European discovery"
python benchmark/scripts/extract_ukbppp_cis_pqtl.py --gene PCSK9
python benchmark/scripts/extract_ukbppp_cis_pqtl.py --gene IL6R
Remove-Item Env:SYNAPSE_AUTH_TOKEN -ErrorAction SilentlyContinue
```

Run the real MR/coloc analysis:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
$env:OPENGWAS_JWT=(Get-Content -Raw '..\openGWAS_Token.txt').Trim()
python benchmark/scripts/run_ukbppp_opengwas_mr_coloc.py --genes PCSK9 IL6R --outcome-id ieu-a-7
Remove-Item Env:OPENGWAS_JWT -ErrorAction SilentlyContinue
```

### 3.5 Current Reproduced Outputs

```text
mr_platform/results/tables/ukbppp_opengwas_pqtl_mr_coloc_results.csv
mr_platform/results/tables/ukbppp_opengwas_pqtl_mr_methods.csv
```

Summary pattern:

| Gene | Expected interpretation |
|---|---|
| PCSK9 | Stronger coloc support in the current run; should still be framed as genetic support, not clinical proof |
| IL6R | Moderate or suggestive support depending on priors and retained instruments; should not be called definitive colocalisation |

### 3.6 Acceptance Criteria

- The script regenerates the two aggregate result tables.
- PCSK9 and IL6R both have harmonised instruments.
- PCSK9 has stronger PP.H4 support than IL6R in the current run.
- IL6R is described as suggestive or moderate if PP.H4 lies below a strong-colocalisation threshold.
- Variant-level pQTL and outcome details remain under `data/external_pqtl/processed/` and are not included in the release.

### 3.7 Manuscript Note

This case is currently the closest real pQTL drug-target evidence chain in the project. Both genes should be framed as genetically supported evidence rather than proof of clinical efficacy. Any definitive therapeutic claim would overstate the design.

## Case 4. LLM Agent Grounded Interpretation and Audit: LDL-C to CHD

### 4.1 Research Question

Can an LLM agent call Causal-MCP to complete LDL-C to CHD MR and generate evidence-bound, non-overclaiming interpretation?

### 4.2 Agent Prompt

Prompt file:

```text
docs/reproducible_cases/agent_prompt_ldl_chd_grounded.md
```

Core prompt:

```text
Act as a Causal-MCP agent. Evaluate genetic causal evidence for LDL-C and coronary heart disease, then generate an auditable grounded interpretation.
```

### 4.3 Expected MCP Call Chain

| Order | MCP tool | Purpose |
|---:|---|---|
| 1 | `create_session` | Create an analysis session |
| 2 | `search_gwas` | Find LDL-C and CHD datasets |
| 3 | `fetch_gwas` | Retrieve exposure and outcome data |
| 4 | `select_instruments` | Select instruments |
| 5 | `harmonise_data` | Harmonise alleles |
| 6 | `run_mr` | Run IVW, Egger and weighted-median analyses |
| 7 | `sensitivity_analysis` | Check heterogeneity, pleiotropy and leave-one-out behaviour |
| 8 | `interpret_results` | Generate grounded interpretation and over-claim audit |
| 9 | `generate_report` | Generate the report |
| 10 | `export_session` | Export JSON, R and Python reproducibility materials |

### 4.4 Equivalent CLI Reproduction

```powershell
cd R:\project\Mendelian_randomization\mr_platform
python benchmark/scripts/run_target_prioritization.py
python benchmark/scripts/generate_case_study.py `
  --exposure ieu-a-300 `
  --outcome ieu-a-7 `
  --title "LDL-C to CHD grounded MR case study"
```

To rerun the real batch first:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
$env:OPENGWAS_JWT=(Get-Content -Raw '..\openGWAS_Token.txt').Trim()
python benchmark/scripts/run_batch_pairs.py --mode real --max-workers 4
python benchmark/scripts/summarize_batch_results.py
python benchmark/scripts/run_target_prioritization.py
python benchmark/scripts/generate_case_study.py `
  --exposure ieu-a-300 `
  --outcome ieu-a-7 `
  --title "LDL-C to CHD grounded MR case study"
Remove-Item Env:OPENGWAS_JWT -ErrorAction SilentlyContinue
```

### 4.5 Expected Outputs

```text
mr_platform/results/tables/target_prioritization_ranked.csv
mr_platform/case_studies/novel_target/novel_target_case.md
mr_platform/case_studies/novel_target/novel_target_case.html
```

### 4.6 Acceptance Criteria

- `target_prioritization_ranked.csv` marks LDL-C to CHD as high priority.
- The case study contains MR results, a sensitivity summary, interpretation and limitations.
- The interpretation does not contain unsupported clinical recommendations.
- Any confidence score is derived from structured evidence fields rather than free model assertion.

### 4.7 Manuscript Note

This case demonstrates the auditable path for an agent-assisted grounded interpretation. The manuscript should state that the current automatic interpretation audit still requires expert blinded review and live-LLM validation. It should not present a template-based audit as final proof of real-world LLM safety.

## 5. Case Output Archiving

After each reproduction run, archive:

```text
mr_platform/results/tables/<case>_summary.csv
mr_platform/benchmark/results/<case>/
mr_platform/case_studies/<case>/
```

For submission or supplementary material, also preserve:

- exact commands;
- package versions;
- OpenGWAS access date;
- QTL access date;
- random seed and configuration file;
- the fact that tokens are not stored, submitted or distributed.

## 6. Mapping to Manuscript Sections

| Case | Best manuscript location | Purpose |
|---|---|---|
| Web BMI to CHD | Methods or supplementary tutorial | Demonstrates the standard MR UI workflow |
| Web LDL-C to CHD | Results positive-control or supplementary tutorial | Demonstrates a classic positive control and report export |
| Agent PCSK9/IL6R pQTL | Results drug-target case and Data availability | Demonstrates a real UKB-PPP pQTL drug-target chain |
| Agent LDL-C grounded | Results interpretation-safety or supplementary case | Demonstrates auditable agent interpretation |

## 7. Minimal Reproduction Check

Run:

```powershell
Test-Path docs\reproducible_cases\case_web_bmi_chd.tsv
Test-Path docs\reproducible_cases\case_web_ldl_chd.tsv
Test-Path docs\reproducible_cases\agent_prompt_ldl_chd_grounded.md
Test-Path docs\reproducible_cases\agent_prompt_pcsk9_il6r_pqtl.md
```

Check that the release contains no tokens or controlled pQTL details:

```powershell
rg -n "OPENGWAS_JWT|SYNAPSE_AUTH_TOKEN|eyJ" release\causal-mcp-paper-release-2026-06-29
rg -n "processed|ukb_ppp.*csv|harmonised" release\causal-mcp-paper-release-2026-06-29\mr_platform\data\external_pqtl
```

Expected result: no sensitive output.
