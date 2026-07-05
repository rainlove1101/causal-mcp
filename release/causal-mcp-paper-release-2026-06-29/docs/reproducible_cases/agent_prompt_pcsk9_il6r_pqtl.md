# Agent Prompt: UKB-PPP pQTL Drug-target MR/Coloc

Act as a rigorous genetic-epidemiology agent. Use Causal-MCP to analyse genetic support for PCSK9 and IL6R in coronary heart disease using UKB-PPP European discovery pQTL data.

Requirements:

1. Use the locally authorised and extracted UKB-PPP cis-pQTL files.
2. Use OpenGWAS `ieu-a-7` as the coronary heart disease outcome.
3. For PCSK9 and IL6R, complete:
   - cis-pQTL instrument loading;
   - OpenGWAS CHD regional summary-statistic retrieval;
   - allele harmonisation;
   - MR analysis;
   - regional coloc.abf;
   - grounded interpretation.
4. Clearly distinguish strong, suggestive and inconclusive colocalisation evidence.
5. Do not present genetic evidence as proof of clinical efficacy.
6. Report result-table paths, key quantitative values, limitations and reproducible commands.

Equivalent reproducible command:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
$env:OPENGWAS_JWT=(Get-Content -Raw '..\openGWAS_Token.txt').Trim()
python benchmark/scripts/run_ukbppp_opengwas_mr_coloc.py --genes PCSK9 IL6R --outcome-id ieu-a-7
Remove-Item Env:OPENGWAS_JWT -ErrorAction SilentlyContinue
```
