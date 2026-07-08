# Causal-MCP FAQ

## Can I use my own GWAS data in Causal-MCP?

Yes. Save your GWAS summary statistics as a Parquet file with the required columns (`rsid, chr, position, ea, oa, beta, se, p`) and place it in `data/gwas_db/`. Causal-MCP auto-discovers it — no code changes needed. See the full guide: [Custom GWAS Import Guide](custom_gwas_import_guide.md).

## Can I use demo fallback results in a paper?

No. Demo fallback exists only for UI testing and tutorials.

## Why do my results differ from TwoSampleMR?

The common causes are different clumping rules, allele harmonisation, proxy SNP settings, or missing outcome associations. For benchmark experiments, compare tools on the same harmonised input.

## What makes a drug-target MR result credible?

Use cis instruments, strong F-statistics, consistent MR methods, no major pleiotropy signal, coloc support, and a safety scan.

## What file format does Causal-MCP expect for custom GWAS data?

Parquet (`.parquet`). CSV files are not directly supported by the local database loader, but you can convert CSV to Parquet with one line: `pd.read_csv("my.csv").to_parquet("my.parquet")`.

## How do I know my custom GWAS data loaded correctly?

```python
from mr_analysis_mcp.data.local_gwas_db import LocalGWASDB
db = LocalGWASDB()
print(db.has("your-gwas-id"))  # → True
print(db.load("your-gwas-id").head())
```

