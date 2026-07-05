# pQTL Data Access Notes

Date: 2026-07-01

This note records the attempted acquisition of real pQTL data for the PCSK9/IL6R
drug-target MR and colocalisation case studies.

## UKB-PPP

Official project: `https://www.synapse.org/Synapse:syn51364943`

The Synapse API is accessible for metadata without authentication. The relevant
target files were located:

| Analysis | Gene | Synapse ID | File |
|---|---|---|---|
| European discovery | PCSK9 | `syn51468818` | `PCSK9_Q8NBP7_OID20235_v1_Cardiometabolic.tar` |
| European discovery | IL6R | `syn51470461` | `IL6R_P08887_OID20385_v1_Cardiometabolic.tar` |
| Combined | PCSK9 | `syn51476160` | `PCSK9_Q8NBP7_OID20235_v1_Cardiometabolic.tar` |
| Combined | IL6R | `syn51484294` | `IL6R_P08887_OID20385_v1_Cardiometabolic.tar` |

Anonymous metadata queries initially succeeded, but file download returned HTTP 403:

`Anonymous users have only READ access permission.`

Downloading the actual `.tar` files requires a Synapse account/token with
download permission. After the token was provided locally in
`synapase_token.txt`, authorised download succeeded for the European discovery
PCSK9 and IL6R tar files:

- `data/external_pqtl/ukb_ppp/PCSK9_Q8NBP7_OID20235_v1_Cardiometabolic.tar`
- `data/external_pqtl/ukb_ppp/IL6R_P08887_OID20385_v1_Cardiometabolic.tar`

These raw controlled-access files are ignored by git/release packaging.

To repeat the download:

```powershell
cd mr_platform
$env:SYNAPSE_AUTH_TOKEN="..."
python benchmark/scripts/download_pqtl_data.py --source ukb-ppp --genes PCSK9 IL6R --analysis "European discovery"
```

The download script writes:

- `data/external_pqtl/pqtl_download_manifest.csv`
- `data/external_pqtl/ukb_ppp/*.tar` if authorised download succeeds

The cis-pQTL extraction script then converts the tar files into local
analysis-ready CSV files:

```powershell
python benchmark/scripts/extract_ukbppp_cis_pqtl.py --gene PCSK9
python benchmark/scripts/extract_ukbppp_cis_pqtl.py --gene IL6R
```

Completed extraction summaries:

| Gene | cis variants | p<5e-8 variants | distance-pruned instruments | top variant | top log10P |
|---|---:|---:|---:|---|---:|
| PCSK9 | 12,685 | 583 | 3 | `1:55505647:G:T:imp:v1` | 375.816 |
| IL6R | 8,871 | 3,105 | 8 | `1:154518496:A:G:imp:v1` | 875.167 |

## deCODE

Official summary-data page: `https://www.decode.com/summarydata/`

The deCODE page is reachable with a browser user-agent. The pQTL/proteomics
links route through a JavaScript application:

- 2021 proteomics form: `https://download.decode.is/form/folder/proteomics`
- 2023 large-scale plasma proteomics form: `https://download.decode.com/form/largescaleplasma-2023`

The front-end submits requests through `/api/form` and uses reCAPTCHA before
issuing `/s3/download?token=...&file=...` links. The project should not attempt
to bypass this form. A researcher must request/download the permitted files
through the official deCODE portal, then run:

```powershell
cd mr_platform
python benchmark/scripts/run_real_pqtl_coloc_template.py `
  --gene PCSK9 `
  --pqtl data/local/pcsk9_pqtl.csv `
  --outcome data/local/chd_locus.csv
```

## OpenGWAS CHD Outcome and Real UKB-PPP Analysis

After the local OpenGWAS JWT was refreshed, authentication and outcome lookups
succeeded. CHD outcome statistics were fetched from OpenGWAS ID `ieu-a-7`
(`Coronary heart disease`) for the PCSK9 and IL6R cis regions.

Run from `mr_platform/`:

```powershell
$env:OPENGWAS_JWT="your-opengwas-token"
python benchmark/scripts/run_ukbppp_opengwas_mr_coloc.py --genes PCSK9 IL6R --outcome-id ieu-a-7
```

The script writes aggregate, publication-safe outputs:

- `results/tables/ukbppp_opengwas_pqtl_mr_coloc_results.csv`
- `results/tables/ukbppp_opengwas_pqtl_mr_methods.csv`

Variant-level pQTL/outcome harmonisation files and OpenGWAS regional extracts
are written under `data/external_pqtl/processed/`. They are controlled-access
derivatives or large intermediate files and are ignored by git/release
packaging.

Completed real-data results:

| Gene | Outcome | instruments | coloc variants | Primary MR beta | Primary MR OR (95% CI) | MR P | coloc PP.H4 |
|---|---|---:|---:|---:|---|---:|---:|
| PCSK9 | CHD (`ieu-a-7`) | 2 | 6,755 | 0.197 | 1.218 (1.129-1.315) | 4.27e-7 | 0.823 |
| IL6R | CHD (`ieu-a-7`) | 4 | 3,713 | -0.060 | 0.941 (0.904-0.981) | 3.85e-3 | 0.611 |

## Current Manuscript Implication

The manuscript can now report a real UKB-PPP pQTL/OpenGWAS CHD drug-target
case study in addition to the fixed-seed synthetic workflow exemplar. The claim
should remain cautious: PCSK9 shows strong coloc support in this run, whereas
IL6R is suggestive/moderate by PP.H4 and should not be framed as definitive
single-variant colocalisation without sensitivity analyses against alternative
CHD/CAD outcome datasets and LD-aware clumping.
