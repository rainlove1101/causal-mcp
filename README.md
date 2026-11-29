# Causal-MCP 0.1.20

Causal-MCP exposes 24 MR/QTL tools through the Model Context Protocol over stdio. The optional browser interface exposes a smaller subset through a separate HTTP adapter.

## Install and check

```sh
cd mr_platform
python -m venv .venv
# Activate the environment for your operating system.
python -m pip install -e ".[dev,benchmark]"
python -m pytest tests -q
python benchmark/scripts/validate_mcp_protocol.py revision/v9/offline_run
```

Current local validation: 509 regression tests; 15 synthetic stdio calls with 9 checks; 128 computed reporting cases with 7 invariants. These are software checks, not live-agent or biological validation. Frozen numerical comparisons, simulations and molecular results retain their recorded earlier versions; selected IVW and weighted-median functions, harmonization and colocalization are unchanged; corrected Egger diagnostics and availability checks are separately validated. Final retained-instrument F summaries are corrected; this does not change the retained variant sets in the frozen runs. See [the reproduction guide](mr_platform/revision/v5/REPRODUCING.md).

Version 0.1.20 checks both accession and source_accession independently; a normal or empty primary identifier cannot mask a synthetic marker in another declaration. Any known synthetic/demo/simulation declaration triggers the shared permission/report path, and a conflicting real-data declaration fails before state replacement. Nonstring source identifiers fail explicitly. Forty-five added regressions cover sidecars, explicit provenance, cached/local GWAS, both alias orders, empty values, formal QTL-to-MR and both report languages. These are software checks, not new biological validation.

Version 0.1.19 reconciles explicit, table-attribute and sidecar feature sample sizes and source-family declarations before replacing either QTL or GWAS state. Missing feature N stays unknown; resource-wide N is not substituted. Equivalent source names are normalized, while conflicting declarations fail. Coordinate-based QTL, instrument selection, local LD and regional coloc use normalized autosomes 1-22; X/Y/MT are explicitly unsupported. Previous origin, inference, acquisition and report-binding repairs are retained. Frozen scientific outputs keep their recorded versions; no new biological validation is claimed.

The QTL loader now validates and retains declared source modes and sidecar/provenance declarations, requires explicit permission for known synthetic inputs, preserves unknown origin and saves retrieval location separately. Formal QTL-to-MR/report regressions cover both languages and failure-state preservation. The legacy drug_target_mr entry now provides only general molecular-association MR: caller-supplied gene labels remain unverified, no cis_mr_result is returned, and target priority scores and druggability conclusions are unavailable. Same-chromosome inputs and arbitrary gene names cannot establish gene-specific cis identity. Recommendation text states the weighted-median total-weight condition and I2_GX percent units. Version 0.1.17 inference corrections are retained; frozen scientific outputs keep their original versions.

Synthetic-source classification is shared across retrieval, local import and reporting, including simulation declarations and explicit synthetic accessions/URNs. Synthetic imports require explicit permission. File location is recorded separately from input origin; unknown origin stays unknown. Final F summaries describe retained instruments, with separate pre-filter fields.

## Browser subset

[Hosted interface](https://mr.deeptools.top). For local development, run the HTTP bridge on localhost:8765 and `npm ci && npm run dev` in `mr_platform/web`. The browser now retains session/selection IDs and explicit instrument SNPs, requests outcome associations for those SNPs, and retrieves the saved backend report. Downloads verify the complete artifact SHA-256. JSON exports are snapshots; R/Python exports are scaffolds requiring completion.

Unconnected advanced panels are unavailable. There are no client-generated bidirectional estimates, Phe-MR counts or drug-target scores. Explicit demo previews remain labeled and are not research results. Connection status is separate from dataset provenance; unknown input origin remains unknown. Known synthetic reports identify software checks and provide no biological evidence. The public HTTP adapter excludes local-file imports and research-only composite methods; trusted stdio exposes the documented inventory. This prototype has no production multiuser-isolation or clinical-use certification.

Each user supplies their own OpenGWAS JWT under [OpenGWAS access conditions](https://api.opengwas.io/api/). JWTs last 14 days. No owner token is shared through the public service. Rate limits require waiting for the service reset; generating a token does not reset allowance.

## Reproduce browser checks

With Node.js 24, from `mr_platform`, run `node --experimental-strip-types revision/v9/test_web_client.mjs` for the TypeScript request/selection and artifact checksum checks. The localhost-only `revision/v9/web_qa_server.py` supplies explicitly labeled synthetic fixtures and grants fixture-only demo permission in its audit. It is a test launcher and must not be deployed publicly. It exercises the actual browser against the same handlers; no live OpenGWAS or biological validation is implied.

## Evidence, figures and access

Application 0.1.20 is available in the fixed [v0.1.20-r1 release](https://github.com/rainlove1101/causal-mcp/releases/tag/v0.1.20-r1). This packaging revision updates public-availability documentation and citation metadata only; application code, tests and frontend assets are unchanged from v0.1.20. The [hosted interface](https://mr.deeptools.top) runs application 0.1.20. The original v0.1.20 tag, earlier tags and the v0.1.12-r1 scientific baseline remain available. Manifests identify immutable tracked snapshots, not a live publication-status registry. No release DOI is assigned.

The package includes source, tests, synthetic fixtures, frozen reference outputs, aggregate molecular context and reporting checks. Controlled original UKB-PPP associations, individual-level LD working files, credentials, full restricted-input transcripts, unpublished papers and private reviewer correspondence are excluded. Full molecular replay requires authorized original inputs. PCSK9 is a selected positive control, and primary IL6R is nonsignificant and pruning-sensitive. No new-target, prescribing, live-LLM or independent-human validation is claimed.

All four figures retain matching editable sources. [Figure 1 native PowerPoint](mr_platform/manuscript/figures/Figure1_sourcev5_editable.pptx); [Figures 2–4 scripts and exact data](mr_platform/manuscript/figure_sources/statistical_figures/). AI-assisted drafting and initial figure development were used. See CITATION.cff and LICENSE. The MIT software license does not relicense external data or dependencies.
