# Causal-MCP 0.1.17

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

Current local validation: 424 regression tests; 15 synthetic stdio calls with 9 checks; 128 computed reporting cases with 7 invariants. These are software checks, not live-agent or biological validation. Frozen numerical comparisons, simulations and molecular results retain their recorded earlier versions; selected IVW and weighted-median functions, harmonization and colocalization are unchanged; corrected Egger diagnostics and availability checks are separately validated. Final retained-instrument F summaries are corrected; this does not change the retained variant sets in the frozen runs. See [the reproduction guide](mr_platform/revision/v5/REPRODUCING.md).

Inference now requires finite effects, positive standard errors, valid P values and ordered confidence intervals. Degenerate or numerically collapsed simple-median and weighted-mode bootstraps return unavailable errors and cannot contribute to method agreement; fewer than two valid methods leaves agreement unassessable. Requests with no valid estimate fail without saving a successful analysis. The maximum_likelihood/ml options are withdrawn pending independently validated profile-likelihood inference: the former objective included a term inconsistent with the stated model. MR-Egger I2_GX now uses positive exposure coding and inverse-exposure-variance centering, reported on the percent scale. Twenty-seven additional boundary regressions cover direct, formal-tool and saved-report paths. A new 64-comparison R rerun confirms the selected estimator effects and native intervals; eight base-R I2_GX cases check unequal/equal SE, order and allele recoding. Earlier acquisition, chromosome-aware cis-window and explicit report-ID corrections remain in place. Frozen scientific results retain their recorded versions.

Synthetic-source classification is shared across retrieval, local import and reporting, including simulation declarations and explicit synthetic accessions/URNs. Synthetic imports require explicit permission. File location is recorded separately from input origin; unknown origin stays unknown. Final F summaries describe retained instruments, with separate pre-filter fields.

## Browser subset

[Hosted interface](https://mr.deeptools.top). For local development, run the HTTP bridge on localhost:8765 and `npm ci && npm run dev` in `mr_platform/web`. The browser now retains session/selection IDs and explicit instrument SNPs, requests outcome associations for those SNPs, and retrieves the saved backend report. Downloads verify the complete artifact SHA-256. JSON exports are snapshots; R/Python exports are scaffolds requiring completion.

Unconnected advanced panels are unavailable. There are no client-generated bidirectional estimates, Phe-MR counts or drug-target scores. Explicit demo previews remain labeled and are not research results. Connection status is separate from dataset provenance; unknown input origin remains unknown. Known synthetic reports identify software checks and provide no biological evidence. The public HTTP adapter excludes local-file imports and research-only composite methods; trusted stdio exposes the documented inventory. This prototype has no production multiuser-isolation or clinical-use certification.

Each user supplies their own OpenGWAS JWT under [OpenGWAS access conditions](https://api.opengwas.io/api/). JWTs last 14 days. No owner token is shared through the public service. Rate limits require waiting for the service reset; generating a token does not reset allowance.

## Reproduce browser checks

With Node.js 24, from `mr_platform`, run `node --experimental-strip-types revision/v9/test_web_client.mjs` for the TypeScript request/selection and artifact checksum checks. The localhost-only `revision/v9/web_qa_server.py` supplies explicitly labeled synthetic fixtures and grants fixture-only demo permission in its audit. It is a test launcher and must not be deployed publicly. It exercises the actual browser against the same handlers; no live OpenGWAS or biological validation is implied.

## Evidence, figures and access

[Current fixed release](https://github.com/rainlove1101/causal-mcp/releases/tag/v0.1.17). No DOI is assigned to this release. File manifests cover tracked release files and exclude the manifests themselves. Version 0.1.12-r1 remains a frozen scientific/release baseline; older snapshots remain in Git history.

The package includes source, tests, synthetic fixtures, frozen reference outputs, aggregate molecular context and reporting checks. Controlled original UKB-PPP associations, individual-level LD working files, credentials, full restricted-input transcripts, unpublished papers and private reviewer correspondence are excluded. Full molecular replay requires authorized original inputs. PCSK9 is a selected positive control, and primary IL6R is nonsignificant and pruning-sensitive. No new-target, prescribing, live-LLM or independent-human validation is claimed.

All four figures retain matching editable sources. [Figure 1 native PowerPoint](mr_platform/manuscript/figures/Figure1_sourcev5_editable.pptx); [Figures 2–4 scripts and exact data](mr_platform/manuscript/figure_sources/statistical_figures/). AI-assisted drafting and initial figure development were used. See CITATION.cff and LICENSE. The MIT software license does not relicense external data or dependencies.
