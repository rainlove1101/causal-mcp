# Causal MCP 0.1.4 proposed release

Prepared locally on 23 November 2026. This is a reviewable release candidate, not a published repository, DOI, deployment or journal submission.

The canonical stdio MCP server exposes 24 tools. This revision adds explicit local-reference r² clumping with build/population/variant-identity checks, recorded reference exclusions and no silent fallback in explicit modes; strict QTL input validation before state changes; a log-rate association scale; stable upper-tail P values; and reference-aligned MR-Egger confidence intervals and underdispersion handling. Earlier weighted-median, allele-alignment and evidence-binding repairs are retained.

Measured checks: 159 regression tests; 64 matched R estimator/native-interval comparisons and three Egger edge cases; seven 1,000-replicate simulation settings plus F-filtered weak sensitivity; complete local raw-to-processed UKB-PPP association checks; European reference LD with R correlations; six full R coloc posterior comparisons; twelve pruning and ninety prior-grid calculations; SDK and raw JSON-RPC molecular workflows; real GEO-derived association input/stopping checks; and 128 computed reporting cases with seven automatic invariants.

The strict-reference primary IL6R result is nonsignificant and pruning-sensitive. Numerical equivalence to a reference does not establish causal validity. The package does not contain a live-agent benchmark, independent human scores, novel-target replication, a qualified ADME causal analysis or multi-signal colocalization. These capabilities are not represented as completed.

The proposed software archive excludes peer-review correspondence, manuscript drafts, controlled UKB-PPP association files, complete real-data transcripts, individual-level LD working files, credentials, installed R libraries and document-render caches. Original access conditions and third-party licenses remain applicable. The internal revision archive is a different, private artifact.
