#!/usr/bin/env Rscript
# WP-7 — Run R MR tools on the SAME frozen harmonised inputs as Causal-MCP.
#
# Reads each benchmark/results/frozen_inputs/<pair>.csv and runs
# MendelianRandomization::mr_ivw / mr_egger / mr_median with explicit settings,
# writing r_reference_explicit_settings.csv without replacing historical data.
#
# Usage:
#   Rscript benchmark/scripts/r/run_r_tools.R benchmark/results/frozen_inputs
#
# Requires: install.packages("MendelianRandomization")

args <- commandArgs(trailingOnly = TRUE)
frozen_dir <- if (length(args) >= 1) args[1] else "benchmark/results/frozen_inputs"
# Preserve the historical comparison. An explicit output may be supplied.
raw_csv <- if (length(args) >= 2) args[2] else file.path(dirname(frozen_dir), "r_reference_explicit_settings.csv")

suppressMessages(library(MendelianRandomization))

files <- list.files(frozen_dir, pattern = "\\.csv$", full.names = TRUE)
if (length(files) == 0) stop(paste("No frozen inputs in", frozen_dir))

out_rows <- list()
add_row <- function(pair, method, beta, se, pval, n) {
  out_rows[[length(out_rows) + 1]] <<- data.frame(
    pair_id = pair, tool = "R_MendelianRandomization", method = method,
    beta = beta, se = se, pval = pval, n_snp = n, error = NA_character_,
    stringsAsFactors = FALSE
  )
}

for (fpath in files) {
  pair <- tools::file_path_sans_ext(basename(fpath))
  d <- read.csv(fpath, stringsAsFactors = FALSE)
  if (nrow(d) < 3) next
  input <- mr_input(bx = d$beta_exp, bxse = d$se_exp,
                    by = d$beta_out, byse = d$se_out)

  res_ivw <- tryCatch(mr_ivw(input, model="fixed", distribution="normal", weights="simple"), error = function(e) NULL)
  if (!is.null(res_ivw))
    add_row(pair, "ivw", res_ivw@Estimate, res_ivw@StdError, res_ivw@Pvalue, res_ivw@SNPs)

  res_egg <- tryCatch(mr_egger(input, distribution="t-dist"), error = function(e) NULL)
  if (!is.null(res_egg))
    add_row(pair, "mr_egger", res_egg@Estimate, res_egg@StdError.Est, res_egg@Pvalue.Est, res_egg@SNPs)

  # Weighted-median definitions/bootstrap are not yet aligned with Python.
  res_med <- tryCatch(mr_median(input, weighting = "weighted", iterations=1000, seed=20260615), error = function(e) NULL)
  if (!is.null(res_med))
    add_row(pair, "weighted_median", res_med@Estimate, res_med@StdError, res_med@Pvalue, res_med@SNPs)
}

r_df <- do.call(rbind, out_rows)

# Merge with existing Causal-MCP rows (drop any prior R rows).
if (file.exists(raw_csv)) {
  prev <- read.csv(raw_csv, stringsAsFactors = FALSE)
  prev <- prev[prev$tool != "R_MendelianRandomization", , drop = FALSE]
  combined <- rbind(prev[names(r_df)], r_df)
} else {
  combined <- r_df
}
write.csv(combined, raw_csv, row.names = FALSE)
cat(sprintf("Wrote %d R rows to %s\n", nrow(r_df), raw_csv))
