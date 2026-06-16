#!/usr/bin/env Rscript
# MR-PRESSO wrapper — called via r_bridge.run_r().
# Expects variables in environment: mr_data (data.frame), seed (int), n_sim (int).
# Writes presso_output.csv to the working directory.

suppressMessages(library(MRPRESSO))

set.seed(seed)

# MRPRESSO reports resolution-limited p-values as strings like "<0.002".
parse_p <- function(x) {
  if (is.null(x)) return(NA_real_)
  x <- as.character(x)[1]
  suppressWarnings(as.numeric(sub("^<", "", x)))
}

presso <- tryCatch(
  mr_presso(
    BetaOutcome    = "beta_outcome",
    BetaExposure   = "beta_exposure",
    SdOutcome      = "se_outcome",
    SdExposure     = "se_exposure",
    OUTLIERtest    = TRUE,
    DISTORTIONtest = TRUE,
    data           = mr_data,
    NbDistribution = n_sim,
    SignifThreshold = 0.05
  ),
  error = function(e) list(error = conditionMessage(e))
)

if (!is.null(presso$error)) {
  out <- data.frame(
    error_msg = presso$error, global_pval = NA_real_, n_outliers = NA_integer_,
    outlier_indices = NA_character_, distortion_pval = NA_real_,
    corrected_beta = NA_real_, corrected_se = NA_real_
  )
} else {
  gtest <- presso[["MR-PRESSO results"]][["Global Test"]]
  dtest <- presso[["MR-PRESSO results"]][["Distortion Test"]]
  main  <- presso[["Main MR results"]]

  # Outlier indices from the Distortion Test (1-based) -> 0-based.
  outlier_idx <- integer(0)
  if (!is.null(dtest) && !is.null(dtest[["Outliers Indices"]])) {
    oi <- dtest[["Outliers Indices"]]
    if (length(oi) > 0 && !identical(oi, "No significant outliers")) {
      outlier_idx <- as.integer(oi) - 1L
    }
  }

  corr_beta <- NA_real_
  corr_se   <- NA_real_
  if (!is.null(main) && is.data.frame(main)) {
    cr <- main[grepl("Outlier-corrected", main[["MR Analysis"]], fixed = TRUE), ]
    if (nrow(cr) > 0) {
      corr_beta <- as.numeric(cr[["Causal Estimate"]][1])
      corr_se   <- as.numeric(cr[["Sd"]][1])
    }
  }

  out <- data.frame(
    error_msg       = NA_character_,
    global_pval     = parse_p(gtest$Pvalue),
    n_outliers      = length(outlier_idx),
    outlier_indices = paste(outlier_idx, collapse = ","),
    distortion_pval = if (!is.null(dtest)) parse_p(dtest$Pvalue) else NA_real_,
    corrected_beta  = corr_beta,
    corrected_se    = corr_se
  )
}

write.csv(out, "presso_output.csv", row.names = FALSE)
