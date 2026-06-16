#!/usr/bin/env Rscript
# MR-RAPS wrapper — called via r_bridge.run_r().
# Expects variables in environment: mr_data (data.frame), over_disp (logical), loss_fn (character).
# Writes raps_output.csv to the working directory.

suppressMessages(library(mr.raps))

# mr.raps(data, ...) expects a data.frame with these column names.
raps_df <- data.frame(
  beta.exposure = mr_data$beta_exposure,
  beta.outcome  = mr_data$beta_outcome,
  se.exposure   = mr_data$se_exposure,
  se.outcome    = mr_data$se_outcome
)

raps_result <- tryCatch(
  mr.raps(raps_df, diagnostics = FALSE,
          over.dispersion = over_disp, loss.function = loss_fn),
  error = function(e) list(error = conditionMessage(e))
)

if (!is.null(raps_result$error)) {
  out <- data.frame(
    error_msg = raps_result$error,
    beta = NA_real_, se = NA_real_, pval = NA_real_, tau2 = NA_real_
  )
} else {
  beta <- raps_result$beta.hat
  se   <- raps_result$beta.se
  pval <- 2 * pnorm(-abs(beta / se))
  tau2 <- if (!is.null(raps_result$tau2.hat)) raps_result$tau2.hat else NA_real_
  out  <- data.frame(
    error_msg = NA_character_,
    beta = beta, se = se, pval = pval, tau2 = tau2
  )
}

write.csv(out, "raps_output.csv", row.names = FALSE)
