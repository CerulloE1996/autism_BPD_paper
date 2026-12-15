## The sensitivity fits of LOO #1 (ladder_prev_IQ_qual_socio_LKJ3_3_B23), each one change from it: one row a fit that has its
## marginal LOO saved, beside fit (1) itself: min ESS / R-hat (the LOO table's own functions,
## R_table_the_posteriors_of_the_best_CLC_fits_side_by_side.R:133-136), elpd_loo (SE), the elpd difference from (1) and its SE
## (paired loo_compare of the two marginal LOOs), p_loo, LOO-IC, and the posterior median (2.5%, 97.5%) of Pr(autism), Pr(BPD) and
## Pr(autism | BPD). Settings of each fit: settings_of_the_sensitivity_fits_of_LOO_1.txt. Rerun as each fit's LOO lands.
repo_dir <- getwd()
setwd(file.path(repo_dir, "real_APMS_CLC_MVOP_fits"))
library(loo)
source(file.path(repo_dir, "R_locked_APMS_middle_bands.R"))
source(file.path(repo_dir, "R_min_ESS_over_the_clinical_bands_and_the_prevalences.R"))
file_of_fit_1 <- "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1250_chains32_popmed4K50SD1_ladder_prev_IQ_qual_socio_LKJ3_3_B23_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_MargPrMod_prev_IQ_qual_socio.rds"
tags <- c("ladder_prev_IQ_qual_socio_LKJ3_3_B23_bounds", "ladder_prev_IQ_qual_socio_LKJ2_2_B23_bounds", "L1_sepL4_bd", "L1_sepL4",
          "L1_sAB1", "L1_sAB05", "L1_B11", "L1_K25", "L1_K100", "L1_PrA15", "L1_PrB033")
words <- c("correlations clinically bounded",
           "correlations clinically bounded, shared and departure LKJ(2)",
           "correlations separate in each class, LKJ(4) each, clinically bounded",
           "correlations separate in each class, LKJ(4) each",
           "$\\sigma_A$, $\\sigma_B$ $\\sim$ HN(0, 1)",
           "$\\sigma_A$, $\\sigma_B$ $\\sim$ HN(0, 0.5)",
           "weights $\\lambda_c \\sim$ Beta(1, 1)",
           "$\\kappa$ median 25",
           "$\\kappa$ median 100",
           "Pr(autism) prior 1.5--15\\%",
           "Pr(BPD $\\mid$ no autism) prior 0.33--2\\%")
fn_interval <- function(g, parameter, two_figures) {
  h <- which(g$parameter == parameter)
  if (length(h) != 1) return("--")
  q <- 100 * unlist(g[h, c("50%", "2.5%", "97.5%")])
  if (two_figures) {
    f <- sub(pattern = "\\.$", replacement = "", x = formatC(signif(q, 2), digits = 2, format = "fg", flag = "#"))
    return(paste0("$", f[1], "$ $(", f[2], ", ", f[3], ")$"))
  }
  return(sprintf("$%.1f$ $(%.1f, %.1f)$", q[1], q[2], q[3]))
}
fn_row <- function(label, file_of_the_fit, loo_of_the_fit, loo_of_fit_1) {
  fit <- readRDS(file = file_of_the_fit)
  g <- as.data.frame(fit$summary_generated_quantities, check.names = FALSE)
  ## (the largest nRhat of exactly the same Se, Sp and prevalences as the min ESS: the same function on minus the nRhat)
  g_nRhat <- g
  g_nRhat$n_eff <- -g$n_Rhat
  max_nRhat <- -fn_min_ESS_over_the_clinical_bands_and_the_prevalences(g_nRhat)
  est <- loo_of_the_fit$estimates
  if (is.null(loo_of_fit_1)) {
    difference <- "$0.0$ & $0.0$"
  } else {
    comparison <- loo_compare(list(fit_1 = loo_of_fit_1, sensitivity = loo_of_the_fit))
    d <- comparison["sensitivity", "elpd_diff"] - comparison["fit_1", "elpd_diff"]
    difference <- sprintf("$%.1f$ & $%.1f$", d, max(comparison[, "se_diff"]))
  }
  row <- sprintf("%s & $%.0f$ / $%.3f$ & $%.1f$ $(%.1f)$ & %s & $%.1f$ & $%.1f$ & %s & %s & %s \\\\",
                 label, fn_min_ESS_over_the_clinical_bands_and_the_prevalences(g), max_nRhat,
                 est["elpd_loo", "Estimate"], est["elpd_loo", "SE"], difference, est["p_loo", "Estimate"], est["looic", "Estimate"],
                 fn_interval(g, "prev_A_overall", TRUE), fn_interval(g, "prev_B_overall", TRUE), fn_interval(g, "Pr_A_given_B_overall", FALSE))
  rm(fit)
  gc()
  return(row)
}
loo_of_fit_1 <- readRDS(file = sub(pattern = "[.]rds$", replacement = "_marginal_loo.rds", x = file_of_fit_1))$loo
rows <- fn_row("(1) itself", file_of_fit_1, loo_of_fit_1, NULL)
for (i in 1:length(tags)) {
  ## (the tag followed by the Pr(autism) part of the name, so that L1_sepL4 never finds L1_sepL4_bd)
  ## (the sigma fits have "_sigma_logit_sd_<SD>_" between their tag and the Pr(autism) part)
  candidates <- list.files(".", pattern = paste0("^CLC_MVOP_.*_", tags[i], "_(sigma_logit_sd_[0-9.]+_)?PrA.*[.]rds$"))
  candidates <- candidates[!grepl("_draws[.]rds$|_loo[.]rds$|_N100_", candidates)]
  candidates <- candidates[file.exists(sub(pattern = "[.]rds$", replacement = "_marginal_loo.rds", x = candidates))]
  if (length(candidates) == 0) {
    cat(tags[i], ": no fit with its marginal LOO yet\n")
    next
  }
  file_of_the_fit <- candidates[order(file.mtime(candidates), decreasing = TRUE)][1]
  loo_of_the_fit <- readRDS(file = sub(pattern = "[.]rds$", replacement = "_marginal_loo.rds", x = file_of_the_fit))$loo
  rows <- c(rows, fn_row(words[i], file_of_the_fit, loo_of_the_fit, loo_of_fit_1))
  cat(tags[i], ":", file_of_the_fit, "\n")
}
## (the sensitivity analysis LOO-IC table is ranked by elpd, the highest first: the elpd is the row's third cell, "$-28294.9$ $(150.4)$")
elpd_of_each_row <- as.numeric(sub("^ *[$]([-0-9.]+)[$].*$", "\\1", sapply(strsplit(rows, " & ", fixed = TRUE), function(cells) cells[3])))
rows <- rows[order(elpd_of_each_row, decreasing = TRUE)]
cat("==== ROWS FOR THE PAPER, THE SENSITIVITY FITS OF (1) ====\n")
cat(rows, sep = "\n")
writeLines(rows, file.path(repo_dir, "sensitivity_fits_of_LOO_1/rows_of_the_sensitivity_table.txt"))
