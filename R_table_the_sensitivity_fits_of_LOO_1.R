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
##
## ---- The marginal score and the sensitivity analysis for one fit -------------------------------------------------------------------
##
fn_row <- function(label,
                   file_of_the_fit,
                   flags,
                   folder,
                   loo_of_fit_1) {

      if (length(file_of_the_fit) != 1L || anyNA(flags[, c("file", "rank", "i", "k", "elpd")])) {
            stop("invalid manifest or fit")
      }
      selected <- flags[flags$file == basename(file_of_the_fit), , drop = FALSE]
      if (nrow(selected)) {

            if (length(unique(selected$rank)) != 1L || anyDuplicated(selected$i) ||
                !identical(unique(selected$fit_md5), unname(tools::md5sum(file_of_the_fit)))) {
                  stop("manifest fit mismatch")
            }

      }
      fit <- readRDS(file_of_the_fit)
      x <- readRDS(sub("[.]rds$", "_marginal_loo.rds", file_of_the_fit))
      ans <- x$loo
      p <- ans$pointwise
      cols <- rownames(ans$estimates)
      n <- nrow(x$log_lik_marginal)
      k <- p[, "influence_pareto_k"]
      cutoff <- min(1 - 1 / log10(n), 0.7)
      rows <- which(!is.finite(k) | k >= cutoff)
      if (n != x$draws || !all(selected$draws == n) || !all(selected$threshold == cutoff) ||
          nrow(p) != nrow(fit$stan_data$y) || ncol(x$log_lik_marginal) != nrow(p) ||
          !identical(as.integer(fit$test_perm), as.integer(x$test_perm)) ||
          !identical(as.integer(rows), as.integer(selected$i)) ||
          !all(k[rows] == selected$k) || !all(p[rows, "elpd_loo"] == selected$elpd) ||
          !identical(loo:::table_of_estimates(p[, cols, drop = FALSE]), ans$estimates)) {
            stop("marginal LOO check failed")
      }
      empty <- rowSums(fit$stan_data$y[rows, , drop = FALSE] != -1L) == 0L
      if (anyNA(empty)) stop("NA in observed test check")
      p[rows[empty], c(cols, "mcse_elpd_loo")] <- 0
      tier <- rep("PSIS", nrow(p))
      tier[rows[empty]] <- "No observed test"
      expected <- sprintf("re_LOO_r%d_i%d_result.rds", selected$rank, rows)
      if (!identical(file.exists(file.path(folder, expected)), !unname(empty))) {
            stop("re-LOO result file presence mismatch")
      }
      for (j in which(!empty)) {

            i <- rows[j]
            one <- readRDS(file.path(folder, expected[j]))
            fields <- c("rank", "person", "file_of_the_full_fit", "fit_md5", "pareto_k", "threshold",
                        "n_chains", "n_draws", "n_iter", "fresh_nuisance_values_per_draw", "elpd_loo_exact",
                        "elpd_loo_psis_of_the_full_fit", "mcse", "min_ESS", "percent_divergent")
            if (!all(lengths(one[fields]) == 1L) || !all(is.finite(one$log_lik_of_the_person)) ||
                !all(c("n_eff", "n_eff_tail", "n_eff_sd") %in% names(one$diagnostics))) {
                  stop("invalid re-LOO result fields")
            }
            ll <- one$log_lik_of_the_person
            d <- one$diagnostics
            used <- as.integer(round(seq(1, one$n_iter, length.out = one$n_draws / one$n_chains)))
            if (one$rank != selected$rank[j] || one$person != i || one$pareto_k != k[i] ||
                !identical(one$file_of_the_full_fit, selected$file[j]) ||
                !identical(one$fit_md5, selected$fit_md5[j]) || one$threshold != cutoff ||
                !identical(as.integer(one$test_perm), as.integer(fit$test_perm)) ||
                one$elpd_loo_psis_of_the_full_fit != p[i, "elpd_loo"] ||
                !identical(as.integer(one$iterations_used), used) ||
                one$n_chains != 4L || one$n_draws != 1024L || one$fresh_nuisance_values_per_draw != 200L ||
                length(ll) != one$n_draws || !is.finite(one$elpd_loo_exact) ||
                one$elpd_loo_exact != max(ll) + log(mean(exp(ll - max(ll)))) ||
                !is.finite(one$min_ESS) || one$min_ESS != min(d$n_eff, d$n_eff_tail, d$n_eff_sd) ||
                one$min_ESS <= 100 || one$percent_divergent < 0 || one$percent_divergent > 3 ||
                !is.finite(one$mcse) || one$mcse < 0) stop("re-LOO result check failed")
            if (one$percent_divergent > 1) {

                  message(expected[j], ": ", one$percent_divergent, "% divergent")

            }
            p[i, "p_loo"] <- p[i, "p_loo"] + (p[i, "elpd_loo"] - one$elpd_loo_exact)
            p[i, "elpd_loo"] <- one$elpd_loo_exact
            p[i, "mcse_elpd_loo"] <- one$mcse
            p[i, "looic"] <- -2 * one$elpd_loo_exact
            tier[i] <- "Exact re-LOO"

      }
      ans$pointwise <- p
      ans$estimates <- loo:::table_of_estimates(p[, cols, drop = FALSE])
      for (term in cols) {

            ans[[term]] <- ans$estimates[term, "Estimate"]
            ans[[paste0("se_", term)]] <- ans$estimates[term, "SE"]

      }
      ans$tier <- tier
      if (is.null(label)) return(ans)

      g <- as.data.frame(fit$summary_generated_quantities, check.names = FALSE)
      ## The largest nested R-hat for the same quantities as the minimum ESS.
      g_nRhat <- g
      g_nRhat$n_eff <- -g$n_Rhat
      max_nRhat <- -fn_min_ESS_over_the_clinical_bands_and_the_prevalences(g_nRhat)
      est <- ans$estimates
      if (is.null(loo_of_fit_1)) {
        difference <- "$0.0$ & $0.0$"
      } else {
        comparison <- loo_compare(list(fit_1 = loo_of_fit_1, sensitivity = ans))
        d <- comparison["sensitivity", "elpd_diff"] - comparison["fit_1", "elpd_diff"]
        difference <- sprintf("$%.1f$ & $%.1f$", d, max(comparison[, "se_diff"]))
      }
      row <- sprintf("%s & $%.0f$ / $%.3f$ & $%.1f$ $(%.1f)$ & %s & $%.1f$ & $%.1f$ & %s & %s & %s \\\\",
                     label, fn_min_ESS_over_the_clinical_bands_and_the_prevalences(g), max_nRhat,
                     est["elpd_loo", "Estimate"], est["elpd_loo", "SE"], difference,
                     est["p_loo", "Estimate"], est["looic", "Estimate"],
                     fn_interval(g, "prev_A_overall", TRUE), fn_interval(g, "prev_B_overall", TRUE),
                     fn_interval(g, "Pr_A_given_B_overall", FALSE))
      return(list(row = row, loo = ans))

}
##
## ---- Changes from the original reference model -------------------------------------------------------------------------------------
##
flags <- readRDS(file.path(repo_dir, "inputs_of_applied_re_LOO", "marginal_re_LOO_of_the_flagged_people.rds"))
folder_of_the_re_LOO <- file.path(repo_dir, "re_LOO_of_the_applied_CLC_paper_17_Dec_ALICE_results")
if (!all(flags$file[flags$rank == 1L] == file_of_fit_1) ||
    !all(flags$rank[flags$file == file_of_fit_1] == 1L)) {
      stop("rank 1 mismatch")
}
first <- fn_row("(1) itself", file_of_fit_1, flags, folder_of_the_re_LOO, NULL)
rows <- first$row
elpd_of_each_row <- first$loo$estimates["elpd_loo", "Estimate"]
tested <- unique(flags$model[flags$rank > 25L])
if (!all(tested %in% tags) || anyDuplicated(tags)) stop("sensitivity tags mismatch")
for (i in seq_along(tags)) {

      pattern <- paste0("^CLC_MVOP_.*_", tags[i], "_(sigma_logit_sd_[0-9.]+_)?PrA.*[.]rds$")
      candidates <- list.files(".", pattern = pattern)
      candidates <- candidates[!grepl("_draws[.]rds$|_loo[.]rds$|_N100_", candidates)]
      candidates <- candidates[file.exists(sub("[.]rds$", "_marginal_loo.rds", candidates))]
      if (!length(candidates)) {

            if (tags[i] %in% tested) stop("missing sensitivity fit in manifest: ", tags[i])
            message(tags[i], ": no full-data fit with a saved marginal LOO")
            next

      }
      file_of_the_fit <- candidates[order(file.mtime(candidates), decreasing = TRUE)][1L]
      if (!all(flags$file[flags$model == tags[i] & flags$rank > 25L] == file_of_the_fit)) {
            stop("sensitivity fit mismatch: ", tags[i])
      }
      current <- fn_row(words[i], file_of_the_fit, flags, folder_of_the_re_LOO, first$loo)
      rows <- c(rows, current$row)
      elpd_of_each_row <- c(elpd_of_each_row, current$loo$estimates["elpd_loo", "Estimate"])
      cat(tags[i], ":", file_of_the_fit, "\n")

}
if (length(rows) < length(tested) + 1L || !all(is.finite(elpd_of_each_row))) stop("sensitivity rows incomplete")
rows <- rows[order(elpd_of_each_row, decreasing = TRUE)]
cat("==== ROWS FOR THE PAPER, THE SENSITIVITY FITS OF (1) ====\n")
cat(rows, sep = "\n")
writeLines(rows, file.path(repo_dir, "sensitivity_fits_of_LOO_1/rows_of_the_sensitivity_table.txt"))
