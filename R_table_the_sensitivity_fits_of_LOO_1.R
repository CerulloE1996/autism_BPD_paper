## The sensitivity fits of LOO #1 (ladder_prev_IQ_qual_socio_LKJ3_3_B23), each one change from it: one row a fit that has its
## marginal LOO saved, beside fit (1) itself: min ESS / R-hat, elpd_loo (SE), the elpd difference from (1) and its SE
## (paired loo_compare of the two marginal LOOs), p_loo, LOO-IC and the posterior medians (2.5%, 97.5%) of
## Pr(ASD), Pr(BPD) and Pr(ASD | BPD). The appendix varies the LKJ priors with separate covariate effects.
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
           "$\\sigma_A$, $\\sigma_B$ $\\sim \\text{normal}^{+}(0, 1)$",
           "$\\sigma_A$, $\\sigma_B$ $\\sim \\text{normal}^{+}(0, 0.5)$",
           "weights $\\lambda^{[d]} \\sim \\text{Beta}(1, 1)$",
           "$\\kappa_{t}$ median 25",
           "$\\kappa_{t}$ median 100",
           "Pr(ASD) prior 1.5\\% to 15\\%",
           "Pr(BPD $\\mid$ no ASD) prior 0.33\\% to 2\\%")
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

      selected <- flags[flags$file == basename(file_of_the_fit), , drop = FALSE]
      fit <- readRDS(file_of_the_fit)
      x <- readRDS(sub("[.]rds$", "_marginal_loo.rds", file_of_the_fit))
      ans <- x$loo
      p <- ans$pointwise
      cols <- rownames(ans$estimates)
      n <- nrow(x$log_lik_marginal)
      k <- p[, "influence_pareto_k"]
      cutoff <- min(1 - 1 / log10(n), 0.7)
      rows <- which(!is.finite(k) | k >= cutoff)
      observed <- rowSums(fit$stan_data$y != -1L) > 0L
      positive <- which(x$log_lik_marginal > 0, arr.ind = TRUE)
      positive <- positive[observed[positive[, 2L]], , drop = FALSE]
      if (nrow(positive)) {

            stop("Positive log probability for an observed test result in ", file_of_the_fit,
                 ", draw ", positive[1L, 1L], ", person ", positive[1L, 2L])

      }
      empty <- !observed[rows]
      p[rows[empty], c(cols, "mcse_elpd_loo")] <- 0
      tier <- rep("PSIS", nrow(p))
      tier[rows[empty]] <- "No observed test"
      expected <- sprintf("re_LOO_r%d_i%d_result.rds", selected$rank, rows)
      for (j in which(!empty)) {

            i <- rows[j]
            one <- readRDS(file.path(folder, expected[j]))
            if (one$min_ESS <= 100 || one$percent_divergent > 3) {

                  stop(expected[j], ": min ESS ", one$min_ESS, ", ", one$percent_divergent, "% divergent")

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
      clin_rows <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(summary_of_the_fit = g,
                                                                          return_clinical_rows = TRUE)
      max_nRhat <- if ("n_Rhat" %in% names(g)) max(g$n_Rhat[clin_rows]) else NA_real_
      if (!is.finite(max_nRhat) && basename(folder) == "re_LOO_of_the_matched_APMS_fits") {

            ## The four burn-in endpoints and zero nuisance jitter are set in the APMS fit.
            h <- fit$hmc_info
            grouping <- NicoStan:::fn_nested_rhat_grouping_from_burnin(
                  n_chains_sampling = h$n_chains_sampling,
                  n_superchains = h$n_superchains,
                  n_chains_burnin = h$n_chains_burnin,
                  nuisance_jitter_scale = 0)
            bands <- fn_get_locked_APMS_middle_bands()$by_index
            overall <- grep("^Se_overall_ord\\[", g$parameter, value = TRUE)
            overall <- max(as.integer(sub("^Se_overall_ord\\[([0-9]+),.*", "\\1", overall)))
            quantities <- c("prev_A_overall", "prev_B_overall", "pi_11_overall",
                            "Pr_A_given_B_overall", "Pr_B_given_A_overall")
            for (t in seq_along(bands)) {

                  for (accuracy in c("Se", "Sp")) {

                        quantities <- c(quantities, sprintf("%s_overall_ord[%d,%d,%d]",
                                                            accuracy, overall, t, bands[[t]]))

                  }

            }
            ii <- match(quantities, g$parameter)
            draws <- readRDS(sub("[.]rds$", "_draws.rds", file_of_the_fit))
            values <- NicoStan:::fn_nested_rhat_from_draws_array(
                  draws_array = draws$trace_generated_quantities[, , ii, drop = FALSE],
                  nested_rhat_grouping = grouping)
            rm(draws)
            max_nRhat <- max(values)

      }
      est <- ans$estimates
      if (is.null(loo_of_fit_1)) {
        difference <- "$0.0$ & $0.0$"
      } else {
        comparison <- loo_compare(list(fit_1 = loo_of_fit_1, sensitivity = ans))
        d <- comparison["sensitivity", "elpd_diff"] - comparison["fit_1", "elpd_diff"]
        difference <- sprintf("$%.1f$ & $%.1f$", d, max(comparison[, "se_diff"]))
        cat(label, ": difference in elpd", d, ", paired SE", max(comparison[, "se_diff"]), ", ratio", d / max(comparison[, "se_diff"]), "\n")
      }
      row <- sprintf("%s & $%.0f$ / $%.3f$ & $%.1f$ $(%.1f)$ & %s & $%.1f$ & $%.1f$ & %s & %s & %s \\\\",
                     label, fn_min_ESS_over_the_clinical_bands_and_the_prevalences(g), max_nRhat,
                     est["elpd_loo", "Estimate"], est["elpd_loo", "SE"], difference,
                     est["p_loo", "Estimate"], est["looic", "Estimate"],
                     fn_interval(g, "prev_A_overall", TRUE), fn_interval(g, "prev_B_overall", TRUE),
                     fn_interval(g, "Pr_A_given_B_overall", FALSE))
      return(list(row = row,
                  loo = ans))

}
##
## ---- Changes from the original reference model -------------------------------------------------------------------------------------
##
flags <- readRDS(file.path("..", "inputs_of_applied_re_LOO", "marginal_re_LOO_of_the_flagged_people_with_the_top_ups.rds"))
folder_of_the_re_LOO <- file.path("..", "re_LOO_of_the_applied_CLC_paper_17_Dec_ALICE_results")
first <- fn_row("(1) itself", file_of_fit_1, flags, folder_of_the_re_LOO, NULL)
rows <- first$row
elpd_of_each_row <- first$loo$estimates["elpd_loo", "Estimate"]
tested <- unique(flags$model[flags$rank > 25L])
for (i in seq_along(tags)) {

      pattern <- paste0("^CLC_MVOP_.*_", tags[i], "_(with_top_up_1_)?(sigma_logit_sd_[0-9.]+_)?PrA.*[.]rds$")
      candidates <- list.files(".", pattern = pattern)
      candidates <- candidates[!grepl("_draws[.]rds$|_loo[.]rds$|_N100_|_randcov_tauSD|_B384_", candidates)]
      candidates <- candidates[file.exists(sub("[.]rds$", "_marginal_loo.rds", candidates))]
      ## (a fit with flagged people is the one the flags name: the joined fit, once it was continued)
      if (tags[i] %in% tested) candidates <- unique(flags$file[flags$model == tags[i] & flags$rank > 25L])
      if (!length(candidates)) {

            message(tags[i], ": no full-data fit with a saved marginal LOO")
            next

      }
      file_of_the_fit <- candidates[order(file.mtime(candidates), decreasing = TRUE)][1L]
      current <- fn_row(words[i], file_of_the_fit, flags, folder_of_the_re_LOO, first$loo)
      rows <- c(rows, current$row)
      elpd_of_each_row <- c(elpd_of_each_row, current$loo$estimates["elpd_loo", "Estimate"])
      cat(tags[i], ":", file_of_the_fit, "\n")

}
rows <- rows[order(elpd_of_each_row, decreasing = TRUE)]
out <- file.path(repo_dir, "sensitivity_fits_of_LOO_1")
writeLines(rows, file.path(out, "rows_of_the_sensitivity_table.txt"))
##
## ---- Wider LKJ priors with separate covariate effects ------------------------------------------------------------------------------
##
matched_folder <- file.path("..", "re_LOO_of_the_matched_APMS_fits")
ids <- c(29L, 38L, 39L, 46L, 40L, 41L)
eta <- c(4, 3, 2, 1.8, 1.2, 0.6)
omega <- rep(c("separate", "partially pooled"), each = 3L)
## The separate LKJ(4) fit is already in the sensitivity table.
original <- rows[grepl(paste0(words[4L], " & "), rows, fixed = TRUE)]
paper <- character(length(ids))
paper[1L] <- original
for (i in seq_along(ids)[-1L]) {

      manifest <- file.path(matched_folder, paste0("marginal_re_LOO_of_the_flagged_people_", ids[i], ".rds"))
      ## (a fit continued for more iterations has a list of its own beside the first one)
      longer <- sub("[.]rds$", "_with_the_top_up.rds", manifest)
      if (file.exists(longer)) manifest <- longer
      selected <- readRDS(manifest)
      current <- fn_row(selected$model[1L], unique(selected$file), selected, matched_folder, first$loo)
      paper[i] <- current$row
      cat("ID", ids[i], "exact refits:", sum(current$loo$tier == "Exact re-LOO"), "\n")

}
paper <- paste0("separate & ", omega, " & $", eta, "$", sub("^[^&]+", " ", paper))
writeLines(c("Block\tID\tReference for the elpd difference\tLaTeX row",
             paste("LKJ separate", ids, "(1), separate coefficients", paper, sep = "\t")),
           file.path(out, "rows_of_the_matched_APMS_sensitivity_analyses.tsv"))
