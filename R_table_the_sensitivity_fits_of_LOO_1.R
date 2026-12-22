## The sensitivity fits of LOO #1 (ladder_prev_IQ_qual_socio_LKJ3_3_B23), each one change from it: one row a fit that has its
## marginal LOO saved, beside fit (1) itself: min ESS / R-hat (the LOO table's own functions,
## R_table_the_posteriors_of_the_best_CLC_fits_side_by_side.R:133-136), elpd_loo (SE), the elpd difference from (1) and its SE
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

      stopifnot(length(file_of_the_fit) == 1L, !anyNA(flags[, c("file", "rank", "i", "k", "elpd")]))
      selected <- flags[flags$file == basename(file_of_the_fit), , drop = FALSE]
      if (nrow(selected)) {

            stopifnot(length(unique(selected$rank)) == 1L, !anyDuplicated(selected$i),
                      identical(unique(selected$fit_md5), unname(tools::md5sum(file_of_the_fit))))

      }
      ## (a refit without a person does not depend on the full fit: after a fit was continued, the refits which stay are held to the
      ##  fit they were made beside, by the flags' own four columns; flags without them: the full fit itself)
      if (is.null(selected$file_of_the_refit)) {

            selected$file_of_the_refit <- selected$file
            selected$fit_md5_of_the_refit <- selected$fit_md5
            selected$k_of_the_refit <- selected$k
            selected$elpd_of_the_refit <- selected$elpd

      }
      fit <- readRDS(file_of_the_fit)
      rc <- fit$stan_data$random_covariates
      stopifnot(is.null(rc) || identical(as.integer(rc), 0L),
                !grepl("_randcov_tauSD", basename(file_of_the_fit), fixed = TRUE))
      x <- readRDS(sub("[.]rds$", "_marginal_loo.rds", file_of_the_fit))
      ans <- x$loo
      p <- ans$pointwise
      cols <- rownames(ans$estimates)
      n <- nrow(x$log_lik_marginal)
      k <- p[, "influence_pareto_k"]
      cutoff <- min(1 - 1 / log10(n), 0.7)
      rows <- which(!is.finite(k) | k >= cutoff)
      stopifnot(n == x$draws, all(selected$draws == n), all(selected$threshold == cutoff),
                nrow(p) == nrow(fit$stan_data$y), ncol(x$log_lik_marginal) == nrow(p),
                identical(as.integer(fit$test_perm), as.integer(x$test_perm)),
                identical(as.integer(rows), as.integer(selected$i)),
                all(k[rows] == selected$k), all(p[rows, "elpd_loo"] == selected$elpd),
                identical(loo:::table_of_estimates(p[, cols, drop = FALSE]), ans$estimates))
      observed <- rowSums(fit$stan_data$y != -1L) > 0L
      stopifnot(!anyNA(observed), all(is.finite(x$log_lik_marginal)))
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
      n_chains_sampling <- if (is.null(selected$n_chains_sampling)) rep(4L, nrow(selected)) else
                           selected$n_chains_sampling
      expected_chains <- rep(4L, nrow(selected))
      if (basename(folder) == "re_LOO_of_the_matched_APMS_fits") {

            clinical <- as.data.frame(fit$summary_generated_quantities, check.names = FALSE)
            minimum <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(clinical)
            pct <- fit$divergences$pct_divs
            stopifnot(length(minimum) == 1L, is.finite(minimum), minimum > 500,
                      length(pct) == 1L, is.finite(pct), pct >= 0, pct <= 3)
            nc <- fit$hmc_info$n_chains_sampling
            it <- x$iterations_of_the_fit_used
            requested <- length(it) * nc
            omitted <- (requested - n) / nc
            stopifnot(length(nc) == 1L, nc > 0L, requested == 1024L, n > 0L, n %% nc == 0L,
                      omitted >= 0L, omitted <= 0.01 * requested, x$fresh_nuisance_values_per_draw == 200L,
                      all(it == round(seq(1, fit$hmc_info$n_iter, length.out = length(it)))))
            if (omitted > 0) cat("MODEL", selected$rank[1L], "draws", n, "omitted per chain", omitted, "\n")
            id <- selected$rank[1L]
            d <- fit$stan_data
            stopifnot(nrow(selected) > 0L, id %in% c(38:41, 46L))
            pooled_correlations <- id %in% c(40L, 41L, 46L)
            eta <- c(3, 2, 1.2, 0.6, 1.8)[match(id, c(38:41, 46L))]
            stopifnot(all(selected$rank == id), length(unique(selected$model)) == 1L,
                      identical(as.integer(d$pool_correlations_across_classes), as.integer(pooled_correlations)),
                      identical(as.integer(d$pool_cutpoints_across_classes), 1L),
                      fit$hmc_info$n_iter > 0L, fit$hmc_info$n_iter <= 10000L,
                      grepl(paste0("_", selected$model[1L], "_PrA_"), basename(file_of_the_fit), fixed = TRUE))
            if (id == 38L) {

                  stopifnot(selected$model[1L] == "lb_ne_sep_pooledC", is.null(d$random_covariates),
                            is.null(d$prior_tau_cov_sd), fit$hmc_info$n_chains_sampling == 16L,
                            fit$hmc_info$n_iter == 2000L)

            } else {

                  stopifnot(identical(as.integer(d$random_covariates), 0L),
                            fit$hmc_info$n_chains_sampling == 8L, length(d$prior_tau_cov_sd) == 1L,
                            is.na(d$prior_tau_cov_sd))

            }
            if (pooled_correlations) {

                  stopifnot(identical(as.numeric(d$prior_LKJ_global), eta),
                            identical(as.numeric(d$prior_LKJ_departure), eta),
                            identical(as.numeric(d$prior_lambda_shape_a), 2),
                            identical(as.numeric(d$prior_lambda_shape_b), 3))

            } else {

                  stopifnot(identical(as.numeric(d$prior_LKJ), rep(eta, 4L)))

            }
            expected_chains[] <- 16L

      }
      stopifnot(length(n_chains_sampling) == nrow(selected),
                identical(as.integer(n_chains_sampling), as.integer(expected_chains)))
      stopifnot(identical(file.exists(file.path(folder, expected)), !unname(empty)))
      for (j in which(!empty)) {

            i <- rows[j]
            one <- readRDS(file.path(folder, expected[j]))
            fields <- c("rank", "person", "file_of_the_full_fit", "fit_md5", "pareto_k", "threshold",
                        "n_chains", "n_draws", "n_iter", "fresh_nuisance_values_per_draw", "elpd_loo_exact",
                        "elpd_loo_psis_of_the_full_fit", "mcse", "min_ESS", "percent_divergent")
            stopifnot(all(lengths(one[fields]) == 1L), all(is.finite(one$log_lik_of_the_person)),
                      all(c("n_eff", "n_eff_tail", "n_eff_sd") %in% names(one$diagnostics)))
            ll <- one$log_lik_of_the_person
            d <- one$diagnostics
            ## The requested iterations are equally spaced. Reconstruct those retained by the marginal score.
            stopifnot(one$n_chains == n_chains_sampling[j], one$n_chains > 0L, 1024L %% one$n_chains == 0L)
            per_chain <- 1024L %/% one$n_chains
            used <- as.integer(round(seq(1, one$n_iter, length.out = per_chain)))
            if (!is.null(one$draws_not_finite)) {

                  bad <- one$draws_not_finite
                  stopifnot(basename(folder) == "re_LOO_of_the_matched_APMS_fits",
                            is.integer(bad), length(bad) > 0L, length(bad) <= 0.01 * 1024L,
                            !anyDuplicated(bad), all(bad %in% seq_len(1024L)),
                            length(one$score_log_md5) == 1L, !is.na(one$score_log_md5),
                            grepl("^[a-f0-9]{32}$", one$score_log_md5))
                  used <- used[-unique((bad - 1L) %% per_chain + 1L)]

            }
            stopifnot(one$rank == selected$rank[j], one$person == i, one$pareto_k == selected$k_of_the_refit[j],
                      identical(one$file_of_the_full_fit, selected$file_of_the_refit[j]),
                      identical(one$fit_md5, selected$fit_md5_of_the_refit[j]), one$threshold == cutoff,
                      identical(as.integer(one$test_perm), as.integer(fit$test_perm)),
                      one$elpd_loo_psis_of_the_full_fit == selected$elpd_of_the_refit[j],
                      identical(as.integer(one$iterations_used), used),
                      one$n_draws == length(used) * one$n_chains,
                      one$fresh_nuisance_values_per_draw == 200L,
                      length(ll) == one$n_draws, all(ll <= 0), is.finite(one$elpd_loo_exact),
                      one$elpd_loo_exact == max(ll) + log(mean(exp(ll - max(ll)))),
                      is.finite(one$min_ESS), one$min_ESS == min(d$n_eff, d$n_eff_tail, d$n_eff_sd),
                      one$min_ESS > 100, one$percent_divergent >= 0, one$percent_divergent <= 3,
                      is.finite(one$mcse), one$mcse >= 0)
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
      clin_rows <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(summary_of_the_fit = g,
                                                                          return_clinical_rows = TRUE)
      max_nRhat <- if ("n_Rhat" %in% names(g)) max(g$n_Rhat[clin_rows]) else NA_real_
      if (!is.finite(max_nRhat) && basename(folder) == "re_LOO_of_the_matched_APMS_fits") {

            ## The four burn-in endpoints and zero nuisance jitter are set in the APMS fit.
            h <- fit$hmc_info
            stopifnot(h$n_chains_burnin == 4L, h$n_superchains == 4L, h$n_chains_sampling > h$n_superchains)
            grouping <- NicoStan:::fn_nested_rhat_grouping_from_burnin(
                  n_chains_sampling = h$n_chains_sampling,
                  n_superchains = h$n_superchains,
                  n_chains_burnin = h$n_chains_burnin,
                  nuisance_jitter_scale = 0)
            stopifnot(grouping$status == "ok", grouping$n_chains_omitted == 0L)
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
            stopifnot(!anyNA(ii), !anyDuplicated(ii))
            draws <- readRDS(sub("[.]rds$", "_draws.rds", file_of_the_fit))
            stopifnot(identical(draws$joined_from, fit$joined_from),
                      identical(as.character(draws$names_generated_quantities[ii]), quantities),
                      dim(draws$trace_generated_quantities)[1L] == h$n_iter,
                      dim(draws$trace_generated_quantities)[2L] == h$n_chains_sampling)
            values <- NicoStan:::fn_nested_rhat_from_draws_array(
                  draws_array = draws$trace_generated_quantities[, , ii, drop = FALSE],
                  nested_rhat_grouping = grouping)
            rm(draws)
            stopifnot(length(values) == length(ii), all(is.finite(values)), setequal(ii, clin_rows))
            max_nRhat <- max(values)
            stopifnot(is.finite(max_nRhat))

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
      return(list(row = row, loo = ans, y = fit$stan_data$y,
                  n_chains_sampling = fit$hmc_info$n_chains_sampling,
                  n_superchains = fit$hmc_info$n_superchains,
                  draws_of_the_score = n))

}
##
## ---- Changes from the original reference model -------------------------------------------------------------------------------------
##
flags <- readRDS(file.path("..", "inputs_of_applied_re_LOO", "marginal_re_LOO_of_the_flagged_people_with_the_top_ups.rds"))
folder_of_the_re_LOO <- file.path("..", "re_LOO_of_the_applied_CLC_paper_17_Dec_ALICE_results")
stopifnot(all(flags$file[flags$rank == 1L] == file_of_fit_1), all(flags$rank[flags$file == file_of_fit_1] == 1L))
first <- fn_row("(1) itself", file_of_fit_1, flags, folder_of_the_re_LOO, NULL)
rows <- first$row
elpd_of_each_row <- first$loo$estimates["elpd_loo", "Estimate"]
tested <- unique(flags$model[flags$rank > 25L])
stopifnot(all(tested %in% tags), !anyDuplicated(tags))
for (i in seq_along(tags)) {

      pattern <- paste0("^CLC_MVOP_.*_", tags[i], "_(with_top_up_1_)?(sigma_logit_sd_[0-9.]+_)?PrA.*[.]rds$")
      candidates <- list.files(".", pattern = pattern)
      candidates <- candidates[!grepl("_draws[.]rds$|_loo[.]rds$|_N100_|_randcov_tauSD|_B384_", candidates)]
      candidates <- candidates[file.exists(sub("[.]rds$", "_marginal_loo.rds", candidates))]
      ## (a fit with flagged people is the one the flags name: the joined fit, once it was continued)
      if (tags[i] %in% tested) candidates <- unique(flags$file[flags$model == tags[i] & flags$rank > 25L])
      if (!length(candidates)) {

            stopifnot(!tags[i] %in% tested)
            message(tags[i], ": no full-data fit with a saved marginal LOO")
            next

      }
      file_of_the_fit <- candidates[order(file.mtime(candidates), decreasing = TRUE)][1L]
      stopifnot(all(flags$file[flags$model == tags[i] & flags$rank > 25L] == file_of_the_fit))
      current <- fn_row(words[i], file_of_the_fit, flags, folder_of_the_re_LOO, first$loo)
      stopifnot(identical(current$y, first$y))
      id <- unique(flags$rank[flags$file == file_of_the_fit])
      stopifnot(length(id) == 1L || (grepl("_with_top_up_1_", file_of_the_fit) && !any(flags$rank == 25L + i)),
                all(id == 25L + i))
      rows <- c(rows, current$row)
      elpd_of_each_row <- c(elpd_of_each_row, current$loo$estimates["elpd_loo", "Estimate"])
      cat(tags[i], ":", file_of_the_fit, "\n")

}
stopifnot(length(rows) >= length(tested) + 1L, all(is.finite(elpd_of_each_row)))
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
original <- rows[startsWith(rows, paste0(words[4L], " & "))]
stopifnot(length(original) == 1L)
paper <- character(length(ids))
paper[1L] <- original
for (i in seq_along(ids)[-1L]) {

      manifest <- file.path(matched_folder, paste0("marginal_re_LOO_of_the_flagged_people_", ids[i], ".rds"))
      ## (a fit continued for more iterations has a list of its own beside the first one)
      longer <- sub("[.]rds$", "_with_the_top_up.rds", manifest)
      if (file.exists(longer)) manifest <- longer
      selected <- readRDS(manifest)
      stopifnot(nrow(selected) > 0L, all(selected$rank == ids[i]), length(unique(selected$file)) == 1L,
                length(unique(selected$model)) == 1L, all(selected$n_chains_sampling == 16L))
      current <- fn_row(selected$model[1L], unique(selected$file), selected, matched_folder, first$loo)
      stopifnot(identical(current$y, first$y), current$n_superchains == 4L,
                current$n_chains_sampling %% current$n_superchains == 0L)
      paper[i] <- current$row
      cat("ID", ids[i], "exact refits:", sum(current$loo$tier == "Exact re-LOO"), "\n")

}
paper <- paste0("separate & ", omega, " & $", eta, "$", sub("^[^&]+", " ", paper))
stopifnot(!anyNA(paper), all(lengths(strsplit(paper, " & ", fixed = TRUE)) == 12L))
writeLines(c("Block\tID\tReference for the elpd difference\tLaTeX row",
             paste("LKJ separate", ids, "(1), separate coefficients", paper, sep = "\t")),
           file.path(out, "rows_of_the_matched_APMS_sensitivity_analyses.tsv"))
