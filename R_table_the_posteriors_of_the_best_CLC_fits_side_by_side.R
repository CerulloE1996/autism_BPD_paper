## the posteriors of the best CLC-MVOP fits side by side, one column per fit (the fits the LOO table does not mark as worse than
## the best): marginal Se of every test at its three prior cut-offs, then the marginal Sp, then the prevalences; median
## (2.5%, 97.5%), percent; printed as the rows of the paper's table (pasted into the live Overleaf project)
## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( APMS_LOCKED_BASELINE = NULL)
}

repo_dir <- getwd()
setwd(file.path(repo_dir, "real_APMS_CLC_MVOP_fits"))
library(loo)
##
## ---- every lbl1LB fit, ranked together by paired loo_compare of the marginal LOOs (GHK nuisance values integrated out): the 18
##      with clinical priors and the cut-point pooling prior log(kappa) ~ t(1000, log 50, 0.50); the 7 refits of the settings of
##      the best 7 of those with the weaker pooling prior log(kappa) ~ t(1000, log 100, 1.00); the refits with the weak prior set
##      (set1) of the same settings, as they finish. A model's number is its rank. The top set: rank 1 and every fit within 1.96
##      SE of it
locked_baseline_mode <- ((if (exists("inputs") && !is.null(inputs[["APMS_LOCKED_BASELINE"]])) inputs[["APMS_LOCKED_BASELINE"]] else ("0")) == "1")
if (locked_baseline_mode) {

      source_rows <- parse(file = file.path(repo_dir, "R_table_the_sensitivity_fits_of_LOO_1.R"))
      definition <- grep("^fn_row <-", as.character(source_rows))
      stopifnot(length(definition) == 1L)
      eval(source_rows[[definition]])
      flags <- readRDS(file.path(repo_dir, "inputs_of_applied_re_LOO",
                                 "marginal_re_LOO_of_the_flagged_people.rds"))
      folder_of_the_re_LOO <- file.path(repo_dir, "re_LOO_of_the_applied_CLC_paper_17_Dec_ALICE_results")
      all_rds <- list.files(".", pattern = "^CLC_MVOP_.*[.]rds$")
      all_rds <- all_rds[!grepl("_draws[.]rds$|_loo|_s[78][0-9]*_", all_rds)]
      exclude <- "_lb_(GS|BR)|_SW06_corr_|_bounds_|_LKJ[124]_|_LKJ2_4_|_LKJ1_4_|_sigmaA|_CommSe|_pop1own"
      all_rds <- all_rds[grepl("_(ladder_|lb_)", all_rds) & !grepl(exclude, all_rds)]
      all_rds <- all_rds[file.exists(sub("[.]rds$", "_marginal_loo.rds", all_rds))]
      tag <- "^.*_(ladder_[A-Za-z0-9_]+|lb_[A-Za-z0-9_]+)_(SDx[0-9.]+_)?(PrA_2_10|PrBnotA|prior_on).*$"
      tags_found <- sub(tag, "\\1", all_rds)
      tags_found <- sub("_PrA_2_10.*$", "", tags_found)
      tags_found <- sub("_LKJ[0-9_]+_B[0-9]+$", "", tags_found)
      files_of_every_fit <- character(0)
      for (tg in unique(tags_found)) {

            cand <- all_rds[tags_found == tg]
            files_of_every_fit <- c(files_of_every_fit, cand[order(file.mtime(cand), decreasing = TRUE)][1L])

      }
      stopifnot(length(files_of_every_fit) == 25L, all(flags$file[flags$rank <= 25L] %in% files_of_every_fit))

} else {
start_of_the_name <- "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_"
end_of_the_name <- "_ASPD_cells_consent_marginal_priors_modern"
start_of_the_kappa_100_name <- "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains90_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa100_SD1_mainlib_"
start_of_the_weak_name <- "CLC_MVOP_set1_weak_tightened_modern_free_corr_lbl1LB_real_APMS_N7403_iter1500_chains60_no_pooling_LKJ_8_4_4_4_"
files_of_every_fit <- c(paste0(start_of_the_name, "chains45_no_pooling_LKJ_8_4_4_4_mainlib_prior_on_B_given_not_A_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, ".rds"),
                        paste0(start_of_the_name, "chains32_no_pooling_LKJ_8_4_4_4_mainlib_PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, ".rds"),
                        paste0(start_of_the_name, "chains32_no_pooling_LKJ_8_4_4_4_mainlib_SDx2_prior_on_B_given_not_A_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, ".rds"),
                        paste0(start_of_the_name, "chains32_no_pooling_LKJ_8_4_4_4_mainlib_SDx2_PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, "_with_loo.rds"),
                        paste0(start_of_the_name, "chains32_no_pooling_LKJ_8_4_4_4_prior_on_B_given_not_A_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, "_PopSe.rds"),
                        paste0(start_of_the_name, "chains32_no_pooling_LKJ_8_4_4_4_mainlib_PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, "_PopSe.rds"),
                        paste0(start_of_the_name, "chains32_no_pooling_LKJ_8_4_4_4_mainlib_SDx2_prior_on_B_given_not_A_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, "_PopSe.rds"),
                        paste0(start_of_the_name, "chains32_no_pooling_LKJ_8_4_4_4_mainlib_SDx2_PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, "_PopSe_with_loo.rds"),
                        paste0(start_of_the_name, "chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, ".rds"),
                        paste0(start_of_the_name, "chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, ".rds"),
                        paste0(start_of_the_name, "chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_SDx2_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, ".rds"),
                        paste0(start_of_the_name, "chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_SDx2_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4", end_of_the_name, ".rds"),
                        paste0(start_of_the_name, "chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, "_PopSe.rds"),
                        paste0(start_of_the_name, "chains45_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4", end_of_the_name, "_PopSe.rds"),
                        paste0(start_of_the_name, "chains45_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_SDx2_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4", end_of_the_name, "_PopSe.rds"),
                        paste0(start_of_the_name, "chains90_no_pooling_LKJ_8_4_4_4_popmed4K50SD0.5_mainlib_SDx2_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4", end_of_the_name, "_PopSe.rds"),
                        "CLC_MVOP_set4_clin_old2007_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains32_no_pooling_LKJ_8_4_4_4_mainlib_prior_on_B_given_not_A_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern.rds",
                        "CLC_MVOP_set4_clin_old2007_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern.rds",
                        paste0(start_of_the_kappa_100_name, "SDx2_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, ".rds"),
                        paste0(start_of_the_kappa_100_name, "SDx2_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4", end_of_the_name, "_PopSe.rds"),
                        paste0(start_of_the_kappa_100_name, "PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, "_PopSe.rds"),
                        paste0(start_of_the_kappa_100_name, "PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, ".rds"),
                        paste0(start_of_the_kappa_100_name, "SDx2_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4", end_of_the_name, ".rds"),
                        paste0(start_of_the_kappa_100_name, "PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4", end_of_the_name, ".rds"),
                        "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains90_no_pooling_LKJ_8_4_4_4_popmed4K100SD1_mainlib_SDx2_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_marginal_priors_modern_PopSe.rds")
## (the weak-prior refits of the settings of the best 7: every one saved, so each joins the ranking once its fit and its marginal LOO
##  are saved)
files_of_every_fit <- c(files_of_every_fit, Sys.glob(paste0(start_of_the_weak_name, "*", end_of_the_name, ".rds")), Sys.glob(paste0(start_of_the_weak_name, "*", end_of_the_name, "_PopSe.rds")))
## (the last fits of the paper, with the sweep's number one burn-in and 24 chains: the weak-prior refit of the 7th setting, and the
##  covariate fits with the Pr(autism) prior of 2-10%; prevalence 3 / accuracy 2 is not here, since its min ESS stayed under 500;
##  the two fits with no accuracy covariates (prevalence 2 / accuracy 4 and prevalence 0 / accuracy 4) are not here either: their
##  latent classes are not identified (posterior Pr(autism) about a half) and the paper leaves them out of the model comparison)
files_of_every_fit <- c(files_of_every_fit,
                        "CLC_MVOP_set1_weak_tightened_modern_free_corr_lbl1LB_real_APMS_N7403_iter2000_chains24_no_pooling_LKJ_8_4_4_4_popmed4K50SD0.5_mainlib_num1_SDx2_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_MargPrMod_PopSe.rds",
                        "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains24_no_pooling_LKJ_8_4_4_4_popmed4K50SD0.5_mainlib_num1_SDx2_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_MargPrMod_prev_IQ_qual.rds")
## (a fit with no accuracy covariates but prevalence covariates never enters the ranking: its classes are not identified)
files_of_every_fit <- files_of_every_fit[!grepl(pattern = "_acc_none", x = files_of_every_fit) | grepl(pattern = "_prev_none_acc_none", x = files_of_every_fit)]
files_of_every_fit <- files_of_every_fit[file.exists(files_of_every_fit) & file.exists(sub(pattern = "[.]rds$", replacement = "_marginal_loo.rds", x = files_of_every_fit))]
## (under the modern definition only the Pr(autism) prior of 2-10% is in the paper, so every modern fit with the default
##  Pr(autism) prior is left out; the fits under the 2007 definition keep theirs)
files_of_every_fit <- files_of_every_fit[grepl(pattern = "PrA_2_10", x = files_of_every_fit) | grepl(pattern = "old2007", x = files_of_every_fit)]
}
loos_of_every_fit <- list()
for (i in seq_along(files_of_every_fit)) {

      file <- files_of_every_fit[i]
      if (locked_baseline_mode) {

            loos_of_every_fit[[i]] <- fn_row(NULL, file, flags, folder_of_the_re_LOO, NULL)

      } else {

            loos_of_every_fit[[i]] <- readRDS(sub("[.]rds$", "_marginal_loo.rds", file))$loo

      }

}
names(loos_of_every_fit) <- as.character(1:length(files_of_every_fit))
comparison_of_every_fit <- loo_compare(loos_of_every_fit)
files_of_every_fit <- files_of_every_fit[as.integer(rownames(comparison_of_every_fit))]
loos_of_every_fit <- loos_of_every_fit[rownames(comparison_of_every_fit)]
rownames(comparison_of_every_fit) <- as.character(1:nrow(comparison_of_every_fit))
models_of_the_best_fits <- which(comparison_of_every_fit[, "elpd_diff"] >= -1.96 * comparison_of_every_fit[, "se_diff"])
is_2007 <- grepl(pattern = "old2007", x = files_of_every_fit)
is_weak <- grepl(pattern = "set1_weak", x = files_of_every_fit)
is_PopSe <- grepl(pattern = "_PopSe[._]", x = files_of_every_fit)
is_pooled <- grepl(pattern = "popmed4", x = files_of_every_fit)
is_kappa_100 <- grepl(pattern = "kappa100|K100", x = files_of_every_fit)
cat("the top set (rank 1 and every fit within 1.96 SE of it):", models_of_the_best_fits, "\n")
##
## ---- the LOO table: one row a fit, best first
rows_of_the_LOO_table <- c()
rows_of_table_17 <- c()
words_of_every_fit <- c()
for (i in 1:length(files_of_every_fit)) {
  fit <- readRDS(file = files_of_every_fit[i])
  estimates <- loos_of_every_fit[[i]]$estimates
  kvi <- fit$stan_data$known_values_indicator_list
  is_ci_fit <- FALSE
  if (!is.null(kvi)) {
    if (is.list(kvi)) {
      is_ci_fit <- all(sapply(kvi, function(m) all(m[lower.tri(m)] == 1)))
    } else if (length(dim(kvi)) == 3L) {
      is_ci_fit <- all(sapply(seq_len(dim(kvi)[1]), function(cc) {
        m <- kvi[cc, , ]
        all(m[lower.tri(m)] == 1)
      }))
    }
  }
  has_corr_bounds <- FALSE
  if (!is.null(fit$stan_data$lb_corr) && length(dim(fit$stan_data$lb_corr)) == 3L) {
    lt_cb <- lower.tri(fit$stan_data$lb_corr[1, , ])
    has_corr_bounds <- any(vapply(seq_len(dim(fit$stan_data$lb_corr)[1]), function(cc) {
      any(fit$stan_data$lb_corr[cc, , ][lt_cb] > -1) || any(fit$stan_data$ub_corr[cc, , ][lt_cb] < 1)
    }, logical(1L)))
  }
  bounds_suffix <- if (has_corr_bounds) " (clinically bounded)" else ""
  corr_label <- if (!is.null(fit$stan_data$pool_correlations_across_classes) && (as.integer(fit$stan_data$pool_correlations_across_classes) == 1L)) paste0("pooled correlations", bounds_suffix, ", ") else if (is_ci_fit) "conditional independence, " else paste0("free correlations", bounds_suffix, ", ")
  words <- paste0(if (is_weak[i]) "weak priors" else "clinical priors", ", ", if (is_2007[i]) "2007" else "modern", " autism definition, ", corr_label,
                  if (is_PopSe[i]) "rate-informed Se priors, " else "elicited Se priors, ",
                  "Se/Sp mult $\\times ", if (grepl(pattern = "_SDx[0-9.]+_", x = files_of_every_fit[i])) sub(pattern = ".*_SDx([0-9.]+)_.*", replacement = "\\1", x = files_of_every_fit[i]) else "1", "$, Pr(autism) prior ", if (grepl(pattern = "PrA_2_10", x = files_of_every_fit[i])) "2--10\\%" else "default",
                  ", cut-points ", if (!is_pooled[i]) "not pooled" else if (is_kappa_100[i]) "partially pooled across the 4 classes, weaker pooling prior ($\\kappa$ median $100$, SD $1$)" else "partially pooled across the 4 classes",
                  ## (the covariates, when not all of them: the step of each, from the tags of the file's name)
                  if (grepl(pattern = "_prev_|_acc_(none|core|IQ_qual)", x = files_of_every_fit[i])) paste0(", prevalence covariates ",
                      if (grepl("_prev_none", files_of_every_fit[i])) "none" else if (grepl("_prev_core", files_of_every_fit[i])) "core" else if (grepl("_prev_IQ_qual_socio", files_of_every_fit[i])) "all but ethnicity and marital status" else if (grepl("_prev_IQ_qual", files_of_every_fit[i])) "IQ and qualification" else "all",
                      ", accuracy covariates ",
                      if (grepl("_acc_none", files_of_every_fit[i])) "none" else if (grepl("_acc_core", files_of_every_fit[i])) "core" else if (grepl("_acc_IQ_qual_socio", files_of_every_fit[i])) "all but ethnicity and marital status" else if (grepl("_acc_IQ_qual", files_of_every_fit[i])) "IQ and qualification" else "all") else "",
                  paste0(" (", if (grepl("_chains[0-9]+_", files_of_every_fit[i])) sub(pattern = ".*_chains([0-9]+)_.*", replacement = "\\1", x = files_of_every_fit[i]) else "16", " chains",
                         if (!grepl("_iter1000_", files_of_every_fit[i])) paste0(" $\\times$ ", sub(pattern = ".*_iter([0-9]+)_.*", replacement = "\\1", x = files_of_every_fit[i])) else "", ")"))
  words_of_every_fit <- c(words_of_every_fit, words)
  star <- if (i %in% models_of_the_best_fits) "" else "$^{*}$"
  if (locked_baseline_mode) {
    source(file.path(repo_dir, "R_locked_APMS_middle_bands.R"))
    source(file.path(repo_dir, "R_min_ESS_over_the_clinical_bands_and_the_prevalences.R"))
    gq_i <- as.data.frame(fit$summary_generated_quantities, check.names = FALSE)
    ess_reported <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(gq_i)
    ## (nested R-hat only: the largest nRhat of exactly the same Se, Sp and prevalences as the min ESS, by the same function on
    ##  minus the nRhat)
    gq_i_nRhat <- gq_i
    gq_i_nRhat$n_eff <- -gq_i$n_Rhat
    rhat_reported <- -fn_min_ESS_over_the_clinical_bands_and_the_prevalences(gq_i_nRhat)
  } else {
    ess_reported <- fit$interest_diagnostics$min_ess_interest
    rhat_reported <- fit$interest_diagnostics$max_nrhat_interest
  }
  rows_of_the_LOO_table <- c(rows_of_the_LOO_table, sprintf("$%d$ & %s & $%.0f$ / $%.3f$ & $%.1f$ $(%.1f)$ & $%.1f$%s & $%.1f$ & $%.1f$ & $%.1f$ \\\\",
                                                            i, words, ess_reported, rhat_reported,
                                                            estimates["elpd_loo", "Estimate"], estimates["elpd_loo", "SE"], comparison_of_every_fit[i, "elpd_diff"], star,
                                                            comparison_of_every_fit[i, "se_diff"], estimates["p_loo", "Estimate"], estimates["looic", "Estimate"]))
  ## (table 17 of the paper: the same numbers, the model in the short words of the table (only what differs from the defaults, from
  ##  the same flags as the long words above), and the people refitted by the re-LOO, as fn_row counts them: a flagged person of
  ##  this fit with a re-LOO result file)
  if (locked_baseline_mode) {
    short_words <- c(if (is_weak[i]) "Weak", if (is_2007[i]) "Old def.", if (!grepl(pattern = "PrA_2_10", x = files_of_every_fit[i])) "default Pr(autism) prior",
                     if (is_ci_fit) "CI" else if (!grepl(pattern = "^pooled", x = corr_label)) "Sep Corr", if (is_PopSe[i]) "Rate-informed Se", if (!is_pooled[i]) "No Cut pooling",
                     if (grepl("_prev_none", files_of_every_fit[i])) "No Prev cov" else if (grepl("_prev_core", files_of_every_fit[i])) "Prev cov core" else if (grepl("_prev_IQ_qual_socio", files_of_every_fit[i])) "Prev cov $-$E,M" else if (grepl("_prev_IQ_qual", files_of_every_fit[i])) "Prev cov IQ, Qual",
                     if (grepl("_acc_none", files_of_every_fit[i])) "No Acc cov" else if (grepl("_acc_core", files_of_every_fit[i])) "Acc cov core" else if (grepl("_acc_IQ_qual_socio", files_of_every_fit[i])) "Acc cov $-$E,M" else if (grepl("_acc_IQ_qual", files_of_every_fit[i])) "Acc cov IQ, Qual")
    selected <- flags[flags$file == basename(files_of_every_fit[i]), , drop = FALSE]
    refits <- sum(file.exists(file.path(folder_of_the_re_LOO, sprintf("re_LOO_r%d_i%d_result.rds", selected$rank, selected$i))))
    rows_of_table_17 <- c(rows_of_table_17, sprintf("$%d$ & %s & $%.0f$ / $%.3f$ & $%.1f$ $(%.1f)$ & $%.1f$%s & $%.1f$ & $%.1f$ & $%.1f$ & $%d$ \\\\",
                                                    i, if (length(short_words) == 0) "(defaults)" else paste(short_words, collapse = "; "), ess_reported, rhat_reported,
                                                    estimates["elpd_loo", "Estimate"], estimates["elpd_loo", "SE"], comparison_of_every_fit[i, "elpd_diff"], star,
                                                    comparison_of_every_fit[i, "se_diff"], estimates["p_loo", "Estimate"], estimates["looic", "Estimate"], refits))
  }
  rm(fit)
}
cat("==== ROWS FOR THE PAPER, THE LOO TABLE ====\n")
cat(rows_of_the_LOO_table, sep = "\n")
if (locked_baseline_mode) {
  cat("==== ROWS FOR THE PAPER, TABLE 17 (RANK, MODEL VS. THE DEFAULTS, MIN ESS / NESTED R-HAT, ELPD_LOO (SE), ELPD DIFF, SE OF DIFF, P_LOO, LOO-IC, REFITS) ====\n")
  cat(rows_of_table_17, sep = "\n")
}
##
## ---- the side-by-side tables of the appendix, one column a fit, by rank: (1) the top-set fits with the default pooling prior
##      (kappa median 50), (2) the top-set fits with the weaker pooling prior (kappa median 100), (3) the other fits under the
##      modern definition with clinical priors, (4) the weak-prior refits, (5) the best fit beside the two fits under the 2007
##      definition
ranks_of_each_table <- list(models_of_the_best_fits[!is_kappa_100[models_of_the_best_fits] & !is_weak[models_of_the_best_fits] & is_pooled[models_of_the_best_fits]],
                            models_of_the_best_fits[is_kappa_100[models_of_the_best_fits]])
ranks_of_each_table[[3]] <- setdiff(which(!is_2007 & !is_weak & !is_kappa_100), c(ranks_of_each_table[[1]], ranks_of_each_table[[2]]))
ranks_of_each_table[[4]] <- which(is_weak)
ranks_of_each_table[[5]] <- c(1, which(is_2007))
lists_of_the_fits <- list()
for (table_number in 1:length(ranks_of_each_table)) lists_of_the_fits[[table_number]] <- files_of_every_fit[ranks_of_each_table[[table_number]]]
for (table_number in 1:length(lists_of_the_fits)) {
files_of_the_fits <- lists_of_the_fits[[table_number]]
if (length(files_of_the_fits) == 0) next
fits <- list()
for (i in 1:length(files_of_the_fits)) fits[[i]] <- readRDS(file = files_of_the_fits[i])
##
## ---- one cell: median (2.5%, 97.5%) in percent, one decimal (the prevalences of autism, of BPD and of both: two significant
##      figures, as in the paper's other tables)
fn_cell <- function(fit, parameter) {
  g <- as.data.frame(fit$summary_generated_quantities)
  h <- which(g$parameter == parameter)
  if (length(h) != 1) return("--")
  q <- 100 * unlist(g[h, c("50%", "2.5%", "97.5%")])
  ## (two lines a cell, the median above its 95% interval, so that nine columns are not squeezed: the median and the interval)
  if (parameter %in% c("prev_A_overall", "prev_B_overall", "Pr_B_given_not_A_overall", "pi_11_overall")) {
    f <- formatC(signif(q, 2), digits = 2, format = "fg", flag = "#")
    f <- sub(pattern = "\\.$", replacement = "", x = f)
    return(c(paste0("$", f[1], "$"), paste0("{\\scriptsize $(", f[2], ", ", f[3], ")$}")))
  }
  return(c(sprintf("$%.1f$", q[1]), sprintf("{\\scriptsize $(%.1f, %.1f)$}", q[2], q[3])))
}
fn_row <- function(labels, parameter) {
  medians <- c()
  intervals <- c()
  for (i in 1:length(fits)) {
    cell <- fn_cell(fit = fits[[i]], parameter = parameter)
    medians <- c(medians, cell[1])
    intervals <- c(intervals, cell[2])
  }
  return(c(paste0(labels, " & ", paste(medians, collapse = " & "), " \\\\"),
           paste0(" & & ", paste(intervals, collapse = " & "), " \\\\[2pt]")))
}
##
## ---- the rows: Se, then Sp, of every test at its three prior cut-offs (the whole survey, index n_pops + 1), then the prevalences
stan_data <- fits[[1]]$stan_data
test_names <- c("ADOS-4", "SCID-II", "AQ-20", "BPD screen")
tests_of_the_ordinal_slots <- which(stan_data$is_perfect_ref == 0)
n_columns <- length(fits)
row_lines <- c()
for (accuracy in c("Se", "Sp")) {
  row_lines <- c(row_lines, paste0("\\multicolumn{", n_columns + 2, "}{l}{\\textbf{", if (accuracy == "Se") "Sensitivity" else "Specificity", "}} \\\\"), "%%%%")
  for (slot in 1:length(tests_of_the_ordinal_slots)) {
    cutoffs <- stan_data$chosen_cutoffs[1, slot, ]
    for (j in 1:length(cutoffs)) {
      row_lines <- c(row_lines, fn_row(labels = paste0(if (j == 1) test_names[tests_of_the_ordinal_slots[slot]] else "", " & $\\geq ", cutoffs[j], "$"),
                                       parameter = paste0(accuracy, "_overall_ord[", stan_data$n_pops + 1, ",", slot, ",", cutoffs[j], "]")))
    }
  }
  row_lines <- c(row_lines, "%%%%", "\\hline", "%%%%")
}
row_lines <- c(row_lines, paste0("\\multicolumn{", n_columns + 2, "}{l}{\\textbf{Prevalence}} \\\\"), "%%%%")
prevalence_labels <- c("Autism", "BPD", "BPD $|$ no autism", "Both", "Autism $|$ BPD", "BPD $|$ autism")
prevalence_parameters <- c("prev_A_overall", "prev_B_overall", "Pr_B_given_not_A_overall", "pi_11_overall", "Pr_A_given_B_overall", "Pr_B_given_A_overall")
for (i in 1:length(prevalence_labels)) {
  rows_of_the_prevalence <- fn_row(labels = paste0("\\multicolumn{2}{l}{", prevalence_labels[i], "}"), parameter = prevalence_parameters[i])
  rows_of_the_prevalence[2] <- sub(pattern = "^ & & ", replacement = "\\\\multicolumn{2}{l}{} & ", x = rows_of_the_prevalence[2])
  row_lines <- c(row_lines, rows_of_the_prevalence)
}
cat("==== ROWS FOR THE PAPER, TABLE ", table_number, " ====\n", sep = "")
cat(paste0("\\textbf{Test} & \\textbf{Cut-off} & ", paste(paste0("\\textbf{(", ranks_of_each_table[[table_number]], ")}"), collapse = " & "), " \\\\"), "\n")
## (the models of the table, for its caption: each one's rank, settings and elpd difference from the best fit with its SE)
cat(paste0(paste(paste0("(", ranks_of_each_table[[table_number]], ") ", words_of_every_fit[ranks_of_each_table[[table_number]]], ifelse(ranks_of_each_table[[table_number]] == 1, " (the best fit by LOO)", sprintf(" (%.1f elpd behind (1), SE of the difference %.1f)", -comparison_of_every_fit[ranks_of_each_table[[table_number]], "elpd_diff"], comparison_of_every_fit[ranks_of_each_table[[table_number]], "se_diff"]))), collapse = "; "), "."), "\n")
cat(row_lines, sep = "\n")
}
##
##
## ---- the two summary tables of the main text, the fits numbered by their rank in the marginal LOO table
##      (table_LOO_every_CLC_MVOP_fit): (4) the lowest and the highest median across the top set, each with its own 95% interval
##      and the fit it is from; (5) one column per group of fits: the top set; clinical Se priors; population-informed Se priors;
##      cut-points not pooled; the 2007 definition; the weak priors; then the perfect-reference fits (ADOS-4 >= 7 and SCID-II >= 5
##      as perfect binary references), with conditional independence and with only the AQ-20 - BPD screen correlation free, which
##      come after the ranked fits; within a group, the fits within 1.96 SE of the best of the group by paired loo_compare of the
##      marginal LOOs; one fit gives its median (95% interval), two or more the lowest and the highest, each marked with the fit
##      it is from
if (locked_baseline_mode) {
  gs_candidates <- list.files(".", pattern = "^CLC_MVOP_.*_lb_GS(7|10)_dep_.*[.]rds$")
  gs_candidates <- gs_candidates[!grepl("_draws[.]rds$|_loo|_s[78][0-9]*_", gs_candidates)]
  gs7_file <- gs_candidates[grepl("_lb_GS7_dep_", gs_candidates)]
  gs10_file <- gs_candidates[grepl("_lb_GS10_dep_", gs_candidates)]
  gs_extra <- c(if (length(gs7_file) > 0) gs7_file[which.max(as.integer(sub("^.*_iter([0-9]+)_.*$", "\\1", gs7_file)))] else character(0),
                if (length(gs10_file) > 0) gs10_file[which.max(as.integer(sub("^.*_iter([0-9]+)_.*$", "\\1", gs10_file)))] else character(0))
  files_of_the_ranked_fits <- c(files_of_every_fit, gs_extra)
} else {
  files_of_the_ranked_fits <- c(files_of_every_fit,
                                "CLC_MVOP_set3_clin_modern_free_corr_lbl0_real_APMS_N7403_iter1000_chains64_no_pooling_LKJ_8_4_4_4_prior_on_B_given_not_A_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern_with_loo_prev_none_GS7_CI.rds",
                                "CLC_MVOP_set3_clin_modern_free_corr_lbl0_real_APMS_N7403_iter1000_chains64_no_pooling_LKJ_8_4_4_4_prior_on_B_given_not_A_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern_with_loo_prev_none_GS7_dep.rds")
}
n_ranked <- length(files_of_every_fit)
## (a fit of the covariate ladder, with fewer covariates, is in no group but the top set: each group compares fits with every covariate;
##  in locked-baseline mode, prevalence covariates = all but ethnicity and marital status (_prev_IQ_qual_socio) is the winning main
##  covariate configuration of the 2x2x2 factorial, so only the strictly smaller ladder steps are excluded from the groups)
is_of_the_covariate_ladder <- if (locked_baseline_mode) {
  grepl(pattern = "_prev_(none|core|IQ_qual([^_]|$))|_acc_(none|core|IQ_qual)", x = files_of_every_fit)
} else {
  grepl(pattern = "_prev_|_acc_(none|core|IQ_qual)", x = files_of_every_fit)
}
if (locked_baseline_mode) {
  models_of_each_group <- list(models_of_the_best_fits, which(!is_2007 & !is_weak & !is_PopSe & !is_of_the_covariate_ladder), which(!is_2007 & !is_weak & is_PopSe & !is_of_the_covariate_ladder), which(!is_pooled & !is_2007 & !is_weak & !is_of_the_covariate_ladder),
                               which(is_2007), which(is_weak),
                               if (length(files_of_the_ranked_fits) >= n_ranked + 1) n_ranked + 1 else integer(0),
                               if (length(files_of_the_ranked_fits) >= n_ranked + 2) n_ranked + 2 else integer(0))
} else {
  models_of_each_group <- list(models_of_the_best_fits, which(!is_2007 & !is_weak & !is_PopSe & !is_of_the_covariate_ladder), which(!is_2007 & !is_weak & is_PopSe & !is_of_the_covariate_ladder), which(!is_pooled & !is_2007 & !is_weak & !is_of_the_covariate_ladder),
                               which(is_2007), which(is_weak), n_ranked + 1, n_ranked + 2)
}
fits <- list()
for (i in 1:length(files_of_the_ranked_fits)) fits[[i]] <- readRDS(file = files_of_the_ranked_fits[i])
parameters <- c()
kinds <- c()
labels <- c()
for (accuracy in c("Se", "Sp")) {
  for (slot in 1:length(tests_of_the_ordinal_slots)) {
    cutoffs <- stan_data$chosen_cutoffs[1, slot, ]
    for (j in 1:length(cutoffs)) {
      parameters <- c(parameters, paste0(accuracy, "_overall_ord[", stan_data$n_pops + 1, ",", slot, ",", cutoffs[j], "]"))
      kinds <- c(kinds, accuracy)
      labels <- c(labels, paste0(if (j == 1) test_names[tests_of_the_ordinal_slots[slot]] else "", " & $\\geq ", cutoffs[j], "$"))
    }
  }
}
parameters <- c(parameters, prevalence_parameters)
kinds <- c(kinds, rep("Prevalence", length(prevalence_parameters)))
labels <- c(labels, paste0("\\multicolumn{2}{l}{", prevalence_labels, "}"))
## (the median of every quantity in every fit, and its median (95% interval) on one line, as fn_cell gives them; in a fit with
##  perfect references the ordinal slots are the other tests only, so a test's slot is looked up by the test, and a perfect
##  reference has no Se or Sp to estimate)
tests_of_each_parameter <- c(rep(rep(tests_of_the_ordinal_slots, times = sapply(1:length(tests_of_the_ordinal_slots), function(slot) length(stan_data$chosen_cutoffs[1, slot, ]))), 2), rep(NA, length(prevalence_parameters)))
medians <- matrix(NA, nrow = length(parameters), ncol = length(fits))
cells <- matrix("", nrow = length(parameters), ncol = length(fits))
medians_in_the_cells <- matrix("perfect reference", nrow = length(parameters), ncol = length(fits))
intervals_in_the_cells <- matrix("", nrow = length(parameters), ncol = length(fits))
for (q in 1:length(parameters)) {
  for (i in 1:length(fits)) {
    parameter_of_the_fit <- parameters[q]
    if (!is.na(tests_of_each_parameter[q])) {
      slots_of_the_fit <- which(fits[[i]]$stan_data$is_perfect_ref == 0)
      if (!(tests_of_each_parameter[q] %in% slots_of_the_fit)) {
        cells[q, i] <- "perfect reference"
        next
      }
      parameter_of_the_fit <- sub(pattern = paste0(",", which(tests_of_the_ordinal_slots == tests_of_each_parameter[q]), ","),
                                  replacement = paste0(",", which(slots_of_the_fit == tests_of_each_parameter[q]), ","), x = parameters[q], fixed = TRUE)
    }
    g <- as.data.frame(fits[[i]]$summary_generated_quantities)
    if (sum(g$parameter == parameter_of_the_fit) != 1) stop(paste0("fit ", i, " has not got exactly one ", parameter_of_the_fit))
    medians[q, i] <- g[g$parameter == parameter_of_the_fit, "50%"]
    cell <- fn_cell(fit = fits[[i]], parameter = parameter_of_the_fit)
    cells[q, i] <- paste0(cell[1], " ", gsub(pattern = "\\{\\\\scriptsize |\\}$", replacement = "", x = cell[2]))
    medians_in_the_cells[q, i] <- cell[1]
    intervals_in_the_cells[q, i] <- gsub(pattern = "\\{\\\\scriptsize |\\}$", replacement = "", x = cell[2])
  }
}
##
## ---- (4) the lowest and the highest across the best-fitting fits
row_lines <- c()
for (q in 1:length(parameters)) {
  if ((q == 1) || (kinds[q] != kinds[q - 1])) {
    if (q > 1) row_lines <- c(row_lines, "%%%%", "\\hline", "%%%%")
    row_lines <- c(row_lines, paste0("\\multicolumn{6}{l}{\\textbf{", if (kinds[q] == "Se") "Sensitivity" else if (kinds[q] == "Sp") "Specificity" else "Prevalence", "}} \\\\"), "%%%%")
  }
  lowest <- models_of_the_best_fits[which.min(medians[q, models_of_the_best_fits])]
  highest <- models_of_the_best_fits[which.max(medians[q, models_of_the_best_fits])]
  row_lines <- c(row_lines, paste0(labels[q], " & ", cells[q, lowest], " & (", lowest, ") & ", cells[q, highest], " & (", highest, ") \\\\"))
}
## (the odds ratio of BPD in autistic adults vs. the other adults, standardised over the whole population as the prevalences
##  above; a ratio, so not in percent)
odds_ratios <- matrix(NA, nrow = length(models_of_the_best_fits), ncol = 3)
for (i in 1:length(models_of_the_best_fits)) {
  g <- as.data.frame(fits[[models_of_the_best_fits[i]]]$summary_generated_quantities)
  if (sum(g$parameter == "OR_comorbid_overall") != 1) stop(paste0("fit ", models_of_the_best_fits[i], " has not got exactly one OR_comorbid_overall"))
  odds_ratios[i, ] <- unlist(g[g$parameter == "OR_comorbid_overall", c("50%", "2.5%", "97.5%")])
}
lowest <- which.min(odds_ratios[, 1])
highest <- which.max(odds_ratios[, 1])
row_lines <- c(row_lines, paste0("\\multicolumn{2}{l}{Odds ratio of BPD, autism vs. no autism} & ",
                                 sprintf("$%.1f$ $(%.1f, %.1f)$", odds_ratios[lowest, 1], odds_ratios[lowest, 2], odds_ratios[lowest, 3]), " & (", models_of_the_best_fits[lowest], ") & ",
                                 sprintf("$%.1f$ $(%.1f, %.1f)$", odds_ratios[highest, 1], odds_ratios[highest, 2], odds_ratios[highest, 3]), " & (", models_of_the_best_fits[highest], ") \\\\"))
cat("==== ROWS FOR THE PAPER, TABLE 4 (THE LOWEST AND THE HIGHEST ACROSS THE BEST-FITTING FITS) ====\n")
cat(row_lines, sep = "\n")
##
## ---- (5) one column per group of fits
models_within_noise_of_each_group <- list()
for (group in 1:length(models_of_each_group)) {
  models <- models_of_each_group[[group]]
  if (length(models) == 0 || is.na(models[1])) {
    models_within_noise_of_each_group[[group]] <- NA
    cat("group", group, "- placeholder\n")
    next
  }
  if (length(models) == 1) {
    models_within_noise_of_each_group[[group]] <- models
    cat("group", group, "- one fit:", models, "\n")
    next
  }
  loos <- list()
  for (i in 1:length(models)) loos[[i]] <- loos_of_every_fit[[models[i]]]
  names(loos) <- as.character(models)
  comparison <- loo_compare(loos)
  models_within_noise_of_each_group[[group]] <- sort(as.integer(rownames(comparison)[comparison[, "elpd_diff"] >= -1.96 * comparison[, "se_diff"]]))
  cat("group", group, "- the fits within 1.96 SE of the best of the group:", models_within_noise_of_each_group[[group]], "\n")
  print(round(comparison[, c("elpd_diff", "se_diff")], 1))
}
## (one label column, the test and its cut-off together, e.g. "ADOS-4 $\geq 7$"; Se and Sp as the headings of their rows)
labels_of_table_5 <- c()
test_of_the_row <- ""
for (q in 1:length(parameters)) {
  if (kinds[q] == "Prevalence") {
    labels_of_table_5 <- c(labels_of_table_5, sub(pattern = "^\\\\multicolumn\\{2\\}\\{l\\}\\{(.*)\\}$", replacement = "\\1", x = labels[q]))
  } else {
    parts_of_the_label <- strsplit(labels[q], split = " & ", fixed = TRUE)[[1]]
    if (parts_of_the_label[1] != "") test_of_the_row <- parts_of_the_label[1]
    labels_of_table_5 <- c(labels_of_table_5, paste(test_of_the_row, parts_of_the_label[2]))
  }
}
row_lines <- c()
for (q in 1:length(parameters)) {
  if ((q == 1) || (kinds[q] != kinds[q - 1])) {
    if (q > 1) row_lines <- c(row_lines, "%%%%", "\\hline", "%%%%")
    row_lines <- c(row_lines, paste0("\\multicolumn{", length(models_of_each_group) + 1, "}{l}{\\textbf{", if (kinds[q] == "Se") "Se" else if (kinds[q] == "Sp") "Sp" else "Prevalence", "}} \\\\"), "%%%%")
  }
  cells_of_the_groups <- c()
  for (group in 1:length(models_of_each_group)) {
    models <- models_within_noise_of_each_group[[group]]
    if (is.na(models[1])) {
      cells_of_the_groups <- c(cells_of_the_groups, "--")
    } else if (length(models) == 1) {
      ## (one fit: its median, and its 95% interval underneath in a smaller font)
      cells_of_the_groups <- c(cells_of_the_groups, paste0("\\makecell{", medians_in_the_cells[q, models], " \\\\ {\\tiny ", gsub(pattern = ", ", replacement = ",", x = intervals_in_the_cells[q, models]), "}}"))
    } else {
      ## (two or more fits: the range of the medians, lowest -- highest with the model of each in superscript, and underneath
      ##  it, in a smaller font, the 95% interval of the lowest -- that of the highest)
      lowest <- models[which.min(medians[q, models])]
      highest <- models[which.max(medians[q, models])]
      cells_of_the_groups <- c(cells_of_the_groups, paste0("\\makecell{", medians_in_the_cells[q, lowest], "$^{(", lowest, ")}$--", medians_in_the_cells[q, highest], "$^{(", highest, ")}$ \\\\ {\\tiny ",
                                                           gsub(pattern = ", ", replacement = ",", x = intervals_in_the_cells[q, lowest]), "--", gsub(pattern = ", ", replacement = ",", x = intervals_in_the_cells[q, highest]), "}}"))
    }
  }
  ## (a perfect reference: "perfect" above "reference", so its column stays narrow)
  cells_of_the_groups <- sub(pattern = "\\makecell{perfect reference \\\\ {\\tiny }}", replacement = "\\makecell{perfect \\\\ reference}", x = cells_of_the_groups, fixed = TRUE)
  row_lines <- c(row_lines, paste0(labels_of_table_5[q], " & ", paste(cells_of_the_groups, collapse = " & "), " \\\\"))
}
## (the perfect-reference fits have a different likelihood, so they are not compared by LOO)
cat("==== ROWS FOR THE PAPER, TABLE 5 (ONE COLUMN PER GROUP OF FITS) ====\n")
cat(row_lines, sep = "\n")
##
## ---- (6) the within-class correlations between the four tests (on their latent scores, in the original test order, Omega_orig)
##      across the top set: for each class and pair of tests, the lowest and the highest posterior median, each with its own 95%
##      interval and the model it is from
names_of_the_classes <- c("Neither", "Autism only", "BPD only", "Both")
pairs_of_the_tests <- list(c(1, 2), c(1, 3), c(1, 4), c(2, 3), c(2, 4), c(3, 4))
omega_summaries_top_set <- vector("list", length(models_of_the_best_fits))
for (j in seq_along(models_of_the_best_fits)) {
  idx_f <- models_of_the_best_fits[j]
  fit_obj <- fits[[idx_f]]
  if (!is.null(fit_obj$summary_transformed)) {
    g_st <- as.data.frame(fit_obj$summary_transformed, check.names = FALSE)
    if (any(grepl("^Omega_orig\\[", g_st$parameter))) {
      omega_summaries_top_set[[j]] <- g_st
      next
    }
  }
  draws_file <- sub("[.]rds$", "_draws.rds", files_of_the_ranked_fits[idx_f])
  if (!file.exists(draws_file)) stop(paste0("summary_transformed missing and draws file not found: ", draws_file))
  dr <- readRDS(draws_file)
  tr <- dr$trace_params_main
  nm <- dr$names_params_main
  M <- matrix(tr, nrow = dim(tr)[1] * dim(tr)[2], ncol = dim(tr)[3])
  perm <- as.integer(dr$test_perm)
  inv_perm <- order(perm)
  sd0 <- fit_obj$stan_data
  lb <- array(-1, c(4, 4, 4)); ub <- array(1, c(4, 4, 4))
  if (!is.null(sd0$lb_corr)) {
    for (cc in 1:4) {
      lb_cc <- sd0$lb_corr[cc, perm, perm]
      ub_cc <- sd0$ub_corr[cc, perm, perm]
      if (!is.null(sd0$corr_force_positive) && any(as.integer(sd0$corr_force_positive) == 1L)) lb_cc[lower.tri(lb_cc)] <- 0
      lb[cc, , ] <- lb_cc
      ub[cc, , ] <- ub_cc
    }
  }
  is_pooled_corr <- !is.null(sd0$pool_correlations_across_classes) && (as.integer(sd0$pool_correlations_across_classes) == 1L)
  c_idx <- match(paste0("Omega_unconstrained_vec[", 1:24, "]"), nm)
  if (anyNA(c_idx)) {
    out_rows <- list()
    for (cc in 1:4) for (pr in pairs_of_the_tests) {
      out_rows[[length(out_rows) + 1L]] <- data.frame(parameter = paste0("Omega_orig[", cc, ",", pr[1], ",", pr[2], "]"),
                                                      `50%` = 0, `2.5%` = 0, `97.5%` = 0, check.names = FALSE)
    }
    omega_summaries_top_set[[j]] <- do.call(rbind, out_rows)
    rm(dr, tr, M); gc()
    next
  }
  if (is_pooled_corr) {
    g_idx <- match(paste0("Omega_global_unconstrained_vec[", 1:6, "]"), nm)
    l_idx <- match(paste0("lambda_class_raw[", 1:4, "]"), nm)
    raw_g <- M[, g_idx, drop = FALSE]; lbg <- apply(lb, c(2, 3), max); ubg <- apply(ub, c(2, 3), min)
    L21 <- lbg[2, 1] + (ubg[2, 1] - lbg[2, 1]) * 0.5 * (1 + tanh(raw_g[, 1]))
    L31 <- lbg[3, 1] + (ubg[3, 1] - lbg[3, 1]) * 0.5 * (1 + tanh(raw_g[, 2]))
    L41 <- lbg[4, 1] + (ubg[4, 1] - lbg[4, 1]) * 0.5 * (1 + tanh(raw_g[, 4]))
    D2 <- 1 - L21^2; rem3 <- 1 - L31^2; b32 <- L21 * L31; sq32 <- sqrt(rem3 * D2)
    lo32 <- pmax(-sq32, lbg[3, 2] - b32); hi32 <- pmin(sq32, ubg[3, 2] - b32)
    L32 <- (lo32 + (hi32 - lo32) * 0.5 * (1 + tanh(raw_g[, 3]))) / D2
    D3 <- rem3 - D2 * L32^2; rem4 <- 1 - L41^2; b42 <- L21 * L41; sq42 <- sqrt(rem4 * D2)
    lo42 <- pmax(-sq42, lbg[4, 2] - b42); hi42 <- pmin(sq42, ubg[4, 2] - b42)
    L42 <- (lo42 + (hi42 - lo42) * 0.5 * (1 + tanh(raw_g[, 5]))) / D2
    rem4 <- rem4 - D2 * L42^2; b43 <- L31 * L41 + D2 * L32 * L42; sq43 <- sqrt(rem4 * D3)
    lo43 <- pmax(-sq43, lbg[4, 3] - b43); hi43 <- pmin(sq43, ubg[4, 3] - b43)
    L43 <- (lo43 + (hi43 - lo43) * 0.5 * (1 + tanh(raw_g[, 6]))) / D3
    Og <- cbind(L21, L31, L31 * L21 + D2 * L32, L41, L41 * L21 + D2 * L42, L41 * L31 + D2 * L42 * L32 + D3 * L43)
    lam <- 0.5 * (1 + tanh(M[, l_idx, drop = FALSE]))
  }
  slot_mat <- matrix(c(0L, 1L, 2L, 4L, 1L, 0L, 3L, 5L, 2L, 3L, 0L, 6L, 4L, 5L, 6L, 0L), nrow = 4L, ncol = 4L)
  out_rows <- list()
  for (cc in 1:4) {
    raw_c <- M[, c_idx[((cc - 1L) * 6L + 1L):(cc * 6L)], drop = FALSE]; lbc <- lb[cc, , ]; ubc <- ub[cc, , ]
    L21 <- lbc[2, 1] + (ubc[2, 1] - lbc[2, 1]) * 0.5 * (1 + tanh(raw_c[, 1]))
    L31 <- lbc[3, 1] + (ubc[3, 1] - lbc[3, 1]) * 0.5 * (1 + tanh(raw_c[, 2]))
    L41 <- lbc[4, 1] + (ubc[4, 1] - lbc[4, 1]) * 0.5 * (1 + tanh(raw_c[, 4]))
    D2 <- 1 - L21^2; rem3 <- 1 - L31^2; b32 <- L21 * L31; sq32 <- sqrt(rem3 * D2)
    lo32 <- pmax(-sq32, lbc[3, 2] - b32); hi32 <- pmin(sq32, ubc[3, 2] - b32)
    L32 <- (lo32 + (hi32 - lo32) * 0.5 * (1 + tanh(raw_c[, 3]))) / D2
    D3 <- rem3 - D2 * L32^2; rem4 <- 1 - L41^2; b42 <- L21 * L41; sq42 <- sqrt(rem4 * D2)
    lo42 <- pmax(-sq42, lbc[4, 2] - b42); hi42 <- pmin(sq42, ubc[4, 2] - b42)
    L42 <- (lo42 + (hi42 - lo42) * 0.5 * (1 + tanh(raw_c[, 5]))) / D2
    rem4 <- rem4 - D2 * L42^2; b43 <- L31 * L41 + D2 * L32 * L42; sq43 <- sqrt(rem4 * D3)
    lo43 <- pmax(-sq43, lbc[4, 3] - b43); hi43 <- pmin(sq43, ubc[4, 3] - b43)
    L43 <- (lo43 + (hi43 - lo43) * 0.5 * (1 + tanh(raw_c[, 6]))) / D3
    Od <- cbind(L21, L31, L31 * L21 + D2 * L32, L41, L41 * L21 + D2 * L42, L41 * L31 + D2 * L42 * L32 + D3 * L43)
    Oc <- if (is_pooled_corr) (1 - lam[, cc]) * Og + lam[, cc] * Od else Od
    for (pr in pairs_of_the_tests) {
      s_idx <- slot_mat[inv_perm[pr[1]], inv_perm[pr[2]]]
      qs <- stats::quantile(Oc[, s_idx], c(0.5, 0.025, 0.975), names = FALSE)
      out_rows[[length(out_rows) + 1L]] <- data.frame(parameter = paste0("Omega_orig[", cc, ",", pr[1], ",", pr[2], "]"),
                                                      `50%` = qs[1], `2.5%` = qs[2], `97.5%` = qs[3], check.names = FALSE)
    }
  }
  omega_summaries_top_set[[j]] <- do.call(rbind, out_rows)
  rm(dr, tr, M); gc()
}
row_lines <- c()
for (class in 1:4) {
  row_lines <- c(row_lines, paste0("\\multicolumn{6}{l}{\\textbf{", names_of_the_classes[class], "}} \\\\"), "%%%%")
  for (pair in pairs_of_the_tests) {
    parameter <- paste0("Omega_orig[", class, ",", pair[1], ",", pair[2], "]")
    q <- matrix(NA, nrow = length(models_of_the_best_fits), ncol = 3)
    for (j in 1:length(models_of_the_best_fits)) {
      g <- omega_summaries_top_set[[j]]
      if (sum(g$parameter == parameter) != 1) stop(paste0("fit ", models_of_the_best_fits[j], " has not got exactly one ", parameter))
      q[j, ] <- unlist(g[g$parameter == parameter, c("50%", "2.5%", "97.5%")])
    }
    cells <- c()
    for (j in c(which.min(q[, 1]), which.max(q[, 1]))) cells <- c(cells, sprintf("$%.2f$ $(%.2f, %.2f)$", q[j, 1], q[j, 2], q[j, 3]), paste0("(", models_of_the_best_fits[j], ")"))
    row_lines <- c(row_lines, paste0(" & ", test_names[pair[1]], " -- ", test_names[pair[2]], " & ", paste(cells, collapse = " & "), " \\\\"))
  }
  if (class < 4) row_lines <- c(row_lines, "%%%%", "\\hline", "%%%%")
}
cat("==== ROWS FOR THE PAPER, TABLE 6 (THE WITHIN-CLASS CORRELATIONS ACROSS THE TOP SET) ====\n")
cat(row_lines, sep = "\n")
##
## ---- (7) the specificity of each test at its three prior cut-offs among the adults with the other condition only (autism only for
##      the BPD tests, BPD only for the autism tests) and among those with neither condition, across the top set: the lowest and the
##      highest posterior median, each with its own 95% interval and the model it is from
row_lines <- c()
for (test in 1:4) {
  cutoffs <- stan_data$chosen_cutoffs[1, test, ]
  for (j in 1:length(cutoffs)) {
    cells <- c()
    for (kind in c("Sp_with_the_other_condition_ord", "Sp_without_the_other_condition_ord")) {
      parameter <- paste0(kind, "[", test, ",", cutoffs[j], "]")
      q <- matrix(NA, nrow = length(models_of_the_best_fits), ncol = 3)
      for (i in 1:length(models_of_the_best_fits)) {
        g <- as.data.frame(fits[[models_of_the_best_fits[i]]]$summary_generated_quantities)
        if (sum(g$parameter == parameter) != 1) stop(paste0("fit ", models_of_the_best_fits[i], " has not got exactly one ", parameter))
        q[i, ] <- 100 * unlist(g[g$parameter == parameter, c("50%", "2.5%", "97.5%")])
      }
      lowest <- which.min(q[, 1])
      highest <- which.max(q[, 1])
      cells <- c(cells, sprintf("\\makecell{$%.1f$$^{(%d)}$ -- $%.1f$$^{(%d)}$ \\\\ {\\scriptsize $(%.1f, %.1f)$ -- $(%.1f, %.1f)$}}", q[lowest, 1], models_of_the_best_fits[lowest], q[highest, 1], models_of_the_best_fits[highest],
                                 q[lowest, 2], q[lowest, 3], q[highest, 2], q[highest, 3]))
    }
    row_lines <- c(row_lines, paste0(if (j == 1) test_names[test] else "", " & $\\geq ", cutoffs[j], "$ & ", if (test %in% c(1, 3)) "BPD only" else "autism only", " & ", paste(cells, collapse = " & "), " \\\\"))
  }
  if (test < 4) row_lines <- c(row_lines, "%%%%", "\\hline", "%%%%")
}
cat("==== ROWS FOR THE PAPER, TABLE 7 (THE SPECIFICITY AMONG THE ADULTS WITH THE OTHER CONDITION ACROSS THE TOP SET) ====\n")
cat(row_lines, sep = "\n")
##
## ---- (8) the prevalences of each of the 12 groups of the survey's design across the top set (each group standardised over its
##      own adults, as the model's prev_A[g], prev_B[g] and Pr_B_given_A[g]): its adults, its phase-two ADOS-4 interviews, its
##      share of the weighted population, then the lowest and the highest posterior median, each with its own 95% interval and
##      the model it is from; then the whole survey
names_of_the_groups <- c(paste0("no psychosis, ASPD stratum ", 1:7), "no psychosis, ASPD stratum 8-9", "psychosis, ASPD stratum 1",
                         "psychosis, ASPD stratum 2-9", "no psychosis, no ASPD item answered", "psychosis, no ASPD item answered")
interviewed <- !is.na(stan_data$y[, 1]) & stan_data$y[, 1] >= 0
weights_of_each_group <- tapply(stan_data$standardisation_weight, factor(stan_data$pop[stan_data$standardisation_index], levels = 1:stan_data$n_pops), sum)
row_lines <- c()
for (group in 1:stan_data$n_pops) {
  cells <- c()
  for (kind in c("prev_A", "prev_B", "Pr_B_given_A")) {
    parameter <- paste0(kind, "[", group, "]")
    q <- matrix(NA, nrow = length(models_of_the_best_fits), ncol = 3)
    for (i in 1:length(models_of_the_best_fits)) {
      g <- as.data.frame(fits[[models_of_the_best_fits[i]]]$summary_generated_quantities)
      if (sum(g$parameter == parameter) != 1) stop(paste0("fit ", models_of_the_best_fits[i], " has not got exactly one ", parameter))
      q[i, ] <- 100 * unlist(g[g$parameter == parameter, c("50%", "2.5%", "97.5%")])
    }
    lowest <- which.min(q[, 1])
    highest <- which.max(q[, 1])
    cells <- c(cells, sprintf("\\makecell{$%.1f$$^{(%d)}$ -- $%.1f$$^{(%d)}$ \\\\ {\\scriptsize $(%.1f, %.1f)$ -- $(%.1f, %.1f)$}}", q[lowest, 1], models_of_the_best_fits[lowest], q[highest, 1], models_of_the_best_fits[highest],
                               q[lowest, 2], q[lowest, 3], q[highest, 2], q[highest, 3]))
  }
  row_lines <- c(row_lines, paste0(names_of_the_groups[group], " & $", sum(stan_data$pop == group), "$ & $", sum(interviewed & stan_data$pop == group), "$ & $",
                                   sprintf("%.1f", 100 * weights_of_each_group[group] / sum(weights_of_each_group)), "$ & ", paste(cells, collapse = " & "), " \\\\"))
}
row_lines <- c(row_lines, "%%%%", "\\hline", "%%%%", paste0("All groups & $", length(stan_data$pop), "$ & $", sum(interviewed), "$ & $100$ & & & \\\\"))
cat("==== ROWS FOR THE PAPER, TABLE 8 (THE PREVALENCES OF EACH GROUP ACROSS THE TOP SET) ====\n")
cat(row_lines, sep = "\n")
##
## ---- the ranking, for R_table_the_nonzero_accuracy_covariates_of_the_best_CLC_fits.R (its covariate tables are numbered by it)
saveRDS(object = list(files_of_every_fit = files_of_every_fit, models_of_the_best_fits = models_of_the_best_fits, models_within_noise_of_each_group = models_within_noise_of_each_group,
                      comparison_of_every_fit = comparison_of_every_fit),
        file = if (locked_baseline_mode) "ranking_of_every_locked_baseline_CLC_MVOP_fit_by_marginal_LOO.rds" else "ranking_of_every_lbl1LB_CLC_MVOP_fit_by_marginal_LOO.rds")
