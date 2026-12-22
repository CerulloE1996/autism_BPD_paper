## Correlation residuals of the real CLC fits, as in the RSM paper's code (github dta-ma-mvp-1: dc = observed - expected correlation of
## each test pair, with its 95% interval): for each of the 6 pairs of the 4 tests (ADOS-4, SCID-II, AQ-20, BPD screen), the rank
## correlation in the real data minus the rank correlation in data simulated from the fit, over 100 random posterior draws.
## Each draw is the fit's own parameters, all 4 classes; its 7,403 people are the real respondents with their own covariates, simulated with the sim's
## simulator (R_fn_simulate_CLC_MVOP_data.R: simulate_CLC_MVOP_data) and the APMS phase two as it was run (scale 1, no top-up),
## so ADOS-4 and SCID-II are seen only for the simulated people the survey would have interviewed, and AQ-20 / BPD screen only where the
## real respondent completed them. Each correlation is over the people with both scores of the pair, in the real data and in each
## simulated dataset alike. Output: correlation_residuals_of_each_fit.rds and .txt beside this file, and the plot.
d <- getwd()
default_fits_dir <- if (dir.exists(file.path(d, "real_APMS_CLC_MVOP_fits"))) {
        d
} else {
        file.path(dirname(d), "Autism_BPD_paper")
}
inputs <- get0("inputs",
               inherits = TRUE,
               ifnotfound = list(folder_of_the_fits = default_fits_dir,
                                 models_to_simulate_again = character(0)))
out_dir <- file.path(d, "correlation_residuals_of_the_locked_baseline_fits")
folder_of_the_fits <- inputs$folder_of_the_fits
models_to_simulate_again <- inputs$models_to_simulate_again
source(file.path(d, "R_fn_simulate_CLC_MVOP_data.R"))
source(file.path(d, "CLC_MVOP_sim_helpers.R"))
library(ggplot2)
## (the 5 fits within 1.96 SE of the best by marginal LOO, (1), (2), (3), (4) and (6) of the LOO table, then (5), just outside,
##  and (21), conditional independence, for reference; each with its exact real fit, the LKJ 3/3 and LKJ(6,6,6,6) re-runs)
models <- c("ladder_prev_IQ_qual_socio_LKJ3_3_B23", "lb_ne_sp_pC_w", "lb_ne_pc_pC_w_LKJ3_3_B23", "lb_sep_pooledC", "lb_PopSe_pc_pC_LKJ3_3_B23", "lb_ne_sep_pooledC", "lb_CI_pooledC_with_top_up_1")
fit_file_of_each_model <- c(ladder_prev_IQ_qual_socio_LKJ3_3_B23 = "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1250_chains32_popmed4K50SD1_ladder_prev_IQ_qual_socio_LKJ3_3_B23_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_MargPrMod_prev_IQ_qual_socio.rds",
                            lb_ne_sp_pC_w = "CLC_MVOP_set1_weak_tightened_modern_free_corr_lbl1LB_real_APMS_N7403_iter2500_no_pooling_LKJ_6_6_6_6_popmed4K50SD1_lb_ne_sp_pC_w_SDx1.5_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc4_ASPDcells_consent_MargPrMod_prev_IQ_qual_socio.rds",
                            lb_ne_pc_pC_w_LKJ3_3_B23 = "CLC_MVOP_set1_weak_tightened_modern_free_corr_lbl1LB_real_APMS_N7403_iter2500_popmed4K50SD1_lb_ne_pc_pC_w_LKJ3_3_B23_SDx1.5_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_MargPrMod_prev_IQ_qual_socio.rds",
                            lb_sep_pooledC = "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter2500_no_pooling_LKJ_6_6_6_6_popmed4_C_kappa50_SD1_lb_sep_pooledC_PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern.rds",
                            lb_PopSe_pc_pC_LKJ3_3_B23 = "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter2500_popmed4_C_kappa50_SD1_lb_PopSe_pc_pC_LKJ3_3_B23_PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern_PopSe.rds",
                            lb_ne_sep_pooledC = "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter2500_no_pooling_LKJ_6_6_6_6_popmed4K50SD1_lb_ne_sep_pooledC_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_MargPrMod_prev_IQ_qual_socio.rds",
                            lb_CI_pooledC_with_top_up_1 = "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter5650_no_pooling_LKJ_3_3_3_3_popmed4K50SD1_lb_CI_pooledC_with_top_up_1_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_a4ASPDc_MargPrMod_CI.rds")
words_of_each_model <- c(ladder_prev_IQ_qual_socio_LKJ3_3_B23 = "(1) clinical, pooled LKJ 3/3",
                         lb_ne_sp_pC_w = "(4) weak, separate LKJ(6)",
                         lb_ne_pc_pC_w_LKJ3_3_B23 = "(3) weak, pooled LKJ 3/3",
                         lb_sep_pooledC = "(5) clinical, separate LKJ(6), all prevalence covariates",
                         lb_PopSe_pc_pC_LKJ3_3_B23 = "(6) clinical, pooled LKJ 3/3, rate-informed Se, all prevalence covariates",
                         lb_ne_sep_pooledC = "(2) clinical, separate LKJ(6)",
                         lb_CI_pooledC_with_top_up_1 = "(21) conditional independence")
## (only needed to simulate the datasets, i.e., not when the saved residuals are read back below)
if (!file.exists(file.path(out_dir, "correlation_residuals_of_each_fit.rds")) || length(models_to_simulate_again) > 0) {
        DGMs <- readRDS(file.path(folder_of_the_fits, "sim_study_CLC_MVOP_one_intact_draw", "DGMs_of_the_CLC_MVOP_sim_study_one_intact_draw.rds"))
        common <- DGMs$common
}
names_of_the_tests <- c("ADOS-4", "SCID-II", "AQ-20", "BPD screen")
pairs <- t(combn(4, 2))
names_of_the_pairs <- paste(names_of_the_tests[pairs[, 1]], "vs", names_of_the_tests[pairs[, 2]])
fn_correlations_of_a_dataset <- function(y, seen) {
        r <- numeric(nrow(pairs))
        for (j in seq_len(nrow(pairs))) {
                both <- seen[, pairs[j, 1]] & seen[, pairs[j, 2]]
                r[j] <- cor(y[both, pairs[j, 1]], y[both, pairs[j, 2]], method = "spearman")
        }
        return(r)
}
## (once made, the residuals are read back from their own file and nothing is simulated again: no seed is set below, so a second
##  simulation would change the numbers of the paper's table; this lets the plot be redrawn with the same numbers)
file_of_the_results <- file.path(out_dir, "correlation_residuals_of_each_fit.rds")
every_result <- if (file.exists(file_of_the_results)) readRDS(file_of_the_results) else data.frame()
## (the saved residuals carry the model labels of the run that made them; they are matched to the labels above on their words,
##  without the model number and the note, so the paper's model numbers (table 19) are printed without a new simulation)
if (nrow(every_result) > 0) {
        stored_words <- sub(" \\(just outside noise\\)$", "", sub("^\\([0-9]+\\) ", "", as.character(every_result$model)))
        current_words <- sub(" \\(just outside noise\\)$", "", sub("^\\([0-9]+\\) ", "", words_of_each_model))
        every_result$model <- unname(words_of_each_model[match(stored_words, current_words)])
}
if (length(models_to_simulate_again) > 0) {
        every_result <- every_result[!(every_result$model %in% words_of_each_model[models_to_simulate_again]), ]
        every_result$kind_of_pair <- NULL
}
for (m in if (file.exists(file_of_the_results)) models_to_simulate_again else models) {
        file_of_the_100 <- file.path(folder_of_the_fits, "correlation_residuals_of_the_locked_baseline_fits", paste0("DGM_100_random_posterior_draws_of_", m, ".rds"))
        if (!file.exists(file_of_the_100) && (length(models_to_simulate_again) > 0)) stop(m, ": its 100 draws are not made yet")
        if (!file.exists(file_of_the_100)) { cat(m, ": its 100 draws are not made yet, left out\n"); next }
        draws_100 <- readRDS(file_of_the_100)
        if (length(draws_100) != 100) stop(m, ": not 100 draws")
        fit_file <- file.path(folder_of_the_fits, "real_APMS_CLC_MVOP_fits", fit_file_of_each_model[[m]])
        sd <- readRDS(fit_file)$stan_data
        y_real <- sd$y
        seen_real <- y_real > 0
        observed <- fn_correlations_of_a_dataset(y_real, seen_real)
        X_list_full <- list()
        for (c in 1:4) {
                X_list_full[[c]] <- list()
                for (t in 1:4) X_list_full[[c]][[t]] <- matrix(as.numeric(sd$X[c, t, , ]), nrow = sd$N)
        }
        fn_phase_two <- function(y_complete) {
                return(fn_draw_the_APMS_2007_phase_two( y_complete = y_complete,
                                                        test_index_of_the_AQ20 = 3L,
                                                        test_index_of_the_BPD_screen = 4L,
                                                        aq20_observed = common$aq20_observed,
                                                        bpd_screen_observed = common$bpd_screen_observed,
                                                        psychosis_criteria_met = common$psychosis,
                                                        aspd_stratum = common$aspd_stratum,
                                                        consent_to_recontact = common$consent,
                                                        scale_of_the_APMS_probability = 1,
                                                        top_up_probability = 0))
        }
        simulated <- matrix(NA_real_, nrow = length(draws_100), ncol = nrow(pairs))
        for (s in seq_along(draws_100)) {
                p <- draws_100[[s]]
                class_probs <- fn_compute_subject_class_probs_CLC( X_prevalence = sd$X_prevalence,
                                                                   pop = as.integer(sd$pop),
                                                                   mu_logit_A = p$mu_logit_A,
                                                                   sigma_logit_A = p$sigma_logit_A,
                                                                   z_logit_A = p$z_logit_A,
                                                                   beta_prevalence_A = p$beta_prevalence_A,
                                                                   mu_logit_B = p$mu_logit_B,
                                                                   sigma_logit_B = p$sigma_logit_B,
                                                                   z_logit_B = p$z_logit_B,
                                                                   beta_prevalence_B = p$beta_prevalence_B,
                                                                   log_OR = p$log_OR)
                sim <- simulate_CLC_MVOP_data( seed = 20261205 + s,
                                               n_subjects = sd$N,
                                               class_probs_mat = class_probs,
                                               X_list = X_list_full,
                                               beta_list = p$beta_list,
                                               Omega_list = p$Omega_list,
                                               cutpoints_list = p$cutpoints_list,
                                               n_cat_per_test = common$n_cat,
                                               test_condition = common$test_condition,
                                               cutoff_category = rep(2L, 4),
                                               reference_test_indices = c(1L, 2L),
                                               draw_verified_fn = fn_phase_two)
                seen_sim <- cbind(sim$verified_mat[, 1] == 1, sim$verified_mat[, 2] == 1, common$aq20_observed == 1, common$bpd_screen_observed == 1)
                simulated[s, ] <- fn_correlations_of_a_dataset(sim$y, seen_sim)
        }
        residual <- sweep(-simulated, 2, observed, "+")
        for (j in seq_len(nrow(pairs))) {
                every_result <- rbind(every_result, data.frame(model = words_of_each_model[[m]], pair = names_of_the_pairs[j], observed = observed[j],
                                                               expected = median(simulated[, j]), residual = median(residual[, j]),
                                                               lower = quantile(residual[, j], 0.025), upper = quantile(residual[, j], 0.975),
                                                               p_PPC = mean(simulated[, j] >= observed[j]),
                                                               n_both_seen = sum(seen_real[, pairs[j, 1]] & seen_real[, pairs[j, 2]])))
        }
        cat(m, ": done,", length(draws_100), "draws\n")
}
rownames(every_result) <- NULL
every_result$model <- factor(every_result$model, levels = unname(words_of_each_model[models]))
every_result <- every_result[order(every_result$model), ]
if (any(table(every_result$model) != nrow(pairs))) stop("not 6 pairs for each model")
rownames(every_result) <- NULL
## (the comorbidity correlation residual plot: the pairs of one autism test (ADOS-4, AQ-20) with one BPD test (SCID-II, BPD screen),
##  the correlation the comorbidity part of the model must reproduce, apart from the pairs of two tests of the same condition)
condition_of_each_test <- c("ADOS-4" = "autism", "SCID-II" = "BPD", "AQ-20" = "autism", "BPD screen" = "BPD")
every_result$kind_of_pair <- factor(ifelse(condition_of_each_test[names_of_the_tests[pairs[match(every_result$pair, names_of_the_pairs), 1]]] ==
                                           condition_of_each_test[names_of_the_tests[pairs[match(every_result$pair, names_of_the_pairs), 2]]],
                                           "Within-condition pairs", "Cross-condition (co-morbidity) pairs"),
                                    levels = c("Cross-condition (co-morbidity) pairs", "Within-condition pairs"))
saveRDS(every_result, file.path(out_dir, "correlation_residuals_of_each_fit.rds"))
capture.output(print(every_result, digits = 3), file = file.path(out_dir, "correlation_residuals_of_each_fit.txt"))
print(every_result, digits = 3)
## ---- each fit ranked by how well it reproduces the 6 observed correlations: pairs whose 95% interval of the residual holds 0, the
##      mean and the largest |median residual|, and the smallest two-sided posterior predictive p (2 x min(p, 1 - p))
ranking <- data.frame()
for (md in levels(every_result$model)) {
        r <- every_result[every_result$model == md, ]
        ranking <- rbind(ranking, data.frame(model = md, pairs_holding_0 = sum((r$lower <= 0) & (0 <= r$upper)), mean_abs_residual = mean(abs(r$residual)),
                                             largest_abs_residual = max(abs(r$residual)), smallest_two_sided_p = min(2 * pmin(r$p_PPC, 1 - r$p_PPC))))
}
ranking <- ranking[order(-ranking$pairs_holding_0, ranking$mean_abs_residual), ]
capture.output(print(ranking, digits = 3, row.names = FALSE), file = file.path(out_dir, "ranking_of_each_fit_by_its_correlation_residuals.txt"))
print(ranking, digits = 3, row.names = FALSE)
model_labels <- sub(", rate-informed Se", ",\nempirical Bayes-informed priors on sensitivity",
                    levels(every_result$model), fixed = TRUE)
g <- ggplot(every_result, aes(x = pair, y = residual, colour = model)) +
        geom_hline(yintercept = 0) +
        geom_point(size = 2.4, position = position_dodge(0.6)) +
        geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.4, linewidth = 0.6, position = position_dodge(0.6)) +
        facet_grid(. ~ kind_of_pair, scales = "free_x", space = "free_x") +
        theme_bw(base_size = 11) + ylab("Correlation residual (observed - expected)") + xlab("Test pair") + labs(colour = "Model") +
        theme(axis.text.x = element_text(size = 10, angle = 20, hjust = 1), axis.text.y = element_text(size = 10),
              strip.text = element_text(size = 10.5, face = "bold"), legend.text = element_text(size = 10),
              plot.margin = margin(5.5, 5.5, 5.5, 30), legend.position = "bottom") +
        ## (the legend in 2 columns, the 2 longest names broken before "all prevalence covariates", so it stays a small strip under the plot)
        scale_colour_discrete(labels = sub(", all prevalence covariates", ",\nall prevalence covariates",
                                           model_labels)) +
        theme(legend.text = element_text(size = 9), legend.key.height = unit(0.85, "lines"), legend.margin = margin(0, 0, 0, 0)) +
        guides(colour = guide_legend(ncol = 2, byrow = TRUE, title.position = "left"))
## 7.5 in wide prints at about 0.84 of its size at the text width, so every label prints at about 8.5pt
ggsave(file.path(out_dir, "correlation_residuals_of_each_fit.png"), g, width = 7.5, height = 6.2, dpi = 300)
## ---- table 19 of the paper, its LaTeX rows: the ranking above, with the words of the table for each model ((5) and (6) both have
##      every prevalence covariate, as their fit files and the LOO table say); a two-sided p of 0 over the 100 draws of a fit prints as
##      below the smallest p that 100 draws can give (2 / 100)
words_of_each_model_in_table_19 <- c(ladder_prev_IQ_qual_socio_LKJ3_3_B23 = "(1) clinical priors, pooled correlations",
                                     lb_ne_sep_pooledC = "(2) clinical priors, separate correlations",
                                     lb_PopSe_pc_pC_LKJ3_3_B23 = paste0(
                                             "(6) clinical priors, pooled correlations, ",
                                             "empirical Bayes-informed priors on sensitivity, ",
                                             "every prevalence covariate"),
                                     lb_ne_pc_pC_w_LKJ3_3_B23 = "(3) weak priors, pooled correlations",
                                     lb_sep_pooledC = "(5) clinical priors, separate correlations, every prevalence covariate",
                                     lb_ne_sp_pC_w = "(4) weak priors, separate correlations",
                                     lb_CI_pooledC_with_top_up_1 = "(21) conditional independence")
smallest_p_of_100_draws <- 2 / 100
lines_of_table_19 <- c("%% Table 19: APMS 2007 models ranked by comorbidity correlation residuals.",
                       "Model & Pairs holding 0 & Mean $|$residual$|$ & Largest $|$residual$|$ & Smallest two-sided p \\\\",
                       "\\hline",
                       sprintf("%s & %d/%d & %.4f & %.4f & %s \\\\", words_of_each_model_in_table_19[names(words_of_each_model)[match(ranking$model, words_of_each_model)]],
                               ranking$pairs_holding_0, nrow(pairs), ranking$mean_abs_residual, ranking$largest_abs_residual,
                               ifelse(ranking$smallest_two_sided_p < smallest_p_of_100_draws, sprintf("$<$ %.2f", smallest_p_of_100_draws), sprintf("%.2f", ranking$smallest_two_sided_p))),
                       "%% note:",
                       "Number of pairs whose 95\\% posterior predictive interval includes 0, mean/max absolute median residual, and smallest two-sided p-value (2 min(p, 1 $-$ p)).")
writeLines(text = lines_of_table_19, con = file.path(out_dir, "table_19_of_the_paper_in_LaTeX.txt"))
cat(lines_of_table_19, sep = "\n")
