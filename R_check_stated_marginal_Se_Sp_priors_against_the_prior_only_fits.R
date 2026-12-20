## the stated prior on the probit of the MARGINAL Se / Sp at each chosen cut-off (the model's own data input) against the
## marginal Se / Sp the prior-only fit gives in its generated quantities (Se_overall_ord / Sp_overall_ord), its quantiles on
## the probit scale, for a Se_Sp_prior_type 4 fit (the prior set on each class) and a Se_Sp_prior_type 5 fit (on the marginal)
## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( APMS_CLC_PRIOR_ONLY_RUN = NULL)
}

repo_dir <- getwd()
setwd(file.path(repo_dir, "real_APMS_CLC_MVOP_fits"))
runs <- c(type_4_weak_modern = "CLC_MVOP_set1_weak_tightened_modern_SW06_corr_lbl0_real_APMS_N7403_iter700_chains32_prior_only_no_pooling_LKJ_4_4_4_4_prior_on_B_given_not_A_PrAgivenB_Se_Sp_on_marginal_marginal_priors_modern_weak_same_prior_both_classes",
          type_5_clin_old2007 = "CLC_MVOP_set4_clin_old2007_SW06_corr_lbl0_real_APMS_N7403_prior_only_no_pooling_LKJ_4_3.5_3.5_3.5_prior_on_B_given_not_A_Se_Sp_on_marginal_marginal_priors_modern_explicit_clinical_gaps")
## (APMS_CLC_PRIOR_ONLY_RUN set: that one prior-only fit alone, the name without .rds, e.g. the locked baseline's)
if ((if (exists("inputs") && !is.null(inputs[["APMS_CLC_PRIOR_ONLY_RUN"]])) inputs[["APMS_CLC_PRIOR_ONLY_RUN"]] else ("")) != "") runs <- c(given = (if (exists("inputs") && !is.null(inputs[["APMS_CLC_PRIOR_ONLY_RUN"]])) inputs[["APMS_CLC_PRIOR_ONLY_RUN"]] else ("")))
for (run_name in names(runs)) {
        if (!file.exists(paste0(runs[[run_name]], ".rds"))) {
                cat("\n==", run_name, "| its prior-only fit is not in real_APMS_CLC_MVOP_fits on this machine, so it is not checked here\n")
                next
        }
        fit <- readRDS(paste0(runs[[run_name]], ".rds"))
        sd0 <- fit$stan_data
        gq <- as.data.frame(fit$summary_generated_quantities)
        cat("\n==", run_name, "| use_Se_Sp_prior", sd0$use_Se_Sp_prior, "| use_pop_Se_Sp_prior", sd0$use_pop_Se_Sp_prior,
            "| Se_Sp_prior_type", sd0$Se_Sp_prior_type, "\n")
        rows <- list()
        for (t in 1:4) {
                cond_t <- sd0$test_condition[t]
                for (j in 1:sd0$n_chosen_cutoffs[1, t]) {
                        k <- sd0$chosen_cutoffs[1, t, j]
                        for (acc in c("Se", "Sp")) {
                                class_a <- if (acc == "Sp") 1 else (if (cond_t == 1) 2 else 3)
                                ms <- sd0$prior_Se_Sp_link_mean_SD[class_a, t, j, ]
                                hit <- which(gq$parameter == paste0(acc, "_overall_ord[", sd0$n_pops + 1L, ",", t, ",", k, "]"))
                                if (length(hit) == 0) next
                                q_probit <- qnorm(c(gq[hit, "2.5%"], gq[hit, "50%"], gq[hit, "97.5%"]))
                                rows[[length(rows) + 1]] <- data.frame(test = t, cut_index = k, acc = acc,
                                                                       stated_mean = round(ms[1], 3), stated_sd = round(ms[2], 3),
                                                                       stated_lo = round(ms[1] - 1.96 * ms[2], 3), stated_hi = round(ms[1] + 1.96 * ms[2], 3),
                                                                       fit_lo = round(q_probit[1], 3), fit_median = round(q_probit[2], 3), fit_hi = round(q_probit[3], 3))
                        }
                }
        }
        print(do.call(rbind, rows), row.names = FALSE)
}
##
## ---- the paper's two prior-only check tables (modern autism priors: the prior-only fit of model (1); old autism priors: the
##      prior-only fit of model (22)), on the probability scale in percent, at every threshold of the locked middle band of each
##      test (R_locked_APMS_middle_bands.R): the stated prior, its median (the probit mid-point) and 95% interval, from the model's
##      own data input at the chosen cut-offs only, beside the marginal Se / Sp the prior-only fit gives, median (2.5%, 97.5%).
##      Written as the LaTeX rows of each table, with the fit's N, chains, iterations and min ESS on the line above them
runs_of_the_paper_tables <- c(modern_autism_priors_model_1 = "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N100_iter500_chains48_prior_only_no_pooling_LKJ_4_4_4_4_popmed4K50SD1_L1_sepL4_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc4_ASPDcells_consent_MargPrMod_ClinGaps_prev_IQ_qual_socio",
                              old_autism_priors_model_22 = "CLC_MVOP_set4_clin_old2007_free_corr_lbl1LB_real_APMS_N100_iter500_chains48_prior_only_popmed4K50SD1_nuisance__po_m22_K50SD1_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_marginal_priors_modern_explicit_clinical_gaps")
source(file.path(repo_dir, "R_locked_APMS_middle_bands.R"))
clinical_bands <- fn_get_locked_APMS_middle_bands()$by_index
names_of_the_tests <- c("ADOS-4", "SCID-II", "AQ-20", "BPD screen")
lines_of_the_tables <- c()
for (run_name in names(runs_of_the_paper_tables)) {
        fit <- readRDS(paste0(runs_of_the_paper_tables[[run_name]], ".rds"))
        sd0 <- fit$stan_data
        gq <- as.data.frame(fit$summary_generated_quantities)
        ## (the generated Se / Sp of a fit run in another test order are already in the original test order, as the stan_data is:
        ##  R_fn_put_a_CLC_fit_in_the_original_test_order.R re-indexes only the parameter families, and the check against MetaOrdDTA,
        ##  R_check_CLC_marginal_Se_Sp_prior_against_MetaOrdDTA.R, reads Se_overall_ord[ , t, k] as test t)
        rows_of_the_table <- c()
        for (t in 1:4) {
                cond_t <- sd0$test_condition[t]
                for (k in clinical_bands[[t]]) for (acc in c("Se", "Sp")) {
                        hit <- which(gq$parameter == paste0(acc, "_overall_ord[", sd0$n_pops + 1L, ",", t, ",", k, "]"))
                        if (length(hit) != 1) stop(run_name, ": no ", acc, "_overall_ord of ", names_of_the_tests[t], " >= ", k)
                        implied <- sprintf("%.1f (%.1f, %.1f)", 100 * gq[hit, "50%"], 100 * gq[hit, "2.5%"], 100 * gq[hit, "97.5%"])
                        j <- which(sd0$chosen_cutoffs[1, t, 1:sd0$n_chosen_cutoffs[1, t]] == k)
                        stated <- ""
                        if (length(j) == 1) {
                                class_a <- if (acc == "Sp") 1 else (if (cond_t == 1) 2 else 3)
                                ms <- sd0$prior_Se_Sp_link_mean_SD[class_a, t, j, ]
                                stated <- sprintf("%.1f (%.1f, %.1f)", 100 * pnorm(ms[1]), 100 * pnorm(ms[1] - qnorm(0.975) * ms[2]), 100 * pnorm(ms[1] + qnorm(0.975) * ms[2]))
                        }
                        first_cell <- if ((k == clinical_bands[[t]][1]) && (acc == "Se")) names_of_the_tests[t] else ""
                        rows_of_the_table <- c(rows_of_the_table, paste0(first_cell, " & $\\geq ", k, "$ & ", acc, " & ", stated, " & ", implied, " \\\\"))
                }
                if (t < 4) rows_of_the_table <- c(rows_of_the_table, "%%%%", "\\hline", "%%%%")
        }
        lines_of_the_tables <- c(lines_of_the_tables, "%%%%", paste0("%%%% ", run_name, ": ", runs_of_the_paper_tables[[run_name]]),
                                 paste0("%%%% N = ", sd0$N, ", ", fit$hmc_info$n_chains_sampling, " x ", fit$hmc_info$n_iter,
                                        " iterations, min ESS ", fit$interest_diagnostics$min_ess_interest), "%%%%", rows_of_the_table)
}
writeLines(lines_of_the_tables, con = file.path(repo_dir, "paper_tables_of_the_locked_baseline", "output_of_the_prior_only_check_tables.txt"))
cat(lines_of_the_tables, sep = "\n")
