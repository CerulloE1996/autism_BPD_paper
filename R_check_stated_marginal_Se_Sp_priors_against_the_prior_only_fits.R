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
