## the CLC_MVOP prior on the MARGINAL Se / Sp against MetaOrdDTA's own model with the same prior (where Se / Sp is always
## marginal, as there are only 2 groups): for each of the 4 tests, MetaOrdDTA's ordinal bivariate fixed-threshold model is
## sampled prior-only (its own run_prior_predictive_check_of_Se_and_Sp, NicoStan) with the CLC fit's own inputs for that
## test, copied as they are into MetaOrdDTA's Stan data (its chosen thresholds, the probit mean / SD of the marginal Sp and
## Se there, the Dirichlet alphas, the intercept prior). Its Se / Sp at every threshold are then set beside the CLC
## prior-only fit's marginal Se / Sp (Se_overall_ord / Sp_overall_ord). A mismatch is more than 0.05 on the probability
## scale; neither fit's min ESS may be under 10000.
## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( APMS_CLC_PRIOR_ONLY_RUN = NULL,
                        APMS_CHECK_TAG = NULL)
}

repo_dir <- getwd()
setwd(file.path(repo_dir, "real_APMS_CLC_MVOP_fits"))
clc_run <- (if (exists("inputs") && !is.null(inputs[["APMS_CLC_PRIOR_ONLY_RUN"]])) inputs[["APMS_CLC_PRIOR_ONLY_RUN"]] else ("CLC_MVOP_set1_weak_tightened_modern_SW06_corr_lbl0_real_APMS_N7403_iter1100_chains32_prior_only_no_pooling_LKJ_8_4_4_4_prior_on_B_given_not_A_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern"))   ## the CLC prior-only fit to check (three prior cut-offs, step 4)
tag_of_the_check <- (if (exists("inputs") && !is.null(inputs[["APMS_CHECK_TAG"]])) inputs[["APMS_CHECK_TAG"]] else ("modern"))   ## modern or old2007, in the names of the files written
n_chains <- 20     ## 20 chains on the local HPC
n_burnin <- 500
n_iter <- 1000     ## 20 x 1000 = 20000 draws, for min ESS >= 10000 in a prior-only check (never more than 1000 iterations)
fit <- readRDS(paste0(clc_run, ".rds"))
sd0 <- fit$stan_data
gq <- as.data.frame(fit$summary_generated_quantities)
pooled_cutpoints <- !is.null(sd0$pool_cutpoints_across_classes) && (sd0$pool_cutpoints_across_classes == 1)   ## (pooled cut-points: MetaOrdDTA's random cut-point popmed model)
cat("CLC fit", clc_run, "| use_Se_Sp_prior", sd0$use_Se_Sp_prior, "| use_pop_Se_Sp_prior", sd0$use_pop_Se_Sp_prior, "| pooled cut-points", pooled_cutpoints, "\n")
print(fit$interest_diagnostics)
test_names <- c("ADOS-4", "SCID-II", "AQ-20", "BPD screen")
for (t in 1:4) {
        n_thr <- sd0$n_thr_per_ord_test[t]
        class_Se <- if (sd0$test_condition[t] == 1) 2 else 3
        n_chosen <- sd0$n_chosen_cutoffs[1, t]
        k_chosen <- sd0$chosen_cutoffs[1, t, 1:n_chosen]
        ## two made-up studies with every threshold reported; prior-only, so no study enters the likelihood
        counts_at_or_above <- function(N) c(N, round(N * (1 - (1:n_thr) / (n_thr + 1))))
        x <- list(non_diseased = rbind(counts_at_or_above(200), counts_at_or_above(300)),
                  diseased = rbind(counts_at_or_above(100), counts_at_or_above(150)))
        model_prep_obj <- MetaOrdDTA::MetaOrd_model$new(debugging = FALSE,
                                                        x = x,
                                                        indicator_index_test_in_study = NULL,
                                                        intercept_only = TRUE,
                                                        cov_data = NULL,
                                                        n_chains = n_chains,
                                                        network = FALSE,
                                                        compound_symmetry = NULL,
                                                        hetero_sigma = NULL,
                                                        prior_only = FALSE,
                                                        model_parameterisation = "ord_bivariate",
                                                        random_thresholds = pooled_cutpoints,
                                                        Dirichlet_random_effects_type = if (pooled_cutpoints) "kappa" else "fixed",
                                                        quiet = TRUE)
        priors <- model_prep_obj$priors
        priors$use_probit_link <- 1
        priors$prior_dirichlet_alpha <- list(sd0$prior_dirichlet_alpha[1, 1:(n_thr + 1), t], sd0$prior_dirichlet_alpha[class_Se, 1:(n_thr + 1), t])
        if (pooled_cutpoints) {
                ## (the CLC's pooled cut-points are MetaOrdDTA's DTA_MA_ord_biv_RANDthr_kappa_popmed model with the classes as its studies:
                ##  log(kappa) ~ student_t(dof, mean, SD) and dirichlet_phi ~ Dirichlet(alpha) per status, the CLC fit's numbers as they are)
                priors$prior_kappa_mean <- rep(sd0$prior_kappa_mean, 2)
                priors$prior_kappa_SD <- rep(sd0$prior_kappa_SD, 2)
                priors$prior_kappa_dof <- rep(sd0$prior_kappa_dof, 2)
                priors$prior_kappa_df <- priors$prior_kappa_dof
        }
        priors$prior_beta_mu_mean[1, 1] <- sd0$prior_beta_mean[1, 1, t]
        priors$prior_beta_mu_mean[2, 1] <- sd0$prior_beta_mean[class_Se, 1, t]
        priors$prior_beta_mu_SD[1, 1] <- sd0$prior_beta_sd[1, 1, t]
        priors$prior_beta_mu_SD[2, 1] <- sd0$prior_beta_sd[class_Se, 1, t]
        ## MetaOrdDTA's Se / Sp prior fields (class 1 = Sp, class 2 = Se), the CLC fit's numbers copied in as they are
        priors$Se_Sp_prior <- NULL
        priors$use_Se_Sp_prior <- 1
        priors$Se_Sp_prior_type <- 4
        priors$n_chosen_cutoffs_max <- n_chosen
        priors$n_chosen_cutoffs <- c(n_chosen, n_chosen)
        priors$chosen_cutoffs <- rbind(k_chosen, k_chosen)
        priors$prior_Se_Sp_dirichlet_A <- list(rep(1, n_chosen + 1), rep(1, n_chosen + 1))
        priors$prior_Se_Sp_beta <- list(matrix(0, n_chosen, 2), matrix(0, n_chosen, 2))
        priors$prior_Se_Sp_link_mean_SD <- list(matrix(sd0$prior_Se_Sp_link_mean_SD[1, t, 1:n_chosen, ], ncol = 2),
                                                matrix(sd0$prior_Se_Sp_link_mean_SD[class_Se, t, 1:n_chosen, ], ncol = 2))
        cat("\n==", test_names[t], "| MetaOrdDTA file", model_prep_obj$internal_obj$outs_stan_model_name$stan_model_file_name, "\n")
        print(priors$prior_Se_Sp_link_mean_SD)
        check <- model_prep_obj$run_prior_predictive_check_of_Se_and_Sp(priors = priors,
                                                                        init_lists_per_chain = NULL,
                                                                        test_names = test_names[t],
                                                                        cutoffs_of_interest_of_each_test = list(k_chosen),
                                                                        lowest_possible_score_of_each_test = 0,
                                                                        n_chains = n_chains,
                                                                        n_burnin = n_burnin,
                                                                        n_iter = n_iter,
                                                                        seed = 123,
                                                                        algorithm = "NicoStan",
                                                                        NicoStan_args = list(adapt_delta = 0.80, auto_chunking = FALSE),
                                                                        adapt_delta = NULL,
                                                                        max_treedepth = NULL,
                                                                        probs = c(0.025, 0.975),
                                                                        show_what_the_alphas_alone_say = FALSE)
        cat("MetaOrdDTA min ESS", check$min_ESS, "| divergences", check$n_divergent_transitions, "\n")
        saveRDS(check$summary, file = paste0("MetaOrdDTA_prior_only_against_the_CLC_marginal_prior_", tag_of_the_check, "_test_", t, ".rds"))
        meta <- as.data.frame(check$summary)
        clc <- gq[grepl(paste0("^(Se|Sp)_overall_ord\\[", sd0$n_pops + 1, ",", t, ","), gq$parameter), c("parameter", "2.5%", "50%", "97.5%")]
        print(head(meta, 3))
        print(head(clc, 3))
}
