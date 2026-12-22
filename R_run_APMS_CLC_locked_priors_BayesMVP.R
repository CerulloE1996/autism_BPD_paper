#### -------------------------------------------------------------------------------------
#### R_run_APMS_CLC_locked_priors_BayesMVP.R
####
#### Fit any of the four APMS 2007 prior sets (with SW06 correlation bounds or free (-1, 1)
#### correlations, optional label constraint, and optional prior-only mode) using
#### BayesMVP Model_type = "CLC_MVOP" (manual-gradient C++ + skeleton parallel constrain).
####
#### Source this file from the project directory with the named R list inputs_of_this_fit.
#### -------------------------------------------------------------------------------------

library(BayesMVP)
library(dplyr)
library(tibble)

##
## ---- Inputs of the fit -------------------------------------------------------------------------------------------------------------
##
required_inputs <- c("prior_set_name", "corr_mode", "use_label_constraint", "prior_only", "output_dir",
                     "n_chains_burnin", "n_chains_sampling", "n_burnin", "n_iter", "seed")
if (!exists("inputs_of_this_fit") || !is.list(inputs_of_this_fit) ||
    anyDuplicated(names(inputs_of_this_fit)) || !all(required_inputs %in% names(inputs_of_this_fit))) {
        stop("Supply inputs_of_this_fit with the named inputs: ", paste(required_inputs, collapse = ", "))
}
if (any(lengths(inputs_of_this_fit[required_inputs]) != 1L) ||
    anyNA(inputs_of_this_fit[required_inputs], recursive = TRUE)) {
        stop("Each named input must have one non-missing value.")
}
prior_set_name <- as.character(inputs_of_this_fit[["prior_set_name"]])
corr_mode <- as.character(inputs_of_this_fit[["corr_mode"]])
use_label_constraint <- as.integer(inputs_of_this_fit[["use_label_constraint"]])
prior_only_flag <- as.integer(inputs_of_this_fit[["prior_only"]])
output_dir <- as.character(inputs_of_this_fit[["output_dir"]])
n_chains_burnin <- as.integer(inputs_of_this_fit[["n_chains_burnin"]])
n_chains_sampling <- as.integer(inputs_of_this_fit[["n_chains_sampling"]])
n_burnin <- as.integer(inputs_of_this_fit[["n_burnin"]])
n_iter <- as.integer(inputs_of_this_fit[["n_iter"]])
if (!prior_only_flag %in% c(0L, 1L)) stop("prior_only must be 0 or 1.")
if (prior_only_flag == 1L && (!is.finite(n_iter) || n_iter > 500L)) {
        stop("A prior-only fit uses at most 500 sampling iterations.")
}
seed_value <- as.integer(inputs_of_this_fit[["seed"]])

script_dir_use <- inputs_of_this_fit[["APMS_SCRIPT_DIR"]]
if (is.null(script_dir_use) || identical(script_dir_use, "")) script_dir_use <- getwd()
full_ASPD_strata <- inputs_of_this_fit[["APMS_FULL_ASPD_STRATA"]]
consent_on_prevalence <- inputs_of_this_fit[["APMS_CONSENT_ON_PREVALENCE"]]
if (is.null(full_ASPD_strata)) full_ASPD_strata <- 0L
if (is.null(consent_on_prevalence)) consent_on_prevalence <- 0L
source(file.path(script_dir_use, "R_fn_build_locked_APMS_4_prior_sets.R"))
source(file.path(script_dir_use, "R_locked_APMS_middle_bands.R"))
source(file.path(script_dir_use, "R_min_ESS_over_the_clinical_bands_and_the_prevalences.R"))
source(file.path(script_dir_use, "R_fn_build_CLC_MVOP_inits.R"))

if (!all(corr_mode %in% c("SW06_corr", "free_corr"))) stop("corr_mode %in% c(\"SW06_corr\", \"free_corr\") is not TRUE")
free_corr_flag <- identical(x = corr_mode, y = "free_corr")

if (!dir.exists(output_dir) && !dir.create(output_dir)) stop("Could not create ", output_dir)

n_rows_kept <- if (prior_only_flag == 1L) 64L else NULL
n_std_rows_kept <- if (prior_only_flag == 1L) 64L else NULL

stan_data <- fn_build_locked_APMS_4_prior_set( prior_set_name = prior_set_name,
                                               free_corr = free_corr_flag,
                                               prior_only = prior_only_flag,
                                               n_rows_kept = n_rows_kept,
                                               n_standardisation_rows_kept = n_std_rows_kept,
                                               use_label_constraint = use_label_constraint,
                                               script_dir_use = script_dir_use,
                                               full_ASPD_strata = as.numeric(full_ASPD_strata),
                                               consent_on_prevalence = as.numeric(consent_on_prevalence))

vector_support <- BayesMVP:::detect_vectorization_support()
vect_type_use <- if (grepl(pattern = "AVX512", x = vector_support)) {
        "AVX512"
} else if (grepl(pattern = "AVX2", x = vector_support)) {
        "AVX2"
} else {
        "Stan"
}

if (prior_only_flag == 1L) {
        n_threads_WCP_burnin <- 1L
        num_chunks_burnin <- 1L
        n_threads_WCP_sampling <- 1L
        num_chunks_sampling <- 1L
} else {
        n_threads_WCP_burnin <- 8L
        num_chunks_burnin <- 32L
        n_threads_WCP_sampling <- 1L
        num_chunks_sampling <- 32L
}

model_args_list <- fn_build_CLC_MVOP_model_args_from_stan_data( stan_data = stan_data,
                                                                num_chunks = num_chunks_burnin,
                                                                vect_type = vect_type_use,
                                                                Phi_type = "Phi",
                                                                inv_Phi_type = "inv_Phi",
                                                                nuisance_transformation = "Phi")

init_lists_per_chain <- fn_build_CLC_MVOP_inits( stan_data = stan_data,
                                                 n_chains_burnin = n_chains_burnin,
                                                 seed_value = seed_value)

run_tag <- sprintf(fmt = "CLC_MVOP_%s_%s_lbl%d_%s", prior_set_name, corr_mode, use_label_constraint, if (prior_only_flag == 1L) "prior_only" else "real_APMS_N7403")

cat( sprintf(fmt = "[%s] Starting %s | N=%d | n_std=%d | vect=%s | chains=%d/%d | burnin=%d | iter=%d\n", format( x = Sys.time(),
                                                                                                                  format = "%H:%M:%SZ",
                                                                                                                  tz = "UTC"), run_tag, stan_data$N, stan_data$n_standardisation, vect_type_use, n_chains_burnin, n_chains_sampling, n_burnin, n_iter))
flush.console()

t_start <- proc.time()[["elapsed"]]
model_obj <- BayesMVP::MVP_model$new( Model_type = "CLC_MVOP",
                                      model_args_list = model_args_list,
                                      sample_nuisance = TRUE)
t_init <- proc.time()[["elapsed"]] - t_start

n_adapt <- n_burnin - as.integer(x = round(x = n_burnin / 10.0))

t_samp_start <- proc.time()[["elapsed"]]
model_samples <- model_obj$sample( init_lists_per_chain = init_lists_per_chain,
                                   seed = seed_value,
                                   stream = seed_value,
                                   parallel_method = "RcppParallel",
                                   n_chains_burnin = n_chains_burnin,
                                   n_threads_WCP_burnin = n_threads_WCP_burnin,
                                   num_chunks_burnin = num_chunks_burnin,
                                   n_chains_sampling = n_chains_sampling,
                                   n_superchains = n_chains_sampling,
                                   n_threads_WCP_sampling = n_threads_WCP_sampling,
                                   num_chunks_sampling = num_chunks_sampling,
                                   n_burnin = n_burnin,
                                   n_adapt = n_adapt,
                                   n_iter = n_iter,
                                   adapt_delta = 0.80,
                                   learning_rate = 0.05,
                                   learning_rate_initial = 0.075,
                                   tau_initial = "adaptive",
                                   tau_ramp = "staged",
                                   diffusion_HMC = TRUE,
                                   partitioned_HMC = FALSE,
                                   diffusion_HMC_integrator = "kick_flow_kick",
                                   metric_estimator = "pooled",
                                   metric_pooled_window_resets = "none",
                                   metric_pooled_offdiagonal_shrinkage = "adaptive",
                                   metric_type_main = "Empirical",
                                   metric_shape_main = "diag",
                                   metric_type_nuisance = "Empirical",
                                   metric_shape_nuisance = "diag",
                                   M_decay_type = "inverse",
                                   M_decay_power = 0.50,
                                   M_decay_scale = n_adapt / 5.0,
                                   max_tau_main = 50.0,
                                   max_tau_nuisance = 50.0,
                                   max_eps_main = 1.0,
                                   max_eps_nuisance = 1.0,
                                   max_L = 1024L,
                                   reorder_cols_MVP = FALSE,
                                   pre_burnin_n_iter = if (prior_only_flag == 1L) 30L else 50L,
                                   pre_burnin_L = 10L,
                                   multi_attempts = TRUE,
                                   force_autodiff = FALSE,
                                   force_PartialLog = FALSE,
                                   force_autodiff_for_metric = FALSE,
                                   force_PartialLog_for_metric = FALSE,
                                   force_multi_attempts_for_metric = TRUE,
                                   Phi_type = "Phi",
                                   inv_Phi_type = "inv_Phi",
                                   nuisance_to_track = "none",
                                   store_log_lik_trace = FALSE,
                                   n_refresh = max(10L, as.integer(x = floor(x = n_burnin / 10L))),
                                   run_in_fresh_R_process = FALSE)
t_samp <- proc.time()[["elapsed"]] - t_samp_start

t_sum_start <- proc.time()[["elapsed"]]
model_fit <- model_samples$summary(save_log_lik_trace = FALSE, compute_nested_rhat = FALSE)
t_sum <- proc.time()[["elapsed"]] - t_sum_start
t_total <- proc.time()[["elapsed"]] - t_start

summary_main <- model_fit$get_summary_main()
summary_tp <- model_fit$get_summary_transformed()
summary_gq <- model_fit$get_summary_generated_quantities()
divergences <- model_fit$get_divergences()

clinical_summary <- as.data.frame(summary_gq, check.names = FALSE)
clinical_rows <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(
        summary_of_the_fit = clinical_summary,
        return_clinical_rows = TRUE)
min_ess_interest <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(clinical_summary)
max_rhat_interest <- max(clinical_summary$Rhat[clinical_rows])
total_divs <- if (!is.null(divergences[["n_divs"]])) {
        as.integer(divergences[["n_divs"]])
} else {
        as.integer(sum(divergences[["n_div"]]))
}
out_rds_path <- file.path(output_dir, paste0(run_tag, ".rds"))
out_txt_path <- file.path(output_dir, paste0(run_tag, "_report.txt"))

saveRDS( object = list( run_tag = run_tag,
                        prior_set_name = prior_set_name,
                        corr_mode = corr_mode,
                        use_label_constraint = use_label_constraint,
                        prior_only = prior_only_flag,
                        timing = list( init_sec = t_init,
                                       sample_sec = t_samp,
                                       summary_sec = t_sum,
                                       total_sec = t_total),
                        divergences = divergences,
                        summary_main = summary_main,
                        summary_transformed = summary_tp,
                        min_ess_interest = min_ess_interest,
                        summary_generated_quantities = summary_gq,
                        stan_data = stan_data),
         file = out_rds_path)

all_sum <- dplyr::bind_rows(as.data.frame(x = summary_main, check.names = FALSE), as.data.frame(x = summary_tp, check.names = FALSE), as.data.frame(x = summary_gq, check.names = FALSE))

key_params <- c( "prev_A_overall",
                 "prev_B_overall",
                 "pi_00_overall",
                 "pi_10_overall",
                 "pi_01_overall",
                 "pi_11_overall",
                 "Pr_B_given_A_overall",
                 "Pr_A_given_B_overall",
                 "log_OR_comorbid_overall",
                 "OR_comorbid_overall",
                 "p_refA_pos_overall",
                 "p_refB_pos_overall",
                 "p_ref_both_pos_overall",
                 "Pr_diagnosed_B_given_diagnosed_A_overall",
                 "Pr_diagnosed_A_given_diagnosed_B_overall",
                 "mu_logit_A",
                 "mu_logit_B",
                 "sigma_logit_A",
                 "sigma_logit_B",
                 "log_OR")
key_df <- all_sum[all_sum$parameter %in% key_params,
                  c("parameter", "mean", "sd", "2.5%", "50%", "97.5%", "n_eff", "n_eff_tail", "n_eff_sd", "Rhat"),
                  drop = FALSE]

cutoff_cat <- stan_data$cutoff_category
se_sp_names <- character(length = 0L)
for (t_ord in seq_len(length.out = stan_data$n_ordinal_tests)) {
        k_thr <- cutoff_cat[t_ord] - 1L
        se_sp_names <- c( se_sp_names,
                          sprintf(fmt = "Se_without_the_other_condition_ord[%d,%d]", t_ord, k_thr),
                          sprintf(fmt = "Se_with_the_other_condition_ord[%d,%d]", t_ord, k_thr),
                          sprintf(fmt = "Sp_without_the_other_condition_ord[%d,%d]", t_ord, k_thr),
                          sprintf(fmt = "Sp_with_the_other_condition_ord[%d,%d]", t_ord, k_thr),
                          sprintf(fmt = "Se_overall_ord[%d,%d,%d]", stan_data$n_pops + 1L, t_ord, k_thr),
                          sprintf(fmt = "Sp_overall_ord[%d,%d,%d]", stan_data$n_pops + 1L, t_ord, k_thr))
}
se_sp_df <- all_sum[all_sum$parameter %in% se_sp_names,
                    c("parameter", "mean", "sd", "2.5%", "50%", "97.5%", "n_eff", "n_eff_tail", "n_eff_sd", "Rhat"),
                    drop = FALSE]

report_lines <- c( sprintf(fmt = "RUN: %s", run_tag),
                   sprintf(fmt = "TIME: total=%.2fs | init=%.2fs | sample=%.2fs | summary=%.2fs", t_total, t_init, t_samp, t_sum),
                   sprintf("Minimum ESS over clinical-band Se, Sp and the five prevalences: %.1f", min_ess_interest),
                   sprintf("Maximum R-hat for the same quantities: %.4f | total_divs=%d",
                           max_rhat_interest, total_divs),
                   "",
                   "KEY ESTIMANDS:",
                   utils::capture.output(print(x = key_df, row.names = FALSE)),
                   "",
                   "CLINICAL CUTOFF SE/SP:",
                   utils::capture.output(print(x = se_sp_df, row.names = FALSE)))
writeLines(text = report_lines, con = out_txt_path)
cat(paste(report_lines, collapse = "\n"), "\n")
cat(sprintf(fmt = "Saved RDS: %s\nSaved report: %s\n", out_rds_path, out_txt_path))
