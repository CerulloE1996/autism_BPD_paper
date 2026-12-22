#### -------------------------------------------------------------------------------------
#### R_run_APMS_CLC_prior_only_check.R
####
#### Prior-only APMS check with BayesMVP. Summaries for prevalence,
#### co-morbidity and test accuracy, including the clinical bands.
#### Source this file from the project directory with the named R list inputs_of_this_fit.
#### -------------------------------------------------------------------------------------

library(NicoStan)
library(BayesMVP)
library(dplyr)
library(tibble)

##
## ---- Inputs of the fit -------------------------------------------------------------------------------------------------------------
##
required_inputs <- c("config_name", "corr_mode", "output_dir", "n_burnin", "n_iter", "seed")
if (!exists("inputs_of_this_fit") || !is.list(inputs_of_this_fit) ||
    anyDuplicated(names(inputs_of_this_fit)) || !all(required_inputs %in% names(inputs_of_this_fit))) {
        stop("Supply inputs_of_this_fit with the named inputs: ", paste(required_inputs, collapse = ", "))
}
if (any(lengths(inputs_of_this_fit[required_inputs]) != 1L) ||
    anyNA(inputs_of_this_fit[required_inputs], recursive = TRUE)) {
        stop("Each named input must have one non-missing value.")
}
config_name <- as.character(inputs_of_this_fit[["config_name"]])
corr_mode <- as.character(inputs_of_this_fit[["corr_mode"]])
output_dir <- as.character(inputs_of_this_fit[["output_dir"]])
n_burnin <- as.integer(inputs_of_this_fit[["n_burnin"]])
n_iter <- as.integer(inputs_of_this_fit[["n_iter"]])
if (!is.finite(n_iter) || n_iter > 500L) stop("A prior-only fit uses at most 500 sampling iterations.")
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

fn_build_prior_only_inits <- function( stan_data,
                                       n_chains_burnin,
                                       seed_value) {

        set.seed(seed_value)
        n_tests       <- as.integer(stan_data$n_tests)
        n_class       <- 4L
        n_pops        <- as.integer(stan_data$n_pops)
        n_prev_cov    <- as.integer(stan_data$n_prevalence_covariates)
        n_ord         <- as.integer(stan_data$n_ordinal_tests)
        n_thr_per_ord <- as.integer(stan_data$n_thr_per_ord_test)
        n_total_C     <- sum(n_thr_per_ord)
        n_cov_total   <- as.integer(sum(stan_data$n_covs_per_outcome))
        pool_corr     <- as.integer(stan_data$pool_correlations_across_classes)

        n_corrs_total <- 0L
        for (class_index in seq_len(n_class)) {
                kvi_c         <- stan_data$known_values_indicator_list[class_index, , ]
                n_corrs_total <- n_corrs_total + as.integer(sum(kvi_c[lower.tri(kvi_c)] == 0))
        }
        kvi_1          <- stan_data$known_values_indicator_list[1L, , ]
        n_corrs_global <- if (pool_corr == 1L) as.integer(sum(kvi_1[lower.tri(kvi_1)] == 0)) else 0L

        class_D_mat <- matrix( c(0L, 1L, 0L, 1L, 0L, 0L, 1L, 1L),
                               nrow = 4L,
                               ncol = 2L)
        test_cond_vec <- as.integer(stan_data$test_condition)

        c_unc_base_by_status <- lapply( c(0L, 1L),
                                        function(own_status) {
                                                c_raw_first <- if (own_status == 1L) -2.8 else -1.4
                                                c_unc_vec   <- numeric(n_total_C)
                                                cursor_pos  <- 1L
                                                for (ord_index in seq_len(n_ord)) {
                                                        n_thr_t               <- n_thr_per_ord[ord_index]
                                                        c_unc_vec[cursor_pos] <- fn_cutpoint_raw_to_unc( c_raw_first,
                                                                                                         stan_data$C_raw_lower,
                                                                                                         stan_data$C_raw_upper)
                                                        if (n_thr_t > 1L) {
                                                                step_val   <- log(3.8 / (n_thr_t - 1L))
                                                                step_clamp <- max(stan_data$C_raw_lower + 0.5, min(stan_data$C_raw_upper - 0.5, step_val))
                                                                step_unc   <- fn_cutpoint_raw_to_unc( step_clamp,
                                                                                                      stan_data$C_raw_lower,
                                                                                                      stan_data$C_raw_upper)
                                                                c_unc_vec[(cursor_pos + 1L):(cursor_pos + n_thr_t - 1L)] <- step_unc
                                                        }
                                                        cursor_pos <- cursor_pos + n_thr_t
                                                }
                                                return(c_unc_vec)
                                        })

        init_list <- lapply( seq_len(n_chains_burnin),
                             function(chain_index) {
                                     c_unc_list <- lapply( seq_len(n_class),
                                                           function(class_index) {
                                                                   c_unc_class <- numeric(n_total_C)
                                                                   cursor_pos  <- 1L
                                                                   for (ord_index in seq_len(n_ord)) {
                                                                           n_thr_t    <- n_thr_per_ord[ord_index]
                                                                           own_status <- class_D_mat[class_index, test_cond_vec[ord_index]]
                                                                           idx_span   <- cursor_pos:(cursor_pos + n_thr_t - 1L)
                                                                           c_unc_class[idx_span] <- c_unc_base_by_status[[own_status + 1L]][idx_span] + stats::rnorm(n_thr_t, 0.0, 0.05)
                                                                           cursor_pos <- cursor_pos + n_thr_t
                                                                   }
                                                                   return(c_unc_class)
                                                           })
                                     return(list( Omega_unconstrained_vec        = stats::rnorm(n_corrs_total, 0.0, 0.05),
                                                  Omega_global_unconstrained_vec = stats::rnorm(n_corrs_global, 0.0, 0.05),
                                                  lambda_class                   = if (pool_corr == 1L) rep(0.20, n_class) else numeric(0L),
                                                  beta_vec                       = stats::rnorm(n_cov_total, 0.0, 0.05),
                                                  beta_prevalence_A              = stats::rnorm(n_prev_cov, 0.0, 0.02),
                                                  beta_prevalence_B              = stats::rnorm(n_prev_cov, 0.0, 0.02),
                                                  mu_logit_A                     = as.numeric(stan_data$prior_mu_logit_A_mean) + stats::rnorm(1L, 0.0, 0.05),
                                                  sigma_logit_A                  = 0.50,
                                                  z_logit_A                      = stats::rnorm(n_pops, 0.0, 0.05),
                                                  mu_logit_B                     = as.numeric(stan_data$prior_mu_logit_B_mean) + stats::rnorm(1L, 0.0, 0.05),
                                                  sigma_logit_B                  = 0.50,
                                                  z_logit_B                      = stats::rnorm(n_pops, 0.0, 0.05),
                                                  log_OR                         = 1.2 + stats::rnorm(1L, 0.0, 0.05),
                                                  C_unc_vec                      = c_unc_list))
                             })
        return(init_list)

}

if (!all(corr_mode %in% c("SW06_corr", "free_corr"))) stop("corr_mode %in% c(\"SW06_corr\", \"free_corr\") is not TRUE")
free_corr_flag <- (corr_mode == "free_corr")

if (!dir.exists(output_dir) && !dir.create(output_dir)) stop("Could not create ", output_dir)
run_tag <- sprintf("prior_only_%s_%s", config_name, corr_mode)

t_script_start <- proc.time()[["elapsed"]]
stan_data <- fn_build_locked_APMS_4_prior_set( prior_set_name = config_name,
                                               free_corr = free_corr_flag,
                                               prior_only = 1L,
                                               n_rows_kept = 100L,
                                               n_standardisation_rows_kept = NULL,
                                               use_label_constraint = 0L,
                                               script_dir_use = script_dir_use,
                                               full_ASPD_strata = as.numeric(full_ASPD_strata),
                                               consent_on_prevalence = as.numeric(consent_on_prevalence))
cat(sprintf("[%s] built stan_data (N=%d, n_std=%d)\n",
            run_tag, stan_data$N, stan_data$n_standardisation))
flush.console()

vector_support <- BayesMVP:::detect_vectorization_support()
vect_type_use  <- if (grepl("AVX512", vector_support)) {
        "AVX512"
} else if (grepl("AVX2", vector_support)) {
        "AVX2"
} else {
        "Stan"
}

model_args_list <- fn_build_CLC_MVOP_model_args_from_stan_data( stan_data               = stan_data,
                                                                num_chunks              = 1L,
                                                                vect_type               = vect_type_use,
                                                                Phi_type                = "Phi",
                                                                inv_Phi_type            = "inv_Phi",
                                                                nuisance_transformation = "Phi")

n_chains_burnin   <- 4L
n_chains_sampling <- 8L

init_lists_per_chain <- fn_build_prior_only_inits( stan_data       = stan_data,
                                                   n_chains_burnin = n_chains_burnin,
                                                   seed_value      = seed_value)

t_start <- proc.time()[["elapsed"]]
model_obj <- BayesMVP::MVP_model$new( Model_type      = "CLC_MVOP",
                                      model_args_list = model_args_list,
                                      sample_nuisance = FALSE)
t_init <- proc.time()[["elapsed"]] - t_start
cat(sprintf("[%s] MVP_model$new() finished in %.2fs\n", run_tag, t_init))
flush.console()

n_adapt <- as.integer(n_burnin - round(n_burnin / 10.0))

t_samp_start <- proc.time()[["elapsed"]]
model_samples <- model_obj$sample( init_lists_per_chain                                       = init_lists_per_chain,
                                   seed                                                       = seed_value,
                                   stream                                                     = as.integer(Sys.getpid()),
                                   parallel_method                                            = "RcppParallel",
                                   n_chains_burnin                                            = n_chains_burnin,
                                   n_threads_WCP_burnin                                       = 1L,
                                   num_chunks_burnin                                          = 1L,
                                   n_chains_sampling                                          = n_chains_sampling,
                                   n_superchains                                              = 4L,
                                   n_threads_WCP_sampling                                     = 1L,
                                   num_chunks_sampling                                        = 1L,
                                   choose_num_chunks_and_n_threads_WCP_with_Paper_1_algorithm = FALSE,
                                   n_burnin                                                   = n_burnin,
                                   n_adapt                                                    = n_adapt,
                                   n_iter                                                     = n_iter,
                                   metric_pooled_window_resets                                = "none",
                                   sample_nuisance                                            = FALSE,
                                   nuisance_to_track                                          = "none",
                                   reorder_cols_MVP                                           = FALSE,
                                   debug                                                      = FALSE,
                                   store_log_lik_trace                                        = FALSE,
                                   run_in_fresh_R_process                                     = FALSE)
t_samp <- proc.time()[["elapsed"]] - t_samp_start

model_fit <- model_samples$summary( save_log_lik_trace  = FALSE,
                                    compute_nested_rhat = FALSE)
t_total <- proc.time()[["elapsed"]] - t_start

summary_main <- model_fit$get_summary_main()
summary_tp   <- model_fit$get_summary_transformed()
summary_gq   <- model_fit$get_summary_generated_quantities()
divergences  <- model_fit$get_divergences()

all_sum <- dplyr::bind_rows( as.data.frame(summary_main, check.names = FALSE),
                             as.data.frame(summary_tp,   check.names = FALSE),
                             as.data.frame(summary_gq,   check.names = FALSE))

key_params <- c( "prev_A_overall",
                 "prev_B_overall",
                 "pi_11_overall",
                 "Pr_B_given_A_overall",
                 "Pr_A_given_B_overall",
                 "OR_comorbid_overall",
                 "sigma_logit_A",
                 "sigma_logit_B",
                 "Se_without_the_other_condition_ord[1,7]",
                 "Se_without_the_other_condition_ord[1,10]",
                 "Sp_without_the_other_condition_ord[1,7]",
                 "Sp_without_the_other_condition_ord[1,10]",
                 "Se_without_the_other_condition_ord[2,3]",
                 "Se_without_the_other_condition_ord[2,5]",
                 "Sp_without_the_other_condition_ord[2,3]",
                 "Sp_without_the_other_condition_ord[2,5]",
                 "Se_without_the_other_condition_ord[3,10]",
                 "Se_without_the_other_condition_ord[3,14]",
                 "Sp_without_the_other_condition_ord[3,10]",
                 "Sp_without_the_other_condition_ord[3,14]",
                 "Se_without_the_other_condition_ord[4,5]",
                 "Se_without_the_other_condition_ord[4,7]",
                 "Sp_without_the_other_condition_ord[4,5]",
                 "Sp_without_the_other_condition_ord[4,7]")

key_df <- all_sum[all_sum$parameter %in% key_params,
                  c("parameter", "mean", "sd", "2.5%", "50%", "97.5%", "n_eff", "n_eff_tail", "n_eff_sd", "Rhat"),
                  drop = FALSE]

total_divs <- if (!is.null(divergences[["n_divs"]])) {
        as.integer(divergences[["n_divs"]])
} else {
        as.integer(sum(divergences$n_div))
}

out_txt <- file.path(output_dir, paste0(run_tag, "_prior_only_NicoStan_fit.txt"))
out_rds <- file.path(output_dir, paste0(run_tag, "_prior_only_NicoStan_fit.rds"))

min_ess_interest <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(as.data.frame(summary_gq))
saveRDS( list( run_tag     = run_tag,
               min_ess_interest = min_ess_interest,
               config_name = config_name,
               corr_mode   = corr_mode,
               total_sec   = t_total,
               sample_sec  = t_samp,
               total_divs  = total_divs,
               key_df      = key_df,
               summary_gq  = summary_gq,
               summary_tp  = summary_tp),
         file = out_rds)

report_lines <- c( sprintf("PRIOR-ONLY CHECK: %s | total=%.2fs | sample=%.2fs | divs=%d",
                           run_tag, t_total, t_samp, total_divs),
                   sprintf("Minimum ESS over clinical-band Se, Sp and the five prevalences: %.1f", min_ess_interest),
                   "Selected examples:",
                   utils::capture.output(print(key_df, row.names = FALSE)))
writeLines(report_lines, con = out_txt)
cat(paste(report_lines, collapse = "\n"), "\n")
