#### -------------------------------------------------------------------------------------
#### R_run_APMS_CLC_locked_priors_BayesMVP.R
####
#### Fit any of the four APMS 2007 prior sets (with SW06 correlation bounds or free (-1, 1)
#### correlations, optional label constraint, and optional prior-only mode) using
#### BayesMVP Model_type = "CLC_MVOP" (manual-gradient C++ + skeleton parallel constrain).
####
#### Usage:
####   Rscript R_run_APMS_CLC_locked_priors_BayesMVP.R \
####       <prior_set_name> <corr_mode> <use_label_constraint> <prior_only> <output_dir> \
####       <n_chains_burnin> <n_chains_sampling> <n_burnin> <n_iter> <seed>
#### -------------------------------------------------------------------------------------

library(BayesMVP)
library(dplyr)
library(tibble)

source( file = "/home/enzocerullo/Documents/Work/PhD_work/Autism_BPD_paper/R_fn_build_locked_APMS_4_prior_sets.R")

#### -------------------------------------------------------------------------------------
#### Inverse tanh mapping from C_raw in (C_raw_lower, C_raw_upper) to C_unc
#### -------------------------------------------------------------------------------------
fn_cutpoint_raw_to_unc <- function( c_raw_val,
                                    c_raw_lower,
                                    c_raw_upper) {
        z_scaled <- 2.0 * (c_raw_val - c_raw_lower) / (c_raw_upper - c_raw_lower) - 1.0
        z_clamped <- pmin(pmax(z_scaled, -0.999), 0.999)
        return(atanh(x = z_clamped))
}

#### -------------------------------------------------------------------------------------
#### Build per-chain initial values matching CLC_MVOP_cpp_skeleton.stan parameters block
#### -------------------------------------------------------------------------------------
fn_build_CLC_MVOP_inits <- function( stan_data,
                                     n_chains_burnin,
                                     seed_value) {
        set.seed(seed = seed_value)
        n_obs <- as.integer(x = stan_data$N)
        n_tests <- as.integer(x = stan_data$n_tests)
        n_class <- 4L
        n_pops <- as.integer(x = stan_data$n_pops)
        n_prev_cov <- as.integer(x = stan_data$n_prevalence_covariates)
        n_ord <- as.integer(x = stan_data$n_ordinal_tests)
        n_thr_per_ord <- as.integer(x = stan_data$n_thr_per_ord_test)
        n_total_C <- sum(n_thr_per_ord)
        n_cov_total <- as.integer(x = sum(stan_data$n_covs_per_outcome))
        n_pairs <- as.integer(x = (n_tests * (n_tests - 1L)) / 2L)
        pool_corr <- as.integer(x = stan_data$pool_correlations_across_classes)

        n_corrs_total <- 0L
        for (class_index in seq_len(length.out = n_class)) {
                kvi_c <- stan_data$known_values_indicator_list[class_index, , ]
                n_corrs_total <- n_corrs_total + as.integer(x = sum(kvi_c[lower.tri(x = kvi_c)] == 0))
        }
        kvi_1 <- stan_data$known_values_indicator_list[1L, , ]
        n_corrs_global <- if (pool_corr == 1L) {
                as.integer(x = sum(kvi_1[lower.tri(x = kvi_1)] == 0))
        } else {
                0L
        }

        class_D_mat <- matrix( data = c(0L, 1L, 0L, 1L, 0L, 0L, 1L, 1L),
                               nrow = 4L,
                               ncol = 2L)
        test_cond_vec <- as.integer(x = stan_data$test_condition)

        c_unc_base_by_status <- lapply( X = c(0L, 1L),
                                        FUN = function(own_status) {
                                                c_raw_first <- if (own_status == 1L) -2.8 else -1.4
                                                c_unc_vec <- numeric(length = n_total_C)
                                                cursor_pos <- 1L
                                                for (ord_index in seq_len(length.out = n_ord)) {
                                                        n_thr_t <- n_thr_per_ord[ord_index]
                                                        c_unc_vec[cursor_pos] <- fn_cutpoint_raw_to_unc( c_raw_val = c_raw_first,
                                                                                                         c_raw_lower = stan_data$C_raw_lower,
                                                                                                         c_raw_upper = stan_data$C_raw_upper)
                                                        if (n_thr_t > 1L) {
                                                                step_val <- log(x = 3.8 / (n_thr_t - 1L))
                                                                step_unc <- fn_cutpoint_raw_to_unc( c_raw_val = max(stan_data$C_raw_lower + 0.5, min(stan_data$C_raw_upper - 0.5, step_val)),
                                                                                                    c_raw_lower = stan_data$C_raw_lower,
                                                                                                    c_raw_upper = stan_data$C_raw_upper)
                                                                c_unc_vec[(cursor_pos + 1L):(cursor_pos + n_thr_t - 1L)] <- step_unc
                                                        }
                                                        cursor_pos <- cursor_pos + n_thr_t
                                                }
                                                return(c_unc_vec)
                                        })

        init_list <- lapply( X = seq_len(length.out = n_chains_burnin),
                             FUN = function(chain_index) {
                                     c_unc_list <- lapply( X = seq_len(length.out = n_class),
                                                           FUN = function(class_index) {
                                                                   c_unc_class <- numeric(length = n_total_C)
                                                                   cursor_pos <- 1L
                                                                   for (ord_index in seq_len(length.out = n_ord)) {
                                                                           n_thr_t <- n_thr_per_ord[ord_index]
                                                                           own_status <- class_D_mat[class_index, test_cond_vec[ord_index]]
                                                                           idx_span <- cursor_pos:(cursor_pos + n_thr_t - 1L)
                                                                           c_unc_class[idx_span] <- c_unc_base_by_status[[own_status + 1L]][idx_span] +
                                                                                   stats::rnorm( n = n_thr_t,
                                                                                                 mean = 0.0,
                                                                                                 sd = 0.05)
                                                                           cursor_pos <- cursor_pos + n_thr_t
                                                                   }
                                                                   return(c_unc_class)
                                                           })
                                     chain_init <- list( u_raw = matrix( data = stats::rnorm( n = n_obs * n_tests,
                                                                                              mean = 0.0,
                                                                                              sd = 0.01),
                                                                         nrow = n_obs,
                                                                         ncol = n_tests),
                                                         Omega_unconstrained_vec = stats::rnorm( n = n_corrs_total,
                                                                                                 mean = 0.0,
                                                                                                 sd = 0.05),
                                                         Omega_global_unconstrained_vec = stats::rnorm( n = n_corrs_global,
                                                                                                        mean = 0.0,
                                                                                                        sd = 0.05),
                                                         lambda_class = if (pool_corr == 1L) {
                                                                 stats::runif( n = n_class,
                                                                               min = 0.15,
                                                                               max = 0.30)
                                                         } else {
                                                                 numeric(length = 0L)
                                                         },
                                                         beta_vec = stats::rnorm( n = n_cov_total,
                                                                                  mean = 0.0,
                                                                                  sd = 0.05),
                                                         beta_prevalence_A = stats::rnorm( n = n_prev_cov,
                                                                                           mean = 0.0,
                                                                                           sd = 0.05),
                                                         beta_prevalence_B = stats::rnorm( n = n_prev_cov,
                                                                                           mean = 0.0,
                                                                                           sd = 0.05),
                                                         z_logit_A = stats::rnorm( n = n_pops,
                                                                                   mean = 0.0,
                                                                                   sd = 0.05),
                                                         z_logit_B = stats::rnorm( n = n_pops,
                                                                                   mean = 0.0,
                                                                                   sd = 0.05),
                                                         mu_logit_A = stan_data$prior_mu_logit_A_mean + stats::rnorm( n = 1L,
                                                                                                                      mean = 0.0,
                                                                                                                      sd = 0.05),
                                                         mu_logit_B = stan_data$prior_mu_logit_B_mean + stats::rnorm( n = 1L,
                                                                                                                      mean = 0.0,
                                                                                                                      sd = 0.05),
                                                         sigma_logit_A = stats::runif( n = 1L,
                                                                                       min = 0.25,
                                                                                       max = 0.45),
                                                         sigma_logit_B = stats::runif( n = 1L,
                                                                                       min = 0.25,
                                                                                       max = 0.45),
                                                         log_OR = 1.50 + stats::rnorm( n = 1L,
                                                                                       mean = 0.0,
                                                                                       sd = 0.10),
                                                         C_unc_vec = c_unc_list)
                                     return(chain_init)
                             })
        return(init_list)
}

#### -------------------------------------------------------------------------------------
#### Main entry point
#### -------------------------------------------------------------------------------------
cli_args <- character(0)
if (!(length(x = cli_args) == 10L)) stop("length(x = cli_args) == 10L is not TRUE")

prior_set_name <- cli_args[1L]
corr_mode <- cli_args[2L]
use_label_constraint <- as.integer(x = cli_args[3L])
prior_only_flag <- as.integer(x = cli_args[4L])
output_dir <- cli_args[5L]
n_chains_burnin <- as.integer(x = cli_args[6L])
n_chains_sampling <- as.integer(x = cli_args[7L])
n_burnin <- as.integer(x = cli_args[8L])
n_iter <- as.integer(x = cli_args[9L])
seed_value <- as.integer(x = cli_args[10L])

if (!all(corr_mode %in% c("SW06_corr", "free_corr"))) stop("corr_mode %in% c(\"SW06_corr\", \"free_corr\") is not TRUE")
free_corr_flag <- identical(x = corr_mode, y = "free_corr")

dir.create( path = output_dir,
            recursive = TRUE,
            showWarnings = FALSE)

n_rows_kept <- if (prior_only_flag == 1L) 64L else NULL
n_std_rows_kept <- if (prior_only_flag == 1L) 64L else NULL

stan_data <- fn_build_locked_APMS_4_prior_set( prior_set_name = prior_set_name,
                                               free_corr = free_corr_flag,
                                               prior_only = prior_only_flag,
                                               n_rows_kept = n_rows_kept,
                                               n_standardisation_rows_kept = n_std_rows_kept,
                                               use_label_constraint = use_label_constraint)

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
                                   metric_pooled_window_resets = "stan_style",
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
                                   autodiff_fallback = TRUE,
                                   force_autodiff = FALSE,
                                   force_PartialLog = FALSE,
                                   force_autodiff_for_metric = FALSE,
                                   force_PartialLog_for_metric = FALSE,
                                   force_multi_attempts_for_metric = TRUE,
                                   Phi_type = "Phi",
                                   inv_Phi_type = "inv_Phi",
                                   nuisance_to_track = 0L,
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
                        summary_generated_quantities = summary_gq,
                        stan_data = stan_data),
         file = out_rds_path)

all_sum <- dplyr::bind_rows(as.data.frame(x = summary_main, check.names = FALSE), as.data.frame(x = summary_tp, check.names = FALSE), as.data.frame(x = summary_gq, check.names = FALSE))
active_rows <- is.finite(x = all_sum$sd) & (all_sum$sd > 0.0) & is.finite(x = all_sum$Rhat)
max_rhat_all <- if (any(active_rows)) max(all_sum$Rhat[active_rows]) else NA_real_
min_ess_all <- if (any(active_rows)) min(all_sum$n_eff[active_rows]) else NA_real_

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
key_df <- all_sum[all_sum$parameter %in% key_params, c("parameter", "mean", "sd", "2.5%", "50%", "97.5%", "n_eff", "Rhat"), drop = FALSE]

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
se_sp_df <- all_sum[all_sum$parameter %in% se_sp_names, c("parameter", "mean", "sd", "2.5%", "50%", "97.5%", "n_eff", "Rhat"), drop = FALSE]

report_lines <- c( sprintf(fmt = "RUN: %s", run_tag),
                   sprintf(fmt = "TIME: total=%.2fs | init=%.2fs | sample=%.2fs | summary=%.2fs", t_total, t_init, t_samp, t_sum),
                   sprintf(fmt = "DIAG: max_Rhat=%.4f | min_ESS=%.1f | total_divs=%d", max_rhat_all, min_ess_all, as.integer(x = sum(divergences$n_div))),
                   "",
                   "KEY ESTIMANDS:",
                   utils::capture.output(print(x = key_df, row.names = FALSE)),
                   "",
                   "CLINICAL CUTOFF SE/SP:",
                   utils::capture.output(print(x = se_sp_df, row.names = FALSE)))
writeLines(text = report_lines, con = out_txt_path)
cat(paste(report_lines, collapse = "\n"), "\n")
cat(sprintf(fmt = "Saved RDS: %s\nSaved report: %s\n", out_rds_path, out_txt_path))
