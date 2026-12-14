#### -------------------------------------------------------------------------------------
#### R_fn_build_CLC_MVOP_inits.R
####
#### The initial values of the CLC_MVOP fits (BayesMVP and the Stan models), moved here unchanged from
#### R_run_APMS_CLC_real_data_BayesMVP.R so that every runner uses the same function.
#### -------------------------------------------------------------------------------------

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
