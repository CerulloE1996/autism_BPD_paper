#### -------------------------------------------------------------------------------------
#### R_fn_sim_CLC_v11_BayesMVP.R
####
#### Core simulator, equivalent-prior specification builder, BayesMVP CLC_MVOP fitter,
#### naive estimators (M1/M2), and Morris-White-Crowther MCSE status checker for the
#### four-class joint diagnostic accuracy simulation study (main prior set:
#### set1_weak_modern, matching MetaOrdDTA simulation study structure).
#### -------------------------------------------------------------------------------------

library(BayesMVP)
library(dplyr)
library(tibble)

source( file = file.path(getwd(), "R_fn_build_locked_APMS_4_prior_sets.R"))   ## (the working folder: the repository)

#### -------------------------------------------------------------------------------------
#### Inverse tanh mapping from C_raw in (C_raw_lower, C_raw_upper) to C_unc
#### -------------------------------------------------------------------------------------
fn_sim_cutpoint_raw_to_unc <- function( c_raw_val,
                                        c_raw_lower,
                                        c_raw_upper) {
        z_scaled <- 2.0 * (c_raw_val - c_raw_lower) / (c_raw_upper - c_raw_lower) - 1.0
        z_clamped <- pmin(pmax(z_scaled, -0.999), 0.999)
        return(atanh(x = z_clamped))
}

#### -------------------------------------------------------------------------------------
#### Simulate one replicate from a 4-class APMS-derived DGM arm
#### -------------------------------------------------------------------------------------
fn_simulate_4LC_v11_dataset <- function( dgm_params,
                                         arm_name,
                                         N_subjects,
                                         seed_value,
                                         ver_target_n,
                                         ver_floor,
                                         ver_power) {
        if (!all(arm_name %in% names(x = dgm_params$dgm_arms))) stop("arm_name %in% names(x = dgm_params$dgm_arms) is not TRUE")
        arm_obj <- dgm_params$dgm_arms[[arm_name]]
        C_arm <- arm_obj$C_true_4class
        Omega_list <- dgm_params$Omega_true_4class
        pi_true <- as.numeric(x = dgm_params$pi_true)
        n_tests <- as.integer(x = dgm_params$n_tests)
        n_class <- as.integer(x = dgm_params$n_class)
        n_cat <- as.integer(x = dgm_params$n_cat_per_ord_test)
        n_thr <- as.integer(x = dgm_params$n_thr_per_ord_test)

        set.seed(seed = seed_value)

        latent_class <- sample( x = seq_len(length.out = n_class),
                                size = N_subjects,
                                replace = TRUE,
                                prob = pi_true)

        y_full <- matrix( data = 0L,
                          nrow = N_subjects,
                          ncol = n_tests)
        colnames(x = y_full) <- c("R_A", "R_B", "Y_A", "Y_B")

        for (class_idx in seq_len(length.out = n_class)) {
                idx_c <- which(x = latent_class == class_idx)
                n_c <- length(x = idx_c)
                if (n_c == 0L) {
                        next
                }
                L_c <- t(x = chol(x = Omega_list[[class_idx]]))
                Z_std <- matrix( data = stats::rnorm( n = n_c * n_tests,
                                                      mean = 0.0,
                                                      sd = 1.0),
                                 nrow = n_c,
                                 ncol = n_tests)
                Z_lat <- Z_std %*% t(x = L_c)
                for (test_idx in seq_len(length.out = n_tests)) {
                        cuts_ct <- C_arm[[class_idx]][[test_idx]]
                        y_full[idx_c, test_idx] <- as.integer( x = 1L + findInterval( x = Z_lat[, test_idx],
                                                                                      vec = cuts_ct))
                }
        }

        ## Two-phase partial verification depending only on phase-1 screens (Y_A, Y_B)
        s_A <- (y_full[, 3L] - 1.0) / (n_cat[3L] - 1.0)
        s_B <- (y_full[, 4L] - 1.0) / (n_cat[4L] - 1.0)
        s_max <- pmax(s_A, s_B)
        raw_score <- s_max^ver_power
        fn_prob_ver <- function(scale_k) {
                return(pmin(1.0, ver_floor + scale_k * raw_score))
        }
        target_frac <- min(0.95, max(ver_floor + 0.01, ver_target_n / N_subjects))
        opt_scale <- stats::uniroot( f = function(scale_k) {
                                             return(mean(fn_prob_ver(scale_k = scale_k)) - target_frac)
                                     },
                                     interval = c(0.0, 200.0),
                                     extendInt = "yes")$root
        p_ver <- fn_prob_ver(scale_k = opt_scale)
        ver_vec <- stats::rbinom( n = N_subjects,
                                  size = 1L,
                                  prob = p_ver)

        ## Exact analytical ordinal Se / Sp under the arm truth
        Se_true_ord <- vector(mode = "list", length = n_tests)
        Sp_true_ord <- vector(mode = "list", length = n_tests)
        for (test_idx in seq_len(length.out = n_tests)) {
                cond_t <- dgm_params$test_condition[test_idx]
                c_own <- if (cond_t == 1L) 2L else 3L
                Se_true_ord[[test_idx]] <- 1.0 - stats::pnorm(q = C_arm[[c_own]][[test_idx]])
                Sp_true_ord[[test_idx]] <- stats::pnorm(q = C_arm[[1L]][[test_idx]])
        }

        return( list( arm_name = arm_name,
                      N = N_subjects,
                      seed = seed_value,
                      latent_class = latent_class,
                      y_full = y_full,
                      ver = ver_vec,
                      DGM_info = list( n_tests = n_tests,
                                       n_class = n_class,
                                       n_cat_per_ord_test = n_cat,
                                       n_thr_per_ord_test = n_thr,
                                       ref_thr_cat = dgm_params$ref_thr_cat,
                                       scr_thr_cat = dgm_params$scr_thr_cat,
                                       class_D = dgm_params$class_D,
                                       test_condition = dgm_params$test_condition,
                                       true_prev_A = dgm_params$true_prev_A,
                                       true_prev_B = dgm_params$true_prev_B,
                                       true_pi_11 = dgm_params$true_pi_11,
                                       true_Pr_B_given_A = dgm_params$true_Pr_B_given_A,
                                       true_log_OR = dgm_params$true_log_OR,
                                       pi_true = dgm_params$pi_true,
                                       Se_true_ordinal = Se_true_ord,
                                       Sp_true_ordinal = Sp_true_ord)))
}

#### -------------------------------------------------------------------------------------
#### Naive arithmetic estimators (M1 composite Rogan-Gladen, M2 independence Rogan-Gladen)
#### -------------------------------------------------------------------------------------
fn_eval_naive_M1_M2 <- function( sim_data,
                                 thr_A_grid,
                                 thr_B_grid,
                                 clinical_thr_A,
                                 clinical_thr_B) {
        y_mat <- sim_data$y_full
        ver <- sim_data$ver
        ref_thr <- sim_data$DGM_info$ref_thr_cat
        idx_ver <- which(x = ver == 1L)

        ref_A_pos <- as.integer(x = y_mat[idx_ver, 1L] >= ref_thr[1L])
        ref_B_pos <- as.integer(x = y_mat[idx_ver, 2L] >= ref_thr[2L])

        out_rows <- list()
        for (k_A in thr_A_grid) {
                scr_A_all <- as.integer(x = y_mat[, 3L] >= (k_A + 1L))
                scr_A_ver <- scr_A_all[idx_ver]
                Se_A <- if (sum(ref_A_pos == 1L) > 0L) mean(scr_A_ver[ref_A_pos == 1L]) else 0.5
                Sp_A <- if (sum(ref_A_pos == 0L) > 0L) mean(1L - scr_A_ver[ref_A_pos == 0L]) else 0.5
                p_scr_A <- mean(scr_A_all)
                denom_A <- Se_A + Sp_A - 1.0
                pi_A_rg <- if (abs(x = denom_A) > 1e-4) (p_scr_A + Sp_A - 1.0) / denom_A else p_scr_A
                pi_A_rg <- min(1.0, max(0.0, pi_A_rg))

                for (k_B in thr_B_grid) {
                        scr_B_all <- as.integer(x = y_mat[, 4L] >= (k_B + 1L))
                        scr_B_ver <- scr_B_all[idx_ver]
                        Se_B <- if (sum(ref_B_pos == 1L) > 0L) mean(scr_B_ver[ref_B_pos == 1L]) else 0.5
                        Sp_B <- if (sum(ref_B_pos == 0L) > 0L) mean(1L - scr_B_ver[ref_B_pos == 0L]) else 0.5
                        p_scr_B <- mean(scr_B_all)
                        denom_B <- Se_B + Sp_B - 1.0
                        pi_B_rg <- if (abs(x = denom_B) > 1e-4) (p_scr_B + Sp_B - 1.0) / denom_B else p_scr_B
                        pi_B_rg <- min(1.0, max(0.0, pi_B_rg))

                        p_both <- mean(scr_A_all == 1L & scr_B_all == 1L)
                        Se_AB <- Se_A * Se_B
                        Fpr_AB <- (1.0 - Sp_A) * (1.0 - Sp_B)
                        denom_AB <- Se_AB - Fpr_AB
                        pi_11_M1 <- if (abs(x = denom_AB) > 1e-4) (p_both - Fpr_AB) / denom_AB else p_both
                        pi_11_M1 <- min(1.0, max(0.0, pi_11_M1))
                        pi_11_M2 <- pi_A_rg * pi_B_rg
                        is_clin <- (k_A == clinical_thr_A) && (k_B == clinical_thr_B)

                        out_rows[[length(x = out_rows) + 1L]] <- tibble::tibble( model = c("M1_naive_composite", "M2_naive_independence"),
                                                                                 thr_A = c(k_A, k_A),
                                                                                 thr_B = c(k_B, k_B),
                                                                                 clinical_cell = c(is_clin, is_clin),
                                                                                 pi_11_mean = c(pi_11_M1, pi_11_M2),
                                                                                 pi_11_true = c(sim_data$DGM_info$true_pi_11, sim_data$DGM_info$true_pi_11),
                                                                                 pi_11_bias = c(pi_11_M1, pi_11_M2) - sim_data$DGM_info$true_pi_11)
                }
        }
        return(dplyr::bind_rows(out_rows))
}

#### -------------------------------------------------------------------------------------
#### Build strictly equivalent BayesMVP CLC_MVOP Stan-data spec for M3..M8 using the
#### locked main prior set (set1_weak_modern: Weakly-informative + Modern ASD)
#### -------------------------------------------------------------------------------------
fn_build_sim_4LC_model_spec <- function( sim_data,
                                         model_config,
                                         prior_only_flag) {
        dgm <- sim_data$DGM_info
        N <- as.integer(x = sim_data$N)
        n_tests <- 4L
        n_class <- 4L
        n_pops <- 1L
        ref_thr <- dgm$ref_thr_cat

        refs_binary <- model_config %in% c("M3_perfect_bin_CI", "M4_perfect_bin_dep", "M5_imperfect_bin_CI", "M6_imperfect_bin_dep")
        is_perfect_ref <- if (model_config %in% c("M3_perfect_bin_CI", "M4_perfect_bin_dep")) {
                c(1L, 1L, 0L, 0L)
        } else {
                c(0L, 0L, 0L, 0L)
        }

        y_raw <- sim_data$y_full
        if (refs_binary) {
                n_binary_tests <- 2L
                n_ordinal_tests <- 2L
                y_use <- cbind(as.integer(x = y_raw[, 1L] >= ref_thr[1L]), as.integer(x = y_raw[, 2L] >= ref_thr[2L]), y_raw[, 3L], y_raw[, 4L])
                n_cat_ord <- as.integer(x = dgm$n_cat_per_ord_test[3L:4L])
                ord_test_indices <- c(3L, 4L)
        } else {
                n_binary_tests <- 0L
                n_ordinal_tests <- 4L
                y_use <- y_raw
                n_cat_ord <- as.integer(x = dgm$n_cat_per_ord_test)
                ord_test_indices <- c(1L, 2L, 3L, 4L)
        }
        n_thr_ord <- n_cat_ord - 1L
        y_use[sim_data$ver == 0L, 1L:2L] <- -1L
        storage.mode(x = y_use) <- "integer"

        ## Locked main prior set: set1_weak_modern (Autism [4%, 8%], BPD [0.75%, 3%], Pr(B|A) [1%, 35%])
        prev_A_pr <- list(mean = -2.810, sd = 0.188)
        prev_B_pr <- list(mean = -4.181, sd = 0.360)
        pr_BA_pr <- list(mean = -2.607, sd = 1.014)

        ## Exact locked clinical Se / Sp probit priors for set1_weak_modern at the 4 clinical cutoffs
        ## Order: 1 = ADOS (thr 7), 2 = SCID-BPD (thr 5), 3 = AQ-20 (thr 10), 4 = BPD-scr (thr 5)
        se_priors_4 <- list(list(mean = 0.8852575, sd = 0.3875562), list(mean = 0.8677563, sd = 0.2511392), list(mean = 0.5559905, sd = 0.3522916), list(mean = 0.8184435, sd = 0.3512504))
        sp_priors_4 <- list(list(mean = 1.928690, sd = 0.3301790), list(mean = 2.525098, sd = 0.2883391), list(mean = 1.101267, sd = 0.3591968), list(mean = 1.102939, sd = 0.3639409))
        cross_sp_extra_sd <- 1.00
        cross_se_extra_sd <- 0.75
        clin_cutoff_4 <- c(as.integer(x = dgm$ref_thr_cat - 1L), as.integer(x = dgm$scr_thr_cat - 1L))

        class_D <- dgm$class_D
        test_condition <- dgm$test_condition

        ## Intercept-only design (n_covariates_max = 1)
        X_arr <- array(data = 1.0, dim = c(n_class, n_tests, N, 1L))
        n_covs_mat <- matrix( data = 1L,
                              nrow = n_class,
                              ncol = n_tests)
        baseline_case <- array(data = 1.0, dim = c(n_class, n_tests, 1L))

        prior_beta_mean <- array(data = 0.0, dim = c(n_class, 1L, n_tests))
        prior_beta_sd <- array(data = 0.25, dim = c(n_class, 1L, n_tests))
        ## Exact equivalent probit Se / Sp priors on binary references (M5, M6), including cross-condition SDs
        if (refs_binary) {
                for (class_idx in seq_len(length.out = n_class)) {
                        for (t_bin in c(1L, 2L)) {
                                if (is_perfect_ref[t_bin] == 0L) {
                                        own_st <- class_D[class_idx, test_condition[t_bin]]
                                        other_st <- class_D[class_idx, 3L - test_condition[t_bin]]
                                        if (own_st == 1L) {
                                                prior_beta_mean[class_idx, 1L, t_bin] <- se_priors_4[[t_bin]]$mean
                                                prior_beta_sd[class_idx, 1L, t_bin] <- if (other_st == 1L) {
                                                        sqrt(x = se_priors_4[[t_bin]]$sd^2 + cross_se_extra_sd^2)
                                                } else {
                                                        se_priors_4[[t_bin]]$sd
                                                }
                                        } else {
                                                prior_beta_mean[class_idx, 1L, t_bin] <- -sp_priors_4[[t_bin]]$mean
                                                prior_beta_sd[class_idx, 1L, t_bin] <- if (other_st == 1L) {
                                                        sqrt(x = sp_priors_4[[t_bin]]$sd^2 + cross_sp_extra_sd^2)
                                                } else {
                                                        sp_priors_4[[t_bin]]$sd
                                                }
                                        }
                                }
                        }
                }
        }

        prior_dirichlet_alpha <- array(data = 1.0, dim = c(n_class, max(n_cat_ord), n_ordinal_tests))
        n_chosen_cutoffs <- matrix( data = 1L,
                                    nrow = n_class,
                                    ncol = n_ordinal_tests)
        chosen_cutoffs <- array(data = 1L, dim = c(n_class, n_ordinal_tests, 1L))
        prior_Se_Sp_link_mean_SD <- array(data = 0.0, dim = c(n_class, n_ordinal_tests, 1L, 2L))
        prior_Se_Sp_dirichlet_A <- array(data = 1.0, dim = c(n_class, n_ordinal_tests, 2L))
        prior_Se_Sp_beta <- array(data = 2.0, dim = c(n_class, n_ordinal_tests, 1L, 2L))

        for (ord_slot in seq_len(length.out = n_ordinal_tests)) {
                t_full <- ord_test_indices[ord_slot]
                for (class_idx in seq_len(length.out = n_class)) {
                        own_st <- class_D[class_idx, test_condition[t_full]]
                        other_st <- class_D[class_idx, 3L - test_condition[t_full]]
                        chosen_cutoffs[class_idx, ord_slot, 1L] <- clin_cutoff_4[t_full]
                        if (own_st == 1L) {
                                pr_cur <- se_priors_4[[t_full]]
                                sd_use <- if (other_st == 1L) {
                                        sqrt(x = pr_cur$sd^2 + cross_se_extra_sd^2)
                                } else {
                                        pr_cur$sd
                                }
                        } else {
                                pr_cur <- sp_priors_4[[t_full]]
                                sd_use <- if (other_st == 1L) {
                                        sqrt(x = pr_cur$sd^2 + cross_sp_extra_sd^2)
                                } else {
                                        pr_cur$sd
                                }
                        }
                        prior_Se_Sp_link_mean_SD[class_idx, ord_slot, 1L, 1L] <- pr_cur$mean
                        prior_Se_Sp_link_mean_SD[class_idx, ord_slot, 1L, 2L] <- sd_use
                }
        }

        ## Correlation structure across M3..M8
        kvi_2d <- matrix( data = 0L,
                          nrow = n_tests,
                          ncol = n_tests)
        kv_2d <- matrix( data = 0.0,
                         nrow = n_tests,
                         ncol = n_tests)
        for (row_i in 2L:n_tests) {
                for (col_j in 1L:(row_i - 1L)) {
                        kvi_2d[row_i, col_j] <- 1L
                }
        }
        if (identical(x = model_config, y = "M4_perfect_bin_dep")) {
                kvi_2d[4L, 3L] <- 0L
        } else if (model_config %in% c("M6_imperfect_bin_dep", "M8_imperfect_ord_dep")) {
                for (row_i in 2L:n_tests) {
                        for (col_j in 1L:(row_i - 1L)) {
                                kvi_2d[row_i, col_j] <- 0L
                        }
                }
        }

        has_free_corrs <- any(kvi_2d[lower.tri(x = kvi_2d)] == 0L)
        known_values_list <- array(data = 0.0, dim = c(n_class, n_tests, n_tests))
        known_values_indicator_list <- array(data = 0L, dim = c(n_class, n_tests, n_tests))
        lb_corr <- array(data = -1.0, dim = c(n_class, n_tests, n_tests))
        ub_corr <- array(data = 1.0, dim = c(n_class, n_tests, n_tests))
        ## Locked SW06 correlation bounds matching set1_weak_modern
        lb_2d <- matrix( data = -1.0,
                         nrow = n_tests,
                         ncol = n_tests)
        ub_2d <- matrix( data = 1.0,
                         nrow = n_tests,
                         ncol = n_tests)
        lb_2d[3L, 1L] <- -0.25
        ub_2d[3L, 1L] <- 1.00
        lb_2d[4L, 2L] <- -0.25
        ub_2d[4L, 2L] <- 1.00
        lb_2d[2L, 1L] <- -0.50
        ub_2d[2L, 1L] <- 1.00
        lb_2d[4L, 3L] <- -0.50
        ub_2d[4L, 3L] <- 1.00
        lb_2d[4L, 1L] <- -0.50
        ub_2d[4L, 1L] <- 0.50
        lb_2d[3L, 2L] <- -0.50
        ub_2d[3L, 2L] <- 0.50
        for (row_i in seq_len(length.out = n_tests)) {
                for (col_j in row_i:n_tests) {
                        lb_2d[row_i, col_j] <- lb_2d[col_j, row_i]
                        ub_2d[row_i, col_j] <- ub_2d[col_j, row_i]
                }
                lb_2d[row_i, row_i] <- 1.0
                ub_2d[row_i, row_i] <- 1.0
        }
        for (class_idx in seq_len(length.out = n_class)) {
                known_values_list[class_idx, , ] <- kv_2d
                known_values_indicator_list[class_idx, , ] <- kvi_2d
                lb_corr[class_idx, , ] <- lb_2d
                ub_corr[class_idx, , ] <- ub_2d
        }

        stan_data <- list( N = N,
                           n_tests = n_tests,
                           n_class = n_class,
                           n_binary_tests = n_binary_tests,
                           n_ordinal_tests = n_ordinal_tests,
                           n_cat_per_ord_test = n_cat_ord,
                           n_thr_per_ord_test = n_thr_ord,
                           y = y_use,
                           n_pops = n_pops,
                           pop = rep(x = 1L, times = N),
                           pop_weight = array(data = 1.0, dim = 1L),
                           class_D = class_D,
                           test_condition = test_condition,
                           is_perfect_ref = is_perfect_ref,
                           perfect_ref_M = 8.0,
                           n_covariates_max = 1L,
                           X = X_arr,
                           n_covs_per_outcome = n_covs_mat,
                           n_prevalence_covariates = 0L,
                           X_prevalence = matrix( data = 0.0,
                                                  nrow = N,
                                                  ncol = 0L),
                           prior_beta_prevalence_A_mean = numeric(length = 0L),
                           prior_beta_prevalence_A_sd = numeric(length = 0L),
                           prior_beta_prevalence_B_mean = numeric(length = 0L),
                           prior_beta_prevalence_B_sd = numeric(length = 0L),
                           corr_force_positive = 0L,
                           pool_correlations_across_classes = if (has_free_corrs) 1L else 0L,
                           prior_LKJ_global = 2.0,
                           prior_LKJ_departure = 10.0,
                           prior_lambda_shape_a = 1.0,
                           prior_lambda_shape_b = 4.0,
                           known_values_list = known_values_list,
                           known_values_indicator_list = known_values_indicator_list,
                           lb_corr = lb_corr,
                           ub_corr = ub_corr,
                           prior_LKJ = matrix( data = 2.0,
                                               nrow = n_class,
                                               ncol = 1L),
                           overflow_threshold = 7.5,
                           underflow_threshold = -7.5,
                           C_raw_lower = -10.0,
                           C_raw_upper = 10.0,
                           prior_only = as.integer(x = prior_only_flag),
                           prior_beta_mean = prior_beta_mean,
                           prior_beta_sd = prior_beta_sd,
                           prior_dirichlet_alpha = prior_dirichlet_alpha,
                           use_pop_prev_prior = 1L,
                           prior_mu_logit_A_mean = prev_A_pr$mean,
                           prior_mu_logit_A_sd = prev_A_pr$sd,
                           prior_mu_logit_B_mean = prev_B_pr$mean,
                           prior_mu_logit_B_sd = prev_B_pr$sd,
                           prior_sigma_logit_A_sd = 0.05,
                           prior_sigma_logit_B_sd = 0.05,
                           prior_logit_prob_B_given_A_mean = pr_BA_pr$mean,
                           prior_logit_prob_B_given_A_sd = pr_BA_pr$sd,
                           baseline_case = baseline_case,
                           use_Se_Sp_prior = 1L,
                           Se_Sp_prior_type = 4L,
                           n_chosen_cutoffs_max = 1L,
                           n_chosen_cutoffs = n_chosen_cutoffs,
                           chosen_cutoffs = chosen_cutoffs,
                           prior_Se_Sp_dirichlet_A = prior_Se_Sp_dirichlet_A,
                           prior_Se_Sp_beta = prior_Se_Sp_beta,
                           prior_Se_Sp_link_mean_SD = prior_Se_Sp_link_mean_SD,
                           use_pop_Se_Sp_prior = 0L,
                           n_standardisation = 1L,
                           standardisation_index = array(data = 1L, dim = 1L),
                           standardisation_weight = array(data = 1.0, dim = 1L),
                           use_label_constraint = 0L,
                           reference_test = c(1L, 2L),
                           cutoff_category = if (refs_binary) {
                                   c(2L, 2L, as.integer(x = dgm$scr_thr_cat))
                           } else {
                                   c(as.integer(x = dgm$ref_thr_cat), as.integer(x = dgm$scr_thr_cat))
                           })
        return(stan_data)
}

#### -------------------------------------------------------------------------------------
#### Build data-likelihood BayesMVP CLC_MVOP spec for simulation replicates
#### -------------------------------------------------------------------------------------
fn_build_sim_4LC_data_spec <- function( sim_data,
                                        model_config) {
        return( fn_build_sim_4LC_model_spec( sim_data = sim_data,
                                             model_config = model_config,
                                             prior_only_flag = 0L))
}

#### -------------------------------------------------------------------------------------
#### Morris, White & Crowther (2019) MCSE check matching MetaOrdDTA
#### -------------------------------------------------------------------------------------
fn_check_4LC_MCSE_status <- function( res_df,
                                      true_val,
                                      target_MCSE_RMSE_rel,
                                      target_MCSE_bias_rel,
                                      target_MCSE_coverage,
                                      min_runs_needed) {
        n_cur <- nrow(x = res_df)
        if (n_cur < min_runs_needed) {
                return( list( mcse_met = FALSE,
                              n = n_cur,
                              MCSE_bias_rel = NA_real_,
                              MCSE_RMSE_rel = NA_real_,
                              MCSE_coverage = NA_real_,
                              min_sims_needed = min_runs_needed))
        }
        est_vec <- res_df$pi_11_mean
        err_vec <- est_vec - true_val
        mse_val <- mean(err_vec^2)
        mcse_bias <- stats::sd(x = est_vec) / sqrt(x = n_cur)
        mcse_rmse <- if (mse_val > 0.0) {
                sqrt(x = stats::var(x = err_vec^2) / (4.0 * n_cur * mse_val))
        } else {
                0.0
        }
        cov_hat <- mean(res_df$pi_11_cover)
        mcse_cov <- sqrt(x = cov_hat * (1.0 - cov_hat) / n_cur)

        met_flag <- (mcse_rmse / true_val <= target_MCSE_RMSE_rel) &&
                (mcse_bias / true_val <= target_MCSE_bias_rel) &&
                (mcse_cov <= target_MCSE_coverage)

        need_rmse <- ceiling(x = n_cur * (mcse_rmse / (target_MCSE_RMSE_rel * true_val))^2)
        need_bias <- ceiling(x = n_cur * (mcse_bias / (target_MCSE_bias_rel * true_val))^2)
        need_cov <- ceiling(x = cov_hat * (1.0 - cov_hat) / (target_MCSE_coverage^2))

        return( list( mcse_met = met_flag,
                      n = n_cur,
                      MCSE_bias_rel = mcse_bias / true_val,
                      MCSE_RMSE_rel = mcse_rmse / true_val,
                      MCSE_coverage = mcse_cov,
                      min_sims_needed = max(need_rmse, need_bias, need_cov, min_runs_needed)))
}
