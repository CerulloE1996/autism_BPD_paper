#### -------------------------------------------------------------------------------------
#### R_fn_simulate_CLC_MVOP_data.R
####
#### Simulate a dataset from the 4-class correlated latent class multivariate ordered
#### probit (CLC-MVOP) model for any two co-occurring conditions A and B, matching
#### CLC_MVOP_cpp_skeleton.stan directly:
####   - Subject-level 4-class probabilities from pop[i], X_prevalence[i, ],
####     mu_logit_A/B, sigma_logit_A/B, z_logit_A/B, beta_prevalence_A/B, and log_OR
####     (exact match to log_prevalence_by_subject in CLC_MVOP_cpp_skeleton.stan),
####   - Per-class, per-test covariate matrices X_list[[c]][[t]] and coefficients
####     beta_list[[c]][[t]] (allowing different covariate counts per class and test),
####   - Per-class correlation matrices Omega_list[[1..4]] (PD checked via chol),
####   - Per-class ordered cutpoints cutpoints_list[[1..4]][[1..T]],
####   - Per-reference-test two-phase verification (unverified outcomes coded as -1L).
####
#### Class ordering:
####   Class 1 (00): neither A nor B
####   Class 2 (10): A only
####   Class 3 (01): B only
####   Class 4 (11): both A and B
####
#### Every argument is required (no default arguments).
#### -------------------------------------------------------------------------------------

fn_four_class_probs_from_conditional <- function( prev_A,
                                                  prev_B,
                                                  Pr_B_given_A) {

        if (!is.numeric(prev_A)) stop("is.numeric(prev_A) is not TRUE")
        if (!(length(prev_A) == 1L)) stop("length(prev_A) == 1L is not TRUE")
        if (!all(prev_A > 0.0)) stop("prev_A > 0.0 is not TRUE")
        if (!all(prev_A < 1.0)) stop("prev_A < 1.0 is not TRUE")
        if (!is.numeric(prev_B)) stop("is.numeric(prev_B) is not TRUE")
        if (!(length(prev_B) == 1L)) stop("length(prev_B) == 1L is not TRUE")
        if (!all(prev_B > 0.0)) stop("prev_B > 0.0 is not TRUE")
        if (!all(prev_B < 1.0)) stop("prev_B < 1.0 is not TRUE")
        if (!is.numeric(Pr_B_given_A)) stop("is.numeric(Pr_B_given_A) is not TRUE")
        if (!(length(Pr_B_given_A) == 1L)) stop("length(Pr_B_given_A) == 1L is not TRUE")
        if (!all(Pr_B_given_A > 0.0)) stop("Pr_B_given_A > 0.0 is not TRUE")
        if (!all(Pr_B_given_A < 1.0)) stop("Pr_B_given_A < 1.0 is not TRUE")

        pi_11 <- prev_A * Pr_B_given_A
        pi_10 <- prev_A - pi_11
        pi_01 <- prev_B - pi_11
        pi_00 <- 1.0 - pi_10 - pi_01 - pi_11

        if (!all(pi_00 > 0.0)) stop("pi_00 > 0.0 is not TRUE")
        if (!all(pi_10 > 0.0)) stop("pi_10 > 0.0 is not TRUE")
        if (!all(pi_01 > 0.0)) stop("pi_01 > 0.0 is not TRUE")
        if (!all(pi_11 > 0.0)) stop("pi_11 > 0.0 is not TRUE")

        return(c(pi_00, pi_10, pi_01, pi_11))

}


fn_compute_subject_class_probs_CLC <- function( X_prevalence,
                                                pop,
                                                mu_logit_A,
                                                sigma_logit_A,
                                                z_logit_A,
                                                beta_prevalence_A,
                                                mu_logit_B,
                                                sigma_logit_B,
                                                z_logit_B,
                                                beta_prevalence_B,
                                                log_OR) {

        if (!is.matrix(X_prevalence)) stop("is.matrix(X_prevalence) is not TRUE")
        if (!is.numeric(pop)) stop("is.numeric(pop) is not TRUE")
        if (!(length(pop) == nrow(X_prevalence))) stop("length(pop) == nrow(X_prevalence) is not TRUE")
        if (!is.numeric(mu_logit_A)) stop("is.numeric(mu_logit_A) is not TRUE")
        if (!(length(mu_logit_A) == 1L)) stop("length(mu_logit_A) == 1L is not TRUE")
        if (!is.numeric(sigma_logit_A)) stop("is.numeric(sigma_logit_A) is not TRUE")
        if (!(length(sigma_logit_A) == 1L)) stop("length(sigma_logit_A) == 1L is not TRUE")
        if (!is.numeric(z_logit_A)) stop("is.numeric(z_logit_A) is not TRUE")
        if (!is.numeric(mu_logit_B)) stop("is.numeric(mu_logit_B) is not TRUE")
        if (!(length(mu_logit_B) == 1L)) stop("length(mu_logit_B) == 1L is not TRUE")
        if (!is.numeric(sigma_logit_B)) stop("is.numeric(sigma_logit_B) is not TRUE")
        if (!(length(sigma_logit_B) == 1L)) stop("length(sigma_logit_B) == 1L is not TRUE")
        if (!is.numeric(z_logit_B)) stop("is.numeric(z_logit_B) is not TRUE")
        if (!(length(z_logit_B) == length(z_logit_A))) stop("length(z_logit_B) == length(z_logit_A) is not TRUE")
        if (!is.numeric(log_OR)) stop("is.numeric(log_OR) is not TRUE")
        if (!(length(log_OR) == 1L)) stop("length(log_OR) == 1L is not TRUE")

        pop_int     <- as.integer(pop)
        intercept_A <- mu_logit_A + sigma_logit_A * as.numeric(z_logit_A)
        intercept_B <- mu_logit_B + sigma_logit_B * as.numeric(z_logit_B)

        eta_A <- intercept_A[pop_int]
        eta_B <- intercept_B[pop_int]
        if (ncol(X_prevalence) > 0L) {
                eta_A <- eta_A + as.numeric(X_prevalence %*% as.numeric(beta_prevalence_A))
                eta_B <- eta_B + as.numeric(X_prevalence %*% as.numeric(beta_prevalence_B))
        }
        eta_q <- eta_B + log_OR

        prob_A                       <- stats::plogis(eta_A)
        one_minus_prob_A             <- stats::plogis(-eta_A)
        prob_B_given_not_A           <- stats::plogis(eta_B)
        one_minus_prob_B_given_not_A <- stats::plogis(-eta_B)
        prob_B_given_A               <- stats::plogis(eta_q)
        one_minus_prob_B_given_A     <- stats::plogis(-eta_q)

        prob_mat <- cbind(one_minus_prob_A * one_minus_prob_B_given_not_A, prob_A * one_minus_prob_B_given_A, one_minus_prob_A * prob_B_given_not_A, prob_A * prob_B_given_A)
        prob_mat <- prob_mat / rowSums(prob_mat)

        return(prob_mat)

}


fn_extract_CLC_DGM_from_saved_fit <- function( fit_rds_path,
                                               stat_col,
                                               n_tests,
                                               n_cat_per_test,
                                               n_covariates_max,
                                               n_pops,
                                               n_prevalence_covariates) {

        if (!is.character(fit_rds_path)) stop("is.character(fit_rds_path) is not TRUE")
        if (!(length(fit_rds_path) == 1L)) stop("length(fit_rds_path) == 1L is not TRUE")
        if (!all(file.exists(fit_rds_path))) stop("file.exists(fit_rds_path) is not TRUE")
        if (!is.character(stat_col)) stop("is.character(stat_col) is not TRUE")
        if (!(length(stat_col) == 1L)) stop("length(stat_col) == 1L is not TRUE")
        if (!is.numeric(n_tests)) stop("is.numeric(n_tests) is not TRUE")
        if (!(length(n_tests) == 1L)) stop("length(n_tests) == 1L is not TRUE")
        if (!is.numeric(n_cat_per_test)) stop("is.numeric(n_cat_per_test) is not TRUE")
        if (!all(length(n_cat_per_test) == as.integer(n_tests))) stop("length(n_cat_per_test) == as.integer(n_tests) is not TRUE")
        if (!is.numeric(n_covariates_max)) stop("is.numeric(n_covariates_max) is not TRUE")
        if (!(length(n_covariates_max) == 1L)) stop("length(n_covariates_max) == 1L is not TRUE")
        if (!is.numeric(n_pops)) stop("is.numeric(n_pops) is not TRUE")
        if (!(length(n_pops) == 1L)) stop("length(n_pops) == 1L is not TRUE")
        if (!is.numeric(n_prevalence_covariates)) stop("is.numeric(n_prevalence_covariates) is not TRUE")
        if (!(length(n_prevalence_covariates) == 1L)) stop("length(n_prevalence_covariates) == 1L is not TRUE")

        fit_obj        <- readRDS(fit_rds_path)
        n_class        <- 4L
        n_tests_int    <- as.integer(n_tests)
        n_cat_int      <- as.integer(n_cat_per_test)
        n_cov_int      <- as.integer(n_covariates_max)
        n_pops_int     <- as.integer(n_pops)
        n_prev_cov_int <- as.integer(n_prevalence_covariates)

        cols_keep <- unique(c("parameter", stat_col, "mean"))
        sum_tbl   <- rbind(fit_obj$summary_main[, cols_keep, drop = FALSE], fit_obj$summary_transformed[, cols_keep, drop = FALSE], fit_obj$summary_generated_quantities[, cols_keep, drop = FALSE])

        param_lookup <- as.numeric(sum_tbl[[stat_col]])
        names(param_lookup) <- as.character(sum_tbl$parameter)
        mean_lookup <- as.numeric(sum_tbl[["mean"]])
        names(mean_lookup) <- as.character(sum_tbl$parameter)

        fn_get_scalar <- function( param_name,
                                   lookup_vec) {

                if (!all(param_name %in% names(lookup_vec))) stop("param_name %in% names(lookup_vec) is not TRUE")
                val <- unname(lookup_vec[[param_name]])
                if (!all(is.finite(val))) stop("is.finite(val) is not TRUE")
                return(val)

        }

        fn_get_vec <- function( param_prefix,
                                len_vec,
                                lookup_vec) {

                if (len_vec == 0L) {
                        return(numeric(0L))
                }
                out_vec <- numeric(len_vec)
                for (idx in seq_len(len_vec)) {
                        param_name   <- sprintf("%s[%d]", param_prefix, idx)
                        out_vec[idx] <- fn_get_scalar(param_name, lookup_vec)
                }
                return(out_vec)

        }

        mu_logit_A        <- fn_get_scalar("mu_logit_A", param_lookup)
        sigma_logit_A     <- fn_get_scalar("sigma_logit_A", param_lookup)
        z_logit_A         <- fn_get_vec("z_logit_A", n_pops_int, param_lookup)
        beta_prevalence_A <- fn_get_vec("beta_prevalence_A", n_prev_cov_int, param_lookup)
        mu_logit_B        <- fn_get_scalar("mu_logit_B", param_lookup)
        sigma_logit_B     <- fn_get_scalar("sigma_logit_B", param_lookup)
        z_logit_B         <- fn_get_vec("z_logit_B", n_pops_int, param_lookup)
        beta_prevalence_B <- fn_get_vec("beta_prevalence_B", n_prev_cov_int, param_lookup)
        log_OR            <- fn_get_scalar("log_OR", param_lookup)

        prev_A_overall       <- fn_get_scalar("prev_A_overall", param_lookup)
        prev_B_overall       <- fn_get_scalar("prev_B_overall", param_lookup)
        Pr_B_given_A_overall <- fn_get_scalar("Pr_B_given_A_overall", param_lookup)

        beta_list      <- vector("list", n_class)
        Omega_list     <- vector("list", n_class)
        cutpoints_list <- vector("list", n_class)

        for (class_index in seq_len(n_class)) {
                beta_c <- vector("list", n_tests_int)
                for (test_index in seq_len(n_tests_int)) {
                        beta_ct <- numeric(n_cov_int)
                        for (cov_index in seq_len(n_cov_int)) {
                                nm_b <- sprintf("beta[%d,%d,%d]", class_index, test_index, cov_index)
                                if (nm_b %in% names(param_lookup)) {
                                        beta_ct[cov_index] <- unname(param_lookup[[nm_b]])
                                }
                        }
                        beta_c[[test_index]] <- beta_ct
                }
                beta_list[[class_index]] <- beta_c

                #### Use posterior mean for Omega_orig (mean of PD correlation matrices stays PD)
                omega_c <- diag(n_tests_int)
                for (row_index in seq_len(n_tests_int)) {
                        for (col_index in seq_len(n_tests_int)) {
                                nm_o <- sprintf("Omega_orig[%d,%d,%d]", class_index, row_index, col_index)
                                if (nm_o %in% names(mean_lookup)) {
                                        omega_c[row_index, col_index] <- unname(mean_lookup[[nm_o]])
                                }
                        }
                }
                omega_c       <- 0.5 * (omega_c + t(omega_c))
                diag(omega_c) <- 1.0
                Omega_list[[class_index]] <- omega_c

                cuts_c     <- vector("list", n_tests_int)
                cursor_pos <- 0L
                for (test_index in seq_len(n_tests_int)) {
                        if (n_cat_int[test_index] == 2L) {
                                cuts_c[[test_index]] <- 0.0
                        } else {
                                n_thr_t <- n_cat_int[test_index] - 1L
                                cut_vec <- numeric(n_thr_t)
                                for (thr_index in seq_len(n_thr_t)) {
                                        cursor_pos         <- cursor_pos + 1L
                                        nm_c               <- sprintf("C_vec_orig[%d,%d]", class_index, cursor_pos)
                                        cut_vec[thr_index] <- fn_get_scalar(nm_c, param_lookup)
                                }
                                if (!all(diff(cut_vec) > 0.0)) stop("all(diff(cut_vec) > 0.0) is not TRUE")
                                cuts_c[[test_index]] <- cut_vec
                        }
                }
                cutpoints_list[[class_index]] <- cuts_c
        }

        return( list( mu_logit_A           = mu_logit_A,
                      sigma_logit_A        = sigma_logit_A,
                      z_logit_A            = z_logit_A,
                      beta_prevalence_A    = beta_prevalence_A,
                      mu_logit_B           = mu_logit_B,
                      sigma_logit_B        = sigma_logit_B,
                      z_logit_B            = z_logit_B,
                      beta_prevalence_B    = beta_prevalence_B,
                      log_OR               = log_OR,
                      prev_A_overall       = prev_A_overall,
                      prev_B_overall       = prev_B_overall,
                      Pr_B_given_A_overall = Pr_B_given_A_overall,
                      beta_list            = beta_list,
                      Omega_list           = Omega_list,
                      cutpoints_list       = cutpoints_list))

}


#### -------------------------------------------------------------------------------------
#### The DGM calibrated to the posterior medians of the fit's own estimands. The covariate effects, cross-loadings and
#### correlations stay at their posterior medians (Omega at its mean); only three intercepts and the cutpoints move:
####   - mu_logit_A (autism), mu_logit_B (BPD without autism) and log_OR (BPD with autism), so that prev_A_overall,
####     prev_B_overall and pi_11_overall equal their posterior medians;
####   - all the cutpoints of every class and test, so that every class-specific Pr(positive) at every threshold equals
####     the posterior median of its Se or Sp,
#### each worked out exactly as the skeleton's generated quantities work it out: weighted means over the standardisation
#### rows, a row's weight being its standardisation weight (times its probability of the class, for Pr(positive)).
#### The classes are 1 = neither, 2 = A only, 3 = B only, 4 = both; a test's own condition is 1 = A, 2 = B, so:
####   class 1: 1 - Sp_without_the_other_condition_ord[t, k];   class 4: Se_with_the_other_condition_ord[t, k];
####   the class with the test's own condition only: Se_without_the_other_condition_ord[t, k];
####   the class with the other condition only: 1 - Sp_with_the_other_condition_ord[t, k].
#### -------------------------------------------------------------------------------------
fn_calibrate_CLC_DGM_to_the_posterior_medians <- function( dgm_list,
                                                           X_prevalence,
                                                           pop,
                                                           X_list_full,
                                                           standardisation_index,
                                                           standardisation_weight,
                                                           n_cat_per_test,
                                                           test_condition,
                                                           posterior_medians) {

        n_class       <- 4L
        n_tests       <- as.integer(length(n_cat_per_test))
        n_cat_int     <- as.integer(n_cat_per_test)
        test_cond_int <- as.integer(test_condition)
        std_index     <- as.integer(standardisation_index)
        w_rows        <- as.numeric(standardisation_weight) / sum(as.numeric(standardisation_weight))

        fn_median_of <- function( param_name) {

                if (!(param_name %in% names(posterior_medians))) stop(sprintf("fn_calibrate_CLC_DGM_to_the_posterior_medians: %s has no posterior median", param_name))
                return(unname(posterior_medians[[param_name]]))

        }

        ## ---- the three prevalences
        target_prev_A <- fn_median_of("prev_A_overall")
        target_prev_B <- fn_median_of("prev_B_overall")
        target_pi_11  <- fn_median_of("pi_11_overall")
        target_pi_01  <- target_prev_B - target_pi_11
        if (!(target_pi_01 > 0.0)) stop("fn_calibrate_CLC_DGM_to_the_posterior_medians: the median of prev_B_overall is not above the median of pi_11_overall")
        if (!((target_prev_A - target_pi_11) > 0.0)) stop("fn_calibrate_CLC_DGM_to_the_posterior_medians: the median of prev_A_overall is not above the median of pi_11_overall")

        pop_rows    <- as.integer(pop)[std_index]
        X_prev_rows <- X_prevalence[std_index, , drop = FALSE]
        eta_A_rows  <- (dgm_list$mu_logit_A + dgm_list$sigma_logit_A * as.numeric(dgm_list$z_logit_A))[pop_rows]
        eta_B_rows  <- (dgm_list$mu_logit_B + dgm_list$sigma_logit_B * as.numeric(dgm_list$z_logit_B))[pop_rows]
        if (ncol(X_prev_rows) > 0L) {
                eta_A_rows <- eta_A_rows + as.numeric(X_prev_rows %*% as.numeric(dgm_list$beta_prevalence_A))
                eta_B_rows <- eta_B_rows + as.numeric(X_prev_rows %*% as.numeric(dgm_list$beta_prevalence_B))
        }

        fn_gap_of_prev_A <- function( shift) {

                return(sum(w_rows * stats::plogis(eta_A_rows + shift)) - target_prev_A)

        }
        shift_A     <- stats::uniroot(f = fn_gap_of_prev_A, interval = c(-5, 5), extendInt = "yes", tol = 1e-13)$root
        prob_A_rows <- stats::plogis(eta_A_rows + shift_A)

        fn_gap_of_pi_01 <- function( shift) {

                return(sum(w_rows * (1.0 - prob_A_rows) * stats::plogis(eta_B_rows + shift)) - target_pi_01)

        }
        shift_B <- stats::uniroot(f = fn_gap_of_pi_01, interval = c(-5, 5), extendInt = "yes", tol = 1e-13)$root

        fn_gap_of_pi_11 <- function( log_OR_value) {

                return(sum(w_rows * prob_A_rows * stats::plogis(eta_B_rows + shift_B + log_OR_value)) - target_pi_11)

        }
        log_OR_new <- stats::uniroot(f = fn_gap_of_pi_11, interval = c(-5, 5), extendInt = "yes", tol = 1e-13)$root

        dgm_new            <- dgm_list
        dgm_new$mu_logit_A <- dgm_list$mu_logit_A + shift_A
        dgm_new$mu_logit_B <- dgm_list$mu_logit_B + shift_B
        dgm_new$log_OR     <- log_OR_new

        class_probs_full <- fn_compute_subject_class_probs_CLC( X_prevalence = X_prevalence,
                                                                pop = pop,
                                                                mu_logit_A = dgm_new$mu_logit_A,
                                                                sigma_logit_A = dgm_new$sigma_logit_A,
                                                                z_logit_A = dgm_new$z_logit_A,
                                                                beta_prevalence_A = dgm_new$beta_prevalence_A,
                                                                mu_logit_B = dgm_new$mu_logit_B,
                                                                sigma_logit_B = dgm_new$sigma_logit_B,
                                                                z_logit_B = dgm_new$z_logit_B,
                                                                beta_prevalence_B = dgm_new$beta_prevalence_B,
                                                                log_OR = dgm_new$log_OR)
        p_rows <- class_probs_full[std_index, , drop = FALSE]
        ## (the class probabilities at the DGM before the calibration, for the table)
        p_rows_before <- fn_compute_subject_class_probs_CLC( X_prevalence = X_prevalence,
                                                             pop = pop,
                                                             mu_logit_A = dgm_list$mu_logit_A,
                                                             sigma_logit_A = dgm_list$sigma_logit_A,
                                                             z_logit_A = dgm_list$z_logit_A,
                                                             beta_prevalence_A = dgm_list$beta_prevalence_A,
                                                             mu_logit_B = dgm_list$mu_logit_B,
                                                             sigma_logit_B = dgm_list$sigma_logit_B,
                                                             z_logit_B = dgm_list$z_logit_B,
                                                             beta_prevalence_B = dgm_list$beta_prevalence_B,
                                                             log_OR = dgm_list$log_OR)[std_index, , drop = FALSE]

        prevalence_rows <- data.frame( estimand = c("prev_A_overall", "prev_B_overall", "pi_11_overall"),
                                       posterior_median = c(target_prev_A, target_prev_B, target_pi_11),
                                       at_the_DGM_before = c(sum(w_rows * (p_rows_before[, 2L] + p_rows_before[, 4L])), sum(w_rows * (p_rows_before[, 3L] + p_rows_before[, 4L])), sum(w_rows * p_rows_before[, 4L])),
                                       at_the_DGM_after = c(sum(w_rows * (p_rows[, 2L] + p_rows[, 4L])), sum(w_rows * (p_rows[, 3L] + p_rows[, 4L])), sum(w_rows * p_rows[, 4L])),
                                       stringsAsFactors = FALSE)

        ## ---- all the cutpoints of every class and test
        accuracy_rows <- list()
        for (test_index in seq_len(n_tests)) {
                class_own_only   <- if (test_cond_int[test_index] == 1L) 2L else 3L
                class_other_only <- if (test_cond_int[test_index] == 1L) 3L else 2L
                for (class_index in seq_len(n_class)) {
                        X_rows  <- X_list_full[[class_index]][[test_index]][std_index, , drop = FALSE]
                        xb_rows <- as.numeric(X_rows %*% as.numeric(dgm_list$beta_list[[class_index]][[test_index]]))
                        w_class <- w_rows * p_rows[, class_index] / sum(w_rows * p_rows[, class_index])
                        cut_old <- as.numeric(dgm_list$cutpoints_list[[class_index]][[test_index]])
                        cut_new <- cut_old
                        for (k_thr in seq_len(n_cat_int[test_index] - 1L)) {
                                if (class_index == 1L) {
                                        name_of_the_estimand <- sprintf("Sp_without_the_other_condition_ord[%d,%d]", test_index, k_thr)
                                        target_Pr_positive   <- 1.0 - fn_median_of(name_of_the_estimand)
                                } else if (class_index == 4L) {
                                        name_of_the_estimand <- sprintf("Se_with_the_other_condition_ord[%d,%d]", test_index, k_thr)
                                        target_Pr_positive   <- fn_median_of(name_of_the_estimand)
                                } else if (class_index == class_own_only) {
                                        name_of_the_estimand <- sprintf("Se_without_the_other_condition_ord[%d,%d]", test_index, k_thr)
                                        target_Pr_positive   <- fn_median_of(name_of_the_estimand)
                                } else {
                                        name_of_the_estimand <- sprintf("Sp_with_the_other_condition_ord[%d,%d]", test_index, k_thr)
                                        target_Pr_positive   <- 1.0 - fn_median_of(name_of_the_estimand)
                                }
                                fn_gap_of_Pr_positive <- function( cut_value) {

                                        return(sum(w_class * stats::pnorm(xb_rows - cut_value)) - target_Pr_positive)

                                }
                                cut_new[k_thr] <- stats::uniroot(f = fn_gap_of_Pr_positive, interval = c(-10, 10), extendInt = "yes", tol = 1e-13)$root
                                accuracy_rows[[length(accuracy_rows) + 1L]] <- data.frame( estimand = name_of_the_estimand,
                                                                                            class = class_index,
                                                                                            test = test_index,
                                                                                            k = k_thr,
                                                                                            target_Pr_positive = target_Pr_positive,
                                                                                            Pr_positive_before = sum(w_class * stats::pnorm(xb_rows - cut_old[k_thr])),
                                                                                            Pr_positive_after = sum(w_class * stats::pnorm(xb_rows - cut_new[k_thr])),
                                                                                            cut_before = cut_old[k_thr],
                                                                                            cut_after = cut_new[k_thr],
                                                                                            stringsAsFactors = FALSE)
                        }
                        if ((length(cut_new) > 1L) && !all(diff(cut_new) > 0.0)) stop(sprintf("fn_calibrate_CLC_DGM_to_the_posterior_medians: the calibrated cutpoints of class %d, test %d are not increasing", class_index, test_index))
                        dgm_new$cutpoints_list[[class_index]][[test_index]] <- cut_new
                }
        }
        accuracy_table <- do.call(rbind, accuracy_rows)

        max_abs_gap_after <- max(abs(c(prevalence_rows$at_the_DGM_after - prevalence_rows$posterior_median, accuracy_table$Pr_positive_after - accuracy_table$target_Pr_positive)))

        return( list( dgm_list = dgm_new,
                      class_probs_full = class_probs_full,
                      prevalence_table = prevalence_rows,
                      accuracy_table = accuracy_table,
                      shifts = c(mu_logit_A = shift_A, mu_logit_B = shift_B, log_OR_before = dgm_list$log_OR, log_OR_after = log_OR_new),
                      max_abs_gap_after = max_abs_gap_after))

}


#### -------------------------------------------------------------------------------------
#### The APMS 2007 phase-two selection (main report, section 13.2.6 and Figure 13A, p. 251): a respondent's probability of
#### selection is the highest of four disorder-specific probabilities,
####   - psychosis: 0 criteria met 0, 1 or more 1;
####   - the AQ-20 score: 0 to 4 0, 5 0.021, 6 0.022, 7 0.022, 8 0.025, 9 0.029, 10 0.25, 11 0.61, 12 or more 1;
####   - the self-completion SCID-II BPD screen (criterion count): 0 to 3 0, 4 0.25, 5 0.40, 6 0.52, 7 0.63, 8 and 9 1;
####   - the antisocial stratum: 1 (or aged 16/17) 0, 2 0.13, 3 0.18, 4 0.29, 5 0.38, 6 0.54, 7 0.76, 8 and 9 1;
#### a missing screen adds nothing. On the 7,403 real respondents this gives 832 expected selections against the 849 the report
#### selected, and nobody with a probability of 0 or without consent to recontact had a phase-two interview.
#### -------------------------------------------------------------------------------------
fn_APMS_2007_phase_two_probability_of_selection <- function( aq20_score,
                                                             bpd_screen_score,
                                                             psychosis_criteria_met,
                                                             aspd_stratum) {

        n_people <- length(aq20_score)
        if (!(length(bpd_screen_score) == n_people)) stop("length(bpd_screen_score) == length(aq20_score) is not TRUE")
        if (!(length(psychosis_criteria_met) == n_people)) stop("length(psychosis_criteria_met) == length(aq20_score) is not TRUE")
        if (!(length(aspd_stratum) == n_people)) stop("length(aspd_stratum) == length(aq20_score) is not TRUE")
        if (!all(aq20_score[!is.na(aq20_score)] %in% 0:20)) stop("an AQ-20 score is not 0 to 20")
        if (!all(bpd_screen_score[!is.na(bpd_screen_score)] %in% 0:9)) stop("a BPD screen score is not 0 to 9")
        if (!all(aspd_stratum[!is.na(aspd_stratum)] %in% 1:9)) stop("an antisocial stratum is not 1 to 9")
        if (anyNA(psychosis_criteria_met)) stop("a psychosis indicator is missing")

        p_of_the_AQ20_score         <- c(0, 0, 0, 0, 0, 0.021, 0.022, 0.022, 0.025, 0.029, 0.25, 0.61, 1, 1, 1, 1, 1, 1, 1, 1, 1)   ## scores 0 to 20
        p_of_the_BPD_screen_score   <- c(0, 0, 0, 0, 0.25, 0.40, 0.52, 0.63, 1, 1)                                               ## scores 0 to 9
        p_of_the_antisocial_stratum <- c(0, 0.13, 0.18, 0.29, 0.38, 0.54, 0.76, 1, 1)                                             ## strata 1 to 9

        p_AQ20       <- ifelse(is.na(aq20_score), 0, p_of_the_AQ20_score[aq20_score + 1])
        p_BPD_screen <- ifelse(is.na(bpd_screen_score), 0, p_of_the_BPD_screen_score[bpd_screen_score + 1])
        p_antisocial <- ifelse(is.na(aspd_stratum), 0, p_of_the_antisocial_stratum[aspd_stratum])

        return(pmax(as.numeric(psychosis_criteria_met >= 1), p_AQ20, p_BPD_screen, p_antisocial))

}


#### -------------------------------------------------------------------------------------
#### One simulated phase two, as the APMS 2007 ran it: each person is selected with their probability of selection (the AQ-20
#### and BPD screen are the person's simulated scores; psychosis, the antisocial stratum and consent to recontact are those of the
#### real respondent the person was drawn from), only if they agreed to be recontacted; a selected person is interviewed with
#### the report's phase-two response, 630 of the 849 selected (Figure 13E); an interviewed person has an ADOS-4 and a SCID-II, an
#### ADOS-4 only, a SCID-II only or neither as the 630 real interviews did (604, 13, 2 and 11). Returns the 0/1 matrix of who has
#### each reference test, one column per reference (ADOS-4, then SCID-II).
#### The verification fraction of the simulation study (its factor, 10% or 50% of the sample with a reference test):
#### scale_of_the_APMS_probability (k) multiplies each person's APMS probability of selection (capped at 1); the share with a
#### reference test then rises to at most 40.1% (k to infinity), as 26.9% of people have probability 0 and 24.4% did not consent.
#### top_up_probability (u) then selects each consenting person not selected by the (scaled) APMS rule with probability u, at
#### random: Pr(selected) = consent x (p_k + (1 - p_k) u), p_k = min(1, k p). At most 54.9% with every consenting person
#### selected (u = 1). k = 1 and u = 0 is the APMS 2007 phase two itself (8.2% with an ADOS-4, the real data 8.3%).
#### u is one number for every dataset of a DGM and verification fraction (fn_top_up_probability_of_a_share, from a large
#### simulated population), so each person's selection depends on their own screens, stratum and consent only.
#### -------------------------------------------------------------------------------------
fn_draw_the_APMS_2007_phase_two <- function( y_complete,
                                             test_index_of_the_AQ20,
                                             test_index_of_the_BPD_screen,
                                             aq20_observed,
                                             bpd_screen_observed,
                                             psychosis_criteria_met,
                                             aspd_stratum,
                                             consent_to_recontact,
                                             scale_of_the_APMS_probability,
                                             top_up_probability) {

        n_people <- nrow(y_complete)
        if (!(length(consent_to_recontact) == n_people)) stop("length(consent_to_recontact) == nrow(y_complete) is not TRUE")
        if (!all(consent_to_recontact %in% c(0, 1))) stop("consent_to_recontact is not 0 or 1")
        if (!(length(aq20_observed) == n_people)) stop("length(aq20_observed) == nrow(y_complete) is not TRUE")
        if (!(length(bpd_screen_observed) == n_people)) stop("length(bpd_screen_observed) == nrow(y_complete) is not TRUE")

        ## (category = score + 1, as in the data; a screen the real respondent did not complete is missing for the simulated person
        ##  too, and adds nothing to the probability of selection, as in Figure 13A)
        aq20_score <- ifelse(aq20_observed == 1, as.integer(y_complete[, test_index_of_the_AQ20]) - 1L, NA_integer_)
        bpd_screen_score <- ifelse(bpd_screen_observed == 1, as.integer(y_complete[, test_index_of_the_BPD_screen]) - 1L, NA_integer_)
        p_select <- fn_APMS_2007_phase_two_probability_of_selection( aq20_score = aq20_score,
                                                                     bpd_screen_score = bpd_screen_score,
                                                                     psychosis_criteria_met = psychosis_criteria_met,
                                                                     aspd_stratum = aspd_stratum)
        rate_interviewed_of_the_selected <- 630 / 849
        probabilities_of_the_reference_patterns <- c(604, 13, 2, 11) / 630   ## both, ADOS-4 only, SCID-II only, neither

        if (!(length(scale_of_the_APMS_probability) == 1 && is.finite(scale_of_the_APMS_probability) && scale_of_the_APMS_probability >= 1)) stop("scale_of_the_APMS_probability must be one number of 1 or more")
        if (!(length(top_up_probability) == 1 && is.finite(top_up_probability) && top_up_probability >= 0 && top_up_probability <= 1)) stop("top_up_probability must be one number in [0, 1]")
        p_scaled <- pmin(1, scale_of_the_APMS_probability * p_select)
        p_select_used <- p_scaled + (1 - p_scaled) * top_up_probability

        selected    <- stats::rbinom(n_people, 1L, p_select_used * consent_to_recontact)
        interviewed <- selected * stats::rbinom(n_people, 1L, rate_interviewed_of_the_selected)
        pattern     <- sample(x = 1:4, size = n_people, replace = TRUE, prob = probabilities_of_the_reference_patterns)

        verified_mat <- cbind( ADOS_4 = interviewed * as.integer(pattern %in% c(1L, 2L)),
                               SCID_II = interviewed * as.integer(pattern %in% c(1L, 3L)))

        return(verified_mat)

}


simulate_CLC_MVOP_data <- function( seed,
                                    n_subjects,
                                    class_probs_mat,
                                    X_list,
                                    beta_list,
                                    Omega_list,
                                    cutpoints_list,
                                    n_cat_per_test,
                                    test_condition,
                                    cutoff_category,
                                    reference_test_indices,
                                    draw_verified_fn) {

        n_subjects_int <- as.integer(n_subjects)
        n_class        <- 4L
        n_tests        <- as.integer(length(n_cat_per_test))
        n_cat_int      <- as.integer(n_cat_per_test)
        test_cond_int  <- as.integer(test_condition)
        cutoff_int     <- as.integer(cutoff_category)
        ref_idx_int    <- as.integer(reference_test_indices)

        if (!is.numeric(seed)) stop("is.numeric(seed) is not TRUE")
        if (!(length(seed) == 1L)) stop("length(seed) == 1L is not TRUE")
        if (!all(n_subjects_int >= 1L)) stop("n_subjects_int >= 1L is not TRUE")
        if (!is.matrix(class_probs_mat)) stop("is.matrix(class_probs_mat) is not TRUE")
        if (!(nrow(class_probs_mat) == n_subjects_int)) stop("nrow(class_probs_mat) == n_subjects_int is not TRUE")
        if (!(ncol(class_probs_mat) == n_class)) stop("ncol(class_probs_mat) == n_class is not TRUE")
        if (!all(is.finite(class_probs_mat))) stop("all(is.finite(class_probs_mat)) is not TRUE")
        if (!all(class_probs_mat >= 0.0)) stop("all(class_probs_mat >= 0.0) is not TRUE")
        if (!(max(abs(rowSums(class_probs_mat) - 1.0)) < 1e-8)) stop("max(abs(rowSums(class_probs_mat) - 1.0)) < 1e-8 is not TRUE")
        if (!is.list(X_list)) stop("is.list(X_list) is not TRUE")
        if (!(length(X_list) == n_class)) stop("length(X_list) == n_class is not TRUE")
        if (!is.list(beta_list)) stop("is.list(beta_list) is not TRUE")
        if (!(length(beta_list) == n_class)) stop("length(beta_list) == n_class is not TRUE")
        if (!is.list(Omega_list)) stop("is.list(Omega_list) is not TRUE")
        if (!(length(Omega_list) == n_class)) stop("length(Omega_list) == n_class is not TRUE")
        if (!is.list(cutpoints_list)) stop("is.list(cutpoints_list) is not TRUE")
        if (!(length(cutpoints_list) == n_class)) stop("length(cutpoints_list) == n_class is not TRUE")
        if (!(length(test_cond_int) == n_tests)) stop("length(test_cond_int) == n_tests is not TRUE")
        if (!all(test_cond_int %in% c(1L, 2L))) stop("all(test_cond_int %in% c(1L, 2L)) is not TRUE")
        if (!(length(cutoff_int) == n_tests)) stop("length(cutoff_int) == n_tests is not TRUE")
        if (!is.function(draw_verified_fn)) stop("is.function(draw_verified_fn) is not TRUE")

        set.seed(seed = as.integer(seed))

        #### Positive-definite and shape checks across all four classes
        L_Omega_list <- vector("list", n_class)
        for (class_index in seq_len(n_class)) {
                omega_c <- Omega_list[[class_index]]
                if (!is.matrix(omega_c)) stop("is.matrix(omega_c) is not TRUE")
                if (!(nrow(omega_c) == n_tests)) stop("nrow(omega_c) == n_tests is not TRUE")
                if (!(ncol(omega_c) == n_tests)) stop("ncol(omega_c) == n_tests is not TRUE")
                if (!(max(abs(omega_c - t(omega_c))) < 1e-10)) stop("max(abs(omega_c - t(omega_c))) < 1e-10 is not TRUE")
                if (!(max(abs(diag(omega_c) - 1.0)) < 1e-10)) stop("max(abs(diag(omega_c) - 1.0)) < 1e-10 is not TRUE")
                chol_res <- tryCatch( chol(omega_c),
                                      error = function(err) {
                                              stop( sprintf("Omega_list[[%d]] is not positive definite: %s", class_index, conditionMessage(err)))
                                      })
                L_Omega_list[[class_index]] <- t(chol_res)

                if (!is.list(X_list[[class_index]])) stop("is.list(X_list[[class_index]]) is not TRUE")
                if (!(length(X_list[[class_index]]) == n_tests)) stop("length(X_list[[class_index]]) == n_tests is not TRUE")
                if (!is.list(beta_list[[class_index]])) stop("is.list(beta_list[[class_index]]) is not TRUE")
                if (!(length(beta_list[[class_index]]) == n_tests)) stop("length(beta_list[[class_index]]) == n_tests is not TRUE")
                if (!is.list(cutpoints_list[[class_index]])) stop("is.list(cutpoints_list[[class_index]]) is not TRUE")
                if (!(length(cutpoints_list[[class_index]]) == n_tests)) stop("length(cutpoints_list[[class_index]]) == n_tests is not TRUE")
                for (test_index in seq_len(n_tests)) {
                        X_ct    <- X_list[[class_index]][[test_index]]
                        beta_ct <- as.numeric(beta_list[[class_index]][[test_index]])
                        if (!is.matrix(X_ct)) stop("is.matrix(X_ct) is not TRUE")
                        if (!(nrow(X_ct) == n_subjects_int)) stop("nrow(X_ct) == n_subjects_int is not TRUE")
                        if (!(ncol(X_ct) == length(beta_ct))) stop("ncol(X_ct) == length(beta_ct) is not TRUE")
                        cut_ct <- as.numeric(cutpoints_list[[class_index]][[test_index]])
                        if (!all(length(cut_ct) == (n_cat_int[test_index] - 1L))) stop("length(cut_ct) == (n_cat_int[test_index] - 1L) is not TRUE")
                        if (!all(is.finite(cut_ct))) stop("all(is.finite(cut_ct)) is not TRUE")
                        if (length(cut_ct) > 1L) {
                                if (!all(diff(cut_ct) > 0.0)) stop("all(diff(cut_ct) > 0.0) is not TRUE")
                        }
                }
        }

        #### Draw latent class membership for every subject from subject-level class_probs_mat
        u_draw     <- stats::runif(n_subjects_int, 0.0, 1.0)
        cum_p1     <- class_probs_mat[, 1L]
        cum_p2     <- cum_p1 + class_probs_mat[, 2L]
        cum_p3     <- cum_p2 + class_probs_mat[, 3L]
        true_class <- 1L + as.integer(u_draw > cum_p1) + as.integer(u_draw > cum_p2) + as.integer(u_draw > cum_p3)

        class_D_mat <- matrix( c(0L, 1L, 0L, 1L, 0L, 0L, 1L, 1L),
                               nrow = 4L,
                               ncol = 2L)
        true_A <- class_D_mat[true_class, 1L]
        true_B <- class_D_mat[true_class, 2L]

        #### Draw latent continuous outcomes per class and discretise with per-class cutpoints
        latent_results <- matrix( 0.0,
                                  nrow = n_subjects_int,
                                  ncol = n_tests)
        y_complete     <- matrix( 0L,
                                  nrow = n_subjects_int,
                                  ncol = n_tests)

        for (class_index in seq_len(n_class)) {
                idx_c <- which(true_class == class_index)
                n_c   <- length(idx_c)
                if (n_c == 0L) {
                        next
                }
                mu_c <- matrix( 0.0,
                                nrow = n_c,
                                ncol = n_tests)
                for (test_index in seq_len(n_tests)) {
                        X_ct_sub <- X_list[[class_index]][[test_index]][idx_c, , drop = FALSE]
                        beta_ct  <- as.numeric(beta_list[[class_index]][[test_index]])
                        if (ncol(X_ct_sub) > 0L) {
                                mu_c[, test_index] <- as.numeric(X_ct_sub %*% beta_ct)
                        }
                }
                z_std_c    <- matrix( stats::rnorm(n_c * n_tests, 0.0, 1.0),
                                      nrow = n_c,
                                      ncol = n_tests)
                z_latent_c <- mu_c + z_std_c %*% t(L_Omega_list[[class_index]])
                latent_results[idx_c, ] <- z_latent_c

                for (test_index in seq_len(n_tests)) {
                        cut_ct <- as.numeric(cutpoints_list[[class_index]][[test_index]])
                        if (n_cat_int[test_index] == 2L) {
                                y_complete[idx_c, test_index] <- ifelse(z_latent_c[, test_index] > cut_ct[1L], 1L, 0L)
                        } else {
                                y_complete[idx_c, test_index] <- as.integer(findInterval(z_latent_c[, test_index], cut_ct) + 1L)
                        }
                }
        }

        #### Two-phase verification: draw_verified_fn(y_complete) draws who has each reference test (a 0/1 matrix, one column per
        #### reference, e.g. fn_draw_the_APMS_2007_phase_two); unverified outcomes stay -1L
        n_ref        <- length(ref_idx_int)
        y_observed   <- y_complete
        verified_mat <- matrix( 1L,
                                nrow = n_subjects_int,
                                ncol = max(n_ref, 1L))

        if (n_ref > 0L) {
                verified_mat <- draw_verified_fn(y_complete = y_complete)
                if (!is.matrix(verified_mat)) stop("draw_verified_fn did not return a matrix")
                if (!(nrow(verified_mat) == n_subjects_int)) stop("nrow(verified_mat) == n_subjects_int is not TRUE")
                if (!(ncol(verified_mat) == n_ref)) stop("ncol(verified_mat) == n_ref is not TRUE")
                if (!all(verified_mat %in% c(0, 1))) stop("verified_mat is not 0 or 1")
                for (ref_pos in seq_len(n_ref)) {
                        unverified_idx <- which(verified_mat[, ref_pos] == 0)
                        if (length(unverified_idx) > 0L) {
                                y_observed[unverified_idx, ref_idx_int[ref_pos]] <- -1L
                        }
                }
        }

        #### Observed sample prevalences and Se/Sp at every threshold (overall and split by other condition)
        prev_A_observed <- mean(true_A)
        prev_B_observed <- mean(true_B)
        pi_observed     <- as.numeric(tabulate(true_class, nbins = n_class) / n_subjects_int)

        Se_overall_by_test       <- vector("list", n_tests)
        Sp_overall_by_test       <- vector("list", n_tests)
        Se_without_other_by_test <- vector("list", n_tests)
        Se_with_other_by_test    <- vector("list", n_tests)
        Sp_without_other_by_test <- vector("list", n_tests)
        Sp_with_other_by_test    <- vector("list", n_tests)
        Se_at_cutoff             <- numeric(n_tests)
        Sp_at_cutoff             <- numeric(n_tests)

        for (test_index in seq_len(n_tests)) {
                own_cond   <- if (test_cond_int[test_index] == 1L) true_A else true_B
                other_cond <- if (test_cond_int[test_index] == 1L) true_B else true_A

                idx_pos_all    <- which(own_cond == 1L)
                idx_neg_all    <- which(own_cond == 0L)
                idx_pos_no_oth <- which((own_cond == 1L) & (other_cond == 0L))
                idx_pos_w_oth  <- which((own_cond == 1L) & (other_cond == 1L))
                idx_neg_no_oth <- which((own_cond == 0L) & (other_cond == 0L))
                idx_neg_w_oth  <- which((own_cond == 0L) & (other_cond == 1L))

                n_thr_t <- n_cat_int[test_index] - 1L
                se_all  <- rep(NA_real_, n_thr_t)
                sp_all  <- rep(NA_real_, n_thr_t)
                se_no   <- rep(NA_real_, n_thr_t)
                se_w    <- rep(NA_real_, n_thr_t)
                sp_no   <- rep(NA_real_, n_thr_t)
                sp_w    <- rep(NA_real_, n_thr_t)

                for (k_thr in seq_len(n_thr_t)) {
                        pos_k <- if (n_cat_int[test_index] == 2L) {
                                y_complete[, test_index] == 1L
                        } else {
                                y_complete[, test_index] >= (k_thr + 1L)
                        }
                        if (length(idx_pos_all) > 0L)    se_all[k_thr] <- mean(pos_k[idx_pos_all])
                        if (length(idx_neg_all) > 0L)    sp_all[k_thr] <- mean(!pos_k[idx_neg_all])
                        if (length(idx_pos_no_oth) > 0L) se_no[k_thr]  <- mean(pos_k[idx_pos_no_oth])
                        if (length(idx_pos_w_oth) > 0L)  se_w[k_thr]   <- mean(pos_k[idx_pos_w_oth])
                        if (length(idx_neg_no_oth) > 0L) sp_no[k_thr]  <- mean(!pos_k[idx_neg_no_oth])
                        if (length(idx_neg_w_oth) > 0L)  sp_w[k_thr]   <- mean(!pos_k[idx_neg_w_oth])
                }

                Se_overall_by_test[[test_index]]       <- se_all
                Sp_overall_by_test[[test_index]]       <- sp_all
                Se_without_other_by_test[[test_index]] <- se_no
                Se_with_other_by_test[[test_index]]    <- se_w
                Sp_without_other_by_test[[test_index]] <- sp_no
                Sp_with_other_by_test[[test_index]]    <- sp_w

                cut_slot                 <- if (n_cat_int[test_index] == 2L) 1L else (cutoff_int[test_index] - 1L)
                Se_at_cutoff[test_index] <- se_all[cut_slot]
                Sp_at_cutoff[test_index] <- sp_all[cut_slot]
        }

        return( list( y                        = y_observed,
                      y_complete               = y_complete,
                      latent_results           = latent_results,
                      true_class               = true_class,
                      true_A                   = true_A,
                      true_B                   = true_B,
                      verified_mat             = verified_mat,
                      class_probs_mat          = class_probs_mat,
                      pi_observed              = pi_observed,
                      prev_A_observed          = prev_A_observed,
                      prev_B_observed          = prev_B_observed,
                      Se_observed              = Se_at_cutoff,
                      Sp_observed              = Sp_at_cutoff,
                      Se_overall_by_test       = Se_overall_by_test,
                      Sp_overall_by_test       = Sp_overall_by_test,
                      Se_without_other_by_test = Se_without_other_by_test,
                      Se_with_other_by_test    = Se_with_other_by_test,
                      Sp_without_other_by_test = Sp_without_other_by_test,
                      Sp_with_other_by_test    = Sp_with_other_by_test))

}
