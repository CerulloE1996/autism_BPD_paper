#### -------------------------------------------------------------------------------------
#### R_verify_CLC_MVOP_simulator_MC1000.R
####
#### Monte Carlo verification of R_fn_simulate_CLC_MVOP_data.R against a finished
#### CLC-MVOP real-data fit:
####   - Extracts posterior-median DGM parameters from the saved .rds fit,
####   - Draws each simulated dataset as the real study is: N of the real respondents with equal chance (with replacement),
####     each keeping their covariates, selection cell, consent and phase-one weight, then the APMS 2007 phase two,
####   - Works out each dataset's prevalences and Se/Sp as the Stan model's estimands are (CLC_MVOP_cpp_skeleton.stan):
####     phase-one-weighted means over the dataset's people,
####   - Averages empirical prevalences and Se/Sp across all locked middle-band
####     thresholds (R_locked_APMS_middle_bands.R),
####   - Compares Monte Carlo means and Monte Carlo SEs against the fitted posterior
####     medians and 95% intervals from the saved .rds and writes CSV + text tables.
####
#### Usage:
####   Rscript R_verify_CLC_MVOP_simulator_MC1000.R <fit_rds_path> <output_dir> <n_datasets> <base_seed>
#### -------------------------------------------------------------------------------------

## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( APMS_DGM_NAME = NULL,
                        APMS_DGM_STAT = NULL,
                        APMS_DGM_NOT_CALIBRATED = NULL,
                        APMS_DGM_FILE = NULL,
                        APMS_DGM_FIT_FILE = NULL)
}

fn_build_X_list_from_stan_data <- function( stan_data) {

        n_class   <- 4L
        n_tests   <- as.integer(x = stan_data$n_tests)
        n_cov_max <- as.integer(x = stan_data$n_covariates_max)
        n_obs     <- as.integer(x = stan_data$N)
        X_arr     <- stan_data$X
        X_list    <- vector(mode = "list", length = n_class)

        for (class_index in seq_len(length.out = n_class)) {
                X_c <- vector(mode = "list", length = n_tests)
                for (test_index in seq_len(length.out = n_tests)) {
                        mat_ct <- matrix( data = as.numeric(x = X_arr[class_index, test_index, , ]),
                                          nrow = n_obs,
                                          ncol = n_cov_max)
                        X_c[[test_index]] <- mat_ct
                }
                X_list[[class_index]] <- X_c
        }

        return(X_list)

}


fn_subset_X_list_rows <- function( X_list_full,
                                   row_indices) {

        n_class <- length(x = X_list_full)
        n_tests <- length(x = X_list_full[[1L]])
        X_out   <- vector(mode = "list", length = n_class)

        for (class_index in seq_len(length.out = n_class)) {
                X_c <- vector(mode = "list", length = n_tests)
                for (test_index in seq_len(length.out = n_tests)) {
                        X_c[[test_index]] <- X_list_full[[class_index]][[test_index]][row_indices, , drop = FALSE]
                }
                X_out[[class_index]] <- X_c
        }

        return(X_out)

}


fn_run_MC_verification <- function( fit_rds_path,
                                    output_dir,
                                    n_datasets,
                                    base_seed,
                                    script_dir) {

        if (!is.character(x = fit_rds_path)) stop("is.character(x = fit_rds_path) is not TRUE")
        if (!(length(x = fit_rds_path) == 1L)) stop("length(x = fit_rds_path) == 1L is not TRUE")
        if (!all(file.exists(fit_rds_path))) stop("file.exists(fit_rds_path) is not TRUE")
        if (!is.character(x = output_dir)) stop("is.character(x = output_dir) is not TRUE")
        if (!(length(x = output_dir) == 1L)) stop("length(x = output_dir) == 1L is not TRUE")
        if (!is.numeric(x = n_datasets)) stop("is.numeric(x = n_datasets) is not TRUE")
        if (!all(as.integer(x = n_datasets) >= 1L)) stop("as.integer(x = n_datasets) >= 1L is not TRUE")
        if (!is.numeric(x = base_seed)) stop("is.numeric(x = base_seed) is not TRUE")

        source(file = file.path(script_dir, "R_fn_simulate_CLC_MVOP_data.R"))
        source(file = file.path(script_dir, "R_locked_APMS_middle_bands.R"))

        if (!dir.exists(output_dir)) dir.create(path = output_dir)

        fit_obj    <- readRDS(file = fit_rds_path)
        ## (APMS_DGM_NAME: the short name of this DGM in its output files, as a fit's run tag can make a file name over 255 characters)
        name_of_the_DGM <- if ((if (exists("inputs") && !is.null(inputs[["APMS_DGM_NAME"]])) inputs[["APMS_DGM_NAME"]] else ("")) != "") (if (exists("inputs") && !is.null(inputs[["APMS_DGM_NAME"]])) inputs[["APMS_DGM_NAME"]] else ("")) else fit_obj$run_tag
        stan_data  <- fit_obj$stan_data
        n_obs      <- as.integer(x = stan_data$N)
        n_tests    <- as.integer(x = stan_data$n_tests)
        n_pops     <- as.integer(x = stan_data$n_pops)
        n_prev_c   <- as.integer(x = stan_data$n_prevalence_covariates)
        n_cov_max  <- as.integer(x = stan_data$n_covariates_max)
        n_cat_vec  <- as.integer(x = stan_data$n_thr_per_ord_test) + 1L
        test_cond  <- as.integer(x = stan_data$test_condition)
        std_index  <- as.integer(x = stan_data$standardisation_index)
        std_weight <- as.numeric(x = stan_data$standardisation_weight)
        std_prob   <- std_weight / sum(std_weight)
        n_rep      <- as.integer(x = n_datasets)
        seed_0     <- as.integer(x = base_seed)

        if (!(length(x = std_index) >= 1L)) stop("length(x = std_index) >= 1L is not TRUE")
        if (!(length(x = std_index) == length(x = std_weight))) stop("length(x = std_index) == length(x = std_weight) is not TRUE")
        if (!all(is.finite(x = std_prob))) stop("all(is.finite(x = std_prob)) is not TRUE")
        if (!all(std_prob >= 0.0)) stop("all(std_prob >= 0.0) is not TRUE")
        if (!(sum(std_prob) > 0.0)) stop("sum(std_prob) > 0.0 is not TRUE")

        ## (APMS_DGM_STAT = mean: the DGM is the posterior means of the raw parameters; unset: their posterior medians)
        dgm_list <- fn_extract_CLC_DGM_from_saved_fit( fit_rds_path = fit_rds_path,
                                                       stat_col = if ((if (exists("inputs") && !is.null(inputs[["APMS_DGM_STAT"]])) inputs[["APMS_DGM_STAT"]] else ("")) == "mean") "mean" else "50%",
                                                       n_tests = n_tests,
                                                       n_cat_per_test = n_cat_vec,
                                                       n_covariates_max = n_cov_max,
                                                       n_pops = n_pops,
                                                       n_prevalence_covariates = n_prev_c)

        class_probs_full <- fn_compute_subject_class_probs_CLC( X_prevalence = stan_data$X_prevalence,
                                                                pop = stan_data$pop,
                                                                mu_logit_A = dgm_list$mu_logit_A,
                                                                sigma_logit_A = dgm_list$sigma_logit_A,
                                                                z_logit_A = dgm_list$z_logit_A,
                                                                beta_prevalence_A = dgm_list$beta_prevalence_A,
                                                                mu_logit_B = dgm_list$mu_logit_B,
                                                                sigma_logit_B = dgm_list$sigma_logit_B,
                                                                z_logit_B = dgm_list$z_logit_B,
                                                                beta_prevalence_B = dgm_list$beta_prevalence_B,
                                                                log_OR = dgm_list$log_OR)

        ## ---- the phase-two selection of the real respondents a simulated person is drawn from: psychosis, the antisocial stratum
        ##      and consent to recontact (fn_apms_phase_one_groups(), the archive; its rows are the fit's rows)
        source(file = file.path(script_dir, "R_fn_sim_4class_joint_LC_MVOP_data.R"))
        raw_archive <- foreign::read.dta(file = file.path(script_dir, "apms07arch.dta"), convert.factors = FALSE)
        grouping_of_the_archive <- fn_apms_phase_one_groups(raw = raw_archive)
        if (!(length(grouping_of_the_archive$psych_crit) == n_obs)) stop("the archive does not have the fit's rows")
        psychosis_of_the_rows <- as.integer(grouping_of_the_archive$psych_crit)
        antisocial_stratum_of_the_rows <- as.integer(grouping_of_the_archive$aspd_stratum)
        consent_of_the_rows <- as.numeric(raw_archive$FollUpGrp == 1)
        ## (who completed each phase-one screen: in the fit's data a missing test is -1)
        aq20_observed_of_the_rows <- as.numeric(stan_data$y[, 3] > 0)
        bpd_screen_observed_of_the_rows <- as.numeric(stan_data$y[, 4] > 0)
        ## (each row's own phase-one weight, wt_ints1: the fit's standardisation weights are these summed over the rows of each
        ##  covariate pattern, fn_build_standardisation_set(), checked to 0 difference)
        row_weight <- as.numeric(raw_archive$wt_ints1)
        if (!(abs(sum(row_weight) - sum(std_weight)) < 1e-6 * sum(row_weight))) stop("wt_ints1 does not add up to the standardisation weights")

        X_list_full  <- fn_build_X_list_from_stan_data(stan_data = stan_data)
        locked_bands <- fn_get_locked_APMS_middle_bands()
        cutoff_dummy <- rep(x = 2L, times = n_tests)

        sum_all <- rbind(as.data.frame(x = fit_obj$summary_main, check.names = FALSE), as.data.frame(x = fit_obj$summary_transformed, check.names = FALSE), as.data.frame(x = fit_obj$summary_generated_quantities, check.names = FALSE))
        fit_med <- as.numeric(x = sum_all[["50%"]])
        names(fit_med) <- as.character(x = sum_all[["parameter"]])
        fit_lo <- as.numeric(x = sum_all[["2.5%"]])
        names(fit_lo) <- as.character(x = sum_all[["parameter"]])
        fit_hi <- as.numeric(x = sum_all[["97.5%"]])
        names(fit_hi) <- as.character(x = sum_all[["parameter"]])

        ## ---- the DGM calibrated so that its prevalences and its class-specific Se and Sp equal their posterior medians
        calibration_of_the_DGM <- fn_calibrate_CLC_DGM_to_the_posterior_medians( dgm_list = dgm_list,
                                                                                 X_prevalence = stan_data$X_prevalence,
                                                                                 pop = stan_data$pop,
                                                                                 X_list_full = X_list_full,
                                                                                 standardisation_index = std_index,
                                                                                 standardisation_weight = std_weight,
                                                                                 n_cat_per_test = n_cat_vec,
                                                                                 test_condition = test_cond,
                                                                                 posterior_medians = fit_med)
        ## (APMS_DGM_NOT_CALIBRATED = 1: the DGM is the raw posterior medians of the parameters (beta, cut-points, correlations,
        ##  prevalence coefficients), not shifted to the posterior medians of the prevalences and Se / Sp, so the Monte Carlo below
        ##  checks that the data the DGM makes have the prevalences and Se / Sp of the fit's own summary)
        dgm_not_calibrated <- ((if (exists("inputs") && !is.null(inputs[["APMS_DGM_NOT_CALIBRATED"]])) inputs[["APMS_DGM_NOT_CALIBRATED"]] else ("")) == "1")
        ## (APMS_DGM_FILE: the DGM made beforehand, e.g. the posterior medians adjusted for the posterior spread; its parameters
        ##  replace the medians', the correlations stay the fit's)
        dgm_file <- (if (exists("inputs") && !is.null(inputs[["APMS_DGM_FILE"]])) inputs[["APMS_DGM_FILE"]] else (""))
        if (dgm_file != "") {
                dgm_made_beforehand <- readRDS(dgm_file)
                for (name_of_the_part in names(dgm_made_beforehand$dgm_list)) dgm_list[[name_of_the_part]] <- dgm_made_beforehand$dgm_list[[name_of_the_part]]
                class_probs_full <- dgm_made_beforehand$class_probs_full
                cat("The DGM is", dgm_file, "\n")
        } else if (!dgm_not_calibrated) {
                dgm_list         <- calibration_of_the_DGM$dgm_list
                class_probs_full <- calibration_of_the_DGM$class_probs_full
        } else {
                saveRDS(object = list(dgm_list = dgm_list, class_probs_full = class_probs_full), file = file.path(output_dir, sprintf(fmt = "DGM_at_the_raw_posterior_medians_%s.rds", name_of_the_DGM)))
                cat("The DGM is the raw posterior medians of the parameters (not calibrated)\n")
        }
        utils::write.csv( x = calibration_of_the_DGM$prevalence_table,
                          file = file.path(output_dir, sprintf(fmt = "calibration_of_the_DGM_prevalences_%s.csv", name_of_the_DGM)),
                          row.names = FALSE)
        utils::write.csv( x = calibration_of_the_DGM$accuracy_table,
                          file = file.path(output_dir, sprintf(fmt = "calibration_of_the_DGM_Se_and_Sp_%s.csv", name_of_the_DGM)),
                          row.names = FALSE)
        saveRDS(object = calibration_of_the_DGM, file = file.path(output_dir, sprintf(fmt = "calibrated_DGM_%s.rds", name_of_the_DGM)))
        cat(sprintf(fmt = "The calibrated DGM against the posterior medians, every prevalence and every Se and Sp at every threshold (%d): max |gap| %.2e\n", nrow(calibration_of_the_DGM$accuracy_table) + 3L, calibration_of_the_DGM$max_abs_gap_after))
        print(calibration_of_the_DGM$shifts)

        band_rows <- list()
        row_idx   <- 0L
        for (test_index in seq_len(length.out = n_tests)) {
                for (k_thr in locked_bands$by_index[[test_index]]) {
                        row_idx <- row_idx + 1L
                        band_rows[[row_idx]] <- list( test_index = test_index,
                                                      k_thr = k_thr,
                                                      se_no_name = sprintf(fmt = "Se_without_the_other_condition_ord[%d,%d]", test_index, k_thr),
                                                      se_w_name = sprintf(fmt = "Se_with_the_other_condition_ord[%d,%d]", test_index, k_thr),
                                                      sp_no_name = sprintf(fmt = "Sp_without_the_other_condition_ord[%d,%d]", test_index, k_thr),
                                                      sp_w_name = sprintf(fmt = "Sp_with_the_other_condition_ord[%d,%d]", test_index, k_thr))
                }
        }
        n_band <- length(x = band_rows)

        prev_A_vec <- numeric(length = n_rep)
        prev_B_vec <- numeric(length = n_rep)
        pi_11_vec  <- numeric(length = n_rep)
        se_no_mat  <- matrix( data = NA_real_,
                              nrow = n_rep,
                              ncol = n_band)
        se_w_mat   <- matrix( data = NA_real_,
                              nrow = n_rep,
                              ncol = n_band)
        sp_no_mat  <- matrix( data = NA_real_,
                              nrow = n_rep,
                              ncol = n_band)
        sp_w_mat   <- matrix( data = NA_real_,
                              nrow = n_rep,
                              ncol = n_band)
        n_with_an_ADOS_4 <- numeric(length = n_rep)
        n_with_a_SCID_II <- numeric(length = n_rep)

        for (rep_index in seq_len(length.out = n_rep)) {
                ## (the real study: 7,403 respondents, each with their phase-one weight; a simulated dataset is 7,403 of the real
                ##  respondents drawn with equal chance, each keeping their covariates, their selection cell, consent and their weight)
                set.seed(seed = seed_0 + rep_index)
                drawn_rows <- sample( x = seq_len(length.out = n_obs),
                                      size = n_obs,
                                      replace = TRUE)
                weight_of_the_drawn_rows <- row_weight[drawn_rows]
                class_probs_draw <- class_probs_full[drawn_rows, , drop = FALSE]
                X_list_draw      <- fn_subset_X_list_rows( X_list_full = X_list_full,
                                                           row_indices = drawn_rows)
                fn_draw_the_phase_two_of_this_dataset <- function(y_complete) {

                        verified_of_this_dataset <- fn_draw_the_APMS_2007_phase_two( y_complete = y_complete,
                                                                                     test_index_of_the_AQ20 = 3L,
                                                                                     test_index_of_the_BPD_screen = 4L,
                                                                                     aq20_observed = aq20_observed_of_the_rows[drawn_rows],
                                                                                     bpd_screen_observed = bpd_screen_observed_of_the_rows[drawn_rows],
                                                                                     psychosis_criteria_met = psychosis_of_the_rows[drawn_rows],
                                                                                     aspd_stratum = antisocial_stratum_of_the_rows[drawn_rows],
                                                                                     consent_to_recontact = consent_of_the_rows[drawn_rows],
                                                                                     scale_of_the_APMS_probability = 1,   ## (the APMS 2007 phase two as it was run: no scaling,
                                                                                     top_up_probability = 0)              ##  no random top-up)
                        return(verified_of_this_dataset)

                }

                sim_res <- simulate_CLC_MVOP_data( seed = seed_0 + rep_index + 100000L,
                                                   n_subjects = n_obs,
                                                   class_probs_mat = class_probs_draw,
                                                   X_list = X_list_draw,
                                                   beta_list = dgm_list$beta_list,
                                                   Omega_list = dgm_list$Omega_list,
                                                   cutpoints_list = dgm_list$cutpoints_list,
                                                   n_cat_per_test = n_cat_vec,
                                                   test_condition = test_cond,
                                                   cutoff_category = cutoff_dummy,
                                                   reference_test_indices = c(1L, 2L),
                                                   draw_verified_fn = fn_draw_the_phase_two_of_this_dataset)
                n_with_an_ADOS_4[rep_index] <- sum(sim_res$verified_mat[, 1L])
                n_with_a_SCID_II[rep_index] <- sum(sim_res$verified_mat[, 2L])
                ## (each simulated quantity as the Stan model's estimand: the phase-one-weighted mean over the dataset's people)
                w_drawn <- weight_of_the_drawn_rows
                class_of_the_drawn <- sim_res$true_class
                prev_A_vec[rep_index] <- sum(w_drawn * sim_res$true_A) / sum(w_drawn)
                prev_B_vec[rep_index] <- sum(w_drawn * sim_res$true_B) / sum(w_drawn)
                pi_11_vec[rep_index]  <- sum(w_drawn * (class_of_the_drawn == 4L)) / sum(w_drawn)

                for (band_index in seq_len(length.out = n_band)) {
                        t_idx <- band_rows[[band_index]]$test_index
                        k_idx <- band_rows[[band_index]]$k_thr
                        positive_at_k <- as.numeric(sim_res$y_complete[, t_idx] >= (k_idx + 1L))
                        class_own_only   <- if (test_cond[t_idx] == 1L) 2L else 3L
                        class_other_only <- if (test_cond[t_idx] == 1L) 3L else 2L
                        in_own_only   <- as.numeric(class_of_the_drawn == class_own_only)
                        in_both       <- as.numeric(class_of_the_drawn == 4L)
                        in_neither    <- as.numeric(class_of_the_drawn == 1L)
                        in_other_only <- as.numeric(class_of_the_drawn == class_other_only)
                        se_no_mat[rep_index, band_index] <- sum(w_drawn * in_own_only * positive_at_k) / sum(w_drawn * in_own_only)
                        se_w_mat[rep_index, band_index]  <- sum(w_drawn * in_both * positive_at_k) / sum(w_drawn * in_both)
                        sp_no_mat[rep_index, band_index] <- sum(w_drawn * in_neither * (1 - positive_at_k)) / sum(w_drawn * in_neither)
                        sp_w_mat[rep_index, band_index]  <- sum(w_drawn * in_other_only * (1 - positive_at_k)) / sum(w_drawn * in_other_only)
                }
        }

        ## ---- the exact value at the DGM point, the skeleton's own formula (generated quantities): the class-specific
        ##      Pr(positive) is the mean of Phi(X beta - C_k) over the standardisation rows, each weighted by its
        ##      standardisation weight times its probability of the class (Pr_positive_survey_averaged_ord); the prevalences
        ##      are the weighted means of the class probabilities. The simulated datasets draw their people from the same rows
        ##      with the same weights, so their Monte Carlo mean converges to this value when the simulator is right.
        w_std_rows <- std_weight / sum(std_weight)
        p_std_rows <- class_probs_full[std_index, , drop = FALSE]
        fn_exact_Pr_positive <- function( class_index,
                                          test_index,
                                          k_thr) {

                X_rows   <- X_list_full[[class_index]][[test_index]][std_index, , drop = FALSE]
                xb       <- as.numeric(X_rows %*% as.numeric(dgm_list$beta_list[[class_index]][[test_index]]))
                cut_k    <- as.numeric(dgm_list$cutpoints_list[[class_index]][[test_index]])[k_thr]
                w_class  <- w_std_rows * p_std_rows[, class_index]
                return(sum(w_class * stats::pnorm(xb - cut_k)) / sum(w_class))

        }
        exact_of_the_estimand <- function( param_name) {

                if (param_name == "prev_A_overall") return(sum(w_std_rows * (p_std_rows[, 2L] + p_std_rows[, 4L])))
                if (param_name == "prev_B_overall") return(sum(w_std_rows * (p_std_rows[, 3L] + p_std_rows[, 4L])))
                if (param_name == "pi_11_overall") return(sum(w_std_rows * p_std_rows[, 4L]))
                t_idx <- as.integer(sub(".*\\[([0-9]+),([0-9]+)\\]$", "\\1", param_name))
                k_idx <- as.integer(sub(".*\\[([0-9]+),([0-9]+)\\]$", "\\2", param_name))
                ## (class 1 = neither, 2 = A only, 3 = B only, 4 = both; the test's own condition 1 = A, 2 = B)
                class_only_own   <- if (test_cond[t_idx] == 1L) 2L else 3L
                class_only_other <- if (test_cond[t_idx] == 1L) 3L else 2L
                if (grepl("^Se_without", param_name)) return(fn_exact_Pr_positive(class_only_own, t_idx, k_idx))
                if (grepl("^Se_with_", param_name)) return(fn_exact_Pr_positive(4L, t_idx, k_idx))
                if (grepl("^Sp_without", param_name)) return(1 - fn_exact_Pr_positive(1L, t_idx, k_idx))
                if (grepl("^Sp_with_", param_name)) return(1 - fn_exact_Pr_positive(class_only_other, t_idx, k_idx))
                return(NA_real_)

        }

        fn_build_row <- function( param_name,
                                  sim_vec) {

                mc_mean  <- mean(x = sim_vec, na.rm = TRUE)
                mc_se    <- stats::sd(x = sim_vec, na.rm = TRUE) / sqrt(x = sum(is.finite(x = sim_vec)))
                exact    <- exact_of_the_estimand(param_name)
                post_50  <- unname(obj = fit_med[[param_name]])
                post_lo  <- unname(obj = fit_lo[[param_name]])
                post_hi  <- unname(obj = fit_hi[[param_name]])
                diff_val <- mc_mean - post_50
                in_ci    <- (mc_mean >= post_lo) && (mc_mean <= post_hi)

                return( data.frame( parameter = param_name,
                                    mc_mean = mc_mean,
                                    mc_se = mc_se,
                                    exact_at_the_DGM = exact,
                                    z_mc_minus_exact = (mc_mean - exact) / mc_se,
                                    fitted_median = post_50,
                                    fitted_lo = post_lo,
                                    fitted_hi = post_hi,
                                    diff_mc_minus_fit = diff_val,
                                    inside_95_CrI = in_ci,
                                    stringsAsFactors = FALSE))

        }

        out_rows <- list( fn_build_row(param_name = "prev_A_overall", sim_vec = prev_A_vec),
                          fn_build_row(param_name = "prev_B_overall", sim_vec = prev_B_vec),
                          fn_build_row(param_name = "pi_11_overall", sim_vec = pi_11_vec))

        for (band_index in seq_len(length.out = n_band)) {
                item <- band_rows[[band_index]]
                out_rows[[length(x = out_rows) + 1L]] <- fn_build_row(param_name = item$se_no_name, sim_vec = se_no_mat[, band_index])
                out_rows[[length(x = out_rows) + 1L]] <- fn_build_row(param_name = item$se_w_name, sim_vec = se_w_mat[, band_index])
                out_rows[[length(x = out_rows) + 1L]] <- fn_build_row(param_name = item$sp_no_name, sim_vec = sp_no_mat[, band_index])
                out_rows[[length(x = out_rows) + 1L]] <- fn_build_row(param_name = item$sp_w_name, sim_vec = sp_w_mat[, band_index])
        }

        summary_df <- do.call(what = rbind, args = out_rows)
        csv_path   <- file.path(output_dir, sprintf(fmt = "MC%d_calibrated_DGM_check_%s.csv", n_rep, name_of_the_DGM))
        txt_path   <- file.path(output_dir, sprintf(fmt = "MC%d_calibrated_DGM_check_%s.txt", n_rep, name_of_the_DGM))

        utils::write.csv( x = summary_df,
                          file = csv_path,
                          row.names = FALSE)

        max_abs_diff <- max(abs(x = summary_df$diff_mc_minus_fit), na.rm = TRUE)
        n_inside_ci  <- sum(summary_df$inside_95_CrI, na.rm = TRUE)
        n_total_rows <- nrow(x = summary_df)
        max_abs_z    <- max(abs(x = summary_df$z_mc_minus_exact), na.rm = TRUE)
        n_within_3   <- sum(abs(x = summary_df$z_mc_minus_exact) <= 3, na.rm = TRUE)
        txt_lines    <- c( sprintf(fmt = "FIT: %s | N_DATASETS: %d | N_OBS: %d", fit_obj$run_tag, n_rep, n_obs),
                           sprintf(fmt = "The calibrated DGM against the posterior medians (every prevalence and every Se and Sp at every threshold): max |gap| %.2e", calibration_of_the_DGM$max_abs_gap_after),
                           sprintf(fmt = "The APMS 2007 phase two, people per simulated dataset with an ADOS-4: mean %.1f (2.5%%, 97.5%%: %.0f, %.0f), the real data 617; with a SCID-II: mean %.1f (%.0f, %.0f), the real data 606",
                                   mean(n_with_an_ADOS_4), stats::quantile(n_with_an_ADOS_4, 0.025), stats::quantile(n_with_an_ADOS_4, 0.975),
                                   mean(n_with_a_SCID_II), stats::quantile(n_with_a_SCID_II, 0.025), stats::quantile(n_with_a_SCID_II, 0.975)),
                           sprintf(fmt = "Monte Carlo mean against the exact value at the DGM: max |z| %.2f | within 3 Monte Carlo SEs: %d / %d", max_abs_z, n_within_3, n_total_rows),
                           sprintf(fmt = "MAX_ABS_DIFF(MC_mean - fitted_median): %.5f | INSIDE_95_CRI: %d / %d", max_abs_diff, n_inside_ci, n_total_rows),
                           "",
                           utils::capture.output(print(x = summary_df, row.names = FALSE)))
        writeLines(text = txt_lines, con = txt_path)

        return( list( csv_path = csv_path,
                      txt_path = txt_path,
                      max_abs_diff = max_abs_diff,
                      n_inside_ci = n_inside_ci,
                      n_total_rows = n_total_rows))

}


## ---- the settings, set by hand: the DGM is model 1 of the paper's side-by-side table (the best fit by LOO: clinical priors,
##      modern autism definition, free correlations, Se/Sp prior SDs x2, Pr(autism) prior 2-10%)
script_dir_use <- getwd()
## (APMS_DGM_FIT_FILE: the file name, in real_APMS_CLC_MVOP_fits, of the fit whose posterior medians are the DGM: DGM 1 is model (3)
##  of the paper's 15-fit table, cut-points pooled; DGM 2 is model (13), not pooled. Unset = the earlier DGM below)
if ((if (exists("inputs") && !is.null(inputs[["APMS_DGM_FIT_FILE"]])) inputs[["APMS_DGM_FIT_FILE"]] else ("")) != "") fit_rds_path_of_the_DGM <- file.path(script_dir_use, "real_APMS_CLC_MVOP_fits", (if (exists("inputs") && !is.null(inputs[["APMS_DGM_FIT_FILE"]])) inputs[["APMS_DGM_FIT_FILE"]] else (""))) else fit_rds_path_of_the_DGM <- file.path(script_dir_use, "real_APMS_CLC_MVOP_fits",
                                     "CLC_MVOP_set3_clin_modern_free_corr_lbl0_real_APMS_N7403_iter2000_chains64_no_pooling_LKJ_8_4_4_4_SDx2_PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern_with_loo.rds")
output_dir_of_the_check <- file.path(script_dir_use, "sim_study_CLC_MVOP")
n_datasets_of_the_check <- 1000
base_seed_of_the_check <- 1
res_mc <- fn_run_MC_verification( fit_rds_path = fit_rds_path_of_the_DGM,
                                  output_dir = output_dir_of_the_check,
                                  n_datasets = n_datasets_of_the_check,
                                  base_seed = base_seed_of_the_check,
                                  script_dir = script_dir_use)
cat(sprintf(fmt = "Saved CSV: %s\nSaved TXT: %s\nMax abs diff: %.5f | Inside 95%% CrI: %d / %d\n", res_mc$csv_path, res_mc$txt_path, res_mc$max_abs_diff, res_mc$n_inside_ci, res_mc$n_total_rows))
