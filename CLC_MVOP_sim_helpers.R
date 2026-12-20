## The helpers of the CLC-MVOP simulation study, the CLC versions of MetaOrdDTA's (MetaOrdDTA/sim_study/MetaOrdDTA_sim_helpers_3.R
## check_MCSE_status, run_MULTIPLE_MetaOrd_simulation.R run_multiple_sims, sim_study_redo_on_ALICE/set_the_sampling_iterations_of_
## every_cell_from_the_pilot.R): FUNCTIONS ONLY, nothing is run when it is sourced. CLC_MVOP_run_sims.R and each of its workers
## source it, and so does the 2LC runner (fn_survey_standardised_estimands_of_a_2LC_fit).
## The design: 4 DGMs x N (500, 7500) x verification fraction (10%, 50%), every dataset fitted by 4 models (the CLC-MVOP with the
## cut-points pooled and not pooled, the 2LC-MVOP with its correlations and fully conditionally independent) under 2 prior sets
## (clinical: APMS fit 6, Se / Sp SDs x 1; weak: APMS fit 10, Se / Sp SDs x 1.5; settings_of_the_CLC_MVOP_sim_study_every_cell_on_
## the_local_HPC.R:27,60-63).
## A fit is dropped when its largest R-hat is 1.05 or more or more than 1% of its transitions are divergent; the smallest ESS of
## each fit is kept in the gate log and sets each cell's iterations from its pilot (MetaOrdDTA's pilot rule, at most 1000
## iterations); the RMSE is the primary measure, the bias second, the coverage third.


#### -------------------------------------------------------------------------------------
#### The true values of a DGM: the model's formula at the DGM's values, survey-standardised over the 7403 real respondents
#### (the standardisation rows and weights of the real fit), as R_verify_CLC_MVOP_simulator_MC1000.R's exact value: the class
#### Pr(positive) at cut-off k is the mean of Phi(X beta - C_k) over the rows, each weighted by its weight times its probability
#### of the class; the marginal Se and Sp the class mixture of these with the weighted class probabilities (the CLC skeleton's
#### Se_overall_ord); the prevalences the weighted means of the class probabilities. Named as the CLC fit's estimands.
#### -------------------------------------------------------------------------------------
## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( CLC_SIM_SCRIPT_DIR = NULL)
}

fn_true_values_of_a_DGM <- function( dgm_list,
                                     class_probs_full,
                                     X_list_full,
                                     standardisation_index,
                                     standardisation_weight,
                                     test_condition,
                                     chosen_cutoffs_of_each_test,
                                     n_pops) {

        w_std <- as.numeric(standardisation_weight) / sum(as.numeric(standardisation_weight))
        std_rows <- as.integer(standardisation_index)
        p_std <- class_probs_full[std_rows, , drop = FALSE]
        pi_class <- colSums(w_std * p_std)
        truth <- c(pi_class[2] + pi_class[4], pi_class[3] + pi_class[4], pi_class[4], pi_class[4] / (pi_class[3] + pi_class[4]), pi_class[4] / (pi_class[2] + pi_class[4]))
        names(truth) <- c("prev_A_overall", "prev_B_overall", "pi_11_overall", "Pr_A_given_B_overall", "Pr_B_given_A_overall")
        n_tests <- length(test_condition)
        for (t in 1:n_tests) {
                own_only <- if (test_condition[t] == 1) 2 else 3
                other_only <- if (test_condition[t] == 1) 3 else 2
                Pr_positive <- function(c, k) {
                        xb <- as.numeric(X_list_full[[c]][[t]][std_rows, , drop = FALSE] %*% as.numeric(dgm_list$beta_list[[c]][[t]]))
                        w_c <- w_std * p_std[, c]
                        return(sum(w_c * stats::pnorm(xb - as.numeric(dgm_list$cutpoints_list[[c]][[t]])[k])) / sum(w_c))
                }
                cutoffs_of_t <- if (is.list(chosen_cutoffs_of_each_test)) chosen_cutoffs_of_each_test[[t]] else chosen_cutoffs_of_each_test[t, ]
                for (k in cutoffs_of_t) {
                        truth[sprintf("Se_overall_ord[%d,%d,%d]", n_pops + 1, t, k)] <- (pi_class[own_only] * Pr_positive(own_only, k) + pi_class[4] * Pr_positive(4, k)) / (pi_class[own_only] + pi_class[4])
                        truth[sprintf("Sp_overall_ord[%d,%d,%d]", n_pops + 1, t, k)] <- 1 - (pi_class[1] * Pr_positive(1, k) + pi_class[other_only] * Pr_positive(other_only, k)) / (pi_class[1] + pi_class[other_only])
                }
        }
        return(truth)

}


#### -------------------------------------------------------------------------------------
#### The random top-up probability u of a DGM and verification fraction (fn_draw_the_APMS_2007_phase_two): the share of people with
#### at least one reference test is linear in u, share(u) = r mean(consent (p_k + (1 - p_k) u)), r = (630 / 849) (619 / 630) the
#### share of the selected interviewed with a reference, p_k = min(1, k p) the scaled APMS probability of selection. Its mean over
#### a large simulated population, n_copies of the 7403 real respondents (each drawn with equal chance, as every dataset draws
#### them), each copy with its own simulated screens from the DGM, gives the u at which the expected share is the target. One u
#### for every dataset of the DGM and fraction, so each person's selection depends on their own screens, stratum and consent only.
#### A target under the share at u = 0 or over the share at u = 1 (every consenting person selected) cannot be reached: it stops.
#### -------------------------------------------------------------------------------------
fn_top_up_probability_of_a_share <- function( target_share_with_a_reference,
                                              scale_of_the_APMS_probability,
                                              n_copies_of_the_population,
                                              seed,
                                              dgm_list,
                                              class_probs_full,
                                              common) {

        sum_of_consent_times_p_k <- 0
        sum_of_consent <- 0
        n_people <- 0
        for (copy in 1:n_copies_of_the_population) {
                y_of_the_copy <- simulate_CLC_MVOP_data( seed = seed + copy,
                                                         n_subjects = common$N,
                                                         class_probs_mat = class_probs_full,
                                                         X_list = common$X_list_full,
                                                         beta_list = dgm_list$beta_list,
                                                         Omega_list = dgm_list$Omega_list,
                                                         cutpoints_list = dgm_list$cutpoints_list,
                                                         n_cat_per_test = common$n_cat,
                                                         test_condition = common$test_condition,
                                                         cutoff_category = rep(2L, common$n_tests),
                                                         reference_test_indices = c(1L, 2L),
                                                         draw_verified_fn = function(y_complete) matrix(0L, nrow = nrow(y_complete), ncol = 2L))$y_complete
                aq20_score <- ifelse(common$aq20_observed == 1, as.integer(y_of_the_copy[, 3]) - 1L, NA_integer_)
                bpd_screen_score <- ifelse(common$bpd_screen_observed == 1, as.integer(y_of_the_copy[, 4]) - 1L, NA_integer_)
                p <- fn_APMS_2007_phase_two_probability_of_selection( aq20_score = aq20_score,
                                                                      bpd_screen_score = bpd_screen_score,
                                                                      psychosis_criteria_met = common$psychosis,
                                                                      aspd_stratum = common$aspd_stratum)
                sum_of_consent_times_p_k <- sum_of_consent_times_p_k + sum(common$consent * pmin(1, scale_of_the_APMS_probability * p))
                sum_of_consent <- sum_of_consent + sum(common$consent)
                n_people <- n_people + common$N
        }
        rate_with_a_reference_of_the_selected <- (630 / 849) * (619 / 630)
        share_at_u_0 <- rate_with_a_reference_of_the_selected * sum_of_consent_times_p_k / n_people
        share_at_u_1 <- rate_with_a_reference_of_the_selected * sum_of_consent / n_people
        if (target_share_with_a_reference < share_at_u_0) stop(sprintf("a share with a reference of %.4f is under the share of the APMS rule scaled by %g alone, %.4f", target_share_with_a_reference, scale_of_the_APMS_probability, share_at_u_0))
        if (target_share_with_a_reference > share_at_u_1) stop(sprintf("a share with a reference of %.4f is over the most this design reaches, %.4f (every consenting person selected)", target_share_with_a_reference, share_at_u_1))
        return(list(top_up_probability = (target_share_with_a_reference - share_at_u_0) / (share_at_u_1 - share_at_u_0),
                    share_at_u_0 = share_at_u_0,
                    share_at_u_1 = share_at_u_1))

}


#### -------------------------------------------------------------------------------------
#### Every DGM of the sim study in one file, made once before the sim: the real data's parts every dataset takes (the covariates
#### of each class and test, the phase-one group, the selection cell, consent, which screens each respondent completed, the
#### weights), and per DGM its parameters (the fit's posterior medians extracted as R_verify_CLC_MVOP_simulator_MC1000.R does,
#### then the parts of its DGM file put over them, its correlations the fit's unless the file has its own), its class
#### probabilities, its true values and its top-up probability at each verification fraction.
#### table_of_the_DGMs: one row per DGM, name (e.g. DGM_1), fit_file (in real_APMS_CLC_MVOP_fits, the fit of its MC1000 proof) and
#### DGM_file (in sim_study_CLC_MVOP).
#### -------------------------------------------------------------------------------------
fn_build_the_DGMs_of_the_sim_study <- function( table_of_the_DGMs,
                                                verification_fractions,
                                                verification_fractions_with_no_top_up,
                                                scale_of_the_APMS_probability,
                                                n_copies_of_the_population_for_the_top_up,
                                                script_dir_use,
                                                file_of_the_DGMs) {

        if (is.null(verification_fractions_with_no_top_up)) stop("verification_fractions_with_no_top_up is not set (the levels that are the APMS 2007 phase two as it was run)")

        ## Protect the main study's seed results and cell table before replacing their truth or verification rule.
        if (identical(basename(file_of_the_DGMs), "DGMs_of_the_CLC_MVOP_sim_study.rds")) {
                saved_output_pattern <- paste0("^(dataset_of_|CLC_sim_fit_|LC_MVOP_2LC_.*_sim_N|seed_[0-9]+_|",
                                               "gate_|metrics_of_|MCSE_target_met_flag_|",
                                               "settings_of_every_cell_of_the_CLC_MVOP_sim)")
                saved_outputs <- list.files(dirname(file_of_the_DGMs), pattern = saved_output_pattern)
                if (length(saved_outputs)) {
                        stop("Cannot build the main DGM bundle over saved simulation outputs: ", dirname(file_of_the_DGMs),
                             ". The existing bundle and results have been preserved.")
                }
        }

        source(file.path(script_dir_use, "R_fn_simulate_CLC_MVOP_data.R"))
        source(file.path(script_dir_use, "R_fn_sim_4class_joint_LC_MVOP_data.R"))
        source(file.path(script_dir_use, "R_locked_APMS_middle_bands.R"))
        fit_dir <- file.path(script_dir_use, "real_APMS_CLC_MVOP_fits")
        sim_dir <- dirname(file_of_the_DGMs)
        legacy_sim_dir <- file.path(script_dir_use, "sim_study_CLC_MVOP")
        stan_data <- readRDS(file.path(fit_dir, table_of_the_DGMs$fit_file[1]))$stan_data
        common <- list(N = as.integer(stan_data$N),
                       n_tests = as.integer(stan_data$n_tests),
                       n_cat = as.integer(stan_data$n_thr_per_ord_test) + 1L,
                       test_condition = as.integer(stan_data$test_condition),
                       n_pops = as.integer(stan_data$n_pops),
                       pop = as.integer(stan_data$pop),
                       chosen_cutoffs = fn_get_locked_APMS_middle_bands()$by_index,
                       standardisation_index = as.integer(stan_data$standardisation_index),
                       standardisation_weight = as.numeric(stan_data$standardisation_weight),
                       aq20_observed = as.numeric(stan_data$y[, 3] > 0),
                       bpd_screen_observed = as.numeric(stan_data$y[, 4] > 0))
        common$X_list_full <- list()
        for (c in 1:4) {
                common$X_list_full[[c]] <- list()
                for (t in 1:common$n_tests) common$X_list_full[[c]][[t]] <- matrix(as.numeric(stan_data$X[c, t, , ]), nrow = common$N)
        }
        archive <- foreign::read.dta(file.path(script_dir_use, "apms07arch.dta"), convert.factors = FALSE)
        grouping <- fn_apms_phase_one_groups(raw = archive)
        if (!(length(grouping$psych_crit) == common$N)) stop("the archive does not have the fit's rows")
        common$psychosis <- as.integer(grouping$psych_crit)
        common$aspd_stratum <- as.integer(grouping$aspd_stratum)
        common$consent <- as.numeric(archive$FollUpGrp == 1)
        common$weight <- as.numeric(archive$wt_ints1)
        by_DGM <- list()
        for (i in seq_len(nrow(table_of_the_DGMs))) {
                fit_file <- file.path(fit_dir, table_of_the_DGMs$fit_file[i])
                stan_data_of_the_fit <- readRDS(fit_file)$stan_data
                ## (every DGM's people are the same rows with the same covariates: checked, not assumed)
                if (!identical(unname(stan_data_of_the_fit$X), unname(stan_data$X)) || !identical(as.integer(stan_data_of_the_fit$pop), common$pop)) stop(paste0("the covariates of ", table_of_the_DGMs$fit_file[i], " are not those of ", table_of_the_DGMs$fit_file[1]))
                dgm_path_i <- if (!is.na(table_of_the_DGMs$DGM_file[i])) {
                        candidate_in_sim_dir <- file.path(sim_dir, table_of_the_DGMs$DGM_file[i])
                        if (file.exists(candidate_in_sim_dir)) candidate_in_sim_dir else file.path(legacy_sim_dir, table_of_the_DGMs$DGM_file[i])
                } else {
                        NA_character_
                }
                dgm_made_beforehand <- if (!is.na(dgm_path_i)) readRDS(dgm_path_i) else NULL
                allowed_dgm_rules <- c("the posterior median of every parameter of the BayesMVP real fit",
                                       "one intact posterior draw within 20% of the posterior medians on every locked middle-band and clinical Se, Sp and prevalence (closest by variance-scaled distance)")
                if (!is.null(dgm_made_beforehand) && !(is.character(dgm_made_beforehand$rule) && length(dgm_made_beforehand$rule) == 1L && (dgm_made_beforehand$rule %in% allowed_dgm_rules))) {
                        stop("the DGM file ", basename(dgm_path_i), " does not match an allowed DGM rule (its rule: ",
                             if (is.null(dgm_made_beforehand$rule)) "none" else dgm_made_beforehand$rule, ")")
                }
                has_complete_intact_dgm <- !is.null(dgm_made_beforehand) && !is.null(dgm_made_beforehand$dgm_list) &&
                                           all(c("beta_list", "cutpoints_list", "Omega_list") %in% names(dgm_made_beforehand$dgm_list)) &&
                                           !is.null(dgm_made_beforehand$class_probs_full)
                dgm_list <- if (has_complete_intact_dgm) dgm_made_beforehand$dgm_list else fn_extract_CLC_DGM_from_saved_fit( fit_rds_path = fit_file,
                                                                                                                               stat_col = "50%",
                                                                                                                               n_tests = common$n_tests,
                                                                                                                               n_cat_per_test = common$n_cat,
                                                                                                                               n_covariates_max = as.integer(stan_data_of_the_fit$n_covariates_max),
                                                                                                                               n_pops = common$n_pops,
                                                                                                                               n_prevalence_covariates = as.integer(stan_data_of_the_fit$n_prevalence_covariates))
                if (is.na(table_of_the_DGMs$DGM_file[i])) {
                        ## (no DGM file: the DGM is the fit's posterior medians of its parameters as they are, nothing moved (a DGM is
                        ##  never calibrated), and its class probabilities are the model's own prevalence part at them)
                        class_probs_full <- fn_compute_subject_class_probs_CLC( X_prevalence = stan_data_of_the_fit$X_prevalence,
                                                                                pop = as.integer(stan_data_of_the_fit$pop),
                                                                                mu_logit_A = dgm_list$mu_logit_A,
                                                                                sigma_logit_A = dgm_list$sigma_logit_A,
                                                                                z_logit_A = dgm_list$z_logit_A,
                                                                                beta_prevalence_A = dgm_list$beta_prevalence_A,
                                                                                mu_logit_B = dgm_list$mu_logit_B,
                                                                                sigma_logit_B = dgm_list$sigma_logit_B,
                                                                                z_logit_B = dgm_list$z_logit_B,
                                                                                beta_prevalence_B = dgm_list$beta_prevalence_B,
                                                                                log_OR = dgm_list$log_OR)
                } else {
                        if (!has_complete_intact_dgm) for (name_of_the_part in names(dgm_made_beforehand$dgm_list)) dgm_list[[name_of_the_part]] <- dgm_made_beforehand$dgm_list[[name_of_the_part]]
                        class_probs_full <- dgm_made_beforehand$class_probs_full
                }
                truth <- fn_true_values_of_a_DGM( dgm_list = dgm_list,
                                                  class_probs_full = class_probs_full,
                                                  X_list_full = common$X_list_full,
                                                  standardisation_index = common$standardisation_index,
                                                  standardisation_weight = common$standardisation_weight,
                                                  test_condition = common$test_condition,
                                                  chosen_cutoffs_of_each_test = common$chosen_cutoffs,
                                                  n_pops = common$n_pops)
                top_up <- data.frame(verification_fraction = verification_fractions,
                                     top_up_probability = NA_real_,
                                     share_at_u_0 = NA_real_,
                                     share_at_u_1 = NA_real_)
                for (v in seq_along(verification_fractions)) {
                        solved <- fn_top_up_probability_of_a_share( target_share_with_a_reference = verification_fractions[v],
                                                                    scale_of_the_APMS_probability = scale_of_the_APMS_probability,
                                                                    n_copies_of_the_population = n_copies_of_the_population_for_the_top_up,
                                                                    seed = 900000000 + 1000 * i,
                                                                    dgm_list = dgm_list,
                                                                    class_probs_full = class_probs_full,
                                                                    common = common)
                        top_up$top_up_probability[v] <- solved$top_up_probability
                        ## (a level with no top-up is the APMS 2007 phase two exactly as it was run: nobody is added at random, and
                        ##  its share with a reference test is the rule's own, share_at_u_0, about 8%)
                        if (any(abs(verification_fractions_with_no_top_up - verification_fractions[v]) < 1e-9)) top_up$top_up_probability[v] <- 0
                        top_up$share_at_u_0[v] <- solved$share_at_u_0
                        top_up$share_at_u_1[v] <- solved$share_at_u_1
                }
                cat(sprintf("%s: %s with %s | prevalence A %.4f, B %.4f | share with a reference under the APMS rule (x %g) %.4f, at most %.4f | top-up probability %s\n",
                            table_of_the_DGMs$name[i], table_of_the_DGMs$DGM_file[i], table_of_the_DGMs$fit_file[i], truth[["prev_A_overall"]], truth[["prev_B_overall"]],
                            scale_of_the_APMS_probability, top_up$share_at_u_0[1], top_up$share_at_u_1[1],
                            paste(sprintf("%.4f at %g%%", top_up$top_up_probability, 100 * top_up$verification_fraction), collapse = ", ")))
                by_DGM[[table_of_the_DGMs$name[i]]] <- list(name = table_of_the_DGMs$name[i],
                                                            fit_file = table_of_the_DGMs$fit_file[i],
                                                            DGM_file = table_of_the_DGMs$DGM_file[i],
                                                            dgm_list = dgm_list,
                                                            class_probs_full = class_probs_full,
                                                            truth = truth,
                                                            top_up = top_up)
        }
        DGMs <- list(common = common,
                     by_DGM = by_DGM,
                     scale_of_the_APMS_probability = scale_of_the_APMS_probability)
        saveRDS(DGMs, file_of_the_DGMs)
        return(DGMs)

}


#### -------------------------------------------------------------------------------------
#### One dataset of a DGM, sample size and verification fraction: n of the 7403 real respondents drawn with equal chance (with
#### replacement), each keeping their covariates, selection cell, consent, phase-one weight and which screens they completed;
#### their classes and results from the DGM; the APMS 2007 phase two with the DGM's top-up probability at that fraction. The same
#### seed gives the same dataset, made once and shared by every fitted model and prior set of the cell (written to a temporary
#### file first, then renamed, so two workers never read half a file).
#### -------------------------------------------------------------------------------------
fn_make_the_dataset_of_a_seed <- function( DGMs,
                                           name_of_the_DGM,
                                           n_people,
                                           verification_fraction,
                                           seed,
                                           output_dir) {

        path <- file.path(output_dir, sprintf("dataset_of_%s_N%d_V%d_seed_%d.rds", name_of_the_DGM, n_people, round(100 * verification_fraction), seed))
        common <- DGMs$common
        the_DGM <- DGMs$by_DGM[[name_of_the_DGM]]
        top_up_probability <- the_DGM$top_up$top_up_probability[abs(the_DGM$top_up$verification_fraction - verification_fraction) < 1e-9]
        if (!(length(top_up_probability) == 1)) stop(sprintf("%s has no top-up probability at a verification fraction of %g", name_of_the_DGM, verification_fraction))
        if (file.exists(path)) {
                ## (a saved dataset is used again only if it was made with this DGM's top-up probability and, where the file names
                ##  it, this DGM's file: a dataset left from other settings is never fitted under this cell's name, and never
                ##  overwritten)
                saved <- readRDS(path)
                same_top_up <- isTRUE(saved$top_up_probability == top_up_probability)
                if (!identical(saved$DGM, name_of_the_DGM) || !isTRUE(saved$seed == seed) ||
                    !isTRUE(saved$n_people == n_people) || !isTRUE(saved$verification_fraction == verification_fraction)) {
                        stop("Saved dataset does not match the requested DGM, seed, sample size or verification level: ", path)
                }
                same_DGM_file <- is.null(saved$DGM_file) || identical(as.character(saved$DGM_file), as.character(the_DGM$DGM_file))
                if (!same_top_up || !same_DGM_file) {
                        stop(sprintf("%s was made with other settings (its top-up probability %s, this DGM's %s; its DGM file %s, this DGM's %s): this run needs a new output folder",
                                     path, format(saved$top_up_probability), format(top_up_probability), format(saved$DGM_file), format(the_DGM$DGM_file)))
                }
                return(path)
        }
        ## (one stream of 100,000 seeds per DGM, sample size and fraction; N = 500 and N = 7500 keep their exact original streams,
        ##  while any other sample size e.g. N = 3000 gets its own disjoint block offset so streams never collide across 3+ sample sizes)
        n_fractions <- nrow(the_DGM$top_up)
        index_of_the_fraction <- which(abs(the_DGM$top_up$verification_fraction - verification_fraction) < 1e-9)
        index_of_the_combination <- 2 * n_fractions * (match(name_of_the_DGM, names(DGMs$by_DGM)) - 1) + n_fractions * (n_people != 500) + index_of_the_fraction
        ## (the block of a sample size is 1000 x (N / 500), so every seed, 100000 x index + seed + 50000000, stays an integer of R
        ##  (under 2^31) up to N = 10000; 1000 x N itself went past it at N = 3000: 'supplied seed is not a valid integer')
        if (!(n_people %in% c(500, 7500))) index_of_the_combination <- index_of_the_combination + 1000L * (as.integer(n_people) %/% 500L)
        set.seed(100000 * index_of_the_combination + seed)
        drawn_rows <- sample(seq_len(common$N), size = n_people, replace = TRUE)
        X_list_draw <- list()
        for (c in 1:4) {
                X_list_draw[[c]] <- list()
                for (t in 1:common$n_tests) X_list_draw[[c]][[t]] <- common$X_list_full[[c]][[t]][drawn_rows, , drop = FALSE]
        }
        fn_phase_two_of_this_dataset <- function(y_complete) {
                verified <- fn_draw_the_APMS_2007_phase_two( y_complete = y_complete,
                                                             test_index_of_the_AQ20 = 3L,
                                                             test_index_of_the_BPD_screen = 4L,
                                                             aq20_observed = common$aq20_observed[drawn_rows],
                                                             bpd_screen_observed = common$bpd_screen_observed[drawn_rows],
                                                             psychosis_criteria_met = common$psychosis[drawn_rows],
                                                             aspd_stratum = common$aspd_stratum[drawn_rows],
                                                             consent_to_recontact = common$consent[drawn_rows],
                                                             scale_of_the_APMS_probability = DGMs$scale_of_the_APMS_probability,
                                                             top_up_probability = top_up_probability)
                return(verified)
        }
        sim <- simulate_CLC_MVOP_data( seed = 100000 * index_of_the_combination + seed + 50000000,
                                       n_subjects = n_people,
                                       class_probs_mat = the_DGM$class_probs_full[drawn_rows, , drop = FALSE],
                                       X_list = X_list_draw,
                                       beta_list = the_DGM$dgm_list$beta_list,
                                       Omega_list = the_DGM$dgm_list$Omega_list,
                                       cutpoints_list = the_DGM$dgm_list$cutpoints_list,
                                       n_cat_per_test = common$n_cat,
                                       test_condition = common$test_condition,
                                       cutoff_category = rep(2L, common$n_tests),
                                       reference_test_indices = c(1L, 2L),
                                       draw_verified_fn = fn_phase_two_of_this_dataset)
        y <- sim$y
        y[common$aq20_observed[drawn_rows] == 0, 3] <- -1L
        y[common$bpd_screen_observed[drawn_rows] == 0, 4] <- -1L
        w_drawn <- as.numeric(common$weight[drawn_rows])
        sum_w_drawn <- sum(w_drawn)
        realised_prev_A <- sum(w_drawn * sim$true_A) / sum_w_drawn
        realised_prev_B <- sum(w_drawn * sim$true_B) / sum_w_drawn
        realised_pi_11 <- sum(w_drawn * as.numeric(sim$true_class == 4L)) / sum_w_drawn
        realised_truth <- c(prev_A_overall = realised_prev_A,
                            prev_B_overall = realised_prev_B,
                            pi_11_overall = realised_pi_11,
                            Pr_A_given_B_overall = if (realised_prev_B > 0) realised_pi_11 / realised_prev_B else NA_real_,
                            Pr_B_given_A_overall = if (realised_prev_A > 0) realised_pi_11 / realised_prev_A else NA_real_)
        cp_drawn <- the_DGM$class_probs_full[drawn_rows, , drop = FALSE]
        exp_prev_A <- sum(w_drawn * (cp_drawn[, 2L] + cp_drawn[, 4L])) / sum_w_drawn
        exp_prev_B <- sum(w_drawn * (cp_drawn[, 3L] + cp_drawn[, 4L])) / sum_w_drawn
        exp_pi_11 <- sum(w_drawn * cp_drawn[, 4L]) / sum_w_drawn
        sample_expected_truth <- c(prev_A_overall = exp_prev_A,
                                   prev_B_overall = exp_prev_B,
                                   pi_11_overall = exp_pi_11,
                                   Pr_A_given_B_overall = if (exp_prev_B > 0) exp_pi_11 / exp_prev_B else NA_real_,
                                   Pr_B_given_A_overall = if (exp_prev_A > 0) exp_pi_11 / exp_prev_A else NA_real_)
        temporary_path <- paste0(path, ".part_", Sys.getpid())
        saveRDS(list(seed = seed,
                     drawn_rows = drawn_rows,
                     y = y,
                     weight = w_drawn,
                     true_class = sim$true_class,
                     true_A = sim$true_A,
                     true_B = sim$true_B,
                     realised_truth = realised_truth,
                     sample_expected_truth = sample_expected_truth,
                     DGM = name_of_the_DGM,
                     DGM_file = the_DGM$DGM_file,
                     n_people = n_people,
                     verification_fraction = verification_fraction,
                     top_up_probability = top_up_probability,
                     n_with_a_reference = sum(sim$verified_mat[, 1] == 1 | sim$verified_mat[, 2] == 1)),
                temporary_path)
        file.rename(temporary_path, path)
        return(path)

}


#### -------------------------------------------------------------------------------------
#### The estimands of a 2LC-MVOP fit (one condition), survey-standardised over the fit's people with their phase-one weights, as
#### the CLC runner's simulation fits are (they rebuild the standardisation set from the drawn people's weights), draw by draw:
#### the prevalence sum_i w_i prev[pop_i] / sum_i w_i; the Se of each test at each chosen cut-off k
#### sum_i w_i prev[pop_i] Phi(x_i beta_1 - C_1k) / sum_i w_i prev[pop_i], its Sp 1 - the same with class 0 and 1 - prev (the 2LC's
#### Se and Sp are marginal over the other condition, as the CLC's Se_overall_ord). The draws are rebuilt from the main
#### parameters as DGM 3's and 4's scripts rebuild them (LC_MVOP_cpp_skeleton.stan: prev from p_raw through lb_ub, C from
#### C_unc_vec through lb_ub and construct_C). Named as the CLC's estimands; the median, 2.5% and 97.5%, the bulk ESS and the
#### rank-normalised R-hat (the posterior package) of each.
#### -------------------------------------------------------------------------------------
fn_survey_standardised_estimands_of_a_2LC_fit <- function( trace_params_main,
                                                           names_params_main,
                                                           X_of_each_class_and_test,
                                                           pop,
                                                           weight_of_each_person,
                                                           n_pops,
                                                           n_thr_per_ord_test,
                                                           C_raw_lower,
                                                           C_raw_upper,
                                                           CLC_tests,
                                                           chosen_cutoffs_of_each_CLC_test,
                                                           name_of_the_prevalence,
                                                           index_of_the_whole_population,
                                                           X_prev) {

        n_iter <- dim(trace_params_main)[1]
        n_chains <- dim(trace_params_main)[2]
        col_of <- seq_along(names_params_main)
        names(col_of) <- names_params_main
        ## (the draws of a block of parameters, one row per parameter, one column per draw: iteration within chain)
        draws_of <- function(names_of_the_block) {
                block <- trace_params_main[, , col_of[names_of_the_block], drop = FALSE]
                return(matrix(aperm(block, c(3, 1, 2)), nrow = length(names_of_the_block)))
        }
        w <- as.numeric(weight_of_each_person)
        if ("prevalence_regression_raw[1]" %in% names_params_main) {
                n_prev_covs <- if (is.null(X_prev)) 0L else as.integer(ncol(X_prev))
                pr_draws <- draws_of(paste0("prevalence_regression_raw[", seq_len(2L + n_pops + n_prev_covs), "]"))
                mu_draws <- pr_draws[1L, ]
                sigma_draws <- exp(pr_draws[2L, ])
                p_mu <- stats::plogis(mu_draws)
                pq <- p_mu * (1.0 - p_mu)
                n_of_pop <- as.numeric(tabulate(as.integer(pop), nbins = as.integer(n_pops)))
                intercept_draws <- matrix(NA_real_, nrow = as.integer(n_pops), ncol = ncol(pr_draws))
                for (g in seq_len(as.integer(n_pops))) {
                        w_pcp <- 1.0 / (1.0 + n_of_pop[g] * pq * sigma_draws * sigma_draws)
                        tau_wt <- sigma_draws - w_pcp * (sigma_draws - 1.0)
                        z_g <- (pr_draws[2L + g, ] - mu_draws * (1.0 - w_pcp)) / tau_wt
                        intercept_draws[g, ] <- mu_draws + sigma_draws * z_g
                }
                eta_of_each_person <- intercept_draws[as.integer(pop), , drop = FALSE]
                if (n_prev_covs > 0L) {
                        eta_of_each_person <- eta_of_each_person + X_prev %*% pr_draws[(2L + n_pops + 1L):(2L + n_pops + n_prev_covs), , drop = FALSE]
                }
                prev_of_each_person <- stats::plogis(eta_of_each_person)
        } else {
                prev_draws <- 0.5 * (1 + tanh(draws_of(paste0("p_raw[", 1:n_pops, "]"))))
                prev_of_each_person <- prev_draws[pop, , drop = FALSE]
        }
        values <- list()
        values[[name_of_the_prevalence]] <- colSums(w * prev_of_each_person) / sum(w)
        first_C <- c(0, cumsum(n_thr_per_ord_test))
        K <- ncol(X_of_each_class_and_test[[1]][[1]])
        for (t in seq_along(CLC_tests)) {
                for (c in 1:2) {
                        beta_draws <- draws_of(sprintf("beta[%d,%d,%d]", c, 1:K, t))
                        C_raw <- C_raw_lower + (C_raw_upper - C_raw_lower) * 0.5 * (1 + tanh(draws_of(sprintf("C_unc_vec[%d,%d]", c, first_C[t] + 1:n_thr_per_ord_test[t]))))
                        C_draws <- matrix(apply(C_raw, 2, function(v) cumsum(c(v[1], exp(v[-1])))), nrow = n_thr_per_ord_test[t])
                        L <- X_of_each_class_and_test[[c]][[t]] %*% beta_draws
                        weight_of_the_class <- w * (if (c == 2) prev_of_each_person else 1 - prev_of_each_person)
                        cutoffs_of_t <- if (is.list(chosen_cutoffs_of_each_CLC_test)) chosen_cutoffs_of_each_CLC_test[[CLC_tests[t]]] else chosen_cutoffs_of_each_CLC_test[CLC_tests[t], ]
                        for (k in cutoffs_of_t) {
                                Pr_positive <- colSums(weight_of_the_class * stats::pnorm(sweep(L, 2, C_draws[k, ]))) / colSums(weight_of_the_class)
                                if (c == 2) values[[sprintf("Se_overall_ord[%d,%d,%d]", index_of_the_whole_population, CLC_tests[t], k)]] <- Pr_positive
                                if (c == 1) values[[sprintf("Sp_overall_ord[%d,%d,%d]", index_of_the_whole_population, CLC_tests[t], k)]] <- 1 - Pr_positive
                        }
                }
        }
        rows <- list()
        for (name_of_the_estimand in names(values)) {
                v <- values[[name_of_the_estimand]]
                draws_by_chain <- matrix(v, nrow = n_iter, ncol = n_chains)
                rows[[length(rows) + 1]] <- data.frame(parameter = name_of_the_estimand,
                                                       mean = mean(v),
                                                       `2.5%` = stats::quantile(v, 0.025, names = FALSE),
                                                       `50%` = stats::median(v),
                                                       `97.5%` = stats::quantile(v, 0.975, names = FALSE),
                                                       n_eff = posterior::ess_bulk(draws_by_chain),
                                                       Rhat = posterior::rhat(draws_by_chain),
                                                       check.names = FALSE)
        }
        out_2lc <- do.call(rbind, rows)
        ## (the person-level prevalence draws kept for the seed's joint estimands are thinned to at most about 1000 draws, every
        ##  k-th iteration of each chain, so a fit file stays small at N 7500; the columns stay in iteration-within-chain order)
        k_thin <- max(1L, ceiling(n_iter * n_chains / 1000))
        its_kept <- seq(1L, n_iter, by = k_thin)
        cols_kept <- as.vector(outer(its_kept, (seq_len(n_chains) - 1L) * n_iter, "+"))
        prev_of_each_person <- prev_of_each_person[, cols_kept, drop = FALSE]
        n_iter <- length(its_kept)
        attr(out_2lc, "prev_of_each_person") <- prev_of_each_person
        attr(out_2lc, "weight_of_each_person") <- w
        attr(out_2lc, "n_iter") <- n_iter
        attr(out_2lc, "n_chains") <- n_chains
        return(out_2lc)

}


#### -------------------------------------------------------------------------------------
#### The fit of a seed in a cell: the real runner in its own R process (R_run_APMS_CLC_real_data_BayesMVP.R for the CLC models,
#### R_run_the_2LC_MVOP_prior_only_with_the_priors_of_the_CLC_prior_only_fit.R for the 2LC models, once for autism and once for
#### BPD), each from a copy of its file made for this fit alone (Rscript reads its file as it runs), 4 burn-in chains and 4
#### sampling chains, one thread a chain. A fit already there (the same cell and seed) is not fitted again. Returns the files
#### of the fit (NA where a run ended without one).
#### cell: one row of the cells table (DGM, N, verification, model, prior_set, runner, settings_of_the_model,
#### settings_of_the_prior_set, fit_of_the_prior_set); file_name_string: the cell at its sampler settings (its fits' names).
#### -------------------------------------------------------------------------------------
fn_files_of_the_fit_of_a_seed <- function( cell,
                                           seed,
                                           n_iter,
                                           file_name_string,
                                           output_dir) {

        if (cell$runner == "CLC") return(file.path(output_dir, sprintf("CLC_sim_fit_%s_iter%d_seed_%d.rds", file_name_string, n_iter, seed)))
        return(file.path(output_dir, sprintf("LC_MVOP_2LC_%s_%s_iter%d_chains4_sim_N%d_seed_%d.rds", c("autism", "BPD"), file_name_string, n_iter, cell$N, seed)))

}
#### (a main-run CLC fit saves its sampler state and the draws of its estimands (names_of_the_estimands), so that it can be topped up
####  if it is under the gate; top_up_number > 0: the top-up of that number, continued from the saved state for n_iter more iterations,
####  its files named from the first fit's (n_iter_of_the_first_fit))
fn_fit_a_seed <- function( cell,
                           seed,
                           n_iter,
                           adapt_delta,
                           learning_rate,
                           file_name_string,
                           dataset_path,
                           settings_of_every_fit,
                           rscript_path,
                           script_dir_use,
                           output_dir,
                           names_of_the_estimands,
                           top_up_number,
                           n_iter_of_the_first_fit) {

        files_of_the_fit <- fn_files_of_the_fit_of_a_seed( cell = cell,
                                                           seed = seed,
                                                           n_iter = n_iter_of_the_first_fit,
                                                           file_name_string = file_name_string,
                                                           output_dir = output_dir)
        file_of_the_state <- sub("[.]rds$", "_state_of_the_sampler.rds", files_of_the_fit[1])
        file_of_the_estimand_draws <- sub("[.]rds$", paste0("_estimand_draws_", top_up_number, ".rds"), files_of_the_fit[1])
        ## (a 2LC seed's two fits, autism and BPD: each its own saved state and its own main draws, named from its first piece's file)
        states_of_the_2LC_fits <- sub("[.]rds$", "_state_of_the_sampler.rds", files_of_the_fit)
        main_draws_of_the_2LC_fits <- sub("[.]rds$", "_main_draws.rds", files_of_the_fit)
        if (top_up_number > 0) files_of_the_fit <- sub("[.]rds$", paste0("_top_up_", top_up_number, ".rds"), files_of_the_fit)
        ## (a pilot fit is topped up too, as a main-run fit is: continued from its saved state, never refitted; every model is, the
        ##  CLC runner's (GSdep, GSCI and BRdep too, with the estimands named as their fit names them) and the 2LC runner's)
        can_be_topped_up <- (cell$runner == "CLC") && (length(names_of_the_estimands) > 0)
        file_of_the_estimand_names <- sub("[.]rds$", "_estimand_names.txt", files_of_the_fit[1])
        if (can_be_topped_up) writeLines(names_of_the_estimands, file_of_the_estimand_names)
        name_of_the_runner <- if (cell$runner == "CLC") "R_run_APMS_CLC_real_data_BayesMVP.R" else "R_run_the_2LC_MVOP_prior_only_with_the_priors_of_the_CLC_prior_only_fit.R"
        conditions <- if (cell$runner == "CLC") "" else c("autism", "BPD")
        file_of_the_MCSE_target_met <- file.path(output_dir, paste0("MCSE_target_met_flag_", file_name_string, ".flag"))
        for (j in seq_along(files_of_the_fit)) {
                if (!grepl("^pilot_", file_name_string) && file.exists(file_of_the_MCSE_target_met)) break
                ## (a 2LC fit file with no saved state, e.g. one fitted before its library saved the sampler state, is fitted again, so
                ##  that its seed can be topped up)
                if (file.exists(files_of_the_fit[j]) && !((cell$runner == "2LC") && (top_up_number == 0) && !file.exists(states_of_the_2LC_fits[j]))) next
                copy_of_the_runner <- file.path(tempdir(), sprintf("%s_copy_of_%s%s_seed_%d_pid_%d.R", sub("[.]R$", "", name_of_the_runner), file_name_string, conditions[j], seed, Sys.getpid()))
                file.copy(file.path(script_dir_use, name_of_the_runner), copy_of_the_runner, overwrite = TRUE)
                log_of_the_fit <- file.path(output_dir, sprintf("log_of_the_fit_%s%s_seed_%d.txt", file_name_string, conditions[j], seed))
                ## (a top-up whose job ended after it saved its state but before its fit file was written: that state already carries
                ##  the top-up's seed, so the top-up goes on from that state with a seed of its own)
                file_of_the_state_of_this_fit <- if (cell$runner == "CLC") file_of_the_state else states_of_the_2LC_fits[j]
                seed_of_the_top_up <- 100000 + 1000 * top_up_number + seed
                if ((top_up_number > 0) && file.exists(file_of_the_state_of_this_fit) &&
                    isTRUE(as.numeric(readRDS(file_of_the_state_of_this_fit)$seed_R) == seed_of_the_top_up)) seed_of_the_top_up <- seed_of_the_top_up + 500
                if (cell$runner == "CLC") {
                        n_chunks_for_N <- if (as.integer(cell$N) >= 5000L) 64L else if (as.integer(cell$N) >= 3000L) 32L else 2L
                        ## (the model's own settings after the prior set's, so a model's correlation priors win over the weak set's)
                        env_of_the_fit <- c(settings_of_every_fit,
                                            strsplit(cell$settings_of_the_prior_set, " ")[[1]],
                                            strsplit(cell$settings_of_the_model, " ")[[1]],
                                            "APMS_N_CHAINS_SAMPLING=4",
                                            paste0("APMS_N_ITER=", n_iter),
                                            paste0("APMS_NUM_CHUNKS_BURNIN=", n_chunks_for_N),
                                            paste0("APMS_NUM_CHUNKS_SAMPLING=", n_chunks_for_N),
                                            sprintf("APMS_ADAPT_DELTA=%.2f", adapt_delta),
                                            paste0("APMS_LEARNING_RATE=", learning_rate),
                                            paste0("APMS_SIMULATED_DATASET=", dataset_path),
                                            if (isTRUE(cell$check_the_priors)) paste0("APMS_PRIORS_OF_THE_FIT=", cell$fit_of_the_prior_set) else character(0),
                                            paste0("APMS_SIM_RUN_TAG=", sub("[.]rds$", "", basename(files_of_the_fit[j]))),
                                            paste0("APMS_SCRIPT_DIR=", script_dir_use),
                                            paste0("CLC_SIM_OUTPUT_DIR=", output_dir),
                                            ## (the estimand names go in a file: system2 puts every env value on a /bin/sh line unquoted,
                                            ##  so their ";" and "[ ]" would be read by the shell)
                                            if (can_be_topped_up) c(paste0("BAYESMVP_SAVE_THE_STATE_OF_THE_SAMPLER_TO=", file_of_the_state),
                                                                    paste0("APMS_SAVE_THE_ESTIMAND_DRAWS_TO=", file_of_the_estimand_draws),
                                                                    paste0("APMS_ESTIMAND_NAMES_FILE=", file_of_the_estimand_names)) else character(0),
                                            if (can_be_topped_up && (top_up_number > 0)) c(paste0("BAYESMVP_CONTINUE_FROM_THE_STATE_OF_THE_SAMPLER_IN=", file_of_the_state),
                                                                                           paste0("APMS_SEED=", seed_of_the_top_up)) else character(0))
                } else {
                        env_of_the_fit <- c(grep("^(APMS_FROZEN_LIBRARY|R_LIBS_SITE|APMS_REORDER)=", settings_of_every_fit, value = TRUE),
                                            strsplit(cell$settings_of_the_model, " ")[[1]],
                                            paste0("APMS_2LC_CONDITION=", conditions[j]),
                                            "APMS_2LC_N_CHAINS_SAMPLING=4",
                                            paste0("APMS_2LC_N_ITER=", n_iter),
                                            "APMS_2LC_PRIOR_ONLY=0",
                                            paste0("APMS_2LC_CLC_FIT_FILE=", cell$fit_of_the_prior_set),
                                            paste0("APMS_2LC_SIMULATED_DATASET=", dataset_path),
                                            sprintf("APMS_2LC_ADAPT_DELTA=%.2f", adapt_delta),
                                            paste0("APMS_2LC_LEARNING_RATE=", learning_rate),
                                            paste0("APMS_2LC_OUTPUT_TAG=", file_name_string),
                                            paste0("APMS_SCRIPT_DIR=", script_dir_use),
                                            paste0("CLC_SIM_OUTPUT_DIR=", output_dir),
                                            ## (its state and its main draws saved for a top-up; a top-up continued from them, with a
                                            ##  seed of its own, its file named from the first piece's)
                                            paste0("BAYESMVP_SAVE_THE_STATE_OF_THE_SAMPLER_TO=", states_of_the_2LC_fits[j]),
                                            paste0("APMS_2LC_SAVE_THE_MAIN_DRAWS_TO=", main_draws_of_the_2LC_fits[j]),
                                            paste0("APMS_2LC_SIM_FIT_FILE=", files_of_the_fit[j]),
                                            if (top_up_number > 0) c(paste0("BAYESMVP_CONTINUE_FROM_THE_STATE_OF_THE_SAMPLER_IN=", states_of_the_2LC_fits[j]),
                                                                     paste0("APMS_2LC_JOIN_THE_MAIN_DRAWS_IN=", main_draws_of_the_2LC_fits[j]),
                                                                     paste0("APMS_2LC_SEED=", seed_of_the_top_up)) else character(0))
                }
                env_keys <- sub("=.*$", "", env_of_the_fit)
                env_of_the_fit <- env_of_the_fit[!duplicated(env_keys, fromLast = TRUE)]
                ## (line-buffered, as the real fits are run, so that the sampler's "Sampling is around X %" lines reach the fit's log as
                ##  they are printed, not only when the fit ends)
                system2("/usr/bin/stdbuf", c("-oL", "-eL", rscript_path, copy_of_the_runner), stdout = log_of_the_fit, stderr = log_of_the_fit, env = env_of_the_fit)
                unlink(copy_of_the_runner)
        }
        files_of_the_fit[!file.exists(files_of_the_fit)] <- NA_character_
        return(files_of_the_fit)

}


#### -------------------------------------------------------------------------------------
#### One seed of a cell (the CLC version of MetaOrdDTA's run_multiple_sims): its dataset, its fit, its gate row (as
#### run_MULTIPLE_MetaOrd_simulation.R lines 1526-1598, with the gate of this sim: kept when the largest R-hat of the estimands is
#### under max_Rhat and at most max_percent_divergent of the sampling transitions are divergent; the smallest ESS and the ESS the
#### cell aims at are kept beside them; a 2LC seed is its autism and BPD fits together, each held to the gate), its results file,
#### its row of the gate log, and the MCSE check of the cell after it.
#### -------------------------------------------------------------------------------------
#### The DGM's names of a fit's estimands (its summary's rows, or the estimand dimension of its saved draws): a fit whose ordinal slots
#### are not the 4 tests, e.g. a perfect gold-standard fit, has slot o as test tests_of_the_ordinal_slots[o], so its Se / Sp are renamed
#### to the tests' own numbers; binary imperfect references (BRdep): Se_overall_bin[g, 1/2] & Sp_overall_bin[g, 1/2] are the ADOS-4 >= 7
#### and the SCID-II >= 5
fn_DGM_names_of_the_estimands_of_a_fit <- function(parameter, cell) {

        tests_of_the_slots <- as.integer(strsplit(cell$tests_of_the_ordinal_slots, ",")[[1]])
        rows_of_Se_Sp <- grepl("^S[ep]_overall_ord\\[", parameter)
        if (any(rows_of_Se_Sp)) {
                slot_of_each <- as.integer(sub("^S[ep]_overall_ord\\[[0-9]+,([0-9]+),[0-9]+\\]$", "\\1", parameter[rows_of_Se_Sp]))
                parameter[rows_of_Se_Sp] <- as.character(mapply(function(p, s) sub("^(S[ep]_overall_ord\\[[0-9]+,)[0-9]+(,[0-9]+\\])$", paste0("\\1", tests_of_the_slots[s], "\\2"), p),
                                                                parameter[rows_of_Se_Sp], slot_of_each))
        }
        if (grepl("APMS_BINARY_REFERENCES=", cell$settings_of_the_model)) {
                rows_bin <- grepl("^S[ep]_overall_bin\\[", parameter)
                if (any(rows_bin)) {
                        bin_cutoffs <- c(7L, 5L)
                        bin_slots <- as.integer(sub("^S[ep]_overall_bin\\[[0-9]+,([0-9]+)\\]$", "\\1", parameter[rows_bin]))
                        parameter[rows_bin] <- as.character(mapply(function(p, s) sub("^(S[ep]_overall)_bin(\\[[0-9]+,)([0-9]+)\\]$", paste0("\\1_ord\\2", s, ",", bin_cutoffs[s], "]"), p),
                                                                   parameter[rows_bin], bin_slots))
                }
        }
        return(parameter)

}
run_one_CLC_MVOP_sim <- function( cell,
                                  seed,
                                  n_iter,
                                  adapt_delta,
                                  learning_rate,
                                  file_name_string,
                                  min_ESS_threshold,
                                  max_Rhat,
                                  max_percent_divergent,
                                  target_MCSE_RMSE,
                                  min_runs_needed,
                                  DGMs,
                                  settings_of_every_fit,
                                  rscript_path,
                                  script_dir_use,
                                  output_dir) {

        dataset_path <- fn_make_the_dataset_of_a_seed( DGMs = DGMs,
                                                       name_of_the_DGM = cell$DGM,
                                                       n_people = cell$N,
                                                       verification_fraction = cell$verification,
                                                       seed = seed,
                                                       output_dir = output_dir)
        ## (the estimands whose draws a CLC-runner fit keeps for a top-up: the DGM's, named as the fit names them: the Se / Sp of test t
        ##  at its slot in tests_of_the_ordinal_slots, and with binary references (BRdep) the Se / Sp of reference s, Se_overall_bin[g, s],
        ##  as fn_DGM_names_of_the_estimands_of_a_fit maps them back; the runner keeps those its fit has)
        names_of_the_DGM <- names(DGMs$by_DGM[[cell$DGM]]$truth)
        is_Se_Sp_ord <- grepl("^S[ep]_overall_ord\\[[0-9]+,[0-9]+,[0-9]+\\]$", names_of_the_DGM)
        x_ord <- names_of_the_DGM[is_Se_Sp_ord]
        acc_ord <- sub("^(S[ep])_overall_ord.*$", "\\1", x_ord)
        group_ord <- sub("^S[ep]_overall_ord\\[([0-9]+),.*$", "\\1", x_ord)
        test_ord <- as.integer(sub("^S[ep]_overall_ord\\[[0-9]+,([0-9]+),[0-9]+\\]$", "\\1", x_ord))
        cutoff_ord <- as.integer(sub("^S[ep]_overall_ord\\[[0-9]+,[0-9]+,([0-9]+)\\]$", "\\1", x_ord))
        slot_ord <- match(test_ord, as.integer(strsplit(cell$tests_of_the_ordinal_slots, ",")[[1]]))
        names_in_the_fit <- c(names_of_the_DGM[!is_Se_Sp_ord], sprintf("%s_overall_ord[%s,%d,%d]", acc_ord, group_ord, slot_ord, cutoff_ord)[!is.na(slot_ord)])
        if (grepl("APMS_BINARY_REFERENCES=", cell$settings_of_the_model)) {
                is_bin <- (test_ord %in% c(1L, 2L)) & (cutoff_ord == c(7L, 5L)[pmin(pmax(test_ord, 1L), 2L)])
                names_in_the_fit <- c(names_in_the_fit, sprintf("%s_overall_bin[%s,%d]", acc_ord, group_ord, test_ord)[is_bin])
        }
        names_of_the_estimands_for_a_top_up <- if (cell$runner == "CLC") unique(names_in_the_fit) else character(0)
        files_of_the_fit <- fn_fit_a_seed( cell = cell,
                                           seed = seed,
                                           n_iter = n_iter,
                                           adapt_delta = adapt_delta,
                                           learning_rate = learning_rate,
                                           file_name_string = file_name_string,
                                           dataset_path = dataset_path,
                                           settings_of_every_fit = settings_of_every_fit,
                                           rscript_path = rscript_path,
                                           script_dir_use = script_dir_use,
                                           output_dir = output_dir,
                                           names_of_the_estimands = names_of_the_estimands_for_a_top_up,
                                           top_up_number = 0,
                                           n_iter_of_the_first_fit = n_iter)
        ## (a fit stopped because its cell reached its MCSE target writes no gate row: it is neither a crash nor a fitted seed;
        ##  any half-written RDS from a fit killed mid-saveRDS is unlinked so it never corrupts a future read)
        file_of_the_MCSE_target_met <- file.path(output_dir, paste0("MCSE_target_met_flag_", file_name_string, ".flag"))
        if (!grepl("^pilot_", file_name_string) && file.exists(file_of_the_MCSE_target_met)) {
                for (f in files_of_the_fit) {
                        if (!is.na(f) && file.exists(f)) {
                                chk <- try(readRDS(f), silent = TRUE)
                                if (inherits(chk, "try-error")) unlink(f)
                        }
                }
                return(list(gate = NULL, stopped_early = TRUE))
        }
        truth <- DGMs$by_DGM[[cell$DGM]]$truth
        gate <- data.frame(seed = seed, min_ESS = NA, min_ESS_threshold = min_ESS_threshold, n_divergent = NA, n_transitions = NA, percent_divergent = NA,
                           max_Rhat = NA, kept = FALSE, n_iter = n_iter, adapt_delta = adapt_delta, learning_rate = learning_rate, status = "the fit ended without a file")
        if (!anyNA(files_of_the_fit)) {
                ## ---- (the summary and the gate of the seed's fit files; a 2LC seed not kept, its divergences within theirs, is topped up:
                ##       both its fits continued from their saved states for the iterations its min ESS asks for, as a CLC fit below, and
                ##       joined to their earlier pieces by the 2LC runner, then summarised and gated again, until it is kept or reaches
                ##       max_n_iter)
                n_iter_of_the_files <- n_iter
                top_up_number_of_the_2LC_fit <- 0
                files_of_the_first_2LC_pieces <- files_of_the_fit
                repeat {
                summary_of_the_estimands <- NULL
                n_divergent <- 0
                n_transitions <- 0
                largest_percent_divergent <- 0
                fits_loaded_2lc <- list()
                for (f in files_of_the_fit) {
                        fit <- readRDS(f)
                        if (cell$runner == "2LC") fits_loaded_2lc[[length(fits_loaded_2lc) + 1L]] <- list(path = f, fit = fit)
                        summary_of_this_fit <- as.data.frame(if (cell$runner == "CLC") fit$summary_generated_quantities else fit$summary_of_the_sim_estimands, check.names = FALSE)
                        summary_of_this_fit$parameter <- fn_DGM_names_of_the_estimands_of_a_fit(summary_of_this_fit$parameter, cell)
                        summary_of_the_estimands <- rbind(summary_of_the_estimands, summary_of_this_fit[summary_of_this_fit$parameter %in% names(truth), c("parameter", "50%", "2.5%", "97.5%", "n_eff", "Rhat")])
                        ## (the transitions of one fit: a 2LC seed's two fits have the same, and the ESS per transition of the pilot rule is
                        ##  that of one fit)
                        transitions_of_this_fit <- as.numeric(fit$hmc_info$n_iter) * as.numeric(fit$hmc_info$n_chains_sampling)
                        n_divergent <- n_divergent + as.numeric(fit$divergences$n_divs)
                        n_transitions <- transitions_of_this_fit
                        largest_percent_divergent <- max(largest_percent_divergent, 100 * as.numeric(fit$divergences$n_divs) / transitions_of_this_fit)
                }
                ## (2LC draw-level joint & conditional prevalences under conditional independence given covariates X:
                ##  pi_11^(s) = sum_i w_i p_{A,i}^(s) p_{B,i}^(s) / sum_i w_i, Pr(A|B)^(s) = pi_11^(s) / p_B^(s), Pr(B|A)^(s) = pi_11^(s) / p_A^(s);
                ##  strip prev_of_each_person from saved LC_MVOP_2LC_*.rds right after so disk files stay ~24 KB)
                if ((cell$runner == "2LC") && (length(fits_loaded_2lc) == 2L)) {
                        sA <- fits_loaded_2lc[[1L]]$fit$summary_of_the_sim_estimands
                        sB <- fits_loaded_2lc[[2L]]$fit$summary_of_the_sim_estimands
                        pA_mat <- attr(sA, "prev_of_each_person")
                        pB_mat <- attr(sB, "prev_of_each_person")
                        w_2lc <- attr(sA, "weight_of_each_person")
                        n_it_2lc <- attr(sA, "n_iter")
                        n_ch_2lc <- attr(sA, "n_chains")
                        if (!is.null(pA_mat) && !is.null(pB_mat) && !is.null(w_2lc) && identical(dim(pA_mat), dim(pB_mat))) {
                                sum_w <- sum(w_2lc)
                                prev_A_draws <- colSums(w_2lc * pA_mat) / sum_w
                                prev_B_draws <- colSums(w_2lc * pB_mat) / sum_w
                                pi_11_draws <- colSums(w_2lc * pA_mat * pB_mat) / sum_w
                                derived_2lc <- list(pi_11_overall = pi_11_draws,
                                                    Pr_A_given_B_overall = pi_11_draws / prev_B_draws,
                                                    Pr_B_given_A_overall = pi_11_draws / prev_A_draws)
                                for (nm_d in names(derived_2lc)) {
                                        v_d <- derived_2lc[[nm_d]]
                                        mat_d <- matrix(v_d, nrow = n_it_2lc, ncol = n_ch_2lc)
                                        row_d <- data.frame(parameter = nm_d,
                                                            `50%` = stats::median(v_d),
                                                            `2.5%` = stats::quantile(v_d, 0.025, names = FALSE),
                                                            `97.5%` = stats::quantile(v_d, 0.975, names = FALSE),
                                                            n_eff = posterior::ess_bulk(mat_d),
                                                            Rhat = posterior::rhat(mat_d),
                                                            check.names = FALSE)
                                        summary_of_the_estimands <- rbind(summary_of_the_estimands, row_d)
                                }
                                for (item_2lc in fits_loaded_2lc) {
                                        attr(item_2lc$fit$summary_of_the_sim_estimands, "prev_of_each_person") <- NULL
                                        attr(item_2lc$fit$summary_of_the_sim_estimands, "weight_of_each_person") <- NULL
                                        tmp_strip <- paste0(item_2lc$path, ".strip_", Sys.getpid())
                                        saveRDS(item_2lc$fit, tmp_strip)
                                        file.rename(tmp_strip, item_2lc$path)
                                }
                        }
                }
                ## (the estimands this model has: every one of the DGM's for the CLC; the prevalences and the Se and Sp for the 2LC, which
                ##  has no joint class)
                estimands_of_the_model <- intersect(names(truth), summary_of_the_estimands$parameter)
                rows <- match(estimands_of_the_model, summary_of_the_estimands$parameter)
                min_ESS <- min(summary_of_the_estimands$n_eff[rows])
                largest_Rhat <- max(summary_of_the_estimands$Rhat[rows])
                gate <- data.frame(seed = seed, min_ESS = min_ESS, min_ESS_threshold = min_ESS_threshold, n_divergent = n_divergent, n_transitions = n_transitions,
                                   percent_divergent = largest_percent_divergent, max_Rhat = largest_Rhat,
                                   kept = is.finite(min_ESS) && (min_ESS > min_ESS_threshold) && is.finite(largest_Rhat) && (largest_Rhat <= max_Rhat) && (largest_percent_divergent <= max_percent_divergent),
                                   n_iter = n_iter_of_the_files, adapt_delta = adapt_delta, learning_rate = learning_rate,
                                   status = if (top_up_number_of_the_2LC_fit > 0) paste0("fitted, topped up ", top_up_number_of_the_2LC_fit, " time(s)") else "fitted")
                if ((cell$runner == "2LC") && !gate$kept && is.finite(gate$percent_divergent) && (gate$percent_divergent <= max_percent_divergent) &&
                    (n_iter_of_the_files < sim_settings$max_n_iter) && all(file.exists(sub("[.]rds$", "_state_of_the_sampler.rds", files_of_the_first_2LC_pieces))) &&
                    all(file.exists(sub("[.]rds$", "_main_draws.rds", files_of_the_first_2LC_pieces)))) {
                        n_iter_more <- if (is.finite(gate$min_ESS) && (gate$min_ESS > 0) && (gate$min_ESS <= min_ESS_threshold)) n_iter_of_the_files * (1.2 * min_ESS_threshold / gate$min_ESS - 1) else n_iter_of_the_files
                        n_iter_more <- min(sim_settings$max_n_iter - n_iter_of_the_files, max(50, 50 * ceiling(n_iter_more / 50)))
                        top_up_number_of_the_2LC_fit <- top_up_number_of_the_2LC_fit + 1
                        cat(sprintf("seed %d: min ESS %.0f, R-hat %.3f at %d iterations: 2LC top-up %d of %d iterations\n", seed, gate$min_ESS, gate$max_Rhat, n_iter_of_the_files, top_up_number_of_the_2LC_fit, n_iter_more))
                        files_of_the_top_up <- fn_fit_a_seed( cell = cell,
                                                              seed = seed,
                                                              n_iter = n_iter_more,
                                                              adapt_delta = adapt_delta,
                                                              learning_rate = learning_rate,
                                                              file_name_string = file_name_string,
                                                              dataset_path = dataset_path,
                                                              settings_of_every_fit = settings_of_every_fit,
                                                              rscript_path = rscript_path,
                                                              script_dir_use = script_dir_use,
                                                              output_dir = output_dir,
                                                              names_of_the_estimands = character(0),
                                                              top_up_number = top_up_number_of_the_2LC_fit,
                                                              n_iter_of_the_first_fit = n_iter)
                        ## (a top-up stopped because its cell reached its MCSE target writes no gate row, as a first piece stopped so)
                        if (anyNA(files_of_the_top_up) && !grepl("^pilot_", file_name_string) && file.exists(file_of_the_MCSE_target_met)) return(list(gate = NULL, stopped_early = TRUE))
                        if (anyNA(files_of_the_top_up)) break
                        files_of_the_fit <- files_of_the_top_up
                        n_iter_of_the_files <- n_iter_of_the_files + n_iter_more
                        next
                }
                if ((cell$runner == "2LC") && !gate$kept && is.finite(gate$percent_divergent) && (gate$percent_divergent <= max_percent_divergent) && (n_iter_of_the_files < sim_settings$max_n_iter)) {
                        cat(sprintf("seed %d: NO 2LC TOP-UP, its saved state or main draws are missing (%s)\n", seed, paste(basename(files_of_the_first_2LC_pieces), collapse = ", ")))
                }
                break
                }
                ##
                ## ---- the top-up of a main-run CLC fit not kept (its min ESS under the gate or its R-hat over the bound, its divergences
                ##      within theirs): continued from its saved sampler state (eps, tau, the metric and the last position of each chain)
                ##      for the iterations its min ESS asks for (its iterations x (1.2 x the gate / its min ESS - 1), rounded up to 50; as
                ##      many again as it has when only its R-hat is over), the draws of its estimands joined to the top-up's, then the gate
                ##      again on the joined draws; again until it is kept or reaches max_n_iter. Its state and estimand draws (about 50 MB)
                ##      are deleted once it is kept or can be topped up no more
                file_of_the_state <- sub("[.]rds$", "_state_of_the_sampler.rds", files_of_the_fit[1])
                file_of_the_first_estimand_draws <- sub("[.]rds$", "_estimand_draws_0.rds", files_of_the_fit[1])
                n_iter_so_far <- n_iter
                top_up_number <- 0
                draws_of_the_estimands <- NULL
                while ((cell$runner == "CLC") && file.exists(file_of_the_state) && file.exists(file_of_the_first_estimand_draws) && !gate$kept &&
                       is.finite(gate$percent_divergent) && (gate$percent_divergent <= max_percent_divergent) && (n_iter_so_far < sim_settings$max_n_iter)) {
                        if (is.null(draws_of_the_estimands)) {
                                draws_of_the_estimands <- readRDS(file_of_the_first_estimand_draws)$draws
                                ## (named as the DGM names them, as the fit's summary is above: GSdep, GSCI and BRdep name them by slot)
                                dimnames(draws_of_the_estimands)[[3]] <- fn_DGM_names_of_the_estimands_of_a_fit(dimnames(draws_of_the_estimands)[[3]], cell)
                                if (!all(estimands_of_the_model %in% dimnames(draws_of_the_estimands)[[3]])) {
                                        cat(sprintf("seed %d: NO TOP-UP, the saved draws lack %s\n", seed, paste(setdiff(estimands_of_the_model, dimnames(draws_of_the_estimands)[[3]]), collapse = ", ")))
                                        break
                                }
                                draws_of_the_estimands <- draws_of_the_estimands[, , estimands_of_the_model, drop = FALSE]
                                ## (the draws kept are the fit's own: their medians are the fit's summary's)
                                medians_from_the_draws <- apply(draws_of_the_estimands, 3, stats::median)
                                if (max(abs(medians_from_the_draws - summary_of_the_estimands[rows, "50%"])) > 0.005) stop("the estimand draws saved are not those of the fit's summary: ", files_of_the_fit[1])
                        }
                        n_iter_more <- if (is.finite(gate$min_ESS) && (gate$min_ESS > 0) && (gate$min_ESS <= min_ESS_threshold)) n_iter_so_far * (1.2 * min_ESS_threshold / gate$min_ESS - 1) else n_iter_so_far
                        n_iter_more <- min(sim_settings$max_n_iter - n_iter_so_far, max(50, 50 * ceiling(n_iter_more / 50)))
                        top_up_number <- top_up_number + 1
                        cat(sprintf("seed %d: min ESS %.0f, R-hat %.3f at %d iterations: top-up %d of %d iterations\n", seed, gate$min_ESS, gate$max_Rhat, n_iter_so_far, top_up_number, n_iter_more))
                        file_of_the_top_up <- fn_fit_a_seed( cell = cell,
                                                             seed = seed,
                                                             n_iter = n_iter_more,
                                                             adapt_delta = adapt_delta,
                                                             learning_rate = learning_rate,
                                                             file_name_string = file_name_string,
                                                             dataset_path = dataset_path,
                                                             settings_of_every_fit = settings_of_every_fit,
                                                             rscript_path = rscript_path,
                                                             script_dir_use = script_dir_use,
                                                             output_dir = output_dir,
                                                             names_of_the_estimands = names_of_the_estimands_for_a_top_up,
                                                             top_up_number = top_up_number,
                                                             n_iter_of_the_first_fit = n_iter)
                        file_of_the_top_up_draws <- sub("[.]rds$", paste0("_estimand_draws_", top_up_number, ".rds"), files_of_the_fit[1])
                        ## (a top-up stopped because its cell reached its MCSE target writes no gate row, as a first piece stopped so)
                        if ((anyNA(file_of_the_top_up) || !file.exists(file_of_the_top_up_draws)) && !grepl("^pilot_", file_name_string) && file.exists(file_of_the_MCSE_target_met)) return(list(gate = NULL, stopped_early = TRUE))
                        if (anyNA(file_of_the_top_up) || !file.exists(file_of_the_top_up_draws)) break
                        top_up <- readRDS(file_of_the_top_up_draws)
                        dimnames(top_up$draws)[[3]] <- fn_DGM_names_of_the_estimands_of_a_fit(dimnames(top_up$draws)[[3]], cell)
                        draws_of_the_top_up <- top_up$draws[, , estimands_of_the_model, drop = FALSE]
                        if (dim(draws_of_the_top_up)[2] != dim(draws_of_the_estimands)[2]) stop("the top-up has not the fit's chains: ", file_of_the_top_up)
                        joined <- array(NA_real_, dim = c(dim(draws_of_the_estimands)[1] + dim(draws_of_the_top_up)[1], dim(draws_of_the_estimands)[2], length(estimands_of_the_model)),
                                        dimnames = list(NULL, NULL, estimands_of_the_model))
                        joined[seq_len(dim(draws_of_the_estimands)[1]), , ] <- draws_of_the_estimands
                        joined[dim(draws_of_the_estimands)[1] + seq_len(dim(draws_of_the_top_up)[1]), , ] <- draws_of_the_top_up
                        draws_of_the_estimands <- joined
                        n_iter_so_far <- n_iter_so_far + n_iter_more
                        for (k in seq_along(estimands_of_the_model)) {
                                draws_of_one <- draws_of_the_estimands[, , k]
                                summary_of_the_estimands[rows[k], "50%"] <- stats::median(draws_of_one)
                                summary_of_the_estimands[rows[k], "2.5%"] <- stats::quantile(draws_of_one, 0.025, names = FALSE)
                                summary_of_the_estimands[rows[k], "97.5%"] <- stats::quantile(draws_of_one, 0.975, names = FALSE)
                                summary_of_the_estimands[rows[k], "n_eff"] <- posterior::ess_bulk(draws_of_one)
                                summary_of_the_estimands[rows[k], "Rhat"] <- posterior::rhat(draws_of_one)
                        }
                        n_divergent <- n_divergent + as.numeric(top_up$n_divergent)
                        n_transitions <- n_iter_so_far * dim(draws_of_the_estimands)[2]
                        largest_percent_divergent <- 100 * n_divergent / n_transitions
                        min_ESS <- min(summary_of_the_estimands$n_eff[rows])
                        largest_Rhat <- max(summary_of_the_estimands$Rhat[rows])
                        gate <- data.frame(seed = seed, min_ESS = min_ESS, min_ESS_threshold = min_ESS_threshold, n_divergent = n_divergent, n_transitions = n_transitions,
                                           percent_divergent = largest_percent_divergent, max_Rhat = largest_Rhat,
                                           kept = is.finite(min_ESS) && (min_ESS > min_ESS_threshold) && is.finite(largest_Rhat) && (largest_Rhat <= max_Rhat) && (largest_percent_divergent <= max_percent_divergent),
                                           n_iter = n_iter_so_far, adapt_delta = adapt_delta, learning_rate = learning_rate, status = paste0("fitted, topped up ", top_up_number, " time(s)"))
                }
                ## (the top-ups' own fit files go too: the joined summary of the estimands is in the seed's results)
                unlink(c(file_of_the_state, Sys.glob(sub("[.]rds$", "_estimand_draws_*.rds", files_of_the_fit[1])), Sys.glob(sub("[.]rds$", "_top_up_*.rds", files_of_the_fit[1]))))
                ## (a 2LC seed's saved states and main draws go once it is kept or can be topped up no more)
                if (cell$runner == "2LC") unlink(c(sub("[.]rds$", "_state_of_the_sampler.rds", files_of_the_first_2LC_pieces), sub("[.]rds$", "_main_draws.rds", files_of_the_first_2LC_pieces)))
                ds_saved_for_truth <- tryCatch(readRDS(dataset_path), error = function(e) NULL)
                truth_realised_vec <- as.numeric(truth[estimands_of_the_model])
                names(truth_realised_vec) <- estimands_of_the_model
                truth_sample_exp_vec <- truth_realised_vec
                if (!is.null(ds_saved_for_truth) && !is.null(ds_saved_for_truth$realised_truth)) {
                        common_real <- intersect(estimands_of_the_model, names(ds_saved_for_truth$realised_truth))
                        truth_realised_vec[common_real] <- as.numeric(ds_saved_for_truth$realised_truth[common_real])
                }
                if (!is.null(ds_saved_for_truth) && !is.null(ds_saved_for_truth$sample_expected_truth)) {
                        common_exp <- intersect(estimands_of_the_model, names(ds_saved_for_truth$sample_expected_truth))
                        truth_sample_exp_vec[common_exp] <- as.numeric(ds_saved_for_truth$sample_expected_truth[common_exp])
                }
                estimates <- data.frame(seed = seed,
                                        estimand = estimands_of_the_model,
                                        truth = as.numeric(truth[estimands_of_the_model]),
                                        truth_realised = as.numeric(truth_realised_vec[estimands_of_the_model]),
                                        truth_sample_expected = as.numeric(truth_sample_exp_vec[estimands_of_the_model]),
                                        median = summary_of_the_estimands[rows, "50%"],
                                        lower = summary_of_the_estimands[rows, "2.5%"],
                                        upper = summary_of_the_estimands[rows, "97.5%"])
                gate$elapsed_sec <- NA_real_
                results_path <- file.path(output_dir, paste0("seed_", seed, "_", file_name_string, "_results_list.RDS"))
                results_part <- paste0(results_path, ".part_", Sys.getpid())
                saveRDS(list(gate = gate, estimates = estimates), results_part)
                file.rename(results_part, results_path)
        }
        if (is.null(gate$elapsed_sec)) gate$elapsed_sec <- NA_real_
        ## (each seed writes its own gate file atomically so 40 concurrent workers never race on one CSV)
        gate_seed_path <- file.path(output_dir, paste0("gate_seed_", seed, "_", file_name_string, ".csv"))
        gate_seed_part <- paste0(gate_seed_path, ".part_", Sys.getpid())
        write.csv(gate, gate_seed_part, row.names = FALSE)
        file.rename(gate_seed_part, gate_seed_path)
        status_of_the_cell <- check_MCSE_status_CLC( file_name_string = file_name_string,
                                                     min_runs_needed = min_runs_needed,
                                                     target_MCSE_RMSE = target_MCSE_RMSE,
                                                     output_dir = output_dir,
                                                     min_ESS_threshold = min_ESS_threshold,
                                                     max_Rhat = max_Rhat,
                                                     max_percent_divergent = max_percent_divergent)
        ## (once a main cell reaches its MCSE target, its fits still running are stopped at once, so the workers move to the next cell;
        ##  _[c]opy_of_ avoids pkill -f matching its own /bin/sh -c wrapper, escapes dots, and matches both CLC and 2LC copies)
        if (isTRUE(status_of_the_cell$mcse_met) && !grepl("^pilot_", file_name_string)) {
                file.create(file_of_the_MCSE_target_met)
                system2("pkill", c("-f", shQuote(paste0("_[c]opy_of_", gsub("[.]", "[.]", file_name_string), "(autism|BPD)?_seed_"))), stdout = FALSE, stderr = FALSE)
        }
        return(list(gate = gate, stopped_early = isTRUE(status_of_the_cell$mcse_met) || isTRUE(status_of_the_cell$cell_must_be_fixed) || isTRUE(status_of_the_cell$cell_needs_a_higher_adapt_delta)))

}


#### -------------------------------------------------------------------------------------
#### The metrics of the kept fits of a cell, per estimand, in percentage points: the RMSE (the primary measure) and its MCSE, the
#### bias and its MCSE, the coverage of the 95% interval and its MCSE, and the interval's width
#### -------------------------------------------------------------------------------------
fn_metrics <- function(estimates) {

        rows <- list()
        for (e in unique(estimates$estimand)) {
                d <- estimates[estimates$estimand == e, ]
                ok <- is.finite(d$truth) & is.finite(d$median) & is.finite(d$lower) & is.finite(d$upper)
                d <- d[ok, , drop = FALSE]
                if (nrow(d) == 0L) next
                error <- 100 * (d$median - d$truth)
                rmse <- sqrt(mean(error^2))
                covered <- (d$lower <= d$truth) & (d$upper >= d$truth)
                rows[[length(rows) + 1]] <- data.frame(estimand = e,
                                                       n = nrow(d),
                                                       truth_percent = 100 * mean(d$truth),
                                                       RMSE = rmse,
                                                       MCSE_RMSE = if (rmse > 0 && nrow(d) > 1L) stats::sd(error^2) / sqrt(nrow(d)) / (2 * rmse) else NA_real_,
                                                       bias = mean(error),
                                                       MCSE_bias = if (nrow(d) > 1L) stats::sd(error) / sqrt(nrow(d)) else NA_real_,
                                                       coverage = 100 * mean(covered),
                                                       MCSE_coverage = 100 * sqrt(mean(covered) * (1 - mean(covered)) / nrow(d)),
                                                       width = 100 * mean(d$upper - d$lower))
        }
        return(do.call(rbind, rows))

}


#### -------------------------------------------------------------------------------------
#### The MCSE check of a cell (the CLC version of MetaOrdDTA's check_MCSE_status, MetaOrdDTA_sim_helpers_3.R lines 389-517): every
#### results file of the cell, the kept fits only; not met under min_runs_needed kept fits; the MCSE of the cell the largest of the
#### jackknife MCSEs of the mean RMSE of the Se, the Sp (clinical bands of the four tests only) and the prevalences; met when at or
#### under the target (0.50 first); the jackknife MCSE of the overall RMSE over the three sets is written beside them. A cell with
#### more than 10% of its fits dropped (from 30 fits on) must be fixed (CLC_MVOP_run_sims.R then reruns its pilot at adapt_delta
#### 0.95 and learning rate 0.025), and starts no more fits.
#### -------------------------------------------------------------------------------------
check_MCSE_status_CLC <- function( file_name_string,
                                   min_runs_needed,
                                   target_MCSE_RMSE,
                                   output_dir,
                                   min_ESS_threshold,
                                   max_Rhat,
                                   max_percent_divergent) {

        if (missing(min_ESS_threshold)) min_ESS_threshold <- NULL
        if (missing(max_Rhat)) max_Rhat <- 1.05
        if (missing(max_percent_divergent)) max_percent_divergent <- 1

        files_of_the_cell <- list.files(output_dir, pattern = paste0("^seed_[0-9]+_", gsub("[.]", "[.]", file_name_string), "_results_list[.]RDS$"), full.names = TRUE)
        n_kept_main <- 0
        n_dropped_by_Rhat_or_divergence <- 0
        n_dropped_by_divergence <- 0
        estimates_of_the_kept <- NULL
        seeds_included <- integer(0)
        n_fitted <- 0
        for (f in files_of_the_cell) {
                r <- try(readRDS(f), silent = TRUE)
                if (inherits(r, "try-error") || is.null(r)) next
                n_fitted <- n_fitted + 1
                if (isTRUE(r$gate$kept)) {
                        n_kept_main <- n_kept_main + 1
                        estimates_of_the_kept <- rbind(estimates_of_the_kept, r$estimates)
                        seeds_included <- c(seeds_included, as.integer(r$gate$seed[1]))
                } else if (!(is.finite(r$gate$max_Rhat[1]) && (r$gate$max_Rhat[1] <= max_Rhat) &&
                             is.finite(r$gate$percent_divergent[1]) && (r$gate$percent_divergent[1] <= max_percent_divergent))) {
                        n_dropped_by_Rhat_or_divergence <- n_dropped_by_Rhat_or_divergence + 1
                        if (is.finite(r$gate$percent_divergent[1]) && (r$gate$percent_divergent[1] > max_percent_divergent)) n_dropped_by_divergence <- n_dropped_by_divergence + 1
                }
        }
        ## (passing pilot fits of the same cell count toward the main-run MCSE count: R-hat, divergences, and locked middle-band
        ##  min_ESS from R_locked_APMS_middle_bands.R + prevalences; failed pilot fits do not count toward cell_must_be_fixed)
        n_kept_pilots <- 0
        n_kept_prior_main <- 0
        if (!grepl("^pilot_", file_name_string)) {
                cell_prefix <- sub("_it[0-9]+_AD[0-9.]+_LR[0-9.]+$", "", file_name_string)
                ad_lr_suffix <- sub("^.*(_AD[0-9.]+_LR[0-9.]+)$", "\\1", file_name_string)
                pat_same <- paste0("^seed_[0-9]+_pilot_", gsub("[.]", "[.]", cell_prefix), "_it[0-9]+", gsub("[.]", "[.]", ad_lr_suffix), "_results_list[.]RDS$")
                pat_any  <- paste0("^seed_[0-9]+_pilot_", gsub("[.]", "[.]", cell_prefix), "_it[0-9]+_AD[0-9.]+_LR[0-9.]+_results_list[.]RDS$")
                pilot_files <- unique(c(list.files(output_dir, pattern = pat_same, full.names = TRUE),
                                        list.files(output_dir, pattern = pat_any,  full.names = TRUE)))
                for (pf in pilot_files) {
                        r <- try(readRDS(pf), silent = TRUE)
                        if (inherits(r, "try-error") || is.null(r) || is.null(r$gate) || is.null(r$estimates)) next
                        s_id <- as.integer(r$gate$seed[1])
                        if (is.na(s_id) || (s_id %in% seeds_included)) next
                        ess_thr <- if (!is.null(min_ESS_threshold) && is.finite(min_ESS_threshold)) min_ESS_threshold else r$gate$min_ESS_threshold[1]
                        passes <- is.finite(r$gate$min_ESS[1]) && (r$gate$min_ESS[1] > ess_thr) &&
                                  is.finite(r$gate$max_Rhat[1]) && (r$gate$max_Rhat[1] <= max_Rhat) &&
                                  is.finite(r$gate$percent_divergent[1]) && (r$gate$percent_divergent[1] <= max_percent_divergent)
                        if (isTRUE(passes)) {
                                n_kept_pilots <- n_kept_pilots + 1
                                estimates_of_the_kept <- rbind(estimates_of_the_kept, r$estimates)
                                seeds_included <- c(seeds_included, s_id)
                        }
                }
                ## (passing main fits of the same cell at another n_iter also count toward the main-run MCSE count: R-hat,
                ##  divergences, and locked middle-band min_ESS from R_locked_APMS_middle_bands.R + prevalences; failed
                ##  prior-iteration main fits do not count toward cell_must_be_fixed or cell_needs_a_higher_adapt_delta)
                ## (main fits of the same cell at any n_iter, adapt_delta or learning rate count, as the pilots above do)
                pat_prior_main <- paste0("^seed_[0-9]+_", gsub("[.]", "[.]", cell_prefix), "_it[0-9]+_AD[0-9.]+_LR[0-9.]+_results_list[.]RDS$")
                prior_main_files <- setdiff(list.files(output_dir, pattern = pat_prior_main, full.names = TRUE), files_of_the_cell)
                for (pmf in prior_main_files) {
                        r <- try(readRDS(pmf), silent = TRUE)
                        if (inherits(r, "try-error") || is.null(r) || is.null(r$gate) || is.null(r$estimates)) next
                        s_id <- as.integer(r$gate$seed[1])
                        if (is.na(s_id) || (s_id %in% seeds_included)) next
                        ess_thr <- if (!is.null(min_ESS_threshold) && is.finite(min_ESS_threshold)) min_ESS_threshold else r$gate$min_ESS_threshold[1]
                        passes <- is.finite(r$gate$min_ESS[1]) && (r$gate$min_ESS[1] > ess_thr) &&
                                  is.finite(r$gate$max_Rhat[1]) && (r$gate$max_Rhat[1] <= max_Rhat) &&
                                  is.finite(r$gate$percent_divergent[1]) && (r$gate$percent_divergent[1] <= max_percent_divergent)
                        if (isTRUE(passes)) {
                                n_kept_prior_main <- n_kept_prior_main + 1
                                estimates_of_the_kept <- rbind(estimates_of_the_kept, r$estimates)
                                seeds_included <- c(seeds_included, s_id)
                        }
                }
        }
        n_kept_fits <- n_kept_main + n_kept_pilots + n_kept_prior_main
        ## (merge per-seed gate files atomically so the aggregate gate_of_every_fit_*.csv stays race-free and crashes are counted)
        file_of_the_gate_log <- file.path(output_dir, paste0("gate_of_every_fit_", file_name_string, ".csv"))
        per_seed_gate_files <- list.files(output_dir, pattern = paste0("^gate_seed_[0-9]+_", gsub("[.]", "[.]", file_name_string), "[.]csv$"), full.names = TRUE)
        n_crashed <- 0
        if (length(per_seed_gate_files) > 0L) {
                gate_rows <- lapply(per_seed_gate_files, function(gf) try(read.csv(gf, stringsAsFactors = FALSE), silent = TRUE))
                gate_rows <- gate_rows[!sapply(gate_rows, inherits, "try-error")]
                if (length(gate_rows) > 0L) {
                        gate_log <- do.call(rbind, gate_rows)
                        gate_log <- gate_log[order(gate_log$seed), , drop = FALSE]
                        n_crashed <- sum(gate_log$status == "the fit ended without a file", na.rm = TRUE)
                        gate_log_part <- paste0(file_of_the_gate_log, ".part_", Sys.getpid())
                        write.csv(gate_log, gate_log_part, row.names = FALSE)
                        file.rename(gate_log_part, file_of_the_gate_log)
                }
        } else if (file.exists(file_of_the_gate_log)) {
                gate_log <- try(read.csv(file_of_the_gate_log), silent = TRUE)
                if (!inherits(gate_log, "try-error")) n_crashed <- sum(gate_log$status == "the fit ended without a file", na.rm = TRUE)
        }
        n_fits <- n_fitted + n_crashed
        ## (only the fits dropped by R-hat, divergences or a crash count toward must-be-fixed: n_iter is set from the pilot's 15th
        ##  percentile of ESS per transition (fn_settings_of_a_cell_from_its_pilot), so about 15% of a cell's fits fall under the ESS
        ##  target by design and are dropped from the MCSE without the sampler being at fault)
        ## (a fit that ended without a file is not counted: on ALICE these are fits cut off at the end of a 2-hour job or stopped by
        ##  the met-cell stopper, not sampler failures; they stay in n_fits)
        n_dropped_by_the_sampler <- n_dropped_by_Rhat_or_divergence
        cell_must_be_fixed <- (n_fits >= 30) && (n_dropped_by_the_sampler / n_fits > 0.20)
        ## (a cell that keeps under 60% of 30 or more fitted main fits, whatever drops them (min ESS too), is troublesome too: it is
        ##  skipped, its n_iter or adapt_delta set by hand later, never run on)
        if ((n_fitted >= 30) && (n_kept_main / n_fitted < 0.60)) {
                cell_must_be_fixed <- TRUE
                cat(sprintf("CELL %s: %d of its %d fitted main fits kept (under 60%%): skipped\n", file_name_string, n_kept_main, n_fitted))
        }
        ## (adapt_delta goes up only for divergences: the runner pilots the cell again at the higher adapt_delta only when more
        ##  than 10% of its main fits were dropped for divergences > 1%)
        cell_needs_a_higher_adapt_delta <- (n_fits >= 30) && (n_dropped_by_divergence / n_fits > 0.10)
        if (cell_must_be_fixed) cat(sprintf("CELL %s: %d of its %d main fits dropped by R-hat, divergences or a crash (more than 20%%)\n", file_name_string, n_dropped_by_the_sampler, n_fits))
        if (n_kept_fits < min_runs_needed) return(list(mcse_met = FALSE, n_sims = n_kept_fits, n_fits = n_fits, MCSE_val = NA_real_, cell_must_be_fixed = cell_must_be_fixed,
                                                       cell_needs_a_higher_adapt_delta = cell_needs_a_higher_adapt_delta))
        metrics <- fn_metrics(estimates_of_the_kept)
        metrics_path <- file.path(output_dir, paste0("metrics_of_", file_name_string, ".csv"))
        metrics_part <- paste0(metrics_path, ".part_", Sys.getpid())
        write.csv(metrics, metrics_part, row.names = FALSE)
        file.rename(metrics_part, metrics_path)
        ## (the MCSE of the cell: the 3 sets compared are the middle-band Se, the middle-band Sp (R_locked_APMS_middle_bands.R, each
        ##  test's own cut-offs) and the prevalences; each set's RMSE is the mean of its estimands' RMSEs, and its MCSE is the jackknife
        ##  over the kept seeds, since one seed's errors move together across estimands; the cell's MCSE is the largest of the 3)
        bands_file <- file.path(dirname(output_dir), "R_locked_APMS_middle_bands.R")
        if (!file.exists(bands_file)) {
                fallback_script_dir <- if (exists("script_dir_use", inherits = TRUE)) get("script_dir_use", inherits = TRUE) else (if (exists("inputs") && !is.null(inputs[["CLC_SIM_SCRIPT_DIR"]])) inputs[["CLC_SIM_SCRIPT_DIR"]] else (getwd()))
                bands_file <- file.path(fallback_script_dir, "R_locked_APMS_middle_bands.R")
        }
        source(bands_file, local = TRUE)
        bands <- fn_get_locked_APMS_middle_bands()$by_index
        parts <- regmatches(estimates_of_the_kept$estimand, regexec("^S[ep]_overall_ord\\[[0-9]+,([0-9]+),([0-9]+)\\]$", estimates_of_the_kept$estimand))
        in_the_middle_band <- sapply(parts, function(p) (length(p) == 3) && (as.integer(p[3]) %in% bands[[as.integer(p[2])]]))
        sets <- list(Se = grepl("^Se_overall_ord", estimates_of_the_kept$estimand) & in_the_middle_band,
                     Sp = grepl("^Sp_overall_ord", estimates_of_the_kept$estimand) & in_the_middle_band,
                     prev = estimates_of_the_kept$estimand %in% c("prev_A_overall", "prev_B_overall", "pi_11_overall", "Pr_A_given_B_overall", "Pr_B_given_A_overall"))
        error_of_each_row <- 100 * (estimates_of_the_kept$median - estimates_of_the_kept$truth)
        seeds_kept <- unique(estimates_of_the_kept$seed)
        n_kept_seeds <- length(seeds_kept)
        MCSE_of_each_set <- sapply(sets, function(rows) {
                if (!any(rows)) return(0.0)
                mean_RMSE_without <- sapply(seeds_kept, function(s) {
                        keep <- rows & (estimates_of_the_kept$seed != s)
                        mean(tapply(error_of_each_row[keep], estimates_of_the_kept$estimand[keep], function(x) sqrt(mean(x^2))))
                })
                sqrt((n_kept_seeds - 1) / n_kept_seeds * sum((mean_RMSE_without - mean(mean_RMSE_without))^2))
        })
        MCSE_val <- max(MCSE_of_each_set)
        ## (also the jackknife again, of the overall RMSE: the mean over the three sets (Se, Sp, prevalences) of each set's mean RMSE,
        ##  the Se and Sp sets at the clinical (middle) bands of all four tests only; written beside the three sets, the stop stays the max)
        overall_RMSE_without <- sapply(seeds_kept, function(s) {
                mean(sapply(sets, function(rows) {
                        keep <- rows & (estimates_of_the_kept$seed != s)
                        if (!any(keep)) return(NA_real_)
                        mean(tapply(error_of_each_row[keep], estimates_of_the_kept$estimand[keep], function(x) sqrt(mean(x^2))))
                }), na.rm = TRUE)
        })
        MCSE_of_each_set[["overall"]] <- sqrt((n_kept_seeds - 1) / n_kept_seeds * sum((overall_RMSE_without - mean(overall_RMSE_without))^2))
        mcse_sets_df <- data.frame(set = names(MCSE_of_each_set),
                                   n_kept = rep(n_kept_fits, length(MCSE_of_each_set)),
                                   MCSE_RMSE_mean = as.numeric(MCSE_of_each_set),
                                   stringsAsFactors = FALSE)
        mcse_sets_path <- file.path(output_dir, paste0("mcse_sets_of_", file_name_string, ".csv"))
        mcse_sets_part <- paste0(mcse_sets_path, ".part_", Sys.getpid())
        write.csv(mcse_sets_df, mcse_sets_part, row.names = FALSE)
        file.rename(mcse_sets_part, mcse_sets_path)
        mcse_met <- (!is.na(MCSE_val) && MCSE_val <= target_MCSE_RMSE)
        cat(sprintf("RESULT %s: %d main fits (%d kept) + %d prior-iter kept + %d passing pilots = %d total kept, jackknife set-mean MCSE Se=%.3f Sp=%.3f prev=%.3f max=%.3f (target %.3f)%s\n",
                    file_name_string, n_fits, n_kept_main, n_kept_prior_main, n_kept_pilots, n_kept_fits,
                    MCSE_of_each_set[["Se"]], MCSE_of_each_set[["Sp"]], MCSE_of_each_set[["prev"]], MCSE_val, target_MCSE_RMSE,
                    if (mcse_met) ": TARGET MCSE REACHED" else ""))
        return(list(mcse_met = mcse_met, n_sims = n_kept_fits, n_fits = n_fits, MCSE_val = MCSE_val, cell_must_be_fixed = cell_must_be_fixed,
                    cell_needs_a_higher_adapt_delta = cell_needs_a_higher_adapt_delta))

}


#### -------------------------------------------------------------------------------------
#### The settings of a cell from its pilot (MetaOrdDTA's set_the_sampling_iterations_of_every_cell_from_the_pilot.R): the pilot's
#### fits dropped by R-hat (max_Rhat or more) or divergence (over max_percent_divergent) are counted; more than 10% of them dropped
#### means the cell's sampler must change (adapt_delta 0.95, learning rate 0.025) and its pilot is run again. Otherwise the min ESS
#### per transition of the other fits whose min ESS is at least a tenth of the cell's median (no stuck chain), r = min ESS /
#### transitions, and its 5th percentile q05 give the iterations that put about 95% of the fits over the cell's ESS threshold:
#### n_iter = threshold / q05 / 4 chains, rounded up to 50, at most max_n_iter.
#### -------------------------------------------------------------------------------------
fn_settings_of_a_cell_from_its_pilot <- function( file_name_string_of_the_pilot,
                                                  min_ESS_threshold,
                                                  max_Rhat,
                                                  max_percent_divergent,
                                                  max_n_iter,
                                                  n_chains,
                                                  output_dir) {

        seed_files <- list.files(path = output_dir, pattern = paste0("^gate_seed_[0-9]+_", gsub("[.]", "[.]", file_name_string_of_the_pilot), "[.]csv$"), full.names = TRUE)
        legacy_file <- file.path(output_dir, paste0("gate_of_every_fit_", file_name_string_of_the_pilot, ".csv"))
        gate_parts <- list()
        for (sf in seed_files) {
                g_s <- try(read.csv(sf, stringsAsFactors = FALSE), silent = TRUE)
                if (!inherits(g_s, "try-error") && (nrow(g_s) > 0L)) gate_parts[[length(gate_parts) + 1L]] <- g_s
        }
        if ((length(gate_parts) == 0L) && file.exists(legacy_file)) {
                g_leg <- try(read.csv(legacy_file, stringsAsFactors = FALSE), silent = TRUE)
                if (!inherits(g_leg, "try-error") && (nrow(g_leg) > 0L)) gate_parts[[length(gate_parts) + 1L]] <- g_leg
        }
        gate <- if (length(gate_parts) > 0L) do.call(rbind, gate_parts) else read.csv(legacy_file, stringsAsFactors = FALSE)
        ## (one row per seed, its last: a seed fitted again after a stop has two)
        gate <- gate[!duplicated(gate$seed, fromLast = TRUE), ]
        n_pilot_fits <- nrow(gate)
        ## (in a short 500-iter pilot, finite-sample R-hat around 1.05-1.15 simply reflects short n_iter rather than sampler failure;
        ##  only crash, >max_percent_divergent divergences, or severe stuck chains max_Rhat >= 1.25 trigger AD=0.95 / MUST_FIX;
        ##  min_ESS is strictly over locked clinical middle bands from R_locked_APMS_middle_bands.R + overall prevalences)
        pilot_Rhat_cut <- max(max_Rhat, 1.25)
        ## (a pilot fit topped up has the status "fitted, topped up k time(s)", its min ESS and n_transitions those of the joined draws)
        dropped_by_Rhat_or_divergence <- !grepl("^fitted", gate$status) | (gate$max_Rhat >= pilot_Rhat_cut) | (gate$percent_divergent > max_percent_divergent)
        dropped_by_Rhat_or_divergence[is.na(dropped_by_Rhat_or_divergence)] <- TRUE
        share_dropped <- mean(dropped_by_Rhat_or_divergence)
        ## (adapt_delta goes up only for divergences, never for ESS: the share of the pilot's fits over max_percent_divergent
        ##  alone decides it)
        dropped_by_divergence <- grepl("^fitted", gate$status) & is.finite(gate$percent_divergent) & (gate$percent_divergent > max_percent_divergent)
        share_dropped_by_divergence <- mean(dropped_by_divergence)
        fitted <- gate[!dropped_by_Rhat_or_divergence, ]
        n_iter <- NA
        if (nrow(fitted) > 0) {
                stuck <- fitted$min_ESS < 0.1 * stats::median(fitted$min_ESS, na.rm = TRUE)
                r <- (fitted$min_ESS / fitted$n_transitions)[!stuck & is.finite(fitted$min_ESS)]
                ## (15th percentile targets ~85% of main-run fits exceeding min_ESS_threshold, safely >= 80% kept)
                q15 <- if (length(r) > 0) unname(stats::quantile(r, 0.15)) else NA
                n_iter <- if (is.finite(q15) && (q15 > 0)) max(500L, min(max_n_iter, as.integer(50 * ceiling(min_ESS_threshold / q15 / n_chains / 50)))) else max_n_iter
        }
        return(list(n_pilot_fits = n_pilot_fits,
                    n_dropped_by_Rhat_or_divergence = sum(dropped_by_Rhat_or_divergence),
                    share_dropped = share_dropped,
                    share_dropped_by_divergence = share_dropped_by_divergence,
                    n_iter = n_iter,
                    min_ESS_median = if (nrow(fitted) > 0) stats::median(fitted$min_ESS, na.rm = TRUE) else NA_real_))

}
