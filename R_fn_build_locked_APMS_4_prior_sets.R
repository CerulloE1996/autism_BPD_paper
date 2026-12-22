#### -------------------------------------------------------------------------------------
#### R_fn_build_locked_APMS_4_prior_sets.R
####
#### Single-source-of-truth builder for the four APMS 2007 prior sets (and optional
#### unconstrained (-1, 1) correlation sensitivity variants) for CLC_MVOP_PartialLog_v2.stan
#### and BayesMVP Model_type = "CLC_MVOP".
####
#### Prior sets:
####   1. "set1_weak_modern"   : Weakly-informative, Modern ASD (ADOS-4 >= 7, prev [4%, 8%])
####   2. "set2_weak_old2007"  : Weakly-informative, Narrow autism (ADOS-4 >= 10, prev [1%, 4%])
####   3. "set3_clin_modern"   : Clinically-informative, Modern ASD (ADOS-4 >= 7, prev [4%, 8%])
####   4. "set4_clin_old2007"  : Clinically-informative, Narrow autism (ADOS-4 >= 10, prev [1%, 4%])
####   1b. "set1_weak_tightened_modern"  : set 1 with the covariate priors of the priors sheet (the weak set that is fitted)
####   2b. "set2_weak_tightened_old2007" : set 2 with the covariate priors of the priors sheet (the weak set that is fitted)
####
#### The original weakly-informative sets 1 and 2 are kept as they were: at the full N = 7403 they mixed very poorly
#### (min ESS 57-90 per 1000 iterations, Rhat up to 1.19, on the covariate coefficients of rare categories in the rare
#### class B), hence the tightened sets, whose values are the priors sheet's (Core_Priors, column H). Original weak -> sheet:
####   prevalence sex, age, marital, qualifications, income, activity, tenure, deprivation, missing   N(0, 1.0) / N(0, 0.75) -> N(0, 0.5) logit
####   prevalence verbal IQ, ethnicity                                                                N(0, 0.75) -> N(0, 0.375) logit
####   prevalence any reported benefit                                                                N(0, 0.75) -> N(0, 0.75) logit
####   accuracy sex                                                                                   N(0, 0.75) -> N(0, 0.45) probit (0.75 logit)
####   accuracy age, verbal IQ, ethnicity, marital, qualifications                                    N(0, 0.5)  -> N(0, 0.3) probit (0.5 logit)
####   accuracy activity, income, tenure, deprivation, benefit, missing indicators                    N(0, 0.5)  -> N(0, 0.225) probit (0.375 logit)
####   psychosis / antisocial group shifts (accuracy)                                                 N(0, 1.0)  -> N(0, 0.75) probit
####   sigma_logit_A half-normal(0, 1.0) -> half-normal(0, 0.75); sigma_logit_B stays half-normal(0, 1.0); LKJ(4) in every class
#### -------------------------------------------------------------------------------------

fn_build_locked_APMS_4_prior_set <- function( prior_set_name,
                                              free_corr,
                                              prior_only,
                                              n_rows_kept,
                                              n_standardisation_rows_kept,
                                              use_label_constraint,
                                              script_dir_use,
                                              full_ASPD_strata,
                                              consent_on_prevalence) {

        if (!(prior_set_name %in% c("set1_weak_modern", "set2_weak_old2007", "set3_clin_modern", "set4_clin_old2007",
                                    "set1_weak_tightened_modern", "set2_weak_tightened_old2007"))) {
              stop("prior_set_name must be set1_weak_modern, set2_weak_old2007, set3_clin_modern, set4_clin_old2007, set1_weak_tightened_modern or set2_weak_tightened_old2007")
        }
        is_clin <- prior_set_name %in% c("set3_clin_modern", "set4_clin_old2007")
        is_modern <- prior_set_name %in% c("set1_weak_modern", "set3_clin_modern", "set1_weak_tightened_modern")
        is_weak_tightened <- prior_set_name %in% c("set1_weak_tightened_modern", "set2_weak_tightened_old2007")

        apms_rds_path <- file.path(script_dir_use, "real_apms_wider_PrBA", "all4_P2_PrBA_1_to_35.rds")
        if (!file.exists(apms_rds_path)) apms_rds_path <- file.path(script_dir_use, "all4_P2_PrBA_1_to_35.rds")
        if (!file.exists(apms_rds_path)) apms_rds_path <- file.path(getwd(), "all4_P2_PrBA_1_to_35.rds")
        apms_rds <- readRDS( file = apms_rds_path)
        sd_ref <- apms_rds$stan_data_by_model[[1L]]$stan_data

        ## ---- APMS_FULL_ASPD_STRATA = 1: the phase-one groups follow the APMS 2007 phase-two selection cells exactly. Selection was the
        ##      highest of four probabilities (autism report section 3.2.6, Figure 3A): psychosis (0 or 1), AQ-20 and the BPD screen
        ##      (both in the likelihood) and the antisocial stratum 1 to 9 (0, 0.13, 0.18, 0.29, 0.38, 0.54, 0.76, 1, 1). The six
        ##      groups band that stratum into 1 / 2-3 / 4-9, so within a band the chance of a phase-two SCID-II or ADOS-4 still
        ##      varied (0.29 to 1 in 4-9). Here, without psychosis: one group per stratum 1 to 7 and one for 8-9 (both 1); with
        ##      psychosis (selected with probability 1 whatever the stratum) the two groups as before; the respondents with no
        ##      answered antisocial item split by psychosis. Twelve groups, group 1 the same as before (no psychosis, stratum 1).
        ##      The stratum columns of X are rebuilt as before (each indicator centred at its phase-one wt_ints1-weighted share), and
        ##      the standardisation set from the same fn_build_standardisation_set(); both reproduce the six-group file exactly.
        ## ---- APMS_CONSENT_ON_PREVALENCE = 1: agreement to be recontacted for phase two (FollUpGrp = 1) enters prevalence as one more
        ##      covariate (logit Pr(autism) and logit Pr(BPD | no autism)). 1,809 of the 7,403 (1,279 of the 5,329 with any chance of
        ##      phase two) refused, so they can never have an ADOS-4 or SCID-II; pooling them with the consenters assumed refusal is
        ##      unrelated to the classes given the screens and covariates. With consent in the model the missing references depend
        ##      only on what the model sees. The indicator is centred at its wt_ints1-weighted share, as every other column, and is
        ##      the last column of X_prevalence, prior N(0, 0.375) logit on both conditions.
        if (full_ASPD_strata == 1 || consent_on_prevalence == 1) {
                sim_file_path <- file.path(script_dir_use, "R_fn_sim_4class_joint_LC_MVOP_data.R")
                if (!file.exists(sim_file_path)) sim_file_path <- file.path(getwd(), "R_fn_sim_4class_joint_LC_MVOP_data.R")   ## on ALICE beside the runner
                source(file = sim_file_path, local = TRUE)
                apms_dta_path <- file.path(script_dir_use, "apms07arch.dta")
                if (!file.exists(apms_dta_path)) apms_dta_path <- file.path(getwd(), "apms07arch.dta")   ## on ALICE beside the runner
                if (!file.exists(apms_dta_path)) stop("APMS_FULL_ASPD_STRATA = 1 and APMS_CONSENT_ON_PREVALENCE = 1 need the APMS 2007 archive file apms07arch.dta")
                raw <- foreign::read.dta(file = apms_dta_path, convert.factors = FALSE)
                grouping <- fn_apms_phase_one_groups(raw = raw)
                if (!identical(as.integer(grouping$pop), as.integer(sd_ref$pop))) stop("the archive's six groups are not the fitted file's groups row by row")
                phase_one_weight <- as.numeric(raw$wt_ints1)
                normalised_weight <- phase_one_weight / sum(phase_one_weight)
        }
        if (consent_on_prevalence == 1) {
                if (!all(raw$FollUpGrp %in% 1:2)) stop("FollUpGrp is not 1 or 2 for everyone")
                consent <- as.numeric(raw$FollUpGrp == 1)
                sd_ref$X_prevalence <- cbind(sd_ref$X_prevalence, consent_to_recontact = consent - sum(normalised_weight * consent))
                sd_ref$prevalence_covariate_labels <- c(sd_ref$prevalence_covariate_labels, "consent_to_recontact")
                sd_ref$n_prevalence_covariates <- ncol(sd_ref$X_prevalence)
                print(table(consent_to_recontact = consent, any_chance_of_phase_two = raw$eligible))
        }
        if (full_ASPD_strata == 1) {
                no_items <- is.na(grouping$aspd_stratum)
                finer_group <- ifelse(no_items,
                                      ifelse(grouping$psych_crit == 1L, 12L, 11L),
                                      ifelse(grouping$psych_crit == 1L,
                                             ifelse(grouping$aspd_stratum == 1L, 9L, 10L),
                                             pmin(grouping$aspd_stratum, 8L)))
                if (!all(tabulate(finer_group, nbins = 12L) > 0)) stop("a finer phase-one group is empty")
                old_stratum_columns <- which(grepl(pattern = "^stratum_", x = sd_ref$covariate_labels))
                other_columns <- setdiff(seq_len(sd_ref$n_covariates_max), old_stratum_columns)
                if (!identical(old_stratum_columns, (max(other_columns) + 1L):sd_ref$n_covariates_max)) stop("the stratum columns are not the last columns of X")
                X_finer <- array(data = 0.0, dim = c(dim(sd_ref$X)[1], sd_ref$N, length(other_columns) + 11L))
                X_finer[, , seq_along(other_columns)] <- sd_ref$X[, , other_columns]
                for (group_index in 2L:12L) {
                        indicator_centred <- as.numeric(finer_group == group_index) - sum(normalised_weight * as.numeric(finer_group == group_index))
                        for (test_index in seq_len(dim(sd_ref$X)[1])) X_finer[test_index, , length(other_columns) + group_index - 1L] <- indicator_centred
                }
                baseline_finer <- matrix(data = 0.0, nrow = nrow(sd_ref$baseline_case), ncol = length(other_columns) + 11L)
                baseline_finer[, seq_along(other_columns)] <- sd_ref$baseline_case[, other_columns]
                sd_ref$X <- X_finer
                sd_ref$baseline_case <- baseline_finer
                sd_ref$covariate_labels <- c(sd_ref$covariate_labels[other_columns], sprintf("stratum_%d_vs_1", 2L:12L))
                sd_ref$n_covariates_max <- length(sd_ref$covariate_labels)
                sd_ref$n_covs_per_outcome[] <- sd_ref$n_covariates_max
                sd_ref$pop <- finer_group
                sd_ref$n_pops <- 12L
                sd_ref$pop_weight <- as.numeric(tapply(phase_one_weight, finer_group, sum))
                print(data.frame(group = 1:12,
                                 cell = c(paste0("no psychosis, ASPD stratum ", 1:7), "no psychosis, ASPD stratum 8-9", "psychosis, ASPD stratum 1",
                                          "psychosis, ASPD stratum 2-9", "no psychosis, no ASPD item answered", "psychosis, no ASPD item answered"),
                                 n = tabulate(finer_group, nbins = 12L)), row.names = FALSE)
        }
        ## ---- consent on accuracy, all four tests: on the AQ-20 and BPD screen (taken by everyone) it allows a refuser who answers
        ##      the self-report screens more guardedly within a class; every ADOS-4 and SCID-II is a consenter's, so on those two
        ##      tests the shift is its prior alone, N(0, 0.225) probit, and carries that uncertainty into their population accuracy
        ##      instead of assuming the references work the same in the refusers. The column goes just before the stratum
        ##      columns, which stay the last n_pops - 1 columns of X.
        if (consent_on_prevalence == 1) {
                stratum_column_positions <- which(grepl(pattern = "^stratum_", x = sd_ref$covariate_labels))
                columns_before <- setdiff(seq_len(sd_ref$n_covariates_max), stratum_column_positions)
                X_with_consent <- array(data = 0.0, dim = c(dim(sd_ref$X)[1], sd_ref$N, sd_ref$n_covariates_max + 1L))
                X_with_consent[, , seq_along(columns_before)] <- sd_ref$X[, , columns_before]
                for (test_index in seq_len(dim(sd_ref$X)[1])) X_with_consent[test_index, , length(columns_before) + 1L] <- consent - sum(normalised_weight * consent)
                X_with_consent[, , length(columns_before) + 1L + seq_along(stratum_column_positions)] <- sd_ref$X[, , stratum_column_positions]
                baseline_with_consent <- matrix(data = 0.0, nrow = nrow(sd_ref$baseline_case), ncol = sd_ref$n_covariates_max + 1L)
                baseline_with_consent[, seq_along(columns_before)] <- sd_ref$baseline_case[, columns_before]
                baseline_with_consent[, length(columns_before) + 1L + seq_along(stratum_column_positions)] <- sd_ref$baseline_case[, stratum_column_positions]
                sd_ref$X <- X_with_consent
                sd_ref$baseline_case <- baseline_with_consent
                sd_ref$covariate_labels <- c(sd_ref$covariate_labels[columns_before], "consent_to_recontact", sd_ref$covariate_labels[stratum_column_positions])
                sd_ref$n_covariates_max <- length(sd_ref$covariate_labels)
                sd_ref$n_covs_per_outcome[] <- sd_ref$n_covariates_max
        }
        ## ---- the standardisation set (one row per pattern of group and covariates) again, from the same function as the data file
        if (full_ASPD_strata == 1 || consent_on_prevalence == 1) {
                standardisation <- fn_build_standardisation_set(stan_data = sd_ref, survey_weight = phase_one_weight, collapse_to_unique_patterns = TRUE,
                                                                max_patterns_before_warning = 100000L, verbose = FALSE)
                sd_ref$n_standardisation <- standardisation$n_standardisation
                sd_ref$standardisation_index <- standardisation$standardisation_index
                sd_ref$standardisation_weight <- standardisation$standardisation_weight
        }

        n_class <- 4L
        n_tests <- as.integer(x = sd_ref$n_tests)
        n_ordinal_tests <- as.integer(x = sd_ref$n_ordinal_tests)
        n_pops <- as.integer(x = sd_ref$n_pops)
        n_prev_cov <- as.integer(x = sd_ref$n_prevalence_covariates)
        n_accuracy_cov <- as.integer(x = sd_ref$n_covariates_max)
        n_covariates_max <- n_accuracy_cov + 1L
        stratum_columns <- (n_covariates_max - n_pops + 2L):n_covariates_max   ## the group (stratum) shifts, the last n_pops - 1 columns of X after the intercept
        consent_column <- min(stratum_columns) - 1L   ## consent to recontact, just before the stratum columns (only with APMS_CONSENT_ON_PREVALENCE = 1)
        n_cat_per_ord_test <- as.integer(x = sd_ref$n_cat_per_ord_test)
        n_thr_per_ord_test <- as.integer(x = sd_ref$n_thr_per_ord_test)
        test_condition <- as.integer(x = sd_ref$test_condition)
        class_D <- matrix( data = c(0L, 1L, 0L, 1L, 0L, 0L, 1L, 1L),
                           nrow = 4L,
                           ncol = 2L)

        if (is.null(x = n_rows_kept)) {
                N_use <- as.integer(x = sd_ref$N)
                rows_kept <- seq_len(length.out = N_use)
                std_index_use <- as.integer(x = sd_ref$standardisation_index)
                std_weight_use <- as.numeric(x = sd_ref$standardisation_weight)
                n_std_use <- as.integer(x = sd_ref$n_standardisation)
        } else {
                N_use <- as.integer(x = n_rows_kept)
                std_orig <- as.integer(x = sd_ref$standardisation_index)
                pop_orig <- as.integer(x = sd_ref$pop)
                w_orig <- as.numeric(x = sd_ref$standardisation_weight)
                rows_kept <- integer(length = 0L)
                per_pop <- max(4L, as.integer(x = floor(x = N_use / n_pops)))
                for (pop_index in seq_len(length.out = n_pops)) {
                        idx_g <- std_orig[pop_orig[std_orig] == pop_index]
                        take_g <- min(length(x = idx_g), per_pop)
                        rows_kept <- c(rows_kept, idx_g[seq_len(length.out = take_g)])
                }
                if (length(x = rows_kept) < N_use) {
                        rem <- setdiff(x = std_orig, y = rows_kept)
                        rows_kept <- c(rows_kept, rem[seq_len(length.out = N_use - length(x = rows_kept))])
                }
                rows_kept <- sort(x = rows_kept[seq_len(length.out = N_use)])
                n_std_use <- if (is.null(x = n_standardisation_rows_kept)) {
                        N_use
                } else {
                        min(N_use, as.integer(x = n_standardisation_rows_kept))
                }
                std_index_use <- seq_len(length.out = n_std_use)
                std_weight_use <- w_orig[match(x = rows_kept[std_index_use], table = std_orig)]
        }

        y_use <- sd_ref$y[rows_kept, , drop = FALSE]
        pop_use <- as.integer(x = sd_ref$pop)[rows_kept]
        X_prev_use <- sd_ref$X_prevalence[rows_kept, , drop = FALSE]

        X_arr <- array(data = 0.0, dim = c(n_class, n_tests, N_use, n_covariates_max))
        baseline_case <- array(data = 0.0, dim = c(n_class, n_tests, n_covariates_max))
        n_covs_per_outcome <- matrix( data = as.integer(x = n_covariates_max),
                                      nrow = n_class,
                                      ncol = n_tests)
        prior_beta_mean <- array(data = 0.0, dim = c(n_class, n_covariates_max, n_tests))
        prior_beta_sd <- array(data = 0.5, dim = c(n_class, n_covariates_max, n_tests))

        for (class_index in seq_len(length.out = n_class)) {
                for (test_index in seq_len(length.out = n_tests)) {
                        X_arr[class_index, test_index, , 1L] <- 1.0
                        X_arr[class_index, test_index, , 2L:n_covariates_max] <- sd_ref$X[test_index, rows_kept, ]
                        baseline_case[class_index, test_index, 1L] <- 1.0
                        baseline_case[class_index, test_index, 2L:n_covariates_max] <- sd_ref$baseline_case[test_index, ]

                        prior_beta_mean[class_index, 1L, test_index] <- 0.0
                        prior_beta_sd[class_index, 1L, test_index] <- 1.0

                        if (!is_clin && !is_weak_tightened) {
                                prior_beta_mean[class_index, 2L, test_index] <- 0.0
                                prior_beta_sd[class_index, 2L, test_index] <- 0.75
                                prior_beta_mean[class_index, 3L:37L, test_index] <- 0.0
                                prior_beta_sd[class_index, 3L:37L, test_index] <- 0.50
                                prior_beta_mean[class_index, stratum_columns, test_index] <- 0.0
                                prior_beta_sd[class_index, stratum_columns, test_index] <- 1.00
                        } else {
                                ## the weak set of the priors sheet (Core_Priors rows M01 to M13, column H), PROBIT scale (the sheet's logit SD x 0.6).
                                ## The clinical sets 3 and 4 take the same SDs and add the directional means set after this loop.
                                ## Column k of prior_beta_sd is accuracy covariate k minus one (column one is the intercept): sex, age, verbal IQ, IQ missing,
                                ## ethnicity (with its missing indicator), marital, qualifications (with missing), income (with missing), economic activity,
                                ## tenure (with missing), deprivation, benefit, benefit missing, then the psychosis / antisocial groups two to six vs one.
                                prior_beta_mean[class_index, 2L:n_covariates_max, test_index] <- 0.0
                                prior_beta_sd[class_index, 2L, test_index] <- 0.5     ## M01 sex (0.83 logit)
                                prior_beta_sd[class_index, 3L, test_index] <- if (test_index %in% c(2L, 4L)) 0.5 else 0.25   ## M02 age, per decade, every class: SCID-II and BPD screen 0.5, ADOS-4 and AQ-20 0.25
                                prior_beta_sd[class_index, 4L, test_index] <- 0.125   ## M03 verbal IQ, per 15 points (0.21 logit)
                                prior_beta_sd[class_index, 5L, test_index] <- 0.1875  ## M12a verbal IQ missing (0.31 logit): no NART score vs IQ 100, not a per-15-point slope
                                prior_beta_sd[class_index, c(6L, 8L, 9L, 10L), test_index] <- 0.30    ## M04 ethnicity (0.5 logit)
                                prior_beta_sd[class_index, 7L, test_index] <- 0.225   ## M12 missing indicator
                                prior_beta_sd[class_index, 11L:15L, test_index] <- 0.25    ## M06 marital status, each level vs married
                                prior_beta_sd[class_index, c(16L, 18L, 19L, 20L, 21L), test_index] <- 0.125   ## M07 qualifications, each level vs degree (0.21 logit)
                                prior_beta_sd[class_index, 17L, test_index] <- 0.125   ## M12b qualifications missing (0.21 logit)
                                prior_beta_sd[class_index, 22L:26L, test_index] <- 0.225   ## M08 income (0.375 logit; column 23 is its missing indicator, M12)
                                prior_beta_sd[class_index, 27L:28L, test_index] <- 0.225   ## M05 economic activity (0.375 logit)
                                prior_beta_sd[class_index, 29L:31L, test_index] <- 0.225   ## M09 tenure (0.375 logit; column 30 is its missing indicator, M12)
                                prior_beta_sd[class_index, 32L:35L, test_index] <- 0.225   ## M10 deprivation (0.375 logit)
                                prior_beta_sd[class_index, 36L:37L, test_index] <- 0.225   ## M11 benefit (0.375 logit); column 37 is its missing indicator, M12
                                prior_beta_sd[class_index, stratum_columns, test_index] <- 1.0     ## M13 psychosis / antisocial group (stratum) shifts
                                if (consent_on_prevalence == 1) prior_beta_sd[class_index, consent_column, test_index] <- 0.225   ## consent to recontact, every test (0.375 logit, the middle of 0.25 to 0.5; the M12 value)
                        }
                }
        }

        ## ---- the clinical sets 3 and 4: directional accuracy means on the weak set's SDs (priors sheet, Meas_Covariates_41x8, clinical
        ##      columns). A mean is a fraction of its prior SD: 1 SD for strong single effects, 0.5 SD by default, 0.25 SD for weaker or
        ##      collinear hardship markers (so they cannot stack); age is -0.15 for each ten years (about 0.3 SD; -1.2 probit from the
        ##      youngest to the oldest respondent). Directions come from studies other than APMS 2007. Columns: sex = 2, age = 3,
        ##      verbal IQ = 4, South Asian = 9, single = 12, divorced = 14, separated = 15, no qualifications = 21, highest income
        ##      quintile = 22, lowest income quintile = 26, unemployed = 27, social renter = 29, most deprived quintile = 35.
        ##      own = the test's own condition present in the class.
        if (is_clin) {
                for (class_index in seq_len(length.out = n_class)) {
                        for (test_index in seq_len(length.out = n_tests)) {
                                own <- class_D[class_index, test_condition[test_index]]
                                if (test_index == 1L) {   ## ADOS-4
                                        if (own == 1L) prior_beta_mean[class_index, 2L, test_index] <- if (is_modern) -0.5 else -0.25   ## camouflaging (Lai 2011, 2017): 1 SD, half in the old definition
                                        prior_beta_mean[class_index, 4L, test_index] <- if (own == 0L) -0.125 else -0.0625   ## lower verbal ability raises social-communication scores; verbal compensation
                                }
                                if (test_index == 2L) {   ## SCID-II
                                        if (own == 1L) prior_beta_mean[class_index, 2L, test_index] <- 0.25   ## BPD criteria built around the internalising presentation
                                        prior_beta_mean[class_index, 3L, test_index] <- -0.15   ## older people endorse impulsivity items less (Hoertel 2014)
                                        prior_beta_mean[class_index, c(14L, 15L), test_index] <- 0.125   ## the unstable-relationships criterion
                                }
                                if (test_index == 3L) {   ## AQ-20
                                        if (own == 0L) {
                                                prior_beta_mean[class_index, 2L, test_index] <- -0.25    ## non-autistic women score lower (Baron-Cohen 2001; Ruzich 2015)
                                                prior_beta_mean[class_index, 9L, test_index] <- 0.15     ## South Asian samples score higher (Freeth 2013)
                                                prior_beta_mean[class_index, 12L, test_index] <- 0.0625  ## single: sub-threshold social difficulty
                                        } else {
                                                prior_beta_mean[class_index, 4L, test_index] <- 0.0625   ## more insight into one's own traits
                                        }
                                }
                                if (test_index == 4L) {   ## BPD screen
                                        prior_beta_mean[class_index, 2L, test_index] <- 0.25
                                        prior_beta_mean[class_index, 3L, test_index] <- -0.15
                                        prior_beta_mean[class_index, c(14L, 15L), test_index] <- 0.125
                                }
                                if (own == 0L && test_index %in% c(3L, 4L)) {   ## current distress inflates the self-report screens of people without the condition
                                        prior_beta_mean[class_index, 21L, test_index] <- 0.03125   ## no qualifications (0.25 SD)
                                        prior_beta_mean[class_index, 22L, test_index] <- -0.1125   ## highest income quintile (0.5 SD)
                                        prior_beta_mean[class_index, 26L, test_index] <- 0.1125    ## lowest income quintile
                                        prior_beta_mean[class_index, 27L, test_index] <- 0.1125    ## unemployed
                                        prior_beta_mean[class_index, c(29L, 35L), test_index] <- 0.05625   ## social renter, most deprived quintile (0.25 SD)
                                }
                        }
                }
        }

        if (!is_clin && !is_weak_tightened) {
                prior_beta_prevalence_A_mean <- rep(x = 0.0, times = n_prev_cov)
                prior_beta_prevalence_A_sd <- c(1.0, rep(x = 0.75, times = n_prev_cov - 1L))
                prior_beta_prevalence_B_mean <- rep(x = 0.0, times = n_prev_cov)
                prior_beta_prevalence_B_sd <- c(1.0, rep(x = 0.75, times = n_prev_cov - 1L))
        } else {
                ## the weak set of the priors sheet (Core_Priors rows C01 to C12, column H), LOGIT scale, mean 0, the same SD on logit Pr(autism)
                ## and on logit Pr(BPD | no autism). Prevalence covariate order: sex, age, verbal IQ, IQ missing, ethnicity (with missing), marital,
                ## qualifications (with missing), income (with missing), economic activity, tenure (with missing), deprivation, benefit, benefit missing.
                prior_beta_prevalence_A_mean <- rep(x = 0.0, times = n_prev_cov)
                prior_beta_prevalence_A_sd <- rep(x = 0.50, times = n_prev_cov)   ## C01 sex, C02 age, C05 marital, C06 qualifications, C07 income, C08 activity, C09 tenure, C10 deprivation, C12 missing indicators
                prior_beta_prevalence_A_sd[3L] <- 0.25    ## C03 verbal IQ, per 15 points
                prior_beta_prevalence_A_sd[4L] <- 0.375   ## C12a verbal IQ missing: no NART score vs IQ 100, not a per-15-point slope
                prior_beta_prevalence_A_sd[c(15L, 17L, 18L, 19L, 20L)] <- 0.25   ## C06 qualifications, each level vs degree
                prior_beta_prevalence_A_sd[16L] <- 0.25   ## C12b qualifications missing
                prior_beta_prevalence_A_sd[c(5L, 7L, 8L, 9L)] <- 0.375   ## C04 ethnicity (its missing indicator, 6, stays at 0.5, C12)
                prior_beta_prevalence_A_sd[35L] <- 0.75   ## C11 any reported benefit
                if (consent_on_prevalence == 1) prior_beta_prevalence_A_sd[n_prev_cov] <- 0.375   ## consent to recontact, the last column (the middle of 0.25 to 0.5 logit)
                prior_beta_prevalence_B_mean <- prior_beta_prevalence_A_mean
                prior_beta_prevalence_B_sd <- prior_beta_prevalence_A_sd
                prior_beta_prevalence_A_sd[2L] <- 0.125   ## C02 age -> autism, per decade (lifelong: the core does not change with age, the presentation is on the accuracy side)
                prior_beta_prevalence_B_sd[2L] <- 0.5     ## C02 age -> BPD, per decade (BPD remits with age)
        }
        ## ---- the clinical sets 3 and 4: the weak set's SDs with directional means (priors sheet, Prev_Covariates_36, clinical columns),
        ##      logit scale; 0.5 SD by default, 1 SD for divorced / separated on BPD, 0.25 SD for the weaker or collinear hardship markers.
        ##      Sex 0 on both in the modern definition (the sex gap sits in test accuracy); the old pre-2007 definition keeps fewer women
        ##      and lower verbal IQ in autism (Fombonne 2003, 2005). Covariate positions as in the sheet's Cov_Idx column.
        if (is_clin) {
                prior_beta_prevalence_A_mean[1L] <- if (is_modern) 0.0 else -0.75   ## sex
                prior_beta_prevalence_A_mean[3L] <- if (is_modern) 0.0 else -0.25   ## verbal IQ
                prior_beta_prevalence_B_mean[2L] <- -0.25   ## age: BPD remits (0.5 SD, about -1 logit from age 20 to 60)
                prior_beta_prevalence_A_mean[11L] <- 0.25   ## single
                prior_beta_prevalence_B_mean[11L] <- 0.25
                prior_beta_prevalence_B_mean[c(13L, 14L)] <- 0.5   ## divorced, separated
                prior_beta_prevalence_B_mean[20L] <- 0.0625   ## no qualifications
                prior_beta_prevalence_A_mean[21L] <- -0.25   ## highest income quintile
                prior_beta_prevalence_B_mean[21L] <- -0.25
                prior_beta_prevalence_A_mean[c(25L, 26L)] <- 0.25   ## lowest income quintile, unemployed
                prior_beta_prevalence_B_mean[c(25L, 26L)] <- 0.25
                prior_beta_prevalence_A_mean[c(27L, 28L)] <- 0.125   ## economically inactive, social renter
                prior_beta_prevalence_B_mean[c(27L, 28L)] <- 0.125
                prior_beta_prevalence_B_mean[34L] <- 0.125   ## most deprived quintile
        }

        #### ---- Se / Sp priors on the probit scale at the two chosen cutoffs of each test (prior sheet rows A01-A04, B01-B04, S01-S08).
        ####      Rows: ADOS-4 (>= 7, >= 10), SCID-II (>= 3, >= 5), AQ-20 (>= 10, >= 14), BPD screen (>= 5, >= 7).
        base_Sp_mean <- matrix( data = c(1.929, 2.525, 1.545, 2.525, 1.098, 2.262, 1.101, 2.026),
                                nrow = 4L,
                                ncol = 2L,
                                byrow = TRUE)
        base_Sp_sd <- matrix( data = c(0.330, 0.288, 0.260, 0.288, 0.358, 0.315, 0.363, 0.281),
                              nrow = 4L,
                              ncol = 2L,
                              byrow = TRUE)
        base_Se_mean <- matrix( data = c(0.885, 0.326, 1.681, 0.867, 0.557, -0.159, 0.818, 0.326),
                                nrow = 4L,
                                ncol = 2L,
                                byrow = TRUE)
        base_Se_sd <- matrix( data = c(0.388, 0.363, 0.329, 0.251, 0.352, 0.348, 0.351, 0.363),
                              nrow = 4L,
                              ncol = 2L,
                              byrow = TRUE)

        ## three chosen cutoffs per test (the runner sets all three and their priors, from its prior table); the two base columns
        ## above fill the first two and the third repeats the second until the runner overwrites it
        base_Sp_mean <- cbind(base_Sp_mean, base_Sp_mean[, 2L])
        base_Sp_sd <- cbind(base_Sp_sd, base_Sp_sd[, 2L])
        base_Se_mean <- cbind(base_Se_mean, base_Se_mean[, 2L])
        base_Se_sd <- cbind(base_Se_sd, base_Se_sd[, 2L])
        n_chosen_cutoffs_max <- 3L
        n_chosen_cutoffs <- matrix( data = 3L,
                                    nrow = n_class,
                                    ncol = n_ordinal_tests)
        chosen_cutoffs <- array(data = 1L, dim = c(n_class, n_ordinal_tests, n_chosen_cutoffs_max))
        prior_Se_Sp_link_mean_SD <- array( data = 0.0,
                                           dim = c(n_class, n_ordinal_tests, n_chosen_cutoffs_max, 2L))

        x01_mu <- if (is_clin) 0.50 else 0.00
        x01_sd <- if (is_clin) 0.50 else 1.00
        x02_mu <- if (is_clin) 0.70 else 0.00
        x02_sd <- if (is_clin) 0.45 else 1.00
        x03_mu <- if (is_clin) 0.50 else 0.00
        x03_sd <- if (is_clin) 0.50 else 1.00
        x04_mu <- if (is_clin) 0.25 else 0.00
        x04_sd <- if (is_clin) 0.50 else 1.00
        x_comorbid_sd <- if (is_clin) 0.50 else 0.75

        for (class_index in seq_len(length.out = n_class)) {
                for (ord_test_index in seq_len(length.out = n_ordinal_tests)) {
                        chosen_cutoffs[class_index, ord_test_index, ] <- as.integer( x = c(sd_ref$chosen_cutoffs[1L, ord_test_index, 1:2], sd_ref$chosen_cutoffs[1L, ord_test_index, 2L] + 1L))
                        own_present <- class_D[class_index, test_condition[ord_test_index]]
                        other_present <- class_D[class_index, 3L - test_condition[ord_test_index]]
                        if (own_present == 0L && other_present == 0L) {
                                prior_Se_Sp_link_mean_SD[class_index, ord_test_index, , 1L] <- base_Sp_mean[ord_test_index, ]
                                prior_Se_Sp_link_mean_SD[class_index, ord_test_index, , 2L] <- base_Sp_sd[ord_test_index, ]
                        } else if (own_present == 1L && other_present == 0L) {
                                prior_Se_Sp_link_mean_SD[class_index, ord_test_index, , 1L] <- base_Se_mean[ord_test_index, ]
                                prior_Se_Sp_link_mean_SD[class_index, ord_test_index, , 2L] <- base_Se_sd[ord_test_index, ]
                        } else if (own_present == 0L && other_present == 1L) {
                                if (ord_test_index == 2L) {
                                        delta_mu <- x01_mu
                                        delta_sd <- x01_sd
                                } else if (ord_test_index == 4L) {
                                        delta_mu <- x02_mu
                                        delta_sd <- x02_sd
                                } else if (ord_test_index == 3L) {
                                        delta_mu <- x03_mu
                                        delta_sd <- x03_sd
                                } else {
                                        delta_mu <- x04_mu
                                        delta_sd <- x04_sd
                                }
                                prior_Se_Sp_link_mean_SD[class_index, ord_test_index, , 1L] <- base_Sp_mean[ord_test_index, ] - delta_mu
                                prior_Se_Sp_link_mean_SD[class_index, ord_test_index, , 2L] <- sqrt( x = base_Sp_sd[ord_test_index, ]^2 + delta_sd^2)
                        } else {
                                prior_Se_Sp_link_mean_SD[class_index, ord_test_index, , 1L] <- base_Se_mean[ord_test_index, ]
                                prior_Se_Sp_link_mean_SD[class_index, ord_test_index, , 2L] <- sqrt( x = base_Se_sd[ord_test_index, ]^2 + x_comorbid_sd^2)
                        }
                }
        }

        lb_corr <- array(data = -1.0, dim = c(n_class, n_tests, n_tests))
        ub_corr <- array(data = 1.0, dim = c(n_class, n_tests, n_tests))
        if (!free_corr) {
                ## one row per class (2 = 10 autism only, 3 = 01 BPD only, 4 = 11 both); class 1 (00, neither condition)
                ## keeps (-1, 1) in every fit: the data decide there.
                ## tests: 1 = ADOS-4, 2 = SCID-II, 3 = AQ-20, 4 = BPD screen
                ##                                 ADOS-AQ      SCID-BPDscr    ADOS-SCID     AQ-BPDscr      ADOS-BPDscr    SCID-AQ
                lower_by_class <- rbind( c(NA,    NA,          NA,            NA,           NA,            NA),
                                         c(-0.50, -0.50,       -0.50,         -0.25,        -0.75,         -0.50),
                                         c(-0.50, -0.25,       -0.50,         -0.25,        -0.75,         -0.50),
                                         c(-0.50, -0.25,       -0.50,         -0.25,        -0.75,         -0.50))
                upper_by_class <- rbind( c(NA,    NA,          NA,            NA,           NA,            NA),
                                         c(0.75,  1.00,        0.75,          0.75,         0.75,          0.75),
                                         c(0.75,  1.00,        0.75,          0.75,         0.75,          0.75),
                                         c(0.75,  1.00,        0.75,          0.75,         0.75,          0.75))
                pair_rows <- c(3L, 4L, 2L, 4L, 4L, 3L)
                pair_cols <- c(1L, 2L, 1L, 3L, 1L, 2L)
                for (class_index in 2L:n_class) {
                        for (pair_index in seq_len(length.out = 6L)) {
                                lb_corr[class_index, pair_rows[pair_index], pair_cols[pair_index]] <- lower_by_class[class_index, pair_index]
                                ub_corr[class_index, pair_rows[pair_index], pair_cols[pair_index]] <- upper_by_class[class_index, pair_index]
                        }
                        for (row_index in seq_len(length.out = n_tests)) {
                                for (col_index in row_index:n_tests) {
                                        lb_corr[class_index, row_index, col_index] <- lb_corr[class_index, col_index, row_index]
                                        ub_corr[class_index, row_index, col_index] <- ub_corr[class_index, col_index, row_index]
                                }
                                lb_corr[class_index, row_index, row_index] <- 1.0
                                ub_corr[class_index, row_index, row_index] <- 1.0
                        }
                }
        } else {
                for (class_index in seq_len(length.out = n_class)) {
                        for (row_index in seq_len(length.out = n_tests)) {
                                lb_corr[class_index, row_index, row_index] <- 1.0
                                ub_corr[class_index, row_index, row_index] <- 1.0
                        }
                }
        }

        ## Pr(autism) 95% intervals: modern ASD [2.0%, 6.5%] (O'Nions about 2.9%; CDC ADDM 3.2% national, 5.3% California;
        ## Northern Ireland school census 5.9% to 6.2%; APMS ADOS-4 >= 7 positives 1.47% caps Pr(autism) x Se); old pre-2007 [1%, 4%]
        prior_Pr_A_95_pct <- if (is_modern) c(2.0, 6.5) else c(1.0, 4.0)
        prior_mu_logit_A_mean <- if (is_modern) (qlogis(prior_Pr_A_95_pct[1] / 100) + qlogis(prior_Pr_A_95_pct[2] / 100)) / 2 else -3.887
        prior_mu_logit_A_sd <- if (is_modern) (qlogis(prior_Pr_A_95_pct[2] / 100) - qlogis(prior_Pr_A_95_pct[1] / 100)) / (2 * qnorm(0.975)) else 0.361
        prior_mu_logit_B_mean <- -4.181   ## with use_pop_prev_prior = 2 this is the prior on logit Pr(BPD | no autism) (population)
        prior_mu_logit_B_sd <- 0.360
        prior_sigma_logit_A_sd <- 0.75   ## priors sheet row 5: half-normal(0, 0.75) on the SD of the six psychosis / antisocial group intercepts of logit Pr(autism)
        prior_sigma_logit_B_sd <- 1.0    ## priors sheet row 7: half-normal(0, 1.0) for logit Pr(BPD | no autism) (BPD clusters an order of magnitude in the psychosis-screen and antisocial groups)
        ## the prior on Pr(autism | BPD) (use_pop_prev_prior = 3), 95% interval in percent: floor = the lower end of the set's Pr(autism)
        ## prior (no association); modern ASD reaches higher (female / masking presentations overlap BPD diagnoses)
        prior_Pr_A_given_B_95_pct <- if (is_modern) c(4, 50) else c(1, 25)
        prior_logit_prob_B_given_A_mean <- (qlogis(prior_Pr_A_given_B_95_pct[1] / 100) + qlogis(prior_Pr_A_given_B_95_pct[2] / 100)) / 2
        prior_logit_prob_B_given_A_sd <- (qlogis(prior_Pr_A_given_B_95_pct[2] / 100) - qlogis(prior_Pr_A_given_B_95_pct[1] / 100)) / (2 * qnorm(0.975))

        cutoff_category <- if (is_modern) {
                as.integer(x = c(8L, 6L, 11L, 6L))
        } else {
                as.integer(x = c(11L, 6L, 11L, 6L))
        }

        stan_data <- list( N = N_use,
                           n_tests = n_tests,
                           n_binary_tests = 0L,
                           n_ordinal_tests = n_ordinal_tests,
                           n_cat_per_ord_test = n_cat_per_ord_test,
                           n_thr_per_ord_test = n_thr_per_ord_test,
                           prior_dirichlet_alpha = array( data = 1.0,
                                                          dim = c(n_class, max(n_cat_per_ord_test), n_ordinal_tests)),
                           y = y_use,
                           n_pops = n_pops,
                           pop = pop_use,
                           test_condition = test_condition,
                           is_perfect_ref = as.integer(x = c(0L, 0L, 0L, 0L)),
                           perfect_ref_M = 8.0,
                           n_covariates_max = n_covariates_max,
                           X = X_arr,
                           n_covs_per_outcome = n_covs_per_outcome,
                           n_prevalence_covariates = n_prev_cov,
                           X_prevalence = X_prev_use,
                           prior_beta_prevalence_A_mean = prior_beta_prevalence_A_mean,
                           prior_beta_prevalence_A_sd = prior_beta_prevalence_A_sd,
                           prior_beta_prevalence_B_mean = prior_beta_prevalence_B_mean,
                           prior_beta_prevalence_B_sd = prior_beta_prevalence_B_sd,
                           corr_force_positive = 0L,
                           pool_correlations_across_classes = 0L,   ## 0 = one independent correlation matrix per class
                           prior_LKJ_global = 2.0,
                           prior_LKJ_departure = 10.0,
                           prior_lambda_shape_a = 1.0,
                           prior_lambda_shape_b = 4.0,
                           known_values_list = array(data = 0.0, dim = c(n_class, n_tests, n_tests)),
                           known_values_indicator_list = array(data = 0.0, dim = c(n_class, n_tests, n_tests)),
                           lb_corr = lb_corr,
                           ub_corr = ub_corr,
                           known_num = 0L,
                           overflow_threshold = 5.0,
                           underflow_threshold = -5.0,
                           C_raw_lower = -10.0,
                           C_raw_upper = 2.5,
                           prior_only = as.integer(x = prior_only),
                           prior_beta_mean = prior_beta_mean,
                           prior_beta_sd = prior_beta_sd,
                           prior_LKJ = matrix( data = c(4.0, 4.0, 4.0, 4.0),   ## LKJ eta per class (00, 10, 01, 11): priors sheet row 51, LKJ(4) in every class
                                               nrow = n_class,
                                               ncol = 1L),
                           prior_mu_logit_A_mean = prior_mu_logit_A_mean,
                           prior_mu_logit_A_sd = prior_mu_logit_A_sd,
                           prior_mu_logit_B_mean = prior_mu_logit_B_mean,
                           prior_mu_logit_B_sd = prior_mu_logit_B_sd,
                           prior_sigma_logit_A_sd = prior_sigma_logit_A_sd,
                           prior_sigma_logit_B_sd = prior_sigma_logit_B_sd,
                           prior_logit_prob_B_given_A_mean = prior_logit_prob_B_given_A_mean,
                           prior_logit_prob_B_given_A_sd = prior_logit_prob_B_given_A_sd,
                           pop_weight = as.numeric(x = sd_ref$pop_weight),
                           use_pop_prev_prior = 3L,   ## 3 = priors on Pr(autism), Pr(autism | BPD), Pr(BPD | no autism): each stated prior is the real prior; the prior_logit_prob_B_given_A_mean / _sd arguments carry the Pr(autism | BPD) prior
                           Phi_type = 1L,
                           handle_numerical_issues = 1L,
                           fully_vectorised = 1L,
                           baseline_case = baseline_case,
                           use_Se_Sp_prior = 1L,
                           n_chosen_cutoffs_max = n_chosen_cutoffs_max,
                           n_chosen_cutoffs = n_chosen_cutoffs,
                           chosen_cutoffs = chosen_cutoffs,
                           prior_Se_Sp_dirichlet_A = array( data = 1.0,
                                                            dim = c(n_class, n_ordinal_tests, n_chosen_cutoffs_max + 1L)),
                           prior_Se_Sp_beta = array( data = 1.0,
                                                     dim = c(n_class, n_ordinal_tests, n_chosen_cutoffs_max, 2L)),
                           prior_Se_Sp_link_mean_SD = prior_Se_Sp_link_mean_SD,
                           use_pop_Se_Sp_prior = 1L,
                           n_standardisation = n_std_use,
                           standardisation_index = std_index_use,
                           standardisation_weight = std_weight_use,
                           use_label_constraint = as.integer(x = use_label_constraint),
                           reference_test = as.integer(x = c(1L, 2L)),
                           cutoff_category = cutoff_category)
        return(stan_data)
        
}

#### -------------------------------------------------------------------------------------
#### Convert Stan data list into BayesMVP model_args_list for Model_type = "CLC_MVOP"
#### -------------------------------------------------------------------------------------
fn_build_CLC_MVOP_model_args_from_stan_data <- function( stan_data,
                                                         num_chunks,
                                                         vect_type,
                                                         Phi_type,
                                                         inv_Phi_type,
                                                         nuisance_transformation) {
  
        model_args_list <- list( N = stan_data$N,
                                 n_tests = stan_data$n_tests,
                                 n_class = 4L,
                                 y = stan_data$y,
                                 n_cat_per_ord_test = stan_data$n_cat_per_ord_test,
                                 n_pops = stan_data$n_pops,
                                 pop = stan_data$pop,
                                 pop_weight = stan_data$pop_weight,
                                 class_D = matrix( data = c(0L, 1L, 0L, 1L, 0L, 0L, 1L, 1L),
                                                   nrow = 4L,
                                                   ncol = 2L),
                                 test_condition = stan_data$test_condition,
                                 is_perfect_ref = stan_data$is_perfect_ref,
                                 perfect_ref_M = stan_data$perfect_ref_M,
                                 n_covariates_max = stan_data$n_covariates_max,
                                 X = stan_data$X,
                                 n_covs_per_outcome = stan_data$n_covs_per_outcome,
                                 n_prevalence_covariates = stan_data$n_prevalence_covariates,
                                 X_prevalence = stan_data$X_prevalence,
                                 prior_beta_prevalence_A_mean = stan_data$prior_beta_prevalence_A_mean,
                                 prior_beta_prevalence_A_sd = stan_data$prior_beta_prevalence_A_sd,
                                 prior_beta_prevalence_B_mean = stan_data$prior_beta_prevalence_B_mean,
                                 prior_beta_prevalence_B_sd = stan_data$prior_beta_prevalence_B_sd,
                                 corr_force_positive = (stan_data$corr_force_positive == 1L),
                                 pool_correlations_across_classes = stan_data$pool_correlations_across_classes,
                                 pool_cutpoints_across_classes = stan_data$pool_cutpoints_across_classes,
                                 prior_kappa_mean = stan_data$prior_kappa_mean,
                                 prior_kappa_SD = stan_data$prior_kappa_SD,
                                 prior_kappa_dof = stan_data$prior_kappa_dof,
                                 random_covariates = if (is.null(stan_data$random_covariates)) 0L else as.integer(stan_data$random_covariates),
                                 prior_tau_cov_sd = if (!is.null(stan_data$prior_tau_cov_sd)) as.numeric(stan_data$prior_tau_cov_sd) else NA_real_,
                                 prior_LKJ_global = stan_data$prior_LKJ_global,
                                 prior_LKJ_departure = stan_data$prior_LKJ_departure,
                                 prior_lambda_shape_a = stan_data$prior_lambda_shape_a,
                                 prior_lambda_shape_b = stan_data$prior_lambda_shape_b,
                                 known_values_list = stan_data$known_values_list,
                                 known_values_indicator_list = stan_data$known_values_indicator_list,
                                 lb_corr = stan_data$lb_corr,
                                 ub_corr = stan_data$ub_corr,
                                 prior_LKJ = stan_data$prior_LKJ,
                                 overflow_threshold = stan_data$overflow_threshold,
                                 underflow_threshold = stan_data$underflow_threshold,
                                 C_raw_lower = stan_data$C_raw_lower,
                                 C_raw_upper = stan_data$C_raw_upper,
                                 prior_only = (stan_data$prior_only == 1L),
                                 prior_beta_mean = stan_data$prior_beta_mean,
                                 prior_beta_sd = stan_data$prior_beta_sd,
                                 prior_dirichlet_alpha = stan_data$prior_dirichlet_alpha,
                                 use_pop_prev_prior = stan_data$use_pop_prev_prior,
                                 prior_mu_logit_A_mean = stan_data$prior_mu_logit_A_mean,
                                 prior_mu_logit_A_sd = stan_data$prior_mu_logit_A_sd,
                                 prior_mu_logit_B_mean = stan_data$prior_mu_logit_B_mean,
                                 prior_mu_logit_B_sd = stan_data$prior_mu_logit_B_sd,
                                 prior_sigma_logit_A_sd = stan_data$prior_sigma_logit_A_sd,
                                 prior_sigma_logit_B_sd = stan_data$prior_sigma_logit_B_sd,
                                 prior_logit_prob_B_given_A_mean = stan_data$prior_logit_prob_B_given_A_mean,
                                 prior_logit_prob_B_given_A_sd = stan_data$prior_logit_prob_B_given_A_sd,
                                 baseline_case = stan_data$baseline_case,
                                 use_Se_Sp_prior = stan_data$use_Se_Sp_prior,
                                 n_chosen_cutoffs_max = stan_data$n_chosen_cutoffs_max,
                                 n_chosen_cutoffs = stan_data$n_chosen_cutoffs,
                                 chosen_cutoffs = stan_data$chosen_cutoffs,
                                 prior_Se_Sp_dirichlet_A = stan_data$prior_Se_Sp_dirichlet_A,
                                 prior_Se_Sp_beta = stan_data$prior_Se_Sp_beta,
                                 prior_Se_Sp_link_mean_SD = stan_data$prior_Se_Sp_link_mean_SD,
                                 prior_Se_Sp_gap_link_mean_SD = stan_data$prior_Se_Sp_gap_link_mean_SD,
                                 prior_Se_Sp_cutoff_correlation = stan_data$prior_Se_Sp_cutoff_correlation,   ## (NULL unless given: 0, independent)
                                 use_pop_Se_Sp_prior = stan_data$use_pop_Se_Sp_prior,
                                 n_standardisation = stan_data$n_standardisation,
                                 standardisation_index = stan_data$standardisation_index,
                                 standardisation_weight = stan_data$standardisation_weight,
                                 use_label_constraint = stan_data$use_label_constraint,
                                 reference_test = stan_data$reference_test,
                                 cutoff_category = stan_data$cutoff_category,
                                 num_chunks = num_chunks,
                                 vect_type = vect_type,
                                 Phi_type = Phi_type,
                                 inv_Phi_type = inv_Phi_type,
                                 nuisance_transformation = nuisance_transformation)
        return(model_args_list)
        
}

#### -------------------------------------------------------------------------------------
#### Build full real-data APMS 2007 Stan data list (N = 7403)
#### -------------------------------------------------------------------------------------
fn_build_APMS_4LC_real_data_spec <- function( config_name,
                                              free_corr,
                                              use_label_constraint,
                                              script_dir_use,
                                              full_ASPD_strata,
                                              consent_on_prevalence) {
  
        return( fn_build_locked_APMS_4_prior_set( prior_set_name = config_name,
                                                  free_corr = free_corr,
                                                  prior_only = 0L,
                                                  n_rows_kept = NULL,
                                                  n_standardisation_rows_kept = NULL,
                                                  use_label_constraint = use_label_constraint,
                                                  script_dir_use = script_dir_use,
                                                  full_ASPD_strata = full_ASPD_strata,
                                                  consent_on_prevalence = consent_on_prevalence))

}





