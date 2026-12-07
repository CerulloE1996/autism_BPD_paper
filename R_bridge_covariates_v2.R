## -| --------- 2c-v2. COVARIATES: accuracy (per test, per own-status) and prevalence  -------------------------
##
## Three separable parts:
##
##   (1) ACCURACY covariates go on ALL FOUR tests, not just the screens, and each carries its
##       own prior SD per own-status slice. The Stan field prior_beta_cov_sd is array[2] for this.
##
##   (2) PREVALENCE covariates enter the two latent logit-prevalences as ONE shared
##       coefficient per condition, on top of the stratum hierarchy. This is what replaces crossing
##       the six groups by sex: twelve exchangeable cells would leave group 6's male cell with zero
##       references and would estimate six separate male-female differences rather than one.
##
##   (3) The standardisation set replaces prediction_case. Population quantities average over
##       SUBJECTS at their own covariate profiles, weighted by the phase-one survey weight, so the
##       target stays "phase_one_weighted" and no covariate has to be constant within a stratum.
##
## PRIOR SDs ARE A SUBSTANTIVE CHOICE, NOT A DEFAULT. A tight zero-centred prior asserts the effect
## is SMALL; it does not assert a direction. A directional belief (e.g. lower ADOS sensitivity in
## women) goes in prior_mean_present, not in the SD.
##
## MISSING VALUES. APMS codes unavailable / refused as negative. Each covariate that has them gets a
## MISSING INDICATOR column and the covariate itself is set to its centred value of zero for those
## rows. The indicator absorbs any systematic difference in the missing group. This is the missing-
## indicator method: it is a modelling assumption, not a correction, and belongs in the limitations.
## Folding missing into the reference category (e.g. treating unknown ethnicity as white) would be
## worse, because it asserts a value that was not observed.
##
{
      ## ---- Archive variable lookup. The .dta's capitalisation is inconsistent and some of these
      ## variables have several plausible names across archive versions, so try candidates in order
      ## and fail loudly with what WAS found rather than silently returning NULL.
      fn_find_archive_variable <- function(candidate_names, description) {
            for (candidate in candidate_names) {
                  column_index <- which(tolower(names(raw)) == tolower(candidate))
                  if (length(column_index) == 1L) {
                        cat(sprintf("  %-28s -> %s\n", description, names(raw)[column_index]))
                        return(as.numeric(raw[[column_index]]))
                  }
            }
            close_matches <- grep(paste(candidate_names, collapse = "|"), names(raw),
                                  ignore.case = TRUE, value = TRUE)
            stop(sprintf(paste0("covariate variable not found: %s\n  tried: %s\n  similar names in the ",
                                ".dta: %s\n  Set the correct name in COVARIATE_SPEC before running."),
                         description, paste(candidate_names, collapse = ", "),
                         if (length(close_matches)) paste(close_matches, collapse = ", ") else "(none)"))
      }
      ##
      ## ---- Each covariate: how to build it, which tests it loads on, and its prior per own-status.
      ## accuracy_prior_sd_absent / _present are length 4, in test order R_A, R_B, Y_A, Y_B.
      ## An SD of 0 means "this covariate does not load on that test" and the column is left at zero.
      ##
      COVARIATE_SPEC <- list(
            ##
            sex_female = list(
                  description = "sex (female = 1)",
                  build = function() {
                        sex_raw <- fn_find_archive_variable(c("ResSex"), "sex")
                        list(value = as.numeric(sex_raw == 2L), is_missing = !(sex_raw %in% c(1L, 2L)))
                  },
                  ## Wider where a differential effect is PLAUSIBLE, not where its direction is settled:
                  ## ADOS sensitivity (camouflaging is proposed, not consistently demonstrated in Module 4
                  ## validation), AQ both ways (built on the male phenotype), SCID specificity (label bias).
                  ## Every mean is zero, so none of this asserts a direction - only a permitted size.
                  accuracy_prior_sd_absent  = c(0.125, 0.250, 0.250, 0.125),
                  accuracy_prior_sd_present = c(0.250, 0.125, 0.250, 0.125),
                  accuracy_prior_mean_absent  = c(0.0, 0.0, 0.0, 0.0),
                  accuracy_prior_mean_present = c(0.0, 0.0, 0.0, 0.0),
                  on_prevalence = TRUE,
                  prevalence_prior_mean_A = 0.0, prevalence_prior_sd_A = 0.50,
                  prevalence_prior_mean_B = 0.0, prevalence_prior_sd_B = 0.50
            ),
            ##
            age_decades_centred = list(
                  description = "age, decades, centred at 45",
                  build = function() {
                        age_raw <- fn_find_archive_variable(c("ResAge", "Age", "DVAge"), "age")
                        list(value = (age_raw - 45) / 10, is_missing = !is.finite(age_raw) | age_raw < 16)
                  },
                  ## Module 4 performance by age is reported inconsistently, so the present slice is
                  ## merely allowed more room than the rest; the zero mean asserts no direction.
                  accuracy_prior_sd_absent  = c(0.125, 0.125, 0.125, 0.125),
                  accuracy_prior_sd_present = c(0.250, 0.125, 0.125, 0.125),
                  accuracy_prior_mean_absent  = c(0.0, 0.0, 0.0, 0.0),
                  accuracy_prior_mean_present = c(0.0, 0.0, 0.0, 0.0),
                  ## Brugha found no age association for ASD; BPD criteria do attenuate with age, but
                  ## that is confounded with recall, so it is carried tightly rather than excluded.
                  on_prevalence = TRUE,
                  prevalence_prior_mean_A = 0.0, prevalence_prior_sd_A = 0.125,
                  prevalence_prior_mean_B = 0.0, prevalence_prior_sd_B = 0.250
            ),
            ##
            ethnicity_non_white = list(
                  description = "ethnic group (non-white = 1)",
                  build = function() {
                        ethnicity_raw <- fn_find_archive_variable(c("ETHNIC5", "Ethnic5", "DVEthnic", "ethnic"),
                                                                  "ethnic group")
                        ## ETHNIC5 > 1 is NOT "non-white": the archive splits White into British and
                        ## other, so that rule misclassifies White non-British respondents. Name the
                        ## levels explicitly and CHECK the table rather than inferring the coding.
                        white_levels <- ETHNICITY_WHITE_LEVELS
                        cat("\n  ethnic group, observed frequencies (confirm ETHNICITY_WHITE_LEVELS below):\n")
                        print(table(ethnicity = ethnicity_raw, useNA = "ifany"))
                        cat(sprintf("  treating level(s) %s as White -> %d of %d coded non-white\n",
                                    paste(white_levels, collapse = ", "),
                                    sum(!(ethnicity_raw %in% white_levels) & ethnicity_raw >= 0), length(ethnicity_raw)))
                        list(value = as.numeric(!(ethnicity_raw %in% white_levels)), is_missing = !(ethnicity_raw %in% 1:5))
                  },
                  ## ADOS both ways: culturally specific social-communication norms score as impairment
                  ## (specificity), masking of difference costs sensitivity. SCID Sp: possible
                  ## disparity in personality-disorder diagnosis.
                  accuracy_prior_sd_absent  = c(0.250, 0.250, 0.125, 0.125),
                  accuracy_prior_sd_present = c(0.250, 0.125, 0.125, 0.125),
                  accuracy_prior_mean_absent  = c(0.0, 0.0, 0.0, 0.0),
                  accuracy_prior_mean_present = c(0.0, 0.0, 0.0, 0.0),
                  ## Compatibility choice: no ethnicity prevalence slope; this is a restriction, not an established fact
                  on_prevalence = FALSE
            ),
            ##
            verbal_iq_centred = list(
                  description = "NART predicted verbal IQ, per 15 points, centred at 100",
                  build = function() {
                        verbal_iq_raw <- fn_find_archive_variable(c("iqvbest2", "DVVIQ", "nartiq", "NARTIQ", "VIQ", "predviq"),
                                                                   "predicted verbal IQ")
                        list(value = (verbal_iq_raw - 100) / 15, is_missing = verbal_iq_raw < 0 | !is.finite(verbal_iq_raw))
                  },
                  ## Verbal ability is the most-discussed ADOS-4 moderator, but the reported direction is
                  ## not uniform across validation samples; widened, not signed.
                  accuracy_prior_sd_absent  = c(0.125, 0.125, 0.125, 0.125),
                  accuracy_prior_sd_present = c(0.250, 0.125, 0.125, 0.125),
                  accuracy_prior_mean_absent  = c(0.0, 0.0, 0.0, 0.0),
                  accuracy_prior_mean_present = c(0.0, 0.0, 0.0, 0.0),
                  ## Brugha: autism associated with reduced verbal IQ. Carried on BOTH components with
                  ## regularisation - they are different conditional relationships, not the same one twice.
                  on_prevalence = TRUE,
                  prevalence_prior_mean_A = 0.0, prevalence_prior_sd_A = 0.250,
                  prevalence_prior_mean_B = 0.0, prevalence_prior_sd_B = 0.125
            ),
            ##
            not_in_employment = list(
                  description = "economic activity (not in employment = 1)",
                  build = function() {
                        employment_raw <- fn_find_archive_variable(c("DVILO3a", "EmpStat", "Economic", "DVEcAct"),
                                                                    "economic activity")
                        list(value = as.numeric(employment_raw > 1L), is_missing = !(employment_raw %in% 1:3))
                  },
                  ## DSM-IV BPD criteria are scored partly on impairment, so unemployment reads as
                  ## pathology to the assessor across several criteria at once. References only:
                  ## the screens are self-report with no assessor.
                  accuracy_prior_sd_absent  = c(0.125, 0.250, 0.0, 0.0),
                  accuracy_prior_sd_present = c(0.125, 0.125, 0.0, 0.0),
                  accuracy_prior_mean_absent  = c(0.0, 0.0, 0.0, 0.0),
                  accuracy_prior_mean_present = c(0.0, 0.0, 0.0, 0.0),
                  ## Employment is downstream of both conditions. Treating it as exogenous here is an
                  ## assumption, NOT something the tight prior fixes: these priors bound its effect on
                  ## SCORES given latent status, not its association WITH latent status. A coherent
                  ## treatment would factorise p(A,B|g) p(C|A,B,g) p(Y|A,B,C,g). Limitations section.
                  on_prevalence = FALSE
            ),
            ##
            social_rented_housing = list(
                  description = "housing tenure (social rented = 1)",
                  build = function() {
                        tenure_raw <- fn_find_archive_variable(TENURE_VARIABLE_CANDIDATES, "housing tenure")
                        cat("\n  housing tenure, observed frequencies (confirm TENURE_SOCIAL_RENTED_LEVELS below):\n")
                        print(table(tenure = tenure_raw, useNA = "ifany"))
                        cat(sprintf("  treating level(s) %s as social rented -> %d of %d coded 1\n",
                                    paste(TENURE_SOCIAL_RENTED_LEVELS, collapse = ", "),
                                    sum(tenure_raw %in% TENURE_SOCIAL_RENTED_LEVELS), length(tenure_raw)))
                        list(value = as.numeric(tenure_raw %in% TENURE_SOCIAL_RENTED_LEVELS), is_missing = tenure_raw < 0)
                  },
                  ## same impairment-reads-as-pathology channel as employment, different marker
                  accuracy_prior_sd_absent  = c(0.125, 0.125, 0.0, 0.0),
                  accuracy_prior_sd_present = c(0.125, 0.125, 0.0, 0.0),
                  accuracy_prior_mean_absent  = c(0.0, 0.0, 0.0, 0.0),
                  accuracy_prior_mean_present = c(0.0, 0.0, 0.0, 0.0),
                  on_prevalence = FALSE
            )
      )
      ##
      ## ---- LEVEL MAPS. These are the codings that CANNOT be inferred safely, because a wrong guess
      ## produces a silently wrong column rather than an error: ETHNIC5 splits White into British and
      ## other (so "> 1" is not non-white), and the tenure variable's level set differs between archive
      ## versions (a two-category ownership variable makes "social rented" zero for everyone). Both
      ## builders print the observed frequency table so these can be confirmed against the data.
      ETHNICITY_WHITE_LEVELS          <- c(1L, 2L)          ## White British, White other
      TENURE_VARIABLE_CANDIDATES      <- c("newten", "tenure3", "Tenure3", "DVTenure", "Tenure", "ten1")
      TENURE_SOCIAL_RENTED_LEVELS     <- c(2L)              ## newten == 2 is social rented in this archive
      ##
      ## Switches. COVARIATES_TO_USE = character(0) reproduces the covariate-free model.
      if (!exists("COVARIATE_PROFILE")) COVARIATE_PROFILE <- "claude_six"
      if (COVARIATE_PROFILE == "expanded_11") {
          source(file.path(BASE_DIR, "R_covariates_expanded.R"), local=TRUE)
          COVARIATE_SPEC <- fn_expanded_covariate_spec(COVARIATE_SPEC, raw)
      } else if (COVARIATE_PROFILE != "claude_six") stop("unknown COVARIATE_PROFILE")
      COVARIATES_TO_USE <- names(COVARIATE_SPEC)
      if (!exists("COVARIATE_EFFECTS_BY_OWN_STATUS")) COVARIATE_EFFECTS_BY_OWN_STATUS <- TRUE
      ##
      ## All four tests (ADOS-4, SCID-II, AQ-20, BPD screen) get the five phase-one stratum dummies
      ## (ASPD and psychosis strata directly shift SCID-II Cluster B / Criterion 9 and ADOS-4 negative/psychotic
      ## symptoms, Bastiaansen et al. 2011). Default SD = 0.50 on all four tests (symmetric); optional per-test
      ## override via STRATUM_COVARIATE_PRIOR_SD_BY_TEST (length 4).
      STRATUM_COVARIATES <- TRUE
      STRATUM_COVARIATE_TESTS <- c(1L, 2L, 3L, 4L)
      if (!exists("STRATUM_COVARIATE_PRIOR_SD")) STRATUM_COVARIATE_PRIOR_SD <- 0.5
      if (!exists("STRATUM_COVARIATE_PRIOR_SD_BY_TEST")) {
            STRATUM_COVARIATE_PRIOR_SD_BY_TEST <- ifelse(seq_len(4L) %in% STRATUM_COVARIATE_TESTS, STRATUM_COVARIATE_PRIOR_SD, 0.0)
      }
}
##
## -| --------- Build the accuracy (X) and prevalence (X_prevalence) design arrays  ------------------------------
##
{
      cat("\n---- covariate lookup ----\n")
      if (!(length(x = target_row_weight) == N_all)) stop("length(x = target_row_weight) == N_all is not TRUE")
      if (!all(is.finite(x = target_row_weight))) stop("all(is.finite(x = target_row_weight)) is not TRUE")
      if (!all(target_row_weight > 0)) stop("all(target_row_weight > 0) is not TRUE")
      normalised_survey_weight <-  as.numeric(x = target_row_weight) / sum(as.numeric(x = target_row_weight))
      covariate_weighted_means <-  numeric(length = 0L)
      built_covariates <- list()
      for (covariate_name in COVARIATES_TO_USE) {
            specification <- COVARIATE_SPEC[[covariate_name]]
            built <- specification$build()
            if (!(length(built$value) == N_all)) stop("length(built$value) == N_all is not TRUE")
            if (!(length(built$is_missing) == N_all)) stop("length(built$is_missing) == N_all is not TRUE")
            ## observed values are centred at their phase-one survey-weighted mean and missing rows are set
            ## to 0.0, so the full column has survey-weighted mean 0 and the missing indicator carries the shift
            value_filled <- built$value
            observed_mask <- !built$is_missing
            if (!any(observed_mask)) stop("any(observed_mask) is not TRUE")
            observed_survey_weight <- normalised_survey_weight[observed_mask]
            weighted_mean_of_the_observed_values <- sum(observed_survey_weight * value_filled[observed_mask]) /
                  sum(observed_survey_weight)
            covariate_weighted_means[[covariate_name]] <-  weighted_mean_of_the_observed_values
            value_filled[observed_mask] <- value_filled[observed_mask] - weighted_mean_of_the_observed_values
            value_filled[built$is_missing] <- 0.0
            if (!all(is.finite(value_filled))) stop("all(is.finite(value_filled)) is not TRUE")
            ##
            ## ---- CONSTANT-COLUMN GUARD. A covariate built from a wrong level map is all-zero (or
            ## all-one) and then fits SILENTLY: it contributes nothing to the likelihood, its posterior
            ## is its prior, and no diagnostic flags it. That is how a "social rented" indicator built
            ## from a two-category ownership variable gets all the way to a results table. Constant is
            ## therefore an error here, not a warning.
            n_observed_for_this <- sum(!built$is_missing)
            if (n_observed_for_this == 0L)
                  stop(sprintf("covariate '%s' is missing for every respondent; check its build().", covariate_name))
            observed_values <- value_filled[!built$is_missing]
            if (max(observed_values) - min(observed_values) < 1e-12)
                  stop(sprintf(paste0("covariate '%s' is CONSTANT at %.4g across all %d respondents with a ",
                                      "value.\n  A constant column cannot identify a separate covariate contrast and ",
                                      "may confound the intercept or contribute zero; check the coding.\n",
                                      "  Almost always a wrong level map or a wrong source variable - check ",
                                      "the frequency table printed above."),
                               covariate_name, observed_values[1], n_observed_for_this))
            if (length(unique(observed_values)) == 2L) {
                  smaller_cell <- min(table(observed_values))
                  if (smaller_cell < 20L)
                        warning(sprintf(paste0("covariate '%s' has only %d respondents in its smaller ",
                                               "category; inspect prior sensitivity for this contrast."),
                                        covariate_name, smaller_cell))
            }
            built_covariates[[covariate_name]] <- list(value = value_filled,
                                                       is_missing = built$is_missing,
                                                       specification = specification)
      }
      ##
      ## ---- assemble the column list: each covariate, plus a missing indicator where needed.
      ## A missing indicator inherits its covariate's test pattern but is always tightly regularised:
      ## it is a nuisance term for a small subgroup, not a belief about a mechanism.
      covariate_columns <- list()
      missing_labels_added <- character(0)
      for (covariate_name in COVARIATES_TO_USE) {
            built <- built_covariates[[covariate_name]]
            specification <- built$specification
            covariate_columns[[length(covariate_columns) + 1L]] <- list(
                  label = covariate_name,
                  value = built$value,
                  accuracy_prior_sd_absent    = specification$accuracy_prior_sd_absent,
                  accuracy_prior_sd_present   = specification$accuracy_prior_sd_present,
                  accuracy_prior_mean_absent  = specification$accuracy_prior_mean_absent,
                  accuracy_prior_mean_present = specification$accuracy_prior_mean_present,
                  on_prevalence = isTRUE(specification$on_prevalence),
                  prevalence_prior_mean_A = specification$prevalence_prior_mean_A,
                  prevalence_prior_sd_A   = specification$prevalence_prior_sd_A,
                  prevalence_prior_mean_B = specification$prevalence_prior_mean_B,
                  prevalence_prior_sd_B   = specification$prevalence_prior_sd_B)
            n_missing_this <- sum(built$is_missing)
            missing_label <- if (is.null(specification$missing_indicator_label)) paste0(covariate_name,"_missing") else specification$missing_indicator_label
            if (n_missing_this > 0L && !missing_label %in% missing_labels_added) {
                  missing_labels_added <- c(missing_labels_added,missing_label)
                  cat(sprintf("  %-28s %d rows unavailable -> missing indicator added\n",
                              covariate_name, n_missing_this))
                  missing_indicator_centred <- as.numeric(built$is_missing) -
                        sum(normalised_survey_weight * as.numeric(built$is_missing))
                  covariate_columns[[length(covariate_columns) + 1L]] <- list(
                        label = missing_label,
                        value = missing_indicator_centred,
                        accuracy_prior_sd_absent    = pmin(specification$accuracy_prior_sd_absent, if (COVARIATE_PROFILE == "expanded_11") 0.125 else 0.25),
                        accuracy_prior_sd_present   = pmin(specification$accuracy_prior_sd_present, if (COVARIATE_PROFILE == "expanded_11") 0.125 else 0.25),
                        accuracy_prior_mean_absent  = rep(0.0, 4L),
                        accuracy_prior_mean_present = rep(0.0, 4L),
                        on_prevalence = isTRUE(specification$on_prevalence),
                        prevalence_prior_mean_A = 0.0, prevalence_prior_sd_A = 0.25,
                        prevalence_prior_mean_B = 0.0, prevalence_prior_sd_B = 0.25)
            }
      }
      ##
      ## ---- stratum dummies, appended last so the covariate block above keeps stable indices
      stratum_dummy_columns <- list()
      if (STRATUM_COVARIATES && n_pops > 1L) {
            for (group_index in 2:n_pops) {
                  stratum_indicator_centred <- as.numeric(pop == group_index) -
                        sum(normalised_survey_weight * as.numeric(pop == group_index))
                  stratum_dummy_columns[[length(stratum_dummy_columns) + 1L]] <- list(
                        label = sprintf("stratum_%d_vs_1", group_index),
                        value = stratum_indicator_centred,
                        accuracy_prior_sd_absent    = STRATUM_COVARIATE_PRIOR_SD_BY_TEST,
                        accuracy_prior_sd_present   = STRATUM_COVARIATE_PRIOR_SD_BY_TEST,
                        accuracy_prior_mean_absent  = rep(0.0, 4L),
                        accuracy_prior_mean_present = rep(0.0, 4L),
                        on_prevalence = FALSE)
            }
      }
      all_columns <- c(covariate_columns, stratum_dummy_columns)
      ##
      ## ---- X: array[n_tests] matrix[N, n_covariates_max], as (test, row, covariate).
      ## A column is present for a test iff its prior SD there is positive.
      n_covariates_max <- max(1L, length(all_columns))
      X_cov <- array(0.0, dim = c(4L, N_all, n_covariates_max))
      prior_beta_cov_mean <- array(0.0, dim = c(2L, n_covariates_max, 4L))
      prior_beta_cov_sd   <- array(1.0, dim = c(2L, n_covariates_max, 4L))   ## 1.0 = proper prior for unused entries
      covariate_labels <- character(n_covariates_max)
      covariate_active <- array(0L, c(2L, n_covariates_max, 4L))
      loads_on_test <- matrix(FALSE, nrow = n_covariates_max, ncol = 4L)
      ##
      if (length(all_columns) > 0L) {
            for (covariate_index in seq_along(all_columns)) {
                  column <- all_columns[[covariate_index]]
                  covariate_labels[covariate_index] <- column$label
                  for (test_index in 1:4) {
                        sd_absent  <- column$accuracy_prior_sd_absent[test_index]
                        sd_present <- column$accuracy_prior_sd_present[test_index]
                        if (sd_absent <= 0 && sd_present <= 0) next
                        covariate_active[,covariate_index,test_index] <- as.integer(c(sd_absent,sd_present) > 0)
                        loads_on_test[covariate_index, test_index] <- TRUE
                        X_cov[test_index, , covariate_index] <- column$value
                        prior_beta_cov_mean[1, covariate_index, test_index] <- column$accuracy_prior_mean_absent[test_index]
                        prior_beta_cov_mean[2, covariate_index, test_index] <- column$accuracy_prior_mean_present[test_index]
                        prior_beta_cov_sd[1, covariate_index, test_index]   <- if (sd_absent > 0) sd_absent else 1.0
                        prior_beta_cov_sd[2, covariate_index, test_index]   <- if (sd_present > 0) sd_present else 1.0
                  }
            }
      }
      ##
      ## n_covs_per_outcome is a PREFIX count in Stan (columns 1:nc are read), so a test reads every
      ## column up to its last loading one. Columns in that prefix that do not load on the test are
      ## exactly zero in X, so they contribute nothing while keeping the indexing simple.
      n_covs_per_outcome <- integer(4L)
      for (test_index in 1:4) {
            loading_indices <- which(loads_on_test[, test_index])
            n_covs_per_outcome[test_index] <- if (length(loading_indices)) max(loading_indices) else 0L
      }
      ##
      ## ---- X_prevalence: subject-level covariates on the two latent logit-prevalences.
      prevalence_columns <- Filter(function(column) isTRUE(column$on_prevalence), covariate_columns)
      n_prevalence_covariates <- length(prevalence_columns)
      X_prevalence <- matrix(0.0, nrow = N_all, ncol = max(n_prevalence_covariates, 0L))
      prior_beta_prevalence_A_mean <- numeric(n_prevalence_covariates)
      prior_beta_prevalence_A_sd   <- numeric(n_prevalence_covariates)
      prior_beta_prevalence_B_mean <- numeric(n_prevalence_covariates)
      prior_beta_prevalence_B_sd   <- numeric(n_prevalence_covariates)
      prevalence_covariate_labels  <- character(n_prevalence_covariates)
      if (n_prevalence_covariates > 0L) {
            for (prevalence_index in seq_len(n_prevalence_covariates)) {
                  column <- prevalence_columns[[prevalence_index]]
                  X_prevalence[, prevalence_index]            <- column$value
                  prevalence_covariate_labels[prevalence_index] <- column$label
                  prior_beta_prevalence_A_mean[prevalence_index] <- column$prevalence_prior_mean_A
                  prior_beta_prevalence_A_sd[prevalence_index]   <- column$prevalence_prior_sd_A
                  prior_beta_prevalence_B_mean[prevalence_index] <- column$prevalence_prior_mean_B
                  prior_beta_prevalence_B_sd[prevalence_index]   <- column$prevalence_prior_sd_B
            }
      }
      ##
      ## ---- report the design, so what went in is on screen before anything is fitted
      cat("\n---- accuracy covariates: prior SD by test and own-status ----\n")
      cat(sprintf("  %-26s %-17s %-17s %-17s %-17s\n", "covariate",
                  "R_A abs/pres", "R_B abs/pres", "Y_A abs/pres", "Y_B abs/pres"))
      for (covariate_index in seq_along(all_columns)) {
            cells <- unlist(sapply(1:4, function(test_index) {
                         if (!loads_on_test[covariate_index, test_index]) "      -          " else
                               sprintf("%5.3f / %-9.3f", prior_beta_cov_sd[1, covariate_index, test_index],
                                                         prior_beta_cov_sd[2, covariate_index, test_index])
                   }))
            cat(sprintf("  %-26s %s\n", covariate_labels[covariate_index], paste(cells, collapse = " ")))
      }
      cat(sprintf("\n  n_covs_per_outcome = %s   (prefix counts; non-loading columns are zero in X)\n",
                  paste(n_covs_per_outcome, collapse = ", ")))
      if (n_prevalence_covariates > 0L) {
            cat("\n---- prevalence covariates: prior SD on each logit-prevalence ----\n")
            cat(sprintf("  %-26s %-14s %-14s\n", "covariate", "logit Pr(A)", "logit Pr(B|not A) when conditional prior"))
            for (prevalence_index in seq_len(n_prevalence_covariates))
                  cat(sprintf("  %-26s N(%.2f, %.3f)  N(%.2f, %.3f)\n", prevalence_covariate_labels[prevalence_index],
                              prior_beta_prevalence_A_mean[prevalence_index], prior_beta_prevalence_A_sd[prevalence_index],
                              prior_beta_prevalence_B_mean[prevalence_index], prior_beta_prevalence_B_sd[prevalence_index]))
            cat("  These are SHARED coefficients on top of the stratum hierarchy, not per-stratum effects.\n")
      }
      if (length(all_columns) > 0L) {
            max_abs_weighted_mean_of_covariate_columns <- max(unlist(sapply(
                         all_columns,
                         function(column) abs(sum(normalised_survey_weight * column$value)))))
            cat(sprintf(
                  "  every covariate and stratum column is centred at its phase-one survey-weighted mean (max |mean| = %.2e); X = 0 is the population-average profile.\n",
                  max_abs_weighted_mean_of_covariate_columns))
            if (!all(max_abs_weighted_mean_of_covariate_columns < 1e-10)) stop("max_abs_weighted_mean_of_covariate_columns < 1e-10 is not TRUE")
      }
}























