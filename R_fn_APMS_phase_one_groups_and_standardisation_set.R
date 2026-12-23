##
## -| --------- APMS 2007 phase-one groups, and the standardisation set of a dataset  -----------------------------------
##
## Source: APMS 2007 Appendix A, pp. 15-16, and main report Table 6A / Figure 13A.
## https://files.digital.nhs.uk/publicationimport/pub02xxx/pub02931/adul-psyc-morb-res-hou-sur-eng-2007-apx.pdf
## https://files.digital.nhs.uk/publicationimport/pub02xxx/pub02931/adul-psyc-morb-res-hou-sur-eng-2007-rep.pdf
## The groups use phase-one responses only: no reference test result, eligibility or consent.
##
fn_apms_phase_one_groups <-  function(raw) {

    fn_get_archive_variable <-  function(variable_name) {

        column_index <-  which(x = tolower(x = names(x = raw)) == tolower(x = variable_name))
        ##
        if (length(x = column_index) != 1L) stop( "APMS grouping variable not found / ambiguous: ",
                                                  variable_name)
        ##
        as.numeric(x = raw[[column_index]])

    }
    ##
    fn_get_pd_item_matrix <-  function(item_numbers)
        do.call( what = cbind,
                 args = lapply( X = paste0( "PD",
                                            item_numbers),
                                FUN = fn_get_archive_variable))
    ##
    fn_n_endorsed_at_least <-  function( item_numbers,
                                         n_required = 1L) {

        as.integer(x = rowSums( x = fn_get_pd_item_matrix(item_numbers = item_numbers) == 1L,
                                na.rm = TRUE) >= n_required)

    }
    ##
    picd_column_names <-  grep( pattern = "^picd",
                                x = names(x = raw),
                                ignore.case = TRUE,
                                value = TRUE)
    ##
    if (!length(x = picd_column_names)) stop("no PICD columns found for psychosis reconstruction.")
    ##
    psych_crit <-  as.integer( x = fn_get_archive_variable(variable_name = "MentHos") == 1 | fn_get_archive_variable(
                variable_name = "MedPsyc"
            ) == 1 | fn_get_archive_variable(variable_name = "PSQ5a") == 1 |
                fn_get_archive_variable(variable_name = "INQTRMEN") == 1 | rowSums(
                x = raw[, picd_column_names, drop = FALSE] == 80,
                na.rm = TRUE
            ) > 0)
    ##
    if (anyNA(x = psych_crit)) stop("unresolved missing psychosis indicators; do not assign these as negative.")
    ##
    ## Published multi-item criteria require the stated number of affirmative responses.
    ## Missing / don't-know items do not count as affirmative. An entirely unanswered
    ## questionnaire is retained as unknown, rather than assigned a score of zero.
    pd_item_matrix <-  fn_get_pd_item_matrix(item_numbers = 88:116)
    ##
    n_items_answered <-  rowSums( x = pd_item_matrix == 1L | pd_item_matrix == 2L,
                                  na.rm = TRUE)
    ##
    conduct_disorder_score <-  rowSums( x = fn_get_pd_item_matrix(item_numbers = 88:102) == 1L,
                                        na.rm = TRUE)
    ##
    adult_antisocial_score <-  fn_n_endorsed_at_least( item_numbers = 110:113,
                                                       n_required = 2L) + fn_n_endorsed_at_least(
        item_numbers = 114:115,
        n_required = 2L
    ) +
        fn_n_endorsed_at_least(item_numbers = 103:104) + fn_n_endorsed_at_least(
        item_numbers = 105:108,
        n_required = 2L
    ) + fn_n_endorsed_at_least(item_numbers = 116) +
        as.integer( x = !is.na(x = fn_get_archive_variable(variable_name = "PD109")) & fn_get_archive_variable(variable_name = "PD109") ==
                    2L)  ## (no remorse: reverse scored)
    ##
    ## This six-criterion selection score reproduces every recorded dvstrat in the APMS 2007
    ## archive after applying the age-16/17 rule. YInAct = 6 appears in the diagnostic table,
    ## but adding it to this selection score does not reproduce archived dvstrat.
    aspd_stratum_lookup <-  rbind( c(1, 1, 1, 3, 4, 6, 7),
                                   c(1, 1, 2, 3, 5, 6, 7),
                                   c(1, 1, 3, 3, 5, 6, 7),
                                   c(1, 1, 3, 4, 5, 7, 8),
                                   c(1, 2, 3, 5, 6, 7, 8),
                                   c(1, 3, 3, 5, 6, 7, 9),
                                   c(1, 3, 4, 5, 7, 7, 9),
                                   c(2, 3, 5, 6, 7, 8, 9),
                                   c(3, 4, 5, 6, 7, 9, 9),
                                   c(3, 4, 6, 7, 7, 9, 9),
                                   c(4, 5, 6, 7, 8, 9, 9),
                                   c(4, 5, 6, 7, 9, 9, 9),
                                   c(5, 6, 7, 8, 9, 9, 9),
                                   c(6, 6, 7, 8, 9, 9, 9),
                                   c(6, 7, 8, 9, 9, 9, 9),
                                   c(7, 7, 8, 9, 9, 9, 9))
    aspd_stratum <-  as.integer(x = aspd_stratum_lookup[cbind( conduct_disorder_score + 1L,
                                                               adult_antisocial_score + 1L)])
    ##
    respondent_age <-  fn_get_archive_variable(variable_name = "ResAge")
    ##
    aspd_stratum[respondent_age < 18L] <-  1L
    ##
    recorded_dvstrat <-  fn_get_archive_variable(variable_name = "dvstrat")
    ##
    has_recorded_dvstrat <-  is.finite(x = recorded_dvstrat) & recorded_dvstrat %in% 1:9
    ##
    if (any(aspd_stratum[has_recorded_dvstrat] != recorded_dvstrat[has_recorded_dvstrat]))
        stop("Reconstructed ASPD strata disagree with archived dvstrat; resolve the archive version / scoring before fitting.")
    ##
    ## Keep respondents with no answered SCID-PQ items in a group of their own.
    ## The APMS 2007 archive has reference observations in this group too.
    has_no_answered_items <-  n_items_answered == 0L
    ##
    aspd_band <-  ifelse( test = aspd_stratum == 1L,
                          yes = 1L,
                          no = ifelse( test = aspd_stratum <= 3L,
                                       yes = 2L,
                                       no = 3L))
    ##
    modelling_group <-  ifelse( test = psych_crit == 0L,
                                yes = aspd_band,
                                no = 3L + pmin( aspd_band,
                                                2L))
    ##
    modelling_group[has_no_answered_items] <-  6L
    ##
    modelling_group_labels_all <-  c("psych0_ASPD1", "psych0_ASPD2to3", "psych0_ASPD4to9", "psych1_ASPD1", "psych1_ASPD2to9",
                                     "ASPD_items_unavailable")
    modelling_groups_used <-  sort(x = unique(x = modelling_group))
    ##
    list( pop = match( x = modelling_group,
                       table = modelling_groups_used),
          labels = modelling_group_labels_all[modelling_groups_used],
          psych_crit = psych_crit,
          aspd_stratum = ifelse( test = has_no_answered_items,
                                 yes = NA_integer_,
                                 no = aspd_stratum),
          conduct_disorder_score = ifelse( test = has_no_answered_items,
                                           yes = NA_integer_,
                                           no = conduct_disorder_score),
          adult_antisocial_score = ifelse( test = has_no_answered_items,
                                           yes = NA_integer_,
                                           no = adult_antisocial_score),
          n_items_answered = n_items_answered,
          item_numbers = paste0( "PD",
                                 88:116),
          archived_strata_checked = sum(has_recorded_dvstrat))

}


fn_build_standardisation_set <-  function( stan_data,
                                           survey_weight,
                                           collapse_to_unique_patterns = TRUE,
                                           max_patterns_before_warning = 2000L,
                                           verbose = TRUE) {

    stan_data_local <-  stan_data
    ##
    N <-  stan_data_local$N
    ##
    if (length(x = survey_weight) != N) stop("survey_weight needs one value for each row of the data.")
    if (!all(is.finite(x = survey_weight))) stop("every survey_weight must be finite.")
    if (!all(survey_weight > 0)) stop("every survey_weight must be above 0.")
    ##
    ## ---- the pattern key: stratum, every covariate column each test reads, and the prevalence row
    ##
    key_parts <-  list(stan_data_local$pop)
    ##
    for (test_index in seq_len(length.out = stan_data_local$n_tests)) {

        n_covariates_this_test <-  stan_data_local$n_covs_per_outcome[test_index]
        ##
        if (n_covariates_this_test == 0L) next
        ##
        for (covariate_index in seq_len(length.out = n_covariates_this_test))
            key_parts[[length(x = key_parts) + 1L]] <-  stan_data_local$X[test_index, , covariate_index]

    }
    ##
    if (!is.null(x = stan_data_local$X_prevalence) && ncol(x = stan_data_local$X_prevalence) > 0L)
        for (prevalence_index in seq_len(length.out = ncol(x = stan_data_local$X_prevalence)))
            key_parts[[length(x = key_parts) + 1L]] <-  stan_data_local$X_prevalence[, prevalence_index]
    ##
    if (collapse_to_unique_patterns) {

        pattern_key <-  do.call( what = paste,
                                 args = c( lapply( X = key_parts,
                                                   FUN = function(profile_values)
                            sprintf( fmt = "%a",
                                     as.numeric(x = profile_values))),
                                           sep = "|"))
        ##
        first_row_of_pattern <-  which(x = !duplicated(x = pattern_key))
        ##
        pattern_weight <-  as.numeric( x = tapply( X = survey_weight,
                                                   INDEX = factor( x = pattern_key,
                                                                   levels = unique(x = pattern_key)),
                                                   FUN = sum))
        ##
        standardisation_index <-  first_row_of_pattern[order(match( x = pattern_key[first_row_of_pattern],
                                                                    table = unique(x = pattern_key)))]
        standardisation_weight <-  pattern_weight

    } else {
        standardisation_index <-  seq_len(length.out = N)
        standardisation_weight <-  survey_weight
    }
    ##
    if (length(x = standardisation_index) != length(x = standardisation_weight)) stop("standardisation_index and standardisation_weight differ in length.")
    if (!all(standardisation_index >= 1L)) stop("every standardisation_index must be at least 1.")
    if (!all(standardisation_index <= N)) stop("every standardisation_index must be at most N.")
    if (!all(is.finite(x = standardisation_weight))) stop("every standardisation_weight must be finite.")
    if (!all(standardisation_weight > 0)) stop("every standardisation_weight must be above 0.")
    ##
    stan_data_local$target_row_weight <-  as.numeric(x = survey_weight)
    stan_data_local$n_standardisation <-  length(x = standardisation_index)
    stan_data_local$standardisation_index <-  as.integer(x = standardisation_index)
    stan_data_local$standardisation_weight <-  as.numeric(x = standardisation_weight)
    ##
    if (verbose) {

        n_standardisation <-  stan_data_local$n_standardisation
        ##
        grid_cost_per_draw <-  n_standardisation * stan_data_local$n_grid_A *
            stan_data_local$n_grid_B * stan_data_local$n_class *
            stan_data_local$n_quad_nodes
        ##
        cat( sprintf( fmt = "\n---- standardisation set: %d %s of %d rows ----\n",
                      n_standardisation,
                      if (collapse_to_unique_patterns) "unique covariate patterns" else "rows",
                      N))
        cat( sprintf( fmt = "  weight total %.1f of %.1f (%.2f%% of the phase-one weight retained)\n",
                      sum(standardisation_weight),
                      sum(survey_weight),
                      100 * sum(standardisation_weight) / sum(survey_weight)))
        cat( sprintf( fmt = "  PPV grid cost: %s quadrature nodes for the screen grid per draw\n",
                      format( x = grid_cost_per_draw,
                              big.mark = ",",
                              scientific = FALSE)))
        ##
        if (n_standardisation > max_patterns_before_warning)
            message("Many distinct profiles; no binning or quadrature change has been applied.")
        ##
        ## the weighted covariate means are the same after collapsing when the key is complete
        if (collapse_to_unique_patterns && ncol(x = stan_data_local$X_prevalence) > 0L) {

            full_mean <-  as.numeric(x = crossprod( x = stan_data_local$X_prevalence,
                                                    y = survey_weight) / sum(survey_weight))
            ##
            collapsed_mean <-  as.numeric( x = crossprod( x = stan_data_local$X_prevalence[standardisation_index, , drop = FALSE],
                                                          y = standardisation_weight) / sum(standardisation_weight))
            ##
            max_difference <-  max(abs(x = full_mean - collapsed_mean))
            ##
            cat(sprintf( fmt = "  weighted prevalence-covariate means preserved to %.2e (collapsing is exact)\n",
                         max_difference))
            ##
            if (max_difference > 1e-8) stop("collapsing changed the weighted covariate means; the pattern key is incomplete.")

        }

    }
    ##
    stan_data_local

}
