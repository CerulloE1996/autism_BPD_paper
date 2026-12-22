##
## -| --------- APMS phase-one scores and modelling groups  ------------------------------------------------------------
##
## Source: APMS 2007 Appendix A, pp. 15-16, and main report Table 6A / Figure 13A.
## https://files.digital.nhs.uk/publicationimport/pub02xxx/pub02931/adul-psyc-morb-res-hou-sur-eng-2007-apx.pdf
## https://files.digital.nhs.uk/publicationimport/pub02xxx/pub02931/adul-psyc-morb-res-hou-sur-eng-2007-rep.pdf
## These helpers use phase-one responses only. No reference outcome, eligibility flag or consent
## flag enters the grouping. A missing reference is never converted to a negative reference.
##
## -| --------- LABELS: nothing here is APMS-specific  -------------------------------------------------
##
## Every printer takes test_labels / condition_labels and falls back to self-explanatory defaults
## built from the data, so these functions work unchanged in BayesMVP. Set them once in the bridge:
##
##   stan_data$condition_labels <- c("autism", "BPD")
##   stan_data$test_labels      <- c("Ref_autism_ADOS", "Ref_BPD_SCID", "Screen_autism_AQ20", "Screen_BPD_criteria")
##
## and every report picks them up. Class labels are DERIVED from class_D and condition_labels, so
## "10" prints as "autism only" rather than as a code.
##
## Both fields are R-side metadata: add them to the strip list in fn_stan_input() so they never
## reach the Stan JSON.
##
#' fn_resolve_condition_labels
#' @export
fn_resolve_condition_labels <-  function( stan_data_local = NULL,
                                          condition_labels = NULL) {

    if (!is.null(x = condition_labels)) return(condition_labels)
    if (!is.null(x = stan_data_local$condition_labels)) return(stan_data_local$condition_labels)
    ##
    c("condition_A", "condition_B")

}
##
#' fn_resolve_test_labels
#'
#' Default: "<role>_<condition>_test_<index>", where role is inferred from is_perfect_ref and from
#' the reference / screen convention (tests 1..n_binary_tests or 1:2 are references). Nothing is
#' hardcoded to a particular instrument.
#' @export
fn_resolve_test_labels <-  function( stan_data_local = NULL,
                                     test_labels = NULL,
                                     condition_labels = NULL) {

    if (!is.null(x = test_labels)) return(test_labels)
    if (!is.null(x = stan_data_local$test_labels)) return(stan_data_local$test_labels)
    if (is.null(x = stan_data_local)) return(sprintf( fmt = "test_%d",
                                                      1:4))
    ##
    conditions <-  fn_resolve_condition_labels( stan_data_local = stan_data_local,
                                                condition_labels = condition_labels)
    ##
    n_tests <-  stan_data_local$n_tests
    ##
    unlist(sapply( X = seq_len(length.out = n_tests),
                   FUN = function(test_index) {

               condition_name <-  conditions[stan_data_local$test_condition[test_index]]
               ##
               role <-
                   if (isTRUE(x = stan_data_local$is_perfect_ref[test_index] == 1L)) "Ref_perfect" else if (test_index <= 2L) "Ref" else "Screen"
               ##
               sprintf( fmt = "%s_%s_test%d",
                        role,
                        condition_name,
                        test_index)

           }))

}
##
#' fn_resolve_class_labels
#'
#' Derived from class_D, so a class prints as what it IS rather than as a two-digit code.
#' @export
fn_resolve_class_labels <-  function( stan_data_local = NULL,
                                      condition_labels = NULL) {

    conditions <-  fn_resolve_condition_labels( stan_data_local = stan_data_local,
                                                condition_labels = condition_labels)
    ##
    if (is.null(x = stan_data_local$class_D))
        return( c( "neither",
                   sprintf( fmt = "%s_only",
                            conditions[1]),
                   sprintf( fmt = "%s_only",
                            conditions[2]),
                   sprintf( fmt = "%s_and_%s",
                            conditions[1],
                            conditions[2])))
    ##
    apply( X = stan_data_local$class_D,
           MARGIN = 1,
           FUN = function(class_row) {

        if (all(class_row == 0L)) "neither" else if (class_row[1] == 1L && class_row[2] == 0L) sprintf(
            fmt = "%s_only",
            conditions[1]
        ) else if (class_row[1] == 0L && class_row[2] == 1L) sprintf( fmt = "%s_only",
                                                                      conditions[2]) else sprintf(
            fmt = "%s_and_%s",
            conditions[1],
            conditions[2]
        )

    })

}
##
## -| --------- RESTORED structured printers, with the active-mask filtering kept  ---------------------
##
## The unified bundle replaced both printers with a filter-then-print(summary_table) version. That is
## correct but it is not a report: with the expanded design there are ~380 covariate coefficients, so
## printing the filtered summary is a 600-row data-frame dump. These restore the sectioned output and
## KEEP the two things the replacement got right:
##
##   (1) covariate_active - a column inside a test's prefix that the test does not load on is exactly
##       zero in X, so its posterior IS its prior. Printing it invites reading a covariate effect into
##       a test that has none.
##   (2) is_perfect_ref  - a pinned reference has no meaningful covariate shift to report.
##
## Source AFTER the bundle's files so these definitions win.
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
    ## Published multi-item criteria require the stated NUMBER of affirmative responses.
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
                    2L)  ## NO remorse: reverse scored
    ##
    ## This SIX-criterion selection score reproduces every recorded dvstrat in the APMS 2007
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
    if (!all(is.finite(x = respondent_age))) stop("all(is.finite(x = respondent_age)) is not TRUE")
    if (!all(respondent_age >= 16L)) stop("all(respondent_age >= 16L) is not TRUE")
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
    ## Keep respondents with no answered SCID-PQ items in an explicit unknown group.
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
##
fn_reference_coverage <-  function( stan_data,
                                    label = "",
                                    require_coverage = FALSE,
                                    output_file = NULL) {

    # stan_data_local <- stan_data; y_categories <- stan_data_local$y_categories
    stan_data_local <-  stan_data
    ##
    y_categories <-  stan_data_local$y
    ##
    if (!all(nrow(x = y_categories) == stan_data_local$N)) stop("nrow(x = y_categories) == stan_data_local$N is not TRUE")
    if (!(ncol(x = y_categories) == 4L)) stop("ncol(x = y_categories) == 4L is not TRUE")
    if (!all(length(x = stan_data_local$pop) == stan_data_local$N)) stop("length(x = stan_data_local$pop) == stan_data_local$N is not TRUE")
    ##
    is_reference_positive_by_test <-  lapply( X = 1:2,
                                              FUN = function(test_index) {

        if (test_index <= stan_data_local$n_binary_tests) y_categories[, test_index] == 1L else y_categories[, test_index] >= c(11L, 6L)[
            test_index
        ]

    })
    ##
    coverage_rows <-  lapply( X = seq_len(length.out = stan_data_local$n_pops),
                              FUN = function(group_index) {

        row_index <-  which(x = stan_data_local$pop == group_index)
        ##
        data.frame( pop = group_index,
                    target_pct = 100 * stan_data_local$pop_weight[group_index] / sum(stan_data_local$pop_weight),
                    n_fit = length(x = row_index),
                    n_ADOS = sum(y_categories[row_index, 1] >= 0),
                    n_SCID = sum(y_categories[row_index, 2] >= 0),
                    both_refs = sum(y_categories[row_index, 1] >= 0 & y_categories[row_index, 2] >= 0),
                    n_ADOS_pos = sum(is_reference_positive_by_test[[1]][row_index]),
                    n_SCID_pos = sum(is_reference_positive_by_test[[2]][row_index]),
                    n_both_pos = sum(is_reference_positive_by_test[[1]][row_index] & is_reference_positive_by_test[[2]][row_index]))

    })
    coverage_table <-  do.call( what = rbind,
                                args = coverage_rows)
    ##
    cat(sprintf( fmt = "\n==== FITTING-DATA REFERENCE COVERAGE: %s (N = %d) ====\n",
                 label,
                 stan_data_local$N))
    print( x = coverage_table,
           row.names = FALSE,
           digits = 4)
    cat("  Observed reference-positive fractions are NOT group prevalence under selective verification.\n")
    ##
    if (!is.null(x = output_file)) utils::write.csv( x = coverage_table,
                                                     file = output_file,
                                                     row.names = FALSE)
    ##
    group_without_a_reference <-  coverage_table$target_pct > 0 & (coverage_table$n_ADOS == 0L | coverage_table$n_SCID == 0L)
    ##
    if (any(group_without_a_reference)) {
        coverage_message <-  paste( "Fitting groups without observations of at least one reference:",
                                    paste( coverage_table$pop[group_without_a_reference],
                                           collapse = ", "),
                                    ". Use the full data / reconsider grouping; reference coverage alone does not establish identification.")
        ##
        if (require_coverage) stop(coverage_message) else warning(coverage_message)
    }
    ##
    value_not_printed <- coverage_table

}
##
## -| --------- Prediction profiles and actual-prior checks  -------------------------------------------------------------
##
##
## -| --------- The PPV GRID's own standardisation set  -----------------------------------------------
##
## The grid calls biv_norm_upper once per (profile x threshold_A x threshold_B x class). On the real
## APMS design - 5,980 distinct covariate profiles for the six-construct build, 7,390 for the
## expanded one, because age and verbal IQ are continuous - that is roughly 94 million normal-CDF
## evaluations per draw, or about 50 minutes of generated quantities per model, and it is about 94%
## of all GQ time. Nothing the paper reports is affected by shrinking it: prev_*_overall, Se_ord,
## Sp_ord and the diagnosed-co-occurrence block are all linear in the set size and cost minutes.
##
## The subsample is probability-proportional-to-size WITH REPLACEMENT (Hansen-Hurwitz): draw m
## profiles with probability proportional to weight, each carrying weight W/m. That is unbiased for
## the weighted averages the grid computes, so the grid stays an unbiased estimate of the same
## quantity with Monte Carlo error rather than an unstated bias. The function reports that error and
## how it scales, so m can be chosen against a tolerance. Defaults to EXACT (every profile).
##
#' fn_build_grid_standardisation_set
#' @export
fn_build_grid_standardisation_set <-  function( stan_data,
                                                n_grid_profiles = NULL,
                                                seed = 1L,
                                                verbose = TRUE) {

    stan_data_local <-  stan_data
    ##
    n_standardisation <-  stan_data_local$n_standardisation
    ##
    if (is.null(x = n_standardisation))
        stop( "call fn_complete_stan_data(stan_data, survey_weight = ...) first: ",
              "the grid set is indexed against the standardisation set.")
    ##
    if (is.null(x = n_grid_profiles) || n_grid_profiles >= n_standardisation) {

        if (verbose) cat(sprintf( fmt = "\n  PPV grid: exact (all %d profiles).\n",
                                  n_standardisation))
        ##
        stan_data_local$n_grid_standardisation <-  n_standardisation
        stan_data_local$grid_standardisation_position <-  seq_len(length.out = n_standardisation)
        stan_data_local$grid_standardisation_weight <-  stan_data_local$standardisation_weight
        ##
        return(stan_data_local)

    }
    ##
    had_seed <-  exists( x = ".Random.seed",
                         where = .GlobalEnv,
                         inherits = FALSE)
    ##
    if (had_seed) saved_seed <-  get( x = ".Random.seed",
                                      pos = .GlobalEnv)
    ##
    tryCatch({
        ##
        set.seed(seed = seed)
        ##
        total_weight <-  sum(stan_data_local$standardisation_weight)
        ##
        sampled_position <-  sample.int( n = n_standardisation,
                                         size = n_grid_profiles,
                                         replace = TRUE,
                                         prob = stan_data_local$standardisation_weight)
        ##
        multiplicity <-  table(sampled_position)
        ##
        stan_data_local$n_grid_standardisation <-  length(x = multiplicity)
        stan_data_local$grid_standardisation_position <-  as.integer(x = names(x = multiplicity))
        stan_data_local$grid_standardisation_weight <-  as.numeric(x = multiplicity) * total_weight / n_grid_profiles
        ##
        if (verbose) {

            grid_cost <-  stan_data_local$n_grid_standardisation * max( stan_data_local$n_grid_A,
                                                                        1L) *
                max( stan_data_local$n_grid_B,
                     1L) * stan_data_local$n_class * stan_data_local$n_quad_nodes
            ##
            cat( sprintf( fmt = "\n---- PPV grid standardisation: %d distinct profiles from %d PPS draws (of %d) ----\n",
                          stan_data_local$n_grid_standardisation,
                          n_grid_profiles,
                          n_standardisation))
            cat( sprintf( fmt = "  grid cost now ~%s normal-CDF evaluations per draw\n",
                          format( x = grid_cost,
                                  big.mark = ",",
                                  scientific = FALSE)))
            ##
            ## Monte Carlo error, not the shift of one realisation: a single draw is itself noisy and
            ## does not fall monotonically in m, so reporting it alone invites reading luck as
            ## convergence. The SD across replicates is what shrinks as 1 / sqrt(m).
            if (!is.null(x = stan_data_local$X_prevalence) && ncol(x = stan_data_local$X_prevalence) > 0L) {

                full_rows <-  stan_data_local$standardisation_index
                full_mean <-  as.numeric( x = crossprod( x = stan_data_local$X_prevalence[full_rows, , drop = FALSE],
                                                         y = stan_data_local$standardisation_weight) / total_weight)
                ##
                replicate_means <-  sapply( X = seq_len(length.out = 20L),
                                            FUN = function(replicate_index) {

                    resampled <-  sample.int( n = n_standardisation,
                                              size = n_grid_profiles,
                                              replace = TRUE,
                                              prob = stan_data_local$standardisation_weight)
                    ##
                    as.numeric(x = colMeans(x = stan_data_local$X_prevalence[full_rows[resampled], , drop = FALSE]))

                })
                ##
                monte_carlo_sd <-  apply( X = matrix( data = replicate_means,
                                                      nrow = ncol(x = stan_data_local$X_prevalence)),
                                          MARGIN = 1,
                                          FUN = sd)
                ##
                realised <-  as.numeric( x = colMeans( x = stan_data_local$X_prevalence[
                                    full_rows[stan_data_local$grid_standardisation_position],,
                                    drop = FALSE
                                ])) - full_mean
                ##
                cat( sprintf( fmt = "  prevalence-covariate means: this draw off by at most %.4f; Monte Carlo SD %.4f\n",
                              max(abs(x = realised)),
                              max(monte_carlo_sd)))
                cat( sprintf( fmt = "  (that SD falls as 1/sqrt(m): %d profiles -> about %.4f, %d -> about %.4f)\n",
                              n_grid_profiles,
                              max(monte_carlo_sd),
                              4L * n_grid_profiles,
                              max(monte_carlo_sd) / 2))

            }
            ##
            cat("  Only the PPV grid uses this. Every reported estimand stays on the full set.\n")

        }
        ##
        stan_data_local
    }, finally = if (had_seed) assign( x = ".Random.seed",
                                         value = saved_seed,
                                         pos = .GlobalEnv))
}
##
fn_complete_stan_data <-  function( stan_data,
                                    survey_weight = NULL) {

    ## Preserve the value when loading data saved before the chunk_size rename.
    if (is.null(x = stan_data$chunk_size) && !is.null(x = stan_data$grainsize)) {
        stan_data$chunk_size <-  stan_data$grainsize
    }
    stan_data$grainsize <-  NULL


    stan_data_completed <-  stan_data
    ##
    if (!all(stan_data_completed$n_tests == 4L)) stop("stan_data_completed$n_tests == 4L is not TRUE")
    if (!all(length(x = stan_data_completed$pop_weight) == stan_data_completed$n_pops)) stop("length(x = stan_data_completed$pop_weight) == stan_data_completed$n_pops is not TRUE")
    if (!all(is.finite(x = stan_data_completed$pop_weight))) stop("all(is.finite(x = stan_data_completed$pop_weight)) is not TRUE")
    if (!all(stan_data_completed$pop_weight >= 0)) stop("all(stan_data_completed$pop_weight >= 0) is not TRUE")
    if (!(sum(stan_data_completed$pop_weight) > 0)) stop("sum(stan_data_completed$pop_weight) > 0 is not TRUE")
    ##
    N <-  stan_data_completed$N
    n_covariates_max <-  stan_data_completed$n_covariates_max
    n_tests <-  stan_data_completed$n_tests
    ##
    ## ---- own-status covariate effects. Default OFF, which reproduces the shared-effect model.
    ##
    if (is.null(x = stan_data_completed$covariate_effects_by_own_status))
        stan_data_completed$covariate_effects_by_own_status <-  0L
    ##
    ## ---- interval-censored ordinal scores: y_upper_when_interval_censored = the highest score consistent
    ## with the answers given (coded as y). Absent = every score exactly observed (y_upper = y), which
    ## reproduces the model without censoring.
    ##
    if (is.null(x = stan_data_completed$y_upper_when_interval_censored))
        stan_data_completed$y_upper_when_interval_censored <-  stan_data_completed$y
    if (!identical( x = dim(x = stan_data_completed$y_upper_when_interval_censored),
                         y = dim(x = stan_data_completed$y))) stop("identical( x = dim(x = stan_data_completed$y_upper_when_interval_censored), y = dim(x = stan_data_completed$y)) is not TRUE")
    ##
    ## ---- latent_test_order: the order in which the tests' latent variables are conditioned on each other
    ## (latent position j = test latent_test_order[j]). Absent = 1:n_tests, the data's own order, which
    ## reproduces the model as it was; the sampler's reorder_cols_MVP = TRUE sets it automatically.
    ##
    if (is.null(x = stan_data_completed$latent_test_order))
        stan_data_completed$latent_test_order <-  seq_len(length.out = stan_data_completed$n_tests)
    if (!identical( x = sort(x = as.integer(x = stan_data_completed$latent_test_order)),
                         y = seq_len(length.out = stan_data_completed$n_tests))) stop("identical( x = sort(x = as.integer(x = stan_data_completed$latent_test_order)), y = seq_len(length.out = stan_data_completed$n_tests)) is not TRUE")
    ##
    ## ---- covariate priors are array[2] now. Promote a legacy matrix by copying it to both slices.
    ##
    fn_promote_to_own_status <-  function( prior_object,
                                           default_value) {

        if (is.null(x = prior_object)) {
            return(array( data = default_value,
                          dim = c(2L, n_covariates_max, n_tests)))
        }
        ##
        if (length(x = dim(x = prior_object)) == 3L) {
            if (!identical( x = as.integer(x = dim(x = prior_object)),
                                 y = as.integer(x = c(2L, n_covariates_max, n_tests)))) stop("identical( x = as.integer(x = dim(x = prior_object)), y = as.integer(x = c(2L, n_covariates_max, n_tests))) is not TRUE")
            ##
            return(prior_object)
        }
        ##
        ## dim() returns INTEGER; n_tests / n_covariates_max may be doubles in the bridge, and
        ## identical(c(41L, 4L), c(41L, 4)) is FALSE. Coerce both sides, as the 3D branch does.
        if (!is.matrix(x = prior_object)) stop("is.matrix(x = prior_object) is not TRUE")
        if (!identical( x = as.integer(x = dim(x = prior_object)),
                              y = as.integer(x = c(n_covariates_max, n_tests)))) stop("identical( x = as.integer(x = dim(x = prior_object)), y = as.integer(x = c(n_covariates_max, n_tests))) is not TRUE")
        ##
        promoted <-  array( data = 0.0,
                            dim = c(2L, n_covariates_max, n_tests))
        ##
        for (own_status_index in 1:2) promoted[own_status_index, ,] <-  prior_object
        ##
        promoted

    }
    ##
    stan_data_completed$prior_beta_cov_mean <-  fn_promote_to_own_status(
        prior_object = stan_data_completed$prior_beta_cov_mean,
        default_value = 0.0
    )
    stan_data_completed$prior_beta_cov_sd <-  fn_promote_to_own_status(
        prior_object = stan_data_completed$prior_beta_cov_sd,
        default_value = 1.0
    )
    ##
    if (!all(is.finite(x = stan_data_completed$prior_beta_cov_sd))) stop("all(is.finite(x = stan_data_completed$prior_beta_cov_sd)) is not TRUE")
    if (!all(stan_data_completed$prior_beta_cov_sd > 0)) stop("all(stan_data_completed$prior_beta_cov_sd > 0) is not TRUE")
    ##
    if (is.null(x = stan_data_completed$covariate_active)) {

        active_covariate_mask <-  array( data = 0L,
                                         dim = c(2L, n_covariates_max, n_tests))
        ##
        for (test_index in seq_len(length.out = n_tests)) if (stan_data_completed$n_covs_per_outcome[test_index] > 0)
            active_covariate_mask[, seq_len(length.out = stan_data_completed$n_covs_per_outcome[test_index]), test_index] <-  1L
        ##
        stan_data_completed$covariate_active <-  active_covariate_mask

    }
    ##
    if (!identical( x = as.integer(x = dim(x = stan_data_completed$covariate_active)),
                          y = c(2L, as.integer(x = n_covariates_max), as.integer(x = n_tests)))) stop("identical( x = as.integer(x = dim(x = stan_data_completed$covariate_active)), y = c(2L, as.integer(x = n_covariates_max), as.integer(x = n_tests))) is not TRUE")
    if (!all(stan_data_completed$covariate_active %in% 0:1)) stop("all(stan_data_completed$covariate_active %in% 0:1) is not TRUE")
    if (!all(is.finite(x = stan_data_completed$X))) stop("all(is.finite(x = stan_data_completed$X)) is not TRUE")
    ##
    if (stan_data_completed$covariate_effects_by_own_status == 0L &&
        !identical( x = stan_data_completed$covariate_active[1, ,],
                    y = stan_data_completed$covariate_active[2, ,]))
        stop("shared slopes require equal active masks in both statuses")
    ##
    ## ---- prevalence regression. Zero columns reproduces the per-stratum model exactly.
    ##
    if (is.null(x = stan_data_completed$X_prevalence))
        stan_data_completed$X_prevalence <-  matrix( data = 0.0,
                                                     nrow = N,
                                                     ncol = 0L)
    ##
    stan_data_completed$X_prevalence <-  as.matrix(x = stan_data_completed$X_prevalence)
    ##
    if (!(nrow(x = stan_data_completed$X_prevalence) == N)) stop("nrow(x = stan_data_completed$X_prevalence) == N is not TRUE")
    if (!all(is.finite(x = stan_data_completed$X_prevalence))) stop("all(is.finite(x = stan_data_completed$X_prevalence)) is not TRUE")
    ##
    n_prevalence_covariates <-  ncol(x = stan_data_completed$X_prevalence)
    ##
    stan_data_completed$n_prevalence_covariates <-  as.integer(x = n_prevalence_covariates)
    ##
    for (field_name in c("prior_beta_prevalence_A_mean", "prior_beta_prevalence_B_mean")) {
        if (is.null(x = stan_data_completed[[field_name]])) stan_data_completed[[field_name]] <-  numeric(length = n_prevalence_covariates)
        ##
        if (!(length(x = stan_data_completed[[field_name]]) == n_prevalence_covariates)) stop("length(x = stan_data_completed[[field_name]]) == n_prevalence_covariates is not TRUE")
    }
    ##
    for (field_name in c("prior_beta_prevalence_A_sd", "prior_beta_prevalence_B_sd")) {
        if (is.null(x = stan_data_completed[[field_name]])) stan_data_completed[[field_name]] <-  rep(
            x = 0.25,
            times = n_prevalence_covariates
        )
        ##
        if (!(length(x = stan_data_completed[[field_name]]) == n_prevalence_covariates)) stop("length(x = stan_data_completed[[field_name]]) == n_prevalence_covariates is not TRUE")
        if (!all(stan_data_completed[[field_name]] > 0)) stop("all(stan_data_completed[[field_name]] > 0) is not TRUE")
    }
    ##
    if (n_prevalence_covariates > 0L && !isTRUE(x = stan_data_completed$use_OR_prior == 1L))
        stop("the prevalence regression requires use_OR_prior = 1; the Dirichlet route has no linear predictor.")
    ##
    ## ---- correlation pooling across classes (Cerullo et al 2022, section 3.3.1).
    ##
    if (is.null(x = stan_data_completed$pool_correlations_across_classes))
        stan_data_completed$pool_correlations_across_classes <-  0L
    stan_data_completed$pool_correlations_across_classes <-  as.integer(x = stan_data_completed$pool_correlations_across_classes)
    if (length(x = stan_data_completed$pool_correlations_across_classes) != 1L ||
        is.na(x = stan_data_completed$pool_correlations_across_classes) ||
        !(stan_data_completed$pool_correlations_across_classes %in% 0L:3L))
        stop("pool_correlations_across_classes must be 0, 1, 2 or 3.")
    ##
    if (is.null(x = stan_data_completed$save_log_lik))
        stan_data_completed$save_log_lik <-  0L
    stan_data_completed$save_log_lik <-  as.integer(x = stan_data_completed$save_log_lik)
    if (length(x = stan_data_completed$save_log_lik) != 1L ||
        is.na(x = stan_data_completed$save_log_lik) ||
        !(stan_data_completed$save_log_lik %in% 0L:1L))
        stop("save_log_lik must be 0 or 1.")
    ##
    if (is.null(x = stan_data_completed$prior_LKJ_global)) stan_data_completed$prior_LKJ_global <-  2.0
    ##
    if (is.null(x = stan_data_completed$prior_LKJ_departure)) stan_data_completed$prior_LKJ_departure <-  10.0
    ##
    if (is.null(x = stan_data_completed$prior_lambda_shape_a)) stan_data_completed$prior_lambda_shape_a <-  1.0
    ##
    if (is.null(x = stan_data_completed$prior_lambda_shape_b)) stan_data_completed$prior_lambda_shape_b <-  4.0
    ##
    if (stan_data_completed$pool_correlations_across_classes >= 1L) {
        ## pooling needs the same free-entry pattern in every class; Stan rejects otherwise, but
        ## failing here gives a message that names the problem instead of a sampler-time reject.
        indicator_class_one <-  stan_data_completed$known_values_indicator_list[1, ,]
        ##
        for (class_index in 2:stan_data_completed$n_class) {
            for (field in c("lb_corr", "ub_corr", "known_values_list")) {
                correlation_array <-  stan_data_completed[[field]]
                ##
                if (!identical( x = correlation_array[class_index, ,][lower.tri(x = correlation_array[class_index, ,])],
                                y = correlation_array[1, ,][lower.tri(x = correlation_array[1, ,])]))
                    stop( "pooling requires common class-specific bounds and fixed values: ",
                          field)
            }
            ##
            if (!identical( x = stan_data_completed$known_values_indicator_list[class_index, ,],
                            y = indicator_class_one))
                stop( "correlation pooling requires an identical free-entry pattern in every class; ",
                      "class ",
                      class_index,
                      " differs from class 1.")
        }
    }
    ##
    ## ---- standardisation set. Default: one row per stratum at that stratum's first member, with
    ## pop_weight. With no covariates that reproduces the old per-stratum standardisation exactly.
    if (!is.null(x = survey_weight))
        stan_data_completed <-  fn_build_standardisation_set( stan_data = stan_data_completed,
                                                              survey_weight = survey_weight,
                                                              verbose = FALSE)
    ##
    if (is.null(x = stan_data_completed$standardisation_index)) {
        if (!is.null(x = survey_weight)) {
            stan_data_completed <-  fn_build_standardisation_set( stan_data = stan_data_completed,
                                                                  survey_weight = survey_weight,
                                                                  verbose = FALSE)
        } else {

            for (group_index in unique(x = stan_data_completed$pop)) {

                group_row_indices <-  which(x = stan_data_completed$pop == group_index)
                ##
                for (test_index in seq_len(length.out = n_tests)) for (covariate_index in seq_len(
                    length.out = stan_data_completed$n_covs_per_outcome[test_index]
                ))
                    if (any( stan_data_completed$X[test_index, group_row_indices, covariate_index] != stan_data_completed$X[
                                test_index,
                                group_row_indices[1],
                                covariate_index
                            ]))
                        stop("within-group covariate variation requires explicit survey_weight")
                ##
                for (covariate_index in seq_len(length.out = n_prevalence_covariates))
                    if (any( stan_data_completed$X_prevalence[group_row_indices, covariate_index] != stan_data_completed$X_prevalence[
                                group_row_indices[1],
                                covariate_index
                            ]))
                        stop("within-group prevalence variation requires explicit survey_weight")

            }
            ##
            stan_data_completed$target_row_weight <-  stan_data_completed$pop_weight[stan_data_completed$pop] /
                as.numeric(x = table(factor( x = stan_data_completed$pop,
                                             levels = seq_len(length.out = stan_data_completed$n_pops))))[
                    stan_data_completed$pop
                ]
            ##
            first_row_of_stratum <-  unlist(sapply( X = seq_len(length.out = stan_data_completed$n_pops),
                                                    FUN = function(group_index) {

                       row_index <-  which(x = stan_data_completed$pop == group_index)
                       ##
                       if (!length(x = row_index)) stop( "stratum ",
                                                         group_index,
                                                         " has no rows; supply an explicit standardisation set.")
                       ##
                       row_index[1]

                   }))
            ##
            stan_data_completed$n_standardisation <-  stan_data_completed$n_pops
            stan_data_completed$standardisation_index <-  as.integer(x = first_row_of_stratum)
            stan_data_completed$standardisation_weight <-  as.numeric(x = stan_data_completed$pop_weight)

        }
    }
    ##
    stan_data_completed$n_standardisation <-  length(x = stan_data_completed$standardisation_index)
    ##
    ## the PPV grid's own set; exact unless fn_build_grid_standardisation_set() shrinks it
    if (is.null(x = stan_data_completed$grid_standardisation_position)) {

        stan_data_completed$n_grid_standardisation <-  stan_data_completed$n_standardisation
        stan_data_completed$grid_standardisation_position <-  seq_len(length.out = stan_data_completed$n_standardisation)
        stan_data_completed$grid_standardisation_weight <-  stan_data_completed$standardisation_weight

    }
    ##
    stan_data_completed$n_grid_standardisation <-  length(x = stan_data_completed$grid_standardisation_position)
    ##
    if (!all(length(x = stan_data_completed$grid_standardisation_weight) == stan_data_completed$n_grid_standardisation)) stop("length(x = stan_data_completed$grid_standardisation_weight) == stan_data_completed$n_grid_standardisation is not TRUE")
    if (!all(stan_data_completed$grid_standardisation_position >= 1L)) stop("all(stan_data_completed$grid_standardisation_position >= 1L) is not TRUE")
    if (!all(stan_data_completed$grid_standardisation_position <= stan_data_completed$n_standardisation)) stop("all(stan_data_completed$grid_standardisation_position <= stan_data_completed$n_standardisation) is not TRUE")
    if (!all(stan_data_completed$grid_standardisation_weight > 0)) stop("all(stan_data_completed$grid_standardisation_weight > 0) is not TRUE")
    if (!all(length(x = stan_data_completed$standardisation_weight) == stan_data_completed$n_standardisation)) stop("length(x = stan_data_completed$standardisation_weight) == stan_data_completed$n_standardisation is not TRUE")
    if (!all(stan_data_completed$standardisation_index >= 1L)) stop("all(stan_data_completed$standardisation_index >= 1L) is not TRUE")
    if (!all(stan_data_completed$standardisation_index <= N)) stop("all(stan_data_completed$standardisation_index <= N) is not TRUE")
    if (!all(stan_data_completed$standardisation_weight > 0)) stop("all(stan_data_completed$standardisation_weight > 0) is not TRUE")
    ##
    ## ---- Direct whole-population prevalence prior, asymmetric cross-loading prior, and sparse
    ## ---- covariate-by-other-condition cross-loading terms (all OFF by default):
    ##
    if (is.null(x = stan_data_completed$use_pop_prev_prior))
        stan_data_completed$use_pop_prev_prior <-  0L
    stan_data_completed$use_pop_prev_prior <-  as.integer(x = stan_data_completed$use_pop_prev_prior)
    if (!(length(x = stan_data_completed$use_pop_prev_prior) == 1L)) stop("length(x = stan_data_completed$use_pop_prev_prior) == 1L is not TRUE")
    if (!all(stan_data_completed$use_pop_prev_prior %in% 0L:1L)) stop("stan_data_completed$use_pop_prev_prior %in% 0L:1L is not TRUE")
    if (stan_data_completed$use_pop_prev_prior == 1L && !isTRUE(x = stan_data_completed$use_cond_prior == 1L))
        stop("use_pop_prev_prior = 1 requires use_cond_prior = 1.")
    ##
    if (is.null(x = stan_data_completed$use_asymmetric_delta_cross_prior))
        stan_data_completed$use_asymmetric_delta_cross_prior <-  0L
    stan_data_completed$use_asymmetric_delta_cross_prior <-  as.integer(x = stan_data_completed$use_asymmetric_delta_cross_prior)
    if (!(length(x = stan_data_completed$use_asymmetric_delta_cross_prior) == 1L)) stop("length(x = stan_data_completed$use_asymmetric_delta_cross_prior) == 1L is not TRUE")
    if (!all(stan_data_completed$use_asymmetric_delta_cross_prior %in% 0L:1L)) stop("stan_data_completed$use_asymmetric_delta_cross_prior %in% 0L:1L is not TRUE")
    if (is.null(x = stan_data_completed$prior_delta_cross_mean_by_status))
        stan_data_completed$prior_delta_cross_mean_by_status <-  matrix( data = 0.0,
                                                                         nrow = 2L,
                                                                         ncol = n_tests)
    if (is.null(x = stan_data_completed$prior_delta_cross_sd_by_status))
        stan_data_completed$prior_delta_cross_sd_by_status <-  matrix( data = 0.25,
                                                                       nrow = 2L,
                                                                       ncol = n_tests)
    if (!identical( x = as.integer(x = dim(x = stan_data_completed$prior_delta_cross_mean_by_status)),
                          y = c(2L, as.integer(x = n_tests)))) stop("identical( x = as.integer(x = dim(x = stan_data_completed$prior_delta_cross_mean_by_status)), y = c(2L, as.integer(x = n_tests))) is not TRUE")
    if (!identical( x = as.integer(x = dim(x = stan_data_completed$prior_delta_cross_sd_by_status)),
                          y = c(2L, as.integer(x = n_tests)))) stop("identical( x = as.integer(x = dim(x = stan_data_completed$prior_delta_cross_sd_by_status)), y = c(2L, as.integer(x = n_tests))) is not TRUE")
    if (!all(is.finite(x = stan_data_completed$prior_delta_cross_mean_by_status))) stop("all(is.finite(x = stan_data_completed$prior_delta_cross_mean_by_status)) is not TRUE")
    if (!all(is.finite(x = stan_data_completed$prior_delta_cross_sd_by_status))) stop("all(is.finite(x = stan_data_completed$prior_delta_cross_sd_by_status)) is not TRUE")
    if (!all(stan_data_completed$prior_delta_cross_sd_by_status > 0)) stop("all(stan_data_completed$prior_delta_cross_sd_by_status > 0) is not TRUE")
    ##
    if (is.null(x = stan_data_completed$n_cross_cov))
        stan_data_completed$n_cross_cov <-  0L
    stan_data_completed$n_cross_cov <-  as.integer(x = stan_data_completed$n_cross_cov)
    if (!(length(x = stan_data_completed$n_cross_cov) == 1L)) stop("length(x = stan_data_completed$n_cross_cov) == 1L is not TRUE")
    if (!all(is.finite(x = stan_data_completed$n_cross_cov))) stop("is.finite(x = stan_data_completed$n_cross_cov) is not TRUE")
    if (!all(stan_data_completed$n_cross_cov >= 0L)) stop("stan_data_completed$n_cross_cov >= 0L is not TRUE")
    n_cross_cov_local <-  stan_data_completed$n_cross_cov
    if (is.null(x = stan_data_completed$cross_cov_own_status))
        stan_data_completed$cross_cov_own_status <-  integer(length = n_cross_cov_local)
    if (is.null(x = stan_data_completed$cross_cov_test))
        stan_data_completed$cross_cov_test <-  integer(length = n_cross_cov_local)
    if (is.null(x = stan_data_completed$cross_cov_col))
        stan_data_completed$cross_cov_col <-  integer(length = n_cross_cov_local)
    if (is.null(x = stan_data_completed$prior_delta_cross_cov_mean))
        stan_data_completed$prior_delta_cross_cov_mean <-  numeric(length = n_cross_cov_local)
    if (is.null(x = stan_data_completed$prior_delta_cross_cov_sd))
        stan_data_completed$prior_delta_cross_cov_sd <-  rep( x = 0.25,
                                                              times = n_cross_cov_local)
    stan_data_completed$cross_cov_own_status <-  array( data = as.integer(x = stan_data_completed$cross_cov_own_status),
                                                        dim = n_cross_cov_local)
    stan_data_completed$cross_cov_test <-  array( data = as.integer(x = stan_data_completed$cross_cov_test),
                                                  dim = n_cross_cov_local)
    stan_data_completed$cross_cov_col <-  array( data = as.integer(x = stan_data_completed$cross_cov_col),
                                                 dim = n_cross_cov_local)
    stan_data_completed$prior_delta_cross_cov_mean <-  array( data = as.numeric(x = stan_data_completed$prior_delta_cross_cov_mean),
                                                              dim = n_cross_cov_local)
    stan_data_completed$prior_delta_cross_cov_sd <-  array( data = as.numeric(x = stan_data_completed$prior_delta_cross_cov_sd),
                                                            dim = n_cross_cov_local)
    if (!(length(x = stan_data_completed$cross_cov_own_status) == n_cross_cov_local)) stop("length(x = stan_data_completed$cross_cov_own_status) == n_cross_cov_local is not TRUE")
    if (!(length(x = stan_data_completed$cross_cov_test) == n_cross_cov_local)) stop("length(x = stan_data_completed$cross_cov_test) == n_cross_cov_local is not TRUE")
    if (!(length(x = stan_data_completed$cross_cov_col) == n_cross_cov_local)) stop("length(x = stan_data_completed$cross_cov_col) == n_cross_cov_local is not TRUE")
    if (!(length(x = stan_data_completed$prior_delta_cross_cov_mean) == n_cross_cov_local)) stop("length(x = stan_data_completed$prior_delta_cross_cov_mean) == n_cross_cov_local is not TRUE")
    if (!(length(x = stan_data_completed$prior_delta_cross_cov_sd) == n_cross_cov_local)) stop("length(x = stan_data_completed$prior_delta_cross_cov_sd) == n_cross_cov_local is not TRUE")
    if (!all(is.finite(x = stan_data_completed$prior_delta_cross_cov_mean))) stop("all(is.finite(x = stan_data_completed$prior_delta_cross_cov_mean)) is not TRUE")
    if (!all(is.finite(x = stan_data_completed$prior_delta_cross_cov_sd))) stop("all(is.finite(x = stan_data_completed$prior_delta_cross_cov_sd)) is not TRUE")
    if (!all(stan_data_completed$prior_delta_cross_cov_sd > 0)) stop("all(stan_data_completed$prior_delta_cross_cov_sd > 0) is not TRUE")
    if (n_cross_cov_local > 0L) {
        if (!all(stan_data_completed$cross_cov_own_status %in% 1L:2L)) stop("all(stan_data_completed$cross_cov_own_status %in% 1L:2L) is not TRUE")
        if (!all(stan_data_completed$cross_cov_test %in% seq_len(length.out = n_tests))) stop("all(stan_data_completed$cross_cov_test %in% seq_len(length.out = n_tests)) is not TRUE")
        if (!all(stan_data_completed$cross_cov_col >= 1L)) stop("all(stan_data_completed$cross_cov_col >= 1L) is not TRUE")
        if (!all(stan_data_completed$cross_cov_col <= stan_data_completed$n_covs_per_outcome[stan_data_completed$cross_cov_test])) stop("all(stan_data_completed$cross_cov_col <= stan_data_completed$n_covs_per_outcome[stan_data_completed$cross_cov_test]) is not TRUE")
    }
    ##
    ## ---- prediction_case is gone from the Stan model; drop it so a stale field cannot mislead.
    ##
    stan_data_completed$prediction_case <-  NULL
    ##
    stan_data_completed

}
##
fn_fit_gate <-  function( summary_table,
                          stan_data_local,
                          diagnostics = NULL,
                          max_r_hat_threshold = 1.01,
                          min_effective_sample_size_threshold = 400,
                          max_divergent_fraction_threshold = 0.05,
                          n_sampling_per_chain = if (exists(x = "FIT_SAMPLING")) FIT_SAMPLING else NA_real_) {

    ##
    ## ---- Clinical sensitivities, specificities and prevalences ---------------------------------------------------------------------
    ##
    if (!exists("fn_get_locked_APMS_middle_bands", mode = "function")) {

        source("R_locked_APMS_middle_bands.R", local = TRUE)

    }
    bands <- fn_get_locked_APMS_middle_bands()$by_index
    n_binary <- stan_data_local$n_binary_tests
    stopifnot(length(n_binary) == 1L, n_binary %in% seq.int(0L, length(bands)))
    clinical <- c("prev_A_overall", "prev_B_overall", "pi_11_overall",
                  "Pr_A_given_B_overall", "Pr_B_given_A_overall")
    for (test in seq_along(bands)) {

        if (test <= n_binary) {

            if (stan_data_local$is_perfect_ref[test] == 1L) next
            clinical <- c(clinical, sprintf("%s_bin[%d]", c("Se", "Sp"), test))

        } else {

            slot <- test - n_binary
            clinical <- c(clinical, sprintf("Se_ord[%d,%d]", slot, bands[[test]]),
                          sprintf("Sp_ord[%d,%d]", slot, bands[[test]]))

        }

    }
    columns <- c("n_eff", "n_eff_tail", "n_eff_sd")
    stopifnot(all(c("variable", "rhat", columns) %in% names(summary_table)),
              !anyDuplicated(summary_table$variable), all(clinical %in% summary_table$variable))
    rows <- match(clinical, summary_table$variable)
    ess <- as.matrix(summary_table[rows, columns, drop = FALSE])
    max_r_hat <- max(summary_table$rhat[rows])
    min_effective_sample_size <- min(ess)
    has_missing_diagnostic <- any(!is.finite(ess)) || any(ess <= 0) ||
                              any(!is.finite(summary_table$rhat[rows]))
    ##
    n_divergent_transitions <-  if (is.null(x = diagnostics)) NA_real_ else sum(diagnostics$num_divergent)
    n_retained_draws_total <-  if (is.null(x = diagnostics)) NA_real_ else length(x = diagnostics$num_divergent) * n_sampling_per_chain
    ##
    divergent_fraction <-  n_divergent_transitions / n_retained_draws_total
    ##
    min_energy_bfmi <-  if (!is.null(x = diagnostics$min_energy_bfmi)) min(diagnostics$min_energy_bfmi) else NA_real_
    ##
    gate_passed <-  is.finite(x = max_r_hat) && is.finite(x = min_effective_sample_size) && !has_missing_diagnostic &&
        max_r_hat <= max_r_hat_threshold && min_effective_sample_size >= min_effective_sample_size_threshold &&
        is.finite(x = divergent_fraction) && divergent_fraction <= max_divergent_fraction_threshold &&
        (is.na(x = min_energy_bfmi) || min_energy_bfmi >= 0.3)
    ##
    result <- c(gate_passed = gate_passed, max_r_hat = max_r_hat,
                min_effective_sample_size = min_effective_sample_size,
                n_divergent = n_divergent_transitions, divergent_frac = divergent_fraction,
                min_ebfmi = min_energy_bfmi)
    attr(result, "clinical_rows") <- rows
    result

}
##
## -| --------- fn_check_prior_accuracy, v3: the SAME report as the posterior  --------------------------
##
## The previous version summarised eight accuracy rows and printed nothing else, so on a perfect-
## reference model half the table was 1.000 by construction and the other half was the screen priors
## read back. Everything a prior-only run exists to check - what the priors imply for prev_A,
## pi_11, Pr(B|A), log_OR, the correlations, the covariate slopes, the PPV grid - was computed and
## then discarded.
##
## This runs the same model with the outcomes blanked, summarises the SAME variables the posterior
## run does, and hands the result to fn_print_all_posteriors(). Cutpoints are off by default: under
## prior_only they are just the induced-Dirichlet prior, which fn_print_all_priors() already shows
## as alpha vectors.
##
## Source AFTER the bundle's files and after R_fn_printers_restored.R.
##
#' fn_check_prior_accuracy
#' @export
fn_check_prior_accuracy <-  function( mod,
                                      stan_data,
                                      label = "",
                                      ##
                                      n_chains = 4L,
                                      n_warmup = 500L,
                                      n_sampling = 500L,
                                      ##
                                      seed = 123L,
                                      output_dir = NULL,
                                      ##
                                      threads_per_chain = 1L,
                                      ##
                                      test_labels = NULL,
                                      condition_labels = NULL,
                                      ##
                                      n_prior_rows = 200L,
                                      accuracy_window = NULL,
                                      ##
                                      summary_vars = NULL,
                                      show_cutpoints = FALSE,
                                      show_accuracy_table = FALSE) {

    ## ---- Blank the OUTCOMES only. The real rows, strata, covariates and standardisation set are
    ## carried, so every population quantity below is the same estimand the posterior reports.
    stan_data_local <-  stan_data
    ##
    ## ---- SUBSET FIRST. prior_only bypasses the likelihood entirely, so N buys nothing except a
    ## bigger generated-quantities pass: prev_subject is built for every row and the standardisation
    ## set is one profile per distinct covariate pattern (about 7,390 on the real design). A weighted
    ## subsample of rows preserves the covariate distribution the population quantities average over,
    ## at Monte Carlo error, which shrinks as n_prior_rows rises. n_prior_rows >= N keeps all rows.
    if (!is.null(x = n_prior_rows) && n_prior_rows < stan_data_local$N) {

        set.seed(seed = seed)
        ##
        total_weight <-  sum(stan_data_local$target_row_weight)
        ##
        sampled_rows <-  sort( x = sample.int( n = stan_data_local$N,
                                               size = n_prior_rows,
                                               replace = TRUE,
                                               prob = stan_data_local$target_row_weight))
        ##
        kept_row_indices <-  unique(x = sampled_rows)
        ##
        multiplicity <-  as.numeric(x = table(factor( x = sampled_rows,
                                                      levels = kept_row_indices)))
        ##
        stan_data_local$N <-  length(x = kept_row_indices)
        stan_data_local$y <-  stan_data_local$y[kept_row_indices, , drop = FALSE]
        if (!is.null(x = stan_data_local$y_upper_when_interval_censored))
            stan_data_local$y_upper_when_interval_censored <-
                stan_data_local$y_upper_when_interval_censored[kept_row_indices, , drop = FALSE]
        stan_data_local$pop <-  stan_data_local$pop[kept_row_indices]
        stan_data_local$X <-  stan_data_local$X[, kept_row_indices, , drop = FALSE]
        ##
        if (!is.null(x = stan_data_local$X_prevalence) && ncol(x = stan_data_local$X_prevalence) > 0L)
            stan_data_local$X_prevalence <-  stan_data_local$X_prevalence[kept_row_indices, , drop = FALSE]
        ##
        ## Hansen-Hurwitz weights: unbiased for the weighted averages the GQ computes.
        stan_data_local$target_row_weight <-  multiplicity * total_weight / n_prior_rows
        stan_data_local$n_standardisation <-  length(x = kept_row_indices)
        stan_data_local$standardisation_index <-  seq_along(along.with = kept_row_indices)
        stan_data_local$standardisation_weight <-  stan_data_local$target_row_weight
        stan_data_local$n_grid_standardisation <-  length(x = kept_row_indices)
        stan_data_local$grid_standardisation_position <-  seq_along(along.with = kept_row_indices)
        stan_data_local$grid_standardisation_weight <-  stan_data_local$target_row_weight
        stan_data_local$pop_weight <-  unlist(sapply( X = seq_len(length.out = stan_data_local$n_pops),
                                                      FUN = function(group_index)
                   max( sum(stan_data_local$target_row_weight[stan_data_local$pop == group_index]),
                        1e-8)))
        ##
        cat( sprintf( fmt = "\n  prior-only subset: %d distinct rows from %d PPS draws (of %d). The likelihood is\n",
                      length(x = kept_row_indices),
                      n_prior_rows,
                      length(x = stan_data$pop)))
        cat("  bypassed, so this changes only the generated-quantities cost and adds Monte Carlo\n")
        cat("  error to the population summaries. Raise n_prior_rows to shrink it.\n")

    }
    ##
    stan_data_local$y <-  matrix( data = -1,
                                  nrow = stan_data_local$N,
                                  ncol = stan_data_local$n_tests)
    stan_data_local$y_upper_when_interval_censored <-  stan_data_local$y
    stan_data_local$prior_only <-  1L
    stan_data_local$n_loo_draws <-  0L
    stan_data_local$save_subject_probs <-  0L
    stan_data_local$chunk_size <-  max( 1L,
                                       as.integer(x = ceiling(x = stan_data_local$N / 64)))
    ##
    if (is.null(x = stan_data_local$standardisation_index)) stop("!is.null(x = stan_data_local$standardisation_index) is not TRUE")
    ##
    ## The PPV grid IS wanted here - it is where the accuracy and prevalence priors combine into
    ## something interpretable - so n_grid_A / n_grid_B are left alone.
    ##
    fit_object <-  mod$sample( data = fn_stan_input(stan_data = stan_data_local),
                               init = fn_make_inits(stan_data = stan_data_local),
                               ##
                               seed = seed,
                               ##
                               chains = n_chains,
                               parallel_chains = n_chains,
                               threads_per_chain = threads_per_chain,
                               ##
                               iter_warmup = n_warmup,
                               iter_sampling = n_sampling,
                               adapt_delta = 0.95,
                               ##
                               max_treedepth = 12L,
                               refresh = 25,
                               output_dir = output_dir)
    ##
    ## ---- the SAME variables the posterior run monitors, plus the structural ones the printer needs.
    ## Anything not present in this model view is dropped rather than erroring.
    if (is.null(x = summary_vars))
        summary_vars <-  if (exists(x = "MAIN_VARS")) MAIN_VARS else character(length = 0)
    ##
    structural_vars <-  c( "Omega",
                           "beta_own_out",
                           "delta_cross_out",
                           "lambda_class",
                           "Se_anchor_ord",
                           "Sp_anchor_ord",
                           if (show_cutpoints) c("C_vec_out", "d_present_out"))
    ##
    requested_variables <-  unique(x = c(summary_vars, structural_vars))
    ##
    available_variables <-  fit_object$metadata()$stan_variables
    ##
    requested_variables <-  requested_variables[requested_variables %in% available_variables]
    ##
    if (!length(x = requested_variables)) stop("none of the requested variables exist in this model view.")
    ##
    draws <- fit_object$draws(variables = requested_variables,
                               format = "array")
    parameters <- dimnames(draws)[[3L]]
    stopifnot(length(parameters) == dim(draws)[3L], !anyDuplicated(parameters))
    summary_table <- NicoStan::generate_summary_tibble(
            n_threads = dim(draws)[2L],
            trace = aperm(unclass(draws), c(3L, 1L, 2L)),
            param_names = parameters,
            n_to_compute = length(parameters),
            compute_nested_rhat = FALSE,
            n_chains = dim(draws)[2L],
            n_superchains = dim(draws)[2L])
    rm(draws)
    summary_table$variable <- summary_table$parameter
    summary_table$median <- summary_table[["50%"]]
    summary_table$rhat <- summary_table$Rhat
    ##
    convergence_gate <-  fn_fit_gate( summary_table = summary_table,
                                      stan_data_local = stan_data_local,
                                      n_sampling_per_chain = n_sampling,
                                      diagnostics = fit_object$diagnostic_summary())
    rows <- attr(convergence_gate, "clinical_rows")
    summary_table[-rows, c("n_eff", "n_eff_tail", "n_eff_sd", "Rhat", "rhat")] <- NA_real_
    ##
    cat( sprintf( fmt = "\n################ PRIOR-ONLY RUN: %s  (gate %s) ################\n",
                  label,
                  if (convergence_gate[["gate_passed"]] == 1) "passed" else "FAILED"))
    cat("  Outcomes blanked; rows, strata, covariates and the standardisation set are the real ones.\n")
    cat("  Everything below is what the PRIORS imply, on the same scale the posterior reports.\n")
    ##
    ## ---- the identical report the posterior gets
    ## accuracy_window = NULL prints EVERY threshold: in a prior-only run that is the whole
    ## prior ROC curve, which is the thing the induced-Dirichlet priors are actually about.
    fn_print_all_posteriors( summary_table = summary_table,
                             stan_data_local = stan_data_local,
                             label = sprintf( fmt = "%s [PRIOR ONLY]",
                                              label),
                             ##
                             test_labels = test_labels,
                             condition_labels = condition_labels,
                             ##
                             show_accuracy = TRUE,
                             accuracy_window = accuracy_window,
                             show_cutpoints = show_cutpoints,
                             ##
                             show_per_group = TRUE,
                             show_grid = TRUE)
    ##
    ## ---- and the one table the posterior report does NOT have: nominal Beta factor vs the realised
    ## prior at the anchor vs the population-standardised prior. This is the only place the three
    ## are comparable, and it is what shows how much the ordering constraint moves the stated belief.
    comparison_table <-  NULL
    ##
    if (show_accuracy_table) {

        cutoff_category <-  c(10L, 5L, 10L, 5L)
        ##
        test_display_names <-  fn_resolve_test_labels( stan_data_local = stan_data_local,
                                                       test_labels = test_labels,
                                                       condition_labels = condition_labels)
        ##
        fn_row <-  function(variable_name) summary_table[summary_table$variable == variable_name,]
        ##
        comparison_rows <-  list()
        ##
        for (test_index_global in 1:4) for (quantity_label in c("Se", "Sp")) {

            own_status_index <-  if (quantity_label == "Se") 2L else 1L
            ##
            if (test_index_global <= stan_data_local$n_binary_tests) {

                population_name <-  sprintf( fmt = "%s_bin[%d]",
                                             quantity_label,
                                             test_index_global)
                ##
                probit_location <-  stan_data_local$prior_beta_mean[own_status_index, test_index_global] *
                    if (own_status_index == 1L) -1 else 1
                probit_scale <-  stan_data_local$prior_beta_sd[own_status_index, test_index_global]
                ##
                is_pinned <-  stan_data_local$is_perfect_ref[test_index_global] == 1L
                ##
                nominal_mean <-  if (is_pinned) pnorm(q = stan_data_local$perfect_ref_M) else pnorm(
                    q = probit_location / sqrt(x = 1 + probit_scale^2)
                )
                nominal_interval <-  if (is_pinned) rep( x = nominal_mean,
                                                         times = 2) else pnorm(
                    q = probit_location + qnorm(p = c(.025, .975)) * probit_scale
                )
                ##
                ## anchor accuracy for a binary test is Phi(+/- beta_own), recomputed per draw
                beta_draws <-  as.numeric( x = fit_object$draws( variables = sprintf(
                                    fmt = "beta_own_out[%d,%d]",
                                    own_status_index,
                                    test_index_global
                                ),
                                                                 format = "matrix"))
                ##
                anchor_draws <-  pnorm(q = if (own_status_index == 2L) beta_draws else -beta_draws)
                anchor_row <-  data.frame( mean = mean(x = anchor_draws),
                                           check.names = FALSE)
                ##
                anchor_row[["2.5%"]] <-  unname(obj = quantile( x = anchor_draws,
                                                                probs = .025))
                anchor_row[["97.5%"]] <-  unname(obj = quantile( x = anchor_draws,
                                                                 probs = .975))

            } else {

                ordinal_index <-  test_index_global - stan_data_local$n_binary_tests
                ##
                n_categories <-  stan_data_local$n_cat_per_ord_test[ordinal_index]
                ##
                cutoff <-  cutoff_category[test_index_global]
                ##
                direct_match_idx <-  if (!is.null(x = stan_data_local$use_Se_Sp_prior) &&
                                         stan_data_local$use_Se_Sp_prior == 1L &&
                                         stan_data_local$Se_Sp_prior_type == 4L &&
                                         stan_data_local$n_chosen[own_status_index, ordinal_index] > 0L) {
                    m_chosen <-  stan_data_local$n_chosen[own_status_index, ordinal_index]
                    which(x = stan_data_local$chosen_cutoffs[own_status_index, ordinal_index, seq_len(length.out = m_chosen)] == cutoff)
                } else integer(length = 0L)
                ##
                if (length(x = direct_match_idx) == 1L) {
                    link_mu <-  stan_data_local$prior_Se_Sp_link_mean_SD[own_status_index, ordinal_index, direct_match_idx, 1L]
                    link_sd <-  stan_data_local$prior_Se_Sp_link_mean_SD[own_status_index, ordinal_index, direct_match_idx, 2L]
                    nominal_mean <-  pnorm(q = link_mu / sqrt(x = 1.0 + link_sd^2))
                    nominal_interval <-  pnorm(q = link_mu + qnorm(p = c(.025, .975)) * link_sd)
                } else {
                    alpha_vector <-  stan_data_local$prior_dirichlet_alpha[own_status_index, seq_len(length.out = n_categories), ordinal_index]
                    alpha_mass_above_cutoff <-  sum(alpha_vector[(cutoff + 1L):n_categories])
                    alpha_mass_below_cutoff <-  sum(alpha_vector[seq_len(length.out = cutoff)])
                    ##
                    reported_alpha_mass <-  if (own_status_index == 2L) alpha_mass_above_cutoff else alpha_mass_below_cutoff
                    ##
                    complement_alpha_mass <-  if (own_status_index == 2L) alpha_mass_below_cutoff else alpha_mass_above_cutoff
                    ##
                    nominal_mean <-  reported_alpha_mass / (reported_alpha_mass + complement_alpha_mass)
                    nominal_interval <-  qbeta( p = c(.025, .975),
                                                shape1 = reported_alpha_mass,
                                                shape2 = complement_alpha_mass)
                }
                ##
                population_name <-  sprintf( fmt = "%s_ord[%d,%d]",
                                             quantity_label,
                                             ordinal_index,
                                             cutoff)
                ##
                anchor_row <-  fn_row(variable_name = sprintf( fmt = "%s_anchor_ord[%d,%d]",
                                                               quantity_label,
                                                               ordinal_index,
                                                               cutoff))

            }
            ##
            population_row <-  fn_row(variable_name = population_name)
            ##
            if (!nrow(x = anchor_row) || !nrow(x = population_row)) next
            ##
            comparison_rows[[length(x = comparison_rows) + 1L]] <-  data.frame(
                test = test_display_names[test_index_global],
                quantity = quantity_label,
                nominal_mean = nominal_mean,
                nominal_lo = nominal_interval[1],
                nominal_hi = nominal_interval[2],
                anchor_mean = anchor_row$mean,
                anchor_lo = anchor_row$`2.5%`,
                anchor_hi = anchor_row$`97.5%`,
                population_mean = population_row$mean,
                population_lo = population_row$`2.5%`,
                population_hi = population_row$`97.5%`
            )

        }
        ##
        if (length(x = comparison_rows)) {

            comparison_table <-  do.call( what = rbind,
                                          args = comparison_rows)
            ##
            cat("\n--- ACCURACY: nominal factor vs realised prior vs population-standardised prior\n")
            print( x = comparison_table,
                   row.names = FALSE,
                   digits = 3)
            cat("  nominal  = the isolated Beta / probit factor, before any model constraint\n")
            cat("  anchor   = the realised prior at latent mean 0, other condition absent, X = 0\n")
            cat("  population = after stratum, covariate and class standardisation - directly\n")
            cat("               comparable with the posterior's Se_ord / Sp_ord\n")
            cat("  A gap between nominal and anchor is the stochastic-ordering constraint and the\n")
            cat("  cutpoint priors acting on the stated belief. A gap between anchor and population\n")
            cat("  is the class mix and the covariate distribution.\n")

        }

    }
    ##
    if (convergence_gate[["gate_passed"]] != 1)
        warning( "prior-only diagnostics failed for ",
                 label,
                 "; these prior summaries need a longer or better-conditioned run.")
    ##
    cat(sprintf( fmt = "\n################ end prior-only: %s ################\n",
                 label))
    ##
    value_not_printed <- list( summary = summary_table,
                         comparison_table = comparison_table,
                         diagnostics = fit_object$diagnostic_summary(),
                         convergence_gate = convergence_gate,
                         csv_files = fit_object$output_files(),
                         stan_data = stan_data_local)

}


##
## -| --------- 2b. Model configurations, from the base list  -------------------------------------------------------------
##
## Same switches as fn_build_stan_data() in the runner, applied to the REAL data. Test order is
## 1 = R_A, 2 = R_B, 3 = Y_A, 4 = Y_B throughout.
##
##   M3  binary refs (dichotomised at the clinical thresholds), treated as PERFECT; conditional independence
##   M4  as M3, screen-screen correlation free
##   M5  binary refs, accuracy ESTIMATED; all six correlations free (+ve)
##   M6  ORDINAL refs, accuracy estimated; all six correlations free (+ve)             <- the base list
##   M7  as M6 + cross-loading on the autism screen (0,0,1,0)
##   M8  as M6 + cross-loading on the BPD screen    (0,0,0,1)
##   M9  as M6 + both screens                        (0,0,1,1)
##   M10 as M6 + all four (saturated)                (1,1,1,1)
##
##
## -| --------- Attach the accuracy priors to the BASE Stan data  -----------------------------------
##
## The Se / Sp beliefs - the ordinal induced-Dirichlet alpha factors, and the probit-location priors
## for the binary reference view - used to be picked up by fn_build_stan_data_real() out of the
## GLOBAL environment, via exists("ALPHA_PRESENT") and friends. That is a silent-failure design: any
## caller without the bridge's globals in scope (a PSOCK worker, a re-used helper, a fresh session)
## takes the else branch and fits FLAT priors without saying so. They are now attached to the data
## itself, ONCE, where stan_data_base is built, and travel with it into every model, every subset
## and every worker.
##
## alpha_present / alpha_absent: lists with one entry per ordinal test of the ALL-ORDINAL base, in
##   the fixed column order (1 = R_A, 2 = R_B, 3 = Y_A, 4 = Y_B). Each entry may be NULL (that test
##   keeps a flat alpha = 1), a numeric alpha vector of length n_cat_per_ord_test[test], or an
##   fn_alpha_from_target() result (a list carrying $alpha_vector).
##
## binary_reference_priors: list( R_A = list(Se = <fn_probit_prior_from_target()>, Sp = <...>),
##   R_B = list(Se = <...>, Sp = <...>)), or NULL. Only the binary-reference models with ESTIMATED
##   accuracy (M5) read it, and for those fn_build_stan_data_real() hard-errors when it is absent.
##   The Sp sign flip (Sp = Phi(-beta_own[absent])) is applied HERE, once, so what is stored is
##   exactly what Stan receives as prior_beta_mean[, 1:2].
##
#' fn_attach_accuracy_priors
#' @export
fn_attach_accuracy_priors <-  function( stan_data,
                                        alpha_present = NULL,
                                        alpha_absent = NULL,
                                        binary_reference_priors = NULL,
                                        alpha_floor_min = 0.0) {

    n_ordinal_tests <-  stan_data$n_ordinal_tests
    n_cat_per_ord_test <-  stan_data$n_cat_per_ord_test
    ##
    if (is.null(x = n_ordinal_tests) || is.null(x = n_cat_per_ord_test)) stop(
        "fn_attach_accuracy_priors: attach the priors to the ALL-ORDINAL base data ",
        "(n_ordinal_tests and n_cat_per_ord_test must already be set).")
    ##
    if (n_ordinal_tests != length(x = n_cat_per_ord_test)) stop(
        "fn_attach_accuracy_priors: n_ordinal_tests does not match length(n_cat_per_ord_test).")
    ##
    ## ---- Start FLAT (alpha = 1 across the active categories of each test, 0 in the ragged tail) -
    ## exactly the array the base used to carry - then overwrite wherever a factor is supplied:
    ##
    prior_dirichlet_alpha <-  array( data = 0,
                                     dim = c(2, max(n_cat_per_ord_test), n_ordinal_tests))
    ##
    for (own_status_index in 1:2) {
        for (test_index in seq_len(length.out = n_ordinal_tests)) {
            prior_dirichlet_alpha[own_status_index, 1:n_cat_per_ord_test[test_index], test_index] <-  1.0
        }
    }
    ##
    fn_alpha_vector_of <-  function( factor_entry,
                                     n_categories,
                                     label) {

        if (is.null(x = factor_entry)) {
            return(NULL)
        }
        ##
        ## fn_alpha_from_target() returns a named list of values and prior metadata:
        if (is.list(x = factor_entry)) {

            if (is.null(x = factor_entry$alpha_vector)) stop(
                sprintf( fmt = paste0( "fn_attach_accuracy_priors: %s is a list with no $alpha_vector - rebuild it with ",
                                       "the current fn_alpha_from_target()."),
                         label))
            ##
            factor_entry <-  factor_entry$alpha_vector

        }
        ##
        if (!is.numeric(x = factor_entry) || length(x = factor_entry) != n_categories) stop(
            sprintf( fmt = "fn_attach_accuracy_priors: %s must be a numeric alpha vector of length %d (got %d).",
                     label,
                     n_categories,
                     length(x = factor_entry)))
        ##
        if (any(!is.finite(x = factor_entry)) || any(factor_entry <= 0)) stop(
            sprintf( fmt = "fn_attach_accuracy_priors: %s has non-finite or non-positive entries.",
                     label))
        ##
        factor_entry

    }
    ##
    ## ---- row 1 = ABSENT class, row 2 = PRESENT class, as read by the Stan model:
    ##
    for (own_status_index in 1:2) {

        supplied_factors <-  if (own_status_index == 1L) alpha_absent else alpha_present
        own_status_label <-  if (own_status_index == 1L) "alpha_absent" else "alpha_present"
        ##
        if (is.null(x = supplied_factors)) next
        ##
        if (length(x = supplied_factors) != n_ordinal_tests) stop(
            sprintf( fmt = "fn_attach_accuracy_priors: %s needs one entry per ordinal test (%d), got %d.",
                     own_status_label,
                     n_ordinal_tests,
                     length(x = supplied_factors)))
        ##
        for (test_index in seq_len(length.out = n_ordinal_tests)) {

            alpha_vector <-  fn_alpha_vector_of( factor_entry = supplied_factors[[test_index]],
                                                 n_categories = n_cat_per_ord_test[test_index],
                                                 label = sprintf( fmt = "%s[[%d]]",
                                                                  own_status_label,
                                                                  test_index))
            ##
            if (!is.null(x = alpha_vector)) {
                prior_dirichlet_alpha[own_status_index, 1:n_cat_per_ord_test[test_index], test_index] <-  alpha_vector
            }

        }

    }
    ##
    stan_data$prior_dirichlet_alpha <-  prior_dirichlet_alpha
    ##
    ## ---- Binary reference view: the probit-location prior, [own-status absent / present, R_A / R_B].
    ## Se = Phi(beta_own[present]) and Sp = Phi(-beta_own[absent]), hence the negated ABSENT row:
    ##
    if (!is.null(x = binary_reference_priors)) {

        reference_names <-  c("R_A", "R_B")
        ##
        if (!all(reference_names %in% names(x = binary_reference_priors))) stop(
            "fn_attach_accuracy_priors: binary_reference_priors must be a list with entries 'R_A' and 'R_B'.")
        ##
        prior_binary_ref_beta_mean <-  matrix( data = 0.0,
                                               nrow = 2,
                                               ncol = 2)
        prior_binary_ref_beta_sd <-  matrix( data = 0.0,
                                             nrow = 2,
                                             ncol = 2)
        ##
        for (reference_index in 1:2) {

            reference_prior <-  binary_reference_priors[[reference_names[reference_index]]]
            ##
            for (accuracy_name in c("Se", "Sp")) {

                if (is.null(x = reference_prior[[accuracy_name]]$prior_mean) ||
                    is.null(x = reference_prior[[accuracy_name]]$prior_sd)) stop(
                    sprintf( fmt = paste0( "fn_attach_accuracy_priors: binary_reference_priors$%s$%s must be an ",
                                           "fn_probit_prior_from_target() result (with $prior_mean and $prior_sd)."),
                             reference_names[reference_index],
                             accuracy_name))

            }
            ##
            prior_binary_ref_beta_mean[2, reference_index] <-  reference_prior$Se$prior_mean
            prior_binary_ref_beta_sd[2, reference_index] <-  reference_prior$Se$prior_sd
            ##
            prior_binary_ref_beta_mean[1, reference_index] <-  -reference_prior$Sp$prior_mean
            prior_binary_ref_beta_sd[1, reference_index] <-  reference_prior$Sp$prior_sd

        }
        ##
        if (any(!is.finite(x = prior_binary_ref_beta_mean)) || any(!is.finite(x = prior_binary_ref_beta_sd)) ||
            any(prior_binary_ref_beta_sd <= 0)) stop(
            "fn_attach_accuracy_priors: binary reference priors must be finite, with positive SDs.")
        ##
        stan_data$prior_binary_ref_beta_mean <-  prior_binary_ref_beta_mean
        stan_data$prior_binary_ref_beta_sd <-  prior_binary_ref_beta_sd

    }
    ##
    if (!is.numeric(x = alpha_floor_min) || length(x = alpha_floor_min) != 1L ||
        !is.finite(x = alpha_floor_min) || alpha_floor_min < 0) stop(
        "fn_attach_accuracy_priors: alpha_floor_min must be a single finite, non-negative number.")
    ##
    stan_data$alpha_floor_min <-  alpha_floor_min
    ##
    ## ---- the marker fn_build_stan_data_real() checks, so that data built WITHOUT the priors fails
    ## loudly instead of quietly fitting flat ones:
    ##
    stan_data$accuracy_priors_attached <-  TRUE
    ##
    stan_data

}
##
##

fn_build_stan_data_real <-  function( base,
                                      model_config) {

    stan_data_model <-  fn_complete_stan_data(stan_data = base)
    ##
    n_tests <-  base$n_tests
    n_class <-  base$n_class
    ##
    original_test_categories <-  base$y  ## all four ORDINAL, -1 = missing
    ##
    ## ---- reference view:
    ##
    refs_binary <-  model_config %in% c("M3_perfect_CI", "M4_perfect_dep", "M5_imperfect_bin")
    ##
    if (refs_binary) {

##
        ## ---- the dichotomisation cutoffs come from the data itself, NOT from a global ref_thr_cat:
##
        reference_cutoff_categories <-  c( base$ref_cutoff_category_A,
                                           base$ref_cutoff_category_B)
        ##
        if (length(x = reference_cutoff_categories) != 2L || any(!is.finite(x = reference_cutoff_categories))) stop(
            sprintf( fmt = paste0( "fn_build_stan_data_real: model %s needs binary references, but base$ref_cutoff_category_A / ",
                                   "base$ref_cutoff_category_B are missing - set them where stan_data_base is built."),
                     model_config))
        ##
        model_test_categories <-  original_test_categories
        ##
        for (column_index in 1:2) {

            reference_observed <-  original_test_categories[, column_index] >= 0
            ##
            model_test_categories[reference_observed, column_index] <-  as.integer(
                x = original_test_categories[reference_observed, column_index] >= reference_cutoff_categories[column_index]
            )
            model_test_categories[!reference_observed, column_index] <-  -1L

        }
        ##
        ## ---- the upper scores (y_upper_when_interval_censored), dichotomised at the same cutoffs: a censored
        ## reference score whose interval straddles the cutoff is missing in the binary view.
        ##
        model_upper_categories <-  stan_data_model$y_upper_when_interval_censored
        ##
        for (column_index in 1:2) {

            reference_observed <-  original_test_categories[, column_index] >= 0
            ##
            model_upper_categories[reference_observed, column_index] <-  as.integer(
                x = model_upper_categories[reference_observed, column_index] >=
                    reference_cutoff_categories[column_index]
            )
            model_upper_categories[!reference_observed, column_index] <-  -1L
            ##
            interval_straddles_cutoff <-  reference_observed &
                model_upper_categories[, column_index] != model_test_categories[, column_index]
            model_test_categories[interval_straddles_cutoff, column_index] <-  -1L
            model_upper_categories[interval_straddles_cutoff, column_index] <-  -1L

        }
        ##
        n_cat_use <-  base$n_cat_per_ord_test[3:4]
        ##
        stan_data_model$y_upper_when_interval_censored <-  model_upper_categories
        stan_data_model$y <-  model_test_categories
        stan_data_model$n_binary_tests <-  2L
        stan_data_model$n_ordinal_tests <-  2L
        stan_data_model$n_cat_per_ord_test <-  n_cat_use
        stan_data_model$n_thr_per_ord_test <-  n_cat_use - 1L
        stan_data_model$prior_dirichlet_alpha <-  base$prior_dirichlet_alpha[, seq_len(length.out = max(n_cat_use)), 3:4, drop = FALSE]
        ##
        if (!is.null(x = base$use_Se_Sp_prior) && base$use_Se_Sp_prior == 1L) {
            stan_data_model$n_chosen <-  base$n_chosen[, 3:4, drop = FALSE]
            stan_data_model$chosen_cutoffs <-  base$chosen_cutoffs[, 3:4, , drop = FALSE]
            stan_data_model$prior_Se_Sp_dirichlet_A <-  base$prior_Se_Sp_dirichlet_A[, 3:4, , drop = FALSE]
            stan_data_model$prior_Se_Sp_beta <-  base$prior_Se_Sp_beta[, 3:4, , , drop = FALSE]
            stan_data_model$prior_Se_Sp_link_mean_SD <-  base$prior_Se_Sp_link_mean_SD[, 3:4, , , drop = FALSE]
        }

    }
    ##
    ## ---- Accuracy factors supplied by the bridge. NULL leaves the base factor in place.
    ## Ordinal factors describe the anchor profile; ordering and cross-loadings change the actual
    ## prior on reported accuracy, so the bridge also runs prior-only checks.
    refs_perfect <-  model_config %in% c("M3_perfect_CI", "M4_perfect_dep")
    ##
    ## ---- The alpha factors travel WITH the data (fn_attach_accuracy_priors), they are no longer
    ## read out of the global environment: a worker that never saw the bridge's ALPHA_PRESENT /
    ## ALPHA_ABSENT objects would otherwise have silently fitted flat alpha = 1. So
    ## prior_dirichlet_alpha is already correct at this point - in the all-ordinal layout, or
    ## sliced to the ordinal tests this model actually has by the binary-reference branch above.
    ##
    if (!isTRUE(x = base$accuracy_priors_attached)) {

        legacy_global_names <-  c( "ALPHA_PRESENT", "ALPHA_ABSENT", "ALPHA_FLOOR_MIN",
                                   "REF_ASD_Se_binary_prior", "REF_ASD_Sp_binary_prior",
                                   "REF_BPD_Se_binary_prior", "REF_BPD_Sp_binary_prior")
        ##
        legacy_globals_found <-  legacy_global_names[unlist(sapply( X = legacy_global_names,
                                                                    FUN = exists,
                                                                    envir = globalenv(),
                                                                    inherits = FALSE))]
        ##
        stop( sprintf( fmt = paste0( "fn_build_stan_data_real: the accuracy priors are not attached to 'base' (model %s).\n",
                                     "  They are NO LONGER read from the global environment. Attach them where\n",
                                     "  stan_data_base is built:\n\n",
                                     "    stan_data_base <- fn_attach_accuracy_priors(\n",
                                     "            stan_data               = stan_data_base,\n",
                                     "            alpha_present           = ALPHA_PRESENT,\n",
                                     "            alpha_absent            = ALPHA_ABSENT,\n",
                                     "            binary_reference_priors = list(\n",
                                     "                R_A = list(Se = REF_ASD_Se_binary_prior, Sp = REF_ASD_Sp_binary_prior),\n",
                                     "                R_B = list(Se = REF_BPD_Se_binary_prior, Sp = REF_BPD_Sp_binary_prior)),\n",
                                     "            alpha_floor_min         = ALPHA_FLOOR_MIN)\n\n%s"),
                       model_config,
                       if (length(x = legacy_globals_found) > 0L)
                           paste0( "  (these legacy globals are defined but are now IGNORED: ",
                                   paste( legacy_globals_found,
                                          collapse = ", "),
                                   ")\n  ")
                       else ""))

    }
    ##
    ## ---- M5: the references are BINARY, so their accuracy prior goes through the probit location:
##
    ##      Se = Phi(beta_own[present]),  Sp = Phi(-beta_own[absent]) - built by the bridge with
    ##      fn_probit_prior_from_target() from the SAME beliefs as the ordinal alpha above and
    ##      attached to the base (which is where the Sp sign flip happens), so the achieved nominal
    ##      distributions and the actual prior draws can be compared explicitly.
    ##
    ## THIS USED TO BE exists()-GATED ON GLOBALS, so whenever those objects were not in scope - the
    ## scalars deleted in an earlier edit, or simply never present in a parallel worker - the
    ## condition was just FALSE and M5 silently fell back to stan_data_base's flat N(0,1)
    ## (Se = Sp = 0.50 median), a coin-flip prior on a reference standard, unnoticed for several
    ## runs. A binary-reference model whose base carries no informative prior is now a hard error
    ## instead of a silent skip.
    ##
    if (refs_binary && !refs_perfect) {

        binary_reference_prior_mean <-  base$prior_binary_ref_beta_mean
        binary_reference_prior_sd <-  base$prior_binary_ref_beta_sd
        ##
        if (is.null(x = binary_reference_prior_mean) || is.null(x = binary_reference_prior_sd)) stop(
            sprintf( fmt = paste0( "fn_build_stan_data_real: model %s has binary, ESTIMATED references, but 'base' carries no ",
                                   "binary-reference accuracy prior - it would otherwise silently fall back to a flat N(0,1) ",
                                   "prior (Se = Sp = 0.50). Pass 'binary_reference_priors' to fn_attach_accuracy_priors() when ",
                                   "stan_data_base is built, from the same target beliefs used for the ordinal alpha."),
                     model_config))
        ##
        if (!identical( x = dim(x = binary_reference_prior_mean),
                              y = c(2L, 2L))) stop("identical( x = dim(x = binary_reference_prior_mean), y = c(2L, 2L)) is not TRUE")
        if (!identical( x = dim(x = binary_reference_prior_sd),
                              y = c(2L, 2L))) stop("identical( x = dim(x = binary_reference_prior_sd), y = c(2L, 2L)) is not TRUE")
        ##
        ## [own-status absent / present, reference test R_A / R_B] -> tests 1:2 of this model:
        stan_data_model$prior_beta_mean[, 1:2] <-  binary_reference_prior_mean
        stan_data_model$prior_beta_sd[, 1:2] <-  binary_reference_prior_sd
        ##
        if (!is.null(x = base$use_Se_Sp_prior) && base$use_Se_Sp_prior == 1L) {
            chosen_bin_tests <-  matrix( data = 0L,
                                         nrow = 2L,
                                         ncol = 2L)
            chosen_bin_tests[1L, ] <-  c(1L, 2L)
            chosen_bin_tests[2L, ] <-  c(1L, 2L)
            ##
            prior_Se_Sp_bin_link_mean_SD <-  array( data = 0.0,
                                                    dim = c(2L, 2L, 2L))
            prior_Se_Sp_bin_link_mean_SD[, 1L, ] <-  base$prior_Se_Sp_link_mean_SD[, 1L, 1L, ]
            prior_Se_Sp_bin_link_mean_SD[, 2L, ] <-  base$prior_Se_Sp_link_mean_SD[, 2L, 1L, ]
            ##
            stan_data_model$n_chosen_bin_max <-  2L
            stan_data_model$n_chosen_bin <-  c(2L, 2L)
            stan_data_model$chosen_bin_tests <-  chosen_bin_tests
            stan_data_model$prior_Se_Sp_bin_dirichlet_A <-  array( data = 1.0,
                                                                   dim = c(2L, 2L, 2L))
            stan_data_model$prior_Se_Sp_bin_beta <-  array( data = 1.0,
                                                            dim = c(2L, 2L, 2L))
            stan_data_model$prior_Se_Sp_bin_link_mean_SD <-  prior_Se_Sp_bin_link_mean_SD
        }

    }
    ##
    ## ---- Optional user floor; active alpha entries must be positive. Small alphas can be
    ## numerically demanding, but alpha < 1 is a valid prior choice, not an HMC prohibition.
    minimum_alpha_floor <-  if (is.null(x = base$alpha_floor_min)) 0.0 else base$alpha_floor_min
    ##
    for (test_index in seq_len(length.out = stan_data_model$n_ordinal_tests)) {
        active_alpha_entries <-  stan_data_model$prior_dirichlet_alpha[,
            seq_len(length.out = stan_data_model$n_cat_per_ord_test[test_index]),
            test_index
        ]
        ##
        if (any(!is.finite(x = active_alpha_entries)) || any(active_alpha_entries <= 0)) stop(
            "active alpha entries must be finite and positive."
        )
    }
    ##
    alpha_array <-  stan_data_model$prior_dirichlet_alpha
    ##
    below_floor_indices <-  which( x = alpha_array > 0 & alpha_array < minimum_alpha_floor - 1e-12,
                                   arr.ind = TRUE)
    ##
    if (nrow(x = below_floor_indices) > 0L) {

        own_status_labels <-  c("ABSENT", "PRESENT")[below_floor_indices[, 1]]
        ##
        test_labels_below_floor <-  c("R_A", "R_B", "Y_A", "Y_B")[(stan_data_model$n_binary_tests + below_floor_indices[, 3])]
        ##
        alpha_floor_message <-  paste( sprintf( fmt = "%s class of %s, category %d (score %d): alpha = %.3f",
                                                own_status_labels,
                                                test_labels_below_floor,
                                                below_floor_indices[, 2],
                                                below_floor_indices[, 2] - 1,
                                                alpha_array[below_floor_indices]),
                                       collapse = "\n    ")
        ##
        stop( sprintf( fmt = "prior_dirichlet_alpha has %d entries below ALPHA_FLOOR_MIN = %.2f (model %s):\n    %s\n  ",
                       nrow(x = below_floor_indices),
                       minimum_alpha_floor,
                       model_config,
                       alpha_floor_message),
              "Either raise alpha_floor in that fn_alpha_from_target() call, or lower ALPHA_FLOOR_MIN.")

    }
    ##
    ## ---- perfect references:
    ##
    stan_data_model$is_perfect_ref <-  switch( model_config,
                                               "M3_perfect_CI" = c(1L, 1L, 0L, 0L),
                                               "M4_perfect_dep" = c(1L, 1L, 0L, 0L),
                                               c(0L, 0L, 0L, 0L))
    ##
    ## ---- cross-loadings:
    ##
    stan_data_model$allow_cross_loading <-  switch( model_config,
                                                    "M7_crossload_A" = c(0L, 0L, 1L, 0L),
                                                    "M8_crossload_B" = c(0L, 0L, 0L, 1L),
                                                    "M9_crossload_screens" = c(0L, 0L, 1L, 1L),
                                                    "M10_crossload_all" = c(1L, 1L, 1L, 1L),
                                                    "M11_crossload_BPD_tests" = c(0L, 1L, 0L, 1L),
                                                    c(0L, 0L, 0L, 0L))
    ##
    ## ---- Asymmetric cross-loading prior and sparse covariate-by-other-condition terms are applied
    ## ---- PER MODEL CONFIG: M3-M6 (allow_cross_loading all 0) always get OFF values so delta_cross_cov_free
    ## ---- can never leak into a no-cross-loading model; cross-loading configs receive base$cross_loading_prior_attached
    ## ---- when attached:
    ##
    if (all(stan_data_model$allow_cross_loading == 0L) || is.null(x = base$cross_loading_prior_attached)) {
        stan_data_model$use_asymmetric_delta_cross_prior <-  0L
        stan_data_model$prior_delta_cross_mean_by_status <-  matrix( data = 0.0,
                                                                     nrow = 2L,
                                                                     ncol = n_tests)
        stan_data_model$prior_delta_cross_sd_by_status <-  matrix( data = 0.25,
                                                                   nrow = 2L,
                                                                   ncol = n_tests)
        stan_data_model$n_cross_cov <-  0L
        stan_data_model$cross_cov_own_status <-  array( data = integer(length = 0L),
                                                        dim = 0L)
        stan_data_model$cross_cov_test <-  array( data = integer(length = 0L),
                                                  dim = 0L)
        stan_data_model$cross_cov_col <-  array( data = integer(length = 0L),
                                                 dim = 0L)
        stan_data_model$prior_delta_cross_cov_mean <-  array( data = numeric(length = 0L),
                                                              dim = 0L)
        stan_data_model$prior_delta_cross_cov_sd <-  array( data = numeric(length = 0L),
                                                            dim = 0L)
    } else {
        cross_spec <-  base$cross_loading_prior_attached
        if (!all(is.finite(x = cross_spec$prior_delta_cross_mean_by_status))) stop("all(is.finite(x = cross_spec$prior_delta_cross_mean_by_status)) is not TRUE")
        if (!all(is.finite(x = cross_spec$prior_delta_cross_sd_by_status))) stop("all(is.finite(x = cross_spec$prior_delta_cross_sd_by_status)) is not TRUE")
        if (!all(cross_spec$prior_delta_cross_sd_by_status > 0)) stop("all(cross_spec$prior_delta_cross_sd_by_status > 0) is not TRUE")
        n_cross_cov_model <-  as.integer(x = cross_spec$n_cross_cov)
        if (n_cross_cov_model > 0L) {
            if (!all(stan_data_model$allow_cross_loading[cross_spec$cross_cov_test] == 1L)) stop("all(stan_data_model$allow_cross_loading[cross_spec$cross_cov_test] == 1L) is not TRUE")
            if (!all(cross_spec$cross_cov_col >= 1L)) stop("all(cross_spec$cross_cov_col >= 1L) is not TRUE")
            if (!all(cross_spec$cross_cov_col <= stan_data_model$n_covs_per_outcome[cross_spec$cross_cov_test])) stop("all(cross_spec$cross_cov_col <= stan_data_model$n_covs_per_outcome[cross_spec$cross_cov_test]) is not TRUE")
        }
        stan_data_model$use_asymmetric_delta_cross_prior <-  as.integer(x = cross_spec$use_asymmetric_delta_cross_prior)
        stan_data_model$prior_delta_cross_mean_by_status <-  cross_spec$prior_delta_cross_mean_by_status
        stan_data_model$prior_delta_cross_sd_by_status <-  cross_spec$prior_delta_cross_sd_by_status
        stan_data_model$n_cross_cov <-  n_cross_cov_model
        stan_data_model$cross_cov_own_status <-  array( data = as.integer(x = cross_spec$cross_cov_own_status),
                                                        dim = n_cross_cov_model)
        stan_data_model$cross_cov_test <-  array( data = as.integer(x = cross_spec$cross_cov_test),
                                                  dim = n_cross_cov_model)
        stan_data_model$cross_cov_col <-  array( data = as.integer(x = cross_spec$cross_cov_col),
                                                 dim = n_cross_cov_model)
        stan_data_model$prior_delta_cross_cov_mean <-  array( data = as.numeric(x = cross_spec$prior_delta_cross_cov_mean),
                                                              dim = n_cross_cov_model)
        stan_data_model$prior_delta_cross_cov_sd <-  array( data = as.numeric(x = cross_spec$prior_delta_cross_cov_sd),
                                                            dim = n_cross_cov_model)
    }
    ##
    ## ---- correlations: M3 none; M4 screen-screen only; M5-M10 all six
    ##
    free_correlation_pairs <-  switch( model_config,
                                       "M3_perfect_CI" = list(),
                                       "M4_perfect_dep" = list(c(4, 3)),
                                       list( c(2, 1),
                                             c(3, 1),
                                             c(4, 1),
                                             c(3, 2),
                                             c(4, 2),
                                             c(4, 3)))
    ##
    known_values_indicator <-  matrix( data = 0,
                                       nrow = n_tests,
                                       ncol = n_tests)
    ##
    for (row_index in 2:n_tests) for (column_index in 1:(row_index - 1)) known_values_indicator[row_index, column_index] <-  1
    ##
    for (correlation_pair in free_correlation_pairs) known_values_indicator[correlation_pair[1], correlation_pair[2]] <-  0
    ##
    stan_data_model$known_values_indicator_list <-  to3d( m = known_values_indicator,
                                                          k = n_class)
    stan_data_model$known_values_list <-  to3d( m = matrix( data = 0,
                                                            nrow = n_tests,
                                                            ncol = n_tests),
                                                k = n_class)
    ##
    stan_data_model

}
##
##
## -| --------- Priors on ordinal category probabilities, from beliefs at ONE clinical cutoff  --------------------------
##
## The cutoff belief fixes the TOTAL mass on either side. Shape is a separate belief: where scores
## fall WITHIN each side, and therefore how accuracy behaves at the other thresholds. Both matter.
##
## These are NOMINAL Dirichlet factors. Stan jointly restricts the absent / present distributions by
## stochastic ordering, so inspect fn_check_prior_accuracy() for the actual marginal priors as fitted.
## Concentration is a pseudo-count interpretation for a conjugate categorical model with known class
## labels; it is not an exact information ratio against the reference-positive count in this model.
##
fn_alpha_from_target <-  function( n_categories,
                                   default_cutoff,
                                   ##
                                   target_mean,
                                   target_interval = NULL,
                                   ##
                                   prior_n_pseudo_cases = NULL,
                                   ##
                                   shape_centre = NULL,
                                   shape_sd = NULL,
                                   ##
                                   shape_join = c("per_side", "smooth"),
                                   shape_kind = c("bell", "plateau"),
                                   ##
                                   latent_class = c("present", "absent"),
                                   ##
                                   alpha_floor = 1.0,
                                   floor_policy = c("error", "increase_concentration"),
                                   ##
                                   CI_level = 0.95,
                                   ##
                                   verbose = TRUE) {

    latent_class <-  match.arg(arg = latent_class)
    ##
    floor_policy <-  match.arg(arg = floor_policy)
    ##
    shape_join <-  match.arg(arg = shape_join)
    shape_kind <-  match.arg(arg = shape_kind)
    ##
    fn_is_finite_scalar <-  function(candidate_value)
        is.numeric(x = candidate_value) && length(x = candidate_value) == 1L && is.finite(x = candidate_value)
    ##
    if (!all(fn_is_finite_scalar(candidate_value = n_categories))) stop("fn_is_finite_scalar(candidate_value = n_categories) is not TRUE")
    if (!all(n_categories >= 2)) stop("n_categories >= 2 is not TRUE")
    if (!all(n_categories == round(x = n_categories))) stop("n_categories == round(x = n_categories) is not TRUE")
    if (!all(fn_is_finite_scalar(candidate_value = default_cutoff))) stop("fn_is_finite_scalar(candidate_value = default_cutoff) is not TRUE")
    if (!all(default_cutoff == round(x = default_cutoff))) stop("default_cutoff == round(x = default_cutoff) is not TRUE")
    if (!all(default_cutoff >= 2)) stop("default_cutoff >= 2 is not TRUE")
    if (!all(default_cutoff <= n_categories)) stop("default_cutoff <= n_categories is not TRUE")
    if (!all(fn_is_finite_scalar(candidate_value = target_mean))) stop("fn_is_finite_scalar(candidate_value = target_mean) is not TRUE")
    if (!all(target_mean > 0)) stop("target_mean > 0 is not TRUE")
    if (!all(target_mean < 1)) stop("target_mean < 1 is not TRUE")
    if (!all(fn_is_finite_scalar(candidate_value = alpha_floor))) stop("fn_is_finite_scalar(candidate_value = alpha_floor) is not TRUE")
    if (!all(alpha_floor > 0)) stop("alpha_floor > 0 is not TRUE")
    if (!all(fn_is_finite_scalar(candidate_value = CI_level))) stop("fn_is_finite_scalar(candidate_value = CI_level) is not TRUE")
    if (!all(CI_level > 0)) stop("CI_level > 0 is not TRUE")
    if (!all(CI_level < 1)) stop("CI_level < 1 is not TRUE")
    ##
    if (!is.null(x = shape_centre)) {
        if (!all(fn_is_finite_scalar(candidate_value = shape_centre))) stop("fn_is_finite_scalar(candidate_value = shape_centre) is not TRUE")
        if (!all(shape_centre >= 1)) stop("shape_centre >= 1 is not TRUE")
        if (!all(shape_centre <= n_categories)) stop("shape_centre <= n_categories is not TRUE")
    }
    ##
    ## ---- UNITS. shape_centre is a CATEGORY index, exactly like default_cutoff: category 1 is
    ## raw score 0, so shape_centre = 1 puts the mode at a raw score of 0 and shape_centre = 16 at
    ## a raw score of 15. The kernels below run over raw scores 0:(n_categories - 1), so convert
    ## ONCE here. (This used to be dropped straight into dnorm() over raw scores, i.e. it was
    ## silently a raw score while default_cutoff was a category - every centre landed one score
    ## above where it was put, which is why an absent class with centre 1 peaked at raw score 1.)
    ##
    shape_centre_raw <-  if (is.null(x = shape_centre)) NULL else shape_centre - 1
    ##
    if (shape_kind == "plateau" && shape_join != "smooth")
        stop("shape_kind = 'plateau' is only defined for shape_join = 'smooth'.")
    ##
    if (!is.null(x = shape_sd)) {
        if (!all(fn_is_finite_scalar(candidate_value = shape_sd))) stop("fn_is_finite_scalar(candidate_value = shape_sd) is not TRUE")
        if (!all(shape_sd > 0)) stop("shape_sd > 0 is not TRUE")
        ##
        if (is.null(x = shape_centre)) stop("shape_sd requires shape_centre; otherwise the shape is uniform.")
    }
    ##
    ## ---- shape_join = "smooth": ONE shape across all categories instead of one per side.
    ##
    ## "per_side" (the original, and still the default) shapes the below-cutoff and above-cutoff
    ## categories INDEPENDENTLY - each gets its own centre (clamped into that side) and its own SD
    ## (side length / 3) - and then rescales each side to its target mass. That hits the target
    ## Se/Sp exactly, but the two shapes are unrelated, so the alpha vector STEPS at the clinical
    ## cutoff; for an absent-class test it can even rise across the cutoff, which says a
    ## disease-free subject is MORE likely to score just above the threshold than just below it.
    ##
    ## "smooth" instead lays a single normal shape over every category at the requested centre and
    ## SOLVES for its width so that the implied mass split equals the target. The result is
    ## monotone away from the centre with no step, and still hits the target exactly - the price is
    ## that the width is no longer a free choice (it is what buys the target), and that a target
    ## far from what any single bump can produce is refused rather than forced.
    ##
    if (shape_join == "smooth") {

        if (is.null(x = shape_centre))
            stop("shape_join = 'smooth' requires shape_centre (a uniform shape has no step to remove).")
        ##
        if (!is.null(x = shape_sd))
            stop( "shape_join = 'smooth' SOLVES for the width, so shape_sd cannot also be supplied. ",
                  "Drop shape_sd, or use shape_join = 'per_side'.")

    }
    ##
    if (is.null(x = target_interval) == is.null(x = prior_n_pseudo_cases))
        stop("give exactly ONE of target_interval or prior_n_pseudo_cases.")
    ##
    tail_probabilities <-  c((1 - CI_level) / 2, 1 - (1 - CI_level) / 2)
    ##
    n_categories_above_cutoff <-  n_categories - default_cutoff + 1L
    n_categories_below_cutoff <-  default_cutoff - 1L
    ##
    if (!is.null(x = target_interval)) {

        if (!is.numeric(x = target_interval)) stop("is.numeric(x = target_interval) is not TRUE")
        if (!(length(x = target_interval) == 2L)) stop("length(x = target_interval) == 2L is not TRUE")
        if (!all(is.finite(x = target_interval))) stop("all(is.finite(x = target_interval)) is not TRUE")
        if (!all(target_interval[1] > 0)) stop("target_interval[1] > 0 is not TRUE")
        if (!all(target_interval[1] < target_mean)) stop("target_interval[1] < target_mean is not TRUE")
        if (!all(target_interval[2] > target_mean)) stop("target_interval[2] > target_mean is not TRUE")
        if (!all(target_interval[2] < 1)) stop("target_interval[2] < 1 is not TRUE")
        ##
        ## A fixed mean leaves ONE Beta parameter free. Match interval WIDTH, and print the
        ## achieved endpoints: an arbitrary mean and both endpoints cannot all be matched exactly.
        fn_interval_width_gap <-  function(log_concentration) {

            concentration <-  exp(x = log_concentration)
            ##
            diff(x = qbeta( p = tail_probabilities,
                            shape1 = concentration * target_mean,
                            shape2 = concentration * (1 - target_mean))) - diff(x = target_interval)

        }
        ##
        log_concentration_search_range <-  c(log(x = 1e-6), log(x = 1e12))
        ##
        if (fn_interval_width_gap(log_concentration = log_concentration_search_range[1]) * fn_interval_width_gap(
            log_concentration = log_concentration_search_range[2]
        ) > 0)
            stop("target interval width is outside the Beta search range for this mean.")
        ##
        concentration_requested <-  exp(x = uniroot( f = fn_interval_width_gap,
                                                     interval = log_concentration_search_range,
                                                     tol = 1e-10)$root)

    } else {
        if (!all(fn_is_finite_scalar(candidate_value = prior_n_pseudo_cases))) stop("fn_is_finite_scalar(candidate_value = prior_n_pseudo_cases) is not TRUE")
        if (!all(prior_n_pseudo_cases > 0)) stop("prior_n_pseudo_cases > 0 is not TRUE")
        ##
        concentration_requested <-  prior_n_pseudo_cases
    }
    ##
    prior_mass_above_cutoff <-  if (latent_class == "present") target_mean else 1 - target_mean
    ##
    concentration_needed_for_floor <-  alpha_floor * max( n_categories_above_cutoff / prior_mass_above_cutoff,
                                                          n_categories_below_cutoff / (1 - prior_mass_above_cutoff))
    ##
    if (concentration_requested < concentration_needed_for_floor * (1 - 1e-10) && floor_policy == "error")
        stop( sprintf( fmt = paste0( "alpha_floor %.4g needs concentration >= %.3f, but the belief requests %.3f. ",
                                     "Lower alpha_floor, or explicitly choose floor_policy = 'increase_concentration'."),
                       alpha_floor,
                       concentration_needed_for_floor,
                       concentration_requested))
    ##
    concentration_used <-  max( concentration_requested,
                                concentration_needed_for_floor)
    ##
    ## Each side is flattened independently ONLY when needed to respect the chosen floor.
    ## Evaluate the shape in log space so a centre far from a side does not underflow to uniform.
    fn_solve_one_side <-  function( raw_scores_this_side,
                                    total_mass_this_side) {

        if (is.null(x = shape_centre)) within_side_share <-  rep( x = 1 / length(x = raw_scores_this_side),
                                                                  times = length(x = raw_scores_this_side)) else {

            ## NULL retains the original within-side shape. An explicit shape_sd uses
            ## the supplied centre / SD in raw-score units, independently on each side.
            shape_sd_used <-  if (is.null(x = shape_sd)) max( length(x = raw_scores_this_side) / 3,
                                                              0.75) else shape_sd
            shape_centre_used <-  if (is.null(x = shape_sd)) {
                if (max(raw_scores_this_side) < default_cutoff - 1L) min(
                    shape_centre_raw,
                    max(raw_scores_this_side)
                ) else max( shape_centre_raw,
                            min(raw_scores_this_side))
            } else shape_centre_raw
            ##
            log_shape_density <-  dnorm( x = raw_scores_this_side,
                                         mean = shape_centre_used,
                                         sd = shape_sd_used,
                                         log = TRUE)
            ##
            if (!all(is.finite(x = log_shape_density))) stop("shape_centre / shape_sd is outside a numerically usable range.")
            ##
            within_side_share <-  exp(x = log_shape_density - max(log_shape_density))
            within_side_share <-  within_side_share / sum(within_side_share)

        }
        ##
        smallest_alpha_this_side <-  total_mass_this_side * min(within_side_share)
        ##
        uniform_alpha_this_side <-  total_mass_this_side / length(x = raw_scores_this_side)
        ##
        flattening_weight <-  if (smallest_alpha_this_side >= alpha_floor) 0 else if (uniform_alpha_this_side <= alpha_floor * (1 + 1e-10))
            1
        else(alpha_floor - smallest_alpha_this_side) / (uniform_alpha_this_side - smallest_alpha_this_side)
        ##
        list( alpha_vector = total_mass_this_side * ((1 - flattening_weight) * within_side_share + flattening_weight / length(
                  x = raw_scores_this_side
              )),
              flatten = flattening_weight)

    }
    ##
    shape_sd_solved <-  NULL
    ##
    if (shape_join == "smooth") {

        raw_scores_all <-  0:(n_categories - 1L)
        index_above_cutoff <-  default_cutoff:n_categories
        ##
        ## One shape over ALL categories, flattened (globally) only as far as the floor demands.
        ## The mass split is read off AFTER flattening, so the width is solved against the alpha
        ## vector actually returned rather than against the unflattened shape:
        fn_smooth_alpha <-  function(shape_sd_candidate) {

            ## "bell": one normal over every category.
            ## "plateau": the same normal on the side that should DECAY, held at its peak on the
            ## other side - present class rises to the centre then stays flat to the max score (a
            ## case scores at least around the centre; anywhere above is equally plausible); absent
            ## class is flat from raw score 0 up to the centre then decays. The symmetric bell says
            ## a true case is LESS likely to score the maximum than the centre, which for a
            ## reference test is usually the opposite of the belief.
            log_shape_density <-  if (shape_kind == "bell") {
                dnorm( x = raw_scores_all, mean = shape_centre_raw, sd = shape_sd_candidate, log = TRUE)
            } else if (latent_class == "present") {
                ifelse( raw_scores_all < shape_centre_raw,
                        dnorm( x = raw_scores_all,  mean = shape_centre_raw, sd = shape_sd_candidate, log = TRUE),
                        dnorm( x = shape_centre_raw, mean = shape_centre_raw, sd = shape_sd_candidate, log = TRUE))
            } else {
                ifelse( raw_scores_all > shape_centre_raw,
                        dnorm( x = raw_scores_all,  mean = shape_centre_raw, sd = shape_sd_candidate, log = TRUE),
                        dnorm( x = shape_centre_raw, mean = shape_centre_raw, sd = shape_sd_candidate, log = TRUE))
            }
            ##
            if (!all(is.finite(x = log_shape_density))) return(NULL)
            ##
            within_share <-  exp(x = log_shape_density - max(log_shape_density))
            within_share <-  within_share / sum(within_share)
            ##
            smallest_alpha <-  concentration_used * min(within_share)
            uniform_alpha <-  concentration_used / n_categories
            ##
            flattening_weight <-  if (smallest_alpha >= alpha_floor) 0 else if (uniform_alpha <= alpha_floor * (1 + 1e-10))
                1
            else(alpha_floor - smallest_alpha) / (uniform_alpha - smallest_alpha)
            ##
            alpha_candidate <-  concentration_used * ((1 - flattening_weight) * within_share +
                                                      flattening_weight / n_categories)
            ##
            list( alpha_vector = alpha_candidate,
                  flatten = flattening_weight,
                  mass_above = sum(alpha_candidate[index_above_cutoff]) / concentration_used)

        }
        ##
        fn_smooth_gap <-  function(log_shape_sd) {

            candidate <-  fn_smooth_alpha(shape_sd_candidate = exp(x = log_shape_sd))
            ##
            if (is.null(x = candidate)) return(NA_real_)
            ##
            candidate$mass_above - prior_mass_above_cutoff

        }
        ##
        log_shape_sd_grid <-  seq( from = log(x = 0.05),
                                   to = log(x = 10 * n_categories),
                                   length.out = 400L)
        ##
        gap_grid <-  unlist(sapply( X = log_shape_sd_grid,
                                    FUN = fn_smooth_gap))
        ##
        usable <-  which(is.finite(x = gap_grid))
        ##
        sign_change <-  if (length(x = usable) >= 2L)
            which(gap_grid[usable[-length(x = usable)]] * gap_grid[usable[-1]] <= 0)[1] else NA_integer_
        ##
        if (is.na(x = sign_change)) stop( sprintf( fmt = paste0(
                  "shape_join = 'smooth': no width reproduces %s = %.4f with centre category %.2f (raw score %.2f) over %d categories ",
                  "at alpha_floor %.4g (attainable mass above the cutoff spans [%.4f, %.4f]). Move shape_centre ",
                  "towards the cutoff, lower alpha_floor, raise the concentration, or use shape_join = 'per_side'."),
                  if (latent_class == "present") "Se" else "Sp",
                  target_mean,
                  shape_centre,
                  shape_centre_raw,
                  n_categories,
                  alpha_floor,
                  min(gap_grid[usable]) + prior_mass_above_cutoff,
                  max(gap_grid[usable]) + prior_mass_above_cutoff))
        ##
        shape_sd_solved <-  exp(x = uniroot( f = fn_smooth_gap,
                                             interval = c( log_shape_sd_grid[usable[sign_change]],
                                                           log_shape_sd_grid[usable[sign_change + 1]]),
                                             tol = 1e-12)$root)
        ##
        smooth_solution <-  fn_smooth_alpha(shape_sd_candidate = shape_sd_solved)
        ##
        alpha_vector <-  smooth_solution$alpha_vector
        ##
        ## reported per-side for the printout, but the flattening is global here:
        below_side <-  list(flatten = smooth_solution$flatten)
        above_side <-  list(flatten = smooth_solution$flatten)

    } else {

        below_side <-  fn_solve_one_side( raw_scores_this_side = 0:(n_categories_below_cutoff - 1L),
                                          total_mass_this_side = concentration_used * (1 - prior_mass_above_cutoff))
        ##
        above_side <-  fn_solve_one_side( raw_scores_this_side = n_categories_below_cutoff:(n_categories - 1L),
                                          total_mass_this_side = concentration_used * prior_mass_above_cutoff)
        ##
        alpha_vector <-  c(below_side$alpha_vector, above_side$alpha_vector)

    }
    alpha_mass_above_cutoff <-  sum(alpha_vector[default_cutoff:n_categories])
    alpha_mass_below_cutoff <-  sum(alpha_vector[seq_len(length.out = n_categories_below_cutoff)])
    alpha_reported_side <-  if (latent_class == "present") alpha_mass_above_cutoff else alpha_mass_below_cutoff
    alpha_complement_side <-  if (latent_class == "present") alpha_mass_below_cutoff else alpha_mass_above_cutoff
    ##
    achieved_interval <-  qbeta( p = tail_probabilities,
                                 shape1 = alpha_reported_side,
                                 shape2 = alpha_complement_side)
    ##
    quantity_label <-  if (latent_class == "present") "Se" else "Sp"
    ##
    if (verbose) {

        cat( sprintf( fmt = "\nfn_alpha_from_target: %s (%s class), %d categories, raw-score cutoff >= %d\n",
                      quantity_label,
                      latent_class,
                      n_categories,
                      default_cutoff - 1L))
        message( (sprintf( fmt = "  nominal %s ~ Beta(%.3f, %.3f): mean %.3f, %.0f%% [%.3f, %.3f], concentration %.3f\n",
                           quantity_label,
                           alpha_reported_side,
                           alpha_complement_side,
                           alpha_reported_side / (alpha_reported_side + alpha_complement_side),
                           100 * CI_level,
                           achieved_interval[1],
                           achieved_interval[2],
                           concentration_used)))
        ##
        if (!is.null(x = target_interval)) cat( sprintf( fmt =
                            "  requested interval [%.3f, %.3f]; width matched before any floor adjustment\n",
                                                         target_interval[1],
                                                         target_interval[2]))
        ##
        cat( sprintf( fmt = "  shape: %s; flattening %.1f%% below / %.1f%% above; min alpha %.4g\n",
                      if (shape_join == "smooth") sprintf( fmt = "centre category %.2f = raw score %.2f, SINGLE smooth %s, solved sd %.3f",
                                                          shape_centre,
                                                          shape_centre_raw,
                                                          shape_kind,
                                                          shape_sd_solved) else
                      if (is.null(x = shape_centre)) "uniform within each side" else if (is.null(x = shape_sd))
                         sprintf( fmt = "centre %.2f, original within-side SDs",
                                  shape_centre) else sprintf( fmt = "centre %.2f, sd %.2f",
                                                              shape_centre,
                                                              shape_sd),
                      100 * below_side$flatten,
                      100 * above_side$flatten,
                      min(alpha_vector)))
        ##
        if (concentration_used > concentration_requested * 1.001)
            cat( sprintf( fmt = "  EXPLICIT floor adjustment: concentration %.3f -> %.3f; prior strengthened.\n",
                          concentration_requested,
                          concentration_used))
        ##
        cat("  actual Stan prior also includes stochastic ordering; inspect the prior-only report.\n")

    }
    ##
    list( alpha_vector = alpha_vector,
          achieved_mean = alpha_reported_side / (alpha_reported_side + alpha_complement_side),
          achieved_interval = achieved_interval,
          n_pseudo_used = concentration_used,
          n_pseudo_requested = concentration_requested,
          target_mean = target_mean,
          target_interval = target_interval,
          CI_level = CI_level,
          shape_centre = shape_centre,
          shape_sd = if (shape_join == "smooth") shape_sd_solved else shape_sd,
          shape_join = shape_join,
          shape_kind = shape_kind,
          flatten_weight_below = below_side$flatten,
          flatten_weight_above = above_side$flatten,
          default_cutoff = default_cutoff,
          latent_class = latent_class)

}
##
fn_plot_alpha <-  function( alpha_vector,
                            default_cutoff = NULL,
                            latent_class = NULL,
                            label = "",
                            width = 40) {

    CI_level_used <-  0.95
    ##
    if (is.list(x = alpha_vector)) {

        alpha_prior <-  alpha_vector
        ##
        if (is.null(x = default_cutoff)) default_cutoff <-  alpha_prior$default_cutoff
        if (is.null(x = latent_class)) latent_class <-  alpha_prior$latent_class
        if (!is.null(x = alpha_prior$CI_level)) CI_level_used <-  alpha_prior$CI_level
        ##
        alpha_vector <-  alpha_prior$alpha_vector
        ##
        if (is.null(x = alpha_vector)) stop("The alpha-prior list must contain $alpha_vector; rebuild it with fn_alpha_from_target().")

    }
    ##
    if (is.null(x = default_cutoff) || is.null(x = latent_class)) stop("give default_cutoff and latent_class.")
    ##
    latent_class <-  match.arg( arg = latent_class,
                                choices = c("present", "absent"))
    ##
    n_categories <-  length(x = alpha_vector)
    ##
    category_prior_mean_probability <-  alpha_vector / sum(alpha_vector)
    ##
    cat(sprintf( fmt = "\n  %s [%s class], concentration %.3f, min alpha %.4g\n",
                 label,
                 latent_class,
                 sum(alpha_vector),
                 min(alpha_vector)))
    ##
    for (category_index in seq_len(length.out = n_categories)) {
        cat( sprintf( fmt = "  score %3d  alpha %9.4f  prior mean p %.5f  %s%s\n",
                      category_index - 1L,
                      alpha_vector[category_index],
                      category_prior_mean_probability[category_index],
                      strrep( x = "#",
                              times = max( 1,
                                           round( x = width * category_prior_mean_probability[category_index] / max(
                                                 category_prior_mean_probability
                                             )))),
                      if (category_index == default_cutoff) "  <- cutoff" else ""))
    }
    ##
    alpha_mass_above_cutoff <-  sum(alpha_vector[default_cutoff:n_categories])
    alpha_mass_below_cutoff <-  sum(alpha_vector[seq_len(length.out = default_cutoff - 1L)])
    alpha_reported_side <-  if (latent_class == "present") alpha_mass_above_cutoff else alpha_mass_below_cutoff
    alpha_complement_side <-  if (latent_class == "present") alpha_mass_below_cutoff else alpha_mass_above_cutoff
    ##
    achieved_interval <-  qbeta( p = c((1 - CI_level_used) / 2, (1 + CI_level_used) / 2),
                                 shape1 = alpha_reported_side,
                                 shape2 = alpha_complement_side)
    ##
    cat( sprintf( fmt = "  nominal %s ~ Beta(%.3f, %.3f): mean %.3f, %.0f%% [%.3f, %.3f]\n",
                  if (latent_class == "present") "Se" else "Sp",
                  alpha_reported_side,
                  alpha_complement_side,
                  alpha_reported_side / (alpha_reported_side + alpha_complement_side),
                  100 * CI_level_used,
                  achieved_interval[1],
                  achieved_interval[2]))
    cat("  prior-only Stan draws show the effect of ordering and the other model constraints.\n")
    ##
    value_not_printed <- NULL

}
##
## -| --------- M5's probit-normal factor: the MEAN is exact before Stan's pair-ordering constraint  ----------------------
##
## Z ~ N(mu, sd^2) implies E[Phi(Z)] = Phi(mu / sqrt(1 + sd^2)). The earlier qnorm(mean)
## fixed the MEDIAN. Here mu depends on sd; choose sd by matching the two interval endpoints as
## closely as possible while preserving the requested mean. Binary and ordinal prior families can
## still have different shapes, and both are affected by the model's ordering constraints.
##
fn_probit_prior_from_target <-  function( target_mean,
                                          target_interval,
                                          CI_level = 0.95,
                                          verbose = TRUE) {

    if (!(length(x = target_mean) == 1L)) stop("length(x = target_mean) == 1L is not TRUE")
    if (!all(is.finite(x = target_mean))) stop("is.finite(x = target_mean) is not TRUE")
    if (!all(target_mean > 0)) stop("target_mean > 0 is not TRUE")
    if (!all(target_mean < 1)) stop("target_mean < 1 is not TRUE")
    if (!(length(x = target_interval) == 2L)) stop("length(x = target_interval) == 2L is not TRUE")
    if (!all(is.finite(x = target_interval))) stop("all(is.finite(x = target_interval)) is not TRUE")
    if (!all(target_interval[1] > 0)) stop("target_interval[1] > 0 is not TRUE")
    if (!all(target_interval[1] < target_mean)) stop("target_interval[1] < target_mean is not TRUE")
    if (!all(target_interval[2] > target_mean)) stop("target_interval[2] > target_mean is not TRUE")
    if (!all(target_interval[2] < 1)) stop("target_interval[2] < 1 is not TRUE")
    if (!(length(x = CI_level) == 1L)) stop("length(x = CI_level) == 1L is not TRUE")
    if (!all(is.finite(x = CI_level))) stop("is.finite(x = CI_level) is not TRUE")
    if (!all(CI_level > 0)) stop("CI_level > 0 is not TRUE")
    if (!all(CI_level < 1)) stop("CI_level < 1 is not TRUE")
    ##
    standard_normal_quantiles <-  qnorm(p = c((1 - CI_level) / 2, (1 + CI_level) / 2))
    ##
    probit_of_target_mean <-  qnorm(p = target_mean)
    ##
    fn_interval_squared_loss <-  function(log_prior_sd_candidate) {

        prior_sd_candidate <-  exp(x = log_prior_sd_candidate)
        prior_mean_candidate <-  probit_of_target_mean * sqrt(x = 1 + prior_sd_candidate^2)
        ##
        sum((pnorm(q = prior_mean_candidate + standard_normal_quantiles * prior_sd_candidate) - target_interval)^2)

    }
    ##
    log_prior_sd_grid <-  seq( from = -12,
                               to = log(x = 100),
                               length.out = 201)
    ##
    best_grid_index <-  which.min(x = unlist(sapply( X = log_prior_sd_grid,
                                                     FUN = fn_interval_squared_loss)))
    ##
    optimised <-  optimize( f = fn_interval_squared_loss,
                            interval = log_prior_sd_grid[c( max( 1L,
                                                                 best_grid_index - 1L),
                                                            min( length(x = log_prior_sd_grid),
                                                                 best_grid_index + 1L))],
                            tol = 1e-10)
    ##
    prior_sd <-  exp(x = optimised$minimum)
    prior_mean <-  probit_of_target_mean * sqrt(x = 1 + prior_sd^2)
    ##
    achieved_mean <-  pnorm(q = prior_mean / sqrt(x = 1 + prior_sd^2))
    achieved_interval <-  pnorm(q = prior_mean + standard_normal_quantiles * prior_sd)
    ##
    if (verbose) cat( sprintf( fmt = paste0( "  probit-normal factor: mean %.3f, median %.3f; %.0f%% interval ",
                                             "[%.3f, %.3f] requested -> [%.3f, %.3f] achieved (mu %.3f, sd %.3f)\n"),
                               achieved_mean,
                               pnorm(q = prior_mean),
                               100 * CI_level,
                               target_interval[1],
                               target_interval[2],
                               achieved_interval[1],
                               achieved_interval[2],
                               prior_mean,
                               prior_sd))
    ##
    list( prior_mean = prior_mean,
          prior_sd = prior_sd,
          achieved_mean = achieved_mean,
          achieved_interval = achieved_interval,
          target_mean = target_mean,
          target_interval = target_interval)

}
##
fn_print_alpha <-  function( stan_data_local,
                             label = "") {

    test_display_names <-  c("R_A ADOS", "R_B SCID-BPD", "Y_A AQ-20", "Y_B BPDscr")
    ##
    cutoff_category <-  c(11L, 6L, 11L, 6L)
    ##
    cat(sprintf( fmt = "\n  ---- NOMINAL accuracy factors, %s (before joint ordering) ----\n",
                 label))
    ##
    for (test_index_global in 1:4) {
        if (test_index_global <= stan_data_local$n_binary_tests) {
            if (stan_data_local$is_perfect_ref[test_index_global] == 1L) cat(
                sprintf( fmt = "  %-13s binary, PERFECT (pinned)\n",
                         test_display_names[test_index_global])
            ) else {
                for (own_status_index in 1:2) {

                    probit_location <-  stan_data_local$prior_beta_mean[own_status_index, test_index_global] * if (own_status_index == 1L)
                        -1 else 1
                    probit_scale <-  stan_data_local$prior_beta_sd[own_status_index, test_index_global]
                    ##
                    achieved_interval <-  pnorm(q = probit_location + qnorm(p = c(.025, .975)) * probit_scale)
                    ##
                    cat( sprintf( fmt = "  %-13s %s: nominal mean %.3f, median %.3f, 95%% [%.3f, %.3f]\n",
                                  test_display_names[test_index_global],
                                  if (own_status_index == 1L) "Sp" else "Se",
                                  pnorm(q = probit_location / sqrt(x = 1 + probit_scale^2)),
                                  pnorm(q = probit_location),
                                  achieved_interval[1],
                                  achieved_interval[2]))

                }
            }
        } else {
            ordinal_test_index <-  test_index_global - stan_data_local$n_binary_tests
            ##
            for (own_status_index in 1:2) {
                cutoff_thr <-  cutoff_category[test_index_global] - 1L
                direct_match_idx <-  if (!is.null(x = stan_data_local$use_Se_Sp_prior) &&
                                         stan_data_local$use_Se_Sp_prior == 1L &&
                                         stan_data_local$Se_Sp_prior_type == 4L &&
                                         stan_data_local$n_chosen[own_status_index, ordinal_test_index] > 0L) {
                    m_chosen <-  stan_data_local$n_chosen[own_status_index, ordinal_test_index]
                    which(x = stan_data_local$chosen_cutoffs[own_status_index, ordinal_test_index, seq_len(length.out = m_chosen)] == cutoff_thr)
                } else integer(length = 0L)
                ##
                if (length(x = direct_match_idx) == 1L) {
                    link_mu <-  stan_data_local$prior_Se_Sp_link_mean_SD[own_status_index, ordinal_test_index, direct_match_idx, 1L]
                    link_sd <-  stan_data_local$prior_Se_Sp_link_mean_SD[own_status_index, ordinal_test_index, direct_match_idx, 2L]
                    achieved_interval <-  pnorm(q = link_mu + qnorm(p = c(.025, .975)) * link_sd)
                    cat( sprintf( fmt = "  %-13s %s (direct probit-normal at cutoff %d, flat Dirichlet(1)): nominal mean %.3f, median %.3f, 95%% [%.3f, %.3f]\n",
                                  test_display_names[test_index_global],
                                  if (own_status_index == 1L) "Sp" else "Se",
                                  cutoff_thr,
                                  pnorm(q = link_mu / sqrt(x = 1.0 + link_sd^2)),
                                  pnorm(q = link_mu),
                                  achieved_interval[1],
                                  achieved_interval[2]))
                } else {
                    fn_plot_alpha( alpha_vector = stan_data_local$prior_dirichlet_alpha[
                                own_status_index,
                                seq_len(length.out = stan_data_local$n_cat_per_ord_test[ordinal_test_index]),
                                ordinal_test_index
                            ],
                                   default_cutoff = cutoff_category[test_index_global],
                                   latent_class = c("absent", "present")[own_status_index],
                                   label = test_display_names[test_index_global])
                }
            }
        }
    }
    ##
    value_not_printed <- NULL

}


##
## -| --------- 4a. Post-fit reporting, shared by the parallel and serial paths  -----------------------------------
##
## ONE function so the two paths cannot drift apart. An earlier version had the gate and the headline
## duplicated in both, and the parallel path quietly reported less than the serial one.
##
##
## -| --------- Se/Sp across a WINDOW of thresholds around each test's own clinical cutoff  -----------------------------
##
## Se_ord / Sp_ord are already computed at EVERY threshold in GQ (that is the point of an ordinal DTA
## model - the full ROC curve, not one point on it), so this needs no new Stan: it reads the already-
## fitted summary and prints a window of raw-score thresholds either side of the clinical cut, for all
## four tests. A test that is BINARY in this model's view (M3/M4/M5's references) has no other
## thresholds to show - the ordinal information was discarded when it was dichotomised - so those
## print their single Se_bin/Sp_bin value with a note explaining why there is no window.
##
## `window_half_width` is in RAW SCORE units either side of the clinical cut (e.g. ADOS cut 10,
## half-width 3 -> thresholds 7,8,9,10,11,12,13). Padding entries (-1.0, for a test with fewer
## thresholds than n_thr_max_gq) and thresholds outside a test's actual range are skipped silently.
##
fn_report_se_sp_near_clinical_cutoffs <-  function( stan_data_local,
                                                    summary_table,
                                                    window_half_width_raw_score = 3) {

    test_display_names <-  c("R_A ADOS", "R_B SCID-BPD", "Y_A AQ-20", "Y_B BPDscr")
    ##
    clinical_threshold_raw_score <-  c(10L, 5L, 10L, 5L)  ## raw-score clinical cut, global test order
    ##
    n_binary_tests_this_view <-  stan_data_local$n_binary_tests
    ##
    is_perfect_reference <-  stan_data_local$is_perfect_ref
    ##
    fn_get_variable_row <-  function(variable_name) summary_table[summary_table$variable == variable_name,]
    ##
    cat(sprintf( fmt = "\n  ---- Se / Sp near each test's clinical cutoff (+/- %d raw-score points) ----\n",
                 window_half_width_raw_score))
    ##
    for (test_index_global in 1:4) {

        threshold_clinical <-  clinical_threshold_raw_score[test_index_global]
        threshold_window_lower <-  max( 1L,
                                        threshold_clinical - window_half_width_raw_score)
        threshold_window_upper <-  threshold_clinical + window_half_width_raw_score
        ##
        if (test_index_global <= n_binary_tests_this_view) {
            ## binary view: no window exists - the raw ordinal score was discarded at build time
            if (is_perfect_reference[test_index_global] == 1L) {
                cat( sprintf( fmt = "  %-13s PERFECT (pinned) - Se = Sp = 1 by construction, no window applicable\n",
                              test_display_names[test_index_global]))
            } else {

                sensitivity_row <-  fn_get_variable_row(variable_name = sprintf(
                    fmt = "Se_bin[%d]",
                    test_index_global
                ))
                ##
                specificity_row <-  fn_get_variable_row(variable_name = sprintf(
                    fmt = "Sp_bin[%d]",
                    test_index_global
                ))
                ##
                cat( sprintf( fmt =
                                 "  %-13s binary view: Se %.3f [%.3f, %.3f]   Sp %.3f [%.3f, %.3f]   (dichotomised at the cut - no window; the ordinal score is not in this model's data)\n",
                              test_display_names[test_index_global],
                              sensitivity_row$median,
                              sensitivity_row$`2.5%`,
                              sensitivity_row$`97.5%`,
                              specificity_row$median,
                              specificity_row$`2.5%`,
                              specificity_row$`97.5%`))

            }
            ##
            next
        }
        ##
        ordinal_test_index <-  test_index_global - n_binary_tests_this_view
        ##
        n_thresholds_this_test <-  stan_data_local$n_thr_per_ord_test[ordinal_test_index]
        ##
        threshold_window_upper <-  min( threshold_window_upper,
                                        n_thresholds_this_test)
        ##
        cat(sprintf( fmt = "  %-13s (clinical cut: score >= %d)\n",
                     test_display_names[test_index_global],
                     threshold_clinical))
        ##
        for (threshold_index in threshold_window_lower:threshold_window_upper) {

            sensitivity_row <-  fn_get_variable_row(variable_name = sprintf(
                fmt = "Se_ord[%d,%d]",
                ordinal_test_index,
                threshold_index
            ))
            ##
            specificity_row <-  fn_get_variable_row(variable_name = sprintf(
                fmt = "Sp_ord[%d,%d]",
                ordinal_test_index,
                threshold_index
            ))
            ##
            if (nrow(x = sensitivity_row) == 0L || sensitivity_row$median < -0.5) next  ## -1.0 sentinel = padding beyond this test's range
            ##
            cat( sprintf( fmt = "     score >= %2d%s  Se %.3f [%.3f, %.3f]   Sp %.3f [%.3f, %.3f]\n",
                          threshold_index,
                          if (threshold_index == threshold_clinical) "  <-" else "    ",
                          sensitivity_row$median,
                          sensitivity_row$`2.5%`,
                          sensitivity_row$`97.5%`,
                          specificity_row$median,
                          specificity_row$`2.5%`,
                          specificity_row$`97.5%`))

        }

    }
    ##
    value_not_printed <- NULL

}
##
## -| --------- TRUE co-occurrence vs DIAGNOSED co-occurrence  --------------------------------------------------------
##
## Pr(B|A) / Pr(A|B) as fitted are TRUE-status quantities: they use the LATENT class, i.e. whether the
## person actually has the condition, whatever any test said. That is not the same question as "if
## someone is DIAGNOSED with one, how likely are they to be diagnosed with the other" - the latter runs
## entirely through the REFERENCE TESTS' own clinical thresholds, so it inherits their imperfect
## accuracy and whatever residual correlation the references still share once class is conditioned on
## (Omega[c,1,2]). The two coincide only if the references are perfect (M3/M4) - printed as a check.
##
## Gracefully skips fits/summaries from before this GQ block existed (older saved .RDS files) rather
## than erroring - they simply lack these five variables.
##
fn_report_diagnosed_vs_true_cooccurrence <-  function(sm) {

    required_variables <-  c("Pr_diagnosed_B_given_diagnosed_A_overall", "Pr_diagnosed_A_given_diagnosed_B_overall", "p_refA_pos_overall",
                             "p_refB_pos_overall", "p_ref_both_pos_overall")
    ##
    if (!all(required_variables %in% sm$variable)) {
        cat("\n  ---- diagnosed vs true co-occurrence: not available (this fit predates the GQ block) ----\n")
        ##
        return(value_not_printed <- NULL)
    }
    ##
    fn_get_variable_row <-  function(variable_name) sm[sm$variable == variable_name,]
    ##
    Pr_B_given_A_overall <-  fn_get_variable_row(variable_name = "Pr_B_given_A_overall")
    Pr_A_given_B_overall <-  fn_get_variable_row(variable_name = "Pr_A_given_B_overall")
    Pr_diagnosed_B_given_diagnosed_A_overall <-  fn_get_variable_row(variable_name = "Pr_diagnosed_B_given_diagnosed_A_overall")
    Pr_diagnosed_A_given_diagnosed_B_overall <-  fn_get_variable_row(variable_name = "Pr_diagnosed_A_given_diagnosed_B_overall")
    ##
    cat("\n  ---- co-occurrence: MODEL LATENT status vs REFERENCE-THRESHOLD POSITIVITY ----\n")
    cat( sprintf( fmt = "  Pr(latent BPD | latent autism)      [latent]      %.3f [%.3f, %.3f]\n",
                  Pr_B_given_A_overall$median,
                  Pr_B_given_A_overall$`2.5%`,
                  Pr_B_given_A_overall$`97.5%`))
    cat( sprintf( fmt = "  Pr(BPD reference + | autism reference +) [reference +]  %.3f [%.3f, %.3f]\n",
                  Pr_diagnosed_B_given_diagnosed_A_overall$median,
                  Pr_diagnosed_B_given_diagnosed_A_overall$`2.5%`,
                  Pr_diagnosed_B_given_diagnosed_A_overall$`97.5%`))
    cat( sprintf( fmt = "  Pr(latent autism | latent BPD)         [latent]      %.3f [%.3f, %.3f]\n",
                  Pr_A_given_B_overall$median,
                  Pr_A_given_B_overall$`2.5%`,
                  Pr_A_given_B_overall$`97.5%`))
    cat( sprintf( fmt = "  Pr(autism reference + | BPD reference +) [reference +]  %.3f [%.3f, %.3f]\n",
                  Pr_diagnosed_A_given_diagnosed_B_overall$median,
                  Pr_diagnosed_A_given_diagnosed_B_overall$`2.5%`,
                  Pr_diagnosed_A_given_diagnosed_B_overall$`97.5%`))
    cat( sprintf( fmt = "  P(ADOS+) %.4f   P(SCID-BPD+) %.4f   P(both refs +) %.6f\n",
                  fn_get_variable_row(variable_name = "p_refA_pos_overall")$median,
                  fn_get_variable_row(variable_name = "p_refB_pos_overall")$median,
                  fn_get_variable_row(variable_name = "p_ref_both_pos_overall")$median))
    ##
    if (abs(x = Pr_diagnosed_B_given_diagnosed_A_overall$median - Pr_B_given_A_overall$median) < 0.01 && abs(
        x = Pr_diagnosed_A_given_diagnosed_B_overall$median - Pr_A_given_B_overall$median
    ) < 0.01)
        cat("  (diagnosed ~= true - consistent with perfect or near-perfect references in this model)\n")
    ##
    value_not_printed <- NULL

}
##
fn_report_screen_fit <-  function( fit,
                                   stan_data,
                                   label = "",
                                   output_file = NULL) {

    screen_variable_names <-  c("screen_count_expected", "screen_count_rep", "screen_present_mass", "screen_positive_present",
                                "screen_positive_absent")
    ##
    posterior_draws_matrix <-  as.matrix(x = fit$draws( variables = screen_variable_names,
                                                        format = "matrix"))
    ##
    fn_get_screen_draws <-  function( variable_name,
                                      screen_index,
                                      group_index)
        posterior_draws_matrix[, sprintf( fmt = "%s[%d,%d]",
                                          variable_name,
                                          screen_index,
                                          group_index)]
    ##
    rows <-  list()
    ##
    for (test_index in 3:4) for (group_index in seq_len(length.out = stan_data$n_pops)) {

        observed_row_indices <-  which(x = stan_data$pop == group_index & stan_data$y[, test_index] >= 0)
        ##
        n_observed <-  length(x = observed_row_indices)
        ##
        if (!n_observed) next
        ##
        threshold_index <-  min( c(10, 5)[test_index - 2],
                                 stan_data$n_thr_per_ord_test[test_index - stan_data$n_binary_tests])
        ##
        n_positive_observed <-  sum(stan_data$y[observed_row_indices, test_index] > threshold_index)
        ##
        present_mass_draws <-  fn_get_screen_draws( variable_name = "screen_present_mass",
                                                    screen_index = test_index - 2,
                                                    group_index = group_index)
        ##
        interval <-  quantile( x = fn_get_screen_draws( variable_name = "screen_count_rep",
                                                        screen_index = test_index - 2,
                                                        group_index = group_index),
                               probs = c(.025, .975),
                               type = 1)
        ##
        rows[[length(x = rows) + 1L]] <-  data.frame( test = c("AQ", "BPDscreen")[test_index - 2],
                                                      threshold = threshold_index,
                                                      pop = group_index,
                                                      n_observed = n_observed,
                                                      n_positive = n_positive_observed,
                                                      observed_pct = 100 * n_positive_observed / n_observed,
                                                      predicted_pct = 100 * mean(
                    x = fn_get_screen_draws( variable_name = "screen_count_expected",
                                             screen_index = test_index - 2,
                                             group_index = group_index)
                ) / n_observed,
                                                      count_pred_lo = interval[1],
                                                      count_pred_hi = interval[2],
                                                      outside_count_interval =
                    n_positive_observed < interval[1] || n_positive_observed > interval[2],
                                                      prevalence_mean = mean(x = present_mass_draws / n_observed),
                                                      Se_mean = mean( x = fn_get_screen_draws(
                            variable_name = "screen_positive_present",
                            screen_index = test_index - 2,
                            group_index = group_index
                        ) /
                            present_mass_draws),
                                                      FPR_mean = mean(
                    x = fn_get_screen_draws( variable_name = "screen_positive_absent",
                                             screen_index = test_index - 2,
                                             group_index = group_index) / (n_observed -
                        present_mass_draws)
                ))

    }
    ##
    result <-  do.call( what = rbind,
                        args = rows)
    ##
    cat( "\nObserved-row posterior predictive screen check:",
         label,
         "\n")
    print( x = result,
           row.names = FALSE,
           digits = 4)
    cat("Intervals use one replicated sum of heterogeneous Bernoulli trials per posterior draw; Monte Carlo uncertainty applies.\n")
    ##
    if (!is.null(x = output_file)) write.csv( x = result,
                                              file = output_file,
                                              row.names = FALSE)
    ##
    value_not_printed <- result

}
##
fn_report_fit <-  function( model_i,
                            summary_table,
                            diagnostics = NULL,
                            wall_time_minutes = NA_real_,
                            fit_object = NULL,
                            stan_data_local = NULL) {

    cat(sprintf( fmt = "\n\n================================  %s  ================================\n",
                 model_i))
    ##
    if (!is.null(x = diagnostics)) print(x = diagnostics)
    ##
    convergence_gate <-  fn_fit_gate( summary_table = summary_table,
                                      stan_data_local = stan_data_local,
                                      diagnostics = diagnostics,
                                      max_r_hat_threshold = max_rhat_thr,
                                      min_effective_sample_size_threshold = min_ESS_thr)
    ##
    max_r_hat <-  convergence_gate[["max_r_hat"]]
    ##
    min_effective_sample_size <-  convergence_gate[["min_effective_sample_size"]]
    ##
    cat( sprintf( fmt = "  %.1f min   max rhat %.3f   min clinical ESS %.0f   divergences %.0f\n",
                  wall_time_minutes,
                  max_r_hat,
                  min_effective_sample_size,
                  convergence_gate[["n_divergent"]]))
    ##
    if (convergence_gate[["gate_passed"]] != 1) {

        cat("  *** CONVERGENCE GATE FAILED - retained for diagnosis, excluded from application / LOO / DGM results.\n")
        ##
        rows <- attr(convergence_gate, "clinical_rows")
        worst_diagnostics <- summary_table[rows, c("variable", "rhat", "n_eff", "n_eff_tail", "n_eff_sd")]
        ##
        print( x = utils::head( x = as.data.frame(x = worst_diagnostics[order(-worst_diagnostics$rhat),]),
                                n = 8),
               row.names = FALSE)

    }
    ##
    ## ---- the Omega-diagonal check. Caught the Pinkney D[2] bug and costs nothing, so it stays.
    ##
    for (class_index in 1:n_class) for (test_index in 1:n_tests) {
        omega_diagonal_median <-  summary_table$median[summary_table$variable == sprintf(
                    fmt = "Omega[%d,%d,%d]",
                    class_index,
                    test_index,
                    test_index
                )]
        ##
        if (length(x = omega_diagonal_median) == 1L) { if (!all(abs(x = omega_diagonal_median - 1.0) < 1e-6)) stop("abs(x = omega_diagonal_median - 1.0) < 1e-6 is not TRUE") }
    }
    ##
    fn_get_variable_row <-  function(variable_name) summary_table[summary_table$variable == variable_name,]
    ##
    cat( sprintf( fmt = "  prev_A %.4f [%.4f, %.4f]   prev_B %.4f [%.4f, %.4f]   pi_11 %.5f [%.5f, %.5f]   Pr(B|A) %.3f   Pr(A|B) %.3f\n",
                  fn_get_variable_row(variable_name = "prev_A_overall")$median,
                  fn_get_variable_row(variable_name = "prev_A_overall")$`2.5%`,
                  fn_get_variable_row(variable_name = "prev_A_overall")$`97.5%`,
                  fn_get_variable_row(variable_name = "prev_B_overall")$median,
                  fn_get_variable_row(variable_name = "prev_B_overall")$`2.5%`,
                  fn_get_variable_row(variable_name = "prev_B_overall")$`97.5%`,
                  fn_get_variable_row(variable_name = "pi_11_overall")$median,
                  fn_get_variable_row(variable_name = "pi_11_overall")$`2.5%`,
                  fn_get_variable_row(variable_name = "pi_11_overall")$`97.5%`,
                  fn_get_variable_row(variable_name = "Pr_B_given_A_overall")$median,
                  fn_get_variable_row(variable_name = "Pr_A_given_B_overall")$median))
    ##
    ## ---- the DIAGNOSTIC headline: at the clinical cutoffs, does a positive BPD screen make autism
    ## more or less likely in someone already positive on the AQ?
    ##
    grid_index_A <-  match( x = 10L,
                            table = GRID_THR_A)
    grid_index_B <-  match( x = 5L,
                            table = GRID_THR_B)
    ##
    if (!is.na(x = grid_index_A) && !is.na(x = grid_index_B) && any(grepl(
        pattern = "^ppv_A_given_Bneg",
        x = summary_table$variable
    ))) {

        fn_get_grid_variable_row <-  function(variable_name)
            fn_get_variable_row(variable_name = sprintf( fmt = "%s[%d,%d]",
                                                         variable_name,
                                                         grid_index_A,
                                                         grid_index_B))
        ##
        cat("  at AQ >= 10 and borderline >= 5 criteria:\n")
        cat( sprintf( fmt = "    P(autism | AQ+, BPDscreen-) %.3f [%.3f, %.3f]\n",
                      fn_get_grid_variable_row(variable_name = "ppv_A_given_Bneg")$median,
                      fn_get_grid_variable_row(variable_name = "ppv_A_given_Bneg")$`2.5%`,
                      fn_get_grid_variable_row(variable_name = "ppv_A_given_Bneg")$`97.5%`))
        cat( sprintf( fmt = "    P(autism | AQ+, BPDscreen+) %.3f [%.3f, %.3f]   ratio %.2f\n",
                      fn_get_grid_variable_row(variable_name = "ppv_A_given_Bpos")$median,
                      fn_get_grid_variable_row(variable_name = "ppv_A_given_Bpos")$`2.5%`,
                      fn_get_grid_variable_row(variable_name = "ppv_A_given_Bpos")$`97.5%`,
                      fn_get_grid_variable_row(variable_name = "ppv_A_ratio_B")$median))
        cat( sprintf( fmt = "    P(both | both screens +)    %.3f [%.3f, %.3f]\n",
                      fn_get_grid_variable_row(variable_name = "ppv_both_given_bothpos")$median,
                      fn_get_grid_variable_row(variable_name = "ppv_both_given_bothpos")$`2.5%`,
                      fn_get_grid_variable_row(variable_name = "ppv_both_given_bothpos")$`97.5%`))

    }
    ##
    expected_class_count_rows <-  summary_table[grepl( pattern = "^expected_class_count",
                                                       x = summary_table$variable),]
    ##
    if (nrow(x = expected_class_count_rows) == 4L && !is.null(x = stan_data_local) && stan_data_local$n_loo_draws > 0L) {
        cat( sprintf( fmt = "  expected counts (00, 10, 01, 11): %.0f  %.0f  %.0f  %.0f   (references found 3 in the 11 cell)\n",
                      expected_class_count_rows$median[1],
                      expected_class_count_rows$median[2],
                      expected_class_count_rows$median[3],
                      expected_class_count_rows$median[4]))
    }
    ##
    ## ---- the two new reports: Se/Sp windows (needs stan_data, since it decides binary vs ordinal
    ## per test in THIS model's view) and diagnosed-vs-true co-occurrence (works from sm alone).
    ##
    if (!is.null(x = stan_data_local)) fn_report_se_sp_near_clinical_cutoffs(
        stan_data_local = stan_data_local,
        summary_table = summary_table
    )
    ##
    fn_report_diagnosed_vs_true_cooccurrence(sm = summary_table)
    ##
    if (!is.null(x = fit_object) && !is.null(x = stan_data_local)) {
        fn_report_screen_fit( fit = fit_object,
                              stan_data = stan_data_local,
                              label = model_i,
                              output_file = if (exists(x = "RUN_DIR")) file.path(
                    RUN_DIR,
                    paste0( model_i,
                            "_screen_check.csv")
                ) else NULL)
    }
    ##
    value_not_printed <- convergence_gate

}
##


##
## -| --------- 4a-ii. GENERIC parallel runner for a list of Stan jobs  -------------------------------------------
##
## The same PSOCK / foreach machinery Section 4b uses, factored out so the prior-sensitivity and
## prior-predictive work can run concurrently too. A "job" is a named list:
##
##      list(label, stan_data, init, n_sampling, n_warmup, max_treedepth, adapt_delta, output_dir)
##
## and the worker returns the requested summary plus the CSV paths, exactly as in 4b: a CmdStanModel
## cannot be exported to a worker (it wraps a compiled executable) and a CmdStanMCMC cannot be
## returned from one (it is a handle on files), so the parent compiles once and each worker
## re-attaches using the current source path and cached executable with threading options.
##
## The returned summaries keep the three ESS measures. Only clinical rows enter the minimum.
##
fn_run_stan_jobs_parallel <-  function( jobs,
                                        n_workers = length(x = jobs),
                                        chains_per_worker = NULL,
                                        summary_vars = MAIN_VARS,
                                        other_vars = NULL,
                                        keep_csv = TRUE) {

    library(package = foreach)
    library(package = doParallel)
    library(package = parallel)
    ##
    n_jobs <-  length(x = jobs)
    ##
    if (is.null(x = chains_per_worker)) chains_per_worker <-  fn_chains_for_parallel(n_models = n_workers)
    ##
    cat( sprintf( fmt = "\n==== PARALLEL: %d jobs, %d at a time x %d chains x %d threads = %d of %d cores ====\n",
                  n_jobs,
                  n_workers,
                  chains_per_worker,
                  THREADS_PER_CHAIN,
                  n_workers * chains_per_worker * THREADS_PER_CHAIN,
                  N_CORES))
    ##
    for (job_item in jobs) if (!is.null(x = job_item$output_dir)) dir.create(
        path = job_item$output_dir,
        recursive = TRUE,
        showWarnings = FALSE
    )
    ##
    EXE_FILE <-  mod$exe_file()
    ##
    if (!all(file.exists(EXE_FILE))) stop("file.exists(EXE_FILE) is not TRUE")
    ##
    worker_export_environment <-  list2env(list())
    ##
    worker_export_environment$fn_stan_input <-  fn_stan_input
    if (!exists("fn_get_locked_APMS_middle_bands", mode = "function")) {

        source("R_locked_APMS_middle_bands.R", local = TRUE)

    }
    worker_export_environment$fn_get_locked_APMS_middle_bands <- fn_get_locked_APMS_middle_bands
    worker_export_environment$fn_fit_gate <- fn_fit_gate
    worker_export_environment$jobs <-  jobs
    worker_export_environment$EXE_FILE <-  EXE_FILE
    worker_export_environment$STAN_FILE <-  normalizePath( path = mod$stan_file(),
                                                           mustWork = TRUE)
    worker_export_environment$summary_vars <-  summary_vars
    worker_export_environment$other_vars <-  other_vars
    worker_export_environment$chains_per_worker <-  chains_per_worker
    worker_export_environment$THREADS_PER_CHAIN <-  THREADS_PER_CHAIN
    worker_export_environment$SEED <-  SEED
    worker_export_environment$keep_csv <-  keep_csv
    worker_export_environment$USE_REDUCE_SUM <-  USE_REDUCE_SUM
    ##
    worker_cluster <-  makeCluster( spec = min( n_workers,
                                                n_jobs),
                                    type = "PSOCK",
                                    outfile = "")
    ##
    registerDoParallel(cl = worker_cluster)
    ##
    clusterExport( cl = worker_cluster,
                   varlist = ls(envir = worker_export_environment),
                   envir = worker_export_environment)
    ##
    parallel_results <-  foreach( job_index = seq_len(length.out = n_jobs),
                                  .errorhandling = "pass") %dopar% {
        tryCatch( expr = {
            require(package = cmdstanr)
            ##
            cmdstanr::set_cmdstan_path()
            ##
            job <-  jobs[[job_index]]
            ##
            ## The parent already compiled this file. The cached source-file path also
            ## records lowercase stan_threads in CmdStanR 0.8.0; exe_file alone does not.
            if (!file.exists(STAN_FILE) || !file.exists(EXE_FILE) ||
                file.mtime(EXE_FILE) < file.mtime(STAN_FILE))
                stop("Stan source / executable changed; recompile in the parent before launching workers.")
            ##
            worker_cmdstan_model <-  cmdstanr::cmdstan_model( stan_file = STAN_FILE,
                                                              exe_file = EXE_FILE,
                                                              cpp_options = list(stan_threads = TRUE),
                                                              force_recompile = FALSE)
            ##
            if (!all(normalizePath(path = worker_cmdstan_model$exe_file()) == normalizePath(path = EXE_FILE))) stop("normalizePath(path = worker_cmdstan_model$exe_file()) == normalizePath(path = EXE_FILE) is not TRUE")
            if (!isTRUE(x = worker_cmdstan_model$cpp_options()$stan_threads)) stop("isTRUE(x = worker_cmdstan_model$cpp_options()$stan_threads) is not TRUE")
            ##
            start_time <-  Sys.time()
            ##
            fit <-  worker_cmdstan_model$sample( data = fn_stan_input(stan_data = job$stan_data),
                                                 output_dir = job$output_dir,
                                                 ##
                                                 seed = SEED,
                                                 init = job$init,
                                                 refresh = 25,
                                                 ##
                                                 chains = chains_per_worker,
                                                 parallel_chains = chains_per_worker,
                                                 threads_per_chain = THREADS_PER_CHAIN,
                                                 ##
                                                 iter_warmup = job$n_warmup,
                                                 iter_sampling = job$n_sampling,
                                                 ##
                                                 max_treedepth = job$max_treedepth,
                                                 adapt_delta = job$adapt_delta)
            ##
            elapsed_minutes <-  as.numeric(x = difftime( time1 = Sys.time(),
                                                         time2 = start_time,
                                                         units = "mins"))
            ##
            variables <- unique(c(summary_vars, other_vars))
            if (!length(variables)) stop("No quantities selected for the fit.")
            draws <- fit$draws(variables = variables,
                                format = "array")
            parameters <- dimnames(draws)[[3L]]
            stopifnot(length(parameters) == dim(draws)[3L], !anyDuplicated(parameters))
            summary_table <- NicoStan::generate_summary_tibble(
                    n_threads = dim(draws)[2L],
                    trace = aperm(unclass(draws), c(3L, 1L, 2L)),
                    param_names = parameters,
                    n_to_compute = length(parameters),
                    compute_nested_rhat = FALSE,
                    n_chains = dim(draws)[2L],
                    n_superchains = dim(draws)[2L])
            rm(draws)
            summary_table$variable <- summary_table$parameter
            summary_table$median <- summary_table[["50%"]]
            summary_table$rhat <- summary_table$Rhat
            ##
            diagnostics <-  fit$diagnostic_summary()
            clinical_gate <- fn_fit_gate(summary_table = summary_table,
                                         stan_data_local = job$stan_data,
                                         diagnostics = diagnostics,
                                         n_sampling_per_chain = job$n_sampling)
            rows <- attr(clinical_gate, "clinical_rows")
            summary_table[-rows, c("n_eff", "n_eff_tail", "n_eff_sd", "Rhat", "rhat")] <- NA_real_
            ##
            cat( sprintf( fmt = "  [worker %2d] %-34s %5.1f min   max rhat %.3f   min ess %.0f   div %d\n",
                          job_index,
                          job$label,
                          elapsed_minutes,
                          clinical_gate[["max_r_hat"]],
                          clinical_gate[["min_effective_sample_size"]],
                          sum(diagnostics$num_divergent)))
            ##
            list( label = job$label,
                  status = "completed",
                  summary = summary_table,
                  wall_time = elapsed_minutes,
                  stan_data = job$stan_data,
                  diagnostics = diagnostics,
                  csv_files = if (keep_csv) fit$output_files() else NULL)
        },
                  error = function(error_condition) {

            cat(sprintf( fmt = "\n  [worker %2d] ERROR (%s): %s\n",
                         job_index,
                         jobs[[job_index]]$label,
                         error_condition$message))
            ##
            list( label = jobs[[job_index]]$label,
                  status = "error",
                  error = error_condition$message)

        })
    }
    ##
    stopCluster(cl = worker_cluster)
    ##
    gc( reset = TRUE,
        full = TRUE)
    ##
    names(x = parallel_results) <-  unlist(sapply( X = jobs,
                                                   FUN = function(job_item) job_item$label))
    ##
    parallel_results

}
##
##
## -| --------- 4a-i. The data list for one model, honouring `subset`  ---------------------------------------------
##
## ONE builder so the parallel and serial paths cannot disagree about what they are fitting. An earlier
## version had the parallel job list call fn_build_stan_data_real(stan_data_base, ...) directly, which
## ignored `subset` while still writing "subset_TRUE" into the .RDS filename - full-N fits in files
## labelled as subsets.
##
fn_stan_data_for_model <-  function( model_i,
                                     use_subset) {

    if (use_subset) {

        ##
        ## PROPORTIONAL (stratified) subset: approximates group shares, verification rates and
        ## AQ bands, subject to integer rounding. Rare reference observations can be omitted.
        ## oversample_verified > 1 changes the sampling distribution; use these subsets only
        ## for computational checks, not application prevalence or accuracy estimates.
        ##
        stan_data_subset <-  fn_subset_stan_data( stan_data = stan_data_base,
                                                  n_total = N_subset,
                                                  seed = SEED,
                                                  oversample_verified = 1.0)
        ##
        N_chunks <-  fn_num_chunks_stan( N = stan_data_subset$N,
                                         n_tests = n_tests,
                                         stan_factor = 1)
        ##
        stan_data_subset$chunk_size <-  fn_chunk_size_from_chunks( N = stan_data_subset$N,
                                                                 num_chunks = N_chunks)
        stan_data_subset$n_loo_draws <-  0L  ## no LOO on the smoke test
        ##
        fn_build_stan_data_real( base = stan_data_subset,
                                 model_config = model_i)

    } else {
        fn_build_stan_data_real( base = stan_data_base,
                                 model_config = model_i)
    }

}
##
##


## -| ------------------ R function to simulate a single dataset for 4-class (joint 2-condition) LC-MVOP  -------------------
##
## Adapted from R_fn_simulate_mixed_binary_ordinal_LC_MVOP_data() (2-class, single condition).
## Same naming conventions and the same return-list shape, so downstream code should mostly carry over.
##
## WHAT IS DIFFERENT FROM THE 2-CLASS VERSION
## ------------------------------------------
##  1. FOUR LATENT CLASSES, as a 2x2 factorial over two conditions A and B:
##        class 1 = (D_A = 0, D_B = 0)
##        class 2 = (D_A = 1, D_B = 0)
##        class 3 = (D_A = 0, D_B = 1)
##        class 4 = (D_A = 1, D_B = 1)
##     Set by the two marginal prevalences plus Pr(D_B = 1 | D_A = 1), NOT by four free
##     probabilities, so that the association can be dialled without moving the marginals. The
##     three dials are then all readable straight off published co-morbidity estimates, and
##     pi_11 = prev_A * Pr(B|A) with no quadratic anywhere. An odds ratio is NOT a diagnostic-
##     accuracy quantity and is not used as a dial; it is returned as a derived summary only.
##
##  2. FOUR TESTS, ALL ORDINAL IN THE DGM, in this fixed column order:
##        t = 1 : R_A  ordinal reference for condition A   (ADOS-4 total, 0-24; APMS comrsitot2)
##        t = 2 : R_B  ordinal reference for condition B   (BPD criteria count, 0-9; APMS St2BDSc)
##        t = 3 : Y_A  ordinal screen for condition A      (AQ-20, 0-20; APMS DVTotal)
##        t = 4 : Y_B  ordinal screen for condition B      (15-item borderline screen, 0-15)
##     test_condition = c(1, 2, 1, 2).
##     The references are generated ORDINAL because that is what the real data has; the BINARY
##     references that models M3 / M4 / M5 need are made downstream by dichotomising at
##     ref_thr_cat (category >= ref_thr_cat is positive), exactly as com10pl = (comrsitot2 >= 10)
##     and St2BD = (St2BDSc >= 5). One dataset, several views of it. When the Stan model is given
##     the binary versions they go in columns 1-2 with n_binary_tests = 2; when given the ordinal
##     versions, n_binary_tests = 0 and n_ordinal_tests = 4, same column order.
##
##     NO COLLAPSING ANYWHERE: category = raw score + 1. Sparse or empty categories are fine, since
##     the induced-Dirichlet prior is on the category probabilities - an unobserved category takes
##     its probability from the prior and the cutpoints stay ordered. Collapsing would discard
##     thresholds, which is the opposite of what an ordinal DTA model is for: Se and Sp are wanted
##     at EVERY threshold, giving the full ROC curve rather than a handful of points on it.
##
##  3. beta[c, t] IS A MATRIX, as in the 2-class DGM and the Stan model, built as:
##        beta[c, t] = beta_own[s_own(c,t), t] + delta_cross[s_own(c,t), t] * D_other(c, t)
##     where beta_own is 2 x n_tests (own-condition absent / present) with beta_own[2,t] >= beta_own[1,t],
##     and delta_cross is 2 x n_tests: the CROSS-LOADING, which may differ by own-status (BPD may raise
##     the AQ by a different amount in autistic and non-autistic people). This is the fully saturated
##     4 x T beta. For the (all-ordinal) tests here beta_own is 0 - the own-status location is in the
##     cutpoints - so only delta_cross enters beta.
##
##  4. TWO DGM ARMS, set by delta_cross_true (see the runner): "no_cross" (all zero; M6 is the true
##     model) and "cross" (0.55 on the AQ, both own-statuses; M8 is the true model). Same seeds and
##     everything else. Under "cross", M1-M6 omit a real effect and the prediction is that it is
##     absorbed into the screen-screen correlation first and pi_11 second. Under "no_cross", the
##     M6 -> M8 comparison is the price of estimating a cross-loading that is not there.
##
##  5. CUTPOINTS INDEXED BY THE TEST'S OWN-CONDITION STATUS: C_{t,k}^{[d_{c(t)}]}. Two sets per
##     ordinal test - one for subjects without the test's target condition, one for those with it.
##     A test for autism uses the set chosen by the subject's autism status; a test for BPD by their
##     BPD status. The cutpoints do NOT vary with the other condition, so the cross-loading has
##     nowhere to go except delta_cross. This is the direct generalisation of the 2-class DGM
##     (cutpoints by disease status). C_true is therefore a list of TWO lists of four vectors:
##     C_true[[s]][[t]], s = 1 (absent) / 2 (present).
##
##  6. TWO-PHASE VERIFICATION. Returns a verification mask: the two references are observed only
##     for a selected subsample, with selection probability increasing in the maximum of the two
##     standardised screen scores and a floor so screen-negatives are still sampled. This matches
##     APMS 2007 and is the condition under which the conditional-independence assumption actually
##     bites (with complete verification and perfect references pi_11 is just a sample proportion
##     and models 2 and 3 coincide). Set verification = "complete" for the contrast arm.
##
## RETURNS: y_list, X_list, pop_list, d_ind_list, ver_list, ... , DGM_info -- as before, with
## DGM_info gaining class_D, true_pi (the four cells), true_pi_11, true_OR, delta_* and the
## verification parameters.
##


## -| --------- Helper: category probabilities implied by a cutpoint vector at latent mean 0  ---------------------------------
##
## This is EXACTLY the simplex the model's induced-Dirichlet prior is placed on
## (Stan: cumul_prob = Phi(C_t); ord_prob = cumul_probs_to_ord_probs(cumul_prob)).
## Defined here as well as in the runner so that this file is self-contained.
##
#' fn_ord_probs_from_cutpoints
#' @export
fn_ord_probs_from_cutpoints <-  function(C) {

    cumulative_probabilities <-  pnorm(q = C)
    ##
    c(cumulative_probabilities[1], diff(x = cumulative_probabilities), 1.0 - cumulative_probabilities[length(x = cumulative_probabilities)])

}

##
## -| --------- Helper: the four class probabilities  -----------------------------------------------------------------------
##
## PREFERRED ENTRY POINT: fn_four_class_probs_cond(), parameterised by the two marginal
## prevalences and the CONDITIONAL Pr(D_B = 1 | D_A = 1).
##
## Rationale: an odds ratio is not a diagnostic-accuracy quantity and does not belong in the
## dials of this DGM. What is needed is some parameterisation of the association between the two
## DISEASES (not between tests, and not between a test and a disease) - a thing that simply does
## not arise in single-condition DTA, because there is only one latent. Of the available
## parameterisations, the conditional prevalence is the one the co-morbidity literature actually
## reports, so all three dials can be read straight off published estimates:
##
##     prev_A     Pr(autism)                    e.g. general-population estimate
##     prev_B     Pr(BPD)                       e.g. general-population estimate
##     Pr_B_g_A   Pr(BPD | autism)              e.g. May et al 2021, pooled 4%
##
## and then pi_11 = prev_A * Pr_B_g_A, with no quadratic anywhere. The odds ratio is still
## RETURNED, as a derived summary, because pi_11 and the association can move in opposite
## directions under misspecification and it is useful to see which kind of failure occurred.
##
## fn_four_class_probs() below is kept for the OR parameterisation.
##
#' fn_four_class_probs_cond
#' @export
fn_four_class_probs_cond <-  function( prev_A,
                                       prev_B,
                                       Pr_B_given_A) {

    prevalence_A <-  prev_A
    prevalence_B <-  prev_B
    ##
    if (!all(prevalence_A > 0)) stop("prevalence_A > 0 is not TRUE")
    if (!all(prevalence_A < 1)) stop("prevalence_A < 1 is not TRUE")
    if (!all(prevalence_B > 0)) stop("prevalence_B > 0 is not TRUE")
    if (!all(prevalence_B < 1)) stop("prevalence_B < 1 is not TRUE")
    if (!all(Pr_B_given_A > 0)) stop("Pr_B_given_A > 0 is not TRUE")
    if (!all(Pr_B_given_A < 1)) stop("Pr_B_given_A < 1 is not TRUE")
    ##
    p11 <-  prevalence_A * Pr_B_given_A
    ##
    p10 <-  prevalence_A - p11
    ##
    p01 <-  prevalence_B - p11
    ##
    p00 <-  1.0 - prevalence_A - prevalence_B + p11
    ##
    if (p01 <= 0) stop( "fn_four_class_probs_cond: Pr(B|A) too large for the given prev_B ",
                        "(implies Pr(D_A=0, D_B=1) <= 0). Lower Pr_B_given_A or raise prev_B.")
    ##
    if (!all(p00 > 0)) stop("p00 > 0 is not TRUE")
    if (!all(p10 > 0)) stop("p10 > 0 is not TRUE")
    ##
    class_probabilities <-  c(p00, p10, p01, p11)
    ##
    names(x = class_probabilities) <-  c("pi_00", "pi_10", "pi_01", "pi_11")
    ##
    if (!all(abs(x = sum(class_probabilities) - 1.0) < 1e-10)) stop("abs(x = sum(class_probabilities) - 1.0) < 1e-10 is not TRUE")
    ##
    return(class_probabilities)

}

#' fn_four_class_probs
#' @export
fn_four_class_probs <-  function( prev_A,
                                  prev_B,
                                  OR) {

    prevalence_A <-  prev_A
    prevalence_B <-  prev_B
    ##
    if (!all(prevalence_A > 0)) stop("prevalence_A > 0 is not TRUE")
    if (!all(prevalence_A < 1)) stop("prevalence_A < 1 is not TRUE")
    if (!all(prevalence_B > 0)) stop("prevalence_B > 0 is not TRUE")
    if (!all(prevalence_B < 1)) stop("prevalence_B < 1 is not TRUE")
    if (!all(OR > 0)) stop("OR > 0 is not TRUE")
    ##
    if (abs(x = OR - 1.0) < 1e-8) {
        p11 <-  prevalence_A * prevalence_B
    } else {

        odds_ratio_minus_one <-  OR - 1.0
        ##
        quadratic_term <-  1.0 + odds_ratio_minus_one * (prevalence_A + prevalence_B)
        ##
        discriminant <-  quadratic_term^2 - 4.0 * OR * odds_ratio_minus_one * prevalence_A * prevalence_B
        ##
        if (!all(discriminant >= 0)) stop("discriminant >= 0 is not TRUE")
        ##
        p11 <-  (quadratic_term - sqrt(x = discriminant)) / (2.0 * odds_ratio_minus_one)

    }
    ##
    p10 <-  prevalence_A - p11
    ##
    p01 <-  prevalence_B - p11
    ##
    p00 <-  1.0 - prevalence_A - prevalence_B + p11
    ##
    class_probabilities <-  c(p00, p10, p01, p11)  ## class order: 00, 10, 01, 11
    ##
    if (!all(class_probabilities > 0)) stop("all(class_probabilities > 0) is not TRUE")
    if (!all(abs(x = sum(class_probabilities) - 1.0) < 1e-10)) stop("abs(x = sum(class_probabilities) - 1.0) < 1e-10 is not TRUE")
    ##
    names(x = class_probabilities) <-  c("pi_00", "pi_10", "pi_01", "pi_11")
    ##
    return(class_probabilities)

}


#' fn_logit_normal_from_interval
#'
#' Turns a stated central interval for a probability into the logit-normal that reproduces it.
#' Used for the population Pr(B | A) belief under use_cond_prior = 1.
#' @export
fn_logit_normal_from_interval <-  function( target_interval,
                                            CI_level = 0.95) {

    if (!is.numeric(x = target_interval)) stop("is.numeric(x = target_interval) is not TRUE")
    if (!(length(x = target_interval) == 2L)) stop("length(x = target_interval) == 2L is not TRUE")
    if (!all(is.finite(x = target_interval))) stop("all(is.finite(x = target_interval)) is not TRUE")
    if (!all(target_interval[1] > 0)) stop("target_interval[1] > 0 is not TRUE")
    if (!all(target_interval[2] < 1)) stop("target_interval[2] < 1 is not TRUE")
    if (!all(target_interval[1] < target_interval[2])) stop("target_interval[1] < target_interval[2] is not TRUE")
    if (!is.numeric(x = CI_level)) stop("is.numeric(x = CI_level) is not TRUE")
    if (!(length(x = CI_level) == 1L)) stop("length(x = CI_level) == 1L is not TRUE")
    if (!all(CI_level > 0)) stop("CI_level > 0 is not TRUE")
    if (!all(CI_level < 1)) stop("CI_level < 1 is not TRUE")
    ##
    z_multiplier <-  qnorm(p = 0.5 + CI_level / 2.0)
    ##
    logit_lower <-  qlogis(p = target_interval[1])
    logit_upper <-  qlogis(p = target_interval[2])
    logit_mean <-  0.5 * (logit_lower + logit_upper)
    logit_sd <-  (logit_upper - logit_lower) / (2.0 * z_multiplier)
    ##
    result <-  list( logit_mean = logit_mean,
                     logit_sd = logit_sd,
                     median = plogis(q = logit_mean),
                     achieved_interval = plogis(q = logit_mean + c(-1, 1) * z_multiplier * logit_sd),
                     CI_level = CI_level)
    ##
    return(result)

}

##
## -| --------- Helper: stable Plackett p11, matching plackett_p11() in the Stan files  --------------------------------------
##
## The rationalised root 2c / (S + sqrt(D)). Algebraically identical to the (term - sqrt(disc)) / 2k
## form in fn_four_class_probs(), but without the cancellation that form suffers within about 1e-6 of
## independence. Vectorised, and used only by the prior check below; fn_four_class_probs() is
## untouched.
##
fn_plackett_p11_stable <-  function( prev_A,
                                     prev_B,
                                     odds_ratio) {

    a_coefficient <-  odds_ratio - 1.0
    ##
    minus_b <-  1.0 + (prev_A + prev_B) * a_coefficient
    ##
    c_coefficient <-  odds_ratio * prev_A * prev_B
    ##
    discriminant <-  pmax( minus_b * minus_b - 4.0 * a_coefficient * c_coefficient,
                           0.0)
    ##
    return(2.0 * c_coefficient / (minus_b + sqrt(x = discriminant)))

}

##
## -| --------- Helper: induced prior on the prevalence / association block  -----------------------------------------------

#' fn_prior_check_cond_prevalence
#'
#' Simulates the prevalence / association block of the Stan model from its own prior settings and
#' prints the induced population quantities. Covers both use_cond_prior routes. This is NOT a
#' prior-only MCMC run: the cutpoint, ordering and accuracy priors are not represented here, so
#' the numbers below are the prevalence block in isolation.
#' @export
fn_prior_check_cond_prevalence_legacy <-  function( stan_data,
                                                    n_prior_draws = 100000L,
                                                    CI_level = 0.95,
                                                    seed = 1L,
                                                    verbose = TRUE) {

    if (!isTRUE(x = stan_data$use_OR_prior == 1L)) {
        if (verbose) cat("\nprevalence prior check skipped: use_OR_prior = 0 (Dirichlet route).\n")
        ##
        return(value_not_printed <- NULL)
    }
    ##
    set.seed(seed = seed)
    ##
    n_pops <-  stan_data$n_pops
    ##
    pop_weight <-  stan_data$pop_weight / sum(stan_data$pop_weight)
    ##
    use_conditional <-  isTRUE(x = stan_data$use_cond_prior == 1L)
    ##
    quantile_probs <-  c((1 - CI_level) / 2, 0.5, 1 - (1 - CI_level) / 2)
    ##
    mu_logit_A_draw <-  rnorm( n = n_prior_draws,
                               mean = stan_data$prior_mu_logit_A_mean,
                               sd = stan_data$prior_mu_logit_A_sd)
    mu_logit_B_draw <-  rnorm( n = n_prior_draws,
                               mean = stan_data$prior_mu_logit_B_mean,
                               sd = stan_data$prior_mu_logit_B_sd)
    ##
    sigma_logit_A_draw <-  abs(x = rnorm( n = n_prior_draws,
                                          mean = 0.0,
                                          sd = stan_data$prior_sigma_logit_sd))
    sigma_logit_B_draw <-  abs(x = rnorm( n = n_prior_draws,
                                          mean = 0.0,
                                          sd = stan_data$prior_sigma_logit_sd))
    ##
    z_logit_A_draw <-  matrix( data = rnorm(n = n_prior_draws * n_pops),
                               nrow = n_prior_draws,
                               ncol = n_pops)
    z_logit_B_draw <-  matrix( data = rnorm(n = n_prior_draws * n_pops),
                               nrow = n_prior_draws,
                               ncol = n_pops)
    ##
    linear_predictor_A <-  mu_logit_A_draw + sigma_logit_A_draw * z_logit_A_draw
    linear_predictor_B <-  mu_logit_B_draw + sigma_logit_B_draw * z_logit_B_draw
    ##
    prev_A_by_group <-  plogis(q = linear_predictor_A)
    ##
    weighted_prev_A <-  as.vector(x = prev_A_by_group %*% pop_weight)
    ##
    if (use_conditional) {

        ## Draw the population Pr(B | A) from its stated logit-normal, then recover the shared
        ## conditional log odds ratio it implies. Q is strictly increasing in that parameter, so
        ## a vectorised bisection is exact to machine precision within this bracket.
        Pr_B_given_A_draw <-  plogis(q = rnorm( n = n_prior_draws,
                                                mean = stan_data$prior_logit_Q_mean,
                                                sd = stan_data$prior_logit_Q_sd))
        ##
        fn_Q_of_log_OR <-  function(log_OR_vector) {

            q_by_group <-  plogis(q = linear_predictor_B + log_OR_vector)
            ##
            as.vector(x = (prev_A_by_group * q_by_group) %*% pop_weight) / weighted_prev_A

        }
        ##
        log_OR_lower <-  rep( x = -60.0,
                              times = n_prior_draws)
        log_OR_upper <-  rep( x = 60.0,
                              times = n_prior_draws)
        ##
        for (bisection_step in 1:60) {

            log_OR_middle <-  0.5 * (log_OR_lower + log_OR_upper)
            ##
            below_target <-  fn_Q_of_log_OR(log_OR_vector = log_OR_middle) < Pr_B_given_A_draw
            ##
            log_OR_lower <-  ifelse( test = below_target,
                                     yes = log_OR_middle,
                                     no = log_OR_lower)
            log_OR_upper <-  ifelse( test = below_target,
                                     yes = log_OR_upper,
                                     no = log_OR_middle)

        }
        ##
        log_OR_draw <-  0.5 * (log_OR_lower + log_OR_upper)
        ##
        Pr_B_given_A_by_group <-  plogis(q = linear_predictor_B + log_OR_draw)
        ##
        background_B_by_group <-  plogis(q = linear_predictor_B)
        ##
        pi_11_by_group <-  prev_A_by_group * Pr_B_given_A_by_group
        ##
        prev_B_by_group <-  pi_11_by_group + (1 - prev_A_by_group) * background_B_by_group

    } else {

        log_OR_draw <-  rnorm( n = n_prior_draws,
                               mean = stan_data$prior_log_OR_mean,
                               sd = stan_data$prior_log_OR_sd)
        ##
        prev_B_by_group <-  plogis(q = linear_predictor_B)
        ##
        pi_11_by_group <-  fn_plackett_p11_stable( prev_A = prev_A_by_group,
                                                   prev_B = prev_B_by_group,
                                                   odds_ratio = exp(x = log_OR_draw))
        ##
        background_B_by_group <-  (prev_B_by_group - pi_11_by_group) / (1 - prev_A_by_group)

    }
    ##
    prev_A_overall <-  weighted_prev_A
    prev_B_overall <-  as.vector(x = prev_B_by_group %*% pop_weight)
    ##
    # background_overall   <- as.vector(background_B_by_group %*% pop_weight)]
    background_overall <-  as.vector(x = (background_B_by_group * (1 - prev_A_by_group)) %*% pop_weight) /
        as.vector(x = (1 - prev_A_by_group) %*% pop_weight)
    ##
    pi_11_overall <-  as.vector(x = pi_11_by_group %*% pop_weight)
    ##
    Pr_B_given_A_overall <-  pi_11_overall / prev_A_overall
    Pr_A_given_B_overall <-  pi_11_overall / prev_B_overall
    ##
    times_more_likely <-  Pr_B_given_A_overall / prev_B_overall
    ##
    frechet_ceiling <-  as.vector(x = pmin( prev_A_by_group,
                                            prev_B_by_group) %*% pop_weight) / prev_A_overall
    ##
    summary_table <-  rbind( "prev_A_overall" = round( x = 100 * quantile(
                        x = prev_A_overall,
                        probs = quantile_probs
                    ),
                                                       digits = 2),
                             "prev_B_overall (marginal)" = round( x = 100 * quantile(
                        x = prev_B_overall,
                        probs = quantile_probs
                    ),
                                                                  digits = 2),
                             "Pr(B | not A) overall" = round( x = 100 * quantile(
                        x = background_overall,
                        probs = quantile_probs
                    ),
                                                              digits = 2),
                             "pi_11_overall" = round( x = 100 * quantile(
                        x = pi_11_overall,
                        probs = quantile_probs
                    ),
                                                      digits = 2),
                             "pi_01_overall (NOT A, B)" = round( x = 100 * quantile(
                        x = prev_B_overall - pi_11_overall,
                        probs = quantile_probs
                    ),
                                                                 digits = 2),
                             "pi_10_overall (A, NOT B)" = round( x = 100 * quantile(
                        x = prev_A_overall - pi_11_overall,
                        probs = quantile_probs
                    ),
                                                                 digits = 2),
                             "Pr(B | A) overall" = round( x = 100 * quantile(
                        x = Pr_B_given_A_overall,
                        probs = quantile_probs
                    ),
                                                          digits = 2),
                             "Pr(A | B) overall" = round( x = 100 * quantile(
                        x = Pr_A_given_B_overall,
                        probs = quantile_probs
                    ),
                                                          digits = 2),
                             "times more likely" = round( x = quantile(
                        x = times_more_likely,
                        probs = quantile_probs
                    ),
                                                          digits = 2),
                             "log_OR implied" = round( x = quantile( x = log_OR_draw,
                                                                     probs = quantile_probs),
                                                       digits = 2))
    ##
    if (verbose) {

        cat( sprintf( fmt = "\n---- induced prior on the prevalence / association block (%s route, %d draws) ----\n",
                      if (use_conditional) "conditional Pr(B | A)" else "odds ratio",
                      n_prior_draws))
        print(x = round( x = summary_table,
                         digits = 5))
        cat( sprintf( fmt = "\n  implied MARGINAL BPD prevalence, prior median %.5f, against a background centre of %.5f\n",
                      median(x = prev_B_overall),
                      plogis(q = stan_data$prior_mu_logit_B_mean)))
        ##
        if (use_conditional) {

            stated_lower_endpoint <-  plogis( q = stan_data$prior_logit_Q_mean - qnorm(p = 0.5 + CI_level / 2.0) *
                        stan_data$prior_logit_Q_sd)
            ##
            cat( sprintf( fmt = "  stated lower endpoint %.5f; share of prior draws whose Frechet ceiling falls below it: %.2f%%\n",
                          stated_lower_endpoint,
                          100 * mean(x = frechet_ceiling < stated_lower_endpoint)))
            cat("  Under the odds-ratio route those draws could not reach that endpoint at any odds ratio;\n")
            cat("  here the background parameterisation has no ceiling, so the belief is reproduced exactly.\n")

        }
        ##
        cat("  These are the prevalence priors only. The cutpoint, stochastic-ordering and accuracy\n")
        cat("  priors are NOT represented here; use RUN_PRIOR_CHECK for the model's actual prior draws.\n")

    }
    ##
    return( value_not_printed <- list( summary_table = summary_table,
                                 prev_A_overall = prev_A_overall,
                                 prev_B_overall = prev_B_overall,
                                 Pr_B_given_A_overall = Pr_B_given_A_overall,
                                 log_OR_draw = log_OR_draw))

}

##
## -| --------- Helper: build a 4x4 correlation matrix from the six within-class correlations  -------------------------------
##
## All six are non-zero in the DGM, matching the fitted models M5/5/6, in which all six are free
## (and forced positive). Mechanisms, for the record:
##   rho_screens  : Y_A with Y_B      -- shared method / informant / response style
##   rho_A        : Y_A with R_A      -- screen and reference for A share a rater or construct bias
##   rho_B        : Y_B with R_B      -- same for B. NOTE: in APMS the BPD screen items and the
##                                      phase-2 criteria are the same nine DSM criteria, so this
##                                      can share residual variation; its magnitude is not fixed by item overlap.
##   rho_refs     : R_A with R_B      -- the same phase-2 interviewer administered both in one session
##   rho_cross_AB : R_A with Y_B      -- cross-condition; small
##   rho_cross_BA : R_B with Y_A      -- cross-condition; small
##
## Test order: 1 = R_A, 2 = R_B, 3 = Y_A, 4 = Y_B.
##
#' fn_build_Omega_4test
#' @export
fn_build_Omega_4test <-  function( rho_screens = 0.0,
                                   rho_A = 0.0,
                                   rho_B = 0.0,
                                   rho_refs = 0.0,
                                   rho_cross_AB = 0.0,
                                   rho_cross_BA = 0.0) {

    correlation_matrix <-  diag(x = 4)
    ##
    correlation_matrix[3, 4] <-  correlation_matrix[4, 3] <-  rho_screens  ## Y_A , Y_B
    correlation_matrix[1, 3] <-  correlation_matrix[3, 1] <-  rho_A  ## R_A , Y_A
    correlation_matrix[2, 4] <-  correlation_matrix[4, 2] <-  rho_B  ## R_B , Y_B
    correlation_matrix[1, 2] <-  correlation_matrix[2, 1] <-  rho_refs  ## R_A , R_B
    correlation_matrix[1, 4] <-  correlation_matrix[4, 1] <-  rho_cross_AB  ## R_A , Y_B
    correlation_matrix[2, 3] <-  correlation_matrix[3, 2] <-  rho_cross_BA  ## R_B , Y_A
    ##
    eigenvalues <-  eigen( x = correlation_matrix,
                           symmetric = TRUE,
                           only.values = TRUE)$values
    ##
    if (min(eigenvalues) <= 1e-8) {
        stop( "fn_build_Omega_4test: correlation matrix is not positive definite (min eigenvalue = ",
              signif( x = min(eigenvalues),
                      digits = 4),
              "). Reduce the correlations.")
    }
    ##
    return(correlation_matrix)

}


##
## -| --------- Initial values  ------------------------------------------------------------------------------------------------
##
## Random inits are a bad idea for this model and it will not sample well without these. Three
## reasons, all of which bite at once:
##
##   (i)   FOUR-CLASS MIXTURE with very unequal class sizes. Stan's default init draws the simplex
##         near uniform (0.25 each). For a problem where the truth is ~(0.95, 0.01, 0.03, 0.005),
##         that starts every chain in a region where three classes are ~100x too big, the
##         responsibilities are meaningless, and the mean parameters get dragged somewhere silly
##         before the simplex ever moves.
##   (ii)  CUTPOINTS ON THE LOG-INCREMENT SCALE. C[1] = C_raw[1], C[k] = C[k-1] + exp(C_raw[k]).
##         A default draw of C_raw ~ U(-2, 2) gives increments of up to e^2 = 7.4 EACH, so with
##         24 thresholds on the ADOS the cutpoints span hundreds of units on the latent scale and
##         every observation lands in one category. Inits are therefore built by taking cutpoints
##         evenly spaced in probability, Ck = qnorm(k / K), and converting to the increment scale:
##         C_raw = c(Ck[1], log(diff(Ck))).
##   (iii) CORRELATIONS THROUGH THE PINKNEY BOUNDS. The unconstrained value maps through
##         lb + (ub - lb) * 0.5 * (1 + tanh(y)), so y = 0 is the MIDPOINT of the admissible range -
##         which, with corr_force_positive = 1 (lb = 0), is a correlation of about 0.5 in every
##         free cell. Starting a weakly-identified correlation at 0.5 is the opposite of
##         conservative. y = -0.9 starts it near 0.15 instead.
##
## u_raw is initialised near 0 (u ~ 0.5, i.e. the middle of each truncated interval) with light
## jitter, rather than at exactly 0, so the chains are not identical at iteration 0.
##
## Values are given on the CONSTRAINED scale, which is what cmdstanr expects.
##
#' fn_make_inits
#'
#' @param stan_data  the data list the model will be fitted to (adapts to the binary/ordinal view)
#' @param prev0      starting class probabilities, in order 00, 10, 01, 11
#' @param jitter     SD of the per-chain jitter on the mean parameters
#' @export
fn_make_inits <-  function( stan_data,
                            prev0 = c(0.950, 0.012, 0.032, 0.006),
                            jitter = 0.25) {

    n_tests <-  stan_data$n_tests
    n_class <-  stan_data$n_class
    N <-  stan_data$N
    n_pops <-  stan_data$n_pops
    n_covariates_max <-  stan_data$n_covariates_max
    n_ordinal_tests <-  stan_data$n_ordinal_tests
    n_categories_per_test <-  stan_data$n_cat_per_ord_test
    n_thresholds_per_test <-  stan_data$n_thr_per_ord_test
    n_prevalence_covariates <-  if (is.null(x = stan_data$n_prevalence_covariates)) 0L else stan_data$n_prevalence_covariates
    n_own_status_slices <-  if (isTRUE(x = stan_data$covariate_effects_by_own_status == 1L)) 2L else 1L
    ##
    pooling_mode <-  if (is.null(x = stan_data$pool_correlations_across_classes)) 0L else
        as.integer(x = stan_data$pool_correlations_across_classes)
    pooling_on <-  isTRUE(x = pooling_mode == 1L)
    ##
    n_free_correlations_per_class <-  unlist(sapply( X = seq_len(length.out = n_class),
                                                     FUN = function(class_index) {

                       known_values_indicator <-  stan_data$known_values_indicator_list[class_index, ,]
                       ##
                       sum(known_values_indicator[lower.tri(x = known_values_indicator)] == 0)

                   }))
    n_free_correlations <-  if (pooling_mode <= 1L) sum(n_free_correlations_per_class) else
        if (pooling_mode == 3L) n_free_correlations_per_class[1L] else 0L
    n_free_global_correlations <-  if (pooling_mode >= 1L) n_free_correlations_per_class[1L] else 0L
    ##
    all_correlations_zero <-  all( unlist(sapply( X = seq_len(length.out = n_class),
                                                  FUN = function(class_index) {

                       known_values_indicator <-  stan_data$known_values_indicator_list[class_index, ,]
                       known_correlation_values <-  stan_data$known_values_list[class_index, ,]
                       ##
                       all( known_values_indicator[lower.tri(x = known_values_indicator)] == 1L & known_correlation_values[
                                lower.tri(x = known_correlation_values)
                            ] == 0)

                   })))
    ##
    n_u_rows <-  if (stan_data$prior_only == 1L || all_correlations_zero) 0L else N
    ##
    force_positive_correlations <-  isTRUE(x = stan_data$corr_force_positive == 1L)
    ##
    prev0 <-  prev0 / sum(prev0)
    ##
    if (!(length(x = prev0) == n_class)) stop("length(x = prev0) == n_class is not TRUE")
    ##
    ## ---- cutpoints: evenly spaced in probability, on the log-increment (C_raw) scale:
    ##
    C_raw_init <-  if (n_ordinal_tests > 0L) {
        unlist( x = lapply( X = seq_len(length.out = n_ordinal_tests),
                            FUN = function(test_index) {

                    initial_cutpoints <-  qnorm( p = seq_len(length.out = n_thresholds_per_test[test_index]) / n_categories_per_test[
                                test_index
                            ])
                    ##
                    c(initial_cutpoints[1], log(x = diff(x = initial_cutpoints)))

                }))
    } else numeric(length = 0)
    C_raw_init <-  pmin( pmax( C_raw_init,
                               stan_data$C_raw_lower + 0.25),
                         stan_data$C_raw_upper - 0.25)
    ##
    initial_cutpoint_shift <-  1.0
    ##
    d_raw_init <-  if (n_ordinal_tests > 0L) {
        unlist( x = lapply( X = seq_len(length.out = n_ordinal_tests),
                            FUN = function(test_index) {

                    initial_cutpoints <-  qnorm( p = seq_len(length.out = n_thresholds_per_test[test_index]) / n_categories_per_test[
                                test_index
                            ])
                    ##
                    cutpoint_increments <-  diff(x = initial_cutpoints)
                    ##
                    c(log(x = initial_cutpoint_shift), log(x = initial_cutpoint_shift / cutpoint_increments))

                }))
    } else numeric(length = 0)
    ##
    function(chain_id = 1) {

        set.seed(seed = 10000L + chain_id)
        ##
        fn_jitter_values <-  function( values,
                                       jitter_sd)
            values + rnorm( n = length(x = values),
                            mean = 0,
                            sd = jitter_sd)
        ##
        initial_correlation_location <-  if (force_positive_correlations) -0.9 else 0.0  ## ~0.15 rather than ~0.5 through the tanh map
        ##
        n_obs_cells <-  sum(stan_data$y >= 0)
        ##
        initial_values <-  list( u_raw = as.array(x = rnorm( n = if (n_u_rows > 0L) n_obs_cells else 0L,
                                                             mean = 0,
                                                             sd = 0.10)),
                                 ##
                                 Omega_unconstrained_vec = as.array( x = rnorm(
                            n = n_free_correlations,
                            mean = initial_correlation_location,
                            sd = 0.10
                        )),
                                 ##
                                 beta_own_absent_free = as.array( x = beta_absent_initial <-  fn_jitter_values(
                            values = rep( x = -0.50,
                                          times = n_tests),
                            jitter_sd = 0.20
                        )),
                                 beta_own_present_free = as.array( x = beta_absent_initial + pmax(
                            0.25,
                            fn_jitter_values( values = rep( x = 2.00,
                                                            times = n_tests),
                                              jitter_sd = 0.30 * jitter / 0.25)
                        )),
                                 delta_cross_free = matrix( data = rnorm(
                            n = 2L * n_tests,
                            mean = 0,
                            sd = 0.05
                        ),
                                                            nrow = 2L,
                                                            ncol = n_tests),
                                 ##
                                 ## array[n_own_status_slices] matrix[n_cov, n_tests] -> R array (slices, n_cov, n_tests)
                                 beta_cov_raw = array( data = 0.0,
                                                       dim = c(n_own_status_slices, n_covariates_max, n_tests)))
        ##
        ## ---- prevalence regression: start at no effect, so the hierarchy carries the fit first
        ##
        initial_values$beta_prevalence_A <-  as.array(x = rep( x = 0.0,
                                                               times = n_prevalence_covariates))
        initial_values$beta_prevalence_B <-  as.array(x = rep( x = 0.0,
                                                               times = n_prevalence_covariates))
        ##
        ## ---- correlation pooling: global entries like the unpooled ones; lambda small, so the
        ## classes START pooled and separate only if their own data insists.
        initial_values$Omega_global_unconstrained_vec <-  as.array( x = rnorm(
                    n = n_free_global_correlations,
                    mean = initial_correlation_location,
                    sd = 0.10
                ))
        initial_values$lambda_class <-  as.array(x = rep( x = 0.2,
                                                          times = if (pooling_on) n_class else 0L))
        ##
        if (isTRUE(x = stan_data$use_OR_prior == 1L)) {

            initial_values$z_logit_A <-  as.array(x = rep( x = 0.0,
                                                           times = n_pops))
            initial_values$z_logit_B <-  as.array(x = rep( x = 0.0,
                                                           times = n_pops))
            initial_values$mu_logit_A <-  as.array(x = qlogis(p = prev0[2] + prev0[4]))
            ##
            ## under use_cond_prior = 1 this SAME parameter carries the background
            ## Pr(B | not A), not the marginal, so it is initialised on that scale instead.
            initial_values$mu_logit_B <-  as.array( x = if (isTRUE(x = stan_data$use_cond_prior == 1L))
                        qlogis(p = prev0[3] / (prev0[1] + prev0[3])) else qlogis(p = prev0[3] + prev0[4]))
            initial_values$sigma_logit_A <-  as.array(x = 0.5)
            initial_values$sigma_logit_B <-  as.array(x = 0.5)
            initial_values$log_OR_par <-  as.array( x = rep( x = log(x = (prev0[4] * prev0[1]) / (prev0[2] * prev0[3])),
                                                             times = if (isTRUE(x = stan_data$log_OR_shared == 1L)) 1L else n_pops))

        } else {
            initial_values$prev_simplex <-  matrix( data = rep( x = prev0,
                                                                each = n_pops),
                                                    nrow = n_pops,
                                                    ncol = n_class)
        }
        ##
        if (n_ordinal_tests > 0L) {

            raw_cutpoints_initial <-  fn_jitter_values( values = C_raw_init,
                                                        jitter_sd = 0.05)
            raw_cutpoints_initial <-  pmin( pmax( raw_cutpoints_initial,
                                                  stan_data$C_raw_lower + 0.20),
                                            stan_data$C_raw_upper - 0.20)
            ##
            initial_values$C_raw_vec <-  as.array(x = raw_cutpoints_initial)
            initial_values$d_raw_present <-  as.array(x = fn_jitter_values(
                values = d_raw_init,
                jitter_sd = 0.05
            ))

        }
        ##
        ## JSON cannot encode the second dimension of a 0 x n_tests array. Omitting a zero-sized
        ## parameter lets Stan initialise its empty container itself.
        if (n_u_rows == 0L) initial_values$u_raw <-  NULL
        ##
        if (n_prevalence_covariates == 0L) {
            initial_values$beta_prevalence_A <-  NULL
            initial_values$beta_prevalence_B <-  NULL
        }
        ##
        if (n_free_correlations == 0L) initial_values$Omega_unconstrained_vec <-  NULL
        if (n_free_global_correlations == 0L) initial_values$Omega_global_unconstrained_vec <-  NULL
        if (!pooling_on) initial_values$lambda_class <-  NULL
        ##
        initial_values

    }

}

##
## -| --------- Quick subsetting helpers for testing the 4LC-MVOP Stan model  -------------------------------------------------
##
## Stratify computation subsets on population, observed reference pattern and an AQ band. This
## keeps their composition closer to the full data, subject to integer rounding. Sparse verification
## alone neither proves nor disproves identification; these subsets are for computation checks.
##
## WARNING: oversampling the verified rows changes the class prevalences in the subset, so the
## pi_11 of a subsetted fit is NOT an estimate of anything. This is for "does it
## compile, does it sample, are the gradients finite, roughly how long per iteration" only.
##
##
#' fn_subset_stan_data
#'
#' @param stan_data  the full list built by the bridge script (or fn_build_stan_data)
#' @param n_total    target number of rows
#' @param oversample_verified relative allocation weight for cells with an observed reference
#' @param min_per_cell minimum rows per cell, capped by the available cell size
#' @param seed       for reproducibility
#' @export
fn_subset_stan_data <-  function( stan_data,
                                  n_total = 2500L,
                                  seed = 123L,
                                  oversample_verified = 1.0,
                                  min_per_cell = 0L,
                                  verbose = TRUE) {

    set.seed(seed = seed)
    ##
    test_categories <-  stan_data$y
    ##
    N <-  nrow(x = test_categories)
    n_tests <-  ncol(x = test_categories)
    ##
    pop <-  stan_data$pop
    ##
    n_pops <-  stan_data$n_pops
    ##
    if (!all(n_total >= 1L)) stop("n_total >= 1L is not TRUE")
    if (!all(n_total <= N)) stop("n_total <= N is not TRUE")
    if (!(length(x = pop) == N)) stop("length(x = pop) == N is not TRUE")
    if (!all(oversample_verified >= 1.0)) stop("oversample_verified >= 1.0 is not TRUE")
    ##
    ## ---- the cell each subject belongs to. References are columns 1:2 throughout this project.
    ##
    reference_observation_pattern <-  as.integer(x = test_categories[, 1] >= 0) + 2L * as.integer(x = test_categories[, 2] >= 0)  
    ## 0 none, 1 R_A, 2 R_B, 3 both
    ##
    screen_A_categories <-  test_categories[, 3]  ## category = score + 1
    screen_A_band <-  ifelse( test = screen_A_categories < 0L,
                              yes = 0L,  ## 0 AQ missing
                              no = ifelse( test = screen_A_categories <= 5L,
                                           yes = 1L,  ## 1 score 0-4   (p = 0 on the AQ route)
                                           no = ifelse( test = screen_A_categories <= 10L,
                                                        yes = 2L,
                                                        no = 3L)))  ## 2 score 5-9,  3 score 10+
    ##
    cell <-  paste( pop,
                    reference_observation_pattern,
                    screen_A_band,
                    sep = "|")
    cell_levels <-  sort(x = unique(x = cell))
    ##
    n_cell <-  as.numeric(x = table(factor( x = cell,
                                            levels = cell_levels)))
    ##
    cell_has_reference <-  tapply( X = reference_observation_pattern > 0L,
                                   INDEX = factor( x = cell,
                                                   levels = cell_levels),
                                   FUN = function(cell_verification_indicator) as.logical(x = cell_verification_indicator[1]))
    ##
    ## ---- proportional targets, with largest-remainder rounding so sum(target) == n_total exactly:
    ##
    if (!(length(x = min_per_cell) == 1L)) stop("length(x = min_per_cell) == 1L is not TRUE")
    if (!all(is.finite(x = min_per_cell))) stop("is.finite(x = min_per_cell) is not TRUE")
    if (!all(min_per_cell >= 0L)) stop("min_per_cell >= 0L is not TRUE")
    if (!all(min_per_cell == as.integer(x = min_per_cell))) stop("min_per_cell == as.integer(x = min_per_cell) is not TRUE")
    ##
    minimum_cell_allocation <-  pmin( n_cell,
                                      min_per_cell)
    ##
    if (sum(minimum_cell_allocation) > n_total) stop("n_total cannot accommodate min_per_cell; reduce that minimum.")
    ##
    cell_weight <-  n_cell * ifelse( test = cell_has_reference,
                                     yes = oversample_verified,
                                     no = 1.0)
    ##
    ## Scale the requested allocation, respecting cell capacities and any minimum. With the
    ## defaults this is exactly n_cell * n_total / N; oversampling is explicitly re-normalised.
    if (n_total == N) {
        target_raw <-  n_cell
    } else if (n_total == sum(minimum_cell_allocation)) {
        target_raw <-  minimum_cell_allocation
    } else {

        allocation <-  function(allocation_multiplier)
            pmin( n_cell,
                  pmax( minimum_cell_allocation,
                        allocation_multiplier * cell_weight))
        ##
        scale <-  uniroot( f = function(allocation_multiplier) sum(allocation(allocation_multiplier = allocation_multiplier)) - n_total,
                           interval = c(0, max(n_cell / cell_weight)),
                           tol = 1e-12)$root
        ##
        target_raw <-  allocation(allocation_multiplier = scale)

    }
    ##
    target <-  floor(x = target_raw)
    ##
    allocation_shortfall <-  n_total - sum(target)
    ##
    if (allocation_shortfall > 0L) {

        ## ONE extra row per cell, in descending fractional-remainder order. The earlier
        ## code gave the entire shortfall to the first cell with capacity: in the attached
        ## APMS data that selected 69 rows from a cell whose proportional target was 19.99.
        candidates <-  which(x = target < n_cell)
        ##
        ordered_candidate_cells <-  candidates[order( (target_raw - target)[candidates],
                                                      decreasing = TRUE)]
        ##
        if (!(allocation_shortfall <= length(x = ordered_candidate_cells))) stop("allocation_shortfall <= length(x = ordered_candidate_cells) is not TRUE")
        ##
        target[ordered_candidate_cells[seq_len(length.out = allocation_shortfall)]] <-  target[
            ordered_candidate_cells[seq_len(length.out = allocation_shortfall)]
        ] + 1L

    }
    ##
    if (!(sum(target) == n_total)) stop("sum(target) == n_total is not TRUE")
    if (!all(target <= n_cell)) stop("all(target <= n_cell) is not TRUE")
    if (!all(target >= minimum_cell_allocation)) stop("all(target >= minimum_cell_allocation) is not TRUE")
    ##
    ## ---- draw:
    ##
    selected_row_indices <-  unlist( x = lapply( X = seq_along(along.with = cell_levels),
                                                 FUN = function(cell_index) {

                rows <-  which(x = cell == cell_levels[cell_index])
                ##
                if (target[cell_index] == 0L) integer(length = 0) else if (target[cell_index] == length(x = rows)) rows else rows[
                    sample.int( n = length(x = rows),
                                size = target[cell_index])
                ]

            }),
                                     use.names = FALSE)
    selected_row_indices <-  sort(x = selected_row_indices)
    ##
    N_new <-  length(x = selected_row_indices)
    ##
    stan_data_subset <-  stan_data
    ##
    stan_data_subset$N <-  N_new
    stan_data_subset$y <-  test_categories[selected_row_indices, , drop = FALSE]
    if (!is.null(x = stan_data$y_upper_when_interval_censored))
        stan_data_subset$y_upper_when_interval_censored <-
            stan_data$y_upper_when_interval_censored[selected_row_indices, , drop = FALSE]
    stan_data_subset$pop <-  pop[selected_row_indices]
    ##
    if (!is.null(x = stan_data$X)) stan_data_subset$X <-  stan_data$X[, selected_row_indices, , drop = FALSE]
    ##
    ## Subject-indexed GQ use the computational subset's target, explicitly.
    stan_data_subset$X_prevalence <-  stan_data$X_prevalence[selected_row_indices, , drop = FALSE]
    ##
    if (is.null(x = stan_data$target_row_weight)) stop("complete Stan data with target_row_weight before subsetting")
    ##
    stan_data_subset <-  fn_build_standardisation_set( stan_data = stan_data_subset,
                                                       survey_weight = stan_data$target_row_weight[selected_row_indices],
                                                       verbose = FALSE)
    ##
    ## The PPV grid's standardisation set indexes the standardisation set, so the full data's grid fields
    ## (positions and weights of the FULL data's set) are rebuilt from the subset's own set, with the full
    ## data's grid size as the cap (as the bridges build it, fn_build_grid_standardisation_set()):
    n_grid_profiles_of_the_full_data <-  stan_data$n_grid_standardisation
    ##
    stan_data_subset$n_grid_standardisation <-  NULL
    stan_data_subset$grid_standardisation_position <-  NULL
    stan_data_subset$grid_standardisation_weight <-  NULL
    ##
    if (!is.null(x = n_grid_profiles_of_the_full_data)) {
        stan_data_subset <-  fn_build_grid_standardisation_set( stan_data = stan_data_subset,
                                                                n_grid_profiles = n_grid_profiles_of_the_full_data,
                                                                verbose = FALSE)
    }
    ##
    stan_data_subset$pop_weight <-  as.numeric( x = rowsum( x = stan_data_subset$target_row_weight,
                                                            group = factor(
                        x = stan_data_subset$pop,
                        levels = seq_len(length.out = n_pops)
                    ),
                                                            reorder = FALSE))
    stan_data_subset$pop_weight <-  unlist(sapply( X = seq_len(length.out = n_pops),
                                                   FUN = function(group_index)
               sum(stan_data_subset$target_row_weight[stan_data_subset$pop == group_index])))
    stan_data_subset$subset_row_index <-  selected_row_indices
    ##
    if (verbose) cat("Subset estimands use subset profiles/weights; computation check only.\n")
    ##
    n_subset_by_pop <-  as.numeric(x = table(factor( x = stan_data_subset$pop,
                                                     levels = 1:n_pops)))
    ##
    if (verbose) {

        fn_compare_means <-  function( full_values,
                                       subset_values)
            c(full = mean(x = full_values), subset = mean(x = subset_values))
        ##
        cat(sprintf( fmt = "\nsubset: N %d -> %d  (%.1f%% of the data)\n",
                     N,
                     N_new,
                     100 * N_new / N))
        ##
        comparison_table <-  cbind( n_full = as.numeric(x = table(factor(
                    x = pop,
                    levels = 1:n_pops
                ))),
                                    n_subset = n_subset_by_pop,
                                    pct_full = round( x = 100 * as.numeric(x = table(factor(
                            x = pop,
                            levels = 1:n_pops
                        ))) / N,
                                                      digits = 2),
                                    pct_subset = round( x = 100 * n_subset_by_pop / N_new,
                                                        digits = 2),
                                    ver_full = round( x = 100 * as.numeric(
                            x = tapply( X = reference_observation_pattern > 0L,
                                        INDEX = factor( x = pop,
                                                        levels = 1:n_pops),
                                        FUN = mean)
                        ),
                                                      digits = 2),
                                    ver_subset = round( x = 100 * as.numeric(
                            x = tapply( X = stan_data_subset$y[, 1] >= 0 | stan_data_subset$y[, 2] >= 0,
                                        INDEX = factor( x = stan_data_subset$pop,
                                                        levels = 1:n_pops),
                                        FUN = mean)
                        ),
                                                        digits = 2))
        ##
        rownames(x = comparison_table) <-  paste0( "pop ",
                                                   1:n_pops)
        ##
        cat("\nstratum shares and verification rates, full vs subset:\n")
        print(x = comparison_table)
        ##
        cat("\nobserved per test, full vs subset (as % of N):\n")
        print( x = rbind( full = round( x = 100 * colSums(x = test_categories >= 0) / N,
                                        digits = 2),
                          subset = round( x = 100 * colSums(x = stan_data_subset$y >= 0) / N_new,
                                          digits = 2)))
        ##
        cat("\nscreen distributions, full vs subset (as % of N):\n")
        ##
        fn_screen_band_percentages <-  function( screen_categories,
                                                 screen_label) {

            screen_categories <-  screen_categories[screen_categories >= 0]
            ##
            structure( .Data = round( x = 100 * c(mean(x = screen_categories <= 5),
                                                   mean(x = screen_categories > 5 & screen_categories <= 10),
                                                   mean(x = screen_categories > 10)),
                                       digits = 2),
                       names = paste0( screen_label,
                                    c("_lo", "_mid", "_hi")))

        }
        ##
        print( x = rbind( full = c( fn_screen_band_percentages( screen_categories = test_categories[, 3],
                                                                screen_label = "AQ"),
                                    fn_screen_band_percentages( screen_categories = test_categories[, 4],
                                                                screen_label = "BPDscr")),
                          subset = c( fn_screen_band_percentages( screen_categories = stan_data_subset$y[, 3],
                                                                  screen_label = "AQ"),
                                      fn_screen_band_percentages( screen_categories = stan_data_subset$y[, 4],
                                                                  screen_label = "BPDscr"))))
        ##
        both_full <-  mean(x = test_categories[, 1] >= 0 & test_categories[, 2] >= 0)
        both_sub <-  mean(x = stan_data_subset$y[, 1] >= 0 & stan_data_subset$y[, 2] >= 0)
        ##
        cat( sprintf( fmt = "\nboth references on the same row: full %d (%.2f%%)  subset %d (%.2f%%)\n",
                      sum(test_categories[, 1] >= 0 & test_categories[, 2] >= 0),
                      100 * both_full,
                      sum(stan_data_subset$y[, 1] >= 0 & stan_data_subset$y[, 2] >= 0),
                      100 * both_sub))

    }
    ##
    n_both <-  sum(stan_data_subset$y[, 1] >= 0 & stan_data_subset$y[, 2] >= 0)
    ##
    if (n_both < 100L) {
        warning( "only ",
                 n_both,
                 " rows have both references; the sample is ",
                 "sparsely verified; assess identification from all response patterns and prior sensitivity.")
    }
    ##
    if (oversample_verified > 1.0) {
        warning( "oversample_verified = ",
                 oversample_verified,
                 ": the subset is NO LONGER a ",
                 "miniature of the population. Prevalences (prev_A, prev_B, pi_11 and the _overall ",
                 "quantities) can be distorted and must not be interpreted. Use it ",
                 "for timing and convergence only.")
    }
    ##
    stan_data_subset

}
##
#' fn_quick_test_fit
#'
#' Compile-and-sample smoke test on a pre-built SUBSET (see fn_subset_stan_data), with inits built
#' for that subset (see fn_make_inits). Returns the fit; the caller does the timing and summaries.
#' @export
fn_quick_test_fit <-  function( mod,
                                stan_data_subset,
                                ##
                                iter_warmup,
                                iter_sampling,
                                ##
                                n_chains,
                                ##
                                seed,
                                inits,
                                refresh = 25L,
                                ##
                                adapt_delta = 0.80,
                                max_treedepth = 10,
                                ##
                                threads_per_chain = 1) {

    start_time <-  Sys.time()
    ##
    fit <-  mod$sample( data = fn_stan_input(stan_data = fn_complete_stan_data(stan_data = stan_data_subset)),
                        ##
                        seed = seed,
                        init = inits,
                        ##
                        chains = n_chains,
                        parallel_chains = n_chains,
                        threads_per_chain = threads_per_chain,
                        ##
                        iter_warmup = iter_warmup,
                        iter_sampling = iter_sampling,
                        refresh = refresh,
                        adapt_delta = adapt_delta,
                        ##
                        max_treedepth = max_treedepth)
    ##
    elapsed <-  as.numeric(x = difftime( time1 = Sys.time(),
                                         time2 = start_time,
                                         units = "secs"))
    ##
    n_iterations <-  iter_warmup + iter_sampling
    ##
    cat( sprintf( fmt = "\n---- smoke test ----\nN = %d, %d iterations, %.1f s total, %.3f s/iter\n",
                  stan_data_subset$N,
                  n_iterations,
                  elapsed,
                  elapsed / n_iterations))
    ##
    return(fit)

}

##
## -| ------------------ Main simulation function  ----------------------------------------------------------------------------
##
#' R_fn_simulate_4class_joint_LC_MVOP_data
#' @export

##
## -| --------- Helper: MODEL 1, the naive estimator. Not fitted in Stan - arithmetic on the tables.  ------------------------
##
## Two variants, which fail in opposite directions:
##
##   M1 "composite"    : treat "both screens positive" as a composite test for "has both conditions",
##                 with Se_AB = Se_A * Se_B and FPR_AB = (1 - Sp_A)(1 - Sp_B), then Rogan-Gladen.
##                 Biased UPWARD, because the complement of class 11 contains classes 10 and 01,
##                 in which one screen is positive legitimately at rate Se rather than 1 - Sp, so
##                 the true joint false-positive rate is much larger than the product.
##
##   M2 "independence" : pi_11 = pi_A * pi_B with each marginal Rogan-Gladen corrected.
##                 Forces OR = 1, so biased DOWNWARD whenever the conditions genuinely associate.
##
## Both take Se/Sp as fixed, which is what is done in practice, and is why the intervals come out
## narrow while the point estimate is wrong.
##
## thr_A / thr_B are CATEGORY indices: a screen is positive iff category > thr. With no collapsing,
## category = raw score + 1, so AQ-20 >= 10 is thr_A = 10 and borderline screen >= 5 is thr_B = 5.
##
#' fn_naive_joint_estimator
#' @export
fn_naive_joint_estimator <-  function( y,
                                       ver,
                                       thr_A,
                                       thr_B,
                                       ref_thr_cat,
                                       n_boot = 2000L,
                                       seed = 1L) {

    set.seed(seed = seed)
    ##
    verified_row_indices <-  which(x = ver == 1L)
    ##
    if (!(length(x = verified_row_indices) > 0)) stop("length(x = verified_row_indices) > 0 is not TRUE")
    ##
    pos_A <-  as.integer(x = y[, "Y_A"] > thr_A)
    pos_B <-  as.integer(x = y[, "Y_B"] > thr_B)
    ##
    reference_A_positive <-  as.integer(x = y[, "R_A"] >= ref_thr_cat[1])  ## the binary reference, as in practice
    reference_B_positive <-  as.integer(x = y[, "R_B"] >= ref_thr_cat[2])
    ##
    ## marginal operating characteristics, from the VERIFIED subsample only (as in practice):
    Se_A <-  mean(x = pos_A[verified_row_indices][reference_A_positive[verified_row_indices] == 1L])
    ##
    Sp_A <-  1 - mean(x = pos_A[verified_row_indices][reference_A_positive[verified_row_indices] == 0L])
    ##
    Se_B <-  mean(x = pos_B[verified_row_indices][reference_B_positive[verified_row_indices] == 1L])
    ##
    Sp_B <-  1 - mean(x = pos_B[verified_row_indices][reference_B_positive[verified_row_indices] == 0L])
    ##
    ## observed double-positive proportion, WHOLE sample (screens are on everyone):
    q_AB <-  mean(x = pos_A * pos_B)
    ##
    Se_AB <-  Se_A * Se_B
    ##
    FPR_AB <-  (1 - Sp_A) * (1 - Sp_B)
    ##
    pi11_composite <-  (q_AB - FPR_AB) / (Se_AB - FPR_AB)
    ##
    ## the independence variant:
    pi_A <-  (mean(x = pos_A) + Sp_A - 1) / (Se_A + Sp_A - 1)
    pi_B <-  (mean(x = pos_B) + Sp_B - 1) / (Se_B + Sp_B - 1)
    ##
    pi11_independence <-  pi_A * pi_B
    ##
    ## bootstrap over subjects, holding Se/Sp FIXED - deliberately, since that is the practice
    ## whose interval width is characterised. Both variants from the same resamples.
    N <-  nrow(x = y)
    ##
    bootstrap_estimates <-  replicate( n = n_boot,
                                       expr = {
        bootstrap_row_indices <-  sample.int( n = N,
                                              size = N,
                                              replace = TRUE)
        ##
        double_positive_fraction <-  mean(x = pos_A[bootstrap_row_indices] * pos_B[bootstrap_row_indices])
        ##
        screen_A_positive_fraction <-  mean(x = pos_A[bootstrap_row_indices])
        screen_B_positive_fraction <-  mean(x = pos_B[bootstrap_row_indices])
        ##
        c( composite = (double_positive_fraction - FPR_AB) / (Se_AB - FPR_AB),
           independence = ((screen_A_positive_fraction + Sp_A - 1) / (Se_A + Sp_A - 1)) * ((screen_B_positive_fraction + Sp_B - 1) / (Se_B +
               Sp_B -
               1)))
    })
    ##
    list( pi_11_composite = pi11_composite,
          pi_11_independence = pi11_independence,
          ci_composite = unname(obj = quantile( x = bootstrap_estimates["composite",],
                                                probs = c(0.025, 0.975))),
          ci_independence = unname(obj = quantile( x = bootstrap_estimates["independence",],
                                                   probs = c(0.025, 0.975))),
          Se_A = Se_A,
          Sp_A = Sp_A,
          Se_B = Se_B,
          Sp_B = Sp_B,
          q_AB = q_AB,
          Se_AB = Se_AB,
          FPR_AB = FPR_AB,
          prev_A_hat = pi_A,
          prev_B_hat = pi_B)

}
##
## -| --------- Naive estimators M1 / M2 over an INNER threshold grid  --------------------------------------------------------
##
## As in MetaOrdDTA: compute at every threshold pair in an inner range (dropping the sparse extremes),
## take the metrics per cell, and AVERAGE THE METRICS across the grid. Returns the point estimates and
## bootstrap bounds per cell; the runner does the per-cell bias/coverage and the averaging.
## One set of bootstrap resamples is shared across the whole grid.
##
#' fn_naive_grid
#' @export
fn_naive_grid <-  function( y,
                            ver,
                            ref_thr_cat,
                            thr_A,  ## vector of category thresholds for Y_A (positive iff category > thr)
                            thr_B,  ## same for Y_B
                            n_boot = 1000L,
                            seed = 1L) {

    set.seed(seed = seed)
    ##
    verified_row_indices <-  which(x = ver == 1L)
    ##
    N <-  nrow(x = y)
    ##
    reference_A_positive <-  as.integer(x = y[, "R_A"] >= ref_thr_cat[1])
    reference_B_positive <-  as.integer(x = y[, "R_B"] >= ref_thr_cat[2])
    ##
    screen_A_positive_matrix <-  outer( X = y[, "Y_A"],
                                        Y = thr_A,
                                        FUN = ">") * 1  ## [N, nA]
    screen_B_positive_matrix <-  outer( X = y[, "Y_B"],
                                        Y = thr_B,
                                        FUN = ">") * 1  ## [N, nB]
    ##
    ## marginal Se / Sp per threshold from the verified subsample, as in practice:
    Se_A <-  colMeans( x = screen_A_positive_matrix[verified_row_indices, , drop = FALSE][
                reference_A_positive[verified_row_indices] == 1L,,
                drop = FALSE
            ])
    ##
    Sp_A <-  1 - colMeans( x = screen_A_positive_matrix[verified_row_indices, , drop = FALSE][
                reference_A_positive[verified_row_indices] == 0L,,
                drop = FALSE
            ])
    ##
    Se_B <-  colMeans( x = screen_B_positive_matrix[verified_row_indices, , drop = FALSE][
                reference_B_positive[verified_row_indices] == 1L,,
                drop = FALSE
            ])
    ##
    Sp_B <-  1 - colMeans( x = screen_B_positive_matrix[verified_row_indices, , drop = FALSE][
                reference_B_positive[verified_row_indices] == 0L,,
                drop = FALSE
            ])
    ##
    joint_sensitivity <-  outer( X = Se_A,
                                 Y = Se_B)
    joint_false_positive_rate <-  outer( X = 1 - Sp_A,
                                         Y = 1 - Sp_B)
    ##
    fn_point_estimates <-  function(row_indices) {

        joint_positive_fraction <-  crossprod( x = screen_A_positive_matrix[row_indices, , drop = FALSE],
                                               y = screen_B_positive_matrix[row_indices, , drop = FALSE]) / length(x = row_indices)
        ##
        screen_A_positive_fraction <-  colMeans(x = screen_A_positive_matrix[row_indices, , drop = FALSE])
        screen_B_positive_fraction <-  colMeans(x = screen_B_positive_matrix[row_indices, , drop = FALSE])
        ##
        M1 <-  (joint_positive_fraction - joint_false_positive_rate) / (joint_sensitivity - joint_false_positive_rate)
        ##
        M2 <-  outer( X = (screen_A_positive_fraction + Sp_A - 1) / (Se_A + Sp_A - 1),
                      Y = (screen_B_positive_fraction + Sp_B - 1) / (Se_B + Sp_B - 1))
        ##
        c(M1, M2)

    }
    ##
    n_thresholds_A <-  length(x = thr_A)
    n_thresholds_B <-  length(x = thr_B)
    n_threshold_pairs <-  n_thresholds_A * n_thresholds_B
    ##
    point_estimates <-  fn_point_estimates(row_indices = seq_len(length.out = N))
    ##
    bootstrap_estimates <-  replicate( n = n_boot,
                                       expr = fn_point_estimates(row_indices = sample.int(
                n = N,
                size = N,
                replace = TRUE
            )))
    ##
    interval_lower <-  apply( X = bootstrap_estimates,
                              MARGIN = 1,
                              FUN = quantile,
                              0.025,
                              na.rm = TRUE)
    interval_upper <-  apply( X = bootstrap_estimates,
                              MARGIN = 1,
                              FUN = quantile,
                              0.975,
                              na.rm = TRUE)
    ##
    threshold_dimnames <-  list( paste0( "A>",
                                         thr_A),
                                 paste0( "B>",
                                         thr_B))
    ##
    fn_threshold_matrix <-  function(values)
        matrix( data = values,
                nrow = n_thresholds_A,
                ncol = n_thresholds_B,
                dimnames = threshold_dimnames)
    ##
    list( M1 = fn_threshold_matrix(values = point_estimates[1:n_threshold_pairs]),
          M1_lo = fn_threshold_matrix(values = interval_lower[1:n_threshold_pairs]),
          M1_hi = fn_threshold_matrix(values = interval_upper[1:n_threshold_pairs]),
          M2 = fn_threshold_matrix(values = point_estimates[n_threshold_pairs + 1:n_threshold_pairs]),
          M2_lo = fn_threshold_matrix(values = interval_lower[n_threshold_pairs + 1:n_threshold_pairs]),
          M2_hi = fn_threshold_matrix(values = interval_upper[n_threshold_pairs + 1:n_threshold_pairs]),
          Se_A = Se_A,
          Sp_A = Sp_A,
          Se_B = Se_B,
          Sp_B = Sp_B,
          thr_A = thr_A,
          thr_B = thr_B)

}
##
## -| --------- reduce_sum chunk_size from a chunk count  ------------------------------------------------------------------------
##
## "Chunking": 1 chain per thread (threads_per_chain = 1) but the autodiff tape sliced into num_chunks
## pieces via reduce_sum, which is what relieves Stan autodiff's memory-bandwidth bottleneck. The
## N -> num_chunks mapping follows R_fn_ps7_num_chunks() from the BayesMVP benchmarking work, on
## n_obs = N * n_tests, and is then MULTIPLIED by stan_factor because Stan (autodiff) wanted smaller
## chunks than BayesMVP (manual gradients) - a factor of 4 is the safe guess from that work.
##
##   APMS 2007: N = 7,403, n_tests = 4 -> n_obs ~ 30,000 -> BayesMVP would use ~50-125 chunks
##              -> Stan ~200-500 chunks -> chunk_size ~ 15-37.
##
#' fn_num_chunks_stan
#' @export
fn_num_chunks_stan <-  function( N,
                                 n_tests,
                                 stan_factor = 4,
                                 n_chunsk_override = NULL,
                                 hpc = parallel::detectCores() > 16) {

    if (is.null(n_chunsk_override)) {
          n_obs <-  N * n_tests
          ##
          ## piecewise-linear interpolation of the BayesMVP table (n_obs -> chunks), not exact matches,
          ## so any N works:
          chunk_count_lookup <-  if (hpc) rbind( c(750, 1),
                                                 c(3000, 1),
                                                 c(15000, 10),
                                                 c(60000, 25),
                                                 c(150000, 50),
                                                 c(300000, 125)) else rbind(
              c(750, 1),
              c(3000, 1),
              c(15000, 10),
              c(60000, 50),
              c(150000, 125),
              c(300000, 250)
          )
          ##
          base_chunk_count <-  if (n_obs <= chunk_count_lookup[1, 1]) chunk_count_lookup[1, 2] else if (n_obs >= chunk_count_lookup[
              nrow(x = chunk_count_lookup),
              1
          ]) chunk_count_lookup[nrow(x = chunk_count_lookup), 2] else approx(
              x = chunk_count_lookup[, 1],
              y = chunk_count_lookup[, 2],
              xout = n_obs
          )$y
          ##
          num_chunks <-  max( 1L,
                              as.integer(x = round(x = base_chunk_count * stan_factor)))
    } else { 
          num_chunks <- n_chunsk_override
    }
    ##
    return(num_chunks)

}

#' fn_chunk_size_from_chunks
#' @export
fn_chunk_size_from_chunks <-  function( N,
                                       num_chunks) {

    max( 1L,
         as.integer(x = ceiling(x = N / num_chunks)))

}


##
## -| --------- EVERY prior in one model's Stan data, in one place  ------------------------------------------------
##
## The alpha vectors are applied per MODEL, in fn_build_stan_data_real(), not in stan_data_base - M3 / M4 pin
## the references perfect and skip them, M5 takes the probit route instead, and only M6-M10 carry the ordinal
## reference alphas. So a flat prior_dirichlet_alpha in stan_data_base is expected and says nothing about what
## a given model was actually fitted with. This reads the model's OWN data list and prints what Stan received.
##
## Call it on a fitted model:      fn_print_all_priors(stan_data_by_model[["M6_imperfect_ord"]], "M6_imperfect_ord")
## or before fitting anything at:  fn_print_all_priors(fn_stan_data_for_model("M6_imperfect_ord"), "M6_imperfect_ord")
##
## -| --------- fn_print_all_priors, restored  ----------------------------------------------------------
##
#' fn_print_all_priors
#' @export
fn_print_all_priors <-  function( stan_data_local,
                                  label = "",
                                  test_labels = NULL,
                                  condition_labels = NULL,
                                  show_alpha_vectors = TRUE,
                                  run_prevalence_prior_check = TRUE,
                                  n_prior_draws = 1000L) {

    if (!is.list(x = stan_data_local)) stop("is.list(x = stan_data_local) is not TRUE")
    if (is.null(x = stan_data_local$n_tests)) stop("!is.null(x = stan_data_local$n_tests) is not TRUE")
    ##
    test_display_names <-  fn_resolve_test_labels( stan_data_local = stan_data_local,
                                                   test_labels = test_labels,
                                                   condition_labels = condition_labels)
    ##
    condition_names <-  fn_resolve_condition_labels( stan_data_local = stan_data_local,
                                                     condition_labels = condition_labels)
    ##
    ## clinical cutoffs as CATEGORY indices; supplied by the caller in a general setting
    cutoff_category <-  if (!is.null(x = stan_data_local$clinical_cutoff_category))
        stan_data_local$clinical_cutoff_category else c(11L, 6L, 11L, 6L)
    ##
    n_binary_tests <-  stan_data_local$n_binary_tests
    ##
    ## Sections number themselves, so switching one off does not leave a gap in the sequence.
    section_counter <-  0L
    ##
    fn_rule <-  function(title) {

        assign("section_counter", section_counter + 1L, envir = parent.env(environment()))
        ##
        cat(sprintf( fmt = "\n%s %d. %s\n",
                     strrep( x = "-",
                             times = 3),
                     section_counter,
                     title))

    }
    ##
    fn_scalar <-  function( name,
                            value,
                            note = "")
        cat(sprintf( fmt = "  %-26s %-30s %s\n",
                     name,
                     paste( format( x = value,
                                    digits = 5),
                            collapse = ", "),
                     note))
    ##
    fn_covariate_label <-  function(covariate_index) {

        labels <-  stan_data_local$covariate_labels
        ##
        if (!is.null(x = labels) && length(x = labels) >= covariate_index && labels[covariate_index] != "")
            labels[covariate_index] else sprintf( fmt = "covariate_%d",
                                                  covariate_index)

    }
    ##
    cat(sprintf( fmt = "\n================ EVERY PRIOR AS PASSED TO STAN: %s ================\n",
                 label))
    cat( sprintf( fmt = "  N = %d   n_pops = %d   binary %d   ordinal %d   perfect refs = %s   cross-loadings = %s\n",
                  stan_data_local$N,
                  stan_data_local$n_pops,
                  n_binary_tests,
                  stan_data_local$n_ordinal_tests,
                  paste( stan_data_local$is_perfect_ref,
                         collapse = ""),
                  paste( stan_data_local$allow_cross_loading,
                         collapse = "")))
    ##
    ## ---- 1. PREVALENCE / ASSOCIATION. Fields the live route does not read are labelled NOT READ.
    ##
    fn_rule(title = "1. CLASS PREVALENCE / ASSOCIATION")
    ##
    using_OR <-  isTRUE(x = stan_data_local$use_OR_prior == 1L)
    using_cond <-  isTRUE(x = stan_data_local$use_cond_prior == 1L)
    using_pop_prev <-  isTRUE(x = stan_data_local$use_pop_prev_prior == 1L)
    ##
    fn_scalar( name = "use_OR_prior",
               value = stan_data_local$use_OR_prior,
               note = if (using_OR) "<- hierarchical logit-normal" else "<- Dirichlet four-cell")
    fn_scalar( name = "use_cond_prior",
               value = stan_data_local$use_cond_prior,
               note = if (using_cond) "<- prior on population Pr(B|A)" else "<- prior on log_OR_par")
    fn_scalar( name = "use_pop_prev_prior",
               value = if (is.null(x = stan_data_local$use_pop_prev_prior)) 0L else stan_data_local$use_pop_prev_prior,
               note = if (using_pop_prev) "<- direct logit-normal on whole-population Pr(A) & Pr(B)" else "<- prior on mu_logit_A & mu_logit_B")
    ##
    if (using_OR) {

        fn_scalar( name = "prior_mu_logit_A_mean",
                   value = stan_data_local$prior_mu_logit_A_mean,
                   note = sprintf( fmt = "= %.4f  [%s]",
                                   plogis(q = stan_data_local$prior_mu_logit_A_mean),
                                   if (using_pop_prev) "WHOLE-POPULATION Pr(A)" else "mu_logit_A"))
        fn_scalar( name = "prior_mu_logit_A_sd",
                   value = stan_data_local$prior_mu_logit_A_sd)
        fn_scalar( name = "prior_mu_logit_B_mean",
                   value = stan_data_local$prior_mu_logit_B_mean,
                   note = sprintf( fmt = "= %.4f  [%s]",
                                   plogis(q = stan_data_local$prior_mu_logit_B_mean),
                                   if (using_pop_prev) "WHOLE-POPULATION Pr(B)" else if (using_cond) "BACKGROUND Pr(B | not A)" else "Pr(B), marginal"))
        fn_scalar( name = "prior_mu_logit_B_sd",
                   value = stan_data_local$prior_mu_logit_B_sd)
        fn_scalar( name = "prior_sigma_logit_sd",
                   value = stan_data_local$prior_sigma_logit_sd,
                   note = "half-normal, BETWEEN-GROUP spread")
        ##
        if (using_cond) {

            achieved <-  plogis(q = stan_data_local$prior_logit_Q_mean + c(-1, 1) * qnorm(p = 0.975) * stan_data_local$prior_logit_Q_sd)
            ##
            fn_scalar( name = "prior_logit_Q_mean",
                       value = stan_data_local$prior_logit_Q_mean,
                       note = sprintf( fmt = "Pr(B|A) median %.4f",
                                       plogis(q = stan_data_local$prior_logit_Q_mean)))
            fn_scalar( name = "prior_logit_Q_sd",
                       value = stan_data_local$prior_logit_Q_sd,
                       note = sprintf( fmt = "-> Pr(B|A) 95%% [%.4f, %.4f]",
                                       achieved[1],
                                       achieved[2]))
            fn_scalar( name = "prior_log_OR_mean",
                       value = stan_data_local$prior_log_OR_mean,
                       note = "NOT READ")
            fn_scalar( name = "prior_log_OR_sd",
                       value = stan_data_local$prior_log_OR_sd,
                       note = "NOT READ")

        } else {
            fn_scalar( name = "prior_log_OR_mean",
                       value = stan_data_local$prior_log_OR_mean)
            fn_scalar( name = "prior_log_OR_sd",
                       value = stan_data_local$prior_log_OR_sd)
        }

    }
    ##
    ## ---- 2. LATENT-SCALE LOCATIONS. For a BINARY test these ARE the accuracy prior.
    ##
    fn_rule(title = "2. LATENT-SCALE LOCATIONS (prior_beta_*)")
    ##
    cat(sprintf( fmt = "  %-13s %-9s %-22s %-22s %s\n",
                 "test",
                 "view",
                 "ABSENT N(mean, sd)",
                 "PRESENT N(mean, sd)",
                 "implied, binary only"))
    ##
    for (test_index in 1:4) {

        is_binary <-  test_index <= n_binary_tests
        ##
        absent_mean <-  stan_data_local$prior_beta_mean[1, test_index]
        absent_sd <-  stan_data_local$prior_beta_sd[1, test_index]
        ##
        present_mean <-  stan_data_local$prior_beta_mean[2, test_index]
        present_sd <-  stan_data_local$prior_beta_sd[2, test_index]
        ##
        implied <-  if (!is_binary) "-" else if (stan_data_local$is_perfect_ref[test_index] == 1L)
            sprintf( fmt = "PERFECT (+/-%.1f)",
                     stan_data_local$perfect_ref_M) else sprintf( fmt = "Se %.3f  Sp %.3f",
                                                                  pnorm(q = present_mean / sqrt(x = 1 + present_sd^2)),
                                                                  pnorm(q = -absent_mean / sqrt(x = 1 + absent_sd^2)))
        ##
        cat( sprintf( fmt = "  %-13s %-9s N(%6.3f, %5.3f)       N(%6.3f, %5.3f)       %s\n",
                      test_display_names[test_index],
                      if (is_binary) "binary" else "ordinal",
                      absent_mean,
                      absent_sd,
                      present_mean,
                      present_sd,
                      implied))

    }
    ##
    if (isTRUE(x = stan_data_local$use_asymmetric_delta_cross_prior == 1L)) {
        fn_scalar( name = "use_asymmetric_delta_cross",
                   value = 1L,
                   note = "<- own-status specific cross-loading mean and SD")
        for (test_index in 1:4) {
            cat( sprintf( fmt = "    %-13s ABSENT N(%6.3f, %5.3f)   PRESENT N(%6.3f, %5.3f)\n",
                          test_display_names[test_index],
                          stan_data_local$prior_delta_cross_mean_by_status[1, test_index],
                          stan_data_local$prior_delta_cross_sd_by_status[1, test_index],
                          stan_data_local$prior_delta_cross_mean_by_status[2, test_index],
                          stan_data_local$prior_delta_cross_sd_by_status[2, test_index]))
        }
    } else {
        fn_scalar( name = "prior_delta_cross_sd",
                   value = stan_data_local$prior_delta_cross_sd,
                   note = "cross-loading SD, per test (centred at 0)")
    }
    if (!is.null(x = stan_data_local$n_cross_cov) && stan_data_local$n_cross_cov > 0L) {
        fn_scalar( name = "n_cross_cov",
                   value = stan_data_local$n_cross_cov,
                   note = "covariate x other-condition cross-loading terms")
        for (cross_cov_index in seq_len(length.out = stan_data_local$n_cross_cov)) {
            cat( sprintf( fmt = "    [%d] test=%s  own=%s  col=%s  N(%6.3f, %5.3f)\n",
                          cross_cov_index,
                          test_display_names[stan_data_local$cross_cov_test[cross_cov_index]],
                          c("absent", "present")[stan_data_local$cross_cov_own_status[cross_cov_index]],
                          fn_covariate_label(covariate_index = stan_data_local$cross_cov_col[cross_cov_index]),
                          stan_data_local$prior_delta_cross_cov_mean[cross_cov_index],
                          stan_data_local$prior_delta_cross_cov_sd[cross_cov_index]))
        }
    }
    ##
    ## ---- 3. ORDINAL CATEGORY PRIORS at each clinical cutoff.
    ##
    fn_rule(title = "3. ORDINAL CATEGORY PRIORS, summarised at each clinical cutoff")
    ##
    if (stan_data_local$n_ordinal_tests == 0L) cat("  no ordinal tests in this view\n") else {

        cat( sprintf( fmt = "  %-13s %-9s %-26s %-12s %-10s %s\n",
                      "test",
                      "quantity",
                      "implied Beta(a, b)",
                      "mean",
                      "min alpha",
                      "95% interval"))
        ##
        for (test_index in 1:4) {

            if (test_index <= n_binary_tests) next
            ##
            ordinal_index <-  test_index - n_binary_tests
            ##
            n_categories <-  stan_data_local$n_cat_per_ord_test[ordinal_index]
            ##
            cutoff <-  cutoff_category[test_index]
            ##
            for (own_status_index in 1:2) {

                is_present <-  own_status_index == 2L
                cutoff_thr <-  cutoff - 1L
                direct_match_idx <-  if (!is.null(x = stan_data_local$use_Se_Sp_prior) &&
                                         stan_data_local$use_Se_Sp_prior == 1L &&
                                         stan_data_local$Se_Sp_prior_type == 4L &&
                                         stan_data_local$n_chosen[own_status_index, ordinal_index] > 0L) {
                    m_chosen <-  stan_data_local$n_chosen[own_status_index, ordinal_index]
                    which(x = stan_data_local$chosen_cutoffs[own_status_index, ordinal_index, seq_len(length.out = m_chosen)] == cutoff_thr)
                } else integer(length = 0L)
                ##
                if (length(x = direct_match_idx) == 1L) {
                    link_mu <-  stan_data_local$prior_Se_Sp_link_mean_SD[own_status_index, ordinal_index, direct_match_idx, 1L]
                    link_sd <-  stan_data_local$prior_Se_Sp_link_mean_SD[own_status_index, ordinal_index, direct_match_idx, 2L]
                    achieved <-  pnorm(q = link_mu + qnorm(p = c(0.025, 0.975)) * link_sd)
                    cat( sprintf( fmt = "  %-13s %-9s Direct N(%6.3f, %5.3f)  %-12.4f %-10s [%.4f, %.4f]\n",
                                  test_display_names[test_index],
                                  if (is_present) "Se" else "Sp",
                                  link_mu,
                                  link_sd,
                                  pnorm(q = link_mu / sqrt(x = 1.0 + link_sd^2)),
                                  "Dir(1)",
                                  achieved[1],
                                  achieved[2]))
                } else {
                    alpha_vector <-  stan_data_local$prior_dirichlet_alpha[own_status_index, seq_len(length.out = n_categories), ordinal_index]
                    alpha_mass_above_cutoff <-  sum(alpha_vector[cutoff:n_categories])
                    alpha_mass_below_cutoff <-  sum(alpha_vector[seq_len(length.out = cutoff - 1L)])
                    ##
                    reported_alpha_mass <-  if (is_present) alpha_mass_above_cutoff else alpha_mass_below_cutoff
                    ##
                    complement_alpha_mass <-  if (is_present) alpha_mass_below_cutoff else alpha_mass_above_cutoff
                    ##
                    achieved <-  qbeta( p = c(0.025, 0.975),
                                        shape1 = reported_alpha_mass,
                                        shape2 = complement_alpha_mass)
                    ##
                    cat( sprintf( fmt = "  %-13s %-9s Beta(%8.3f, %7.3f)    %-12.4f %-10.4g [%.4f, %.4f]%s\n",
                                  test_display_names[test_index],
                                  if (is_present) "Se" else "Sp",
                                  reported_alpha_mass,
                                  complement_alpha_mass,
                                  reported_alpha_mass / (reported_alpha_mass + complement_alpha_mass),
                                  min(alpha_vector),
                                  achieved[1],
                                  achieved[2],
                                  if (isTRUE(x = all.equal( target = range(alpha_vector),
                                                            current = c(1, 1)))) "   <- FLAT" else ""))
                }

            }

        }
        ##
        cat("  Stan also imposes stochastic ordering: these are NOMINAL factors, not the realised prior.\n")
        ##
        if (show_alpha_vectors && !isTRUE(x = stan_data_local$use_Se_Sp_prior == 1L)) for (test_index in 1:4) {

            if (test_index <= n_binary_tests) next
            ##
            ordinal_index <-  test_index - n_binary_tests
            ##
            for (own_status_index in 1:2)
                fn_plot_alpha( alpha_vector = stan_data_local$prior_dirichlet_alpha[
                            own_status_index,
                            seq_len(length.out = stan_data_local$n_cat_per_ord_test[ordinal_index]),
                            ordinal_index
                        ],
                               default_cutoff = cutoff_category[test_index],
                               latent_class = c("absent", "present")[own_status_index],
                               label = test_display_names[test_index])

        }

    }
    ##
    ## ---- 4. COVARIATES, PREVALENCE REGRESSION, CORRELATIONS. Inactive slices suppressed.
    ##
    fn_rule(title = "4. COVARIATES, PREVALENCE REGRESSION AND CORRELATIONS")
    ##
    fn_scalar( name = "n_covs_per_outcome",
               value = stan_data_local$n_covs_per_outcome,
               note = "per test: R_A, R_B, Y_A, Y_B")
    fn_scalar( name = "own-status covariates",
               value = stan_data_local$covariate_effects_by_own_status,
               note =
                if (isTRUE(x = stan_data_local$covariate_effects_by_own_status == 1L)) "separate absent / present" else "one shared effect")
    ##
    n_covariates_max <-  stan_data_local$n_covariates_max
    ##
    fn_active <-  function( own_status_index,
                            covariate_index,
                            test_index) {

        if (isTRUE(x = stan_data_local$is_perfect_ref[test_index] == 1L)) return(FALSE)
        if (is.null(x = stan_data_local$covariate_active)) return(covariate_index <= stan_data_local$n_covs_per_outcome[test_index])
        ##
        stan_data_local$covariate_active[own_status_index, covariate_index, test_index] == 1L

    }
    ##
    cat("\n  accuracy priors, N(mean, sd) as absent / present; inactive slices omitted:\n")
    ##
    for (test_index in 1:4) {

        printable <-  Filter( f = function(covariate_index)
            fn_active( own_status_index = 1L,
                       covariate_index = covariate_index,
                       test_index = test_index) || fn_active( own_status_index = 2L,
                                                              covariate_index = covariate_index,
                                                              test_index = test_index),
                              x = seq_len(length.out = n_covariates_max))
        ##
        if (!length(x = printable)) next
        ##
        cat(sprintf( fmt = "  %s\n",
                     test_display_names[test_index]))
        ##
        for (covariate_index in printable)
            cat( sprintf( fmt = "      %-28s %-22s %s\n",
                          fn_covariate_label(covariate_index = covariate_index),
                          if (fn_active( own_status_index = 1L,
                                         covariate_index = covariate_index,
                                         test_index = test_index))
                             sprintf( fmt = "N(%.2f, %.3f)",
                                      stan_data_local$prior_beta_cov_mean[1, covariate_index, test_index],
                                      stan_data_local$prior_beta_cov_sd[1, covariate_index, test_index]) else "(inactive)",
                          if (fn_active( own_status_index = 2L,
                                         covariate_index = covariate_index,
                                         test_index = test_index))
                             sprintf( fmt = "N(%.2f, %.3f)",
                                      stan_data_local$prior_beta_cov_mean[2, covariate_index, test_index],
                                      stan_data_local$prior_beta_cov_sd[2, covariate_index, test_index]) else "(inactive)"))

    }
    ##
    cat("  A tight ZERO-CENTRED prior asserts the effect is SMALL; it does NOT encode a direction.\n")
    ##
    n_prevalence_covariates <-  if (is.null(x = stan_data_local$n_prevalence_covariates)) 0L else stan_data_local$n_prevalence_covariates
    ##
    if (n_prevalence_covariates > 0L) {

        prevalence_labels <-  stan_data_local$prevalence_covariate_labels
        ##
        cat("\n  prevalence regression (shared coefficients on top of the stratum hierarchy):\n")
        cat( sprintf( fmt = "  %-28s %-20s %s\n",
                      "covariate",
                      sprintf( fmt = "logit Pr(%s)",
                               condition_names[1]),
                      sprintf( fmt = "logit Pr(%s | not %s)",
                               condition_names[2],
                               condition_names[1])))
        ##
        for (prevalence_index in seq_len(length.out = n_prevalence_covariates))
            cat( sprintf( fmt = "  %-28s N(%6.3f, %5.3f)     N(%6.3f, %5.3f)\n",
                          if (!is.null(x = prevalence_labels) && length(x = prevalence_labels) >= prevalence_index)
                             prevalence_labels[prevalence_index] else sprintf(
                             fmt = "prev_covariate_%d",
                             prevalence_index
                         ),
                          stan_data_local$prior_beta_prevalence_A_mean[prevalence_index],
                          stan_data_local$prior_beta_prevalence_A_sd[prevalence_index],
                          stan_data_local$prior_beta_prevalence_B_mean[prevalence_index],
                          stan_data_local$prior_beta_prevalence_B_sd[prevalence_index]))

    } else cat("\n  no prevalence covariates: stratum intercepts only\n")
    ##
    cat("\n  correlations:\n")
    ##
    pooling_mode <-  if (is.null(x = stan_data_local$pool_correlations_across_classes)) 0L else
        as.integer(x = stan_data_local$pool_correlations_across_classes)
    pooling_note <-  if (pooling_mode == 0L) "one free matrix per class" else
        if (pooling_mode == 1L) "Omega[c] = (1-lambda)*global + lambda*component" else
        if (pooling_mode == 2L) "one shared matrix for every class" else
        "class 1 (neither) own matrix, classes 2-4 shared"
    ##
    fn_scalar( name = "pooling across classes",
               value = pooling_mode,
               note = pooling_note)
    ##
    if (pooling_mode == 1L) {
        fn_scalar( name = "prior_LKJ_global",
                   value = stan_data_local$prior_LKJ_global,
                   note = "the shared matrix")
        fn_scalar( name = "prior_LKJ_departure",
                   value = stan_data_local$prior_LKJ_departure,
                   note = "component, toward identity - shrinks correlations too")
        fn_scalar( name = "lambda ~ beta(a, b)",
                   value = c(stan_data_local$prior_lambda_shape_a, stan_data_local$prior_lambda_shape_b),
                   note = sprintf( fmt = "mean %.2f",
                                   stan_data_local$prior_lambda_shape_a /
                            (stan_data_local$prior_lambda_shape_a + stan_data_local$prior_lambda_shape_b)))
    } else if (pooling_mode == 2L) {
        fn_scalar( name = "prior_LKJ_global",
                   value = stan_data_local$prior_LKJ_global,
                   note = "one shared matrix for all classes")
    } else if (pooling_mode == 3L) {
        fn_scalar( name = "prior_LKJ[1]",
                   value = stan_data_local$prior_LKJ[1L, 1L],
                   note = "class 1 (neither) own matrix")
        fn_scalar( name = "prior_LKJ_global",
                   value = stan_data_local$prior_LKJ_global,
                   note = "classes 2-4 shared matrix")
    } else fn_scalar( name = "prior_LKJ",
                      value = unique(x = as.vector(x = stan_data_local$prior_LKJ)),
                      note = "per class")
    ##
    ## Built from test_condition, so the "same condition / cross condition" note is derived rather
    ## than asserted, and stays correct for any test layout.
    pair_list <-  list()
    ##
    for (row_index in 2:stan_data_local$n_tests) for (column_index in 1:(row_index - 1L)) {
        same_condition <-  stan_data_local$test_condition[row_index] == stan_data_local$test_condition[column_index]
        ##
        pair_list[[length(x = pair_list) + 1L]] <-  list( row_index,
                                                          column_index,
                                                          sprintf( fmt = "%s - %s   [%s]",
                                                                   test_display_names[row_index],
                                                                   test_display_names[column_index],
                                                                   if (same_condition) sprintf(
                            fmt = "same condition: %s",
                            condition_names[stan_data_local$test_condition[row_index]]
                        ) else "cross-condition"))
    }
    ##
    cat("\n  per-pair bounds (class 1; these are substantive prior restrictions, not derived facts):\n")
    ##
    for (pair in pair_list) {

        row_index <-  as.integer(x = pair[[1]])
        ##
        column_index <-  as.integer(x = pair[[2]])
        ##
        lower_bound <-  stan_data_local$lb_corr[1, row_index, column_index]
        ##
        if (isTRUE(x = stan_data_local$corr_force_positive == 1L)) lower_bound <-  0
        ##
        is_fixed <-  stan_data_local$known_values_indicator_list[1, row_index, column_index] == 1
        ##
        cat( sprintf( fmt = "    %-56s [%5.2f, %5.2f]%s\n",
                      pair[[3]],
                      lower_bound,
                      stan_data_local$ub_corr[1, row_index, column_index],
                      if (is_fixed) sprintf( fmt = "  FIXED at %.2f",
                                             stan_data_local$known_values_list[1, row_index, column_index]) else ""))

    }
    ##
    cat( sprintf( fmt = "\n  standardisation set: %d rows, weight total %.1f\n",
                  stan_data_local$n_standardisation,
                  sum(stan_data_local$standardisation_weight)))
    ##
    ## ---- 5. The induced prior on the prevalence block, from these exact settings.
    ##
    if (run_prevalence_prior_check) {
        fn_rule(title = "5. INDUCED PRIOR ON THE PREVALENCE / ASSOCIATION BLOCK")
        ##
        fn_prior_check_cond_prevalence( stan_data = stan_data_local,
                                                      n_prior_draws = n_prior_draws)
    }
    ##
    cat(sprintf( fmt = "\n================ end: %s ================\n",
                 label))
    ##
    value_not_printed <- NULL

}


##
## -| --------- EVERY fitted quantity for one model, in one place  ------------------------------------------------
##
## fn_report_fit() prints the headline estimands, the Se/Sp windows and the screen check. This prints the
## STRUCTURAL parameters it leaves out - the per-class correlation matrices, the stratum covariate shifts, the
## per-group prevalences and association, the cutpoints, and the cross-loadings - plus the diagnostic grid.
## Reads only the summary table, so it works on a saved .RDS as well as a live fit.
##
## fn_print_all_posteriors(summary_list[["M6_imperfect_ord"]], stan_data_by_model[["M6_imperfect_ord"]], "M6_imperfect_ord")
##
#' fn_print_all_posteriors
#' @export
fn_print_all_posteriors <-  function( summary_table,
                                      stan_data_local = NULL,
                                      label = "",
                                      ##
                                      test_labels = NULL,
                                      condition_labels = NULL,
                                      ##
                                      show_accuracy = TRUE,
                                      accuracy_window = NULL,
                                      show_cutpoints = TRUE,
                                      ##
                                      show_per_group = TRUE,
                                      show_grid = TRUE,
                                      ##
                                      flag_rhat_above = 1.05,
                                      flag_ess_below = 100) {

    summary_table <-  as.data.frame(x = summary_table)
    ##
    test_display_names <-  fn_resolve_test_labels( stan_data_local = stan_data_local,
                                                   test_labels = test_labels,
                                                   condition_labels = condition_labels)
    ##
    class_labels <-  fn_resolve_class_labels( stan_data_local = stan_data_local,
                                              condition_labels = condition_labels)
    ##
    condition_names <-  fn_resolve_condition_labels( stan_data_local = stan_data_local,
                                                     condition_labels = condition_labels)
    ##
    fn_row <-  function(variable_name) summary_table[summary_table$variable == variable_name,]
    ##
    fn_has <-  function(variable_name) nrow(x = fn_row(variable_name = variable_name)) == 1L
    ##
    fn_median <-  function(variable_name)
        if (fn_has(variable_name = variable_name)) fn_row(variable_name = variable_name)$median else NA_real_
    ##
    fn_interval <-  function( variable_name,
                              digits = 3,
                              multiply_by = 1) {

        row <-  fn_row(variable_name = variable_name)
        ##
        if (nrow(x = row) != 1L) return("-")
        ##
        sprintf( fmt = paste0( "%.",
                               digits,
                               "f [%.",
                               digits,
                               "f, %.",
                               digits,
                               "f]"),
                 multiply_by * row$median,
                 multiply_by * row$`2.5%`,
                 multiply_by * row$`97.5%`)

    }
    ##
    fn_rule <-  function(title)
        cat(sprintf( fmt = "\n%s %s\n",
                     strrep( x = "-",
                             times = 3),
                     title))
    ##
    ## ---- the active mask, exactly as the unified bundle applies it
    ##
    fn_covariate_is_active <-  function( own_status_index,
                                         covariate_index,
                                         test_index) {

        if (is.null(x = stan_data_local)) return(TRUE)
        if (isTRUE(x = stan_data_local$is_perfect_ref[test_index] == 1L)) return(FALSE)
        ##
        if (is.null(x = stan_data_local$covariate_active)) {
            return(covariate_index <= stan_data_local$n_covs_per_outcome[test_index])
        }
        ##
        stan_data_local$covariate_active[own_status_index, covariate_index, test_index] == 1L

    }
    ##
    ## Name resolution: the unified model monitors beta_cov_by_own_status[s,k,t]; the earlier build
    ## reported beta_cov[k,t] / beta_cov_present[k,t]. Whichever is in MAIN_VARS wins.
    fn_covariate_variable <-  function( own_status_index,
                                        covariate_index,
                                        test_index) {

        candidates <-  c( sprintf( fmt = "beta_cov_by_own_status[%d,%d,%d]",
                                   own_status_index,
                                   covariate_index,
                                   test_index),
                          if (own_status_index == 1L) sprintf( fmt = "beta_cov[%d,%d]",
                                                               covariate_index,
                                                               test_index) else sprintf(
                    fmt = "beta_cov_present[%d,%d]",
                    covariate_index,
                    test_index
                ))
        ##
        hit <-  candidates[unlist(sapply( X = candidates,
                                          FUN = fn_has))]
        ##
        if (length(x = hit)) hit[1] else candidates[1]

    }
    ##
    fn_prevalence_variable <-  function( condition_letter,
                                         prevalence_index) {

        candidates <-  sprintf( fmt = c("beta_prevalence_%s_out[%d]", "beta_prevalence_%s[%d]"),
                                condition_letter,
                                prevalence_index)
        ##
        hit <-  candidates[unlist(sapply( X = candidates,
                                          FUN = fn_has))]
        ##
        if (length(x = hit)) hit[1] else candidates[1]

    }
    ##
    fn_covariate_label <-  function(covariate_index) {

        labels <-  stan_data_local$covariate_labels
        ##
        if (!is.null(x = labels) && length(x = labels) >= covariate_index && labels[covariate_index] != "")
            labels[covariate_index] else sprintf( fmt = "covariate_%d",
                                                  covariate_index)

    }
    ##
    n_tests_local <-  if (!is.null(x = stan_data_local)) stan_data_local$n_tests else 4L
    n_class_local <-  if (!is.null(x = stan_data_local)) stan_data_local$n_class else 4L
    ##
    cat(sprintf( fmt = "\n================ FITTED QUANTITIES: %s ================\n",
                 label))
    ##
    if (!is.null(x = stan_data_local)) {
        cat( sprintf( fmt = "  N = %d   n_pops = %d   perfect refs = %s   cross-loadings = %s   own-status covariates = %s\n",
                      stan_data_local$N,
                      stan_data_local$n_pops,
                      paste( stan_data_local$is_perfect_ref,
                             collapse = ""),
                      paste( stan_data_local$allow_cross_loading,
                             collapse = ""),
                      if (isTRUE(x = stan_data_local$covariate_effects_by_own_status == 1L)) "yes" else "no"))
    }
    ##
    ## ---- 1. POPULATION ESTIMANDS. Percentages, since every one of these is a probability.
    ##
    fn_rule(title = "POPULATION ESTIMANDS (as %)")
    ##
    for (variable_name in c( "prev_A_overall", "prev_B_overall",
                             "pi_11_overall", "pi_10_overall", "pi_01_overall", "pi_00_overall",
                             "Pr_B_given_A_overall", "Pr_A_given_B_overall",
                             "pi_11_under_independence_overall"))
        if (fn_has(variable_name = variable_name)) cat( sprintf( fmt = "  %-34s %s\n",
                                                                 variable_name,
                                                                 fn_interval(
                            variable_name = variable_name,
                            digits = 3,
                            multiply_by = 100
                        )))
    ##
    ## The association is NOT a probability, so it stays on its own scale. The lift is shown beside it
    ## because an odds ratio is not an intuitive summary of co-occurrence.
    if (fn_has(variable_name = "log_OR_comorbid_overall")) {

        cat( sprintf( fmt = "  %-34s %s   (log scale, NOT x100)\n",
                      "log_OR_comorbid_overall",
                      fn_interval( variable_name = "log_OR_comorbid_overall",
                                   digits = 3)))
        ##
        lift <-  fn_median(variable_name = "Pr_B_given_A_overall") / fn_median(variable_name = "prev_B_overall")
        ##
        if (is.finite(x = lift)) cat(sprintf( fmt = "  %-34s %.2f x   (Pr(B|A) / Pr(B), median ratio)\n",
                                              "times more likely",
                                              lift))

    }
    ##
    for (variable_name in c("p_refA_pos_overall", "p_refB_pos_overall", "p_ref_both_pos_overall",
                            "Pr_diagnosed_B_given_diagnosed_A_overall", "Pr_diagnosed_A_given_diagnosed_B_overall"))
        if (fn_has(variable_name = variable_name)) cat( sprintf( fmt = "  %-34s %s\n",
                                                                 variable_name,
                                                                 fn_interval(
                            variable_name = variable_name,
                            digits = 3,
                            multiply_by = 100
                        )))
    ##
    ## ---- 2. ACCURACY AT EVERY THRESHOLD. The point of an ordinal DTA model is Se and Sp at ALL
    ## thresholds - the whole ROC curve - not one point on it, so the default prints every
    ## threshold. accuracy_window = k restricts to +/- k raw-score points around the clinical cut.
    ## These are the POPULATION-standardised values: the same quantity in a prior-only run and a
    ## posterior run, so the two are directly comparable.
    if (show_accuracy) {

        fn_rule(title = "ACCURACY, population-standardised (Se and Sp at each threshold)")
        ##
        n_binary_local <-  if (!is.null(x = stan_data_local)) stan_data_local$n_binary_tests else 0L
        ##
        clinical_cut <-  if (!is.null(x = stan_data_local$clinical_cutoff_category))
            stan_data_local$clinical_cutoff_category - 1L else c(10L, 5L, 10L, 5L)
        ##
        for (test_index in seq_len(length.out = n_tests_local)) {

            if (test_index <= n_binary_local) {

                if (isTRUE(x = stan_data_local$is_perfect_ref[test_index] == 1L)) {
                    cat(sprintf( fmt = "  %-24s PERFECT by construction: Se = Sp = 1, no thresholds\n",
                                 test_display_names[test_index]))
                    ##
                    next
                }
                ##
                cat( sprintf( fmt = "  %-24s binary view: Se %s   Sp %s\n",
                              test_display_names[test_index],
                              fn_interval(variable_name = sprintf( fmt = "Se_bin[%d]",
                                                                   test_index)),
                              fn_interval(variable_name = sprintf( fmt = "Sp_bin[%d]",
                                                                   test_index))))
                cat("      (dichotomised at the cut - the ordinal score is not in this model's data)\n")
                ##
                next

            }
            ##
            ordinal_index <-  test_index - n_binary_local
            ##
            n_thresholds <-  stan_data_local$n_thr_per_ord_test[ordinal_index]
            ##
            cut_here <-  clinical_cut[test_index]
            ##
            threshold_set <-  if (is.null(x = accuracy_window)) seq_len(length.out = n_thresholds) else seq.int(
                from = max( 1L,
                            cut_here - accuracy_window),
                to = min( n_thresholds,
                          cut_here + accuracy_window)
            )
            ##
            cat(sprintf( fmt = "  %s   (clinical cut: score >= %d)\n",
                         test_display_names[test_index],
                         cut_here))
            cat(sprintf( fmt = "      %-14s %-26s %s\n",
                         "threshold",
                         "Se",
                         "Sp"))
            ##
            for (threshold_index in threshold_set) {

                sensitivity <-  fn_interval(variable_name = sprintf( fmt = "Se_ord[%d,%d]",
                                                                     ordinal_index,
                                                                     threshold_index))
                ##
                if (sensitivity == "-") next
                ##
                ## -1.0 is the padding sentinel for thresholds beyond this test's range
                if (fn_median(variable_name = sprintf( fmt = "Se_ord[%d,%d]",
                                                       ordinal_index,
                                                       threshold_index)) < -0.5) next
                ##
                cat( sprintf( fmt = "      score >= %-5d%s %-26s %s\n",
                              threshold_index,
                              if (threshold_index == cut_here) " <-" else "   ",
                              sensitivity,
                              fn_interval(variable_name = sprintf( fmt = "Sp_ord[%d,%d]",
                                                                   ordinal_index,
                                                                   threshold_index))))

            }

        }
        ##
        if (!fn_has(variable_name = "Se_ord[1,1]") && !fn_has(variable_name = "Se_bin[1]"))
            cat("  *** nothing printed: add \"Se_ord\", \"Sp_ord\", \"Se_bin\", \"Sp_bin\" to the monitored variables.\n")
        ##
        ## ---- How far the COVARIATE priors move accuracy. Se_ord / Sp_ord are population-
        ## standardised, so every active covariate adds sum_k x_k beta_k to the latent predictor
        ## and the accuracy is averaged over that spread. Wide covariate priors therefore destroy
        ## a tight accuracy prior without touching prior_dirichlet_alpha, and the only visible
        ## symptom is a population Se/Sp far from the stated belief. Quantify it.
        if (!is.null(x = stan_data_local) && any(stan_data_local$n_covs_per_outcome > 0L)) {

            cat("\n      covariate contribution to the latent predictor (prior SD of the shift):\n")
            ##
            for (test_index in seq_len(length.out = n_tests_local)) {

                n_here <-  stan_data_local$n_covs_per_outcome[test_index]
                ##
                if (n_here == 0L) next
                ##
                design <-  matrix( data = stan_data_local$X[test_index, , seq_len(length.out = n_here)],
                                   nrow = stan_data_local$N,
                                   ncol = n_here)
                ##
                for (own_status_index in 1:2) {

                    sd_vector <-  stan_data_local$prior_beta_cov_sd[own_status_index, seq_len(length.out = n_here), test_index]
                    ##
                    active <-  if (is.null(x = stan_data_local$covariate_active)) rep(
                        x = TRUE,
                        times = n_here
                    ) else stan_data_local$covariate_active[own_status_index,
                                                            seq_len(length.out = n_here),
                                                            test_index] == 1L
                    ##
                    shift_sd <-  sqrt(x = as.numeric(x = (design[, active, drop = FALSE]^2) %*% (sd_vector[active]^2)))
                    ##
                    cat( sprintf( fmt = "        %-24s %-8s median %.3f, 90%% of subjects below %.3f\n",
                                  test_display_names[test_index],
                                  c("absent", "present")[own_status_index],
                                  stats::median(x = shift_sd),
                                  stats::quantile( x = shift_sd,
                                                   probs = 0.90)))

                }

            }
            ##
            cat("        A shift SD near 0.4 costs about 0.002 of Sp at a cut with Sp = 0.9975;\n")
            cat("        a shift SD near 1.6 costs about 0.06. Compare the Se / Sp above with the\n")
            cat("        beliefs in fn_print_all_priors: a large gap is usually THIS, not the\n")
            cat("        ordering constraint.\n")

        }

    }
    ##
    ## ---- 3. PER-CLASS CORRELATION MATRICES. A fixed zero and an estimated near-zero look identical
    ## in a point summary, so the free entries are listed again with intervals.
    fn_rule(title = "RESIDUAL CORRELATIONS, Omega[class, i, j]")
    ##
    for (class_index in seq_len(length.out = n_class_local)) {

        cat(sprintf( fmt = "\n  class %d (%s)\n",
                     class_index,
                     class_labels[class_index]))
        ##
        ## column width follows the labels, so long names do not run together
        label_width <-  max( nchar(x = test_display_names[seq_len(length.out = n_tests_local)]),
                             12L) + 2L
        ##
        cat( sprintf( fmt = "    %s %s\n",
                      strrep( x = " ",
                              times = label_width),
                      paste( sprintf( fmt = "%*s",
                                      label_width,
                                      test_display_names[seq_len(length.out = n_tests_local)]),
                             collapse = "")))
        ##
        for (row_index in seq_len(length.out = n_tests_local)) {
            cells <-  unlist(sapply( X = seq_len(length.out = n_tests_local),
                                     FUN = function(column_index) {

                       value <-  fn_median(variable_name = sprintf( fmt = "Omega[%d,%d,%d]",
                                                                    class_index,
                                                                    row_index,
                                                                    column_index))
                       ##
                       if (!is.finite(x = value)) sprintf( fmt = "%*s",
                                                           label_width,
                                                           "-") else sprintf(
                           fmt = "%*.3f",
                           label_width,
                           value
                       )

                   }))
            ##
            cat(sprintf( fmt = "    %-*s %s\n",
                         label_width,
                         test_display_names[row_index],
                         paste( cells,
                                collapse = "")))
        }
        ##
        for (row_index in 2:n_tests_local) for (column_index in 1:(row_index - 1L)) {

            is_free <-  is.null(x = stan_data_local) ||
                stan_data_local$known_values_indicator_list[class_index, row_index, column_index] == 0
            ##
            variable_name <-  sprintf( fmt = "Omega[%d,%d,%d]",
                                       class_index,
                                       row_index,
                                       column_index)
            ##
            if (is_free && fn_has(variable_name = variable_name))
                cat( sprintf( fmt = "      free  %-8s %s\n",
                              sprintf( fmt = "[%d,%d]",
                                       row_index,
                                       column_index),
                              sprintf( fmt = "%-*s %s",
                                       2L * label_width + 3L,
                                       sprintf( fmt = "%s  x  %s",
                                                test_display_names[row_index],
                                                test_display_names[column_index]),
                                       fn_interval( variable_name = variable_name,
                                                    digits = 3))))

        }

    }
    ##
    if (!is.null(x = stan_data_local)) {
        pooling_mode_post <-  if (is.null(x = stan_data_local$pool_correlations_across_classes)) 0L else
            as.integer(x = stan_data_local$pool_correlations_across_classes)
        if (pooling_mode_post == 1L) {
            cat("\n  POOLING: lambda[c] near 0 means class c is pooled toward the global matrix, near 1 that\n")
            cat("  it departs from it. Narrowing reflects the priors as well as information sharing.\n")
            ##
            for (class_index in seq_len(length.out = n_class_local))
                cat( sprintf( fmt = "      lambda[%d] (%-14s) %s\n",
                              class_index,
                              class_labels[class_index],
                              fn_interval(variable_name = sprintf( fmt = "lambda_class[%d]",
                                                                   class_index))))
        } else if (pooling_mode_post == 2L) {
            cat("\n  POOLING (mode 2): one shared correlation matrix across all classes.\n")
        } else if (pooling_mode_post == 3L) {
            cat("\n  POOLING (mode 3): class 1 (neither) own correlation matrix; classes 2-4 share one matrix.\n")
        }
    }
    ##
    ## ---- 3. COVARIATE EFFECTS, by own-status, inactive slices suppressed.
    ##
    fn_rule(title = "COVARIATE EFFECTS (latent scale)")
    ##
    own_status_split <-  is.null(x = stan_data_local) || isTRUE(x = stan_data_local$covariate_effects_by_own_status == 1L)
    ##
    n_covariates_local <-  if (!is.null(x = stan_data_local)) stan_data_local$n_covariates_max else 0L
    ##
    any_printed <-  FALSE
    ##
    for (test_index in seq_len(length.out = n_tests_local)) {

        printable <-  Filter( f = function(covariate_index)
            fn_covariate_is_active( own_status_index = 1L,
                                    covariate_index = covariate_index,
                                    test_index = test_index) ||
                fn_covariate_is_active( own_status_index = 2L,
                                        covariate_index = covariate_index,
                                        test_index = test_index),
                              x = seq_len(length.out = n_covariates_local))
        ##
        if (!length(x = printable)) next
        ##
        any_printed <-  TRUE
        ##
        cat(sprintf( fmt = "  %s\n",
                     test_display_names[test_index]))
        cat( sprintf( fmt = "      %-28s %-26s %s\n",
                      "covariate",
                      "own ABSENT (specificity)",
                      if (own_status_split) "own PRESENT (sensitivity)" else "(shared)"))
        ##
        for (covariate_index in printable)
            cat( sprintf( fmt = "      %-28s %-26s %s\n",
                          fn_covariate_label(covariate_index = covariate_index),
                          if (fn_covariate_is_active( own_status_index = 1L,
                                                      covariate_index = covariate_index,
                                                      test_index = test_index))
                             fn_interval( variable_name = fn_covariate_variable(
                                         own_status_index = 1L,
                                         covariate_index = covariate_index,
                                         test_index = test_index
                                     )) else "(inactive)",
                          if (!own_status_split) "" else if (fn_covariate_is_active(
                             own_status_index = 2L,
                             covariate_index = covariate_index,
                             test_index = test_index
                         ))
                             fn_interval( variable_name = fn_covariate_variable(
                                         own_status_index = 2L,
                                         covariate_index = covariate_index,
                                         test_index = test_index
                                     )) else "(inactive)"))

    }
    ##
    if (!any_printed) cat("  no active accuracy covariates in this model\n")
    ##
    if (any_printed && !fn_has(variable_name = fn_covariate_variable( own_status_index = 1L,
                                                                      covariate_index = 1L,
                                                                      test_index = 1L)))
        cat( "  *** all dashes above: the covariate coefficients are NOT in the monitored variables.\n",
             "      Add \"beta_cov_by_own_status\" to MAIN_VARS (and the prevalence ones if wanted).\n",
             sep = "")
    ##
    n_prevalence_covariates <-  if (!is.null(x = stan_data_local) && !is.null(x = stan_data_local$n_prevalence_covariates))
        stan_data_local$n_prevalence_covariates else 0L
    ##
    if (n_prevalence_covariates > 0L) {

        prevalence_labels <-  stan_data_local$prevalence_covariate_labels
        ##
        cat("\n  PREVALENCE regression, logit scale. Under use_cond_prior = 1 the second column is\n")
        cat("  Pr(BPD | NOT autism), not marginal BPD prevalence. These are conditional associations,\n")
        cat("  not causal effects, and not the population association.\n")
        cat( sprintf( fmt = "      %-28s %-28s %s\n",
                      "covariate",
                      sprintf( fmt = "logit Pr(%s)",
                               condition_names[1]),
                      sprintf( fmt = "logit Pr(%s | not %s)",
                               condition_names[2],
                               condition_names[1])))
        ##
        for (prevalence_index in seq_len(length.out = n_prevalence_covariates)) {
            row_A <-  fn_row(variable_name = fn_prevalence_variable( condition_letter = "A",
                                                                     prevalence_index = prevalence_index))
            ##
            cat( sprintf( fmt = "      %-28s %-28s %s%s\n",
                          if (!is.null(x = prevalence_labels) && length(x = prevalence_labels) >= prevalence_index)
                             prevalence_labels[prevalence_index] else sprintf(
                             fmt = "prev_covariate_%d",
                             prevalence_index
                         ),
                          fn_interval(variable_name = fn_prevalence_variable(
                             condition_letter = "A",
                             prevalence_index = prevalence_index
                         )),
                          fn_interval(variable_name = fn_prevalence_variable(
                             condition_letter = "B",
                             prevalence_index = prevalence_index
                         )),
                          if (nrow(x = row_A) == 1L) sprintf( fmt = "   x%.2f odds on %s",
                                                              exp(x = row_A$median),
                                                              condition_names[1]) else ""))
        }

    }
    ##
    ## ---- 4. CROSS-LOADINGS. Shift when the OTHER condition is present, by own-status.
    ##
    fn_rule(title = "CROSS-LOADINGS, delta_cross_out[own status, test]")
    ##
    if (!is.null(x = stan_data_local) && all(stan_data_local$allow_cross_loading == 0L)) {
        cat("  none allowed in this model (all pinned at 0)\n")
    } else {
        cat(sprintf( fmt = "  %-14s %-28s %s\n",
                     "test",
                     "own ABSENT",
                     "own PRESENT"))
        ##
        for (test_index in seq_len(length.out = n_tests_local))
            cat( sprintf( fmt = "  %-14s %-28s %s\n",
                          test_display_names[test_index],
                          fn_interval( variable_name = sprintf( fmt = "delta_cross_out[1,%d]",
                                                                test_index),
                                       digits = 3),
                          fn_interval( variable_name = sprintf( fmt = "delta_cross_out[2,%d]",
                                                                test_index),
                                       digits = 3)))
    }
    ##
    ## ---- 5. PER-GROUP PREVALENCE. The overall figures are weighted averages of these.
    ##
    if (show_per_group) {

        fn_rule(title = "PER-GROUP (stratum) QUANTITIES, as %")
        ##
        n_pops_local <-  if (!is.null(x = stan_data_local)) stan_data_local$n_pops else 6L
        ##
        target_share <-  if (!is.null(x = stan_data_local))
            100 * stan_data_local$pop_weight / sum(stan_data_local$pop_weight) else rep(
            x = NA_real_,
            times = n_pops_local
        )
        ##
        cat(sprintf( fmt = "  %-5s %-9s %-22s %-22s %-22s\n",
                     "pop",
                     "target %",
                     "prev_A",
                     "prev_B",
                     "Pr(B|A)"))
        ##
        for (group_index in seq_len(length.out = n_pops_local))
            cat( sprintf( fmt = "  %-5d %-9.2f %-22s %-22s %-22s\n",
                          group_index,
                          target_share[group_index],
                          fn_interval( variable_name = sprintf( fmt = "prev_A[%d]",
                                                                group_index),
                                       digits = 3,
                                       multiply_by = 100),
                          fn_interval( variable_name = sprintf( fmt = "prev_B[%d]",
                                                                group_index),
                                       digits = 3,
                                       multiply_by = 100),
                          fn_interval( variable_name = sprintf( fmt = "Pr_B_given_A[%d]",
                                                                group_index),
                                       digits = 3,
                                       multiply_by = 100)))
        ##
        cat("\n  hyperparameters (logit scale):\n")
        ##
        for (variable_name in c("mu_logit_A", "mu_logit_B", "sigma_logit_A", "sigma_logit_B", "log_OR_par"))
            for (candidate in c( variable_name,
                                 paste0( variable_name,
                                         "[1]")))
                if (fn_has(variable_name = candidate)) {
                    cat(sprintf( fmt = "    %-16s %s\n",
                                 variable_name,
                                 fn_interval( variable_name = candidate,
                                              digits = 3)))
                    ##
                    break
                }

    }
    ##
    ## ---- 6. CUTPOINTS, with the ordering check. Own-status covariates mean ordering can reverse at
    ## some covariate profiles even though the ANCHOR is pinned; report it rather than assume it.
    if (show_cutpoints && !is.null(x = stan_data_local) && stan_data_local$n_ordinal_tests > 0L) {

        fn_rule(title = "CUTPOINTS, C_vec_out[own status, k] (present must sit at or below absent AT THE ANCHOR)")
        ##
        first_threshold_index <-  cumsum(x = c( 1L,
                                                head( x = stan_data_local$n_thr_per_ord_test,
                                                      n = -1L)))
        ##
        for (ordinal_test_index in seq_len(length.out = stan_data_local$n_ordinal_tests)) {

            test_index_global <-  ordinal_test_index + stan_data_local$n_binary_tests
            ##
            n_thresholds <-  stan_data_local$n_thr_per_ord_test[ordinal_test_index]
            ##
            absent_values <-  unlist(sapply( X = seq_len(length.out = n_thresholds),
                                             FUN = function(threshold_index)
                       fn_median( variable_name = sprintf( fmt = "C_vec_out[1,%d]",
                                                           first_threshold_index[ordinal_test_index] + threshold_index - 1L))))
            ##
            present_values <-  unlist(sapply( X = seq_len(length.out = n_thresholds),
                                              FUN = function(threshold_index)
                       fn_median( variable_name = sprintf( fmt = "C_vec_out[2,%d]",
                                                           first_threshold_index[ordinal_test_index] + threshold_index - 1L))))
            ##
            cat(sprintf( fmt = "  %s  (%d thresholds)\n",
                         test_display_names[test_index_global],
                         n_thresholds))
            cat(sprintf( fmt = "    absent  %s\n",
                         paste( sprintf( fmt = "%6.2f",
                                         absent_values),
                                collapse = "")))
            cat(sprintf( fmt = "    present %s\n",
                         paste( sprintf( fmt = "%6.2f",
                                         present_values),
                                collapse = "")))
            ##
            violations <-  sum( present_values > absent_values + 1e-8,
                                na.rm = TRUE)
            ##
            if (violations > 0L) cat(sprintf( fmt = "    *** %d threshold(s) violate ordering at the anchor\n",
                                              violations))

        }
        ##
        cat("  Ordering at OTHER covariate profiles is a separate property: the effective separation is\n")
        cat("  d_k + x'(beta_present - beta_absent) + o*(delta_present - delta_absent). Tight priors do\n")
        cat("  not guarantee it stays positive - see the effective-separation report.\n")

    }
    ##
    ## ---- 7. DIAGNOSTIC GRID.
    ##
    if (show_grid && !is.null(x = stan_data_local) && stan_data_local$n_grid_A > 0L) {
        fn_rule( title = sprintf( fmt = "DIAGNOSTIC GRID, as %% (rows = %s cut, cols = %s cut)",
                                  test_display_names[3],
                                  test_display_names[4]))
        ##
        for (quantity_name in c("ppv_A_given_Bneg", "ppv_A_given_Bpos", "ppv_A_ratio_B", "ppv_both_given_bothpos")) {

            if (!fn_has(variable_name = sprintf( fmt = "%s[1,1]",
                                                 quantity_name))) next
            ##
            is_ratio <-  quantity_name == "ppv_A_ratio_B"
            ##
            cat(sprintf( fmt = "\n  %s%s\n",
                         quantity_name,
                         if (is_ratio) "  (a RATIO, not a %)" else ""))
            cat( sprintf( fmt = "    %-8s %s\n",
                          "AQ >=",
                          paste( sprintf( fmt = "%9s",
                                          paste0( "B>=",
                                                  stan_data_local$grid_thr_B)),
                                 collapse = "")))
            ##
            for (grid_index_A in seq_len(length.out = stan_data_local$n_grid_A)) {
                cells <-  unlist(sapply( X = seq_len(length.out = stan_data_local$n_grid_B),
                                         FUN = function(grid_index_B) {

                           value <-  fn_median(variable_name = sprintf( fmt = "%s[%d,%d]",
                                                                        quantity_name,
                                                                        grid_index_A,
                                                                        grid_index_B))
                           ##
                           if (!is.finite(x = value)) "        -" else sprintf(
                               fmt = "%9.2f",
                               if (is_ratio) value else 100 * value
                           )

                       }))
                ##
                cat(sprintf( fmt = "    %-8d %s\n",
                             stan_data_local$grid_thr_A[grid_index_A],
                             paste( cells,
                                    collapse = "")))
            }

        }
    }
    ##
    ## ---- 8. Anything monitored that is still badly behaved.
    ##
    fn_rule(title = "WORST-BEHAVED MONITORED ENTRIES")
    ##
    clinical_gate <- fn_fit_gate(summary_table = summary_table,
                                 stan_data_local = stan_data_local)
    monitored <- summary_table[attr(clinical_gate, "clinical_rows"),
                               c("variable", "rhat", "n_eff", "n_eff_tail", "n_eff_sd")]
    monitored$min_ESS <- pmin(monitored$n_eff, monitored$n_eff_tail, monitored$n_eff_sd)
    flagged <- monitored[!is.finite(monitored$rhat) | monitored$rhat > flag_rhat_above |
                         !is.finite(monitored$min_ESS) | monitored$min_ESS < flag_ess_below, ]
    ##
    if (!nrow(x = flagged)) {
        cat(sprintf( fmt = "  none: every clinical entry has rhat <= %.2f and all three ESS >= %d\n",
                     flag_rhat_above,
                     flag_ess_below))
    } else {

        flagged <- flagged[order(flagged$min_ESS, -flagged$rhat, na.last = FALSE), ]
        ##
        print( x = utils::head( x = as.data.frame(x = flagged),
                                n = 15),
               row.names = FALSE)
        cat(sprintf( fmt = "  %d entry(ies) flagged in total\n",
                     nrow(x = flagged)))

    }
    ##
    cat(sprintf( fmt = "\n================ end: %s ================\n",
                 label))
    ##
    value_not_printed <- summary_table

}
##


# ==== APPLICATION: APMS 2007, all models ====
# > print(app_tbl, row.names = FALSE, right = FALSE)
#  model            target             prev_A                  prev_B                  pi_11                      Pr_B_g_A
#  M3_perfect_CI    phase_one_weighted 0.7830 (0.4977, 1.1771) 0.8036 (0.5031, 1.2744) 0.15510 (0.05132, 0.36144) 19.924 (7.056, 38.771)
#  M4_perfect_dep   phase_one_weighted 0.7241 (0.4511, 1.1004) 0.7276 (0.4447, 1.2500) 0.10169 (0.03222, 0.23695) 14.386 (4.896, 29.594)
#  M5_imperfect_bin phase_one_weighted 0.2674 (0.0962, 0.5774) 0.2204 (0.0859, 0.4727) 0.05351 (0.00981, 0.17689) 20.418 (5.007, 52.814)
#  M6_imperfect_ord phase_one_weighted 0.4564 (0.2211, 0.8220) 0.3056 (0.1504, 0.6100) 0.08328 (0.02111, 0.22778) 18.731 (5.300, 43.935)
#  Pr_A_g_B               log_OR                  xl_YA_abs xl_YB_abs Om34_c1 max_rhat min_ess mins
#  19.669 (6.988, 38.969) 367.82 (242.99, 465.94) 0.00      0.00      0.00    1.014    1000    12.8
#  14.072 (4.377, 31.174) 328.58 (193.99, 435.42) 0.00      0.00      0.21    1.018    803     20.2
#  25.002 (5.259, 65.270) 507.35 (333.36, 700.65) 0.00      0.00      0.21    1.058    104     19.7
#  27.712 (7.599, 59.503) 464.72 (297.65, 617.36) 0.00      0.00      0.21    1.015    652     20.2
#
#
#
#
# ##
# ================================  M6_imperfect_ord  ================================
# $num_divergent
# [1] 0 0 0 0 0 0 0 0
#
# $num_max_treedepth
# [1] 0 0 0 0 0 0 0 0
#
# $ebfmi
# [1] 0.6845460 0.6626132 0.8974967 1.1798984 0.9321186 0.8902056 0.7339191 0.8656975
#
#   20.2 min   max rhat 1.015   min ess_bulk 652   divergences 0
#   prev_A 0.0046 [0.0022, 0.0082]   prev_B 0.0031 [0.0015, 0.0061]   pi_11 0.00083 [0.00021, 0.00228]   Pr(B|A) 0.187   Pr(A|B) 0.277
#   at AQ >= 10 and borderline >= 5 criteria:
#     P(autism | AQ+, BPDscreen-) 0.031 [0.012, 0.058]
#     P(autism | AQ+, BPDscreen+) 0.067 [0.026, 0.134]   ratio 2.21
#     P(both | both screens +)    0.043 [0.011, 0.109]
#
#   ---- Se / Sp near each test's clinical cutoff (+/- 3 raw-score points) ----
#   R_A ADOS      (clinical cut: score >= 10)
#      score >=  7      Se 0.922 [0.818, 0.979]   Sp 0.941 [0.925, 0.957]
#      score >=  8      Se 0.912 [0.802, 0.972]   Sp 0.966 [0.952, 0.976]
#      score >=  9      Se 0.901 [0.790, 0.965]   Sp 0.982 [0.971, 0.991]
#      score >= 10  <-  Se 0.892 [0.785, 0.961]   Sp 0.988 [0.978, 0.996]
#      score >= 11      Se 0.842 [0.719, 0.931]   Sp 0.991 [0.981, 0.997]
#      score >= 12      Se 0.786 [0.655, 0.892]   Sp 0.994 [0.986, 0.999]
#      score >= 13      Se 0.719 [0.581, 0.832]   Sp 0.995 [0.988, 0.999]
#   R_B SCID-BPD  (clinical cut: score >= 5)
#      score >=  2      Se 0.976 [0.889, 0.999]   Sp 0.686 [0.658, 0.714]
#      score >=  3      Se 0.958 [0.862, 0.994]   Sp 0.845 [0.820, 0.866]
#      score >=  4      Se 0.934 [0.830, 0.986]   Sp 0.941 [0.925, 0.955]
#      score >=  5  <-  Se 0.904 [0.788, 0.969]   Sp 0.985 [0.974, 0.992]
#      score >=  6      Se 0.639 [0.497, 0.775]   Sp 0.992 [0.985, 0.997]
#      score >=  7      Se 0.379 [0.238, 0.527]   Sp 1.000 [0.997, 1.000]
#      score >=  8      Se 0.169 [0.081, 0.301]   Sp 1.000 [0.999, 1.000]
#   Y_A AQ-20     (clinical cut: score >= 10)
#      score >=  7      Se 0.870 [0.602, 0.965]   Sp 0.620 [0.610, 0.632]
#      score >=  8      Se 0.850 [0.573, 0.954]   Sp 0.745 [0.735, 0.755]
#      score >=  9      Se 0.816 [0.508, 0.942]   Sp 0.840 [0.832, 0.848]
#      score >= 10  <-  Se 0.806 [0.498, 0.935]   Sp 0.904 [0.897, 0.911]
#      score >= 11      Se 0.674 [0.390, 0.847]   Sp 0.951 [0.945, 0.956]
#      score >= 12      Se 0.540 [0.311, 0.722]   Sp 0.978 [0.975, 0.981]
#      score >= 13      Se 0.466 [0.259, 0.633]   Sp 0.989 [0.986, 0.991]
#   Y_B BPDscr    (clinical cut: score >= 5)
#      score >=  2      Se 0.964 [0.807, 0.998]   Sp 0.729 [0.719, 0.739]
#      score >=  3      Se 0.936 [0.749, 0.992]   Sp 0.843 [0.834, 0.851]
#      score >=  4      Se 0.897 [0.688, 0.984]   Sp 0.905 [0.899, 0.912]
#      score >=  5  <-  Se 0.867 [0.661, 0.972]   Sp 0.942 [0.937, 0.947]
#      score >=  6      Se 0.817 [0.598, 0.955]   Sp 0.969 [0.964, 0.972]
#      score >=  7      Se 0.666 [0.439, 0.864]   Sp 0.986 [0.983, 0.989]
#      score >=  8      Se 0.450 [0.257, 0.702]   Sp 0.995 [0.993, 0.997]
#
#   ---- co-occurrence: MODEL LATENT status vs REFERENCE-THRESHOLD POSITIVITY ----
#   Pr(latent BPD | latent autism)      [latent]      0.187 [0.053, 0.439]
#   Pr(BPD reference + | autism reference +) [reference +]  0.115 [0.064, 0.190]
#   Pr(latent autism | latent BPD)         [latent]      0.277 [0.076, 0.595]
#   Pr(autism reference + | BPD reference +) [reference +]  0.099 [0.054, 0.177]
#   P(ADOS+) 0.0159   P(SCID-BPD+) 0.0184   P(both refs +) 0.001826
#
# ==== OBSERVED / PREDICTED SCREEN COUNTS: M6_imperfect_ord ====
# test pop n_observed n_positive observed_pct predicted_pct count_pred_lo count_pred_hi outside_count_interval prevalence_mean
# Se_mean
# AQ_ge_10   1       6294        546        8.675         8.898           501           622                  FALSE        0.002808
# 0.8676
# AQ_ge_10   2        601         80       13.311        13.172            60            99                  FALSE        0.006496
# 0.9072
# AQ_ge_10   3        158         24       15.190        16.193            15            37                  FALSE        0.020487
# 0.9198
# AQ_ge_10   4        212         40       18.868        17.226            24            50                  FALSE        0.013991
# 0.9288
# AQ_ge_10   5         93         34       36.559        32.560            20            42                  FALSE        0.014148
# 0.9747
# AQ_ge_10   6         19          1        5.263         2.543             0             3                  FALSE        0.134047
# 0.2041
# BPDscreen_ge_5   1       6286        220        3.500         3.517           183           261                  FALSE        0.002180
# 0.7988
# BPDscreen_ge_5   2        601         82       13.644        14.730            68           110                  FALSE        0.007023
# 0.9388
# BPDscreen_ge_5   3        158         49       31.013        26.805            29            57                  FALSE        0.011994
# 0.9738
# BPDscreen_ge_5   4        212         45       21.226        20.113            29            57                  FALSE        0.008296
# 0.9592
# BPDscreen_ge_5   5         93         46       49.462        45.989            31            55                  FALSE        0.008229
# 0.9925
# BPDscreen_ge_5   6          6          0        0.000         5.388             0             2                  FALSE        0.034753
# 0.7378
#   FPR_mean
#  0.0867998
#  0.1266615
#  0.1461352
#  0.1615568
#  0.3162347
#  0.0005157
#  0.0335294
#  0.1417119
#  0.2594567
#  0.1947960
#  0.4554415
#  0.0297322
#   Counts use the actua
#
#
#


#
#
# ============= end: M6_imperfect_ord ================
#
# ================ EVERY PRIOR AS PASSED TO STAN: M6_imperfect_ord ================
#   N = 7403   n_pops = 6   binary tests = 0   ordinal tests = 4   perfect refs = 0000
#   cross-loadings allowed = 0000   corr_force_positive = 0
#
# --- 1. CLASS PREVALENCE / ASSOCIATION
#   use_OR_prior             1                                  <- hierarchical logit-normal route
#   use_cond_prior           1                                  <- prior sits on population Pr(B|A)
#   log_OR_shared            1                                  one association across strata
#   prior_mu_logit_A_mean    -2.9444                            = Pr(A) 0.0500  [autism, marginal]
#   prior_mu_logit_A_sd      0.5                                SD around that mean
#   prior_mu_logit_B_mean    -4.5951                            = 0.0100  [BACKGROUND Pr(B | not A)]
#   prior_mu_logit_B_sd      0.75                               SD around that mean
#   prior_sigma_logit_sd     0.75                               half-normal SD on BETWEEN-GROUP spread (shared by A and B)
#   prior_logit_Q_mean       -1.8318                            Pr(B|A) median 0.1380
#   prior_logit_Q_sd         0.9346                             -> Pr(B|A) central 95% [0.0250, 0.5000]
#   prior_log_OR_mean        0                                  NOT READ (use_cond_prior = 1)
#   prior_log_OR_sd          2                                  NOT READ (use_cond_prior = 1)
#   prior_prev_dirichlet     25,  2,  2,  1                     NOT READ (use_OR_prior = 1)
#
# --- 2. LATENT-SCALE LOCATIONS (prior_beta_*)
#   test          view       ABSENT  N(mean, sd)    PRESENT N(mean, sd)    implied, binary view only
#   R_A ADOS      ordinal    N( 0.000, 1.000)       N( 0.000, 1.000)       -
#   R_B SCID-BPD  ordinal    N( 0.000, 1.000)       N( 0.000, 1.000)       -
#   Y_A AQ-20     ordinal    N( 0.000, 1.000)       N( 0.000, 1.000)       -
#   Y_B BPDscr    ordinal    N( 0.000, 1.000)       N( 0.000, 1.000)       -
#   prior_delta_cross_sd     0.25, 0.25, 0.25, 0.25             cross-loading SD, per test
#
# --- 3. ORDINAL CATEGORY PRIORS (prior_dirichlet_alpha), summarised at each clinical cutoff
#   test          quantity  implied Beta(a, b)         mean         min alpha  95% interval
#   R_A ADOS      Sp        Beta( 498.750,   1.250)    0.9975       0.003678   [0.9916, 0.9999]
#   R_A ADOS      Se        Beta(  45.000,   5.000)    0.9000       0.5        [0.8040, 0.9660]
#   R_B SCID-BPD  Sp        Beta( 498.750,   1.250)    0.9975       0.02724    [0.9916, 0.9999]
#   R_B SCID-BPD  Se        Beta(  36.018,   4.002)    0.9000       0.5        [0.7913, 0.9713]
#   Y_A AQ-20     Sp        Beta(  10.000,  11.000)    0.4762       1          [0.2720, 0.6847]   <- FLAT (alpha = 1 everywhere)
#   Y_A AQ-20     Se        Beta(  28.333,   5.000)    0.8500       0.5        [0.7127, 0.9478]
#   Y_B BPDscr    Sp        Beta(   5.000,   5.000)    0.5000       1          [0.2120, 0.7880]   <- FLAT (alpha = 1 everywhere)
#   Y_B BPDscr    Se        Beta(  14.167,   2.500)    0.8500       0.5        [0.6496, 0.9725]
#   Stan also imposes stochastic ordering, so these are the NOMINAL factors, not the realised prior.
#
#   R_A ADOS [absent class], concentration 500.000, min alpha 0.003678
#   score   0  alpha   85.2969  prior mean p 0.17059  ######################################
#   score   1  alpha   89.2229  prior mean p 0.17845  ########################################
#   score   2  alpha   85.2969  prior mean p 0.17059  ######################################
#   score   3  alpha   74.5253  prior mean p 0.14905  #################################
#   score   4  alpha   59.5096  prior mean p 0.11902  ###########################
#   score   5  alpha   43.4295  prior mean p 0.08686  ###################
#   score   6  alpha   28.9664  prior mean p 0.05793  #############
#   score   7  alpha   17.6571  prior mean p 0.03531  ########
#   score   8  alpha    9.8369  prior mean p 0.01967  ####
#   score   9  alpha    5.0085  prior mean p 0.01002  ##
#   score  10  alpha    0.1854  prior mean p 0.00037  #  <- cutoff
#   score  11  alpha    0.1817  prior mean p 0.00036  #
#   score  12  alpha    0.1711  prior mean p 0.00034  #
#   score  13  alpha    0.1548  prior mean p 0.00031  #
#   score  14  alpha    0.1346  prior mean p 0.00027  #
#   score  15  alpha    0.1124  prior mean p 0.00022  #
#   score  16  alpha    0.0902  prior mean p 0.00018  #
#   score  17  alpha    0.0696  prior mean p 0.00014  #
#   score  18  alpha    0.0515  prior mean p 0.00010  #
#   score  19  alpha    0.0367  prior mean p 0.00007  #
#   score  20  alpha    0.0251  prior mean p 0.00005  #
#   score  21  alpha    0.0165  prior mean p 0.00003  #
#   score  22  alpha    0.0104  prior mean p 0.00002  #
#   score  23  alpha    0.0063  prior mean p 0.00001  #
#   score  24  alpha    0.0037  prior mean p 0.00001  #
#   nominal Sp ~ Beta(498.750, 1.250): mean 0.998, 95% [0.992, 1.000]
#   prior-only Stan draws show the effect of ordering and the other model constraints.
#
#   R_A ADOS [present class], concentration 50.000, min alpha 0.5
#   score   0  alpha    0.5000  prior mean p 0.01000  #####
#   score   1  alpha    0.5000  prior mean p 0.01000  #####
#   score   2  alpha    0.5000  prior mean p 0.01000  #####
#   score   3  alpha    0.5000  prior mean p 0.01000  #####
#   score   4  alpha    0.5000  prior mean p 0.01000  #####
#   score   5  alpha    0.5000  prior mean p 0.01000  #####
#   score   6  alpha    0.5000  prior mean p 0.01000  #####
#   score   7  alpha    0.5000  prior mean p 0.01000  #####
#   score   8  alpha    0.5000  prior mean p 0.01000  #####
#   score   9  alpha    0.5000  prior mean p 0.01000  #####
#   score  10  alpha    2.0339  prior mean p 0.04068  ###################  <- cutoff
#   score  11  alpha    2.5344  prior mean p 0.05069  ########################
#   score  12  alpha    3.0342  prior mean p 0.06068  #############################
#   score  13  alpha    3.4902  prior mean p 0.06980  #################################
#   score  14  alpha    3.8573  prior mean p 0.07715  #####################################
#   score  15  alpha    4.0958  prior mean p 0.08192  #######################################
#   score  16  alpha    4.1785  prior mean p 0.08357  ########################################
#   score  17  alpha    4.0958  prior mean p 0.08192  #######################################
#   score  18  alpha    3.8573  prior mean p 0.07715  #####################################
#   score  19  alpha    3.4902  prior mean p 0.06980  #################################
#   score  20  alpha    3.0342  prior mean p 0.06068  #############################
#   score  21  alpha    2.5344  prior mean p 0.05069  ########################
#   score  22  alpha    2.0339  prior mean p 0.04068  ###################
#   score  23  alpha    1.5682  prior mean p 0.03136  ###############
#   score  24  alpha    1.1618  prior mean p 0.02324  ###########
#   nominal Se ~ Beta(45.000, 5.000): mean 0.900, 95% [0.804, 0.966]
#   prior-only Stan draws show the effect of ordering and the other model constraints.
#
#   R_B SCID-BPD [absent class], concentration 500.000, min alpha 0.02724
#   score   0  alpha  124.1631  prior mean p 0.24833  #################################
#   score   1  alpha  148.6502  prior mean p 0.29730  ########################################
#   score   2  alpha  124.1631  prior mean p 0.24833  #################################
#   score   3  alpha   72.3558  prior mean p 0.14471  ###################
#   score   4  alpha   29.4177  prior mean p 0.05884  ########
#   score   5  alpha    0.4852  prior mean p 0.00097  #  <- cutoff
#   score   6  alpha    0.4053  prior mean p 0.00081  #
#   score   7  alpha    0.2362  prior mean p 0.00047  #
#   score   8  alpha    0.0960  prior mean p 0.00019  #
#   score   9  alpha    0.0272  prior mean p 0.00005  #
#   nominal Sp ~ Beta(498.750, 1.250): mean 0.998, 95% [0.992, 1.000]
#   prior-only Stan draws show the effect of ordering and the other model constraints.
#
#   R_B SCID-BPD [present class], concentration 40.020, min alpha 0.5
#   score   0  alpha    0.5000  prior mean p 0.01249  ##
#   score   1  alpha    0.5928  prior mean p 0.01481  ##
#   score   2  alpha    0.7818  prior mean p 0.01953  ###
#   score   3  alpha    1.0098  prior mean p 0.02523  ####
#   score   4  alpha    1.1176  prior mean p 0.02793  ####
#   score   5  alpha    8.9666  prior mean p 0.22405  #################################  <- cutoff
#   score   6  alpha   10.7350  prior mean p 0.26824  ########################################
#   score   7  alpha    8.9666  prior mean p 0.22405  #################################
#   score   8  alpha    5.2253  prior mean p 0.13057  ###################
#   score   9  alpha    2.1244  prior mean p 0.05308  ########
#   nominal Se ~ Beta(36.018, 4.002): mean 0.900, 95% [0.791, 0.971]
#   prior-only Stan draws show the effect of ordering and the other model constraints.
#
#   Y_A AQ-20 [absent class], concentration 21.000, min alpha 1
#   score   0  alpha    1.0000  prior mean p 0.04762  ########################################
#   score   1  alpha    1.0000  prior mean p 0.04762  ########################################
#   score   2  alpha    1.0000  prior mean p 0.04762  ########################################
#   score   3  alpha    1.0000  prior mean p 0.04762  ########################################
#   score   4  alpha    1.0000  prior mean p 0.04762  ########################################
#   score   5  alpha    1.0000  prior mean p 0.04762  ########################################
#   score   6  alpha    1.0000  prior mean p 0.04762  ########################################
#   score   7  alpha    1.0000  prior mean p 0.04762  ########################################
#   score   8  alpha    1.0000  prior mean p 0.04762  ########################################
#   score   9  alpha    1.0000  prior mean p 0.04762  ########################################
#   score  10  alpha    1.0000  prior mean p 0.04762  ########################################  <- cutoff
#   score  11  alpha    1.0000  prior mean p 0.04762  ########################################
#   score  12  alpha    1.0000  prior mean p 0.04762  ########################################
#   score  13  alpha    1.0000  prior mean p 0.04762  ########################################
#   score  14  alpha    1.0000  prior mean p 0.04762  ########################################
#   score  15  alpha    1.0000  prior mean p 0.04762  ########################################
#   score  16  alpha    1.0000  prior mean p 0.04762  ########################################
#   score  17  alpha    1.0000  prior mean p 0.04762  ########################################
#   score  18  alpha    1.0000  prior mean p 0.04762  ########################################
#   score  19  alpha    1.0000  prior mean p 0.04762  ########################################
#   score  20  alpha    1.0000  prior mean p 0.04762  ########################################
#   nominal Sp ~ Beta(10.000, 11.000): mean 0.476, 95% [0.272, 0.685]
#   prior-only Stan draws show the effect of ordering and the other model constraints.
#
#   Y_A AQ-20 [present class], concentration 33.333, min alpha 0.5
#   score   0  alpha    0.5000  prior mean p 0.01500  ######
#   score   1  alpha    0.5000  prior mean p 0.01500  ######
#   score   2  alpha    0.5000  prior mean p 0.01500  ######
#   score   3  alpha    0.5000  prior mean p 0.01500  ######
#   score   4  alpha    0.5000  prior mean p 0.01500  ######
#   score   5  alpha    0.5000  prior mean p 0.01500  ######
#   score   6  alpha    0.5000  prior mean p 0.01500  ######
#   score   7  alpha    0.5000  prior mean p 0.01500  ######
#   score   8  alpha    0.5000  prior mean p 0.01500  ######
#   score   9  alpha    0.5000  prior mean p 0.01500  ######
#   score  10  alpha    1.9929  prior mean p 0.05979  ######################  <- cutoff
#   score  11  alpha    2.5854  prior mean p 0.07756  #############################
#   score  12  alpha    3.1138  prior mean p 0.09341  ##################################
#   score  13  alpha    3.4813  prior mean p 0.10444  #######################################
#   score  14  alpha    3.6133  prior mean p 0.10840  ########################################
#   score  15  alpha    3.4813  prior mean p 0.10444  #######################################
#   score  16  alpha    3.1138  prior mean p 0.09341  ##################################
#   score  17  alpha    2.5854  prior mean p 0.07756  #############################
#   score  18  alpha    1.9929  prior mean p 0.05979  ######################
#   score  19  alpha    1.4260  prior mean p 0.04278  ################
#   score  20  alpha    0.9472  prior mean p 0.02842  ##########
#   nominal Se ~ Beta(28.333, 5.000): mean 0.850, 95% [0.713, 0.948]
#   prior-only Stan draws show the effect of ordering and the other model constraints.
#
#   Y_B BPDscr [absent class], concentration 10.000, min alpha 1
#   score   0  alpha    1.0000  prior mean p 0.10000  ########################################
#   score   1  alpha    1.0000  prior mean p 0.10000  ########################################
#   score   2  alpha    1.0000  prior mean p 0.10000  ########################################
#   score   3  alpha    1.0000  prior mean p 0.10000  ########################################
#   score   4  alpha    1.0000  prior mean p 0.10000  ########################################
#   score   5  alpha    1.0000  prior mean p 0.10000  ########################################  <- cutoff
#   score   6  alpha    1.0000  prior mean p 0.10000  ########################################
#   score   7  alpha    1.0000  prior mean p 0.10000  ########################################
#   score   8  alpha    1.0000  prior mean p 0.10000  ########################################
#   score   9  alpha    1.0000  prior mean p 0.10000  ########################################
#   nominal Sp ~ Beta(5.000, 5.000): mean 0.500, 95% [0.212, 0.788]
#   prior-only Stan draws show the effect of ordering and the other model constraints.
#
#   Y_B BPDscr [present class], concentration 16.667, min alpha 0.5
#   score   0  alpha    0.5000  prior mean p 0.03000  #####
#   score   1  alpha    0.5000  prior mean p 0.03000  #####
#   score   2  alpha    0.5000  prior mean p 0.03000  #####
#   score   3  alpha    0.5000  prior mean p 0.03000  #####
#   score   4  alpha    0.5000  prior mean p 0.03000  #####
#   score   5  alpha    0.8356  prior mean p 0.05014  ########  <- cutoff
#   score   6  alpha    2.0552  prior mean p 0.12331  ###################
#   score   7  alpha    3.5268  prior mean p 0.21161  #################################
#   score   8  alpha    4.2223  prior mean p 0.25334  ########################################
#   score   9  alpha    3.5268  prior mean p 0.21161  #################################
#   nominal Se ~ Beta(14.167, 2.500): mean 0.850, 95% [0.650, 0.972]
#   prior-only Stan draws show the effect of ordering and the other model constraints.
#
# --- 4. STRATUM COVARIATES AND CORRELATIONS
#   n_covs_per_outcome       0, 0, 5, 5                         per test: R_A, R_B, Y_A, Y_B
#   prior_beta_cov_mean      0, 0                               range across all entries
#   prior_beta_cov_sd        0.5, 0.5                           range across all entries
#   prior_LKJ                4                                  LKJ shape, per class
#   free correlations        24                                 summed across all classes
#   lb_corr / ub_corr        -0.5,  1.0                         declared bounds
#
# --- 5. INDUCED PRIOR ON THE PREVALENCE / ASSOCIATION BLOCK
#
# ---- induced prior on the prevalence / association block (conditional Pr(B | A) route, 100000 draws) W----
#                           2.5%   50% 97.5%
# prev_A_overall            1.34  5.18 22.51
# prev_B_overall (marginal) 0.52  2.03  9.39
# Pr(B | not A) overall     0.18  1.06  7.31
# pi_11_overall             0.08  0.70  4.98
# pi_01_overall (NOT A, B)  0.17  0.98  6.82
# pi_10_overall (A, NOT B)  1.05  4.25 18.94
# Pr(B | A) overall         2.49 13.80 49.85
# Pr(A | B) overall         3.81 40.96 91.68
# times more likely         1.01  6.90 24.55
# log_OR implied            0.02  2.73  5.39
#
#   implied MARGINAL BPD prevalence, prior median 0.02035, against a background centre of 0.01000
#   stated lower endpoint 0.02500; share of prior draws whose Frechet ceiling falls below it: 0.01%
#   Under the odds-ratio route those draws could not reach that endpoint at any odds ratio;
#   here the background parameterisation has no ceiling, so the belief is reproduced exactly.
#   These are the prevalence priors only. The cutpoint, stochastic-ordering and accuracy
#   priors are NOT represented here; use RUN_PRIOR_CHECK for the model's actual prior draws.
#
# ================ end: M6_imperfect_ord ================
# > choose(4, 2)
#
#
#
# ## w/ priors:
#
#
#
# fn_print_all_priors(stan_data_by_model[["M6_imperfect_ord"]], "M6_imperfect_ord")           ## after a fit
# fn_print_all_priors(fn_stan_data_for_model("M6_imperfect_ord"), "M6_imperfect_ord")         ## before fitting
#

#
#
# fn_print_all_posteriors(summary_list[["M6_imperfect_ord"]],
#                         stan_data_by_model[["M6_imperfect_ord"]],
#                         "M6_imperfect_ord")
#
#
#
#
#
#


fn_build_standardisation_set <-  function( stan_data,
                                           survey_weight,
                                           collapse_to_unique_patterns = TRUE,
                                           max_patterns_before_warning = 2000L,
                                           verbose = TRUE) {

    stan_data_local <-  stan_data
    ##
    N <-  stan_data_local$N
    ##
    if (!(length(x = survey_weight) == N)) stop("length(x = survey_weight) == N is not TRUE")
    if (!all(is.finite(x = survey_weight))) stop("all(is.finite(x = survey_weight)) is not TRUE")
    if (!all(survey_weight > 0)) stop("all(survey_weight > 0) is not TRUE")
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
    if (!(length(x = standardisation_index) == length(x = standardisation_weight))) stop("length(x = standardisation_index) == length(x = standardisation_weight) is not TRUE")
    if (!all(standardisation_index >= 1L)) stop("all(standardisation_index >= 1L) is not TRUE")
    if (!all(standardisation_index <= N)) stop("all(standardisation_index <= N) is not TRUE")
    if (!all(is.finite(x = standardisation_weight))) stop("all(is.finite(x = standardisation_weight)) is not TRUE")
    if (!all(standardisation_weight > 0)) stop("all(standardisation_weight > 0) is not TRUE")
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
        ## collapsing must not move the weighted covariate means - a cheap check that the key was complete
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
##
fn_prior_check_cond_prevalence <-  function( stan_data,
                                             n_prior_draws = 1000L,
                                             CI_level = .95,
                                             seed = 1L,
                                             verbose = TRUE) {

    if (stan_data$use_OR_prior != 1L) return(value_not_printed <- NULL)
    ##
    had_random_seed <-  exists( x = ".Random.seed",
                                where = .GlobalEnv,
                                inherits = FALSE)
    ##
    if (had_random_seed) saved_random_seed <-  get( x = ".Random.seed",
                                                    pos = .GlobalEnv)
    ##
    tryCatch({
        ##
        set.seed(seed = seed)
        ##
        standardisation_row_indices <-  stan_data$standardisation_index
        standardisation_weights <-  stan_data$standardisation_weight / sum(stan_data$standardisation_weight)
        ##
        prevalence_design_matrix <-  stan_data$X_prevalence[standardisation_row_indices, , drop = FALSE]
        ##
        groups <-  stan_data$pop[standardisation_row_indices]
        ##
        n_groups <-  stan_data$n_pops
        ##
        prior_draws <-  matrix( data = NA_real_,
                                nrow = n_prior_draws,
                                ncol = 10L,
                                dimnames = list( NULL,
                                                 c( "prev_A_overall", "prev_B_overall",
                                                    "Pr_B_not_A",
                                                    "pi_11", "pi_01", "pi_10",
                                                    "Pr_B_given_A", "Pr_A_given_B",
                                                    "times_more_likely", "log_OR")))
        ##
        using_pop_prev_prior <-  isTRUE(x = stan_data$use_pop_prev_prior == 1L)
        n_frechet_rejected <-  0L
        ##
        for (draw_index in seq_len(length.out = n_prior_draws)) {

            offset_A <-  abs(x = rnorm( n = 1,
                                        mean = 0,
                                        sd = stan_data$prior_sigma_logit_sd)) * rnorm(n = n_groups)[groups]
            offset_B <-  abs(x = rnorm( n = 1,
                                        mean = 0,
                                        sd = stan_data$prior_sigma_logit_sd)) * rnorm(n = n_groups)[groups]
            ##
            if (ncol(x = prevalence_design_matrix)) {
                offset_A <-  offset_A + as.vector( x = prevalence_design_matrix %*% rnorm(
                            n = ncol(x = prevalence_design_matrix),
                            mean = stan_data$prior_beta_prevalence_A_mean,
                            sd = stan_data$prior_beta_prevalence_A_sd
                        ))
                offset_B <-  offset_B + as.vector( x = prevalence_design_matrix %*% rnorm(
                            n = ncol(x = prevalence_design_matrix),
                            mean = stan_data$prior_beta_prevalence_B_mean,
                            sd = stan_data$prior_beta_prevalence_B_sd
                        ))
            }
            ##
            if (using_pop_prev_prior) {

                if (!all(stan_data$use_cond_prior == 1L)) stop("stan_data$use_cond_prior == 1L is not TRUE")
                ##
                ## Draw (prev_A, prev_B, Q) directly from their logit-normal priors, rejecting draws outside
                ## the Frechet-feasible set 0 < Pr(B | not A) < 1, then invert uniquely to (mu_A, mu_B, log_OR):
                repeat {
                    target_prev_A <-  plogis(q = rnorm( n = 1,
                                                        mean = stan_data$prior_mu_logit_A_mean,
                                                        sd = stan_data$prior_mu_logit_A_sd))
                    target_prev_B <-  plogis(q = rnorm( n = 1,
                                                        mean = stan_data$prior_mu_logit_B_mean,
                                                        sd = stan_data$prior_mu_logit_B_sd))
                    conditional_prevalence <-  plogis(q = rnorm( n = 1,
                                                                 mean = stan_data$prior_logit_Q_mean,
                                                                 sd = stan_data$prior_logit_Q_sd))
                    target_background_B <-  (target_prev_B - target_prev_A * conditional_prevalence) / (1.0 - target_prev_A)
                    if (is.finite(x = target_background_B) && target_background_B > 1e-12 && target_background_B < 1.0 - 1e-12) break
                    n_frechet_rejected <-  n_frechet_rejected + 1L
                }
                ##
                mu_A_root <-  uniroot( f = function(mu_candidate) sum(standardisation_weights * plogis(q = mu_candidate + offset_A)) - target_prev_A,
                                       interval = c(qlogis(p = target_prev_A) - max(offset_A) - 1,
                                                    qlogis(p = target_prev_A) - min(offset_A) + 1),
                                       tol = 1e-10)$root
                linear_predictor_A <-  mu_A_root + offset_A
                prevalence_A_by_profile <-  plogis(q = linear_predictor_A)
                prevalence_A_overall <-  sum(standardisation_weights * prevalence_A_by_profile)
                ##
                mu_B_root <-  uniroot( f = function(mu_candidate) sum(standardisation_weights * (1.0 - prevalence_A_by_profile) * plogis(q = mu_candidate + offset_B)) /
                                           (1.0 - prevalence_A_overall) - target_background_B,
                                       interval = c(qlogis(p = target_background_B) - max(offset_B) - 1,
                                                    qlogis(p = target_background_B) - min(offset_B) + 1),
                                       tol = 1e-10)$root
                linear_predictor_B <-  mu_B_root + offset_B
                ##
                fn_conditional_prevalence_gap <-  function(association_parameter)
                    sum(standardisation_weights * prevalence_A_by_profile * plogis(q = linear_predictor_B + association_parameter)) /
                        prevalence_A_overall -
                        conditional_prevalence
                ##
                association_parameter <-  uniroot( f = fn_conditional_prevalence_gap,
                                                   interval = c(qlogis(p = conditional_prevalence) - max(linear_predictor_B) - 1,
                                                                qlogis(p = conditional_prevalence) - min(linear_predictor_B) + 1),
                                                   tol = 1e-10)$root
                ##
                background_B_by_profile <-  plogis(q = linear_predictor_B)
                joint_prevalence_by_profile <-  prevalence_A_by_profile * plogis(q = linear_predictor_B + association_parameter)
                prevalence_B_by_profile <-  joint_prevalence_by_profile + (1 - prevalence_A_by_profile) * background_B_by_profile

            } else {

                linear_predictor_A <-  rnorm( n = 1,
                                              mean = stan_data$prior_mu_logit_A_mean,
                                              sd = stan_data$prior_mu_logit_A_sd) + offset_A
                linear_predictor_B <-  rnorm( n = 1,
                                              mean = stan_data$prior_mu_logit_B_mean,
                                              sd = stan_data$prior_mu_logit_B_sd) + offset_B
                ##
                prevalence_A_by_profile <-  plogis(q = linear_predictor_A)
                prevalence_A_overall <-  sum(standardisation_weights * prevalence_A_by_profile)
                ##
                if (stan_data$use_cond_prior == 1L) {

                    conditional_prevalence <-  plogis(q = rnorm( n = 1,
                                                                 mean = stan_data$prior_logit_Q_mean,
                                                                 sd = stan_data$prior_logit_Q_sd))
                    ##
                    fn_conditional_prevalence_gap <-  function(association_parameter)
                        sum(standardisation_weights * prevalence_A_by_profile * plogis(q = linear_predictor_B + association_parameter)) /
                            prevalence_A_overall -
                            conditional_prevalence
                    ##
                    association_parameter <-  uniroot( f = fn_conditional_prevalence_gap,
                                                       interval = c(qlogis(p = conditional_prevalence) - max(linear_predictor_B) - 1,
                                                                    qlogis(p = conditional_prevalence) - min(linear_predictor_B) + 1),
                                                       tol = 1e-10)$root
                    ##
                    background_B_by_profile <-  plogis(q = linear_predictor_B)
                    ##
                    joint_prevalence_by_profile <-  prevalence_A_by_profile * plogis(q = linear_predictor_B + association_parameter)
                    ##
                    prevalence_B_by_profile <-  joint_prevalence_by_profile + (1 - prevalence_A_by_profile) * background_B_by_profile

                } else {

                    association_parameter <-  rnorm( n = if (stan_data$log_OR_shared == 1L) 1L else n_groups,
                                                     mean = stan_data$prior_log_OR_mean,
                                                     sd = stan_data$prior_log_OR_sd)
                    ##
                    prevalence_B_by_profile <-  plogis(q = linear_predictor_B)
                    ##
                    joint_prevalence_by_profile <-  fn_plackett_p11_stable( prev_A = prevalence_A_by_profile,
                                                                            prev_B = prevalence_B_by_profile,
                                                                            odds_ratio = exp(
                                x = if (length(x = association_parameter) == 1L) association_parameter else association_parameter[groups]
                            ))
                    ##
                    background_B_by_profile <-  (prevalence_B_by_profile - joint_prevalence_by_profile) / (1 - prevalence_A_by_profile)

                }

            }
            ##
            prevalence_B_overall <-  sum(standardisation_weights * prevalence_B_by_profile)
            ##
            joint_prevalence_overall <-  sum(standardisation_weights * joint_prevalence_by_profile)
            ##
            prior_draws[draw_index,] <-  c( prevalence_A_overall,
                                            prevalence_B_overall,
                                            sum(standardisation_weights * (1 - prevalence_A_by_profile) * background_B_by_profile) / sum(
                        standardisation_weights * (1 - prevalence_A_by_profile)
                    ),
                                            joint_prevalence_overall,
                                            prevalence_B_overall - joint_prevalence_overall,
                                            prevalence_A_overall - joint_prevalence_overall,
                                            joint_prevalence_overall / prevalence_A_overall,
                                            joint_prevalence_overall / prevalence_B_overall,
                                            (joint_prevalence_overall / prevalence_A_overall) / prevalence_B_overall,
                                            if (length(x = association_parameter) == 1L) association_parameter else log(
                        x = joint_prevalence_overall
                    ) + log(x = 1 - prevalence_A_overall - prevalence_B_overall + joint_prevalence_overall) - log(
                        x = prevalence_A_overall - joint_prevalence_overall
                    ) - log(x = prevalence_B_overall - joint_prevalence_overall))

        }
        ##
        quantile_probs <-  c((1 - CI_level) / 2, .5, (1 + CI_level) / 2)
        ##
        summary_table <-  t(x = apply( X = prior_draws,
                                       MARGIN = 2,
                                       FUN = quantile,
                                       probs = quantile_probs))
        ##
        summary_table[1:8,] <-  100 * summary_table[1:8,]
        ##
        if (verbose) {
            cat("\nActual weighted regression prevalence prior; probabilities in %, ratios/log OR unscaled.\n")
            if (using_pop_prev_prior && n_frechet_rejected > 0L) {
                cat(sprintf( fmt = "  (Frechet-infeasible draws rejected: %d of %d total proposals, %.3f%%)\n",
                             n_frechet_rejected,
                             n_prior_draws + n_frechet_rejected,
                             100.0 * n_frechet_rejected / (n_prior_draws + n_frechet_rejected)))
            }
            print(x = round( x = summary_table,
                             digits = 4))
        }
        ##
        value_not_printed <- list( summary_table = summary_table,
                             prev_A_overall = prior_draws[, 1],
                             prev_B_overall = prior_draws[, 2],
                             Pr_B_given_A_overall = prior_draws[, 7],
                             log_OR_draw = prior_draws[, 10])
    }, finally = if (had_random_seed) assign( x = ".Random.seed",
                                                 value = saved_random_seed,
                                                 pos = .GlobalEnv) else if (exists(
                x = ".Random.seed",
                where = .GlobalEnv,
                inherits = FALSE
            )) rm( ".Random.seed",
                   envir = .GlobalEnv))
}
##
fn_subset_stan_data_v2 <-  function( stan_data,
                                     ...,
                                     survey_weight = NULL) {

    if (!is.null(x = survey_weight)) stan_data <-  fn_complete_stan_data(
        stan_data = stan_data,
        survey_weight = survey_weight
    )
    ##
    fn_subset_stan_data( stan_data = stan_data,
                         ...)

}
##
## -| --------- fn_stan_input: strip the new label metadata too  -----------------------------------
##
## test_labels / condition_labels / clinical_cutoff_category are R-side reporting metadata. The
## bundle's fn_stan_input() already refuses non-numeric fields, so they must be in the strip list
## or every sample() call errors.
##
#' fn_stan_input
#' @export
fn_stan_input <-  function(stan_data) {

    ## Read older saved data through the renamed interface without changing its chunk-size value.
    if (is.null(x = stan_data$chunk_size) && !is.null(x = stan_data$grainsize)) {
        stan_data$chunk_size <-  stan_data$grainsize
    }
    stan_data$grainsize <-  NULL


    metadata <-  c( "covariate_labels", "prevalence_covariate_labels", "covariate_profile", "subset_row_index", "kept_row_index",
                    "target_row_weight", "test_labels", "condition_labels", "clinical_cutoff_category",
                    ##
                    ## ---- fn_attach_accuracy_priors() carriers: R-side inputs to the per-model prior
                    ## construction, consumed by fn_build_stan_data_real() and not declared in the Stan
                    ## data block. prior_dirichlet_alpha and prior_beta_mean / _sd are the Stan-facing
                    ## RESULTS and of course stay:
                    "prior_binary_ref_beta_mean", "prior_binary_ref_beta_sd", "alpha_floor_min",
                    "accuracy_priors_attached", "cross_loading_prior_attached")
    ##
    stan_data_numeric <-  stan_data[setdiff( x = names(x = stan_data),
                                             y = metadata)]
    ##
    non_numeric_field_names <-  names(x = stan_data_numeric)[!unlist(sapply( X = stan_data_numeric,
                                                                             FUN = function(field_value)
                       is.numeric(x = field_value) || is.logical(x = field_value)))]
    ##
    if (length(x = non_numeric_field_names)) stop( "Non-numeric metadata must not enter Stan JSON: ",
                                                   paste( non_numeric_field_names,
                                                          collapse = ", "))
    ##
    stan_data_numeric

}
