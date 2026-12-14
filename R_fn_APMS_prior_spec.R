##
## -| --------- APMS 2007: the ONE accuracy-prior specification, shared by every bridge
##  ---------------------------------------------
##
## Both bridges (cmdstanr: R_bridge_APMS2007_styled.R; BayesMVP: R_bridge_APMS2007_BayesMVP.R)
## used to carry their own copy of the ALPHA_PRESENT / ALPHA_ABSENT / binary-reference blocks,
## and the copies drifted (different targets, floors, shapes and concentrations). For an
## algorithm-efficiency comparison the two fits must use IDENTICAL priors, so the specification
## lives here, once, and each bridge calls fn_APMS_accuracy_prior_spec() and passes the pieces
## on explicitly. Nothing in here reads the global environment.
##
## UNITS: shape_centre and default_cutoff are CATEGORY indices (1 = raw score 0).
##
## shape_kind = "plateau" (present class): normal rise to the centre, then FLAT to the maximum
## score - a true case scores at least around the centre and anywhere above is equally plausible.
## For the absent classes with centre 1 (raw 0) bell and plateau coincide, so bell is kept.
##
## shape_join = "smooth" lays ONE shape across all categories and solves its width for the target,
## instead of shaping the two sides of the cutoff independently and rescaling each.
##
## Requires fn_alpha_from_target() and fn_probit_prior_from_target() from
## R_fn_sim_4class_joint_LC_MVOP_data.R to be sourced first (they are passed in explicitly).
##
#' fn_APMS_accuracy_prior_spec
#'
#' @param fn_alpha_from_target        the induced-Dirichlet builder (explicit, not looked up).
#' @param fn_probit_prior_from_target the probit-normal builder for the M5 binary references.
#' @param verbose                     print the alpha vectors.
#' @param plot                        also draw them with fn_plot_alpha (must be supplied if TRUE).
#' @param fn_plot_alpha               the plotting helper, only used when plot = TRUE.
#' @param ALPHA_PRESENT_set_in_the_bridge the present-class priors set in a bridge (a list as ALPHA_PRESENT
#'                                        below), used instead of the ones below; NULL = the ones below.
#' @param ALPHA_ABSENT_set_in_the_bridge  the absent-class priors set in a bridge (a list as ALPHA_ABSENT
#'                                        below), used instead of the ones below; NULL = the ones below.
#'
#' @param sex_female_weighted_mean     phase-one survey-weighted mean of sex_female (from
#'                                     covariate_weighted_means[["sex_female"]]); used to shift the
#'                                     centred cross-loading mean so men = 0.8 and women = 1.4.
#'
#' @return list(ALPHA_PRESENT, ALPHA_ABSENT, DIRECT_SE_SP_PRIOR, POP_PREV_PRIOR,
#'              CROSS_LOADING_PRIOR, REF_ASD_Se_binary_prior, REF_ASD_Sp_binary_prior,
#'              REF_BPD_Se_binary_prior, REF_BPD_Sp_binary_prior, ALPHA_FLOOR_MIN,
#'              GRID_THR_A, GRID_THR_B, PRIOR_BETA_COV_SD, spec_version)
#' @export
fn_APMS_accuracy_prior_spec <-  function( fn_alpha_from_target,
                                          fn_probit_prior_from_target,
                                          verbose = TRUE,
                                          plot = FALSE,
                                          ALPHA_PRESENT_set_in_the_bridge = NULL,
                                          ALPHA_ABSENT_set_in_the_bridge = NULL,
                                          fn_plot_alpha = TRUE,
                                          sex_female_weighted_mean = NULL
) {
    ##
    ## ---- Top-level prior switches (flip to 0L here to revert to the previous prior route):
    ##
    USE_POP_PREV_PRIOR <-  1L
    USE_ASYMMETRIC_DELTA_CROSS_PRIOR <-  1L
    ##
    fn_logit_normal_from_interval_ends <-  function(lower_probability,
                                                    upper_probability) {
        if (!is.numeric(x = lower_probability)) stop("is.numeric(x = lower_probability) is not TRUE")
        if (!is.numeric(x = upper_probability)) stop("is.numeric(x = upper_probability) is not TRUE")
        if (!(length(x = lower_probability) == 1L)) stop("length(x = lower_probability) == 1L is not TRUE")
        if (!(length(x = upper_probability) == 1L)) stop("length(x = upper_probability) == 1L is not TRUE")
        if (!all(lower_probability > 0)) stop("lower_probability > 0 is not TRUE")
        if (!all(upper_probability < 1)) stop("upper_probability < 1 is not TRUE")
        if (!all(lower_probability < upper_probability)) stop("lower_probability < upper_probability is not TRUE")
        logit_lower <-  qlogis(p = lower_probability)
        logit_upper <-  qlogis(p = upper_probability)
        logit_mean  <-  0.5 * (logit_lower + logit_upper)
        logit_sd    <-  (logit_upper - logit_lower) / (2.0 * qnorm(p = 0.975))
        list( logit_mean = logit_mean,
              logit_sd = logit_sd,
              median = plogis(q = logit_mean),
              achieved_interval = plogis(q = logit_mean + qnorm(p = c(0.025, 0.975)) * logit_sd))
    }
    ##
    fn_logit_normal_from_mean_and_interval_ends <-  function(target_mean,
                                                             lower_probability,
                                                             upper_probability) {
        if (!is.numeric(x = target_mean)) stop("is.numeric(x = target_mean) is not TRUE")
        if (!is.numeric(x = lower_probability)) stop("is.numeric(x = lower_probability) is not TRUE")
        if (!is.numeric(x = upper_probability)) stop("is.numeric(x = upper_probability) is not TRUE")
        if (!(length(x = target_mean) == 1L)) stop("length(x = target_mean) == 1L is not TRUE")
        if (!(length(x = lower_probability) == 1L)) stop("length(x = lower_probability) == 1L is not TRUE")
        if (!(length(x = upper_probability) == 1L)) stop("length(x = upper_probability) == 1L is not TRUE")
        if (!all(target_mean > 0)) stop("target_mean > 0 is not TRUE")
        if (!all(target_mean < 1)) stop("target_mean < 1 is not TRUE")
        if (!all(lower_probability > 0)) stop("lower_probability > 0 is not TRUE")
        if (!all(upper_probability < 1)) stop("upper_probability < 1 is not TRUE")
        if (!all(lower_probability < upper_probability)) stop("lower_probability < upper_probability is not TRUE")
        logit_sd <-  (qlogis(p = upper_probability) - qlogis(p = lower_probability)) / (2.0 * qnorm(p = 0.975))
        expected_probability <-  function(logit_mean_candidate) {
            integrate( f = function(z) plogis(q = logit_mean_candidate + logit_sd * z) * dnorm(x = z),
                       lower = -10.0,
                       upper = 10.0,
                       rel.tol = 1e-12)$value
        }
        logit_mean <-  uniroot( f = function(logit_mean_candidate) expected_probability(logit_mean_candidate) - target_mean,
                                interval = c(qlogis(p = target_mean) - 5.0, qlogis(p = target_mean) + 5.0),
                                tol = 1e-12)$root
        list( logit_mean = logit_mean,
              logit_sd = logit_sd,
              mean = expected_probability(logit_mean),
              median = plogis(q = logit_mean),
              achieved_interval = plogis(q = logit_mean + qnorm(p = c(0.025, 0.975)) * logit_sd))
    }
    ##
    if (!is.function(x = fn_alpha_from_target)) stop("is.function(x = fn_alpha_from_target) is not TRUE")
    if (!is.function(x = fn_probit_prior_from_target)) stop("is.function(x = fn_probit_prior_from_target) is not TRUE")
    ##
    if (plot &&
        !is.function(x = fn_plot_alpha)) stop("fn_APMS_accuracy_prior_spec: plot = TRUE needs fn_plot_alpha.")
    ##
    ## ---- PRESENT class (sensitivity side): references strong (C = 200), screens weaker (C = 50).
    ##
    # ALPHA_PRESENT <-  list( ref_ASD = fn_alpha_from_target( n_categories = 25,
    ALPHA_PRESENT <-  if (!is.null(x = ALPHA_PRESENT_set_in_the_bridge)) ALPHA_PRESENT_set_in_the_bridge else
                      list( ref_ASD = fn_alpha_from_target( n_categories = 25,
                                                            default_cutoff = 11,
                                                            ##
                                                            shape_centre = 16,
                                                            shape_join = "smooth",
                                                            shape_kind = "plateau",
                                                            ##
                                                            alpha_floor = 0.10,
                                                            floor_policy = "error",
                                                            ##
                                                            target_mean = 0.85,
                                                            ##
                                                            prior_n_pseudo_cases = 500),
                            ##
                            ref_BPD = fn_alpha_from_target( n_categories = 10,
                                                            default_cutoff = 6,
                                                            ##
                                                            shape_centre = 6,
                                                            shape_join = "smooth",
                                                            shape_kind = "plateau",
                                                            ##
                                                            alpha_floor = 0.10,
                                                            floor_policy = "error",
                                                            ##
                                                            target_mean = 0.85,
                                                            ##
                                                            prior_n_pseudo_cases = 500),
                            ##
                            screen_ASD = fn_alpha_from_target(  n_categories = 21,
                                                                default_cutoff = 11,
                                                                ##
                                                                shape_centre = 14,
                                                                shape_join = "smooth",
                                                                shape_kind = "plateau",
                                                                ##
                                                                alpha_floor = 0.10,
                                                                floor_policy = "error",
                                                                ##
                                                                target_mean = 0.85,
                                                                ##
                                                                prior_n_pseudo_cases = 100),
                            ##
                            screen_BPD = fn_alpha_from_target(  n_categories = 10,
                                                                default_cutoff = 6,
                                                                ##
                                                                shape_centre = 8,
                                                                shape_join = "smooth",
                                                                shape_kind = "plateau",
                                                                ##
                                                                alpha_floor = 0.10,
                                                                floor_policy = "error",
                                                                ##
                                                                target_mean = 0.85,
                                                                ##
                                                                prior_n_pseudo_cases = 100))
    ##
    ## ---- ABSENT class (specificity side).
    ##
    # ALPHA_ABSENT <-  list( ref_ASD = fn_alpha_from_target( n_categories = 25,
    ALPHA_ABSENT <-  if (!is.null(x = ALPHA_ABSENT_set_in_the_bridge)) ALPHA_ABSENT_set_in_the_bridge else
                     list( ref_ASD = fn_alpha_from_target( n_categories = 25,
                                                           default_cutoff = 11,
                                                           ##
                                                           shape_centre = 1,
                                                           shape_join = "smooth",
                                                           ##
                                                           alpha_floor = 0.10,
                                                           floor_policy = "error",
                                                           ##
                                                           target_mean = 0.99,
                                                           ##
                                                           prior_n_pseudo_cases = 500,
                                                           ##
                                                           latent_class = "absent"),
                           ##
                           ref_BPD = fn_alpha_from_target( n_categories = 10,
                                                           default_cutoff = 6,
                                                           ##
                                                           shape_centre = 1,
                                                           shape_join = "smooth",
                                                           ##
                                                           alpha_floor = 0.10,
                                                           floor_policy = "error",
                                                           ##
                                                           target_mean = 0.975,
                                                           ##
                                                           prior_n_pseudo_cases = 500,
                                                           ##
                                                           latent_class = "absent"),
                           ##
                           screen_ASD = fn_alpha_from_target(  n_categories = 21,
                                                               default_cutoff = 11,
                                                               ##
                                                               shape_centre = 6.5,
                                                                   ## category units: raw 5.5 = general-population
                                                                   ##  AQ-20 (mean 5.95, mode 5)
                                                               shape_join = "smooth",
                                                               ##
                                                               alpha_floor = 0.10,
                                                               floor_policy = "error",
                                                               ##
                                                               target_mean = 0.75,
                                                               ##
                                                               prior_n_pseudo_cases = 100,
                                                               ##
                                                               latent_class = "absent"),
                           ##
                           screen_BPD = fn_alpha_from_target(  n_categories = 10,
                                                               default_cutoff = 6,
                                                               ##
                                                               shape_centre = 1,
                                                               shape_join = "smooth",
                                                               ##
                                                               alpha_floor = 0.10,
                                                               floor_policy = "error",
                                                               ##
                                                               target_mean = 0.75,
                                                               ##
                                                               prior_n_pseudo_cases = 100,
                                                               ##
                                                               latent_class = "absent"))
    ##
    ## (the four tests of each class, in this order, as the bridges use them)
    if (!identical(x = names(x = ALPHA_PRESENT), y = c("ref_ASD", "ref_BPD", "screen_ASD", "screen_BPD"))) stop("identical(x = names(x = ALPHA_PRESENT), y = c(\"ref_ASD\", \"ref_BPD\", \"screen_ASD\", \"screen_BPD\")) is not TRUE")
    if (!identical(x = names(x = ALPHA_ABSENT),  y = c("ref_ASD", "ref_BPD", "screen_ASD", "screen_BPD"))) stop("identical(x = names(x = ALPHA_ABSENT), y = c(\"ref_ASD\", \"ref_BPD\", \"screen_ASD\", \"screen_BPD\")) is not TRUE")
    ##
    if (verbose) {
        cat("\n---- accuracy priors (shared spec, fn_APMS_accuracy_prior_spec) ----\n")
        for (nm in names(x = ALPHA_PRESENT)) cat( sprintf( fmt = "  present %-10s ", nm),
                                                 round(ALPHA_PRESENT[[nm]]$alpha_vector, 2), "\n")
        for (nm in names(x = ALPHA_ABSENT))  cat( sprintf( fmt = "  absent  %-10s ", nm),
                                                 round(ALPHA_ABSENT[[nm]]$alpha_vector, 2), "\n")
    }
    ##
    if (plot) {
        fn_plot_alpha(ALPHA_PRESENT$ref_ASD,    label = "ASD-ADOS present")
        fn_plot_alpha(ALPHA_PRESENT$ref_BPD,    label = "BPD-SCID present")
        fn_plot_alpha(ALPHA_PRESENT$screen_ASD, label = "ASD-AQ present")
        fn_plot_alpha(ALPHA_PRESENT$screen_BPD, label = "BPD-screen present")
        fn_plot_alpha(ALPHA_ABSENT$ref_ASD,     label = "ASD-ADOS absent")
        fn_plot_alpha(ALPHA_ABSENT$ref_BPD,     label = "BPD-SCID absent")
        fn_plot_alpha(ALPHA_ABSENT$screen_ASD,  label = "ASD-AQ absent")
        fn_plot_alpha(ALPHA_ABSENT$screen_BPD,  label = "BPD-screen absent")
    }
    ##
    ## ---- Direct Se/Sp prior at the clinical cut-offs (probit-normal, type 4, flat Dirichlet(1)):
    ## ---- Tests in Stan data order: 1 = ADOS-4, 2 = SCID-II, 3 = AQ-20, 4 = BPD screen.
    ##
    direct_ref_ASD_Sp <-  fn_probit_prior_from_target( target_mean = 0.99,              ## table_proposed_priors: ADOS-4 Sp
                                                       target_interval = c(0.982, 0.996),
                                                       verbose = verbose)
    direct_ref_BPD_Sp <-  fn_probit_prior_from_target( target_mean = 0.99,              ## table_proposed_priors: SCID-II Sp
                                                       target_interval = c(0.982, 0.996),
                                                       verbose = verbose)
    direct_scr_ASD_Sp <-  fn_probit_prior_from_target( target_mean = 0.85,              ## table_proposed_priors: AQ-20 Sp
                                                       target_interval = c(0.65, 0.95),
                                                       verbose = verbose)
    direct_scr_BPD_Sp <-  fn_probit_prior_from_target( target_mean = 0.85,              ## table_proposed_priors: BPD screen Sp
                                                       target_interval = c(0.65, 0.96),
                                                       verbose = verbose)
    direct_ref_ASD_Se <-  fn_probit_prior_from_target( target_mean = 0.625,             ## table_proposed_priors: ADOS-4 Se
                                                       target_interval = c(0.50, 0.75),
                                                       verbose = verbose)
    direct_ref_BPD_Se <-  fn_probit_prior_from_target( target_mean = 0.80,              ## table_proposed_priors: SCID-II Se
                                                       target_interval = c(0.65, 0.92),
                                                       verbose = verbose)
    direct_scr_ASD_Se <-  fn_probit_prior_from_target( target_mean = 0.70,              ## table_proposed_priors: AQ-20 Se
                                                       target_interval = c(0.45, 0.90),
                                                       verbose = verbose)
    direct_scr_BPD_Se <-  fn_probit_prior_from_target( target_mean = 0.78,              ## table_proposed_priors: BPD screen Se
                                                       target_interval = c(0.55, 0.93),
                                                       verbose = verbose)
    ##
    ## ---- M5 binary-reference priors: exact reuse of the direct reference targets above so M5 and
    ## ---- M6/M11 can never drift apart:
    ##
    REF_ASD_Se_binary_prior <-  direct_ref_ASD_Se
    REF_ASD_Sp_binary_prior <-  direct_ref_ASD_Sp
    REF_BPD_Se_binary_prior <-  direct_ref_BPD_Se
    REF_BPD_Sp_binary_prior <-  direct_ref_BPD_Sp
    ##
    n_ord_tests <-  length(x = ALPHA_PRESENT)
    ##
    chosen_cutoffs <-  array( data = 0L,
                              dim = c(2L, n_ord_tests, 1L))
    chosen_cutoffs[1L, , 1L] <-  c(10L, 5L, 10L, 5L)
    chosen_cutoffs[2L, , 1L] <-  c(10L, 5L, 10L, 5L)
    ##
    prior_Se_Sp_link_mean_SD <-  array( data = 0.0,
                                        dim = c(2L, n_ord_tests, 1L, 2L))
    prior_Se_Sp_link_mean_SD[1L, 1L, 1L, ] <-  c(direct_ref_ASD_Sp$prior_mean, direct_ref_ASD_Sp$prior_sd)
    prior_Se_Sp_link_mean_SD[1L, 2L, 1L, ] <-  c(direct_ref_BPD_Sp$prior_mean, direct_ref_BPD_Sp$prior_sd)
    prior_Se_Sp_link_mean_SD[1L, 3L, 1L, ] <-  c(direct_scr_ASD_Sp$prior_mean, direct_scr_ASD_Sp$prior_sd)
    prior_Se_Sp_link_mean_SD[1L, 4L, 1L, ] <-  c(direct_scr_BPD_Sp$prior_mean, direct_scr_BPD_Sp$prior_sd)
    prior_Se_Sp_link_mean_SD[2L, 1L, 1L, ] <-  c(direct_ref_ASD_Se$prior_mean, direct_ref_ASD_Se$prior_sd)
    prior_Se_Sp_link_mean_SD[2L, 2L, 1L, ] <-  c(direct_ref_BPD_Se$prior_mean, direct_ref_BPD_Se$prior_sd)
    prior_Se_Sp_link_mean_SD[2L, 3L, 1L, ] <-  c(direct_scr_ASD_Se$prior_mean, direct_scr_ASD_Se$prior_sd)
    prior_Se_Sp_link_mean_SD[2L, 4L, 1L, ] <-  c(direct_scr_BPD_Se$prior_mean, direct_scr_BPD_Se$prior_sd)
    ##
    DIRECT_SE_SP_PRIOR <-  list( use_Se_Sp_prior = 1L,
                                 Se_Sp_prior_type = 4L,
                                 n_chosen_max = 1L,
                                 n_chosen = matrix( data = 1L,
                                                    nrow = 2L,
                                                    ncol = n_ord_tests),
                                 chosen_cutoffs = chosen_cutoffs,
                                 prior_Se_Sp_dirichlet_A = array( data = 1.0,
                                                                  dim = c(2L, n_ord_tests, 2L)),
                                 prior_Se_Sp_beta = array( data = 1.0,
                                                           dim = c(2L, n_ord_tests, 1L, 2L)),
                                 prior_Se_Sp_link_mean_SD = prior_Se_Sp_link_mean_SD,
                                 n_chosen_bin_max = 0L,
                                 n_chosen_bin = c(0L, 0L),
                                 chosen_bin_tests = matrix( data = integer(length = 0L),
                                                            nrow = 2L,
                                                            ncol = 0L),
                                 prior_Se_Sp_bin_dirichlet_A = array( data = numeric(length = 0L),
                                                                      dim = c(2L, 0L, 2L)),
                                 prior_Se_Sp_bin_beta = array( data = numeric(length = 0L),
                                                               dim = c(2L, 0L, 2L)),
                                 prior_Se_Sp_bin_link_mean_SD = array( data = numeric(length = 0L),
                                                                       dim = c(2L, 0L, 2L)))
    ##
    ## ---- Population prevalence prior (derived from 95% interval ends; all prevalence numbers live here):
    ##
    prev_A_pop_prior     <-  fn_logit_normal_from_interval_ends( lower_probability = 0.04,
                                                                 upper_probability = 0.08)
    prev_B_pop_prior     <-  fn_logit_normal_from_mean_and_interval_ends( target_mean = 0.025,
                                                                          lower_probability = 0.015,
                                                                          upper_probability = 0.035)
    pr_B_given_A_pop     <-  fn_logit_normal_from_interval_ends( lower_probability = 0.04,
                                                                 upper_probability = 0.15)
    pr_B_given_A_legacy  <-  fn_logit_normal_from_interval_ends( lower_probability = 0.025,
                                                                 upper_probability = 0.50)
    ##
    POP_PREV_PRIOR <-  list(
        use_cond_prior = 1L,
        use_pop_prev_prior = as.integer(x = USE_POP_PREV_PRIOR),
        prior_mu_logit_A_mean = if (USE_POP_PREV_PRIOR == 1L) prev_A_pop_prior$logit_mean else qlogis(p = 0.05),
        prior_mu_logit_A_sd   = if (USE_POP_PREV_PRIOR == 1L) prev_A_pop_prior$logit_sd   else 0.5,
        prior_mu_logit_B_mean = if (USE_POP_PREV_PRIOR == 1L) prev_B_pop_prior$logit_mean else qlogis(p = 0.01),
        prior_mu_logit_B_sd   = if (USE_POP_PREV_PRIOR == 1L) prev_B_pop_prior$logit_sd   else 0.75,
        prior_mu_logit_B_marginal_mean = qlogis(p = 0.02),
        prior_sigma_logit_sd  = 0.75,
        prior_log_OR_mean     = 0.0,
        prior_log_OR_sd       = 2.0,
        prior_logit_Q_mean    = if (USE_POP_PREV_PRIOR == 1L) pr_B_given_A_pop$logit_mean else pr_B_given_A_legacy$logit_mean,
        prior_logit_Q_sd      = if (USE_POP_PREV_PRIOR == 1L) pr_B_given_A_pop$logit_sd   else pr_B_given_A_legacy$logit_sd,
        pr_B_given_A_summary  = if (USE_POP_PREV_PRIOR == 1L) pr_B_given_A_pop else pr_B_given_A_legacy)
    ##
    ## ---- Cross-loading prior for BPD tests (SCID-II = col 2, BPD screen = col 4).
    ## ---- Kentrou et al 2024: 6.1% of autistic men and 17.9% of autistic women report a personality disorder
    ## ---- misdiagnosis; Phi(0.8 - 2.326) = 6.3%, Phi(1.4 - 2.326) = 17.7%.
    ## ---- Matrix dims: [own-condition status (row 1 = absent, row 2 = present),
    ## ----               test in Stan data order (1 = ADOS-4, 2 = SCID-II, 3 = AQ-20, 4 = BPD screen)].
    ## ---- Centred sex_female has value -p for men and 1 - p for women, where p = sex_female_weighted_mean:
    ## ---- men mean = 0.80, women mean = 1.40 -> main mean = 0.80 + 0.60 * p (SD 0.40), sex term = 0.60 (SD 0.30).
    ##
    cross_men_mean <-  0.80
    cross_women_minus_men_mean <-  0.60
    cross_main_mean_at_centred_zero <-  if (!is.null(x = sex_female_weighted_mean)) {
        if (!is.numeric(x = sex_female_weighted_mean)) stop("is.numeric(x = sex_female_weighted_mean) is not TRUE")
        if (!(length(x = sex_female_weighted_mean) == 1L)) stop("length(x = sex_female_weighted_mean) == 1L is not TRUE")
        if (!all(is.finite(x = sex_female_weighted_mean))) stop("is.finite(x = sex_female_weighted_mean) is not TRUE")
        if (!all(sex_female_weighted_mean > 0)) stop("sex_female_weighted_mean > 0 is not TRUE")
        if (!all(sex_female_weighted_mean < 1)) stop("sex_female_weighted_mean < 1 is not TRUE")
        cross_men_mean + cross_women_minus_men_mean * sex_female_weighted_mean
    } else NA_real_
    ##
    prior_delta_cross_mean_by_status <-  matrix( data = 0.0,
                                                 nrow = 2L,
                                                 ncol = n_ord_tests)
    prior_delta_cross_sd_by_status <-  matrix( data = 0.25,
                                               nrow = 2L,
                                               ncol = n_ord_tests)
    if (USE_ASYMMETRIC_DELTA_CROSS_PRIOR == 1L) {
        prior_delta_cross_mean_by_status[1L, c(2L, 4L)] <-  cross_main_mean_at_centred_zero
        prior_delta_cross_sd_by_status[1L, c(2L, 4L)]   <-  0.40
    }
    ##
    CROSS_LOADING_PRIOR <-  list(
        prior_delta_cross_sd = rep( x = 0.25,
                                    times = n_ord_tests),
        use_asymmetric_delta_cross_prior = as.integer(x = USE_ASYMMETRIC_DELTA_CROSS_PRIOR),
        prior_delta_cross_mean_by_status = prior_delta_cross_mean_by_status,
        prior_delta_cross_sd_by_status = prior_delta_cross_sd_by_status,
        n_cross_cov = if (USE_ASYMMETRIC_DELTA_CROSS_PRIOR == 1L) 2L else 0L,
        cross_cov_own_status = if (USE_ASYMMETRIC_DELTA_CROSS_PRIOR == 1L) c(1L, 1L) else integer(length = 0L),
        cross_cov_test = if (USE_ASYMMETRIC_DELTA_CROSS_PRIOR == 1L) c(2L, 4L) else integer(length = 0L),
        cross_cov_col_name = if (USE_ASYMMETRIC_DELTA_CROSS_PRIOR == 1L) c("sex_female", "sex_female") else character(length = 0L),
        prior_delta_cross_cov_mean = if (USE_ASYMMETRIC_DELTA_CROSS_PRIOR == 1L) rep(x = cross_women_minus_men_mean, times = 2L) else numeric(length = 0L),
        prior_delta_cross_cov_sd = if (USE_ASYMMETRIC_DELTA_CROSS_PRIOR == 1L) c(0.30, 0.30) else numeric(length = 0L))
    ##
    list( ALPHA_PRESENT = ALPHA_PRESENT,
          ALPHA_ABSENT = ALPHA_ABSENT,
          DIRECT_SE_SP_PRIOR = DIRECT_SE_SP_PRIOR,
          POP_PREV_PRIOR = POP_PREV_PRIOR,
          CROSS_LOADING_PRIOR = CROSS_LOADING_PRIOR,
          ##
          REF_ASD_Se_binary_prior = REF_ASD_Se_binary_prior,
          REF_ASD_Sp_binary_prior = REF_ASD_Sp_binary_prior,
          REF_BPD_Se_binary_prior = REF_BPD_Se_binary_prior,
          REF_BPD_Sp_binary_prior = REF_BPD_Sp_binary_prior,
          ##
          ALPHA_FLOOR_MIN = 1e-16,             ## user-chosen numerical floor, not an HMC prohibition below 1
          ##
          GRID_THR_A = c(6L, 8L, 10L, 12L, 14L),   ## AQ-20 raw score >= k; 10 is Brugha's cut
          GRID_THR_B = c(3L, 4L, 5L, 6L, 7L),      ## borderline criterion count; 5 is the DSM cut
          ##
          PRIOR_BETA_COV_SD = 0.50,            ## sd of the (inactive in the pooled run) accuracy-covariate slopes
          ##
          spec_version = "2026-09-17")
##
}






















