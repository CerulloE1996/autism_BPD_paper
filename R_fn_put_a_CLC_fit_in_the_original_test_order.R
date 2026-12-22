## A CLC-MVOP fit (the list the runner saves) with beta_vec in the ORIGINAL test order. Each fit chooses its own test order before
## burn-in (fitted slot j holds original test test_perm[j]); a NicoStan without the CLC_MVOP re-indexing in
## create_summary_and_traces() returns beta_vec in that fitted order, under the same names. The skeleton's transformed
## beta[c, t, k] is the same draws in the original order, so:
##   - the test order is test_perm_of_the_fit when the fit recorded it, else it is found from the fit itself (the class-1 block
##     of fitted slot j equals beta[1, t, ] of exactly one original test t; a perfect reference test, whose beta is fixed and
##     whose beta_vec block is unused, takes the perfect reference tests left over, and that part of the order is marked as not
##     found);
##   - summary_main's beta_vec rows are re-indexed into the original order and checked against beta[c, t, k], test by test;
##   - a fit whose beta_vec already equals beta[c, t, k] (fitted in the original order, or by a NicoStan with the re-indexing)
##     is only marked.
fn_put_a_CLC_fit_in_the_original_test_order <- function(fit,
                                                        test_perm_of_the_fit) {
  if (isTRUE(fit$beta_vec_in_the_original_test_order)) return(fit)
  summary_main <- as.data.frame(fit$summary_main)
  summary_transformed <- as.data.frame(fit$summary_transformed)
  ## (beta_vec sampled as a nuisance block, nuisance_params: it is not among the main parameters, and its transformed beta[c, t, k] is
  ##  already in the original order, so only the test order is kept)
  if (!any(grepl(pattern = "^beta_vec\\[", x = summary_main$parameter))) {
    fit$test_perm <- if (is.null(test_perm_of_the_fit)) fit$test_perm else test_perm_of_the_fit
    fit$beta_vec_in_the_original_test_order <- TRUE
    return(fit)
  }
  n_tests <- as.integer(fit$stan_data$n_tests)
  n_covs <- as.matrix(fit$stan_data$n_covs_per_outcome)
  if (length(unique(as.vector(n_covs))) != 1) stop("fn_put_a_CLC_fit_in_the_original_test_order: the tests have different numbers of covariates, so the layout needs the fitted n_covs")
  n_covariates <- n_covs[1, 1]
  n_class <- nrow(n_covs)
  is_perfect_ref <- as.integer(fit$stan_data$is_perfect_ref)
  fn_medians_of <- function(summary_df, names_of_the_rows) {
    return(summary_df[match(names_of_the_rows, summary_df$parameter), "50%"])
  }
  fn_names_of_the_block <- function(family, c, slot) {
    if (family == "beta_vec") return(paste0("beta_vec[", (c - 1) * n_tests * n_covariates + (slot - 1) * n_covariates + 1:n_covariates, "]"))
    return(paste0("beta[", c, ",", slot, ",", 1:n_covariates, "]"))
  }
  ## (the label constraint: on each reference test, the intercept of the class with only that test's condition is a lower bound,
  ##  beta = L + exp(u0) / x0, and its beta_vec slot holds u0, not beta, so that one value is left out of the check)
  fn_is_the_label_anchor <- function(c, t) {
    if (!isTRUE(as.integer(fit$stan_data$use_label_constraint) == 1L)) return(FALSE)
    for (d in 1:2) {
      ## (the class with only condition d: from class_D when the fit keeps it, else the classes' fixed order 00, 10, 01, 11)
      class_with_only_d <- if (is.null(fit$stan_data$class_D)) (d + 1) else which((as.matrix(fit$stan_data$class_D)[, d] == 1) & (as.matrix(fit$stan_data$class_D)[, 3 - d] == 0))
      ## (the reference test of condition d: from reference_test when the fit keeps it, else BayesMVP's own default, the first
      ##  test of that condition in the original order, R_fns_init_hard_coded_models.R lines 1094-1102)
      reference_test_d <- if (is.null(fit$stan_data$reference_test)) which(as.integer(fit$stan_data$test_condition) == d)[1] else as.integer(fit$stan_data$reference_test[d])
      if ((t == reference_test_d) && (c == class_with_only_d)) return(TRUE)
    }
    return(FALSE)
  }
  rc_mode <- if (is.null(fit$stan_data$random_covariates)) 0L else as.integer(fit$stan_data$random_covariates)
  if (length(rc_mode) != 1L || is.na(rc_mode) || (rc_mode == 1L)) {
    stop("fn_put_a_CLC_fit_in_the_original_test_order: disabled random_covariates = 1 layout cannot be used")
  }
  is_random_covariates <- rc_mode %in% c(2L, 3L)
  fn_beta_vec_equals_beta <- function(summary_of_beta_vec) {
    for (c in 1:n_class) {
      for (t in which(is_perfect_ref == 0)) {
        a <- fn_medians_of(summary_of_beta_vec, fn_names_of_the_block("beta_vec", c, t))
        b <- fn_medians_of(summary_transformed, fn_names_of_the_block("beta", c, t))
        if (is_random_covariates) {
          ## Under random_covariates in {2, 3}, only k = 1 (intercept) is raw beta in beta_vec; k >= 2 hold orthogonal (u+, u-)
          ## while constrained slopes live in summary_transformed beta[c, t, k].
          if (fn_is_the_label_anchor(c, t)) next
          if (!all(abs(a[1] - b[1]) < 1e-10)) return(FALSE)
        } else {
          kept <- if (fn_is_the_label_anchor(c, t)) -1 else seq_along(a)
          if (!all(abs(a[kept] - b[kept]) < 1e-10)) return(FALSE)
        }
      }
    }
    return(TRUE)
  }
  order_of_the_perfect_reference_tests_not_found <- FALSE
  if (!is_random_covariates && fn_beta_vec_equals_beta(summary_main)) {
    fit$test_perm <- if (is.null(test_perm_of_the_fit)) fit$test_perm else test_perm_of_the_fit
    fit$beta_vec_in_the_original_test_order <- TRUE
    return(fit)
  }
  ## ---- the test order: as recorded (required when random_covariates in {2, 3}), else found from the fit
  if (is_random_covariates && is.null(test_perm_of_the_fit)) {
    stop("fn_put_a_CLC_fit_in_the_original_test_order: random_covariates in {2, 3} requires recorded test_perm_of_the_fit")
  }
  if (is_random_covariates && fn_beta_vec_equals_beta(summary_main)) {
    fit$test_perm <- as.integer(test_perm_of_the_fit)
    fit$beta_vec_in_the_original_test_order <- TRUE
    return(fit)
  }
  test_perm <- if (is.null(test_perm_of_the_fit)) rep(NA_integer_, n_tests) else as.integer(test_perm_of_the_fit)
  if (is.null(test_perm_of_the_fit)) {
    for (j in 1:n_tests) {
      block_of_the_slot <- fn_medians_of(summary_main, fn_names_of_the_block("beta_vec", 1, j))
      for (t in 1:n_tests) {
        if (all(abs(block_of_the_slot - fn_medians_of(summary_transformed, fn_names_of_the_block("beta", 1, t))) < 1e-10)) test_perm[j] <- t
      }
    }
    slots_not_matched <- which(is.na(test_perm))
    tests_left_over <- setdiff(1:n_tests, test_perm[!is.na(test_perm)])
    if ((length(slots_not_matched) > 0) && all(is_perfect_ref[tests_left_over] == 1) && (length(tests_left_over) == length(slots_not_matched))) {
      test_perm[slots_not_matched] <- tests_left_over
      order_of_the_perfect_reference_tests_not_found <- TRUE
    }
  }
  if (anyNA(test_perm) || !identical(sort(test_perm), 1:n_tests)) stop(paste0("fn_put_a_CLC_fit_in_the_original_test_order: the test order could not be found (", paste(test_perm, collapse = " "), ")"))
  ## ---- beta_vec into the original order: the block of class c and original test t takes the block of class c and fitted slot
  ##      order(test_perm)[t]
  fitted_slot_of_original_test <- order(test_perm)
  stat_columns <- setdiff(names(summary_main), "parameter")
  summary_re_indexed <- summary_main
  for (c in 1:n_class) {
    for (t in 1:n_tests) {
      summary_re_indexed[match(fn_names_of_the_block("beta_vec", c, t), summary_main$parameter), stat_columns] <-
        summary_main[match(fn_names_of_the_block("beta_vec", c, fitted_slot_of_original_test[t]), summary_main$parameter), stat_columns]
    }
  }
  if (!fn_beta_vec_equals_beta(summary_re_indexed)) stop("fn_put_a_CLC_fit_in_the_original_test_order: beta_vec does not equal beta after re-indexing")
  fit$summary_main <- summary_re_indexed
  fit$test_perm <- test_perm
  fit$beta_vec_in_the_original_test_order <- TRUE
  fit$order_of_the_perfect_reference_tests_not_found <- order_of_the_perfect_reference_tests_not_found
  return(fit)
}
