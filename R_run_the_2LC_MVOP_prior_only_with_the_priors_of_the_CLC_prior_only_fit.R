## The stratified 2LC-MVOP (BayesMVP Model_type "LC_MVOP", two classes), prior-only (its prior_only switch, the CLC-MVOP's),
## with every prior input read from the CLC-MVOP prior-only fit of model (13) (clinical priors, modern autism definition,
## elicited Se priors, Se / Sp SD x 1, Pr(autism) 2-10%, cut-points not pooled): the same 100 rows and y (so the same
## categories and thresholds of each test), the same chosen cut-offs, the same probit mean / SD of each marginal Se / Sp
## prior, the same induced Dirichlet alpha, the same covariates (X) and the same covariate priors (intercept prior mean / SD,
## from which v0 comes) of the CLC class whose slot holds that prior. The 2LC-MVOP's Se / Sp prior is MetaOrdDTA's nico+fused
## block (MVOP_lp_grad_common_T.hpp), so the check is that its Se / Sp give the same 95% intervals as the CLC's.
##   APMS_2LC_CONDITION = autism (ADOS-4 and AQ-20; class 0 = no autism: Sp, the CLC's class 1 (00) slot; class 1 = autism:
##                        Se, the CLC's class 2 (10) slot) or BPD (SCID-II and the BPD screen; class 0 = no BPD: Sp, class 1
##                        (00); class 1 = BPD: Se, class 3 (01))
##   APMS_2LC_N_CHAINS_SAMPLING, APMS_2LC_N_ITER: the sampling chains and iterations
## The prevalence is one group per phase-one group (the CLC's 12, pop), each with a Beta(1, 1) prior: NOT the CLC's prevalence
## model (a logit regression with the consent covariate and the Pr(autism) 2-10% prior on the marginal). The Se / Sp priors of
## the 2LC-MVOP do not depend on the prevalence, so the Se / Sp check is not affected.
## LKJ: the CLC's 8, 4, 4, 4 on its 4 x 4 correlation matrices gives each correlation the marginal of LKJ(eta + 1) on a 2 x 2
## matrix, so the class without the condition takes LKJ(9) and the class with it LKJ(5).
## Burn-in: the sweep's number one (dense metric, LR 0.0375, tau on the main parameters, SNAPER, eps and tau rescaled), with
## the CLC runner's other sampler arguments (R_run_APMS_CLC_real_data_BayesMVP.R:1169-1272).
## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( APMS_2LC_CONDITION = NULL,
                        APMS_2LC_N_CHAINS_SAMPLING = NULL,
                        APMS_2LC_N_ITER = NULL,
                        APMS_FROZEN_LIBRARY = NULL,
                        APMS_SCRIPT_DIR = NULL,
                        APMS_2LC_PRIOR_ONLY = NULL,
                        APMS_2LC_CLC_FIT_FILE = NULL,
                        APMS_2LC_SIMULATED_DATASET = NULL,
                        APMS_2LC_ADAPT_DELTA = NULL,
                        APMS_2LC_LEARNING_RATE = NULL,
                        APMS_2LC_OUTPUT_TAG = NULL,
                        CLC_SIM_OUTPUT_DIR = NULL,
                        APMS_2LC_OTHER_CONDITION_COVARIATES = NULL,
                        APMS_2LC_PREVALENCE_REGRESSION = NULL,
                        APMS_2LC_CI = NULL,
                        APMS_2LC_SEED = NULL,
                        BAYESMVP_CONTINUE_FROM_THE_STATE_OF_THE_SAMPLER_IN = NULL,
                        APMS_2LC_SIM_FIT_FILE = NULL,
                        BAYESMVP_SAVE_THE_STATE_OF_THE_SAMPLER_TO = NULL,
                        APMS_2LC_JOIN_THE_MAIN_DRAWS_IN = NULL,
                        APMS_2LC_SAVE_THE_MAIN_DRAWS_TO = NULL)
}

options(warning.length = 8170)
condition <- (if (exists("inputs") && !is.null(inputs[["APMS_2LC_CONDITION"]])) inputs[["APMS_2LC_CONDITION"]] else (""))
if (!(condition %in% c("autism", "BPD"))) stop("APMS_2LC_CONDITION must be autism or BPD")
if ((if (exists("inputs") && !is.null(inputs[["APMS_2LC_N_CHAINS_SAMPLING"]])) inputs[["APMS_2LC_N_CHAINS_SAMPLING"]] else ("")) == "" || (if (exists("inputs") && !is.null(inputs[["APMS_2LC_N_ITER"]])) inputs[["APMS_2LC_N_ITER"]] else ("")) == "") stop("APMS_2LC_N_CHAINS_SAMPLING and APMS_2LC_N_ITER must be set")
n_chains_sampling <- as.integer((if (exists("inputs") && !is.null(inputs[["APMS_2LC_N_CHAINS_SAMPLING"]])) inputs[["APMS_2LC_N_CHAINS_SAMPLING"]] else ("")))
n_iter <- as.integer((if (exists("inputs") && !is.null(inputs[["APMS_2LC_N_ITER"]])) inputs[["APMS_2LC_N_ITER"]] else ("")))
library_of_this_fit <- path.expand((if (exists("inputs") && !is.null(inputs[["APMS_FROZEN_LIBRARY"]])) inputs[["APMS_FROZEN_LIBRARY"]] else (.libPaths()[1])))
.libPaths(c(library_of_this_fit, .libPaths()))
library(NicoStan)
library(BayesMVP)
cat("NicoStan loaded from", getNamespaceInfo("NicoStan", "path"), "| BayesMVP loaded from", getNamespaceInfo("BayesMVP", "path"), "\n")
if (normalizePath(getNamespaceInfo("BayesMVP", "path"), mustWork = FALSE) != normalizePath(file.path(library_of_this_fit, "BayesMVP"), mustWork = FALSE)) stop("BayesMVP is not from ", library_of_this_fit)
## (APMS_SCRIPT_DIR: the folder of the paper's files, as the CLC runner takes it; this machine's otherwise)
paper_dir <- if ((if (exists("inputs") && !is.null(inputs[["APMS_SCRIPT_DIR"]])) inputs[["APMS_SCRIPT_DIR"]] else ("")) != "") (if (exists("inputs") && !is.null(inputs[["APMS_SCRIPT_DIR"]])) inputs[["APMS_SCRIPT_DIR"]] else ("")) else getwd()
output_dir <- file.path(paper_dir, "real_APMS_CLC_MVOP_fits")
## (APMS_2LC_PRIOR_ONLY = 0: the full model on the data of the CLC fit APMS_2LC_CLC_FIT_FILE (in real_APMS_CLC_MVOP_fits), its rows,
##  y and priors, e.g. model (13)'s fit on the 7,403 respondents for DGM 3; 1 or unset: the prior-only check on the CLC prior-only fit)
prior_only_of_this_fit <- ((if (exists("inputs") && !is.null(inputs[["APMS_2LC_PRIOR_ONLY"]])) inputs[["APMS_2LC_PRIOR_ONLY"]] else ("")) != "0")
file_of_the_CLC_prior_only_fit <- if ((if (exists("inputs") && !is.null(inputs[["APMS_2LC_CLC_FIT_FILE"]])) inputs[["APMS_2LC_CLC_FIT_FILE"]] else ("")) != "") file.path(output_dir, (if (exists("inputs") && !is.null(inputs[["APMS_2LC_CLC_FIT_FILE"]])) inputs[["APMS_2LC_CLC_FIT_FILE"]] else (""))) else file.path(output_dir, paste0("CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N100_iter500_chains48_prior_only_no_pooling_",
                                                               "LKJ_8_4_4_4_mainlib_num1_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_",
                                                               "marginal_priors_modern_ClinGaps.rds"))
CLC_fit <- readRDS(file = file_of_the_CLC_prior_only_fit)
s <- CLC_fit$stan_data
##
## ---- APMS_2LC_SIMULATED_DATASET: one dataset of the simulation study (the .rds the CLC runner takes, with seed, drawn_rows and
##      y): the people are the drawn rows of the CLC fit's 7,403 respondents, each with their covariates and phase-one group, and
##      their simulated results (-1 where not observed). The priors stay those of the CLC fit APMS_2LC_CLC_FIT_FILE (the prior set
##      of the simulation cell). APMS_2LC_ADAPT_DELTA, APMS_2LC_LEARNING_RATE and APMS_2LC_OUTPUT_TAG (the cell) must be set; the
##      fit keeps its summaries only, in sim_study_CLC_MVOP
simulated_dataset_path <- (if (exists("inputs") && !is.null(inputs[["APMS_2LC_SIMULATED_DATASET"]])) inputs[["APMS_2LC_SIMULATED_DATASET"]] else (""))
in_the_simulation <- (simulated_dataset_path != "")
if (in_the_simulation) {
        if (prior_only_of_this_fit) stop("a simulation-study fit is never prior-only: set APMS_2LC_PRIOR_ONLY = 0")
        if ((if (exists("inputs") && !is.null(inputs[["APMS_2LC_ADAPT_DELTA"]])) inputs[["APMS_2LC_ADAPT_DELTA"]] else ("")) == "" || (if (exists("inputs") && !is.null(inputs[["APMS_2LC_LEARNING_RATE"]])) inputs[["APMS_2LC_LEARNING_RATE"]] else ("")) == "" || (if (exists("inputs") && !is.null(inputs[["APMS_2LC_OUTPUT_TAG"]])) inputs[["APMS_2LC_OUTPUT_TAG"]] else ("")) == "") stop("APMS_2LC_ADAPT_DELTA, APMS_2LC_LEARNING_RATE and APMS_2LC_OUTPUT_TAG must be set for a simulation-study fit")
        simulated_dataset <- readRDS(file = simulated_dataset_path)
        rows_of_this_fit <- as.integer(simulated_dataset$drawn_rows)
        if (!identical(dim(simulated_dataset$y), c(length(rows_of_this_fit), as.integer(s$n_tests)))) stop("the simulated results are not N x the number of tests")
        output_dir <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_OUTPUT_DIR"]])) inputs[["CLC_SIM_OUTPUT_DIR"]] else (file.path(paper_dir, "sim_study_CLC_MVOP")))
        if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
} else {
        rows_of_this_fit <- seq_len(s$N)
}
adapt_delta_of_this_fit <- if (in_the_simulation) as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_2LC_ADAPT_DELTA"]])) inputs[["APMS_2LC_ADAPT_DELTA"]] else (""))) else if ((((if (exists("inputs") && !is.null(inputs[["APMS_2LC_ADAPT_DELTA"]])) inputs[["APMS_2LC_ADAPT_DELTA"]] else (""))) != "")) as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_2LC_ADAPT_DELTA"]])) inputs[["APMS_2LC_ADAPT_DELTA"]] else (""))) else 0.80
learning_rate_of_this_fit <- if (in_the_simulation) as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_2LC_LEARNING_RATE"]])) inputs[["APMS_2LC_LEARNING_RATE"]] else (""))) else if ((((if (exists("inputs") && !is.null(inputs[["APMS_2LC_LEARNING_RATE"]])) inputs[["APMS_2LC_LEARNING_RATE"]] else (""))) != "")) as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_2LC_LEARNING_RATE"]])) inputs[["APMS_2LC_LEARNING_RATE"]] else (""))) else 0.0375
##
## ---- the tests and the CLC classes of this condition
tests <- which(s$test_condition == (if (condition == "autism") 1 else 2))
CLC_classes <- if (condition == "autism") c(1, 2) else c(1, 3)
n_tests <- length(tests)
n_class <- 2
N <- length(rows_of_this_fit)
if (prior_only_of_this_fit && (N != 100)) stop("the CLC prior-only fit is not on 100 rows")
n_cat_per_ord_test <- s$n_cat_per_ord_test[tests]
cat("condition", condition, "| tests", tests, "| CLC classes", CLC_classes, "| categories", n_cat_per_ord_test, "| thresholds", s$n_thr_per_ord_test[tests], "\n")
##
## ---- y: the CLC's y is already 1-based (1..n_cat, -1 = missing), as the LC_MVOP's (CLC_MVOP_lp_grad_MD_AD_fns.hpp:934-941,
##      MVOP_lp_grad_MD_AD_fns.hpp:260-261), so it is taken as it is
y <- if (in_the_simulation) matrix(as.integer(simulated_dataset$y[, tests, drop = FALSE]), nrow = N) else s$y[, tests, drop = FALSE]
## (a missing result stays -1: the LC_MVOP's C++ takes it by the GHK method, and its skeleton's y now takes -1, as the CLC_MVOP's)
##
## ---- the covariates and their priors of each class: the CLC class's own
K <- s$n_covs_per_outcome[CLC_classes[1], tests[1]]
if (any(s$n_covs_per_outcome[CLC_classes, tests] != K)) stop("the covariates differ across the classes and tests")
X <- lapply(X = seq_len(n_class), FUN = function(class_index) {
        lapply(X = seq_len(n_tests), FUN = function(test_index) matrix(s$X[CLC_classes[class_index], tests[test_index], rows_of_this_fit, 1:K], nrow = N, ncol = K))
})
prior_coeffs_mean_mat <- lapply(X = seq_len(n_class), FUN = function(class_index) matrix(s$prior_beta_mean[CLC_classes[class_index], 1:K, tests], nrow = K, ncol = n_tests))
prior_coeffs_sd_mat <- lapply(X = seq_len(n_class), FUN = function(class_index) matrix(s$prior_beta_sd[CLC_classes[class_index], 1:K, tests], nrow = K, ncol = n_tests))
if (any(abs(s$baseline_case[CLC_classes, tests, 1] - 1) > 0) || any(s$baseline_case[CLC_classes, tests, 2:K] != 0)) stop("the CLC's baseline case is not the intercept alone")
##
## ---- the other condition as covariates of both classes (the stratified 2LC with the other condition in place of four classes):
##      its scores kept ordinal (not dichotomised), its reference score where the reference test was done and its screen for everyone:
##        1. the other condition's screen total, standardised over the people of this fit who have it (0 for the few without it)
##        2. the other condition's reference score, standardised over the people of this fit who had the reference test, 0 elsewhere
##        3. 1 if the other condition's reference test was done, else 0, centred at its mean (it takes up the 0 of 2.; phase two
##           depended on the screens)
##      (autism 2LC: the SCID-II and the BPD screen; BPD 2LC: the ADOS-4 and the AQ-20; tests 1:2 are the references, 3:4 the screens)
##      in X of both classes and every test, prior N(0, 0.5) on the probit scale; in X_prev below, prior N(0, 1.0) on the logit scale
use_other_condition_covariates <- ((if (exists("inputs") && !is.null(inputs[["APMS_2LC_OTHER_CONDITION_COVARIATES"]])) inputs[["APMS_2LC_OTHER_CONDITION_COVARIATES"]] else ("1")) == "1")
if (use_other_condition_covariates) {
        y_of_every_test <- if (in_the_simulation) matrix(as.integer(simulated_dataset$y), nrow = N) else s$y[rows_of_this_fit, , drop = FALSE]
        tests_of_the_other_condition <- which(s$test_condition == (if (condition == "autism") 2 else 1))
        if (length(tests_of_the_other_condition) != 2) stop("the other condition does not have one reference test and one screen")
        reference_of_the_other_condition <- y_of_every_test[, tests_of_the_other_condition[1]]
        screen_of_the_other_condition <- y_of_every_test[, tests_of_the_other_condition[2]]
        screen_observed <- (screen_of_the_other_condition != -1)
        reference_done <- (reference_of_the_other_condition != -1)
        other_screen_std <- rep(0.0, N)
        other_screen_std[screen_observed] <- (screen_of_the_other_condition[screen_observed] - mean(screen_of_the_other_condition[screen_observed])) / sd(screen_of_the_other_condition[screen_observed])
        other_reference_std <- rep(0.0, N)
        other_reference_std[reference_done] <- (reference_of_the_other_condition[reference_done] - mean(reference_of_the_other_condition[reference_done])) / sd(reference_of_the_other_condition[reference_done])
        if (any(!is.finite(c(other_screen_std, other_reference_std)))) stop("the other condition's scores cannot be standardised in this fit (fewer than two different values)")
        ## (the 0/1 centred at its mean, as every binary covariate of the CLC is, so the baseline case (1, 0, ..., 0) that the Se / Sp
        ##  prior is put on is the average person, not the unverified one; 1. and 2. have mean 0 already)
        covariates_of_the_other_condition <- cbind(other_screen_std, other_reference_std, as.numeric(reference_done) - mean(reference_done))
        n_covariates_of_the_other_condition <- ncol(covariates_of_the_other_condition)
        X <- lapply(X = X, FUN = function(X_of_the_class) lapply(X = X_of_the_class, FUN = function(X_of_the_test) cbind(X_of_the_test, covariates_of_the_other_condition)))
        prior_coeffs_mean_mat <- lapply(X = prior_coeffs_mean_mat, FUN = function(m) rbind(m, matrix(0.0, nrow = n_covariates_of_the_other_condition, ncol = n_tests)))
        prior_coeffs_sd_mat <- lapply(X = prior_coeffs_sd_mat, FUN = function(m) rbind(m, matrix(0.5, nrow = n_covariates_of_the_other_condition, ncol = n_tests)))
        K <- K + n_covariates_of_the_other_condition
        cat("the other condition's covariates: screen (test", tests_of_the_other_condition[2], ") observed for", sum(screen_observed), "of", N,
            "| reference (test", tests_of_the_other_condition[1], ") done for", sum(reference_done), "| covariates of each class and test now", K, "\n")
} else {
        covariates_of_the_other_condition <- matrix(numeric(0), nrow = N, ncol = 0L)
        n_covariates_of_the_other_condition <- 0L
        cat("the other condition's covariates: OMITTED (APMS_2LC_OTHER_CONDITION_COVARIATES=0, non-cyclic 2LC DGM truth) | covariates of each class and test:", K, "\n")
}
##
model_args_list <- list( y = y,
                         n_tests = n_tests,
                         n_class = n_class,
                         N = N,
                         X = X,
                         n_cat_per_ord_test = n_cat_per_ord_test,
                         n_pops = s$n_pops,
                         pop = as.integer(s$pop[rows_of_this_fit]),
                         prior_prev_a = rep(1.0, s$n_pops),
                         prior_prev_b = rep(1.0, s$n_pops),
                         prior_coeffs_mean_mat = prior_coeffs_mean_mat,
                         prior_coeffs_sd_mat = prior_coeffs_sd_mat,
                         prior_dirichlet_alpha = s$prior_dirichlet_alpha[CLC_classes, 1:max(n_cat_per_ord_test), tests, drop = FALSE],
                         prior_LKJ = matrix(if (!is.null(s$pool_correlations_across_classes) && s$pool_correlations_across_classes == 0 && !is.null(s$prior_LKJ) && length(s$prior_LKJ) >= max(CLC_classes)) as.numeric(s$prior_LKJ[CLC_classes, 1]) + 1.0 else c(4.0, 4.0), ncol = 1),
                         lkj_cholesky_eta = matrix(if (!is.null(s$pool_correlations_across_classes) && s$pool_correlations_across_classes == 0 && !is.null(s$prior_LKJ) && length(s$prior_LKJ) >= max(CLC_classes)) as.numeric(s$prior_LKJ[CLC_classes, 1]) + 1.0 else c(4.0, 4.0), ncol = 1),
                         corr_force_positive = FALSE,
                         lb_corr = rep(list(matrix(-1.0, nrow = n_tests, ncol = n_tests)), n_class),
                         ub_corr = rep(list(matrix(+1.0, nrow = n_tests, ncol = n_tests)), n_class),
                         C_raw_lower = s$C_raw_lower,
                         C_raw_upper = s$C_raw_upper,
                         use_Se_Sp_prior = 1L,
                         Se_Sp_prior_type = 4L,
                         n_chosen = matrix(s$n_chosen_cutoffs[CLC_classes, tests], nrow = n_class, ncol = n_tests),
                         chosen_cutoffs = s$chosen_cutoffs[CLC_classes, tests, , drop = FALSE],
                         prior_Se_Sp_link_mean_SD = s$prior_Se_Sp_link_mean_SD[CLC_classes, tests, , , drop = FALSE],
                         prior_only = prior_only_of_this_fit)
##
## ---- APMS_2LC_PREVALENCE_REGRESSION = 1: the CLC's prevalence model for this condition in place of one Beta(1, 1) per group:
##      logit Pr = mu + sigma z[group] + x_prev beta_prev (the CLC's covariates X_prev, consent included), z the Pinkney
##      partially-centred group logits, z ~ N(0, 1), sigma ~ half-normal(0, the CLC's SD), beta_prev ~ the CLC's N(mean, SD), and
##      the CLC's prior on the population-standardised prevalence (its standardisation rows and weights): autism the CLC's Pr(A)
##      prior; BPD the marginal logit Pr(B) that the CLC fit's own prevalence priors imply (worked out below from its stan_data)
prevalence_regression_of_this_fit <- ((if (exists("inputs") && !is.null(inputs[["APMS_2LC_PREVALENCE_REGRESSION"]])) inputs[["APMS_2LC_PREVALENCE_REGRESSION"]] else ("")) == "1")
if (prevalence_regression_of_this_fit) {
        for (name in c("X_prevalence", "standardisation_index", "standardisation_weight", "n_prevalence_covariates", "prior_mu_logit_A_mean", "prior_mu_logit_A_sd",
                       "prior_sigma_logit_A_sd", "prior_sigma_logit_B_sd", "prior_beta_prevalence_A_mean", "prior_beta_prevalence_A_sd",
                       "prior_beta_prevalence_B_mean", "prior_beta_prevalence_B_sd")) {
                if (is.null(s[[name]])) stop("the CLC fit's stan_data has no ", name, ", which the 2LC's prevalence regression takes")
        }
        model_args_list$use_prevalence_regression <- 1L
        ## (the CLC's prevalence covariates, then the other condition's three, which enter the standardisation key below)
        model_args_list$n_prevalence_covariates <- as.integer(s$n_prevalence_covariates) + n_covariates_of_the_other_condition
        model_args_list$X_prev <- cbind(matrix(as.numeric(s$X_prevalence[rows_of_this_fit, , drop = FALSE]), nrow = N, ncol = as.integer(s$n_prevalence_covariates)),
                                        covariates_of_the_other_condition)
        if (in_the_simulation) {
                weight_of_the_drawn <- if (!is.null(simulated_dataset$weight)) as.numeric(simulated_dataset$weight) else as.numeric(foreign::read.dta(file = file.path(paper_dir, "apms07arch.dta"), convert.factors = FALSE)$wt_ints1)[rows_of_this_fit]
                source(file = file.path(paper_dir, "R_fn_sim_4class_joint_LC_MVOP_data.R"))
                X_drawn_for_the_key <- s$X[, , rows_of_this_fit, , drop = FALSE]
                data_for_the_key <- list(N = N, pop = as.integer(s$pop[rows_of_this_fit]), n_tests = as.integer(s$n_tests),
                                         n_covs_per_outcome = as.integer(s$n_covs_per_outcome[1, ]),
                                         X = array(X_drawn_for_the_key[1, , , , drop = FALSE], dim = dim(X_drawn_for_the_key)[-1]),
                                         X_prevalence = model_args_list$X_prev)
                standardisation_of_the_dataset <- fn_build_standardisation_set(stan_data = data_for_the_key, survey_weight = weight_of_the_drawn, verbose = FALSE)
                model_args_list$standardisation_index <- as.integer(standardisation_of_the_dataset$standardisation_index)
                model_args_list$standardisation_weight <- as.numeric(standardisation_of_the_dataset$standardisation_weight)
        } else if (!prior_only_of_this_fit) {
                ## (the real data: the CLC fit's 7,403 people are the 7,403 rows of apms07arch.dta, as the simulation branch above takes
                ##  them; the standardisation set is built again so that its patterns hold the other condition's covariates)
                weight_of_each_person <- as.numeric(foreign::read.dta(file = file.path(paper_dir, "apms07arch.dta"), convert.factors = FALSE)$wt_ints1)
                if (length(weight_of_each_person) != s$N) stop("apms07arch.dta does not have the CLC fit's ", s$N, " people")
                source(file = file.path(paper_dir, "R_fn_sim_4class_joint_LC_MVOP_data.R"))
                data_for_the_key <- list(N = N, pop = as.integer(s$pop[rows_of_this_fit]), n_tests = as.integer(s$n_tests),
                                         n_covs_per_outcome = as.integer(s$n_covs_per_outcome[1, ]),
                                         X = array(s$X[1, , rows_of_this_fit, , drop = FALSE], dim = dim(s$X[, , rows_of_this_fit, , drop = FALSE])[-1]),
                                         X_prevalence = model_args_list$X_prev)
                standardisation_of_the_data <- fn_build_standardisation_set(stan_data = data_for_the_key, survey_weight = weight_of_each_person[rows_of_this_fit], verbose = FALSE)
                model_args_list$standardisation_index <- as.integer(standardisation_of_the_data$standardisation_index)
                model_args_list$standardisation_weight <- as.numeric(standardisation_of_the_data$standardisation_weight)
        } else {
                ## (the prior-only check on 100 rows: the CLC prior-only fit's own standardisation set, as before)
                if ((N != s$N) && !all(s$standardisation_index %in% rows_of_this_fit) && !identical(rows_of_this_fit, seq_len(s$N))) {
                        stop("the standardisation rows of the CLC fit are not all among the rows of this fit")
                }
                model_args_list$standardisation_index <- match(as.integer(s$standardisation_index), rows_of_this_fit)
                model_args_list$standardisation_weight <- as.numeric(s$standardisation_weight)
        }
        ## (BPD: the marginal Pr(B) that the CLC fit's own three prevalence priors imply, never a number typed in. Under
        ##  use_pop_prev_prior = 3 (CLC_MVOP_lp_grad_common_T.hpp:699-707) they are on Pr(A), Pr(B | not A) and Pr(A | B), with
        ##  log_OR >= 0, so Pr(B) = (1 - Pr(A)) Pr(B | not A) / (1 - Pr(A | B)), kept where Pr(B | not A) <= Pr(B | A) <= 1; its
        ##  logit mean and SD over a 150 x 150 x 150 grid of the three normal priors at equal-probability points, no random draws)
        if (condition == "BPD") {
                if (as.integer(s$use_pop_prev_prior) != 3) stop("the BPD prevalence prior of the 2LC is built for the CLC's use_pop_prev_prior = 3 only")
                z_grid <- qnorm((seq_len(150) - 0.5) / 150)
                grid <- expand.grid(z_A = z_grid, z_B_not_A = z_grid, z_A_given_B = z_grid)
                Pr_A <- plogis(as.numeric(s$prior_mu_logit_A_mean) + as.numeric(s$prior_mu_logit_A_sd) * grid$z_A)
                Pr_B_not_A <- plogis(as.numeric(s$prior_mu_logit_B_mean) + as.numeric(s$prior_mu_logit_B_sd) * grid$z_B_not_A)
                Pr_A_given_B <- plogis(as.numeric(s$prior_logit_prob_B_given_A_mean) + as.numeric(s$prior_logit_prob_B_given_A_sd) * grid$z_A_given_B)
                Pr_B <- (1 - Pr_A) * Pr_B_not_A / (1 - Pr_A_given_B)
                Pr_B_given_A <- Pr_A_given_B * Pr_B / Pr_A
                inside <- (Pr_B_given_A >= Pr_B_not_A) & (Pr_B_given_A <= 1)
                logit_Pr_B_implied_mean <- mean(qlogis(Pr_B[inside]))
                logit_Pr_B_implied_sd <- sd(qlogis(Pr_B[inside]))
                cat("BPD: the marginal Pr(B) implied by the CLC fit's priors: logit mean", logit_Pr_B_implied_mean, "SD", logit_Pr_B_implied_sd, "(", round(100 * mean(inside), 1), "% of the grid inside log_OR >= 0 )\n")
        }
        model_args_list$prior_logit_prevalence_mean <- if (condition == "autism") as.numeric(s$prior_mu_logit_A_mean) else logit_Pr_B_implied_mean
        model_args_list$prior_logit_prevalence_sd <- if (condition == "autism") as.numeric(s$prior_mu_logit_A_sd) else logit_Pr_B_implied_sd
        model_args_list$prior_sigma_logit_sd <- as.numeric(if (condition == "autism") s$prior_sigma_logit_A_sd else s$prior_sigma_logit_B_sd)
        model_args_list$prior_beta_prevalence_mean <- c(as.numeric(if (condition == "autism") s$prior_beta_prevalence_A_mean else s$prior_beta_prevalence_B_mean),
                                                        rep(0.0, n_covariates_of_the_other_condition))
        model_args_list$prior_beta_prevalence_sd <- c(as.numeric(if (condition == "autism") s$prior_beta_prevalence_A_sd else s$prior_beta_prevalence_B_sd),
                                                      rep(1.0, n_covariates_of_the_other_condition))
        cat("prevalence: the CLC's regression | covariates", model_args_list$n_prevalence_covariates, "| prior logit Pr", model_args_list$prior_logit_prevalence_mean,
            "SD", model_args_list$prior_logit_prevalence_sd, "| sigma SD", model_args_list$prior_sigma_logit_sd, "| standardisation rows", length(model_args_list$standardisation_index), "\n")
}
## (APMS_2LC_CI = 1: full conditional independence, every correlation of both classes known to be 0, the 2LC-CI model;
##  BayesMVP then sets CI from known_values_indicator_list and drops the correlation parameters)
conditional_independence <- ((if (exists("inputs") && !is.null(inputs[["APMS_2LC_CI"]])) inputs[["APMS_2LC_CI"]] else ("")) == "1")
if (conditional_independence) {
        known_indicator <- matrix(1L, nrow = n_tests, ncol = n_tests)
        diag(known_indicator) <- 0L
        model_args_list$known_values_indicator_list <- rep(list(known_indicator), n_class)
        model_args_list$known_values_list <- rep(list(matrix(0.0, nrow = n_tests, ncol = n_tests)), n_class)
        cat("full conditional independence: every correlation known to be 0\n")
}
cat("chosen cut-offs [class, test, j]:\n"); print(model_args_list$chosen_cutoffs)
cat("probit mean / SD of the Se / Sp priors [class, test, j, mean / SD]:\n"); print(model_args_list$prior_Se_Sp_link_mean_SD)
cat("intercept prior mean / SD [class, test]:\n"); print(sapply(prior_coeffs_mean_mat, function(m) m[1, ])); print(sapply(prior_coeffs_sd_mat, function(m) m[1, ]))
##
seed_value <- if (in_the_simulation) as.integer(simulated_dataset$seed) else 123
## (a top-up of a simulation fit, continued from its saved state by BayesMVP's own sampling call (BAYESMVP_CONTINUE_FROM_THE_STATE_OF
##  _THE_SAMPLER_IN, R/zz_sampling_call_of_a_fit_in_pieces.R), needs a seed of its own: APMS_2LC_SEED, set by fn_fit_a_seed)
if ((if (exists("inputs") && !is.null(inputs[["APMS_2LC_SEED"]])) inputs[["APMS_2LC_SEED"]] else ("")) != "") seed_value <- as.integer((if (exists("inputs") && !is.null(inputs[["APMS_2LC_SEED"]])) inputs[["APMS_2LC_SEED"]] else ("")))
init_object <- BayesMVP::initialise_model( Model_type = "LC_MVOP",
                                           stream = seed_value,
                                           sample_nuisance = TRUE,
                                           n_nuisance_override = NULL,
                                           model_args_list = model_args_list,
                                           compile = TRUE,
                                           force_recompile = FALSE,
                                           cmdstanr_model_fit_obj = NULL,
                                           Stan_data_list = NULL,
                                           Stan_model_file_path = NULL,
                                           Stan_cpp_user_header = NULL,
                                           Stan_cpp_flags = NULL,
                                           stanc_args = NULL,
                                           nuisance_params = NULL,
                                           names_of_the_nuisance_blocks_of_a_regular_library = NULL,
                                           N = NULL,
                                           make_args = NULL,
                                           auto_chunking = FALSE,
                                           Stan_model_math_functions = "Stan_math",
                                           BayesMVP_AVX_headers_folder = NULL)
prevalence_regression_fields <- c("use_prevalence_regression", "n_prevalence_covariates", "X_prev", "standardisation_index", "standardisation_weight",
                                  "prior_logit_prevalence_mean", "prior_logit_prevalence_sd", "prior_sigma_logit_sd", "prior_beta_prevalence_mean",
                                  "prior_beta_prevalence_sd")
prevalence_regression_args <- model_args_list[intersect(prevalence_regression_fields, names(model_args_list))]
cat("main parameters of the model:", init_object$n_params_main, "| use_prevalence_regression on initialise_model's list:", init_object$model_args_list$use_prevalence_regression, "\n")
model_args_list <- init_object$model_args_list
## (the prevalence regression's own fields, which initialise_model's list does not carry, back on the list the model is made from)
for (name in names(prevalence_regression_args)) model_args_list[[name]] <- prevalence_regression_args[[name]]
if (isTRUE(model_args_list$prior_only) != prior_only_of_this_fit) stop("the prior-only switch is not as asked")
##
n_chains_burnin <- 4
n_corrs <- n_tests * (n_tests - 1) / 2
n_thresholds_total <- sum(model_args_list$n_thr_per_ord_test)
fn_cutpoint_to_unconstrained <- function(x) {
        z <- 2 * (x - model_args_list$C_raw_lower) / (model_args_list$C_raw_upper - model_args_list$C_raw_lower) - 1
        atanh(pmin(pmax(z, -0.999), 0.999))
}
## (starting values, those of the PS7 ordinal runner, ordinal_LC_MVOP_final_benchmark_run_one_configuration.R:298-308: the
##  intercept beta at -1 in class 1 (no condition) and +1 in class 2 (the condition), every covariate coefficient 0.0, every raw
##  cut-point -2, every correlation 0.001, u_raw N(0, 0.01))
fn_beta_starts_of_a_class <- function(class_index) {
        b <- matrix(0.0, nrow = K, ncol = n_tests)
        b[1, ] <- if (class_index == 2) 1.0 else -1.0
        b
}
set.seed(seed_value)
init_lists_per_chain <- lapply(X = seq_len(n_chains_burnin), FUN = function(chain) {
        list( u_raw = matrix(stats::rnorm(n = n_tests * N, mean = 0.0, sd = 0.01), ncol = n_tests, nrow = N),
              Omega_unconstrained_vec = rep(list(rep(0.001, n_corrs)), n_class),
              beta = lapply(seq_len(n_class), fn_beta_starts_of_a_class),
              p_raw = if (prevalence_regression_of_this_fit) array(numeric(0)) else array(rep(atanh(2 * 0.05 - 1), s$n_pops)),
              prevalence_regression_raw = if (prevalence_regression_of_this_fit) array(c(model_args_list$prior_logit_prevalence_mean, log(0.5), rep(0.0, s$n_pops),
                                                                                           rep(0.0, model_args_list$n_prevalence_covariates))) else array(numeric(0)),
              C_unc_vec = rep(list(rep(fn_cutpoint_to_unconstrained(-2.0), n_thresholds_total)), n_class))
})
model_obj <- BayesMVP::MVP_model$new( Model_type = "LC_MVOP",
                                      model_args_list = model_args_list,
                                      sample_nuisance = TRUE)
n_burnin <- 500
## (a continued piece: its burn-in is not used (the saved eps, tau, metric and last positions are), so the fewest the burn-in
##  schedule takes with clip_iter = 70, as the CLC runner's continued piece, R_run_APMS_CLC_real_data_BayesMVP.R:1036)
is_a_continued_piece <- ((if (exists("inputs") && !is.null(inputs[["BAYESMVP_CONTINUE_FROM_THE_STATE_OF_THE_SAMPLER_IN"]])) inputs[["BAYESMVP_CONTINUE_FROM_THE_STATE_OF_THE_SAMPLER_IN"]] else ("")) != "")
if (is_a_continued_piece) n_burnin <- 100
## (a continued piece runs in the test order of its first piece, as the CLC runner's continued piece does
##  (R_run_APMS_CLC_real_data_BayesMVP.R:1034-1035, 1677-1678): the order the saved state holds, or, for a state saved before the
##  order was written into it, the order of the first piece's fit; with neither it stops, since its state would go into
##  columns of another order)
test_perm_override_of_this_fit <- NULL
if (is_a_continued_piece) {
        test_perm_override_of_this_fit <- as.integer(readRDS((if (exists("inputs") && !is.null(inputs[["BAYESMVP_CONTINUE_FROM_THE_STATE_OF_THE_SAMPLER_IN"]])) inputs[["BAYESMVP_CONTINUE_FROM_THE_STATE_OF_THE_SAMPLER_IN"]] else ("")))$test_perm)
        if ((length(test_perm_override_of_this_fit) == 0) && in_the_simulation) {
                first_piece <- readRDS(file = sub(pattern = "_top_up_[0-9]+[.]rds$", replacement = ".rds", x = (if (exists("inputs") && !is.null(inputs[["APMS_2LC_SIM_FIT_FILE"]])) inputs[["APMS_2LC_SIM_FIT_FILE"]] else (""))))
                test_perm_override_of_this_fit <- as.integer(if (!is.null(first_piece$hmc_info$test_perm)) first_piece$hmc_info$test_perm else first_piece$test_perm)
                ## (a first piece that recorded no order ran with reorder_cols_MVP = FALSE, so in the tests' own order)
                if (length(test_perm_override_of_this_fit) == 0) test_perm_override_of_this_fit <- seq_len(n_tests)
                rm(first_piece)
        }
        if (length(test_perm_override_of_this_fit) == 0) stop("neither the saved state nor the first piece holds a test order")
        cat("continued piece: test order of the first piece", test_perm_override_of_this_fit, "\n")
}
n_adapt <- as.integer(x = n_burnin - round(x = n_burnin / 10.0))
model_samples <- model_obj$sample( init_lists_per_chain = init_lists_per_chain,
                                   seed = seed_value,
                                   stream = seed_value,
                                   parallel_method = "RcppParallel",
                                   n_chains_burnin = n_chains_burnin,
                                   n_threads_WCP_burnin = NULL,
                                   n_chains_sampling = n_chains_sampling,
                                   n_superchains = 4,
                                   n_threads_WCP_sampling = 1,
                                   choose_num_chunks_and_n_threads_WCP_with_Paper_1_algorithm = TRUE,
                                   time_the_layout_choice = FALSE,
                                   max_threads = n_chains_sampling,
                                   n_burnin = n_burnin,
                                   n_adapt = n_adapt,
                                   n_iter = n_iter,
                                   adapt_delta = adapt_delta_of_this_fit,
                                   learning_rate = learning_rate_of_this_fit,
                                   eps_initial = NULL,
                                   eps_initial_iter = NULL,
                                   sample_nuisance = TRUE,
                                   diffusion_HMC = TRUE,
                                   diffusion_HMC_integrator = "kick_flow_kick",
                                   partitioned_HMC = FALSE,
                                   burnin_algorithm = "SNAPER",
                                   burnin_schedule = "automatic",
                                   ## (a continued piece, as the CLC runner's, R_run_APMS_CLC_real_data_BayesMVP.R:1610-1611, 1652, 1666: the
                                   ##  automatic schedule's own clip_iters for 100 burn-in iterations, one leapfrog step an iteration, since
                                   ##  its burn-in is not used)
                                   clip_iter = if (is_a_continued_piece) NULL else 70L,
                                   clip_iter_tau = if (is_a_continued_piece) NULL else 200L,
                                   n_refresh = as.integer(x = round(x = n_burnin / 20.0)),
                                   manual_tau = FALSE,
                                   tau_if_manual = 3.0,
                                   tau_weight_by_p_jump = TRUE,
                                   tau_ramp = "staged",
                                   eps_reinit_at_ChEES_handover = FALSE,
                                   eps_acceptance_mean = "harmonic",
                                   eps_reinit_after_pre_burnin = TRUE,
                                   tau_shrink_on_divergence = FALSE,
                                   tau_shrink_factor = 0.95,
                                   tau_shrink_min_divergent_chains = 2,
                                   share_tau_ii_across_chains_in_burnin = TRUE,
                                   force_multi_attempts_for_metric = FALSE,
                                   tau_initial = pi,
                                   tau_adaptation_block = "main",
                                   tau_sampling_scale = "none",
                                   tau_jitter_burnin = "uniform",
                                   tau_jitter_sampling_type = "uniform",
                                   randomize_tau_burnin = TRUE,
                                   randomize_tau_sampling = TRUE,
                                   theta_hat_us_rule = "running_mean_frozen",
                                   metric_type_main = "Empirical",
                                   metric_shape_main = "dense",
                                   ratio_M_main = 0.90,
                                   interval_width_main = 1L,
                                   metric_type_nuisance = "Empirical",
                                   metric_shape_nuisance = "diag",
                                   ratio_M_nuisance = 0.90,
                                   interval_width_nuisance = 1L,
                                   max_eps_main = 1.0,
                                   max_eps_nuisance = 1.0,
                                   max_tau_main = 50.0,
                                   max_tau_nuisance = 50.0,
                                   max_L = if (is_a_continued_piece) 1 else 1024,
                                   pre_burnin_L = if (is_a_continued_piece) 1 else NULL,
                                   M_decay_type = "inverse",
                                   M_decay_power = 0.50,
                                   M_decay_scale = n_adapt / 5.0,
                                   beta1_adam = 0.0,
                                   beta2_adam = 0.95,
                                   eps_adam = 1e-8,
                                   force_autodiff = FALSE,
                                   force_PartialLog = FALSE,
                                   multi_attempts = TRUE,
                                   metric_estimator = "pooled",
                                   metric_pooled_window_resets = "none",   ## (never the Stan windows: no resets, ONE window, as the CLC runner, R_run_APMS_CLC_real_data_BayesMVP.R:1575)
                                   metric_pooled_offdiagonal_shrinkage = "adaptive",
                                   esjd_jump_power = 2,
                                   tau_cost_exponent = 1.0,
                                   metric_update_rescales_eps_and_tau = TRUE,
                                   nuisance_jitter_scale = 0,
                                   tau_learning_rate_restart_at_metric_end = FALSE,
                                   metric_update_rescales_tau = TRUE,
                                   initial_eps_search_at_each_chain = FALSE,
                                   calibrate_eps_on_sampling_chains_before_sampling = FALSE,
                                   pooled_metric_warm_up = 16,
                                   metric_start_iter = as.integer(x = round(x = n_burnin / 10.0)),
                                   reorder_cols_MVP = TRUE,
                                   test_perm_override = test_perm_override_of_this_fit,
                                   debug = FALSE,
                                   store_log_lik_trace = FALSE,
                                   run_in_fresh_R_process = FALSE)
## (the test order this piece ran in, written into its saved state for the next piece, as R_run_APMS_CLC_real_data_BayesMVP.R:1772-1781)
file_the_state_of_the_sampler_was_saved_to <- (if (exists("inputs") && !is.null(inputs[["BAYESMVP_SAVE_THE_STATE_OF_THE_SAMPLER_TO"]])) inputs[["BAYESMVP_SAVE_THE_STATE_OF_THE_SAMPLER_TO"]] else (""))
if ((file_the_state_of_the_sampler_was_saved_to != "") && file.exists(file_the_state_of_the_sampler_was_saved_to)) {
        state_of_the_sampler <- readRDS(file_the_state_of_the_sampler_was_saved_to)
        if (is.null(state_of_the_sampler$test_perm)) {
                state_of_the_sampler$test_perm <- as.integer(model_samples$result$test_perm)
                if (length(state_of_the_sampler$test_perm) == 0) state_of_the_sampler$test_perm <- seq_len(n_tests)
                saveRDS(state_of_the_sampler, paste0(file_the_state_of_the_sampler_was_saved_to, ".being_written"))
                file.rename(paste0(file_the_state_of_the_sampler_was_saved_to, ".being_written"), file_the_state_of_the_sampler_was_saved_to)
        }
        cat("STATE OF THE SAMPLER: piece", state_of_the_sampler$piece, "| test order", state_of_the_sampler$test_perm, "\n")
        rm(state_of_the_sampler)
}
## (a simulation-study fit has 4 chains, one in each of the 4 superchains, so no nested R-hat: its gate is the R-hat of its estimands)
## (nested R-hat only for a real fit of 16 or more chains, never in the simulation)
model_fit <- model_samples$summary(save_log_lik_trace = FALSE, compute_nested_rhat = (!in_the_simulation) && (n_chains_sampling >= 16), compute_transformed_parameters = TRUE)
summary_gq <- model_fit$get_summary_generated_quantities()
summary_main <- model_fit$get_summary_main()
summary_tp <- model_fit$get_summary_transformed()
divergences <- model_fit$get_divergences()
hmc_info <- model_fit$get_HMC_info()
all_traces <- model_fit$get_all_traces()
##
## ---- Se and Sp of every test at its chosen cut-offs (the GQ Se_baseline_ord[test, cut-off] of LC_MVOP_cpp_skeleton.stan)
table_of_the_Se_Sp <- NULL
for (test_index in seq_len(n_tests)) for (j in seq_len(dim(s$chosen_cutoffs)[3])) {
        for (accuracy in c("Se", "Sp")) {
                class_index <- if (accuracy == "Se") 2 else 1
                k <- s$chosen_cutoffs[CLC_classes[class_index], tests[test_index], j]
                row <- summary_gq[summary_gq$parameter == paste0(accuracy, "_baseline_ord[", test_index, ",", k, "]"), ]
                table_of_the_Se_Sp <- rbind(table_of_the_Se_Sp, data.frame(condition = condition, CLC_test = tests[test_index], cutoff = k, accuracy = accuracy,
                                                                            median = row[["50%"]], lower = row[["2.5%"]], upper = row[["97.5%"]], n_eff = row$n_eff))
        }
}
min_ess <- min(table_of_the_Se_Sp$n_eff, na.rm = TRUE)
cat("min ESS (Se/Sp table):", min_ess, "\n")
print(table_of_the_Se_Sp)
## ---- a simulation-study fit: the survey-standardised prevalence and the Se and Sp of each test across the locked clinical
##      middle bands, draw by draw (fn_survey_standardised_estimands_of_a_2LC_fit, CLC_MVOP_sim_helpers.R), named as the CLC's;
##      its summaries only, in sim_study_CLC_MVOP, never its draws
if (in_the_simulation) {
        source(file.path(paper_dir, "CLC_MVOP_sim_helpers.R"))
        source(file.path(paper_dir, "R_locked_APMS_middle_bands.R"))
        ## ---- a top-up (APMS_2LC_JOIN_THE_MAIN_DRAWS_IN): the main draws of the earlier pieces [iteration, chain, parameter] first,
        ##      this piece's after them, and the divergences and iterations of all pieces; the joined draws are saved
        ##      (APMS_2LC_SAVE_THE_MAIN_DRAWS_TO) for the next top-up, so the estimands below are those of the whole fit
        trace_of_the_fit <- all_traces$traces_as_arrays$trace_params_main
        n_divs_of_the_fit <- as.numeric(divergences$n_divs)
        file_of_the_earlier_draws <- (if (exists("inputs") && !is.null(inputs[["APMS_2LC_JOIN_THE_MAIN_DRAWS_IN"]])) inputs[["APMS_2LC_JOIN_THE_MAIN_DRAWS_IN"]] else (""))
        if (file_of_the_earlier_draws != "") {
                earlier <- readRDS(file_of_the_earlier_draws)
                if (!identical(dim(earlier$trace_params_main)[2:3], dim(trace_of_the_fit)[2:3])) stop("the earlier pieces' draws have not this piece's chains and parameters: ", file_of_the_earlier_draws)
                n_it_1 <- dim(earlier$trace_params_main)[1]; n_it_2 <- dim(trace_of_the_fit)[1]
                ## (the iterations of the joined draws are unnamed: this piece's names are only its own n_it_2)
                names_of_the_joined <- dimnames(trace_of_the_fit)
                if (!is.null(names_of_the_joined)) names_of_the_joined[1] <- list(NULL)
                joined <- array(NA_real_, dim = c(n_it_1 + n_it_2, dim(trace_of_the_fit)[2], dim(trace_of_the_fit)[3]), dimnames = names_of_the_joined)
                joined[seq_len(n_it_1), , ] <- earlier$trace_params_main
                joined[n_it_1 + seq_len(n_it_2), , ] <- trace_of_the_fit
                trace_of_the_fit <- joined
                n_divs_of_the_fit <- as.numeric(earlier$n_divs) + n_divs_of_the_fit
                cat("joined to the earlier pieces:", n_it_1, "+", n_it_2, "iterations a chain,", n_divs_of_the_fit, "divergences in all\n")
        }
        divergences$n_divs <- n_divs_of_the_fit
        hmc_info$n_iter <- dim(trace_of_the_fit)[1]
        file_to_save_the_draws_to <- (if (exists("inputs") && !is.null(inputs[["APMS_2LC_SAVE_THE_MAIN_DRAWS_TO"]])) inputs[["APMS_2LC_SAVE_THE_MAIN_DRAWS_TO"]] else (""))
        if (file_to_save_the_draws_to != "") {
                saveRDS(list(trace_params_main = trace_of_the_fit, n_divs = n_divs_of_the_fit), paste0(file_to_save_the_draws_to, ".being_written"))
                file.rename(paste0(file_to_save_the_draws_to, ".being_written"), file_to_save_the_draws_to)
        }
        summary_of_the_sim_estimands <- fn_survey_standardised_estimands_of_a_2LC_fit( trace_params_main = trace_of_the_fit,
                                                                                       names_params_main = summary_main$parameter,
                                                                                       X_of_each_class_and_test = X,
                                                                                       pop = as.integer(s$pop[rows_of_this_fit]),
                                                                                       weight_of_each_person = as.numeric(simulated_dataset$weight),   ## (the drawn people's phase-one weights, wt_ints1)
                                                                                       n_pops = as.integer(s$n_pops),
                                                                                       n_thr_per_ord_test = as.integer(model_args_list$n_thr_per_ord_test),
                                                                                       C_raw_lower = model_args_list$C_raw_lower,
                                                                                       C_raw_upper = model_args_list$C_raw_upper,
                                                                                       CLC_tests = tests,
                                                                                       chosen_cutoffs_of_each_CLC_test = fn_get_locked_APMS_middle_bands()$by_index,
                                                                                       name_of_the_prevalence = if (condition == "autism") "prev_A_overall" else "prev_B_overall",
                                                                                       index_of_the_whole_population = as.integer(s$n_pops) + 1L,
                                                                                       X_prev = if (prevalence_regression_of_this_fit) model_args_list$X_prev else NULL)
        print(summary_of_the_sim_estimands, row.names = FALSE, digits = 3)
        run_tag <- paste0("LC_MVOP_2LC_", condition, "_", (if (exists("inputs") && !is.null(inputs[["APMS_2LC_OUTPUT_TAG"]])) inputs[["APMS_2LC_OUTPUT_TAG"]] else ("")), "_iter", n_iter, "_chains", n_chains_sampling, "_sim_N", N, "_seed_", simulated_dataset$seed)
        ## (a top-up's file is named from the first piece's, by fn_fit_a_seed: APMS_2LC_SIM_FIT_FILE)
        if ((if (exists("inputs") && !is.null(inputs[["APMS_2LC_SIM_FIT_FILE"]])) inputs[["APMS_2LC_SIM_FIT_FILE"]] else ("")) != "") run_tag <- sub("[.]rds$", "", basename((if (exists("inputs") && !is.null(inputs[["APMS_2LC_SIM_FIT_FILE"]])) inputs[["APMS_2LC_SIM_FIT_FILE"]] else (""))))
        saveRDS(object = list(summary_of_the_sim_estimands = summary_of_the_sim_estimands, min_ess = min_ess, summary_main = summary_main, divergences = divergences, hmc_info = hmc_info,
                              adapt_delta = adapt_delta_of_this_fit, learning_rate = learning_rate_of_this_fit, file_of_the_CLC_fit_of_the_priors = file_of_the_CLC_prior_only_fit,
                              simulated_dataset = list(path = simulated_dataset_path, seed = simulated_dataset$seed, drawn_rows = rows_of_this_fit)),
                file = file.path(output_dir, paste0(run_tag, ".rds")))
        cat("Saved", file.path(output_dir, paste0(run_tag, ".rds")), "\n")
} else {
        real_tag_suffix <- if ((((if (exists("inputs") && !is.null(inputs[["APMS_2LC_OUTPUT_TAG"]])) inputs[["APMS_2LC_OUTPUT_TAG"]] else (""))) != "")) paste0("_", (if (exists("inputs") && !is.null(inputs[["APMS_2LC_OUTPUT_TAG"]])) inputs[["APMS_2LC_OUTPUT_TAG"]] else (""))) else "_data_and_priors_of_the_CLC_model_13"
        run_tag <- if (prior_only_of_this_fit) paste0("LC_MVOP_2LC_", condition, "_prior_only_N100_iter", n_iter, "_chains", n_chains_sampling, "_priors_of_the_CLC_model_13_prior_only") else paste0("LC_MVOP_2LC_", condition, "_real_APMS_N", N, "_iter", n_iter, "_chains", n_chains_sampling, real_tag_suffix, if (conditional_independence) "_CI" else "")
        saveRDS(object = list(table_of_the_Se_Sp = table_of_the_Se_Sp, min_ess = min_ess, summary_main = summary_main, summary_transformed = summary_tp, summary_generated_quantities = summary_gq,
                              divergences = divergences, hmc_info = hmc_info, model_args_list = model_args_list, file_of_the_CLC_prior_only_fit = file_of_the_CLC_prior_only_fit),
                file = file.path(output_dir, paste0(run_tag, ".rds")))
        ## ---- every draw of the fit (the main parameters and the generated quantities), as the CLC runner saves them
        ##      (R_run_APMS_CLC_real_data_BayesMVP.R:1481-1492): DGM 3's adjustment for the posterior spread reads them
        saveRDS(object = list(trace_params_main = all_traces$traces_as_arrays$trace_params_main,
                              trace_generated_quantities = all_traces$traces_as_arrays$trace_generated_quantities,
                              names_params_main = summary_main$parameter,
                              names_generated_quantities = summary_gq$parameter,
                              hmc_info = hmc_info),
                file = file.path(output_dir, paste0(run_tag, "_draws.rds")),
                compress = FALSE)
        cat("Saved", file.path(output_dir, paste0(run_tag, "_draws.rds")), "\n")
        cat("Saved", file.path(output_dir, paste0(run_tag, ".rds")), "\n")
}
