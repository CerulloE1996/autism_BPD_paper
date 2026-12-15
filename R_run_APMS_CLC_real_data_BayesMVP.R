#### -------------------------------------------------------------------------------------
#### R_run_APMS_CLC_real_data_BayesMVP.R
####
#### Fit any of the four APMS 2007 model configurations (with SW06 correlation bounds or
#### free (-1, 1) correlations and optional label constraint) on the full APMS 2007
#### dataset (N = 7403) using BayesMVP Model_type = "CLC_MVOP" with the NicoStan /
#### MetaOrdDTA simulation study sampler settings and Paper 1 chunk selection.
####
#### Usage:
####   Rscript R_run_APMS_CLC_real_data_BayesMVP.R \
####       <config_name> <corr_mode> <use_label_constraint> <output_dir> \
####       <n_chains_burnin> <n_chains_sampling> <n_burnin> <n_iter> <seed>
#### -------------------------------------------------------------------------------------

## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( APMS_FROZEN_LIBRARY = NULL,
                        HOME = NULL,
                        APMS_LIBRARY_BEFORE_THE_FROZEN_ONE = NULL,
                        APMS_SCRIPT_DIR = NULL,
                        APMS_FIT_NUMBER = NULL,
                        APMS_SEED = NULL,
                        APMS_LABEL_CONSTRAINT = NULL,
                        APMS_SIMULATED_DATASET = NULL,
                        CLC_SIM_OUTPUT_DIR = NULL,
                        APMS_MARGINAL_LOO_OF_THE_FIT = NULL,
                        APMS_N_CHAINS_SAMPLING = NULL,
                        APMS_N_BURNIN = NULL,
                        APMS_N_ITER = NULL,
                        APMS_PRIOR_ONLY = NULL,
                        APMS_ADAPT_DELTA = NULL,
                        APMS_POOL_CORR = NULL,
                        APMS_PRIOR_LKJ = NULL,
                        APMS_POOL_CUTPOINTS = NULL,
                        APMS_PRIOR_KAPPA_MEDIAN = NULL,
                        APMS_PRIOR_KAPPA_SD = NULL,
                        APMS_NUISANCE_PARAMS = NULL,
                        APMS_SAMPLER_TAG = NULL,
                        APMS_PRIOR_SIGMA_LOGIT_SD = NULL,
                        APMS_PRIOR_SIGMA_LOGIT_A_SD = NULL,
                        APMS_PRIOR_DIRICHLET_ALPHA = NULL,
                        APMS_PRIOR_DIRICHLET_TESTS = NULL,
                        APMS_WEAK_PREV_COV_SD_CLINICAL = NULL,
                        APMS_PREV_A_AGE_SD = NULL,
                        APMS_PREV_SEX_SD = NULL,
                        APMS_SE_SP_PRIOR_SD_MULTIPLIER = NULL,
                        APMS_GAP_PRIOR_SD_MULTIPLIER = NULL,
                        APMS_SP_GAP_MEAN_MULTIPLIER = NULL,
                        APMS_SE_GAP_MEAN_MULTIPLIER = NULL,
                        APMS_PRIOR_Q_95 = NULL,
                        APMS_PRIOR_A_95 = NULL,
                        APMS_SCID_SP_GE5_PROBIT = NULL,
                        APMS_SE_SP_ON_MARGINAL = NULL,
                        APMS_FULL_ASPD_STRATA = NULL,
                        APMS_CONSENT_ON_PREVALENCE = NULL,
                        APMS_SCREEN_PRIOR_AT_4 = NULL,
                        APMS_MARGINAL_PRIORS_MODERN = NULL,
                        APMS_POPULATION_RATE_PRIORS = NULL,
                        APMS_COMMUNITY_AUTISM_SE_PRIORS = NULL,
                        APMS_WEAK_GAP_SD = NULL,
                        SLURM_CPUS_PER_TASK = NULL,
                        APMS_TEST_ORDER = NULL,
                        APMS_PRIOR_LKJ_GLOBAL = NULL,
                        APMS_PRIOR_LKJ_DEPARTURE = NULL,
                        APMS_PRIOR_LAMBDA_SHAPES = NULL,
                        APMS_ADOS_SE_PRIOR_AT_4_AND_10 = NULL,
                        APMS_BPD_SCREEN_SE_PRIOR_AT_2_AND_7 = NULL,
                        APMS_SE_SP_PRIOR_CUTOFF_CORRELATION = NULL,
                        APMS_SE_SP_PRIOR_CUTOFF_CORRELATION_TESTS = NULL,
                        APMS_BPD_SCREEN_SE_PRIOR_AT_2_AND_4 = NULL,
                        APMS_SAVE_LOG_LIK = NULL,
                        APMS_PREVALENCE_COVARIATES = NULL,
                        APMS_ACCURACY_COVARIATES = NULL,
                        APMS_POP1_OWN_INTERCEPT = NULL,
                        APMS_PERFECT_REFERENCES = NULL,
                        APMS_BINARY_REFERENCES = NULL,
                        APMS_CONDITIONAL_INDEPENDENCE = NULL,
                        APMS_INTERCEPT_PRIOR_SD = NULL,
                        APMS_PRIORS_OF_THE_FIT = NULL,
                        APMS_SAVE_THE_STAN_DATA_AND_STOP = NULL,
                        APMS_COUNT_LABEL_CONSTRAINT_VIOLATIONS = NULL,
                        APMS_MARGINAL_LOO_ITERATIONS_PER_CHAIN = NULL,
                        APMS_TEST_ORDER_OF_THE_DGM = NULL,
                        BAYESMVP_CONTINUE_FROM_THE_STATE_OF_THE_SAMPLER_IN = NULL,
                        APMS_INITS_FROM_THE_DGM = NULL,
                        APMS_SIM_RUN_TAG = NULL,
                        APMS_LP_GRAD_CHECK_OF_THE_NUISANCE_BLOCKS = NULL,
                        APMS_FD_GRADIENT_CHECK_OF_THE_PREVALENCE_PARAMETERS = NULL,
                        APMS_SAVE_THE_WHOLE_STAN_DATA_TO = NULL,
                        APMS_NUM_CHUNKS_SAMPLING = NULL,
                        APMS_NUM_CHUNKS_BURNIN = NULL,
                        APMS_TAU_INITIAL = NULL,
                        APMS_BURNIN_ALGORITHM = NULL,
                        APMS_TAU_ADAPTATION_BLOCK = NULL,
                        APMS_LEARNING_RATE = NULL,
                        APMS_TAU_LEARNING_RATE_RESTART_AT_METRIC_END = NULL,
                        APMS_METRIC_UPDATE_RESCALES_EPS_AND_TAU = NULL,
                        APMS_METRIC_UPDATE_RESCALES_TAU = NULL,
                        APMS_EPS_REINIT_AT_HANDOVER = NULL,
                        APMS_EPS_REINIT_AFTER_PRE_BURNIN = NULL,
                        APMS_METRIC_SHAPE_MAIN = NULL,
                        APMS_RATIO_M_MAIN = NULL,
                        APMS_INTERVAL_WIDTH_MAIN = NULL,
                        APMS_METRIC_OFFDIAGONAL_SHRINKAGE = NULL,
                        APMS_THETA_HAT_US_RULE = NULL,
                        APMS_TAU_INTEREST_ONLY = NULL,
                        APMS_STREAM = NULL,
                        APMS_TIME_THE_LAYOUT_CHOICE = NULL,
                        APMS_ESJD_JUMP_POWER = NULL,
                        APMS_REORDER = NULL,
                        BAYESMVP_SAVE_THE_STATE_OF_THE_SAMPLER_TO = NULL,
                        APMS_SAVE_THE_BURNIN_OF_THIS_RUN_TO = NULL,
                        APMS_MARGINAL_LOO_FRESH_NUISANCE_VALUES = NULL,
                        APMS_MARGINAL_LOO_THREADS = NULL,
                        APMS_SAVE_THE_DRAWS_OF_A_SIM_FIT = NULL,
                        APMS_SAVE_THE_ESTIMAND_DRAWS_TO = NULL,
                        APMS_ESTIMAND_NAMES_FILE = NULL)
}

library_of_the_CLC_MVOP_real_fits <- (if (exists("inputs") && !is.null(inputs[["APMS_FROZEN_LIBRARY"]])) inputs[["APMS_FROZEN_LIBRARY"]] else (.libPaths()[1]))   ## (APMS_FROZEN_LIBRARY: the same NicoStan and BayesMVP installed on ALICE, the simulation study's)   ## the NicoStan and BayesMVP frozen for this paper on the local HPC (no later build or reinstall touches it; every other package comes from the main library after it)   ## the installed NicoStan with mu_logit_B_given_A among the CLC_MVOP scalars of R_fn_init_initial_values
if (!dir.exists(paths = path.expand(path = library_of_the_CLC_MVOP_real_fits))) library_of_the_CLC_MVOP_real_fits <- file.path((if (exists("inputs") && !is.null(inputs[["HOME"]])) inputs[["HOME"]] else ("")), "R_library_4.3.1_CLC_26_Nov")   ## on ALICE (both accounts) the same NicoStan and BayesMVP are installed there
.libPaths(c(library_of_the_CLC_MVOP_real_fits, .libPaths()))
library_before_the_frozen_one <- (if (exists("inputs") && !is.null(inputs[["APMS_LIBRARY_BEFORE_THE_FROZEN_ONE"]])) inputs[["APMS_LIBRARY_BEFORE_THE_FROZEN_ONE"]] else (""))   ## a test library loaded before the frozen one (a BayesMVP change tested before it goes into the frozen library)
## (unset = the fast build of the dense metric, T4 (build_the_CLC_test_library_T4_with_the_inverse_from_the_factor_and_AS1.sh), on
##  every machine that has it, since the default burn-in below is the dense metric; "none" = no library before the frozen one)
## (T5: T4 with the dense sampling step fixed, ONE read-only copy of the metric and the model arguments shared by every chain and
##  one dense product per leapfrog step in place of two, plus the fit in pieces)
library_of_the_fast_dense_build <- .libPaths()[1]
if (library_before_the_frozen_one == "" && dir.exists(library_of_the_fast_dense_build)) library_before_the_frozen_one <- library_of_the_fast_dense_build
if (library_before_the_frozen_one == "none") library_before_the_frozen_one <- ""
if (library_before_the_frozen_one != "") .libPaths(c(library_before_the_frozen_one, .libPaths()))
library(NicoStan)
library(BayesMVP)
## (the BayesMVP of the sim's T5 libraries, HPC and ALICE, still has the validate_y_tests_ordinal that stops on a binary reference test
##  with no observed positive, which a small sim dataset can draw (DGM 3 N 500 V 10 seeds 8 and 13: no verified ADOS-4 >= 7); BayesMVP's
##  source has the fix, R_fns_misc_BayesMVP.R:970-975, as the frozen CLC-paper library: when the loaded one lacks it, the source's is used)
if (!any(grepl(pattern = "%in% c(0, 1)", x = deparse(BayesMVP:::validate_y_tests_ordinal), fixed = TRUE))) {
        file_of_the_fixed_validator <- c(system.file("BayesMVP/R/R_fns_misc_BayesMVP.R", package = "BayesMVP"),
                                         file.path((if (exists("inputs") && !is.null(inputs[["APMS_SCRIPT_DIR"]])) inputs[["APMS_SCRIPT_DIR"]] else (getwd())), "R_fns_misc_BayesMVP.R"))
        file_of_the_fixed_validator <- file_of_the_fixed_validator[file.exists(file_of_the_fixed_validator)][1]
        if (is.na(file_of_the_fixed_validator)) stop("the loaded BayesMVP has the old validate_y_tests_ordinal and R_fns_misc_BayesMVP.R is not found")
        utils::assignInNamespace(x = "validate_y_tests_ordinal", value = local({ source(file_of_the_fixed_validator, local = TRUE); validate_y_tests_ordinal }), ns = "BayesMVP")
        cat("validate_y_tests_ordinal taken from", file_of_the_fixed_validator, "\n")
}
library(dplyr)
library(tibble)

script_dir_use <- (if (exists("inputs") && !is.null(inputs[["APMS_SCRIPT_DIR"]])) inputs[["APMS_SCRIPT_DIR"]] else (getwd()))   ## (APMS_SCRIPT_DIR: the folder of the files on ALICE, the simulation study's)
if (!dir.exists(paths = script_dir_use)) script_dir_use <- getwd()   ## on ALICE the runner, the builder, the middle-bands file and the data file sit together in the folder the job starts in
source(file = file.path(script_dir_use, "R_fn_build_locked_APMS_4_prior_sets.R"))

#### -------------------------------------------------------------------------------------
#### Inverse tanh mapping from C_raw in (C_raw_lower, C_raw_upper) to C_unc
#### -------------------------------------------------------------------------------------
fn_cutpoint_raw_to_unc <- function( c_raw_val,
                                    c_raw_lower,
                                    c_raw_upper) {
  
        z_scaled <- 2.0 * (c_raw_val - c_raw_lower) / (c_raw_upper - c_raw_lower) - 1.0
        z_clamped <- pmin(pmax(z_scaled, -0.999), 0.999)
        return(atanh(x = z_clamped))
        
}

#### -------------------------------------------------------------------------------------
#### Build per-chain initial values matching CLC_MVOP_cpp_skeleton.stan parameters block
#### -------------------------------------------------------------------------------------
fn_build_CLC_MVOP_inits <- function( stan_data,
                                     n_chains_burnin,
                                     seed_value) {
  
        set.seed(seed = seed_value)
        n_obs <- as.integer(x = stan_data$N)
        n_tests <- as.integer(x = stan_data$n_tests)
        n_class <- 4L
        n_pops <- as.integer(x = stan_data$n_pops)
        n_prev_cov <- as.integer(x = stan_data$n_prevalence_covariates)
        n_ord <- as.integer(x = stan_data$n_ordinal_tests)
        n_thr_per_ord <- as.integer(x = stan_data$n_thr_per_ord_test)
        n_total_C <- sum(n_thr_per_ord)
        n_cov_total <- as.integer(x = sum(stan_data$n_covs_per_outcome))
        pool_corr <- as.integer(x = stan_data$pool_correlations_across_classes)

        n_corrs_total <- 0L
        for (class_index in seq_len(length.out = n_class)) {
                kvi_c <- stan_data$known_values_indicator_list[class_index, , ]
                n_corrs_total <- n_corrs_total + as.integer(x = sum(kvi_c[lower.tri(x = kvi_c)] == 0))
        }
        kvi_1 <- stan_data$known_values_indicator_list[1L, , ]
        n_corrs_global <- if (pool_corr == 1L) {
                as.integer(x = sum(kvi_1[lower.tri(x = kvi_1)] == 0))
        } else {
                0L
        }

        ## ---- the starting values of the PS7 LC-MVOP runner (ordinal_LC_MVOP_final_benchmark_run_one_configuration.R, lines 288-309),
        ##      the same in every chain: every correlation parameter 0.001, u_raw N(0, 0.01). The coefficients (beta_vec) and the
        ##      cut-points (C_unc_vec) of the four classes start at the posterior means of the best fit of the 16, set after this
        ##      function; the raw -2.0 cut-points here are the starts of a marginal-LOO run only
        class_D_mat <- matrix( data = c(0L, 1L, 0L, 1L, 0L, 0L, 1L, 1L),
                               nrow = 4L,
                               ncol = 2L)
        test_cond_vec <- as.integer(x = stan_data$test_condition)
        C_unc_of_every_cutpoint <- fn_cutpoint_raw_to_unc( c_raw_val = -2.0,
                                                           c_raw_lower = stan_data$C_raw_lower,
                                                           c_raw_upper = stan_data$C_raw_upper)
        beta_start <- numeric(length = n_cov_total)   ## (set after this function, from the best fit's posterior means)

        init_list <- lapply( X = seq_len(length.out = n_chains_burnin),
                             FUN = function(chain_index) {
                                     chain_init <- list( u_raw = matrix( data = stats::rnorm(n = n_tests * n_obs, mean = 0.0, sd = 0.01),
                                                                         nrow = n_obs,
                                                                         ncol = n_tests),
                                                         Omega_unconstrained_vec = rep(x = 0.001, times = n_corrs_total),
                                                         Omega_global_unconstrained_vec = rep(x = 0.001, times = n_corrs_global),
                                                         lambda_class = if (pool_corr == 1L) {
                                                                 rep(x = 0.225,
                                                                     times = n_class)
                                                         } else {
                                                                 numeric(length = 0L)
                                                         },
                                                         beta_vec = beta_start,
                                                         beta_prevalence_A = numeric(length = n_prev_cov),
                                                         beta_prevalence_B = numeric(length = n_prev_cov),
                                                         z_logit_A = numeric(length = n_pops),
                                                         z_logit_B = numeric(length = n_pops),
                                                         mu_logit_A = stan_data$prior_mu_logit_A_mean,
                                                         mu_logit_B = stan_data$prior_mu_logit_B_mean,
                                                         sigma_logit_A = 0.35,
                                                         sigma_logit_B = 0.35,
                                                         log_OR = 1.50,
                                                         C_unc_vec = rep(x = list(rep(x = C_unc_of_every_cutpoint, times = n_total_C)), times = n_class))
                                     return(chain_init)
                             })
        return(init_list)
        
}

#### -------------------------------------------------------------------------------------
#### Main entry point (full APMS 2007 dataset, N = 7403)
#### -------------------------------------------------------------------------------------
##
## ---- the 8 fits: prior set x correlations, each with its own seed (the seeds of the earlier launches of these fits)
##
fits <- data.frame( config_name = rep(c("set1_weak_modern", "set2_weak_old2007", "set3_clin_modern", "set4_clin_old2007",
                                        "set1_weak_tightened_modern", "set2_weak_tightened_old2007"), each = 2),
                    corr_mode   = rep(c("SW06_corr", "free_corr"), times = 6),
                    seed_value  = 101:112,
                    n_iter      = rep(500, times = 12))   ## N = 500 QC against Stan (500 burn-in + 500 sampling); fits 9 to 12 = the weak sets with their covariate priors tightened (the original weak sets mixed very poorly at the full N)
##
fit_number <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_FIT_NUMBER"]])) inputs[["APMS_FIT_NUMBER"]] else ("1")))   ## 1 to 12, a row of fits (1 when run by hand)
config_name <- fits$config_name[fit_number]
corr_mode <- fits$corr_mode[fit_number]
seed_value <- fits$seed_value[fit_number]
if ((if (exists("inputs") && !is.null(inputs[["APMS_SEED"]])) inputs[["APMS_SEED"]] else ("")) != "") seed_value <- as.integer((if (exists("inputs") && !is.null(inputs[["APMS_SEED"]])) inputs[["APMS_SEED"]] else ("")))   ## (a replicate's own seed: the paired repeats of two samplers share it)
use_label_constraint <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_LABEL_CONSTRAINT"]])) inputs[["APMS_LABEL_CONSTRAINT"]] else ("1")))   ## always on (1): the class with only a reference test's condition at least the class with neither, a lower bound on its intercept (the two reference tests, CLC_MVOP_lp_grad_common_T.hpp section 4); 0 only to test it
N_use <- NULL   ## the first N_use rows by population (fn_build_locked_APMS_4_prior_set's n_rows_kept); NULL = all 7403
output_dir <- file.path(script_dir_use, "real_APMS_CLC_MVOP_fits")
## ---- APMS_SIMULATED_DATASET: one dataset of the simulation study, an .rds with seed, drawn_rows (the real respondents the
##      simulated people were drawn from, with equal chance) and y (their simulated results, -1 where not observed). The fit is
##      the same model and priors with that dataset in place of the real people (see the block before the sampler), and it is
##      saved in sim_study_CLC_MVOP
simulated_dataset_path <- (if (exists("inputs") && !is.null(inputs[["APMS_SIMULATED_DATASET"]])) inputs[["APMS_SIMULATED_DATASET"]] else (""))
if (simulated_dataset_path != "") output_dir <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_OUTPUT_DIR"]])) inputs[["CLC_SIM_OUTPUT_DIR"]] else (file.path(script_dir_use, "sim_study_CLC_MVOP")))   ## (the sim study's own folder when set, e.g. the locked-baseline sim study's; unset = sim_study_CLC_MVOP as before)
##
## ---- the sampler: the MetaOrdDTA sim study NicoStan settings (adapt_delta 0.8 below, in sample())
##
n_chains_burnin <- if ((if (exists("inputs") && !is.null(inputs[["APMS_MARGINAL_LOO_OF_THE_FIT"]])) inputs[["APMS_MARGINAL_LOO_OF_THE_FIT"]] else ("")) != "") 1 else 4   ## (a marginal-LOO run only builds the model in the fitted order: one chain and one thread, so the LOO of every fit can run at once)
n_chains_sampling <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_N_CHAINS_SAMPLING"]])) inputs[["APMS_N_CHAINS_SAMPLING"]] else ("16")))   ## 16 sampling chains (64 for the ESS 10,000 prior-only check)
iter_tag_chains <- if (n_chains_sampling == 16) "" else paste0("_chains", n_chains_sampling)
n_burnin <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_N_BURNIN"]])) inputs[["APMS_N_BURNIN"]] else ("500")))   ## (500 unless set, e.g. a sim cell's pilot rerun with 1000)
n_iter <- fits$n_iter[fit_number]
iter_tag <- if ((((if (exists("inputs") && !is.null(inputs[["APMS_N_ITER"]])) inputs[["APMS_N_ITER"]] else (""))) != "")) paste0("_iter", (if (exists("inputs") && !is.null(inputs[["APMS_N_ITER"]])) inputs[["APMS_N_ITER"]] else (""))) else ""   ## APMS_N_ITER overrides n_iter (high-ESS QC runs)
if ((((if (exists("inputs") && !is.null(inputs[["APMS_N_ITER"]])) inputs[["APMS_N_ITER"]] else (""))) != "")) n_iter <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_N_ITER"]])) inputs[["APMS_N_ITER"]] else ("")))
prior_only <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_ONLY"]])) inputs[["APMS_PRIOR_ONLY"]] else ("0")))   ## 1 = prior-only fit (the transformed parameters, so each class's Omega, are saved too)
iter_tag <- paste0(iter_tag, iter_tag_chains)
adapt_delta_of_this_fit <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_ADAPT_DELTA"]])) inputs[["APMS_ADAPT_DELTA"]] else ("0.80")))   ## 0.80 unless a simulation cell's pilot had fits over 1% divergent
if (adapt_delta_of_this_fit != 0.80) iter_tag <- paste0(iter_tag, "_AD", adapt_delta_of_this_fit)
if (prior_only == 1) iter_tag <- paste0(iter_tag, "_prior_only")
if (prior_only == 1) N_use <- 100   ## (a prior-only fit has no likelihood: the first 100 rows, never more, so it runs fast)
if ((prior_only == 1) && (is.null(N_use) || (N_use > 100))) stop("a prior-only fit runs on at most 100 rows (N_use), never the full dataset")
pool_correlations <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_POOL_CORR"]])) inputs[["APMS_POOL_CORR"]] else ("0")))   ## 0 = each class its own correlation matrix (no partial pooling), bounds unchanged
prior_LKJ_per_class <- as.numeric(strsplit((if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_LKJ"]])) inputs[["APMS_PRIOR_LKJ"]] else ("4,4,4,4")), ",")[[1]])   ## the LKJ eta of each class (classes 00, 10, 01, 11) when not pooled
if (pool_correlations == 0) iter_tag <- paste0(iter_tag, "_no_pooling_LKJ_", paste(prior_LKJ_per_class, collapse = "_"))
pool_cutpoints <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_POOL_CUTPOINTS"]])) inputs[["APMS_POOL_CUTPOINTS"]] else ("0")))   ## 1 = the cut-points of the 4 classes partially pooled as MetaOrdDTA's HSROC random cut-point popmed model pools its studies, one kappa and dirichlet_phi per test (CLC_MVOP_cpp_skeleton.stan); 0 = each class its own cut-points
prior_kappa_median <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_KAPPA_MEDIAN"]])) inputs[["APMS_PRIOR_KAPPA_MEDIAN"]] else ("50")))   ## log(kappa) ~ student_t(1000, log(median), SD) of each test; 50 and SD 0.50 (unset): 95% of kappa 18.8 to 133.2, median 50; the kappa sensitivity fits: median 100 with SD 1.00 (95% 14.1 to 712), else SD 0.75 (23.0 to 436)
prior_kappa_mean <- log(prior_kappa_median)
prior_kappa_SD <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_KAPPA_SD"]])) inputs[["APMS_PRIOR_KAPPA_SD"]] else ("0.50")))
prior_kappa_dof <- 1000   ## (MetaOrdDTA's R_fn_set_priors_MA.R)
if (pool_cutpoints == 1) iter_tag <- paste0(iter_tag, "_popmed4_C_kappa", prior_kappa_median, "_SD", prior_kappa_SD)
if ((if (exists("inputs") && !is.null(inputs[["APMS_FROZEN_LIBRARY"]])) inputs[["APMS_FROZEN_LIBRARY"]] else ("")) == R.home("library")) iter_tag <- paste0(iter_tag, "_mainlib")   ## (a fit on the main library, NicoStan and BayesMVP as built there now, never writes over the files of a fit on the frozen library)
if ((if (exists("inputs") && !is.null(inputs[["APMS_NUISANCE_PARAMS"]])) inputs[["APMS_NUISANCE_PARAMS"]] else ("u_raw")) != "u_raw") iter_tag <- paste0(iter_tag, "_nuisance_", gsub(pattern = ",", replacement = "_", x = (if (exists("inputs") && !is.null(inputs[["APMS_NUISANCE_PARAMS"]])) inputs[["APMS_NUISANCE_PARAMS"]] else ("")), fixed = TRUE))   ## (a fit with other nuisance blocks than u_raw, by their names)
if ((if (exists("inputs") && !is.null(inputs[["APMS_SEED"]])) inputs[["APMS_SEED"]] else ("")) != "") iter_tag <- paste0(iter_tag, "_s", (if (exists("inputs") && !is.null(inputs[["APMS_SEED"]])) inputs[["APMS_SEED"]] else ("")))   ## (each replicate's files apart)
if ((if (exists("inputs") && !is.null(inputs[["APMS_SAMPLER_TAG"]])) inputs[["APMS_SAMPLER_TAG"]] else ("")) != "") iter_tag <- paste0(iter_tag, "_", (if (exists("inputs") && !is.null(inputs[["APMS_SAMPLER_TAG"]])) inputs[["APMS_SAMPLER_TAG"]] else ("")))   ## (the files of the two samplers apart)
prior_sigma_logit_sd <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_SIGMA_LOGIT_SD"]])) inputs[["APMS_PRIOR_SIGMA_LOGIT_SD"]] else ("-1")))   ## > 0 = that SD for BOTH half-normal priors on sigma_logit_A and sigma_logit_B (the between-group SDs of logit Pr(A) and logit Pr(B | no A)); unset = the builder's own (priors sheet rows 5 and 7: 0.75 for A, 1.0 for B)
if (prior_sigma_logit_sd > 0) iter_tag <- paste0(iter_tag, "_sigma_logit_sd_", prior_sigma_logit_sd)
prior_sigma_logit_A_sd_given <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_SIGMA_LOGIT_A_SD"]])) inputs[["APMS_PRIOR_SIGMA_LOGIT_A_SD"]] else ("-1")))   ## > 0 = that SD for the half-normal prior on sigma_logit_A alone (sigma_logit_B keeps its own)
if (prior_sigma_logit_A_sd_given > 0) iter_tag <- paste0(iter_tag, "_sigmaA_", prior_sigma_logit_A_sd_given)
prior_dirichlet_alpha_all <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_DIRICHLET_ALPHA"]])) inputs[["APMS_PRIOR_DIRICHLET_ALPHA"]] else ("1")))   ## alpha of the induced-Dirichlet prior on every class's ordinal cut-points (every category); 1 = the builder's own (flat)
if (prior_dirichlet_alpha_all != 1) iter_tag <- paste0(iter_tag, "_dirichlet_alpha_", prior_dirichlet_alpha_all)
prior_dirichlet_alpha_tests <- as.numeric(strsplit(gsub(pattern = "[^1-4]", replacement = "", x = (if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_DIRICHLET_TESTS"]])) inputs[["APMS_PRIOR_DIRICHLET_TESTS"]] else ("1234"))), "")[[1]])   ## the digits of the tests, e.g. 34   ## the ordinal tests (1 ADOS-4, 2 SCID-II, 3 AQ-20, 4 BPD screen) that get that alpha; the others keep the builder's own (flat)
if (length(prior_dirichlet_alpha_tests) < 4) iter_tag <- paste0(iter_tag, "_t", paste(prior_dirichlet_alpha_tests, collapse = ""))   ## e.g. _t34 (short: the names are near the 255 limit)
weak_prev_cov_sd_clinical <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_WEAK_PREV_COV_SD_CLINICAL"]])) inputs[["APMS_WEAK_PREV_COV_SD_CLINICAL"]] else ("0")))   ## 1 = a weak set takes the clinical sets' prevalence covariate SDs (builder lines 155-172: 0.50, covariates 2 and 3 0.25), its means stay 0
if (weak_prev_cov_sd_clinical == 1) iter_tag <- paste0(iter_tag, "_prevSDclin")
prev_A_age_sd <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_PREV_A_AGE_SD"]])) inputs[["APMS_PREV_A_AGE_SD"]] else ("-1")))   ## unset = the builder's own, from the priors sheet; > 0 = the age covariate (prevalence covariate 2, age_decades_centred) on logit Pr(autism) gets normal(0, this SD): the coefficient is the association (not the effect) of age with the true prevalence of autism, and in one survey such an association could only come from cohort differences in true prevalence (none known) or earlier deaths of autistic adults (small, negative), so it is near 0; the age covariate of BPD and every test-accuracy covariate keep the builder's own; -1 = the builder's own
if (prev_A_age_sd > 0) iter_tag <- paste0(iter_tag, "_ageA", prev_A_age_sd)
prev_sex_sd <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_PREV_SEX_SD"]])) inputs[["APMS_PREV_SEX_SD"]] else ("-1")))   ## > 0 = sex (prevalence covariate 1, sex_female) on logit Pr(autism) AND logit Pr(BPD | no autism) gets normal(0, this SD), a sensitivity analysis of the sex effect on true prevalence (unset = the prior set's own, N(0, 0.5))
if (prev_sex_sd > 0) iter_tag <- paste0(iter_tag, "_sexSD", prev_sex_sd)
se_sp_prior_sd_multiplier <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_SE_SP_PRIOR_SD_MULTIPLIER"]])) inputs[["APMS_SE_SP_PRIOR_SD_MULTIPLIER"]] else ("1")))   ## a sensitivity analysis of the accuracy priors: every marginal Se / Sp prior (each test at its three prior cut-offs) keeps its median and has its probit SD multiplied by this, e.g. 2 (the same clinical knowledge held with half the confidence) or 1.5; the gap, prevalence and covariate priors stay as they are (unset = 1, the prior set's own)
if (se_sp_prior_sd_multiplier != 1) iter_tag <- paste0(iter_tag, "_SDx", se_sp_prior_sd_multiplier)   ## (short: the names are near the 255 limit)
gap_prior_sd_multiplier <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_GAP_PRIOR_SD_MULTIPLIER"]])) inputs[["APMS_GAP_PRIOR_SD_MULTIPLIER"]] else ("1")))   ## a sensitivity analysis of the gap priors: every gap prior (the probit gap between the Se / Sp in the class with the other condition and the marginal Se / Sp) keeps its mean and has its SD multiplied by this, e.g. 2, so that those Se / Sp can move further either way (unset = 1, the prior set's own)
if (gap_prior_sd_multiplier != 1) iter_tag <- paste0(iter_tag, "_GSDx", gap_prior_sd_multiplier)
sp_gap_mean_multiplier <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_SP_GAP_MEAN_MULTIPLIER"]])) inputs[["APMS_SP_GAP_MEAN_MULTIPLIER"]] else ("1")))   ## the Sp gap means (how far the other condition lowers each test's Sp) multiplied by this, e.g. 0.5: less cross-condition overlap, the higher-Sp direction (unset = 1)
se_gap_mean_multiplier <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_SE_GAP_MEAN_MULTIPLIER"]])) inputs[["APMS_SE_GAP_MEAN_MULTIPLIER"]] else ("1")))   ## the Se gap means multiplied by this (unset = 1)
if (sp_gap_mean_multiplier != 1) iter_tag <- paste0(iter_tag, "_SpGMx", sp_gap_mean_multiplier)
if (se_gap_mean_multiplier != 1) iter_tag <- paste0(iter_tag, "_SeGMx", se_gap_mean_multiplier)
prior_Q_stated_95_pct <- as.numeric(strsplit((if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_Q_95"]])) inputs[["APMS_PRIOR_Q_95"]] else ("")), ",")[[1]])   ## stated 95% interval of Pr(A | B) in percent (use_pop_prev_prior = 3), e.g. "4,25" (unset = the prior set's own)
if (length(prior_Q_stated_95_pct) == 2) iter_tag <- paste0(iter_tag, "_Q_prior_", prior_Q_stated_95_pct[1], "_", prior_Q_stated_95_pct[2])
prior_A_stated_95_pct <- as.numeric(strsplit((if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_A_95"]])) inputs[["APMS_PRIOR_A_95"]] else ("")), "[,:]")[[1]])   ## stated 95% interval of Pr(autism) in percent, the direct prior (use_pop_prev_prior = 3), e.g. "2:10" (colons, as sbatch --export splits on commas): normal on logit Pr(autism) with that 2.5% and 97.5% quantile (unset = the prior set's own)
if ((length(prior_A_stated_95_pct) == 2) && (prior_A_stated_95_pct[1] < 1.5)) stop("APMS_PRIOR_A_95: the lower end of the Pr(autism) prior is never below 1.5%")
if (length(prior_A_stated_95_pct) == 2) iter_tag <- paste0(iter_tag, "_PrA_", prior_A_stated_95_pct[1], "_", prior_A_stated_95_pct[2])
## stated 95% interval of Pr(BPD | no autism) in percent (use_pop_prev_prior >= 2), for the fit whose sampler tag (in iter_tag, line
## 189) is named in the R list of Pr_BPD_given_no_autism_prior_of_each_sensitivity_fit.R: normal on logit Pr(BPD | no autism) with
## that 2.5% and 97.5% quantile, as the stated Pr(autism) prior (a fit not named there keeps the prior set's own)
prior_B_stated_95_pct <- numeric(0)
file_of_the_stated_B_priors <- "Pr_BPD_given_no_autism_prior_of_each_sensitivity_fit.R"
if (file.exists(file_of_the_stated_B_priors)) {
        source(file_of_the_stated_B_priors)
        for (tag_with_a_stated_B_prior in names(Pr_BPD_given_no_autism_95_pct_of_each_fit)) {
                if (grepl(pattern = paste0("_", tag_with_a_stated_B_prior, "_"), x = paste0(iter_tag, "_"), fixed = TRUE)) prior_B_stated_95_pct <- Pr_BPD_given_no_autism_95_pct_of_each_fit[[tag_with_a_stated_B_prior]]
        }
}
if (length(prior_B_stated_95_pct) == 2) iter_tag <- paste0(iter_tag, "_PrB_", prior_B_stated_95_pct[1], "_", prior_B_stated_95_pct[2])
iter_tag <- paste0(iter_tag, if (((prior_only == 1) && (weak_prev_cov_sd_clinical == 1)) || (length(prior_A_stated_95_pct) == 2)) "_PrBnotA" else "_prior_on_B_given_not_A", "_PrAgivenB")   ## (the short form too when the Pr(autism) prior is stated, whose names are over 255 otherwise)   ## _PrAgivenB: the third prevalence prior is on Pr(autism | BPD) (use_pop_prev_prior = 3)   ## (short form only for the prior-only weak runs, whose names are over 255 otherwise) the builder now puts the second prevalence prior on Pr(BPD | no autism) (use_pop_prev_prior = 2)
prior_SCID_Sp_ge5_probit <- as.numeric(strsplit((if (exists("inputs") && !is.null(inputs[["APMS_SCID_SP_GE5_PROBIT"]])) inputs[["APMS_SCID_SP_GE5_PROBIT"]] else ("")), ",")[[1]])   ## probit mean, sd of the SCID-II Sp at score >= 5 in the class without either condition, e.g. "2.95,0.25" (unset = the prior set's own)
if (length(prior_SCID_Sp_ge5_probit) == 2) iter_tag <- paste0(iter_tag, "_SCID_Sp_ge5_probit_", prior_SCID_Sp_ge5_probit[1], "_", prior_SCID_Sp_ge5_probit[2])
## the Se / Sp priors are ALWAYS on the MARGINAL Se / Sp (Jensen-adjusted), plus a prior on the probit gap with / without the other
## condition, for the weak and the clinical sets alike: the only other option is use_Se_Sp_prior = 0, the induced Dirichlet alone
if ((if (exists("inputs") && !is.null(inputs[["APMS_SE_SP_ON_MARGINAL"]])) inputs[["APMS_SE_SP_ON_MARGINAL"]] else ("1")) != "1") stop("APMS_SE_SP_ON_MARGINAL: the Se / Sp priors are always on the marginal Se / Sp")
Se_Sp_prior_on_marginal <- 1
iter_tag <- paste0(iter_tag, "_Se_Sp_on_marginal")
iter_tag <- paste0(iter_tag, "_acc_step_4")   ## the fourth step of small changes to the accuracy priors (higher ADOS-4 and SCID-II Sp; the third step lowered Se: SCID-II >= 5, BPD screen >= 7, ADOS-4 >= 7, AQ-20 >= 13), so the fits of the earlier steps are kept
full_ASPD_strata <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_FULL_ASPD_STRATA"]])) inputs[["APMS_FULL_ASPD_STRATA"]] else ("0")))   ## 1 = twelve phase-one groups that follow the APMS phase-two selection cells (read by fn_build_locked_APMS_4_prior_set)
if (full_ASPD_strata == 1) iter_tag <- paste0(iter_tag, "_ASPD_cells")
consent_on_prevalence <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_CONSENT_ON_PREVALENCE"]])) inputs[["APMS_CONSENT_ON_PREVALENCE"]] else ("0")))   ## 1 = consent to recontact on prevalence and on the accuracy of all four tests (read by fn_build_locked_APMS_4_prior_set)
if (consent_on_prevalence == 1) iter_tag <- paste0(iter_tag, "_consent")
screen_prior_at_4 <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_SCREEN_PRIOR_AT_4"]])) inputs[["APMS_SCREEN_PRIOR_AT_4"]] else ("0")))   ## 1 = the BPD screen's two prior cutoffs are >= 4 (the APMS phase-two screening cutoff) and >= 7, instead of >= 5 and >= 7
if (screen_prior_at_4 == 1) iter_tag <- paste0(iter_tag, "_screen_prior_at_4_and_7")
marginal_priors_modern <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_MARGINAL_PRIORS_MODERN"]])) inputs[["APMS_MARGINAL_PRIORS_MODERN"]] else ("0")))   ## 1 = the marginal Se / Sp priors of the table below (modern ASD), with AQ-20 cutoffs >= 5, >= 10 and BPD-screen cutoffs >= 4, >= 7
if (marginal_priors_modern == 1) iter_tag <- paste0(iter_tag, "_marginal_priors_modern")
clinical_gap_prior_only <- (prior_only == 1L) && (Se_Sp_prior_on_marginal == 1L) &&
        grepl(pattern = "_clin_", x = config_name)
if (clinical_gap_prior_only) iter_tag <- paste0(iter_tag, "_explicit_clinical_gaps")
##
## ---- the marginal Se / Sp priors (modern ASD) of every test and prior cutoff, each a 95% interval in percent (lower, upper).
##      test 1 = ADOS-4, 2 = SCID-II, 3 = AQ-20, 4 = BPD screen; cut 1 / cut 2 = the two prior cutoffs (score >= k).
##
priors_modern <- data.frame(test = c(1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4),
                            cut = c(1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2),
                            score = c(7, 10, 7, 10, 3, 5, 3, 5, 5, 10, 5, 10, 4, 7, 4, 7),
                            acc = c("Se", "Se", "Sp", "Sp", "Se", "Se", "Sp", "Sp", "Se", "Se", "Sp", "Sp", "Se", "Se", "Sp", "Sp"),
                            lower = c(15, 10, 97, 98, 80, 30, 95, 99, 70, 20, 15, 65, 65, 15, 75, 95),   ## fourth step: ADOS-4 Sp >= 7 [97, 99.9] (was [94, 99.9]), >= 10 [98, 99.9] (was [92.5, 99.9]), SCID-II Sp >= 3 [95, 99.5] (was [85, 99]): validation in enriched (screen-selected or referred) samples understates the population Sp, and the class without the condition has little and unrepresentative ADOS / SCID data; second step of small changes: ADOS-4 Sp >= 7 [94, 99.9] (was [90, 99.9]), SCID-II Se >= 5 [40, 85] (was [45, 90]), SCID-II Sp >= 5 [99, 99.9] (was [98, 99.9]); the class without either condition cannot hold more false positives than the 1.1% / 0.7% of adults positive in all
                            ## first step of small changes:   ## small changes: ADOS-4 Sp >= 7 [90, 99.75] and SCID-II Sp >= 5 [98, 99.9] (the MAR population rates of ALL positives, ADOS-4 >= 7 about 1.1% and SCID-II >= 5 about 0.7%, R_check_MAR_population_rates_of_ADOS_and_SCID_from_the_model_data.R, cap the false positives of the class without the condition); SCID-II Se >= 5 [45, 90] (single household interview); AQ-20 Se >= 10 [20, 70] under modern ASD (APMS 74% was on ADOS-positive cases chosen through the AQ-20 itself); before: [85, 99.5], [97.5, 99.9], [50, 92.5], [25, 75]   ## ADOS-4 Se >= 7 [20, 70] and >= 10 [10, 55] under modern ASD (Lai et al. PLoS ONE: adults with confirmed childhood autism, >= 7 met by 57.6% of men, 20.7% of women; >= 10 by 36.4%, 13.8%; Bastiaansen et al.: >= 7 Se 0.61 in referred adults; before: [25, 85] and [5, 60])
                            upper = c(70, 55, 99.9, 99.9, 99, 80, 99.5, 99.9, 97.5, 70, 60, 97.5, 97.5, 70, 97.5, 99.75))   ## ADOS-4 Sp >= 7 and >= 10 upper ends 99.9 (MAR floors of the class-00 Sp: 98.9% at >= 7, 99.3% at >= 10)
##
## ---- the old pre-2007 (narrow autism) marginal priors: the same as modern ASD except ADOS-4 and AQ-20 (prior sheet column I = K)
##
priors_old2007 <- priors_modern
priors_old2007$lower[1:4] <- c(60, 40, 96, 97.5)   ## ADOS-4 Sp under narrow autism = the modern Sp less the milder-spectrum adults it moves into the no-autism class:
priors_old2007$upper[1:4] <- c(97.5, 90, 99.6, 99.9)   ## about 2.5% of adults (modern minus narrow prevalence), scoring lower than narrow cases (>= 4 about 60%, >= 7 about 25%, >= 10 about 8%), so about 1.5, 0.6 and 0.2 points of Sp lost at >= 4, 7, 10
priors_old2007$lower[9:12] <- c(80, 35, 10, 60)
priors_old2007$upper[9:12] <- c(99, 85, 50, 95)
##
## ---- the third prior cutoff of every test (ADOS-4 >= 4, SCID-II >= 2, AQ-20 >= 13, BPD screen >= 2); cut is then the order of the
##      score within each test and accuracy, so the three chosen cutoffs of a test are ascending
##      (old pre-2007: ADOS-4 >= 4 Se [80, 99.5] and Sp [70, 95], since its no-autism class holds the milder spectrum adults;
##      AQ-20 >= 13 Se [15, 60])
##
third_cutoff_rows <- data.frame(test = c(1, 1, 2, 2, 3, 3, 4, 4), cut = 3, score = c(4, 4, 2, 2, 13, 13, 2, 2),
                                acc = c("Se", "Sp", "Se", "Sp", "Se", "Sp", "Se", "Sp"),
                                lower = c(45, 88, 90, 90, 2, 97, 85, 60),   ## fourth step: ADOS-4 Sp >= 4 [88, 97] (was [80, 97]), SCID-II Sp >= 2 [90, 98] (was [75, 97])
                                upper = c(90, 97, 99.5, 98, 30, 99.9, 99.5, 85))
third_cutoff_rows_old2007 <- third_cutoff_rows
third_cutoff_rows_old2007$lower[c(1, 2, 5)] <- c(80, 85, 15)   ## ADOS-4 Sp >= 4 [85, 96] under narrow autism (the modern [88, 97] less about 1.5 points, as above)
third_cutoff_rows_old2007$upper[c(1, 2, 5)] <- c(99.5, 96, 60)
priors_modern <- rbind(priors_modern, third_cutoff_rows)
priors_old2007 <- rbind(priors_old2007, third_cutoff_rows_old2007)
##
## ---- the population-rate priors of the reference tests (modern ASD): the ADOS-4 and SCID-II Se / Sp at their three prior cutoffs
##      made to agree with P(score >= k) = pi Se + (1 - pi)(1 - Sp), the rate band of each cutoff running from the APMS 2007
##      design-weighted rate (ADOS-4: comrsitot2 by ASDwt, 8.30%, 1.47%, 0.97%; SCID-II: the criteria count by bdpd_wt, 3.01%, 1.87%,
##      0.47%) to the rate the best fit implies (8.63%, 2.58%, 1.41%; 6.24%, 3.24%, 0.95%): Sp no lower than the false-positive budget,
##      Se no higher than the rate over the median prevalence (autism 4.4%, BPD 1.8%), and the median pair giving the middle of the
##      band (population_rate_coherent_Se_Sp_priors_modern_definition.md); every test, all three prior cutoffs.
##
population_rate_priors <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_POPULATION_RATE_PRIORS"]])) inputs[["APMS_POPULATION_RATE_PRIORS"]] else ("0")))   ## 1 = the rows below replace the modern Se rows of every test (Sp unchanged)
if (population_rate_priors == 1) {
        if (grepl(pattern = "old2007", x = config_name)) stop("APMS_POPULATION_RATE_PRIORS is for the modern definition of autism only")
        iter_tag <- paste0(iter_tag, "_PopSe")   ## (short: the names are near the 255 limit)
        ## (AQ-20 and the BPD screen: the same three steps, their rates observed in phase one, AQ-20 68.5-69.3%, 9.65-9.85%, 1.16-1.17%
        ##  at 5, 10, 13; BPD screen 26.9-28.1%, 9.6-10.1%, 1.6-1.7% at 2, 4, 7)
        ## (Se only: every Sp keeps its clinical prior of the table above)
        rows_of_the_population_rate_priors <- data.frame(test = c(1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4),
                                                         score = c(4, 7, 10, 2, 3, 5, 5, 10, 13, 2, 4, 7),
                                                         acc = rep("Se", 12),
                                                         lower = c(25, 10, 5, 80, 60, 10, 60, 10, 1, 85, 60, 10),
                                                         upper = c(75, 60, 40, 99.9, 99, 60, 99, 60, 25, 99.9, 99, 60))
        for (r in 1:nrow(rows_of_the_population_rate_priors)) {
                row_of_the_table <- which((priors_modern$test == rows_of_the_population_rate_priors$test[r]) &
                                          (priors_modern$score == rows_of_the_population_rate_priors$score[r]) &
                                          (priors_modern$acc == rows_of_the_population_rate_priors$acc[r]))
                if (length(row_of_the_table) != 1) stop("APMS_POPULATION_RATE_PRIORS: no single row of the prior table for test ",
                                                        rows_of_the_population_rate_priors$test[r], " >= ", rows_of_the_population_rate_priors$score[r])
                priors_modern$lower[row_of_the_table] <- rows_of_the_population_rate_priors$lower[r]
                priors_modern$upper[row_of_the_table] <- rows_of_the_population_rate_priors$upper[r]
        }
}
##
## ---- the community-attenuated autism Se priors (modern ASD): the ADOS-4 and AQ-20 Se at their three prior cutoffs lowered for
##      an unselected household sample, from the published literature only (no APMS data): Lai et al., PLoS ONE (already-diagnosed
##      adults: ADOS-4 >= 7 met by 40%, 20.7% of women; >= 10 by 26%, 13.8%), O'Nions et al., Lancet Reg Health Eur (59-72% of
##      autistic adults in England undiagnosed), camouflaging in undiagnosed adults (Hull et al.; Livingston et al.), the AQ in
##      non-referred adults (Ashwood et al.; Brugha et al.). Every Sp, every BPD-test prior, the prevalence, gap, kappa and LKJ
##      priors are unchanged.
##
community_autism_se_priors <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_COMMUNITY_AUTISM_SE_PRIORS"]])) inputs[["APMS_COMMUNITY_AUTISM_SE_PRIORS"]] else ("0")))   ## 1 = the rows below replace the ADOS-4 and AQ-20 Se rows
if (community_autism_se_priors == 1) {
        if (grepl(pattern = "old2007", x = config_name)) stop("APMS_COMMUNITY_AUTISM_SE_PRIORS is for the modern definition of autism only")
        if (population_rate_priors == 1) stop("APMS_COMMUNITY_AUTISM_SE_PRIORS and APMS_POPULATION_RATE_PRIORS cannot both be set")
        iter_tag <- paste0(iter_tag, "_CommSe")
        rows_of_the_community_autism_se_priors <- data.frame(test = c(1, 1, 1, 3, 3, 3),
                                                             score = c(4, 7, 10, 5, 10, 13),
                                                             acc = rep("Se", 6),
                                                             lower = c(25, 10, 4, 55, 12, 1.5),
                                                             upper = c(75, 55, 35, 95, 55, 22))
        for (r in 1:nrow(rows_of_the_community_autism_se_priors)) {
                row_of_the_table <- which((priors_modern$test == rows_of_the_community_autism_se_priors$test[r]) &
                                          (priors_modern$score == rows_of_the_community_autism_se_priors$score[r]) &
                                          (priors_modern$acc == rows_of_the_community_autism_se_priors$acc[r]))
                if (length(row_of_the_table) != 1) stop("APMS_COMMUNITY_AUTISM_SE_PRIORS: no single row of the prior table for test ",
                                                        rows_of_the_community_autism_se_priors$test[r], " >= ", rows_of_the_community_autism_se_priors$score[r])
                priors_modern$lower[row_of_the_table] <- rows_of_the_community_autism_se_priors$lower[r]
                priors_modern$upper[row_of_the_table] <- rows_of_the_community_autism_se_priors$upper[r]
        }
}
priors_modern$cut <- ave(priors_modern$score, priors_modern$test, priors_modern$acc, FUN = rank)
priors_old2007$cut <- priors_modern$cut
priors_marginal <- if (grepl(pattern = "old2007", x = config_name)) priors_old2007 else priors_modern
##
## ---- the prior on the GAP of every test and prior cutoff (used whenever APMS_SE_SP_ON_MARGINAL = 1): the probit of Pr(positive)
##      in the people WITH the other condition minus that in the people WITHOUT it, ~ normal(gap_mean, gap_sd). A POSITIVE gap
##      means the other condition pushes scores up (more positives): for Se, higher Se; for Sp, lower Sp (Pr(positive) = 1 - Sp).
##      The marginal prior above fixes the overall Se / Sp; this one says how it splits between the two groups.
##      Se rows: autism test = autistic people with BPD vs without BPD; BPD test = people with BPD who are autistic vs not autistic.
##      Sp rows: autism test = non-autistic people with BPD vs without BPD; BPD test = people without BPD who are autistic vs not autistic.
##      e.g. BPD screen Sp gap_mean = +0.7 says autistic adults without BPD score higher on the BPD screen (lower Sp).
##
##      One mean / SD column pair per prior set (each gap covers both prior cutoffs of its test):
##      weak (modern and old-2007): normal(0, sqrt(2)), the gap implied by independent normal(0, 1) (uniform) priors on the probit of
##      each class's Se / Sp, i.e. Dirichlet(1)-equivalent, like the cutoffs without an informative prior;
##      clinical modern and clinical old-2007: the clinical centres, SD 0.50.
##
if (weak_prev_cov_sd_clinical == 1) iter_tag <- paste0(iter_tag, "_weakSP")
weak_gap_sd <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_WEAK_GAP_SD"]])) inputs[["APMS_WEAK_GAP_SD"]] else (as.character(sqrt(2)))))   ## the SD of every weak-set gap prior (unset = sqrt(2))
if ((((if (exists("inputs") && !is.null(inputs[["APMS_WEAK_GAP_SD"]])) inputs[["APMS_WEAK_GAP_SD"]] else (""))) != "")) iter_tag <- paste0(iter_tag, "_weak_gap_sd_", (if (exists("inputs") && !is.null(inputs[["APMS_WEAK_GAP_SD"]])) inputs[["APMS_WEAK_GAP_SD"]] else ("")))
priors_gap <- data.frame(test = priors_modern$test[1:16], cut = priors_modern$cut[1:16], score = priors_modern$score[1:16], acc = priors_modern$acc[1:16],
                         gap_mean_weak = c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
                         gap_sd_weak = c(weak_gap_sd, weak_gap_sd, weak_gap_sd, weak_gap_sd, weak_gap_sd, weak_gap_sd, weak_gap_sd, weak_gap_sd, weak_gap_sd, weak_gap_sd, weak_gap_sd, weak_gap_sd, weak_gap_sd, weak_gap_sd, weak_gap_sd, weak_gap_sd),
                         gap_mean_clin_modern = c(-0.25, -0.25, 0.25, 0.25, 0.125, 0.125, 0.50, 0.50, 0.25, 0.25, 0.50, 0.50, 0.25, 0.25, 0.50, 0.50),   ## BPD screen Sp gap 0.50 (was 0.70): the same as the SCID-II and AQ-20 Sp gaps
                         gap_sd_clin_modern = c(0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50),
                         gap_mean_clin_old2007 = c(-0.125, -0.125, 0.25, 0.25, -0.125, -0.125, 0.25, 0.25, 0.125, 0.125, 0.50, 0.50, -0.25, -0.25, 0.25, 0.25),   ## BPD screen Sp gap 0.25 (was 0.35): half the modern one
                         gap_sd_clin_old2007 = c(0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50))
## (the third cutoff of each test takes the gap prior of its test and accuracy)
for (r in 17:nrow(priors_modern)) {
        same <- which(priors_gap$test == priors_modern$test[r] & priors_gap$acc == priors_modern$acc[r])[1]
        priors_gap <- rbind(priors_gap, priors_gap[same, ])
        priors_gap$cut[nrow(priors_gap)] <- priors_modern$cut[r]
        priors_gap$score[nrow(priors_gap)] <- priors_modern$score[r]
}
##
## ---- the threads of this fit: the 180 threads shared by the fits run at once
##
max_threads_of_this_fit <- min(as.numeric((if (exists("inputs") && !is.null(inputs[["SLURM_CPUS_PER_TASK"]])) inputs[["SLURM_CPUS_PER_TASK"]] else ("64"))), n_chains_sampling)   ## (never more threads than the fit's sampling chains, burn-in included: a 4-chain simulation fit uses 4 threads)   ## at most the job's own CPUs (64 = one ALICE devel node, 64 sampling chains x 1 thread; 32 for 32 chains x 1 thread)

if (!(corr_mode %in% c("SW06_corr", "free_corr"))) stop("corr_mode must be SW06_corr or free_corr")
if (n_chains_burnin > 4) stop("n_chains_burnin must be 4 or fewer")
free_corr_flag <- identical(x = corr_mode, y = "free_corr")
##
dir.create( path = output_dir,
            recursive = TRUE,
            showWarnings = FALSE)
##
## ---- the printout of this fit, also kept in a file (so that the sampling can be followed whilst it runs)
##
## (a marginal-LOO run, APMS_MARGINAL_LOO_OF_THE_FIT below, prints beside the fit it is the LOO of, so runs of several fits at once
##  never share one file; over 255 characters a name takes the short form of the prior on B given not A, "_PrBnotA")
fn_name_beside_the_fit <- function(path_of_the_fit, suffix) {
        name_of_the_file <- sub("[.]rds$", suffix, basename(path_of_the_fit))
        if (nchar(name_of_the_file) > 255) name_of_the_file <- sub(pattern = "_prior_on_B_given_not_A", replacement = "_PrBnotA", x = name_of_the_file, fixed = TRUE)
        if (nchar(name_of_the_file) > 255) name_of_the_file <- sub(pattern = "_Se_Sp_on_marginal", replacement = "_SeSpMarg", x = name_of_the_file, fixed = TRUE)
        if (nchar(name_of_the_file) > 255) name_of_the_file <- sub(pattern = "_acc_step_4_ASPD_cells_consent", replacement = "_a4ASPDc", x = name_of_the_file, fixed = TRUE)
        if (nchar(name_of_the_file) > 255) name_of_the_file <- sub(pattern = "_marginal_priors_modern", replacement = "_MargPrMod", x = name_of_the_file, fixed = TRUE)
        return(file.path(dirname(path_of_the_fit), name_of_the_file))
}
## ---- APMS_TEST_ORDER (e.g. 2,3,4,1): the fit in that test order (fitted slot j holds original test test_order[j]), not the one
##      estimated in the pre-burnin, for the check of the test reordering (R_prove_the_marginal_LOO_of_BayesMVP_matches_Stan.R
##      checks the other built-in models): its fit, its draws and its whole Stan data go to that check's folder, under a name with
##      the order, even for a simulated dataset; unset = the order estimated in the pre-burnin
test_order_given <- (if (exists("inputs") && !is.null(inputs[["APMS_TEST_ORDER"]])) inputs[["APMS_TEST_ORDER"]] else (""))
if (test_order_given != "") {
        iter_tag <- paste0(iter_tag, "_order_", gsub(",", "", test_order_given))
        output_dir <- file.path(script_dir_use, "check_of_the_test_reordering_of_every_BayesMVP_probit_model")
}
sink(file = if ((if (exists("inputs") && !is.null(inputs[["APMS_MARGINAL_LOO_OF_THE_FIT"]])) inputs[["APMS_MARGINAL_LOO_OF_THE_FIT"]] else ("")) != "") fn_name_beside_the_fit((if (exists("inputs") && !is.null(inputs[["APMS_MARGINAL_LOO_OF_THE_FIT"]])) inputs[["APMS_MARGINAL_LOO_OF_THE_FIT"]] else ("")), "_marginal_loo_progress.log") else file.path(output_dir, paste0("BayesMVP_fit_", fit_number, "_N", if (is.null(N_use)) 7403 else N_use, iter_tag, "_progress.log")), split = TRUE)
##
stan_data <- fn_build_locked_APMS_4_prior_set( prior_set_name = config_name,
                                               free_corr = free_corr_flag,
                                               prior_only = as.integer(prior_only), n_rows_kept = N_use, n_standardisation_rows_kept = NULL, use_label_constraint = use_label_constraint)
stan_data$pool_correlations_across_classes <- as.integer(pool_correlations)
stan_data$pool_cutpoints_across_classes <- as.integer(pool_cutpoints)
stan_data$prior_kappa_mean <- prior_kappa_mean
stan_data$prior_kappa_SD <- prior_kappa_SD
stan_data$prior_kappa_dof <- prior_kappa_dof
stan_data$prior_LKJ <- matrix(prior_LKJ_per_class, ncol = 1)
## ---- the priors of the pooled correlations (APMS_POOL_CORR = 1: each class's matrix = (1 - lambda_c) shared + lambda_c departure_c),
##      the locked set's unless given: APMS_PRIOR_LKJ_GLOBAL (the LKJ eta of the shared matrix), APMS_PRIOR_LKJ_DEPARTURE (of each
##      class's departure), APMS_PRIOR_LAMBDA_SHAPES (a:b of the Beta(a, b) on each class's weight on its own departure)
if ((if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_LKJ_GLOBAL"]])) inputs[["APMS_PRIOR_LKJ_GLOBAL"]] else ("")) != "") stan_data$prior_LKJ_global <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_LKJ_GLOBAL"]])) inputs[["APMS_PRIOR_LKJ_GLOBAL"]] else ("")))
if ((if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_LKJ_DEPARTURE"]])) inputs[["APMS_PRIOR_LKJ_DEPARTURE"]] else ("")) != "") stan_data$prior_LKJ_departure <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_LKJ_DEPARTURE"]])) inputs[["APMS_PRIOR_LKJ_DEPARTURE"]] else ("")))
if ((if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_LAMBDA_SHAPES"]])) inputs[["APMS_PRIOR_LAMBDA_SHAPES"]] else ("")) != "") {
        lambda_shapes_given <- as.numeric(strsplit((if (exists("inputs") && !is.null(inputs[["APMS_PRIOR_LAMBDA_SHAPES"]])) inputs[["APMS_PRIOR_LAMBDA_SHAPES"]] else ("")), ":")[[1]])
        if ((length(lambda_shapes_given) != 2) || any(!(lambda_shapes_given > 0))) stop("APMS_PRIOR_LAMBDA_SHAPES must be a:b, both above 0")
        stan_data$prior_lambda_shape_a <- lambda_shapes_given[1]
        stan_data$prior_lambda_shape_b <- lambda_shapes_given[2]
}
if (pool_correlations == 1) cat("priors of the pooled correlations: shared matrix LKJ(", stan_data$prior_LKJ_global, "), each class's departure LKJ(", stan_data$prior_LKJ_departure,
                                "), each class's weight on its own departure Beta(", stan_data$prior_lambda_shape_a, ",", stan_data$prior_lambda_shape_b, ")\n")
if (prior_sigma_logit_sd > 0) {
        stan_data$prior_sigma_logit_A_sd <- prior_sigma_logit_sd
        stan_data$prior_sigma_logit_B_sd <- prior_sigma_logit_sd
}
if (prior_sigma_logit_A_sd_given > 0) stan_data$prior_sigma_logit_A_sd <- prior_sigma_logit_A_sd_given
stan_data$prior_dirichlet_alpha[, , prior_dirichlet_alpha_tests] <- prior_dirichlet_alpha_all   ## [class, category, ordinal test]
if (weak_prev_cov_sd_clinical == 1) {
        if (!grepl(pattern = "weak", x = config_name)) stop("APMS_WEAK_PREV_COV_SD_CLINICAL is for the weak sets only")
        stan_data$prior_beta_prevalence_A_sd[] <- 0.50
        stan_data$prior_beta_prevalence_B_sd[] <- 0.50
        stan_data$prior_beta_prevalence_A_sd[2:3] <- 0.25
        stan_data$prior_beta_prevalence_B_sd[2:3] <- 0.25
        print(rbind(A = stan_data$prior_beta_prevalence_A_sd, B = stan_data$prior_beta_prevalence_B_sd))
}
if (prev_A_age_sd > 0) {
        prev_cov_labels <- readRDS(file = "real_apms_wider_PrBA/all4_P2_PrBA_1_to_35.rds")$stan_data_by_model[[1]]$stan_data$prevalence_covariate_labels   ## the file the builder reads (builder line 42)
        if (!identical(as.character(prev_cov_labels[2]), "age_decades_centred")) stop("prevalence covariate 2 is not age_decades_centred")
        stan_data$prior_beta_prevalence_A_mean[2] <- 0
        stan_data$prior_beta_prevalence_A_sd[2] <- prev_A_age_sd
        print(c(age_on_autism_prevalence_mean = stan_data$prior_beta_prevalence_A_mean[2], sd = stan_data$prior_beta_prevalence_A_sd[2]))
}
if (prev_sex_sd > 0) {
        prev_cov_labels_sex <- readRDS(file = if (file.exists("real_apms_wider_PrBA/all4_P2_PrBA_1_to_35.rds")) "real_apms_wider_PrBA/all4_P2_PrBA_1_to_35.rds" else file.path(getwd(), "all4_P2_PrBA_1_to_35.rds"))$stan_data_by_model[[1]]$stan_data$prevalence_covariate_labels   ## the file the builder reads
        if (!identical(as.character(prev_cov_labels_sex[1]), "sex_female")) stop("prevalence covariate 1 is not sex_female")
        stan_data$prior_beta_prevalence_A_sd[1] <- prev_sex_sd
        stan_data$prior_beta_prevalence_B_sd[1] <- prev_sex_sd
        print(c(sex_on_autism_prevalence_mean = stan_data$prior_beta_prevalence_A_mean[1], sd = stan_data$prior_beta_prevalence_A_sd[1],
                sex_on_BPD_prevalence_mean = stan_data$prior_beta_prevalence_B_mean[1], sd = stan_data$prior_beta_prevalence_B_sd[1]))
}
if (length(prior_Q_stated_95_pct) == 2) {
        stan_data$prior_logit_prob_B_given_A_mean <- (qlogis(prior_Q_stated_95_pct[1] / 100) + qlogis(prior_Q_stated_95_pct[2] / 100)) / 2
        stan_data$prior_logit_prob_B_given_A_sd <- (qlogis(prior_Q_stated_95_pct[2] / 100) - qlogis(prior_Q_stated_95_pct[1] / 100)) / (2 * qnorm(0.975))
}
if (length(prior_A_stated_95_pct) == 2) {
        stan_data$prior_mu_logit_A_mean <- (qlogis(prior_A_stated_95_pct[1] / 100) + qlogis(prior_A_stated_95_pct[2] / 100)) / 2
        stan_data$prior_mu_logit_A_sd <- (qlogis(prior_A_stated_95_pct[2] / 100) - qlogis(prior_A_stated_95_pct[1] / 100)) / (2 * qnorm(0.975))
        print(c(prior_Pr_autism_median_pct = 100 * plogis(stan_data$prior_mu_logit_A_mean), logit_mean = stan_data$prior_mu_logit_A_mean, logit_sd = stan_data$prior_mu_logit_A_sd))
}
if (length(prior_B_stated_95_pct) == 2) {
        stan_data$prior_mu_logit_B_mean <- (qlogis(prior_B_stated_95_pct[1] / 100) + qlogis(prior_B_stated_95_pct[2] / 100)) / 2
        stan_data$prior_mu_logit_B_sd <- (qlogis(prior_B_stated_95_pct[2] / 100) - qlogis(prior_B_stated_95_pct[1] / 100)) / (2 * qnorm(0.975))
        print(c(prior_Pr_BPD_given_no_autism_median_pct = 100 * plogis(stan_data$prior_mu_logit_B_mean), logit_mean = stan_data$prior_mu_logit_B_mean, logit_sd = stan_data$prior_mu_logit_B_sd))
}
if (length(prior_SCID_Sp_ge5_probit) == 2) {
        base_mean_old <- stan_data$prior_Se_Sp_link_mean_SD[1, 2, 2, 1]
        base_sd_old <- stan_data$prior_Se_Sp_link_mean_SD[1, 2, 2, 2]
        for (class_index in 1:2) {   ## classes 00 and 10 (no BPD): the SCID-II prior is on Sp; class 10 keeps its own shift and extra spread
                stan_data$prior_Se_Sp_link_mean_SD[class_index, 2, 2, 1] <- stan_data$prior_Se_Sp_link_mean_SD[class_index, 2, 2, 1] + (prior_SCID_Sp_ge5_probit[1] - base_mean_old)
                stan_data$prior_Se_Sp_link_mean_SD[class_index, 2, 2, 2] <- sqrt(stan_data$prior_Se_Sp_link_mean_SD[class_index, 2, 2, 2]^2 - base_sd_old^2 + prior_SCID_Sp_ge5_probit[2]^2)
        }
        print(stan_data$prior_Se_Sp_link_mean_SD[, 2, 2, ])
}
if (screen_prior_at_4 == 1) {
        ## the BPD screen (test 4) gets its first prior cutoff at >= 4. Probit priors there: Se N(1.16, 0.34) (88% [69, 97]) in the
        ## class with BPD only (class 3 = 01) and Sp N(0.81, 0.40) (79% [51, 94]) in the class with neither (class 1 = 00), i.e. the
        ## priors the >= 5 / >= 7 set already implied at >= 4; the classes with the other condition keep the shift and extra
        ## spread they had at >= 5.
        old_mean <- stan_data$prior_Se_Sp_link_mean_SD[, 4, 1, 1]
        old_sd <- stan_data$prior_Se_Sp_link_mean_SD[, 4, 1, 2]
        new_mean_Sp <- 0.81
        new_sd_Sp <- 0.40
        new_mean_Se <- 1.16
        new_sd_Se <- 0.34
        stan_data$chosen_cutoffs[, 4, 1] <- 4L
        stan_data$prior_Se_Sp_link_mean_SD[1, 4, 1, ] <- c(new_mean_Sp, new_sd_Sp)
        stan_data$prior_Se_Sp_link_mean_SD[2, 4, 1, ] <- c(new_mean_Sp + (old_mean[2] - old_mean[1]), sqrt(new_sd_Sp^2 + max(old_sd[2]^2 - old_sd[1]^2, 0)))
        stan_data$prior_Se_Sp_link_mean_SD[3, 4, 1, ] <- c(new_mean_Se, new_sd_Se)
        stan_data$prior_Se_Sp_link_mean_SD[4, 4, 1, ] <- c(new_mean_Se + (old_mean[4] - old_mean[3]), sqrt(new_sd_Se^2 + max(old_sd[4]^2 - old_sd[3]^2, 0)))
        print(stan_data$chosen_cutoffs[1, , ])
        print(stan_data$prior_Se_Sp_link_mean_SD[, 4, , ])
}
if (Se_Sp_prior_on_marginal == 1) {
        ## classes 1 = 00, 2 = 10, 3 = 01, 4 = 11. In each test the class WITHOUT the other condition keeps its link mean / SD, which
        ## is now the prior on the probit of the MARGINAL Se (or Sp). The prior on the probit gap (class with minus class without the
        ## other condition) is its own BayesMVP data input, prior_Se_Sp_gap_link_mean_SD [ordinal test, j, Se / Sp, mean / SD],
        ## filled from the table priors_gap at the top of this file.
        stan_data$prior_Se_Sp_gap_link_mean_SD <- array(NA_real_, dim = c(4, stan_data$n_chosen_cutoffs_max, 2, 2))
        gap_set <- if (grepl(pattern = "weak", x = config_name)) "weak" else if (grepl(pattern = "clin_modern", x = config_name)) "clin_modern" else if (grepl(pattern = "clin_old2007", x = config_name)) "clin_old2007" else stop("no gap prior set for this config_name")
        for (r in 1:nrow(priors_gap)) {
                acc_index <- if (priors_gap$acc[r] == "Se") 1 else 2
                stan_data$prior_Se_Sp_gap_link_mean_SD[priors_gap$test[r], priors_gap$cut[r], acc_index, ] <- c(priors_gap[[paste0("gap_mean_", gap_set)]][r], priors_gap[[paste0("gap_sd_", gap_set)]][r])
        }
        print(gap_set)
        print(priors_gap[, c("test", "cut", "score", "acc", paste0("gap_mean_", gap_set), paste0("gap_sd_", gap_set))])
}
if (marginal_priors_modern == 1) {
        if ((Se_Sp_prior_on_marginal != 1) || (screen_prior_at_4 == 1)) stop("APMS_MARGINAL_PRIORS_MODERN needs APMS_SE_SP_ON_MARGINAL = 1 and not APMS_SCREEN_PRIOR_AT_4")
        ## the prior cutoffs: AQ-20 >= 5 and >= 10, BPD screen >= 4 and >= 7 (ADOS-4 and SCID-II keep >= 7, >= 10 and >= 3, >= 5)
        ## the three prior cutoffs of every test, ascending: ADOS-4 4, 7, 10; SCID-II 2, 3, 5; AQ-20 5, 10, 13; BPD screen 2, 4, 7
        for (t in 1:4) {
                stan_data$chosen_cutoffs[, t, ] <- matrix(as.integer(sort(unique(priors_marginal$score[priors_marginal$test == t]))), nrow = 4, ncol = 3, byrow = TRUE)
        }
        ## the marginal prior sits in the slot of the class WITHOUT the other condition: Se in class 2 (10) for the autism tests
        ## and class 3 (01) for the BPD tests, Sp in class 1 (00). Probit mean = mid-point of the probits of the interval ends,
        ## probit SD = their distance / (2 * 1.96).
        for (r in 1:nrow(priors_marginal)) {
                t <- priors_marginal$test[r]
                cond_t <- stan_data$test_condition[t]
                class_a <- if (priors_marginal$acc[r] == "Sp") 1 else (if (cond_t == 1) 2 else 3)
                z_lower <- qnorm(priors_marginal$lower[r] / 100)
                z_upper <- qnorm(priors_marginal$upper[r] / 100)
                stan_data$prior_Se_Sp_link_mean_SD[class_a, t, priors_marginal$cut[r], ] <- c((z_lower + z_upper) / 2, (z_upper - z_lower) / (2 * qnorm(0.975)))
        }
        print(priors_marginal)
        print(stan_data$chosen_cutoffs[1, , ])
        print(stan_data$prior_Se_Sp_link_mean_SD)
}
if (se_sp_prior_sd_multiplier != 1) {
        ## (the probit SD of every marginal Se / Sp prior, slot [ , , , 2]; the probit means, slot [ , , , 1], are kept)
        stan_data$prior_Se_Sp_link_mean_SD[, , , 2] <- se_sp_prior_sd_multiplier * stan_data$prior_Se_Sp_link_mean_SD[, , , 2]
        print(paste0("every marginal Se / Sp prior SD multiplied by ", se_sp_prior_sd_multiplier, ":"))
        print(stan_data$prior_Se_Sp_link_mean_SD)
}
if (gap_prior_sd_multiplier != 1) {
        ## (the probit SD of every gap prior, slot [ , , , 2]; the gap means, slot [ , , , 1], are kept)
        stan_data$prior_Se_Sp_gap_link_mean_SD[, , , 2] <- gap_prior_sd_multiplier * stan_data$prior_Se_Sp_gap_link_mean_SD[, , , 2]
        print(paste0("every gap prior SD multiplied by ", gap_prior_sd_multiplier, ":"))
        print(stan_data$prior_Se_Sp_gap_link_mean_SD)
}
if ((sp_gap_mean_multiplier != 1) || (se_gap_mean_multiplier != 1)) {
        ## (the gap means, slot [ , , , 1]: Se in [ , , 1, 1], Sp in [ , , 2, 1]; the gap SDs are kept)
        stan_data$prior_Se_Sp_gap_link_mean_SD[, , 1, 1] <- se_gap_mean_multiplier * stan_data$prior_Se_Sp_gap_link_mean_SD[, , 1, 1]
        stan_data$prior_Se_Sp_gap_link_mean_SD[, , 2, 1] <- sp_gap_mean_multiplier * stan_data$prior_Se_Sp_gap_link_mean_SD[, , 2, 1]
        print(paste0("Se gap means multiplied by ", se_gap_mean_multiplier, ", Sp gap means by ", sp_gap_mean_multiplier, ":"))
        print(stan_data$prior_Se_Sp_gap_link_mean_SD)
}
if (clinical_gap_prior_only) {
        if (stan_data$use_Se_Sp_prior != 1L || stan_data$use_pop_Se_Sp_prior != 1L) {
                stop("Clinical gaps require the population (Jensen-adjusted) prior on the marginal Se / Sp.")
        }
        gap_inputs <- stan_data$prior_Se_Sp_gap_link_mean_SD
        expected_dim <- c(stan_data$n_ordinal_tests, stan_data$n_chosen_cutoffs_max, 2L, 2L)
        if (!is.array(gap_inputs) || !all(dim(gap_inputs) == expected_dim) ||
            !all(is.finite(gap_inputs)) || !all(gap_inputs[, , , 2L] > 0.0)) {
                stop("Clinical gap means and positive SDs are required at each chosen cut-off.")
        }
        message("Clinical gap prior-only inputs: use_Se_Sp_prior = ", stan_data$use_Se_Sp_prior,
                "; use_pop_Se_Sp_prior = ", stan_data$use_pop_Se_Sp_prior, ".")
}
## ---- APMS_ADOS_SE_PRIOR_AT_4_AND_10 = 1: the ADOS-4 Se prior only at >= 4 and >= 10, none at >= 7 (three wide Se priors that
##      overlap, with the cut-points ordered, pull >= 4 up and >= 10 down; the middle one overlaps both the most). The two classes
##      with autism (10 and 11, whose Se the marginal Se is) take the prior cut-offs 4 and 10; the Se prior and its gap prior at
##      >= 10 move to the second slot. Every Sp prior and every other test unchanged.
ados_se_prior_at_4_and_10 <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_ADOS_SE_PRIOR_AT_4_AND_10"]])) inputs[["APMS_ADOS_SE_PRIOR_AT_4_AND_10"]] else ("0")))
if (ados_se_prior_at_4_and_10 == 1) {
        if (stan_data$test_condition[1] != 1) stop("APMS_ADOS_SE_PRIOR_AT_4_AND_10: test 1 is not ADOS-4 (an autism test)")
        if (!all(stan_data$chosen_cutoffs[2, 1, ] == c(4, 7, 10))) stop("APMS_ADOS_SE_PRIOR_AT_4_AND_10: the ADOS-4 prior cut-offs are not 4, 7, 10")
        iter_tag <- paste0(iter_tag, "_ADOSSe4and10")
        for (class_with_autism in c(2, 4)) {
                stan_data$n_chosen_cutoffs[class_with_autism, 1] <- 2L
                stan_data$chosen_cutoffs[class_with_autism, 1, ] <- as.integer(c(4, 10, 10))
        }
        stan_data$prior_Se_Sp_link_mean_SD[2, 1, 2, ] <- stan_data$prior_Se_Sp_link_mean_SD[2, 1, 3, ]
        stan_data$prior_Se_Sp_gap_link_mean_SD[1, 2, 1, ] <- stan_data$prior_Se_Sp_gap_link_mean_SD[1, 3, 1, ]
        print("the ADOS-4 Se prior at >= 4 and >= 10 only (probit mean, SD):")
        print(stan_data$prior_Se_Sp_link_mean_SD[2, 1, 1:2, ])
}
## ---- APMS_BPD_SCREEN_SE_PRIOR_AT_2_AND_7 = 1: likewise the BPD screen Se prior only at >= 2 and >= 7, none at >= 4; the two
##      classes with BPD (01 and 11) take the prior cut-offs 2 and 7, the Se prior and its gap prior at >= 7 move to the second slot
bpd_screen_se_prior_at_2_and_7 <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_BPD_SCREEN_SE_PRIOR_AT_2_AND_7"]])) inputs[["APMS_BPD_SCREEN_SE_PRIOR_AT_2_AND_7"]] else ("0")))
if (bpd_screen_se_prior_at_2_and_7 == 1) {
        if (stan_data$test_condition[4] != 2) stop("APMS_BPD_SCREEN_SE_PRIOR_AT_2_AND_7: test 4 is not the BPD screen (a BPD test)")
        if (!all(stan_data$chosen_cutoffs[3, 4, ] == c(2, 4, 7))) stop("APMS_BPD_SCREEN_SE_PRIOR_AT_2_AND_7: the BPD screen prior cut-offs are not 2, 4, 7")
        iter_tag <- paste0(iter_tag, "_BPDsSe2and7")
        for (class_with_BPD in c(3, 4)) {
                stan_data$n_chosen_cutoffs[class_with_BPD, 4] <- 2L
                stan_data$chosen_cutoffs[class_with_BPD, 4, ] <- as.integer(c(2, 7, 7))
        }
        stan_data$prior_Se_Sp_link_mean_SD[3, 4, 2, ] <- stan_data$prior_Se_Sp_link_mean_SD[3, 4, 3, ]
        stan_data$prior_Se_Sp_gap_link_mean_SD[4, 2, 1, ] <- stan_data$prior_Se_Sp_gap_link_mean_SD[4, 3, 1, ]
        print("the BPD screen Se prior at >= 2 and >= 7 only (probit mean, SD):")
        print(stan_data$prior_Se_Sp_link_mean_SD[3, 4, 1:2, ])
}
## ---- APMS_SE_SP_PRIOR_CUTOFF_CORRELATION = rho (unset = 0): the prior on the marginal Se / Sp of a test is a joint normal over its
##      chosen cut-offs, with AR(1) correlation rho^|i - j| between cut-offs i and j (BayesMVP's prior_Se_Sp_cutoff_correlation
##      [ordinal test, Se / Sp]), for Se and Sp alike; APMS_SE_SP_PRIOR_CUTOFF_CORRELATION_TESTS (e.g. "1,4"; unset = every
##      ordinal test) the tests it is on, 0 on the others
rho_of_the_cutoffs <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_SE_SP_PRIOR_CUTOFF_CORRELATION"]])) inputs[["APMS_SE_SP_PRIOR_CUTOFF_CORRELATION"]] else ("0")))
if (rho_of_the_cutoffs != 0) {
        tests_with_the_correlation <- if ((if (exists("inputs") && !is.null(inputs[["APMS_SE_SP_PRIOR_CUTOFF_CORRELATION_TESTS"]])) inputs[["APMS_SE_SP_PRIOR_CUTOFF_CORRELATION_TESTS"]] else ("")) == "") seq_len(stan_data$n_ordinal_tests) else as.integer(strsplit((if (exists("inputs") && !is.null(inputs[["APMS_SE_SP_PRIOR_CUTOFF_CORRELATION_TESTS"]])) inputs[["APMS_SE_SP_PRIOR_CUTOFF_CORRELATION_TESTS"]] else ("")), ",")[[1]])
        stan_data$prior_Se_Sp_cutoff_correlation <- matrix(0.0, nrow = stan_data$n_ordinal_tests, ncol = 2)
        stan_data$prior_Se_Sp_cutoff_correlation[tests_with_the_correlation, ] <- rho_of_the_cutoffs
        iter_tag <- paste0(iter_tag, "_rho", rho_of_the_cutoffs, if (length(tests_with_the_correlation) < stan_data$n_ordinal_tests) paste0("_tests", paste(tests_with_the_correlation, collapse = "")) else "")
        print("the AR(1) correlation of the prior on the marginal Se / Sp between the cut-offs of each test [ordinal test, Se / Sp]:")
        print(stan_data$prior_Se_Sp_cutoff_correlation)
}
## ---- APMS_BPD_SCREEN_SE_PRIOR_AT_2_AND_4 = 1: the other choice, the BPD screen Se prior only at >= 2 and >= 4, none at >= 7; the
##      two classes with BPD take the prior cut-offs 2 and 4 (their Se priors and gap priors already in the first two slots)
bpd_screen_se_prior_at_2_and_4 <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_BPD_SCREEN_SE_PRIOR_AT_2_AND_4"]])) inputs[["APMS_BPD_SCREEN_SE_PRIOR_AT_2_AND_4"]] else ("0")))
if (bpd_screen_se_prior_at_2_and_4 == 1) {
        if (bpd_screen_se_prior_at_2_and_7 == 1) stop("APMS_BPD_SCREEN_SE_PRIOR_AT_2_AND_4 and APMS_BPD_SCREEN_SE_PRIOR_AT_2_AND_7 are two choices, never both")
        if (stan_data$test_condition[4] != 2) stop("APMS_BPD_SCREEN_SE_PRIOR_AT_2_AND_4: test 4 is not the BPD screen (a BPD test)")
        if (!all(stan_data$chosen_cutoffs[3, 4, ] == c(2, 4, 7))) stop("APMS_BPD_SCREEN_SE_PRIOR_AT_2_AND_4: the BPD screen prior cut-offs are not 2, 4, 7")
        iter_tag <- paste0(iter_tag, "_BPDsSe2and4")
        for (class_with_BPD in c(3, 4)) {
                stan_data$n_chosen_cutoffs[class_with_BPD, 4] <- 2L
                stan_data$chosen_cutoffs[class_with_BPD, 4, ] <- as.integer(c(2, 4, 4))
        }
        print("the BPD screen Se prior at >= 2 and >= 4 only (probit mean, SD):")
        print(stan_data$prior_Se_Sp_link_mean_SD[3, 4, 1:2, ])
}
##
## ---- the core covariates only: sex, age and the stratum, on both prevalence and accuracy. The stratum enters prevalence
##      through its six random intercepts already, and accuracy through its 5 dummies. Columns of X: 1 = intercept,
##      2 = sex_female, 3 = age_decades_centred, 38 to 42 = stratum_2_vs_1 ... stratum_6_vs_1; of X_prevalence: 1 = sex_female,
##      2 = age_decades_centred (the order of the priors sheet, tabs Prev_Covariates_36 and Meas_Covariates_41x8)
##
## The LOO-IC ladder adds a block of covariates to prevalence OR to accuracy, never to both in one step: two switches,
## APMS_PREVALENCE_COVARIATES and APMS_ACCURACY_COVARIATES, each 0 = every covariate, 1 = the core only, 2 = the core + verbal IQ
## (with its missing flag) and qualifications (with its missing flag), 3 = that + the socioeconomic block (income quintile,
## economic activity, tenure, IMD deprivation, any benefit, each with its missing flag), 4 = no covariates: only the survey
## design the two-phase selection (MAR) needs, i.e. the selection-group shifts and consent to recontact. Columns (the priors sheet tabs
## Prev_Covariates_36 and Meas_Covariates_41x8; X column = sheet row + 1 after the intercept):
##      X_prevalence: IQ & qualifications 3, 4, 15 to 20; socioeconomic 21 to 36
##      X:            IQ & qualifications 4, 5, 16 to 21; socioeconomic 22 to 37
## APMS_SAVE_LOG_LIK = 1: the log-likelihood of every person at every draw is kept and PSIS-LOO is worked out after the fit
save_log_lik <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_SAVE_LOG_LIK"]])) inputs[["APMS_SAVE_LOG_LIK"]] else ("0")))
if (save_log_lik == 1) iter_tag <- paste0(iter_tag, "_with_loo")
prevalence_covariates <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_PREVALENCE_COVARIATES"]])) inputs[["APMS_PREVALENCE_COVARIATES"]] else ("0")))
accuracy_covariates <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_ACCURACY_COVARIATES"]])) inputs[["APMS_ACCURACY_COVARIATES"]] else ("0")))
## (short tags: the output file name must stay under 255 characters)
names_of_the_covariate_steps <- c("core", "IQ_qual", "IQ_qual_socio", "none")
if (prevalence_covariates >= 1) {
        iter_tag <- paste0(iter_tag, "_prev_", names_of_the_covariate_steps[prevalence_covariates])
        keep_prevalence <- if (prevalence_covariates == 1) c(1, 2) else if (prevalence_covariates == 2) c(1, 2, 3, 4, 15:20) else if (prevalence_covariates == 3) c(1, 2, 3, 4, 15:36) else integer(0)
        if ((prevalence_covariates == 4) && (consent_on_prevalence != 1)) stop("APMS_PREVALENCE_COVARIATES = 4 keeps only consent to recontact on prevalence, so it needs APMS_CONSENT_ON_PREVALENCE = 1")
        if (consent_on_prevalence == 1) keep_prevalence <- c(keep_prevalence, stan_data$n_prevalence_covariates)   ## consent to recontact (the last column) is part of the design, kept at every step
        stan_data$X_prevalence <- stan_data$X_prevalence[, keep_prevalence, drop = FALSE]
        stan_data$n_prevalence_covariates <- length(keep_prevalence)
        stan_data$prior_beta_prevalence_A_mean <- stan_data$prior_beta_prevalence_A_mean[keep_prevalence]
        stan_data$prior_beta_prevalence_A_sd <- stan_data$prior_beta_prevalence_A_sd[keep_prevalence]
        stan_data$prior_beta_prevalence_B_mean <- stan_data$prior_beta_prevalence_B_mean[keep_prevalence]
        stan_data$prior_beta_prevalence_B_sd <- stan_data$prior_beta_prevalence_B_sd[keep_prevalence]
        print(dim(stan_data$X_prevalence))
}
## APMS_POP1_OWN_INTERCEPT = 1: group 1 (the general population, most of the sample) gets its own baseline on Pr(autism) and
## Pr(BPD): a fixed prevalence covariate "in one of the high-ASPD groups" (pop != 1), the last column of X_prevalence, prior
## normal(0, 1.5) on logit Pr(autism) and logit Pr(BPD) (the weak prevalence prior SD of this file, line 688). The group random
## effects (sigma_logit_A, sigma_logit_B) then hold only the departures of the groups from their own baseline, not the
## general-population vs high-ASPD gap.
pop1_own_intercept <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_POP1_OWN_INTERCEPT"]])) inputs[["APMS_POP1_OWN_INTERCEPT"]] else ("0")))
if (pop1_own_intercept == 1) {
        iter_tag <- paste0(iter_tag, "_pop1own")
        names_of_the_prevalence_columns <- colnames(stan_data$X_prevalence)
        stan_data$X_prevalence <- cbind(stan_data$X_prevalence, as.numeric(stan_data$pop != 1))
        colnames(stan_data$X_prevalence) <- if (is.null(names_of_the_prevalence_columns)) NULL else c(names_of_the_prevalence_columns, "in_a_high_ASPD_group")
        stan_data$n_prevalence_covariates <- ncol(stan_data$X_prevalence)
        stan_data$prior_beta_prevalence_A_mean <- c(stan_data$prior_beta_prevalence_A_mean, 0)
        stan_data$prior_beta_prevalence_A_sd <- c(stan_data$prior_beta_prevalence_A_sd, 1.5)
        stan_data$prior_beta_prevalence_B_mean <- c(stan_data$prior_beta_prevalence_B_mean, 0)
        stan_data$prior_beta_prevalence_B_sd <- c(stan_data$prior_beta_prevalence_B_sd, 1.5)
        cat("group 1's own baseline: X_prevalence now", dim(stan_data$X_prevalence), "| share in a high-ASPD group", round(mean(stan_data$pop != 1), 4), "\n")
}
if (accuracy_covariates >= 1) {
        iter_tag <- paste0(iter_tag, "_acc_", names_of_the_covariate_steps[accuracy_covariates])
        stratum_columns <- (stan_data$n_covariates_max - stan_data$n_pops + 2):stan_data$n_covariates_max   ## the group shifts, the last n_pops - 1 columns (38 to 42 with the six groups)
        design_columns <- if (consent_on_prevalence == 1) c(min(stratum_columns) - 1, stratum_columns) else stratum_columns   ## consent to recontact sits just before the group shifts
        keep_accuracy <- if (accuracy_covariates == 1) c(1, 2, 3, design_columns) else if (accuracy_covariates == 2) c(1, 2, 3, 4, 5, 16:21, design_columns) else if (accuracy_covariates == 3) c(1, 2, 3, 4, 5, 16:stan_data$n_covariates_max) else c(1, design_columns)
        stan_data$X <- stan_data$X[, , , keep_accuracy, drop = FALSE]
        stan_data$n_covariates_max <- length(keep_accuracy)
        stan_data$n_covs_per_outcome[] <- length(keep_accuracy)
        stan_data$prior_beta_mean <- stan_data$prior_beta_mean[, keep_accuracy, , drop = FALSE]
        stan_data$prior_beta_sd <- stan_data$prior_beta_sd[, keep_accuracy, , drop = FALSE]
        stan_data$baseline_case <- stan_data$baseline_case[, , keep_accuracy, drop = FALSE]
        print(dim(stan_data$X))
}
##
## ---- APMS_PERFECT_REFERENCES: the ADOS-4 and the SCID-II as perfect gold standards, binary at the case definitions of the
##      definition of autism of the prior set: ADOS-4 >= 10 (autism, the older 2007 definition, the APMS 2007 case definition)
##      or ADOS-4 >= 7 (autism spectrum, the modern definition); SCID-II >= 5 BPD criteria in both (categories = score + 1, so
##      11 or 8, and 6). A test with 2 categories is binary in the CLC model (no cut-points); is_perfect_ref pins its latent mean
##      at +/- perfect_ref_M (8), so it equals the true status: the same CLC-MVOP, restricted. Every Se / Sp prior array is
##      indexed by ordinal test, which are now the AQ-20 and the BPD screen only, so those arrays keep tests 3 and 4.
##      Correlations with a perfect reference play no part, so they are fixed at 0 (known values); 1 = conditional independence
##      (the screen-screen correlation fixed at 0 too), 2 = partial conditional independence (the AQ-20 - BPD screen correlation
##      free in every class). Every prior is the CLC-MVOP's own, as the models it is compared with: the prevalence priors and the
##      prevalence covariates with their priors (APMS_PREVALENCE_COVARIATES = 0), and the screens' marginal Se / Sp priors. Only
##      APMS_PREVALENCE_COVARIATES = 4 gives the first perfect-reference fits: no prevalence covariates (consent to recontact kept
##      as part of the design) and normal(0, 1.5) on logit Pr(autism), logit Pr(BPD | no autism) and logit Pr(autism | BPD).
##
perfect_references <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_PERFECT_REFERENCES"]])) inputs[["APMS_PERFECT_REFERENCES"]] else ("0")))
ordinal_tests_of_the_fit <- 1:4   ## the test (1 ADOS-4, 2 SCID-II, 3 AQ-20, 4 BPD screen) of each ordinal slot of the fit
if (perfect_references > 0) {
        ordinal_tests_of_the_fit <- 3:4
        ADOS_4_reference_cutoff <- if (grepl(pattern = "old2007", x = config_name)) 10 else 7   ## autism (2007) or autism spectrum (modern)
        iter_tag <- paste0(iter_tag, "_GS", ADOS_4_reference_cutoff, if (perfect_references == 1) "_CI" else "_dep")   ## GS = perfect gold-standard references at ADOS-4 >= 10 or >= 7 (short: the file names must stay under 255 characters)
        reference_cutoff_categories <- c(ADOS_4_reference_cutoff + 1, 6)
        mu_logit_A_and_B_of_the_set_for_the_inits <- c(stan_data$prior_mu_logit_A_mean, stan_data$prior_mu_logit_B_mean)   ## the chains still start near the prior set's prevalences, not at the 50% of the flat prior's mean
        if (prevalence_covariates == 4) {
                stan_data$prior_mu_logit_A_mean <- 0
                stan_data$prior_mu_logit_A_sd <- 1.5
                stan_data$prior_mu_logit_B_mean <- 0
                stan_data$prior_mu_logit_B_sd <- 1.5
                stan_data$prior_logit_prob_B_given_A_mean <- 0
                stan_data$prior_logit_prob_B_given_A_sd <- 1.5
        }
        print(c(ADOS_4_reference_cutoff = ADOS_4_reference_cutoff, prior_mu_logit_A_sd = stan_data$prior_mu_logit_A_sd,
                prior_mu_logit_B_sd = stan_data$prior_mu_logit_B_sd, prior_logit_prob_A_given_B_sd = stan_data$prior_logit_prob_B_given_A_sd))
        for (test_index in 1:2) {
                observed <- stan_data$y[, test_index] >= 1
                stan_data$y[observed, test_index] <- as.integer(stan_data$y[observed, test_index] >= reference_cutoff_categories[test_index])
                stan_data$y[!observed, test_index] <- -1L
        }
        print(rbind(ADOS_4_at_the_reference_cutoff = table(stan_data$y[, 1]), SCID_II_ge_5 = table(stan_data$y[, 2])))
        screen_categories <- stan_data$n_cat_per_ord_test[3:4]
        stan_data$n_cat_per_ord_test <- as.integer(screen_categories)   ## the ordinal tests only: BayesMVP reads a test as binary when its observed results are all 0 / 1
        stan_data$n_thr_per_ord_test <- as.integer(screen_categories - 1)
        stan_data$n_binary_tests <- 2L
        stan_data$n_ordinal_tests <- 2L
        stan_data$prior_dirichlet_alpha <- stan_data$prior_dirichlet_alpha[, seq_len(max(screen_categories)), 3:4, drop = FALSE]
        stan_data$n_chosen_cutoffs <- stan_data$n_chosen_cutoffs[, 3:4, drop = FALSE]
        stan_data$chosen_cutoffs <- stan_data$chosen_cutoffs[, 3:4, , drop = FALSE]
        stan_data$prior_Se_Sp_dirichlet_A <- stan_data$prior_Se_Sp_dirichlet_A[, 3:4, , drop = FALSE]
        stan_data$prior_Se_Sp_beta <- stan_data$prior_Se_Sp_beta[, 3:4, , , drop = FALSE]
        stan_data$prior_Se_Sp_link_mean_SD <- stan_data$prior_Se_Sp_link_mean_SD[, 3:4, , , drop = FALSE]
        stan_data$prior_Se_Sp_gap_link_mean_SD <- stan_data$prior_Se_Sp_gap_link_mean_SD[3:4, , , , drop = FALSE]
        if (!is.null(stan_data$prior_Se_Sp_cutoff_correlation)) stan_data$prior_Se_Sp_cutoff_correlation <- stan_data$prior_Se_Sp_cutoff_correlation[3:4, , drop = FALSE]
        stan_data$is_perfect_ref <- as.integer(c(1, 1, 0, 0))
        stan_data$known_values_list[] <- 0
        stan_data$known_values_indicator_list[] <- 0
        for (row_index in 2:4) for (col_index in 1:(row_index - 1)) stan_data$known_values_indicator_list[, row_index, col_index] <- 1
        if (perfect_references == 2) stan_data$known_values_indicator_list[, 4, 3] <- 0
        print(stan_data$known_values_indicator_list[1, , ])
}
##
## ---- APMS_BINARY_REFERENCES: the ADOS-4 and the SCID-II as BINARY, IMPERFECT references (not perfect gold standards): binary at
##      the case definitions (ADOS-4 >= 10 for the 2007 definition of autism, >= 7 for the modern one; SCID-II >= 5), their Se and
##      Sp estimated as every other test's. 1 = conditional independence (every correlation 0), 2 = the AQ-20 - BPD screen
##      correlation free in every class, every correlation with a reference 0. The prevalences keep every prior and covariate of
##      the prior set (the references do not define the conditions); every Se / Sp prior array keeps the ordinal tests, the
##      AQ-20 and the BPD screen.
##
binary_references <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_BINARY_REFERENCES"]])) inputs[["APMS_BINARY_REFERENCES"]] else ("0")))
if ((binary_references > 0) && (perfect_references > 0)) stop("APMS_BINARY_REFERENCES and APMS_PERFECT_REFERENCES are two different models: set one")
if (binary_references > 0) {
        ordinal_tests_of_the_fit <- 3:4
        ADOS_4_reference_cutoff <- if (grepl(pattern = "old2007", x = config_name)) 10 else 7   ## autism (2007) or autism spectrum (modern)
        iter_tag <- paste0(iter_tag, "_BR", ADOS_4_reference_cutoff, if (binary_references == 1) "_CI" else "_dep")   ## BR = binary, imperfect references
        reference_cutoff_categories <- c(ADOS_4_reference_cutoff + 1, 6)
        ## Copy the exact marginal Se/Sp prior (z_mean, sd) at ADOS-4 >= cutoff & SCID-II >= 5 into prior_beta_mean/sd[class_a, 1, t]
        ## and the exact gap prior (gap_mean, gap_sd) into prior_beta_mean/sd[class_b, 1, t] (read by fn_CLC_MVOP_marginal_Se_Sp_prior)
        ref_cutoffs_k <- c(ADOS_4_reference_cutoff, 5L)
        for (test_index in 1:2) {
                j_ref <- which(stan_data$chosen_cutoffs[1, test_index, ] == ref_cutoffs_k[test_index])[1]
                if (is.na(j_ref)) stop(paste0("APMS_BINARY_REFERENCES: cutoff ", ref_cutoffs_k[test_index], " not found in chosen_cutoffs for reference test ", test_index))
                c_se_a <- if (test_index == 1L) 2L else 3L
                c_se_b <- 4L
                c_sp_a <- 1L
                c_sp_b <- if (test_index == 1L) 3L else 2L
                stan_data$prior_beta_mean[c_se_a, 1L, test_index] <- stan_data$prior_Se_Sp_link_mean_SD[c_se_a, test_index, j_ref, 1L]
                stan_data$prior_beta_sd[c_se_a, 1L, test_index]   <- stan_data$prior_Se_Sp_link_mean_SD[c_se_a, test_index, j_ref, 2L]
                stan_data$prior_beta_mean[c_se_b, 1L, test_index] <- stan_data$prior_Se_Sp_gap_link_mean_SD[test_index, j_ref, 1L, 1L]
                stan_data$prior_beta_sd[c_se_b, 1L, test_index]   <- stan_data$prior_Se_Sp_gap_link_mean_SD[test_index, j_ref, 1L, 2L]
                stan_data$prior_beta_mean[c_sp_a, 1L, test_index] <- stan_data$prior_Se_Sp_link_mean_SD[c_sp_a, test_index, j_ref, 1L]
                stan_data$prior_beta_sd[c_sp_a, 1L, test_index]   <- stan_data$prior_Se_Sp_link_mean_SD[c_sp_a, test_index, j_ref, 2L]
                stan_data$prior_beta_mean[c_sp_b, 1L, test_index] <- stan_data$prior_Se_Sp_gap_link_mean_SD[test_index, j_ref, 2L, 1L]
                stan_data$prior_beta_sd[c_sp_b, 1L, test_index]   <- stan_data$prior_Se_Sp_gap_link_mean_SD[test_index, j_ref, 2L, 2L]
        }
        for (test_index in 1:2) {
                observed <- stan_data$y[, test_index] >= 1
                stan_data$y[observed, test_index] <- as.integer(stan_data$y[observed, test_index] >= reference_cutoff_categories[test_index])
                stan_data$y[!observed, test_index] <- -1L
        }
        screen_categories <- stan_data$n_cat_per_ord_test[3:4]
        stan_data$n_cat_per_ord_test <- as.integer(screen_categories)
        stan_data$n_thr_per_ord_test <- as.integer(screen_categories - 1)
        stan_data$n_binary_tests <- 2L
        stan_data$n_ordinal_tests <- 2L
        stan_data$prior_dirichlet_alpha <- stan_data$prior_dirichlet_alpha[, seq_len(max(screen_categories)), 3:4, drop = FALSE]
        stan_data$n_chosen_cutoffs <- stan_data$n_chosen_cutoffs[, 3:4, drop = FALSE]
        stan_data$chosen_cutoffs <- stan_data$chosen_cutoffs[, 3:4, , drop = FALSE]
        stan_data$prior_Se_Sp_dirichlet_A <- stan_data$prior_Se_Sp_dirichlet_A[, 3:4, , drop = FALSE]
        stan_data$prior_Se_Sp_beta <- stan_data$prior_Se_Sp_beta[, 3:4, , , drop = FALSE]
        stan_data$prior_Se_Sp_link_mean_SD <- stan_data$prior_Se_Sp_link_mean_SD[, 3:4, , , drop = FALSE]
        stan_data$prior_Se_Sp_gap_link_mean_SD <- stan_data$prior_Se_Sp_gap_link_mean_SD[3:4, , , , drop = FALSE]
        if (!is.null(stan_data$prior_Se_Sp_cutoff_correlation)) stan_data$prior_Se_Sp_cutoff_correlation <- stan_data$prior_Se_Sp_cutoff_correlation[3:4, , drop = FALSE]
        stan_data$is_perfect_ref <- as.integer(c(0, 0, 0, 0))
        stan_data$known_values_list[] <- 0
        stan_data$known_values_indicator_list[] <- 0
        if (binary_references == 1) {
                for (row_index in 2:4) for (col_index in 1:(row_index - 1)) stan_data$known_values_indicator_list[, row_index, col_index] <- 1
        }
        ## binary_references == 2 (BRdep): ALL 6 correlations free, identical to CLCpool / DGM 1
        print(stan_data$known_values_indicator_list[1, , ])
}
##
## ---- APMS_CONDITIONAL_INDEPENDENCE = 1: the full CLC-MVOP with all four ordinal tests kept as they are, but every within-class
##      correlation fixed at 0 (conditional independence given the class) in every class: a QC of whether the conditional
##      dependence part is what moves Pr(autism). Everything else (priors, covariates, cut-points, pooling) unchanged.
##
conditional_independence <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_CONDITIONAL_INDEPENDENCE"]])) inputs[["APMS_CONDITIONAL_INDEPENDENCE"]] else ("0")))
if (conditional_independence == 1) {
        if ((binary_references > 0) || (perfect_references > 0)) stop("APMS_CONDITIONAL_INDEPENDENCE is for the full four-ordinal-test model: not with APMS_BINARY_REFERENCES or APMS_PERFECT_REFERENCES")
        iter_tag <- paste0(iter_tag, "_CI")
        stan_data$known_values_list[] <- 0
        stan_data$known_values_indicator_list[] <- 0
        for (row_index in 2:4) for (col_index in 1:(row_index - 1)) stan_data$known_values_indicator_list[, row_index, col_index] <- 1
        cat("conditional independence: every within-class correlation fixed at 0\n")
        print(stan_data$known_values_indicator_list[1, , ])
}
##
## ---- APMS_INTERCEPT_PRIOR_SD: the SD of the normal(0, SD) prior on the INTERCEPT of every class and every test (prior_beta_sd[, 1, ],
##      1.0 from R_fn_build_locked_APMS_4_prior_sets.R:217, applied for every ordinal test on top of the marginal Se / Sp prior,
##      CLC_MVOP_lp_grad_common_T.hpp:2724-2738): a sensitivity analysis of that prior, e.g. 2 for normal(0, 2) on all four tests'
##      intercepts. Unset or 1 = unchanged.
##
intercept_prior_sd <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_INTERCEPT_PRIOR_SD"]])) inputs[["APMS_INTERCEPT_PRIOR_SD"]] else ("1")))
if (intercept_prior_sd != 1) {
        if (!(intercept_prior_sd > 0)) stop("APMS_INTERCEPT_PRIOR_SD must be above 0")
        iter_tag <- paste0(iter_tag, "_b0SD", intercept_prior_sd)
        stan_data$prior_beta_sd[, 1L, ] <- intercept_prior_sd
        cat("prior on every class's intercept of every test: normal(0, ", intercept_prior_sd, ")\n", sep = "")
        print(stan_data$prior_beta_sd[, 1L, ])
}
##
## ---- a dataset of the simulation study in place of the real people (APMS_SIMULATED_DATASET): as the real study, the people are
##      7,403 respondents, each with their covariates, selection cell, consent and phase-one weight (wt_ints1); the per-person
##      fields of the Stan data (y, pop, X, X_prevalence) are those of the drawn rows, and the standardisation set and the group
##      weights are rebuilt from the drawn people's weights as the builder builds them for the real data
##      (fn_build_standardisation_set(), whose pattern key reads one class's X: the classes share the same covariates)
if (simulated_dataset_path != "") {
        simulated_dataset <- readRDS(file = simulated_dataset_path)
        drawn_rows <- as.integer(simulated_dataset$drawn_rows)
        stan_data$N <- length(drawn_rows)   ## (the sample size of the simulation, 500 or 3000 of the 7,403 real respondents drawn with replacement)
        if (!identical(dim(simulated_dataset$y), c(stan_data$N, as.integer(stan_data$n_tests)))) stop("the simulated results are not N x the number of tests")
        archive_of_the_weights <- foreign::read.dta(file = file.path(script_dir_use, "apms07arch.dta"), convert.factors = FALSE)
        weight_of_the_drawn <- as.numeric(archive_of_the_weights$wt_ints1)[drawn_rows]
        stan_data$y <- matrix(as.integer(simulated_dataset$y), nrow = stan_data$N)
        ## (a perfect- or binary-reference fit: the dataset's ADOS-4 and SCID-II made binary at the reference cut-offs, as the real data's above)
        if ((perfect_references > 0) || (binary_references > 0)) for (test_index in 1:2) {
                observed <- stan_data$y[, test_index] >= 1
                stan_data$y[observed, test_index] <- as.integer(stan_data$y[observed, test_index] >= reference_cutoff_categories[test_index])
                stan_data$y[!observed, test_index] <- -1L
        }
        stan_data$pop <- as.integer(stan_data$pop[drawn_rows])
        stan_data$X <- stan_data$X[, , drawn_rows, , drop = FALSE]
        stan_data$X_prevalence <- stan_data$X_prevalence[drawn_rows, , drop = FALSE]
        source(file = file.path(script_dir_use, "R_fn_sim_4class_joint_LC_MVOP_data.R"))
        data_for_the_key <- list(N = stan_data$N, pop = stan_data$pop, n_tests = stan_data$n_tests, n_covs_per_outcome = as.integer(stan_data$n_covs_per_outcome[1, ]),
                                 X = array(stan_data$X[1, , , , drop = FALSE], dim = dim(stan_data$X)[-1]), X_prevalence = stan_data$X_prevalence)
        standardisation_of_the_dataset <- fn_build_standardisation_set(stan_data = data_for_the_key, survey_weight = weight_of_the_drawn, verbose = FALSE)
        stan_data$n_standardisation <- standardisation_of_the_dataset$n_standardisation
        stan_data$standardisation_index <- standardisation_of_the_dataset$standardisation_index
        stan_data$standardisation_weight <- standardisation_of_the_dataset$standardisation_weight
        weight_of_each_group <- as.numeric(tapply(weight_of_the_drawn, factor(stan_data$pop, levels = seq_len(stan_data$n_pops)), sum))
        weight_of_each_group[is.na(weight_of_each_group)] <- 0   ## (a group no simulated person was drawn from)
        stan_data$pop_weight <- weight_of_each_group
        iter_tag <- paste0(iter_tag, "_sim_N", stan_data$N, "_seed_", simulated_dataset$seed)
        cat(sprintf("simulated dataset %s: seed %d, %d people, %d standardisation patterns, groups with nobody drawn: %d\n", simulated_dataset_path,
                    as.integer(simulated_dataset$seed), stan_data$N, stan_data$n_standardisation, sum(weight_of_each_group == 0)))
}
## ---- APMS_PRIORS_OF_THE_FIT: a real fit (its file name in real_APMS_CLC_MVOP_fits) whose priors this fit must have, e.g. the prior
##      set of a simulation cell (model (3)'s clinical priors, or the weak set's fit): every prior input of the Stan data (prior_*,
##      use_pop_*, the chosen cut-offs and the correlation bounds) is compared with that fit's, and the fit stops if one differs
if ((if (exists("inputs") && !is.null(inputs[["APMS_PRIORS_OF_THE_FIT"]])) inputs[["APMS_PRIORS_OF_THE_FIT"]] else ("")) != "") {
        stan_data_of_the_fit_of_the_priors <- readRDS(file = file.path(script_dir_use, "real_APMS_CLC_MVOP_fits", (if (exists("inputs") && !is.null(inputs[["APMS_PRIORS_OF_THE_FIT"]])) inputs[["APMS_PRIORS_OF_THE_FIT"]] else (""))))$stan_data
        names_of_the_prior_inputs <- grep(pattern = "^prior_|^use_pop_|^chosen_cutoffs$|^n_chosen_cutoffs$|^lb_corr$|^ub_corr$", x = names(stan_data_of_the_fit_of_the_priors), value = TRUE)
        ## (the fit and its real fit must be the same correlation model; then every correlation prior that model uses is compared:
        ##  separate correlations use prior_LKJ (each class's LKJ), pooled correlations use the shared and departure LKJ and the Beta
        ##  on each class's weight; only the other model's slot, which neither fit uses, is left out)
        pools_here <- isTRUE(stan_data$pool_correlations_across_classes == 1)
        pools_there <- isTRUE(stan_data_of_the_fit_of_the_priors$pool_correlations_across_classes == 1)
        if (pools_here != pools_there) stop(paste0("the fit ", if (pools_here) "pools" else "does not pool", " the correlations and the real fit of its priors (", (if (exists("inputs") && !is.null(inputs[["APMS_PRIORS_OF_THE_FIT"]])) inputs[["APMS_PRIORS_OF_THE_FIT"]] else ("")), ") ", if (pools_there) "does" else "does not"))
        names_of_the_prior_inputs <- setdiff(names_of_the_prior_inputs, if (pools_here) "prior_LKJ" else c("prior_LKJ_global", "prior_LKJ_departure", "prior_lambda_shape_a", "prior_lambda_shape_b"))
        prior_inputs_that_differ <- character(0)
        for (name_of_the_input in names_of_the_prior_inputs) {
                if (!isTRUE(all.equal(target = stan_data_of_the_fit_of_the_priors[[name_of_the_input]], current = stan_data[[name_of_the_input]], check.attributes = FALSE))) prior_inputs_that_differ <- c(prior_inputs_that_differ, name_of_the_input)
        }
        if (length(prior_inputs_that_differ) > 0) stop(paste0("the priors differ from those of ", (if (exists("inputs") && !is.null(inputs[["APMS_PRIORS_OF_THE_FIT"]])) inputs[["APMS_PRIORS_OF_THE_FIT"]] else ("")), ": ", paste(prior_inputs_that_differ, collapse = ", ")))
        cat(sprintf("every prior input (%d) is that of %s\n", length(names_of_the_prior_inputs), (if (exists("inputs") && !is.null(inputs[["APMS_PRIORS_OF_THE_FIT"]])) inputs[["APMS_PRIORS_OF_THE_FIT"]] else (""))))
}
## ---- APMS_SAVE_THE_STAN_DATA_AND_STOP: the file to save this fit's Stan data in (every prior as the fit would have it), and the
##      run stops there, before any build or sampling (to compare the priors of the models of the simulation study)
if ((if (exists("inputs") && !is.null(inputs[["APMS_SAVE_THE_STAN_DATA_AND_STOP"]])) inputs[["APMS_SAVE_THE_STAN_DATA_AND_STOP"]] else ("")) != "") {
        saveRDS(list(stan_data = stan_data, config_name = config_name, perfect_references = perfect_references, binary_references = binary_references),
                (if (exists("inputs") && !is.null(inputs[["APMS_SAVE_THE_STAN_DATA_AND_STOP"]])) inputs[["APMS_SAVE_THE_STAN_DATA_AND_STOP"]] else ("")))
        stop(paste0("the Stan data are saved in ", (if (exists("inputs") && !is.null(inputs[["APMS_SAVE_THE_STAN_DATA_AND_STOP"]])) inputs[["APMS_SAVE_THE_STAN_DATA_AND_STOP"]] else ("")), " and the run stops there, as APMS_SAVE_THE_STAN_DATA_AND_STOP asks"))
}
##
vector_support <- BayesMVP:::detect_vectorization_support()
vect_type_use <- if (grepl(pattern = "AVX512", x = vector_support)) {
        "AVX512"
} else if (grepl(pattern = "AVX2", x = vector_support)) {
        "AVX2"
} else {
        "Stan"
}
##
# n_threads_WCP_burnin <- NULL
# n_threads_WCP_sampling <- NULL
n_superchains <- if ((if (exists("inputs") && !is.null(inputs[["APMS_MARGINAL_LOO_OF_THE_FIT"]])) inputs[["APMS_MARGINAL_LOO_OF_THE_FIT"]] else ("")) != "") 1 else 4   ## (one superchain for the one chain of a marginal-LOO run)
##
## ---- APMS_MARGINAL_LOO_OF_THE_FIT (the path of a saved fit, beside its _draws.rds): the LOO of that fit from each person's
##      likelihood averaged over fresh Uniform(0, 1) nuisance values, BayesMVP's own C++ (Rcpp_wrapper_fn_lp_grad), as
##      R_prove_the_marginal_LOO_of_BayesMVP_matches_Stan.R: the fit's own stan_data and its own fitted test order, and a run of
##      2 iterations only to build the model in that order; then the LOO is saved and the runner stops
marginal_loo_fit_path <- (if (exists("inputs") && !is.null(inputs[["APMS_MARGINAL_LOO_OF_THE_FIT"]])) inputs[["APMS_MARGINAL_LOO_OF_THE_FIT"]] else (""))
test_perm_override_of_this_fit <- NULL
if (marginal_loo_fit_path != "") {
        fit_for_the_loo <- readRDS(file = marginal_loo_fit_path)
        ## (a marginal LOO only ever runs on a fit whose min ESS is over 500: the min ESS of R_min_ESS_over_the_clinical_bands_and_the_prevalences.R,
        ##  the smallest n_eff over the marginal Se and Sp at each test's locked middle band and the five prevalences)
        source(file = file.path(script_dir_use, "R_locked_APMS_middle_bands.R"))
        source(file = file.path(script_dir_use, "R_min_ESS_over_the_clinical_bands_and_the_prevalences.R"))
        min_ESS_of_the_fit_for_the_loo <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(as.data.frame(fit_for_the_loo$summary_generated_quantities, check.names = FALSE))
        if (!(min_ESS_of_the_fit_for_the_loo > 500)) stop(paste0("no marginal LOO: the fit's min ESS is ", round(min_ESS_of_the_fit_for_the_loo), ", not over 500 (", basename(marginal_loo_fit_path), ")"))
        stan_data <- fit_for_the_loo$stan_data
        draws_of_the_fit <- readRDS(file = sub("[.]rds$", "_draws.rds", marginal_loo_fit_path))
        trace_main <- draws_of_the_fit$trace_params_main   ## (iterations x chains x main parameters, in the fitted test order)
        names_main <- draws_of_the_fit$names_params_main
        if (dim(trace_main)[3] != length(names_main)) stop(paste0("the trace of the fit has ", dim(trace_main)[3], " main parameters and ", length(names_main), " names"))
        ## ---- the families NicoStan's create_summary_and_traces() moved from the fitted into the ORIGINAL test order in this trace
        ##      (R_fn_create_summary_and_traces.R:1338-1560: beta_vec and the cutpoints C_unc_vec of a CLC_MVOP fit), as the fit saved
        ##      them with its draws; the C++ reads both in the fitted order, so both are put back before the LOO. A fit saved before the
        ##      list was saved: the cutpoints only (its NicoStan left beta_vec in the fitted order: the best fit's beta_vec blocks
        ##      match beta[1, t, ] exactly in its fitted order 4 3 1 2), which the beta_vec check below confirms fit by fit
        families_re_indexed_in_the_trace <- if (is.null(draws_of_the_fit$parameter_families_re_indexed_into_original_test_order)) "C_unc_vec" else draws_of_the_fit$parameter_families_re_indexed_into_original_test_order
        ## (a fit made by a NicoStan that moves beta_vec too, but saved before the list was: its class-1 beta_vec blocks then match
        ##  beta[1, t, ] in the ORIGINAL order, though the fit's test order is not 1, 2, ..., n)
        if (is.null(draws_of_the_fit$parameter_families_re_indexed_into_original_test_order) && !is.null(fit_for_the_loo$test_perm) &&
            !identical(as.integer(fit_for_the_loo$test_perm), seq_len(as.integer(stan_data$n_tests)))) {
                n_covariates_checked <- unique(as.vector(as.matrix(stan_data$n_covs_per_outcome)))[1]
                summary_of_beta_checked <- as.data.frame(fit_for_the_loo$summary_transformed)
                largest_difference_in_the_original_order <- 0
                for (t in which(as.integer(stan_data$is_perfect_ref) == 0)) {
                        medians_of_the_block <- apply(trace_main[, , match(paste0("beta_vec[", (t - 1) * n_covariates_checked + 1:n_covariates_checked, "]"), names_main), drop = FALSE], 3, stats::median)
                        largest_difference_in_the_original_order <- max(largest_difference_in_the_original_order, abs(medians_of_the_block -
                                summary_of_beta_checked[match(paste0("beta[1,", t, ",", 1:n_covariates_checked, "]"), summary_of_beta_checked$parameter), "50%"]))
                }
                if (largest_difference_in_the_original_order < 1e-6) families_re_indexed_in_the_trace <- c("beta_vec", families_re_indexed_in_the_trace)
        }
        cat("families of the trace in the ORIGINAL test order, put back into the fitted order:", families_re_indexed_in_the_trace, "\n")
        if ("beta_vec" %in% families_re_indexed_in_the_trace) {
                ## (the inverse of R_fn_create_summary_and_traces.R:1422-1463: the coefficient of the original layout at position i was
                ##  taken from position fitted_index_of_original_index[i] of the fitted layout, class by class, test by test)
                if (is.null(fit_for_the_loo$test_perm)) stop("the trace holds beta_vec in the original test order, but the fit recorded no test order to put it back with")
                test_perm_of_the_trace <- as.integer(fit_for_the_loo$test_perm)
                n_covs_in_fitted_order <- as.matrix(stan_data$n_covs_per_outcome)[, test_perm_of_the_trace, drop = FALSE]
                start_of_fitted_block <- matrix(0, nrow = nrow(n_covs_in_fitted_order), ncol = ncol(n_covs_in_fitted_order))
                position <- 0
                for (c in 1:nrow(n_covs_in_fitted_order)) for (j in 1:ncol(n_covs_in_fitted_order)) {
                        start_of_fitted_block[c, j] <- position
                        position <- position + n_covs_in_fitted_order[c, j]
                }
                fitted_index_of_original_index <- c()
                for (c in 1:nrow(n_covs_in_fitted_order)) for (t in 1:ncol(n_covs_in_fitted_order)) {
                        j <- order(test_perm_of_the_trace)[t]
                        fitted_index_of_original_index <- c(fitted_index_of_original_index, start_of_fitted_block[c, j] + seq_len(n_covs_in_fitted_order[c, j]))
                }
                rows_of_beta_vec <- match(paste0("beta_vec[", seq_along(fitted_index_of_original_index), "]"), names_main)
                if (anyNA(rows_of_beta_vec)) stop("a beta_vec row of the trace is missing")
                trace_main[, , rows_of_beta_vec[fitted_index_of_original_index]] <- trace_main[, , rows_of_beta_vec, drop = FALSE]
                cat("beta_vec put back into the fitted test order", test_perm_of_the_trace, "\n")
        }
        ## ---- the fitted test order, from the fit's own draws: 9 fits saved no test_perm, and the order each run estimates in its
        ##      pre-burnin differs from run to run (the fits' logs print 3 1 4 2, 3 2 4 1, 4 1 3 2, 4 3 1 2 and 4 3 2 1 on the same
        ##      data), so a new run's own order is not the fit's. Fitted slot j holds the original test t whose beta[1, t, ] (the
        ##      skeleton's transformed parameter, in the original order) has the medians of the class-1 beta_vec block of slot j in
        ##      the trace (the rule of R_fn_put_a_CLC_fit_in_the_original_test_order.R, on the draws); a perfect reference test (its
        ##      beta fixed, its beta_vec block unused) keeps the slot the fit recorded; a recorded order must equal the one found
        n_tests_of_the_fit <- as.integer(stan_data$n_tests)
        n_covariates_of_the_fit <- unique(as.vector(as.matrix(stan_data$n_covs_per_outcome)))
        if (length(n_covariates_of_the_fit) != 1) stop("the tests of the fit have different numbers of covariates, so the beta_vec blocks need the fitted n_covs")
        is_perfect_ref_of_the_fit <- as.integer(stan_data$is_perfect_ref)
        modelled_tests_of_the_fit <- which(is_perfect_ref_of_the_fit == 0)
        summary_of_beta <- as.data.frame(fit_for_the_loo$summary_transformed)
        test_perm_recorded <- if (is.null(fit_for_the_loo$test_perm)) NULL else as.integer(fit_for_the_loo$test_perm)
        test_perm_from_the_draws <- rep(NA_integer_, n_tests_of_the_fit)
        ## (a fit with pooled correlations saves no transformed parameters, so there is no beta[ , t, ] to match the draws to: the
        ##  test order the fit recorded is used as it is)
        ## (a fit joined from a fit and its top-up chains keeps the transformed summary of the first fit only, so its beta[ , t, ] is
        ##  not that of the joined draws to within this check's tolerance: the recorded test order, the same in both pieces, is used)
        if (!any(grepl("^beta\\[", as.character(summary_of_beta$parameter))) || !is.null(fit_for_the_loo$joined_from)) {
                if (is.null(test_perm_recorded)) stop("the fit saved no transformed parameters and recorded no test order")
                test_perm_from_the_draws <- test_perm_recorded
        } else for (slot in 1:n_tests_of_the_fit) {
                columns_of_the_slot <- match(paste0("beta_vec[", (slot - 1) * n_covariates_of_the_fit + 1:n_covariates_of_the_fit, "]"), names_main)
                medians_of_the_slot <- apply(trace_main[, , columns_of_the_slot, drop = FALSE], 3, stats::median)
                distance_to_each_test <- sapply(modelled_tests_of_the_fit, function(t) max(abs(medians_of_the_slot -
                        summary_of_beta[match(paste0("beta[1,", t, ",", 1:n_covariates_of_the_fit, "]"), summary_of_beta$parameter), "50%"])))
                cat("fitted slot", slot, ": largest |median difference| from beta[1, t, ] of each modelled test t =", paste(modelled_tests_of_the_fit, signif(distance_to_each_test, 3), sep = ": ", collapse = ", "), "\n")
                if (min(distance_to_each_test) < 1e-6) test_perm_from_the_draws[slot] <- modelled_tests_of_the_fit[which.min(distance_to_each_test)]
        }
        slots_not_matched <- which(is.na(test_perm_from_the_draws))
        if (length(slots_not_matched) > 0) {
                if (is.null(test_perm_recorded) || !all(is_perfect_ref_of_the_fit[test_perm_recorded[slots_not_matched]] == 1)) stop(paste0("fitted slots ", paste(slots_not_matched, collapse = " "), " match no modelled test, and the fit recorded no perfect reference test there"))
                test_perm_from_the_draws[slots_not_matched] <- test_perm_recorded[slots_not_matched]
        }
        if (!identical(sort(test_perm_from_the_draws), 1:n_tests_of_the_fit)) stop(paste0("the test order found from the draws is not a permutation: ", paste(test_perm_from_the_draws, collapse = " ")))
        if (!is.null(test_perm_recorded) && !identical(test_perm_recorded, test_perm_from_the_draws)) stop(paste0("the fit recorded the test order ", paste(test_perm_recorded, collapse = " "), " and its draws give ", paste(test_perm_from_the_draws, collapse = " ")))
        cat("TEST ORDER OF THE FIT (fitted slot j holds original test test_perm[j]):", test_perm_from_the_draws, if (is.null(test_perm_recorded)) "(found from the draws; the fit recorded none)" else "(found from the draws; equal to the one the fit recorded)", "\n")
        test_perm_override_of_this_fit <- test_perm_from_the_draws
        ## (only the draws the LOO uses are kept, so the rest of the trace is freed before the run: 6 iterations per chain, or 20 for
        ##  the label-constraint count below)
        iterations_used_of_the_fit <- round(seq(1, dim(trace_main)[1], length.out = if ((if (exists("inputs") && !is.null(inputs[["APMS_COUNT_LABEL_CONSTRAINT_VIOLATIONS"]])) inputs[["APMS_COUNT_LABEL_CONSTRAINT_VIOLATIONS"]] else ("0")) == "1") 20 else as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_MARGINAL_LOO_ITERATIONS_PER_CHAIN"]])) inputs[["APMS_MARGINAL_LOO_ITERATIONS_PER_CHAIN"]] else ("6")))))
        trace_main <- trace_main[iterations_used_of_the_fit, , , drop = FALSE]
        rm(draws_of_the_fit)
        gc()
        n_burnin <- 100   ## (the fewest the burn-in schedule takes with clip_iter = 70: clip_iter at most 0.8 n_burnin)
        n_adapt <- 90
        iter_tag <- paste0(iter_tag, "_marginal_LOO_run_", Sys.getpid())   ## (the 2-iteration run's own outputs, in what_the_marginal_LOO_runs_leave, one set per run when several run at once)
}
if ((marginal_loo_fit_path == "") && (test_order_given != "")) test_perm_override_of_this_fit <- as.integer(strsplit(test_order_given, ",")[[1]])
## (APMS_TEST_ORDER_OF_THE_DGM: a simulation-study fit in the test order of the real fit its DGM was drawn from, every seed the same
##  order, instead of the order its own short pre-burnin estimates; its outputs stay in the sim study's folder)
test_order_of_the_DGM <- (if (exists("inputs") && !is.null(inputs[["APMS_TEST_ORDER_OF_THE_DGM"]])) inputs[["APMS_TEST_ORDER_OF_THE_DGM"]] else (""))
if ((marginal_loo_fit_path == "") && (test_order_given == "") && (simulated_dataset_path != "") && (test_order_of_the_DGM != "")) {
        test_perm_override_of_this_fit <- as.integer(strsplit(test_order_of_the_DGM, ",")[[1]])
        cat("test order: that of the DGM's real fit,", test_order_of_the_DGM, "\n")
}
## (a continued piece of a fit in pieces: the test order of the first piece, and the fewest burn-in iterations, since its burn-in is
##  not used; see the fit in pieces above the sample() call)
##  (BAYESMVP_SAVE_THE_STATE_OF_THE_SAMPLER_TO and BAYESMVP_CONTINUE_FROM_THE_STATE_OF_THE_SAMPLER_IN are read by BayesMVP's own
##   sampling call, R/zz_sampling_call_of_a_fit_in_pieces.R: the state is everything the sampling call was given, eps, tau, the
##   metric and the model's arguments, and the LAST position of each chain)
file_of_the_state_to_continue_from <- (if (exists("inputs") && !is.null(inputs[["BAYESMVP_CONTINUE_FROM_THE_STATE_OF_THE_SAMPLER_IN"]])) inputs[["BAYESMVP_CONTINUE_FROM_THE_STATE_OF_THE_SAMPLER_IN"]] else (""))
if (file_of_the_state_to_continue_from != "") {
        if (marginal_loo_fit_path != "") stop("a marginal LOO run is not a continued piece")
        test_perm_override_of_this_fit <- as.integer(readRDS(file_of_the_state_to_continue_from)$test_perm)
        if (length(test_perm_override_of_this_fit) == 0) stop("the saved state holds no test order")
        n_burnin <- 100   ## (the fewest the burn-in schedule takes with clip_iter = 70, as for the marginal LOO run above)
        n_adapt <- 90
}
model_args_list <- fn_build_CLC_MVOP_model_args_from_stan_data( stan_data = stan_data,
                                                                num_chunks = NULL,
                                                                vect_type = vect_type_use,
                                                                Phi_type = "Phi",
                                                                inv_Phi_type = "inv_Phi",
                                                                nuisance_transformation = "Phi")
##
init_lists_per_chain <- fn_build_CLC_MVOP_inits( stan_data = stan_data,
                                                 n_chains_burnin = n_chains_burnin,
                                                 seed_value = seed_value)
##
## ---- the starting values of the parameters only the CLC model has (the PS7 LC-MVOP runner has none of them): the posterior
##      means of the best fit of the 16 (pooled cut-points, modern definition, clinical Se/Sp priors x 2, default Pr(autism) prior,
##      every prevalence covariate), the same in every chain: mu_logit_A, mu_logit_B, log_OR, sigma_logit_A, sigma_logit_B, the
##      population deviations z_logit_A and z_logit_B, the prevalence covariate effects and (below) the pooled cut-points' kappa
##      and phi. A fit with fewer prevalence covariates starts each of its own at the best fit's value, and its mu_logit_A and
##      mu_logit_B take in the effects of the ones it leaves out at their means (mu + the sum of beta_j mean(x_j) over them)
name_of_the_best_fit_for_the_starts <- paste0("CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains32_",
                                              "no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_SDx2_PrBnotA_PrAgivenB_",
                                              "Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern.rds")
file_of_the_best_fit_for_the_starts <- file.path(output_dir, name_of_the_best_fit_for_the_starts)
if (!file.exists(file_of_the_best_fit_for_the_starts)) file_of_the_best_fit_for_the_starts <- file.path(script_dir_use, "real_APMS_CLC_MVOP_fits", name_of_the_best_fit_for_the_starts)
best_fit_for_the_starts <- readRDS(file = file_of_the_best_fit_for_the_starts)
starts_from_the_best_fit <- (marginal_loo_fit_path == "") && (prior_only == 0)   ## (a marginal-LOO run samples nothing it uses, and a prior-only fit runs on its first 100 rows, whose covariate columns are centred on those rows, not the best fit's: both keep the starts of fn_build_CLC_MVOP_inits)
summary_of_the_best_fit <- rbind(best_fit_for_the_starts$summary_main, best_fit_for_the_starts$summary_transformed)
posterior_means_of_the_best_fit <- round(x = summary_of_the_best_fit$mean, digits = 1)   ## (round numbers near the posterior means: one decimal)
names(posterior_means_of_the_best_fit) <- summary_of_the_best_fit$parameter
n_prevalence_covariates_of_the_best_fit <- best_fit_for_the_starts$stan_data$n_prevalence_covariates
prevalence_covariates_kept <- if (prevalence_covariates >= 1) keep_prevalence else seq_len(length.out = stan_data$n_prevalence_covariates)
if (starts_from_the_best_fit && (length(prevalence_covariates_kept) + pop1_own_intercept != stan_data$n_prevalence_covariates)) stop("the prevalence covariates of this fit are not columns of the best fit's")
if (starts_from_the_best_fit && (best_fit_for_the_starts$stan_data$n_pops != stan_data$n_pops)) stop("the populations of this fit are not those of the best fit")
prevalence_covariates_left_out <- setdiff(seq_len(length.out = n_prevalence_covariates_of_the_best_fit), prevalence_covariates_kept)
mean_of_each_prevalence_covariate <- colMeans(x = best_fit_for_the_starts$stan_data$X_prevalence)
beta_prevalence_A_of_the_best_fit <- unname(posterior_means_of_the_best_fit[paste0("beta_prevalence_A[", seq_len(length.out = n_prevalence_covariates_of_the_best_fit), "]")])
beta_prevalence_B_of_the_best_fit <- unname(posterior_means_of_the_best_fit[paste0("beta_prevalence_B[", seq_len(length.out = n_prevalence_covariates_of_the_best_fit), "]")])
if (starts_from_the_best_fit) for (chain_index in seq_along(init_lists_per_chain)) {
        init_lists_per_chain[[chain_index]]$mu_logit_A <- round(x = unname(posterior_means_of_the_best_fit["mu_logit_A"]) + sum(beta_prevalence_A_of_the_best_fit[prevalence_covariates_left_out] * mean_of_each_prevalence_covariate[prevalence_covariates_left_out]), digits = 1)
        init_lists_per_chain[[chain_index]]$mu_logit_B <- round(x = unname(posterior_means_of_the_best_fit["mu_logit_B"]) + sum(beta_prevalence_B_of_the_best_fit[prevalence_covariates_left_out] * mean_of_each_prevalence_covariate[prevalence_covariates_left_out]), digits = 1)
        init_lists_per_chain[[chain_index]]$log_OR <- unname(posterior_means_of_the_best_fit["log_OR"])
        init_lists_per_chain[[chain_index]]$sigma_logit_A <- unname(posterior_means_of_the_best_fit["sigma_logit_A"])
        init_lists_per_chain[[chain_index]]$sigma_logit_B <- unname(posterior_means_of_the_best_fit["sigma_logit_B"])
        init_lists_per_chain[[chain_index]]$z_logit_A <- unname(posterior_means_of_the_best_fit[paste0("z_logit_A[", seq_len(length.out = stan_data$n_pops), "]")])
        init_lists_per_chain[[chain_index]]$z_logit_B <- unname(posterior_means_of_the_best_fit[paste0("z_logit_B[", seq_len(length.out = stan_data$n_pops), "]")])
        init_lists_per_chain[[chain_index]]$beta_prevalence_A <- beta_prevalence_A_of_the_best_fit[prevalence_covariates_kept]
        init_lists_per_chain[[chain_index]]$beta_prevalence_B <- beta_prevalence_B_of_the_best_fit[prevalence_covariates_kept]
        ## (group 1's own baseline, APMS_POP1_OWN_INTERCEPT = 1: its covariate starts at 0)
        if (pop1_own_intercept == 1) {
                init_lists_per_chain[[chain_index]]$beta_prevalence_A <- c(init_lists_per_chain[[chain_index]]$beta_prevalence_A, 0)
                init_lists_per_chain[[chain_index]]$beta_prevalence_B <- c(init_lists_per_chain[[chain_index]]$beta_prevalence_B, 0)
        }
}
##
## ---- the coefficients (beta_vec) of the four classes: the posterior means of the same best fit, rounded to one decimal, the same
##      in every chain. Its 49 accuracy covariates are every one there is: a fit with fewer starts each of its own at the best
##      fit's value, and each intercept takes in the effects of the ones it leaves out at their means. The cut-points start at the
##      same best fit's posterior means too (below, with the pooled cut-points): only the intercept minus the class's cut-point is
##      identified, so the two come from the same fit. Under the label constraint, the intercept slot of the class with only a
##      reference test's condition (c1) holds u0, its intercept being (m_c0 - rem_c1 + exp(u0)) / x0 (CLC_MVOP_cpp_skeleton.stan,
##      the label constraint), so u0 = log((lp_c1 - C_c1[cut]) - (lp_c0 - C_c0[cut])) at the baseline case, with the best fit's
##      posterior mean cut-points at the reference test's cut-off
unrounded_posterior_means_of_the_best_fit <- summary_of_the_best_fit$mean
names(unrounded_posterior_means_of_the_best_fit) <- summary_of_the_best_fit$parameter
n_accuracy_covariates_of_the_best_fit <- best_fit_for_the_starts$stan_data$n_covariates_max
accuracy_covariates_kept <- if (accuracy_covariates >= 1) keep_accuracy else seq_len(length.out = stan_data$n_covariates_max)
## (the people of this fit among the best fit's: the dataset's rows when a dataset is given, APMS_SIMULATED_DATASET, else all of them)
people_of_this_fit_in_the_best_fit <- if (simulated_dataset_path != "") drawn_rows else seq_len(length.out = stan_data$N)
if (starts_from_the_best_fit && !identical(unname(stan_data$X[1, , , , drop = FALSE]), unname(best_fit_for_the_starts$stan_data$X[1, , people_of_this_fit_in_the_best_fit, accuracy_covariates_kept, drop = FALSE]))) stop("the accuracy covariates of this fit are not columns of the best fit's")
X_prevalence_of_the_best_fit_columns <- as.matrix(stan_data$X_prevalence)[, seq_along(prevalence_covariates_kept), drop = FALSE]   ## (without group 1's own baseline, APMS_POP1_OWN_INTERCEPT = 1, which the best fit has not)
if (starts_from_the_best_fit && !identical(unname(X_prevalence_of_the_best_fit_columns), unname(as.matrix(best_fit_for_the_starts$stan_data$X_prevalence)[people_of_this_fit_in_the_best_fit, prevalence_covariates_kept, drop = FALSE]))) stop("the prevalence covariates of this fit are not columns of the best fit's")
accuracy_covariates_left_out <- setdiff(seq_len(length.out = n_accuracy_covariates_of_the_best_fit), accuracy_covariates_kept)
class_D_of_the_starts <- matrix(data = c(0L, 1L, 0L, 1L, 0L, 0L, 1L, 1L), nrow = 4L, ncol = 2L)
beta_of_the_starts <- array(data = 0.0, dim = c(4L, stan_data$n_tests, length(accuracy_covariates_kept)))
for (class_index in 1:4) {
        for (test_index in seq_len(length.out = stan_data$n_tests)) {
                beta_of_the_best_fit <- unname(unrounded_posterior_means_of_the_best_fit[paste0("beta[", class_index, ",", test_index, ",", seq_len(length.out = n_accuracy_covariates_of_the_best_fit), "]")])
                mean_of_each_accuracy_covariate <- colMeans(x = best_fit_for_the_starts$stan_data$X[class_index, test_index, , ])
                beta_of_the_starts[class_index, test_index, ] <- beta_of_the_best_fit[accuracy_covariates_kept]
                beta_of_the_starts[class_index, test_index, 1] <- beta_of_the_best_fit[1] + sum(beta_of_the_best_fit[accuracy_covariates_left_out] * mean_of_each_accuracy_covariate[accuracy_covariates_left_out])
        }
}
if (starts_from_the_best_fit && (binary_references > 0)) {
        ## Shift starting intercept beta_0 of binary references by -C_at_cutoff from the ordinal best fit
        best_fit_n_thr <- as.integer(readRDS(file = file_of_the_best_fit_for_the_starts)$stan_data$n_thr_per_ord_test)
        best_fit_first_thr <- cumsum(x = c(0L, head(x = best_fit_n_thr, n = -1L))) + 1L
        for (d in 1:2) {
                ref_t <- stan_data$reference_test[d]
                thr_k <- best_fit_first_thr[ref_t] + reference_cutoff_categories[d] - 2L
                for (cc in 1:4) {
                        C_cc_k <- unname(unrounded_posterior_means_of_the_best_fit[paste0("C_vec[", cc, ",", thr_k, "]")])
                        beta_of_the_starts[cc, ref_t, 1L] <- beta_of_the_starts[cc, ref_t, 1L] - C_cc_k
                }
        }
}
beta_of_the_starts <- round(x = beta_of_the_starts, digits = 1)
if (starts_from_the_best_fit && any(is.na(beta_of_the_starts))) stop("the best fit has no posterior mean for some coefficients of this fit")
beta_vec_of_the_starts <- numeric(length = 0L)
for (class_index in 1:4) {
        for (test_index in seq_len(length.out = stan_data$n_tests)) {
                beta_vec_of_the_starts <- c(beta_vec_of_the_starts, beta_of_the_starts[class_index, test_index, seq_len(length.out = stan_data$n_covs_per_outcome[class_index, test_index])])
        }
}
if (starts_from_the_best_fit && (stan_data$use_label_constraint == 1)) {
        first_slot_of_each <- cumsum(x = c(0L, head(x = as.vector(x = t(x = stan_data$n_covs_per_outcome)), n = -1L))) + 1L
        first_threshold_of_each_ordinal_test <- cumsum(x = c(0L, head(x = as.integer(stan_data$n_thr_per_ord_test), n = -1L))) + 1L
        if (starts_from_the_best_fit && (stan_data$n_binary_tests != 0) && (binary_references == 0)) stop("the cut-point of a reference test at its cut-off is found only with every test ordinal")
        for (d in 1:2) {
                reference_test_of_d <- stan_data$reference_test[d]
                if (stan_data$is_perfect_ref[reference_test_of_d] == 0) {
                        c1 <- which((class_D_of_the_starts[, d] == 1L) & (class_D_of_the_starts[, 3L - d] == 0L))
                        c0 <- which((class_D_of_the_starts[, 1] == 0L) & (class_D_of_the_starts[, 2] == 0L))
                        if (binary_references > 0) {
                                C_of_c1_at_the_cut_off <- 0.0
                                C_of_c0_at_the_cut_off <- 0.0
                        } else {
                                threshold_at_the_cut_off <- first_threshold_of_each_ordinal_test[reference_test_of_d] + stan_data$cutoff_category[reference_test_of_d] - 2L
                                C_of_c1_at_the_cut_off <- unname(unrounded_posterior_means_of_the_best_fit[paste0("C_vec[", c1, ",", threshold_at_the_cut_off, "]")])
                                C_of_c0_at_the_cut_off <- unname(unrounded_posterior_means_of_the_best_fit[paste0("C_vec[", c0, ",", threshold_at_the_cut_off, "]")])
                        }
                        linear_predictor_of_c1 <- sum(stan_data$baseline_case[c1, reference_test_of_d, ] * beta_of_the_starts[c1, reference_test_of_d, ]) - C_of_c1_at_the_cut_off
                        linear_predictor_of_c0 <- sum(stan_data$baseline_case[c0, reference_test_of_d, ] * beta_of_the_starts[c0, reference_test_of_d, ]) - C_of_c0_at_the_cut_off
                        if (starts_from_the_best_fit && (is.na(linear_predictor_of_c1 - linear_predictor_of_c0) || (linear_predictor_of_c1 <= linear_predictor_of_c0))) stop("the best fit's rounded coefficients and cut-points break the label constraint on reference test ", reference_test_of_d)
                        slot_of_u0 <- first_slot_of_each[(c1 - 1L) * stan_data$n_tests + reference_test_of_d]
                        beta_vec_of_the_starts[slot_of_u0] <- log(x = linear_predictor_of_c1 - linear_predictor_of_c0)
                        cat("label constraint on test", reference_test_of_d, ": u0 starts at", round(beta_vec_of_the_starts[slot_of_u0], 3), "(the best fit's posterior mean of its u0:",
                            round(unname(unrounded_posterior_means_of_the_best_fit[paste0("beta_vec[", (c1 - 1L) * stan_data$n_tests * n_accuracy_covariates_of_the_best_fit + (reference_test_of_d - 1L) * n_accuracy_covariates_of_the_best_fit + 1L, "]")]), 3), ")\n")
                }
        }
}
if (starts_from_the_best_fit) for (chain_index in seq_along(init_lists_per_chain)) init_lists_per_chain[[chain_index]]$beta_vec <- beta_vec_of_the_starts
cat("starting values of the CLC-only parameters: the posterior means of", basename(file_of_the_best_fit_for_the_starts), "; mu_logit_A",
    round(init_lists_per_chain[[1]]$mu_logit_A, 3), "mu_logit_B", round(init_lists_per_chain[[1]]$mu_logit_B, 3), "log_OR", round(init_lists_per_chain[[1]]$log_OR, 3), "\n")
##
## ---- the within-class correlations: the posterior mean correlation matrix of each class of the same best fit (Omega_orig[class, i, j],
##      the original test order), by the inverse of the model's own bounded LDL transform
##      (BayesMVP:::fn_bounded_LDL_raw_vector_from_correlation_matrix, the one sample() re-lays the starts into the fitted order with),
##      in place of 0.001 for every correlation. With the correlations pooled (APMS_POOL_CORR = 1) each class's departure starts at its
##      own posterior mean matrix, the shared matrix at the mean of the four, and lambda_class at the Beta prior's mean, so each
##      class's matrix starts near its posterior mean. A class with every correlation known (conditional independence) has none to start
if (starts_from_the_best_fit && (binary_references == 0) && (perfect_references == 0)) {
        fn_free_raw_vector_of_a_correlation_matrix <- function(Omega, class_index, lb_corr, ub_corr) {
                known <- stan_data$known_values_indicator_list[class_index, , ]
                full_raw <- BayesMVP:::fn_bounded_LDL_raw_vector_from_correlation_matrix( Omega = Omega,
                                                                                         lb_corr = lb_corr,
                                                                                         ub_corr = ub_corr,
                                                                                         known_values_indicator = known,
                                                                                         known_values = stan_data$known_values_list[class_index, , ])
                free_raw <- numeric(0)
                pair_position <- 0L
                for (row_index in 2:stan_data$n_tests) for (col_index in seq_len(length.out = row_index - 1L)) {
                        pair_position <- pair_position + 1L
                        if (known[row_index, col_index] == 0) free_raw <- c(free_raw, full_raw[pair_position])
                }
                return(free_raw)
        }
        Omega_of_each_class_of_the_best_fit <- lapply(1:4, function(class_index) {
                Omega <- matrix(data = NA_real_, nrow = stan_data$n_tests, ncol = stan_data$n_tests)
                for (i in seq_len(length.out = stan_data$n_tests)) for (j in seq_len(length.out = stan_data$n_tests)) Omega[i, j] <- unname(unrounded_posterior_means_of_the_best_fit[paste0("Omega_orig[", class_index, ",", i, ",", j, "]")])
                return(Omega)
        })
        if (any(is.na(unlist(Omega_of_each_class_of_the_best_fit)))) stop("the best fit has no posterior mean correlation matrix for some class")
        Omega_raw_of_the_starts <- numeric(0)
        for (class_index in 1:4) {
                Omega_raw_of_the_starts <- c(Omega_raw_of_the_starts,
                                             fn_free_raw_vector_of_a_correlation_matrix(Omega = Omega_of_each_class_of_the_best_fit[[class_index]], class_index = class_index,
                                                                                        lb_corr = stan_data$lb_corr[class_index, , ], ub_corr = stan_data$ub_corr[class_index, , ]))
        }
        if (length(Omega_raw_of_the_starts) != length(init_lists_per_chain[[1]]$Omega_unconstrained_vec)) stop("the best fit's correlations are not this fit's free correlations")
        if (any(!is.finite(Omega_raw_of_the_starts))) stop("the best fit's posterior mean correlations fall outside this fit's correlation bounds")
        for (chain_index in seq_along(init_lists_per_chain)) init_lists_per_chain[[chain_index]]$Omega_unconstrained_vec <- Omega_raw_of_the_starts
        if (pool_correlations == 1) {
                Omega_shared_of_the_starts <- Reduce(f = `+`, x = Omega_of_each_class_of_the_best_fit) / 4.0
                ## (the shared matrix's bounds are those of the model, CLC_MVOP_cpp_skeleton.stan transformed data: the intersection of
                ##  every class's bounds, the highest lower bound and the lowest upper bound over the classes; (-1, 1) when all are free)
                Omega_global_raw_of_the_starts <- fn_free_raw_vector_of_a_correlation_matrix(Omega = Omega_shared_of_the_starts, class_index = 1L,
                                                                                             lb_corr = apply(stan_data$lb_corr, c(2, 3), max),
                                                                                             ub_corr = apply(stan_data$ub_corr, c(2, 3), min))
                if ((length(Omega_global_raw_of_the_starts) != length(init_lists_per_chain[[1]]$Omega_global_unconstrained_vec)) || any(!is.finite(Omega_global_raw_of_the_starts))) stop("no starting values for the shared correlation matrix")
                lambda_of_the_starts <- stan_data$prior_lambda_shape_a / (stan_data$prior_lambda_shape_a + stan_data$prior_lambda_shape_b)
                for (chain_index in seq_along(init_lists_per_chain)) {
                        init_lists_per_chain[[chain_index]]$Omega_global_unconstrained_vec <- Omega_global_raw_of_the_starts
                        init_lists_per_chain[[chain_index]]$lambda_class <- rep(x = lambda_of_the_starts, times = 4L)
                }
                cat("the shared correlation matrix starts at the mean of the best fit's four posterior mean matrices; lambda_class at", round(lambda_of_the_starts, 3), "\n")
        }
        cat("the within-class correlations start at the best fit's posterior mean correlation matrices (", length(Omega_raw_of_the_starts), "free values )\n")
}
##
## ---- the Pinkney partially-centered and logit Pr(B | A) parameters of CLC_MVOP_cpp_skeleton.stan, from the same
##      starting values (w = 1 / (1 + n_g p (1 - p) sigma^2), p = inv_logit(mu), at the starting mu and sigma):
##
## ---- APMS_INITS_FROM_THE_DGM (a calibrated DGM .rds of the simulation study, with dgm_list$beta_list and $cutpoints_list, the model's
##      own covariates): every chain starts with the DGM's betas and cutpoints, inside the label constraint by the
##      DGM's own margins, in the original test order (sample() re-lays them into the fitted order)
file_of_the_DGM_of_the_inits <- (if (exists("inputs") && !is.null(inputs[["APMS_INITS_FROM_THE_DGM"]])) inputs[["APMS_INITS_FROM_THE_DGM"]] else (""))
if (file_of_the_DGM_of_the_inits != "") {
        dgm_of_the_inits <- readRDS(file = file_of_the_DGM_of_the_inits)$dgm_list
        for (chain_index in seq_along(init_lists_per_chain)) {
                beta_of_the_DGM <- numeric(0)
                C_unc_of_the_DGM <- list()
                for (class_index in 1:4) {
                        C_unc_of_the_class <- numeric(0)
                        for (test_index in seq_len(stan_data$n_tests)) {
                                beta_of_the_DGM <- c(beta_of_the_DGM, dgm_of_the_inits$beta_list[[class_index]][[test_index]])
                                C_of_the_test <- dgm_of_the_inits$cutpoints_list[[class_index]][[test_index]]
                                C_raw_of_the_test <- c(C_of_the_test[1], log(diff(C_of_the_test)))
                                C_unc_of_the_class <- c(C_unc_of_the_class, fn_cutpoint_raw_to_unc(c_raw_val = C_raw_of_the_test, c_raw_lower = stan_data$C_raw_lower, c_raw_upper = stan_data$C_raw_upper))
                        }
                        C_unc_of_the_DGM[[class_index]] <- C_unc_of_the_class
                }
                if (length(beta_of_the_DGM) != length(init_lists_per_chain[[chain_index]]$beta_vec)) stop("the DGM's betas are not the model's covariates")
                init_lists_per_chain[[chain_index]]$beta_vec <- beta_of_the_DGM
                init_lists_per_chain[[chain_index]]$C_unc_vec <- C_unc_of_the_DGM
        }
        cat("starting values: the betas and cutpoints of the DGM", file_of_the_DGM_of_the_inits, "\n")
}
if (perfect_references > 0) for (chain_index in seq_along(init_lists_per_chain)) {
        init_lists_per_chain[[chain_index]]$mu_logit_A <- mu_logit_A_and_B_of_the_set_for_the_inits[1]   ## (no jitter)
        init_lists_per_chain[[chain_index]]$mu_logit_B <- mu_logit_A_and_B_of_the_set_for_the_inits[2]
}
n_of_each_pop <- tabulate(stan_data$pop, nbins = stan_data$n_pops)
skeleton_of_the_BayesMVP_loaded <- readLines(file.path(find.package("BayesMVP"), "stan_models", "CLC_MVOP_cpp_skeleton.stan"))
skeleton_with_every_parameter_unconstrained <- any(grepl(pattern = "real sigma_logit_A_raw;", x = skeleton_of_the_BayesMVP_loaded, fixed = TRUE))
cat("the CLC skeleton of the BayesMVP loaded:", if (skeleton_with_every_parameter_unconstrained) "every parameter unconstrained" else "the earlier one, four parameters bounded", "\n")
for (chain_index in seq_along(init_lists_per_chain)) {
        il <- init_lists_per_chain[[chain_index]]
        w_A <- 1.0 / (1.0 + n_of_each_pop * plogis(il$mu_logit_A) * (1.0 - plogis(il$mu_logit_A)) * il$sigma_logit_A^2)
        w_B <- 1.0 / (1.0 + n_of_each_pop * plogis(il$mu_logit_B) * (1.0 - plogis(il$mu_logit_B)) * il$sigma_logit_B^2)
        il$z_logit_A_pcp <- il$mu_logit_A * (1 - w_A) + (il$sigma_logit_A - w_A * (il$sigma_logit_A - 1)) * il$z_logit_A
        il$z_logit_B_pcp <- il$mu_logit_B * (1 - w_B) + (il$sigma_logit_B - w_B * (il$sigma_logit_B - 1)) * il$z_logit_B
        if ((stan_data$use_pop_prev_prior == 3) && (il$log_OR <= 0)) il$log_OR <- abs(il$log_OR) + 0.05   ## log_OR >= 0 under use_pop_prev_prior = 3: start strictly inside the bound
        ## (the skeleton's parameters are all unconstrained, the C++ does every constraint (CLC_MVOP_cpp_skeleton.stan's TP block): the
        ##  raw starting values by the inverse of the C++'s transforms; lambda_class inv_logit, sigma exp, mu_logit_B_given_A
        ##  mu_logit_B + exp under use_pop_prev_prior = 3, else itself. A BayesMVP built before that has the earlier skeleton, with
        ##  those four bounded in its parameters block: their starting values on their own scale)
        if (skeleton_with_every_parameter_unconstrained) {
                il$lambda_class_raw <- atanh(2.0 * il$lambda_class - 1.0)   ## (lb_ub(y, 0, 1) = 0.5 (1 + tanh(y)) in the skeleton)
                il$sigma_logit_A_raw <- log(il$sigma_logit_A)
                il$sigma_logit_B_raw <- log(il$sigma_logit_B)
                il$mu_logit_B_given_A_raw <- if (stan_data$use_pop_prev_prior == 3) log(il$log_OR) else (il$mu_logit_B + il$log_OR)
                il$lambda_class <- NULL
                il$sigma_logit_A <- NULL
                il$sigma_logit_B <- NULL
        } else {
                il$mu_logit_B_given_A <- il$mu_logit_B + il$log_OR
        }
        il$z_logit_A <- NULL
        il$z_logit_B <- NULL
        il$log_OR <- NULL
        init_lists_per_chain[[chain_index]] <- il
}
## ---- the pooled cut-points (APMS_POOL_CUTPOINTS = 1, MetaOrdDTA popmed): the free values [y_kappa, y_phi] of every (test, status)
##      group start at kappa = exp(prior_kappa_mean) (the prior median), y_kappa = log(kappa - 1), with dirichlet_phi uniform, y_phi = 0
##      (the centred stick-breaking), the same in every test order; the classes' cut-points start where they do without the pooling
if (!is.null(stan_data$pool_cutpoints_across_classes) && (stan_data$pool_cutpoints_across_classes == 1)) {   ## (a fit made before the pooling option has none: not pooled)
        n_cat_of_each_ordinal_test <- as.integer(stan_data$n_thr_per_ord_test) + 1L
        kappa_and_phi_start <- unlist(lapply(n_cat_of_each_ordinal_test, function(n_cat) c(log(exp(prior_kappa_mean) - 1), rep(0, n_cat - 1))))
        ## (a fit with perfect references has only the AQ-20 and the BPD screen ordinal, so the best fit's pooled cut-points of four
        ##  ordinal tests are not its own: its pooled cut-points start at the prior median, as above)
        pooled_cutpoints_start_from_the_best_fit <- starts_from_the_best_fit && (stan_data$n_binary_tests == 0)
        if (pooled_cutpoints_start_from_the_best_fit) {
                ## (the posterior means of the best fit of the 16, as the other CLC-only parameters above. Its draws hold them in its own
                ##  fitted order: one block of n_cat values per ordinal test, fitted slot s holding original test test_perm[s]. Here they go
                ##  in the original order of the ordinal tests, as every other starting value; sample() puts them into the fitted order)
                kappa_and_phi_of_the_best_fit <- unname(posterior_means_of_the_best_fit[paste0("kappa_and_phi_of_the_pooled_cutpoints[", seq_along(kappa_and_phi_start), "]")])
                n_kappa_and_phi_of_the_best_fit <- sum(grepl(pattern = "kappa_and_phi_of_the_pooled_cutpoints[", x = names(posterior_means_of_the_best_fit), fixed = TRUE))
                if (any(is.na(kappa_and_phi_of_the_best_fit)) || (n_kappa_and_phi_of_the_best_fit != length(kappa_and_phi_start)) || (stan_data$n_binary_tests != 0)) stop("the pooled cut-points of this fit are not those of the best fit (other ordinal tests, or binary tests among them): no starting values for its kappa and phi")
                test_perm_of_the_best_fit <- as.integer(best_fit_for_the_starts$test_perm)
                n_cat_of_each_fitted_block <- n_cat_of_each_ordinal_test[test_perm_of_the_best_fit]
                end_of_each_fitted_block <- cumsum(n_cat_of_each_fitted_block)
                start_of_each_fitted_block <- end_of_each_fitted_block - n_cat_of_each_fitted_block + 1L
                fitted_block_of_each_original_test <- match(seq_along(n_cat_of_each_ordinal_test), test_perm_of_the_best_fit)
                kappa_and_phi_start <- unlist(lapply(fitted_block_of_each_original_test, function(k) kappa_and_phi_of_the_best_fit[start_of_each_fitted_block[k]:end_of_each_fitted_block[k]]))
                ## (C_unc_vec is the Pinkney free value z of each class's cut-points when pooled. The best fit pools them too: its posterior
                ##  means, rounded to one decimal, are the starts, with no transform. Its summary holds them in the original test order
                ##  already (C_unc_vec is re-indexed by create_summary_and_traces), and sample() puts them into the fitted order)
                C_unc_vec_of_the_best_fit <- lapply(1:4, function(c) unname(posterior_means_of_the_best_fit[paste0("C_unc_vec[", c, ",", seq_len(length.out = sum(as.integer(stan_data$n_thr_per_ord_test))), "]")]))
                if (any(is.na(unlist(C_unc_vec_of_the_best_fit)))) stop("the best fit has no posterior mean for some cut-points of this fit")
        }
        ## (in a marginal-LOO run: C_unc_vec is the Pinkney free value z of each class's cut-points when pooled: the box gives
        ##  C_raw = lb + width inv_logit(2 u), the Pinkney step at w near 0 gives C_raw = lb + width inv_logit(logit_start + z), so
        ##  z = 2 u - logit_start starts each class's cut-points where the unpooled start puts them)
        logit_start_of_the_pooled_cutpoints <- qlogis(min(max((-2.0 - stan_data$C_raw_lower) / (stan_data$C_raw_upper - stan_data$C_raw_lower), 0.001), 0.999))
        for (chain_index in seq_along(init_lists_per_chain)) {
                init_lists_per_chain[[chain_index]]$kappa_and_phi_of_the_pooled_cutpoints <- kappa_and_phi_start
                C_unc_start <- init_lists_per_chain[[chain_index]]$C_unc_vec
                if (pooled_cutpoints_start_from_the_best_fit) {
                        init_lists_per_chain[[chain_index]]$C_unc_vec <- C_unc_vec_of_the_best_fit
                } else if (is.list(C_unc_start)) {
                        init_lists_per_chain[[chain_index]]$C_unc_vec <- lapply(C_unc_start, function(u) 2.0 * u - logit_start_of_the_pooled_cutpoints)
                } else {
                        init_lists_per_chain[[chain_index]]$C_unc_vec <- 2.0 * C_unc_start - logit_start_of_the_pooled_cutpoints
                }
        }
} else if (starts_from_the_best_fit) {
        ## (the best fit pools the cut-points, so its C_unc_vec are the Pinkney z, not a fit without the pooling's. Its posterior mean
        ##  cut-points themselves, C_vec[class, threshold] (original test order, as at the label constraint above), are every fit's:
        ##  a fit without the pooling starts each class's cut-points there, by the inverse of its own box transform, test by test, as
        ##  APMS_INITS_FROM_THE_DGM does; so its coefficients and cut-points start from the same fit, the two being identified only
        ##  together. A fit with binary tests among them keeps the cut-point starts of fn_build_CLC_MVOP_inits)
        if ((stan_data$n_binary_tests == 0) && (file_of_the_DGM_of_the_inits == "")) {
                n_thr_of_each_ordinal_test <- as.integer(stan_data$n_thr_per_ord_test)
                first_thr_of_each_ordinal_test <- cumsum(x = c(0L, head(x = n_thr_of_each_ordinal_test, n = -1L))) + 1L
                C_unc_vec_from_the_best_fit <- list()
                for (class_index in 1:4) {
                        C_unc_of_the_class <- numeric(0)
                        for (test_index in seq_along(n_thr_of_each_ordinal_test)) {
                                thresholds_of_the_test <- first_thr_of_each_ordinal_test[test_index] + seq_len(length.out = n_thr_of_each_ordinal_test[test_index]) - 1L
                                C_of_the_test <- unname(unrounded_posterior_means_of_the_best_fit[paste0("C_vec[", class_index, ",", thresholds_of_the_test, "]")])
                                if (any(is.na(C_of_the_test)) || any(diff(C_of_the_test) <= 0)) stop("the best fit has no increasing posterior mean cut-points for class ", class_index, ", test ", test_index)
                                C_raw_of_the_test <- c(C_of_the_test[1], log(diff(C_of_the_test)))
                                C_unc_of_the_class <- c(C_unc_of_the_class, fn_cutpoint_raw_to_unc(c_raw_val = C_raw_of_the_test, c_raw_lower = stan_data$C_raw_lower, c_raw_upper = stan_data$C_raw_upper))
                        }
                        C_unc_vec_from_the_best_fit[[class_index]] <- C_unc_of_the_class
                }
                if (length(unlist(C_unc_vec_from_the_best_fit)) != length(unlist(init_lists_per_chain[[1]]$C_unc_vec))) stop("the best fit's cut-points are not this fit's cut-points")
                if (any(!is.finite(unlist(C_unc_vec_from_the_best_fit)))) stop("the best fit's posterior mean cut-points fall outside this fit's cut-point bounds")
                for (chain_index in seq_along(init_lists_per_chain)) init_lists_per_chain[[chain_index]]$C_unc_vec <- if (is.list(init_lists_per_chain[[chain_index]]$C_unc_vec)) C_unc_vec_from_the_best_fit else unlist(C_unc_vec_from_the_best_fit)
                cat("the cut-points start at the best fit's posterior mean cut-points (C_vec), by the inverse of this fit's own transform\n")
        } else {
                cat("the cut-points start at the values of fn_build_CLC_MVOP_inits (the best fit pools its cut-points)\n")
        }
}
##
run_tag <- paste0(sprintf(fmt = "CLC_MVOP_%s_%s_lbl%d_real_APMS_N%d", config_name, corr_mode, use_label_constraint, stan_data$N), iter_tag)
## (the longest file name a fit writes is run_tag + "_marginal_loo_progress.log"; over 255 characters, the short form of the prior on
##  B given not A, "_PrBnotA", as iter_tag already uses it with Pr(A) 2-10%)
## (the label constraint as the lower bound on the two reference tests is "lbl1LB"; the fits of the -inf wall before it are "lbl1")
run_tag <- sub(pattern = "_lbl1_", replacement = "_lbl1LB_", x = run_tag, fixed = TRUE)
## (APMS_SIM_RUN_TAG: the name of a simulation-study fit's files, given by the simulation's runner from its cell and seed: the name
##  from the settings alone is the same for the same seed in two cells, and with a cell's name added it can go over 255 characters)
if ((simulated_dataset_path != "") && ((if (exists("inputs") && !is.null(inputs[["APMS_SIM_RUN_TAG"]])) inputs[["APMS_SIM_RUN_TAG"]] else ("")) != "")) run_tag <- (if (exists("inputs") && !is.null(inputs[["APMS_SIM_RUN_TAG"]])) inputs[["APMS_SIM_RUN_TAG"]] else (""))
if (nchar(paste0(run_tag, "_marginal_loo_progress.log")) > 255) run_tag <- sub(pattern = "_prior_on_B_given_not_A", replacement = "_PrBnotA", x = run_tag, fixed = TRUE)
if (nchar(paste0(run_tag, "_marginal_loo_progress.log")) > 255) run_tag <- sub(pattern = "_Se_Sp_on_marginal", replacement = "_SeSpMarg", x = run_tag, fixed = TRUE)   ## (the second short form, "_SeSpMarg": no table script reads that part of the name)
if (nchar(paste0(run_tag, "_marginal_loo_progress.log")) > 255) run_tag <- sub(pattern = "_popmed4_C_kappa([0-9.]+)_SD([0-9.]+)", replacement = "_popmed4K\\1SD\\2", x = run_tag)   ## (third short form, then the fourth and fifth, each only when the name is still over 255)
if (nchar(paste0(run_tag, "_marginal_loo_progress.log")) > 255) run_tag <- sub(pattern = "_explicit_clinical_gaps", replacement = "_ClinGaps", x = run_tag, fixed = TRUE)
if (nchar(paste0(run_tag, "_marginal_loo_progress.log")) > 255) run_tag <- sub(pattern = "_marginal_priors_modern", replacement = "_MargPrMod", x = run_tag, fixed = TRUE)
if (nchar(paste0(run_tag, "_marginal_loo_progress.log")) > 255) run_tag <- sub(pattern = "_ADOSSe4and10_BPDsSe2and7", replacement = "_ADOS4and10_BPDs2and7", x = run_tag, fixed = TRUE)
if (nchar(paste0(run_tag, "_marginal_loo_progress.log")) > 255) run_tag <- sub(pattern = "_ADOSSe4and10_BPDsSe2and4", replacement = "_ADOS4and10_BPDs2and4", x = run_tag, fixed = TRUE)
if (nchar(paste0(run_tag, "_marginal_loo_progress.log")) > 255) run_tag <- sub(pattern = "_acc_step_4_ASPD_cells_consent", replacement = "_acc4_ASPDcells_consent", x = run_tag, fixed = TRUE)   ## (the sixth short form)
if (nchar(paste0(run_tag, "_marginal_loo_progress.log")) > 255) run_tag <- sub(pattern = "_acc4_ASPDcells_consent", replacement = "_a4ASPDc", x = run_tag, fixed = TRUE)   ## (the seventh short form)
if (nchar(paste0(run_tag, "_marginal_loo_progress.log")) > 255) run_tag <- sub(pattern = "_prev_IQ_qual_socio", replacement = "_pIQqs", x = run_tag, fixed = TRUE)   ## (the eighth short form: the prevalence covariates all but ethnicity and marital status; the fit and its LOO keep the name of the fit file)
if (nchar(paste0(run_tag, "_marginal_loo_progress.log")) > 255) stop(paste0("the output file name would be ", nchar(paste0(run_tag, "_marginal_loo_progress.log")), " characters, over the 255 a file name may have"))
##
cat( sprintf(fmt = "[%s] Starting %s | N=%d | n_std=%d | vect=%s | burnin=%dx%d | sampling=%dx%d | WCP threads and chunks: Paper 1's equations in sample()\n", format( x = Sys.time(),
                                                                                                                             format = "%H:%M:%SZ",
                                                                                                                             tz = "UTC"), run_tag, stan_data$N, stan_data$n_standardisation, vect_type_use, n_chains_burnin, n_burnin, n_chains_sampling, n_iter))
flush.console()
##
t_start <- proc.time()[["elapsed"]]
## the nuisance blocks, by name (APMS_NUISANCE_PARAMS, comma-separated, any order; unset = u_raw alone): u_raw, the latent u the C++
## holds chunk by chunk, and any other parameter block of the skeleton sampled with it by diffusion HMC, e.g. "u_raw,C_unc_vec"
## (unset: NULL, as every fit before it, so a library whose NicoStan takes no nuisance_params for a built-in model runs it unchanged)
nuisance_params_of_this_fit <- if ((if (exists("inputs") && !is.null(inputs[["APMS_NUISANCE_PARAMS"]])) inputs[["APMS_NUISANCE_PARAMS"]] else ("")) == "") NULL else strsplit(x = (if (exists("inputs") && !is.null(inputs[["APMS_NUISANCE_PARAMS"]])) inputs[["APMS_NUISANCE_PARAMS"]] else ("")), split = ",", fixed = TRUE)[[1]]
## (every named block but u_raw is kept in the trace, so the summary's Se, Sp and other generated quantities read each draw's own values)
nuisance_to_track_of_this_fit <- if (length(setdiff(nuisance_params_of_this_fit, "u_raw")) > 0) setdiff(nuisance_params_of_this_fit, "u_raw") else "none"
model_obj <- BayesMVP::MVP_model$new( Model_type = "CLC_MVOP",
                                      model_args_list = model_args_list,
                                      sample_nuisance = TRUE,
                                      nuisance_params = nuisance_params_of_this_fit)
## ---- APMS_LP_GRAD_CHECK_OF_THE_NUISANCE_BLOCKS=1: one log density and gradient at the first chain's starting values, with u_raw alone
##      as nuisance, with u_raw and C_unc_vec, and with u_raw, C_unc_vec and beta_vec; each value is matched by its BridgeStan name, and
##      the largest differences from u_raw alone are printed; then the run stops (no sampling)
if ((if (exists("inputs") && !is.null(inputs[["APMS_LP_GRAD_CHECK_OF_THE_NUISANCE_BLOCKS"]])) inputs[["APMS_LP_GRAD_CHECK_OF_THE_NUISANCE_BLOCKS"]] else ("0")) == "1") {
        sets_of_nuisance_blocks <- list(c("u_raw"), c("u_raw", "C_unc_vec"), c("u_raw", "C_unc_vec", "beta_vec"))
        ## (the chunk layout of u_raw, BayesMVP's, as sample() reads it)
        fn_nuisance_chunk_layout_positions <- BayesMVP:::fn_nuisance_chunk_layout_positions
        log_density_and_gradient_of_each_set <- list()
        for (set_index in seq_along(sets_of_nuisance_blocks)) {
                model_of_the_set <- BayesMVP::MVP_model$new( Model_type = "CLC_MVOP",
                                                             model_args_list = model_args_list,
                                                             sample_nuisance = TRUE,
                                                             nuisance_params = sets_of_nuisance_blocks[[set_index]])
                init_of_the_set <- model_of_the_set$init_object
                starting_values <- NicoStan:::R_fn_init_initial_values( Model_type = "CLC_MVOP",
                                                                        bs_model = init_of_the_set$bs_model,
                                                                        n_chains_burnin = 1,
                                                                        init_lists_per_chain = init_lists_per_chain[1],
                                                                        sample_nuisance = TRUE,
                                                                        n_nuisance = init_of_the_set$n_nuisance,
                                                                        n_params_main = init_of_the_set$n_params_main,
                                                                        chunk_layout_of_nuisance_vector_in_burnin = list(N = nrow(model_args_list$y),
                                                                                                                         n_tests = ncol(model_args_list$y),
                                                                                                                         n_chunks = init_of_the_set$Model_args_as_Rcpp_List$Model_args_ints[4],
                                                                                                                         vect_type = init_of_the_set$Model_args_as_Rcpp_List$Model_args_strings[1]),
                                                                        nuisance_blocks_held_by_NicoStan = NULL,
                                                                        Stan_data_list = NULL)
                out_of_the_set <- BayesMVP:::Rcpp_wrapper_fn_lp_grad( Model_type = "CLC_MVOP",
                                                                      force_autodiff = FALSE,
                                                                      force_PartialLog = FALSE,
                                                                      multi_attempts = FALSE,
                                                                      theta_main_vec = as.numeric(starting_values$theta_main_vectors_all_chains_input_from_R[, 1]),
                                                                      theta_us_vec = as.numeric(starting_values$theta_nuisance_vectors_all_chains_input_from_R[, 1]),
                                                                      y = model_args_list$y,
                                                                      grad_option = "all",
                                                                      Model_args_as_Rcpp_List = init_of_the_set$Model_args_as_Rcpp_List)
                n_values_of_u_raw <- init_of_the_set$n_values_of_the_first_nuisance_block
                n_params_of_the_set <- init_of_the_set$n_nuisance + init_of_the_set$n_params_main
                names_of_the_values <- init_of_the_set$bs_model$param_unc_names()
                gradient_after_u_raw <- out_of_the_set[1 + n_values_of_u_raw + seq_len(n_params_of_the_set - n_values_of_u_raw)]
                names(gradient_after_u_raw) <- names_of_the_values[-seq_len(n_values_of_u_raw)]
                log_density_and_gradient_of_each_set[[set_index]] <- list(log_density = out_of_the_set[1],
                                                                         gradient_of_u_raw = out_of_the_set[1 + seq_len(n_values_of_u_raw)],
                                                                         gradient_after_u_raw = gradient_after_u_raw)
                cat(sprintf(fmt = "nuisance blocks %s: %d nuisance values, %d main parameters, log density %.10f\n", paste(sets_of_nuisance_blocks[[set_index]], collapse = " + "), init_of_the_set$n_nuisance, init_of_the_set$n_params_main, out_of_the_set[1]))
        }
        reference <- log_density_and_gradient_of_each_set[[1]]
        for (set_index in 2:length(sets_of_nuisance_blocks)) {
                this_set <- log_density_and_gradient_of_each_set[[set_index]]
                cat(sprintf(fmt = "%s vs u_raw alone: log density difference %.3e | largest gradient difference: u_raw %.3e, every other value (matched by name) %.3e\n", paste(sets_of_nuisance_blocks[[set_index]], collapse = " + "), this_set$log_density - reference$log_density, max(abs(this_set$gradient_of_u_raw - reference$gradient_of_u_raw)), max(abs(this_set$gradient_after_u_raw[names(reference$gradient_after_u_raw)] - reference$gradient_after_u_raw))))
        }
        stop("the log density and gradient check of the nuisance blocks is done (printed above); no sampling in this run")
}
## ---- APMS_FD_GRADIENT_CHECK_OF_THE_PREVALENCE_PARAMETERS=1: BayesMVP's C++ gradient of the whole log density (likelihood, every prior,
##      the Jensen-adjusted population prior on Pr(A) and its Jacobian) against central finite differences of the same C++ log density, at
##      the first chain's starting values, for every prevalence parameter (mu, sigma, z, beta_prevalence of A and B, log_OR); the nuisance
##      values held fixed; then the run stops (no sampling)
if ((if (exists("inputs") && !is.null(inputs[["APMS_FD_GRADIENT_CHECK_OF_THE_PREVALENCE_PARAMETERS"]])) inputs[["APMS_FD_GRADIENT_CHECK_OF_THE_PREVALENCE_PARAMETERS"]] else ("0")) == "1") {
        init_of_the_check <- model_obj$init_object
        starting_values_of_the_check <- NicoStan:::R_fn_init_initial_values( Model_type = "CLC_MVOP",
                                                                             bs_model = init_of_the_check$bs_model,
                                                                             n_chains_burnin = 1,
                                                                             init_lists_per_chain = init_lists_per_chain[1],
                                                                             sample_nuisance = TRUE,
                                                                             n_nuisance = init_of_the_check$n_nuisance,
                                                                             n_params_main = init_of_the_check$n_params_main,
                                                                             chunk_layout_of_nuisance_vector_in_burnin = list(N = nrow(model_args_list$y),
                                                                                                                              n_tests = ncol(model_args_list$y),
                                                                                                                              n_chunks = init_of_the_check$Model_args_as_Rcpp_List$Model_args_ints[4],
                                                                                                                              vect_type = init_of_the_check$Model_args_as_Rcpp_List$Model_args_strings[1]),
                                                                             nuisance_blocks_held_by_NicoStan = NULL,
                                                                             Stan_data_list = NULL)
        theta_main_of_the_check <- as.numeric(starting_values_of_the_check$theta_main_vectors_all_chains_input_from_R[, 1])
        theta_us_of_the_check <- as.numeric(starting_values_of_the_check$theta_nuisance_vectors_all_chains_input_from_R[, 1])
        fn_lp_and_gradient <- function(theta_main, grad_option) {
                return(as.numeric(BayesMVP:::Rcpp_wrapper_fn_lp_grad( Model_type = "CLC_MVOP",
                                                                      force_autodiff = FALSE,
                                                                      force_PartialLog = FALSE,
                                                                      multi_attempts = FALSE,
                                                                      theta_main_vec = theta_main,
                                                                      theta_us_vec = theta_us_of_the_check,
                                                                      y = model_args_list$y,
                                                                      grad_option = grad_option,
                                                                      Model_args_as_Rcpp_List = init_of_the_check$Model_args_as_Rcpp_List)))
        }
        n_nuisance_of_the_check <- init_of_the_check$n_nuisance
        names_of_the_main <- init_of_the_check$bs_model$param_unc_names()[n_nuisance_of_the_check + seq_len(init_of_the_check$n_params_main)]
        at_the_start <- fn_lp_and_gradient(theta_main_of_the_check, "all")
        gradient_of_the_main <- at_the_start[1 + n_nuisance_of_the_check + seq_len(init_of_the_check$n_params_main)]
        checked <- grep("^(mu_logit_|sigma_logit_|z_logit_|beta_prevalence_|log_OR|mu_logit_B_given_A)", names_of_the_main)
        h <- 1e-5
        rows_of_the_check <- NULL
        for (k in checked) {
                up <- theta_main_of_the_check
                down <- theta_main_of_the_check
                up[k] <- up[k] + h
                down[k] <- down[k] - h
                fd <- (fn_lp_and_gradient(up, "none")[1] - fn_lp_and_gradient(down, "none")[1]) / (2 * h)
                rows_of_the_check <- rbind(rows_of_the_check, data.frame(parameter = names_of_the_main[k], C_plus_plus = gradient_of_the_main[k], finite_difference = fd,
                                                                         relative_difference = abs(gradient_of_the_main[k] - fd) / max(1, abs(fd))))
        }
        cat(sprintf("log density at the start %.6f; %d prevalence coordinates checked; largest relative difference %.3e (tolerance 1e-4)\n", at_the_start[1], length(checked), max(rows_of_the_check$relative_difference)))
        print(rows_of_the_check[order(-rows_of_the_check$relative_difference), ][1:min(15, nrow(rows_of_the_check)), ], row.names = FALSE, digits = 6)
        stop("the finite-difference check of the prevalence parameters is done (printed above); no sampling in this run")
}
## ---- APMS_SAVE_THE_WHOLE_STAN_DATA_TO (a file path): the whole Stan data this run would sample with (every prior, every switch) is
##      saved there, and the run stops before sampling
if ((if (exists("inputs") && !is.null(inputs[["APMS_SAVE_THE_WHOLE_STAN_DATA_TO"]])) inputs[["APMS_SAVE_THE_WHOLE_STAN_DATA_TO"]] else ("")) != "") {
        saveRDS(stan_data, (if (exists("inputs") && !is.null(inputs[["APMS_SAVE_THE_WHOLE_STAN_DATA_TO"]])) inputs[["APMS_SAVE_THE_WHOLE_STAN_DATA_TO"]] else ("")))
        stop("the whole Stan data is saved; no sampling in this run")
}
t_init <- proc.time()[["elapsed"]] - t_start
##
## burnin_chunk_res <- BayesMVP::fn_compute_sampling_num_chunks_for_BayesMVP_model( Model_type = "CLC_MVOP",
##                                                                                  init_object = model_obj$init_object,
##                                                                                  n_chains_sampling = n_chains_burnin,
##                                                                                  n_threads_WCP_sampling = n_threads_WCP_burnin,
##                                                                                  time_Paper_1_check_of_num_chunks = TRUE,
##                                                                                  n_rounds = 3L,
##                                                                                  n_timed_iterations = 3L,
##                                                                                  minimum_seconds_per_timing = 0.2)
## num_chunks_burnin <- as.integer(x = burnin_chunk_res$num_chunks_sampling)
## cat( sprintf(fmt = "[%s] Paper 1 burnin chunk finder (4x2 WCP): num_chunks_burnin=%d (eq=%d, %.1fs)\n", format( x = Sys.time(),
##                                                                                                                 format = "%H:%M:%SZ",
##                                                                                                                 tz = "UTC"), num_chunks_burnin, as.integer(x = burnin_chunk_res$num_chunks_sampling_from_Paper_1_equations), as.numeric(x = burnin_chunk_res$seconds_spent_choosing)))
## flush.console()

n_adapt <- as.integer(x = n_burnin - round(x = n_burnin / 10.0))
## the sampling N_chunks: APMS_NUM_CHUNKS_SAMPLING (1 or a power of two), the fastest found by the chunk search of this machine
## at this layout (ALICE devel nodes, the full CLC fit at 32 chains x 1 thread: 16); 0 = chosen in sample()
num_chunks_sampling_given <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_NUM_CHUNKS_SAMPLING"]])) inputs[["APMS_NUM_CHUNKS_SAMPLING"]] else ("0")))
if ((num_chunks_sampling_given > 0) && (2^round(log2(num_chunks_sampling_given)) != num_chunks_sampling_given)) stop("APMS_NUM_CHUNKS_SAMPLING must be 1 or a power of two")
num_chunks_sampling_of_this_fit <- if (num_chunks_sampling_given > 0) as.integer(num_chunks_sampling_given) else NULL
## the burn-in N_chunks: APMS_NUM_CHUNKS_BURNIN (1 or a power of two; the NicoStan on ALICE needs it given with the burn-in threads);
## 0 = Paper 1's equations in sample() (16 at 4 burn-in chains x 1 thread)
num_chunks_burnin_given <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_NUM_CHUNKS_BURNIN"]])) inputs[["APMS_NUM_CHUNKS_BURNIN"]] else ("0")))
if ((num_chunks_burnin_given > 0) && (2^round(log2(num_chunks_burnin_given)) != num_chunks_burnin_given)) stop("APMS_NUM_CHUNKS_BURNIN must be 1 or a power of two")
num_chunks_burnin_of_this_fit <- if (num_chunks_burnin_given > 0) as.integer(num_chunks_burnin_given) else NULL

t_samp_start <- proc.time()[["elapsed"]]
## ---- the sampler settings the sweep of the burn-in settings varies, one at a time (unset = the best setting of the sweep, its
##      number one, densefastlr0375blkmainsnaperrescT: the dense main metric, learning rate 0.0375, tau adapted on the main
##      parameters, SNAPER, and tau rescaled at each metric update; 1.53x the old burn-in in gradients to min ESS 1000 over 5 seeds.
##      The old burn-in of the fits before it is ESJD, joint, 0.05, diag and no rescale of tau, each set explicitly)
tau_initial_of_this_fit <- if ((if (exists("inputs") && !is.null(inputs[["APMS_TAU_INITIAL"]])) inputs[["APMS_TAU_INITIAL"]] else ("pi")) == "adaptive") "adaptive" else pi
burnin_algorithm_of_this_fit <- (if (exists("inputs") && !is.null(inputs[["APMS_BURNIN_ALGORITHM"]])) inputs[["APMS_BURNIN_ALGORITHM"]] else ("ESJD"))
tau_adaptation_block_of_this_fit <- (if (exists("inputs") && !is.null(inputs[["APMS_TAU_ADAPTATION_BLOCK"]])) inputs[["APMS_TAU_ADAPTATION_BLOCK"]] else ("main"))
learning_rate_of_this_fit <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_LEARNING_RATE"]])) inputs[["APMS_LEARNING_RATE"]] else ("0.05")))
tau_learning_rate_restart_at_metric_end_of_this_fit <- ((if (exists("inputs") && !is.null(inputs[["APMS_TAU_LEARNING_RATE_RESTART_AT_METRIC_END"]])) inputs[["APMS_TAU_LEARNING_RATE_RESTART_AT_METRIC_END"]] else ("0")) == "1")
metric_update_rescales_eps_and_tau_of_this_fit <- ((if (exists("inputs") && !is.null(inputs[["APMS_METRIC_UPDATE_RESCALES_EPS_AND_TAU"]])) inputs[["APMS_METRIC_UPDATE_RESCALES_EPS_AND_TAU"]] else ("1")) == "1")
metric_update_rescales_tau_of_this_fit <- ((if (exists("inputs") && !is.null(inputs[["APMS_METRIC_UPDATE_RESCALES_TAU"]])) inputs[["APMS_METRIC_UPDATE_RESCALES_TAU"]] else ("1")) == "1")
eps_reinit_at_ChEES_handover_of_this_fit <- ((if (exists("inputs") && !is.null(inputs[["APMS_EPS_REINIT_AT_HANDOVER"]])) inputs[["APMS_EPS_REINIT_AT_HANDOVER"]] else ("0")) == "1")
eps_reinit_after_pre_burnin_of_this_fit <- ((if (exists("inputs") && !is.null(inputs[["APMS_EPS_REINIT_AFTER_PRE_BURNIN"]])) inputs[["APMS_EPS_REINIT_AFTER_PRE_BURNIN"]] else ("1")) == "1")
metric_shape_main_of_this_fit <- (if (exists("inputs") && !is.null(inputs[["APMS_METRIC_SHAPE_MAIN"]])) inputs[["APMS_METRIC_SHAPE_MAIN"]] else ("dense"))
## (APMS_RATIO_M_MAIN and APMS_INTERVAL_WIDTH_MAIN: the weight of each new estimate of the main metric and the burn-in iterations
##  between two updates of it, 0.90 and 1 unless set, as every fit so far)
ratio_M_main_of_this_fit <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_RATIO_M_MAIN"]])) inputs[["APMS_RATIO_M_MAIN"]] else ("0.90")))
interval_width_main_of_this_fit <- as.integer((if (exists("inputs") && !is.null(inputs[["APMS_INTERVAL_WIDTH_MAIN"]])) inputs[["APMS_INTERVAL_WIDTH_MAIN"]] else ("1")))
## (APMS_METRIC_OFFDIAGONAL_SHRINKAGE: the pooled dense metric's off-diagonal shrinkage fixed at this value in place of the
##  adaptive one; unset = "adaptive", as every fit so far)
offdiagonal_shrinkage_of_this_fit <- if ((if (exists("inputs") && !is.null(inputs[["APMS_METRIC_OFFDIAGONAL_SHRINKAGE"]])) inputs[["APMS_METRIC_OFFDIAGONAL_SHRINKAGE"]] else ("")) == "") "adaptive" else as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_METRIC_OFFDIAGONAL_SHRINKAGE"]])) inputs[["APMS_METRIC_OFFDIAGONAL_SHRINKAGE"]] else ("")))
theta_hat_us_rule_of_this_fit <- (if (exists("inputs") && !is.null(inputs[["APMS_THETA_HAT_US_RULE"]])) inputs[["APMS_THETA_HAT_US_RULE"]] else ("running_mean_frozen"))
## (APMS_TAU_INTEREST_ONLY=1: tau adapts on the parameters of interest only, NicoStan's interest_only, the main parameter families
##  that Se, Sp and the prevalences are made from, BayesMVP's own set for CLC_MVOP (R_fn_parameter_families_of_the_reported_quantities_
##  of_built_in_models.R:33-46), each kept under the name it has in this skeleton (e.g. sigma_logit_A_raw for sigma_logit_A); the
##  block is then "interest_only", which NicoStan runs as the main block with only those rows in the criterion)
interest_only_of_this_fit <- NULL
if ((if (exists("inputs") && !is.null(inputs[["APMS_TAU_INTEREST_ONLY"]])) inputs[["APMS_TAU_INTEREST_ONLY"]] else ("0")) == "1") {
        families_of_interest_of_the_model <- BayesMVP:::fn_parameter_families_of_the_reported_quantities("CLC_MVOP")
        main_families_of_the_skeleton <- unique(sub(pattern = "(\\.|\\[).*$", replacement = "", x = model_obj$init_object$bs_main_param_names))
        if (length(main_families_of_the_skeleton) == 0) stop("no main parameter names (init_object$bs_main_param_names) to choose the parameters of interest from")
        for (family in families_of_interest_of_the_model) interest_only_of_this_fit <- c(interest_only_of_this_fit, main_families_of_the_skeleton[grepl(pattern = paste0("^", family), x = main_families_of_the_skeleton)])
        interest_only_of_this_fit <- unique(interest_only_of_this_fit)
        tau_adaptation_block_of_this_fit <- "interest_only"
        cat("tau adapts on the parameters of interest only:", paste(interest_only_of_this_fit, collapse = ", "), "\n")
}
model_samples <- model_obj$sample( init_lists_per_chain = init_lists_per_chain,
                                   seed = seed_value,
                                   stream = if ((if (exists("inputs") && !is.null(inputs[["APMS_STREAM"]])) inputs[["APMS_STREAM"]] else ("")) != "") as.integer((if (exists("inputs") && !is.null(inputs[["APMS_STREAM"]])) inputs[["APMS_STREAM"]] else (""))) else as.integer(x = Sys.getpid()),   ## (a replicate's own stream: the paired repeats of two samplers share it)
                                   parallel_method = "RcppParallel",
                                   n_chains_burnin = n_chains_burnin,
                                   n_threads_WCP_burnin = if (!is.null(num_chunks_burnin_of_this_fit)) max(1L, as.integer(floor(max_threads_of_this_fit / n_chains_burnin))) else NULL,   ## NULL when chunks unset so NicoStan picks burn-in threads; when APMS_NUM_CHUNKS_BURNIN is fixed explicitly, pass matching WCP threads (1 for 4-chain/4-thread sim workers)
                                   num_chunks_burnin = num_chunks_burnin_of_this_fit,
                                   n_chains_sampling = n_chains_sampling,
                                   n_superchains = n_superchains,
                                   n_threads_WCP_sampling = 1,   ## one thread per sampling chain, so 64 chains use the 64 threads and no more; burn-in's threads (NULL) and both chunk counts come from Paper 1's equations
                                   num_chunks_sampling = num_chunks_sampling_of_this_fit,
                                   choose_num_chunks_and_n_threads_WCP_with_Paper_1_algorithm = TRUE,
                                   time_the_layout_choice = ((if (exists("inputs") && !is.null(inputs[["APMS_TIME_THE_LAYOUT_CHOICE"]])) inputs[["APMS_TIME_THE_LAYOUT_CHOICE"]] else ("0")) == "1"),   ## 1 = the chunk search of this machine: Paper 1's equations' N_chunks, then halved and doubled, outward whilst faster (BayesMVP's functions, burn-in and sampling), printed before the burn-in; unset = the equations alone
                                   max_threads = max_threads_of_this_fit,
                                   n_burnin = n_burnin,
                                   n_adapt = n_adapt,
                                   n_iter = n_iter,
                                   ##
                                   adapt_delta = adapt_delta_of_this_fit,
                                   learning_rate = learning_rate_of_this_fit,
                                   eps_initial = NULL,
                                   eps_initial_iter = NULL,
                                   ##
                                   sample_nuisance = TRUE,
                                   nuisance_to_track = nuisance_to_track_of_this_fit,
                                   ##
                                   diffusion_HMC = TRUE,
                                   diffusion_HMC_integrator = "kick_flow_kick",
                                   partitioned_HMC = FALSE,
                                   ##
                                   burnin_algorithm = burnin_algorithm_of_this_fit,
                                   burnin_schedule = "automatic",
                                   ##
                                   ## (the marginal-LOO run's 100 burn-in iterations: NULL = NicoStan's automatic schedule's own clip_iter and
                                   ##  clip_iter_tau for that length, R_fn_burnin_adaptation_schedule.R:124-129; 70 / 200 break its order
                                   ##  clip_iter < theta_hat_us_freeze_iter (63) and clip_iter_tau < n_adapt (90), its lines 136-142)
                                   clip_iter = if ((marginal_loo_fit_path != "") || (file_of_the_state_to_continue_from != "")) NULL else 70L,
                                   clip_iter_tau = if ((marginal_loo_fit_path != "") || (file_of_the_state_to_continue_from != "")) NULL else 200L,
                                   ##
                                   n_refresh = as.integer(x = round(x = n_burnin / 20.0)),
                                   manual_tau = FALSE,
                                   tau_if_manual = 3.0,
                                   tau_weight_by_p_jump = TRUE,
                                   tau_ramp = "staged",
                                   eps_reinit_at_ChEES_handover = eps_reinit_at_ChEES_handover_of_this_fit,
                                   eps_acceptance_mean = "harmonic",
                                   eps_reinit_after_pre_burnin = eps_reinit_after_pre_burnin_of_this_fit,
                                   ##
                                   tau_shrink_on_divergence = FALSE,
                                   tau_shrink_factor = 0.95,
                                   tau_shrink_min_divergent_chains = 2,
                                   share_tau_ii_across_chains_in_burnin = TRUE,
                                   force_multi_attempts_for_metric = FALSE,
                                   tau_initial = tau_initial_of_this_fit,
                                   tau_adaptation_block = tau_adaptation_block_of_this_fit,   ## ("joint" unless the sweep sets it: tau adapts to every parameter, main and nuisance, so it never changes with the blocks named in nuisance_params)
                                   diffusion_rotation_A_equals_identity = ((if (exists("inputs") && !is.null(inputs[["APMS_SAMPLER_TAG"]])) inputs[["APMS_SAMPLER_TAG"]] else ("")) == "I"),   ## (the paired test only: I = the split with A = I; otherwise A = M, the default)
                                   interest_only = interest_only_of_this_fit,
                                   tau_sampling_scale = "none",
                                   tau_jitter_burnin = "uniform",
                                   tau_jitter_sampling_type = "uniform",
                                   randomize_tau_burnin = TRUE,
                                   randomize_tau_sampling = TRUE,
                                   theta_hat_us_rule = theta_hat_us_rule_of_this_fit,
                                   ##
                                   metric_type_main = "Empirical",
                                   metric_shape_main = metric_shape_main_of_this_fit,
                                   ratio_M_main = ratio_M_main_of_this_fit,
                                   interval_width_main = interval_width_main_of_this_fit,
                                   ##
                                   metric_type_nuisance = "Empirical",
                                   metric_shape_nuisance = "diag",
                                   ratio_M_nuisance = 0.90,
                                   interval_width_nuisance = 1L,
                                   ##
                                   max_eps_main = 1.0,
                                   max_eps_nuisance = 1.0,
                                   max_tau_main = 50.0,
                                   max_tau_nuisance = 50.0,
                                   max_L = if ((marginal_loo_fit_path != "") || (file_of_the_state_to_continue_from != "")) 1 else 1024,   ## (a marginal-LOO run samples nothing it uses: one leapfrog step an iteration, so its pre-burnin and burn-in only build the model in the fitted order)
                                   ##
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
                                   metric_pooled_window_resets = "none",   ## (never the Stan windows: no resets, ONE window from metric_start_iter to the final metric update)
                                   metric_pooled_offdiagonal_shrinkage = offdiagonal_shrinkage_of_this_fit,   ## ("adaptive" unless APMS_METRIC_OFFDIAGONAL_SHRINKAGE fixes it)
                                   pre_burnin_L = if ((marginal_loo_fit_path != "") || (file_of_the_state_to_continue_from != "")) 1 else NULL,
                                   esjd_jump_power = as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_ESJD_JUMP_POWER"]])) inputs[["APMS_ESJD_JUMP_POWER"]] else ("3"))),   ## (the power b of the jump in the ESJD criterion, 3 unless set)
                                   tau_cost_exponent = 1.0,
                                   metric_update_rescales_eps_and_tau = metric_update_rescales_eps_and_tau_of_this_fit,
                                   nuisance_jitter_scale = 0,
                                   tau_learning_rate_restart_at_metric_end = tau_learning_rate_restart_at_metric_end_of_this_fit,
                                   metric_update_rescales_tau = metric_update_rescales_tau_of_this_fit,   ## (off: with TRUE tau was rescaled by the main block's metric factor at every update, 302 times in a burn-in, and ended at 1.78-1.81 in every fit; eps is still rescaled)
                                   initial_eps_search_at_each_chain = FALSE,
                                   calibrate_eps_on_sampling_chains_before_sampling = FALSE,
                                   pooled_metric_warm_up = 16,
                                   metric_start_iter = as.integer(x = round(x = n_burnin / 10.0)),
                                   reorder_cols_MVP = if (!is.null(test_perm_override_of_this_fit)) TRUE else if ((if (exists("inputs") && !is.null(inputs[["APMS_REORDER"]])) inputs[["APMS_REORDER"]] else ("1")) == "0") FALSE else NULL,   ## (APMS_REORDER=0: the tests in their own order, the simulation study's fits, until BayesMVP's re-ordering is fixed)
                                   test_perm_override = test_perm_override_of_this_fit,
                                   ## ---- every other argument of $sample(), set here and never left to a default of NicoStan (the values NicoStan had)
                                   gap = NULL,
                                   force_autodiff_for_metric = TRUE,
                                   force_PartialLog_for_metric = FALSE,
                                   vect_type = NULL,
                                   Phi_type = NULL,
                                   inv_Phi_type = NULL,
                                   learning_rate_initial = 0.10,   ## (the step size climbs out of the step-size search's 0.0039 at this rate for the first learning_rate_initial_iter iterations)
                                   learning_rate_initial_iter = round(n_burnin / 10),
                                   use_disk = NULL,
                                   debug_burnin_timing = FALSE,
                                   tau_if_manual_in_L_units = NULL,
                                   time_criterion_settings = NULL,
                                   theta_hat_us_freeze_iter = NULL,
                                   metric_adaptation_end_iter = NULL,
                                   pre_burnin_n_iter = 50,
                                   tau_gradient_estimator = "forward",
                                   parameter_families_of_interest_for_min_ESS = NULL,
                                   tau_criteria_monitor_reported_quantities = FALSE,
                                   reported_quantities_function = NULL,
                                   reported_quantities_centre_and_scale_from_last_n_iterations = 10,
                                   tau_sampling_scale_with_a_jittered_burnin = FALSE,
                                   bulk_local_tuner = NULL,
                                   SpESS_R_max_rows_fitted_per_update = 0,
                                   SpESS_R_bins_decay_lazily = FALSE,
                                   SpESS_R_soft_minimum_power = 8,
                                   SpESS_R_first_update_jumps_to_the_maximiser = FALSE,
                                   SpESS_R_doubling_needs_evidence_on_updates_in_a_row = 1,
                                   SpESS_R_statistics_in_parameter_coordinates = FALSE,
                                   SpESS_R_sampling_tau_from_last_fraction_of_updates = 0,
                                   SpESS_R_sampling_tau_from_maximiser_over_last_fraction_of_updates = NULL,
                                   SpESS_R_bin_forgetting_factor = NULL,
                                   SpESS_R_normalising_variances_from_last_n_updates = 0,
                                   SpESS_R_linear_ESS_fraction_multiplier = 1,
                                   SpESS_R_quadratic_ESS_fraction_multiplier = 1,
                                   SpESS_R_quadratic_part_normal_mode_spectral_fit = FALSE,
                                   SpESS_R_quadratic_part_from_linear_spectrum_with_pair_modes = FALSE,
                                   SpESS_R_target_tau_is_shortest_within_fraction_of_best_objective = NULL,
                                   SpESS_R_linear_part_measured_persistence_from_last_n_burnin_iterations = NULL,
                                   burnin_TBB_pool_equals_n_chains = NULL,
                                   use_disk_path = "/tmp/hmc_traces",
                                   test_order_rule_for_reorder_cols_MVP = NULL,
                                   n_chunks_multiplier_for_PartialLog_log_scale_evaluation = 3,
                                   tau_initial_moments_window_fraction = 0.5,
                                   tau_initial_moments_window_min_iter = 1,
                                   tau_adam_beta1 = NULL,
                                   tau_adam_beta2 = NULL,
                                   tau_adam_epsilon = NULL,
                                   eps_adam_beta1 = NULL,
                                   eps_adam_beta2 = NULL,
                                   eps_adam_epsilon = NULL,
                                   tau_adaptation_scheme = "adam_decay",
                                   eps_adam_reset_at_metric_end = TRUE,
                                   eps_learning_rate_restart_at_metric_end = TRUE,
                                   n_transitions_per_eps_calibration_block = 300,
                                   n_eps_calibration_blocks = 4,
                                   max_n_iter_of_eps_calibration_call = 16,
                                   repeat_sampling_with_eps_refitted_if_mean_acceptance_outside = NULL,
                                   n_eps_refits_and_repeated_samplings = 2,
                                   set_sampling_eps_to_adapt_delta_from_acceptance_of_burnin_chains = FALSE,
                                   fraction_of_burnin_iterations_at_end_used_for_sampling_eps = 0.5,
                                   budget_of_the_layout_choice_in_lp_grad_calls = 2000,
                                   fewest_seconds_of_the_budget_of_the_layout_choice = 0.5,
                                   rate_criterion_cost_offset_steps = 0,
                                   pooled_metric_soft_full_weight_draws = NULL,
                                   pooled_metric_weight_k_draws = 5,
                                   pooled_metric_signal_to_noise_centred = FALSE,
                                   restart_stuck_chains_in_burnin = FALSE,
                                   n_iter_of_a_stuck_chain = 30,
                                   hold_tau_within_the_cap_of_steps_in_burnin = FALSE,
                                   freeze_tau_while_the_cap_of_steps_binds_in_burnin = FALSE,
                                   eps_search_while_the_acceptance_is_high_in_burnin = FALSE,
                                   first_iter_of_the_eps_searches = 130L,
                                   n_iter_between_the_eps_searches = 10L,
                                   eps_doubling_while_the_acceptance_is_high_in_burnin = FALSE,
                                   first_iter_of_the_eps_doublings = 60L,
                                   n_iter_between_the_eps_doublings = 5L,
                                   eps_search_at_handover_from_each_chain = FALSE,
                                   M_update_rescale_guard = c(0.5, 2.0),
                                   learning_rate_initial_n_tau_updates_held_from_tau_handover = NULL,
                                   resident_burnin = TRUE,
                                   resident_burnin_joint_block = TRUE,
                                   tau_initial_resident_moments = TRUE,
                                   record_burnin_metric_nuisance_variance_quantiles_history = TRUE,
                                   burnin_tau_set_to_eps_so_every_trajectory_is_one_leapfrog_step = FALSE,
                                   Hessian_metric_offdiagonal_shrinkage = "adaptive",
                                   debug = FALSE,
                                   store_log_lik_trace = (save_log_lik == 1),
                                   run_in_fresh_R_process = FALSE)
t_samp <- proc.time()[["elapsed"]] - t_samp_start

t_sum_start <- proc.time()[["elapsed"]]
## (a fit in pieces: the test order of this run goes into the state saved by the sampling call, for the pieces that continue it)
file_the_state_of_the_sampler_was_saved_to <- (if (exists("inputs") && !is.null(inputs[["BAYESMVP_SAVE_THE_STATE_OF_THE_SAMPLER_TO"]])) inputs[["BAYESMVP_SAVE_THE_STATE_OF_THE_SAMPLER_TO"]] else (""))
if (file_the_state_of_the_sampler_was_saved_to != "") {
        state_of_the_sampler <- readRDS(file_the_state_of_the_sampler_was_saved_to)
        if (is.null(state_of_the_sampler$test_perm)) {
                state_of_the_sampler$test_perm <- as.integer(model_samples$result$test_perm)   ## (sample() returns the model object: what the sampler returned is its result)
                if (length(state_of_the_sampler$test_perm) == 0) state_of_the_sampler$test_perm <- seq_len(as.integer(stan_data$n_tests))   ## (no test order recorded: the tests were fitted in their own order)
                saveRDS(state_of_the_sampler, paste0(file_the_state_of_the_sampler_was_saved_to, ".being_written"))
                file.rename(paste0(file_the_state_of_the_sampler_was_saved_to, ".being_written"), file_the_state_of_the_sampler_was_saved_to)
        }
        cat("STATE OF THE SAMPLER: piece", state_of_the_sampler$piece, "| test order", state_of_the_sampler$test_perm, "\n")
        ## (the burn-in of the first piece, as the sampler returned it, saved for the later pieces: NicoStan's sample function then
        ##  takes it in place of a burn-in of its own, NICOSTAN_REUSE_THE_BURNIN_SAVED_IN, so a continued piece makes no burn-in)
        file_to_save_the_burnin_to <- (if (exists("inputs") && !is.null(inputs[["APMS_SAVE_THE_BURNIN_OF_THIS_RUN_TO"]])) inputs[["APMS_SAVE_THE_BURNIN_OF_THIS_RUN_TO"]] else (""))
        if ((file_to_save_the_burnin_to != "") && !is.null(model_samples$result$burnin_object)) {
                saveRDS(model_samples$result$burnin_object, paste0(file_to_save_the_burnin_to, ".being_written"))
                file.rename(paste0(file_to_save_the_burnin_to, ".being_written"), file_to_save_the_burnin_to)
                cat("BURN-IN OF THIS RUN SAVED to", file_to_save_the_burnin_to, "\n")
        }
}
if (marginal_loo_fit_path != "") {
        ## ---- the trace (the draws kept above) is the skeleton's param_constrain output (R_fn_create_summary_and_traces.R:1061,
        ##      1205): each parameter on its own (constrained) scale, in Stan's output order, which is column-major for C_unc_vec
        ##      (array[n_class] vector[n_total_C_per_class]: [1,1], [2,1], [3,1], [4,1], [1,2], ...). The C++ reads theta_main
        ##      unconstrained and class-major (off_C_unc + class_index * n_total_C_per_class + ..., CLC_MVOP_lp_grad_common_T.hpp:
        ##      2346-2375), the skeleton's own unconstrained layout. So: log sigma (2766-2769), qlogis lambda_class (inv_logit,
        ##      1530-1543), under use_pop_prev_prior = 3 log(mu_logit_B_given_A - mu_logit_B) (2841-2860), and C_unc_vec into
        ##      class-major order; every other block (Omega_unconstrained_vec, Omega_global_unconstrained_vec, beta_vec,
        ##      beta_prevalence_A/B, z_logit_A/B_pcp, mu_logit_A/B) is a vector, held unconstrained and in the C++'s order already
        ## (a fit of the skeleton whose parameters are all unconstrained (sigma_logit_A_raw, ...; every constraint in the C++) has
        ##  those draws on the C++'s scale already; a fit of the earlier skeleton, with lambda_class, sigma_logit_A / _B and
        ##  mu_logit_B_given_A bounded in its parameters block, has them on the constrained scale, put back here)
        theta_main_of_the_draws <- trace_main
        trace_of_the_skeleton_with_bounds <- any(names_main == "sigma_logit_A")
        if (trace_of_the_skeleton_with_bounds) {
        for (name_of_the_sigma in c("sigma_logit_A", "sigma_logit_B")) {
                k <- which(names_main == name_of_the_sigma)
                theta_main_of_the_draws[, , k] <- log(trace_main[, , k])
        }
        k_lambda <- which(grepl(pattern = "^lambda_class\\[", x = names_main))
        if (length(k_lambda) > 0) theta_main_of_the_draws[, , k_lambda] <- stats::qlogis(trace_main[, , k_lambda])
        if (stan_data$use_pop_prev_prior == 3) {
                k <- which(names_main == "mu_logit_B_given_A")
                theta_main_of_the_draws[, , k] <- log(trace_main[, , k] - trace_main[, , which(names_main == "mu_logit_B")])
        }
        }
        k_C_unc <- which(grepl(pattern = "^C_unc_vec\\[", x = names_main))
        class_and_threshold_of_each_C <- matrix(as.integer(unlist(strsplit(gsub("C_unc_vec\\[|\\]", "", names_main[k_C_unc]), ","))), ncol = 2, byrow = TRUE)
        theta_main_of_the_draws[, , k_C_unc] <- trace_main[, , k_C_unc[order(class_and_threshold_of_each_C[, 1], class_and_threshold_of_each_C[, 2])], drop = FALSE]
        ## (the same through the skeleton's own param_unconstrain, the inverse of the param_constrain that wrote the trace, at every
        ##  draw used: the layout by hand above must equal it)
        bs_model_of_the_run <- model_samples$init_object$bs_model
        if (is.null(bs_model_of_the_run)) stop("no skeleton model (init_object$bs_model) on the sample() result to check the layout with")
        ## (only when the run's skeleton is the fit's own kind, with bounds or all unconstrained: the other kind reads the draws on
        ##  the other scale)
        largest_difference_from_bridgestan <- NA_real_
        run_skeleton_with_bounds <- !any(bs_model_of_the_run$param_names() == "sigma_logit_A_raw")
        if (run_skeleton_with_bounds == trace_of_the_skeleton_with_bounds) {
        largest_difference_from_bridgestan <- 0
        ## (the skeleton's parameters are its nuisance block AND the main parameters, and in the skeleton of the main library the
        ##  nuisance block u_raw comes FIRST (CLC_MVOP_cpp_skeleton_nuisance_u_raw_nuisance_first.stan), so param_unconstrain takes
        ##  the whole vector of param_num() values, never the main ones alone (BridgeStan reads param_num() values from it: with the
        ##  789 main values alone it read past their end, a segfault on the main library and NaN on ALICE). Each main value goes to
        ##  the position of its own name (Stan's "beta_vec[3]" is BridgeStan's "beta_vec.3"), the nuisance values are 0, and the main
        ##  positions of the unconstrained vector, by name again, are compared)
        names_main_as_in_bridgestan <- gsub(pattern = "\\]", replacement = "", x = gsub(pattern = "\\[|,", replacement = ".", x = names_main))
        position_of_each_main_value <- match(names_main_as_in_bridgestan, bs_model_of_the_run$param_names())
        position_of_each_main_value_unconstrained <- match(names_main_as_in_bridgestan, bs_model_of_the_run$param_unc_names())
        if (anyNA(position_of_each_main_value) || anyNA(position_of_each_main_value_unconstrained)) stop(paste0("main parameters of the trace not in the run's skeleton: ", paste(utils::head(names_main[is.na(position_of_each_main_value) | is.na(position_of_each_main_value_unconstrained)], 5), collapse = ", ")))
        theta_of_the_skeleton <- rep(0, bs_model_of_the_run$param_num())
        for (ch in seq_len(dim(trace_main)[2])) for (it in seq_len(dim(trace_main)[1])) {
                theta_of_the_skeleton[position_of_each_main_value] <- as.numeric(trace_main[it, ch, ])
                theta_from_bridgestan <- bs_model_of_the_run$param_unconstrain(theta_of_the_skeleton)[position_of_each_main_value_unconstrained]
                largest_difference_from_bridgestan <- max(largest_difference_from_bridgestan, abs(theta_from_bridgestan - as.numeric(theta_main_of_the_draws[it, ch, ])))
        }
        cat("theta_main by hand vs the skeleton's param_unconstrain, largest difference over", dim(trace_main)[1] * dim(trace_main)[2], "draws:", largest_difference_from_bridgestan, "\n")
        if (largest_difference_from_bridgestan > 1e-8) stop("the layout by hand is not the skeleton's unconstrained layout")
        }
        ## ---- within each class, the cutpoints of the trace are in the ORIGINAL test order (NicoStan puts C_unc_vec back in it,
        ##      R_fn_sample.R:283-284), while beta_vec and Omega_unconstrained_vec stay in the fitted order: the per-test blocks of
        ##      each class (n_thr_per_ord_test long, in the original order) go into the fitted order test_perm, as the C++ reads them
        if ("C_unc_vec" %in% families_re_indexed_in_the_trace) {
        ## (the blocks are those of the ORDINAL tests only (more than 2 categories, as the skeleton's test_is_binary), concatenated in
        ##  the original order of the ordinal tests in the trace and in the fitted order of the ordinal slots in the C++, as
        ##  R_fn_create_summary_and_traces.R:1487-1560; a binary test, e.g. a perfect reference, has no block)
        n_cat_per_test_in_fitted_order <- as.numeric(model_samples$init_object$model_args_list$n_cat_per_test)
        if (length(n_cat_per_test_in_fitted_order) != length(test_perm_override_of_this_fit)) stop("no n_cat_per_test of every test in the model of the fitted order")
        original_test_of_fitted_ordinal_slot <- test_perm_override_of_this_fit[which(n_cat_per_test_in_fitted_order > 2)]
        original_ordinal_tests <- sort(original_test_of_fitted_ordinal_slot)
        n_thr_in_the_original_order <- as.integer(stan_data$n_thr_per_ord_test)   ## (one per ordinal test, in the original order)
        if (length(n_thr_in_the_original_order) != length(original_ordinal_tests)) stop("n_thr_per_ord_test does not have one entry per ordinal test")
        start_of_each_test <- cumsum(c(1L, utils::head(n_thr_in_the_original_order, -1L)))
        cutpoints_in_the_fitted_order <- c()
        for (t in original_test_of_fitted_ordinal_slot) {
                o <- match(t, original_ordinal_tests)
                cutpoints_in_the_fitted_order <- c(cutpoints_in_the_fitted_order, seq.int(start_of_each_test[o], length.out = n_thr_in_the_original_order[o]))
        }
        n_C_of_a_class <- sum(n_thr_in_the_original_order)
        for (class_index in 1:4) {
                k_of_the_class <- k_C_unc[(class_index - 1) * n_C_of_a_class + seq_len(n_C_of_a_class)]
                theta_main_of_the_draws[, , k_of_the_class] <- theta_main_of_the_draws[, , k_of_the_class[cutpoints_in_the_fitted_order], drop = FALSE]
        }
        cat("cutpoints of each class put into the fitted test order", paste(test_perm_override_of_this_fit, collapse = " "), "\n")
        }
        trace_main <- theta_main_of_the_draws
        model_args_rcpp <- model_samples$init_object$Model_args_as_Rcpp_List   ## (the model re-initialised in the fitted test order)
        y_fitted_order <- model_samples$init_object$model_args_list$y
        if (is.null(model_args_rcpp) || is.null(y_fitted_order)) stop("no model in the fitted test order on the sample() result")
        n_people <- as.integer(stan_data$N)
        ## ---- APMS_COUNT_LABEL_CONSTRAINT_VIOLATIONS = 1: the fit's draws where the label constraint (Model_args_ints row 15,
        ##      use_label_constraint) would make the log density -Inf, instead of the LOO
        if ((if (exists("inputs") && !is.null(inputs[["APMS_COUNT_LABEL_CONSTRAINT_VIOLATIONS"]])) inputs[["APMS_COUNT_LABEL_CONSTRAINT_VIOLATIONS"]] else ("0")) == "1") {
                args_with_the_constraint <- model_args_rcpp
                args_with_the_constraint$Model_args_ints[15, 1] <- 1L
                n_draws_checked <- 0
                n_draws_violated <- 0
                for (ch in seq_len(dim(trace_main)[2])) for (it in round(seq(1, dim(trace_main)[1], length.out = 20))) {
                        out <- BayesMVP:::Rcpp_wrapper_fn_lp_grad(Model_type = "CLC_MVOP", force_autodiff = FALSE, force_PartialLog = FALSE, multi_attempts = FALSE,
                                                                  theta_main_vec = as.numeric(trace_main[it, ch, ]), theta_us_vec = rep(0, n_people * stan_data$n_tests),
                                                                  y = y_fitted_order, grad_option = "none", Model_args_as_Rcpp_List = args_with_the_constraint)
                        n_draws_checked <- n_draws_checked + 1
                        if (!is.finite(as.numeric(out)[1])) n_draws_violated <- n_draws_violated + 1
                }
                cat("LABEL CONSTRAINT ON EVERY TEST: the log density is -Inf at", n_draws_violated, "of", n_draws_checked, "draws of the fit\n")
        }
        kept_iterations <- if ((if (exists("inputs") && !is.null(inputs[["APMS_COUNT_LABEL_CONSTRAINT_VIOLATIONS"]])) inputs[["APMS_COUNT_LABEL_CONSTRAINT_VIOLATIONS"]] else ("0")) == "1") integer(0) else seq_len(dim(trace_main)[1])   ## (the 6 iterations per chain kept when the draws were read)
        ## (APMS_MARGINAL_LOO_FRESH_NUISANCE_VALUES: the fresh nuisance values averaged over at each draw, 200 unless set; with more
        ##  than 200, the average over the first 200 is kept too, so the two show whether the average has settled, and the LOO is
        ##  saved as _marginal_loo_<n>_fresh.rds beside the fit)
        n_fresh <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_MARGINAL_LOO_FRESH_NUISANCE_VALUES"]])) inputs[["APMS_MARGINAL_LOO_FRESH_NUISANCE_VALUES"]] else ("200")))
        log_lik_marginal <- matrix(NA_real_, nrow = length(kept_iterations) * dim(trace_main)[2], ncol = n_people)
        log_lik_marginal_first_200 <- log_lik_marginal
        chain_of_each_row <- integer(nrow(log_lik_marginal))
        ## (APMS_MARGINAL_LOO_THREADS: the threads of BayesMVP's C++ marginal log-likelihood, 16 unless set)
        n_processes_of_the_loo <- as.numeric((if (exists("inputs") && !is.null(inputs[["APMS_MARGINAL_LOO_THREADS"]])) inputs[["APMS_MARGINAL_LOO_THREADS"]] else ("16")))
        chain_of_each_row <- rep(seq_len(dim(trace_main)[2]), each = length(kept_iterations))
        iteration_of_each_row <- rep(kept_iterations, times = dim(trace_main)[2])
        ## (the marginal log-likelihood of every draw is always BayesMVP's Rcpp_marginal_log_lik_of_each_draw, all in C++: one block of
        ##  draws per thread with a workspace made once per thread, main.cpp and model_workspace.hpp; there is no R loop)
        theta_main_of_each_row <- sapply(seq_along(chain_of_each_row), function(row) as.numeric(trace_main[iteration_of_each_row[row], chain_of_each_row[row], ]))
        y_of_the_cpp <- y_fitted_order
        storage.mode(y_of_the_cpp) <- "integer"
        log_lik_marginal <- BayesMVP:::Rcpp_marginal_log_lik_of_each_draw("CLC_MVOP", theta_main_of_each_row, y_of_the_cpp, n_fresh, seed_value, n_processes_of_the_loo, model_args_rcpp)
        log_lik_marginal_first_200 <- log_lik_marginal
        if (n_fresh > 200) log_lik_marginal_first_200 <- BayesMVP:::Rcpp_marginal_log_lik_of_each_draw("CLC_MVOP", theta_main_of_each_row, y_of_the_cpp, 200, seed_value + 1, n_processes_of_the_loo, model_args_rcpp)
        cat("marginal log-likelihood of", ncol(theta_main_of_each_row), "draws computed in C++ on", n_processes_of_the_loo, "threads\n")
        ## (where any value that is not finite sits: which draws, of which chains and iterations, and how many people in each)
        ## (a value under -700 is the underflow of the Monte Carlo average of a person's likelihood, about log(1e-304), not a
        ##  likelihood: one such value gives that person an infinite importance weight and a Pareto k of Inf, so it is counted
        ##  with the values that are not finite and its draw is left out with them)
        not_finite_of_the_marginal_log_lik <- !is.finite(log_lik_marginal) | (log_lik_marginal < -700)
        if (any(not_finite_of_the_marginal_log_lik)) {
                rows_not_finite <- which(rowSums(not_finite_of_the_marginal_log_lik) > 0)
                cat("marginal log-likelihood not finite:", sum(not_finite_of_the_marginal_log_lik), "values (", sum(is.nan(log_lik_marginal)), "NaN,", sum(log_lik_marginal == -Inf, na.rm = TRUE), "-Inf) in",
                    length(rows_not_finite), "of", nrow(log_lik_marginal), "draws and", sum(colSums(not_finite_of_the_marginal_log_lik) > 0), "of", ncol(log_lik_marginal), "people\n")
                for (row in utils::head(rows_not_finite, 20)) cat("  draw", row, "chain", chain_of_each_row[row], "iteration", iteration_of_each_row[row], ":", sum(not_finite_of_the_marginal_log_lik[row, ]), "people not finite\n")
                ## (LOO takes no value that is not finite. When they sit in at most 1 draw in 100, those whole draws are left out of the
                ##  LOO, named above; with more than that the run stops, as the draws themselves are then in doubt)
                if (length(rows_not_finite) > 0.01 * nrow(log_lik_marginal)) stop("the marginal log-likelihood is not finite in more than 1 draw in 100: no LOO from it")
                ## (the relative efficiency of the LOO needs the same number of draws in every chain, so the iteration of each such draw
                ##  is left out of EVERY chain, not only of the chain it is not finite in)
                rows_not_finite <- which(iteration_of_each_row %in% unique(iteration_of_each_row[rows_not_finite]))
                cat("the iterations of those draws are left out of every chain,", length(rows_not_finite), "draws: the LOO is from", nrow(log_lik_marginal) - length(rows_not_finite), "draws\n")
                log_lik_marginal <- log_lik_marginal[-rows_not_finite, , drop = FALSE]
                log_lik_marginal_first_200 <- log_lik_marginal_first_200[-rows_not_finite, , drop = FALSE]
                chain_of_each_row <- chain_of_each_row[-rows_not_finite]
                iteration_of_each_row <- iteration_of_each_row[-rows_not_finite]
        }
        if (length(kept_iterations) > 0) {
                loo_marginal <- loo::loo(log_lik_marginal, r_eff = loo::relative_eff(exp(log_lik_marginal), chain_id = chain_of_each_row, cores = n_processes_of_the_loo), cores = n_processes_of_the_loo)   ## (on the threads of the LOO, not one: the PSIS of 7403 people is most of what was left of a LOO run)
                print(loo_marginal)
                ## (beside the fit's own LOO, from its log-lik trace, which conditions on the sampled nuisance values)
                file_of_the_own_loo <- sub("[.]rds$", "_loo.rds", marginal_loo_fit_path)
                if (file.exists(file_of_the_own_loo)) {
                        own_loo <- readRDS(file = file_of_the_own_loo)
                        if (!inherits(x = own_loo, what = "loo")) own_loo <- own_loo$loo
                        cat(sprintf("OWN LOO (log-lik trace): elpd %.1f (SE %.1f), p_loo %.1f | MARGINAL LOO: elpd %.1f (SE %.1f), p_loo %.1f\n",
                                    own_loo$estimates["elpd_loo", "Estimate"], own_loo$estimates["elpd_loo", "SE"], own_loo$estimates["p_loo", "Estimate"],
                                    loo_marginal$estimates["elpd_loo", "Estimate"], loo_marginal$estimates["elpd_loo", "SE"], loo_marginal$estimates["p_loo", "Estimate"]))
                }
                loo_marginal_first_200 <- if (n_fresh > 200) loo::loo(log_lik_marginal_first_200, r_eff = loo::relative_eff(exp(log_lik_marginal_first_200), chain_id = chain_of_each_row, cores = n_processes_of_the_loo), cores = n_processes_of_the_loo) else loo_marginal   ## (with 200 fresh values the two are the same matrix: the LOO is not worked out twice)
                cat(sprintf("MARGINAL LOO OVER THE FIRST %d FRESH VALUES: elpd %.1f (SE %.1f), p_loo %.1f | OVER ALL %d: elpd %.1f (SE %.1f), p_loo %.1f\n",
                            min(200, n_fresh), loo_marginal_first_200$estimates["elpd_loo", "Estimate"], loo_marginal_first_200$estimates["elpd_loo", "SE"], loo_marginal_first_200$estimates["p_loo", "Estimate"],
                            n_fresh, loo_marginal$estimates["elpd_loo", "Estimate"], loo_marginal$estimates["elpd_loo", "SE"], loo_marginal$estimates["p_loo", "Estimate"]))
                suffix_of_the_marginal_loo <- if (n_fresh == 200) "_marginal_loo.rds" else paste0("_marginal_loo_", n_fresh, "_fresh.rds")
                saveRDS(list(loo = loo_marginal, loo_over_the_first_200_fresh_values = loo_marginal_first_200, draws = nrow(log_lik_marginal), fresh_nuisance_values_per_draw = n_fresh,
                             log_lik_marginal = log_lik_marginal, log_lik_marginal_over_the_first_200_fresh_values = log_lik_marginal_first_200,
                             test_perm = test_perm_override_of_this_fit,
                             test_perm_recorded_by_the_fit = test_perm_recorded, test_perm_of_the_run = model_samples$test_perm,
                             iterations_of_the_fit_used = iterations_used_of_the_fit, largest_difference_from_bridgestan = largest_difference_from_bridgestan),
                        file = fn_name_beside_the_fit(marginal_loo_fit_path, suffix_of_the_marginal_loo))
                cat("MARGINAL LOO SAVED:", fn_name_beside_the_fit(marginal_loo_fit_path, suffix_of_the_marginal_loo), "\n")
        }
        output_dir <- file.path(script_dir_use, "what_the_marginal_LOO_runs_leave")   ## (the 2-iteration run's own outputs go here, out of the fits' folder)
        if (!dir.exists(output_dir)) dir.create(output_dir)
}
## (nested R-hat whenever there are more than 15 sampling chains: NicoStan groups the sampling chains by the burn-in chain each
##  started from, i.e. the superchains, from the starting-state mapping its sampler records)
## model_fit <- model_samples$summary(save_log_lik_trace = (save_log_lik == 1), compute_nested_rhat = FALSE, compute_transformed_parameters = (prior_only == 1))
model_fit <- model_samples$summary(save_log_lik_trace = (save_log_lik == 1), compute_nested_rhat = (n_chains_sampling > 15) && (simulated_dataset_path == ""), compute_transformed_parameters = (prior_only == 1))   ## (Se, Sp and the prevalences are generated quantities; the 32066 transformed parameters are summarised in prior-only fits and in fits with one correlation matrix per class, for each class's Omega)
t_sum <- proc.time()[["elapsed"]] - t_sum_start
t_total <- proc.time()[["elapsed"]] - t_start

## ---- PSIS-LOO (one person = one observation, no study level, so LOO-IC is valid here): the log-likelihood of every person at
##      every draw, then loo::loo with the relative efficiencies, saved beside the fit for the covariate ladder
if (save_log_lik == 1) {
        log_lik_trace <- model_fit$get_log_lik_trace()
        str(log_lik_trace)
        log_lik_draws <- NULL
        ## a built-in model (CLC_MVOP): one N x n_iter matrix per sampling chain (NicoStan classes.hpp:532, one column per
        ## iteration); a Stan model: an (N, n_iter, n_chains) array
        if (is.list(log_lik_trace) && length(log_lik_trace) > 0) {
                n_iter_of_the_log_lik <- ncol(log_lik_trace[[1]])
                log_lik_draws <- do.call(rbind, lapply(log_lik_trace, t))
                chain_id <- rep(seq_along(log_lik_trace), each = n_iter_of_the_log_lik)
        } else if (length(dim(log_lik_trace)) == 3) {
                log_lik_draws <- matrix(aperm(log_lik_trace, c(2, 3, 1)), ncol = dim(log_lik_trace)[1])
                chain_id <- rep(seq_len(dim(log_lik_trace)[3]), each = dim(log_lik_trace)[2])
        } else {
                print("NO LOG-LIKELIHOOD TRACE: get_log_lik_trace() returned nothing, so no LOO-IC for this fit (the fit is still saved below)")
        }
        if (!is.null(log_lik_draws)) {
                print(paste0("log-lik draws: ", nrow(log_lik_draws), " draws x ", ncol(log_lik_draws), " persons (N = ", stan_data$N, "), ",
                             sum(!is.finite(log_lik_draws)), " not finite"))
                saveRDS(list(log_lik_draws = log_lik_draws, chain_id = chain_id),
                        file = file.path(output_dir, paste0(run_tag, "_log_lik_draws.rds")))
                r_eff <- loo::relative_eff(exp(log_lik_draws), chain_id = chain_id)
                loo_fit <- loo::loo(log_lik_draws, r_eff = r_eff)
                print(loo_fit)
                saveRDS(loo_fit, file = file.path(output_dir, paste0(run_tag, "_loo.rds")))
        }
        rm(log_lik_trace, log_lik_draws)
}
summary_main <- model_fit$get_summary_main()
summary_tp <- model_fit$get_summary_transformed()
summary_gq <- model_fit$get_summary_generated_quantities()
divergences <- model_fit$get_divergences()
hmc_info <- model_fit$get_HMC_info()
all_traces <- model_fit$get_all_traces()
## ---- every draw of the fit, saved: the main parameters and the generated quantities, at every iteration of every sampling chain
##      (the transformed parameters are a deterministic function of the main parameters, so they follow from these draws), with
##      the burn-in chain (superchain) of each sampling chain in hmc_info$nested_rhat_grouping, for any later summary or nested R-hat
if ((simulated_dataset_path == "") || (test_order_given != "") || ((if (exists("inputs") && !is.null(inputs[["APMS_SAVE_THE_DRAWS_OF_A_SIM_FIT"]])) inputs[["APMS_SAVE_THE_DRAWS_OF_A_SIM_FIT"]] else ("0")) == "1")) {   ## (a simulation-study fit keeps only its summaries: its draws would be about 0.5 GB per seed; a fit of the reordering check, or one run with APMS_SAVE_THE_DRAWS_OF_A_SIM_FIT=1, keeps its draws)
        saveRDS( object = list( trace_params_main = all_traces$traces_as_arrays$trace_params_main,
                                trace_generated_quantities = all_traces$traces_as_arrays$trace_generated_quantities,
                                names_params_main = summary_main$parameter,
                                names_generated_quantities = summary_gq$parameter,
                                hmc_info = hmc_info,
                                ## (the fit's test order, and the families NicoStan moved into the ORIGINAL test order in these
                                ##  traces, so the marginal LOO puts exactly those back into the fitted order the C++ reads)
                                test_perm = model_fit$summary_object$summaries$HMC_info$test_perm,
                                parameter_families_re_indexed_into_original_test_order =
                                      model_fit$summary_object$summaries$HMC_info$parameter_families_re_indexed_into_original_test_order),
                 file = file.path(output_dir, paste0(run_tag, "_draws.rds")),
                 compress = FALSE)
        print(paste0("draws saved: ", file.path(output_dir, paste0(run_tag, "_draws.rds"))))
}
## ---- a simulation-study fit that may be topped up (APMS_SAVE_THE_ESTIMAND_DRAWS_TO set by the simulation): the draws of its
##      estimands only (one name a line in APMS_ESTIMAND_NAMES_FILE), [iteration, chain, estimand], about 1 MB per 500 iterations of
##      4 chains, which the simulation joins to the draws of its top-up (CLC_MVOP_sim_helpers.R) and deletes once the fit is kept
file_of_the_estimand_draws <- (if (exists("inputs") && !is.null(inputs[["APMS_SAVE_THE_ESTIMAND_DRAWS_TO"]])) inputs[["APMS_SAVE_THE_ESTIMAND_DRAWS_TO"]] else (""))
if (file_of_the_estimand_draws != "") {
        trace_gq_of_the_fit <- all_traces$traces_as_arrays$trace_generated_quantities
        estimands_in_the_trace <- intersect(readLines((if (exists("inputs") && !is.null(inputs[["APMS_ESTIMAND_NAMES_FILE"]])) inputs[["APMS_ESTIMAND_NAMES_FILE"]] else (""))), dimnames(trace_gq_of_the_fit)[[3]])
        saveRDS(list(draws = trace_gq_of_the_fit[, , estimands_in_the_trace, drop = FALSE], n_divergent = as.numeric(divergences$n_divs)),
                paste0(file_of_the_estimand_draws, ".being_written"))
        file.rename(paste0(file_of_the_estimand_draws, ".being_written"), file_of_the_estimand_draws)
        cat("estimand draws saved:", file_of_the_estimand_draws, "|", length(estimands_in_the_trace), "estimands\n")
        rm(trace_gq_of_the_fit)
}

fn_extract_chain_medians <- function( trace_arr,
                                      param_names,
                                      wanted_names) {

        out_list <- list()
        if (is.null(trace_arr)) {
                return(out_list)
        }
        dims_arr <- dim(trace_arr)
        if (length(dims_arr) != 3L) {
                return(out_list)
        }
        n_par <- length(param_names)
        par_dim <- which(dims_arr == n_par)
        if (length(par_dim) == 0L) {
                return(out_list)
        }
        par_dim <- par_dim[1L]
        for (nm in wanted_names) {
                idx <- match(nm, param_names)
                if (!is.na(idx) && (idx >= 1L) && (idx <= dims_arr[par_dim])) {
                        slice_mat <- if (par_dim == 1L) {
                                trace_arr[idx, , , drop = TRUE]
                        } else if (par_dim == 2L) {
                                trace_arr[, idx, , drop = TRUE]
                        } else {
                                trace_arr[, , idx, drop = TRUE]
                        }
                        if (is.matrix(slice_mat)) {
                                ch_dim <- if (nrow(slice_mat) <= ncol(slice_mat)) 1L else 2L
                                out_list[[nm]] <- apply(slice_mat, ch_dim, stats::median)
                        }
                }
        }
        return(out_list)

}

wanted_chain_params <- c( "prev_A_overall",
                          "prev_B_overall",
                          "pi_11_overall",
                          "Pr_B_given_A_overall",
                          "Pr_A_given_B_overall",
                          "log_OR_comorbid_overall",
                          "Se_without_the_other_condition_ord[1,10]",
                          "Sp_without_the_other_condition_ord[1,10]",
                          "Se_without_the_other_condition_ord[2,5]",
                          "Sp_without_the_other_condition_ord[2,5]",
                          "Se_without_the_other_condition_ord[3,10]",
                          "Sp_without_the_other_condition_ord[3,10]",
                          "Se_without_the_other_condition_ord[4,5]",
                          "Sp_without_the_other_condition_ord[4,5]")

chain_meds_gq <- fn_extract_chain_medians( trace_arr = all_traces$traces_as_arrays$trace_generated_quantities,
                                           param_names = summary_gq$parameter,
                                           wanted_names = wanted_chain_params)
chain_meds_tp <- fn_extract_chain_medians( trace_arr = all_traces$traces_as_arrays$trace_transformed_params,
                                           param_names = summary_tp$parameter,
                                           wanted_names = wanted_chain_params)
chain_meds_all <- c(chain_meds_gq, chain_meds_tp[setdiff(x = names(x = chain_meds_tp), y = names(x = chain_meds_gq))])
per_chain_medians_mat <- if (length(x = chain_meds_all) > 0L) {
        do.call(what = cbind, args = chain_meds_all)
} else {
        NULL
}

all_sum <- dplyr::bind_rows(as.data.frame(x = summary_main, check.names = FALSE), as.data.frame(x = summary_tp, check.names = FALSE), as.data.frame(x = summary_gq, check.names = FALSE))
active_rows <- is.finite(x = all_sum$sd) & (all_sum$sd > 0.0) & is.finite(x = all_sum$Rhat)
max_rhat_all <- if (any(active_rows)) max(all_sum$Rhat[active_rows]) else NA_real_
min_ess_all <- if (any(active_rows)) min(all_sum$n_eff[active_rows]) else NA_real_

key_params <- c( "prev_A_overall",
                 "prev_B_overall",
                 "pi_00_overall",
                 "pi_10_overall",
                 "pi_01_overall",
                 "pi_11_overall",
                 "Pr_B_given_A_overall",
                 "Pr_A_given_B_overall",
                 "log_OR_comorbid_overall",
                 "OR_comorbid_overall",
                 "p_refA_pos_overall",
                 "p_refB_pos_overall",
                 "p_ref_both_pos_overall",
                 "Pr_diagnosed_B_given_diagnosed_A_overall",
                 "Pr_diagnosed_A_given_diagnosed_B_overall",
                 "mu_logit_A",
                 "mu_logit_B",
                 "sigma_logit_A",
                 "sigma_logit_B",
                 "log_OR")
key_df <- all_sum[
        all_sum$parameter %in% key_params,
        c("parameter", "mean", "sd", "2.5%", "50%", "97.5%", "n_eff", "Rhat"),
        drop = FALSE
]

source(file = file.path(script_dir_use, "R_locked_APMS_middle_bands.R"))
locked_bands <- fn_get_locked_APMS_middle_bands()
se_sp_names <- character(length = 0L)
for (t_ord in seq_len(length.out = stan_data$n_ordinal_tests)) {
        band_k <- locked_bands$by_index[[ordinal_tests_of_the_fit[t_ord]]]   ## the test of ordinal slot t_ord (the screens only, with perfect references)
        for (k_thr in band_k) {
                se_sp_names <- c( se_sp_names,
                                  sprintf(fmt = "Se_without_the_other_condition_ord[%d,%d]", t_ord, k_thr),
                                  sprintf(fmt = "Se_with_the_other_condition_ord[%d,%d]", t_ord, k_thr),
                                  sprintf(fmt = "Sp_without_the_other_condition_ord[%d,%d]", t_ord, k_thr),
                                  sprintf(fmt = "Sp_with_the_other_condition_ord[%d,%d]", t_ord, k_thr),
                                  sprintf(fmt = "Se_overall_ord[%d,%d,%d]", stan_data$n_pops + 1L, t_ord, k_thr),
                                  sprintf(fmt = "Sp_overall_ord[%d,%d,%d]", stan_data$n_pops + 1L, t_ord, k_thr))
        }
}
se_sp_df <- all_sum[
        all_sum$parameter %in% se_sp_names,
        c("parameter", "mean", "sd", "2.5%", "50%", "97.5%", "n_eff", "Rhat"),
        drop = FALSE
]

##
## ---- the probit gaps at the prior cutoffs (the model's generated quantities gap_Se_at_chosen_cutoffs / gap_Sp_at_chosen_cutoffs:
##      probit Pr(positive) with minus without the other condition), next to their prior
##
gap_names <- sprintf(fmt = "gap_%s_at_chosen_cutoffs[%d,%d]", priors_gap$acc, priors_gap$test, priors_gap$cut)
gap_df <- all_sum[match(gap_names, all_sum$parameter), c("parameter", "mean", "sd", "2.5%", "50%", "97.5%", "n_eff", "Rhat"), drop = FALSE]
gap_df$score <- priors_gap$score
if (Se_Sp_prior_on_marginal == 1) {
        gap_df$prior_mean <- priors_gap[[paste0("gap_mean_", gap_set)]]
        gap_df$prior_sd <- priors_gap[[paste0("gap_sd_", gap_set)]]
}

## the same gap at every threshold of every test (gap_Se_ord / gap_Sp_ord [test, k], k = score >= k)
gap_all_df <- all_sum[grepl(pattern = "^gap_S[ep]_ord\\[", x = all_sum$parameter) & (all_sum$sd > 0), c("parameter", "mean", "sd", "2.5%", "50%", "97.5%", "n_eff", "Rhat"), drop = FALSE]

##
## ---- Clinical prior-only gaps across the locked middle bands -----------------------------------------------------------------------
##
clinical_gap_band_df <- NULL
if (clinical_gap_prior_only) {
        without_names <- grep("^S[ep]_without_the_other_condition_ord", se_sp_names, value = TRUE)
        band_gap_names <- sub("^([[:alpha:]]+)_without_the_other_condition_ord", "gap_\\1_ord", without_names)
        with_names <- sub("_without_the_other_condition_ord", "_with_the_other_condition_ord", without_names)
        marginal_names <- sub("_without_the_other_condition_ord\\[",
                            paste0("_overall_ord[", stan_data$n_pops + 1L, ","),
                            without_names)
        band_index <- match(band_gap_names, all_sum$parameter)
        gap_draws <- all_traces$traces_as_arrays$trace_generated_quantities
        gap_index <- match(band_gap_names, dimnames(gap_draws)$parameters)
        if (anyNA(band_index) || anyNA(gap_index)) {
                warning("The prior-only output does not cover every locked clinical gap.")
        }
        clinical_gap_band_df <- all_sum[band_index,
                                        c("parameter", "2.5%", "50%", "97.5%", "n_eff", "n_eff_tail",
                                          "n_eff_sd", "Rhat"),
                                        drop = FALSE]
        clinical_gap_band_df$parameter <- band_gap_names
        clinical_gap_band_df$prob_gap_positive <- rep(NA_real_, length(gap_index))
        for (row in seq_along(gap_index)) {
                index <- gap_index[row]
                if (!is.na(index)) clinical_gap_band_df$prob_gap_positive[row] <- mean(x = gap_draws[, , index] > 0)
        }
        clinical_gap_band_df$gap_prior_mean <- NA_real_
        clinical_gap_band_df$gap_prior_sd <- NA_real_
        class_D <- model_args_list$class_D
        for (r in seq_len(nrow(priors_gap))) {
                t_ord <- priors_gap$test[r]
                condition <- stan_data$test_condition[t_ord]
                ## (binary references (APMS_BINARY_REFERENCES, APMS_PERFECT_REFERENCES): the ordinal slots 1 and 2 are the screens, tests
                ##  3 and 4, and chosen_cutoffs / the gap priors hold those slots only (above, :786-790); the references have no ordinal gap)
                if (stan_data$n_binary_tests == 2L) {
                        if (t_ord <= 2L) next
                        t_ord <- t_ord - 2L
                }
                j <- priors_gap$cut[r]
                acc <- priors_gap$acc[r]
                class_pair <- which(class_D[, condition] == as.integer(acc == "Se"))
                scores <- stan_data$chosen_cutoffs[class_pair, t_ord, j]
                if (length(scores) != 2L || length(unique(scores)) != 1L) {
                        warning("The clinical gap does not have a common cut-off across its two classes.")
                        next
                }
                name <- paste0("gap_", acc, "_ord[", t_ord, ",", scores[1L], "]")
                row <- match(name, band_gap_names)
                if (is.na(row)) next
                acc_index <- if (acc == "Se") 1L else 2L
                clinical_gap_band_df[row, "gap_prior_mean"] <- stan_data$prior_Se_Sp_gap_link_mean_SD[
                        t_ord, j, acc_index, 1L]
                clinical_gap_band_df[row, "gap_prior_sd"] <- stan_data$prior_Se_Sp_gap_link_mean_SD[
                        t_ord, j, acc_index, 2L]
        }
        for (stat in c("2.5%", "50%", "97.5%")) {
                clinical_gap_band_df[[paste0("without_", stat)]] <- all_sum[[stat]][
                        match(without_names, all_sum$parameter)]
                clinical_gap_band_df[[paste0("with_", stat)]] <- all_sum[[stat]][
                        match(with_names, all_sum$parameter)]
                clinical_gap_band_df[[paste0("marginal_", stat)]] <- all_sum[[stat]][
                        match(marginal_names, all_sum$parameter)]
        }
}

interest_prev_names <- c( "prev_A_overall",
                          "prev_B_overall",
                          "pi_00_overall",
                          "pi_10_overall",
                          "pi_01_overall",
                          "pi_11_overall",
                          "Pr_B_given_A_overall",
                          "Pr_A_given_B_overall",
                          "log_OR_comorbid_overall",
                          "OR_comorbid_overall")
interest_df <- all_sum[
        all_sum$parameter %in% c(interest_prev_names, se_sp_names),
        c("parameter", "n_eff", "Rhat"),
        drop = FALSE
]
interest_df <- interest_df[
        is.finite(x = interest_df$n_eff) & is.finite(x = interest_df$Rhat),
        ,
        drop = FALSE
]
worst_idx <- if (nrow(x = interest_df) > 0L) which.min(x = interest_df$n_eff) else NA_integer_
min_ess_interest <- if (!is.na(x = worst_idx)) as.numeric(x = interest_df$n_eff[worst_idx]) else NA_real_
worst_param_interest <- if (!is.na(x = worst_idx)) as.character(x = interest_df$parameter[worst_idx]) else "NA"
max_rhat_interest <- if (nrow(x = interest_df) > 0L) max(interest_df$Rhat) else NA_real_
## (the nested R-hat of the same quantities: the one to report with more than 15 sampling chains)
nrhat_interest <- if ("n_Rhat" %in% names(all_sum)) all_sum$n_Rhat[all_sum$parameter %in% c(interest_prev_names, se_sp_names)] else NA_real_
nrhat_interest <- nrhat_interest[is.finite(x = nrhat_interest)]
max_nrhat_interest <- if (length(x = nrhat_interest) > 0L) max(nrhat_interest) else NA_real_
print(paste0("max R-hat (interest) = ", round(max_rhat_interest, 4), "; max nested R-hat (interest) = ", round(max_nrhat_interest, 4)))
min_iter_for_1000 <- if (is.finite(x = min_ess_interest) && (min_ess_interest > 0.0)) {
        as.integer(x = ceiling(x = n_iter * (1000.0 / min_ess_interest)))
} else {
        NA_integer_
}
total_divs_int <- if (!is.null(x = divergences[["n_divs"]])) {
        as.integer(x = divergences[["n_divs"]])
} else {
        as.integer(x = sum(divergences$n_div))
}

out_rds_path <- file.path(output_dir, paste0(run_tag, ".rds"))
out_txt_path <- file.path(output_dir, paste0(run_tag, "_report.txt"))

fit_to_save <- list( run_tag = run_tag,
                        config_name = config_name,
                        corr_mode = corr_mode,
                        use_label_constraint = use_label_constraint,
                        timing = list( init_sec = t_init,
                                       sample_sec = t_samp,
                                       summary_sec = t_sum,
                                       total_sec = t_total),

                        interest_diagnostics = list( min_ess_interest = min_ess_interest,
                                                     worst_param_interest = worst_param_interest,
                                                     max_rhat_interest = max_rhat_interest,
                                                     max_nrhat_interest = max_nrhat_interest,
                                                     min_iter_for_1000 = min_iter_for_1000),
                        hmc_info = hmc_info,
                        ## the test order of the fit: fitted slot j holds original test test_perm[j] (the sampler's
                        ## coordinates, e.g. beta_vec of a NicoStan without the CLC_MVOP re-indexing, are in this order)
                        test_perm = model_fit$summary_object$summaries$HMC_info$test_perm,
                        divergences = divergences,
                        per_chain_medians = per_chain_medians_mat,
                        summary_main = summary_main,
                        summary_transformed = summary_tp,
                        summary_generated_quantities = summary_gq,
                        clinical_gap_band = clinical_gap_band_df,
                        stan_data = stan_data)
## (beta_vec into the original test order, with the fit's test_perm: the sampler's beta_vec is in the fit's own test order)
source(file.path(script_dir_use, "R_fn_put_a_CLC_fit_in_the_original_test_order.R"))
fit_to_save <- fn_put_a_CLC_fit_in_the_original_test_order(fit = fit_to_save, test_perm_of_the_fit = fit_to_save$test_perm)
## (a fit of the simulation study keeps its dataset's rows and seed, not the whole Stan data: X alone is 4 x 4 x N x 49 numbers)
if (simulated_dataset_path != "") {
        if (test_order_given == "") fit_to_save$stan_data <- list(N = stan_data$N, n_tests = stan_data$n_tests, n_covs_per_outcome = stan_data$n_covs_per_outcome, is_perfect_ref = stan_data$is_perfect_ref,
                                                                  n_pops = stan_data$n_pops, pop_weight = stan_data$pop_weight)   ## (a fit of the reordering check keeps its whole Stan data, for its marginal LOO)
        fit_to_save$simulated_dataset <- list(path = simulated_dataset_path, seed = simulated_dataset$seed, drawn_rows = drawn_rows)
}
saveRDS(object = fit_to_save, file = out_rds_path)

chain_spread_lines <- character(length = 0L)
if (!is.null(x = per_chain_medians_mat)) {
        spread_df <- data.frame( parameter = colnames(x = per_chain_medians_mat),
                                 chain_min = apply( X = per_chain_medians_mat,
                                                    MARGIN = 2L,
                                                    FUN = min),
                                 chain_q25 = apply( X = per_chain_medians_mat,
                                                    MARGIN = 2L,
                                                    FUN = stats::quantile,
                                                    probs = 0.25),
                                 chain_med = apply( X = per_chain_medians_mat,
                                                    MARGIN = 2L,
                                                    FUN = stats::median),
                                 chain_q75 = apply( X = per_chain_medians_mat,
                                                    MARGIN = 2L,
                                                    FUN = stats::quantile,
                                                    probs = 0.75),
                                 chain_max = apply( X = per_chain_medians_mat,
                                                    MARGIN = 2L,
                                                    FUN = max),
                                 row.names = NULL,
                                 check.names = FALSE)
        chain_spread_lines <- c("", "PER-CHAIN MEDIAN SPREAD:", utils::capture.output(print(x = spread_df, row.names = FALSE)))
}

report_lines <- c(sprintf(fmt = "RUN: %s", run_tag), sprintf(fmt = "TIME: total=%.2fs | init=%.2fs | sample=%.2fs | summary=%.2fs", t_total, t_init, t_samp, t_sum), sprintf( fmt = "HMC: eps_main=%.5f | tau_main=%.4f | burnin=%dx%d | sampling=%dx%d",
                                                                                                                                                                              hmc_info$eps_main,
                                                                                                                                                                              hmc_info$tau_main,
                                                                                                                                                                              hmc_info$n_chains_burnin,
                                                                                                                                                                              hmc_info$n_burnin,
##                                                                                                                                                                              n_threads_WCP_burnin,
##                                                                                                                                                                              num_chunks_burnin,
                                                                                                                                                                              hmc_info$n_chains_sampling,
                                                                                                                                                                              hmc_info$n_iter
                                                                                                                                                                              ), sprintf( fmt = "INTEREST(Se,Sp,prev): min_ESS=%.1f (%s) | max_Rhat=%.4f | est_min_iter_for_1000=%d | total_divs=%d",
                                                                                                                                                                                                                min_ess_interest,
                                                                                                                                                                                                                worst_param_interest,
                                                                                                                                                                                                                max_rhat_interest,
                                                                                                                                                                                                                min_iter_for_1000,
                                                                                                                                                                                                                total_divs_int), sprintf(fmt = "ALL_PARAMS: max_Rhat=%.4f | min_ESS=%.1f", max_rhat_all, min_ess_all), "", "KEY ESTIMANDS:", utils::capture.output(print(x = key_df, row.names = FALSE)), "", "CLINICAL CUTOFF SE/SP:", utils::capture.output(print(x = se_sp_df, row.names = FALSE)), "", "PROBIT GAPS AT THE PRIOR CUTOFFS (with minus without the other condition; test 1 = ADOS-4, 2 = SCID-II, 3 = AQ-20, 4 = BPD screen):", utils::capture.output(print(x = gap_df, row.names = FALSE, digits = 3)), "", "PROBIT GAPS AT EVERY THRESHOLD (gap_Se_ord / gap_Sp_ord [test, k]):", utils::capture.output(print(x = gap_all_df, row.names = FALSE, digits = 3)), chain_spread_lines)
if (!is.null(clinical_gap_band_df)) {
        report_lines <- c(report_lines,
                          "",
                          "CLINICAL PRIOR-ONLY GAPS AND SE / SP OVER THE LOCKED MIDDLE BANDS:",
                          utils::capture.output(print(x = clinical_gap_band_df, row.names = FALSE, digits = 3)))
}
writeLines(text = report_lines, con = out_txt_path)
cat(paste(report_lines, collapse = "\n"), "\n")
cat(sprintf(fmt = "Saved RDS: %s\nSaved report: %s\n", out_rds_path, out_txt_path))











