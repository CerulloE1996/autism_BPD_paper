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
                        APMS_2LC_PRIOR_ONLY = NULL,
                        APMS_2LC_CLC_FIT_FILE = NULL,
                        APMS_2LC_CI = NULL)
}

options(warning.length = 8170)
condition <- (if (exists("inputs") && !is.null(inputs[["APMS_2LC_CONDITION"]])) inputs[["APMS_2LC_CONDITION"]] else (""))
if (!(condition %in% c("autism", "BPD"))) stop("APMS_2LC_CONDITION must be autism or BPD")
if ((if (exists("inputs") && !is.null(inputs[["APMS_2LC_N_CHAINS_SAMPLING"]])) inputs[["APMS_2LC_N_CHAINS_SAMPLING"]] else ("")) == "" || (if (exists("inputs") && !is.null(inputs[["APMS_2LC_N_ITER"]])) inputs[["APMS_2LC_N_ITER"]] else ("")) == "") stop("APMS_2LC_N_CHAINS_SAMPLING and APMS_2LC_N_ITER must be set")
n_chains_sampling <- as.integer((if (exists("inputs") && !is.null(inputs[["APMS_2LC_N_CHAINS_SAMPLING"]])) inputs[["APMS_2LC_N_CHAINS_SAMPLING"]] else ("")))
n_iter <- as.integer((if (exists("inputs") && !is.null(inputs[["APMS_2LC_N_ITER"]])) inputs[["APMS_2LC_N_ITER"]] else ("")))
library_T5 <- .libPaths()[1]
.libPaths(c(library_T5, .libPaths()))
library(NicoStan)
library(BayesMVP)
cat("NicoStan loaded from", getNamespaceInfo("NicoStan", "path"), "| BayesMVP loaded from", getNamespaceInfo("BayesMVP", "path"), "\n")
if (getNamespaceInfo("BayesMVP", "path") != file.path(library_T5, "BayesMVP")) stop("BayesMVP is not T5's")
output_dir <- "real_APMS_CLC_MVOP_fits"
## (APMS_2LC_PRIOR_ONLY = 0: the full model on the data of the CLC fit APMS_2LC_CLC_FIT_FILE (in real_APMS_CLC_MVOP_fits), its rows,
##  y and priors, e.g. model (13)'s fit on the 7,403 respondents for DGM 3; 1 or unset: the prior-only check on the CLC prior-only fit)
prior_only_of_this_fit <- ((if (exists("inputs") && !is.null(inputs[["APMS_2LC_PRIOR_ONLY"]])) inputs[["APMS_2LC_PRIOR_ONLY"]] else ("")) != "0")
file_of_the_CLC_prior_only_fit <- if ((if (exists("inputs") && !is.null(inputs[["APMS_2LC_CLC_FIT_FILE"]])) inputs[["APMS_2LC_CLC_FIT_FILE"]] else ("")) != "") file.path(output_dir, (if (exists("inputs") && !is.null(inputs[["APMS_2LC_CLC_FIT_FILE"]])) inputs[["APMS_2LC_CLC_FIT_FILE"]] else (""))) else file.path(output_dir, paste0("CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N100_iter500_chains48_prior_only_no_pooling_",
                                                               "LKJ_8_4_4_4_mainlib_num1_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_",
                                                               "marginal_priors_modern_ClinGaps.rds"))
CLC_fit <- readRDS(file = file_of_the_CLC_prior_only_fit)
s <- CLC_fit$stan_data
##
## ---- the tests and the CLC classes of this condition
tests <- which(s$test_condition == (if (condition == "autism") 1 else 2))
CLC_classes <- if (condition == "autism") c(1, 2) else c(1, 3)
n_tests <- length(tests)
n_class <- 2
N <- s$N
if (prior_only_of_this_fit && (N != 100)) stop("the CLC prior-only fit is not on 100 rows")
n_cat_per_ord_test <- s$n_cat_per_ord_test[tests]
cat("condition", condition, "| tests", tests, "| CLC classes", CLC_classes, "| categories", n_cat_per_ord_test, "| thresholds", s$n_thr_per_ord_test[tests], "\n")
##
## ---- y: the CLC's y is already 1-based (1..n_cat, -1 = missing), as the LC_MVOP's (CLC_MVOP_lp_grad_MD_AD_fns.hpp:934-941,
##      MVOP_lp_grad_MD_AD_fns.hpp:260-261), so it is taken as it is
y <- s$y[, tests, drop = FALSE]
## (a missing result stays -1: the LC_MVOP's C++ takes it by the GHK method, and its skeleton's y now takes -1, as the CLC_MVOP's)
##
## ---- the covariates and their priors of each class: the CLC class's own
K <- s$n_covs_per_outcome[CLC_classes[1], tests[1]]
if (any(s$n_covs_per_outcome[CLC_classes, tests] != K)) stop("the covariates differ across the classes and tests")
X <- lapply(X = seq_len(n_class), FUN = function(class_index) {
        lapply(X = seq_len(n_tests), FUN = function(test_index) matrix(s$X[CLC_classes[class_index], tests[test_index], , 1:K], nrow = N, ncol = K))
})
prior_coeffs_mean_mat <- lapply(X = seq_len(n_class), FUN = function(class_index) matrix(s$prior_beta_mean[CLC_classes[class_index], 1:K, tests], nrow = K, ncol = n_tests))
prior_coeffs_sd_mat <- lapply(X = seq_len(n_class), FUN = function(class_index) matrix(s$prior_beta_sd[CLC_classes[class_index], 1:K, tests], nrow = K, ncol = n_tests))
if (any(abs(s$baseline_case[CLC_classes, tests, 1] - 1) > 0) || any(s$baseline_case[CLC_classes, tests, 2:K] != 0)) stop("the CLC's baseline case is not the intercept alone")
##
model_args_list <- list( y = y,
                         n_tests = n_tests,
                         n_class = n_class,
                         N = N,
                         X = X,
                         n_cat_per_ord_test = n_cat_per_ord_test,
                         n_pops = s$n_pops,
                         pop = s$pop,
                         prior_prev_a = rep(1.0, s$n_pops),
                         prior_prev_b = rep(1.0, s$n_pops),
                         prior_coeffs_mean_mat = prior_coeffs_mean_mat,
                         prior_coeffs_sd_mat = prior_coeffs_sd_mat,
                         prior_dirichlet_alpha = s$prior_dirichlet_alpha[CLC_classes, 1:max(n_cat_per_ord_test), tests, drop = FALSE],
                         prior_LKJ = matrix(c(9.0, 5.0), ncol = 1),
                         lkj_cholesky_eta = matrix(c(9.0, 5.0), ncol = 1),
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
seed_value <- 123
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
model_args_list <- init_object$model_args_list
if (isTRUE(model_args_list$prior_only) != prior_only_of_this_fit) stop("the prior-only switch is not as asked")
##
n_chains_burnin <- 4
n_corrs <- n_tests * (n_tests - 1) / 2
n_thresholds_total <- sum(model_args_list$n_thr_per_ord_test)
fn_cutpoint_to_unconstrained <- function(x) {
        z <- 2 * (x - model_args_list$C_raw_lower) / (model_args_list$C_raw_upper - model_args_list$C_raw_lower) - 1
        atanh(pmin(pmax(z, -0.999), 0.999))
}
set.seed(seed_value)
init_lists_per_chain <- lapply(X = seq_len(n_chains_burnin), FUN = function(chain) {
        list( u_raw = matrix(stats::rnorm(n = n_tests * N, mean = 0.0, sd = 0.01), ncol = n_tests, nrow = N),
              Omega_unconstrained_vec = rep(list(rep(0.001, n_corrs)), n_class),
              beta = rep(list(matrix(0.0, nrow = K, ncol = n_tests)), n_class),
              p_raw = array(rep(atanh(2 * 0.05 - 1), s$n_pops)),
              C_unc_vec = rep(list(rep(fn_cutpoint_to_unconstrained(-2.0), n_thresholds_total)), n_class))
})
model_obj <- BayesMVP::MVP_model$new( Model_type = "LC_MVOP",
                                      model_args_list = model_args_list,
                                      sample_nuisance = TRUE)
n_burnin <- 500
n_adapt <- as.integer(x = n_burnin - round(x = n_burnin / 10.0))
model_samples <- model_obj$sample( init_lists_per_chain = init_lists_per_chain,
                                   seed = seed_value,
                                   stream = seed_value,
                                   parallel_method = "RcppParallel",
                                   n_chains_burnin = n_chains_burnin,
                                   n_threads_WCP_burnin = 1,
                                   n_chains_sampling = n_chains_sampling,
                                   n_superchains = 4,
                                   n_threads_WCP_sampling = 1,
                                   choose_num_chunks_and_n_threads_WCP_with_Paper_1_algorithm = TRUE,
                                   time_the_layout_choice = FALSE,
                                   max_threads = n_chains_sampling,
                                   n_burnin = n_burnin,
                                   n_adapt = n_adapt,
                                   n_iter = n_iter,
                                   adapt_delta = 0.80,
                                   learning_rate = 0.0375,
                                   eps_initial = NULL,
                                   eps_initial_iter = NULL,
                                   sample_nuisance = TRUE,
                                   diffusion_HMC = TRUE,
                                   diffusion_HMC_integrator = "kick_flow_kick",
                                   partitioned_HMC = FALSE,
                                   burnin_algorithm = "SNAPER",
                                   burnin_schedule = "automatic",
                                   clip_iter = 70L,
                                   clip_iter_tau = 200L,
                                   n_refresh = as.integer(x = round(x = n_burnin / 20.0)),
                                   tau_mult = 1.60,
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
                                   max_L = 1024,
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
                                   reorder_cols_MVP = FALSE,
                                   debug = FALSE,
                                   store_log_lik_trace = FALSE,
                                   run_in_fresh_R_process = FALSE)
model_fit <- model_samples$summary(save_log_lik_trace = FALSE, compute_nested_rhat = TRUE, compute_transformed_parameters = TRUE)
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
min_ess <- min(c(summary_main$n_eff, summary_gq$n_eff), na.rm = TRUE)
cat("min ESS (main parameters and generated quantities):", min_ess, "\n")
print(table_of_the_Se_Sp)
run_tag <- if (prior_only_of_this_fit) paste0("LC_MVOP_2LC_", condition, "_prior_only_N100_iter", n_iter, "_chains", n_chains_sampling, "_priors_of_the_CLC_model_13_prior_only") else paste0("LC_MVOP_2LC_", condition, "_real_APMS_N", N, "_iter", n_iter, "_chains", n_chains_sampling, "_data_and_priors_of_the_CLC_model_13", if (conditional_independence) "_CI" else "")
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
