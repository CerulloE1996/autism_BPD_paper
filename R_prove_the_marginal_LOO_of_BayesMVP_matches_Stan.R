## The LOO of a BayesMVP multivariate probit the usual way (MCMC with the test reordering OFF, loo on its own log-likelihood
## trace), against the LOO from each person's likelihood averaged over fresh Uniform(0, 1) nuisance values (BayesMVP's own C++,
## Rcpp_wrapper_fn_lp_grad), the latter from a second, separate MCMC run with the reordering ON (as the CLC fits are run).
## Simulated data: two binary tests, test 1 missing for 80% of people, test 2 always observed; beta ~ N(0, 5), LKJ(2).
## 180 chains in each run, one run at a time, nothing else on the HPC.
##
## REORDER_CHECK_MODEL_TYPE = MVP, MVOP, LC_MVP or LC_MVOP (unset = the proof above): the test reordering of that built-in model
## checked end to end instead (CLC_MVOP is checked through its own runner): the same simulated data fitted twice through sample(),
## once in the original test order (reorder_cols_MVP = TRUE, test_perm_override = 1:n_tests) and once with every test moved one
## slot (test_perm_override = c(2:n_tests, 1)), then
##   (1) every summarised quantity (main, transformed, generated) compared by name between the two runs: a family that reports in
##       the ORIGINAL test order must agree within Monte Carlo error (|median difference| / sqrt(MCSE_1^2 + MCSE_2^2) <= 4); a
##       family that reports in the FITTED order will not;
##   (2) the LOO from the likelihood averaged over fresh nuisance values, as above, with the draws put back on the C++'s
##       unconstrained scale by the model's own param_unconstrain: the likelihood does not depend on the test order, so the two
##       elpds must agree.
## Its data and model arguments are those of time_AVX_benchmark_with_Paper_1_checks_of_each_BayesMVP_model_N_and_math_backend.R
## (lines 68-130): the COVID-19 binary data (6 tests) for MVP and LC_MVP at N = 500, the mixed binary / ordinal data (1 binary and
## 2 ordinal tests, 28 and 31 categories) for MVOP and LC_MVOP at N = 1000, data seed 123 (its line 39); 16 sampling chains (run as
## its own user unit with APMS_N_CHAINS_SAMPLING=16 in its environment, so the CLC drivers count its 16 threads).
## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( REORDER_CHECK_MODEL_TYPE = NULL)
}

.libPaths(c(.libPaths()[1], .libPaths()))
suppressMessages({ library(BayesMVP); library(loo) })
reorder_check_model_type <- (if (exists("inputs") && !is.null(inputs[["REORDER_CHECK_MODEL_TYPE"]])) inputs[["REORDER_CHECK_MODEL_TYPE"]] else (""))
if (reorder_check_model_type == "") {
folder <-"proof_that_the_marginal_LOO_of_BayesMVP_matches_Stan"
if (!dir.exists(folder)) dir.create(folder)
set.seed(1)
N <- 2000
n_tests <- 2
true_mu <- c(-0.3, 0.2)
true_rho <- 0.6
z <- cbind(rnorm(N), rnorm(N))
z[, 2] <- true_rho * z[, 1] + sqrt(1 - true_rho^2) * z[, 2]
y <- (sweep(z, 2, true_mu, "+") > 0) * 1
y[runif(N) > 0.2, 1] <- -1
cat("people with test 1:", sum(y[, 1] >= 0), "of", N, "\n")
X <- list(list(matrix(1, N, 1), matrix(1, N, 1)))
model_args_list <- list(N = N, n_tests = n_tests, y = y, n_covariates_per_outcome_mat = matrix(1, 1, n_tests), num_chunks = 1, X = X, lkj_cholesky_eta = 2, corr_force_positive = FALSE,
                        prior_coeffs_mean_mat = list(array(0, dim = c(1, n_tests))), prior_coeffs_sd_mat = list(array(5, dim = c(1, n_tests))))
init <- list(u_raw = array(0.01, dim = c(N, n_tests)), Omega_unconstrained_vec = array(0.01, dim = c(1, 1)), beta = list(matrix(0, nrow = 1, ncol = n_tests)))   ## (the parameters of MVP_bin_cpp_skeleton.stan)
n_burnin_chains_of_BayesMVP <- 4   ## (the most BayesMVP burns in with, as in the CLC runner)
##
## ---- one MCMC run: the fit, its own LOO, and the LOO from the likelihood averaged over fresh nuisance values
fn_one_run <- function(reorder, seed) {
        model_obj <- BayesMVP::MVP_model$new(Model_type = "MVP", model_args_list = model_args_list, sample_nuisance = TRUE)
        model_samples <- model_obj$sample(init_lists_per_chain = rep(list(init), n_burnin_chains_of_BayesMVP), seed = seed, parallel_method = "RcppParallel",
                                          n_chains_burnin = n_burnin_chains_of_BayesMVP, n_chains_sampling = 180, n_superchains = 4, n_threads_WCP_sampling = 1,
                                          n_threads_WCP_burnin = 1, num_chunks_burnin = 1, num_chunks_sampling = 1, choose_num_chunks_and_n_threads_WCP_with_Paper_1_algorithm = FALSE,
                                          n_burnin = 500, n_iter = 100, adapt_delta = 0.80, learning_rate = 0.05, sample_nuisance = TRUE, nuisance_to_track = "none",
                                          reorder_cols_MVP = reorder)
        model_fit <- model_samples$summary(save_log_lik_trace = TRUE, compute_generated_quantities = FALSE)
        print(model_fit$get_summary_main())
        log_lik_trace <- model_fit$get_log_lik_trace()
        log_lik_own <- do.call(rbind, lapply(log_lik_trace, t))
        chain_own <- rep(seq_along(log_lik_trace), each = ncol(log_lik_trace[[1]]))
        loo_own <- loo::loo(log_lik_own, r_eff = loo::relative_eff(exp(log_lik_own), chain_id = chain_own))
        trace_main <- model_fit$get_all_traces()$traces_as_arrays$trace_params_main
        model_args_rcpp <- model_obj$init_object$Model_args_as_Rcpp_List
        if (is.null(model_args_rcpp)) model_args_rcpp <- model_samples$init_object$Model_args_as_Rcpp_List
        if (is.null(model_args_rcpp)) stop("no Model_args_as_Rcpp_List on the model object")
        kept_iterations <- round(seq(1, dim(trace_main)[1], length.out = 6))
        n_fresh <- 200
        log_lik_fresh <- matrix(NA_real_, nrow = length(kept_iterations) * dim(trace_main)[2], ncol = N)
        chain_fresh <- integer(nrow(log_lik_fresh))
        row <- 0
        for (ch in seq_len(dim(trace_main)[2])) for (it in kept_iterations) {
                row <- row + 1
                chain_fresh[row] <- ch
                per_fresh <- matrix(NA_real_, nrow = n_fresh, ncol = N)
                for (m in seq_len(n_fresh)) {
                        out <- BayesMVP:::Rcpp_wrapper_fn_lp_grad(Model_type = "MVP", force_autodiff = FALSE, force_PartialLog = FALSE, multi_attempts = FALSE,
                                                                  theta_main_vec = as.numeric(trace_main[it, ch, ]), theta_us_vec = qnorm(runif(N * n_tests)), y = y,
                                                                  grad_option = "none", Model_args_as_Rcpp_List = model_args_rcpp)
                        per_fresh[m, ] <- tail(as.numeric(out), N)
                }
                top <- apply(per_fresh, 2, max)
                log_lik_fresh[row, ] <- top + log(colMeans(exp(sweep(per_fresh, 2, top, "-"))))
        }
        loo_fresh <- loo::loo(log_lik_fresh, r_eff = loo::relative_eff(exp(log_lik_fresh), chain_id = chain_fresh))
        return(list(loo_own = loo_own, loo_fresh = loo_fresh))
}
run_reordering_off <- fn_one_run(reorder = FALSE, seed = 1)
run_reordering_on <- fn_one_run(reorder = TRUE, seed = 2)
##
## ---- the LOOs side by side
fn_row <- function(label, l) data.frame(LOO = label, elpd_loo = l$estimates["elpd_loo", 1], SE = l$estimates["elpd_loo", 2], p_loo = l$estimates["p_loo", 1])
results <- rbind(fn_row("run 1, reordering OFF, its own log-likelihood (the usual way)", run_reordering_off$loo_own),
                 fn_row("run 2, reordering ON, its own log-likelihood", run_reordering_on$loo_own),
                 fn_row("run 2, reordering ON, averaged over fresh nuisance values", run_reordering_on$loo_fresh),
                 fn_row("run 1, reordering OFF, averaged over fresh nuisance values", run_reordering_off$loo_fresh))
print(results, row.names = FALSE)
write.csv(results, file.path(folder, "the_LOOs_of_the_two_runs.csv"), row.names = FALSE)
} else {
##
## ==== the test-reordering check of one built-in model (REORDER_CHECK_MODEL_TYPE) ==========================================
Model_type <- reorder_check_model_type
n_chains_sampling <- 16   ## (16 threads, beside the real-fit queue and the simulation study on the HPC: 180 threads in all)
n_burnin <- 500
n_iter <- 500
data_seed <- 123   ## (time_AVX_benchmark_..._math_backend.R:39)
folder <- "check_of_the_test_reordering_of_every_BayesMVP_probit_model"
if (!dir.exists(folder)) dir.create(folder)
shared_functions_dir <- getwd()
sink(file = file.path(folder, paste0(Model_type, "_progress.log")), split = TRUE)
##
## ---- the data and model arguments (time_AVX_benchmark_..._math_backend.R:68-130)
is_ordinal <- Model_type %in% c("MVOP", "LC_MVOP")
n_class <- if (Model_type %in% c("LC_MVP", "LC_MVOP")) 2 else 1
if (!is_ordinal) {
        source(file.path(shared_functions_dir, "R_fn_sim_bin_COVID_19_LC_MVP_data.R"))
        simulated_data <- R_fn_simulate_binary_LC_MVP_data_COVID_19(study_type = "algorithm_parallel_scaling_tests", seed = data_seed, corr_force_positive_DGM = FALSE)
        N <- 500
} else {
        source(file.path(shared_functions_dir, "R_fn_sim_mixed_bin_ord_LC_MVOP_data.R"))
        simulated_data <- R_fn_simulate_mixed_binary_ordinal_LC_MVOP_data(study_type = "algorithm_benchmarking", seed = data_seed, grouping = FALSE, corr_force_positive_DGM = FALSE)
        N <- 1000
}
dataset_index <- which(simulated_data$N_vec == N)
y <- simulated_data$y_list[[dataset_index]]
n_tests <- ncol(y)
if (!is_ordinal) {
        model_args_list <- list(y = y, n_tests = n_tests, n_class = n_class, N = N, n_pops = 1,
                                X = rep(list(lapply(X = seq_len(n_tests), FUN = function(test_index) matrix(1, nrow = N, ncol = 1))), n_class),
                                n_covariates_per_outcome_mat = matrix(1, nrow = n_class, ncol = n_tests),
                                prior_coeffs_mean_mat = rep(list(matrix(0.0, nrow = 1, ncol = n_tests)), n_class),
                                prior_coeffs_sd_mat = rep(list(matrix(1.0, nrow = 1, ncol = n_tests)), n_class),
                                lkj_cholesky_eta = matrix(4.0, nrow = n_class, ncol = 1), J_grad_option = "num_diff", vect_type = "Stan")
        if (n_class == 2) {
                pop <- simulated_data$pop_list[[dataset_index]]
                model_args_list$n_pops <- length(unique(pop))
                model_args_list$pop <- pop
                model_args_list$prior_prev_a <- rep(2.5, model_args_list$n_pops)
                model_args_list$prior_prev_b <- rep(10.0, model_args_list$n_pops)
                model_args_list$prior_LKJ <- matrix(c(4.0, 4.0), ncol = 1)
        }
} else {
        pop <- simulated_data$pop_list[[dataset_index]]
        population_dummies <- BayesMVP::expand_categorical_to_dummies(pop, ref_level = 1L, prefix = "lang")
        model_args_list <- list(y = y, n_tests = n_tests, n_class = n_class, N = N,
                                X = lapply(X = seq_len(n_class), FUN = function(class_index) lapply(X = seq_len(n_tests), FUN = function(test_index) cbind(1, population_dummies))),
                                n_cat_per_ord_test = c(28, 31), vect_type = "Stan")
        ## (the priors and cutpoint bounds of the PS7 ordinal runs, ordinal_LC_MVOP_grid_run_one_configuration.R:202-225; one class
        ##  for the MVOP)
        model_args_list$prior_coeffs_mean_mat <- rep(list(matrix(0.0, nrow = 3, ncol = n_tests)), n_class)
        model_args_list$prior_coeffs_sd_mat <- rep(list(matrix(0.5, nrow = 3, ncol = n_tests)), n_class)
        for (class_index in seq_len(n_class)) model_args_list$prior_coeffs_sd_mat[[class_index]][1, ] <- 1.0
        if (n_class == 2) {
                model_args_list$n_pops <- 3
                model_args_list$pop <- pop
                model_args_list$prior_prev_a <- rep(1.5, 3)
                model_args_list$prior_prev_b <- rep(10.0, 3)
                model_args_list$prior_coeffs_mean_mat[[1]][1, 1] <- -1.5
                model_args_list$prior_coeffs_mean_mat[[2]][1, 1] <- +1.0
                model_args_list$prior_coeffs_sd_mat[[1]][1, 1] <- 0.25
                model_args_list$prior_coeffs_sd_mat[[2]][1, 1] <- 0.25
        }
        model_args_list$prior_LKJ <- matrix(4.0, nrow = n_class, ncol = 1)
        model_args_list$lkj_cholesky_eta <- model_args_list$prior_LKJ
        model_args_list$corr_force_positive <- FALSE
        model_args_list$lb_corr <- rep(list(matrix(-1.0, nrow = n_tests, ncol = n_tests)), n_class)
        model_args_list$ub_corr <- rep(list(matrix(+1.0, nrow = n_tests, ncol = n_tests)), n_class)
        model_args_list$C_raw_lower <- -15.0
        model_args_list$C_raw_upper <- +2.5
}
cat(Model_type, ": N =", N, ",", n_tests, "tests,", n_class, "class(es)\n")
##
## ---- the initial values of each burn-in chain, in each model's skeleton parameters (BayesMVP's stan_models/*_cpp_skeleton.stan):
##      u_raw 0.01 as the 2-test proof above; correlations 0.001, intercepts -1 / +1 by class (0 with one class), other
##      coefficients 0, prevalences 0.20, 0.10, 0.025, every cutpoint parameter at the unconstrained value of -2.0, as
##      ordinal_LC_MVOP_grid_run_one_configuration.R:229-246
n_coefficients <- if (is_ordinal) 3 else 1
init <- list(u_raw = array(0.01, dim = c(N, n_tests)),
             Omega_unconstrained_vec = rep(list(rep(0.001, n_tests * (n_tests - 1) / 2)), n_class),
             beta = lapply(seq_len(n_class), FUN = function(class_index) {
                     beta_of_the_class <- matrix(if (n_class == 1) 0.0 else c(-1.0, +1.0)[class_index], nrow = n_coefficients, ncol = n_tests)
                     if (n_coefficients > 1) beta_of_the_class[2:n_coefficients, ] <- 0.0
                     beta_of_the_class
             }))
if (n_class == 2) init$p_raw <- array(atanh(2 * c(0.20, 0.10, 0.025)[seq_len(model_args_list$n_pops)] - 1))
if (is_ordinal) {
        cutpoint_scaled <- 2 * (-2.0 - model_args_list$C_raw_lower) / (model_args_list$C_raw_upper - model_args_list$C_raw_lower) - 1
        init$C_unc_vec <- rep(list(rep(atanh(pmin(pmax(cutpoint_scaled, -0.999), 0.999)), sum(c(28, 31) - 1))), n_class)
}
##
## ---- the two fits: their summaries, and their LOO from the likelihood averaged over fresh nuisance values
test_orders <- list(original = 1:n_tests, shifted = c(2:n_tests, 1))
runs <- list()
for (order_name in names(test_orders)) {
        model_obj <- BayesMVP::MVP_model$new(Model_type = Model_type, model_args_list = model_args_list, sample_nuisance = TRUE)
        model_samples <- model_obj$sample(init_lists_per_chain = rep(list(init), 4), seed = if (order_name == "original") 1 else 2, parallel_method = "RcppParallel",
                                          n_chains_burnin = 4, n_chains_sampling = n_chains_sampling, n_superchains = 4, n_threads_WCP_sampling = 1,
                                          n_threads_WCP_burnin = 1, num_chunks_burnin = 1, num_chunks_sampling = 1, choose_num_chunks_and_n_threads_WCP_with_Paper_1_algorithm = FALSE,
                                          max_threads = n_chains_sampling, n_burnin = n_burnin, n_iter = n_iter, adapt_delta = 0.80, learning_rate = 0.05,
                                          sample_nuisance = TRUE, nuisance_to_track = "none",
                                          reorder_cols_MVP = TRUE, test_perm_override = test_orders[[order_name]])
        cat("test order of the", order_name, "run:", model_samples$test_perm, "\n")
        model_fit <- model_samples$summary(save_log_lik_trace = FALSE, compute_generated_quantities = TRUE, compute_transformed_parameters = TRUE)
        summaries <- list(main = as.data.frame(model_fit$get_summary_main()),
                          transformed = as.data.frame(model_fit$get_summary_transformed()),
                          generated = as.data.frame(model_fit$get_summary_generated_quantities()))
        trace_main <- model_fit$get_all_traces()$traces_as_arrays$trace_params_main   ## (iterations x chains x main parameters, constrained)
        ## ---- the families create_summary_and_traces() moved from the fitted into the ORIGINAL test order in this trace
        ##      (R_fn_create_summary_and_traces.R:1338-1560), put back into the fitted order the C++ and the skeleton read
        HMC_info_of_the_run <- model_fit$summary_object$summaries$HMC_info
        families_re_indexed <- HMC_info_of_the_run$parameter_families_re_indexed_into_original_test_order
        test_perm_of_the_run <- as.integer(HMC_info_of_the_run$test_perm)
        names_main <- as.data.frame(model_fit$get_summary_main())$parameter
        cat("test order of the", order_name, "run (HMC_info):", test_perm_of_the_run, "| families put back into the fitted order:", families_re_indexed, "\n")
        if ("beta" %in% families_re_indexed) {
                ## (inverse of beta[c,k,t] <- beta[c,k,order(test_perm)[t]], R_fn_create_summary_and_traces.R:1390-1410)
                rows_of_beta <- grep("^beta\\[[0-9]+,[0-9]+,[0-9]+\\]$", names_main)
                indices_of_beta <- do.call(rbind, lapply(strsplit(sub("^beta\\[(.*)\\]$", "\\1", names_main[rows_of_beta]), ","), as.integer))
                rows_taken_from <- match(paste0("beta[", indices_of_beta[, 1], ",", indices_of_beta[, 2], ",", order(test_perm_of_the_run)[indices_of_beta[, 3]], "]"), names_main)
                trace_main[, , rows_taken_from] <- trace_main[, , rows_of_beta, drop = FALSE]
        }
        if (any(c("C_unc_vec", "d_raw_present") %in% families_re_indexed)) {
                ## (inverse of the cutpoint re-indexing, R_fn_create_summary_and_traces.R:1487-1560: the j-th cutpoint of the original
                ##  concatenation was taken from position fitted_position_of_original_position[j] of the fitted concatenation)
                n_cat_per_test_in_fitted_order <- as.numeric(model_samples$init_object$model_args_list$n_cat_per_test)
                n_thr_per_fitted_ordinal_slot <- as.numeric(model_samples$init_object$model_args_list$n_thr_per_ord_test)
                original_test_of_fitted_ordinal_slot <- test_perm_of_the_run[which(n_cat_per_test_in_fitted_order > 2)]
                fitted_ordinal_slot_of_original_ordinal_test <- match(sort(original_test_of_fitted_ordinal_slot), original_test_of_fitted_ordinal_slot)
                end_of_fitted_slot <- cumsum(n_thr_per_fitted_ordinal_slot)
                start_of_fitted_slot <- end_of_fitted_slot - n_thr_per_fitted_ordinal_slot + 1
                fitted_position_of_original_position <- unlist(lapply(fitted_ordinal_slot_of_original_ordinal_test, function(k) start_of_fitted_slot[k]:end_of_fitted_slot[k]))
                for (family_name in intersect(c("C_unc_vec", "d_raw_present"), families_re_indexed)) {
                        rows_of_family <- grep(paste0("^", family_name, "\\[[0-9]+,[0-9]+\\]$"), names_main)
                        indices_of_family <- do.call(rbind, lapply(strsplit(sub(paste0("^", family_name, "\\[(.*)\\]$"), "\\1", names_main[rows_of_family]), ","), as.integer))
                        rows_taken_from <- match(paste0(family_name, "[", indices_of_family[, 1], ",", fitted_position_of_original_position[indices_of_family[, 2]], "]"), names_main)
                        trace_main[, , rows_taken_from] <- trace_main[, , rows_of_family, drop = FALSE]
                }
        }
        if (length(setdiff(families_re_indexed, c("beta", "C_unc_vec", "d_raw_present", "Omega", "L_Omega", "C_raw_vec", "C_vec"))) > 0) stop(paste0("a family re-indexed in the trace is not put back: ", paste(setdiff(families_re_indexed, c("beta", "C_unc_vec", "d_raw_present", "Omega", "L_Omega", "C_raw_vec", "C_vec")), collapse = ", ")))
        bs_model_of_the_run <- model_samples$init_object$bs_model
        model_args_rcpp <- model_samples$init_object$Model_args_as_Rcpp_List
        y_fitted_order <- model_samples$init_object$model_args_list$y
        if (is.null(bs_model_of_the_run) || is.null(model_args_rcpp) || is.null(y_fitted_order)) stop("no model in the fitted test order on the sample() result")
        kept_iterations <- round(seq(1, dim(trace_main)[1], length.out = 6))
        n_fresh <- 200
        log_lik_marginal <- matrix(NA_real_, nrow = length(kept_iterations) * dim(trace_main)[2], ncol = N)
        chain_of_each_row <- integer(nrow(log_lik_marginal))
        per_fresh <- matrix(NA_real_, nrow = n_fresh, ncol = N)
        row <- 0
        for (ch in seq_len(dim(trace_main)[2])) for (it in kept_iterations) {
                row <- row + 1
                chain_of_each_row[row] <- ch
                theta_main <- bs_model_of_the_run$param_unconstrain(as.numeric(trace_main[it, ch, ]))
                for (m in seq_len(n_fresh)) {
                        out <- BayesMVP:::Rcpp_wrapper_fn_lp_grad(Model_type = Model_type, force_autodiff = FALSE, force_PartialLog = FALSE, multi_attempts = FALSE,
                                                                  theta_main_vec = theta_main, theta_us_vec = stats::qnorm(stats::runif(N * n_tests)),
                                                                  y = y_fitted_order, grad_option = "none", Model_args_as_Rcpp_List = model_args_rcpp)
                        per_fresh[m, ] <- utils::tail(as.numeric(out), N)
                }
                top <- apply(per_fresh, 2, max)
                log_lik_marginal[row, ] <- top + log(colMeans(exp(sweep(per_fresh, 2, top, "-"))))
        }
        loo_marginal <- loo::loo(log_lik_marginal, r_eff = loo::relative_eff(exp(log_lik_marginal), chain_id = chain_of_each_row))
        print(loo_marginal)
        runs[[order_name]] <- list(test_perm = model_samples$test_perm, summaries = summaries, loo = loo_marginal)
}
saveRDS(list(Model_type = Model_type, N = N, runs = runs), file.path(folder, paste0(Model_type, "_both_runs.rds")))
##
## ---- (1) every quantity by name, family by family: the largest |median difference| in Monte Carlo SEs
rows <- list()
for (block in c("main", "transformed", "generated")) {
        a <- runs$original$summaries[[block]]
        b <- runs$shifted$summaries[[block]]
        if (is.null(a) || is.null(b) || (nrow(a) == 0)) next
        b <- b[match(a$parameter, b$parameter), ]
        mcse_a <- a$sd / sqrt(pmax(a$n_eff, 1))
        mcse_b <- b$sd / sqrt(pmax(b$n_eff, 1))
        z <- abs(a[["50%"]] - b[["50%"]]) / sqrt(mcse_a^2 + mcse_b^2)
        z[(a$sd == 0) & (b$sd == 0) & (a[["50%"]] == b[["50%"]])] <- 0   ## (fixed values, equal in both)
        family <- sub(pattern = "\\[.*$", replacement = "", x = a$parameter)
        for (f in unique(family)) {
                k <- which(family == f)
                rows[[length(rows) + 1]] <- data.frame(block = block, family = f, n = length(k), largest_z = max(z[k], na.rm = TRUE),
                                                       share_over_4 = mean(z[k] > 4, na.rm = TRUE), worst = a$parameter[k][which.max(z[k])])
        }
}
table_of_the_families <- do.call(rbind, rows)
table_of_the_families$agrees <- table_of_the_families$largest_z <= 4
options(width = 220)
cat("\n==== EVERY FAMILY, ORIGINAL ORDER RUN vs SHIFTED ORDER RUN (", Model_type, "; shifted order:", runs$shifted$test_perm, ") ====\n")
print(table_of_the_families, row.names = FALSE)
##
## ---- (2) the marginal LOO of the two runs
e1 <- runs$original$loo$estimates
e2 <- runs$shifted$loo$estimates
cat(sprintf("\nMARGINAL LOO, %s: original order elpd %.1f (SE %.1f) p_loo %.1f | shifted order elpd %.1f (SE %.1f) p_loo %.1f | difference %.1f\n",
            Model_type, e1["elpd_loo", 1], e1["elpd_loo", 2], e1["p_loo", 1], e2["elpd_loo", 1], e2["elpd_loo", 2], e2["p_loo", 1], e2["elpd_loo", 1] - e1["elpd_loo", 1]))
write.csv(table_of_the_families, file.path(folder, paste0(Model_type, "_every_family_original_vs_shifted_order.csv")), row.names = FALSE)
sink()
}
