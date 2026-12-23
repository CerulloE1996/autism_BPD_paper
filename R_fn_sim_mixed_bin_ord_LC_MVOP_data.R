## -| ------------------ R function to simulate a single dataset for (mixed binary+ordinal) LC_MVOP  ----------------------------
##
## This is the single-study analogue of R_fn_simulate_binary_LC_MVP_data,
## extended to handle mixed binary + ordinal outcomes with multi-population prevalence.
##
## Key differences from binary LC-MVP version:
##   - First n_binary_tests columns are binary (0/1)
##   - Remaining n_ordinal_tests columns are ordinal (0, 1, ..., K_t - 1)
##   - Cutpoints (thresholds) define ordinal category boundaries
##   - Cutpoints can be class-specific (diseased vs non-diseased)
##   - Multi-population prevalence: each observation belongs to a population with its own prev
##
## Key differences from NMA ordinal version:
##   - Single study, NOT meta-analysis (no between-study heterogeneity / random effects)
##   - Full correlation structure between ALL tests (MVP framework)
##   - Uses GHK-style latent variable generation (multivariate normal -> categorise)
##



## -| --------- Helper: convert simulation output to BayesMVP model_args_list format  ------------------------------------------

#' convert_sim_to_model_args_list
#' @export
convert_sim_to_model_args_list <-  function( sim_output,
                                            dataset_index = 1L
) {
  
        y   <-  sim_output$y_list[[dataset_index]]
        X   <-  sim_output$X_list[[dataset_index]]
        pop <-  sim_output$pop_list[[dataset_index]]
        N   <-  nrow(y)
        
        dgm <-  sim_output$DGM_info
        
        model_args_list <-  list(
          y = y,
          X = X,
          N = N,
          n_pops = dgm$n_pops,
          pop = pop,
          prior_prev_a = rep(1.0, dgm$n_pops),
          prior_prev_b = rep(1.0, dgm$n_pops)
        )
        
        return(model_args_list)
  
}



## -| ------------------ R function to simulate a single dataset for (mixed binary+ordinal) LC_MVOP  ----------------------------
##
## This is the single-study analogue of R_fn_simulate_binary_LC_MVP_data,
## extended to handle mixed binary + ordinal outcomes with multi-population prevalence.
##
## Key differences from binary LC-MVP version:
##   - First n_binary_tests columns are binary (0/1)
##   - Remaining n_ordinal_tests columns are ordinal (1, 2, ..., K_t)
##   - Cutpoints (thresholds) define ordinal category boundaries
##   - Cutpoints can be class-specific (diseased vs non-diseased)
##   - Multi-population prevalence: each observation belongs to a population with its own prev
##
## Key differences from NMA ordinal version:
##   - Single study, NOT meta-analysis (no between-study heterogeneity / random effects)
##   - Full correlation structure between ALL tests (MVP framework)
##   - Uses GHK-style latent variable generation (multivariate normal -> categorise)
##
## v2 CHANGES:
##   - DIRICHLET PRIOR ALPHA IS NOW DERIVED FROM THE DGM. The model's induced-Dirichlet prior is
##     placed on ord_prob = diff(c(0, Phi(C), 1)) -- i.e. the category probabilities implied by the
##     class-specific cutpoints at LATENT MEAN ZERO (see the Stan model block: cumul_prob = Phi(C_t)).
##     It is NOT placed on the observed response distribution of any population (which additionally
##     involves the class-specific intercept and the population dummies). Hand-picking alpha from
##     "where the D+/D- subjects score" therefore mis-centres the prior -- badly for the D- class,
##     whose intercepts are ~ -2, so its OBSERVED responses peak near the bottom of the scale whilst
##     Phi(C_nd) at mean zero peaks mid-scale. The alpha returned here is centred on exactly the
##     quantity the prior constrains:
##            alpha[c, t][k] = dirichlet_alpha_floor + dirichlet_prior_conc * p_true[c, t][k],
##            p_true[c, t] = diff(c(0, Phi(C_vec[[c]][[t]]), 1))
##     so prior mean -> p_true as dirichlet_prior_conc grows, dirichlet_prior_conc = 0 recovers the
##     flat Dirichlet(dirichlet_alpha_floor), and the floor keeps every alpha >= 1 (no mass at the
##     simplex boundary -> no prior push toward empty categories / cutpoint drift).
##   - Grouping is done via explicit lookup vectors (identical mapping to the old ifelse chains),
##     so the true category probabilities (and hence alpha) can be aggregated for the grouped model.
##   - Returns prior_dirichlet_alpha (list of 2 matrices [max_n_cat x n_ordinal_tests], padded --
##     the exact shape Stan and BayesMVP expect) and true_ord_probs in DGM_info.
##   - Observed Se/Sp at threshold k are P(Y > k) (were off by one: P(Y >= k)).
##
## -| --------- Helper: convert simulation output to BayesMVP model_args_list format  ------------------------------------------
#' convert_sim_to_model_args_list
#' @export
convert_sim_to_model_args_list <-  function( sim_output,
                                            dataset_index = 1L
) {
  
        y   <-  sim_output$y_list[[dataset_index]]
        X   <-  sim_output$X_list[[dataset_index]]
        pop <-  sim_output$pop_list[[dataset_index]]
        N   <-  nrow(y)
        
        dgm <-  sim_output$DGM_info
        
        model_args_list <-  list(
          y = y,
          X = X,
          N = N,
          n_pops = dgm$n_pops,
          pop = pop,
          n_cat_per_ord_test = dgm$n_cat_per_ord_test,
          prior_prev_a = rep(1.0, dgm$n_pops),
          prior_prev_b = rep(1.0, dgm$n_pops),
          prior_dirichlet_alpha = sim_output$prior_dirichlet_alpha   ## DGM-centred alpha (see above)
        )
        
        return(model_args_list)
  
}
## -| --------- Helper: category probabilities implied by a cutpoint vector at latent mean 0  ---------------------------------
##
## This is EXACTLY the simplex the model's induced-Dirichlet prior is placed on
## (Stan: cumul_prob = Phi(C_t); ord_prob = cumul_probs_to_ord_probs(cumul_prob)).
##
#' fn_ord_probs_from_cutpoints
#' @export
fn_ord_probs_from_cutpoints <-  function(C) {
        cp <-  pnorm(C)
        c(cp[1], diff(cp), 1.0 - cp[length(cp)])
}
## -| ------------------ R function to simulate a single dataset for (mixed binary+ordinal) LC_MVOP  ----------------------------
##
## Extended to include covariates for population (3-level categorical -> 2 dummy variables).
## X matrix: [intercept, dummy_pop2, dummy_pop3] per observation.
## Observation-specific means: mu_i = X_i %*% beta[class, test]
##
#' R_fn_simulate_mixed_binary_ordinal_LC_MVOP_data
#' @param dirichlet_prior_conc  Total "prior pseudo-observation" concentration added on top of the floor,
#'                              distributed across categories in proportion to the DGM's true category
#'                              probabilities. 0 = flat Dirichlet(dirichlet_alpha_floor) (the old default).
#' @param dirichlet_alpha_floor Minimum alpha per category (default 1: keeps the prior proper and off the
#'                              simplex boundary, so it never *encourages* empty categories).
#' @export
R_fn_simulate_mixed_binary_ordinal_LC_MVOP_data <-  function( study_type = "algorithm_benchmarking",
                                                             seed,
                                                             true_prev_per_pop = c(0.25, 0.099, 0.033),
                                                             pop_proportions = NULL,
                                                             grouping,
                                                             corr_force_positive_DGM = FALSE,
                                                             dirichlet_prior_conc = 0.0,
                                                             dirichlet_alpha_floor = 1.0,
                                                             N_of_extra_data_sets_drawn_after_the_others = c()
) {
        
        if (study_type == "sim_study") {
          
             # N_vec <-  c( 300, 
             #             3000)
             
        } else if (study_type == "algorithm_benchmarking") {
          
             # N_vec <-  c( 250,
             #             1000,
             #             2500,
             #             5000, 
             #             10000)
             ## (N = 25,000 appended last, so that the data sets of the smaller N, drawn first from the same seed,
             ##  are unchanged)
             N_vec <-  c( 250,
                         1000,
                         2500,
                         5000, 
                         10000,
                         25000)
             ## (more data sets, e.g. N = 50,000, drawn after these, so that the data sets above are unchanged)
             N_vec <-  c(N_vec, N_of_extra_data_sets_drawn_after_the_others)
             
        } else if (study_type == "algorithm_parallel_scaling_tests") {
          
             # N_vec <-  c( 500,
             #             2500, 
             #             10000, 
             #             25000, 
             #             50000)
             
        }
        ##
        ## ---- Test configuration:
        ##
        n_binary_tests  <-  1L
        n_ordinal_tests <-  2L
        n_tests <-  n_binary_tests + n_ordinal_tests
        ##
        ## ---- Ordinal test configuration:
        ##
        n_cat_per_ord_test <-  c(28L, 31L)
        n_thr_per_ord_test <-  n_cat_per_ord_test - 1L
        ##
        ## ---- Grouping maps (original 1-indexed category -> grouped category). IDENTICAL to the old
        ##      ifelse chains; kept as explicit lookup vectors so they can be applied to y AND to the
        ##      true category probabilities:
        ##
        ##   PHQ-9  (28 cats): 1-6 -> 1, 7 -> 2, ..., 14 -> 9, 15-28 -> 10
        ##   CES-D  (31 cats): 1-8 -> 1, 9 -> 2, ..., 16 -> 9, 17-31 -> 10
        ##
        group_maps <-  list( c(rep(1L, 6L), 2:9, rep(10L, 14L)),    ## length 28
                            c(rep(1L, 8L), 2:9, rep(10L, 15L)) )   ## length 31
        if (!all(length(group_maps[[1]]) == n_cat_per_ord_test[1])) stop("length(group_maps[[1]]) == n_cat_per_ord_test[1] is not TRUE")
        if (!all(length(group_maps[[2]]) == n_cat_per_ord_test[2])) stop("length(group_maps[[2]]) == n_cat_per_ord_test[2] is not TRUE")
        ##
        ## ---- Multi-population setup:
##
        n_pops <-  length(true_prev_per_pop)
        if (is.null(pop_proportions)) {
          pop_proportions <-  rep(1.0 / n_pops, n_pops)
        }
        if (!(length(pop_proportions) == n_pops)) stop("length(pop_proportions) == n_pops is not TRUE")
        if (!all(abs(sum(pop_proportions) - 1.0) < 1e-10)) stop("abs(sum(pop_proportions) - 1.0) < 1e-10 is not TRUE")
        ##
        ## ---- Covariate setup (3-level categorical -> intercept + 2 dummies):
        ##
        n_covariates <-  3L  ## intercept + dummy_pop2 + dummy_pop3
        ##
        ## X row for each population (reference = pop 1):
        ##   Pop 1: (1, 0, 0)
        ##   Pop 2: (1, 1, 0)
        ##   Pop 3: (1, 0, 1)
        ##
        X_per_pop <-  matrix(c(1, 0, 0,   ## pop 1 (reference)
                              1, 1, 0,   ## pop 2
                              1, 0, 1),  ## pop 3
                            nrow = n_pops, ncol = n_covariates, byrow = TRUE)
        ##
        ## ---- Set the seed:
        ##
        set.seed(seed, kind = "L'Ecuyer-CMRG")
        ##
        ## ---- Make storage lists:
        ##
        y_list <-  list()
        X_list <-  list()
        pop_list <-  list()
        d_ind_list <-  list()
        Sigma_nd_true_observed_list <-  Sigma_d_true_observed_list <-  list()
        prev_true_observed_list <-  Se_true_observed_list <-  Sp_true_observed_list <-  list()
        ##
        ## ====================================================================================
        ## Define coefficients: beta[class][k, test]
        ##   class 1 = non-diseased, class 2 = diseased
        ##   k = 1: intercept, k = 2: dummy_pop2, k = 3: dummy_pop3
        ## ====================================================================================
        ##
        ## beta_array[[class]] is a (n_covariates x n_tests) matrix
        ##
        beta_array <-  list()
        beta_array[[1]] <-  matrix(NA, nrow = n_covariates, ncol = n_tests)
        beta_array[[2]] <-  matrix(NA, nrow = n_covariates, ncol = n_tests)
        ##
        ## ---- Class 1 (non-diseased):
        ##
        # if (corr_force_positive_DGM == FALSE) {
            beta_array[[1]] <-  structure(c(-1.746, -0.406, 0.203,
                                           -1.933, 0.002, 0.669, 
                                           -2.164, 0.22, 1.342),
                                         dim = c(3L, 3L))

        # } else {
        #     beta_array[[1]] <-  structure(c(-1.75, -0.236, 0.219, -2.006, 0.032, 0.693, -2.24, 
        #                                     0.26, 1.374), dim = c(3L, 3L))
        # }
        ##
        ## ---- Class 2 (diseased):
        ##
        # if (corr_force_positive_DGM == FALSE) {
            beta_array[[2]] <-  structure(c(0.333, -0.105, -0.027, 
                                           -0.252, -0.283, 0.021,
                                           0.439, -0.284, -0.409), 
                                         dim = c(3L, 3L))
        # } else {
        #     beta_array[[2]] <-  structure(c( 0.458, -0.136, -0.042, -0.2, -0.336, -0.046, 0.552, 
        #                                    -0.34, -0.717), dim = c(3L, 3L))
        # }
        ##
        ## ====================================================================================
        ## Define cutpoints for ordinal tests (same as before):
        ## ====================================================================================
        C_vec <-  list()
        ##
        for (c in 1:2) {
          C_vec[[c]] <-  list()
          for (t_ord in 1:n_ordinal_tests) {
            n_thr_t <-  n_thr_per_ord_test[t_ord]
            C_vec[[c]][[t_ord]] <-  seq(from = -3.0, to = 3.0, length.out = n_thr_t)
          }
        }
        ##
        # if (corr_force_positive_DGM == FALSE) {
            ## Class = 1, ord_test = 1:
            C_vec[[1]][[1]] <-  c(-2.883, -2.413, -2.015, -1.702, -1.398, -1.151, -0.925, -0.739, 
                                 -0.576, -0.37, -0.192, -0.013, 0.138, 0.235, 0.514, 0.545, 0.697, 
                                 0.822, 0.971, 1.071, 1.155, 1.239, 1.423, 1.553, 1.712, 1.931, 
                                 2.319)

            ## Class = 2, ord_test = 1:
            C_vec[[2]][[1]] <-  c(-2.139, -1.803, -1.701, -1.597, -1.502, -1.23, -1.019, -0.825, 
                                 -0.634, -0.511, -0.301, -0.2, -0.14, -0.088, 0.073, 0.205, 0.388, 
                                 0.519, 0.795, 0.911, 1.026, 1.27, 1.338, 1.559, 1.776, 1.927, 
                                 2.139)
            ## Class = 1, ord_test = 2:
            C_vec[[1]][[2]] <-  c(-2.907, -2.585, -2.361, -2.022, -1.817, -1.539, -1.335, -1.129, 
                                 -0.924, -0.692, -0.521, -0.337, -0.083, 0.083, 0.267, 0.411, 
                                 0.503, 0.649, 0.82, 0.935, 1.135, 1.221, 1.392, 1.47, 1.559, 
                                 1.657, 1.771, 1.918, 2.121, 2.48)
            ## Class = 2, ord_test = 2:
            C_vec[[2]][[2]] <-  c(-2.241, -1.89, -1.654, -1.421, -1.294, -1.198, -1.08, -0.951, 
                                 -0.806, -0.735, -0.625, -0.539, -0.462, -0.267, -0.134, -0.051, 
                                 0.065, 0.231, 0.375, 0.496, 0.731, 0.924, 0.996, 1.043, 1.22, 
                                 1.398, 1.537, 1.798, 1.977, 2.136)
        # } else {
        #     ##
        #     C_vec[[1]][[1]] <-  c(-2.938, -2.47, -2.074, -1.762, -1.462, -1.215, -0.992, -0.805, 
        #                          -0.643, -0.437, -0.26, -0.079, 0.068, 0.162, 0.439, 0.468, 0.628, 
        #                          0.756, 0.923, 1.024, 1.107, 1.189, 1.379, 1.508, 1.663, 1.874, 
        #                          2.23)
        #     ##
        #     C_vec[[2]][[1]] <-  c(-2.12, -1.791, -1.691, -1.587, -1.492, -1.225, -1.018, -0.827, 
        #                          -0.638, -0.52, -0.312, -0.214, -0.156, -0.103, 0.056, 0.191, 
        #                          0.369, 0.499, 0.769, 0.888, 1.004, 1.25, 1.315, 1.537, 1.752, 
        #                          1.898, 2.108)
        #     ##
        #     C_vec[[1]][[2]] <-  c(-2.961, -2.638, -2.415, -2.077, -1.874, -1.597, -1.394, -1.188, 
        #                          -0.983, -0.753, -0.582, -0.401, -0.151, 0.014, 0.196, 0.336, 
        #                          0.433, 0.576, 0.751, 0.867, 1.082, 1.175, 1.351, 1.43, 1.521, 
        #                          1.617, 1.732, 1.877, 2.076, 2.414)
        #     ##
        #     C_vec[[2]][[2]] <-  c(-2.209, -1.879, -1.644, -1.408, -1.282, -1.187, -1.07, -0.942, 
        #                          -0.806, -0.731, -0.628, -0.542, -0.459, -0.258, -0.123, -0.036, 
        #                          0.076, 0.246, 0.388, 0.511, 0.744, 0.939, 1.012, 1.058, 1.238, 
        #                          1.42, 1.559, 1.82, 1.999, 2.156)
        # }
        ##
        ## ====================================================================================
        ## TRUE category probabilities implied by the DGM cutpoints (at latent mean 0), and the
        ## DGM-centred Dirichlet alpha. Computed ONCE (they do not depend on N).
        ## ====================================================================================
        ##
        ## NB: these are the probabilities the model's induced-Dirichlet prior is placed on
        ##     (ord_prob = diff(c(0, Phi(C), 1))) -- NOT the observed response distribution of any
        ##     population (which additionally involves beta). Centring alpha on the latter mis-centres
        ##     the prior (see header).
        ##
        true_ord_probs_ungrouped <-  list()
        for (c in 1:2) {
          true_ord_probs_ungrouped[[c]] <-  list()
          for (t_ord in 1:n_ordinal_tests) {
            true_ord_probs_ungrouped[[c]][[t_ord]] <-  fn_ord_probs_from_cutpoints(C_vec[[c]][[t_ord]])
            if (!all(abs(sum(true_ord_probs_ungrouped[[c]][[t_ord]]) - 1.0) < 1e-12)) stop("abs(sum(true_ord_probs_ungrouped[[c]][[t_ord]]) - 1.0) < 1e-12 is not TRUE")
          }
        }
        ##
        ## ---- Grouped versions (sum the true probabilities over the grouped categories):
        ##
        true_ord_probs_grouped <-  list()
        for (c in 1:2) {
          true_ord_probs_grouped[[c]] <-  list()
          for (t_ord in 1:n_ordinal_tests) {
            true_ord_probs_grouped[[c]][[t_ord]] <-  as.numeric(tapply(true_ord_probs_ungrouped[[c]][[t_ord]],
                                                                       group_maps[[t_ord]], sum))
          }
        }
        ##
        ## ---- Which set applies to THIS call:
        ##
        if (isTRUE(grouping)) {
          true_ord_probs      <-  true_ord_probs_grouped
          n_cat_per_ord_test_used <-  c(10L, 10L)
        } else {
          true_ord_probs      <-  true_ord_probs_ungrouped
          n_cat_per_ord_test_used <-  n_cat_per_ord_test
        }
        n_thr_per_ord_test_used <-  n_cat_per_ord_test_used - 1L
        ##
        ## ---- alpha[c, t][k] = floor + conc * p_true[k]  (padded to max_n_cat with the floor value,
        ##      in the list-of-2-matrices [max_n_cat x n_ordinal_tests] shape Stan and BayesMVP expect):
        ##
        if (!all(dirichlet_prior_conc >= 0)) stop("dirichlet_prior_conc >= 0 is not TRUE")
        if (!all(dirichlet_alpha_floor > 0)) stop("dirichlet_alpha_floor > 0 is not TRUE")
        max_n_cat <-  max(n_cat_per_ord_test_used)
        prior_dirichlet_alpha <-  rep(list(matrix(dirichlet_alpha_floor, nrow = max_n_cat, ncol = n_ordinal_tests)), 2)
        for (c in 1:2) {
          for (t_ord in 1:n_ordinal_tests) {
            n_cat_t <-  n_cat_per_ord_test_used[t_ord]
            prior_dirichlet_alpha[[c]][1:n_cat_t, t_ord] <-  dirichlet_alpha_floor + dirichlet_prior_conc * true_ord_probs[[c]][[t_ord]]
          }
        }
        ##
        ## ---- Print a summary of the prior so mis-centring can never go unnoticed again:
        ##
        cat("\n==================== Dirichlet prior on ordinal category probs (induced-Dirichlet on Phi(C)) ====================\n")
        cat("dirichlet_prior_conc =", dirichlet_prior_conc, "| dirichlet_alpha_floor =", dirichlet_alpha_floor,
            "| grouping =", isTRUE(grouping), "\n")
        for (t_ord in 1:n_ordinal_tests) {
          for (c in 1:2) {
            n_cat_t <-  n_cat_per_ord_test_used[t_ord]
            a  <-  prior_dirichlet_alpha[[c]][1:n_cat_t, t_ord]
            pm <-  a / sum(a)
            cat(paste0("  ord test ", formatC(t_ord, format = "d"), ", class ", formatC(c, format = "d"),
                       " (", ifelse(c == 1, "D-", "D+"), "): sum(alpha) = ", sub("^ +", "", formatC(sum(a), format = "f", digits = 1)),
                       " | true mode at cat ", formatC(which.max(true_ord_probs[[c]][[t_ord]]), format = "d"),
                       " (p = ", sub("^ +", "", formatC(max(true_ord_probs[[c]][[t_ord]]), format = "f", digits = 3)),
                       ") | prior-mean mode at cat ", formatC(which.max(pm), format = "d"), " (p = ",
                       sub("^ +", "", formatC(max(pm), format = "f", digits = 3)), ")\n"))
          }
        }
        ##
        ## ====================================================================================
        ## Define correlation structures (same as before):
        ## ====================================================================================
        # if (corr_force_positive_DGM == FALSE) {
            Sigma_Baron_real_nd <-  structure(c(1, 0.588, 0.561, 
                                               0.588, 1, 0.588, 
                                               0.561, 0.588, 1),
                                             dim = c(3L, 3L))
            ##
            Omega_Baron_real_nd <-  cov2cor(Sigma_Baron_real_nd)
            ##
            Sigma_Baron_real_d <-  structure(c(1, 0.422, 0.496, 
                                              0.422, 1, 0.569, 
                                              0.496, 0.569, 1), 
                                            dim = c(3L, 3L))

            ##
            Omega_Baron_real_d <-  cov2cor(Sigma_Baron_real_d)
        # } else { 
        #     Sigma_Baron_real_nd <-  structure(c(1, 0.615, 0.589,
        #                                        0.615, 1, 0.594,
        #                                        0.589, 0.594, 1),
        #                                      dim = c(3L, 3L))
        #     ##
        #     Omega_Baron_real_nd <-  cov2cor(Sigma_Baron_real_nd)
        #     ##
        #     Sigma_Baron_real_d <-  structure(c(1, 0.44, 0.515, 
        #                                       0.44, 1, 0.592, 
        #                                       0.515, 0.592, 1), 
        #                                     dim = c(3L, 3L))
        #     ##
        #     Omega_Baron_real_d <-  cov2cor(Sigma_Baron_real_d)
        # }
        ##
        require(matrixcalc)
        if (!is.positive.definite(Omega_Baron_real_nd)) stop("is.positive.definite(Omega_Baron_real_nd) is not TRUE")
        if (!is.positive.definite(Sigma_Baron_real_d)) stop("is.positive.definite(Sigma_Baron_real_d) is not TRUE")
        
        ii_dataset <-  0
        
        for (N in N_vec) {
            
          ## Per-dataset category counts (grouping overwrites these below, so reset each iteration):
          n_cat_per_ord_test <-  c(28L, 31L)
          n_thr_per_ord_test <-  n_cat_per_ord_test - 1L
          
          ii_dataset <-  ii_dataset + 1
          
          ## ====================================================================
          ## Set up DGM
          ## ====================================================================
          Omega_nd <-  Omega_Baron_real_nd
          Omega_d  <-  Omega_Baron_real_d
          diag(Omega_nd) <-  rep(1, n_tests)
          diag(Omega_d)  <-  rep(1, n_tests)
          
          L_Omega_d  <-  t(chol(Omega_d))
          L_Omega_nd <-  t(chol(Omega_nd))
          
          ## ====================================================================
          ## Assign observations to populations
          ## ====================================================================
          pop <-  sample(1:n_pops, size = N, replace = TRUE, prob = pop_proportions)
          
          ## ====================================================================
          ## Build X matrix (N x n_covariates)
          ## ====================================================================
          X_mat <-  X_per_pop[pop, , drop = FALSE]  ## each row is X_per_pop[pop[i], ]
          
          ## ====================================================================
          ## Generate disease indicators (population-specific prevalence)
          ## ====================================================================
          d_ind <-  integer(N)
          for (g in 1:n_pops) {
            idx_g <-  which(pop == g)
            d_ind[idx_g] <-  rbinom(n = length(idx_g), size = 1, prob = true_prev_per_pop[g])
          }
          
          n_pos <-  sum(d_ind)
          n_neg <-  N - n_pos
          ## ====================================================================
          ## Compute observation-specific means: mu_i[t] = X_i %*% beta[class, , t]
          ## ====================================================================
          mu_mat <-  matrix(NA, nrow = N, ncol = n_tests)  ## mu_mat[i, t]
          
          for (i in 1:N) {
            cls <-  ifelse(d_ind[i] == 1, 2, 1)  ## class 2 = diseased, class 1 = non-diseased
            for (t in 1:n_tests) {
              mu_mat[i, t] <-  sum(X_mat[i, ] * beta_array[[cls]][, t])
            }
          }
          ## ====================================================================
          ## Generate latent continuous values (multivariate normal)
          ## ====================================================================
          ## Each observation has its own mean but shares class-specific correlation
          pos_idx <-  which(d_ind == 1)
          neg_idx <-  which(d_ind == 0)
          
          latent_results <-  matrix(NA, nrow = N, ncol = n_tests)
          
          ## Non-diseased: latent ~ MVN(mu_i, Omega_nd) for each i
          if (n_neg > 0) {
            Z_nd <-  LaplacesDemon::rmvn(n = n_neg, mu = rep(0, n_tests), Sigma = Omega_nd)
            latent_results[neg_idx, ] <-  Z_nd + mu_mat[neg_idx, , drop = FALSE]
          }
          ## Diseased: latent ~ MVN(mu_i, Omega_d) for each i
          if (n_pos > 0) {
            Z_d <-  LaplacesDemon::rmvn(n = n_pos, mu = rep(0, n_tests), Sigma = Omega_d)
            latent_results[pos_idx, ] <-  Z_d + mu_mat[pos_idx, , drop = FALSE]
          }
          ## ====================================================================
          ## Dichotomise/categorise to get observed outcomes y
          ## ====================================================================
          y <-  matrix(NA_real_, nrow = N, ncol = n_tests)
          
          ## ---- Binary test(s): threshold at 0
          for (t in 1:n_binary_tests) {
            y[, t] <-  ifelse(latent_results[, t] > 0, 1, 0)
          }
          
          ## ---- Ordinal tests: use cutpoints to assign categories
          for (t_ord in 1:n_ordinal_tests) {
            
                t <-  n_binary_tests + t_ord
                n_thr_t <-  n_thr_per_ord_test[t_ord]
                n_cat_t <-  n_cat_per_ord_test[t_ord]
                
                for (i in 1:N) {
                      
                      ## Select class-specific cutpoints
                      if (d_ind[i] == 1) {
                        C_t <-  C_vec[[2]][[t_ord]]
                      } else {
                        C_t <-  C_vec[[1]][[t_ord]]
                      }
                      
                      latent_val <-  latent_results[i, t]
                      
                      if (latent_val <= C_t[1]) {
                        y[i, t] <-  1
                      } else if (latent_val > C_t[n_thr_t]) {
                        y[i, t] <-  n_cat_t
                      } else {
                        for (k in 2:n_thr_t) {
                          if (latent_val > C_t[k - 1] && latent_val <= C_t[k]) {
                            y[i, t] <-  k
                            break
                          }
                        }
                      }
                  
                }
                
          }
          ## ====================================================================
          ## Post-hoc grouping (reduce to 10 categories each) -- via the lookup maps
          ## ====================================================================
          if (isTRUE(grouping)) {
                for (t_ord in 1:n_ordinal_tests) {
                  t <-  n_binary_tests + t_ord
                  y[, t] <-  group_maps[[t_ord]][ y[, t] ]
                }
                ## Update category/threshold counts
                n_cat_per_ord_test <-  c(10L, 10L)
                n_thr_per_ord_test <-  n_cat_per_ord_test - 1L
          }
          
          ## ====================================================================
          ## Compute observed summary quantities
          ## ====================================================================
          prev_observed_per_pop <-  numeric(n_pops)
          for (g in 1:n_pops) {
            idx_g <-  which(pop == g)
            prev_observed_per_pop[g] <-  round(mean(d_ind[idx_g]), 4)
          }
          prev_observed_overall <-  round(mean(d_ind), 4)
          
          Se_observed <-  numeric(n_binary_tests)
          Sp_observed <-  numeric(n_binary_tests)
          for (t in 1:n_binary_tests) {
            if (n_pos > 0) Se_observed[t] <-  round(mean(y[pos_idx, t]), 4)
            if (n_neg > 0) Sp_observed[t] <-  round(1 - mean(y[neg_idx, t]), 4)
          }
          
          ## Threshold k <=> "positive if Y > k" (matches the GQ block: Se = Phi(-(C_k - Xb)) = P(Y > k)):
          Se_ord_observed <-  list()
          Sp_ord_observed <-  list()
          for (t_ord in 1:n_ordinal_tests) {
            t <-  n_binary_tests + t_ord
            n_cat_t <-  n_cat_per_ord_test[t_ord]
            Se_at_thr <-  numeric(n_cat_t - 1)
            Sp_at_thr <-  numeric(n_cat_t - 1)
            for (k in 1:(n_cat_t - 1)) {
              if (n_pos > 0) Se_at_thr[k] <-  mean(y[pos_idx, t] > k)
              if (n_neg > 0) Sp_at_thr[k] <-  1 - mean(y[neg_idx, t] > k)
            }
            Se_ord_observed[[t_ord]] <-  round(Se_at_thr, 4)
            Sp_ord_observed[[t_ord]] <-  round(Sp_at_thr, 4)
          }
          
          Sigma_nd_true_observed <-  cor(latent_results[neg_idx, , drop = FALSE])
          Sigma_d_true_observed  <-  cor(latent_results[pos_idx, , drop = FALSE])
          
##
          ## ---- Print summary:
##
          cat("\n====================", "| N =", N, "====================\n")
          cat("n_pops =", n_pops, "\n")
          cat("n_covariates =", n_covariates, "\n")
          cat("n diseased per pop =", as.integer(tapply(d_ind, factor(pop, levels = 1:n_pops), sum)), "\n")
          cat("Observed prev per pop =", prev_observed_per_pop, "\n")
          cat("Observed prev overall =", prev_observed_overall, "\n")
          cat("Binary Se =", Se_observed, "\n")
          cat("Binary Sp =", Sp_observed, "\n")
          for (t_ord in 1:n_ordinal_tests) {
            cat(paste0("Ordinal test ", formatC(t_ord, format = "d"), ": Se range [",
                       sub("^ +", "", formatC(min(Se_ord_observed[[t_ord]]), format = "f", digits = 3)), ", ",
                       sub("^ +", "", formatC(max(Se_ord_observed[[t_ord]]), format = "f", digits = 3)), "], Sp range [",
                       sub("^ +", "", formatC(min(Sp_ord_observed[[t_ord]]), format = "f", digits = 3)), ", ",
                       sub("^ +", "", formatC(max(Sp_ord_observed[[t_ord]]), format = "f", digits = 3)), "]\n"))
          }
          
##
          ## ---- Build per-test X matrices (format expected by BayesMVP):
##
          ## X[[class]][[test]] is an (N x n_covariates) matrix
          X_for_BayesMVP <-  list()
          for (cls in 1:2) {
            X_for_BayesMVP[[cls]] <-  list()
            for (t in 1:n_tests) {
              X_for_BayesMVP[[cls]][[t]] <-  X_mat  ## same X for all classes and tests
            }
          }
          
##
          ## ---- Store:
##
          y_list[[ii_dataset]] <-  y
          X_list[[ii_dataset]] <-  X_for_BayesMVP
          pop_list[[ii_dataset]] <-  pop
          d_ind_list[[ii_dataset]] <-  d_ind
          Sigma_nd_true_observed_list[[ii_dataset]] <-  Sigma_nd_true_observed
          Sigma_d_true_observed_list[[ii_dataset]] <-  Sigma_d_true_observed
          prev_true_observed_list[[ii_dataset]] <-  list(per_pop = prev_observed_per_pop,
                                                        overall = prev_observed_overall)
          Se_true_observed_list[[ii_dataset]] <-  list(binary = Se_observed,
                                                      ordinal = Se_ord_observed)
          Sp_true_observed_list[[ii_dataset]] <-  list(binary = Sp_observed,
                                                      ordinal = Sp_ord_observed)
          
        } ## end N loop
        
        ## ====================================================================
        ## Return
        ## ====================================================================
        return(list(
          y_list = y_list,
          X_list = X_list,
          pop_list = pop_list,
          d_ind_list = d_ind_list,                       ## true latent class per subject (for checks / responsibilities)
          N_vec = N_vec,
          n_tests = n_tests,
          n_binary_tests = n_binary_tests,
          n_ordinal_tests = n_ordinal_tests,
          n_cat_per_ord_test = n_cat_per_ord_test_used,  ## grouped counts if grouping = TRUE
          n_thr_per_ord_test = n_thr_per_ord_test_used,
          n_covariates = n_covariates,
          ##
          prior_dirichlet_alpha = prior_dirichlet_alpha, ## list of 2 matrices [max_n_cat x n_ordinal_tests] -- drop straight into Stan data / model_args_list
          ##
          Sigma_nd_true_observed_list = Sigma_nd_true_observed_list,
          Sigma_d_true_observed_list  = Sigma_d_true_observed_list,
          prev_true_observed_list = prev_true_observed_list,
          Se_true_observed_list = Se_true_observed_list,
          Sp_true_observed_list = Sp_true_observed_list,
          DGM_info = list(
            n_tests = n_tests,
            n_binary_tests = n_binary_tests,
            n_ordinal_tests = n_ordinal_tests,
            n_cat_per_ord_test = n_cat_per_ord_test_used,
            n_thr_per_ord_test = n_thr_per_ord_test_used,
            n_cat_per_ord_test_ungrouped = c(28L, 31L),
            n_covariates = n_covariates,
            beta_array = beta_array,
            C_vec = C_vec,
            group_maps = group_maps,
            true_ord_probs = true_ord_probs,                       ## the set matching this call (grouped or not)
            true_ord_probs_ungrouped = true_ord_probs_ungrouped,
            true_ord_probs_grouped   = true_ord_probs_grouped,
            dirichlet_prior_conc  = dirichlet_prior_conc,
            dirichlet_alpha_floor = dirichlet_alpha_floor,
            X_per_pop = X_per_pop,
            Omega_d  = Omega_d,
            Omega_nd = Omega_nd,
            true_prev_per_pop = true_prev_per_pop,
            pop_proportions = pop_proportions,
            n_pops = n_pops,
            seed = seed
          )
        ))
  
}



#' ## -| ------------------ R function to simulate a single dataset for (mixed binary+ordinal) LC_MVOP  ----------------------------
#' ##
#' ## Extended to include covariates for population (3-level categorical -> 2 dummy variables).
#' ## X matrix: [intercept, dummy_pop2, dummy_pop3] per observation.
#' ## Observation-specific means: mu_i = X_i %*% beta[class, test]
#' ##
#' 
#' #' R_fn_simulate_mixed_binary_ordinal_LC_MVOP_data
#' #' @export
#' R_fn_simulate_mixed_binary_ordinal_LC_MVOP_data <-  function( study_type = "algorithm_benchmarking",
#'                                                              seed,
#'                                                              true_prev_per_pop = c(0.240, 0.088, 0.022),
#'                                                              pop_proportions = NULL,
#'                                                              grouping,
#'                                                              corr_force_positive_DGM = FALSE
#' ) {
#'         
#'         if (study_type == "sim_study") {
#'           
#'              # N_vec <-  c( 300, 
#'              #             3000)
#'              
#'         } else if (study_type == "algorithm_benchmarking") {
#'           
#'              N_vec <-  c( 250,
#'                          1000,
#'                          2500,
#'                          5000, 
#'                          10000)
#'              
#'         } else if (study_type == "algorithm_parallel_scaling_tests") {
#'           
#'              # N_vec <-  c( 500,
#'              #             2500, 
#'              #             10000, 
#'              #             25000, 
#'              #             50000)
#'              
#'         }
#'         ##
#'         ## ---- Test configuration:
#'         ##
#'         n_binary_tests  <-  1L
#'         n_ordinal_tests <-  2L
#'         n_tests <-  n_binary_tests + n_ordinal_tests
#'         ##
#'         ## ---- Ordinal test configuration:
#'         ##
#'         n_cat_per_ord_test <-  c(28L, 31L)
#'         n_thr_per_ord_test <-  n_cat_per_ord_test - 1L
#'         ##
#'         ## ---- Multi-population setup:
#'         n_pops <-  length(true_prev_per_pop)
#'         if (is.null(pop_proportions)) {
#'           pop_proportions <-  rep(1.0 / n_pops, n_pops)
#'         }
#'         stopifnot(length(pop_proportions) == n_pops)
#'         stopifnot(abs(sum(pop_proportions) - 1.0) < 1e-10)
#'         ##
#'         ## ---- Covariate setup (3-level categorical -> intercept + 2 dummies):
#'         ##
#'         n_covariates <-  3L  ## intercept + dummy_pop2 + dummy_pop3
#'         ##
#'         ## X row for each population (reference = pop 1):
#'         ##   Pop 1: (1, 0, 0)
#'         ##   Pop 2: (1, 1, 0)
#'         ##   Pop 3: (1, 0, 1)
#'         ##
#'         X_per_pop <-  matrix(c(1, 0, 0,   ## pop 1 (reference)
#'                               1, 1, 0,   ## pop 2
#'                               1, 0, 1),  ## pop 3
#'                             nrow = n_pops, ncol = n_covariates, byrow = TRUE)
#'         ##
#'         ## ---- Set the seed:
#'         ##
#'         set.seed(seed, kind = "L'Ecuyer-CMRG")
#'         ##
#'         ## ---- Make storage lists:
#'         ##
#'         y_list <-  list()
#'         X_list <-  list()
#'         pop_list <-  list()
#'         Sigma_nd_true_observed_list <-  Sigma_d_true_observed_list <-  list()
#'         prev_true_observed_list <-  Se_true_observed_list <-  Sp_true_observed_list <-  list()
#'         ##
#'         ## ====================================================================================
#'         ## Define coefficients: beta[class][k, test]
#'         ##   class 1 = non-diseased, class 2 = diseased
#'         ##   k = 1: intercept, k = 2: dummy_pop2, k = 3: dummy_pop3
#'         ## ====================================================================================
#'         ##
#'         ## beta_array[[class]] is a (n_covariates x n_tests) matrix
#'         ##
#'         beta_array <-  list()
#'         beta_array[[1]] <-  matrix(NA, nrow = n_covariates, ncol = n_tests)
#'         beta_array[[2]] <-  matrix(NA, nrow = n_covariates, ncol = n_tests)
#'         ##
#'         ## ---- Class 1 (non-diseased):
#'         ##
#'         if (corr_force_positive_DGM == FALSE) {
#'             beta_array[[1]] <-  structure(c(-1.75, -0.236, 0.219, -2.002, 0.031, 0.693, -2.242, 
#'                                             0.258, 1.372), dim = c(3L, 3L))
#'         } else {
#'             beta_array[[1]] <-  structure(c(-1.75, -0.236, 0.219, -2.006, 0.032, 0.693, -2.24, 
#'                                             0.26, 1.374), dim = c(3L, 3L))
#'         }
#'         ##
#'         ## ---- Class 2 (diseased):
#'         ##
#'         if (corr_force_positive_DGM == FALSE) {
#'             beta_array[[2]] <-  structure(c(0.463, -0.134, -0.044, -0.196, -0.336, -0.045, 0.557, 
#'                                           -0.339, -0.72), dim = c(3L, 3L))
#'         } else {
#'             beta_array[[2]] <-  structure(c( 0.458, -0.136, -0.042, -0.2, -0.336, -0.046, 0.552, 
#'                                            -0.34, -0.717), dim = c(3L, 3L))
#'         }
#'         ##
#'         beta_array[[1]]
#'         abs(round(beta_array[[1]], 2)) > 0.50
#'         ##
#'         beta_array[[2]]
#'         abs(round(beta_array[[2]], 2)) > 0.50
#'         ##
#'         ## ====================================================================================
#'         ## Define cutpoints for ordinal tests (same as before):
#'         ## ====================================================================================
#'         C_vec <-  list()
#'         ##
#'         for (c in 1:2) {
#'           C_vec[[c]] <-  list()
#'           for (t_ord in 1:n_ordinal_tests) {
#'             n_thr_t <-  n_thr_per_ord_test[t_ord]
#'             C_vec[[c]][[t_ord]] <-  seq(from = -3.0, to = 3.0, length.out = n_thr_t)
#'           }
#'         }
#'         ##
#'         if (corr_force_positive_DGM == FALSE) {
#'             ## Class = 1, ord_test = 1:
#'             C_vec[[1]][[1]] <-  c(-2.934, -2.466, -2.071, -1.759, -1.458, -1.211, -0.986, -0.799, 
#'                                  -0.638, -0.432, -0.256, -0.078, 0.072, 0.166, 0.441, 0.471, 0.631, 
#'                                   0.761, 0.927, 1.026, 1.109, 1.192, 1.379, 1.507, 1.668, 1.881, 
#'                                   2.245)
#'             ## Class = 2, ord_test = 1:
#'             C_vec[[2]][[1]] <-  c( -2.118, -1.787, -1.687, -1.582, -1.488, -1.223, -1.017, -0.826, 
#'                                   -0.637, -0.519, -0.311, -0.212, -0.156, -0.103, 0.056, 0.192, 
#'                                    0.371, 0.5, 0.769, 0.887, 1.003, 1.25, 1.315, 1.537, 1.752, 1.897, 
#'                                    2.109)
#'             ## Class = 1, ord_test = 2:
#'             C_vec[[1]][[2]] <-  c(-2.964, -2.642, -2.419, -2.081, -1.875, -1.599, -1.395, -1.191, 
#'                                  -0.985, -0.757, -0.586, -0.404, -0.154, 0.013, 0.194, 0.337, 
#'                                   0.431, 0.579, 0.752, 0.869, 1.082, 1.173, 1.348, 1.428, 1.521, 
#'                                   1.617, 1.733, 1.879, 2.075, 2.417)
#'             ## Class = 2, ord_test = 2:
#'             C_vec[[2]][[2]] <-  c(-2.211, -1.878, -1.641, -1.407, -1.284, -1.187, -1.073, -0.941, 
#'                                  -0.805, -0.731, -0.626, -0.541, -0.46, -0.259, -0.123, -0.037, 
#'                                   0.077, 0.248, 0.39, 0.514, 0.746, 0.942, 1.016, 1.062, 1.242, 
#'                                   1.422, 1.562, 1.825, 2.004, 2.16)
#'         } else {
#'             ##
#'             C_vec[[1]][[1]] <-  c(-2.938, -2.47, -2.074, -1.762, -1.462, -1.215, -0.992, -0.805, 
#'                                  -0.643, -0.437, -0.26, -0.079, 0.068, 0.162, 0.439, 0.468, 0.628, 
#'                                  0.756, 0.923, 1.024, 1.107, 1.189, 1.379, 1.508, 1.663, 1.874, 
#'                                  2.23)
#'             ##
#'             C_vec[[2]][[1]] <-  c(-2.12, -1.791, -1.691, -1.587, -1.492, -1.225, -1.018, -0.827, 
#'                                  -0.638, -0.52, -0.312, -0.214, -0.156, -0.103, 0.056, 0.191, 
#'                                  0.369, 0.499, 0.769, 0.888, 1.004, 1.25, 1.315, 1.537, 1.752, 
#'                                  1.898, 2.108)
#'             ##
#'             C_vec[[1]][[2]] <-  c(-2.961, -2.638, -2.415, -2.077, -1.874, -1.597, -1.394, -1.188, 
#'                                  -0.983, -0.753, -0.582, -0.401, -0.151, 0.014, 0.196, 0.336, 
#'                                  0.433, 0.576, 0.751, 0.867, 1.082, 1.175, 1.351, 1.43, 1.521, 
#'                                  1.617, 1.732, 1.877, 2.076, 2.414)
#'             ##
#'             C_vec[[2]][[2]] <-  c(-2.209, -1.879, -1.644, -1.408, -1.282, -1.187, -1.07, -0.942, 
#'                                  -0.806, -0.731, -0.628, -0.542, -0.459, -0.258, -0.123, -0.036, 
#'                                  0.076, 0.246, 0.388, 0.511, 0.744, 0.939, 1.012, 1.058, 1.238, 
#'                                  1.42, 1.559, 1.82, 1.999, 2.156)
#'         }
#'         ##
#'         ## ====================================================================================
#'         ## Define correlation structures (same as before):
#'         ## ====================================================================================
#'         # Omega_CI <-  diag(n_tests)
#'         # ##
#'         # LT_bs <-  c(0.40, 0.75, 1.10)
#'         # Sigma_varied <-  diag(n_tests) + t(t(LT_bs)) %*% (t(LT_bs))
#'         # Omega_varied <-  cov2cor(Sigma_varied)
#'         # Omega_varied <-  round(Omega_varied, 3)
#'         # ##
#'         # LT_bs_half <-  0.5 * LT_bs
#'         # Sigma_varied_half <-  diag(n_tests) + t(t(LT_bs_half)) %*% (t(LT_bs_half))
#'         # Omega_varied_half <-  cov2cor(Sigma_varied_half)
#'         # Omega_varied_half <-  round(Omega_varied_half, 3)
#'         # ##
#'         # ## ----
#'         # ##
#'         # Sigma_highly_varied <-  matrix(c(1, 0.25, 0.25,
#'         #                                 0.25, 1, 0.55,
#'         #                                 0.25, 0.55, 1),
#'         #                               n_tests, n_tests)
#'         # ##
#'         # Omega_highly_varied <-  cov2cor(Sigma_highly_varied)
#'         # Sigma_highly_varied_half <-  0.5 * Sigma_highly_varied
#'         # diag(Sigma_highly_varied_half) <-  rep(1, n_tests)
#'         # Omega_highly_varied_half <-  cov2cor(Sigma_highly_varied_half)
#'         # Sigma_highly_varied_quarter <-  0.25 * Sigma_highly_varied
#'         # diag(Sigma_highly_varied_quarter) <-  rep(1, n_tests)
#'         ##
#'         ## ----
#'         ##
#'         if (corr_force_positive_DGM == FALSE) {
#'             Sigma_Baron_real_nd <-  structure(c( 1, 0.613, 0.589, 
#'                                                 0.613, 1, 0.594, 
#'                                                 0.589, 0.594, 1), 
#'                                              dim = c(3L, 3L))
#'             ##
#'             Omega_Baron_real_nd <-  cov2cor(Sigma_Baron_real_nd)
#'             ##
#'             Sigma_Baron_real_d <-  structure(c(1, 0.44, 0.513, 
#'                                               0.44, 1, 0.592, 
#'                                               0.513, 0.592, 1), 
#'                                             dim = c(3L, 3L))
#'             ##
#'             Omega_Baron_real_d <-  cov2cor(Sigma_Baron_real_d)
#'         } else { 
#'             Sigma_Baron_real_nd <-  structure(c(1, 0.615, 0.589,
#'                                                0.615, 1, 0.594,
#'                                                0.589, 0.594, 1),
#'                                              dim = c(3L, 3L))
#'             ##
#'             Omega_Baron_real_nd <-  cov2cor(Sigma_Baron_real_nd)
#'             ##
#'             Sigma_Baron_real_d <-  structure(c(1, 0.44, 0.515, 
#'                                               0.44, 1, 0.592, 
#'                                               0.515, 0.592, 1), 
#'                                             dim = c(3L, 3L))
#'             ##
#'             Omega_Baron_real_d <-  cov2cor(Sigma_Baron_real_d)
#'         }
#'         
#'         ##
#'         require(matrixcalc)
#'         # stopifnot(is.positive.definite(Omega_varied))
#'         # stopifnot(is.positive.definite(Omega_varied_half))
#'         # stopifnot(is.positive.definite(Omega_highly_varied))
#'         # stopifnot(is.positive.definite(Omega_highly_varied_half))
#'         stopifnot(is.positive.definite(Omega_Baron_real_nd))
#'         stopifnot(is.positive.definite(Sigma_Baron_real_d))
#'         
#'         ii_dataset <-  0
#'         
#'         # for (N in N_vec) {
#'           
#'           ## Before the N loop:
#'           n_cat_per_ord_test_orig <-  n_cat_per_ord_test
#'           n_thr_per_ord_test_orig <-  n_thr_per_ord_test
#'           
#'           for (N in N_vec) {
#'             
#'             ## Restore original counts at start of each iteration:
#'             n_cat_per_ord_test <-  n_cat_per_ord_test_orig
#'             n_thr_per_ord_test <-  n_thr_per_ord_test_orig
#'             
#'             ii_dataset <-  ii_dataset + 1
#'           
#'           ## ====================================================================
#'           ## Set up DGM
#'           ## ====================================================================
#'           # if (DGM == 1) {
#'           #   Omega_d  <-  Omega_CI
#'           #   Omega_nd <-  Omega_CI
#'           # } else if (DGM == 2) {
#'           #   Omega_d  <-  Omega_varied
#'           #   Omega_nd <-  Omega_varied_half
#'           # } else if (DGM == 3) {
#'           #   Omega_d  <-  Omega_highly_varied_half
#'           #   Omega_nd <-  Sigma_highly_varied_quarter
#'           #   diag(Omega_nd) <-  rep(1, n_tests)
#'           # } else if (DGM == 4) {
#'             Omega_nd <-  Omega_Baron_real_nd
#'             Omega_d  <-  Omega_Baron_real_d
#'             diag(Omega_nd) <-  rep(1, n_tests)
#'             diag(Omega_d)  <-  rep(1, n_tests)
#'           # } else {
#'           #   stop("DGM must be 1, 2, 3, or 4")
#'           # }
#'           
#'           L_Omega_d  <-  t(chol(Omega_d))
#'           L_Omega_nd <-  t(chol(Omega_nd))
#'           
#'           ## ====================================================================
#'           ## Assign observations to populations
#'           ## ====================================================================
#'           pop <-  sample(1:n_pops, size = N, replace = TRUE, prob = pop_proportions)
#'           
#'           ## ====================================================================
#'           ## Build X matrix (N x n_covariates)
#'           ## ====================================================================
#'           X_mat <-  X_per_pop[pop, , drop = FALSE]  ## each row is X_per_pop[pop[i], ]
#'           
#'           ## ====================================================================
#'           ## Generate disease indicators (population-specific prevalence)
#'           ## ====================================================================
#'           d_ind <-  integer(N)
#'           for (g in 1:n_pops) {
#'             idx_g <-  which(pop == g)
#'             d_ind[idx_g] <-  rbinom(n = length(idx_g), size = 1, prob = true_prev_per_pop[g])
#'           }
#'           
#'           n_pos <-  sum(d_ind)
#'           n_neg <-  N - n_pos
#'           ## ====================================================================
#'           ## Compute observation-specific means: mu_i[t] = X_i %*% beta[class, , t]
#'           ## ====================================================================
#'           mu_mat <-  matrix(NA, nrow = N, ncol = n_tests)  ## mu_mat[i, t]
#'           
#'           for (i in 1:N) {
#'             cls <-  ifelse(d_ind[i] == 1, 2, 1)  ## class 2 = diseased, class 1 = non-diseased
#'             for (t in 1:n_tests) {
#'               mu_mat[i, t] <-  sum(X_mat[i, ] * beta_array[[cls]][, t])
#'             }
#'           }
#'           ## ====================================================================
#'           ## Generate latent continuous values (multivariate normal)
#'           ## ====================================================================
#'           ## Each observation has its own mean but shares class-specific correlation
#'           pos_idx <-  which(d_ind == 1)
#'           neg_idx <-  which(d_ind == 0)
#'           
#'           latent_results <-  matrix(NA, nrow = N, ncol = n_tests)
#'           
#'           ## Non-diseased: latent ~ MVN(mu_i, Omega_nd) for each i
#'           if (n_neg > 0) {
#'             Z_nd <-  LaplacesDemon::rmvn(n = n_neg, mu = rep(0, n_tests), Sigma = Omega_nd)
#'             latent_results[neg_idx, ] <-  Z_nd + mu_mat[neg_idx, , drop = FALSE]
#'           }
#'           ## Diseased: latent ~ MVN(mu_i, Omega_d) for each i
#'           if (n_pos > 0) {
#'             Z_d <-  LaplacesDemon::rmvn(n = n_pos, mu = rep(0, n_tests), Sigma = Omega_d)
#'             latent_results[pos_idx, ] <-  Z_d + mu_mat[pos_idx, , drop = FALSE]
#'           }
#'           ## ====================================================================
#'           ## Dichotomise/categorise to get observed outcomes y
#'           ## ====================================================================
#'           y <-  matrix(NA_real_, nrow = N, ncol = n_tests)
#'           
#'           ## ---- Binary test(s): threshold at 0
#'           for (t in 1:n_binary_tests) {
#'             y[, t] <-  ifelse(latent_results[, t] > 0, 1, 0)
#'           }
#'           
#'           ## ---- Ordinal tests: use cutpoints to assign categories
#'           for (t_ord in 1:n_ordinal_tests) {
#'             
#'                 t <-  n_binary_tests + t_ord
#'                 n_thr_t <-  n_thr_per_ord_test[t_ord]
#'                 n_cat_t <-  n_cat_per_ord_test[t_ord]
#'                 
#'                 for (i in 1:N) {
#'                       
#'                       ## Select class-specific cutpoints
#'                       if (d_ind[i] == 1) {
#'                         C_t <-  C_vec[[2]][[t_ord]]
#'                       } else {
#'                         C_t <-  C_vec[[1]][[t_ord]]
#'                       }
#'                       
#'                       latent_val <-  latent_results[i, t]
#'                       
#'                       if (latent_val <= C_t[1]) {
#'                         y[i, t] <-  1
#'                       } else if (latent_val > C_t[n_thr_t]) {
#'                         y[i, t] <-  n_cat_t
#'                       } else {
#'                         for (k in 2:n_thr_t) {
#'                           if (latent_val > C_t[k - 1] && latent_val <= C_t[k]) {
#'                             y[i, t] <-  k
#'                             break
#'                           }
#'                         }
#'                       }
#'                   
#'                 }
#'                 
#'           }
#'           ## ====================================================================
#'           ## Post-hoc grouping (reduce to 10 categories each)
#'           ## ====================================================================
#'           if (isTRUE(grouping)) {
#'             
#'                 ## PHQ-9 = ordinal test 1 = column (n_binary_tests + 1)
#'                 ## Original 1-indexed cats 1-28 -> grouped 1-10
#'                 col_phq <-  n_binary_tests + 1
#'                 old <-  y[, col_phq]
#'                 y[, col_phq] <-  ifelse(old <= 6,  1,
#'                                        ifelse(old == 7,   2,
#'                                               ifelse(old == 8,   3,
#'                                                      ifelse(old == 9,   4,
#'                                                             ifelse(old == 10,  5,
#'                                                                    ifelse(old == 11,  6,
#'                                                                           ifelse(old == 12,  7,
#'                                                                                  ifelse(old == 13,  8,
#'                                                                                         ifelse(old == 14,  9,
#'                                                                                                10)))))))))  ## 15-28 -> 10
#'                 
#'                 ## CES-D-10 = ordinal test 2 = column (n_binary_tests + 2)
#'                 ## Original 1-indexed cats 1-31 -> grouped 1-10
#'                 col_cesd <-  n_binary_tests + 2
#'                 old <-  y[, col_cesd]
#'                 y[, col_cesd] <-  ifelse(old <= 8,  1,
#'                                         ifelse(old == 9,   2,
#'                                                ifelse(old == 10,  3,
#'                                                       ifelse(old == 11,  4,
#'                                                              ifelse(old == 12,  5,
#'                                                                     ifelse(old == 13,  6,
#'                                                                            ifelse(old == 14,  7,
#'                                                                                   ifelse(old == 15,  8,
#'                                                                                          ifelse(old == 16,  9,
#'                                                                                                 10)))))))))  ## 17-31 -> 10
#'                 
#'                 ## Update category/threshold counts
#'                 n_cat_per_ord_test <-  c(10L, 10L)
#'                 n_thr_per_ord_test <-  n_cat_per_ord_test - 1L
#'             
#'           }
#'           
#'           ## ====================================================================
#'           ## Compute observed summary quantities
#'           ## ====================================================================
#'           prev_observed_per_pop <-  numeric(n_pops)
#'           for (g in 1:n_pops) {
#'             idx_g <-  which(pop == g)
#'             prev_observed_per_pop[g] <-  round(mean(d_ind[idx_g]), 4)
#'           }
#'           prev_observed_overall <-  round(mean(d_ind), 4)
#'           
#'           Se_observed <-  numeric(n_binary_tests)
#'           Sp_observed <-  numeric(n_binary_tests)
#'           for (t in 1:n_binary_tests) {
#'             if (n_pos > 0) Se_observed[t] <-  round(mean(y[pos_idx, t]), 4)
#'             if (n_neg > 0) Sp_observed[t] <-  round(1 - mean(y[neg_idx, t]), 4)
#'           }
#'           
#'           Se_ord_observed <-  list()
#'           Sp_ord_observed <-  list()
#'           for (t_ord in 1:n_ordinal_tests) {
#'             t <-  n_binary_tests + t_ord
#'             n_cat_t <-  n_cat_per_ord_test[t_ord]
#'             Se_at_thr <-  numeric(n_cat_t - 1)
#'             Sp_at_thr <-  numeric(n_cat_t - 1)
#'             for (k in 1:(n_cat_t - 1)) {
#'               # if (n_pos > 0) Se_at_thr[k] <-  mean(y[pos_idx, t] >= k)
#'               # if (n_neg > 0) Sp_at_thr[k] <-  1 - mean(y[neg_idx, t] >= k)
#'               if (n_pos > 0) Se_at_thr[k] <-  mean(y[pos_idx, t] > k)
#'               if (n_neg > 0) Sp_at_thr[k] <-  1 - mean(y[neg_idx, t] > k)
#'             }
#'             Se_ord_observed[[t_ord]] <-  round(Se_at_thr, 4)
#'             Sp_ord_observed[[t_ord]] <-  round(Sp_at_thr, 4)
#'           }
#'           
#'           Sigma_nd_true_observed <-  cor(latent_results[neg_idx, , drop = FALSE])
#'           Sigma_d_true_observed  <-  cor(latent_results[pos_idx, , drop = FALSE])
#'           
#'           ## ---- Print summary:
#'           cat("\n====================", "| N =", N, "====================\n")
#'           cat("n_pops =", n_pops, "\n")
#'           cat("n_covariates =", n_covariates, "\n")
#'           cat("Observed prev per pop =", prev_observed_per_pop, "\n")
#'           cat("Observed prev overall =", prev_observed_overall, "\n")
#'           cat("Binary Se =", Se_observed, "\n")
#'           cat("Binary Sp =", Sp_observed, "\n")
#'           for (t_ord in 1:n_ordinal_tests) {
#'             cat(sprintf("Ordinal test %d: Se range [%.3f, %.3f], Sp range [%.3f, %.3f]\n",
#'                         t_ord,
#'                         min(Se_ord_observed[[t_ord]]), max(Se_ord_observed[[t_ord]]),
#'                         min(Sp_ord_observed[[t_ord]]), max(Sp_ord_observed[[t_ord]])))
#'           }
#'           
#'           ## ---- Build per-test X matrices (format expected by BayesMVP):
#'           ## X[[class]][[test]] is an (N x n_covariates) matrix
#'           X_for_BayesMVP <-  list()
#'           for (cls in 1:2) {
#'             X_for_BayesMVP[[cls]] <-  list()
#'             for (t in 1:n_tests) {
#'               X_for_BayesMVP[[cls]][[t]] <-  X_mat  ## same X for all classes and tests
#'             }
#'           }
#'           
#'           ## ---- Store:
#'           y_list[[ii_dataset]] <-  y
#'           X_list[[ii_dataset]] <-  X_for_BayesMVP
#'           pop_list[[ii_dataset]] <-  pop
#'           Sigma_nd_true_observed_list[[ii_dataset]] <-  Sigma_nd_true_observed
#'           Sigma_d_true_observed_list[[ii_dataset]] <-  Sigma_d_true_observed
#'           prev_true_observed_list[[ii_dataset]] <-  list(per_pop = prev_observed_per_pop,
#'                                                         overall = prev_observed_overall)
#'           Se_true_observed_list[[ii_dataset]] <-  list(binary = Se_observed,
#'                                                       ordinal = Se_ord_observed)
#'           Sp_true_observed_list[[ii_dataset]] <-  list(binary = Sp_observed,
#'                                                       ordinal = Sp_ord_observed)
#'           
#'         } ## end N loop
#'         
#'         ## ====================================================================
#'         ## Return
#'         ## ====================================================================
#'         return(list(
#'           y_list = y_list,
#'           X_list = X_list,
#'           pop_list = pop_list,
#'           N_vec = N_vec,
#'           n_tests = n_tests,
#'           n_binary_tests = n_binary_tests,
#'           n_ordinal_tests = n_ordinal_tests,
#'           n_cat_per_ord_test = n_cat_per_ord_test,
#'           n_thr_per_ord_test = n_thr_per_ord_test,
#'           n_covariates = n_covariates,
#'           Sigma_nd_true_observed_list = Sigma_nd_true_observed_list,
#'           Sigma_d_true_observed_list  = Sigma_d_true_observed_list,
#'           prev_true_observed_list = prev_true_observed_list,
#'           Se_true_observed_list = Se_true_observed_list,
#'           Sp_true_observed_list = Sp_true_observed_list,
#'           DGM_info = list(
#'             # DGM = DGM,
#'             n_tests = n_tests,
#'             n_binary_tests = n_binary_tests,
#'             n_ordinal_tests = n_ordinal_tests,
#'             n_cat_per_ord_test = n_cat_per_ord_test,
#'             n_thr_per_ord_test = n_thr_per_ord_test,
#'             n_covariates = n_covariates,
#'             beta_array = beta_array,
#'             C_vec = C_vec,
#'             X_per_pop = X_per_pop,
#'             Omega_d  = Omega_d,
#'             Omega_nd = Omega_nd,
#'             true_prev_per_pop = true_prev_per_pop,
#'             pop_proportions = pop_proportions,
#'             n_pops = n_pops,
#'             seed = seed
#'           )
#'         ))
#'   
#' }
#' 
#' 
#' 
#' 








# 
# 
# 
#  
# R_fn_simulate_mixed_binary_ordinal_LC_MVOP_data <-  function( study_type = "algorithm_benchmarking",
#                                                              seed,
#                                                              DGM,
#                                                              true_prev_per_pop = c(0.273, 0.117, 0.0324),
#                                                              pop_proportions = NULL,  ## relative size of each population (must sum to 1)
#                                                              grouping
# ) {
#   
#         if (study_type == "sim_study") {
#           
#               N_vec <-  c(300, 
#                          3000)
#               
#         } else if (study_type == "algorithm_benchmarking") {
#           
#               N_vec <-  c(500,
#                          2500,
#                          10000,
#                          25000,
#                          50000)
#               
#         } else if (study_type == "algorithm_parallel_scaling_tests") {
#           
#               N_vec <-  c(500,
#                          2500,
#                          10000,
#                          25000,
#                          50000)
#               
#         }
#         ##
#         ## ---- Test configuration:
#         ##
#         ## 1 binary test + 2 ordinal tests = 3 tests total
#         n_binary_tests  <-  1L
#         n_ordinal_tests <-  2L
#         n_tests <-  n_binary_tests + n_ordinal_tests
#         ##
#         ## ---- Ordinal test configuration:
#         ##
#         ## Test 2 (ordinal): e.g. 7 categories -> 6 thresholds  (like GAD-7 w/ fewer cats, or PHQ-2 etc.)
#         ## Test 3 (ordinal): e.g. 21 categories -> 20 thresholds (like HADS-A or similar)
#         ## Adjust these to match the real data:
#         n_cat_per_ord_test <-  c(28L, 31L)   ## number of categories for each ordinal test
#         n_thr_per_ord_test <-  n_cat_per_ord_test - 1L  ## number of thresholds = categories - 1
#         ##
#         ## ---- Multi-population setup:
#         n_pops <-  length(true_prev_per_pop)
#         if (is.null(pop_proportions)) {
#           ## Default: equal population sizes
#           pop_proportions <-  rep(1.0 / n_pops, n_pops)
#         }
#         stopifnot(length(pop_proportions) == n_pops)
#         stopifnot(abs(sum(pop_proportions) - 1.0) < 1e-10)
#         ##
#         ## ---- Set the seed (keep OUTSIDE the N loop):
#         ##
#         set.seed(seed, kind = "L'Ecuyer-CMRG")
#         ##
#         ## ---- Make storage lists:
#         ##
#         y_list <-  list()
#         pop_list <-  list()
#         Sigma_nd_true_observed_list <-  Sigma_d_true_observed_list <-  list()
#         prev_true_observed_list <-  Se_true_observed_list <-  Sp_true_observed_list <-  list()
#         true_estimates_observed_list <-  list()
#         ##
#         ## ====================================================================================
#         ## Define Se/Sp for the BINARY test(s)
#         ## ====================================================================================
#         ## Only 1 binary test here:
#         Se_binary <-  0.846
#         Sp_binary <-  0.921
#         Fp_binary <-  1 - Sp_binary
#         ##
#         ## ====================================================================================
#         ## Define mean accuracy (location) for ordinal tests
#         ## ====================================================================================
#         ## beta[class, intercept, test]  - intercept-only model so just 1 covariate (intercept)
#         ## Class 1 = non-diseased, Class 2 = diseased
#         ## These are Phi^{-1}(Fp) and Phi^{-1}(Se) equivalents on probit scale
#         ##
#         ## For ordinal tests, beta defines the LOCATION shift of the latent normal,
#         ## analogous to qnorm(Fp) and qnorm(Se) in the binary case.
#         ##
#         beta_ord <-  array(NA, dim = c(2, n_ordinal_tests))  ## [class, ordinal_test]
#         ##
#         ## Ordinal test 1 (test index 2 overall): moderate accuracy
#         beta_ord[1, 1] <-  -1.556 ## non-diseased location (class 1)
#         beta_ord[2, 1] <-  +0.167 ## diseased location (class 2)
#         ##
#         ## Ordinal test 2 (test index 3 overall): slightly different accuracy  
#         beta_ord[1, 2] <-  -1.253  ## non-diseased location
#         beta_ord[2, 2] <-  +1.253  ## diseased location
#         ##
#         ## ====================================================================================
#         ## Define cutpoints for ordinal tests:
#         ## ====================================================================================
#         ## Cutpoints are class-specific: C_vec[[class]][[ordinal_test]] = vector of thresholds
#         ## These define category boundaries on the probit scale.
#         ##
#         ## Using equally-spaced cutpoints as a simple DGM (these can be replaced with 
#         ## induced-Dirichlet-generated ones for more realistic spacing).
#         ##
#         C_vec <-  list()  ## C_vec[[class]][[ord_test_index]]
#         
#         for (c in 1:2) {
#             
#             C_vec[[c]] <-  list()
#             
#             for (t_ord in 1:n_ordinal_tests) {
#               
#                 n_thr_t <-  n_thr_per_ord_test[t_ord]
#                 ## Generate roughly equally-spaced cutpoints spanning a reasonable range
#                 ## Adjust range based on number of thresholds
#                 range_lower <-  -3.0
#                 range_upper <-  3.0
#                 C_vec[[c]][[t_ord]] <-  seq(from = range_lower, 
#                                            to = range_upper, 
#                                            length.out = n_thr_t)
#               
#             }
#           
#         }
#         ##
#         ## Class = 1, ord_test = 1:
#         ##
#         C_vec[[1]][[1]] <-  c(  -2.721, -2.295, -1.946, -1.67, -1.407, -1.18, -0.974, -0.799, 
#                                -0.644, -0.465, -0.285, -0.138, -0.024, 0.043, 0.268, 0.327, 
#                                0.489, 0.636, 0.876, 0.989, 1.112, 1.233, 1.402, 1.541, 1.709, 
#                                1.918, 2.272)
#         ##
#         ## Class = 2, ord_test = 1:
#         ##
#         C_vec[[2]][[1]] <-  c(-2.049, -1.711, -1.486, -1.325, -1.184, -0.916, -0.792, -0.684, 
#                              -0.552, -0.485, -0.397, -0.3, -0.237, -0.144, -0.028, 0.131, 
#                              0.301, 0.393, 0.628, 0.753, 0.853, 1.11, 1.188, 1.426, 1.651, 
#                              1.809, 2.033)
#         ##
#         ## Class = 1, ord_test = 2:
#         ##
#         C_vec[[1]][[1]] <-  c(-2.402, -2.136, -1.953, -1.682, -1.524, -1.315, -1.16, -1.006, 
#                              -0.848, -0.68, -0.552, -0.42, -0.251, -0.115, 0.016, 0.108, 0.187, 
#                              0.318, 0.453, 0.556, 0.791, 0.977, 1.106, 1.177, 1.373, 1.485, 
#                              1.601, 1.801, 1.991, 2.321)
#         ##
#         ## Class = 2, ord_test = 2:
#         ##
#         C_vec[[2]][[1]] <-  c(-2.072, -1.682, -1.446, -1.255, -1.114, -0.985, -0.866, -0.73, 
#                              -0.609, -0.527, -0.446, -0.37, -0.3, -0.213, -0.119, -0.022, 
#                              0.065, 0.152, 0.254, 0.355, 0.486, 0.617, 0.706, 0.758, 0.927, 
#                              1.179, 1.366, 1.672, 1.9, 2.091)
#         ##
#         ## ====================================================================================
#         ## Define correlation structures:
#         ## ====================================================================================
#         Omega_CI <-  diag(n_tests)
#         ##
#         ## ---- "Varied" structure (rank-1 + diagonal, like latent trait model):
#         ##
#         LT_bs <-  c(0.40, 0.75, 1.10)  ## length = n_tests
#         Sigma_varied <-  diag(n_tests) + t(t(LT_bs)) %*% (t(LT_bs))
#         Omega_varied <-  cov2cor(Sigma_varied)
#         Omega_varied <-  round(Omega_varied, 3)
#         ##
#         LT_bs_half <-  0.5 * LT_bs
#         Sigma_varied_half <-  diag(n_tests) + t(t(LT_bs_half)) %*% (t(LT_bs_half))
#         Omega_varied_half <-  cov2cor(Sigma_varied_half)
#         Omega_varied_half <-  round(Omega_varied_half, 3)
#         ##
#         ## ---- "Highly varied" (heterogeneous) structure - only from LC-MVP model:
#         ##
#         Sigma_highly_varied <-  matrix(c(1,     0.25,  0.25,
#                                         0.25,  1,     0.55,
#                                         0.25,  0.55,  1),
#                                       n_tests, n_tests)
#         Omega_highly_varied <-  cov2cor(Sigma_highly_varied)
#         ##
#         Sigma_highly_varied_half <-  0.5 * Sigma_highly_varied
#         diag(Sigma_highly_varied_half) <-  rep(1, n_tests)
#         Omega_highly_varied_half <-  cov2cor(Sigma_highly_varied_half)
#         ##
#         Sigma_highly_varied_quarter <-  0.25 * Sigma_highly_varied
#         diag(Sigma_highly_varied_quarter) <-  rep(1, n_tests)
#         ##
#         ## ---- Using REAL model-estimates from model fitted to REAL (Baron et al.) depression data:
#         ##
#         # Sigma_Baron_real <-  matrix(c(1,     0.25,  0.25,
#         #                                 0.25,  1,     0.55,
#         #                                 0.25,  0.55,  1),
#         #                               n_tests, n_tests)
#         # Omega_Baron_real <-  cov2cor(Sigma_Baron_real)
#         ##
#         Sigma_Baron_real_nd <-  structure(c( 1, 0.659, 0.709, 
#                                             0.659, 1, 0.672,
#                                             0.709, 0.672, 1),
#                                           dim = c(n_tests, n_tests))
#         Omega_Baron_real_nd <-  cov2cor(Sigma_Baron_real_nd)
#         ##
#         Sigma_Baron_real_d <-  structure(c(1, 0.19, 0.189, 
#                                           0.19, 1, 0.418, 
#                                           0.189, 0.418, 1),
#                                         dim = c(n_tests, n_tests))
#         Omega_Baron_real_d <-  cov2cor(Sigma_Baron_real_d)
#         ##
#         ## ---- Check positive definiteness:
#         ##
#         require(matrixcalc)
#         stopifnot(is.positive.definite(Omega_varied))
#         stopifnot(is.positive.definite(Omega_varied_half))
#         ##
#         stopifnot(is.positive.definite(Omega_highly_varied))
#         stopifnot(is.positive.definite(Omega_highly_varied_half))
#         ##
#         stopifnot(is.positive.definite(Omega_Baron_real_nd))
#         stopifnot(is.positive.definite(Sigma_Baron_real_d))
#         
#         ii_dataset <-  0  ## counter
#         
#         for (N in N_vec) {
#           
#           ii_dataset <-  ii_dataset + 1
#           
#           ## ====================================================================
#           ## Set up DGM
#           ## ====================================================================
#           if (DGM == 1) {
#             
#                 ## DGM 1: Conditional independence
#                 Omega_d  <-  Omega_CI
#                 Omega_nd <-  Omega_CI
#             
#           } else if (DGM == 2) {
#             
#                 ## DGM 2: CD in both groups; varied structure (latent-trait-like)
#                 Omega_d  <-  Omega_varied
#                 Omega_nd <-  Omega_varied_half
#             
#           } else if (DGM == 3) {
#             
#                 ## DGM 3: CD in both groups; highly varied structure (LC-MVP-like)
#                 Omega_d  <-  Omega_highly_varied_half
#                 Omega_nd <-  Sigma_highly_varied_quarter
#                 diag(Omega_nd) <-  rep(1, n_tests)
#                 
#           } else if (DGM == 4) {
#             
#                 Omega_d  <-  Omega_Baron_real_nd
#                 Omega_nd <-  Omega_Baron_real_d
#                 diag(Omega_nd) <-  rep(1, n_tests)
#             
#           } else {
#             stop("DGM must be 1, 2, or 3")
#           }
#           
#           ## ---- PD check:
#           L_Omega_d  <-  t(chol(Omega_d))
#           L_Omega_nd <-  t(chol(Omega_nd))
#           
#           ## ====================================================================
#           ## Assign observations to populations
#           ## ====================================================================
#           pop <-  sample(1:n_pops, size = N, replace = TRUE, prob = pop_proportions)
#           
#           ## ====================================================================
#           ## Generate disease indicators (population-specific prevalence)
#           ## ====================================================================
#           d_ind <-  integer(N)
#           for (g in 1:n_pops) {
#             idx_g <-  which(pop == g)
#             d_ind[idx_g] <-  rbinom(n = length(idx_g), size = 1, prob = true_prev_per_pop[g])
#           }
#           
#           n_pos <-  sum(d_ind)
#           n_neg <-  N - n_pos
#           
#           ## ====================================================================
#           ## Build mean vectors for each class
#           ## ====================================================================
#           ## mu_nd[t] and mu_d[t] for each test t:
#           ##   - Binary test:  mu_nd = qnorm(Fp), mu_d = qnorm(Se)
#           ##   - Ordinal test: mu_nd = beta_ord[1, t_ord], mu_d = beta_ord[2, t_ord]
#           ##
#           mu_nd <-  numeric(n_tests)
#           mu_d  <-  numeric(n_tests)
#           
#           ## Binary test(s):
#           for (t in 1:n_binary_tests) {
#             mu_nd[t] <-  qnorm(Fp_binary)   ## = qnorm(1 - Sp)
#             mu_d[t]  <-  qnorm(Se_binary)
#           }
#           
#           ## Ordinal tests:
#           for (t_ord in 1:n_ordinal_tests) {
#             t <-  n_binary_tests + t_ord  ## overall test index
#             mu_nd[t] <-  beta_ord[1, t_ord]
#             mu_d[t]  <-  beta_ord[2, t_ord]
#           }
#           
#           ## ====================================================================
#           ## Generate latent continuous values (multivariate normal)
#           ## ====================================================================
#           pos_idx <-  which(d_ind == 1)
#           neg_idx <-  which(d_ind == 0)
#           
#           latent_results <-  matrix(NA, nrow = N, ncol = n_tests)
#           
#           if (n_neg > 0) {
#             latent_results[neg_idx, ] <-  LaplacesDemon::rmvn(n = n_neg, mu = mu_nd, Sigma = Omega_nd)
#           }
#           if (n_pos > 0) {
#             latent_results[pos_idx, ] <-  LaplacesDemon::rmvn(n = n_pos, mu = mu_d,  Sigma = Omega_d)
#           }
#           
#           ## ====================================================================
#           ## Dichotomise/categorise to get observed outcomes y
#           ## ====================================================================
#           y <-  matrix(NA_real_, nrow = N, ncol = n_tests)
#           
#           ## ---- Binary test(s): threshold at 0
#           for (t in 1:n_binary_tests) {
#             y[, t] <-  ifelse(latent_results[, t] > 0, 1, 0)
#           }
#           
#           ## ---- Ordinal tests: use cutpoints to assign categories
#           for (t_ord in 1:n_ordinal_tests) {
#             
#             t <-  n_binary_tests + t_ord  ## overall test index
#             n_thr_t <-  n_thr_per_ord_test[t_ord]
#             n_cat_t <-  n_cat_per_ord_test[t_ord]
#             
#             for (i in 1:N) {
#               
#                   ## Select class-specific cutpoints
#                   if (d_ind[i] == 1) {
#                     C_t <-  C_vec[[2]][[t_ord]]  ## diseased
#                   } else {
#                     C_t <-  C_vec[[1]][[t_ord]]  ## non-diseased
#                   }
#                   
#                   ## Assign category based on latent value
#                   latent_val <-  latent_results[i, t]
#                   
#                   if (latent_val <= C_t[1]) {
#                     y[i, t] <-  1  ## first category (1-indexed)
#                   } else if (latent_val > C_t[n_thr_t]) {
#                     y[i, t] <-  n_cat_t  ## last category
#                   } else {
#                     for (k in 2:n_thr_t) {
#                       if (latent_val > C_t[k - 1] && latent_val <= C_t[k]) {
#                         y[i, t] <-  k
#                         break
#                       }
#                     }
#                   }
#                   
#             }
#             
#           }
#           
#           ## ====================================================================
#           ## Compute observed summary quantities
#           ## ====================================================================
#           
#           ## ---- Observed prevalence per population:
#           prev_observed_per_pop <-  numeric(n_pops)
#           for (g in 1:n_pops) {
#                 idx_g <-  which(pop == g)
#                 prev_observed_per_pop[g] <-  round(mean(d_ind[idx_g]), 4)
#           }
#           prev_observed_overall <-  round(mean(d_ind), 4)
#           
#           ## ---- Observed Se/Sp for binary test(s):
#           Se_observed <-  numeric(n_binary_tests)
#           Sp_observed <-  numeric(n_binary_tests)
#           
#           for (t in 1:n_binary_tests) {
#                 if (n_pos > 0) Se_observed[t] <-  round(mean(y[pos_idx, t]), 4)
#                 if (n_neg > 0) Sp_observed[t] <-  round(1 - mean(y[neg_idx, t]), 4)
#           }
#           
#           ## ---- Observed Se/Sp at each threshold for ordinal tests:
#           Se_ord_observed <-  list()
#           Sp_ord_observed <-  list()
#           
#           for (t_ord in 1:n_ordinal_tests) {
#             
#                 t <-  n_binary_tests + t_ord
#                 n_cat_t <-  n_cat_per_ord_test[t_ord]
#                 Se_at_thr <-  numeric(n_cat_t - 1)
#                 Sp_at_thr <-  numeric(n_cat_t - 1)
#                 
#                 for (k in 1:(n_cat_t - 1)) {
#                   ## "positive" = score >= k
#                   if (n_pos > 0) Se_at_thr[k] <-  mean(y[pos_idx, t] >= k)
#                   if (n_neg > 0) Sp_at_thr[k] <-  1 - mean(y[neg_idx, t] >= k)
#                 }
#                 
#                 Se_ord_observed[[t_ord]] <-  round(Se_at_thr, 4)
#                 Sp_ord_observed[[t_ord]] <-  round(Sp_at_thr, 4)
#                 
#           }
#           
#           ## ---- Observed correlations (on latent scale):
#           Sigma_nd_true_observed <-  cor(latent_results[neg_idx, , drop = FALSE])
#           Sigma_d_true_observed  <-  cor(latent_results[pos_idx, , drop = FALSE])
#           
#           ## ---- Print summary:
#           cat("\n==================== DGM", DGM, "| N =", N, "====================\n")
#           cat("n_pops =", n_pops, "\n")
#           cat("Observed prev per pop =", prev_observed_per_pop, "\n")
#           cat("Observed prev overall =", prev_observed_overall, "\n")
#           cat("Binary Se =", Se_observed, "\n")
#           cat("Binary Sp =", Sp_observed, "\n")
#           
#           for (t_ord in 1:n_ordinal_tests) {
#             cat(sprintf("Ordinal test %d: Se range [%.3f, %.3f], Sp range [%.3f, %.3f]\n",
#                         t_ord,
#                         min(Se_ord_observed[[t_ord]]), max(Se_ord_observed[[t_ord]]),
#                         min(Sp_ord_observed[[t_ord]]), max(Sp_ord_observed[[t_ord]])))
#           }
#           
#           ## ---- Store:
#           y_list[[ii_dataset]] <-  y
#           pop_list[[ii_dataset]] <-  pop
#           Sigma_nd_true_observed_list[[ii_dataset]] <-  Sigma_nd_true_observed
#           Sigma_d_true_observed_list[[ii_dataset]] <-  Sigma_d_true_observed
#           prev_true_observed_list[[ii_dataset]] <-  list(
#             per_pop = prev_observed_per_pop,
#             overall = prev_observed_overall
#           )
#           Se_true_observed_list[[ii_dataset]] <-  list(
#             binary = Se_observed,
#             ordinal = Se_ord_observed
#           )
#           Sp_true_observed_list[[ii_dataset]] <-  list(
#             binary = Sp_observed,
#             ordinal = Sp_ord_observed
#           )
#           
#         } ## end N loop
#         
#         ## ====================================================================
#         ## Return
#         ## ====================================================================
#         return(list(
#           y_list = y_list,
#           pop_list = pop_list,
#           ##
#           N_vec = N_vec,
#           n_tests = n_tests,
#           n_binary_tests = n_binary_tests,
#           n_ordinal_tests = n_ordinal_tests,
#           n_cat_per_ord_test = n_cat_per_ord_test,
#           n_thr_per_ord_test = n_thr_per_ord_test,
#           ##
#           Sigma_nd_true_observed_list = Sigma_nd_true_observed_list,
#           Sigma_d_true_observed_list  = Sigma_d_true_observed_list,
#           ##
#           prev_true_observed_list = prev_true_observed_list,
#           Se_true_observed_list = Se_true_observed_list,
#           Sp_true_observed_list = Sp_true_observed_list,
#           ##
#           DGM_info = list(
#             DGM = DGM,
#             n_tests = n_tests,
#             n_binary_tests = n_binary_tests,
#             n_ordinal_tests = n_ordinal_tests,
#             n_cat_per_ord_test = n_cat_per_ord_test,
#             n_thr_per_ord_test = n_thr_per_ord_test,
#             ##
#             Se_binary = Se_binary,
#             Sp_binary = Sp_binary,
#             beta_ord = beta_ord,
#             C_vec = C_vec,
#             ##
#             Omega_d  = Omega_d,
#             Omega_nd = Omega_nd,
#             ##
#             true_prev_per_pop = true_prev_per_pop,
#             pop_proportions = pop_proportions,
#             n_pops = n_pops,
#             seed = seed
#           )
#         ))
#   
# }
# 
# 
# 
# 
# 
# 






















