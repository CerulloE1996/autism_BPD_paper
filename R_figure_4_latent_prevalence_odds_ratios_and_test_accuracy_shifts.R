##
## ---- Figure 4: changes in the true (latent) prevalences, in percentage points (panel A), and shifts in the tests' latent scores,
##      which move their Se and Sp (panel B, probit scale), Model #1 -----------------------------------------------------------------------
##
library(ggplot2)
library(patchwork)
##
## ---- Settings ----------------------------------------------------------------------------------------------------------------------
##
path_of_the_paper_folder        <- "/home/enzocerullo/Documents/Work/PhD_work/Autism_BPD_paper"
path_of_the_fits_folder         <- file.path(path_of_the_paper_folder, "real_APMS_CLC_MVOP_fits")
path_of_the_figures_folder      <- file.path(path_of_the_paper_folder,
                                             "paper_tables_of_the_locked_baseline",
                                             "figures_for_paper_2")
path_of_the_ranking_of_the_fits <- file.path(path_of_the_fits_folder,
                                             "ranking_of_every_locked_baseline_CLC_MVOP_fit_by_marginal_LOO.rds")
##
n_draws_used      <- 4000   ## draws used for the standardised odds ratios, spread evenly over all chains
n_draws_per_block <- 500    ## draws worked on at once
##
##
##
## ---- Model #1 (the best locked-baseline fit by marginal LOO) and its draws ---------------------------------------------------------
##
ranking_of_the_fits  <- readRDS(path_of_the_ranking_of_the_fits)
path_of_model_1      <- file.path(path_of_the_fits_folder, basename(ranking_of_the_fits$files_of_every_fit[1]))
model_1              <- readRDS(path_of_model_1)
draws_of_model_1     <- readRDS(sub(pattern = "[.]rds$", replacement = "_draws.rds", x = path_of_model_1))
stan_data <- model_1$stan_data
##
n_iter_per_chain <- dim(draws_of_model_1$trace_params_main)[1]
n_chains         <- dim(draws_of_model_1$trace_params_main)[2]
draws_of_the_main_params <- matrix(data = draws_of_model_1$trace_params_main, nrow = n_iter_per_chain * n_chains)
colnames(draws_of_the_main_params) <- draws_of_model_1$names_params_main
index_of_the_draws_used  <- round(seq(from = 1, to = n_iter_per_chain * n_chains, length.out = n_draws_used))
draws_of_the_main_params <- draws_of_the_main_params[index_of_the_draws_used, ]
##
##
##
## ---- The population the odds ratios are standardised over (the model's own standardisation profiles and weights) -------------------
##
n_prevalence_covariates      <- stan_data$n_prevalence_covariates
n_pops                       <- length(unique(stan_data$pop))
n_of_each_pop                <- tabulate(stan_data$pop, nbins = n_pops)
X_standardisation <- stan_data$X_prevalence[stan_data$standardisation_index, ]
pop_standardisation          <- stan_data$pop[stan_data$standardisation_index]
standardisation_w            <- stan_data$standardisation_weight / sum(stan_data$standardisation_weight)
##
## Positions of the model's prevalence columns in the full covariate sheet (the smaller models drop ethnicity and
## marital status, sheet positions 5 to 14)
##
if (n_prevalence_covariates == 37) {
        sheet_position_of_each_model_column <- 1:37
} else if (n_prevalence_covariates == 28) {
        sheet_position_of_each_model_column <- c(1:4, 15:37, 38)
} else {
        sheet_position_of_each_model_column <- c(1:4, 15:37)
}
##
##
##
## ---- The contrasts shown in panel A ------------------------------------------------------------------------------------------------
##
## A slope adds one unit for everyone. A level moves everyone to that level against the reference level of its
## factor (the factor's other dummies and its missing indicator set to the values of the reference level).
##
contrasts_shown <- data.frame(label                = c("Female (vs male)",
                                                       "Age (10 years older)",
                                                       "Verbal IQ (15 points higher)",
                                                       "No qualifications (vs degree)",
                                                       "Highest income quintile (Q1 vs Q3)",
                                                       "2nd highest income quintile (Q2 vs Q3)",
                                                       "Lowest income quintile (Q5 vs Q3)",
                                                       "Economically inactive (vs employed)",
                                                       "Social renting (vs owner-occupier)",
                                                       "Any reported benefit (vs none)",
                                                       "Consent to recontact (vs no consent)"),
                              level_sheet_position = c(1, 2, 3, 20, 21, 23, 25, 27, 28, 35, 37),
                              first_factor_column  = c(1, 2, 3, 15, 21, 21, 21, 26, 28, 35, 37),
                              last_factor_column   = c(1, 2, 3, 20, 25, 25, 25, 27, 30, 36, 37),
                              is_a_slope           = c(FALSE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE,
                                                       FALSE, FALSE, FALSE, FALSE))
n_contrasts <- nrow(contrasts_shown)
##
X_of_each_counterfactual <- list()
for (contrast_index in 1:n_contrasts) {
        ##
        column_of_the_level <- match(contrasts_shown$level_sheet_position[contrast_index],
                                     sheet_position_of_each_model_column)
        columns_of_its_factor <- match(contrasts_shown$first_factor_column[contrast_index]:
                                       contrasts_shown$last_factor_column[contrast_index],
                                       sheet_position_of_each_model_column)
        ##
        X_reference <- X_standardisation
        X_changed   <- X_standardisation
        if (contrasts_shown$is_a_slope[contrast_index] == TRUE) {
                X_changed[, column_of_the_level] <- X_changed[, column_of_the_level] + 1
        } else {
                for (model_column in columns_of_its_factor) {
                        X_reference[, model_column] <- min(X_standardisation[, model_column])
                }
                X_changed <- X_reference
                X_changed[, column_of_the_level] <- max(X_standardisation[, column_of_the_level])
        }
        X_of_each_counterfactual[[contrast_index]] <- list(X_reference = X_reference,
                                                           X_changed   = X_changed)
}
##
##
##
## ---- Functions ---------------------------------------------------------------------------------------------------------------------
##
R_fn_draws_of_a_vector_param <- function(draws_of_the_main_params,
                                         param_name,
                                         n_elements) {
        ##
        return(draws_of_the_main_params[, paste0(param_name, "[", 1:n_elements, "]"), drop = FALSE])
        ##
}
##
## Pinkney partially-centred logit prevalence of each population, as in the Stan model (populations in rows,
## draws in columns)
##
R_fn_logit_prevalence_of_each_pop <- function(z_logit_pcp,
                                              mu_logit,
                                              sigma_logit,
                                              n_of_each_pop) {
        ##
        n_pops         <- length(n_of_each_pop)
        mu_in_rows     <- matrix(data = rep(mu_logit, each = n_pops), nrow = n_pops)
        sigma_in_rows  <- matrix(data = rep(sigma_logit, each = n_pops), nrow = n_pops)
        p_of_mu        <- plogis(mu_in_rows)
        Pinkney_w      <- 1 / (1 + n_of_each_pop * (p_of_mu * (1 - p_of_mu) * sigma_in_rows^2))
        tau_wt         <- sigma_in_rows - Pinkney_w * (sigma_in_rows - 1)
        z_logit        <- (z_logit_pcp - mu_in_rows * (1 - Pinkney_w)) / tau_wt
        ##
        return(mu_in_rows + sigma_in_rows * z_logit)
        ##
}
##
## The four population prevalences of one set of linear predictors (people in rows, draws in columns)
##
R_fn_population_prevalences <- function(eta_A,
                                        eta_B,
                                        log_OR,
                                        standardisation_w) {
        ##
        prob_A             <- plogis(eta_A)
        prob_B_given_not_A <- plogis(eta_B)
        prob_B_given_A     <- plogis(sweep(x = eta_B, MARGIN = 2, STATS = log_OR, FUN = "+"))
        ##
        Pr_A           <- colSums(standardisation_w * prob_A)
        Pr_A_and_B     <- colSums(standardisation_w * prob_A * prob_B_given_A)
        Pr_not_A_and_B <- colSums(standardisation_w * (1 - prob_A) * prob_B_given_not_A)
        Pr_B           <- Pr_A_and_B + Pr_not_A_and_B
        ##
        return(list(Pr_A         = Pr_A,
                    Pr_B         = Pr_B,
                    Pr_B_given_A = Pr_A_and_B / Pr_A,
                    Pr_A_given_B = Pr_A_and_B / Pr_B))
        ##
}
##
##
##
## ---- Panel A: changes in the four population-standardised latent prevalences, draw by draw (percentage points) -----------------------
##
outcome_labels <- c(Pr_A         = "Pr(autism)",
                    Pr_B         = "Pr(BPD)",
                    Pr_B_given_A = "Pr(BPD | autism)",
                    Pr_A_given_B = "Pr(autism | BPD)")
n_outcomes <- length(outcome_labels)
difference_draws <- array(data = NA, dim = c(n_draws_used, n_contrasts, n_outcomes))
##
use_pop_prev_prior <- stan_data$use_pop_prev_prior
##
for (first_draw_of_the_block in seq(from = 1, to = n_draws_used, by = n_draws_per_block)) {
        ##
        last_draw_of_the_block <- min(first_draw_of_the_block + n_draws_per_block - 1, n_draws_used)
        draws_in_the_block     <- first_draw_of_the_block:last_draw_of_the_block
        draws_of_the_block <- draws_of_the_main_params[draws_in_the_block, , drop = FALSE]
        ##
        beta_A            <- R_fn_draws_of_a_vector_param(draws_of_the_block, "beta_prevalence_A",
                                                          n_prevalence_covariates)
        beta_B            <- R_fn_draws_of_a_vector_param(draws_of_the_block, "beta_prevalence_B",
                                                          n_prevalence_covariates)
        z_logit_A_pcp     <- t(R_fn_draws_of_a_vector_param(draws_of_the_block, "z_logit_A_pcp", n_pops))
        z_logit_B_pcp     <- t(R_fn_draws_of_a_vector_param(draws_of_the_block, "z_logit_B_pcp", n_pops))
        mu_logit_A        <- draws_of_the_block[, "mu_logit_A"]
        mu_logit_B        <- draws_of_the_block[, "mu_logit_B"]
        sigma_logit_A     <- exp(draws_of_the_block[, "sigma_logit_A_raw"])
        sigma_logit_B     <- exp(draws_of_the_block[, "sigma_logit_B_raw"])
        if (use_pop_prev_prior == 3) {
                mu_logit_B_given_A <- mu_logit_B + exp(draws_of_the_block[, "mu_logit_B_given_A_raw"])
        } else {
                mu_logit_B_given_A <- draws_of_the_block[, "mu_logit_B_given_A_raw"]
        }
        log_OR <- mu_logit_B_given_A - mu_logit_B
        ##
        logit_A_of_each_pop <- R_fn_logit_prevalence_of_each_pop(z_logit_A_pcp, mu_logit_A, sigma_logit_A,
                                                                 n_of_each_pop)
        logit_B_of_each_pop <- R_fn_logit_prevalence_of_each_pop(z_logit_B_pcp, mu_logit_B, sigma_logit_B,
                                                                 n_of_each_pop)
        intercept_A <- logit_A_of_each_pop[pop_standardisation, , drop = FALSE]
        intercept_B <- logit_B_of_each_pop[pop_standardisation, , drop = FALSE]
        ##
        for (contrast_index in 1:n_contrasts) {
                ##
                X_reference <- X_of_each_counterfactual[[contrast_index]]$X_reference
                X_changed   <- X_of_each_counterfactual[[contrast_index]]$X_changed
                ##
                eta_A_reference <- intercept_A + X_reference %*% t(beta_A)
                eta_B_reference <- intercept_B + X_reference %*% t(beta_B)
                eta_A_changed   <- intercept_A + X_changed %*% t(beta_A)
                eta_B_changed   <- intercept_B + X_changed %*% t(beta_B)
                ##
                prevalences_reference <- R_fn_population_prevalences(eta_A             = eta_A_reference,
                                                                     eta_B             = eta_B_reference,
                                                                     log_OR            = log_OR,
                                                                     standardisation_w = standardisation_w)
                prevalences_changed   <- R_fn_population_prevalences(eta_A             = eta_A_changed,
                                                                     eta_B             = eta_B_changed,
                                                                     log_OR            = log_OR,
                                                                     standardisation_w = standardisation_w)
                ##
                for (outcome_index in 1:n_outcomes) {
                        prob_reference <- prevalences_reference[[names(outcome_labels)[outcome_index]]]
                        prob_changed   <- prevalences_changed[[names(outcome_labels)[outcome_index]]]
                        difference_draws[draws_in_the_block, contrast_index, outcome_index] <- 100 * (prob_changed - prob_reference)
                }
                ##
        }
        ##
}
##
difference_summary <- data.frame()
for (contrast_index in 1:n_contrasts) {
        for (outcome_index in 1:n_outcomes) {
                quantiles <- quantile(difference_draws[, contrast_index, outcome_index],
                                      probs = c(0.5, 0.025, 0.975, 0.05, 0.95))
                difference_summary <- rbind(difference_summary,
                                            data.frame(contrast = contrasts_shown$label[contrast_index],
                                                       outcome  = outcome_labels[outcome_index],
                                                       median   = quantiles[1],
                                                       lower    = quantiles[2],
                                                       upper    = quantiles[3],
                                                       lower_90 = quantiles[4],
                                                       upper_90 = quantiles[5]))
        }
}
difference_summary$contrast <- factor(difference_summary$contrast, levels = rev(contrasts_shown$label))
difference_summary$outcome  <- factor(difference_summary$outcome, levels = outcome_labels)
##
##
##
## ---- Panel B: changes in Se and Sp of each latent class at each test's middle chosen cut-off (percentage points), at the model's
##      own baseline case with everyone male vs female, and 10 years older, from the trace by BayesMVP's
##      R_fn_compute_LC_MVOP_Se_Sp_baseline (MetaOrdDTA's R_fn_using_Rcpp_compute_MR_Se_Sp_AUC_baseline for LC-MVOP), one latent
##      class at a time ------------------------------------------------------------------------------------------------------------
##
library(BayesMVP)
n_covs_per_outcome      <- as.matrix(stan_data$n_covs_per_outcome)
n_classes               <- nrow(n_covs_per_outcome)
n_tests                 <- ncol(n_covs_per_outcome)
test_perm               <- as.integer(model_1$test_perm)
##
## beta_vec is stored class by class and, within a class, test by test (in the original test order when the
## draws file says it was re-indexed, in the fitted order otherwise)
##
families_re_indexed <- draws_of_model_1$parameter_families_re_indexed_into_original_test_order
if ("beta_vec" %in% families_re_indexed) {
        slot_of_each_test         <- 1:n_tests
        n_covs_of_each_class_slot <- n_covs_per_outcome
} else {
        slot_of_each_test         <- match(1:n_tests, test_perm)
        n_covs_of_each_class_slot <- n_covs_per_outcome[, test_perm, drop = FALSE]
}
offset_of_each_class_slot <- matrix(data = 0, nrow = n_classes, ncol = n_tests)
running_offset <- 0
for (class_index in 1:n_classes) {
        for (slot_index in 1:n_tests) {
                offset_of_each_class_slot[class_index, slot_index] <- running_offset
                running_offset <- running_offset + n_covs_of_each_class_slot[class_index, slot_index]
        }
}
##
tests_shown           <- c("ADOS-4" = 1, "AQ-20" = 3, "SCID-II" = 2, "BPD screen" = 4)
latent_classes_shown  <- c("Neither condition" = 1, "Autism only" = 2, "BPD only" = 3, "Autism and BPD" = 4)
covariates_shown      <- c("Female (vs male)" = 2, "Age (10 years older)" = 3)
colours_of_the_latent_classes <- c("Neither condition" = "#0072B2",
                                   "Autism only"       = "#009E73",
                                   "BPD only"          = "#CC79A7",
                                   "Autism and BPD"    = "#E69F00")
##
covariate_is_a_slope  <- c(FALSE, TRUE)
##
## Which conditions each latent class has (rows: neither, autism only, BPD only, both; columns: autism, BPD), and the class with only
## each condition (the intercept of its reference test is set by the model's label constraint)
##
class_has_the_condition        <- matrix(data = c(0, 1, 0, 1,
                                                  0, 0, 1, 1), nrow = n_classes, ncol = 2)
class_with_only_each_condition <- c(2, 3)
##
n_beta_vec                   <- running_offset
n_thr_of_each_test           <- stan_data$n_thr_per_ord_test
first_threshold_of_each_test <- cumsum(c(0, n_thr_of_each_test))[1:n_tests]
cutoff_of_each_test          <- stan_data$chosen_cutoffs[1, , 2]   ## the middle of the model's three chosen cut-offs (score at or above it)
value_of_male                <- min(stan_data$X[1, 1, , covariates_shown[["Female (vs male)"]]])
value_of_female              <- max(stan_data$X[1, 1, , covariates_shown[["Female (vs male)"]]])
##
## The draws of beta_vec and of the cut-points (C_vec_out, original test order), the same draws as panel A
##
draws_of_beta_vec <- draws_of_the_main_params[, paste0("beta_vec[", 1:n_beta_vec, "]"), drop = FALSE]
names_of_the_generated_quantities <- draws_of_model_1$names_generated_quantities
columns_of_C  <- grep(pattern = "^C_vec_out\\[", x = names_of_the_generated_quantities)
columns_of_Pr <- grep(pattern = "^Pr_positive_baseline_ord\\[", x = names_of_the_generated_quantities)
draws_of_C  <- matrix(data = draws_of_model_1$trace_generated_quantities[, , columns_of_C],
                      nrow = n_iter_per_chain * n_chains)[index_of_the_draws_used, , drop = FALSE]
draws_of_Pr <- matrix(data = draws_of_model_1$trace_generated_quantities[, , columns_of_Pr],
                      nrow = n_iter_per_chain * n_chains)[index_of_the_draws_used, , drop = FALSE]
colnames(draws_of_C)  <- names_of_the_generated_quantities[columns_of_C]
colnames(draws_of_Pr) <- names_of_the_generated_quantities[columns_of_Pr]
##
accuracy_change_summary <- data.frame()
largest_difference_from_the_model <- 0
for (class_index in 1:n_classes) {
        ##
        ## This class's betas (original test order), with the label constraint of the Stan model on the intercept of the class with
        ## only each reference test's condition: (m_c0 - rem_c1 + exp(u0)) / x0, at the model's baseline case and cut-off category
        ##
        trace_beta <- array(data = NA, dim = c(n_draws_used, 1, 2 * sum(n_covs_of_each_class_slot[class_index, ])))
        names_of_trace_beta <- character(0)
        column_of_trace_beta <- 0
        for (test_index in 1:n_tests) {
                ##
                slot_index <- slot_of_each_test[test_index]
                n_covs     <- n_covs_of_each_class_slot[class_index, slot_index]
                beta_draws <- draws_of_beta_vec[, offset_of_each_class_slot[class_index, slot_index] + 1:n_covs, drop = FALSE]
                condition_of_the_test <- stan_data$test_condition[test_index]
                ##
                if ((stan_data$use_label_constraint == 1) &&
                    (test_index == stan_data$reference_test[condition_of_the_test]) &&
                    (stan_data$is_perfect_ref[slot_index] == 0) &&
                    (class_index == class_with_only_each_condition[condition_of_the_test])) {
                        n_covs_of_neither     <- n_covs_of_each_class_slot[1, slot_index]
                        beta_of_neither       <- draws_of_beta_vec[, offset_of_each_class_slot[1, slot_index] + 1:n_covs_of_neither,
                                                                   drop = FALSE]
                        baseline_of_neither   <- stan_data$baseline_case[1, test_index, 1:n_covs_of_neither]
                        baseline_of_the_class <- stan_data$baseline_case[class_index, test_index, 1:n_covs]
                        threshold_of_the_cut  <- first_threshold_of_each_test[test_index] + stan_data$cutoff_category[test_index] - 1
                        m_c0   <- as.vector(beta_of_neither %*% baseline_of_neither) -
                                  draws_of_C[, paste0("C_vec_out[1,", threshold_of_the_cut, "]")]
                        rem_c1 <- as.vector(beta_draws[, -1, drop = FALSE] %*% baseline_of_the_class[-1]) -
                                  draws_of_C[, paste0("C_vec_out[", class_index, ",", threshold_of_the_cut, "]")]
                        beta_draws[, 1] <- (m_c0 - rem_c1 + exp(beta_draws[, 1])) / baseline_of_the_class[1]
                }
                ##
                ## (the same class as the "non-diseased" class 1 and the "diseased" class 2 of the LC-MVOP function)
                for (class_of_the_function in 1:2) {
                        trace_beta[, 1, column_of_trace_beta + 1:n_covs] <- beta_draws
                        names_of_trace_beta <- c(names_of_trace_beta,
                                                 paste0("beta[", class_of_the_function, ",", 1:n_covs, ",", test_index, "]"))
                        column_of_trace_beta <- column_of_trace_beta + n_covs
                }
        }
        dimnames(trace_beta) <- list(NULL, NULL, names_of_trace_beta)
        ##
        n_C <- sum(n_thr_of_each_test)
        trace_C <- array(data = NA, dim = c(n_draws_used, 1, 2 * n_C))
        trace_C[, 1, 1:n_C]           <- draws_of_C[, paste0("C_vec_out[", class_index, ",", 1:n_C, "]")]
        trace_C[, 1, n_C + 1:n_C]     <- draws_of_C[, paste0("C_vec_out[", class_index, ",", 1:n_C, "]")]
        dimnames(trace_C) <- list(NULL, NULL, c(paste0("C_vec[1,", 1:n_C, "]"), paste0("C_vec[2,", 1:n_C, "]")))
        ##
        n_covs_of_the_function <- rbind(n_covs_of_each_class_slot[class_index, slot_of_each_test],
                                        n_covs_of_each_class_slot[class_index, slot_of_each_test])
        ##
        ## The profiles: the model's own baseline case of the class, everyone male vs female, and 10 years older
        ##
        baseline_of_each_test <- list()
        for (test_index in 1:n_tests) {
                baseline_of_each_test[[test_index]] <- stan_data$baseline_case[class_index, test_index,
                                                                               1:n_covs_of_each_class_slot[class_index, slot_of_each_test[test_index]]]
        }
        ##
        Pr_positive_of_each_profile <- list()
        profiles <- list(model_baseline = baseline_of_each_test)
        for (covariate_index in seq_along(covariates_shown)) {
                column_of_the_covariate <- covariates_shown[[covariate_index]]
                reference <- baseline_of_each_test
                changed   <- baseline_of_each_test
                for (test_index in 1:n_tests) {
                        if (covariate_is_a_slope[covariate_index] == TRUE) {
                                changed[[test_index]][column_of_the_covariate]   <- baseline_of_each_test[[test_index]][column_of_the_covariate] + 1
                        } else {
                                reference[[test_index]][column_of_the_covariate] <- value_of_male
                                changed[[test_index]][column_of_the_covariate]   <- value_of_female
                        }
                }
                profiles[[paste0("reference_", covariate_index)]] <- reference
                profiles[[paste0("changed_", covariate_index)]]   <- changed
        }
        for (profile_name in names(profiles)) {
                Se_Sp_of_the_profile <- R_fn_compute_LC_MVOP_Se_Sp_baseline(trace_beta         = trace_beta,
                                                                            trace_C            = trace_C,
                                                                            baseline_case_nd   = profiles[[profile_name]],
                                                                            baseline_case_d    = profiles[[profile_name]],
                                                                            n_covs_per_outcome = n_covs_of_the_function,
                                                                            n_binary_tests     = 0,
                                                                            n_ordinal_tests    = n_tests,
                                                                            n_thr_per_ord_test = n_thr_of_each_test,
                                                                            C_param_name       = "C_vec",
                                                                            test_names         = NULL,
                                                                            debugging          = FALSE,
                                                                            n_cat_per_test     = NULL,
                                                                            test_perm          = NULL)
                ## (Pr(positive) of this class = the "Se" of the function, whose "diseased" class is this class)
                Pr_positive_of_each_profile[[profile_name]] <- Se_Sp_of_the_profile$Se_baseline
        }
        ##
        ## The model's own Pr_positive_baseline_ord, at its baseline case, against the function's
        ##
        for (test_index in 1:n_tests) {
                for (k in 1:n_thr_of_each_test[test_index]) {
                        difference_from_the_model <- max(abs(Pr_positive_of_each_profile$model_baseline[, 1, test_index, k] -
                                                             draws_of_Pr[, paste0("Pr_positive_baseline_ord[", class_index, ",", test_index, ",", k, "]")]))
                        largest_difference_from_the_model <- max(largest_difference_from_the_model, difference_from_the_model)
                }
        }
        ##
        ## Changes in Se (a class with the test's condition) or Sp (a class without it), at the middle chosen cut-off
        ##
        for (covariate_index in seq_along(covariates_shown)) {
                for (test_label in names(tests_shown)) {
                        test_index <- tests_shown[[test_label]]
                        k <- cutoff_of_each_test[test_index]
                        has_the_condition <- (class_has_the_condition[class_index, stan_data$test_condition[test_index]] == 1)
                        Pr_reference <- Pr_positive_of_each_profile[[paste0("reference_", covariate_index)]][, 1, test_index, k]
                        Pr_changed   <- Pr_positive_of_each_profile[[paste0("changed_", covariate_index)]][, 1, test_index, k]
                        change_draws <- if (has_the_condition == TRUE) 100 * (Pr_changed - Pr_reference) else 100 * (Pr_reference - Pr_changed)
                        quantiles <- quantile(change_draws, probs = c(0.5, 0.025, 0.975, 0.05, 0.95))
                        accuracy_change_summary <- rbind(accuracy_change_summary,
                                                         data.frame(covariate    = names(covariates_shown)[covariate_index],
                                                                    test         = paste0(test_label, " (", k, "+)"),
                                                                    latent_class = names(latent_classes_shown)[class_index],
                                                                    measure      = if (has_the_condition == TRUE) "Sensitivity" else "Specificity",
                                                                    median       = quantiles[1],
                                                                    lower        = quantiles[2],
                                                                    upper        = quantiles[3],
                                                                    lower_90     = quantiles[4],
                                                                    upper_90     = quantiles[5]))
                }
        }
        ##
}
cat("largest difference from the model's own Pr_positive_baseline_ord:", largest_difference_from_the_model, "\n")
accuracy_change_summary$covariate    <- factor(accuracy_change_summary$covariate, levels = names(covariates_shown))
accuracy_change_summary$test         <- factor(accuracy_change_summary$test,
                                               levels = rev(paste0(names(tests_shown), " (", cutoff_of_each_test[tests_shown], "+)")))
accuracy_change_summary$latent_class <- factor(accuracy_change_summary$latent_class,
                                               levels = rev(names(latent_classes_shown)))
##
##
##
## ---- Plots -------------------------------------------------------------------------------------------------------------------------
##
colours_of_the_outcomes <- c("Pr(autism)"       = "#0072B2",
                             "Pr(BPD)"          = "#D55E00",
                             "Pr(BPD | autism)" = "#E69F00",
                             "Pr(autism | BPD)" = "#009E73")
##
plot_A <- ggplot(data = difference_summary, mapping = aes(x = median, y = contrast, colour = outcome)) +
          geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
          geom_errorbarh(mapping = aes(xmin = lower, xmax = upper), height = 0.0, linewidth = 0.5) +
          geom_errorbarh(mapping = aes(xmin = lower_90, xmax = upper_90), height = 0.0, linewidth = 1.6) +
          geom_point(size = 2.4) +
          facet_wrap(~ outcome, scales = "free_x", ncol = 2) +
          scale_colour_manual(values = colours_of_the_outcomes, breaks = outcome_labels, guide = "none") +
          labs(tag = "A",
               x   = "Change in the true (latent) prevalence, percentage points\n(standardised over the APMS 2007 population; thick bars 90% CrI, thin bars 95% CrI)",
               y   = NULL) +
          theme_minimal(base_size = 11) +
          theme(plot.tag           = element_text(face = "bold", size = 14),
                strip.background   = element_rect(fill = "grey94", colour = NA),
                strip.text         = element_text(face = "bold", size = 10.5),
                axis.title.x       = element_text(face = "bold"),
                panel.grid.minor   = element_blank(),
                panel.grid.major.y = element_blank())
##
plot_B <- ggplot(data = accuracy_change_summary, mapping = aes(x = median, y = test, colour = latent_class, shape = measure)) +
          geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
          geom_errorbarh(mapping = aes(xmin = lower, xmax = upper), height = 0.0, linewidth = 0.5,
                         position = position_dodge(width = 0.75)) +
          geom_errorbarh(mapping = aes(xmin = lower_90, xmax = upper_90), height = 0.0, linewidth = 1.4,
                         position = position_dodge(width = 0.75)) +
          geom_point(size = 2.6, position = position_dodge(width = 0.75)) +
          facet_wrap(~ covariate, scales = "free_x", ncol = 1) +
          scale_colour_manual(values = colours_of_the_latent_classes, breaks = names(latent_classes_shown),
                              name = "Latent class") +
          scale_shape_manual(values = c("Sensitivity" = 16, "Specificity" = 17), name = "Test accuracy") +
          labs(tag = "B",
               x   = "Change in test Se / Sp at the cut-off, percentage points\n(at the model's baseline case; thick bars 90% CrI, thin bars 95% CrI)",
               y   = NULL) +
          theme_minimal(base_size = 11) +
          theme(plot.tag           = element_text(face = "bold", size = 14),
                strip.background   = element_rect(fill = "grey94", colour = NA),
                strip.text         = element_text(face = "bold", size = 10.5),
                axis.title.x       = element_text(face = "bold"),
                legend.position    = "bottom",
                legend.title       = element_text(face = "bold"),
                panel.grid.minor   = element_blank(),
                panel.grid.major.y = element_blank()) +
          theme(legend.box = "vertical") +
          guides(colour = guide_legend(nrow = 2, byrow = TRUE), shape = guide_legend(nrow = 1))
##
plot_of_figure_4 <- plot_A + plot_B + plot_layout(widths = c(1.35, 1))
##
ggsave(filename = file.path(path_of_the_figures_folder, "fig_4_APMS_sex_age_and_covariate_effects.png"),
       plot     = plot_of_figure_4,
       width    = 16,
       height   = 9,
       dpi      = 300,
       bg       = "white")
ggsave(filename = file.path(path_of_the_figures_folder, "fig_4_APMS_sex_age_and_covariate_effects.pdf"),
       plot     = plot_of_figure_4,
       width    = 16,
       height   = 9,
       bg       = "white")
























