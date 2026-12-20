## the accuracy covariates of the best CLC-MVOP fits side by side, one column per fit (the fits of the side-by-side table, in its
## order): every coefficient whose 95% posterior interval excludes 0 in at least one of the fits, on the probit scale of the test's
## latent score, posterior median (2.5%, 97.5%); printed as the rows of the paper's appendix table (pasted into the live Overleaf
## project). beta_vec is laid out class by class, then test by test, then covariate by covariate (CLC_MVOP_lp_grad_common_T.hpp,
## the per-class regression coefficients): classes 1 = neither condition, 2 = autism only, 3 = BPD only, 4 = both (the class
## constants of CLC_MVOP_cpp_skeleton.stan); tests 1 = ADOS-4, 2 = SCID-II, 3 = AQ-20, 4 = BPD screen; covariates 1 = the
## intercept, 2 to 37 the 36 of the priors sheet (tab Meas_Covariates_41x8), 38 consent to recontact, 39 to 49 the selection
## groups 2 to 12 against group 1
repo_dir <- getwd()
setwd(file.path(repo_dir, "real_APMS_CLC_MVOP_fits"))
locked_baseline_mode <- TRUE   ## (the locked-baseline fits, the paper's; FALSE = the older lbl1LB fits)
ranking_file <- if (locked_baseline_mode) "ranking_of_every_locked_baseline_CLC_MVOP_fit_by_marginal_LOO.rds" else "ranking_of_every_lbl1LB_CLC_MVOP_fit_by_marginal_LOO.rds"
if (locked_baseline_mode && file.exists(ranking_file)) {
  ranking_top <- readRDS(file = ranking_file)
  files_of_the_fits <- ranking_top$files_of_every_fit[ranking_top$models_of_the_best_fits]
} else {
  end_of_the_name <- "_prior_on_B_given_not_A_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern_with_loo.rds"
  files_of_the_fits <- c("CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_SDx2_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern.rds",
                         "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains45_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_SDx2_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_marginal_priors_modern_PopSe.rds",
                         "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern_PopSe.rds",
                         "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern.rds",
                         "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_SDx2_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_marginal_priors_modern.rds",
                         "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern.rds",
                         "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains90_no_pooling_LKJ_8_4_4_4_popmed4K50SD0.5_mainlib_SDx2_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_marginal_priors_modern_PopSe.rds")
}
## (the coefficients in the ORIGINAL test order: the skeleton's transformed beta[c, t, k], which is beta_vec mapped back through the
##  fit's own test order; each fit chose its own test order before burn-in, so beta_vec of a fit saved before the re-indexing is in
##  that fitted order, see R_put_the_saved_CLC_fits_in_the_original_test_order.R)
summaries <- list()
summaries_are_main <- logical(length(files_of_the_fits))
beta_vec_layout <- vector("list", length(files_of_the_fits))
keep_acc_list <- vector("list", length(files_of_the_fits))
for (i in 1:length(files_of_the_fits)) {
  fit_i <- readRDS(file = files_of_the_fits[i])
  ncol_x_i <- as.integer(dim(fit_i$stan_data$X)[4L])
  tag_i <- paste0(files_of_the_fits[i], " ", if (!is.null(fit_i$run_tag)) fit_i$run_tag else "")
  keep_acc_i <- if (ncol_x_i == 49L) seq_len(49L) else if (grepl("_acc_IQ_qual_socio", tag_i)) c(1L, 2L, 3L, 4L, 5L, 16L:49L) else if (grepl("_acc_IQ_qual", tag_i)) c(1L, 2L, 3L, 4L, 5L, 16L:21L, 38L:49L) else if (grepl("_acc_core", tag_i)) c(1L, 2L, 3L, 38L:49L) else if (grepl("_acc_none", tag_i)) c(1L, 38L:49L) else stop(paste0("unknown accuracy covariate subset (ncol X = ", ncol_x_i, ") for ", files_of_the_fits[i]))
  if (length(keep_acc_i) != ncol_x_i) stop(paste0("keep_acc length mismatch (", length(keep_acc_i), " vs ", ncol_x_i, ") for ", files_of_the_fits[i]))
  keep_acc_list[[i]] <- keep_acc_i
  st_i <- if (!is.null(fit_i$summary_transformed)) as.data.frame(fit_i$summary_transformed, check.names = FALSE) else data.frame()
  if (nrow(st_i) > 0 && any(grepl("^beta\\[", st_i$parameter))) {
    summaries[[i]] <- st_i
    summaries_are_main[i] <- FALSE
  } else {
    summaries[[i]] <- as.data.frame(fit_i$summary_main, check.names = FALSE)
    summaries_are_main[i] <- TRUE
    n_covs_mat <- as.matrix(fit_i$stan_data$n_covs_per_outcome)
    n_t <- ncol(n_covs_mat); n_c <- nrow(n_covs_mat)
    perm_i <- if (!is.null(fit_i$test_perm)) as.integer(fit_i$test_perm) else seq_len(n_t)
    dr_path_i <- sub("[.]rds$", "_draws.rds", files_of_the_fits[i])
    reindexed_i <- if (file.exists(dr_path_i)) ("beta_vec" %in% readRDS(dr_path_i)$parameter_families_re_indexed_into_original_test_order) else isTRUE(fit_i$beta_vec_in_the_original_test_order)
    inv_perm_i <- if (reindexed_i) seq_len(n_t) else match(seq_len(n_t), perm_i)
    n_covs_fitted <- if (reindexed_i) n_covs_mat else n_covs_mat[, perm_i, drop = FALSE]
    offs_mat <- matrix(0L, nrow = n_c, ncol = n_t)
    cur_off <- 0L
    for (cc in seq_len(n_c)) for (sl in seq_len(n_t)) { offs_mat[cc, sl] <- cur_off; cur_off <- cur_off + as.integer(n_covs_fitted[cc, sl]) }
    beta_vec_layout[[i]] <- list(inv_perm = inv_perm_i, offs = offs_mat, n_covs = n_covs_fitted, is_perfect_ref = as.integer(fit_i$stan_data$is_perfect_ref))
  }
}
##
## ---- the labels: the 36 covariates of the sheet (the file the builder reads), consent, and the 11 selection groups 2 to 12 (the
##      phase-one groups of R_fn_build_locked_APMS_4_prior_sets.R, APMS_FULL_ASPD_STRATA = 1)
labels_of_the_sheet <- as.character(readRDS(file = file.path(repo_dir, "real_apms_wider_PrBA/all4_P2_PrBA_1_to_35.rds"))$stan_data_by_model[[1]]$stan_data$prevalence_covariate_labels)
names_of_the_groups <- c(paste0("no psychosis, ASPD stratum ", 1:7), "no psychosis, ASPD stratum 8-9", "psychosis, ASPD stratum 1",
                         "psychosis, ASPD stratum 2-9", "no psychosis, no ASPD item answered", "psychosis, no ASPD item answered")
labels_of_the_covariates <- c("intercept", labels_of_the_sheet, "consent_to_recontact", paste0("group: ", names_of_the_groups[2:12]))
if (length(labels_of_the_covariates) != 49) stop("there are not 49 accuracy covariates")
fn_label_in_words <- function(label) {
  words <- sub(pattern = "^age_decades_centred$", replacement = "age (per decade)", x = label)
  words <- sub(pattern = "_centred", replacement = " (centred)", x = words)
  words <- sub(pattern = "verbal_iq", replacement = "verbal IQ", x = words)
  words <- gsub(pattern = "_vs_", replacement = " vs ", x = words)
  words <- gsub(pattern = "_", replacement = " ", x = words)
  words <- sub(pattern = "^sex female$", replacement = "female", x = words)
  return(paste0(toupper(substr(words, 1, 1)), substr(words, 2, nchar(words))))
}
names_of_the_tests <- c("ADOS-4", "SCID-II", "AQ-20", "BPD screen")
names_of_the_classes <- c("neither", "autism only", "BPD only", "both")
##
## ---- every coefficient (not the intercepts) whose 95% interval excludes 0 in at least one fit
n_columns <- length(summaries)
## (the paper's table has 8 model columns; the ones without a fit yet stay empty)
n_model_columns_in_the_paper <- n_columns
empty_cells <- paste(rep(" &", n_model_columns_in_the_paper - n_columns), collapse = "")
row_lines <- c()
n_kept <- 0
for (test in 1:4) {
  rows_of_the_test <- c()
  for (class in 1:4) {
    for (k in 2:49) {
      cells <- c()
      excludes_zero <- FALSE
      for (i in 1:n_columns) {
        col_k <- match(k, keep_acc_list[[i]])
        if (is.na(col_k)) { cells <- c(cells, "--"); next }
        if (summaries_are_main[i]) {
          lay_i <- beta_vec_layout[[i]]
          sl_i <- lay_i$inv_perm[test]
          if (lay_i$is_perfect_ref[test] == 1L || col_k > lay_i$n_covs[class, sl_i]) { cells <- c(cells, "--"); next }
          parameter <- paste0("beta_vec[", lay_i$offs[class, sl_i] + col_k, "]")
        } else {
          parameter <- paste0("beta[", class, ",", test, ",", col_k, "]")
        }
        h <- which(summaries[[i]]$parameter == parameter)
        if (length(h) != 1) { cells <- c(cells, "--"); next }
        q <- unlist(summaries[[i]][h, c("50%", "2.5%", "97.5%")])
        if ((q[2] > 0) || (q[3] < 0)) excludes_zero <- TRUE
        cells <- c(cells, sprintf("$%.2f$ $(%.2f, %.2f)$", q[1], q[2], q[3]))
      }
      if (excludes_zero) {
        rows_of_the_test <- c(rows_of_the_test, paste0(names_of_the_classes[class], " & ", fn_label_in_words(label = labels_of_the_covariates[k]), " & ",
                                                       paste(cells, collapse = " & "), empty_cells, " \\\\"))
        n_kept <- n_kept + 1
      }
    }
  }
  if (length(rows_of_the_test) > 0) {
    row_lines <- c(row_lines, "%%%%", paste0("\\multicolumn{", n_model_columns_in_the_paper + 2, "}{l}{\\textbf{", names_of_the_tests[test], "}} \\\\"), "%%%%", rows_of_the_test, "%%%%", "\\hline")
  }
}
row_lines <- row_lines[-((length(row_lines) - 1):length(row_lines))]
cat("kept", n_kept, "of", 4 * 4 * 48, "coefficients\n")
cat("==== ROWS FOR THE PAPER ====\n")
cat(row_lines, sep = "\n")
##
##
## ---- one covariate table a model, for the appendix: every model with all the covariates in the top set (rank 1 and every fit
##      within 1.96 SE of it by marginal LOO) or within 1.96 SE of the best of its group (the cut-points not pooled, ranks 20 to
##      26; the 2007 definition, ranks 28 and 29), and (14), the one pooled fit with the default pooling prior outside the top set;
##      numbered by their rank in table_LOO_every_CLC_MVOP_fit (R_table_the_posteriors_of_the_best_CLC_fits_side_by_side.R ranks
##      every fit together), from each model's own draws: the odds ratio of each prevalence covariate on Pr(autism) and on
##      Pr(BPD | no autism), then the probit coefficient of each accuracy covariate on each test's latent score within each class;
##      median, 95% and 90% intervals and Pr(effect > 0); kept when the 95% interval excludes 0, or the 90% interval excludes 0 and
##      the effect is at least smallest_meaningful_effect on its own scale (log odds or probit; marked with a dagger); sex and age
##      always kept
smallest_meaningful_effect <- 0.25
condition_of_each_test <- c("A", "B", "A", "B")
labels_of_the_prevalence_covariates <- c(labels_of_the_sheet, "consent_to_recontact", "in_a_high_ASPD_group")
labels_of_sex_and_age <- c("sex_female", "age_decades_centred")
## (the ranking of every fit by marginal LOO, from R_table_the_posteriors_of_the_best_CLC_fits_side_by_side.R, run first: a model's
##  number is its rank; the models with a table are those of the top set or within 1.96 SE of the best of their group, and the seven
##  fits of the side-by-side covariate tables above)
ranking <- readRDS(file = ranking_file)
models_of_the_top_set <- as.integer(ranking$models_of_the_best_fits)
model_numbers <- sort(unique(c(models_of_the_top_set, unlist(ranking$models_within_noise_of_each_group), match(files_of_the_fits, ranking$files_of_every_fit))))
model_numbers <- model_numbers[!is.na(model_numbers) & (model_numbers <= length(ranking$files_of_every_fit))]
## (only the models with every accuracy covariate and either all prevalence covariates or the winning all-but-ethnicity/marital-status
##  set (_prev_IQ_qual_socio) in locked-baseline mode; strictly smaller ladder steps have different covariate blocks)
model_numbers <- if (locked_baseline_mode) {
  model_numbers[!grepl(pattern = "_prev_(none|core|IQ_qual([^_]|$))|_acc_(none|core|IQ_qual)", x = ranking$files_of_every_fit[model_numbers])]
} else {
  model_numbers[!grepl(pattern = "_prev_|_acc_(none|core|IQ_qual)", x = ranking$files_of_every_fit[model_numbers])]
}
models_of_the_top_set <- intersect(models_of_the_top_set, model_numbers)
files_of_each_model <- ranking$files_of_every_fit[model_numbers]
every_effect <- data.frame()
prev_labels_of_each_model <- list()
for (m in 1:length(files_of_each_model)) {
  fit <- readRDS(file = files_of_each_model[m])
  draws <- readRDS(file = sub(pattern = "[.]rds$", replacement = "_draws.rds", x = files_of_each_model[m]))
  names_of_the_draws <- draws$names_params_main
  summary_of_the_fit <- as.data.frame(fit$summary_transformed)
  index_of_beta_vec <- which(substr(names_of_the_draws, 1, 9) == "beta_vec[")
  if (length(index_of_beta_vec) != 4 * 4 * length(labels_of_the_covariates)) stop("beta_vec has not got one value a class, test and covariate")
  n_prev_cov_of_this_fit <- as.integer(fit$stan_data$n_prevalence_covariates)
  kept_prev_cols <- if (n_prev_cov_of_this_fit == 37L) {
    seq_len(37L)
  } else if (n_prev_cov_of_this_fit == 28L) {
    c(1:4, 15:37, 38L)
  } else if (n_prev_cov_of_this_fit == 27L) {
    c(1:4, 15:37)
  } else if (n_prev_cov_of_this_fit == 11L) {
    c(1:4, 15:20, 37L)
  } else if (n_prev_cov_of_this_fit == 3L) {
    c(1:2, 37L)
  } else if (n_prev_cov_of_this_fit == 1L) {
    37L
  } else {
    stop(paste0("unknown number of prevalence covariates (", n_prev_cov_of_this_fit, ") in ", files_of_each_model[m]))
  }
  prev_labels_of_each_model[[as.character(model_numbers[m])]] <- labels_of_the_prevalence_covariates[kept_prev_cols]
  ## (the scale of each covariate, for its effect size: one SD in the survey for a continuous covariate (more than 10 distinct
  ##  values: age per decade and verbal IQ), and one unit, i.e., the labelled contrast, for every dummy; the accuracy covariates
  ##  are the same in every class and test, so those of the first are read)
  x_of_the_accuracy <- fit$stan_data$X[1, 1, , ]
  scale_of_each_accuracy_covariate <- ifelse(apply(x_of_the_accuracy, 2, function(v) length(unique(v))) > 10, apply(x_of_the_accuracy, 2, sd), 1)
  scale_of_each_prevalence_covariate <- ifelse(apply(fit$stan_data$X_prevalence, 2, function(v) length(unique(v))) > 10, apply(fit$stan_data$X_prevalence, 2, sd), 1)
  row_lines <- c()
  n_kept <- 0
  effects_of_the_model <- data.frame()
  ## (outcome 1 and 2: Pr(autism) and Pr(BPD | no autism); outcome 2 + test: the accuracy of that test, class by class)
  for (outcome in 1:6) {
    rows_of_the_outcome <- c()
    classes <- if (outcome <= 2) 1 else 1:4
    covariates <- if (outcome <= 2) seq_along(kept_prev_cols) else 2:length(labels_of_the_covariates)
    for (class in classes) {
      for (k in covariates) {
        if (outcome <= 2) {
          label <- labels_of_the_prevalence_covariates[kept_prev_cols[k]]
          index_of_the_draws <- which(names_of_the_draws == paste0("beta_prevalence_", c("A", "B")[outcome], "[", k, "]"))
          if (length(index_of_the_draws) != 1) stop(paste0("the draws have not got exactly one beta_prevalence_", c("A", "B")[outcome], "[", k, "]"))
        } else {
          test <- outcome - 2
          label <- labels_of_the_covariates[k]
          ## (beta_vec is laid out class by class, then test by test, then covariate by covariate; in the original test order
          ##  when the draws were re-indexed into it, else in the fitted order, where the test is at which(test_perm == test);
          ##  checked against the model's own beta[class, test, covariate])
          position_of_the_test <- if ("beta_vec" %in% draws$parameter_families_re_indexed_into_original_test_order) test else which(draws$test_perm == test)
          index_of_the_draws <- index_of_beta_vec[((class - 1) * 4 + (position_of_the_test - 1)) * length(labels_of_the_covariates) + k]
        }
        draws_of_the_effect <- as.vector(draws$trace_params_main[, , index_of_the_draws])
        if (outcome > 2 && nrow(summary_of_the_fit) > 0) {
          median_of_the_fit <- summary_of_the_fit[summary_of_the_fit$parameter == paste0("beta[", class, ",", test, ",", k, "]"), "50%"]
          if (length(median_of_the_fit) == 1 && abs(stats::median(draws_of_the_effect) - median_of_the_fit) > 1e-8) stop(paste0("beta_vec does not match beta[", class, ",", test, ",", k, "] in model ", model_numbers[m]))
        }
        q <- stats::quantile(x = draws_of_the_effect, probs = c(0.5, 0.025, 0.975, 0.05, 0.95), names = FALSE)
        ## (the effect size: the median per SD of a continuous covariate, per contrast of a dummy, on the probit or log-odds scale;
        ##  meaningful from smallest_meaningful_effect; a mark only for a meaningful effect: * when its 95% interval excludes 0,
        ##  dagger when only its 90% interval does, as the * and daggers of the sim's RMSE tables; a significant but small effect is
        ##  shown unmarked; shown: every effect whose 90% interval excludes 0, and sex and age always)
        scale_of_the_covariate <- if (outcome <= 2) scale_of_each_prevalence_covariate[k] else scale_of_each_accuracy_covariate[k]
        effect_size <- q[1] * scale_of_the_covariate
        is_meaningful <- abs(effect_size) >= smallest_meaningful_effect
        excludes_0_at_95 <- (q[2] > 0) || (q[3] < 0)
        excludes_0_at_90 <- (q[4] > 0) || (q[5] < 0)
        mark <- if (is_meaningful && excludes_0_at_95) "$^{*}$" else if (is_meaningful && excludes_0_at_90) "$^{\\dagger}$" else ""
        effects_of_the_model <- rbind(effects_of_the_model, data.frame(label = label, model = model_numbers[m], outcome = outcome, class = class, median = q[1],
                                                                        lower_95 = q[2], upper_95 = q[3], lower_90 = q[4], upper_90 = q[5],
                                                                        effect_size = effect_size, scale = scale_of_the_covariate, mark = mark))
        if (!(excludes_0_at_90 || (label %in% labels_of_sex_and_age))) next
        n_kept <- n_kept + 1
        dagger <- mark
        values <- if (outcome <= 2) exp(q) else q
        if (outcome <= 2) {
          meaning <- if (q[1] > 0) "higher prevalence" else "lower prevalence"
        } else {
          has_the_condition <- (condition_of_each_test[test] == "A" && class %in% c(2, 4)) || (condition_of_each_test[test] == "B" && class %in% c(3, 4))
          meaning <- if (has_the_condition) (if (q[1] > 0) "higher Se" else "lower Se") else (if (q[1] > 0) "lower Sp" else "higher Sp")
        }
        rows_of_the_outcome <- c(rows_of_the_outcome, paste0(" & ", if (outcome <= 2) "" else names_of_the_classes[class], " & ", fn_label_in_words(label = label), " & ",
                                                             sprintf("$%.2f$%s & $(%.2f, %.2f)$ & $(%.2f, %.2f)$ & $%.2f$%s & $%.2f$", values[1], dagger, values[2], values[3], values[4], values[5],
                                                                     if (outcome <= 2) exp(effect_size) else effect_size, if (scale_of_the_covariate != 1) " per SD" else "", mean(draws_of_the_effect > 0)),
                                                             " & ", meaning, " \\\\"))
      }
    }
    rows_of_the_outcome[1] <- paste0(c("Pr(autism)", "Pr(BPD $|$ no autism)", names_of_the_tests)[outcome], rows_of_the_outcome[1])
    row_lines <- c(row_lines, rows_of_the_outcome, if (outcome < 6) c("%%%%", "\\hline", "%%%%") else NULL)
  }
  cat("==== ROWS FOR THE PAPER, THE COVARIATES OF MODEL (", model_numbers[m], "), ", n_kept, " EFFECTS KEPT ====\n", sep = "")
  cat(row_lines, sep = "\n")
  every_effect <- rbind(every_effect, effects_of_the_model)
  rm(draws)
  gc()
}
##
##
## ---- the covariate effects across the top set, as the range table of the accuracy and the prevalences: three tables, the sex
##      effects, the age effects (per decade) and every other covariate's; for each outcome (and class, and covariate), the lowest
##      and the highest posterior median across the models of the top set, each with its own 95% interval and the model it is
##      from, marked with an asterisk when that model's 95% interval excludes the null; an effect is shown when its 90% interval
##      excludes 0 in at least one model of the top set (the sex and age effects on the two prevalences always, as odds ratios);
##      then the number of models whose 90% and whose 95% interval excludes the null
effects_of_the_top_set <- every_effect[every_effect$model %in% models_of_the_top_set, ]
labels_of_each_table <- list(sex_female = "sex_female", age_decades_centred = "age_decades_centred",
                             other_covariates = setdiff(unique(effects_of_the_top_set$label), labels_of_sex_and_age))
for (name_of_the_table in names(labels_of_each_table)) {
  row_lines <- c()
  for (outcome in 1:6) {
    rows_of_the_outcome <- c()
    for (class in if (outcome <= 2) 1 else 1:4) {
      for (label in labels_of_each_table[[name_of_the_table]]) {
        x <- effects_of_the_top_set[(effects_of_the_top_set$outcome == outcome) & (effects_of_the_top_set$class == class) & (effects_of_the_top_set$label == label), ]
        if (nrow(x) == 0) next
        expected_n_models <- if (outcome <= 2) {
          sum(vapply(X = as.character(models_of_the_top_set), FUN = function(m_id) label %in% prev_labels_of_each_model[[m_id]], FUN.VALUE = logical(1L)))
        } else {
          length(models_of_the_top_set)
        }
        if (nrow(x) != expected_n_models) stop(paste0("the ", label, " effect of outcome ", outcome, ", class ", class, " is missing from a model of the top set that includes it"))
        excludes_0_at_90 <- (x$lower_90 > 0) | (x$upper_90 < 0)
        excludes_0_at_95 <- (x$lower_95 > 0) | (x$upper_95 < 0)
        if (!any(excludes_0_at_90) && !((outcome <= 2) && (label %in% labels_of_sex_and_age))) next
        cells <- c()
        sizes <- c()
        for (j in c(which.min(x$median), which.max(x$median))) {
          values <- unlist(x[j, c("median", "lower_95", "upper_95", "lower_90", "upper_90")])
          if (outcome <= 2) values <- exp(values)
          ## (each the model's own mark: * = meaningful and its 95% interval excludes the null; dagger = meaningful and only its 90% one)
          cells <- c(cells, sprintf("$%.2f$%s $(%.2f, %.2f)$ $[%.2f, %.2f]$", values[1], x$mark[j], values[2], values[3], values[4], values[5]), paste0("(", x$model[j], ")"))
          sizes <- c(sizes, sprintf("$%.2f$", if (outcome <= 2) exp(x$effect_size[j]) else x$effect_size[j]))
        }
        cells <- c(cells, paste0(paste(sizes, collapse = ", "), if (x$scale[1] != 1) " per SD" else ""))
        ## (the models counted: those in which the effect is meaningful and significant at each level, i.e., marked)
        excludes_0_at_90 <- (x$mark != "")
        excludes_0_at_95 <- (x$mark == "$^{*}$")
        if (outcome <= 2) {
          meaning <- if (all(x$median > 0)) "higher prevalence" else if (all(x$median < 0)) "lower prevalence" else "either way"
        } else {
          test <- outcome - 2
          has_the_condition <- (condition_of_each_test[test] == "A" && class %in% c(2, 4)) || (condition_of_each_test[test] == "B" && class %in% c(3, 4))
          meaning <- if (all(x$median > 0)) (if (has_the_condition) "higher Se" else "lower Sp") else if (all(x$median < 0)) (if (has_the_condition) "lower Se" else "higher Sp") else "either way"
        }
        rows_of_the_outcome <- c(rows_of_the_outcome, paste0(" & ", if (outcome <= 2) "" else names_of_the_classes[class],
                                                             if (name_of_the_table == "other_covariates") paste0(" & ", fn_label_in_words(label = label)) else "",
                                                             " & ", paste(cells, collapse = " & "), " & ", sum(excludes_0_at_90), " / ", sum(excludes_0_at_95), " & ", meaning, " \\\\"))
      }
    }
    if (length(rows_of_the_outcome) == 0) next
    rows_of_the_outcome[1] <- paste0(c("Pr(autism)", "Pr(BPD $|$ no autism)", names_of_the_tests)[outcome], rows_of_the_outcome[1])
    row_lines <- c(row_lines, rows_of_the_outcome, "%%%%", "\\hline", "%%%%")
  }
  row_lines <- row_lines[-((length(row_lines) - 2):length(row_lines))]
  cat("==== ROWS FOR THE PAPER, THE ", name_of_the_table, " EFFECTS ACROSS THE TOP SET ====\n", sep = "")
  cat(row_lines, sep = "\n")
}
