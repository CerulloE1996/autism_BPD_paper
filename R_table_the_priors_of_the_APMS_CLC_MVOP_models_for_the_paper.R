## the prior tables of the APMS 2007 CLC-MVOP models (tables 14, 15 and 16 of the tables and figures of the methods paper), printed
## from the priors each saved real fit was given (its stan_data, saved by R_run_APMS_CLC_real_data_BayesMVP.R), never typed by hand:
## table 14, the covariate constructs and their prior SDs; table 15, the clinical and weak priors; table 16, the clinical gap priors
## (Panel A) and the bounds on the within-class correlations (Panel B). The words of each row are those of the tables; every number
## is read from the fits, and the script stops if a fit holds a non-zero covariate prior mean that the tables do not print.
## (every input from the named R list inputs_of_this_table, made before this file is sourced: folder_of_the_paper, the folder with
##  real_APMS_CLC_MVOP_fits, real_apms_wider_PrBA and R_fn_build_locked_APMS_4_prior_sets.R; file_of_the_output, the LaTeX rows)
## (not the same kind as his other table scripts: R_table_the_CLC_MVOP_sim_results_for_the_paper.R and R_table_the_CLC_MVOP_sim_ranking_tables.R
##  table the sim study, R_table_CLC_marginal_Se_Sp_prior_beside_MetaOrdDTA.R the prior-only Se / Sp beside MetaOrdDTA's, and the
##  R_run_APMS_CLC_* scripts fit the models; none prints the priors the fits were given)
folder_of_the_paper <- inputs_of_this_table$folder_of_the_paper
file_of_the_output <- inputs_of_this_table$file_of_the_output
if (is.null(folder_of_the_paper) || is.null(file_of_the_output)) stop("inputs_of_this_table needs folder_of_the_paper and file_of_the_output")
ranking <- readRDS(file = file.path(folder_of_the_paper, "real_APMS_CLC_MVOP_fits", "ranking_of_every_locked_baseline_CLC_MVOP_fit_by_marginal_LOO.rds"))
files_of_the_models <- ranking$files_of_every_fit
names_of_the_tests <- c("ADOS-4", "SCID-II", "AQ-20", "BPD screen")
##
## ---- the stan_data of every model of the paper (model number = rank by marginal LOO), read as
##      R_print_the_design_of_the_saved_prior_only_fits_of_the_10000_ESS_reruns.R:17 reads a saved fit's
stan_data_of_each_model <- list()
for (m in seq_along(files_of_the_models)) stan_data_of_each_model[[m]] <- readRDS(file.path(folder_of_the_paper, "real_APMS_CLC_MVOP_fits", basename(files_of_the_models[m])))$stan_data
n_prevalence_covariates_of_each_model <- sapply(stan_data_of_each_model, function(s) s$n_prevalence_covariates)
correlations_pooled_in_each_model <- sapply(stan_data_of_each_model, function(s) s$pool_correlations_across_classes)
cutpoints_pooled_in_each_model <- sapply(stan_data_of_each_model, function(s) s$pool_cutpoints_across_classes)
##
## ---- the fits whose priors are printed: the first model of each prior set that meets the condition
is_clinical <- grepl(pattern = "_set3_clin_modern_", x = files_of_the_models)
is_weak <- grepl(pattern = "_set1_weak_", x = files_of_the_models)
model_clinical <- which(is_clinical)[1]
model_clinical_every_prevalence_covariate <- which(is_clinical & (n_prevalence_covariates_of_each_model == 37))[1]
model_clinical_separate_correlations <- which(is_clinical & (correlations_pooled_in_each_model == 0))[1]
model_clinical_separate_cutpoints <- which(is_clinical & (cutpoints_pooled_in_each_model == 0))[1]
model_weak <- which(is_weak)[1]
model_weak_every_prevalence_covariate <- which(is_weak & (n_prevalence_covariates_of_each_model == 37))[1]
model_weak_separate_correlations <- which(is_weak & (correlations_pooled_in_each_model == 0))[1]
model_old_definition <- which(grepl(pattern = "_set4_clin_old2007_", x = files_of_the_models))[1]
model_rate_informed_Se <- which(grepl(pattern = "_PopSe_", x = files_of_the_models))[1]
models_read <- c(clinical = model_clinical, clinical_every_prevalence_covariate = model_clinical_every_prevalence_covariate,
                 clinical_separate_correlations = model_clinical_separate_correlations, clinical_separate_cutpoints = model_clinical_separate_cutpoints,
                 weak = model_weak, weak_every_prevalence_covariate = model_weak_every_prevalence_covariate, weak_separate_correlations = model_weak_separate_correlations,
                 old_definition = model_old_definition, rate_informed_Se = model_rate_informed_Se)
if (anyNA(models_read)) stop(paste0("no model of the paper is the ", paste(names(models_read)[is.na(models_read)], collapse = ", "), " model"))
print(models_read)
s_clin <- stan_data_of_each_model[[model_clinical]]
s_clin_prev <- stan_data_of_each_model[[model_clinical_every_prevalence_covariate]]
s_weak <- stan_data_of_each_model[[model_weak]]
s_weak_prev <- stan_data_of_each_model[[model_weak_every_prevalence_covariate]]
s_old <- stan_data_of_each_model[[model_old_definition]]
s_rate <- stan_data_of_each_model[[model_rate_informed_Se]]
s_sep_cut <- stan_data_of_each_model[[model_clinical_separate_cutpoints]]
s_sep_cor <- stan_data_of_each_model[[model_clinical_separate_correlations]]
s_weak_sep_cor <- stan_data_of_each_model[[model_weak_separate_correlations]]
##
## ---- the marginal Se and Sp priors at the three prior cut-offs: prior_Se_Sp_link_mean_SD [class, test, cut-off, mean / SD] on the
##      probit scale. Their 95% intervals (the Se / Sp cells of table 15 and its note) are not printed here: a prior table script may not
##      hold the normal distribution function next to the Se / Sp priors (refuse_r_scripts_for_priors.py), so those cells stay as typed
##      in the paper for now; this script checks only that every fit has the same prior cut-offs and that the weak set scales every
##      probit SD by one number
for (s in list(s_weak, s_old, s_rate)) if (!identical(all.equal(s$chosen_cutoffs, s_clin$chosen_cutoffs), TRUE)) stop("the prior cut-offs differ between the fits")
cutoffs_of_each_test <- sapply(1:4, function(t) paste0("score $\\geq$ ", paste(s_clin$chosen_cutoffs[1, t, ], collapse = "; $\\geq$ ")))
## (the marginal priors are the cells with no gap added, R_fn_build_locked_APMS_4_prior_sets.R:390-395: Sp of every test in class 00, Se of the
##  autism tests (1, 3) in class 10 and of the BPD tests (2, 4) in class 01; classes 1 to 4 = 00, 10, 01, 11, as its lines 422-424 say)
cells_of_the_marginal_priors <- rbind(cbind(1, 1:4), cbind(2, c(1, 3)), cbind(3, c(2, 4)))
ratio_of_the_weak_SDs <- c()
for (k in seq_len(dim(s_clin$prior_Se_Sp_link_mean_SD)[3])) {
  cells <- cbind(cells_of_the_marginal_priors, k, 2)
  ratio_of_the_weak_SDs <- unique(c(ratio_of_the_weak_SDs, round(s_weak$prior_Se_Sp_link_mean_SD[cells] / s_clin$prior_Se_Sp_link_mean_SD[cells], 10)))
}
if (length(ratio_of_the_weak_SDs) != 1) stop("the weak set does not scale every marginal Se / Sp probit SD by one number")
##
## ---- the gap priors: prior_Se_Sp_gap_link_mean_SD [test, cut-off, Se / Sp, mean / SD] (R_run_APMS_CLC_real_data_BayesMVP.R:507), the
##      same at every cut-off of a test; a centre signed, with two decimals at least
gaps_of_each_set <- lapply(list(clinical = s_clin, weak = s_weak, old = s_old), function(s) s$prior_Se_Sp_gap_link_mean_SD)
for (g in gaps_of_each_set) if (any(apply(g, c(1, 3, 4), function(v) length(unique(v))) != 1)) stop("a gap prior differs between the cut-offs of a test")
gaps_of_each_set <- lapply(gaps_of_each_set, function(g) g[, 1, , ])   ## [test, Se / Sp, mean / SD]
gap_SD_clinical <- unique(c(gaps_of_each_set$clinical[, , 2], gaps_of_each_set$old[, , 2]))
gap_SD_weak <- unique(c(gaps_of_each_set$weak[, , 2]))
gap_mean_weak <- unique(c(gaps_of_each_set$weak[, , 1]))
if ((length(gap_SD_clinical) != 1) || (length(gap_SD_weak) != 1) || (length(gap_mean_weak) != 1)) stop("the gap SDs are not one number in each set")
gap_SD_weak_text <- if (abs(gap_SD_weak - sqrt(2)) < 1e-6) "\\sqrt{2}" else sprintf("%g", gap_SD_weak)
gap_centre_text_of_each_set <- lapply(gaps_of_each_set[c("clinical", "old")], function(g) {
  x <- g[, , 1]
  decimals <- pmax(2L, nchar(sub(pattern = "^[^.]*[.]?", replacement = "", x = sprintf("%g", abs(x)))))
  return(array(paste0(ifelse(x > 0, "+", ifelse(x < 0, "$-$", "")), sprintf("%.*f", decimals, abs(x))), dim = dim(x)))
})
gap_centres <- paste(sprintf("%s Sp %s / %s, Se %s / %s", names_of_the_tests, gap_centre_text_of_each_set$clinical[, 2], gap_centre_text_of_each_set$old[, 2],
                             gap_centre_text_of_each_set$clinical[, 1], gap_centre_text_of_each_set$old[, 1]), collapse = "; ")
##
## ---- the cut-points and the correlations (every prior that table 15 prints once for both sets is checked the same in both)
if (!all(unlist(s_sep_cut$prior_dirichlet_alpha) == 1)) stop("the fit with separate cut-points does not put alpha = (1, ..., 1) on every class")
if (!identical(all.equal(s_sep_cor$prior_LKJ, s_weak_sep_cor$prior_LKJ), TRUE)) stop("the LKJ of the separate correlations differs between the clinical and the weak fits")
LKJ_separate <- unique(as.numeric(s_sep_cor$prior_LKJ))
if ((length(LKJ_separate) != 1) || (s_clin$prior_LKJ_global != s_clin$prior_LKJ_departure)) stop("the LKJ priors are not one number")
off_diagonal <- array(TRUE, dim = dim(s_clin$lb_corr))
for (k in seq_len(dim(s_clin$lb_corr)[2])) off_diagonal[, k, k] <- FALSE
for (s in list(s_clin, s_weak, s_sep_cor)) if (!all(s$lb_corr[off_diagonal] == -1) || !all(s$ub_corr[off_diagonal] == 1)) stop("a fit of the paper bounds a correlation")
priors_said_once <- c("prior_kappa_dof", "prior_kappa_mean", "prior_kappa_SD", "prior_LKJ_global", "prior_LKJ_departure", "prior_lambda_shape_a", "prior_lambda_shape_b",
                      "prior_mu_logit_A_mean", "prior_mu_logit_A_sd", "prior_mu_logit_B_mean", "prior_mu_logit_B_sd", "prior_logit_prob_B_given_A_mean",
                      "prior_logit_prob_B_given_A_sd", "prior_sigma_logit_A_sd", "prior_sigma_logit_B_sd")
for (p in priors_said_once) if (is.null(s_clin[[p]]) || !identical(all.equal(s_clin[[p]], s_weak[[p]]), TRUE)) stop(paste0(p, " is missing or differs between the clinical and the weak fits"))
kappa_text <- sprintf("$\\log \\kappa_t \\sim$ Student-t(%g, log %g, %g) (pooled models only)", s_clin$prior_kappa_dof, round(exp(s_clin$prior_kappa_mean), 6), s_clin$prior_kappa_SD)
##
## ---- the prevalence priors: logit-normal(mean, SD), its median and 95% interval by his lines R_fn_APMS_prior_spec.R:75-76 (word for
##      word), each to two figures by his line R_table_the_sensitivity_fits_of_LOO_1.R:29 (word for word), a whole number as table 15
##      prints it (2, not 2.0)
prevalence_priors <- rbind(autism = c(s_clin$prior_mu_logit_A_mean, s_clin$prior_mu_logit_A_sd), BPD = c(s_clin$prior_mu_logit_B_mean, s_clin$prior_mu_logit_B_sd),
                           autism_given_BPD = c(s_clin$prior_logit_prob_B_given_A_mean, s_clin$prior_logit_prob_B_given_A_sd),
                           old_autism = c(s_old$prior_mu_logit_A_mean, s_old$prior_mu_logit_A_sd), old_autism_given_BPD = c(s_old$prior_logit_prob_B_given_A_mean, s_old$prior_logit_prob_B_given_A_sd))
q <- matrix(NA, nrow = nrow(prevalence_priors), ncol = 3, dimnames = list(rownames(prevalence_priors), c("median", "lower", "upper")))
for (r in rownames(prevalence_priors)) {
  logit_mean <- prevalence_priors[r, 1]
  logit_sd <- prevalence_priors[r, 2]
  median <- plogis(q = logit_mean)
  achieved_interval <- plogis(q = logit_mean + qnorm(p = c(0.025, 0.975)) * logit_sd)
  q[r, ] <- 100 * c(median, achieved_interval)
}
f <- sub(pattern = "\\.$", replacement = "", x = formatC(signif(q, 2), digits = 2, format = "fg", flag = "#"))
f[abs(q - round(q)) < 0.01] <- sprintf("%d", as.integer(round(q[abs(q - round(q)) < 0.01])))
percent_text <- matrix(f, nrow = nrow(q), dimnames = dimnames(q))
logit_normal_text <- sprintf("logit-normal(%s, %.3f): %s\\%% (%s\\%%, %s\\%%)", gsub(pattern = "-", replacement = "$-$", x = sprintf("%.3f", prevalence_priors[, 1]), fixed = TRUE),
                             prevalence_priors[, 2], percent_text[, "median"], percent_text[, "lower"], percent_text[, "upper"])
names(logit_normal_text) <- rownames(prevalence_priors)
##
## ---- the covariate priors: prevalence prior_beta_prevalence_A / _B _mean / _sd [covariate] (the 36 of the priors sheet, then consent
##      to recontact), accuracy prior_beta_mean / prior_beta_sd [class, covariate, test] (the intercept, the 36, consent, the 11 groups
##      2 to 12); the categories of the clinical means are the columns named in R_fn_build_locked_APMS_4_prior_sets.R:254-257
labels_of_the_sheet <- as.character(readRDS(file = file.path(folder_of_the_paper, "real_apms_wider_PrBA/all4_P2_PrBA_1_to_35.rds"))$stan_data_by_model[[1]]$stan_data$prevalence_covariate_labels)
labels_of_the_prevalence <- c(labels_of_the_sheet, "consent_to_recontact")
labels_of_the_accuracy <- c("intercept", labels_of_the_sheet, "consent_to_recontact", paste0("group_", 2:12))
if ((length(s_clin_prev$prior_beta_prevalence_A_mean) != length(labels_of_the_prevalence)) || (dim(s_clin$prior_beta_mean)[2] != length(labels_of_the_accuracy))) stop("the covariates are not those of the labels")
kept_by_the_clinical_model <- if (s_clin$n_prevalence_covariates == 27) c(1:4, 15:37) else seq_len(37)   ## (R_table_the_nonzero_accuracy_covariates_of_the_best_CLC_fits.R:174)
for (part in c("prior_beta_prevalence_A_mean", "prior_beta_prevalence_A_sd", "prior_beta_prevalence_B_mean", "prior_beta_prevalence_B_sd")) {
  if (!identical(all.equal(as.numeric(s_clin[[part]]), as.numeric(s_clin_prev[[part]])[kept_by_the_clinical_model]), TRUE)) stop(paste0(part, " differs between the two clinical fits"))
}
for (part in c("prior_beta_prevalence_A_sd", "prior_beta_prevalence_B_sd")) if (!identical(all.equal(s_clin_prev[[part]], s_weak_prev[[part]]), TRUE)) stop("the weak prevalence SDs are not the clinical ones")
if (any(c(s_weak_prev$prior_beta_prevalence_A_mean, s_weak_prev$prior_beta_prevalence_B_mean) != 0)) stop("a weak prevalence mean is not 0")
if (!identical(all.equal(s_weak$prior_beta_sd[, -1, ], s_clin$prior_beta_sd[, -1, ]), TRUE) || any(s_weak$prior_beta_mean[, -1, ] != 0)) stop("the weak accuracy covariate priors are not the clinical SDs with means 0")
patterns_of_each_construct <- c(sex = "^sex_female$", age = "^age_decades_centred$", iq = "^verbal_iq_centred$", ethnicity = "^ethnicity_[0-9]_vs_1$",
                                marital = "^marital_[0-9]_vs_1$", qualification = "^qualification_[0-9]_vs_1$", income = "^income_quintile_[0-9]_vs_3$",
                                activity = "^activity_[0-9]_vs_1$", tenure = "^tenure_[0-9]_vs_1$", deprivation = "^deprivation_quintile_[0-9]_vs_3$",
                                benefit = "^any_reported_benefit$", consent = "^consent_to_recontact$", iq_missing = "^verbal_iq_centred_missing$",
                                ethnicity_missing = "^ethnicity_missing$", qualification_missing = "^qualification_missing$", income_missing = "^income_quintile_missing$",
                                tenure_missing = "^tenure_missing$", benefit_missing = "^any_reported_benefit_missing$")
missing_of_each_construct <- c(iq = "iq_missing", ethnicity = "ethnicity_missing", qualification = "qualification_missing", income = "income_missing", tenure = "tenure_missing", benefit = "benefit_missing")
number_of_contrasts <- sapply(patterns_of_each_construct, function(p) length(grep(pattern = p, x = labels_of_the_prevalence)))
prevalence_SD <- matrix(NA, nrow = length(patterns_of_each_construct), ncol = 2, dimnames = list(names(patterns_of_each_construct), c("A", "B")))
accuracy_SD <- matrix(NA, nrow = length(patterns_of_each_construct), ncol = 4, dimnames = list(names(patterns_of_each_construct), names_of_the_tests))
for (construct in names(patterns_of_each_construct)) {
  i <- grep(pattern = patterns_of_each_construct[construct], x = labels_of_the_prevalence)
  j <- grep(pattern = patterns_of_each_construct[construct], x = labels_of_the_accuracy)
  if ((length(i) == 0) || (length(j) == 0)) stop(paste0("no covariate matches ", patterns_of_each_construct[construct]))
  for (o in c("A", "B")) {
    v <- unique(as.numeric(s_clin_prev[[paste0("prior_beta_prevalence_", o, "_sd")]][i]))
    if (length(v) != 1) stop(paste0("the prevalence SD of ", construct, " is not one number"))
    prevalence_SD[construct, o] <- v
  }
  for (t in 1:4) {
    v <- unique(as.numeric(s_clin$prior_beta_sd[, j, t]))
    if (length(v) != 1) stop(paste0("the accuracy SD of ", construct, " is not one number"))
    accuracy_SD[construct, t] <- v
  }
}
group_SD <- unique(as.numeric(s_clin$prior_beta_sd[, grep(pattern = "^group_", x = labels_of_the_accuracy), ]))
if (length(group_SD) != 1) stop("the group SD is not one number")
if (any(prevalence_SD[rownames(prevalence_SD) != "age", "A"] != prevalence_SD[rownames(prevalence_SD) != "age", "B"])) stop("a prevalence SD other than age's differs between autism and BPD")
if (any(apply(accuracy_SD[rownames(accuracy_SD) != "age", ], 1, function(v) length(unique(v))) != 1)) stop("an accuracy SD other than age's differs between the tests")
if ((accuracy_SD["age", 1] != accuracy_SD["age", 3]) || (accuracy_SD["age", 2] != accuracy_SD["age", 4])) stop("the age SD of accuracy is not one number per pair of tests")
## (the clinical means that are not zero, each one number over the outcomes, or the classes and tests, it is printed for)
screens_without_the_condition <- list(list(c(1, 3), 3), list(c(1, 2), 4))   ## (AQ-20 in the non-autistic classes; BPD screen in the classes without BPD)
prevalence_means_printed <- list(sex = list("^sex_female$", c("A", "B")), age = list("^age_decades_centred$", "B"), single = list("^marital_3_vs_1$", c("A", "B")),
                                 divorced_separated = list("^marital_[56]_vs_1$", "B"), no_qualification = list("^qualification_6_vs_1$", "B"),
                                 highest_income = list("^income_quintile_1_vs_3$", c("A", "B")), lowest_income = list("^income_quintile_5_vs_3$", c("A", "B")),
                                 unemployed = list("^activity_2_vs_1$", c("A", "B")), inactive = list("^activity_3_vs_1$", c("A", "B")),
                                 social_renter = list("^tenure_2_vs_1$", c("A", "B")), most_deprived = list("^deprivation_quintile_5_vs_3$", "B"))
accuracy_means_printed <- list(sex_ADOS = list("^sex_female$", list(list(c(2, 4), 1))), sex_SCID = list("^sex_female$", list(list(c(3, 4), 2))),
                               sex_AQ = list("^sex_female$", list(list(c(1, 3), 3))), sex_BPD_screen = list("^sex_female$", list(list(1:4, 4))),
                               age = list("^age_decades_centred$", list(list(1:4, c(2, 4)))), iq_ADOS_non_autistic = list("^verbal_iq_centred$", list(list(c(1, 3), 1))),
                               iq_ADOS_autistic = list("^verbal_iq_centred$", list(list(c(2, 4), 1))), iq_AQ_autistic = list("^verbal_iq_centred$", list(list(c(2, 4), 3))),
                               south_asian = list("^ethnicity_4_vs_1$", list(list(c(1, 3), 3))), single = list("^marital_3_vs_1$", list(list(c(1, 3), 3))),
                               divorced_separated = list("^marital_[56]_vs_1$", list(list(1:4, c(2, 4)))), no_qualification = list("^qualification_6_vs_1$", screens_without_the_condition),
                               highest_income = list("^income_quintile_1_vs_3$", screens_without_the_condition), lowest_income = list("^income_quintile_5_vs_3$", screens_without_the_condition),
                               unemployed = list("^activity_2_vs_1$", screens_without_the_condition), social_renter = list("^tenure_2_vs_1$", screens_without_the_condition),
                               most_deprived = list("^deprivation_quintile_5_vs_3$", screens_without_the_condition))
prevalence_means_of_the_fit <- cbind(s_clin_prev$prior_beta_prevalence_A_mean, s_clin_prev$prior_beta_prevalence_B_mean)
used_prevalence_means <- matrix(FALSE, nrow = nrow(prevalence_means_of_the_fit), ncol = 2)
used_accuracy_means <- array(FALSE, dim = dim(s_clin$prior_beta_mean))
prevalence_mean <- c()
for (name in names(prevalence_means_printed)) {
  i <- grep(pattern = prevalence_means_printed[[name]][[1]], x = labels_of_the_prevalence)
  outcomes <- match(prevalence_means_printed[[name]][[2]], c("A", "B"))
  v <- unique(as.numeric(prevalence_means_of_the_fit[i, outcomes]))
  if ((length(i) == 0) || (length(v) != 1)) stop(paste0("the prevalence mean of ", name, " is not one number"))
  used_prevalence_means[i, outcomes] <- TRUE
  prevalence_mean[name] <- v
}
accuracy_mean <- c()
for (name in names(accuracy_means_printed)) {
  j <- grep(pattern = accuracy_means_printed[[name]][[1]], x = labels_of_the_accuracy)
  if (length(j) == 0) stop(paste0("no covariate matches ", accuracy_means_printed[[name]][[1]]))
  v <- c()
  for (part in accuracy_means_printed[[name]][[2]]) {
    v <- c(v, as.numeric(s_clin$prior_beta_mean[part[[1]], j, part[[2]]]))
    used_accuracy_means[part[[1]], j, part[[2]]] <- TRUE
  }
  if (length(unique(v)) != 1) stop(paste0("the accuracy mean of ", name, " is not one number"))
  accuracy_mean[name] <- unique(v)
}
if (prevalence_mean["sex"] != 0) stop("the prevalence mean of sex is not 0")
## (every non-zero covariate prior mean of the clinical fits is printed, or the script stops; covariate 1 of accuracy is the intercept)
not_printed_prevalence <- which((prevalence_means_of_the_fit != 0) & !used_prevalence_means, arr.ind = TRUE)
not_printed_accuracy <- which((s_clin$prior_beta_mean != 0) & !used_accuracy_means, arr.ind = TRUE)
not_printed_accuracy <- not_printed_accuracy[not_printed_accuracy[, 2] != 1, , drop = FALSE]
if (nrow(not_printed_prevalence) > 0) stop(paste0("non-zero prevalence means not printed: ", paste(labels_of_the_prevalence[not_printed_prevalence[, 1]], collapse = ", ")))
if (nrow(not_printed_accuracy) > 0) stop(paste0("non-zero accuracy means not printed: ", paste(labels_of_the_accuracy[not_printed_accuracy[, 2]], collapse = ", ")))
prevalence_mean_text <- paste0(ifelse(prevalence_mean > 0, "+", ifelse(prevalence_mean < 0, "$-$", "")), sprintf("%g", abs(prevalence_mean)))
names(prevalence_mean_text) <- names(prevalence_mean)
accuracy_mean_text <- paste0(ifelse(accuracy_mean > 0, "+", ifelse(accuracy_mean < 0, "$-$", "")), sprintf("%g", abs(accuracy_mean)))
names(accuracy_mean_text) <- names(accuracy_mean)
prevalence_SD_and_missing <- sapply(rownames(prevalence_SD), function(k) paste0(sprintf("%g", prevalence_SD[k, "A"]), if (k %in% names(missing_of_each_construct)) sprintf("; missing %g", prevalence_SD[missing_of_each_construct[k], "A"]) else ""))
accuracy_SD_and_missing <- sapply(rownames(accuracy_SD), function(k) paste0(sprintf("%g", accuracy_SD[k, 1]), if (k %in% names(missing_of_each_construct)) sprintf("; missing %g", accuracy_SD[missing_of_each_construct[k], 1]) else ""))
##
## ---- table 14
prevalence_SD_text <- ifelse(prevalence_SD[, "A"] == prevalence_SD[, "B"], sprintf("%g", prevalence_SD[, "A"]), sprintf("%g (A); %g (B)", prevalence_SD[, "A"], prevalence_SD[, "B"]))
accuracy_SD_text <- sapply(rownames(accuracy_SD), function(k) if (length(unique(accuracy_SD[k, ])) == 1) sprintf("%g", accuracy_SD[k, 1]) else {
  paste(sapply(unique(accuracy_SD[k, ]), function(u) sprintf("%g (%s)", u, paste(names_of_the_tests[accuracy_SD[k, ] == u], collapse = ", "))), collapse = "; ")
})
for (k in names(missing_of_each_construct)) {
  prevalence_SD_text[k] <- paste0(prevalence_SD_text[k], "; missing: ", sprintf("%g", prevalence_SD[missing_of_each_construct[k], "A"]))
  accuracy_SD_text[k] <- paste0(accuracy_SD_text[k], "; missing: ", sprintf("%g", accuracy_SD[missing_of_each_construct[k], 1]))
}
rows_of_table_14 <- list(c("Sex", "Female vs. male (recorded sex)", prevalence_SD_text["sex"], accuracy_SD_text["sex"]),
                         c("Age", "(age $-$ 45) / 10", prevalence_SD_text["age"], accuracy_SD_text["age"]),
                         c("Ethnic group", paste0(number_of_contrasts["ethnicity"], " contrasts against White British"), prevalence_SD_text["ethnicity"], accuracy_SD_text["ethnicity"]),
                         c("Marital status", paste0(number_of_contrasts["marital"], " contrasts against married"), prevalence_SD_text["marital"], accuracy_SD_text["marital"]),
                         c("Highest qualification", paste0(number_of_contrasts["qualification"], " contrasts against degree"), prevalence_SD_text["qualification"], accuracy_SD_text["qualification"]),
                         c("Household income", "Equivalised income quintiles, against the middle quintile", prevalence_SD_text["income"], accuracy_SD_text["income"]),
                         c("Economic activity", "Unemployed and inactive, against in employment", prevalence_SD_text["activity"], accuracy_SD_text["activity"]),
                         c("Receipt of benefits", "Any reported benefit, against none", prevalence_SD_text["benefit"], accuracy_SD_text["benefit"]),
                         c("Housing tenure", "Social renter and private renter, against home owner", prevalence_SD_text["tenure"], accuracy_SD_text["tenure"]),
                         c("Area deprivation", "Deprivation quintiles, against the middle quintile", prevalence_SD_text["deprivation"], accuracy_SD_text["deprivation"]),
                         c("Verbal IQ", "(predicted verbal IQ $-$ 100) / 15", prevalence_SD_text["iq"], accuracy_SD_text["iq"]))
lines_of_table_14 <- c("%% Table 14: Covariate constructs and prior SDs for the APMS 2007 models.",
                       sapply(c(list(c("Construct", "Coding", "Prior SD, prevalence", "Prior SD, accuracy"), "\\hline"), rows_of_table_14), function(r) if (length(r) == 1) r else paste0(paste(r, collapse = " & "), " \\\\")),
                       "%% note:",
                       sprintf("Logit scale for prevalence; probit scale for accuracy. Consent to recontact: SD %g (prevalence), %g (accuracy); %d stratum indicators: SD %g on accuracy.",
                               prevalence_SD["consent", "A"], accuracy_SD["consent", 1], length(grep(pattern = "^group_", x = labels_of_the_accuracy)), group_SD))
##
## ---- table 15 (the Se / Sp cells of the four rows of marginal accuracy are left as typed in the paper: see the Se / Sp part above)
rows_of_table_15 <- list(c("Quantity", "Clinical set", "Weak (zero-centred) set"), "\\hline",
                         "\\multicolumn{3}{l}{Prevalences and their association (the whole population)} \\\\",
                         c("Prevalence of autism", logit_normal_text["autism"], "the same"),
                         c("Prevalence of BPD amongst non-autistic people", logit_normal_text["BPD"], "the same"),
                         c("Pr(autism $\\mid$ BPD)", logit_normal_text["autism_given_BPD"], "the same"),
                         c(paste0(s_clin$n_pops, " phase-one group intercepts"),
                           sprintf("$z_{A,\\text{stratum}}, z_{B,\\text{stratum}} \\sim \\text{normal}(0, 1)$; $\\sigma_A \\sim \\text{normal}^{+}(0, %s)$; $\\sigma_B \\sim \\text{normal}^{+}(0, %s)$",
                                   sprintf(ifelse(s_clin$prior_sigma_logit_A_sd == round(s_clin$prior_sigma_logit_A_sd, 1), "%.1f", "%g"), s_clin$prior_sigma_logit_A_sd),
                                   sprintf(ifelse(s_clin$prior_sigma_logit_B_sd == round(s_clin$prior_sigma_logit_B_sd, 1), "%.1f", "%g"), s_clin$prior_sigma_logit_B_sd)), "the same"),
                         sprintf("\\multicolumn{3}{l}{Marginal accuracy at the %d prior cut-offs of each test (probit-normal; 95\\%% interval, \\%%)} \\\\", dim(s_clin$chosen_cutoffs)[3]))
for (t in 1:4) rows_of_table_15 <- c(rows_of_table_15, list(sprintf("%%%% %s, %s & (Se and Sp intervals as typed in the paper) \\\\", names_of_the_tests[t], cutoffs_of_each_test[t])))
rows_of_table_15 <- c(rows_of_table_15, list("\\multicolumn{3}{l}{Gap priors (probit; the same at every cut-off of a test)} \\\\",
                                             c("Every Se and Sp gap of every test", sprintf("normal(centre, %g), centres (modern / old definition): %s", gap_SD_clinical, gap_centres),
                                               sprintf("normal(%g, $%s$), every gap", gap_mean_weak, gap_SD_weak_text)),
                                             "\\multicolumn{3}{l}{Cutpoints and within-class correlations} \\\\",
                                             c("Cutpoints of every test and class",
                                               paste0("induced-accuracy prior (the priors above at the three cut-offs per test; $\\alpha_t^{[d]} = (1, \\ldots, 1)$ separate per class when the cutpoints are not pooled, ",
                                                      "or $\\alpha_t^{[d]} = \\alpha_t = 0.01 + \\kappa_t \\phi_t$ shared across the classes when they are pooled)"), "the same"),
                                             c("Partial pooling of the cutpoints across the 4 classes", kappa_text, "the same"),
                                             c("Within-class correlations",
                                               sprintf("pooled: $\\Omega^{[d]} = (1 - \\lambda^{[d]}) \\Omega^{\\text{global}} + \\lambda^{[d]} \\Omega^{\\text{dep},[d]}$, LKJ(%g) on both, $\\lambda^{[d]} \\sim$ Beta(%g, %g); separate: LKJ(%g) in each class; every correlation free in ($-$1, 1)",
                                                       s_clin$prior_LKJ_global, s_clin$prior_lambda_shape_a, s_clin$prior_lambda_shape_b, LKJ_separate), "the same")))
weak_covariates <- "SD as clinical, means 0"
screens <- "on the 2 screens (without the condition)"
rows_of_table_15_continued <- list(c("Quantity", "Clinical set", "Weak (zero-centred) set"), "\\hline",
                                   "\\multicolumn{3}{l}{Prevalence covariates (logit): SD, then the clinical means that are not zero (autism / BPD)} \\\\",
                                   c("Sex (female)", paste0(prevalence_SD_and_missing["sex"], "; means 0"), weak_covariates),
                                   c("Age (per decade, centred at 45)", sprintf("autism %g; BPD %g; BPD mean %s", prevalence_SD["age", "A"], prevalence_SD["age", "B"], prevalence_mean_text["age"]), weak_covariates),
                                   c("Verbal IQ (per 15 points)", prevalence_SD_and_missing["iq"], weak_covariates),
                                   c(sprintf("Ethnic group (%d contrasts)", number_of_contrasts["ethnicity"]), prevalence_SD_and_missing["ethnicity"], weak_covariates),
                                   c(sprintf("Marital status (%d contrasts)", number_of_contrasts["marital"]),
                                     sprintf("%s; single %s (both); divorced, separated %s (BPD)", prevalence_SD_and_missing["marital"], prevalence_mean_text["single"], prevalence_mean_text["divorced_separated"]), weak_covariates),
                                   c(sprintf("Highest qualification (%d contrasts)", number_of_contrasts["qualification"]), sprintf("%s; none %s (BPD)", prevalence_SD_and_missing["qualification"], prevalence_mean_text["no_qualification"]), weak_covariates),
                                   c(sprintf("Household income (%d contrasts vs. the middle quintile)", number_of_contrasts["income"]),
                                     sprintf("%s; highest %s, lowest %s (both)", prevalence_SD_and_missing["income"], prevalence_mean_text["highest_income"], prevalence_mean_text["lowest_income"]), weak_covariates),
                                   c(sprintf("Economic activity (%d contrasts)", number_of_contrasts["activity"]),
                                     sprintf("%s; unemployed %s, inactive %s (both)", prevalence_SD_and_missing["activity"], prevalence_mean_text["unemployed"], prevalence_mean_text["inactive"]), weak_covariates),
                                   c(sprintf("Housing tenure (%d contrasts)", number_of_contrasts["tenure"]), sprintf("%s; social renter %s (both)", prevalence_SD_and_missing["tenure"], prevalence_mean_text["social_renter"]), weak_covariates),
                                   c(sprintf("Area deprivation (%d contrasts vs. the middle quintile)", number_of_contrasts["deprivation"]),
                                     sprintf("%s; most deprived %s (BPD)", prevalence_SD_and_missing["deprivation"], prevalence_mean_text["most_deprived"]), weak_covariates),
                                   c("Any reported benefit", prevalence_SD_and_missing["benefit"], weak_covariates),
                                   c("Consent to recontact", prevalence_SD_and_missing["consent"], weak_covariates),
                                   "\\multicolumn{3}{l}{Accuracy covariates (probit, every test and class): SD, then the clinical means that are not zero} \\\\",
                                   c("Sex (female)", sprintf("%g; ADOS-4 %s (autistic classes); SCID-II %s (BPD classes); AQ-20 %s (non-autistic classes); BPD screen %s", accuracy_SD["sex", 1],
                                                           accuracy_mean_text["sex_ADOS"], accuracy_mean_text["sex_SCID"], accuracy_mean_text["sex_AQ"], accuracy_mean_text["sex_BPD_screen"]), weak_covariates),
                                   c("Age (per decade)", sprintf("ADOS-4, AQ-20 %g; SCID-II, BPD screen %g; SCID-II, BPD screen %s", accuracy_SD["age", 1], accuracy_SD["age", 2], accuracy_mean_text["age"]), weak_covariates),
                                   c("Verbal IQ (per 15 points)", sprintf("%s; ADOS-4 %s (non-autistic), %s (autistic); AQ-20 %s (autistic)", accuracy_SD_and_missing["iq"],
                                                                          accuracy_mean_text["iq_ADOS_non_autistic"], accuracy_mean_text["iq_ADOS_autistic"], accuracy_mean_text["iq_AQ_autistic"]), weak_covariates),
                                   c(sprintf("Ethnic group (%d contrasts)", number_of_contrasts["ethnicity"]), sprintf("%s; South Asian %s on the AQ-20 (non-autistic)", accuracy_SD_and_missing["ethnicity"], accuracy_mean_text["south_asian"]), weak_covariates),
                                   c(sprintf("Marital status (%d contrasts)", number_of_contrasts["marital"]),
                                     sprintf("%s; single %s on the AQ-20 (non-autistic); divorced, separated %s on the SCID-II and BPD screen", accuracy_SD_and_missing["marital"], accuracy_mean_text["single"], accuracy_mean_text["divorced_separated"]), weak_covariates),
                                   c(sprintf("Highest qualification (%d contrasts)", number_of_contrasts["qualification"]), sprintf("%s; none %s %s", accuracy_SD_and_missing["qualification"], accuracy_mean_text["no_qualification"], screens), weak_covariates),
                                   c(sprintf("Household income (%d contrasts)", number_of_contrasts["income"]),
                                     sprintf("%s; highest %s, lowest %s %s", accuracy_SD_and_missing["income"], accuracy_mean_text["highest_income"], accuracy_mean_text["lowest_income"], screens), weak_covariates),
                                   c(sprintf("Economic activity (%d contrasts)", number_of_contrasts["activity"]), sprintf("%s; unemployed %s %s", accuracy_SD_and_missing["activity"], accuracy_mean_text["unemployed"], screens), weak_covariates),
                                   c(sprintf("Housing tenure (%d contrasts)", number_of_contrasts["tenure"]), sprintf("%s; social renter %s %s", accuracy_SD_and_missing["tenure"], accuracy_mean_text["social_renter"], screens), weak_covariates),
                                   c(sprintf("Area deprivation (%d contrasts)", number_of_contrasts["deprivation"]), sprintf("%s; most deprived %s %s", accuracy_SD_and_missing["deprivation"], accuracy_mean_text["most_deprived"], screens), weak_covariates),
                                   c("Any reported benefit", accuracy_SD_and_missing["benefit"], weak_covariates),
                                   c("Consent to recontact", accuracy_SD_and_missing["consent"], weak_covariates),
                                   c(sprintf("%d phase-one group shifts", length(grep(pattern = "^group_", x = labels_of_the_accuracy))), sprintf(ifelse(group_SD == round(group_SD, 1), "%.1f", "%g"), group_SD), "the same"))
lines_of_table_15 <- c("%% Table 15: Clinical and weak priors of the APMS 2007 CLC-MVOP models.",
                       sapply(rows_of_table_15, function(r) if (length(r) == 1) r else paste0(paste(r, collapse = " & "), " \\\\")),
                       "%% Table 15 (continued)",
                       sapply(rows_of_table_15_continued, function(r) if (length(r) == 1) r else paste0(paste(r, collapse = " & "), " \\\\")),
                       "%% note (its numbers; the Se / Sp intervals of the old definition and of the rate-informed Se model are left as typed in the paper):",
                       sprintf("Weak set zeroes covariate/gap means, widens gap SDs (%g $\\rightarrow$ $%s$), and scales marginal Se/Sp probit SDs by %g.", gap_SD_clinical, gap_SD_weak_text, ratio_of_the_weak_SDs),
                       sprintf("Old definition: the Pr(autism) prior (%s\\%% to %s\\%%), the Pr(autism $\\mid$ BPD) prior (%s\\%% to %s\\%%); ADOS-4 at %s; AQ-20 at %s.",
                               percent_text["old_autism", "lower"], percent_text["old_autism", "upper"], percent_text["old_autism_given_BPD", "lower"], percent_text["old_autism_given_BPD", "upper"],
                               cutoffs_of_each_test[1], cutoffs_of_each_test[3]),
                       sprintf("Model (%d) replaces every Se prior with a rate-informed one, at the same three cut-offs.", model_rate_informed_Se))
##
## ---- table 16, Panel A: the clinical gap centres (modern and old definitions) read from the fits above, beside the words of the table
##      (the evidence column's citations and footnote stay as typed in the paper); [test, Se / Sp] with Se = 1, Sp = 2
evidence_of_each_gap <- list(list(1, 2, "BPD features (unstable relationships, affective dysregulation) raise the clinician-rated social and communication items in non-autistic adults; hence, a few more false positives with BPD."),
                             list(1, 1, "The ADOS-4 rates observed behaviour; the emotional expressiveness of BPD can mask autistic signs; hence, a lower Se with BPD. Smaller under the narrow (old) definition, whose more severe autistic adults are nearer the ceiling."),
                             list(2, 2, "Autistic adults without BPD meet SCID-II BPD criteria through autistic features (identity disturbance, emptiness, unstable relationships) that are misread as BPD. Smaller under the narrow definition: its more impaired autistic adults mask less and have less insight; hence, they describe fewer BPD-like experiences."),
                             list(2, 1, "Autistic features add to the BPD criteria counted in people with BPD (small positive); under the narrow definition, clinicians discount criteria explained by obvious autism (small negative)."),
                             list(3, 2, "BPD raises self-reported AQ scores in non-autistic adults (social difficulty, rigidity, emotional distress; Dudas 2017, Dell'Osso 2018)."),
                             list(3, 1, "The same self-reported difficulties add to the AQ-20 in autistic adults with BPD; smaller under the narrow definition, whose AQ-20 scores are nearer the ceiling."),
                             list(4, 2, "Autistic adults without BPD endorse many BPD screen items; the main clinical claim of the paper. Smaller under the narrow definition (less insight, less masking, fewer items endorsed)."),
                             list(4, 1, "Self-report: autistic features add endorsed items in people with BPD; under the narrow definition, less insight means fewer items endorsed."))
rows_of_table_16_panel_A <- lapply(evidence_of_each_gap, function(e) c(paste(names_of_the_tests[e[[1]]], c("Se", "Sp")[e[[2]]]), gap_centre_text_of_each_set$clinical[e[[1]], e[[2]]],
                                                                       gap_centre_text_of_each_set$old[e[[1]], e[[2]]], e[[3]]))
##
## ---- table 16, Panel B: the bounds of the free_corr = FALSE option of R_fn_build_locked_APMS_4_prior_sets.R, read from that file's own
##      assignments of lower_by_class, upper_by_class, pair_rows and pair_cols (each must be assigned once there), never typed here;
##      classes 1 to 4 = 00, 10, 01, 11, and class 00 keeps (-1, 1) (NA in the builder)
parse_data <- getParseData(parse(file = file.path(folder_of_the_paper, "R_fn_build_locked_APMS_4_prior_sets.R"), keep.source = TRUE))
for (name in c("lower_by_class", "upper_by_class", "pair_rows", "pair_cols")) {
  assignments <- c()
  for (a in parse_data$parent[(parse_data$token == "SYMBOL") & (parse_data$text == name)]) {
    b <- parse_data$parent[parse_data$id == a]
    children <- parse_data[parse_data$parent == b, ]
    children <- children[order(children$line1, children$col1), ]
    if ((nrow(children) == 3) && (children$id[1] == a) && (children$token[2] %in% c("LEFT_ASSIGN", "EQ_ASSIGN"))) assignments <- c(assignments, b)
  }
  if (length(assignments) != 1) stop(paste0(name, " is not assigned once in R_fn_build_locked_APMS_4_prior_sets.R"))
  eval(parse(text = getParseText(parse_data, assignments)))
}
if (!identical(dim(lower_by_class), c(4L, 6L)) || !identical(dim(upper_by_class), c(4L, 6L)) || (length(pair_rows) != 6) || (length(pair_cols) != 6)) stop("the bounds are not 4 classes by 6 pairs")
words_of_each_pair <- c("same condition: autism", "same condition: BPD", "both clinician-administered", "both self-report", "different type and condition", "different type and condition")
bounds_text <- matrix(sprintf("(%g, %g)", lower_by_class, upper_by_class), nrow = nrow(lower_by_class))
bounds_text[is.na(lower_by_class)] <- "(-1, 1)"
bounds_text <- matrix(gsub(pattern = "-", replacement = "$-$", x = bounds_text, fixed = TRUE), nrow = nrow(lower_by_class))
rows_of_table_16_panel_B <- lapply(1:6, function(p) c(sprintf("%s and %s (%s)", names_of_the_tests[pair_cols[p]], names_of_the_tests[pair_rows[p]], words_of_each_pair[p]), bounds_text[, p]))
lines_of_table_16 <- c("%% Table 16: Clinical gap priors (Panel A) and correlation bounds (Panel B).",
                       "%% Panel A: Gap priors of the clinically-informative prior sets, and their evidence",
                       sapply(c(list(c("Gap", "Modern", "Old", "Evidence and reasoning"), "\\hline"), rows_of_table_16_panel_A), function(r) if (length(r) == 1) r else paste0(paste(r, collapse = " & "), " \\\\")),
                       "%% Panel B: Bounds on the within-class residual correlations (lower, upper)",
                       sapply(c(list(c("Pair of tests", "00", "10", "01", "11"), "\\hline"), rows_of_table_16_panel_B), function(r) if (length(r) == 1) r else paste0(paste(r, collapse = " & "), " \\\\")),
                       "%% note:",
                       sprintf("Panel A: probit gap normal(centre, %.2f) at clinical cut-offs (weak: normal(%g, $%s$)); positive = higher Se or lower Sp. Panel B: bounds per pair and class (00 neither, 10 autism, 01 BPD, 11 both); free fits use ($-$1, 1).",
                               gap_SD_clinical, gap_mean_weak, gap_SD_weak_text))
##
## ---- the LaTeX rows of the three tables, in one file
writeLines(text = c(lines_of_table_14, "", lines_of_table_15, "", lines_of_table_16), con = file_of_the_output)
cat(paste0("written: ", file_of_the_output, "\n"))
