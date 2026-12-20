## the prevalence covariates of the best CLC-MVOP fits side by side, one column per fit (the fits of the side-by-side table, in
## its order): the odds ratio of each covariate on Pr(autism) and on Pr(BPD | no autism), posterior median (2.5%, 97.5%);
## printed as the rows of the paper's appendix table (pasted into the live Overleaf project)
## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( APMS_FILES_OF_THE_FITS = NULL,
                        APMS_LOCKED_BASELINE = NULL)
}

repo_dir <- getwd()
setwd(file.path(repo_dir, "real_APMS_CLC_MVOP_fits"))
files_from_env <- (if (exists("inputs") && !is.null(inputs[["APMS_FILES_OF_THE_FITS"]])) inputs[["APMS_FILES_OF_THE_FITS"]] else (""))
locked_baseline_mode <- ((if (exists("inputs") && !is.null(inputs[["APMS_LOCKED_BASELINE"]])) inputs[["APMS_LOCKED_BASELINE"]] else ("0")) == "1")
ranking_file <- if (locked_baseline_mode) "ranking_of_every_locked_baseline_CLC_MVOP_fit_by_marginal_LOO.rds" else "ranking_of_every_lbl1LB_CLC_MVOP_fit_by_marginal_LOO.rds"
if (nzchar(files_from_env)) {
  files_of_the_fits <- strsplit(files_from_env, ":", fixed = TRUE)[[1]]
} else if (file.exists(ranking_file)) {
  ranking <- readRDS(file = ranking_file)
  files_of_the_fits <- ranking$files_of_every_fit[ranking$models_of_the_best_fits]
} else {
  files_of_the_fits <- c("CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_SDx2_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern.rds",
                         "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains45_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_SDx2_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_marginal_priors_modern_PopSe.rds",
                         "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern_PopSe.rds",
                         "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern.rds",
                         "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_SDx2_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_marginal_priors_modern.rds",
                         "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains32_no_pooling_LKJ_8_4_4_4_popmed4_C_kappa50_SD0.5_mainlib_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern.rds",
                         "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains90_no_pooling_LKJ_8_4_4_4_popmed4K50SD0.5_mainlib_SDx2_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_marginal_priors_modern_PopSe.rds")
}
fits <- list()
for (i in 1:length(files_of_the_fits)) fits[[i]] <- readRDS(file = files_of_the_fits[i])
##
## ---- the covariate labels: the 36 of the priors sheet (tab Prev_Covariates_36, the file the builder reads), then consent to
##      recontact (the last column, APMS_CONSENT_ON_PREVALENCE = 1); reduced prevalence-ladder fits drop middle columns
labels_of_the_sheet <- readRDS(file = file.path(repo_dir, "real_apms_wider_PrBA/all4_P2_PrBA_1_to_35.rds"))$stan_data_by_model[[1]]$stan_data$prevalence_covariate_labels
labels_of_the_covariates <- c(as.character(labels_of_the_sheet), "consent_to_recontact")
has_pop1own <- any(vapply(fits, function(ft) as.integer(ft$stan_data$n_prevalence_covariates) == 28L, logical(1L)))
if (has_pop1own) labels_of_the_covariates <- c(labels_of_the_covariates, "in_a_high_ASPD_group")
keep_prev_of_each_fit <- vector("list", length(fits))
for (i in 1:length(fits)) {
  np_i <- as.integer(fits[[i]]$stan_data$n_prevalence_covariates)
  if (np_i == 37L) {
    keep_prev_of_each_fit[[i]] <- 1:37
  } else if (np_i == 28L) {
    keep_prev_of_each_fit[[i]] <- c(1:4, 15:37, 38L)
  } else if (np_i == 27L) {
    keep_prev_of_each_fit[[i]] <- c(1:4, 15:37)
  } else if (np_i == 11L) {
    keep_prev_of_each_fit[[i]] <- c(1:4, 15:20, 37L)
  } else if (np_i == 3L) {
    keep_prev_of_each_fit[[i]] <- c(1:2, 37L)
  } else if (np_i == 1L) {
    keep_prev_of_each_fit[[i]] <- 37L
  } else {
    stop("unexpected n_prevalence_covariates: ", np_i)
  }
}
fn_label_in_words <- function(label) {
  words <- sub(pattern = "^age_decades_centred$", replacement = "age (per decade)", x = label)
  words <- sub(pattern = "_centred", replacement = " (centred)", x = words)
  words <- sub(pattern = "verbal_iq", replacement = "verbal IQ", x = words)
  words <- gsub(pattern = "_vs_", replacement = " vs ", x = words)
  words <- gsub(pattern = "_", replacement = " ", x = words)
  words <- sub(pattern = "^sex female$", replacement = "female", x = words)
  return(paste0(toupper(substr(words, 1, 1)), substr(words, 2, nchar(words))))
}
##
## ---- one cell: the odds ratio exp(beta), median (2.5%, 97.5%), two decimals
fn_cell <- function(fit, parameter) {
  g <- as.data.frame(fit$summary_main)
  h <- which(g$parameter == parameter)
  if (length(h) != 1) return("--")
  q <- exp(unlist(g[h, c("50%", "2.5%", "97.5%")]))
  return(sprintf("$%.2f$ $(%.2f, %.2f)$", q[1], q[2], q[3]))
}
n_columns <- length(fits)
n_model_columns_in_the_paper <- n_columns
empty_cells <- ""
row_lines <- c()
for (condition in c("A", "B")) {
  row_lines <- c(row_lines, "%%%%", paste0("\\multicolumn{", n_model_columns_in_the_paper + 1, "}{l}{\\textbf{", if (condition == "A") "Pr(autism)" else "Pr(BPD $|$ no autism)", "}} \\\\"), "%%%%")
  for (k in 1:length(labels_of_the_covariates)) {
    cells <- c()
    for (i in 1:n_columns) {
      local_k <- match(k, keep_prev_of_each_fit[[i]])
      if (is.na(local_k)) {
        cells <- c(cells, "--")
      } else {
        cells <- c(cells, fn_cell(fit = fits[[i]], parameter = paste0("beta_prevalence_", condition, "[", local_k, "]")))
      }
    }
    row_lines <- c(row_lines, paste0(fn_label_in_words(label = labels_of_the_covariates[k]), " & ", paste(cells, collapse = " & "), empty_cells, " \\\\"))
  }
  if (condition == "A") row_lines <- c(row_lines, "%%%%", "\\hline")
}
cat("==== ROWS FOR THE PAPER ====\n")
cat(row_lines, sep = "\n")
