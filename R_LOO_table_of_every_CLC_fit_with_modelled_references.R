## LOO table of every CLC-MVOP fit with modelled reference tests (the perfect-reference fits are left out: their likelihood
## treats ADOS-4 and SCID-II as the truth, so it is not the same likelihood), best to worst, with each fit's elpd difference
## from the best fit and the SE of that difference (loo::loo_compare); written to a .md table beside the fits
library(loo)
repo_dir <- getwd()
source(file.path(repo_dir, "R_locked_APMS_middle_bands.R"))
source(file.path(repo_dir, "R_min_ESS_over_the_clinical_bands_and_the_prevalences.R"))
folder_of_the_fits <- file.path(repo_dir, "real_APMS_CLC_MVOP_fits")
file_of_the_table <- file.path(folder_of_the_fits, "LOO_table_of_every_CLC_fit_with_modelled_references.md")
files_of_the_loo <- list.files(path = folder_of_the_fits, pattern = "_with_loo.*_loo[.]rds$", full.names = TRUE)
files_of_the_loo <- files_of_the_loo[!grepl(pattern = "_GS|without_nested|_marginal_loo[.]rds$", x = files_of_the_loo)]
## (the three lbl0 covariate-search fits with no accuracy covariates collapsed to the 47% sex-proxy mode, prev_A near 47%: degenerate,
##  never compared, in neither table)
pattern_of_the_degenerate_fits <- "_lbl0_.*with_loo_prev_(core|IQ_qual|IQ_qual_socio)_acc_none(_marginal)?_loo[.]rds$"
files_of_the_loo <- files_of_the_loo[!grepl(pattern = pattern_of_the_degenerate_fits, x = files_of_the_loo)]
##
## ---- one file per fit: the latest when the same settings were fitted again at other chains or iterations (a name saved under the
##      runner's short forms, "_PrBnotA" and "_SeSpMarg", is the same settings as the long form)
fn_key_of_the_settings <- function(files) {
  key <- gsub(pattern = "iter[0-9]+_chains[0-9]+_", replacement = "", x = basename(files))
  key <- sub(pattern = "_PrBnotA", replacement = "_prior_on_B_given_not_A", x = key, fixed = TRUE)
  key <- sub(pattern = "_SeSpMarg", replacement = "_Se_Sp_on_marginal", x = key, fixed = TRUE)
  return(key)
}
key_of_the_settings <- fn_key_of_the_settings(files = files_of_the_loo)
order_by_time <- order(file.mtime(files_of_the_loo), decreasing = TRUE)
files_of_the_loo <- files_of_the_loo[order_by_time][!duplicated(key_of_the_settings[order_by_time])]
##
## ---- only fits that mixed: LOO is not compared for a fit whose quantities of interest have min ESS under 500, the hard minimum
##      (the fit's own interest diagnostics, in its main .rds beside the LOO file); those are listed under the table instead; the
##      nested R-hat is shown (plain R-hat means nothing with this many chains)
min_ess_of_the_fit <- c()
max_rhat_of_the_fit <- c()
pct_divs_of_the_fit <- c()
for (i in 1:length(files_of_the_loo)) {
  file_of_the_fit <- sub(pattern = "_loo[.]rds$", replacement = ".rds", x = files_of_the_loo[i])
  fit_of_the_loo <- if (file.exists(file_of_the_fit)) readRDS(file = file_of_the_fit) else list()
  diagnostics <- if (is.null(fit_of_the_loo$interest_diagnostics)) list() else fit_of_the_loo$interest_diagnostics
  gq_i <- if (!is.null(fit_of_the_loo$summary_generated_quantities)) {
    as.data.frame(fit_of_the_loo$summary_generated_quantities, check.names = FALSE)
  } else {
    NULL
  }
  has_3ess <- !is.null(gq_i) && all(c("n_eff", "n_eff_tail", "n_eff_sd") %in% names(gq_i))
  clin_i <- if (has_3ess) {
    fn_min_ESS_over_the_clinical_bands_and_the_prevalences(summary_of_the_fit = gq_i,
                                                           return_clinical_rows = TRUE)
  } else {
    integer(0)
  }
  min_ess_of_the_fit[i] <- if (has_3ess) {
    fn_min_ESS_over_the_clinical_bands_and_the_prevalences(gq_i)
  } else {
    NA_real_
  }
  max_rhat_of_the_fit[i] <- if (has_3ess && ("n_Rhat" %in% names(gq_i))) {
    max(gq_i$n_Rhat[clin_i])
  } else {
    NA_real_
  }
  pct_divs_of_the_fit[i] <- if (is.null(fit_of_the_loo$divergences$pct_divs)) 0 else fit_of_the_loo$divergences$pct_divs
}
## (a fit is compared only if it mixed: min ESS 500 or more AND 1% or fewer divergent transitions, the simulation study's gate)
mixed <- (!is.na(min_ess_of_the_fit)) & (min_ess_of_the_fit >= 500) & (pct_divs_of_the_fit <= 1)
files_not_compared <- files_of_the_loo[!mixed]
min_ess_not_compared <- min_ess_of_the_fit[!mixed]
max_rhat_not_compared <- max_rhat_of_the_fit[!mixed]
pct_divs_not_compared <- pct_divs_of_the_fit[!mixed]
files_of_the_loo <- files_of_the_loo[mixed]
min_ess_of_the_fit <- min_ess_of_the_fit[mixed]
max_rhat_of_the_fit <- max_rhat_of_the_fit[mixed]
##
## ---- a fit's settings in plain words, from its file name
fn_plain_name_of_the_fit <- function(tag) {
  plain <- "?"
  if (grepl(pattern = "set3_clin_modern", x = tag)) plain <- "clinical priors, modern autism definition"
  if (grepl(pattern = "set4_clin_old2007", x = tag)) plain <- "clinical priors, 2007 autism definition"
  if (grepl(pattern = "set1_weak", x = tag)) plain <- "weak priors, modern autism definition"
  if (grepl(pattern = "set2_weak", x = tag)) plain <- "weak priors, 2007 autism definition"
  plain <- paste0(plain, if (grepl(pattern = "free_corr", x = tag)) ", free correlations" else ", SW06 correlation bounds")
  if (grepl(pattern = "_lbl1_", x = tag)) plain <- paste0(plain, ", label constraint on")
  if (grepl(pattern = "sexSD1", x = tag)) plain <- paste0(plain, ", sex prior SD 1")
  se_sp_sd_multiplier <- regmatches(x = tag, m = regexpr(pattern = "_SDx[0-9.]*[0-9]", text = tag))
  if (length(se_sp_sd_multiplier) == 1) plain <- paste0(plain, ", Se/Sp SDs x", sub(pattern = "_SDx", replacement = "", x = se_sp_sd_multiplier))
  if (grepl(pattern = "GSDx2", x = tag)) plain <- paste0(plain, ", gap SDs x2")
  if (grepl(pattern = "_popmed_C_kappa15", x = tag)) plain <- paste0(plain, ", cut-points pooled across the classes (popmed, log kappa ~ t(log 15, 1), no gap priors)")
  if (grepl(pattern = "_mainlib", x = tag)) plain <- paste0(plain, ", main library")
  sp_gap_multiplier <- regmatches(x = tag, m = regexpr(pattern = "SpGMx[0-9.]+[0-9]", text = tag))
  if (length(sp_gap_multiplier) == 1) plain <- paste0(plain, ", Sp gap means x", sub(pattern = "SpGMx", replacement = "", x = sp_gap_multiplier))
  if (grepl(pattern = "PrA_2_10", x = tag)) plain <- paste0(plain, ", Pr(autism) prior 2-10%")
  if (grepl(pattern = "LKJ_4_4_4_4", x = tag)) plain <- paste0(plain, ", LKJ 4,4,4,4")
  accuracy_step <- regmatches(x = tag, m = regexpr(pattern = "acc_step_[0-9]", text = tag))
  if ((length(accuracy_step) == 1) && (accuracy_step != "acc_step_4")) plain <- paste0(plain, ", accuracy covariates step ", sub(pattern = "acc_step_", replacement = "", x = accuracy_step))
  if (!grepl(pattern = "ASPD_cells", x = tag)) plain <- paste0(plain, ", no ASPD strata")
  if (!grepl(pattern = "consent", x = tag)) plain <- paste0(plain, ", no consent covariate")
  covariates <- sub(pattern = ".*with_loo_?", replacement = "", x = sub(pattern = "_loo[.]rds$", replacement = "", x = tag))
  if (covariates == "prev_none_acc_none") plain <- paste0(plain, ", no covariates")
  ## (a step of the covariate search, APMS_PREVALENCE_COVARIATES / APMS_ACCURACY_COVARIATES of the runner; a part without a step
  ##  keeps every covariate)
  words_of_the_step <- c(core = "sex and age only", IQ_qual = "sex, age, verbal IQ and qualifications", IQ_qual_socio = "sex, age, verbal IQ, qualifications and socioeconomic", none = "none (survey design only)")
  if ((covariates != "") && (covariates != "prev_none_acc_none")) {
    step_of_prevalence <- if (grepl(pattern = "prev_", x = covariates)) sub(pattern = ".*prev_(core|IQ_qual_socio|IQ_qual|none).*", replacement = "\\1", x = covariates) else ""
    step_of_accuracy <- if (grepl(pattern = "acc_", x = covariates)) sub(pattern = ".*acc_(core|IQ_qual_socio|IQ_qual|none).*", replacement = "\\1", x = covariates) else ""
    plain <- paste0(plain, ", prevalence covariates: ", if (step_of_prevalence == "") "all" else words_of_the_step[[step_of_prevalence]],
                    ", accuracy covariates: ", if (step_of_accuracy == "") "all" else words_of_the_step[[step_of_accuracy]])
  }
  return(plain)
}
fn_plain_name_in_latex <- function(tag) {
  name_in_latex <- gsub(pattern = "%", replacement = "\\\\%", x = fn_plain_name_of_the_fit(tag = tag))
  name_in_latex <- gsub(pattern = " x([0-9.]*[0-9])", replacement = " $\\\\times \\1$", x = name_in_latex)
  name_in_latex <- gsub(pattern = "2-10", replacement = "2--10", x = name_in_latex)
  return(name_in_latex)
}
##
## ---- the LOO of each fit, then loo_compare
list_of_the_loo <- list()
for (i in 1:length(files_of_the_loo)) {
  loo_of_the_fit <- readRDS(file = files_of_the_loo[i])
  if (!inherits(x = loo_of_the_fit, what = "loo")) loo_of_the_fit <- loo_of_the_fit$loo
  list_of_the_loo[[i]] <- loo_of_the_fit
}
names(list_of_the_loo) <- paste0("fit_", 1:length(files_of_the_loo))
comparison <- loo_compare(list_of_the_loo)
##
## ---- the table, best to worst
lines_of_the_table <- c(paste0("LOO of every CLC-MVOP fit with modelled reference tests (", length(files_of_the_loo), " fits, N = 7403), best to worst; ",
                               "elpd difference and its SE from loo::loo_compare, against the best fit; * = worse than the best fit at the 5% level ",
                               "(elpd difference beyond 1.96 SEs of the difference)"),
                        "",
                        "| Rank | Fit | Chains x iterations | min ESS / max nested R-hat | elpd_loo (SE) | elpd diff | SE of diff | p_loo | LOO-IC | Pareto k > 0.7 |",
                        "|---|---|---|---|---|---|---|---|---|---|")
for (rank in 1:nrow(comparison)) {
  i <- as.integer(sub(pattern = "fit_", replacement = "", x = rownames(comparison)[rank]))
  tag <- basename(files_of_the_loo[i])
  estimates <- list_of_the_loo[[i]]$estimates
  chains_and_iterations <- sub(pattern = ".*iter([0-9]+)_chains([0-9]+).*", replacement = "\\2 x \\1", x = tag)
  lines_of_the_table <- c(lines_of_the_table,
                          sprintf("| %d | %s | %s | %.0f / %.3f | %.1f (%.1f) | %.1f%s | %.1f | %.1f | %.1f | %d |", rank, fn_plain_name_of_the_fit(tag = tag),
                                  chains_and_iterations, min_ess_of_the_fit[i], max_rhat_of_the_fit[i],
                                  estimates["elpd_loo", "Estimate"], estimates["elpd_loo", "SE"],
                                  comparison[rank, "elpd_diff"],
                                  ## (* = worse than the best fit at the 5% level: elpd difference beyond 1.96 SEs of the difference)
                                  if (comparison[rank, "elpd_diff"] < -1.96 * comparison[rank, "se_diff"]) "*" else "",
                                  comparison[rank, "se_diff"], estimates["p_loo", "Estimate"],
                                  estimates["looic", "Estimate"], sum(pareto_k_values(list_of_the_loo[[i]]) > 0.7)))
}
## (the fits that did not mix stay in the same table, below the ranked ones, with their own elpd_loo; their difference from the
##  best is not given, as a LOO from a fit under min ESS 500 is not a valid comparison)
if (length(files_not_compared) > 0) {
  lines_of_the_table <- c(lines_of_the_table, "| | **Not converged (min ESS under 500, or over 1% divergent transitions): LOO shown, not compared** | | | | | | | | |")
  for (i in order(min_ess_not_compared, decreasing = TRUE, na.last = TRUE)) {
    tag <- basename(files_not_compared[i])
    loo_of_the_fit <- readRDS(file = files_not_compared[i])
    if (!inherits(x = loo_of_the_fit, what = "loo")) loo_of_the_fit <- loo_of_the_fit$loo
    estimates <- loo_of_the_fit$estimates
    ess_txt <- if (is.na(min_ess_not_compared[i])) "unavailable" else sprintf("%.0f", min_ess_not_compared[i])
    rhat_txt <- if (is.na(max_rhat_not_compared[i])) "--" else sprintf("%.3f", max_rhat_not_compared[i])
    lines_of_the_table <- c(lines_of_the_table,
                            sprintf("| - | %s | %s | %s / %s | %.1f (%.1f) | not compared | | %.1f | %.1f | %d |", paste0(fn_plain_name_of_the_fit(tag = tag), if (pct_divs_not_compared[i] > 1) sprintf(" (%.1f%% divergent)", pct_divs_not_compared[i]) else ""),
                                    sub(pattern = ".*iter([0-9]+)_chains([0-9]+).*", replacement = "\\2 x \\1", x = tag),
                                    ess_txt, rhat_txt, estimates["elpd_loo", "Estimate"], estimates["elpd_loo", "SE"],
                                    estimates["p_loo", "Estimate"], estimates["looic", "Estimate"], sum(pareto_k_values(loo_of_the_fit) > 0.7)))
  }
}
##
## ---- the ranked fits again as the rows of the paper's LOO table (pasted into the live Overleaf project; the paper's table has
##      no chains x iterations column), then the fits that did not mix, below a rule
latex_rows <- c()
for (rank in 1:nrow(comparison)) {
  i <- as.integer(sub(pattern = "fit_", replacement = "", x = rownames(comparison)[rank]))
  tag <- basename(files_of_the_loo[i])
  estimates <- list_of_the_loo[[i]]$estimates
  latex_rows <- c(latex_rows,
                  sprintf("$%d$ & %s & $%.0f$ / $%s$ & $%.1f$ $(%.1f)$ & $%.1f$%s & $%.1f$ & $%.1f$ & $%.1f$ \\\\", rank, fn_plain_name_in_latex(tag = tag),
                          min_ess_of_the_fit[i], if (is.na(max_rhat_of_the_fit[i])) "\\text{--}" else sprintf("%.3f", max_rhat_of_the_fit[i]),
                          estimates["elpd_loo", "Estimate"], estimates["elpd_loo", "SE"], comparison[rank, "elpd_diff"],
                          if (comparison[rank, "elpd_diff"] < -1.96 * comparison[rank, "se_diff"]) "$^{*}$" else "",
                          comparison[rank, "se_diff"], estimates["p_loo", "Estimate"], estimates["looic", "Estimate"]))
}
if (length(files_not_compared) > 0) {
  latex_rows <- c(latex_rows, "%%%%", "\\hline", "%%%%", "\\multicolumn{8}{l}{\\textit{Not converged (minimum ESS under $500$, or over $1\\%$ divergent transitions): LOO shown, not compared}} \\\\", "%%%%")
  for (i in order(min_ess_not_compared, decreasing = TRUE, na.last = TRUE)) {
    tag <- basename(files_not_compared[i])
    loo_of_the_fit <- readRDS(file = files_not_compared[i])
    if (!inherits(x = loo_of_the_fit, what = "loo")) loo_of_the_fit <- loo_of_the_fit$loo
    estimates <- loo_of_the_fit$estimates
    ess_ltx <- if (is.na(min_ess_not_compared[i])) "\\text{unavailable}" else sprintf("%.0f", min_ess_not_compared[i])
    latex_rows <- c(latex_rows,
                    sprintf("$-$ & %s & $%s$ / $%s$ & $%.1f$ $(%.1f)$ & not compared & & $%.1f$ & $%.1f$ \\\\", paste0(fn_plain_name_in_latex(tag = tag), if (pct_divs_not_compared[i] > 1) sprintf(" ($%.1f\\%%$ divergent transitions)", pct_divs_not_compared[i]) else ""),
                            ess_ltx, if (is.na(max_rhat_not_compared[i])) "\\text{--}" else sprintf("%.3f", max_rhat_not_compared[i]),
                            estimates["elpd_loo", "Estimate"], estimates["elpd_loo", "SE"], estimates["p_loo", "Estimate"], estimates["looic", "Estimate"]))
  }
}
lines_of_the_table <- c(lines_of_the_table, "", "==== ROWS FOR THE PAPER ====", latex_rows)
##
## ---- the marginal LOO of every fit that has one (<fit>_marginal_loo.rds, the runner's APMS_MARGINAL_LOO_OF_THE_FIT mode: each
##      person's likelihood averaged over 200 fresh Uniform(0, 1) nuisance values at 6 draws per chain, so it does not condition on
##      the sampled nuisance values as the log-lik trace does), beside the fit's own LOO from its log-lik trace; ranked by the
##      marginal elpd with loo_compare over the fits with modelled references that mixed (min ESS >= 500); the perfect-reference
##      fits (_GS, another likelihood) and the fits that did not mix are listed below, not compared
files_of_the_marginal_loo <- list.files(path = folder_of_the_fits, pattern = "_marginal_loo[.]rds$", full.names = TRUE)
## (the degenerate lbl0 acc_none fits are left out, as in the table above; one marginal LOO per fit, chosen below once the
##  diagnostics are read)
files_of_the_marginal_loo <- files_of_the_marginal_loo[!grepl(pattern = pattern_of_the_degenerate_fits, x = files_of_the_marginal_loo)]
if (length(files_of_the_marginal_loo) > 0) {
  marginal_rows <- data.frame(file = files_of_the_marginal_loo, stringsAsFactors = FALSE)
  list_of_the_marginal_loo <- list()
  for (i in 1:nrow(marginal_rows)) {
    marginal <- readRDS(file = marginal_rows$file[i])
    list_of_the_marginal_loo[[i]] <- marginal$loo
    file_of_the_fit <- sub(pattern = "_marginal_loo[.]rds$", replacement = ".rds", x = marginal_rows$file[i])
    file_of_the_own_loo <- sub(pattern = "_marginal_loo[.]rds$", replacement = "_loo.rds", x = marginal_rows$file[i])
    ## (a marginal LOO whose name would be over 255 characters was saved under the short form of the prior on B given not A,
    ##  "_PrBnotA" for "_prior_on_B_given_not_A" (the runner's fn_name_beside_the_fit); its fit and own LOO keep the long form)
    if (!file.exists(file_of_the_fit)) file_of_the_fit <- sub(pattern = "_PrBnotA", replacement = "_prior_on_B_given_not_A", x = file_of_the_fit, fixed = TRUE)
    if (!file.exists(file_of_the_own_loo)) file_of_the_own_loo <- sub(pattern = "_PrBnotA", replacement = "_prior_on_B_given_not_A", x = file_of_the_own_loo, fixed = TRUE)
    ## (the second short form of the runner, "_SeSpMarg" for "_Se_Sp_on_marginal", likewise)
    if (!file.exists(file_of_the_fit)) file_of_the_fit <- sub(pattern = "_SeSpMarg", replacement = "_Se_Sp_on_marginal", x = file_of_the_fit, fixed = TRUE)
    if (!file.exists(file_of_the_own_loo)) file_of_the_own_loo <- sub(pattern = "_SeSpMarg", replacement = "_Se_Sp_on_marginal", x = file_of_the_own_loo, fixed = TRUE)
    own <- if (file.exists(file_of_the_own_loo)) readRDS(file = file_of_the_own_loo) else NULL
    if (!is.null(own) && !inherits(x = own, what = "loo")) own <- own$loo
    fit_of_the_loo <- if (file.exists(file_of_the_fit)) readRDS(file = file_of_the_fit) else list()
    diagnostics <- if (is.null(fit_of_the_loo$interest_diagnostics)) list() else fit_of_the_loo$interest_diagnostics
    gq_m <- if (!is.null(fit_of_the_loo$summary_generated_quantities)) {
      as.data.frame(fit_of_the_loo$summary_generated_quantities, check.names = FALSE)
    } else {
      NULL
    }
    has_3ess_m <- !is.null(gq_m) && all(c("n_eff", "n_eff_tail", "n_eff_sd") %in% names(gq_m))
    clin_m <- if (has_3ess_m) {
      fn_min_ESS_over_the_clinical_bands_and_the_prevalences(summary_of_the_fit = gq_m,
                                                             return_clinical_rows = TRUE)
    } else {
      integer(0)
    }
    marginal_rows$min_ess[i] <- if (has_3ess_m) {
      fn_min_ESS_over_the_clinical_bands_and_the_prevalences(gq_m)
    } else {
      NA_real_
    }
    marginal_rows$max_nrhat[i] <- if (has_3ess_m && ("n_Rhat" %in% names(gq_m))) {
      max(gq_m$n_Rhat[clin_m])
    } else {
      NA_real_
    }
    marginal_rows$pct_divs[i] <- if (is.null(fit_of_the_loo$divergences$pct_divs)) 0 else fit_of_the_loo$divergences$pct_divs
    marginal_rows$own_elpd[i] <- if (is.null(own)) NA else own$estimates["elpd_loo", "Estimate"]
    marginal_rows$own_se[i] <- if (is.null(own)) NA else own$estimates["elpd_loo", "SE"]
    marginal_rows$own_p_loo[i] <- if (is.null(own)) NA else own$estimates["p_loo", "Estimate"]
    marginal_rows$elpd[i] <- marginal$loo$estimates["elpd_loo", "Estimate"]
    marginal_rows$se[i] <- marginal$loo$estimates["elpd_loo", "SE"]
    marginal_rows$p_loo[i] <- marginal$loo$estimates["p_loo", "Estimate"]
    marginal_rows$looic[i] <- marginal$loo$estimates["looic", "Estimate"]
    marginal_rows$k_over_0.7[i] <- sum(pareto_k_values(marginal$loo) > 0.7)
    marginal_rows$draws[i] <- marginal$draws
    marginal_rows$test_perm[i] <- paste(marginal$test_perm, collapse = " ")
  }
  marginal_rows$compared <- (!grepl(pattern = "_GS", x = marginal_rows$file)) &
                            (!is.na(marginal_rows$min_ess)) &
                            (marginal_rows$min_ess >= 500) &
                            (marginal_rows$pct_divs <= 1)
  ## (one marginal LOO per fit when the same settings were fitted again at other chains or iterations: the one that mixed, then the
  ##  higher min ESS)
  key_of_the_marginal <- fn_key_of_the_settings(files = marginal_rows$file)
  keep <- rep(TRUE, nrow(marginal_rows))
  for (k in unique(key_of_the_marginal)) {
    rows_of_the_key <- which(key_of_the_marginal == k)
    if (length(rows_of_the_key) > 1) {
      best_of_the_key <- rows_of_the_key[order(-marginal_rows$compared[rows_of_the_key], -marginal_rows$min_ess[rows_of_the_key])][1]
      keep[setdiff(rows_of_the_key, best_of_the_key)] <- FALSE
    }
  }
  marginal_rows <- marginal_rows[keep, ]
  list_of_the_marginal_loo <- list_of_the_marginal_loo[keep]
  rownames(marginal_rows) <- NULL
  marginal_rows$elpd_diff <- NA
  marginal_rows$se_diff <- NA
  if (sum(marginal_rows$compared) > 1) {
    list_compared <- list_of_the_marginal_loo[marginal_rows$compared]
    names(list_compared) <- paste0("fit_", which(marginal_rows$compared))
    comparison_marginal <- loo_compare(list_compared)
    rows_compared <- as.integer(sub(pattern = "fit_", replacement = "", x = rownames(comparison_marginal)))
    marginal_rows$elpd_diff[rows_compared] <- comparison_marginal[, "elpd_diff"]
    marginal_rows$se_diff[rows_compared] <- comparison_marginal[, "se_diff"]
  }
  order_of_the_rows <- c(which(marginal_rows$compared)[order(-marginal_rows$elpd[marginal_rows$compared])], which(!marginal_rows$compared)[order(-marginal_rows$elpd[!marginal_rows$compared])])
  lines_of_the_table <- c(lines_of_the_table, "",
                          paste0("MARGINAL LOO of every fit that has one (", nrow(marginal_rows), " fits, N = 7403): each person's likelihood averaged over fresh Uniform(0, 1) ",
                                 "nuisance values, beside the fit's own LOO from its log-lik trace (which conditions on the sampled nuisance values); ranked by the ",
                                 "marginal elpd; elpd difference and its SE from loo::loo_compare of the marginal LOOs, against the best; * = worse than the best at the ",
                                 "5% level"),
                          "",
                          "| Rank | Fit | Chains x iterations | min ESS / max nested R-hat | Own elpd_loo (SE) | Own p_loo | Marginal elpd_loo (SE) | Marginal p_loo | Marginal elpd diff | SE of diff | Marginal LOO-IC | Pareto k > 0.7 | Draws | Test order |",
                          "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
  rank <- 0
  for (i in order_of_the_rows) {
    tag <- basename(marginal_rows$file[i])
    tag_of_the_name <- sub(pattern = "_marginal_loo[.]rds$", replacement = "_loo.rds", x = tag)
    if (marginal_rows$compared[i]) rank <- rank + 1
    plain <- fn_plain_name_of_the_fit(tag = tag_of_the_name)
    if (grepl(pattern = "_GS", x = tag)) {
      plain <- paste0(plain, ", perfect references (",
                      sub(pattern = ".*_(GS[0-9]+_[A-Za-z]+).*", replacement = "\\1", x = tag),
                      "; another likelihood, not compared)")
    } else if (!marginal_rows$compared[i]) {
      plain <- paste0(plain,
                      if (marginal_rows$pct_divs[i] > 1) {
                        sprintf(" (%.1f%% divergent transitions, not compared)", marginal_rows$pct_divs[i])
                      } else if (is.na(marginal_rows$min_ess[i])) {
                        " (3-ESS unavailable, not compared)"
                      } else {
                        " (min ESS under 500, not compared)"
                      })
    }
    ess_m_txt <- if (is.na(marginal_rows$min_ess[i])) "unavailable" else sprintf("%.0f", marginal_rows$min_ess[i])
    rhat_m_txt <- if (is.na(marginal_rows$max_nrhat[i])) "--" else sprintf("%.3f", marginal_rows$max_nrhat[i])
    lines_of_the_table <- c(lines_of_the_table,
                            sprintf("| %s | %s | %s | %s / %s | %.1f (%.1f) | %.1f | %.1f (%.1f) | %.1f | %s | %s | %.1f | %d | %d | %s |",
                                    if (marginal_rows$compared[i]) as.character(rank) else "-", plain,
                                    sub(pattern = ".*iter([0-9]+)_chains([0-9]+).*", replacement = "\\2 x \\1", x = tag),
                                    ess_m_txt, rhat_m_txt, marginal_rows$own_elpd[i], marginal_rows$own_se[i], marginal_rows$own_p_loo[i],
                                    marginal_rows$elpd[i], marginal_rows$se[i], marginal_rows$p_loo[i],
                                    if (is.na(marginal_rows$elpd_diff[i])) "" else sprintf("%.1f%s", marginal_rows$elpd_diff[i], if (marginal_rows$elpd_diff[i] < -1.96 * marginal_rows$se_diff[i]) "*" else ""),
                                    if (is.na(marginal_rows$se_diff[i])) "" else sprintf("%.1f", marginal_rows$se_diff[i]),
                                    marginal_rows$looic[i], marginal_rows$k_over_0.7[i], marginal_rows$draws[i], marginal_rows$test_perm[i]))
  }
  ## ---- the paper's LOO table from the marginal LOO (the same 8 columns as the rows above: rank, fit, min ESS / max nested R-hat,
  ##      elpd_loo (SE), elpd diff, SE of diff, p_loo, LOO-IC), the fits with modelled references that mixed, best to worst, then
  ##      the ones that did not mix below a rule; the perfect-reference fits are left out, as in the table above
  latex_rows_marginal <- c()
  rank <- 0
  for (i in which(marginal_rows$compared)[order(-marginal_rows$elpd[marginal_rows$compared])]) {
    rank <- rank + 1
    tag_of_the_name <- sub(pattern = "_marginal_loo[.]rds$", replacement = "_loo.rds", x = basename(marginal_rows$file[i]))
    latex_rows_marginal <- c(latex_rows_marginal,
                             sprintf("$%d$ & %s & $%.0f$ / $%s$ & $%.1f$ $(%.1f)$ & $%.1f$%s & $%.1f$ & $%.1f$ & $%.1f$ \\\\", rank, fn_plain_name_in_latex(tag = tag_of_the_name),
                                     marginal_rows$min_ess[i], if (is.na(marginal_rows$max_nrhat[i])) "\\text{--}" else sprintf("%.3f", marginal_rows$max_nrhat[i]),
                                     marginal_rows$elpd[i], marginal_rows$se[i], marginal_rows$elpd_diff[i],
                                     if (marginal_rows$elpd_diff[i] < -1.96 * marginal_rows$se_diff[i]) "$^{*}$" else "",
                                     marginal_rows$se_diff[i], marginal_rows$p_loo[i], marginal_rows$looic[i]))
  }
  rows_not_mixed <- which((!marginal_rows$compared) & (!grepl(pattern = "_GS", x = marginal_rows$file)))
  if (length(rows_not_mixed) > 0) {
    latex_rows_marginal <- c(latex_rows_marginal, "%%%%", "\\hline", "%%%%", "\\multicolumn{8}{l}{\\textit{Not converged (minimum ESS under $500$, or over $1\\%$ divergent transitions): LOO shown, not compared}} \\\\", "%%%%")
    for (i in rows_not_mixed[order(-marginal_rows$min_ess[rows_not_mixed], na.last = TRUE)]) {
      tag_of_the_name <- sub(pattern = "_marginal_loo[.]rds$", replacement = "_loo.rds", x = basename(marginal_rows$file[i]))
      ess_nm <- if (is.na(marginal_rows$min_ess[i])) "\\text{unavailable}" else sprintf("%.0f", marginal_rows$min_ess[i])
      latex_rows_marginal <- c(latex_rows_marginal,
                               sprintf("$-$ & %s & $%s$ / $%s$ & $%.1f$ $(%.1f)$ & not compared & & $%.1f$ & $%.1f$ \\\\", paste0(fn_plain_name_in_latex(tag = tag_of_the_name), if (marginal_rows$pct_divs[i] > 1) sprintf(" ($%.1f\\%%$ divergent transitions)", marginal_rows$pct_divs[i]) else ""),
                                       ess_nm, if (is.na(marginal_rows$max_nrhat[i])) "\\text{--}" else sprintf("%.3f", marginal_rows$max_nrhat[i]),
                                       marginal_rows$elpd[i], marginal_rows$se[i], marginal_rows$p_loo[i], marginal_rows$looic[i]))
    }
  }
  lines_of_the_table <- c(lines_of_the_table, "", "==== ROWS FOR THE PAPER, MARGINAL LOO ====", latex_rows_marginal)
}
writeLines(text = lines_of_the_table, con = file_of_the_table)
cat(lines_of_the_table, sep = "\n")
