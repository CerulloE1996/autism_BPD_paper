##
## ==== R_table_the_kappa_sensitivity_fits_beside_their_kappa_50_fits.R ===============================================
##
## Every finished kappa sensitivity fit (log(kappa) ~ student_t(1000, log(100), SD), the pooled cut-points) beside the
## fit of the same settings with the kappa prior of the paper (median 50, SD 0.5): the min ESS and the nested R-hat of
## the quantities of interest and the divergences of each, the posterior median of kappa of each test, then the marginal
## Se and Sp of every test at its three prior cut-offs (the whole survey) and the prevalences, median (2.5%, 97.5%) in
## percent, kappa 50 left and kappa 100 right. The fit of the same settings is the one whose file name is the same once
## the chains and the kappa prior are taken out (the newest, if more than one).
##
## ---- Settings: ----------------------------------------------------------------------------------------------------
##
repo_dir <- getwd()
source(file.path(repo_dir, "R_locked_APMS_middle_bands.R"))
source(file.path(repo_dir, "R_min_ESS_over_the_clinical_bands_and_the_prevalences.R"))
fits_folder <- file.path(repo_dir, "real_APMS_CLC_MVOP_fits")
test_names <- c("ADOS-4", "SCID-II", "AQ-20", "BPD screen")
prevalence_labels <- c("Autism", "BPD", "BPD | no autism", "Both", "Autism | BPD", "BPD | autism")
prevalence_parameters <- c("prev_A_overall", "prev_B_overall", "Pr_B_given_not_A_overall",
                           "pi_11_overall", "Pr_A_given_B_overall", "Pr_B_given_A_overall")
##
## ---- the name of a fit without its chains and kappa prior (long and short forms):
##
fn_key <-  function(file_name) {
      key <-  sub(pattern = "_popmed4K([0-9.]+)SD([0-9.]+)", replacement = "_popmed4_C_kappa\\1_SD\\2", x = file_name)
      key <-  sub(pattern = "_popmed4_C_kappa[0-9.]+_SD[0-9.]+", replacement = "_popmed4", x = key)
      key <-  sub(pattern = "_chains[0-9]+_", replacement = "_", x = key)
      key <-  sub(pattern = "_with_loo[.]rds$", replacement = ".rds", x = key)
      key <-  sub(pattern = "_SeSpMarg_", replacement = "_Se_Sp_on_marginal_", x = key)
      key <-  sub(pattern = "_MargPrMod", replacement = "_marginal_priors_modern", x = key)
      key <-  sub(pattern = "_prior_on_B_given_not_A_", replacement = "_PrBnotA_", x = key)
      return(key)
}
all_fits <-  list.files(path = fits_folder, pattern = "lbl1LB_real_APMS_N7403_iter1000_.*popmed4.*[.]rds$")
all_fits <-  all_fits[!grepl("marginal_loo|_draws|_prev_|_acc_core|_acc_none|_acc_IQ", all_fits)]
kappa_100_fits <-  all_fits[grepl("kappa100_SD|K100SD", all_fits)]
kappa_50_fits <-  all_fits[grepl("kappa50_SD0.5|K50SD0.5", all_fits)]
if (length(kappa_100_fits) == 0) stop("No kappa sensitivity fit has finished yet")
##
## ---- one cell: median (2.5%, 97.5%) in percent
##
fn_cell <- function(fit, parameter) {
      g <-  as.data.frame(fit$summary_generated_quantities)
      h <-  which(g$parameter == parameter)
      if (length(h) != 1) return("--")
      q <-  100 * unlist(g[h, c("50%", "2.5%", "97.5%")])
      return(sprintf("%.1f (%.1f, %.1f)", q[1], q[2], q[3]))
}
for (file_of_the_kappa_100_fit in kappa_100_fits) {
      matching <-  kappa_50_fits[fn_key(kappa_50_fits) == fn_key(file_of_the_kappa_100_fit)]
      cat("\n==== ", file_of_the_kappa_100_fit, "\n", sep = "")
      if (length(matching) == 0) {
            cat("no fit of the same settings with the kappa prior of the paper\n")
            next
      }
      matching <-  matching[order(file.info(file.path(fits_folder, matching))$mtime, decreasing = TRUE)][1]
      cat("beside ", matching, "\n", sep = "")
      fit_100 <-  readRDS(file.path(fits_folder, file_of_the_kappa_100_fit))
      fit_50 <-  readRDS(file.path(fits_folder, matching))
      for (fit_and_name in list(list(fit_50, "kappa 50 "), list(fit_100, "kappa 100"))) {
            gq_k <- as.data.frame(fit_and_name[[1]]$summary_generated_quantities, check.names = FALSE)
            clin_k <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(summary_of_the_fit = gq_k,
                                                                             return_clinical_rows = TRUE)
            clin_df_k <- gq_k[clin_k, , drop = FALSE]
            clin_ess_k <- as.matrix(clin_df_k[, c("n_eff", "n_eff_tail", "n_eff_sd"), drop = FALSE])
            min_ess_k <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(gq_k)
            worst_idx_k <- if (is.finite(min_ess_k)) {
                  which(clin_ess_k == min_ess_k, arr.ind = TRUE)[1L, "row"]
            } else {
                  NA_integer_
            }
            worst_k <- if (!is.na(worst_idx_k)) as.character(clin_df_k$parameter[worst_idx_k]) else NA_character_
            nrhat_k <- if ("n_Rhat" %in% names(clin_df_k)) max(clin_df_k$n_Rhat) else NA_real_
            k <- fit_and_name[[1]]$summary_transformed
            kappas <- k[["50%"]][match(paste0("kappa_of_the_pooled_cutpoints[", 1:4, "]"), k$parameter)]
            cat(fit_and_name[[2]], ": min ESS", round(min_ess_k), "(", worst_k,
                "), nested R-hat", round(nrhat_k, 3),
                ", divergences", fit_and_name[[1]]$divergences$n_divs, "(", round(fit_and_name[[1]]$divergences$pct_divs, 3), "%), kappa of each test",
                paste0(test_names, " ", round(kappas)), "\n")
      }
      stan_data <-  fit_50$stan_data
      tests_of_the_ordinal_slots <-  which(stan_data$is_perfect_ref == 0)
      rows <-  data.frame(quantity = character(0), kappa_50 = character(0), kappa_100 = character(0))
      for (accuracy in c("Se", "Sp")) {
            for (slot in 1:length(tests_of_the_ordinal_slots)) {
                  cutoffs <-  stan_data$chosen_cutoffs[1, slot, ]
                  for (j in 1:length(cutoffs)) {
                        parameter <-  paste0(accuracy, "_overall_ord[", stan_data$n_pops + 1, ",", slot, ",", cutoffs[j], "]")
                        rows[nrow(rows) + 1, ] <-  c(paste0(accuracy, " ", test_names[tests_of_the_ordinal_slots[slot]], " >= ", cutoffs[j]), fn_cell(fit_50, parameter), fn_cell(fit_100, parameter))
                  }
            }
      }
      for (i in 1:length(prevalence_labels)) rows[nrow(rows) + 1, ] <-  c(prevalence_labels[i], fn_cell(fit_50, prevalence_parameters[i]), fn_cell(fit_100, prevalence_parameters[i]))
      print(rows, row.names = FALSE, right = FALSE)
}
