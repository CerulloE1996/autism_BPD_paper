## the key estimates of the real weak fits 9 to 12 (two-option build, prior on the marginal Se / Sp with gaps, 3 prior
## cut-offs): mixing first, then the prevalences, the comorbidity and Pr(A | B), median [2.5%, 97.5%] in percent
default_tail <- paste0("_corr_lbl0_real_APMS_N7403_iter1000_chains32_no_pooling_LKJ_4_4_4_4",
                       "_prior_on_B_given_not_A_PrAgivenB_Se_Sp_on_marginal_acc_step_2",
                       "_marginal_priors_modern_core_covariates.rds")
inputs <- get0("inputs", inherits = TRUE, ifnotfound = list(tail_of_the_name = default_tail))
repo_dir <- getwd()
source(file.path(repo_dir, "R_locked_APMS_middle_bands.R"))
source(file.path(repo_dir, "R_min_ESS_over_the_clinical_bands_and_the_prevalences.R"))
setwd(file.path(repo_dir, "real_APMS_CLC_MVOP_fits"))
tail_of_the_name <- if (is.null(inputs$tail_of_the_name)) default_tail else inputs$tail_of_the_name
fits <- c("9 modern SW06" = "CLC_MVOP_set1_weak_tightened_modern_SW06", "10 modern free" = "CLC_MVOP_set1_weak_tightened_modern_free",
          "11 old SW06" = "CLC_MVOP_set2_weak_tightened_old2007_SW06", "12 old free" = "CLC_MVOP_set2_weak_tightened_old2007_free")
wanted <- c("prev_A_overall", "prev_B_overall", "pi_11_overall", "Pr_A_given_B_overall", "Pr_B_given_A_overall")
for (fit_name in names(fits)) {
        if (!file.exists(paste0(fits[[fit_name]], tail_of_the_name))) next
        x <- readRDS(paste0(fits[[fit_name]], tail_of_the_name))
        gq <- as.data.frame(x$summary_generated_quantities, check.names = FALSE)
        clin_rows <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(summary_of_the_fit = gq,
                                                                            return_clinical_rows = TRUE)
        clin_df <- gq[clin_rows, , drop = FALSE]
        clin_ess <- as.matrix(clin_df[, c("n_eff", "n_eff_tail", "n_eff_sd"), drop = FALSE])
        min_ess_val <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(gq)
        worst_idx <- if (is.finite(min_ess_val)) {
                which(clin_ess == min_ess_val, arr.ind = TRUE)[1L, "row"]
        } else {
                NA_integer_
        }
        worst_param <- if (!is.na(worst_idx)) as.character(clin_df$parameter[worst_idx]) else NA_character_
        has_nrhat <- ("n_Rhat" %in% names(clin_df)) && all(is.finite(clin_df$n_Rhat))
        max_rhat_val <- if (has_nrhat) max(clin_df$n_Rhat) else max(clin_df$Rhat)
        cat("\n== fit", fit_name, "| min ESS", round(min_ess_val), "(", worst_param,
            ") | max Rhat", round(max_rhat_val, 3),
            "| divergences", sum(unlist(x$divergences)), "\n")
        for (p in wanted) {
                h <- which(gq$parameter == p)
                ess_p <- min(unlist(gq[h, c("n_eff", "n_eff_tail", "n_eff_sd")]))
                cat(sprintf("  %-22s %6.2f [%5.2f, %5.2f]  ESS %5.0f\n",
                            p, 100 * gq[h, "50%"], 100 * gq[h, "2.5%"], 100 * gq[h, "97.5%"], ess_p))
        }
}
