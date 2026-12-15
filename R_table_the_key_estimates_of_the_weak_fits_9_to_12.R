## the key estimates of the real weak fits 9 to 12 (two-option build, prior on the marginal Se / Sp with gaps, 3 prior
## cut-offs): mixing first, then the prevalences, the comorbidity and Pr(A | B), median [2.5%, 97.5%] in percent
## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( APMS_TAIL_OF_THE_NAME = NULL)
}

repo_dir <- getwd()
setwd(file.path(repo_dir, "real_APMS_CLC_MVOP_fits"))
tail_of_the_name <- (if (exists("inputs") && !is.null(inputs[["APMS_TAIL_OF_THE_NAME"]])) inputs[["APMS_TAIL_OF_THE_NAME"]] else ("_corr_lbl0_real_APMS_N7403_iter1000_chains32_no_pooling_LKJ_4_4_4_4_prior_on_B_given_not_A_PrAgivenB_Se_Sp_on_marginal_acc_step_2_marginal_priors_modern_core_covariates.rds"))   ## APMS_TAIL_OF_THE_NAME picks another round; the core covariates (sex, age, stratum) with the second step of accuracy priors; the full-covariate first step: "..._Se_Sp_on_marginal_marginal_priors_modern.rds"
fits <- c("9 modern SW06" = "CLC_MVOP_set1_weak_tightened_modern_SW06", "10 modern free" = "CLC_MVOP_set1_weak_tightened_modern_free",
          "11 old SW06" = "CLC_MVOP_set2_weak_tightened_old2007_SW06", "12 old free" = "CLC_MVOP_set2_weak_tightened_old2007_free")
wanted <- c("prev_A_overall", "prev_B_overall", "pi_11_overall", "Pr_A_given_B_overall", "Pr_B_given_A_overall")
for (fit_name in names(fits)) {
        if (!file.exists(paste0(fits[[fit_name]], tail_of_the_name))) next
        x <- readRDS(paste0(fits[[fit_name]], tail_of_the_name))
        gq <- as.data.frame(x$summary_generated_quantities)
        d <- x$interest_diagnostics
        cat("\n== fit", fit_name, "| min ESS", d$min_ess_interest, "(", d$worst_param_interest, ") | max Rhat", round(d$max_rhat_interest, 3),
            "| divergences", sum(unlist(x$divergences)), "\n")
        for (p in wanted) {
                h <- which(gq$parameter == p)
                cat(sprintf("  %-22s %6.2f [%5.2f, %5.2f]  ESS %5.0f\n", p, 100 * gq[h, "50%"], 100 * gq[h, "2.5%"], 100 * gq[h, "97.5%"], gq[h, "n_eff"]))
        }
}
