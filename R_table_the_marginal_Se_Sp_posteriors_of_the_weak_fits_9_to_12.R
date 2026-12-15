## the posterior marginal Se / Sp (Se_overall_ord / Sp_overall_ord) of the real weak fits 9 to 12 at the 3 prior cut-offs of
## every test, median [2.5%, 97.5%] in percent, one column per fit
## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( APMS_TAIL_OF_THE_NAME = NULL)
}

repo_dir <- getwd()
setwd(file.path(repo_dir, "real_APMS_CLC_MVOP_fits"))
tail_of_the_name <- (if (exists("inputs") && !is.null(inputs[["APMS_TAIL_OF_THE_NAME"]])) inputs[["APMS_TAIL_OF_THE_NAME"]] else ("_corr_lbl0_real_APMS_N7403_iter1000_chains32_no_pooling_LKJ_4_4_4_4_prior_on_B_given_not_A_PrAgivenB_Se_Sp_on_marginal_marginal_priors_modern.rds"))   ## APMS_TAIL_OF_THE_NAME picks another round
## the stated marginal priors (95% intervals, percent) these fits ran with: priors_modern and third_cutoff_rows of
## R_run_APMS_CLC_real_data_BayesMVP.R before the four lower Se priors (SCID-II >= 5, BPD screen >= 7, ADOS-4 >= 7, AQ-20 >= 13)
stated_priors <- data.frame(test = c(1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 1, 1, 2, 2, 3, 3, 4, 4),
                            score = c(7, 10, 7, 10, 3, 5, 3, 5, 5, 10, 5, 10, 4, 7, 4, 7, 4, 4, 2, 2, 13, 13, 2, 2),
                            acc = c("Se", "Se", "Sp", "Sp", "Se", "Se", "Sp", "Sp", "Se", "Se", "Sp", "Sp", "Se", "Se", "Sp", "Sp", "Se", "Sp", "Se", "Sp", "Se", "Sp", "Se", "Sp"),
                            lower = c(20, 10, 94, 92.5, 80, 40, 85, 99, 70, 20, 15, 65, 65, 25, 75, 95, 45, 80, 90, 75, 5, 97, 85, 60),
                            upper = c(70, 55, 99.9, 99.9, 99, 85, 99, 99.9, 97.5, 70, 60, 97.5, 97.5, 75, 97.5, 99.75, 90, 97, 99.5, 97, 35, 99.9, 99.5, 85))
if (grepl(pattern = "_acc_step_[34]", x = tail_of_the_name)) {   ## the third step: the four lower Se priors (ADOS-4 >= 7, SCID-II >= 5, BPD screen >= 7, AQ-20 >= 13)
        stated_priors$lower[c(1, 6, 14, 21)] <- c(15, 30, 15, 2)
        stated_priors$upper[c(1, 6, 14, 21)] <- c(70, 80, 70, 30)
}
if (grepl(pattern = "_acc_step_4", x = tail_of_the_name)) {   ## the fourth step: higher ADOS-4 Sp (>= 4, 7, 10) and SCID-II Sp (>= 2, 3)
        stated_priors$lower[c(3, 4, 7, 18, 20)] <- c(97, 98, 95, 88, 90)
        stated_priors$upper[c(3, 4, 7, 18, 20)] <- c(99.9, 99.9, 99.5, 97, 98)
}
fits <- c(fit_9 = "CLC_MVOP_set1_weak_tightened_modern_SW06", fit_10 = "CLC_MVOP_set1_weak_tightened_modern_free",
          fit_11 = "CLC_MVOP_set2_weak_tightened_old2007_SW06", fit_12 = "CLC_MVOP_set2_weak_tightened_old2007_free")
test_names <- c("ADOS-4", "SCID-II", "AQ-20", "BPD screen")
columns <- list()
for (fit_name in names(fits)) {
        if (!file.exists(paste0(fits[[fit_name]], tail_of_the_name))) next
        x <- readRDS(paste0(fits[[fit_name]], tail_of_the_name))
        gq <- as.data.frame(x$summary_generated_quantities)
        sd0 <- x$stan_data
        cells <- c()
        labels <- c()
        prior_cells <- c()
        tests_of_the_ordinal_slots <- which(sd0$is_perfect_ref == 0)   ## 1:4, or the two screens when ADOS-4 and SCID-II are perfect references
        for (slot in seq_along(tests_of_the_ordinal_slots)) for (k in sd0$chosen_cutoffs[1, slot, ]) for (acc in c("Se", "Sp")) {
                t <- tests_of_the_ordinal_slots[slot]
                h <- which(gq$parameter == paste0(acc, "_overall_ord[", sd0$n_pops + 1, ",", slot, ",", k, "]"))   ## the pooled index, n_pops + 1
                cells <- c(cells, sprintf("%.1f [%.1f, %.1f]", 100 * gq[h, "50%"], 100 * gq[h, "2.5%"], 100 * gq[h, "97.5%"]))
                labels <- c(labels, paste(test_names[t], acc, ">=", k))
                r <- which(stated_priors$test == t & stated_priors$score == k & stated_priors$acc == acc)
                prior_cells <- c(prior_cells, if (length(r) == 1) sprintf("[%g, %g]", stated_priors$lower[r], stated_priors$upper[r]) else "-")
        }
        columns[[fit_name]] <- cells
}
table_out <- data.frame(test_and_cutoff = labels, prior_95 = prior_cells, columns, check.names = FALSE)
options(width = 250)
print(table_out, row.names = FALSE)
