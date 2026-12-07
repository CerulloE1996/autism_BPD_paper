## A DGM is never calibrated. The two CLC DGMs (DGM_1 = model (3), cut-points pooled; DGM_2 = model (13), not pooled) are the fits'
## posterior medians of the parameters as they are, nothing moved, made into ONE new folder, and each is checked by simulating from
## it (datasets of 7403, the real size): what the simulated people give (prevalences, and Se / Sp of each test at the locked middle
## cut-offs, from their true classes, weighted by their survey weights) against the fit's own posterior medians and 95% intervals.
settings_file <- "/home/enzocerullo/Documents/Work/PhD_work/Autism_BPD_paper/settings_of_the_CLC_MVOP_sim_study_every_cell_on_the_local_HPC.R"
sim_settings <- list2env(list())
source(settings_file, local = sim_settings)
sim_settings <- as.list(sim_settings)
script_dir_use <- sim_settings$script_dir_use
output_dir <- file.path(script_dir_use, "sim_study_CLC_MVOP_with_no_calibration")
if (!dir.exists(output_dir)) dir.create(output_dir)
source(file.path(script_dir_use, "R_fn_simulate_CLC_MVOP_data.R"))
source(file.path(script_dir_use, "CLC_MVOP_sim_helpers.R"))
table_of_the_DGMs <- sim_settings$table_of_the_DGMs[1:2, ]
table_of_the_DGMs$DGM_file <- NA_character_
DGMs <- fn_build_the_DGMs_of_the_sim_study( table_of_the_DGMs = table_of_the_DGMs,
                                            verification_fractions = sim_settings$verification_fractions,
                                            verification_fractions_with_no_top_up = sim_settings$verification_fractions_with_no_top_up,
                                            scale_of_the_APMS_probability = sim_settings$scale_of_the_APMS_probability,
                                            n_copies_of_the_population_for_the_top_up = sim_settings$n_copies_of_the_population_for_the_top_up,
                                            script_dir_use = script_dir_use,
                                            file_of_the_DGMs = file.path(output_dir, "DGMs_of_the_CLC_MVOP_sim_study_with_no_calibration.rds"))
fit_dir <- file.path(script_dir_use, "real_APMS_CLC_MVOP_fits")
common <- DGMs$common
n_datasets <- 200
options(width = 200)
for (name in names(DGMs$by_DGM)) {
        d <- DGMs$by_DGM[[name]]
        fit <- readRDS(file.path(fit_dir, d$fit_file))
        s <- rbind(as.data.frame(fit$summary_main, check.names = FALSE), as.data.frame(fit$summary_transformed, check.names = FALSE), as.data.frame(fit$summary_generated_quantities, check.names = FALSE))
        estimands <- names(d$truth)
        sums <- matrix(NA_real_, nrow = n_datasets, ncol = length(estimands), dimnames = list(NULL, estimands))
        for (r in 1:n_datasets) {
                sim <- simulate_CLC_MVOP_data( seed = 7000000 + r,
                                               n_subjects = common$N,
                                               class_probs_mat = d$class_probs_full,
                                               X_list = common$X_list_full,
                                               beta_list = d$dgm_list$beta_list,
                                               Omega_list = d$dgm_list$Omega_list,
                                               cutpoints_list = d$dgm_list$cutpoints_list,
                                               n_cat_per_test = common$n_cat,
                                               test_condition = common$test_condition,
                                               cutoff_category = rep(2L, common$n_tests),
                                               reference_test_indices = c(1L, 2L),
                                               draw_verified_fn = function(y_complete) matrix(0L, nrow = nrow(y_complete), ncol = 2L))
                w <- common$weight
                cl <- sim$true_class
                A <- cl %in% c(2, 4); B <- cl %in% c(3, 4)
                sums[r, "prev_A_overall"] <- sum(w * A) / sum(w)
                sums[r, "prev_B_overall"] <- sum(w * B) / sum(w)
                for (e in estimands[grepl("^S[ep]_overall_ord", estimands)]) {
                        idx <- as.integer(strsplit(sub("^.*\\[(.*)\\]$", "\\1", e), ",")[[1]])
                        t <- idx[2]; k <- idx[3]
                        has <- if (common$test_condition[t] == 1) A else B
                        positive <- sim$y_complete[, t] > k
                        sums[r, e] <- if (grepl("^Se", e)) sum(w * has * positive) / sum(w * has) else sum(w * (!has) * (!positive)) / sum(w * (!has))
                }
        }
        keep <- colSums(!is.na(sums)) > 0
        out <- data.frame(estimand = estimands[keep], simulated_from_the_DGM = round(100 * colMeans(sums[, keep, drop = FALSE]), 2))
        out$posterior_median <- round(100 * as.numeric(s[match(out$estimand, s$parameter), "50%"]), 2)
        out$posterior_lower <- round(100 * as.numeric(s[match(out$estimand, s$parameter), "2.5%"]), 2)
        out$posterior_upper <- round(100 * as.numeric(s[match(out$estimand, s$parameter), "97.5%"]), 2)
        out$difference <- round(out$simulated_from_the_DGM - out$posterior_median, 2)
        out$inside_the_95_interval <- (out$simulated_from_the_DGM >= out$posterior_lower) & (out$simulated_from_the_DGM <= out$posterior_upper)
        write.csv(out, file.path(output_dir, paste0("check_of_", name, "_with_no_calibration_simulated_against_the_posterior.csv")), row.names = FALSE)
        cat("\n", name, "with no calibration:", sum(out$inside_the_95_interval, na.rm = TRUE), "of", sum(!is.na(out$inside_the_95_interval)), "inside the posterior 95% interval | largest |difference|",
            max(abs(out$difference), na.rm = TRUE), "points | mean |difference|", round(mean(abs(out$difference), na.rm = TRUE), 2), "\n")
        print(out[order(-abs(out$difference)), ][1:8, c("estimand", "simulated_from_the_DGM", "posterior_median", "difference", "inside_the_95_interval")], row.names = FALSE)
}
