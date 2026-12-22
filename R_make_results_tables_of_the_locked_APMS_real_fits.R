#### -------------------------------------------------------------------------------------
#### R_make_results_tables_of_the_locked_APMS_real_fits.R
####
#### Reads the saved real-data fits of the locked prior sets (one .rds per fit, as written by
#### R_run_APMS_CLC_real_data_BayesMVP.R) and writes:
####   1. one row per fit: run time, divergences, min ESS and max Rhat over the prevalences
####      and the Se / Sp of the middle bands,
####   2. one row per fit and quantity: median and 95% interval of the prevalences and of
####      Se / Sp at every middle-band threshold.
####
#### Usage:
####   Rscript R_make_results_tables_of_the_locked_APMS_real_fits.R <folder_of_the_fits> <output_folder>
#### -------------------------------------------------------------------------------------

inputs <- get0("inputs",
               inherits = TRUE,
               ifnotfound = list(folder_of_the_fits = "real_APMS_CLC_MVOP_fits",
                                 output_folder = "paper_tables_of_the_locked_baseline",
                                 script_dir = getwd()))
folder_of_the_fits <- inputs$folder_of_the_fits
output_folder <- inputs$output_folder
if (!dir.exists(output_folder)) {
        dir.create(path = output_folder, showWarnings = FALSE)
}

script_dir_use <- if (is.null(inputs$script_dir)) getwd() else inputs$script_dir
source(file = file.path(script_dir_use, "R_locked_APMS_middle_bands.R"))
source(file = file.path(script_dir_use, "R_min_ESS_over_the_clinical_bands_and_the_prevalences.R"))
locked_bands <- fn_get_locked_APMS_middle_bands()

prevalence_names <- c( "prev_A_overall",
                       "prev_B_overall",
                       "pi_00_overall",
                       "pi_10_overall",
                       "pi_01_overall",
                       "pi_11_overall",
                       "Pr_B_given_A_overall",
                       "Pr_A_given_B_overall",
                       "OR_comorbid_overall")

quantity_stems <- c( "Se_without_the_other_condition_ord",
                     "Se_with_the_other_condition_ord",
                     "Sp_without_the_other_condition_ord",
                     "Sp_with_the_other_condition_ord")

#### -------------------------------------------------------------------------------------
#### Names, test labels and thresholds of the Se / Sp rows of the middle bands
#### -------------------------------------------------------------------------------------
fn_Se_Sp_rows_of_the_middle_bands <- function( locked_bands,
                                               quantity_stems,
                                               n_pops) {
        rows_list <- list()
        for (test_index in seq_len(length.out = length(x = locked_bands$by_index))) {
                for (threshold_index in locked_bands$by_index[[test_index]]) {
                        for (stem in quantity_stems) {
                                rows_list[[length(x = rows_list) + 1L]] <- data.frame( parameter = sprintf(fmt = "%s[%d,%d]", stem, test_index, threshold_index),
                                                                                       quantity = stem,
                                                                                       test = locked_bands$test_labels[test_index],
                                                                                       threshold = threshold_index,
                                                                                       stringsAsFactors = FALSE)
                        }
                        for (stem in c("Se_overall_ord", "Sp_overall_ord")) {
                                rows_list[[length(x = rows_list) + 1L]] <- data.frame( parameter = sprintf(fmt = "%s[%d,%d,%d]", stem, n_pops + 1L, test_index, threshold_index),
                                                                                       quantity = stem,
                                                                                       test = locked_bands$test_labels[test_index],
                                                                                       threshold = threshold_index,
                                                                                       stringsAsFactors = FALSE)
                        }
                }
        }
        return(do.call(what = rbind, args = rows_list))
}

#### -------------------------------------------------------------------------------------
#### One summary table (main, transformed, generated quantities) of a saved fit
#### -------------------------------------------------------------------------------------
fn_all_summaries_of_a_fit <- function(fit) {
        columns_kept <- c("parameter", "2.5%", "50%", "97.5%", "n_eff", "n_eff_tail", "n_eff_sd", "Rhat")
        tables_list <- list()
        for (table_name in c("summary_main", "summary_transformed", "summary_generated_quantities")) {
                table_now <- fit[[table_name]]
                if (is.null(x = table_now)) {
                        next
                }
                table_now <- as.data.frame( x = table_now,
                                            check.names = FALSE,
                                            stringsAsFactors = FALSE)
                for (col_ess in c("n_eff_tail", "n_eff_sd")) {
                        if (!(col_ess %in% names(table_now))) table_now[[col_ess]] <- NA_real_
                }
                tables_list[[length(x = tables_list) + 1L]] <- table_now[, columns_kept, drop = FALSE]
        }
        all_summaries <- do.call(what = rbind, args = tables_list)
        all_summaries$parameter <- gsub(pattern = " ", replacement = "", x = all_summaries$parameter)
        return(all_summaries)
}

paths_of_the_fits <- sort(x = list.files( path = folder_of_the_fits,
                                         pattern = "\\.rds$",
                                         full.names = TRUE))
if (!(length(x = paths_of_the_fits) > 0L)) stop("length(x = paths_of_the_fits) > 0L is not TRUE")

rows_of_the_fits <- list()
rows_of_the_results <- list()
for (path_of_the_fit in paths_of_the_fits) {
        fit <- readRDS(file = path_of_the_fit)
        all_summaries <- fn_all_summaries_of_a_fit(fit = fit)
        Se_Sp_rows <- fn_Se_Sp_rows_of_the_middle_bands( locked_bands = locked_bands,
                                                         quantity_stems = quantity_stems,
                                                         n_pops = as.integer(x = fit$stan_data$n_pops))
        prevalence_rows <- data.frame( parameter = prevalence_names,
                                       quantity = prevalence_names,
                                       test = NA_character_,
                                       threshold = NA_integer_,
                                       stringsAsFactors = FALSE)
        rows_wanted <- rbind(prevalence_rows, Se_Sp_rows)
        results_now <- merge( x = rows_wanted,
                              y = all_summaries,
                              by = "parameter",
                              all.x = TRUE,
                              sort = FALSE)
        results_now$prior_set <- fit$config_name
        results_now$correlations <- fit$corr_mode
        rows_of_the_results[[length(x = rows_of_the_results) + 1L]] <- results_now
        total_divergences <- if (!is.null(x = fit$divergences[["n_divs"]])) {
                as.integer(x = fit$divergences[["n_divs"]])
        } else {
                as.integer(x = sum(fit$divergences$n_div))
        }
        found <- is.finite(x = results_now$n_eff)
        if (is.null(fit$summary_generated_quantities)) {
                stop("Missing summary_generated_quantities in ", path_of_the_fit)
        }
        gq_now <- as.data.frame(fit$summary_generated_quantities, check.names = FALSE)
        clin_rows <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(summary_of_the_fit = gq_now,
                                                                            return_clinical_rows = TRUE)
        clin_df <- gq_now[clin_rows, , drop = FALSE]
        clin_ess <- as.matrix(clin_df[, c("n_eff", "n_eff_tail", "n_eff_sd"), drop = FALSE])
        min_ess_val <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(gq_now)
        worst_idx <- if (is.finite(min_ess_val)) {
                which(clin_ess == min_ess_val, arr.ind = TRUE)[1L, "row"]
        } else {
                NA_integer_
        }
        worst_param <- if (!is.na(worst_idx)) as.character(clin_df$parameter[worst_idx]) else NA_character_
        has_nrhat <- ("n_Rhat" %in% names(clin_df)) && all(is.finite(clin_df$n_Rhat))
        max_rhat_val <- if (has_nrhat) max(clin_df$n_Rhat) else max(clin_df$Rhat)
        rows_of_the_fits[[length(x = rows_of_the_fits) + 1L]] <- data.frame(prior_set = fit$config_name,
                                                                            correlations = fit$corr_mode,
                                                                            total_hours = fit$timing$total_sec / 3600.0,
                                                                            divergences = total_divergences,
                                                                            n_quantities_wanted = nrow(x = results_now),
                                                                            n_quantities_found = sum(found),
                                                                            min_ESS = min_ess_val,
                                                                            parameter_with_min_ESS = worst_param,
                                                                            max_Rhat = max_rhat_val,
                                                                            stringsAsFactors = FALSE)
}
table_of_the_fits <- do.call(what = rbind, args = rows_of_the_fits)
table_of_the_results <- do.call(what = rbind, args = rows_of_the_results)
table_of_the_results <- table_of_the_results[, c("prior_set", "correlations", "quantity", "test",
                                                 "threshold", "50%", "2.5%", "97.5%",
                                                 "n_eff", "n_eff_tail", "n_eff_sd", "Rhat")]

utils::write.csv( x = table_of_the_fits,
                  file = file.path(output_folder, "table_of_the_fits_run_time_divergences_min_ESS_max_Rhat.csv"),
                  row.names = FALSE)
utils::write.csv( x = table_of_the_results,
                  file = file.path(output_folder, "table_of_prevalences_and_Se_Sp_in_the_middle_bands_median_and_95_interval.csv"),
                  row.names = FALSE)
print(x = table_of_the_fits, row.names = FALSE)
