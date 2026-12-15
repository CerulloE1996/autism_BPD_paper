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

## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( APMS_SCRIPT_DIR = NULL)
}

cli_args <- character(0)
if (!(length(x = cli_args) == 2L)) stop("length(x = cli_args) == 2L is not TRUE")
folder_of_the_fits <- cli_args[1L]
output_folder <- cli_args[2L]
dir.create( path = output_folder,
            recursive = TRUE,
            showWarnings = FALSE)

script_dir_use <- (if (exists("inputs") && !is.null(inputs[["APMS_SCRIPT_DIR"]])) inputs[["APMS_SCRIPT_DIR"]] else (getwd()))
source(file = file.path(script_dir_use, "R_locked_APMS_middle_bands.R"))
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
        columns_kept <- c("parameter", "2.5%", "50%", "97.5%", "n_eff", "Rhat")
        tables_list <- list()
        for (table_name in c("summary_main", "summary_transformed", "summary_generated_quantities")) {
                table_now <- fit[[table_name]]
                if (is.null(x = table_now)) {
                        next
                }
                table_now <- as.data.frame( x = table_now,
                                            check.names = FALSE,
                                            stringsAsFactors = FALSE)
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
        rows_of_the_fits[[length(x = rows_of_the_fits) + 1L]] <- data.frame( prior_set = fit$config_name,
                                                                           correlations = fit$corr_mode,
                                                                           total_hours = fit$timing$total_sec / 3600.0,
                                                                           divergences = total_divergences,
                                                                           n_quantities_wanted = nrow(x = results_now),
                                                                           n_quantities_found = sum(found),
                                                                           min_ESS = min(results_now$n_eff[found]),
                                                                           parameter_with_min_ESS = results_now$parameter[found][which.min(x = results_now$n_eff[found])],
                                                                           max_Rhat = max(results_now$Rhat[found]),
                                                                           stringsAsFactors = FALSE)
}
table_of_the_fits <- do.call(what = rbind, args = rows_of_the_fits)
table_of_the_results <- do.call(what = rbind, args = rows_of_the_results)
table_of_the_results <- table_of_the_results[, c("prior_set", "correlations", "quantity", "test", "threshold", "50%", "2.5%", "97.5%", "n_eff", "Rhat")]

utils::write.csv( x = table_of_the_fits,
                  file = file.path(output_folder, "table_of_the_fits_run_time_divergences_min_ESS_max_Rhat.csv"),
                  row.names = FALSE)
utils::write.csv( x = table_of_the_results,
                  file = file.path(output_folder, "table_of_prevalences_and_Se_Sp_in_the_middle_bands_median_and_95_interval.csv"),
                  row.names = FALSE)
print(x = table_of_the_fits, row.names = FALSE)
