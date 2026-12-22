## Compute per-cell sampling iterations from pilot gate tables using the 5th percentile
## of retained min-ESS per transition across bulk, tail, and SD ESS.
##
## ---- Controls ----------------------------------------------------------------------------------------------------------------------
##
inputs <- list(
      folder_of_the_pilot = "sim_study_CLC_MVOP",
      files_of_the_gate_tables = file.path("sim_study_CLC_MVOP",
                                           c("gate_of_every_fit_CLC_MVOP_DGM_1_M1_N500_iter2500_AD0.80.csv",
                                             "gate_of_every_fit_CLC_MVOP_DGM_1_M1_N3000_iter2500_AD0.80.csv")),
      settings_file_after_the_pilot = file.path("sim_study_CLC_MVOP",
                                                "settings_of_every_cell_of_the_CLC_MVOP_sim_after_the_pilot.csv"),
      n_chains = 4,
      n_seeds = 20
)
folder_of_the_pilot <- inputs$folder_of_the_pilot
files_of_the_gate_tables <- inputs$files_of_the_gate_tables
settings_file_after_the_pilot <- inputs$settings_file_after_the_pilot
n_chains <- inputs$n_chains
n_seeds <- inputs$n_seeds
##
## ---- One row per cell --------------------------------------------------------------------------------------------------------------
##
fn_iterations_of_one_cell <- function(file_of_the_gate_table_of_the_cell) {

      gate <- read.csv(file_of_the_gate_table_of_the_cell)
      ESS_fields <- c("min_ESS_bulk", "min_ESS_tail", "min_ESS_sd")
      if (!all(ESS_fields %in% names(gate))) stop("Pilot fits need the three ESS measures")
      gate$min_ESS <- pmin(gate$min_ESS_bulk, gate$min_ESS_tail, gate$min_ESS_sd)
      gate <- gate[!is.na(gate$min_ESS), ]
      cell <- sub("gate_of_every_fit_", "", sub("[.]csv$", "", basename(file_of_the_gate_table_of_the_cell)))
      stopifnot(all(c("kept", "min_ESS_threshold", "max_Rhat", "percent_divergent", "n_transitions") %in%
                    names(gate)))
      retained <- gate$kept %in% TRUE & is.finite(gate$min_ESS) & is.finite(gate$min_ESS_threshold) &
                  gate$min_ESS > gate$min_ESS_threshold & is.finite(gate$max_Rhat) & gate$max_Rhat <= 1.05 &
                  is.finite(gate$percent_divergent) & gate$percent_divergent <= 1 &
                  is.finite(gate$n_transitions) & gate$n_transitions > 0
      if (!any(retained)) stop(paste("No retained pilot fits for", cell))
      threshold <- unique(gate$min_ESS_threshold[retained])
      stopifnot(length(threshold) == 1L)
      min_ESS_median <- median(gate$min_ESS[retained])
      failed <- !retained | gate$min_ESS < 0.1 * min_ESS_median
      r <- (gate$min_ESS / gate$n_transitions)[!failed]
      q05 <- unname(quantile(r, 0.05))
      n_iter_new <- 50 * ceiling(threshold / q05 / n_chains / 50)
      seconds <- if ("elapsed_sec" %in% names(gate)) gate$elapsed_sec else gate$seconds
      N <- as.integer(sub("^.*_N([0-9]+)_.*$", "\\1", cell))
      stopifnot(is.finite(N))
      data.frame(cell = cell,
                 N = N,
                 fits = nrow(gate),
                 threshold = threshold,
                 min_ESS_median = round(min_ESS_median),
                 n_iter_new = n_iter_new,
                 failed_fits = sum(failed),
                 fits_over_1pct_divergent = sum(gate$percent_divergent > 1),
                 divergent_pct_max = round(max(gate$percent_divergent), 3),
                 median_seconds_a_fit = if (any(is.finite(seconds))) round(median(seconds, na.rm = TRUE)) else NA_real_)

}
##
iterations_of_every_cell <- do.call(rbind, lapply(files_of_the_gate_tables, fn_iterations_of_one_cell))
iterations_of_every_cell <- iterations_of_every_cell[iterations_of_every_cell$fits >= n_seeds, ]
options(width = 250)
print(iterations_of_every_cell, row.names = FALSE)
write.csv(iterations_of_every_cell, settings_file_after_the_pilot, row.names = FALSE)
cat("\ncells in the settings table:", nrow(iterations_of_every_cell), "\nwritten:", settings_file_after_the_pilot, "\n")
