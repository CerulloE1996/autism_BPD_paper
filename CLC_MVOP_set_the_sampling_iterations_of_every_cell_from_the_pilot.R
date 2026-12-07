##
## ---- Set the sampling iterations of every cell from the pilot (MetaOrdDTA's set_the_sampling_iterations_of_every_cell_from_the_pilot.R,
##      adapted to the CLC-MVOP) --------------------------------------------------------------------------------------------------------
##
## (reads the gate_of_every_fit_*.csv of each pilot cell; the min ESS of the estimands per transition of its fits that neither exceed 1%
##  divergent nor had a stuck chain, r = min_ESS / n_transitions, and its 5th percentile q05 = quantile(r, 0.05) give the transitions
##  that put about 95% of the fits over the cell's ESS threshold: N_ITER_FOR_4_CHAINS = threshold / q05 / 4, rounded up to 50)
##
## ---- Controls ----------------------------------------------------------------------------------------------------------------------
##
folder_of_the_pilot <- "/home/enzocerullo/Documents/Work/PhD_work/Autism_BPD_paper/sim_study_CLC_MVOP"
files_of_the_gate_tables <- file.path(folder_of_the_pilot, c("gate_of_every_fit_CLC_MVOP_DGM_1_M1_N500_iter2500_AD0.80.csv",
                                                             "gate_of_every_fit_CLC_MVOP_DGM_1_M1_N3000_iter2500_AD0.80.csv"))
settings_file_after_the_pilot <- file.path(folder_of_the_pilot, "settings_of_every_cell_of_the_CLC_MVOP_sim_after_the_pilot.csv")
n_chains <- 4
n_seeds <- 20
##
## ---- One row per cell --------------------------------------------------------------------------------------------------------------
##
fn_iterations_of_one_cell <- function(file_of_the_gate_table_of_the_cell) {

      gate <- read.csv(file_of_the_gate_table_of_the_cell)
      gate <- gate[!is.na(gate$min_ESS), ]
      cell <- sub("gate_of_every_fit_", "", sub("[.]csv$", "", basename(file_of_the_gate_table_of_the_cell)))
      ## (a fit over 1% divergent fails the divergence gate whatever its length, and a fit whose min ESS is under a tenth
      ##  of the cell's median had a stuck chain; neither is a question of length, so both are left out of the ESS rate)
      failed <- gate$percent_divergent > 1 | gate$min_ESS < 0.1 * median(gate$min_ESS)
      r <- (gate$min_ESS / gate$n_transitions)[!failed]
      q05 <- unname(quantile(r, 0.05))
      threshold <- gate$min_ESS_threshold[1]
      n_iter_new <- 50 * ceiling(threshold / q05 / n_chains / 50)
      data.frame(cell = cell,
                 N = as.integer(sub(".*_N([0-9]+)_iter.*", "\\1", cell)),
                 fits = nrow(gate),
                 threshold = threshold,
                 min_ESS_median = round(median(gate$min_ESS)),
                 n_iter_new = n_iter_new,
                 failed_fits = sum(failed),
                 fits_over_1pct_divergent = sum(gate$percent_divergent > 1),
                 divergent_pct_max = round(max(gate$percent_divergent), 3),
                 median_seconds_a_fit = round(median(gate$seconds)))

}
##
iterations_of_every_cell <- do.call(rbind, lapply(files_of_the_gate_tables, fn_iterations_of_one_cell))
## (only cells with all their fits)
iterations_of_every_cell <- iterations_of_every_cell[iterations_of_every_cell$fits >= n_seeds, ]
options(width = 250)
print(iterations_of_every_cell, row.names = FALSE)
write.csv(iterations_of_every_cell, settings_file_after_the_pilot, row.names = FALSE)
cat("\ncells in the settings table:", nrow(iterations_of_every_cell), "\nwritten:", settings_file_after_the_pilot, "\n")
