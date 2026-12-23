## The LKJ pilot table. Use the saved clinical estimates and diagnostics of each retained dataset.
##
## ---- The study folders and the order of the rows -----------------------------------------------------------------------------------
##
LKJ_pilot_script_dir <- inputs$script_dir
LKJ_pilot_out_dir <- inputs$output_dir
LKJ_folders <- inputs$study_folders
LKJ_pooled <- c("LKJ2_2_B23_one_draw", "LKJ3_3_B23_one_draw", "LKJ4_4_B23_one_draw",
                "LKJ2_2_B23_bounds_one_draw", "LKJ3_3_B23_bounds_one_draw", "LKJ4_4_B23_bounds_one_draw",
                "LKJ2_2_B23_medians", "LKJ3_3_B23_medians")
LKJ_separate <- c(2L, 3L, 4L, 6L)
LKJ_pilot_rows <- data.frame(
        cell = c(paste0("DGM_2_", LKJ_pooled, "_N7500_V10_CLC_poolCorr_poolCut_", LKJ_pooled, "_clin"),
                 paste0("sepOmega_LKJ", LKJ_separate[1:3], "_one_draw_N7500_V10_CLC_sepCorr_poolCut_LKJ",
                        LKJ_separate[1:3], "_clin"),
                 "DGM_2_N7500_V10_CLC_sepCorr_poolCut_clin"),
        pooling = rep(c("Pooled", "Separate"), c(length(LKJ_pooled), length(LKJ_separate))),
        label = c(rep("Free, one draw", 3), rep("Bounded, one draw", 3), rep("Free, medians", 2),
                  rep("Free, own draw", length(LKJ_separate))),
        eta = c(2, 3, 4, 2, 3, 4, 2, 3, LKJ_separate),
        stringsAsFactors = FALSE)
##
## ---- Read each setting separately, using the same selection as the main tables ------------------------------------------------------
##
fn_summary_of_one_setting <- function(inputs) {

        source(file.path(inputs$CLC_SIM_SCRIPT_DIR, "R_table_the_CLC_MVOP_sim_results_for_the_paper.R"), local = TRUE)
        return(summary_df)

}
LKJ_pilot_summaries <- vector("list", nrow(LKJ_pilot_rows))
for (LKJ_pilot_index in seq_len(nrow(LKJ_pilot_rows))) {

        LKJ_pilot_cell <- LKJ_pilot_rows$cell[LKJ_pilot_index]
        inputs_of_the_setting <- list(CLC_SIM_SCRIPT_DIR = LKJ_pilot_script_dir,
                                      CLC_SIM_OUTPUT_DIR = LKJ_folders[[LKJ_pilot_cell]],
                                      CLC_SIM_TABLE_OUT_DIR = LKJ_pilot_out_dir,
                                      CLC_SIM_CELL = LKJ_pilot_cell,
                                      CLC_SIM_INCLUDE_PILOTS = "1",
                                      CLC_SIM_ALLOWED_NS = "7500",
                                      CLC_SIM_MAKE_FIGURES = "0")
        LKJ_pilot_summaries[[LKJ_pilot_index]] <- fn_summary_of_one_setting(inputs = inputs_of_the_setting)

}
LKJ_pilot_all <- do.call(rbind, LKJ_pilot_summaries)
LKJ_pilot_table <- data.frame(cell = LKJ_pilot_rows$cell, pooling = LKJ_pilot_rows$pooling,
                              label = LKJ_pilot_rows$label, eta = LKJ_pilot_rows$eta,
                              n_kept = LKJ_pilot_all$n_kept,
                              RMSE_Se = LKJ_pilot_all$Se_RMSE, RMSE_Sp = LKJ_pilot_all$Sp_RMSE,
                              RMSE_prev = LKJ_pilot_all$prev_RMSE, RMSE_PrA = LKJ_pilot_all$PrA_RMSE,
                              cov_Se = LKJ_pilot_all$Se_cov, cov_Sp = LKJ_pilot_all$Sp_cov,
                              cov_prev = LKJ_pilot_all$prev_cov, cov_PrA = LKJ_pilot_all$PrA_cov,
                              stringsAsFactors = FALSE)
LKJ_pilot_table$RMSE_overall <- (LKJ_pilot_table$RMSE_Se + LKJ_pilot_table$RMSE_Sp + LKJ_pilot_table$RMSE_prev) / 3
LKJ_pilot_table$cov_overall <- (LKJ_pilot_table$cov_Se + LKJ_pilot_table$cov_Sp + LKJ_pilot_table$cov_prev) / 3
utils::write.csv(LKJ_pilot_table, file.path(LKJ_pilot_out_dir, "table_of_the_LKJ_pilots_of_the_sim.csv"), row.names = FALSE)
##
## Lowest RMSE and coverage closest to 95% within each group of rows of panel A.
LKJ_pilot_RMSE_cols <- c("RMSE_Se", "RMSE_Sp", "RMSE_prev", "RMSE_PrA", "RMSE_overall")
LKJ_pilot_cov_cols <- c("cov_Se", "cov_Sp", "cov_prev", "cov_PrA", "cov_overall")
LKJ_pilot_cells <- matrix("", nrow = nrow(LKJ_pilot_table), ncol = 10)
for (LKJ_pilot_col in 1:5) {
        LKJ_pilot_x <- round(LKJ_pilot_table[[LKJ_pilot_RMSE_cols[LKJ_pilot_col]]], 2)
        LKJ_pilot_best <- LKJ_pilot_table$pooling == "Pooled" &
                          ave(LKJ_pilot_x, LKJ_pilot_table$label, FUN = min) == LKJ_pilot_x
        LKJ_pilot_text <- formatC(LKJ_pilot_x, format = "f", digits = 2)
        LKJ_pilot_cells[, LKJ_pilot_col] <- ifelse(LKJ_pilot_best, paste0("\\textbf{", LKJ_pilot_text, "}"), LKJ_pilot_text)
        LKJ_pilot_digits <- if (LKJ_pilot_cov_cols[LKJ_pilot_col] == "cov_PrA") 0 else 1
        LKJ_pilot_x <- round(LKJ_pilot_table[[LKJ_pilot_cov_cols[LKJ_pilot_col]]], LKJ_pilot_digits)
        LKJ_pilot_difference <- abs(LKJ_pilot_x - 95)
        LKJ_pilot_best <- LKJ_pilot_table$pooling == "Pooled" &
                          ave(LKJ_pilot_difference, LKJ_pilot_table$label, FUN = min) == LKJ_pilot_difference
        LKJ_pilot_text <- formatC(LKJ_pilot_x, format = "f", digits = LKJ_pilot_digits)
        LKJ_pilot_cells[, 5 + LKJ_pilot_col] <- ifelse(LKJ_pilot_best, paste0("\\textbf{", LKJ_pilot_text, "}"), LKJ_pilot_text)
}
LKJ_pilot_latex <- character(0)
LKJ_pilot_labels <- LKJ_pilot_table$label
LKJ_pilot_labels[LKJ_pilot_table$pooling == "Separate"] <-
        c("Chain $7$, draw $502$", "Chain $16$, draw $1548$", "Chain $3$, draw $1086$", "Chain $5$, draw $1540$")
LKJ_panels <- c(Pooled = "Panel A: \\texttt{CLC-MVOP-pCor-pCut} (partially pooled correlations)",
                Separate = "Panel B: \\texttt{CLC-MVOP-sCor-pCut} (separate correlations)")
for (LKJ_pilot_index in seq_len(nrow(LKJ_pilot_table))) {

        i <- LKJ_pilot_index
        if (i > 1L && LKJ_pilot_table$label[i] != LKJ_pilot_table$label[i - 1L]) {

                LKJ_pilot_latex <- c(LKJ_pilot_latex, "\\hline", "%%%%")

        }
        if (i == 1L || LKJ_pilot_table$pooling[i] != LKJ_pilot_table$pooling[i - 1L]) {

                LKJ_panel <- LKJ_panels[[LKJ_pilot_table$pooling[i]]]
                LKJ_pilot_latex <- c(LKJ_pilot_latex, paste0("\\multicolumn{13}{l}{\\textbf{", LKJ_panel,
                                                            "}} \\\\"), "\\hline", "%%%%")

        }
        LKJ_pilot_latex <- c(LKJ_pilot_latex,
                             paste0(LKJ_pilot_labels[i], " & (", LKJ_pilot_table$eta[i], ") & ",
                                    LKJ_pilot_table$n_kept[i], " & ",
                                    paste(LKJ_pilot_cells[i, 1:5], collapse = " & "), " &"),
                             paste0("  ", paste(LKJ_pilot_cells[i, 6:10], collapse = " & "), " \\\\"),
                             "%%%%")

}
## (marginal prior of each correlation under LKJ(eta) with K = 4 tests: 2 Beta(eta - 1 + K / 2, eta - 1 + K / 2) - 1)
LKJ_pilot_K <- 4
LKJ_pilot_upper_4 <- formatC(2 * stats::qbeta(0.975, 4 - 1 + LKJ_pilot_K / 2, 4 - 1 + LKJ_pilot_K / 2) - 1, format = "f", digits = 2)
LKJ_pilot_upper_6 <- formatC(2 * stats::qbeta(0.975, 6 - 1 + LKJ_pilot_K / 2, 6 - 1 + LKJ_pilot_K / 2) - 1, format = "f", digits = 2)
LKJ_pilot_note <- c("$N = 7500$, $N_{v} \\approx 10\\%$, clinical priors.",
                    "%%",
                    "$N_{sim}$: number of retained fits.",
                    "%%",
                    "In panel A, we placed $\\text{LKJ}(\\eta)$ priors on the global and departure matrices",
                    "and $\\text{Beta}(2, 3)$ priors on the pooling weights $\\lambda^{[d]}$.",
                    "%%",
                    "Free: unrestricted correlations; Bounded: correlations restricted to the clinical",
                    "bounds (appendix table \\ref{table_gap_priors}).",
                    "%%",
                    "In panel B, we placed an $\\text{LKJ}(\\eta)$ prior on each class-specific",
                    "correlation matrix.",
                    "%%",
                    "For each $\\eta$, we generated data from the indicated",
                    "posterior draw from the corresponding fit to the APMS data and used the same",
                    "prior to analyse the simulated data.",
                    "%%",
                    "The LKJ$(6)$ row uses DGM $\\#2$.",
                    "%%",
                    "Within both panels, the true parameter values differ between rows.",
                    "%%",
                    "$\\Pr(\\text{ASD})$: prevalence of ASD.",
                    "%%",
                    "Within each group of rows of panel A, the lowest RMSE (percentage points) and the coverage closest to $95\\%$ are in bold.",
                    "%%",
                    paste0("With four tests, LKJ$(\\eta)$ gives each correlation the marginal prior ",
                           "$2\\,\\text{Beta}(\\eta + 1, \\eta + 1) - 1$:"),
                    paste0("$95\\%$ interval $(-", LKJ_pilot_upper_4, ", ", LKJ_pilot_upper_4, ")$ for LKJ$(4)$ and $(-",
                           LKJ_pilot_upper_6, ", ", LKJ_pilot_upper_6, ")$ for LKJ$(6)$."))
LKJ_pilot_out_file <- file.path(LKJ_pilot_out_dir, "table_of_the_LKJ_pilots_of_the_sim_in_LaTeX.txt")
writeLines(c("%% Rows of table_LKJ_pilots_of_the_sim, written by R_table_the_LKJ_pilot_simulations_of_the_correlation_priors.R",
             LKJ_pilot_latex, "%% Note", paste0("    ", LKJ_pilot_note)), LKJ_pilot_out_file)
print(LKJ_pilot_table, digits = 3, row.names = FALSE)
cat("Written:", LKJ_pilot_out_file, "\n")
