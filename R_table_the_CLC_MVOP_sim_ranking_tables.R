## Three RMSE groups, with separate symbols for RMSE and mean absolute bias, overall and by outcome.
##
## Reads:
##   RMSE_and_bias_of_every_cell_and_model_for_the_paper_tables.rds
##   (or inputs$CLC_SIM_RDS_PATH)
##   simulation_results_by_test.csv (refreshed when the retained replicates are available)
##   value_MCSE_star_and_crosses_of_every_cell_for_the_paper_tables.csv
##   (or inputs$CLC_SIM_STAR_CSV_PATH)
## Writes:
##   table_of_the_difference_from_the_best_model_for_the_paper_in_LaTeX.txt
##   table_of_the_sim_rankings_for_the_paper_in_LaTeX.txt
##   table_of_the_sim_rankings_by_test_and_prevalence_for_the_appendix_in_LaTeX.txt
##   (in inputs$CLC_SIM_RANKING_OUT_DIR, if given)
##
## Run:
##   Rscript R_table_the_CLC_MVOP_sim_ranking_tables.R

## ---- Inputs (named R list):
if (!exists("inputs")) inputs <- list()
script_dir_use <- if (is.null(inputs$CLC_SIM_SCRIPT_DIR)) getwd() else inputs$CLC_SIM_SCRIPT_DIR
out_dir <- if (is.null(inputs$CLC_SIM_RANKING_OUT_DIR)) script_dir_use else inputs$CLC_SIM_RANKING_OUT_DIR
sim_data_dir <- file.path(script_dir_use, "sim_study_CLC_MVOP_LKJ3_3_final")
rds_path <- if (is.null(inputs$CLC_SIM_RDS_PATH)) {
  file.path(sim_data_dir, "RMSE_and_bias_of_every_cell_and_model_for_the_paper_tables.rds")
} else {
  inputs$CLC_SIM_RDS_PATH
}
star_csv_path <- if (is.null(inputs$CLC_SIM_STAR_CSV_PATH)) {
  file.path(sim_data_dir, "value_MCSE_star_and_crosses_of_every_cell_for_the_paper_tables.csv")
} else {
  inputs$CLC_SIM_STAR_CSV_PATH
}
out_tex_path <- file.path(out_dir, "table_of_the_sim_rankings_for_the_paper_in_LaTeX.txt")

d <- readRDS(rds_path)
main_models <- c(
  "CLC_sepCorr_poolCut",
  "CLC_poolCorr_poolCut",
  "CLC_poolCorr_sepCut",
  "CLC_sepCorr_sepCut",
  "2LCcorr",
  "2LCCI"
)


source(file.path(script_dir_use, "R_locked_APMS_middle_bands.R"))
tests <- fn_get_locked_APMS_middle_bands()
bands <- tests$by_index
prev_names <- c("prev_A_overall", "prev_B_overall", "pi_11_overall",
                "Pr_A_given_B_overall", "Pr_B_given_A_overall")
band_suffixes <- character(0)
for (t_idx in seq_along(bands)) {
  band_suffixes <- c(band_suffixes, sprintf(",%d,%d]", t_idx, bands[[t_idx]]))
}

sc <- read.csv(star_csv_path)

table_specs <- list(
  list(
    dgms = c("DGM_1", "DGM_2"),
    dgm_titles = c(
      DGM_1 = "DGM $\\#1$: CLC-MVOP, pooled correlations, pooled cutpoints",
      DGM_2 = "DGM $\\#2$: CLC-MVOP, separate correlations, pooled cutpoints"
    ),
    label = "table_sim_ranking_DGMs_1_2",
    caption = "Simulation study: overall mean RMSE and mean absolute bias, DGMs $\\#1$ and $\\#2$."
  ),
  list(
    dgms = c("DGM_3", "DGM_4"),
    dgm_titles = c(
      DGM_3 = "DGM $\\#3$: CLC-MVOP, pooled correlations, separate cutpoints",
      DGM_4 = "DGM $\\#4$: CLC-MVOP, separate correlations, separate cutpoints"
    ),
    label = "table_sim_ranking_DGMs_3_4",
    caption = "Simulation study: overall mean RMSE and mean absolute bias, DGMs $\\#3$ and $\\#4$."
  ),
  list(
    dgms = c("DGM_5", "DGM_6"),
    dgm_titles = c(DGM_5 = "DGM $\\#5$: \\texttt{2LC-MVOP-CD}, correlated tests (independent conditions)",
                   DGM_6 = "DGM $\\#6$: \\texttt{2LC-MVOP-CI}, conditionally independent tests (independent conditions)"),
    label = "table_sim_ranking_DGMs_5_6",
    caption = "Simulation study: overall mean RMSE and mean absolute bias, DGMs $\\#5$ and $\\#6$."
  )
)

##
## ---- the rows of the paper's table of the difference between each model and the best model
##
## For RMSE and bias separately, subtract the lowest value in each scenario before rounding.
## Each DGM row gives the mean of these differences over its 8 scenarios (N x V x prior set).
## The two largest differences need not be from the same scenario.
paper_table_values <- sc
paper_table_values$scenario <- paste(paper_table_values$measure, paper_table_values$DGM,
                                     paper_table_values$N, paper_table_values$V, paper_table_values$prior)
paper_table_values$difference <- paper_table_values$value -
  ave(paper_table_values$value, paper_table_values$scenario, FUN = min)
short_model_label <- c("\\texttt{sCor-pCut}", "\\texttt{pCor-pCut}", "\\texttt{pCor-sCut}",
                       "\\texttt{sCor-sCut}", "\\texttt{2LC-MVOP}", "\\texttt{2LC-MVOP-CI}")
names(short_model_label) <- main_models
CLC_models_in_the_column_order_of_the_paper_tables <- c("CLC_sepCorr_poolCut", "CLC_poolCorr_poolCut",
                                                        "CLC_poolCorr_sepCut", "CLC_sepCorr_sepCut")
models_in_the_column_order_of_the_difference_table <- c(CLC_models_in_the_column_order_of_the_paper_tables,
                                                        "2LCcorr", "2LCCI")
DGM_model <- c(DGM_1 = "CLC-MVOP-pCor-pCut", DGM_2 = "CLC-MVOP-sCor-pCut",
               DGM_3 = "CLC-MVOP-pCor-sCut", DGM_4 = "CLC-MVOP-sCor-sCut",
               DGM_5 = "2LC-MVOP-CD", DGM_6 = "2LC-MVOP-CI")
title_of_each_panel_of_the_difference_table <- c(overall = "Panel A: RMSE/bias differences, all estimands",
                                                 Se = "Panel B: RMSE/bias differences, sensitivities",
                                                 Sp = "Panel C: RMSE/bias differences, specificities",
                                                 prev = "Panel D: RMSE/bias differences, five prevalences")
difference_rows <- c()
for (measure in names(title_of_each_panel_of_the_difference_table)) {
  RMSE <- paper_table_values[paper_table_values$measure == measure, ]
  bias <- paper_table_values[paper_table_values$measure == paste0(measure, "_abs_bias"), ]
  by_setting <- c("DGM", "N", "V", "prior", "model")
  stopifnot(!anyDuplicated(RMSE[by_setting]), !anyDuplicated(bias[by_setting]))
  paired <- merge(RMSE[c(by_setting, "difference")], bias[c(by_setting, "difference")],
                  by = by_setting, all = TRUE, suffixes = c("_RMSE", "_bias"))
  stopifnot(!anyNA(paired), setequal(paired$model, main_models))
  difference_rows <- c(difference_rows,
                       paste0("\\multicolumn{7}{l}{\\textit{", title_of_each_panel_of_the_difference_table[[measure]], "}} \\\\"),
                       "%%%%", "\\hline", "%%%%")
  for (dgm in paste0("DGM_", 1:6)) {
    cells <- c()
    for (model in models_in_the_column_order_of_the_difference_table) {
      g <- paired[paired$DGM == dgm & paired$model == model, ]
      stopifnot(nrow(g) == 8L)
      cells <- c(cells, sprintf("$%.2f/%.2f$", mean(g$difference_RMSE), mean(g$difference_bias)))
    }
    difference_rows <- c(difference_rows, paste0("DGM $\\#", sub("DGM_", "", dgm), "$ (\\texttt{",
                                                 DGM_model[[dgm]], "}) & ", paste(cells, collapse = " & "), " \\\\"))
    if (dgm == "DGM_4") difference_rows <- c(difference_rows, "%%%%", "\\hline", "%%%%")
  }
  largest <- c()
  for (model in models_in_the_column_order_of_the_difference_table) {
    g <- paired[paired$model == model, ]
    largest <- c(largest, sprintf("$%.2f/%.2f$", max(g$difference_RMSE), max(g$difference_bias)))
  }
  difference_rows <- c(difference_rows, "%%%%", "\\hline", "%%%%",
                       paste0("Largest difference, any scenario & ", paste(largest, collapse = " & "), " \\\\"),
                       "%%%%", "\\hline", "\\hline", "%%%%")
}
difference_tex_path <- file.path(out_dir, "table_of_the_difference_from_the_best_model_for_the_paper_in_LaTeX.txt")
writeLines(difference_rows, con = difference_tex_path, useBytes = TRUE)
message(sprintf("Wrote the RMSE/bias differences for all four panels to %s", difference_tex_path))
##
## ---- the rows of the paper's 8 tables of the sim's RMSE and mean absolute bias (overall, Se, Sp and the
##      prevalences), from value_MCSE_star_and_crosses_of_every_cell_for_the_paper_tables.csv:
##      each cell is the value, its marks (the star and the crosses) and the MCSE in brackets;
##      rows N = 500 then 7500, V = 10% then 50%, weak then clinical; columns in the order of main_models
DGM_titles_of_the_paper_tables <- c(DGM_1 = "DGM $\\#1$: CLC-MVOP, correlations pooled, cutpoints pooled",
                                    DGM_2 = "DGM $\\#2$: CLC-MVOP, correlations separate, cutpoints pooled",
                                    DGM_3 = "DGM $\\#3$: CLC-MVOP, correlations pooled, cutpoints separate",
                                    DGM_4 = "DGM $\\#4$: CLC-MVOP, correlations separate, cutpoints separate",
                                    DGM_5 = "DGM $\\#5$: \\texttt{2LC-MVOP-CD}, correlated tests",
                                    DGM_6 = "DGM $\\#6$: \\texttt{2LC-MVOP-CI}, conditionally independent tests")
measures_of_the_paper_tables <- c(overall = "overall mean RMSE",
                                  overall_abs_bias = "overall mean absolute bias",
                                  Se = "mean RMSE of sensitivities",
                                  Sp = "mean RMSE of specificities",
                                  prev = "mean RMSE of prevalences",
                                  Se_abs_bias = "mean absolute bias of sensitivities",
                                  Sp_abs_bias = "mean absolute bias of specificities",
                                  prev_abs_bias = "mean absolute bias of prevalences")
RMSE_and_bias_tex <- c()
for (measure in names(measures_of_the_paper_tables)) {
  if (length(RMSE_and_bias_tex) > 0) RMSE_and_bias_tex <- c(RMSE_and_bias_tex, "", "")
  RMSE_and_bias_tex <- c(RMSE_and_bias_tex,
                         paste0("%%%% Simulation study: ", measures_of_the_paper_tables[[measure]]))
  for (dgm in names(DGM_titles_of_the_paper_tables)) {
    RMSE_and_bias_tex <- c(RMSE_and_bias_tex, "%%%%", "\\hline", "%%%%",
                           paste0("\\multicolumn{9}{l}{", DGM_titles_of_the_paper_tables[[dgm]], "} \\\\"))
    for (nn in c(500, 7500)) {
      for (vv in c("V10", "V50")) {
        for (pr in c("weak", "clin")) {
          cells <- c()
          for (model in main_models) {
            r <- paper_table_values[(paper_table_values$measure == measure) & (paper_table_values$DGM == dgm) &
                                      (paper_table_values$N == nn) & (paper_table_values$V == vv) &
                                      (paper_table_values$prior == pr) & (paper_table_values$model == model), ]
            marks <- paste0(if (r$star) "*" else "", paste(rep("\\dagger", r$crosses), collapse = ""))
            cells <- c(cells, paste0(sprintf("%.2f", r$value),
                                     if (marks != "") paste0("$^{", marks, "}$") else "",
                                     " (", sprintf("%.2f", r$MCSE), ")"))
          }
          RMSE_and_bias_tex <- c(RMSE_and_bias_tex,
                                 paste0(nn, " & ", sub("^V", "", vv), "\\% & ",
                                        if (pr == "clin") "clinical" else "weak", " & ",
                                        paste(cells, collapse = " & "), " \\\\"))
        }
      }
    }
  }
}
RMSE_and_bias_tex_path <- file.path(out_dir, "table_of_the_RMSE_and_bias_of_the_sim_for_the_paper_in_LaTeX.txt")
writeLines(RMSE_and_bias_tex, con = RMSE_and_bias_tex_path, useBytes = TRUE)
message(sprintf("Wrote the rows of the 8 RMSE and bias tables to %s", RMSE_and_bias_tex_path))
##
## ---- the rows of the paper's 2 tables of DGM 1 against the models that take the reference tests as binary:
##      CLC-MVOP-BinRef (BRdep, imperfect references) and the 2 perfect-reference models (GSdep, GSCI). Each table is
##      on the estimands its first binary-reference model shares with the other models (its middle-band Se and Sp and
##      the 5 prevalences). Each model's values are from its metrics file (the file of the RDS above); the MCSE of each
##      mean RMSE is the jackknife over its kept fits (each seed once), and the MCSE of the mean absolute bias is
##      the mean of its estimands' MCSEs, as in the CSV above. The kept fits are not on GitHub, so the values go to a
##      CSV first (only where the kept fits are) and the rows are made from that CSV
## (the kept fits are read only in the folder which holds every metrics file behind the RDS; anywhere else the CSV is used as it is)
sim_folder_of_the_kept_fits <- sim_data_dir
the_kept_fits_are_here <- all(file.exists(file.path(sim_folder_of_the_kept_fits, basename(d$file)))) &&
                          length(list.files(sim_folder_of_the_kept_fits,
                                            pattern = "^seed_[0-9]+_.*_results_list[.]RDS$")) > 0L
comparison_csv_path <- file.path(sim_data_dir,
                                 "value_and_MCSE_of_the_DGM_1_comparisons_with_binary_references_for_the_paper_tables.csv")
models_of_each_comparison <- list(BRdep = c(main_models[1:4], "BRdep", "2LCcorr", "2LCCI"),
                                  GSdep = c(main_models[1:4], "BRdep", "2LCcorr", "2LCCI", "GSdep", "GSCI"))
if (the_kept_fits_are_here && is.null(inputs$CLC_SIM_RANKING_OUT_DIR)) {
  comparison_rows <- list()
  for (special in names(models_of_each_comparison)) {
    for (nn in c(500, 7500)) {
      for (vv in c("V10", "V50")) {
        for (pr in c("weak", "clin")) {
          sub_d <- d[(d$DGM == "DGM_1") & (d$N == nn) & (d$V == vv) & (d$prior == pr), ]
          m_s <- read.csv(file.path(sim_folder_of_the_kept_fits, basename(sub_d$file[sub_d$model == special])),
                          stringsAsFactors = FALSE)
          in_mb_s <- grepl("^S[ep]_overall_ord\\[[0-9]+,[0-9]+,[0-9]+\\]$", m_s$estimand) &
                     (sub("^S[ep]_overall_ord\\[[0-9]+", "", m_s$estimand) %in% band_suffixes)
          shared <- m_s$estimand[in_mb_s | (m_s$estimand %in% prev_names)]
          for (model in models_of_each_comparison[[special]]) {
            m <- read.csv(file.path(sim_folder_of_the_kept_fits, basename(sub_d$file[sub_d$model == model])),
                          stringsAsFactors = FALSE)
            if (!all(shared %in% m$estimand)) stop(paste(special, nn, vv, pr, model, "has not got every shared estimand"))
            m <- m[match(shared, m$estimand), ]
            files_of_the_cell <- list.files(sim_folder_of_the_kept_fits,
                                            pattern = paste0("^seed_[0-9]+_(pilot_)?DGM_1_N", nn, "_", vv, "_", model, "_",
                                                             pr, "_it[0-9]+_.*_results_list[.]RDS$"), full.names = TRUE)
            is_pilot_file <- grepl("^seed_[0-9]+_pilot_", basename(files_of_the_cell))
            iterations_of_the_file <- as.integer(sub("^.*_it([0-9]+)_AD.*$", "\\1", basename(files_of_the_cell)))
            files_of_the_cell <- files_of_the_cell[order(is_pilot_file, -iterations_of_the_file,
                                                         -as.numeric(file.mtime(files_of_the_cell)))]
            seeds_included <- integer(0)
            est <- NULL
            for (f in files_of_the_cell) {
              seed_of_the_file <- as.integer(sub("^seed_([0-9]+)_.*$", "\\1", basename(f)))
              if (seed_of_the_file %in% seeds_included) next
              x <- readRDS(f)
              if (is.null(x$gate) || is.null(x$estimates)) next
              if (x$gate$kept[nrow(x$gate)]) {
                est <- rbind(est, x$estimates)
                seeds_included <- c(seeds_included, seed_of_the_file)
              }
            }
            if (length(seeds_included) != max(m$n)) stop(paste(special, nn, vv, pr, model,
                                                               "has not got the kept fits of its metrics file"))
            Se_m <- grepl("^Se_overall_ord", m$estimand)
            Sp_m <- grepl("^Sp_overall_ord", m$estimand)
            prev_m <- m$estimand %in% prev_names
            Se_est <- grepl("^Se_overall_ord", est$estimand) & (est$estimand %in% shared)
            Sp_est <- grepl("^Sp_overall_ord", est$estimand) & (est$estimand %in% shared)
            prev_est <- est$estimand %in% prev_names
            err_jk <- 100 * (est$median - est$truth)
            seeds_jk <- unique(est$seed)
            n_jk <- length(seeds_jk)
            se_vec <- numeric(n_jk)
            sp_vec <- numeric(n_jk)
            pr_vec <- numeric(n_jk)
            for (s_idx in seq_len(n_jk)) {
              not_s <- est$seed != seeds_jk[s_idx]
              kp_se <- Se_est & not_s
              kp_sp <- Sp_est & not_s
              kp_pr <- prev_est & not_s
              se_vec[s_idx] <- if (any(kp_se)) mean(sqrt(tapply(err_jk[kp_se]^2, est$estimand[kp_se], mean))) else NA_real_
              sp_vec[s_idx] <- if (any(kp_sp)) mean(sqrt(tapply(err_jk[kp_sp]^2, est$estimand[kp_sp], mean))) else NA_real_
              pr_vec[s_idx] <- if (any(kp_pr)) mean(sqrt(tapply(err_jk[kp_pr]^2, est$estimand[kp_pr], mean))) else NA_real_
            }
            ov_vec <- rowMeans(cbind(se_vec, sp_vec, pr_vec), na.rm = TRUE)
            mcse_jk_ov <- sqrt((n_jk - 1) / n_jk * sum((ov_vec - mean(ov_vec))^2))
            mcse_jk_se <- if (any(Se_est)) sqrt((n_jk - 1) / n_jk * sum((se_vec - mean(se_vec))^2)) else NA_real_
            mcse_jk_pr <- if (any(prev_est)) sqrt((n_jk - 1) / n_jk * sum((pr_vec - mean(pr_vec))^2)) else NA_real_
            SCID_II_at_5 <- grepl("^Se_overall_ord\\[[0-9]+,2,5\\]$", m$estimand)
            comparison_rows[[length(comparison_rows) + 1]] <- data.frame(
              comparison = special, N = nn, V = vv, prior = pr, model = model, n = max(m$n),
              RMSE_overall = mean(c(mean(m$RMSE[Se_m]), mean(m$RMSE[Sp_m]), mean(m$RMSE[prev_m]))),
              MCSE_RMSE_overall = mcse_jk_ov,
              RMSE_Se = mean(m$RMSE[Se_m]),
              MCSE_RMSE_Se = mcse_jk_se,
              RMSE_prev = mean(m$RMSE[prev_m]),
              MCSE_RMSE_prev = mcse_jk_pr,
              abs_bias_overall = mean(c(mean(abs(m$bias[Se_m])), mean(abs(m$bias[Sp_m])), mean(abs(m$bias[prev_m])))),
              MCSE_abs_bias_overall = mean(c(mean(m$MCSE_bias[Se_m]), mean(m$MCSE_bias[Sp_m]), mean(m$MCSE_bias[prev_m]))),
              coverage_overall = mean(c(mean(m$coverage[Se_m]), mean(m$coverage[Sp_m]), mean(m$coverage[prev_m]))),
              width_overall = mean(m$width),
              RMSE_Se_of_the_SCID_II_at_5 = if (any(SCID_II_at_5)) m$RMSE[SCID_II_at_5] else NA,
              stringsAsFactors = FALSE)
          }
        }
      }
    }
  }
  write.csv(do.call(rbind, comparison_rows), comparison_csv_path, row.names = FALSE)
}
comparison_values <- read.csv(comparison_csv_path, stringsAsFactors = FALSE)
panels_of_each_comparison <- list(BRdep = c(RMSE_overall = "Panel A: Mean RMSE (overall, mean of the three matched sets)",
                                            RMSE_Se = "Panel B: Mean RMSE of the sensitivities (19 shared cut-offs)",
                                            RMSE_prev = "Panel C: Mean RMSE of the prevalences (five estimands)",
                                            abs_bias_overall = "Panel D: Mean absolute bias (overall, mean of the three matched sets)",
                                            coverage_overall = "Panel E: Mean 95\\% credible-interval coverage (\\%, overall across the three matched sets)",
                                            width_overall = "Panel F: Mean width of the 95\\% credible intervals (overall)",
                                            RMSE_Se_of_the_SCID_II_at_5 = "Panel G: RMSE of the sensitivity of the SCID-II at $\\geq 5$"),
                                  GSdep = c(RMSE_overall = "Panel A: Mean RMSE (overall, mean of the three matched sets)",
                                            RMSE_Se = "Panel B: Mean RMSE of the index-test sensitivities (17 cut-offs)",
                                            RMSE_prev = "Panel C: Mean RMSE of the prevalences (five estimands)"))
comparison_tex <- c()
for (special in names(panels_of_each_comparison)) {
  if (length(comparison_tex) > 0) comparison_tex <- c(comparison_tex, "", "")
  comparison_tex <- c(comparison_tex, paste0("%%%% DGM 1 against the binary-reference models, columns: ",
                                             paste(models_of_each_comparison[[special]], collapse = ", ")))
  for (panel in names(panels_of_each_comparison[[special]])) {
    comparison_tex <- c(comparison_tex, "%%%%", "\\hline", "%%%%",
                        paste0("\\multicolumn{", 3 + length(models_of_each_comparison[[special]]), "}{l}{",
                               panels_of_each_comparison[[special]][[panel]], "} \\\\"))
    for (nn in c(500, 7500)) {
      for (vv in c("V10", "V50")) {
        for (pr in c("weak", "clin")) {
          r <- comparison_values[(comparison_values$comparison == special) & (comparison_values$N == nn) &
                                   (comparison_values$V == vv) & (comparison_values$prior == pr), ]
          r <- r[match(models_of_each_comparison[[special]], r$model), ]
          values <- r[[panel]]
          if (paste0("MCSE_", panel) %in% names(r)) {
            ## (the star: the best model, and every model within noise of it by the summed squared MCSEs; the crosses:
            ##  the difference from the best)
            mcses <- r[[paste0("MCSE_", panel)]]
            i_best <- which.min(values)
            difference <- values - values[i_best]
            within <- (difference < 1.96 * sqrt(mcses^2 + mcses[i_best]^2)) | (seq_along(values) == i_best)
            marks <- paste0(ifelse(within, "*", ""), ifelse(difference <= 0.5, "\\dagger\\dagger", ifelse(difference <= 1, "\\dagger", "")))
            cells <- paste0(sprintf("%.2f", values), ifelse(marks != "", paste0("$^{", marks, "}$"), ""),
                            " (", sprintf("%.2f", mcses), ")")
          } else {
            cells <- sprintf(if (panel == "coverage_overall") "%.1f" else "%.2f", values)
          }
          comparison_tex <- c(comparison_tex, paste0(nn, " & ", sub("^V", "", vv), "\\% & ",
                                                     if (pr == "clin") "clinical" else "weak", " & ",
                                                     paste(cells, collapse = " & "), " \\\\"))
        }
      }
    }
  }
}
comparison_tex_path <- file.path(out_dir, "table_of_the_DGM_1_comparisons_with_binary_references_for_the_paper_in_LaTeX.txt")
writeLines(comparison_tex, con = comparison_tex_path, useBytes = TRUE)
message(sprintf("Wrote the rows of the 2 tables of DGM 1 against the binary-reference models to %s", comparison_tex_path))
##
## ---- The six fitted models and the cut-offs in the simulation study ----------------------------------------------------------------
##
out <- sim_data_dir
by_test <- file.path(out, "simulation_results_by_test.csv")
tables <- file.path(if (is.null(inputs$CLC_SIM_RANKING_OUT_DIR)) out else out_dir,
                    "table_of_the_simulation_results_by_test_in_LaTeX.txt")
test_names <- sub("_", " ", tests$test_labels)
names_in_the_paper <- c("ADOS-4", "AQ-20", "BPD screen", "SCID-II")
test_order <- match(names_in_the_paper, test_names)
ref <- paper_table_values
cells <- ref[ref$measure == "Se", c("DGM", "N", "V", "prior", "model", "n")]
key <- c("DGM", "N", "V", "prior", "model")
groups <- c("Se", "Sp")
##
## ---- The retained fits, main run first, then the pilot and other runs of the cell, one per seed ------------------------------------
##
sim <- sim_folder_of_the_kept_fits
metrics <- file.path(sim, "RMSE_bias_coverage_and_width_of_every_estimand_and_cell_for_the_paper_tables.csv")
if (file.exists(metrics) && the_kept_fits_are_here && is.null(inputs$CLC_SIM_RANKING_OUT_DIR)) {
        m <- read.csv(metrics)
        m <- merge(m, cells, by = c(key, "n"))
        in_mb_m <- grepl("^S[ep]_overall_ord\\[[0-9]+,[0-9]+,[0-9]+\\]$", m$estimand) &
                   (sub("^S[ep]_overall_ord\\[[0-9]+", "", m$estimand) %in% band_suffixes)
        m <- m[in_mb_m, ]
        m$test <- as.integer(sub("^.+,([0-9]+),.+$", "\\1", m$estimand))
        m$measure <- substr(m$estimand, 1, 2)
        m$cell <- paste0(m$DGM, "_N", m$N, "_", m$V, "_", m$model, "_", m$prior)
        saved <- d
        stems <- paste0(cells$DGM, "_N", cells$N, "_", cells$V, "_", cells$model, "_", cells$prior)
        ff <- list.files(sim, pattern = "^seed_[0-9]+_(pilot_)?DGM_.+_it[0-9]+_.*_results_list[.]RDS$")
        file_cell <- sub("_it[0-9]+_AD.*$", "", sub("^seed_[0-9]+_(pilot_)?", "", ff))
        files <- split(ff, file_cell)
        metrics_of_cell <- split(m, m$cell)
        result <- vector("list", length(stems))
        for (i in seq_along(stems)) {
                f <- files[[stems[i]]]
                file <- basename(saved$file[match(stems[i], saved$cell)])
                main <- sub("[.]csv$", "", sub("^metrics_of_", "", file))
                stem <- sub("_results_list[.]RDS$", "", sub("^seed_[0-9]+_", "", f))
                pilot <- grepl("^pilot_", stem)
                settings <- sub("^.*_AD", "", stem) == sub("^.*_AD", "", main)
                f <- f[order(stem != main, !pilot, !settings)]
                fits <- lapply(file.path(sim, f), readRDS)
                keep <- sapply(fits, function(x) isTRUE(tail(x$gate$kept, 1L)))
                fits <- fits[keep]
                seeds <- sapply(fits, function(x) as.integer(x$gate$seed[1L]))
                fits <- fits[!duplicated(seeds)]
                a <- metrics_of_cell[[stems[i]]]
                if (length(fits) != cells$n[i]) stop(paste0(stems[i], ": the number of kept fits is not the one of the table"))
                est <- do.call(rbind, lapply(fits, function(x) {
                        z <- x$estimates
                        cols <- c("seed", "estimand", "median", "truth", "lower", "upper")
                        z[match(a$estimand, z$estimand), cols]
                }))
                ##
                ## ---- Means over cut-offs and the jackknife over whole replicates ---------------------------------------------------
                ##
                block <- list()
                for (g in groups) {
                        for (j in test_order) {
                                rows <- a$measure == g & a$test == j
                                b <- a[rows, ]
                                rows_jk <- est$estimand %in% b$estimand
                                err_jk <- 100 * (est$median - est$truth)
                                seeds_jk <- unique(est$seed)
                                n_jk <- length(seeds_jk)
                                without_jk <- numeric(n_jk)
                                for (s_idx in seq_len(n_jk)) {
                                        kp_jk <- rows_jk & (est$seed != seeds_jk[s_idx])
                                        without_jk[s_idx] <- mean(sqrt(tapply(err_jk[kp_jk]^2, est$estimand[kp_jk], mean)))
                                }
                                se <- sqrt((n_jk - 1) / n_jk * sum((without_jk - mean(without_jk))^2))
                                block[[length(block) + 1L]] <- data.frame(
                                        cells[i, ], measure = g, test = test_names[j], cutoffs = nrow(b),
                                        RMSE = mean(b$RMSE), MCSE_RMSE = se, abs_bias = mean(abs(b$bias)),
                                        mean_MCSE_bias = mean(b$MCSE_bias), coverage = mean(b$coverage),
                                        mean_MCSE_coverage = mean(b$MCSE_coverage), width = mean(b$width))
                        }
                }
                result[[i]] <- do.call(rbind, block)
        }
        z <- do.call(rbind, result)
        ##
        ## ---- Statistical and practical comparisons within the same test, measure and scenario --------------------------------------
        ##
        scenario <- interaction(z[c("DGM", "N", "V", "prior", "measure", "test")], drop = TRUE)
        z$RMSE_star <- z$abs_bias_star <- FALSE
        z$RMSE_crosses <- z$abs_bias_crosses <- 0L
        for (idx in split(seq_len(nrow(z)), scenario)) {
                for (stat in c("RMSE", "abs_bias")) {
                        v <- z[[stat]][idx]
                        s <- if (stat == "RMSE") z$MCSE_RMSE[idx] else z$mean_MCSE_bias[idx]
                        best <- which.min(v)
                        difference <- v - v[best]
                        z[[paste0(stat, "_star")]][idx] <- difference < 1.96 * sqrt(s^2 + s[best]^2) | difference == 0
                        z[[paste0(stat, "_crosses")]][idx] <- (difference <= 0.5) + (difference <= 1)
                }
        }
        z <- z[order(match(z$measure, groups), match(z$test, names_in_the_paper), z$DGM, as.numeric(z$N),
                     z$V, match(z$prior, c("weak", "clin")), match(z$model, main_models)), ]
        write.csv(z, file = by_test, row.names = FALSE)
        message(nrow(m), " cut-off results, ", sum(cells$n), " kept fits, ", nrow(z), " entries by test.")
}
##
## ---- Appendix tables of sensitivity and specificity by test ------------------------------------------------------------------------
##
z <- read.csv(by_test)
labels <- c("ADOS", "SCID", "AQ", "BPD")
refs <- c("lord2000ados_generic", "scid_ref", "brugha2009apms_autism_report", "mcmanus2009apms2007")
what <- c(Se = "Sensitivity", Sp = "Specificity")
model_labels <- c("\\texttt{CLC-MVOP}\\\\\\texttt{-sCor-pCut}", "\\texttt{CLC-MVOP}\\\\\\texttt{-pCor-pCut}",
                  "\\texttt{CLC-MVOP}\\\\\\texttt{-pCor-sCut}", "\\texttt{CLC-MVOP}\\\\\\texttt{-sCor-sCut}",
                  "\\texttt{2LC-MVOP}", "\\texttt{2LC-MVOP}\\\\\\texttt{-CI}")
header <- paste0("$N$ & $N_{v}$ & Prior & Measure & ",
                 paste0("\\makecell{", model_labels, "}", collapse = " & "), " \\\\")
lines <- character()
for (g in groups) {
        for (j in test_order) {
                lab <- paste0("table_simulation_", g, "_", labels[j])
                tab <- z[z$measure == g & z$test == test_names[j], ]
                title <- paste0(what[g], " of the ", test_names[j], "\\supercite{", refs[j],
                                "} at cut-offs $", min(bands[[j]]), "-", max(bands[[j]]), "$")
                lines <- c(lines, rep("%%%%", 4), "\\clearpage", "\\begingroup", "\\scriptsize",
                           "\\setlength{\\tabcolsep}{2.5pt}", "\\renewcommand{\\arraystretch}{0.88}",
                           "\\begin{longtable}{@{}lll l|cccc|cc@{}}", "%%%%",
                           "\\caption{\\footnotesize{", paste0("    Simulation study: ", title, "."),
                           "}}", "%%%%", paste0("\\label{", lab, "} \\\\"), "%%%%",
                           "\\hline", "\\hline", "%%%%", header, "%%%%", "\\hline", "\\hline", "%%%%", "\\endfirsthead", "%%%%",
                           paste0("\\multicolumn{10}{l}{\\textit{Table \\ref{", lab, "}, continued: ",
                                  title, "}} \\\\"),
                           "%%%%", "\\hline", "\\hline", "%%%%", header, "%%%%", "\\hline", "\\hline", "%%%%", "\\endhead", "%%%%")
                lines <- c(lines, "\\hline", "%%%%",
                           "\\multicolumn{10}{@{}l@{}}{\\begin{minipage}{\\textwidth}",
                           "%%%%", "\\scriptfootnotesize\\raggedright{",
                           "    RMSE and absolute bias are means over cut-offs, in percentage points.",
                           "    %%",
                           paste("    Parentheses give the jackknife Monte Carlo standard error (MCSE) for RMSE",
                                 "and the mean of the cut-off-specific bias MCSEs for absolute bias."),
                           "    %%",
                           "    C/W: coverage (\\%) and mean width (\\%) of the $95\\%$ credible intervals.",
                           "    %%",
                           paste("    For RMSE and absolute bias, $^{*}$ denotes the lowest value or a difference from it",
                                 "within $1.96\\sqrt{\\mathrm{MCSE}_1^2+\\mathrm{MCSE}_2^2}$;"),
                           "    $^{\\dagger\\dagger}$ within $0.5$; $^{\\dagger}$ more than $0.5$ but at most $1$.",
                           "    %%",
                           "    $N$ = sample size; $N_{v}$ = verification fraction.",
                           "}", "\\end{minipage}} \\\\", "\\endfoot", "%%%%")
                for (dgm in names(DGM_titles_of_the_paper_tables)) {
                        if (dgm == "DGM_4") lines <- c(lines, "\\pagebreak")
                        lines <- c(lines, paste0("\\multicolumn{10}{l}{\\textit{",
                                                  DGM_titles_of_the_paper_tables[dgm], "}} \\\\*"),
                                   "%%%%", "\\hline", "%%%%")
                        panel <- tab[tab$DGM == dgm, ]
                        settings <- unique(panel[c("N", "V", "prior")])
                        for (i in seq_len(nrow(settings))) {
                                a <- settings[i, ]
                                b <- panel[panel$N == a$N & panel$V == a$V & panel$prior == a$prior, ]
                                row <- paste(a$N, paste0(sub("^V", "", a$V), "\\%"),
                                             if (a$prior == "clin") "clinical" else "weak", "RMSE", sep = " & ")
                                for (stat in c("RMSE", "abs_bias")) {
                                        star <- b[[paste0(stat, "_star")]]
                                        crosses <- b[[paste0(stat, "_crosses")]]
                                        marks <- paste0(ifelse(star, "*", ""), strrep("\\dagger", crosses))
                                        marks <- ifelse(marks != "", paste0("$^{", marks, "}$"), "")
                                        se <- if (stat == "RMSE") b$MCSE_RMSE else b$mean_MCSE_bias
                                        v <- sprintf("%.2f%s (%.2f)", b[[stat]], marks, se)
                                        entry <- paste(v, collapse = " & ")
                                        lines <- c(lines, paste0(row, " & ", entry, " \\\\*"))
                                        row <- " & & & $|\\mathrm{Bias}|$"
                                }
                                cw <- sprintf("%.1f / %.2f", b$coverage, b$width)
                                lines <- c(lines, paste0(" & & & C/W & ", paste(cw, collapse = " & "), " \\\\"))
                        }
                        if (dgm != "DGM_6") lines <- c(lines, "%%%%", "\\hline", "%%%%")
                }
                lines <- c(lines, "\\end{longtable}", "\\endgroup", rep("%%%%", 4))
        }
}
writeLines(lines, con = tables, useBytes = TRUE)
##
## ---- Overall, by test and for the five prevalences ---------------------------------------------------------------------------------
##
keys <- c("DGM", "N", "V", "prior", "model", "n")
a <- sc[sc$measure %in% c("overall", "prev"), ]
b <- sc[sc$measure %in% c("overall_abs_bias", "prev_abs_bias"), ]
b$measure <- sub("_abs_bias$", "", b$measure)
ranks <- merge(a, b, by = c(keys, "measure"), suffixes = c("", "_bias"))
ranks$result <- ranks$measure
ranks$measure <- NULL
by_group <- data.frame(z[keys], value = z$RMSE, MCSE = z$MCSE_RMSE,
                       star = z$RMSE_star, crosses = z$RMSE_crosses,
                       value_bias = z$abs_bias, MCSE_bias = z$mean_MCSE_bias,
                       star_bias = z$abs_bias_star, crosses_bias = z$abs_bias_crosses,
                       result = paste(z$measure, labels[match(z$test, test_names)], sep = "_"))
ranks <- rbind(ranks, by_group)
outcomes <- c("overall", paste0("Se_", labels[test_order]), paste0("Sp_", labels[test_order]), "prev")
for (suffix in c("", "_bias")) {

        crosses <- ranks[[paste0("crosses", suffix)]]
        star <- ranks[[paste0("star", suffix)]]
        ranks[[paste0("group", suffix)]] <- ifelse(crosses == 1L, 2L, ifelse(crosses == 0L & !star, 3L, 1L))

}
bias_mark <- paste0(ifelse(ranks$star_bias, "*", ""), strrep("\\dagger", ranks$crosses_bias))
ranks$entry <- sprintf("%s [%.2f%s, %.2f%s]", short_model_label[ranks$model], ranks$value,
                       ifelse(ranks$star, "$^{*}$", ""), ranks$value_bias,
                       ifelse(bias_mark != "", paste0("$^{", bias_mark, "}$"), ""))
ranks <- ranks[order(ranks$value, ranks$value_bias, ranks$model), ]
group_labels <- c("\\textbf{Best}: difference $\\leq 0.5$", "\\textbf{Borderline}: $0.5 <$ difference $\\leq 1$",
                  "\\textbf{Worse}: difference $>1$ and statistically significant")
legend <- c("Model [\\textbf{mean RMSE, mean absolute bias}] in percentage points.",
            "Differences are relative to the minimum for each measure in the same scenario, before rounding.",
            "$^{*}$Lowest or not significantly higher, for either measure.",
            "For absolute bias only: $^{\\dagger\\dagger}$difference $\\leq 0.5$;",
            "$^{\\dagger}$borderline ($>0.5$ to $1$); no dagger: difference $>1$.",
            "No symbol on absolute bias: difference $>1$, and statistically significant.")
legend_lines <- c(paste0("    ", legend[1]), "    %%", paste0("    ", legend[2]), "    %%",
                  paste0("    ", legend[3]), "    %%", paste0("    ", legend[4:5]), "    %%",
                  paste0("    ", legend[6]))
head_rows_main <- c("%%%%", "\\hline", "\\hline", "%%%%", "DGM & $N_{v}$ & Priors & $N=500$ & $N=7500$ \\\\",
                    "%%%%", "\\hline", "%%%%", "\\multicolumn{5}{@{}l@{}}{\\begin{minipage}{\\textwidth}", "%%%%",
                    "\\footnotesize\\raggedright{", legend_lines, "}", "\\end{minipage}} \\\\",
                    "%%%%", "\\hline", "\\hline", "%%%%")
head_rows_appendix <- sub("\\footnotesize\\raggedright{", "\\scriptfootnotesize\\raggedright{", head_rows_main,
                          fixed = TRUE)
##
## ---- Three overall tables and one appendix table per outcome ---------------------------------------------------------------------
##
overall_tex <- appendix_tex <- character()
format_table_main <- c("\\footnotesize", "\\setlength{\\tabcolsep}{3.5pt}",
                       "\\renewcommand{\\arraystretch}{0.88}")
format_table_appendix <- c("\\scriptfootnotesize", format_table_main[-1L])
## (the lines inside a cell a little closer together, so that each of the three overall tables fits on its page)
format_cells_main <- paste0("\\renewcommand{\\cellset}{\\renewcommand{\\arraystretch}{0.90}",
                            "\\setlength{\\extrarowheight}{0pt}}")
columns <- "{@{}lll|l|l@{}}"
for (result in outcomes) {

        main <- result == "overall"
        if (!main) {

                if (result == "prev") {

                        title <- "the five prevalences"

                } else {

                        j <- match(sub("^.*_", "", result), labels)
                        title <- paste0(tolower(what[substr(result, 1L, 2L)]), " of the ", test_names[j],
                                        "\\supercite{", refs[j], "} at cut-offs $",
                                        min(bands[[j]]), "-", max(bands[[j]]), "$")

                }
                lab <- paste0("table_sim_ranking_", result)
                appendix_tex <- c(appendix_tex, rep("%%%%", 4), "\\clearpage", "\\begingroup", format_table_appendix,
                                  paste0("\\begin{longtable}", columns),
                                  "\\caption{\\footnotesize{",
                                  paste0("    Mean RMSE and mean absolute bias for ", title, "."),
                                  "}}",
                                  paste0("\\label{", lab, "} \\\\"), head_rows_appendix, "\\endfirsthead",
                                  paste0("\\multicolumn{5}{@{}l@{}}{\\textit{Table \\ref{", lab,
                                         "}, continued: ", title, ".}} \\\\"), head_rows_appendix, "\\endhead")

        }
        for (spec in table_specs) {

                lines <- character()
                if (main) {

                        lines <- c(rep("%%%%", 4), "\\begin{table}[H]", "\\centering",
                                   "\\caption{\\footnotesize{", paste0("    ", spec$caption), "}}",
                                   paste0("\\label{", spec$label, "}"), format_table_main, format_cells_main,
                                   paste0("\\begin{tabular}", columns), head_rows_main)

                }
                for (g in spec$dgms) {

                        for (vv in c("V10", "V50")) {

                                for (pr in c("weak", "clin")) {

                                        a <- ranks[ranks$result == result & ranks$DGM == g &
                                                   ranks$V == vv & ranks$prior == pr, ]
                                        row <- paste(paste0("$\\#", sub("DGM_", "", g), "$"),
                                                     paste0(sub("V", "", vv), "\\%"),
                                                     if (pr == "clin") "clinical" else "weak", sep = " & ")
                                        for (nn in c(500L, 7500L)) {

                                                x <- a[a$N == nn, ]
                                                blocks <- character()
                                                for (i in sort(unique(x$group))) {

                                                        entry <- x$entry[x$group == i]
                                                        heading <- group_labels[i]
                                                        if (i == 1L && any(x$star & x$crosses == 0L)) {
                                                                heading <- paste0(heading, " or $>1$ with $^{*}$")
                                                        }
                                                        entries <- paste0(entry, c(rep(",", length(entry)-1L), "."))
                                                        blocks <- c(blocks, paste0("\\underline{", heading, "}"),
                                                                    entries)

                                                }
                                                row <- c(row, "& \\makecell[tl]{",
                                                         paste(blocks, collapse = " \\\\\n"), "}")

                                        }
                                        lines <- c(lines, row, "\\\\", "%%%%", "\\hline", "%%%%")

                                }

                        }

                }
                if (main) {

                        overall_tex <- c(overall_tex, lines, "\\hline", "%%%%", "\\end{tabular}", "\\end{table}",
                                         rep("%%%%", 4))

                } else {

                        appendix_tex <- c(appendix_tex, lines)

                }

        }
        if (!main) appendix_tex <- c(appendix_tex, "\\end{longtable}", "\\endgroup", rep("%%%%", 4))

}
##
## ---- How often each model was in each RMSE and absolute bias group -----------------------------------------------------------------
##
shown <- c("CLC_poolCorr_poolCut", "2LCcorr", "2LCCI")
dgms <- lapply(table_specs, "[[", "dgms")
sets <- list(unlist(dgms), unlist(dgms[1:2]), dgms[[3L]])
panels <- c("A: All DGMs", "B: DGMs $\\#1 - \\#4$", "C: DGMs $\\#5 - \\#6$")
tests_cited <- paste0(test_names[test_order], "\\supercite{", refs[test_order], "}")
row_labels <- c("Overall", tests_cited, tests_cited, "Five prevalences")
measures_counts <- c("RMSE", "absolute bias")
labels_counts <- c("", "_abs_bias")
groups_counts <- c("group", "group_bias")
for (k in seq_along(measures_counts)) {

        metric <- measures_counts[k]
        counts <- c(rep("%%%%", 4), "\\begin{table}[H]", "\\centering",
                    "\\caption{\\footnotesize{",
                    paste0("    How often was each model in each ", metric, " group?"),
                    "}}",
                    paste0("\\label{table_sim_ranking_counts", labels_counts[k], "}"), format_table_main,
                    "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}l|ccc|ccc|ccc@{}}",
                    "%%%%", "\\hline", "\\hline", "%%%%",
                    "Outcome & \\multicolumn{3}{c|}{\\textbf{\\texttt{CLC-MVOP-pCor-pCut}}} &",
                    "\\multicolumn{3}{c|}{\\textbf{\\texttt{2LC-MVOP}}} & \\multicolumn{3}{c}{\\textbf{\\texttt{2LC-MVOP-CI}}} \\\\",
                    "%%%%", "\\hline", "%%%%",
                    paste0(paste(rep(" & \\underline{Best} & \\underline{Borderline} & \\underline{Worse}", 3L),
                                 collapse = ""), " \\\\"))
        for (p in seq_along(sets)) {

                sub <- ranks[ranks$DGM %in% sets[[p]] & ranks$model %in% shown, ]
                freq <- table(factor(sub[[groups_counts[k]]], levels = 1:3), factor(sub$model, levels = shown),
                              factor(sub$result, levels = outcomes))
                n_settings <- nrow(unique(sub[c("DGM", "N", "V", "prior")]))
                counts <- c(counts, "%%%%", "\\hline", "\\hline", "%%%%",
                            paste0("\\multicolumn{10}{l}{\\textbf{Panel ", panels[p],
                                   " (", n_settings, " scenarios)}} \\\\"), "%%%%", "\\hline", "%%%%")
                for (j in seq_along(outcomes)) {

                        if (j == 2L || j == 6L) {
                                measure <- what[substr(outcomes[j], 1L, 2L)]
                                counts <- c(counts, "%%%%", "\\hline", "%%%%",
                                            paste0("\\multicolumn{10}{l}{\\textit{", measure, "}} \\\\"))
                        }
                        if (outcomes[j] == "prev") counts <- c(counts, "%%%%", "\\hline", "%%%%")
                        cells <- paste(freq[, , j], collapse = " & ")
                        counts <- c(counts, paste0(row_labels[j], " & ", cells, " \\\\"))

                }

        }
        overall_tex <- c(overall_tex, counts, "%%%%", "\\hline", "\\hline", "%%%%", "\\end{tabular*}",
                         "\\par\\vspace{2pt}",
                         "{\\raggedright\\footnotesize",
                         "    Each model's three counts sum to the number of scenarios in the panel.",
                         "    %%",
                         paste0("    For each outcome and scenario, each difference is the mean ", metric,
                                " minus the lowest"),
                         "    of all six models, in percentage points.",
                         "    %%",
                         "    More than one model can be in Best.",
                         "    %%",
                         "    \\underline{Best}: difference $\\leq 0.5$ or $>1$ but not statistically significant;",
                         "    \\underline{Borderline}: $0.5 <$ difference $\\leq 1$;",
                         "    \\underline{Worse}: difference $>1$ and statistically significant.",
                         "    %%",
                         "    \\texttt{2LC-MVOP} allows within-class correlations between the two tests for each condition;",
                         "    \\texttt{2LC-MVOP-CI} assumes conditional independence.",
                         "\\par}", "\\end{table}", rep("%%%%", 4))

}
appendix_path <- file.path(if (is.null(inputs$CLC_SIM_RANKING_OUT_DIR)) out else out_dir,
                          "table_of_the_sim_rankings_by_test_and_prevalence_for_the_appendix_in_LaTeX.txt")
writeLines(overall_tex, con = out_tex_path, useBytes = TRUE)
writeLines(appendix_tex, con = appendix_path, useBytes = TRUE)
message(nrow(ranks), " entries: ", length(table_specs) + length(measures_counts),
        " main tables and ", length(outcomes)-1L,
        " in the appendix.")
