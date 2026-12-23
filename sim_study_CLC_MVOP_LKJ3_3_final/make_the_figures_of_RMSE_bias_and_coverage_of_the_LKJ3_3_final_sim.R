##
## ---- The results figures of the final CLC sim study, from the rows of the live table (the same numbers as the paper's tables) ------
##
## RMSE, mean absolute bias and coverage of each set (Se, Sp, prevalences): one line a model, one panel a set (rows) and a DGM
## (columns); one figure each for the clinical and the weak priors. The plot is that of the MetaOrdDTA sim's figures, line for
## line (fn_plot of make_the_main_text_figures_of_the_nine_sets.R:31-48, RColorBrewer Set1); the 4 scenarios of a cell
## (N 500 / 7500 x 10% / 50% verified) take the place of the proportion missing on its x axis, at 10, 37, 63 and 90, relabelled.
## The bars of the RMSE and bias figures are +/- 1.96 x the cell's MCSE; coverage has the dashed line at 95%.
##
folder <-  file.path(getwd(), "sim_study_CLC_MVOP_LKJ3_3_final")
d <-  readRDS(file.path(folder, "RMSE_and_bias_of_every_cell_and_model_for_the_paper_tables.rds"))
library(ggplot2)
models <-  c(CLC_sepCorr_poolCut = "CLC-MVOP-sCor-pCut", CLC_poolCorr_poolCut = "CLC-MVOP-pCor-pCut", CLC_poolCorr_sepCut = "CLC-MVOP-pCor-sCut",
             CLC_sepCorr_sepCut = "CLC-MVOP-sCor-sCut", `2LCcorr` = "2LC-MVOP-CD", `2LCCI` = "2LC-MVOP-CI")
colours <-  structure(RColorBrewer::brewer.pal(9, "Set1")[c(1:5, 7)], names = unname(models))
d <-  d[d$model %in% names(models), ]
d$Model <-  factor(models[d$model], levels = unname(models))
## (3 short lines a label, so each fits the height of its row of panels; on 2 lines "poolCorr poolCut" ran past the panel)
d$DGM_label <-  factor(c(DGM_1 = "DGM 1:\nCLC-MVOP\n-pCor-pCut", DGM_2 = "DGM 2:\nCLC-MVOP\n-sCor-pCut", DGM_3 = "DGM 3:\nCLC-MVOP\n-pCor-sCut",
                         DGM_4 = "DGM 4:\nCLC-MVOP\n-sCor-sCut", DGM_5 = "DGM 5:\n2LC-MVOP\n-CD", DGM_6 = "DGM 6:\n2LC-MVOP\n-CI")[d$DGM],
                       levels = c("DGM 1:\nCLC-MVOP\n-pCor-pCut", "DGM 2:\nCLC-MVOP\n-sCor-pCut", "DGM 3:\nCLC-MVOP\n-pCor-sCut",
                                  "DGM 4:\nCLC-MVOP\n-sCor-sCut", "DGM 5:\n2LC-MVOP\n-CD", "DGM 6:\n2LC-MVOP\n-CI"))
scenario_labels <-  c("N 500\n10% verified", "N 500\n50% verified", "N 7500\n10% verified", "N 7500\n50% verified")
d$pct <-  c(10, 37, 63, 90)[match(paste0("N ", d$N, "\n", sub("^V", "", d$V), "% verified"), scenario_labels)]
## (one row a model, cell, set and measure, with the columns of the rows of fn_means: Model, pct, mean, half_width)
sets <-  c(Se = "Sensitivities", Sp = "Specificities", prev = "Prevalences")
column_of <-  list(RMSE = c(Se = "Se", Sp = "Sp", prev = "prev"), bias = c(Se = "Se_abs_bias", Sp = "Sp_abs_bias", prev = "prev_abs_bias"),
                   coverage = c(Se = "Se_cov", Sp = "Sp_cov", prev = "prev_cov"))
y_names <-  c(RMSE = "Mean RMSE (%)", bias = "Mean |bias| (%)", coverage = "Mean coverage of the 95% intervals (%)")
file_words <-  c(RMSE = "RMSE", bias = "Bias", coverage = "Coverage")
rows_all <-  NULL
for (measure in names(column_of)) {
      for (s in names(sets)) {
            rows_all <-  rbind(rows_all, data.frame(measure = measure, Model = d$Model, DGM_label = d$DGM_label, pct = d$pct, prior = d$prior,
                                                    Set = factor(sets[[s]], levels = unname(sets)), mean = d[[column_of[[measure]][[s]]]],
                                                    half_width = 1.96 * d[[paste0("MCSE_", column_of[[measure]][[s]])]]))
      }
}
for (prior in c("clin", "weak")) {
      for (measure in names(column_of)) {
            rows <-  rows_all[rows_all$measure == measure & rows_all$prior == prior, ]
            y_name <-  y_names[[measure]]
            ## one row a DGM, one column a set: 3 wide columns, so the 4 two-line ticks of a panel never touch. Each column is
            ## its own plot (put side by side by patchwork), so every panel keeps its own y axis, as the sets differ in range
            plots_of_the_sets <-  list()
            for (set_name in unname(sets)) {
                  plot_of_the_set <-  ggplot(rows[rows$Set == set_name, ], aes(x = pct, y = mean, colour = Model, group = Model)) +
                                      geom_line(linewidth = 0.85) +
                                      geom_point(size = 2.6) +
                                      scale_x_continuous(breaks = c(10, 37, 63, 90), labels = c("500\n10%", "500\n50%", "7500\n10%", "7500\n50%"), limits = c(2, 98)) +
                                      scale_colour_manual(values = colours) +
                                      labs(x = if (set_name == "Specificities") "Sample size N and % verified" else NULL,
                                           y = if (set_name == "Sensitivities") y_name else NULL,
                                           colour = NULL) +
                                      theme_bw(base_size = 11.5) +
                                      theme(legend.text = element_text(size = 10.5),
                                            panel.grid.minor = element_blank(),
                                            panel.spacing.y = unit(0.6, "lines"),
                                            strip.text.x = element_text(face = "bold", size = 10),
                                            strip.text.y = if (set_name == "Prevalences") element_text(face = "bold", size = 9) else element_blank(),
                                            strip.background.y = if (set_name == "Prevalences") element_rect(fill = "grey85") else element_blank(),
                                            axis.text.x = element_text(size = 9.5),
                                            axis.text.y = element_text(size = 9.5)) +
                                      guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
                                      facet_grid(DGM_label ~ Set, scales = "free_y")
                  if (measure != "coverage") plot_of_the_set <-  plot_of_the_set + geom_errorbar(aes(ymin = mean - half_width, ymax = mean + half_width), width = 3.5, linewidth = 0.5)
                  if (measure == "coverage") plot_of_the_set <-  plot_of_the_set + geom_hline(yintercept = 95, linetype = "dashed", colour = "grey35")
                  plots_of_the_sets[[set_name]] <-  plot_of_the_set
            }
            plot <-  patchwork::wrap_plots(plots_of_the_sets, nrow = 1) + patchwork::plot_layout(guides = "collect") & theme(legend.position = "bottom")
            ggsave(file.path(folder, paste0("Sim_study_", file_words[[measure]], "_", c(clin = "clinical", weak = "weak")[[prior]], "_priors.png")),
                   plot, width = 7.5, height = 9.8, dpi = 300)   ## 7.5 in wide prints at about 0.84 of its size at the text width: ticks about 8pt, a full page tall
      }
}
