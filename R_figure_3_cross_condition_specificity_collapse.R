##
## ---- Figure 3: specificity of each test without and with the other condition, Model #1 ---------------------------------------------
##
library(ggplot2)
##
## ---- Settings ----------------------------------------------------------------------------------------------------------------------
##
path_of_the_paper_folder        <- "/home/enzocerullo/Documents/Work/PhD_work/Autism_BPD_paper"
path_of_the_fits_folder         <- file.path(path_of_the_paper_folder, "real_APMS_CLC_MVOP_fits")
path_of_the_figures_folder      <- file.path(path_of_the_paper_folder,
                                             "paper_tables_of_the_locked_baseline",
                                             "figures_for_paper_2")
path_of_the_ranking_of_the_fits <- file.path(path_of_the_fits_folder,
                                             "ranking_of_every_locked_baseline_CLC_MVOP_fit_by_marginal_LOO.rds")
##
test_titles      <- c("ADOS-4 (Autism reference)",
                      "SCID-II (BPD reference)",
                      "AQ-20 (Autism screen)",
                      "BPD screen")
test_short_names <- c("ADOS-4", "SCID-II", "AQ-20", "BPD screen")
clinical_cutoffs_of_each_test <- list(c(4, 7, 10),
                                      c(2, 3, 5),
                                      c(5, 10, 13),
                                      c(2, 4, 7))
group_without <- "Without other condition (neither)"
group_with    <- "With other condition (cross-condition false positives)"
##
##
##
## ---- Model #1 (the best locked-baseline fit by marginal LOO) -----------------------------------------------------------------------
##
ranking_of_the_fits <- readRDS(path_of_the_ranking_of_the_fits)
path_of_model_1     <- file.path(path_of_the_fits_folder, basename(ranking_of_the_fits$files_of_every_fit[1]))
model_1             <- readRDS(path_of_model_1)
##
summary_generated_quantities <- as.data.frame(model_1$summary_generated_quantities, check.names = FALSE)
##
R_fn_median_and_CrI <- function(summary_generated_quantities,
                                param_name) {
        ##
        row_index <- which(summary_generated_quantities$parameter == param_name)[1]
        ##
        return(100 * c(summary_generated_quantities[row_index, "50%"],
                       summary_generated_quantities[row_index, "2.5%"],
                       summary_generated_quantities[row_index, "97.5%"]))
        ##
}
##
##
##
## ---- Specificity without and with the other condition at each clinical cut-off -----------------------------------------------------
##
specificity_summary <- data.frame()
arrows_of_the_drop  <- data.frame()
for (test_index in 1:4) {
        for (k in clinical_cutoffs_of_each_test[[test_index]]) {
                ##
                cutoff_label <- paste0(test_short_names[test_index], " >= ", k)
                index_text <- paste0("[", test_index, ",", k, "]")
                Sp_without <- R_fn_median_and_CrI(summary_generated_quantities,
                                                  paste0("Sp_without_the_other_condition_ord", index_text))
                Sp_with    <- R_fn_median_and_CrI(summary_generated_quantities,
                                                  paste0("Sp_with_the_other_condition_ord", index_text))
                ##
                specificity_summary <- rbind(specificity_summary,
                                             data.frame(test = test_titles[test_index], cutoff = cutoff_label,
                                                        group = group_without,
                                                        median = Sp_without[1], lower = Sp_without[2],
                                                        upper = Sp_without[3]),
                                             data.frame(test = test_titles[test_index], cutoff = cutoff_label,
                                                        group = group_with,
                                                        median = Sp_with[1], lower = Sp_with[2],
                                                        upper = Sp_with[3]))
                arrows_of_the_drop <- rbind(arrows_of_the_drop,
                                            data.frame(test = test_titles[test_index], cutoff = cutoff_label,
                                                       x_start = Sp_without[1], x_end = Sp_with[1],
                                                       x_of_the_label = min(Sp_with[2], Sp_with[1]) - 2,
                                                       label = sprintf("%+.1f pp", Sp_with[1] - Sp_without[1])))
                ##
        }
}
order_of_the_cutoffs <- rev(unique(specificity_summary$cutoff))
specificity_summary$test   <- factor(specificity_summary$test, levels = test_titles)
specificity_summary$cutoff <- factor(specificity_summary$cutoff, levels = order_of_the_cutoffs)
specificity_summary$group  <- factor(specificity_summary$group, levels = c(group_without, group_with))
arrows_of_the_drop$test    <- factor(arrows_of_the_drop$test, levels = test_titles)
arrows_of_the_drop$cutoff  <- factor(arrows_of_the_drop$cutoff, levels = order_of_the_cutoffs)
##
##
##
## ---- Plot --------------------------------------------------------------------------------------------------------------------------
##
colours_of_the_groups <- c("#0072B2", "#D55E00")
names(colours_of_the_groups) <- c(group_without, group_with)
##
plot_of_figure_3 <- ggplot(data = specificity_summary, mapping = aes(x = median, y = cutoff, colour = group)) +
                    geom_segment(data = arrows_of_the_drop,
                                 mapping = aes(x = x_start, xend = x_end, y = cutoff, yend = cutoff),
                                 inherit.aes = FALSE, colour = "grey47", linewidth = 0.85,
                                 arrow = arrow(length = unit(0.20, "cm"), type = "closed")) +
                    geom_errorbarh(mapping = aes(xmin = lower, xmax = upper), height = 0.22, linewidth = 0.75,
                                   position = position_dodge(width = 0.35)) +
                    geom_point(size = 2.8, position = position_dodge(width = 0.35)) +
                    geom_text(data = arrows_of_the_drop,
                              mapping = aes(x = x_of_the_label, y = cutoff, label = label),
                              inherit.aes = FALSE, hjust = 1, colour = "#a50f15", fontface = "bold", size = 3.4) +
                    facet_wrap(~ test, scales = "free_y", ncol = 2) +
                    scale_colour_manual(values = colours_of_the_groups) +
                    coord_cartesian(xlim = c(-14, 104)) +
                    labs(x      = "Specificity (%)",
                         y      = NULL,
                         colour = NULL) +
                    theme_minimal(base_size = 11) +
                    theme(strip.background = element_rect(fill = "grey94", colour = NA),
                          strip.text       = element_text(face = "bold", size = 11),
                          axis.title.x     = element_text(face = "bold"),
                          legend.position  = "bottom",
                          panel.grid.minor = element_blank())
##
ggsave(filename = file.path(path_of_the_figures_folder, "fig_3_APMS_cross_condition_specificity_collapse.png"),
       plot     = plot_of_figure_3,
       width    = 13,
       height   = 6.8,
       dpi      = 300,
       bg       = "white")
ggsave(filename = file.path(path_of_the_figures_folder, "fig_3_APMS_cross_condition_specificity_collapse.pdf"),
       plot     = plot_of_figure_3,
       width    = 13,
       height   = 6.8,
       bg       = "white")
























