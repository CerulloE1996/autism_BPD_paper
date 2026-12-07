##
## ---- Figure 2: survey-standardised ordinal ROC curves of the 4 tests, Model #1 -----------------------------------------------------
##
library(ggplot2)
library(ggrepel)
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
test_titles <- c("ADOS-4 (Autism reference)", "SCID-II (BPD reference)", "AQ-20 (Autism screen)", "BPD screen")
clinical_cutoffs_of_each_test <- list(c(4, 7, 10),
                                      c(2, 3, 5),
                                      c(5, 10, 13),
                                      c(2, 4, 7))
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
pop_of_the_whole_population  <- model_1$stan_data$n_pops + 1
n_thresholds_of_each_test    <- model_1$stan_data$n_thr_per_ord_test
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
## ---- ROC points of every threshold of each test, and the clinical cut-offs ---------------------------------------------------------
##
ROC_points  <- data.frame()
cutoff_points <- data.frame()
for (test_index in 1:4) {
        ##
        n_thresholds    <- n_thresholds_of_each_test[test_index]
        ROC_of_the_test <- data.frame(test = test_titles[test_index], k = 0,
                                      fpr = 100, fpr_lo = 100, fpr_hi = 100,
                                      se = 100, se_lo = 100, se_hi = 100, sp = 0)
        for (k in 1:n_thresholds_of_each_test[test_index]) {
                Se <- R_fn_median_and_CrI(summary_generated_quantities,
                                          paste0("Se_overall_ord[", pop_of_the_whole_population, ",", test_index,
                                                 ",", k, "]"))
                Sp <- R_fn_median_and_CrI(summary_generated_quantities,
                                          paste0("Sp_overall_ord[", pop_of_the_whole_population, ",", test_index,
                                                 ",", k, "]"))
                ROC_of_the_test <- rbind(ROC_of_the_test,
                                         data.frame(test = test_titles[test_index], k = k,
                                                    fpr = 100 - Sp[1], fpr_lo = 100 - Sp[3], fpr_hi = 100 - Sp[2],
                                                    se = Se[1], se_lo = Se[2], se_hi = Se[3], sp = Sp[1]))
        }
        ROC_of_the_test <- rbind(ROC_of_the_test,
                                 data.frame(test = test_titles[test_index], k = n_thresholds + 1,
                                            fpr = 0, fpr_lo = 0, fpr_hi = 0,
                                            se = 0, se_lo = 0, se_hi = 0, sp = 100))
        ROC_of_the_test <- ROC_of_the_test[order(ROC_of_the_test$fpr), ]
        ##
        is_a_clinical_cutoff <- ROC_of_the_test$k %in% clinical_cutoffs_of_each_test[[test_index]]
        cutoffs_of_the_test  <- ROC_of_the_test[is_a_clinical_cutoff, ]
        cutoffs_of_the_test$label <- sprintf(">=%d (Se %.0f%%, Sp %.1f%%)", cutoffs_of_the_test$k,
                                             cutoffs_of_the_test$se, cutoffs_of_the_test$sp)
        ##
        ROC_points    <- rbind(ROC_points, ROC_of_the_test)
        cutoff_points <- rbind(cutoff_points, cutoffs_of_the_test)
        ##
}
ROC_points$test    <- factor(ROC_points$test, levels = test_titles)
cutoff_points$test <- factor(cutoff_points$test, levels = test_titles)
inner_ROC_points   <- ROC_points[ROC_points$k > 0 & ROC_points$fpr > 0 & ROC_points$fpr < 100, ]
##
##
##
## ---- Plot --------------------------------------------------------------------------------------------------------------------------
##
plot_of_figure_2 <- ggplot(data = ROC_points, mapping = aes(x = fpr, y = se)) +
                    geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey55",
                                linewidth = 0.6) +
                    geom_ribbon(mapping = aes(ymin = se_lo, ymax = se_hi), fill = "#0072B2", alpha = 0.16) +
                    geom_line(colour = "#0072B2", linewidth = 0.95) +
                    geom_point(data = inner_ROC_points, colour = "#0072B2", size = 1.1) +
                    geom_errorbar(data = cutoff_points, mapping = aes(ymin = se_lo, ymax = se_hi),
                                  width = 1.6, colour = "#D55E00", linewidth = 0.7) +
                    geom_errorbarh(data = cutoff_points, mapping = aes(xmin = fpr_lo, xmax = fpr_hi),
                                   height = 1.6, colour = "#D55E00", linewidth = 0.7) +
                    geom_point(data = cutoff_points, colour = "#D55E00", size = 2.8) +
                    geom_label_repel(data = cutoff_points, mapping = aes(label = label),
                                     size = 3.0, fill = "white", alpha = 0.92, label.size = 0.3,
                                     box.padding = 0.45, point.padding = 0.3, min.segment.length = 0,
                                     nudge_x = 12, direction = "y", seed = 42) +
                    facet_wrap(~ test, ncol = 2) +
                    coord_cartesian(xlim = c(0, 100), ylim = c(0, 100)) +
                    labs(x = "False Positive Rate, 100 - Specificity (%)",
                         y = "Sensitivity (%)") +
                    theme_minimal(base_size = 11) +
                    theme(strip.background = element_rect(fill = "grey94", colour = NA),
                          strip.text       = element_text(face = "bold", size = 11),
                          axis.title       = element_text(face = "bold"),
                          panel.grid.minor = element_blank())
##
ggsave(filename = file.path(path_of_the_figures_folder, "fig_2_APMS_ROC_curves_4_instruments.png"),
       plot     = plot_of_figure_2,
       width    = 10.5,
       height   = 9.2,
       dpi      = 300,
       bg       = "white")
ggsave(filename = file.path(path_of_the_figures_folder, "fig_2_APMS_ROC_curves_4_instruments.pdf"),
       plot     = plot_of_figure_2,
       width    = 10.5,
       height   = 9.2,
       bg       = "white")
























