##
## ---- Figure 5: marginal LOO comparison of every ranked locked-baseline model -------------------------------------------------------
##
library(ggplot2)
##
## ---- Settings ----------------------------------------------------------------------------------------------------------------------
##
path_of_the_paper_folder        <- getwd()
path_of_the_fits_folder         <- file.path(path_of_the_paper_folder, "real_APMS_CLC_MVOP_fits")
path_of_the_figures_folder      <- file.path(path_of_the_paper_folder,
                                             "paper_tables_of_the_locked_baseline",
                                             "figures_for_paper_2")
path_of_the_ranking_of_the_fits <- file.path(path_of_the_fits_folder,
                                             "ranking_of_every_locked_baseline_CLC_MVOP_fit_by_marginal_LOO.rds")
##
##
##
## ---- The ranked fits, their LOO differences from model #1, and the label and group of each one -------------------------------------
##
ranking_of_the_fits    <- readRDS(path_of_the_ranking_of_the_fits)
file_names_of_the_fits <- basename(ranking_of_the_fits$files_of_every_fit)
comparison_of_the_fits <- ranking_of_the_fits$comparison_of_every_fit
models_of_the_top_set  <- as.integer(ranking_of_the_fits$models_of_the_best_fits)
n_models               <- length(file_names_of_the_fits)
##
LOO_summary <- data.frame()
for (model_index in 1:n_models) {
        ##
        file_name <- file_names_of_the_fits[model_index]
        ##
        if (grepl("set1_weak", file_name)) prior_label <- "Weak (SDx1.5)" else prior_label <- "Clin"
        if (grepl("no_pooling", file_name)) corr_label <- "SepCorr (LKJ 6)"
        if (!grepl("no_pooling", file_name)) corr_label <- "PoolCorr (LKJ 3/3)"
        if (grepl("popmed4", file_name)) cut_label <- "PoolCut" else cut_label <- "SepCut"
        ##
        if (grepl("_lb_ne_|_prev_IQ_qual_socio", file_name)) {
                prevalence_label <- "prev: all-eth/mar"
        } else if (grepl("_prev_IQ_qual_", file_name)) {
                prevalence_label <- "prev: sex/age/IQ/qual"
        } else if (grepl("_prev_core_", file_name)) {
                prevalence_label <- "prev: sex/age only"
        } else if (grepl("_prev_none_", file_name)) {
                prevalence_label <- "prev: consent only"
        } else {
                prevalence_label <- "prev: all"
        }
        ##
        if (grepl("_lb_CI_", file_name)) {
                model_label <- paste0("#", model_index, " Conditional Independence (CI, PoolCut)")
        } else if (grepl("_lb_2007_", file_name)) {
                model_label <- paste0("#", model_index, " 2007 Autism Definition (ADOS-4 >= 10)")
        } else if (grepl("_lb_PopSe_", file_name)) {
                model_label <- paste0("#", model_index, " Clin, PoolCorr, PoolCut, Rate-informed Se priors")
        } else if (grepl("_acc_IQ_qual_socio", file_name)) {
                model_label <- paste0("#", model_index, " Acc ladder: drop ethnicity & marital status")
        } else if (grepl("_acc_IQ_qual_", file_name)) {
                model_label <- paste0("#", model_index, " Acc ladder: sex/age/IQ/qual only")
        } else if (grepl("_acc_core_", file_name)) {
                model_label <- paste0("#", model_index, " Acc ladder: sex/age only")
        } else {
                model_label <- paste0("#", model_index, " ", prior_label, ", ", corr_label, ", ", cut_label,
                                      " (", prevalence_label, ", acc: all)")
        }
        ##
        if (model_index %in% models_of_the_top_set) {
                model_group <- "Top LOO set (within 1.96 SE of #1)"
        } else if (grepl("_lb_CI_", file_name)) {
                model_group <- "Conditional independence (CI)"
        } else if (grepl("_lb_2007_", file_name)) {
                model_group <- "2007 autism definition"
        } else if (grepl("_acc_(IQ_qual|core|none)", file_name)) {
                model_group <- "Accuracy covariate ladder"
        } else if (!grepl("popmed4", file_name)) {
                model_group <- "Separate cut-points"
        } else if (grepl("_prev_(IQ_qual|core|none)", file_name) && !grepl("_prev_IQ_qual_socio", file_name)) {
                model_group <- "Prevalence covariate ladder"
        } else {
                model_group <- "Other pooled cut-point models"
        }
        ##
        elpd_diff <- as.numeric(comparison_of_the_fits[model_index, "elpd_diff"])
        se_diff   <- as.numeric(comparison_of_the_fits[model_index, "se_diff"])
        LOO_summary <- rbind(LOO_summary,
                             data.frame(label     = model_label,
                                        elpd_diff = elpd_diff,
                                        lower     = elpd_diff - 1.96 * se_diff,
                                        upper     = elpd_diff + 1.96 * se_diff,
                                        group     = model_group))
        ##
}
##
groups_of_the_models <- c("Top LOO set (within 1.96 SE of #1)" = "#0072B2",
                          "Other pooled cut-point models"      = "#56B4E9",
                          "Separate cut-points"                = "#E69F00",
                          "Prevalence covariate ladder"        = "#009E73",
                          "Conditional independence (CI)"      = "#CC79A7",
                          "2007 autism definition"             = "#D55E00",
                          "Accuracy covariate ladder"          = "#99000d")
LOO_summary$label <- factor(LOO_summary$label, levels = rev(LOO_summary$label))
LOO_summary$group <- factor(LOO_summary$group, levels = names(groups_of_the_models))
##
##
##
## ---- Plot --------------------------------------------------------------------------------------------------------------------------
##
plot_of_figure_5 <- ggplot(data = LOO_summary, mapping = aes(x = elpd_diff, y = label, colour = group)) +
                    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
                    geom_errorbarh(mapping = aes(xmin = lower, xmax = upper), height = 0.32, linewidth = 0.75) +
                    geom_point(size = 2.6) +
                    scale_colour_manual(values = groups_of_the_models) +
                    labs(x      = "elpd_loo difference vs LOO-best model #1 (+/- 1.96 SE)",
                         y      = NULL,
                         colour = "Model group") +
                    theme_minimal(base_size = 10.5) +
                    theme(axis.title.x     = element_text(face = "bold"),
                          legend.position  = "bottom",
                          legend.title     = element_text(face = "bold"),
                          panel.grid.minor = element_blank()) +
                    guides(colour = guide_legend(ncol = 3))
##
name_of_figure_5 <- "fig_5_APMS_LOO_model_comparison_and_covariate_ladder"
ggsave(filename = file.path(path_of_the_figures_folder, paste0(name_of_figure_5, ".png")),
       plot     = plot_of_figure_5,
       width    = 12.5,
       height   = 8.4,
       dpi      = 300,
       bg       = "white")
ggsave(filename = file.path(path_of_the_figures_folder, paste0(name_of_figure_5, ".pdf")),
       plot     = plot_of_figure_5,
       width    = 12.5,
       height   = 8.4,
       bg       = "white")
##
##
##
## ---- The same plot for the fits with partially pooled covariate effects, and for their prevalences ---------------------------------
##
path_of_the_tables_folder <- file.path(path_of_the_paper_folder, "sensitivity_fits_of_LOO_1")
LOO_of_the_pooled_fits    <- read.delim(file.path(path_of_the_tables_folder, "LOO_of_the_pooled_covariate_effects_fits.tsv"))
prevalences               <- read.delim(file.path(path_of_the_tables_folder, "clinical_estimates_of_the_pooled_covariate_effects_fits.tsv"))
prevalences               <- prevalences[prevalences$test_code == "PREV", ]
##
slopes <- c(unpooled = "Separate", B384_h0.5 = "Local, h = 0.5", Bnorm_h0.5 = "Normal, h = 0.5", B384_h1 = "Local, h = 1")
omegas <- c(poolOm_1 = "Across all four classes", blkOm2 = "Within marginal classes")
LOO_of_the_pooled_fits$group     <- factor(slopes[LOO_of_the_pooled_fits$beta_type], levels = slopes)
LOO_of_the_pooled_fits$label     <- paste0(omegas[LOO_of_the_pooled_fits$omega_type], "   |   LKJ(", LOO_of_the_pooled_fits$lkj_eta, ")   |   ",
                                           LOO_of_the_pooled_fits$group, ifelse(LOO_of_the_pooled_fits$model_id == "M1", " (1)", ""))
LOO_of_the_pooled_fits$label     <- factor(LOO_of_the_pooled_fits$label, levels = rev(LOO_of_the_pooled_fits$label))
LOO_of_the_pooled_fits$elpd_diff <- LOO_of_the_pooled_fits$dELPD_vs_M1
LOO_of_the_pooled_fits$lower     <- LOO_of_the_pooled_fits$dELPD_vs_M1 - 1.96 * LOO_of_the_pooled_fits$dSE_vs_M1
LOO_of_the_pooled_fits$upper     <- LOO_of_the_pooled_fits$dELPD_vs_M1 + 1.96 * LOO_of_the_pooled_fits$dSE_vs_M1
##
plot_of_the_pooled_fits <- plot_of_figure_5 %+% LOO_of_the_pooled_fits +
                           scale_colour_manual(values = c("#0072B2", "#009E73", "#D55E00", "#CC79A7")) +
                           labs(x      = "Difference in elpd from model (1) (+/- 1.96 paired SE)",
                                colour = "Covariate effects") +
                           theme(axis.text.y  = element_text(size = 16),
                                 axis.text.x  = element_text(size = 12),
                                 strip.text   = element_text(size = 12),
                                 panel.spacing.x = unit(1, "lines"),
                                 legend.location = "plot",
                                 legend.text  = element_text(size = 12),
                                 legend.title = element_text(size = 1.5 * 10.5),
                                 axis.title.x = element_text(size = 1.5 * 10.5)) +
                           guides(colour = guide_legend())
##
prevalences$group   <- LOO_of_the_pooled_fits$group[match(prevalences$model_id, LOO_of_the_pooled_fits$model_id)]
prevalences$label   <- LOO_of_the_pooled_fits$label[match(prevalences$model_id, LOO_of_the_pooled_fits$model_id)]
prevalences$outcome <- factor(prevalences$parameter_in_rds,
                              levels = c("prev_A_overall", "prev_B_overall", "pi_11_overall", "Pr_A_given_B_overall", "Pr_B_given_A_overall"),
                              labels = c("ASD", "BPD", "Both", "ASD given BPD", "BPD given ASD"))
prevalences[c("elpd_diff", "lower", "upper")] <- 100 * prevalences[c("median", "cri_low", "cri_high")]
##
plot_of_the_prevalences <- plot_of_the_pooled_fits %+% prevalences +
                           facet_grid(. ~ outcome, scales = "free_x") +
                           labs(x = "Prevalence (%) - posterior median and 95% credible interval")
plot_of_the_prevalences$layers <- plot_of_the_prevalences$layers[-1]   ## (no line at 0)
##
ggsave(filename = file.path(path_of_the_paper_folder, "paper_tables_of_the_locked_baseline", "APMS_marginal_pooling_comparisons.pdf"),
       plot     = plot_of_the_pooled_fits,
       width    = 12.5,
       height   = 8.4,
       bg       = "white")
ggsave(filename = file.path(path_of_the_paper_folder, "paper_tables_of_the_locked_baseline", "APMS_marginal_pooling_prevalences.pdf"),
       plot     = plot_of_the_prevalences,
       width    = 12.5,
       height   = 8.4,
       bg       = "white")
























