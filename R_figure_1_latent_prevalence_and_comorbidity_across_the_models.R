##
## ---- Figure 1: latent prevalence and comorbidity of autism and BPD across the models -----------------------------------------------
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
##
##
## ---- The ranked fits and the label of each one -------------------------------------------------------------------------------------
##
ranking_of_the_fits <- readRDS(path_of_the_ranking_of_the_fits)
files_of_the_fits   <- ranking_of_the_fits$files_of_every_fit
paths_of_the_fits   <- ifelse(file.exists(files_of_the_fits),
                              files_of_the_fits,
                              file.path(path_of_the_fits_folder, basename(files_of_the_fits)))
n_models            <- length(paths_of_the_fits)
##
label_of_each_model <- c()
for (model_index in 1:n_models) {
        ##
        file_name <- basename(paths_of_the_fits[model_index])
        ##
        if (grepl("set1_weak", file_name)) prior_label <- "Weak (SDx1.5)" else prior_label <- "Clin"
        if (grepl("no_pooling", file_name)) corr_label <- "SepCorr (LKJ 6)"
        if (!grepl("no_pooling", file_name)) corr_label <- "PoolCorr (LKJ 3/3)"
        if (grepl("popmed4", file_name)) cut_label <- "PoolCut" else cut_label <- "SepCut"
        ##
        if (grepl("_lb_ne_|_prev_IQ_qual_socio", file_name)) {
                prevalence_label <- "no eth/mar"
        } else if (grepl("_prev_IQ_qual_", file_name)) {
                prevalence_label <- "prev: sex/age/IQ/qual"
        } else if (grepl("_prev_core_", file_name)) {
                prevalence_label <- "prev: sex/age only"
        } else if (grepl("_prev_none_", file_name)) {
                prevalence_label <- "prev: consent only"
        } else {
                prevalence_label <- "all prev"
        }
        ##
        if (grepl("_lb_CI_", file_name)) {
                model_label <- "Conditional independence (CI)"
        } else if (grepl("_lb_2007_", file_name)) {
                model_label <- "2007 autism definition"
        } else if (grepl("_lb_PopSe_", file_name)) {
                model_label <- "Rate-informed Se priors"
        } else {
                model_label <- paste0(prior_label, ", ", corr_label, ", ", cut_label, " (", prevalence_label, ")")
        }
        label_of_each_model[model_index] <- paste0("LOO #", model_index, ": ", model_label)
        ##
}
##
##
##
## ---- The models shown: the top 5 by LOO, the structural sensitivity fits and the gold-standard comparators -------------------------
##
is_a_clinical_set <- !grepl("set1_weak", paths_of_the_fits)
has_no_eth_or_mar <- grepl("_lb_ne_|_prev_IQ_qual_socio", paths_of_the_fits)
##
index_of_sep_cut_pooled_corr   <- which(!grepl("popmed4", paths_of_the_fits) & is_a_clinical_set &
                                        !grepl("no_pooling", paths_of_the_fits) & has_no_eth_or_mar)[1]
index_of_sep_cut_separate_corr <- which(!grepl("popmed4", paths_of_the_fits) & is_a_clinical_set &
                                        grepl("no_pooling", paths_of_the_fits) & has_no_eth_or_mar)[1]
index_of_CI                    <- which(grepl("_lb_CI_", paths_of_the_fits))[1]
index_of_2007                  <- which(grepl("_lb_2007_", paths_of_the_fits))[1]
index_of_the_structural_fits   <- unique(na.omit(c(index_of_sep_cut_pooled_corr,
                                                   index_of_sep_cut_separate_corr,
                                                   index_of_CI,
                                                   index_of_2007)))
##
models_shown <- data.frame()
for (model_index in 1:min(5, n_models)) {
        models_shown <- rbind(models_shown, data.frame(path   = paths_of_the_fits[model_index],
                                                       label  = label_of_each_model[model_index],
                                                       family = "Top 5 LOO models"))
}
for (model_index in index_of_the_structural_fits) {
        models_shown <- rbind(models_shown, data.frame(path   = paths_of_the_fits[model_index],
                                                       label  = label_of_each_model[model_index],
                                                       family = "Structural sensitivity"))
}
##
gold_standard_fits <- list(c("lb_GS7_dep", "Gold Standard: ADOS-4 >= 7, SCID-II >= 5"),
                           c("lb_GS10_dep", "Gold Standard: ADOS-4 >= 10, SCID-II >= 5"))
for (gold_standard_fit in gold_standard_fits) {
        ##
        candidate_files <- list.files(path_of_the_fits_folder,
                                      pattern    = paste0("_", gold_standard_fit[1], "_.*[.]rds$"),
                                      full.names = TRUE)
        files_that_are_not_fits <- "_draws[.]rds$|_loo[.]rds$|_marginal_loo|_s[78][0-9]{4}_|_report"
        candidate_files <- candidate_files[!grepl(files_that_are_not_fits, candidate_files)]
        if (length(candidate_files) > 0) {
                newest_file  <- candidate_files[order(file.mtime(candidate_files), decreasing = TRUE)][1]
                models_shown <- rbind(models_shown, data.frame(path   = newest_file,
                                                               label  = gold_standard_fit[2],
                                                               family = "Gold-standard comparator"))
        }
        ##
}
##
##
##
## ---- Posterior medians and 95% CrIs of the five latent prevalences of each model shown ---------------------------------------------
##
prevalences_shown <- c("Pr(Autism) (%)"       = "prev_A_overall",
                       "Pr(BPD) (%)"          = "prev_B_overall",
                       "Pr(Both) (%)"         = "pi_11_overall",
                       "Pr(Autism | BPD) (%)" = "Pr_A_given_B_overall",
                       "Pr(BPD | Autism) (%)" = "Pr_B_given_A_overall")
##
prevalence_summary <- data.frame()
for (shown_index in 1:nrow(models_shown)) {
        ##
        fit <- readRDS(models_shown$path[shown_index])
        summary_of_the_fit <- as.data.frame(fit$summary_generated_quantities, check.names = FALSE)
        ##
        for (panel_label in names(prevalences_shown)) {
                row_index <- which(summary_of_the_fit$parameter == prevalences_shown[[panel_label]])[1]
                prevalence_summary <- rbind(prevalence_summary,
                                            data.frame(model  = models_shown$label[shown_index],
                                                       family = models_shown$family[shown_index],
                                                       panel  = panel_label,
                                                       median = 100 * summary_of_the_fit[row_index, "50%"],
                                                       lower  = 100 * summary_of_the_fit[row_index, "2.5%"],
                                                       upper  = 100 * summary_of_the_fit[row_index, "97.5%"]))
        }
        ##
}
prevalence_summary$panel  <- factor(prevalence_summary$panel, levels = names(prevalences_shown))
prevalence_summary$model  <- factor(prevalence_summary$model, levels = rev(unique(prevalence_summary$model)))
prevalence_summary$family <- factor(prevalence_summary$family,
                                    levels = c("Top 5 LOO models",
                                               "Structural sensitivity",
                                               "Gold-standard comparator"))
##
medians_of_model_1 <- prevalence_summary[prevalence_summary$model == label_of_each_model[1], c("panel", "median")]
##
##
##
## ---- Plot --------------------------------------------------------------------------------------------------------------------------
##
colours_of_the_families <- c("Top 5 LOO models"         = "#0072B2",
                             "Structural sensitivity"   = "#E69F00",
                             "Gold-standard comparator" = "#D55E00")
##
plot_of_figure_1 <- ggplot(data = prevalence_summary, mapping = aes(x = median, y = model, colour = family)) +
                    geom_vline(data = medians_of_model_1, mapping = aes(xintercept = median),
                               linetype = "dashed", colour = "#5698c6", linewidth = 0.55) +
                    geom_errorbarh(mapping = aes(xmin = lower, xmax = upper), height = 0.25, linewidth = 0.75) +
                    geom_point(size = 2.6) +
                    facet_wrap(~ panel, scales = "free_x", nrow = 1) +
                    scale_colour_manual(values = colours_of_the_families) +
                    labs(x      = "Posterior estimate (%)",
                         y      = NULL,
                         colour = "Model family") +
                    theme_minimal(base_size = 11) +
                    theme(strip.background = element_rect(fill = "grey94", colour = NA),
                          strip.text       = element_text(face = "bold", size = 10.5),
                          axis.title.x     = element_text(face = "bold", margin = margin(t = 6)),
                          legend.position  = "bottom",
                          legend.title     = element_text(face = "bold"),
                          panel.spacing    = unit(1.2, "lines"),
                          panel.grid.minor = element_blank())
##
ggsave(filename = file.path(path_of_the_figures_folder, "fig_1_APMS_prevalence_and_comorbidity_sensitivity.png"),
       plot     = plot_of_figure_1,
       width    = 15.5,
       height   = 5.5,
       dpi      = 300,
       bg       = "white")
ggsave(filename = file.path(path_of_the_figures_folder, "fig_1_APMS_prevalence_and_comorbidity_sensitivity.pdf"),
       plot     = plot_of_figure_1,
       width    = 15.5,
       height   = 5.5,
       bg       = "white")
























