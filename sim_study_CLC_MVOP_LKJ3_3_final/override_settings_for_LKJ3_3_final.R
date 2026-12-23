## The settings of the simulation study of the paper: settings_of_the_CLC_MVOP_sim_study_every_cell_on_the_local_HPC.R with the DGMs
## below, LKJ(3) shared and LKJ(3) departure correlations with Beta(2, 3) weights (partially pooled correlations) and LKJ(6)
## correlations in each class (separate correlations):
##   DGM_1: CLC-MVOP-pCor-pCut
##   DGM_2: CLC-MVOP-sCor-pCut
##   DGM_3: CLC-MVOP-pCor-sCut
##   DGM_4: CLC-MVOP-sCor-sCut
##   DGM_5: 2LC-MVOP-CD
##   DGM_6: 2LC-MVOP-CI
source(file.path(getwd(), "settings_of_the_CLC_MVOP_sim_study_every_cell_on_the_local_HPC.R"), local = TRUE)

file_of_DGM_1 <- "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1250_chains32_popmed4K50SD1_ladder_prev_IQ_qual_socio_LKJ3_3_B23_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_MargPrMod_prev_IQ_qual_socio.rds"
file_of_DGM_2 <- "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter2500_no_pooling_LKJ_6_6_6_6_popmed4K50SD1_lb_ne_sep_pooledC_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_MargPrMod_prev_IQ_qual_socio.rds"
file_of_DGM_3 <- "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter2500_lb_ne_pc_sepC_LKJ3_3_B23_PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern_prev_IQ_qual_socio.rds"
file_of_DGM_4 <- "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter2500_no_pooling_LKJ_6_6_6_6_lb_ne_sep_sepC_PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern_prev_IQ_qual_socio.rds"
file_of_weak_prior_ref <- "CLC_MVOP_set1_weak_tightened_modern_free_corr_lbl1LB_real_APMS_N7403_iter2500_popmed4K50SD1_lb_ne_pc_pC_w_LKJ3_3_B23_SDx1.5_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_MargPrMod_prev_IQ_qual_socio.rds"

table_of_the_DGMs$fit_file <- c(file_of_DGM_1, file_of_DGM_2, file_of_DGM_3, file_of_DGM_4)
table_of_the_DGMs$DGM_file <- c("DGM_1_one_intact_posterior_draw.rds",
                                "DGM_2_one_intact_posterior_draw.rds",
                                "DGM_3_one_intact_posterior_draw.rds",
                                "DGM_4_one_intact_posterior_draw.rds")
## (the real fit with the weak priors of each DGM's model, against which the priors of each fit with weak priors are checked)
table_of_the_DGMs$weak_fit_file <- c("CLC_MVOP_set1_weak_tightened_modern_free_corr_lbl1LB_real_APMS_N7403_iter2500_popmed4K50SD1_lb_ne_pc_pC_w_LKJ3_3_B23_SDx1.5_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_MargPrMod_prev_IQ_qual_socio.rds",
                                     "CLC_MVOP_set1_weak_tightened_modern_free_corr_lbl1LB_real_APMS_N7403_iter2500_no_pooling_LKJ_6_6_6_6_popmed4K50SD1_lb_ne_sp_pC_w_SDx1.5_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc4_ASPDcells_consent_MargPrMod_prev_IQ_qual_socio.rds",
                                     "CLC_MVOP_set1_weak_tightened_modern_free_corr_lbl1LB_real_APMS_N7403_iter2500_lb_ne_pc_sC_w_LKJ3_3_B23_SDx1.5_PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern_prev_IQ_qual_socio.rds",
                                     "CLC_MVOP_set1_weak_tightened_modern_free_corr_lbl1LB_real_APMS_N7403_iter2500_no_pooling_LKJ_6_6_6_6_lb_ne_sp_sC_w_SDx1.5_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_marginal_priors_modern_prev_IQ_qual_socio.rds")
table_of_the_models <- table_of_the_models[table_of_the_models$model != "CLC_poolCorr_poolCut_LKJ2_4_B23", ]
table_of_the_models$settings_of_the_model <- gsub("APMS_PRIOR_LKJ_GLOBAL=1 APMS_PRIOR_LKJ_DEPARTURE=2", "APMS_PRIOR_LKJ_GLOBAL=3 APMS_PRIOR_LKJ_DEPARTURE=3", table_of_the_models$settings_of_the_model)
## 2LC models take priors from DGM_2 (separate LKJ(6,6,6,6) -> 2 x 2 LKJ(7))
table_of_the_models$fit_of_the_clin_priors <- ifelse(table_of_the_models$runner == "2LC", file_of_DGM_2, NA)
table_of_the_models$fit_of_the_weak_priors <- ifelse(table_of_the_models$runner == "2LC", table_of_the_DGMs$weak_fit_file[2], NA)
## Add DGMs 5 and 6 (independent conditions given strata/covariates, from paired 2LC fits)
table_of_the_DGMs <- rbind(table_of_the_DGMs, data.frame(name = c("DGM_5", "DGM_6"), fit_file = file_of_DGM_1,
                                                         DGM_file = c("DGM_5_from_its_two_2LC_fits.rds", "DGM_6_from_its_two_2LC_fits.rds"),
                                                         weak_fit_file = table_of_the_DGMs$weak_fit_file[1], stringsAsFactors = FALSE))
## Fit all 6 main-grid models across DGMs 1 to 6, each with its own real-fit priors
table_of_the_models$DGM_of_the_model[table_of_the_models$model %in% c("CLC_sepCorr_poolCut", "CLC_poolCorr_poolCut", "CLC_poolCorr_sepCut", "CLC_sepCorr_sepCut", "2LCcorr", "2LCCI")] <- "DGM_1,DGM_2,DGM_3,DGM_4,DGM_5,DGM_6"
table_of_the_models$fit_of_the_clin_priors[table_of_the_models$model == "CLC_poolCorr_poolCut"] <- file_of_DGM_1
table_of_the_models$fit_of_the_weak_priors[table_of_the_models$model == "CLC_poolCorr_poolCut"] <- table_of_the_DGMs$weak_fit_file[1]
table_of_the_models$fit_of_the_clin_priors[table_of_the_models$model == "CLC_sepCorr_poolCut"] <- file_of_DGM_2
table_of_the_models$fit_of_the_weak_priors[table_of_the_models$model == "CLC_sepCorr_poolCut"] <- table_of_the_DGMs$weak_fit_file[2]
table_of_the_models$fit_of_the_clin_priors[table_of_the_models$model == "CLC_poolCorr_sepCut"] <- file_of_DGM_3
table_of_the_models$fit_of_the_weak_priors[table_of_the_models$model == "CLC_poolCorr_sepCut"] <- table_of_the_DGMs$weak_fit_file[3]
table_of_the_models$fit_of_the_clin_priors[table_of_the_models$model == "CLC_sepCorr_sepCut"] <- file_of_DGM_4
table_of_the_models$fit_of_the_weak_priors[table_of_the_models$model == "CLC_sepCorr_sepCut"] <- table_of_the_DGMs$weak_fit_file[4]

table_of_the_prior_sets$settings_of_the_prior_set <- gsub("APMS_PRIOR_LKJ_GLOBAL=1 APMS_PRIOR_LKJ_DEPARTURE=2", "APMS_PRIOR_LKJ_GLOBAL=3 APMS_PRIOR_LKJ_DEPARTURE=3", table_of_the_prior_sets$settings_of_the_prior_set)
table_of_the_prior_sets$fit_of_the_prior_set <- c(file_of_DGM_1, file_of_weak_prior_ref)
settings_of_every_fit <- sub("^APMS_PRIOR_LKJ=3,3,3,3$", "APMS_PRIOR_LKJ=6,6,6,6", settings_of_every_fit)
port_start <- 12800
max_n_iter <- 10000
MCSE_target <- 0.25   ## max of the jackknife MCSEs across clinical-band Se, Sp, and prevalence sets
rm(file_of_DGM_1, file_of_DGM_2, file_of_DGM_3, file_of_DGM_4, file_of_weak_prior_ref)
