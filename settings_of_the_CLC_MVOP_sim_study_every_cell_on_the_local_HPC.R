## The settings of the locked-baseline CLC-MVOP simulation study on the local HPC (2 x 2 factorial of the LOO-best covariate config,
## prevalence covariates all but ethnicity and marital status, accuracy covariates all, each DGM one intact posterior draw of its real fit):
##   DGM_1 = lb_ne_sep_pooledC        (LOO #1, elpd  0.0)   : separate corr LKJ(3,3,3,3), pooled cut-points kappa 50 / SD 1
##   DGM_2 = ladder_prev_IQ_qual_socio (LOO #2, elpd -2.4)  : pooled corr LKJ(1)/LKJ(2)/Beta(2,3), pooled cut-points kappa 50 / SD 1
##   DGM_3 = lb_ne_pc_sepC            (LOO #10, elpd -11.3) : pooled corr LKJ(1)/LKJ(2)/Beta(2,3), separate cut-points
##   DGM_4 = lb_ne_sep_sepC           (LOO #11, elpd -11.5) : separate corr LKJ(3,3,3,3), separate cut-points
## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( CLC_SIM_SCRIPT_DIR = NULL,
                        CLC_SIM_RSCRIPT = NULL,
                        CLC_SIM_N_THREADS = NULL,
                        CLC_SIM_PORT_START = NULL,
                        CLC_SIM_2LC_LIB = NULL,
                        CLC_SIM_MAIN_LIB = NULL)
}

script_dir_use <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_SCRIPT_DIR"]])) inputs[["CLC_SIM_SCRIPT_DIR"]] else (getwd()))
rscript_path <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_RSCRIPT"]])) inputs[["CLC_SIM_RSCRIPT"]] else (file.path(R.home("bin"), "Rscript")))
n_threads <- as.integer((if (exists("inputs") && !is.null(inputs[["CLC_SIM_N_THREADS"]])) inputs[["CLC_SIM_N_THREADS"]] else ("160")))   ## 40 fits x 4 chains = 160 threads (32 left free for desktop)
n_chains_per_worker <- 4
port_start <- as.integer((if (exists("inputs") && !is.null(inputs[["CLC_SIM_PORT_START"]])) inputs[["CLC_SIM_PORT_START"]] else ("11800")))
##
## ---- Real fits (for DGM building and exact 34/34 prior_* parity checks)
file_of_DGM_1 <- "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter2000_no_pooling_LKJ_3_3_3_3_popmed4K50SD1_lb_ne_sep_pooledC_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_MargPrMod_prev_IQ_qual_socio.rds"
file_of_DGM_2 <- "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter2500_popmed4_C_kappa50_SD1_ladder_prev_IQ_qual_socio_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_marginal_priors_modern_prev_IQ_qual_socio.rds"
file_of_DGM_3 <- "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter2000_lb_ne_pc_sepC_PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern_prev_IQ_qual_socio.rds"
file_of_DGM_4 <- "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter2000_no_pooling_LKJ_3_3_3_3_lb_ne_sep_sepC_PrA_2_10_PrBnotA_PrAgivenB_Se_Sp_on_marginal_acc_step_4_ASPD_cells_consent_marginal_priors_modern_prev_IQ_qual_socio.rds"
file_of_weak_prior_ref <- "CLC_MVOP_set1_weak_tightened_modern_free_corr_lbl1LB_real_APMS_N7403_iter2000_popmed4_C_kappa50_SD1_lb_ne_pc_pC_w_SDx1.5_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_marginal_priors_modern_prev_IQ_qual_socio.rds"
##
table_of_the_DGMs <- data.frame(name = c("DGM_1", "DGM_2", "DGM_3", "DGM_4"),
                                fit_file = c(file_of_DGM_1, file_of_DGM_2, file_of_DGM_3, file_of_DGM_4),
                                DGM_file = c("DGM_1_at_the_posterior_medians_not_one_intact_posterior_draw.rds",
                                             "DGM_2_at_the_posterior_medians_not_one_intact_posterior_draw.rds",
                                             "DGM_3_at_the_posterior_medians_not_one_intact_posterior_draw.rds",
                                             "DGM_4_at_the_posterior_medians_not_one_intact_posterior_draw.rds"),   ## (every DGM = the raw posterior medians of its BayesMVP real fit, MetaOrdDTA's way)
                                stringsAsFactors = FALSE)
sample_sizes <- c(500, 7500)   ## (N 500 and 7500, the N 7500 pilots first; N 3000 dropped)
verification_fractions <- c(0.10, 0.50)
verification_fractions_with_no_top_up <- c(0.10)
scale_of_the_APMS_probability <- 1
n_copies_of_the_population_for_the_top_up <- 10
##
## ---- Fitted models (4 CLC 2x2 + 2LCcorr/2LCCI + GSdep/GSCI + BRdep)
table_of_the_models <- data.frame(model = c("CLC_sepCorr_poolCut", "CLC_poolCorr_poolCut", "CLC_poolCorr_sepCut", "CLC_sepCorr_sepCut",
                                            "2LCcorr", "2LCCI", "GSdep", "GSCI", "BRdep", "CLC_poolCorr_poolCut_LKJ2_4_B23"),
                                  runner = c("CLC", "CLC", "CLC", "CLC",
                                             "2LC", "2LC", "CLC", "CLC", "CLC", "CLC"),
                                  settings_of_the_model = c("APMS_POOL_CORR=0 APMS_POOL_CUTPOINTS=1",
                                                            "APMS_POOL_CORR=1 APMS_POOL_CUTPOINTS=1 APMS_PRIOR_LKJ_GLOBAL=1 APMS_PRIOR_LKJ_DEPARTURE=2 APMS_PRIOR_LAMBDA_SHAPES=2:3",
                                                            "APMS_POOL_CORR=1 APMS_POOL_CUTPOINTS=0 APMS_PRIOR_LKJ_GLOBAL=1 APMS_PRIOR_LKJ_DEPARTURE=2 APMS_PRIOR_LAMBDA_SHAPES=2:3",
                                                            "APMS_POOL_CORR=0 APMS_POOL_CUTPOINTS=0",
                                                            paste0("APMS_2LC_CI=0 APMS_2LC_PREVALENCE_REGRESSION=1 APMS_2LC_OTHER_CONDITION_COVARIATES=0 APMS_FROZEN_LIBRARY=", (if (exists("inputs") && !is.null(inputs[["CLC_SIM_2LC_LIB"]])) inputs[["CLC_SIM_2LC_LIB"]] else (.libPaths()[1])), " R_LIBS_SITE=", (if (exists("inputs") && !is.null(inputs[["CLC_SIM_2LC_LIB"]])) inputs[["CLC_SIM_2LC_LIB"]] else (.libPaths()[1]))),
                                                            paste0("APMS_2LC_CI=1 APMS_2LC_PREVALENCE_REGRESSION=1 APMS_2LC_OTHER_CONDITION_COVARIATES=0 APMS_FROZEN_LIBRARY=", (if (exists("inputs") && !is.null(inputs[["CLC_SIM_2LC_LIB"]])) inputs[["CLC_SIM_2LC_LIB"]] else (.libPaths()[1])), " R_LIBS_SITE=", (if (exists("inputs") && !is.null(inputs[["CLC_SIM_2LC_LIB"]])) inputs[["CLC_SIM_2LC_LIB"]] else (.libPaths()[1]))),
                                                            ## (the 2LC models load the library whose LC_MVOP_cpp_skeleton.stan has the prevalence regression and takes
                                                            ##  -1 for a missing reference test; the T5 library's LC_MVOP_cpp_skeleton.stan has neither)
                                                            "APMS_POOL_CORR=0 APMS_POOL_CUTPOINTS=1 APMS_LABEL_CONSTRAINT=0 APMS_PERFECT_REFERENCES=2",
                                                            "APMS_POOL_CORR=0 APMS_POOL_CUTPOINTS=1 APMS_LABEL_CONSTRAINT=0 APMS_PERFECT_REFERENCES=1",
                                                            "APMS_POOL_CORR=0 APMS_POOL_CUTPOINTS=1 APMS_BINARY_REFERENCES=2",
                                                            "APMS_POOL_CORR=1 APMS_POOL_CUTPOINTS=1 APMS_PRIOR_LKJ_GLOBAL=2 APMS_PRIOR_LKJ_DEPARTURE=4 APMS_PRIOR_LAMBDA_SHAPES=2:3"),
                                  ## (each model is fitted only on its own DGM: the 4 CLC models on the DGM of their own real fit, the
                                  ##  comparators, which have no DGM of their own, on DGM_1, the LOO-best fit)
                                  DGM_of_the_model = c("DGM_1", "DGM_2", "DGM_3", "DGM_4",
                                                       "DGM_1", "DGM_1", "DGM_1", "DGM_1", "DGM_1", "DGM_2_LKJ2_4_B23"),   ## (its own DGM, from its own real fit, once made)
                                  check_the_priors = c(TRUE, TRUE, TRUE, TRUE,
                                                       FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
                                  tests_of_the_ordinal_slots = c("1,2,3,4", "1,2,3,4", "1,2,3,4", "1,2,3,4",
                                                                 "1,2,3,4", "1,2,3,4", "3,4", "3,4", "3,4", "1,2,3,4"),
                                  stringsAsFactors = FALSE)
##
## ---- Prior sets (clinical = SDx1, weak = SDx1.5; prior-ref fits hold all 6 locked hyperpriors)
table_of_the_prior_sets <- data.frame(prior_set = c("clin", "weak"),
                                      settings_of_the_prior_set = c("APMS_FIT_NUMBER=6 APMS_PRIOR_A_95=2:10 APMS_SE_SP_PRIOR_SD_MULTIPLIER=1",
                                                                    "APMS_FIT_NUMBER=10 APMS_PRIOR_A_95=2:10 APMS_SE_SP_PRIOR_SD_MULTIPLIER=1.5 APMS_PRIOR_LKJ_GLOBAL=1 APMS_PRIOR_LKJ_DEPARTURE=2 APMS_PRIOR_LAMBDA_SHAPES=2:3"),
                                      ## (the default priors)
                                      fit_of_the_prior_set = c(file_of_DGM_2, file_of_weak_prior_ref),
                                      stringsAsFactors = FALSE)
##
## ---- Locked baseline hyperpriors and winning covariate configuration (prev = all but eth/mar, acc = all)
main_library <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_MAIN_LIB"]])) inputs[["CLC_SIM_MAIN_LIB"]] else (.libPaths()[1]))
settings_of_every_fit <- c("APMS_SE_SP_ON_MARGINAL=1",
                           "APMS_MARGINAL_PRIORS_MODERN=1",
                           "APMS_FULL_ASPD_STRATA=1",
                           "APMS_CONSENT_ON_PREVALENCE=1",
                           "APMS_PREVALENCE_COVARIATES=3",
                           "APMS_PRIOR_LKJ=3,3,3,3",
                           "APMS_PRIOR_KAPPA_MEDIAN=50",
                           "APMS_PRIOR_KAPPA_SD=1",
                           "APMS_TIME_THE_LAYOUT_CHOICE=0",
                           "APMS_PRIOR_ONLY=0",
                           "APMS_SAVE_LOG_LIK=0",
                           "APMS_LABEL_CONSTRAINT=1",
                           "APMS_REORDER=1",
                           paste0("APMS_FROZEN_LIBRARY=", main_library),
                           paste0("APMS_LIBRARY_BEFORE_THE_FROZEN_ONE=", main_library),
                           paste0("R_LIBS_SITE=", main_library))
rm(main_library, file_of_DGM_1, file_of_DGM_2, file_of_DGM_3, file_of_DGM_4, file_of_weak_prior_ref)
##
## ---- Pilot settings (15 seeds per cell, 500 sampling iterations x 4 chains)
n_pilot_seeds <- list("500" = 15L, "3000" = 15L, "7500" = 15L)
n_iter_of_the_pilot <- 500
adapt_delta_first <- 0.80
learning_rate_first <- 0.05
adapt_delta_of_the_fix <- 0.95
learning_rate_of_the_fix <- 0.025
max_share_dropped <- 0.10
##
## ---- Gate and MCSE stopping rules
max_n_iter <- 5000
min_ESS_aimed_at_of_each_N <- list("500" = 500, "3000" = 100, "7500" = 100)   ## (the min ESS gate of a fit: 500 at N 500, 100 at N 7500)
max_Rhat <- 1.05
max_percent_divergent <- 1
MCSE_target <- 0.50   ## (the MCSE of the RMSE aimed at first: the max of the jackknife MCSEs of the Se, Sp and prevalence sets, the Se and Sp at the clinical bands only; a top-up towards 0.25 only once every cell is at 0.50)
min_runs_needed <- 30
first_seed_of_the_main_run <- 1001
n_seeds_per_cell <- 8000
