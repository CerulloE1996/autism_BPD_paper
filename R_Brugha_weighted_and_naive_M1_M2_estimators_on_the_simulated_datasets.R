#### -------------------------------------------------------------------------------------
#### R_Brugha_weighted_and_naive_M1_M2_estimators_on_the_simulated_datasets.R
####
#### Brugha et al (2011)'s design-weighted estimator, and the naive estimators M1 and M2 (fn_eval_naive_M1_M2,
#### R_fn_sim_CLC_v11_BayesMVP.R), on the simulated datasets of the CLC-MVOP simulation study, scored by fn_metrics
#### (CLC_MVOP_sim_helpers.R) against the same population truth as the models: RMSE, bias and coverage at each DGM x N x V.
####
#### Brugha: the ADOS-4 is taken as perfect, the phase-two cases are weighted back to the population by their probability of
#### having the reference, and a consenting person the phase-two weights do not represent (probability of selection 0) is a
#### non-case. The probability is the one fn_draw_the_APMS_2007_phase_two
#### (R_fn_simulate_CLC_MVOP_data.R) used: consent x (pmin(1, k p) + (1 - pmin(1, k p)) u) x 630/849 x the share of the
#### 630 interviews with that reference (604 + 13 = 617 ADOS-4, 604 + 2 = 606 SCID-II, 604 both), p from
#### fn_APMS_2007_phase_two_probability_of_selection (R_fn_simulate_CLC_MVOP_data.R). As Brugha's weights also took account of
#### non-response, the people who did not consent to recontact are represented by those who did (one weighting class): the
#### prevalences are over the phase-one weight of the consenting people. Interval: Wald, from the two-phase variance (Sarndal,
#### Swensson and Wretman 1992, section 9.3), so that it covers the population truth: the phase-one draw of the N people from the
#### population plus their phase-two selection (Poisson sampling, as fn_draw_the_APMS_2007_phase_two draws it), linearised for
#### Pr(A | B) and Pr(B | A).
####
#### M1 and M2: fn_eval_naive_M1_M2 as it is, on the people who completed both screens (ver = both references), at AQ-20 >= 10
#### and BPD screen >= 5; interval: 2.5% and 97.5% percentiles of a bootstrap of those people. A draw where fn_eval_naive_M1_M2
#### would put 0.5 for a sensitivity or specificity (no reference-positive or no reference-negative person with both
#### references) is undefined. Every undefined estimate (of any estimator) is counted in n_undefined beside its metrics, and
#### coverage_over_every_seed counts its interval as missing the truth.
####
#### Cut-offs (category = score + 1, R_bridge_APMS_2007.R): ADOS-4 >= 7 and SCID-II >= 5, the binary references of the
#### simulation fits (bin_cutoffs, CLC_MVOP_sim_helpers.R); AQ-20 >= 10 and BPD screen >= 5, the clinical cut-offs.
####
#### Datasets: the 24 DGM x N x V settings of the paper's tables (value_MCSE_star_and_crosses_of_every_cell_for_the_paper_tables.csv),
#### and in each, every seed of a kept fit of the paper's models (main seeds from first_seed_of_the_main_run = 1001,
#### settings_of_the_CLC_MVOP_sim_study_every_cell_on_the_local_HPC.R; passing pilot seeds from 1, pooled into the main
#### settings), found as R_table_the_CLC_MVOP_sim_results_for_the_paper.R finds and pools them, and
#### kept by the strict three-ESS decision below (files_of_the_kept_fits); each dataset made again by
#### fn_make_the_dataset_of_a_seed (CLC_MVOP_sim_helpers.R, the seed streams of the fits) into estimators_dir.
#### -------------------------------------------------------------------------------------

## ---- The inputs: run from the folder of the repository. The simulation folder (DGMs and results files) is only read
inputs <- list(folder_of_the_scripts = getwd(),
               folder_of_the_simulation_study = file.path(getwd(), "sim_study_CLC_MVOP_LKJ3_3_final"),
               folder_of_the_estimators = file.path(getwd(), "Brugha_and_naive_estimators_on_the_CLC_sim_datasets"),
               file_of_the_three_ESS_measures_of_the_sim_fits = file.path(getwd(), "sim_study_CLC_MVOP_LKJ3_3_final",
                                                                          "three_ESS_measures_of_the_sim_fits.csv"))
script_dir_use <- inputs$folder_of_the_scripts
output_dir <- inputs$folder_of_the_simulation_study
estimators_dir <- inputs$folder_of_the_estimators
if (!dir.exists(paths = estimators_dir)) dir.create(path = estimators_dir)

source( file = file.path(script_dir_use, "R_fn_simulate_CLC_MVOP_data.R"))
source( file = file.path(script_dir_use, "CLC_MVOP_sim_helpers.R"))
source( file = file.path(script_dir_use, "R_fn_sim_CLC_v11_BayesMVP.R"))

DGMs <- readRDS(file = file.path(output_dir, "DGMs_of_the_CLC_MVOP_sim_study.rds"))
paper_tables <- read.csv(file = file.path(script_dir_use, "sim_study_CLC_MVOP_LKJ3_3_final", "value_MCSE_star_and_crosses_of_every_cell_for_the_paper_tables.csv"))
cells_of_the_paper_tables <- sort(unique(paste0(paper_tables$DGM, "_N", paper_tables$N, "_", paper_tables$V)))
models_of_the_paper_tables <- unique(paper_tables$model)

## ---- The strict saved decision of every fit, the same for pilot and main fits (it replaces the pilot-only rule of
##      max_Rhat under 1.25): a verified_pass row of the three-ESS audit of the saved fits, kept TRUE, the smallest of its
##      bulk ESS, tail ESS and ESS of the squared deviations above its threshold, that threshold the one of its N
##      (min_ESS_aimed_at_of_each_N, settings_of_the_CLC_MVOP_sim_study_every_cell_on_the_local_HPC.R: 500 at N 500, 100 at
##      N 7500), max_Rhat at most 1.05 and percent_divergent at most 1 (same file). The saved RDS gates hold the bulk
##      minimum only, so the three minima come from the audit.
three_ESS_file <- inputs[["file_of_the_three_ESS_measures_of_the_sim_fits"]]
if (is.null(three_ESS_file) || !file.exists(three_ESS_file)) stop("inputs$file_of_the_three_ESS_measures_of_the_sim_fits must name the three-ESS audit of the saved sim fits")
three_ESS <- read.csv(file = three_ESS_file, stringsAsFactors = FALSE)
N_of_each_audit_row <- sub(pattern = "^.*_N([0-9]+)_V[0-9]+_.*$", replacement = "\\1", x = three_ESS$cell)
threshold_of_each_N <- c("500" = 500, "7500" = 100)
min_of_the_three_ESS <- pmin(three_ESS$bulk, three_ESS$tail, three_ESS$sd)
fit_passes <- (three_ESS$status == "verified_pass") & (three_ESS$kept %in% TRUE) &
              (three_ESS$threshold == threshold_of_each_N[N_of_each_audit_row]) &
              is.finite(min_of_the_three_ESS) & (min_of_the_three_ESS > three_ESS$threshold) &
              is.finite(three_ESS$max_Rhat) & (three_ESS$max_Rhat <= 1.05) &
              is.finite(three_ESS$percent_divergent) & (three_ESS$percent_divergent <= 1)
fit_passes[is.na(fit_passes)] <- FALSE
files_of_the_kept_fits <- unique(three_ESS$file[fit_passes])

ref_thr_cat <- c(7L, 5L) + 1L        ## (ADOS-4 >= 7, SCID-II >= 5; category = score + 1)
clinical_thr_A <- 10L                ## (AQ-20 >= 10; fn_eval_naive_M1_M2 adds the 1)
clinical_thr_B <- 5L                 ## (BPD screen >= 5)
estimands <- c("prev_A_overall", "prev_B_overall", "pi_11_overall", "Pr_A_given_B_overall", "Pr_B_given_A_overall")
n_bootstrap <- 1000L
seed_of_the_bootstraps <- 90000000L

#### -------------------------------------------------------------------------------------
#### The kept fits of every cell, as in R_table_the_CLC_MVOP_sim_results_for_the_paper.R; the seeds of the kept fits are then pooled by
#### DGM x N x V
#### -------------------------------------------------------------------------------------
include_pilots <- FALSE
allowed_Ns <- c(500, 7500)
metrics_files <- list.files(path = output_dir, pattern = "^metrics_of_.+_N[0-9]+_V[0-9]+_.+_it[0-9]+_AD[0-9.]+_LR[0-9.]+[.]csv$", full.names = TRUE)
if (!include_pilots) metrics_files <- metrics_files[!grepl(pattern = "^metrics_of_pilot_", x = basename(metrics_files))]
stem_list <- sub(pattern = "^metrics_of_", replacement = "", x = sub(pattern = "[.]csv$", replacement = "", x = basename(metrics_files)))
if (include_pilots) {
  pilot_rds <- list.files(path = output_dir, pattern = "^seed_[0-9]+_pilot_.+_N[0-9]+_V[0-9]+_.+_it[0-9]+_AD[0-9.]+_LR[0-9.]+_results_list[.]RDS$", full.names = TRUE)
  pilot_stems <- unique(sub(pattern = "^seed_[0-9]+_", replacement = "", x = sub(pattern = "_results_list[.]RDS$", replacement = "", x = basename(pilot_rds))))
  stem_list <- unique(c(stem_list, pilot_stems))
}
if (length(stem_list) == 0L) stop(paste0("No metrics_of_*.csv or pilot results_list.RDS files found in ", output_dir))
seeds_of_each_cell <- list()
for (stem in stem_list) {
  mf <- file.path(output_dir, paste0("metrics_of_", stem, ".csv"))
  is_pilot_stem <- grepl(pattern = "^pilot_", x = stem)
  stem_cell <- sub(pattern = "^pilot_", replacement = "", x = stem)
  parts <- regmatches(x = stem_cell, m = regexec(pattern = "^(.+)_N([0-9]+)_V([0-9]+)_(.+)_(clin|weak)_it([0-9]+)_AD([0-9.]+)_LR([0-9.]+)$", text = stem_cell))[[1]]
  if (length(parts) != 9L) next
  if ((length(allowed_Ns) > 0L) && !(as.integer(parts[3]) %in% allowed_Ns)) next
  rds_files <- sort(list.files(path = output_dir, pattern = paste0("^seed_[0-9]+_", gsub(pattern = "[.]", replacement = "[.]", x = stem), "_results_list[.]RDS$"), full.names = TRUE))
  if (!is_pilot_stem) {
    ## (mirror check_MCSE_status_CLC in CLC_MVOP_sim_helpers.R so realised/sample-expected truths pool the exact same
    ##  passing main + passing pilot + passing prior-iter main seeds as metrics_of_<stem>.csv, deduplicated by seed)
    cell_prefix <- sub(pattern = "_it[0-9]+_AD[0-9.]+_LR[0-9.]+$", replacement = "", x = stem)
    ad_lr_suffix <- sub(pattern = "^.*(_AD[0-9.]+_LR[0-9.]+)$", replacement = "\\1", x = stem)
    pat_p_same <- paste0("^seed_[0-9]+_pilot_", gsub(pattern = "[.]", replacement = "[.]", x = cell_prefix), "_it[0-9]+", gsub(pattern = "[.]", replacement = "[.]", x = ad_lr_suffix), "_results_list[.]RDS$")
    pat_p_any  <- paste0("^seed_[0-9]+_pilot_", gsub(pattern = "[.]", replacement = "[.]", x = cell_prefix), "_it[0-9]+_AD[0-9.]+_LR[0-9.]+_results_list[.]RDS$")
    pat_m_any  <- paste0("^seed_[0-9]+_", gsub(pattern = "[.]", replacement = "[.]", x = cell_prefix), "_it[0-9]+_AD[0-9.]+_LR[0-9.]+_results_list[.]RDS$")
    extra_rds <- setdiff(unique(c(sort(list.files(path = output_dir, pattern = pat_p_same, full.names = TRUE)),
                                  sort(list.files(path = output_dir, pattern = pat_p_any,  full.names = TRUE)),
                                  sort(list.files(path = output_dir, pattern = pat_m_any,  full.names = TRUE)))), rds_files)
    rds_files <- c(rds_files, extra_rds)
  }
  est_rds <- NULL
  mtime_val <- if (file.exists(mf)) as.numeric(file.info(mf)$mtime) else if (length(rds_files) > 0L) max(as.numeric(file.info(rds_files)$mtime), na.rm = TRUE) else 0
  if (length(rds_files) > 0L) {
    res_list <- lapply(X = rds_files, FUN = function(f) try(readRDS(file = f), silent = TRUE))
    names(res_list) <- basename(rds_files)
    res_list <- res_list[!sapply(X = res_list, FUN = function(x) inherits(x, "try-error"))]
    if (length(res_list) > 0L) {
      ## (a fit, pilot or main, is kept only by the strict saved decision above: its results file is in files_of_the_kept_fits)
      keep_flag <- names(res_list) %in% files_of_the_kept_fits
      if (any(keep_flag)) {
        kept_list <- res_list[keep_flag]
        kept_seeds <- sapply(X = kept_list, FUN = function(x) as.integer(x$gate$seed[1]))
        kept_list <- kept_list[!is.na(kept_seeds) & !duplicated(kept_seeds)]
        if (length(kept_list) > 0L) est_rds <- do.call(rbind, lapply(X = kept_list, FUN = function(x) x$estimates))
      }
    }
  }
  if (!is.null(est_rds) && (parts[5] %in% models_of_the_paper_tables)) {
    cell <- paste0(parts[2], "_N", parts[3], "_V", parts[4])
    seeds_of_each_cell[[cell]] <- sort(unique(c(seeds_of_each_cell[[cell]], as.integer(est_rds$seed))))
  }
}

combinations <- data.frame(cell = cells_of_the_paper_tables)
combinations$DGM <- sub(pattern = "_N[0-9]+_V[0-9]+$", replacement = "", x = combinations$cell)
combinations$N <- as.integer(x = sub(pattern = "^.+_N([0-9]+)_V[0-9]+$", replacement = "\\1", x = combinations$cell))
combinations$V <- as.integer(x = sub(pattern = "^.+_V([0-9]+)$", replacement = "\\1", x = combinations$cell))
combinations$n_seeds <- sapply(X = combinations$cell, FUN = function(cell) length(x = seeds_of_each_cell[[cell]]))
if (!(nrow(combinations) == 24L)) stop("the paper's tables have ", nrow(combinations), " DGM x N x V settings, not 24")
if (any(combinations$n_seeds == 0L)) stop("no kept fit found for ", paste(combinations$cell[combinations$n_seeds == 0L], collapse = ", "))
print(combinations)

out_rows <- list()
for (row_idx in seq_len(length.out = nrow(combinations))) {

        name_of_the_DGM <- as.character(x = combinations$DGM[row_idx])
        n_people <- as.integer(x = combinations$N[row_idx])
        verification_fraction <- combinations$V[row_idx] / 100
        the_DGM <- DGMs$by_DGM[[name_of_the_DGM]]
        if (is.null(the_DGM)) stop("the DGMs file has no ", name_of_the_DGM)
        if (!all(estimands %in% names(the_DGM$truth))) stop(name_of_the_DGM, "'s truth has no ", paste(setdiff(estimands, names(the_DGM$truth)), collapse = ", "))
        truth <- as.numeric(the_DGM$truth[estimands])
        names(truth) <- estimands
        top_up_probability <- the_DGM$top_up$top_up_probability[abs(x = the_DGM$top_up$verification_fraction - verification_fraction) < 1e-9]
        if (!(length(x = top_up_probability) == 1L)) stop(name_of_the_DGM, " has ", length(x = top_up_probability), " top-up probabilities for V = ", combinations$V[row_idx], ", not 1")

        for (seed in seeds_of_each_cell[[combinations$cell[row_idx]]]) {

                path <- fn_make_the_dataset_of_a_seed( DGMs = DGMs,
                                                       name_of_the_DGM = name_of_the_DGM,
                                                       n_people = n_people,
                                                       verification_fraction = verification_fraction,
                                                       seed = seed,
                                                       output_dir = estimators_dir)
                dataset <- readRDS(file = path)
                y_mat <- dataset$y
                weight <- as.numeric(x = dataset$weight)
                drawn_rows <- dataset$drawn_rows

                ## (each person's probability of selection, as fn_draw_the_APMS_2007_phase_two worked it out; a screen not completed
                ##  is -1 in y and adds nothing)
                p_select <- fn_APMS_2007_phase_two_probability_of_selection( aq20_score = ifelse(y_mat[, 3L] >= 1L, as.integer(x = y_mat[, 3L]) - 1L, NA_integer_),
                                                                             bpd_screen_score = ifelse(y_mat[, 4L] >= 1L, as.integer(x = y_mat[, 4L]) - 1L, NA_integer_),
                                                                             psychosis_criteria_met = DGMs$common$psychosis[drawn_rows],
                                                                             aspd_stratum = DGMs$common$aspd_stratum[drawn_rows])
                p_scaled <- pmin(1.0, DGMs$scale_of_the_APMS_probability * p_select)
                p_select_used <- p_scaled + (1.0 - p_scaled) * top_up_probability

                ## (probability of having each reference, as fn_draw_the_APMS_2007_phase_two drew it: consent x probability of
                ##  selection x 630/849 interviewed x the share of the 630 interviews with that reference; 0 without consent)
                consent <- DGMs$common$consent[drawn_rows]
                has_A <- y_mat[, 1L] >= 1L
                has_B <- y_mat[, 2L] >= 1L
                has_AB <- has_A & has_B
                pi_A <- consent * p_select_used * (604 + 13) / 849
                pi_B <- consent * p_select_used * (604 + 2) / 849
                pi_AB <- consent * p_select_used * 604 / 849
                ref_A_pos <- y_mat[, 1L] >= ref_thr_cat[1L]
                ref_B_pos <- y_mat[, 2L] >= ref_thr_cat[2L]

                ## (Brugha: prevalences, Horvitz-Thompson over the phase-one weight of the consenting people; variance: phase one
                ##  (the phase-two people expanded by 1 / pi) plus phase two)
                sum_of_the_weights_of_the_consenting <- sum(weight * consent)
                pi_mat <- cbind(pi_A, pi_B, pi_AB)
                ref_pos_mat <- cbind(ref_A_pos, ref_B_pos, ref_A_pos & ref_B_pos)
                in_phase_two <- cbind(has_A, has_B, has_AB) & (pi_mat > 0.0)
                HT_terms <- ifelse(in_phase_two, weight * ref_pos_mat / pi_mat, 0.0)
                Brugha_prev <- colSums(HT_terms) / sum_of_the_weights_of_the_consenting
                phase_one_terms <- ifelse(in_phase_two, weight^2 * sweep(x = ref_pos_mat, MARGIN = 2L, STATS = Brugha_prev)^2 / pi_mat, 0.0)
                phase_two_terms <- ifelse(in_phase_two, (1.0 - pi_mat) * HT_terms^2, 0.0)
                ## (a consenting person with probability 0 is never in phase two and is taken as a non-case, so their phase-one term,
                ##  w^2 (0 - p)^2, is known for each of them, not expanded from phase two)
                never_in_phase_two <- (consent > 0) & (pi_mat == 0.0)
                phase_one_terms_of_the_never_selected <- ifelse(never_in_phase_two, weight^2 * matrix(data = Brugha_prev^2, nrow = nrow(x = pi_mat), ncol = 3L, byrow = TRUE), 0.0)
                Brugha_SE_prev <- sqrt(colSums(phase_one_terms) + colSums(phase_one_terms_of_the_never_selected) + colSums(phase_two_terms)) / sum_of_the_weights_of_the_consenting

                ## (Brugha: Pr(A | B) and Pr(B | A), ratios over the people with both references)
                w_over_pi_AB <- ifelse(has_AB & (pi_AB > 0.0), weight / pi_AB, 0.0)
                both_pos <- ref_A_pos & ref_B_pos
                Brugha_Pr_A_given_B <- sum(w_over_pi_AB * both_pos) / sum(w_over_pi_AB * ref_B_pos)
                Brugha_Pr_B_given_A <- sum(w_over_pi_AB * both_pos) / sum(w_over_pi_AB * ref_A_pos)
                ## (phase one w^2 e^2 / pi plus phase two (1 - pi) w^2 e^2 / pi^2 = (w e / pi)^2, e the linearised residual)
                Brugha_SE_Pr_A_given_B <- sqrt(sum((w_over_pi_AB * (both_pos - Brugha_Pr_A_given_B * ref_B_pos))^2)) / sum(w_over_pi_AB * ref_B_pos)
                Brugha_SE_Pr_B_given_A <- sqrt(sum((w_over_pi_AB * (both_pos - Brugha_Pr_B_given_A * ref_A_pos))^2)) / sum(w_over_pi_AB * ref_A_pos)
                Brugha_est <- c(Brugha_prev, Brugha_Pr_A_given_B, Brugha_Pr_B_given_A)
                Brugha_SE <- c(Brugha_SE_prev, Brugha_SE_Pr_A_given_B, Brugha_SE_Pr_B_given_A)

                ## (M1 and M2: fn_eval_naive_M1_M2 on the people who completed both screens; draw 0 is the dataset, draws 1 to
                ##  n_bootstrap resample those people)
                idx_both_screens <- which(x = (y_mat[, 3L] >= 1L) & (y_mat[, 4L] >= 1L))
                set.seed(seed = seed_of_the_bootstraps + 10000L * row_idx + seed)
                naive_draws <- matrix(data = NA_real_, nrow = n_bootstrap + 1L, ncol = 2L, dimnames = list(NULL, c("M1_naive_composite", "M2_naive_independence")))
                for (draw_idx in 0:n_bootstrap) {
                        idx_draw <- if (draw_idx == 0L) idx_both_screens else idx_both_screens[sample.int(n = length(x = idx_both_screens), size = length(x = idx_both_screens), replace = TRUE)]
                        sim_data <- list( y_full = y_mat[idx_draw, , drop = FALSE],
                                          ver = as.integer(x = has_AB[idx_draw]),
                                          DGM_info = list( ref_thr_cat = ref_thr_cat,
                                                           true_pi_11 = truth[["pi_11_overall"]]))
                        naive <- fn_eval_naive_M1_M2( sim_data = sim_data,
                                                      thr_A_grid = clinical_thr_A,
                                                      thr_B_grid = clinical_thr_B,
                                                      clinical_thr_A = clinical_thr_A,
                                                      clinical_thr_B = clinical_thr_B)
                        ## (fn_eval_naive_M1_M2 puts 0.5 for a sensitivity or specificity with no reference-positive or no
                        ##  reference-negative person among those with both references: that draw is undefined here, not 0.5)
                        ref_A_pos_of_the_draw <- ref_A_pos[idx_draw][has_AB[idx_draw]]
                        ref_B_pos_of_the_draw <- ref_B_pos[idx_draw][has_AB[idx_draw]]
                        Se_and_Sp_defined <- all(c(sum(ref_A_pos_of_the_draw), sum(!ref_A_pos_of_the_draw), sum(ref_B_pos_of_the_draw), sum(!ref_B_pos_of_the_draw)) > 0L)
                        naive_draws[draw_idx + 1L, ] <- if (Se_and_Sp_defined) naive$pi_11_mean[match(x = colnames(naive_draws), table = naive$model)] else NA_real_
                }
                naive_interval <- apply(X = naive_draws[-1L, , drop = FALSE], MARGIN = 2L, FUN = stats::quantile, probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE)

                out_rows[[length(x = out_rows) + 1L]] <- tibble::tibble( DGM = name_of_the_DGM,
                                                                         N = n_people,
                                                                         V = combinations$V[row_idx],
                                                                         seed = seed,
                                                                         estimator = c(rep("Brugha", 5L), "M1_naive_composite", "M2_naive_independence"),
                                                                         estimand = c(estimands, "pi_11_overall", "pi_11_overall"),
                                                                         truth = c(truth, truth[["pi_11_overall"]], truth[["pi_11_overall"]]),
                                                                         median = c(Brugha_est, naive_draws[1L, ]),
                                                                         lower = c(pmax(0.0, Brugha_est - 1.96 * Brugha_SE), naive_interval[1L, ]),
                                                                         upper = c(pmin(1.0, Brugha_est + 1.96 * Brugha_SE), naive_interval[2L, ]))
        }
        cat(sprintf("%s: %d seeds done\n", combinations$cell[row_idx], combinations$n_seeds[row_idx]))

}

estimates <- dplyr::bind_rows(out_rows)
saveRDS(object = estimates, file = file.path(estimators_dir, "estimates_of_Brugha_M1_M2_of_every_seed.rds"))

#### -------------------------------------------------------------------------------------
#### RMSE, bias and coverage of each estimator at each DGM x N x V (fn_metrics, as the models)
#### -------------------------------------------------------------------------------------
key_of_each_row <- paste(estimates$DGM, estimates$N, estimates$V, estimates$estimator, sep = "|")
metrics_rows <- list()
for (key in unique(x = key_of_each_row)) {
        estimates_of_the_key <- estimates[key_of_each_row == key, ]
        ## (a seed whose estimate or interval is undefined, e.g. Pr(A | B) with no reference-B positive person among those with both
        ##  references, or M1 / M2 past fn_eval_naive_M1_M2's guard, is left out by fn_metrics: the number left out is written
        ##  beside each estimand, and the coverage is also given over every seed, an undefined interval counted as missing the truth)
        defined <- is.finite(estimates_of_the_key$median) & is.finite(estimates_of_the_key$lower) & is.finite(estimates_of_the_key$upper)
        n_undefined_of_the_key <- data.frame(estimand = unique(x = estimates_of_the_key$estimand))
        n_undefined_of_the_key$n_undefined <- sapply(X = n_undefined_of_the_key$estimand, FUN = function(e) sum(!defined[estimates_of_the_key$estimand == e]))
        metrics_of_the_key <- fn_metrics(estimates = as.data.frame(x = estimates_of_the_key))
        metrics_of_the_key <- if (is.null(metrics_of_the_key)) n_undefined_of_the_key else merge(x = n_undefined_of_the_key, y = metrics_of_the_key, by = "estimand", all.x = TRUE)
        metrics_of_the_key$coverage_over_every_seed <- ifelse(is.na(metrics_of_the_key$n), 0.0, metrics_of_the_key$coverage * metrics_of_the_key$n / (metrics_of_the_key$n + metrics_of_the_key$n_undefined))
        key_parts <- strsplit(x = key, split = "|", fixed = TRUE)[[1L]]
        metrics_rows[[length(x = metrics_rows) + 1L]] <- cbind(DGM = key_parts[1L], N = key_parts[2L], V = key_parts[3L], estimator = key_parts[4L], metrics_of_the_key)
}
metrics <- dplyr::bind_rows(metrics_rows)
write.csv(x = metrics, file = file.path(estimators_dir, "RMSE_bias_and_coverage_of_Brugha_M1_M2_of_every_DGM_N_and_V.csv"), row.names = FALSE)
print(metrics)

#### -------------------------------------------------------------------------------------
#### The paper's table of these estimators, its LaTeX rows: Brugha for autism, BPD and both conditions, M1 and M2 for both
#### conditions; bias in percentage points (its MCSE) and coverage in percent (its MCSE), at each DGM x N x V
#### -------------------------------------------------------------------------------------
names_of_the_DGMs <- c(DGM_1 = "DGM 1: CLC-MVOP, correlations pooled, cutpoints pooled",
                       DGM_2 = "DGM 2: CLC-MVOP, correlations separate, cutpoints pooled",
                       DGM_3 = "DGM 3: CLC-MVOP, correlations pooled, cutpoints separate",
                       DGM_4 = "DGM 4: CLC-MVOP, correlations separate, cutpoints separate",
                       DGM_5 = "DGM 5: 2LC-MVOP-CD, correlated tests",
                       DGM_6 = "DGM 6: 2LC-MVOP-CI, conditionally independent tests")
columns_of_the_table <- list(c("Brugha", "prev_A_overall"), c("Brugha", "prev_B_overall"), c("Brugha", "pi_11_overall"),
                             c("M1_naive_composite", "pi_11_overall"), c("M2_naive_independence", "pi_11_overall"))
lines_of_the_table <- c()
for (name_of_the_DGM in names(names_of_the_DGMs)) {
        lines_of_the_table <- c(lines_of_the_table, "%%%%", paste0("\\multicolumn{12}{l}{\\textit{", names_of_the_DGMs[[name_of_the_DGM]], "}} \\\\"))
        for (n_people in c(500L, 7500L)) for (V in c(10L, 50L)) {
                cells <- c()
                for (column in columns_of_the_table) {
                        row_of_the_cell <- metrics[(metrics$DGM == name_of_the_DGM) & (metrics$N == as.character(n_people)) & (metrics$V == as.character(V)) &
                                                   (metrics$estimator == column[1]) & (metrics$estimand == column[2]), ]
                        if (nrow(row_of_the_cell) != 1) stop("no single row of ", column[1], " ", column[2], " at ", name_of_the_DGM, " N ", n_people, " V ", V)
                        cells <- c(cells, sprintf("%.2f (%.2f) & %.0f (%.0f)", row_of_the_cell$bias, row_of_the_cell$MCSE_bias,
                                                  row_of_the_cell$coverage, row_of_the_cell$MCSE_coverage))
                }
                lines_of_the_table <- c(lines_of_the_table, paste0(n_people, " & ", V, "\\% & ", paste(cells, collapse = " & "), " \\\\"))
        }
}
writeLines(text = lines_of_the_table, con = file.path(estimators_dir, "table_of_Brugha_M1_M2_for_the_paper_in_LaTeX.txt"))
cat(lines_of_the_table, sep = "\n")
