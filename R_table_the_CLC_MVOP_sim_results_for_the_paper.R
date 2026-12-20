## Publication summary CSV and LaTeX comparison tables for the CLC-MVOP simulation study (Paper 1).
## Reads every cell's metrics_of_<cell>_it<n>_AD<ad>_LR<lr>.csv (and mcse_sets_of_*.csv when present) from
## CLC_SIM_OUTPUT_DIR (default: sim_study_CLC_MVOP), selects the run with the most kept seeds (tie-breaking by
## newest mtime) per (DGM, N, verification, model, prior_set), computes set-level summaries over the locked
## clinical middle bands (R_locked_APMS_middle_bands.R) for Se, Sp, and the 5 prevalences plus Pr(autism) and
## pi_11 directly, and writes:
##   1. summary_of_every_cell_for_the_paper.csv
##   2. table_of_the_sim_results_for_the_paper_in_LaTeX.txt
## Run:
##   CLC_SIM_OUTPUT_DIR=/path/to/sim_dir Rscript R_table_the_CLC_MVOP_sim_results_for_the_paper.R
## Optional: CLC_SIM_TABLE_OUT_DIR=/path/to/out_dir (defaults to CLC_SIM_OUTPUT_DIR).
##
## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( CLC_SIM_SCRIPT_DIR = NULL,
                        CLC_SIM_OUTPUT_DIR = NULL,
                        CLC_SIM_TABLE_OUT_DIR = NULL,
                        CLC_SIM_INCLUDE_PILOTS = NULL,
                        CLC_SIM_ALLOWED_NS = NULL,
                        CLC_SIM_MAKE_FIGURES = NULL)
}

script_dir_use <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_SCRIPT_DIR"]])) inputs[["CLC_SIM_SCRIPT_DIR"]] else (getwd()))
output_dir <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_OUTPUT_DIR"]])) inputs[["CLC_SIM_OUTPUT_DIR"]] else (file.path(script_dir_use, "sim_study_CLC_MVOP")))
table_out_dir <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_TABLE_OUT_DIR"]])) inputs[["CLC_SIM_TABLE_OUT_DIR"]] else (output_dir))
if (!dir.exists(output_dir)) stop(paste0("Simulation output directory does not exist: ", output_dir))
if (!dir.exists(table_out_dir)) dir.create(table_out_dir)
source(file.path(script_dir_use, "R_locked_APMS_middle_bands.R"))
locked_bands <- fn_get_locked_APMS_middle_bands()$by_index
##
include_pilots <- ((if (exists("inputs") && !is.null(inputs[["CLC_SIM_INCLUDE_PILOTS"]])) inputs[["CLC_SIM_INCLUDE_PILOTS"]] else ("0")) == "1")
allowed_Ns_raw <- gsub("^\\s+|\\s+$", "", (if (exists("inputs") && !is.null(inputs[["CLC_SIM_ALLOWED_NS"]])) inputs[["CLC_SIM_ALLOWED_NS"]] else ("500,7500")))
allowed_Ns <- if (((allowed_Ns_raw) != "") && (tolower(allowed_Ns_raw) != "all")) as.integer(strsplit(allowed_Ns_raw, ",")[[1]]) else integer(0)
metrics_files <- list.files(path = output_dir, pattern = "^metrics_of_.+_N[0-9]+_V[0-9]+_.+_it[0-9]+_AD[0-9.]+_LR[0-9.]+[.]csv$", full.names = TRUE)
if (!include_pilots) metrics_files <- metrics_files[!grepl(pattern = "^metrics_of_pilot_", x = basename(metrics_files))]
stem_list <- sub(pattern = "^metrics_of_", replacement = "", x = sub(pattern = "[.]csv$", replacement = "", x = basename(metrics_files)))
if (include_pilots) {
  pilot_rds <- list.files(path = output_dir, pattern = "^seed_[0-9]+_pilot_.+_N[0-9]+_V[0-9]+_.+_it[0-9]+_AD[0-9.]+_LR[0-9.]+_results_list[.]RDS$", full.names = TRUE)
  pilot_stems <- unique(sub(pattern = "^seed_[0-9]+_", replacement = "", x = sub(pattern = "_results_list[.]RDS$", replacement = "", x = basename(pilot_rds))))
  stem_list <- unique(c(stem_list, pilot_stems))
}
if (length(stem_list) == 0L) stop(paste0("No metrics_of_*.csv or pilot results_list.RDS files found in ", output_dir))
##
prevalence_names <- c("prev_A_overall", "prev_B_overall", "pi_11_overall", "Pr_A_given_B_overall", "Pr_B_given_A_overall")
candidate_rows <- list()
for (stem in stem_list) {
  mf <- file.path(output_dir, paste0("metrics_of_", stem, ".csv"))
  is_pilot_stem <- grepl(pattern = "^pilot_", x = stem)
  stem_cell <- sub(pattern = "^pilot_", replacement = "", x = stem)
  parts <- regmatches(x = stem_cell, m = regexec(pattern = "^(.+)_N([0-9]+)_V([0-9]+)_(.+)_(clin|weak)_it([0-9]+)_AD([0-9.]+)_LR([0-9.]+)$", text = stem_cell))[[1]]
  if (length(parts) != 9L) next
  if ((length(allowed_Ns) > 0L) && !(as.integer(parts[3]) %in% allowed_Ns)) next
  rds_files <- sort(list.files(path = output_dir, pattern = paste0("^seed_[0-9]+_", gsub(pattern = "[.]", replacement = "[.]", x = stem), "_results_list[.]RDS$"), full.names = TRUE))
  if (!is_pilot_stem) {
    ## (mirror check_MCSE_status_CLC in CLC_MVOP_sim_helpers.R:843-887 so realised/sample-expected truths pool the exact same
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
    res_list <- res_list[!sapply(X = res_list, FUN = function(x) inherits(x, "try-error"))]
    if (length(res_list) > 0L) {
      ## (a pilot fit is kept exactly as the driver's pilot keeps it, CLC_MVOP_sim_helpers.R:1022-1024: fitted, max_Rhat under
      ##  max(max_Rhat, 1.25) and percent_divergent at most max_percent_divergent; max_Rhat 1.05 and max_percent_divergent 1 from
      ##  settings_of_the_CLC_MVOP_sim_study_every_cell_on_the_local_HPC.R:95-96)
      keep_flag <- sapply(X = res_list, FUN = function(x) {
        g <- x$gate
        if (is_pilot_stem) {
          rh <- as.numeric(g$max_Rhat)
          dv <- as.numeric(g$percent_divergent)
          grepl("^fitted", as.character(g$status)) && is.finite(rh) && (rh < max(1.05, 1.25)) && is.finite(dv) && (dv <= 1)
        } else {
          isTRUE(g$kept)
        }
      })
      if (any(keep_flag)) {
        kept_list <- res_list[keep_flag]
        kept_seeds <- sapply(X = kept_list, FUN = function(x) as.integer(x$gate$seed[1]))
        kept_list <- kept_list[!is.na(kept_seeds) & !duplicated(kept_seeds)]
        if (length(kept_list) > 0L) est_rds <- do.call(rbind, lapply(X = kept_list, FUN = function(x) x$estimates))
      }
    }
  }
  df <- NULL
  if (file.exists(mf)) {
    df_try <- try(utils::read.csv(file = mf, stringsAsFactors = FALSE), silent = TRUE)
    if (!inherits(df_try, "try-error") && (nrow(df_try) > 0L)) df <- df_try
  }
  if (is.null(df) && !is.null(est_rds) && (nrow(est_rds) > 0L)) {
    df_rows <- list()
    for (em in unique(est_rds$estimand)) {
      de <- est_rds[est_rds$estimand == em, , drop = FALSE]
      ok_e <- is.finite(de$truth) & is.finite(de$median) & is.finite(de$lower) & is.finite(de$upper)
      de <- de[ok_e, , drop = FALSE]
      if (nrow(de) == 0L) next
      err_e <- 100.0 * (de$median - de$truth)
      cov_e <- (de$lower <= de$truth) & (de$upper >= de$truth)
      df_rows[[length(df_rows) + 1L]] <- data.frame(estimand = em, n = nrow(de),
                                                    RMSE = sqrt(mean(err_e^2)), bias = mean(err_e),
                                                    coverage = 100.0 * mean(cov_e), width = 100.0 * mean(de$upper - de$lower),
                                                    stringsAsFactors = FALSE)
    }
    if (length(df_rows) > 0L) df <- do.call(rbind, df_rows)
  }
  if (is.null(df) || (nrow(df) == 0L)) next
  n_kept <- max(as.integer(df$n), na.rm = TRUE)
  if (!is.finite(n_kept) || (n_kept <= 0L)) next
  parts_se_sp <- regmatches(x = df$estimand, m = regexec(pattern = "^S[ep]_overall_ord\\[[0-9]+,([0-9]+),([0-9]+)\\]$", text = df$estimand))
  in_band <- as.logical(sapply(X = parts_se_sp, FUN = function(p) (length(p) == 3L) && (as.integer(p[3]) %in% locked_bands[[as.integer(p[2])]])))
  is_se <- grepl(pattern = "^Se_overall_ord", x = df$estimand) & in_band
  is_sp <- grepl(pattern = "^Sp_overall_ord", x = df$estimand) & in_band
  is_prev <- df$estimand %in% prevalence_names
  mcse_file <- file.path(output_dir, paste0("mcse_sets_of_", stem, ".csv"))
  mcse_se <- NA_real_
  mcse_sp <- NA_real_
  mcse_prev <- NA_real_
  mcse_overall <- NA_real_
  if (file.exists(mcse_file)) {
    ms <- try(utils::read.csv(file = mcse_file, stringsAsFactors = FALSE), silent = TRUE)
    if (!inherits(ms, "try-error") && all(c("set", "MCSE_RMSE_mean") %in% names(ms))) {
      if (any(ms$set == "Se")) mcse_se <- as.numeric(ms$MCSE_RMSE_mean[ms$set == "Se"][1])
      if (any(ms$set == "Sp")) mcse_sp <- as.numeric(ms$MCSE_RMSE_mean[ms$set == "Sp"][1])
      if (any(ms$set == "prev")) mcse_prev <- as.numeric(ms$MCSE_RMSE_mean[ms$set == "prev"][1])
      if (any(ms$set == "overall")) mcse_overall <- as.numeric(ms$MCSE_RMSE_mean[ms$set == "overall"][1])
    }
  }
  mcse_max <- if (any(is.finite(c(mcse_se, mcse_sp, mcse_prev)))) max(c(mcse_se, mcse_sp, mcse_prev), na.rm = TRUE) else NA_real_
  idx_prA <- which(df$estimand == "prev_A_overall")
  idx_prB <- which(df$estimand == "prev_B_overall")
  idx_pi11 <- which(df$estimand == "pi_11_overall")
  idx_prAB <- which(df$estimand == "Pr_A_given_B_overall")
  idx_prBA <- which(df$estimand == "Pr_B_given_A_overall")
  alt_truth_vals <- list(PrA_real_RMSE = NA_real_, PrA_real_bias = NA_real_, PrA_real_cov = NA_real_,
                         PrA_sexp_RMSE = NA_real_, PrA_sexp_bias = NA_real_, PrA_sexp_cov = NA_real_,
                         PrB_real_RMSE = NA_real_, PrB_real_bias = NA_real_, PrB_real_cov = NA_real_,
                         PrB_sexp_RMSE = NA_real_, PrB_sexp_bias = NA_real_, PrB_sexp_cov = NA_real_)
  if (!is.null(est_rds) && all(c("truth_realised", "truth_sample_expected") %in% names(est_rds))) {
    for (pair_nm in list(c("PrA", "prev_A_overall"), c("PrB", "prev_B_overall"))) {
      d_p <- est_rds[est_rds$estimand == pair_nm[2], , drop = FALSE]
      for (col_pair in list(c("real", "truth_realised"), c("sexp", "truth_sample_expected"))) {
        tr_v <- as.numeric(d_p[[col_pair[2]]])
        ok_p <- is.finite(tr_v) & is.finite(d_p$median) & is.finite(d_p$lower) & is.finite(d_p$upper)
        if (any(ok_p)) {
          err_p <- 100.0 * (d_p$median[ok_p] - tr_v[ok_p])
          alt_truth_vals[[paste0(pair_nm[1], "_", col_pair[1], "_RMSE")]] <- sqrt(mean(err_p^2))
          alt_truth_vals[[paste0(pair_nm[1], "_", col_pair[1], "_bias")]] <- mean(err_p)
          alt_truth_vals[[paste0(pair_nm[1], "_", col_pair[1], "_cov")]] <- 100.0 * mean((d_p$lower[ok_p] <= tr_v[ok_p]) & (d_p$upper[ok_p] >= tr_v[ok_p]))
        }
      }
    }
  }
  gate_files <- sort(list.files(path = output_dir, pattern = paste0("^gate_seed_[0-9]+_", gsub(pattern = "[.]", replacement = "[.]", x = stem), "[.]csv$"), full.names = TRUE))
  if (!is_pilot_stem) {
    ## (mirror rds_files pooling above so Table 3 n_fitted and convergence shares cover the exact same pooled main + pilot seeds as Tables 1-2)
    g_pat_p_same <- paste0("^gate_seed_[0-9]+_pilot_", gsub(pattern = "[.]", replacement = "[.]", x = cell_prefix), "_it[0-9]+", gsub(pattern = "[.]", replacement = "[.]", x = ad_lr_suffix), "[.]csv$")
    g_pat_p_any  <- paste0("^gate_seed_[0-9]+_pilot_", gsub(pattern = "[.]", replacement = "[.]", x = cell_prefix), "_it[0-9]+_AD[0-9.]+_LR[0-9.]+[.]csv$")
    g_pat_m_any  <- paste0("^gate_seed_[0-9]+_", gsub(pattern = "[.]", replacement = "[.]", x = cell_prefix), "_it[0-9]+_AD[0-9.]+_LR[0-9.]+[.]csv$")
    extra_gate <- setdiff(unique(c(sort(list.files(path = output_dir, pattern = g_pat_p_same, full.names = TRUE)),
                                   sort(list.files(path = output_dir, pattern = g_pat_p_any,  full.names = TRUE)),
                                   sort(list.files(path = output_dir, pattern = g_pat_m_any,  full.names = TRUE)))), gate_files)
    gate_files <- c(gate_files, extra_gate)
  }
  conv_vals <- list(n_fitted = NA_integer_, pct_Rhat_ok = NA_real_, pct_div_ok = NA_real_, pct_ess_ok = NA_real_, pct_kept_gate = NA_real_, med_max_Rhat = NA_real_, med_ess = NA_real_)
  if (length(gate_files) > 0L) {
    g_list <- lapply(X = gate_files, FUN = function(gf) try(utils::read.csv(file = gf, stringsAsFactors = FALSE), silent = TRUE))
    g_list <- g_list[!sapply(X = g_list, FUN = function(x) inherits(x, "try-error") || (nrow(x) == 0L))]
    if (length(g_list) > 0L) {
      g_df <- do.call(rbind, g_list)
      ## (kept fits first, then one row a seed, as Tables 1-2 pool them: a seed not kept at adapt delta 0.95 but kept at 0.80 counts as kept)
      g_df <- g_df[order(!(as.logical(g_df$kept) %in% TRUE)), , drop = FALSE]
      g_df <- g_df[!duplicated(g_df$seed), , drop = FALSE]
      ## (a fit topped up has the status "fitted, topped up k time(s)": it is fitted too)
      g_fit <- g_df[grepl("^fitted", as.character(g_df$status)), , drop = FALSE]
      conv_vals$n_fitted <- nrow(g_fit)
      if (nrow(g_fit) > 0L) {
        ess_v <- as.numeric(g_fit[[2L]])
        thr_v <- as.numeric(g_fit[[3L]])
        rh_v <- as.numeric(g_fit$max_Rhat)
        dv_v <- as.numeric(g_fit$percent_divergent)
        kp_v <- as.logical(g_fit$kept)
        conv_vals$pct_Rhat_ok <- 100.0 * mean(is.finite(rh_v) & (rh_v <= 1.05))
        conv_vals$pct_div_ok <- 100.0 * mean(is.finite(dv_v) & (dv_v <= 1.0))
        conv_vals$pct_ess_ok <- 100.0 * mean(is.finite(ess_v) & is.finite(thr_v) & (ess_v > thr_v))
        conv_vals$pct_kept_gate <- 100.0 * mean(kp_v %in% TRUE)
        conv_vals$med_max_Rhat <- stats::median(rh_v[is.finite(rh_v)])
        conv_vals$med_ess <- stats::median(ess_v[is.finite(ess_v)])
      }
    }
  }
  candidate_rows[[length(candidate_rows) + 1L]] <- data.frame(cell = paste0(parts[2], "_N", parts[3], "_V", parts[4], "_", parts[5], "_", parts[6]),
                                                              DGM = parts[2], N = as.integer(parts[3]), V = as.integer(parts[4]), model = parts[5], prior_set = parts[6],
                                                              n_iter = as.integer(parts[7]), adapt_delta = as.numeric(parts[8]), learning_rate = as.numeric(parts[9]),
                                                              n_kept = n_kept, n_fitted = conv_vals$n_fitted,
                                                              pct_Rhat_ok = conv_vals$pct_Rhat_ok, pct_div_ok = conv_vals$pct_div_ok,
                                                              pct_ess_ok = conv_vals$pct_ess_ok, pct_kept_gate = conv_vals$pct_kept_gate,
                                                              med_max_Rhat = conv_vals$med_max_Rhat, med_ess = conv_vals$med_ess,
                                                              mtime = mtime_val,
                                                              MCSE_Se = mcse_se, MCSE_Sp = mcse_sp, MCSE_prev = mcse_prev, MCSE_max = mcse_max, MCSE_overall = mcse_overall,
                                                              Se_RMSE = if (any(is_se)) mean(as.numeric(df$RMSE[is_se]), na.rm = TRUE) else NA_real_,
                                                              Se_abs_bias = if (any(is_se)) mean(abs(as.numeric(df$bias[is_se])), na.rm = TRUE) else NA_real_,
                                                              Se_cov = if (any(is_se)) mean(as.numeric(df$coverage[is_se]), na.rm = TRUE) else NA_real_,
                                                              Se_width = if (any(is_se)) mean(as.numeric(df$width[is_se]), na.rm = TRUE) else NA_real_,
                                                              Sp_RMSE = if (any(is_sp)) mean(as.numeric(df$RMSE[is_sp]), na.rm = TRUE) else NA_real_,
                                                              Sp_abs_bias = if (any(is_sp)) mean(abs(as.numeric(df$bias[is_sp])), na.rm = TRUE) else NA_real_,
                                                              Sp_cov = if (any(is_sp)) mean(as.numeric(df$coverage[is_sp]), na.rm = TRUE) else NA_real_,
                                                              Sp_width = if (any(is_sp)) mean(as.numeric(df$width[is_sp]), na.rm = TRUE) else NA_real_,
                                                              prev_RMSE = if (any(is_prev)) mean(as.numeric(df$RMSE[is_prev]), na.rm = TRUE) else NA_real_,
                                                              prev_abs_bias = if (any(is_prev)) mean(abs(as.numeric(df$bias[is_prev])), na.rm = TRUE) else NA_real_,
                                                              prev_cov = if (any(is_prev)) mean(as.numeric(df$coverage[is_prev]), na.rm = TRUE) else NA_real_,
                                                              prev_width = if (any(is_prev)) mean(as.numeric(df$width[is_prev]), na.rm = TRUE) else NA_real_,
                                                              PrA_RMSE = if (length(idx_prA) == 1L) as.numeric(df$RMSE[idx_prA]) else NA_real_,
                                                              PrA_bias = if (length(idx_prA) == 1L) as.numeric(df$bias[idx_prA]) else NA_real_,
                                                              PrA_cov = if (length(idx_prA) == 1L) as.numeric(df$coverage[idx_prA]) else NA_real_,
                                                              PrA_width = if (length(idx_prA) == 1L) as.numeric(df$width[idx_prA]) else NA_real_,
                                                              PrA_real_RMSE = alt_truth_vals$PrA_real_RMSE, PrA_real_bias = alt_truth_vals$PrA_real_bias, PrA_real_cov = alt_truth_vals$PrA_real_cov,
                                                              PrA_sexp_RMSE = alt_truth_vals$PrA_sexp_RMSE, PrA_sexp_bias = alt_truth_vals$PrA_sexp_bias, PrA_sexp_cov = alt_truth_vals$PrA_sexp_cov,
                                                              PrB_RMSE = if (length(idx_prB) == 1L) as.numeric(df$RMSE[idx_prB]) else NA_real_,
                                                              PrB_bias = if (length(idx_prB) == 1L) as.numeric(df$bias[idx_prB]) else NA_real_,
                                                              PrB_cov = if (length(idx_prB) == 1L) as.numeric(df$coverage[idx_prB]) else NA_real_,
                                                              PrB_real_RMSE = alt_truth_vals$PrB_real_RMSE, PrB_real_bias = alt_truth_vals$PrB_real_bias, PrB_real_cov = alt_truth_vals$PrB_real_cov,
                                                              PrB_sexp_RMSE = alt_truth_vals$PrB_sexp_RMSE, PrB_sexp_bias = alt_truth_vals$PrB_sexp_bias, PrB_sexp_cov = alt_truth_vals$PrB_sexp_cov,
                                                              pi11_RMSE = if (length(idx_pi11) == 1L) as.numeric(df$RMSE[idx_pi11]) else NA_real_,
                                                              pi11_bias = if (length(idx_pi11) == 1L) as.numeric(df$bias[idx_pi11]) else NA_real_,
                                                              pi11_cov = if (length(idx_pi11) == 1L) as.numeric(df$coverage[idx_pi11]) else NA_real_,
                                                              PrAB_RMSE = if (length(idx_prAB) == 1L) as.numeric(df$RMSE[idx_prAB]) else NA_real_,
                                                              PrAB_bias = if (length(idx_prAB) == 1L) as.numeric(df$bias[idx_prAB]) else NA_real_,
                                                              PrAB_cov = if (length(idx_prAB) == 1L) as.numeric(df$coverage[idx_prAB]) else NA_real_,
                                                              PrBA_RMSE = if (length(idx_prBA) == 1L) as.numeric(df$RMSE[idx_prBA]) else NA_real_,
                                                              PrBA_bias = if (length(idx_prBA) == 1L) as.numeric(df$bias[idx_prBA]) else NA_real_,
                                                              PrBA_cov = if (length(idx_prBA) == 1L) as.numeric(df$coverage[idx_prBA]) else NA_real_,
                                                              stringsAsFactors = FALSE)
}
if (length(candidate_rows) == 0L) stop("No valid cell metrics could be parsed")
all_df <- do.call(rbind, candidate_rows)
all_df <- all_df[order(all_df$cell, -all_df$n_kept, -all_df$mtime), , drop = FALSE]
summary_df <- all_df[!duplicated(all_df$cell), , drop = FALSE]
summary_df$mtime <- NULL
## (the CLC models in the order of the DGMs they come from, DGM_1 to DGM_4: override_settings_for_LKJ3_3_final.R:29-30)
model_order <- c("CLC_poolCorr_poolCut", "CLC_sepCorr_poolCut", "CLC_poolCorr_sepCut", "CLC_sepCorr_sepCut",
                 "CLC_pc_pC", "CLC_pc_sC", "CLC_sep_pC", "CLC_sep_sC", "CLCpool", "CLCunpool", "2LCcorr", "2LCCI", "BRdep", "GSdep", "GSCI")
model_rank <- match(summary_df$model, model_order)
model_rank[is.na(model_rank)] <- length(model_order) + 1L
## (Enzo 22:20Z order: N ascending 500 -> 7500, V ascending 10 -> 50, weak priors before clinical)
prior_rank <- match(summary_df$prior_set, c("weak", "clin"))
prior_rank[is.na(prior_rank)] <- 3L
summary_df <- summary_df[order(summary_df$DGM, summary_df$N, summary_df$V,
                               prior_rank, model_rank, summary_df$model), , drop = FALSE]
csv_out <- file.path(table_out_dir, "summary_of_every_cell_for_the_paper.csv")
utils::write.csv(x = summary_df, file = csv_out, row.names = FALSE)
##
latex_lines <- c("% Simulation study tables written by R_table_the_CLC_MVOP_sim_results_for_the_paper.R",
                 paste0("% Source directory: ", output_dir),
                 paste0("% Cells summarised: ", nrow(summary_df)), "")
scenarios <- unique(summary_df[, c("DGM", "N", "V", "prior_set"), drop = FALSE])
for (i in seq_len(nrow(scenarios))) {
  sc <- scenarios[i, , drop = FALSE]
  sub_df <- summary_df[(summary_df$DGM == sc$DGM) & (summary_df$N == sc$N) & (summary_df$V == sc$V) & (summary_df$prior_set == sc$prior_set), , drop = FALSE]
  cap <- sprintf("Simulation results for %s, $N = %d$, $V = %d\\%%$, %s priors (percentage points; mean RMSE and $95\\%%$ coverage across locked middle-band Se, Sp, and 5 prevalences, plus $\\Pr(\\text{autism})$).",
                 gsub(pattern = "_", replacement = "\\\\_", x = sc$DGM), sc$N, sc$V, sc$prior_set)
  ## (the paper's table layout: 4 %%%% before/after, [H], %%%% between blocks, \caption{\footnotesize{...}},
  ##  \label, \resizebox, double \hline top/header/bottom, \scriptfootnotesize bottom note, %%%% around blocks)
  latex_lines <- c(latex_lines, "%%%%", "%%%%", "%%%%", "%%%%",
                   "\\begin{table}[H]", "%%%%", "\\centering", "%%%%",
                   "\\caption{\\footnotesize{", paste0("    ", cap), "}}",
                   sprintf("\\label{table_simulation_results_%s_N%d_V%d_%s}",
                           sc$DGM, sc$N, sc$V, sc$prior_set), "%%%%",
                   "\\resizebox{\\textwidth}{!}{", "%%%%",
                   "\\begin{tabular}{lrr|cc|cc|cc|ccc}", "%%%%", "\\hline", "\\hline",
                   "\\textbf{Model} & $n$ & \\textbf{MCSE} & \\multicolumn{2}{c|}{\\textbf{Se}} & \\multicolumn{2}{c|}{\\textbf{Sp}} & \\multicolumn{2}{c|}{\\textbf{Prev. (5)}} & \\multicolumn{3}{c}{$\\Pr(\\text{autism})$} \\\\",
                   "& & & RMSE & Cvg. & RMSE & Cvg. & RMSE & Cvg. & RMSE & Bias & Cvg. \\\\",
                   "%%%%", "\\hline", "\\hline", "%%%%")
  for (r in seq_len(nrow(sub_df))) {
    row <- sub_df[r, ]
    vals <- c(if (is.finite(row$MCSE_max)) sprintf("%.3f", row$MCSE_max) else "--",
              if (is.finite(row$Se_RMSE)) sprintf("%.2f", row$Se_RMSE) else "--",
              if (is.finite(row$Se_cov)) sprintf("%.1f", row$Se_cov) else "--",
              if (is.finite(row$Sp_RMSE)) sprintf("%.2f", row$Sp_RMSE) else "--",
              if (is.finite(row$Sp_cov)) sprintf("%.1f", row$Sp_cov) else "--",
              if (is.finite(row$prev_RMSE)) sprintf("%.2f", row$prev_RMSE) else "--",
              if (is.finite(row$prev_cov)) sprintf("%.1f", row$prev_cov) else "--",
              if (is.finite(row$PrA_RMSE)) sprintf("%.2f", row$PrA_RMSE) else "--",
              if (is.finite(row$PrA_bias)) sprintf("%.2f", row$PrA_bias) else "--",
              if (is.finite(row$PrA_cov)) sprintf("%.1f", row$PrA_cov) else "--")
    latex_lines <- c(latex_lines, sprintf("%s & %d & %s \\\\", gsub(pattern = "_", replacement = "\\\\_", x = row$model), row$n_kept, paste(vals, collapse = " & ")))
  }
  latex_lines <- c(latex_lines, "%%%%", "\\hline", "\\hline", "%%%%", "\\end{tabular}}",
                   "%%%%", "\\par\\vspace{2pt}", "%%%%",
                   "{\\raggedright\\scriptfootnotesize",
                   "    $N$ = number of individuals; $V$ = verification fraction (i.e., the share of",
                   "    individuals receiving a reference test); clinical = the clinically informed priors",
                   "    of the APMS 2007 application; weak = the weakly informative priors of the APMS 2007",
                   "    application, with the prior standard deviations of Se and Sp multiplied by $1.5$.",
                   "\\par}", "%%%%", "\\end{table}", "%%%%", "%%%%", "%%%%", "%%%%", "")
}
tex_out <- file.path(table_out_dir, "table_of_the_sim_results_for_the_paper_in_LaTeX.txt")
writeLines(text = latex_lines, con = tex_out)
prev_latex <- c("% Prevalence and comorbidity three-truths LaTeX tables written by R_table_the_CLC_MVOP_sim_results_for_the_paper.R",
                paste0("% Source directory: ", output_dir),
                paste0("% Cells summarised: ", nrow(summary_df)), "")
for (i in seq_len(nrow(scenarios))) {
  sc <- scenarios[i, , drop = FALSE]
  sub_df <- summary_df[(summary_df$DGM == sc$DGM) & (summary_df$N == sc$N) & (summary_df$V == sc$V) & (summary_df$prior_set == sc$prior_set), , drop = FALSE]
  cap_p <- sprintf("Prevalence and comorbidity recovery for %s, $N = %d$, $V = %d\\%%$, %s priors (percentage points; population (a), realised finite-sample (b), and sample-expected (c) truths for $\\Pr(A)$ and $\\Pr(B)$, plus $\\pi_{11}$, $\\Pr(A\\mid B)$, and $\\Pr(B\\mid A)$).",
                   gsub(pattern = "_", replacement = "\\\\_", x = sc$DGM), sc$N, sc$V, sc$prior_set)
  prev_latex <- c(prev_latex, "%%%%", "%%%%", "%%%%", "%%%%",
                  "\\begin{table}[H]", "%%%%", "\\centering", "%%%%",
                  "\\caption{\\footnotesize{", paste0("    ", cap_p), "}}",
                  sprintf("\\label{table_simulation_prevalences_%s_N%d_V%d_%s}",
                          sc$DGM, sc$N, sc$V, sc$prior_set), "%%%%",
                  "\\resizebox{\\textwidth}{!}{", "%%%%",
                  "\\begin{tabular}{lr|ccc|cc|ccc|cc|cc|cc|cc}", "%%%%", "\\hline", "\\hline",
                  "\\textbf{Model} & $n$ & \\multicolumn{3}{c|}{$\\Pr(A)$ Pop (a)} & \\multicolumn{2}{c|}{$\\Pr(A)$ Cvg} & \\multicolumn{3}{c|}{$\\Pr(B)$ Pop (a)} & \\multicolumn{2}{c|}{$\\Pr(B)$ Cvg} & \\multicolumn{2}{c|}{$\\pi_{11}$} & \\multicolumn{2}{c|}{$\\Pr(A\\mid B)$} & \\multicolumn{2}{c}{$\\Pr(B\\mid A)$} \\\\",
                  "& & RMSE & Bias & Cvg. & (b) & (c) & RMSE & Bias & Cvg. & (b) & (c) & RMSE & Cvg. & RMSE & Cvg. & RMSE & Cvg. \\\\",
                  "%%%%", "\\hline", "\\hline", "%%%%")
  for (r in seq_len(nrow(sub_df))) {
    row <- sub_df[r, ]
    pvals <- c(if (is.finite(row$PrA_RMSE)) sprintf("%.2f", row$PrA_RMSE) else "--",
               if (is.finite(row$PrA_bias)) sprintf("%.2f", row$PrA_bias) else "--",
               if (is.finite(row$PrA_cov)) sprintf("%.1f", row$PrA_cov) else "--",
               if (is.finite(row$PrA_real_cov)) sprintf("%.1f", row$PrA_real_cov) else "--",
               if (is.finite(row$PrA_sexp_cov)) sprintf("%.1f", row$PrA_sexp_cov) else "--",
               if (is.finite(row$PrB_RMSE)) sprintf("%.2f", row$PrB_RMSE) else "--",
               if (is.finite(row$PrB_bias)) sprintf("%.2f", row$PrB_bias) else "--",
               if (is.finite(row$PrB_cov)) sprintf("%.1f", row$PrB_cov) else "--",
               if (is.finite(row$PrB_real_cov)) sprintf("%.1f", row$PrB_real_cov) else "--",
               if (is.finite(row$PrB_sexp_cov)) sprintf("%.1f", row$PrB_sexp_cov) else "--",
               if (is.finite(row$pi11_RMSE)) sprintf("%.2f", row$pi11_RMSE) else "--",
               if (is.finite(row$pi11_cov)) sprintf("%.1f", row$pi11_cov) else "--",
               if (is.finite(row$PrAB_RMSE)) sprintf("%.2f", row$PrAB_RMSE) else "--",
               if (is.finite(row$PrAB_cov)) sprintf("%.1f", row$PrAB_cov) else "--",
               if (is.finite(row$PrBA_RMSE)) sprintf("%.2f", row$PrBA_RMSE) else "--",
               if (is.finite(row$PrBA_cov)) sprintf("%.1f", row$PrBA_cov) else "--")
    prev_latex <- c(prev_latex, sprintf("%s & %d & %s \\\\", gsub(pattern = "_", replacement = "\\\\_", x = row$model), row$n_kept, paste(pvals, collapse = " & ")))
  }
  prev_latex <- c(prev_latex, "%%%%", "\\hline", "\\hline", "%%%%", "\\end{tabular}}",
                  "%%%%", "\\par\\vspace{2pt}", "%%%%",
                  "{\\raggedright\\scriptfootnotesize",
                  "    $N$ = number of individuals; $V$ = verification fraction (i.e., the share of",
                  "    individuals receiving a reference test); clinical = the clinically informed priors",
                  "    of the APMS 2007 application; weak = the weakly informative priors of the APMS 2007",
                  "    application, with the prior standard deviations of Se and Sp multiplied by $1.5$.",
                  "\\par}", "%%%%", "\\end{table}", "%%%%", "%%%%", "%%%%", "%%%%", "")
}
prev_tex_out <- file.path(table_out_dir, "table_of_the_sim_prevalences_three_truths_in_LaTeX.txt")
writeLines(text = prev_latex, con = prev_tex_out)
conv_latex <- c("% Convergence and MCMC gate LaTeX tables written by R_table_the_CLC_MVOP_sim_results_for_the_paper.R",
                paste0("% Source directory: ", output_dir),
                paste0("% Cells summarised: ", nrow(summary_df)), "")
for (i in seq_len(nrow(scenarios))) {
  sc <- scenarios[i, , drop = FALSE]
  sub_df <- summary_df[(summary_df$DGM == sc$DGM) & (summary_df$N == sc$N) & (summary_df$V == sc$V) & (summary_df$prior_set == sc$prior_set), , drop = FALSE]
  cap_c <- sprintf("MCMC convergence diagnostics for %s, $N = %d$, $V = %d\\%%$, %s priors (share of fitted seeds passing $\\widehat{R} \\le 1.05$, divergences $\\le 1\\%%$, locked middle-band ESS target, and full gate, plus median $\\max \\widehat{R}$ and median locked middle-band ESS).",
                   gsub(pattern = "_", replacement = "\\\\_", x = sc$DGM), sc$N, sc$V, sc$prior_set)
  conv_latex <- c(conv_latex, "%%%%", "%%%%", "%%%%", "%%%%",
                  "\\begin{table}[H]", "%%%%", "\\centering", "%%%%",
                  "\\caption{\\footnotesize{", paste0("    ", cap_c), "}}",
                  sprintf("\\label{table_simulation_convergence_%s_N%d_V%d_%s}",
                          sc$DGM, sc$N, sc$V, sc$prior_set), "%%%%",
                  "\\resizebox{\\textwidth}{!}{", "%%%%",
                  "\\begin{tabular}{lrrr|rrrr|rr}", "%%%%", "\\hline", "\\hline",
                  "\\textbf{Model} & \\textbf{Iter} & $\\delta$ & $n_{\\text{fit}}$ & $\\widehat{R}\\le 1.05$ & $\\text{Div}\\le 1\\%$ & \\textbf{ESS ok} & \\textbf{Kept} & \\textbf{Med. $\\widehat{R}$} & \\textbf{Med. ESS} \\\\",
                  "%%%%", "\\hline", "\\hline", "%%%%")
  for (r in seq_len(nrow(sub_df))) {
    row <- sub_df[r, ]
    cvals <- c(sprintf("%d", as.integer(row$n_iter)),
               sprintf("%.2f", as.numeric(row$adapt_delta)),
               if (is.finite(row$n_fitted)) sprintf("%d", as.integer(row$n_fitted)) else "--",
               if (is.finite(row$pct_Rhat_ok)) sprintf("%.1f\\%%", row$pct_Rhat_ok) else "--",
               if (is.finite(row$pct_div_ok)) sprintf("%.1f\\%%", row$pct_div_ok) else "--",
               if (is.finite(row$pct_ess_ok)) sprintf("%.1f\\%%", row$pct_ess_ok) else "--",
               if (is.finite(row$pct_kept_gate)) sprintf("%.1f\\%%", row$pct_kept_gate) else "--",
               if (is.finite(row$med_max_Rhat)) sprintf("%.3f", row$med_max_Rhat) else "--",
               if (is.finite(row$med_ess)) sprintf("%.0f", row$med_ess) else "--")
    conv_latex <- c(conv_latex, sprintf("%s & %s \\\\", gsub(pattern = "_", replacement = "\\\\_", x = row$model), paste(cvals, collapse = " & ")))
  }
  conv_latex <- c(conv_latex, "%%%%", "\\hline", "\\hline", "%%%%", "\\end{tabular}}",
                  "%%%%", "\\par\\vspace{2pt}", "%%%%",
                  "{\\raggedright\\scriptfootnotesize",
                  "    $N$ = number of individuals; $V$ = verification fraction (i.e., the share of",
                  "    individuals receiving a reference test); clinical = the clinically informed priors",
                  "    of the APMS 2007 application; weak = the weakly informative priors of the APMS 2007",
                  "    application, with the prior standard deviations of Se and Sp multiplied by $1.5$.",
                  "\\par}", "%%%%", "\\end{table}", "%%%%", "%%%%", "%%%%", "%%%%", "")
}
conv_tex_out <- file.path(table_out_dir, "table_of_the_sim_convergence_for_the_paper_in_LaTeX.txt")
writeLines(text = conv_latex, con = conv_tex_out)
cat(sprintf("Wrote %d cells across %d scenarios:\n  CSV:        %s\n  LaTeX:      %s\n  Prev LaTeX: %s\n  Conv LaTeX: %s\n", nrow(summary_df), nrow(scenarios), csv_out, tex_out, prev_tex_out, conv_tex_out))

if ((if (exists("inputs") && !is.null(inputs[["CLC_SIM_MAKE_FIGURES"]])) inputs[["CLC_SIM_MAKE_FIGURES"]] else ("0")) == "1") {
  library(ggplot2)
  fig_dir <- file.path(table_out_dir, "figures_for_the_paper")
  if (!dir.exists(fig_dir)) dir.create(fig_dir)
  dgm_labels <- c("DGM_1" = "DGM 1 (pool corr, pool cut)",
                  "DGM_2" = "DGM 2 (sep corr, pool cut)",
                  "DGM_3" = "DGM 3 (pool corr, sep cut)",
                  "DGM_4" = "DGM 4 (sep corr, sep cut)",
                  "DGM_5" = "DGM 5 (2LC-MVOP corr)",
                  "DGM_6" = "DGM 6 (2LC-MVOP CI)")
  model_labels <- c("CLC_poolCorr_poolCut" = "CLC-MVOP (poolC, poolK)",
                    "CLC_sepCorr_poolCut"  = "CLC-MVOP (sepC, poolK)",
                    "CLC_poolCorr_sepCut"  = "CLC-MVOP (poolC, sepK)",
                    "CLC_sepCorr_sepCut"   = "CLC-MVOP (sepC, sepK)",
                    "2LCcorr"              = "2LC-MVOP-corr",
                    "2LCCI"                = "2LC-MVOP-CI",
                    "BRdep"                = "BR-dep",
                    "GSdep"                = "GS-dep",
                    "GSCI"                 = "GS-CI")
  prior_labels <- c("weak" = "Weak (SD x 1.5)", "clin" = "Clinical (SD x 1)")
  pf <- summary_df
  md <- unname(dgm_labels[pf$DGM])
  md[is.na(md)] <- pf$DGM[is.na(md)]
  ord_d <- c(intersect(names(dgm_labels), unique(pf$DGM)), setdiff(unique(pf$DGM), names(dgm_labels)))
  ord_dl <- unname(dgm_labels[ord_d])
  ord_dl[is.na(ord_dl)] <- ord_d[is.na(ord_dl)]
  pf$DGM_label <- factor(md, levels = unique(ord_dl))

  mm <- unname(model_labels[pf$model])
  mm[is.na(mm)] <- pf$model[is.na(mm)]
  ord_m <- c(intersect(names(model_labels), unique(pf$model)), setdiff(unique(pf$model), names(model_labels)))
  ord_ml <- unname(model_labels[ord_m])
  ord_ml[is.na(ord_ml)] <- ord_m[is.na(ord_ml)]
  pf$model_label <- factor(mm, levels = unique(ord_ml))

  mp <- unname(prior_labels[pf$prior_set])
  mp[is.na(mp)] <- pf$prior_set[is.na(mp)]
  pf$prior_label <- factor(mp, levels = c("Weak (SD x 1.5)", "Clinical (SD x 1)"))
  dc_tab <- unique(pf[, c("N", "V"), drop = FALSE])
  dc_tab <- dc_tab[order(dc_tab$N, dc_tab$V), , drop = FALSE]
  dc_levels <- sprintf("N=%d, V=%d%%", as.integer(dc_tab$N), as.integer(dc_tab$V))
  pf$design_cell <- factor(sprintf("N=%d, V=%d%%", as.integer(pf$N), as.integer(pf$V)), levels = dc_levels)
  base_theme <- theme_bw(base_size = 11) +
    theme(strip.background = element_rect(fill = "grey94", colour = "grey60"),
          strip.text = element_text(face = "bold", size = 9.5),
          axis.text.x = element_text(angle = 25, hjust = 1, size = 9),
          legend.position = "bottom", legend.box = "vertical",
          panel.grid.minor = element_blank())
  n_dgms <- length(unique(pf$DGM_label))

  ## Figure 1: Primary metric (RMSE in pp) -estimands on rows so every estimand has its own y-scale
  rmse_long <- rbind(data.frame(pf[, c("DGM_label", "model_label", "prior_label", "design_cell")], estimand = "Sensitivity\n(clinical)", RMSE = pf$Se_RMSE, stringsAsFactors = FALSE),
                     data.frame(pf[, c("DGM_label", "model_label", "prior_label", "design_cell")], estimand = "Specificity\n(clinical)", RMSE = pf$Sp_RMSE, stringsAsFactors = FALSE),
                     data.frame(pf[, c("DGM_label", "model_label", "prior_label", "design_cell")], estimand = "Pr(autism)", RMSE = pf$PrA_RMSE, stringsAsFactors = FALSE),
                     data.frame(pf[, c("DGM_label", "model_label", "prior_label", "design_cell")], estimand = "Pr(BPD)", RMSE = pf$PrB_RMSE, stringsAsFactors = FALSE),
                     data.frame(pf[, c("DGM_label", "model_label", "prior_label", "design_cell")], estimand = "Pr(both)", RMSE = pf$pi11_RMSE, stringsAsFactors = FALSE))
  rmse_long$estimand <- factor(rmse_long$estimand, levels = c("Sensitivity\n(clinical)", "Specificity\n(clinical)", "Pr(autism)", "Pr(BPD)", "Pr(both)"))
  w1 <- max(8.5, 3.0 * n_dgms + 2.5)
  g1 <- ggplot(rmse_long, aes(x = design_cell, y = RMSE, colour = model_label, shape = prior_label)) +
    geom_point(size = 2.8, position = position_dodge(width = 0.55)) +
    facet_grid(estimand ~ DGM_label, scales = "free_y") +
    labs(x = "Design cell (sample size N, verification fraction V)", y = "RMSE (percentage points, vs population truth)",
         colour = "Fitted model", shape = "Prior set", title = "Primary simulation metric: RMSE across DGMs, models, and design cells") +
    base_theme
  ggsave(file.path(fig_dir, "fig_1_sim_RMSE_overview.png"), g1, width = w1, height = 10.5, dpi = 300)
  ggsave(file.path(fig_dir, "fig_1_sim_RMSE_overview.pdf"), g1, width = w1, height = 10.5)

  ## Figure 2: Three-truth comparison (matched self-recovery model per DGM) -metrics on rows so RMSE, Bias, and Coverage each have their own y-scale
  ## (as override_settings_for_LKJ3_3_final.R:29-30: DGM_1 from the poolCorr_poolCut real fit, DGM_2 from the sepCorr_poolCut one)
  matched_model_of_dgm <- c("DGM_1" = "CLC_poolCorr_poolCut",
                            "DGM_2" = "CLC_sepCorr_poolCut",
                            "DGM_3" = "CLC_poolCorr_sepCut",
                            "DGM_4" = "CLC_sepCorr_sepCut",
                            "DGM_5" = "2LCcorr",
                            "DGM_6" = "2LCCI")
  is_matched_pf <- (pf$DGM %in% names(matched_model_of_dgm)) & (pf$model == unname(matched_model_of_dgm[pf$DGM]))
  pf2 <- if (any(is_matched_pf)) pf[is_matched_pf, , drop = FALSE] else pf
  tt_df <- rbind(data.frame(pf2[, c("DGM_label", "model_label", "prior_label", "design_cell")], estimand = "Pr(autism)", truth_def = "(a) Population", RMSE = pf2$PrA_RMSE, Bias = pf2$PrA_bias, Coverage = pf2$PrA_cov, stringsAsFactors = FALSE),
                 data.frame(pf2[, c("DGM_label", "model_label", "prior_label", "design_cell")], estimand = "Pr(autism)", truth_def = "(b) Realised sample", RMSE = pf2$PrA_real_RMSE, Bias = pf2$PrA_real_bias, Coverage = pf2$PrA_real_cov, stringsAsFactors = FALSE),
                 data.frame(pf2[, c("DGM_label", "model_label", "prior_label", "design_cell")], estimand = "Pr(autism)", truth_def = "(c) Sample-expected", RMSE = pf2$PrA_sexp_RMSE, Bias = pf2$PrA_sexp_bias, Coverage = pf2$PrA_sexp_cov, stringsAsFactors = FALSE),
                 data.frame(pf2[, c("DGM_label", "model_label", "prior_label", "design_cell")], estimand = "Pr(BPD)", truth_def = "(a) Population", RMSE = pf2$PrB_RMSE, Bias = pf2$PrB_bias, Coverage = pf2$PrB_cov, stringsAsFactors = FALSE),
                 data.frame(pf2[, c("DGM_label", "model_label", "prior_label", "design_cell")], estimand = "Pr(BPD)", truth_def = "(b) Realised sample", RMSE = pf2$PrB_real_RMSE, Bias = pf2$PrB_real_bias, Coverage = pf2$PrB_real_cov, stringsAsFactors = FALSE),
                 data.frame(pf2[, c("DGM_label", "model_label", "prior_label", "design_cell")], estimand = "Pr(BPD)", truth_def = "(c) Sample-expected", RMSE = pf2$PrB_sexp_RMSE, Bias = pf2$PrB_sexp_bias, Coverage = pf2$PrB_sexp_cov, stringsAsFactors = FALSE))
  tt_df$truth_def <- factor(tt_df$truth_def, levels = c("(a) Population", "(b) Realised sample", "(c) Sample-expected"))
  tt_metrics <- rbind(data.frame(tt_df[, c("DGM_label", "model_label", "prior_label", "design_cell", "estimand", "truth_def")], metric = "RMSE (pp)", value = tt_df$RMSE, ref_line = NA_real_, stringsAsFactors = FALSE),
                      data.frame(tt_df[, c("DGM_label", "model_label", "prior_label", "design_cell", "estimand", "truth_def")], metric = "Bias (pp)", value = tt_df$Bias, ref_line = 0.0, stringsAsFactors = FALSE),
                      data.frame(tt_df[, c("DGM_label", "model_label", "prior_label", "design_cell", "estimand", "truth_def")], metric = "95% CrI Coverage (%)", value = tt_df$Coverage, ref_line = 95.0, stringsAsFactors = FALSE))
  tt_metrics <- tt_metrics[is.finite(tt_metrics$value), , drop = FALSE]
  tt_metrics$metric <- factor(tt_metrics$metric, levels = c("RMSE (pp)", "Bias (pp)", "95% CrI Coverage (%)"))
  tt_metrics$col_group <- factor(paste0(as.character(tt_metrics$DGM_label), "\n", tt_metrics$estimand))
  ref_df <- unique(tt_metrics[!is.na(tt_metrics$ref_line), c("metric", "ref_line")])
  w2 <- max(10.5, 4.8 * n_dgms + 2.0)
  g2 <- ggplot(tt_metrics, aes(x = design_cell, y = value, colour = truth_def, shape = prior_label)) +
    geom_hline(data = ref_df, aes(yintercept = ref_line), linetype = "dashed", colour = "grey45", linewidth = 0.5) +
    geom_point(size = 2.6, position = position_dodge(width = 0.6)) +
    facet_grid(metric ~ col_group, scales = "free_y") +
    scale_colour_manual(values = c("(a) Population" = "#1b9e77", "(b) Realised sample" = "#d95f02", "(c) Sample-expected" = "#7570b3")) +
    labs(x = "Design cell (N, V)", y = "Metric value", colour = "Truth definition", shape = "Prior set",
         title = "Matched-model prevalence recovery under population, realised finite-sample, and sample-expected truths") +
    base_theme
  ggsave(file.path(fig_dir, "fig_2_sim_three_truths_prevalence.png"), g2, width = w2, height = 8.5, dpi = 300)
  ggsave(file.path(fig_dir, "fig_2_sim_three_truths_prevalence.pdf"), g2, width = w2, height = 8.5)

  ## Figure 3: Clinical-band Se, Sp, and pi_11 -metrics on rows so every panel has its own y-scale
  acc_df <- rbind(data.frame(pf[, c("DGM_label", "model_label", "prior_label", "design_cell")], panel = "Se\nMean |Bias| (pp)", value = pf$Se_abs_bias, ref_line = 0.0, stringsAsFactors = FALSE),
                  data.frame(pf[, c("DGM_label", "model_label", "prior_label", "design_cell")], panel = "Se\n95% CrI Cvg (%)", value = pf$Se_cov, ref_line = 95.0, stringsAsFactors = FALSE),
                  data.frame(pf[, c("DGM_label", "model_label", "prior_label", "design_cell")], panel = "Sp\nMean |Bias| (pp)", value = pf$Sp_abs_bias, ref_line = 0.0, stringsAsFactors = FALSE),
                  data.frame(pf[, c("DGM_label", "model_label", "prior_label", "design_cell")], panel = "Sp\n95% CrI Cvg (%)", value = pf$Sp_cov, ref_line = 95.0, stringsAsFactors = FALSE),
                  data.frame(pf[, c("DGM_label", "model_label", "prior_label", "design_cell")], panel = "Pr(both)\n95% CrI Cvg (%)", value = pf$pi11_cov, ref_line = 95.0, stringsAsFactors = FALSE))
  acc_df$panel <- factor(acc_df$panel, levels = c("Se\nMean |Bias| (pp)", "Se\n95% CrI Cvg (%)", "Sp\nMean |Bias| (pp)", "Sp\n95% CrI Cvg (%)", "Pr(both)\n95% CrI Cvg (%)"))
  ref_acc <- unique(acc_df[, c("panel", "ref_line")])
  g3 <- ggplot(acc_df, aes(x = design_cell, y = value, colour = model_label, shape = prior_label)) +
    geom_hline(data = ref_acc, aes(yintercept = ref_line), linetype = "dashed", colour = "grey45", linewidth = 0.5) +
    geom_point(size = 2.7, position = position_dodge(width = 0.55)) +
    facet_grid(panel ~ DGM_label, scales = "free_y") +
    labs(x = "Design cell (N, V)", y = "Metric value", colour = "Fitted model", shape = "Prior set",
         title = "Clinical-band accuracy and comorbidity bias and 95% credible-interval coverage") +
    base_theme
  ggsave(file.path(fig_dir, "fig_3_sim_accuracy_bias_and_coverage.png"), g3, width = w1, height = 10.5, dpi = 300)
  ggsave(file.path(fig_dir, "fig_3_sim_accuracy_bias_and_coverage.pdf"), g3, width = w1, height = 10.5)
  cat(sprintf("  Figures: %s (3 PNG + 3 PDF)\n", fig_dir))
}
##
## The rows of the paper's table of the gap of each model to the best model are written by
## R_table_the_CLC_MVOP_sim_ranking_tables.R, which reads the same CSV.
