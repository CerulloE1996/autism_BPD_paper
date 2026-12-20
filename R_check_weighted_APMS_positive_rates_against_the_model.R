## the APMS 2007 survey-weighted positive rate of every test at every cut-off, against the rate each real fit implies
## (sum over the four classes of Pr(class) x Pr(positive | class)), and the most false positives the class without
## the condition can make: its 1 - Sp can be no bigger than the whole observed positive rate; then the LaTeX rows of the paper's
## tables of the published APMS 2007 prevalences, reproduced from the survey data and step by step to CLC-MVOP (at the end)
## (run from the repository folder: it reads apms07arch.dta, the APMS 2007 survey data, which is never made public, and the
##  saved fits in real_APMS_CLC_MVOP_fits)
setwd(getwd())
raw <-foreign::read.dta("apms07arch.dta", convert.factors = FALSE)
v <- function(nm) raw[[which(tolower(names(raw)) == tolower(nm))]]
cat("weight-like variables:", grep("wt|weight", names(raw), value = TRUE, ignore.case = TRUE), "\n")
w1 <- v("wt_ints1")   ## the APMS 2007 phase-1 interview weight
bpd_crit_items <- list("PD73", "PD74", c("PD75", "PD76", "PD77", "PD78"), "PD79", c("PD80", "PD81"), "PD82", "PD83", c("PD84", "PD85", "PD86"), "PD87")
pd_mat <- as.matrix(raw[, paste0("PD", 73:87)])
## the BPD screen score exactly as the model's data (R_bridge_APMS_2007.R): identity needs all four items, self-harm both,
## anger two or more; the any-item rule overstated the score
## pd_allmis <- apply(is.na(pd_mat) | pd_mat < 0, 1L, all)
## bpd_scr <- rowSums(sapply(bpd_crit_items, function(items) as.integer(rowSums(pd_mat[, items, drop = FALSE] == 1, na.rm = TRUE) > 0)))
pd_allmis <- rowSums(pd_mat == 1L | pd_mat == 2L, na.rm = TRUE) == 0L
bpd_required <- c(1L, 1L, 4L, 1L, 2L, 1L, 1L, 2L, 1L)
bpd_scr <- Reduce(`+`, Map(function(items, required) {
                 as.integer(rowSums(pd_mat[, items, drop = FALSE] == 1, na.rm = TRUE) >= required)
             }, bpd_crit_items, bpd_required))
bpd_scr[pd_allmis] <- NA_real_
aq20 <- as.numeric(v("DVTotal"))
aq20[aq20 < 0] <- NA
ados <- as.numeric(v("comrsitot2"))
ados[!(v("ADOSDone") %in% 1) | ados < 0] <- NA
scid <- as.numeric(v("St2BDSc"))
scid[!(v("SCIDDone") %in% 1) | scid < 0] <- NA
rate <- function(x, w, k) { ok <- !is.na(x) & !is.na(w) & w > 0; 100 * sum(w[ok] * (x[ok] >= k)) / sum(w[ok]) }
obs <- rbind(data.frame(test = 1, k = 4:13, rate = sapply(4:13, function(k) rate(ados, v("ASDwt"), k))),
             data.frame(test = 2, k = 2:7, rate = sapply(2:7, function(k) rate(scid, v("bdpd_wt"), k))),
             data.frame(test = 3, k = 3:16, rate = sapply(3:16, function(k) rate(aq20, w1, k))),
             data.frame(test = 4, k = 2:8, rate = sapply(2:8, function(k) rate(bpd_scr, w1, k))))
tests <- c("ADOS-4", "SCID-II", "AQ-20", "BPD screen")
newest <- function(p) { f <- list.files("real_APMS_CLC_MVOP_fits", pattern = p, full.names = TRUE); f[order(file.mtime(f), decreasing = TRUE)][1] }
fits <- c(fit9_modern = newest("set1_weak_tightened_modern_SW06.*iter250_chains32_no_pooling.*PrAgivenB.*rds$"),
          fit11_old = grep("PrAgivenB|prior_only", list.files("real_APMS_CLC_MVOP_fits", pattern = "set2_weak_tightened_old2007_SW06.*iter1000_chains32_no_pooling.*rds$", full.names = TRUE), value = TRUE, invert = TRUE)[1])
md <- function(g, p) { r <- g$`50%`[g$parameter == p]; if (length(r) == 0) NA else r }
for (nm in names(fits)) {
        if (is.na(fits[[nm]]) || !file.exists(fits[[nm]])) { message("no saved fit for ", nm, " in real_APMS_CLC_MVOP_fits: left out"); next }
        g <- readRDS(fits[[nm]])$summary_generated_quantities
        prev <- sapply(1:4, function(c) md(g, sprintf("prev_overall[%d]", c)))
        cond <- c(1, 2, 1, 2)   ## the condition each test measures (1 = autism, 2 = BPD)
        neg_class <- function(t) if (cond[t] == 1) c(1, 3) else c(1, 2)   ## classes without the test's condition
        obs[[paste0("implied_", nm)]] <- NA
        obs[[paste0("FPR_", nm)]] <- NA
        for (i in seq_len(nrow(obs))) {
                t <- obs$test[i]; k <- obs$k[i]
                pp <- sapply(1:4, function(c) md(g, sprintf("Pr_positive_survey_averaged_ord[%d,%d,%d]", c, t, k)))
                obs[[paste0("implied_", nm)]][i] <- 100 * sum(prev * pp)
                nc <- neg_class(t)
                obs[[paste0("FPR_", nm)]][i] <- 100 * sum(prev[nc] * pp[nc]) / sum(prev[nc])
        }
        cat("\n", nm, ": prev_overall (00, 10, 01, 11) =", round(100 * prev, 2), "\n")
}
obs$test <- tests[obs$test]
obs$max_FPR_allowed <- obs$rate
print(format(obs, digits = 3), row.names = FALSE)
##
##
## ---- the paper's two tables of the published APMS 2007 prevalences, as LaTeX rows: autism = ADOS-4 >= 10 with the ADOS-4
##      phase-two weight (ASDwt), BPD = SCID-II >= 5 with the SCID-II phase-two weight (bdpd_wt). The first table: the published
##      figures, the weighted phase-two cases over the whole phase one (his design-weighted prevalence of scadfeaw.R:332-340, sum(w *
##      case) / N), the weighted rate amongst those assessed (rate() above, sum(w * case) / sum(w)) and the share of the phase-one
##      population their phase-two weights represent (the first over the second). The second: the published figures, then the same
##      reference tests missing at random given the screen score with no model, then the saved fits (perfect references, CLC-MVOP,
##      prior-only)
##
## his design-weighted prevalence, scadfeaw.R:332-340 line for line, with its inputs as scadfeaw.R:86-134 makes them
DESIGN_WEIGHTED <- local({
    ados      <- as.numeric(raw$comrsitot2)
    bpd_crit  <- as.numeric(raw$St2BDSc)
    obs_R_A <- as.integer(raw$ADOSDone == 1 & ados >= 0)
    obs_R_B <- as.integer(raw$SCIDDone == 1 & bpd_crit >= 0)
    N_all <- nrow(raw)
    w_B <- as.numeric(v("bdpd_wt"))
    w_A <- as.numeric(v("ASDwt"))
    ##
    ok_B <- obs_R_B == 1L & !is.na(w_B) & w_B > 0
    ok_A <- obs_R_A == 1L & !is.na(w_A) & w_A > 0
    ##
    DESIGN_WEIGHTED <- c(prev_A = sum(w_A[ok_A] * (ados[ok_A]     >= 10)) / N_all,
                         prev_B = sum(w_B[ok_B] * (bpd_crit[ok_B] >=  5)) / N_all)
    DESIGN_WEIGHTED
})
##
## his mar_rate, taken from his script in this folder without running it (only its definition is evaluated):
## R_check_MAR_population_rates_of_ADOS_and_SCID_from_the_model_data.R:13-20, each person gets the rate amongst the assessed of their
## cell, averaged with the phase-1 weight w; here the cell is the screen score itself, AQ-20 for autism and the BPD screen for BPD, so
## its two fallbacks cell2 and pop are the same cell and a score with nobody assessed drops out
for (e in parse(file = "R_check_MAR_population_rates_of_ADOS_and_SCID_from_the_model_data.R")) {
        if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("mar_rate"))) eval(e)
}
published_prevalence <- c(autism = "0.98", BPD = "0.4")   ## the published APMS 2007 estimates, in % (the paper's two citations)
references_of_the_two_conditions <- list(autism = list(score = ados, cutoff = 10, weight = v("ASDwt"), screen = aq20, design_weighted = "prev_A"),
                                         BPD = list(score = scid, cutoff = 5, weight = v("bdpd_wt"), screen = bpd_scr, design_weighted = "prev_B"))
w <- w1
cells_of_the_survey <- list()
for (condition in names(references_of_the_two_conditions)) {
        r <- references_of_the_two_conditions[[condition]]
        rate_amongst_assessed <- rate(r$score, r$weight, r$cutoff)
        cell <- r$screen; cell2 <- r$screen; pop <- r$screen
        cells_of_the_survey[[condition]] <- c(cases_over_phase_one = sprintf("%.2f\\%%", 100 * DESIGN_WEIGHTED[[r$design_weighted]]),
                                              rate_amongst_assessed = sprintf("%.2f\\%% (%d assessed)", rate_amongst_assessed, sum(!is.na(r$score))),
                                              share_of_phase_one = sprintf("%.0f\\%%", 100 * (100 * DESIGN_WEIGHTED[[r$design_weighted]]) / rate_amongst_assessed),
                                              missing_at_random = sprintf("%.2f\\%%", mar_rate(as.numeric(r$score >= r$cutoff))))
}
published_row <- paste0(" & ", published_prevalence[["autism"]], "\\% & ", published_prevalence[["BPD"]], "\\% \\\\")
rows_of_the_first_table <- paste0("Published", published_row)
rows_of_the_second_table <- paste0("Published (everyone outside the phase-two weights counted as a non-case)", published_row)
labels_of_the_survey_cells <- c(cases_over_phase_one = "Weighted phase-two cases / whole phase-one weighted population",
                                rate_amongst_assessed = "Weighted rate amongst those assessed",
                                share_of_phase_one = "Share of the phase-one weighted population that the phase-two weights of those assessed represent",
                                missing_at_random = "No model, reference tests missing at random given the screen score")
for (cell_name in names(labels_of_the_survey_cells)) {
        row <- paste0(labels_of_the_survey_cells[[cell_name]], " & ", cells_of_the_survey$autism[[cell_name]], " & ", cells_of_the_survey$BPD[[cell_name]], " \\\\")
        if (cell_name == "missing_at_random") rows_of_the_second_table <- c(rows_of_the_second_table, row) else rows_of_the_first_table <- c(rows_of_the_first_table, row)
}
##
## ---- the saved fits of the second table: median (2.5%, 97.5%) in percent of the prevalences of autism and of BPD over the whole
##      survey, as his posteriors script does it (R_table_the_posteriors_of_the_best_CLC_fits_side_by_side.R: the quantile matrix of
##      a set of fits and its lowest and highest median, :530-536; two significant figures as fn_cell, :203-204, for the CLC-MVOP
##      fits; two decimals as :536 for the perfect-reference fits; one decimal as fn_cell, :207, for the prior-only fits); each
##      cell then loses its $ signs and gets its \% signs
fits_dir <- "real_APMS_CLC_MVOP_fits"
## the perfect-reference fits (binary ADOS-4 at the definition's cut-off and binary SCID-II >= 5 as perfect references), 2500 iterations:
## _dep = partial conditional independence (only the AQ-20 - BPD screen correlation free), _CI = conditional independence
files_of_the_perfect_reference_fits <- list.files(fits_dir, pattern = "^CLC_MVOP_.*_N7403_iter2500.*_lb_GS(7|10)_(dep|CI)_.*[.]rds$")
files_of_the_perfect_reference_fits <- files_of_the_perfect_reference_fits[!grepl("_draws[.]rds$|_loo", files_of_the_perfect_reference_fits)]
tags_of_the_perfect_reference_fits <- c(GS7_dep = "Perfect references, modern definition (ADOS-4 $\\geq 7$, SCID-II $\\geq 5$), partial conditional independence, every prevalence covariate",
                                        GS7_CI = "Perfect references, modern definition (ADOS-4 $\\geq 7$, SCID-II $\\geq 5$), conditional independence, every prevalence covariate",
                                        GS10_dep = "Perfect references, old definition (ADOS-4 $\\geq 10$, SCID-II $\\geq 5$), partial conditional independence, every prevalence covariate",
                                        GS10_CI = "Perfect references, old definition (ADOS-4 $\\geq 10$, SCID-II $\\geq 5$), conditional independence, every prevalence covariate")
## the top set and the old-definition fit, from the saved ranking of every locked-baseline fit by marginal LOO (its model numbers)
ranking <- readRDS(file.path(fits_dir, "ranking_of_every_locked_baseline_CLC_MVOP_fit_by_marginal_LOO.rds"))
model_of_the_old_definition <- which(grepl("_old2007_", ranking$files_of_every_fit))
if (length(model_of_the_old_definition) != 1) stop(length(model_of_the_old_definition), " ranked fits with the old autism definition (one wanted)")
## the prior-only fits of the modern-definition model (1) and of the old-definition model, as in the paper's prior-only check tables
files_of_the_prior_only_fits <- c(modern = "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N100_iter500_chains48_prior_only_no_pooling_LKJ_4_4_4_4_popmed4K50SD1_L1_sepL4_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg_acc4_ASPDcells_consent_MargPrMod_ClinGaps_prev_IQ_qual_socio.rds",
                                  old = "CLC_MVOP_set4_clin_old2007_free_corr_lbl1LB_real_APMS_N100_iter500_chains48_prior_only_popmed4K50SD1_nuisance__po_m22_K50SD1_PrBnotA_PrAgivenB_SeSpMarg_acc_step_4_ASPD_cells_consent_marginal_priors_modern_explicit_clinical_gaps.rds")
rows_of_the_fits <- data.frame(label = c(unname(tags_of_the_perfect_reference_fits),
                                         "CLC-MVOP, modern definition of autism, the top set (lowest - highest)",
                                         paste0("CLC-MVOP, old definition of autism, model (", model_of_the_old_definition, ")"),
                                         "Prior, modern definition of autism",
                                         "Prior, old definition of autism"),
                               digits = c(rep("two decimals", 4), rep("two significant figures", 2), rep("one decimal", 2)),
                               stringsAsFactors = FALSE)
files_of_each_row <- list()
for (tag in names(tags_of_the_perfect_reference_fits)) {
        f <- files_of_the_perfect_reference_fits[grepl(paste0("_lb_", tag, "_"), files_of_the_perfect_reference_fits)]
        if (length(f) != 1) stop(length(f), " saved fits for the perfect references ", tag, " (one wanted)")
        files_of_each_row[[length(files_of_each_row) + 1]] <- f
}
files_of_each_row[[5]] <- ranking$files_of_every_fit[ranking$models_of_the_best_fits]   ## (the top set: its lowest and highest median, each with its own interval)
files_of_each_row[[6]] <- ranking$files_of_every_fit[model_of_the_old_definition]
files_of_each_row[[7]] <- files_of_the_prior_only_fits[["modern"]]
files_of_each_row[[8]] <- files_of_the_prior_only_fits[["old"]]
for (i in 1:nrow(rows_of_the_fits)) {
  files_of_the_row <- files_of_each_row[[i]]
  cells <- c()
  for (parameter in c("prev_A_overall", "prev_B_overall")) {
    q <- matrix(NA, nrow = length(files_of_the_row), ncol = 3)
    for (j in 1:length(files_of_the_row)) {
      g <- as.data.frame(readRDS(file = file.path(fits_dir, files_of_the_row[j]))$summary_generated_quantities)
      if (sum(g$parameter == parameter) != 1) stop(paste0("fit ", files_of_the_row[j], " has not got exactly one ", parameter))
      q[j, ] <- 100 * unlist(g[g$parameter == parameter, c("50%", "2.5%", "97.5%")])
    }
    cell <- c()
    for (j in unique(c(which.min(q[, 1]), which.max(q[, 1])))) {
      if (rows_of_the_fits$digits[i] == "two significant figures") {
        f <- formatC(signif(q[j, ], 2), digits = 2, format = "fg", flag = "#")
        f <- sub(pattern = "\\.$", replacement = "", x = f)
        cell <- c(cell, paste0("$", f[1], "$ $(", f[2], ", ", f[3], ")$"))
      } else if (rows_of_the_fits$digits[i] == "two decimals") {
        cell <- c(cell, sprintf("$%.2f$ $(%.2f, %.2f)$", q[j, 1], q[j, 2], q[j, 3]))
      } else {
        cell <- c(cell, sprintf("$%.1f$ $(%.1f, %.1f)$", q[j, 1], q[j, 2], q[j, 3]))
      }
    }
    cells <- c(cells, gsub(pattern = "([0-9.]+)", replacement = "\\1\\\\%", x = gsub(pattern = "$", replacement = "", x = paste(cell, collapse = " - "), fixed = TRUE)))
  }
  rows_of_the_second_table <- c(rows_of_the_second_table, paste0(rows_of_the_fits$label[i], " & ", cells[1], " & ", cells[2], " \\\\"))
}
lines_of_the_two_tables <- c("%%%% ---- the published APMS 2007 prevalences reproduced from the survey data (Estimate & Autism & BPD)")
for (rows in list(rows_of_the_first_table, "", rows_of_the_second_table)) {
        if (identical(rows, "")) { lines_of_the_two_tables <- c(lines_of_the_two_tables, "", "", "%%%% ---- step by step from the published APMS 2007 estimates to CLC-MVOP (Estimate & Autism & BPD)"); next }
        for (i in seq_along(rows)) lines_of_the_two_tables <- c(lines_of_the_two_tables, rows[i], if (i < length(rows)) c("%%%%", "\\hline", "%%%%"))
}
writeLines(lines_of_the_two_tables, con = file.path("paper_tables_of_the_locked_baseline", "output_of_the_published_APMS_prevalence_tables.txt"))
cat(lines_of_the_two_tables, sep = "\n")
