## Checks the marginal Se and Sp of a saved CLC-MVOP prior-only fit against the stored
## MetaOrdDTA prior-only summary on disk across the locked middle band of each test
## (R_locked_APMS_middle_bands.R). Every middle-band difference on the probability scale
## must be at most 0.05.
default_clc_run <- paste0(
        "CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N100_iter500_chains48_prior_only",
        "_no_pooling_LKJ_4_4_4_4_popmed4K50SD1_L1_sepL4_PrA_2_10_PrBnotA_PrAgivenB_SeSpMarg",
        "_acc4_ASPDcells_consent_MargPrMod_ClinGaps_prev_IQ_qual_socio")
inputs <- get0("inputs",
               inherits = TRUE,
               ifnotfound = list(clc_run = default_clc_run,
                                 tag_of_the_check = "locked_baseline_separate_SDx1",
                                 max_allowed_diff = 0.05))

repo_dir <- getwd()
source(file.path(repo_dir, "R_locked_APMS_middle_bands.R"))
source(file.path(repo_dir, "R_min_ESS_over_the_clinical_bands_and_the_prevalences.R"))
fits_dir <- file.path(repo_dir, "real_APMS_CLC_MVOP_fits")

clc_path <- file.path(fits_dir, paste0(inputs$clc_run, ".rds"))
if (!file.exists(clc_path)) stop("Missing CLC prior-only fit: ", clc_path)
fit <- readRDS(clc_path)
sd0 <- fit$stan_data
gq <- as.data.frame(fit$summary_generated_quantities, check.names = FALSE)
pooled_cutpoints <- !is.null(sd0$pool_cutpoints_across_classes) && (sd0$pool_cutpoints_across_classes == 1)
clc_min_ess <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(gq)
cat("CLC fit:", inputs$clc_run, "| use_Se_Sp_prior:", sd0$use_Se_Sp_prior,
    "| use_pop_Se_Sp_prior:", sd0$use_pop_Se_Sp_prior,
    "| pooled cut-points:", pooled_cutpoints,
    "| 3-ESS min:", round(clc_min_ess, 1), "\n")

bands <- fn_get_locked_APMS_middle_bands()$by_index
test_names <- c("ADOS-4", "SCID-II", "AQ-20", "BPD screen")
rows_all <- list()
for (t in 1:4) {
        meta_file <- file.path(
                fits_dir,
                paste0("MetaOrdDTA_prior_only_against_the_CLC_marginal_prior_",
                       inputs$tag_of_the_check, "_test_", t, ".rds"))
        if (!file.exists(meta_file)) stop("Missing stored MetaOrdDTA prior-only file: ", meta_file)
        meta <- as.data.frame(readRDS(meta_file), check.names = FALSE)
        for (k in bands[[t]]) {
                for (acc in c("Se", "Sp")) {
                        param <- sprintf("%s_overall_ord[%d,%d,%d]", acc, sd0$n_pops + 1L, t, k)
                        hit_clc <- which(gq$parameter == param)
                        hit_meta <- which(meta$quantity == acc & meta$threshold == k)
                        if (length(hit_clc) != 1L) stop("Missing CLC summary row: ", param)
                        if (length(hit_meta) != 1L) {
                                stop("Missing MetaOrdDTA row: ", test_names[t], " ", acc, " >= ", k)
                        }
                        clc_med <- as.numeric(gq[hit_clc, "50%"])
                        meta_med <- as.numeric(meta$prior_median[hit_meta])
                        rows_all[[length(rows_all) + 1L]] <- data.frame(
                                test = test_names[t],
                                threshold = k,
                                quantity = acc,
                                clc_median = round(clc_med, 4),
                                clc_lower = round(as.numeric(gq[hit_clc, "2.5%"]), 4),
                                clc_upper = round(as.numeric(gq[hit_clc, "97.5%"]), 4),
                                meta_median = round(meta_med, 4),
                                meta_lower = round(as.numeric(meta$prior_lower[hit_meta]), 4),
                                meta_upper = round(as.numeric(meta$prior_upper[hit_meta]), 4),
                                abs_diff = round(abs(clc_med - meta_med), 4),
                                meta_3ESS = round(as.numeric(meta$ESS[hit_meta]), 1),
                                stringsAsFactors = FALSE)
                }
        }
}
comparison_df <- do.call(rbind, rows_all)
print(comparison_df, row.names = FALSE)
max_diff <- max(comparison_df$abs_diff)
cat(sprintf("Locked middle-band rows checked: %d | max |CLC - MetaOrdDTA| = %.4f (limit %.2f)\n",
            nrow(comparison_df), max_diff, inputs$max_allowed_diff))
if (!is.finite(max_diff) || max_diff > inputs$max_allowed_diff) {
        stop(sprintf("Prior-only middle-band mismatch %.4f exceeds %.2f", max_diff, inputs$max_allowed_diff))
}
