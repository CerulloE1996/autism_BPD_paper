## The ESS per gradient of each CLC fit named in inputs$fits (the paths of its .rds files, comma-separated): the 3-ESS clinical
## minimum (the five prevalences and the marginal Se / Sp across the locked clinical middle bands), the gradients of sampling
## (chains x iterations x L, L = tau_main / eps_main, the leapfrog steps of one iteration) and the seconds of sampling
inputs <- get0("inputs",
               inherits = TRUE,
               ifnotfound = list(fits = character(0), tsv_file = "", replicate = ""))
repo_dir <- getwd()
source(file.path(repo_dir, "R_locked_APMS_middle_bands.R"))
source(file.path(repo_dir, "R_min_ESS_over_the_clinical_bands_and_the_prevalences.R"))
files_of_the_fits <- inputs$fits
if (length(files_of_the_fits) == 1L && grepl(",", files_of_the_fits, fixed = TRUE)) {
        files_of_the_fits <- strsplit(x = files_of_the_fits, split = ",", fixed = TRUE)[[1]]
}
files_of_the_fits <- files_of_the_fits[nzchar(files_of_the_fits)]
rows <- list()
for (file_of_the_fit in files_of_the_fits) {
        fit <- readRDS(file = file_of_the_fit)
        hmc_info <- fit$hmc_info
        L <- hmc_info$tau_main / hmc_info$eps_main
        n_gradients <- hmc_info$n_chains_sampling * hmc_info$n_iter * L
        if (is.null(fit$summary_generated_quantities)) {
                stop("Missing summary_generated_quantities in ", file_of_the_fit)
        }
        gq_fit <- as.data.frame(fit$summary_generated_quantities, check.names = FALSE)
        clin_rows <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(summary_of_the_fit = gq_fit,
                                                                            return_clinical_rows = TRUE)
        clin_df <- gq_fit[clin_rows, , drop = FALSE]
        clin_ess <- as.matrix(clin_df[, c("n_eff", "n_eff_tail", "n_eff_sd"), drop = FALSE])
        min_ess <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(gq_fit)
        worst_idx <- if (is.finite(min_ess)) {
                which(clin_ess == min_ess, arr.ind = TRUE)[1L, "row"]
        } else {
                NA_integer_
        }
        worst_param <- if (!is.na(worst_idx)) as.character(clin_df$parameter[worst_idx]) else NA_character_
        rows[[length(rows) + 1]] <- data.frame(fit = basename(file_of_the_fit),
                                              chains_x_iter = paste0(hmc_info$n_chains_sampling, " x ", hmc_info$n_iter),
                                              eps = signif(hmc_info$eps_main, 3),
                                              tau = signif(hmc_info$tau_main, 3),
                                              L = round(L, 1),
                                              min_ESS = round(min_ess),
                                              worst = worst_param,
                                              gradients_millions = round(n_gradients / 1e6, 3),
                                              ESS_per_gradient = signif(min_ess / n_gradients, 3),
                                              ESS_per_second = signif(min_ess / fit$timing$sample_sec, 3),
                                              diffusion_HMC = hmc_info$diffusion_HMC)
}
table_of_the_fits <- do.call(rbind, rows)
print(table_of_the_fits, row.names = FALSE)
tsv_file <- if (is.null(inputs$tsv_file)) "" else inputs$tsv_file
if (nzchar(tsv_file)) {
        table_of_the_fits$replicate <- if (is.null(inputs$replicate)) "" else inputs$replicate
        write.table(x = table_of_the_fits, file = tsv_file, sep = "\t", row.names = FALSE, quote = FALSE,
                    append = file.exists(tsv_file), col.names = !file.exists(tsv_file))
}
