## The ESS per gradient of each CLC fit named in APMS_ESS_PER_GRADIENT_FITS (the paths of its .rds files, comma-separated): the min ESS
## of interest (the prevalences and the Se / Sp at the clinical bands, the runner's min_ess_interest), the gradients of sampling
## (chains x iterations x L, L = tau_main / eps_main, the leapfrog steps of one iteration) and the seconds of sampling
files_of_the_fits <- strsplit(x = Sys.getenv("APMS_ESS_PER_GRADIENT_FITS"), split = ",", fixed = TRUE)[[1]]
rows <- list()
for (file_of_the_fit in files_of_the_fits) {
        fit <- readRDS(file = file_of_the_fit)
        hmc_info <- fit$hmc_info
        L <- hmc_info$tau_main / hmc_info$eps_main
        n_gradients <- hmc_info$n_chains_sampling * hmc_info$n_iter * L
        min_ess <- fit$interest_diagnostics$min_ess_interest
        rows[[length(rows) + 1]] <- data.frame(fit = basename(file_of_the_fit),
                                              chains_x_iter = paste0(hmc_info$n_chains_sampling, " x ", hmc_info$n_iter),
                                              eps = signif(hmc_info$eps_main, 3),
                                              tau = signif(hmc_info$tau_main, 3),
                                              L = round(L, 1),
                                              min_ESS = round(min_ess),
                                              worst = fit$interest_diagnostics$worst_param_interest,
                                              gradients_millions = round(n_gradients / 1e6, 3),
                                              ESS_per_gradient = signif(min_ess / n_gradients, 3),
                                              ESS_per_second = signif(min_ess / fit$timing$sample_sec, 3),
                                              diffusion_HMC = hmc_info$diffusion_HMC)
}
table_of_the_fits <- do.call(rbind, rows)
print(table_of_the_fits, row.names = FALSE)
## (APMS_ESS_PER_GRADIENT_TSV given: the rows are also added to that file, with the replicate named in APMS_ESS_PER_GRADIENT_REPLICATE)
tsv_file <- Sys.getenv("APMS_ESS_PER_GRADIENT_TSV", unset = "")
if (tsv_file != "") {
        table_of_the_fits$replicate <- Sys.getenv("APMS_ESS_PER_GRADIENT_REPLICATE", unset = "")
        write.table(x = table_of_the_fits, file = tsv_file, sep = "\t", row.names = FALSE, quote = FALSE,
                    append = file.exists(tsv_file), col.names = !file.exists(tsv_file))
}
