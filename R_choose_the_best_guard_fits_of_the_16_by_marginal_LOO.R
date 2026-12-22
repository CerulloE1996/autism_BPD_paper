## The 16 guard fits of the paper's design (modern autism definition; Se priors clinical / population-informed x Pr(autism) prior
## default / 2-10% x Se/Sp mult x1 / x2; cut-points pooled across the 4 classes / not pooled; all covariates, the kappa prior
## log(50) SD 0.50), ranked by their marginal LOO (1024 draws, C++). A fit under the hard minimum ESS of 500 is left out.
## Writes the_best_guard_fits_of_the_16_by_marginal_LOO.txt, one line a model, its settings as the runner's variables:
##   best_overall <settings>   the best fit of all (the covariate grid is refitted on it)
##   best_pooled <settings>    every pooled fit within 1.96 SE of the best pooled fit (the kappa sensitivity is run on each)
repo_dir <- getwd()
source(file.path(repo_dir, "R_locked_APMS_middle_bands.R"))
source(file.path(repo_dir, "R_min_ESS_over_the_clinical_bands_and_the_prevalences.R"))
setwd(file.path(repo_dir, "real_APMS_CLC_MVOP_fits"))
files <- list.files(pattern = "^CLC_MVOP_set3_clin_modern_free_corr_lbl1LB_real_APMS_N7403_iter1000_chains[0-9]+_.*_marginal_loo[.]rds$")
files <- files[!grepl("rho0|ADOSSe4and10|_prev_(core|IQ_qual|none)|_acc_(core|IQ_qual|none)|kappa100|K100", files)]
files <- files[order(!grepl("mainlib", files))]   ## (the main-library fit first, where a setting was fitted twice)
fn_settings <- function(f) {
  pool <- as.integer(grepl("popmed4", f))
  population_Se <- as.integer(grepl("PopSe", f))
  multiplier <- if (grepl("SDx2", f)) 2L else 1L
  prior_A <- if (grepl("PrA_2_10", f)) " APMS_PRIOR_A_95=2:10" else ""
  return(sprintf("APMS_POOL_CUTPOINTS=%d APMS_POPULATION_RATE_PRIORS=%d APMS_SE_SP_PRIOR_SD_MULTIPLIER=%d%s", pool, population_Se, multiplier, prior_A))
}
loos <- list()
settings_done <- c()
for (f in files) {
  if (fn_settings(f) %in% settings_done) next
  fit_rds <- sub("_marginal_loo[.]rds$", ".rds", f)
  if (!file.exists(fit_rds)) {
    stop("Missing saved fit .rds with native 3-ESS summaries for ", f)
  }
  gq_f <- as.data.frame(readRDS(fit_rds)$summary_generated_quantities, check.names = FALSE)
  min_ess_val <- fn_min_ESS_over_the_clinical_bands_and_the_prevalences(gq_f)
  if (min_ess_val < 500) { cat("left out (min ESS under 500):", f, "\n"); next }
  m <- readRDS(f)
  loos[[f]] <- if (inherits(m, "loo")) m else m$loo
  settings_done <- c(settings_done, fn_settings(f))
}
cat(length(loos), "guard fits ranked\n")
cmp <- loo::loo_compare(loos)
print(cmp[, c("elpd_diff", "se_diff")])
pooled <- names(loos)[grepl("popmed4", names(loos))]
cmp_pooled <- loo::loo_compare(loos[pooled])
best_pooled <- rownames(cmp_pooled)[c(TRUE, abs(cmp_pooled[-1, "elpd_diff"]) <= 1.96 * cmp_pooled[-1, "se_diff"])]
out <- c(paste("best_overall", fn_settings(rownames(cmp)[1])), paste("best_pooled", sapply(best_pooled, fn_settings)))
writeLines(out, file.path(repo_dir, "the_best_guard_fits_of_the_16_by_marginal_LOO.txt"))
cat(out, sep = "\n")
