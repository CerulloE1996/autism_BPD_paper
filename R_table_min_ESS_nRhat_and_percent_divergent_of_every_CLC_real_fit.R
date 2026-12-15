## -----| Min ESS, nested R-hat (nRhat) and % divergent of every CLC real fit. The min ESS and the nRhat are over the marginal Se and Sp of
##        the whole population at each test's locked clinical band and the 5 prevalences, and over no other parameter
##        (fn_min_ESS_over_the_clinical_bands_and_the_prevalences); % divergent = divergent transitions / (chains x sampling iterations).
d <- getwd()
source(file.path(d, "R_locked_APMS_middle_bands.R"))
source(file.path(d, "R_min_ESS_over_the_clinical_bands_and_the_prevalences.R"))

files <- list.files(file.path(d, "real_APMS_CLC_MVOP_fits"), pattern = "^CLC_MVOP_set.*_real_APMS_N7403_iter[0-9]+_.*(lb_|ladder_|L1_).*[.]rds$", full.names = TRUE)
files <- files[!grepl("_draws|_loo|_trace|_log_lik|_iter[0-9]{1,2}_|prior_only|_marginal_LOO_run_", basename(files))]
rows <- list()
for (f in files) {
      x <- try(readRDS(f), silent = TRUE)
      if (inherits(x, "try-error") || !is.list(x) || is.null(x$summary_generated_quantities)) { print(paste0("not read: ", basename(f))); next }
      s <- as.data.frame(x$summary_generated_quantities, check.names = FALSE)
      min_ESS <- try(fn_min_ESS_over_the_clinical_bands_and_the_prevalences(s), silent = TRUE)
      ## (the largest nRhat of exactly the same parameters: the same function on minus the nRhat)
      s_nRhat <- s
      s_nRhat$n_eff <- if ("n_Rhat" %in% names(s)) -s$n_Rhat else NA_real_
      max_nRhat <- try(-fn_min_ESS_over_the_clinical_bands_and_the_prevalences(s_nRhat), silent = TRUE)
      n_iter <- as.integer(sub("^.*_N7403_iter([0-9]+)_.*$", "\\1", basename(f)))
      n_chains <- if (grepl("_chains[0-9]+_", basename(f))) as.integer(sub("^.*_chains([0-9]+)_.*$", "\\1", basename(f))) else 16L
      n_divs <- if (is.null(x$divergences[["n_divs"]])) sum(x$divergences$n_div) else as.numeric(x$divergences[["n_divs"]])
      rows[[length(rows) + 1]] <- data.frame(fit = sub("_(SDx1|PrA|prior_on|sigma_logit|sigmaA_[0-9.]+_).*$", "", regmatches(basename(f), regexpr("(lb_|ladder_|L1_).*$", basename(f)))),
                                             chains = n_chains, iter = n_iter,
                                             min_ESS = if (inherits(min_ESS, "try-error")) NA else round(min_ESS),
                                             max_nRhat = if (inherits(max_nRhat, "try-error")) NA else round(max_nRhat, 4),
                                             percent_divergent = round(100 * n_divs / (n_chains * n_iter), 2),
                                             saved = format(file.mtime(f), "%d %b %H:%M"), file = basename(f), stringsAsFactors = FALSE)
}
table_of_the_fits <- do.call(rbind, rows)
table_of_the_fits <- table_of_the_fits[order(table_of_the_fits$fit, -table_of_the_fits$min_ESS), ]
write.csv(table_of_the_fits, file.path(d, "min_ESS_nRhat_and_percent_divergent_of_every_CLC_real_fit.csv"), row.names = FALSE)
options(width = 200)
print(table_of_the_fits[, c("fit", "chains", "iter", "min_ESS", "max_nRhat", "percent_divergent", "saved")], row.names = FALSE, max = 5000)
