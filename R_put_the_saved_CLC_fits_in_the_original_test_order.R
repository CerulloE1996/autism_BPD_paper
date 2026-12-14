## every saved CLC-MVOP fit with beta_vec in the original test order (fn_put_a_CLC_fit_in_the_original_test_order(), which the
## runner also applies to each new fit before saving it); each file is rewritten in place, a fit already marked is left as it is
source("/home/enzocerullo/Documents/Work/PhD_work/Autism_BPD_paper/R_fn_put_a_CLC_fit_in_the_original_test_order.R")
setwd("/home/enzocerullo/Documents/Work/PhD_work/Autism_BPD_paper/real_APMS_CLC_MVOP_fits")
files_of_the_fits <- list.files(pattern = "^CLC_MVOP_.*\\.rds$")
files_of_the_fits <- files_of_the_fits[!grepl(pattern = "_loo\\.rds$|_draws\\.rds$|_log_lik_draws\\.rds$|without_nested", x = files_of_the_fits)]
for (file_of_the_fit in files_of_the_fits) {
  fit <- readRDS(file = file_of_the_fit)
  if (is.null(fit$summary_main) || is.null(fit$summary_transformed)) next
  if (isTRUE(fit$beta_vec_in_the_original_test_order)) next
  fit <- fn_put_a_CLC_fit_in_the_original_test_order(fit = fit, test_perm_of_the_fit = fit$test_perm)
  saveRDS(object = fit, file = file_of_the_fit)
  cat(sprintf("%-60s test order %s\n", substr(sub("CLC_MVOP_", "", file_of_the_fit), 1, 60), paste(fit$test_perm, collapse = " ")))
}
