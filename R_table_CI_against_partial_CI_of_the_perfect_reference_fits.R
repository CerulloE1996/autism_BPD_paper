## Conditional independence (CI) against partial conditional independence (dep) of the perfect-reference fits with every covariate,
## at each definition of autism: the marginal LOO of each, and the elpd difference with its SE from the pointwise values of the same
## people. Written to table_CI_against_partial_CI_of_the_perfect_reference_fits.csv; a definition is left out until both LOOs are saved.
repo_dir <- getwd()
folder_of_the_fits <- file.path(repo_dir, "real_APMS_CLC_MVOP_fits")
all_files <- list.files(folder_of_the_fits)
rows <- NULL
for (definition in c("GS7", "GS10")) {
        loos <- list()
        for (model in c("CI", "dep")) {
                files <- grep(paste0("_iter2500_.*LKJ_6_6_6_6_.*_lb_", definition, "_", model, "_.*_marginal_loo[.]rds$"), all_files, value = TRUE)
                if (length(files) == 0) next
                newest <- files[which.max(file.mtime(file.path(folder_of_the_fits, files)))]
                loos[[model]] <- readRDS(file.path(folder_of_the_fits, newest))$loo
        }
        if (length(loos) < 2) next
        pointwise_difference <- loos$CI$pointwise[, "elpd_loo"] - loos$dep$pointwise[, "elpd_loo"]
        rows <- rbind(rows, data.frame(definition = definition,
                                       people = length(pointwise_difference),
                                       elpd_CI = round(loos$CI$estimates["elpd_loo", "Estimate"], 1),
                                       elpd_partial_CI = round(loos$dep$estimates["elpd_loo", "Estimate"], 1),
                                       CI_minus_partial_CI = round(sum(pointwise_difference), 1),
                                       SE_of_the_difference = round(sqrt(length(pointwise_difference)) * sd(pointwise_difference), 1),
                                       k_over_0.7_CI = sum(loos$CI$diagnostics$pareto_k > 0.7),
                                       k_over_0.7_partial_CI = sum(loos$dep$diagnostics$pareto_k > 0.7)))
}
options(width = 250)
print(rows, row.names = FALSE)
if (!is.null(rows)) write.csv(rows, file.path(dirname(folder_of_the_fits), "table_CI_against_partial_CI_of_the_perfect_reference_fits.csv"), row.names = FALSE)
