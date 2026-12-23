#### -------------------------------------------------------------------------------------
#### R_jackknife_MCSE_of_a_set.R
####
#### The Monte Carlo standard error (MCSE, in %) of the mean RMSE or of the mean absolute bias of a set of estimands, by the
#### jackknife over the simulated datasets: each dataset is left out in turn, with all of its estimands.
####
#### estimates_of_the_kept: one row per dataset and estimand, with the columns seed, estimand, median and truth.
#### rows_of_the_sets: a list of logical vectors, one per set (e.g. Se, Sp and prevalences). More than one set gives the MCSE of
####     the overall mean, i.e. of the mean over the sets.
#### measure: "RMSE" or "bias". The bias of a single estimand has no mean over estimands: its MCSE is SD(error) / sqrt(n).
#### -------------------------------------------------------------------------------------

fn_jackknife_MCSE_of_a_set <- function(estimates_of_the_kept,
                                       rows_of_the_sets,
                                       measure) {

        if (!measure %in% c("RMSE", "bias")) stop("measure must be RMSE or bias.")
        error_of_each_row <- 100 * (estimates_of_the_kept$median - estimates_of_the_kept$truth)
        estimand_of_each_row <- estimates_of_the_kept$estimand
        seed_of_each_row <- estimates_of_the_kept$seed
        ##
        ## ---- One estimand:
        ##
        n_estimands <- length(unique(estimand_of_each_row[Reduce(`|`, rows_of_the_sets)]))
        if ((measure == "bias") && (n_estimands == 1)) {
                errors <- error_of_each_row[Reduce(`|`, rows_of_the_sets)]
                return(sd(errors) / sqrt(length(errors)))
        }
        ##
        ## ---- Two or more estimands:
        ##
        fn_value_of_an_estimand <- function(errors) {
                if (measure == "bias") return(abs(mean(errors)))
                return(sqrt(mean(errors^2)))
        }
        seeds_kept <- unique(seed_of_each_row)
        n_seeds <- length(seeds_kept)
        value_without_the_seed <- numeric(n_seeds)
        for (s in 1:n_seeds) {
                value_of_each_set <- sapply(rows_of_the_sets, function(rows) {
                        keep <- rows & (seed_of_each_row != seeds_kept[s])
                        return(mean(tapply(error_of_each_row[keep], estimand_of_each_row[keep], fn_value_of_an_estimand)))
                })
                value_without_the_seed[s] <- mean(value_of_each_set)
        }
        return(sqrt((n_seeds - 1) / n_seeds * sum((value_without_the_seed - mean(value_without_the_seed))^2)))

}
