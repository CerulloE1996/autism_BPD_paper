## every stated marginal Se / Sp prior (the runner's priors_modern / priors_old2007 tables) against its posterior in the newest
## modern fit (fit 9, literature priors) and the old pre-2007 fit (fit 11), flagged when the posterior median is outside the stated
## interval (CONFLICT) or the posterior 95% interval is inside the stated interval's outer fifth (EDGE)
repo_dir <- getwd()
tests <- c("ADOS-4", "SCID-II", "AQ-20", "BPD screen")
stated <- data.frame(test = rep(1:4, each = 4), score = c(7, 10, 7, 10, 3, 5, 3, 5, 5, 10, 5, 10, 4, 7, 4, 7), acc = rep(c("Se", "Se", "Sp", "Sp"), 4),
                     modern_lo = c(20, 10, 85, 92.5, 80, 50, 85, 97.5, 70, 25, 15, 65, 65, 25, 75, 95),
                     modern_hi = c(70, 55, 99.5, 99.75, 99, 92.5, 99, 99.9, 97.5, 75, 60, 97.5, 97.5, 75, 97.5, 99.75))
stated$old_lo <- stated$modern_lo; stated$old_hi <- stated$modern_hi
stated$old_lo[1:4] <- c(60, 40, 80, 87.5); stated$old_hi[1:4] <- c(97.5, 90, 99, 99.5)
stated$old_lo[9:12] <- c(80, 35, 10, 60); stated$old_hi[9:12] <- c(99, 85, 50, 95)
newest <- function(p, drop) {
        f <- list.files(file.path(repo_dir, "real_APMS_CLC_MVOP_fits"), pattern = p, full.names = TRUE)
        f <- grep(drop, f, value = TRUE, invert = TRUE)
        f[order(file.mtime(f), decreasing = TRUE)][1]
}
fit_m <- readRDS(newest("set1_weak_tightened_modern_SW06.*iter250_chains32_no_pooling.*PrAgivenB.*rds$", "prior_only"))
fit_o <- readRDS(newest("set2_weak_tightened_old2007_SW06.*iter1000_chains32_no_pooling.*rds$", "prior_only|PrAgivenB"))
gm <- fit_m$summary_generated_quantities
go <- fit_o$summary_generated_quantities
pop_m <- as.integer(fit_m$stan_data$n_pops) + 1L
pop_o <- as.integer(fit_o$stan_data$n_pops) + 1L
post <- function(g, pop_idx, acc, t, k) {
        r <- g[g$parameter == sprintf("%s_overall_ord[%d,%d,%d]", acc, pop_idx, t, k), ]
        100 * c(r[["2.5%"]], r[["50%"]], r[["97.5%"]], r[["Rhat"]])
}
flag <- function(lo, hi, p) {
        if (p[2] < lo || p[2] > hi) "CONFLICT" else if (p[1] > hi - (hi - lo) / 5 || p[3] < lo + (hi - lo) / 5) "EDGE" else ""
}
out <- NULL
for (i in seq_len(nrow(stated))) {
        s <- stated[i, ]
        pm <- post(gm, pop_m, s$acc, s$test, s$score)
        po <- post(go, pop_o, s$acc, s$test, s$score)
        out <- rbind(out, data.frame(quantity = sprintf("%s %s >= %d", tests[s$test], s$acc, s$score),
                                     modern_stated = sprintf("[%g, %g]", s$modern_lo, s$modern_hi),
                                     modern_posterior = sprintf("%.1f [%.1f, %.1f]", pm[2], pm[1], pm[3]), modern_flag = flag(s$modern_lo, s$modern_hi, pm),
                                     old_stated = sprintf("[%g, %g]", s$old_lo, s$old_hi),
                                     old_posterior = sprintf("%.1f [%.1f, %.1f]", po[2], po[1], po[3]), old_flag = flag(s$old_lo, s$old_hi, po)))
}
options(width = 220)
print(out, row.names = FALSE)
write.csv(out, "real_APMS_CLC_MVOP_fits/every_stated_Se_Sp_prior_against_its_posterior_26_Nov.csv", row.names = FALSE)
