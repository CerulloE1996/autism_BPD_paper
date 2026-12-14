## the population rates of ADOS-4 >= 7, SCID-II >= 5 and both, estimated from the model's OWN data under the same missing-at-random
## assumption the model makes: within each cell of (stratum x AQ-20 band x BPD-screen band) the assessed stand for the non-assessed,
## averaged with the phase-1 weight. A cell with nobody assessed borrows the rate of its stratum x AQ-20 band, then of its stratum.
setwd("/home/enzocerullo/Documents/Work/PhD_work/Autism_BPD_paper")
sd0 <- readRDS("real_apms_wider_PrBA/all4_P2_PrBA_1_to_35.rds")$stan_data_by_model[[1]]$stan_data
y <- sd0$y; w <- sd0$subject_weight; pop <- sd0$pop
ados7 <- ifelse(y[, 1] > 0, as.numeric(y[, 1] - 1 >= 7), NA)
scid5 <- ifelse(y[, 2] > 0, as.numeric(y[, 2] - 1 >= 5), NA)
both <- ifelse(!is.na(ados7) & !is.na(scid5), ados7 * scid5, NA)
aq <- y[, 3] - 1; bs <- y[, 4] - 1
aq_band <- cut(aq, c(-Inf, 4, 7, 9, 12, Inf)); bs_band <- cut(bs, c(-Inf, 1, 3, 5, Inf))
cell <- interaction(pop, aq_band, bs_band, drop = TRUE); cell2 <- interaction(pop, aq_band, drop = TRUE)
mar_rate <- function(x) {
        r1 <- tapply(x, cell, mean, na.rm = TRUE); r2 <- tapply(x, cell2, mean, na.rm = TRUE); r3 <- tapply(x, pop, mean, na.rm = TRUE)
        p <- r1[as.character(cell)]
        p[is.na(p)] <- r2[as.character(cell2)][is.na(p)]
        p[is.na(p)] <- r3[as.character(pop)][is.na(p)]
        ok <- !is.na(p) & !is.na(w)
        100 * sum(w[ok] * p[ok]) / sum(w[ok])
}
cat(sprintf("MAR (stratum x AQ-20 band x BPD-screen band), phase-1 weighted:\n  ADOS-4 >= 7: %.3f%%\n  SCID-II >= 5: %.3f%%\n  both: %.3f%%\n",
            mar_rate(ados7), mar_rate(scid5), mar_rate(both)))
cat("assessed: ADOS", sum(!is.na(ados7)), " SCID", sum(!is.na(scid5)), " both", sum(!is.na(both)), "\n")
