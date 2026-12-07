#### -------------------------------------------------------------------------------------
#### R_min_ESS_over_the_clinical_bands_and_the_prevalences.R
####
#### The ONLY min ESS that decides whether a CLC fit (real or simulated) may be used: the smallest n_eff over
####   (1) the marginal Se and Sp of the whole population, Se_overall_ord[<overall row>, t, k] and Sp_overall_ord[...], at each
####       test's locked middle clinical band (R_locked_APMS_middle_bands.R: ADOS-4 5-12, SCID-II 3-7, AQ-20 4-15, BPD screen
####       3-7, k = score >= k), and
####   (2) the 5 prevalences: prev_A_overall, prev_B_overall, pi_11_overall, Pr_A_given_B_overall, Pr_B_given_A_overall.
#### No other parameter is looked at. A real (actual-data) fit under the minimum is never used: no DGM from it. A sim fit under 100
#### is never used: never in a readout. The minimum for a real fit is 500 for the paper's fits; for the deviation experiment (a real
#### fit of each deviation only to make its own DGM, not a paper fit) it is 250.
#### -------------------------------------------------------------------------------------

min_ESS_needed_to_use_a_real_fit <- 250
min_ESS_needed_to_use_a_real_fit_of_the_paper <- 500
min_ESS_needed_to_use_a_sim_fit <- 100

fn_min_ESS_over_the_clinical_bands_and_the_prevalences <- function(summary_of_the_fit) {

        bands <- fn_get_locked_APMS_middle_bands()$by_index
        parameter <- as.character(summary_of_the_fit$parameter)
        parts <- regmatches(parameter, regexec("^S[ep]_overall_ord\\[([0-9]+),([0-9]+),([0-9]+)\\]$", parameter))
        row_of_each <- sapply(parts, function(p) if (length(p) == 4) as.integer(p[2]) else NA_integer_)
        slot_of_each <- sapply(parts, function(p) if (length(p) == 4) as.integer(p[3]) else NA_integer_)
        overall_row <- max(row_of_each, na.rm = TRUE)
        n_ord_slots <- max(slot_of_each, na.rm = TRUE)
        if (identical(n_ord_slots, 4L)) {
                bands_use <- bands[1:4]
                expected_n_ord <- 60L
                bin_keep <- rep(FALSE, length(parameter))
        } else if (identical(n_ord_slots, 2L)) {
                ## (2-ordinal-slot fits: GSdep / GSCI / BRdep where ADOS-4 & SCID-II are binary, so ordinal slots 1:2 are AQ-20 & BPD screen)
                bands_use <- bands[3:4]
                expected_n_ord <- 34L
                bin_keep <- grepl(paste0("^S[ep]_overall_bin\\[", overall_row, ",[12]\\]$"), parameter) & is.finite(summary_of_the_fit$n_eff)
        } else {
                stop("the fit's summary has ", n_ord_slots, " ordinal test slots (expected 4 or 2)")
        }
        in_the_band <- sapply(parts, function(p) (length(p) == 4) && (as.integer(p[2]) == overall_row) && (as.integer(p[4]) %in% bands_use[[as.integer(p[3])]]))
        prevalences <- parameter %in% c("prev_A_overall", "prev_B_overall", "pi_11_overall", "Pr_A_given_B_overall", "Pr_B_given_A_overall")
        if ((sum(in_the_band) != expected_n_ord) || (sum(prevalences) != 5)) stop("the fit's summary does not hold the ", expected_n_ord, " Se / Sp of the clinical bands and the 5 prevalences")
        return(min(summary_of_the_fit$n_eff[in_the_band | prevalences | bin_keep]))

}
