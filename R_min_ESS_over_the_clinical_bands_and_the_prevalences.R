#### -------------------------------------------------------------------------------------
#### R_min_ESS_over_the_clinical_bands_and_the_prevalences.R
####
#### The minimum of NicoStan's bulk, tail and centred-square ESS (n_eff, n_eff_tail, n_eff_sd) over
####   (1) the marginal Se and Sp of the whole population, Se_overall_ord[<overall row>, t, k] and Sp_overall_ord[...], at each
####       test's locked middle clinical band (R_locked_APMS_middle_bands.R: ADOS-4 5-12, SCID-II 3-7, AQ-20 4-15, BPD screen
####       3-7, k = score >= k), and
####   (2) the 5 prevalences: prev_A_overall, prev_B_overall, pi_11_overall, Pr_A_given_B_overall, Pr_B_given_A_overall.
#### Include binary reference Se and Sp when estimated, never when fixed at one.
#### The real-data minimum is 500 for the paper and 250 for the separate deviation experiment.
#### The simulation runner applies its own sample-size-specific minimum.
#### -------------------------------------------------------------------------------------

min_ESS_needed_to_use_a_real_fit <- 250
min_ESS_needed_to_use_a_real_fit_of_the_paper <- 500
min_ESS_needed_to_use_a_sim_fit <- 100

fn_min_ESS_over_the_clinical_bands_and_the_prevalences <- function(summary_of_the_fit,
                                                                   return_clinical_rows,
                                                                   is_perfect_ref) {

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
                bin_keep <- grepl(paste0("^S[ep]_overall_bin\\[", overall_row, ",[12]\\]$"), parameter)
                if (!missing(is_perfect_ref)) {
                        if (all(is_perfect_ref[1:2] == 1L)) {
                                bin_keep[] <- FALSE
                        } else if (sum(bin_keep) != 4L) {
                                stop("Missing binary reference Se or Sp in the fitted model.")
                        }
                } else if (!sum(bin_keep) %in% c(0L, 4L)) {
                        stop("Incomplete binary reference Se and Sp in the saved summary.")
                }
        } else {
                stop("the fit's summary has ", n_ord_slots, " ordinal test slots (expected 4 or 2)")
        }
        in_the_band <- sapply(parts, function(p) (length(p) == 4) && (as.integer(p[2]) == overall_row) && (as.integer(p[4]) %in% bands_use[[as.integer(p[3])]]))
        prevalences <- parameter %in% c("prev_A_overall", "prev_B_overall", "pi_11_overall", "Pr_A_given_B_overall", "Pr_B_given_A_overall")
        ##
        ## ---- The clinical rows in the NicoStan summary -----------------------------------------------------------------------------
        ##
        keep <- in_the_band | prevalences | bin_keep
        if (sum(in_the_band) != expected_n_ord || sum(prevalences) != 5L || anyDuplicated(parameter[keep])) {
                stop("Expected ", expected_n_ord, " distinct clinical Se and Sp and the five prevalences.")
        }
        three_ESS_columns <- c("n_eff", "n_eff_tail", "n_eff_sd")
        if (!all(three_ESS_columns %in% names(summary_of_the_fit))) {
                stop("The summary must contain n_eff, n_eff_tail and n_eff_sd.")
        }
        if (!missing(return_clinical_rows) && isTRUE(return_clinical_rows)) return(which(keep))
        ess <- as.matrix(summary_of_the_fit[keep, three_ESS_columns, drop = FALSE])
        if (any(!is.finite(ess))) return(NA_real_)
        return(min(ess))

}
