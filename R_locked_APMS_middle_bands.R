#### -------------------------------------------------------------------------------------
#### R_locked_APMS_middle_bands.R
####
#### Single locked definition of the middle-band ordinal thresholds for the four APMS
#### instruments, used for:
####   1. Real-data fit ESS checks (min_ESS >= 1000 on Se, Sp, and prevalences; never
####      outer tail thresholds or correlations),
####   2. Simulator Monte Carlo validation (>= 1000 simulated datasets vs fitted posterior),
####   3. Simulation study bias, RMSE, and 95% interval coverage summaries.
####
#### Threshold index k corresponds to score >= k (category index k + 1).
#### -------------------------------------------------------------------------------------

fn_get_locked_APMS_middle_bands <- function() {

        bands_by_code <- list( R_A = 5L:12L,
                               R_B = 3L:7L,
                               Y_A = 4L:15L,
                               Y_B = 3L:7L)

        bands_by_index <- list(bands_by_code$R_A, bands_by_code$R_B, bands_by_code$Y_A, bands_by_code$Y_B)

        return( list( by_code     = bands_by_code,
                      by_index    = bands_by_index,
                      test_codes  = c("R_A", "R_B", "Y_A", "Y_B"),
                      test_labels = c("ADOS-4", "SCID-II", "AQ-20", "BPD_screen")))

}
