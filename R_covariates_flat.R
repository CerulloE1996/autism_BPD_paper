## -| --------- COVARIATES: one table, every number visible  ----------------------------------------
##
## Two blocks and nothing else.
##
##   BLOCK 1  covariate_prior_sd - the priors. One row per construct, one column per test-and-slice.
##                                Read it left to right; there is nothing behind it.
##   BLOCK 2  the build         - how each construct is made from the archive. One `if` per
##                                construct, because that part genuinely differs and cannot be
##                                tabled. Every archive variable name and level map is here.
##
## No closures, no spec() helper, no add_factor(). To change the sex prior on the ADOS
## present slice, change one cell in BLOCK 1.
##
## PRIOR SDs ARE A SUBSTANTIVE CHOICE. A tight zero-centred prior asserts the effect is SMALL; it
## does not assert a direction. To assert a direction, set a non-zero mean - there is a mean table
## below the SD table for that, all zeros by default.
##
## WHY THE SDs MATTER MORE THAN THEY LOOK. Se_ord / Sp_ord are population-standardised, so every
## active covariate adds sum_k x_k beta_k to the latent predictor and accuracy is averaged over that
## spread. With ~10 active dummies, an SD of 0.5 gives a shift with SD about 1.6, which drags a
## nominal Sp of 0.9975 down to roughly 0.93. An SD of 0.125 gives a shift of about 0.4 and leaves
## it at 0.995. Wide covariate priors destroy a tight accuracy prior without touching the alpha
## vectors, and the only symptom is a population Se/Sp far from the stated belief.
##
## ============================ BLOCK 1: THE PRIORS ============================
##
## Columns: ADOS_abs ADOS_pres SCID_abs SCID_pres AQ_abs AQ_pres BPDscr_abs BPDscr_pres
##          prev_A prev_B
##
## 0 in a accuracy column = that covariate does NOT load on that test/slice (column stays zero
## in X, and covariate_active is set to 0 so it is excluded from the likelihood and the reports).
## NA in a prevalence column = not on that prevalence equation.
##
## For a categorical construct the SD applies to EACH contrast, and the construct's missing
## indicator inherits the row but capped at 0.25 on accuracy, 0.25 on prevalence.
##
covariate_prior_sd <- rbind(
  ##                    ADOS_abs ADOS_pres SCID_abs SCID_pres AQ_abs AQ_pres BPDscr_abs BPDscr_pres prev_A prev_B
  sex              = c(   0.125,    0.250,   0.250,    0.250,  0.250,  0.250,     0.125,      0.125,  0.500, 0.500),
  age_decades      = c(   0.125,    0.250,   0.125,    0.125,  0.125,  0.125,     0.125,      0.125,  0.125, 0.250),
  ethnicity        = c(   0.250,    0.250,   0.250,    0.125,  0.125,  0.125,     0.125,      0.125,  0.250, 0.250),
  marital          = c(   0.125,    0.125,   0.125,    0.125,  0.125,  0.125,     0.125,      0.125,  0.250, 0.250),
  qualification    = c(   0.125,    0.125,   0.125,    0.125,  0.125,  0.125,     0.125,      0.125,  0.250, 0.250),
  income_quintile  = c(   0.125,    0.125,   0.125,    0.125,  0.125,  0.125,     0.125,      0.125,  0.250, 0.250),
  economic_activity= c(   0.125,    0.125,   0.250,    0.125,  0.125,  0.125,     0.125,      0.125,  0.250, 0.250),
  any_benefit      = c(   0.125,    0.125,   0.125,    0.125,  0.125,  0.125,     0.125,      0.125,  0.250, 0.250),
  tenure           = c(   0.125,    0.125,   0.125,    0.125,  0.125,  0.125,     0.125,      0.125,  0.250, 0.250),
  deprivation      = c(   0.125,    0.125,   0.125,    0.125,  0.125,  0.125,     0.125,      0.125,  0.250, 0.250),
  verbal_iq        = c(   0.125,    0.250,   0.125,    0.125,  0.125,  0.125,     0.125,      0.125,  0.250, 0.125))
colnames(covariate_prior_sd) <- c("ADOS_abs","ADOS_pres","SCID_abs","SCID_pres",
                                  "AQ_abs","AQ_pres","BPDscr_abs","BPDscr_pres","prev_A","prev_B")
##
## Prior MEANS, same shape. All zero = no direction asserted anywhere. Set a cell non-zero only if
## it encodes a directional belief, and say so in the paper.
covariate_prior_mean <- covariate_prior_sd * 0
##
## The six-construct configuration is the same table with rows dropped:
##   covariate_prior_sd <- covariate_prior_sd[c("sex","age_decades","ethnicity","verbal_iq",
##                                              "economic_activity","tenure"), ]
##
## ---- level maps. Only for the codings that CANNOT be inferred safely, because a wrong guess
## gives a silently wrong column rather than an error. Both builders print the frequency table.
ETHNICITY_WHITE_LEVELS      <- c(1L, 2L)     ## ETHNIC5: White British, White other
TENURE_SOCIAL_RENTED_LEVEL  <- 2L            ## newten == 2
##
## ============================ BLOCK 2: THE BUILD ============================
##
## For each construct: pull the archive variable, say what "missing" means, and return either a
## single numeric column or a set of contrast dummies. Nothing here is hidden.
##
fn_build_one_covariate <- function(construct_name, raw) {

      fn_get <- function(nm) {
            j <- which(tolower(names(raw)) == tolower(nm))
            if (length(j) != 1L) stop("archive variable not found or ambiguous: ", nm)
            as.numeric(raw[[j]])
      }
      fn_contrasts <- function(x, levels_kept, reference_level, prefix) {
            is_missing <- !(x %in% levels_kept)
            columns <- lapply(setdiff(levels_kept, reference_level), function(lv) as.numeric(x == lv))
            names(columns) <- sprintf("%s_%s_vs_%s", prefix, setdiff(levels_kept, reference_level), reference_level)
            list(columns = columns, is_missing = is_missing)
      }

      if (construct_name == "sex") {
            x <- fn_get("ResSex")
            return(list(columns = list(sex_female = as.numeric(x == 2L)), is_missing = !(x %in% c(1L, 2L))))
      }
      if (construct_name == "age_decades") {
            x <- fn_get("ResAge")
            return(list(columns = list(age_decades_centred = (x - 45) / 10),
                        is_missing = !is.finite(x) | x < 16))
      }
      if (construct_name == "verbal_iq") {
            x <- fn_get("iqvbest2")
            return(list(columns = list(verbal_iq_centred = ifelse(x < 0 | !is.finite(x), 0, (x - 100) / 15)),
                        is_missing = x < 0 | !is.finite(x)))
      }
      if (construct_name == "ethnicity") {
            x <- fn_get("ETHNIC5")
            cat("\n  ETHNIC5 frequencies (confirm ETHNICITY_WHITE_LEVELS):\n"); print(table(x, useNA = "ifany"))
            return(fn_contrasts(x, sort(unique(x[x > 0])), ETHNICITY_WHITE_LEVELS[1], "ethnicity"))
      }
      if (construct_name == "tenure") {
            x <- fn_get("newten")
            cat("\n  newten frequencies (confirm TENURE_SOCIAL_RENTED_LEVEL):\n"); print(table(x, useNA = "ifany"))
            return(fn_contrasts(x, sort(unique(x[x > 0])), 1L, "tenure"))
      }
      if (construct_name == "marital")           return(fn_contrasts(fn_get("ResMarDF"), 1:6, 1L, "marital"))
      if (construct_name == "qualification")     return(fn_contrasts(fn_get("EDQUAL5"),  1:6, 1L, "qualification"))
      if (construct_name == "income_quintile")   return(fn_contrasts(fn_get("eqvinc5"),  1:5, 3L, "income"))
      if (construct_name == "deprivation")       return(fn_contrasts(fn_get("qimd"),     1:5, 3L, "deprivation"))
      if (construct_name == "economic_activity") return(fn_contrasts(fn_get("DVILO3a"),  1:3, 1L, "activity"))
      if (construct_name == "any_benefit") {
            fields <- c("Benefits", paste0("Benefit", 2:9), paste0("CareBen", 1:4), paste0("IncBen", 1:6))
            m <- sapply(fields, fn_get)
            positive <- rowSums(m == 1, na.rm = TRUE) > 0
            answered <- rowSums(matrix(m %in% c(0, 1), nrow = nrow(m))) == ncol(m)
            return(list(columns = list(any_reported_benefit = as.numeric(positive)),
                        is_missing = !positive & !answered))
      }
      stop("no build rule for construct: ", construct_name)

}
##
## ============================ ASSEMBLY ============================
##
## Expands the table to actual columns, adds a missing indicator per construct where needed, and
## builds X, X_prevalence and the 3-D prior arrays. The only thing it decides on its own is that a
## construct with any missing values gets one indicator, priors capped at 0.25.
##
fn_build_covariate_design <- function(raw, covariate_prior_sd, covariate_prior_mean,
                                      stratum_indicator = NULL, stratum_prior_sd = 0.5,
                                      n_tests = 4L, verbose = TRUE) {

      accuracy_columns <- 1:8                      ## the eight test-and-slice columns
      column_label <- character(0); column_value <- list()
      column_sd_absent <- column_sd_present <- matrix(0, 0, n_tests)
      column_mean_absent <- column_mean_present <- matrix(0, 0, n_tests)
      column_prevalence_sd <- column_prevalence_mean <- matrix(NA_real_, 0, 2)

      for (construct_name in rownames(covariate_prior_sd)) {
            built <- fn_build_one_covariate(construct_name, raw)
            sd_row   <- covariate_prior_sd[construct_name, ]
            mean_row <- covariate_prior_mean[construct_name, ]
            pieces <- built$columns
            if (any(built$is_missing))
                  pieces[[paste0(construct_name, "_missing")]] <- as.numeric(built$is_missing)
            for (piece_name in names(pieces)) {
                  value <- pieces[[piece_name]]
                  value[built$is_missing & piece_name != paste0(construct_name, "_missing")] <- 0
                  is_indicator <- piece_name == paste0(construct_name, "_missing")
                  cap <- if (is_indicator) 0.25 else Inf
                  ## ---- CONSTANT-COLUMN GUARD. A wrong level map gives an all-zero column, which
                  ## fits silently and returns its prior. That is how a "social rented" indicator
                  ## built from a two-category variable reaches a results table.
                  ## A missing INDICATOR is zero on every non-missing row by construction, so the
                  ## guard must look at all rows for it and at non-missing rows for everything else.
                  observed <- if (is_indicator) value else value[!built$is_missing]
                  if (!length(observed)) stop("covariate '", piece_name, "' is missing for everyone.")
                  if (max(observed) - min(observed) < 1e-12)
                        stop("covariate '", piece_name, "' is CONSTANT at ", signif(observed[1], 4),
                             " across all ", length(observed), " respondents with a value. A constant ",
                             "column contributes nothing and returns its prior unchanged - almost always ",
                             "a wrong level map. Check the frequency table printed above.")
                  column_label <- c(column_label, piece_name)
                  column_value[[piece_name]] <- value
                  column_sd_absent   <- rbind(column_sd_absent,   pmin(sd_row[c(1,3,5,7)], cap))
                  column_sd_present  <- rbind(column_sd_present,  pmin(sd_row[c(2,4,6,8)], cap))
                  column_mean_absent <- rbind(column_mean_absent, if (is_indicator) rep(0, n_tests) else mean_row[c(1,3,5,7)])
                  column_mean_present<- rbind(column_mean_present,if (is_indicator) rep(0, n_tests) else mean_row[c(2,4,6,8)])
                  column_prevalence_sd   <- rbind(column_prevalence_sd,   pmin(sd_row[9:10], cap))
                  column_prevalence_mean <- rbind(column_prevalence_mean, if (is_indicator) c(0, 0) else mean_row[9:10])
            }
      }
      n_covariate_columns <- length(column_label)
      ##
      ## ---- stratum dummies last, so the covariate indices above stay stable
      if (!is.null(stratum_indicator)) {
            for (group_index in seq_len(ncol(stratum_indicator))) {
                  piece_name <- colnames(stratum_indicator)[group_index]
                  column_label <- c(column_label, piece_name)
                  column_value[[piece_name]] <- stratum_indicator[, group_index]
                  column_sd_absent   <- rbind(column_sd_absent,   c(0, 0, stratum_prior_sd, stratum_prior_sd))
                  column_sd_present  <- rbind(column_sd_present,  c(0, 0, stratum_prior_sd, stratum_prior_sd))
                  column_mean_absent <- rbind(column_mean_absent, rep(0, n_tests))
                  column_mean_present<- rbind(column_mean_present,rep(0, n_tests))
                  column_prevalence_sd   <- rbind(column_prevalence_sd,   c(NA_real_, NA_real_))
                  column_prevalence_mean <- rbind(column_prevalence_mean, c(NA_real_, NA_real_))
            }
      }
      ##
      N <- length(column_value[[1]]); n_covariates_max <- length(column_label)
      X <- array(0.0, dim = c(n_tests, N, n_covariates_max))
      prior_beta_cov_sd   <- array(1.0, dim = c(2L, n_covariates_max, n_tests))   ## 1.0 keeps unused entries proper
      prior_beta_cov_mean <- array(0.0, dim = c(2L, n_covariates_max, n_tests))
      covariate_active    <- array(0L,  dim = c(2L, n_covariates_max, n_tests))
      for (k in seq_len(n_covariates_max)) for (t in seq_len(n_tests)) {
            sd_absent <- column_sd_absent[k, t]; sd_present <- column_sd_present[k, t]
            if (sd_absent <= 0 && sd_present <= 0) next
            X[t, , k] <- column_value[[k]]
            if (sd_absent  > 0) { covariate_active[1, k, t] <- 1L
                                  prior_beta_cov_sd[1, k, t] <- sd_absent
                                  prior_beta_cov_mean[1, k, t] <- column_mean_absent[k, t] }
            if (sd_present > 0) { covariate_active[2, k, t] <- 1L
                                  prior_beta_cov_sd[2, k, t] <- sd_present
                                  prior_beta_cov_mean[2, k, t] <- column_mean_present[k, t] }
      }
      n_covs_per_outcome <- unlist(sapply(seq_len(n_tests), function(t) {
                   loading <- which(covariate_active[1, , t] == 1L | covariate_active[2, , t] == 1L)
                   if (length(loading)) max(loading) else 0L
             }))
      ##
      prevalence_rows <- which(!is.na(column_prevalence_sd[, 1]) & column_prevalence_sd[, 1] > 0)
      X_prevalence <- if (length(prevalence_rows))
            do.call(cbind, column_value[prevalence_rows]) else matrix(0.0, N, 0L)
      ##
      if (verbose) {
            cat(sprintf("\n---- covariate design: %d columns (%d covariate, %d stratum), %d on prevalence ----\n",
                        n_covariates_max, n_covariate_columns, n_covariates_max - n_covariate_columns,
                        length(prevalence_rows)))
            cat(sprintf("  n_covs_per_outcome = %s\n", paste(n_covs_per_outcome, collapse = ", ")))
            cat(sprintf("  largest active accuracy SD: %.3f\n",
                        max(prior_beta_cov_sd[covariate_active == 1L])))
      }
      list(X = X, X_prevalence = X_prevalence,
           prior_beta_cov_sd = prior_beta_cov_sd, prior_beta_cov_mean = prior_beta_cov_mean,
           covariate_active = covariate_active, n_covs_per_outcome = n_covs_per_outcome,
           n_covariates_max = n_covariates_max,
           covariate_labels = column_label,
           prevalence_covariate_labels = column_label[prevalence_rows],
           prior_beta_prevalence_A_sd   = column_prevalence_sd[prevalence_rows, 1],
           prior_beta_prevalence_B_sd   = column_prevalence_sd[prevalence_rows, 2],
           prior_beta_prevalence_A_mean = column_prevalence_mean[prevalence_rows, 1],
           prior_beta_prevalence_B_mean = column_prevalence_mean[prevalence_rows, 2])

}
##
## ============================ USE ============================
##
## stratum_dummies <- sapply(2:n_pops, function(g) as.numeric(pop == g))
## colnames(stratum_dummies) <- sprintf("stratum_%d_vs_1", 2:n_pops)
##
## design <- fn_build_covariate_design(raw, covariate_prior_sd, covariate_prior_mean,
##                                    stratum_indicator = stratum_dummies)
##
## then in stan_data_base:  X = design$X, X_prevalence = design$X_prevalence,
##   n_covariates_max = design$n_covariates_max, n_covs_per_outcome = design$n_covs_per_outcome,
##   prior_beta_cov_sd = design$prior_beta_cov_sd, prior_beta_cov_mean = design$prior_beta_cov_mean,
##   covariate_active = design$covariate_active, covariate_labels = design$covariate_labels,
##   prevalence_covariate_labels = design$prevalence_covariate_labels,
##   prior_beta_prevalence_A_sd = design$prior_beta_prevalence_A_sd,  (and B_sd, A_mean, B_mean)
##   covariate_effects_by_own_status = 1L
