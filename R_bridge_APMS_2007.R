## -| ------------------ Bridge: APMS 2007 -> Stan data -> fit M3-M10 -> application table + DGM parameters  ----------------
##
## Reads apms07arch.dta, builds the four ordinal tests in the column order the Stan model requires,
## marks unadministered tests with -1 (the Stan model derives its own observation mask from the
## sign), fits the full model (ordinal references, accuracy estimated, positive dependence), and
## writes out a list in exactly the argument shape R_fn_simulate_4class_joint_LC_MVOP_data() takes.
##
## Also produces the APPLICATION results for the paper (posterior summaries of pi_11, Pr(BPD|autism),
## Pr(autism|BPD), each test's Se/Sp at every threshold, and the correlations).
##
## COLUMN ORDER (fixed throughout the project):
##     1  R_A   ADOS-4 total (comrsitot2)                         condition A = autism
##     2  R_B   BPD criteria count at phase 2 (St2BDSc)           condition B = BPD
##     3  Y_A   AQ-20 (DVTotal)
##     4  Y_B   phase-1 borderline screen, nine criteria reconstructed from PD73-PD87
##
## NO COLLAPSING ANYWHERE. Category = raw score + 1, for every instrument. Sparse or empty
## categories are retained: the induced-Dirichlet prior sits on the category probabilities, so
## an unobserved category can remain strongly prior-sensitive and the cutpoints stay ordered by
## construction. Collapsing would throw away thresholds, which is the opposite of the point of an
## ordinal DTA model - Se and Sp are wanted at EVERY threshold, i.e. the full ROC curve for the
## AQ-20, not a handful of points on it.
##
##     ADOS        0..24   -> 25 categories   (clinical threshold 10 = category 11)
##     BPD crit    0..9    -> 10 categories   (clinical threshold  5 = category  6)
##     AQ-20       0..20   -> 21 categories   (Brugha's threshold 10 = category 11)
##     BPD screen  0..9    -> 10 categories   (CRITERION count, see below - NOT the 0-15 item sum)
##
## Theoretical maxima are used rather than observed ones, so that category index == raw score + 1
## and every threshold is interpretable without a lookup table.
##
## MISSING-CODE HANDLING (APMS uses -1 / -8 / -9 for not applicable / don't know / refused):
##     DVTotal < 0                         -> Y_A missing (26 subjects)
##     all 15 PD items < 0                 -> Y_B missing (47 subjects: 26 skipped, 21 all non-responses)
##     some PD items < 0, others answered  -> count endorsed criteria only (1,143 partial responders;
##                                            non-responses treated as not endorsed)
##     ADOSDone != 1, or comrsitot2 < 0    -> R_A missing
##     SCIDDone != 1, or St2BDSc < 0       -> R_B missing
##
## WEIGHTS: partial verification is handled through the observed-data likelihood under a conditional
## ignorability assumption. This does not itself correct phase-one sampling or non-response. The target
## is explicit below; no phase-two weights are multiplied into the augmented GHK likelihood.
## Survey source: APMS 2007, sections 13.2.6 and 13.7.1-13.7.2:
## https://files.digital.nhs.uk/publicationimport/pub02xxx/pub02931/adul-psyc-morb-res-hou-sur-eng-2007-rep.pdf
##
library(dplyr)
library(cmdstanr)
library(posterior)
##
## install.packages("haven", configure.vars = "INCLUDE_DIR=/usr/include LIB_DIR=/usr/lib/x86_64-linux-gnu")
##
BASE_DIR  <- "/home/enzocerullo/Documents/Work/PhD_work/Autism_BPD_paper"
DTA_FILE  <- file.path(BASE_DIR, "apms07arch.dta")
## ---- Stan variant. USE_REDUCE_SUM = TRUE uses the reduce_sum ("chunked") file: same model, same
## log-density, tape sliced into num_chunks pieces. THREADS_PER_CHAIN = 1 gives the chunking (no
## within-chain parallelism, just the sliced tape); > 1 adds within-chain parallelism on top.
## The shared-accuracy CI shortcut caches category probabilities and needs no sliced tape.
{
    USE_REDUCE_SUM    <- TRUE
    THREADS_PER_CHAIN <- 1
    STAN_FILE <- file.path(BASE_DIR, if (USE_REDUCE_SUM) "LC_MVOP_4class_joint_v1_reduce_sum.stan" else "LC_MVOP_4class_joint_v1.stan")
    OUT_RDS   <- file.path(BASE_DIR, "apms07_fit_and_DGM_params_using_Stan.rds")
}
##
# ESTIMAND_TARGET <- "phase_one_sample"       ## or "phase_one_weighted", with the assumption below
ESTIMAND_TARGET <- "phase_one_weighted"
##
{
    PHASE_ONE_WEIGHT_VAR <- "wt_ints1"          ## archive label: Weight to use with phase one data
    ##
    RUN_PRIOR_CHECK <- TRUE  ## EDIT 4: the block that reads this is now un-commented, near the fits
    PRIOR_CHECK_CHAINS   <- 4
    PRIOR_CHECK_WARMUP   <- 200
    PRIOR_CHECK_SAMPLING <- 200
    ## PRIOR_CHECK_ROWS:
    ## What it does: prior_only = 1 bypasses the likelihood, so the number of rows doesn't affect the log density at all. 
    ## It only affects the generated-quantities pass — prev_subject gets built for every row, and the standardisation set has 
    ## one profile per distinct covariate pattern, which on the full data is ~7,390. So a full-N prior run does 40 minutes of GQ
    ## to compute the same thing a subsample gets in seconds.
    ##
    ## It takes a PPS-weighted sample of rows first, so the population quantities stay unbiased — 
    ## which is why the prev_A, Pr(B|A) and the Se/Sp figures are trustworthy at 196 rows.
    ##
    ## Where it isn't good enough is the per-group table. At 200 draws, pop 6 (0.56% of the weight) has a
    ## ~32% chance of not appearing at all, and it didn't — hence 0.00%.
    ## PRIOR_CHECK_ROWS <- 2000L would fix that and still be far quicker than full N.
    ##
    PRIOR_CHECK_ROWS     <- 1000   ## prior_only bypasses the likelihood, so N only costs GQ time
}
## Unique output directory; recovery must use recorded CSV paths, never a directory glob.
{
    dir.create(file.path(BASE_DIR, "cmdstan_out"), recursive = TRUE, showWarnings = FALSE)
    RUN_DIR <- tempfile(pattern = "apms07_", tmpdir = file.path(BASE_DIR, "cmdstan_out"))
    dir.create(RUN_DIR, recursive = TRUE)
}
##
{
    # CORR_FORCE_POSITIVE <- 1      ## forced positive throughout
    CORR_FORCE_POSITIVE <- 0
    ##
    n_tests <- 4
    n_class <- 4
    to3d <- function(m, k) { 
       array(rep(m, k), dim = c(nrow(m), ncol(m), k)) |> aperm(c(3, 1, 2))
    }
    ##
    ##
    lb_corr <- to3d(matrix(-0.5, n_tests, n_tests), n_class)     ## overridden to 0 by corr_force_positive
    ub_corr <- to3d(matrix(+1.0, n_tests, n_tests), n_class)
}
##
SEED <- 123                   ## used below for the fits and recorded in DGM_params
##
## fn_quick_test_fit() and fn_subset_stan_data() live in the sim file:
source(file.path(BASE_DIR, "R_fn_sim_4class_joint_LC_MVOP_data.R"))
##
## -| --------- EDIT 1: LABELS. Everything downstream is general and takes these as arguments, so a
## report says "Ref_autism_ADOS4" and "autism_only" rather than "R_A ADOS" and a two-digit code.
## They are R-side metadata; fn_stan_input() strips them before the Stan JSON is written.
## clinical_cutoff_category is a CATEGORY index (raw score + 1): it marks the clinical cut in the
## accuracy table and tells the prior printer where to summarise each alpha vector.
{
    CONDITION_LABELS         <- c("autism", "BPD")
    TEST_LABELS              <- c("Ref_autism_ADOS4", "Ref_BPD_SCID2",
                                  "Screen_autism_AQ20", "Screen_BPD_criteria")
    CLINICAL_CUTOFF_CATEGORY <- c(11L, 6L, 11L, 6L)   ## ADOS >= 10, SCID >= 5, AQ >= 10, BPDscr >= 5
}
##
## -| --------- 1. Read and build the four tests  --------------------------------------------------------------------------
##
{
    ## foreign::read.dta handles Stata <= 12 and needs no compilation (haven does). It returns a plain
    ## data.frame with no value labels, so zap_labels() is neither needed nor applicable here.
    raw <- foreign::read.dta(DTA_FILE, convert.factors = FALSE)
    ##
    ## the file's capitalisation is inconsistent (MentHos, MedPsyc, PSQ5a, INQTRMEN, eligible, FollUpGrp,
    ## dvstrat, bdpd_wt, ASDwt), and raw$WRONGCASE silently returns NULL - which then poisons ifelse()
    ## with NA rather than erroring - so look columns up case-insensitively and fail loudly if absent:
    ##
    v <- function(nm) {
          j <- which(tolower(names(raw)) == tolower(nm))
          if (length(j) != 1L) stop("variable not found (or ambiguous) in the .dta: ", nm)
          raw[[j]]
    }
    ##
    N_all <- nrow(raw)
    if (!all(N_all == 7403L)) stop("N_all == 7403L is not TRUE")
    ##
    pd_items <- paste0("PD", 73:87)
    if (!all(pd_items %in% names(raw))) stop("all(pd_items %in% names(raw)) is not TRUE")
    ##
    ## ---- raw scores:
    ##
    ## Y_B is the 0-9 CRITERION count, not the 0-15 item sum. The 15 SCID-II-PQ items map onto the nine
    ## DSM-IV borderline criteria, using the item thresholds in Appendix A (p. 15). It is the
    ## criterion count that the phase-two selection ran on (report Figure 13A). It also puts the screen
    ## on the same 0-9 scale as its reference, which is what makes the pair directly comparable.
    ##
    bpd_crit_items <- list("PD73",                           ## 1 frantic efforts to avoid abandonment
                           "PD74",                           ## 2 unstable intense relationships
                           c("PD75", "PD76", "PD77", "PD78"), ## 3 identity disturbance
                           "PD79",                           ## 4 impulsivity
                           c("PD80", "PD81"),                ## 5 suicidal / self-harming behaviour
                           "PD82",                           ## 6 affective instability
                           "PD83",                           ## 7 chronic emptiness
                           c("PD84", "PD85", "PD86"),        ## 8 inappropriate intense anger
                           "PD87")                           ## 9 stress-related paranoia / dissociation
    ##
    aq20      <- as.numeric(raw$DVTotal)
    pd_mat    <- as.matrix(raw[, pd_items])
    pd_allmis <- rowSums(pd_mat == 1L | pd_mat == 2L, na.rm = TRUE) == 0L
    bpd_required <- c(1L, 1L, 4L, 1L, 2L, 1L, 1L, 2L, 1L)
    ## Identity: ALL four items; self-harm: BOTH items; anger: TWO or more items.
    ## The earlier ANY-item rule overstated the score used by the survey's selection procedure.
    bpd_scr <- Reduce(`+`, Map(function(items, required) {
                     as.integer(rowSums(pd_mat[, items, drop = FALSE] == 1, na.rm = TRUE) >= required)
                 }, bpd_crit_items, bpd_required))
    bpd_scr[pd_allmis] <- NA_real_
    ados      <- as.numeric(raw$comrsitot2)
    bpd_crit  <- as.numeric(raw$St2BDSc)
    ##
    ## ---- completion flags -> observation mask (per test):
    ##
    obs_R_A <- as.integer(raw$ADOSDone == 1 & ados >= 0)
    obs_R_B <- as.integer(raw$SCIDDone == 1 & bpd_crit >= 0)
    obs_Y_A <- as.integer(!is.na(aq20) & aq20 >= 0)
    obs_Y_B <- as.integer(!is.na(bpd_scr))
    ##
    ## ---- NO collapsing: category = raw score + 1. Max possible score sets the category count.
    ##
    max_score <- c(R_A = 24L, R_B = 9L, Y_A = 20L, Y_B = 9L)
    n_cat     <- max_score + 1L                          ## 25, 10, 21, 10
    to_cat    <- function(x) as.integer(x + 1L)
    ##
    ## ---- clinical thresholds as CATEGORY indices, for the binary views (M3/M4/M5, naive estimator):
    ##
    ref_thr_cat <- c(R_A = 11L, R_B = 6L)                ## ADOS >= 10, BPD criteria >= 5
    scr_thr_cat <- c(Y_A = 11L, Y_B = 6L)                ## AQ-20 >= 10 (Brugha); borderline screen >= 5 criteria
    ##
    y <- cbind(R_A = to_cat(ados),
               R_B = to_cat(bpd_crit),
               Y_A = to_cat(aq20),
               Y_B = to_cat(bpd_scr))
    obs_mask <- cbind(obs_R_A, obs_R_B, obs_Y_A, obs_Y_B)   ## kept for the tables below only
    y[obs_mask == 0L] <- -1L                             ## -1 = missing; Stan derives its mask from the sign
    if (any(anyNA(y))) stop("!anyNA(y) is not TRUE")
    for (j in 1:4) {
        if (!all(max(y[, j]) <= n_cat[j])) stop("max(y[, j]) <= n_cat[j] is not TRUE")
        if (!all(y[obs_mask[, j] == 1L, j] >= 1L)) stop("all(y[obs_mask[, j] == 1L, j] >= 1L) is not TRUE")
    }
    ##
    ## ---- sanity checks, printed for the paper:
    ##
    cat("N =", N_all, "\n")
    cat("observed per test:", colSums(obs_mask), "\n")
    cat("both references observed:", sum(obs_R_A == 1L & obs_R_B == 1L), "\n")
    cat("\nJoint reference table (binary at clinical thresholds, both observed):\n")
    both <- obs_R_A == 1L & obs_R_B == 1L
    print(table(ADOS10 = ados[both] >= 10, BPD5 = bpd_crit[both] >= 5))
    cat("\nVerified (both refs) by AQ-20 score:\n")
    print(table(AQ20 = aq20[obs_Y_A == 1L], verified = both[obs_Y_A == 1L]))
    cat("\nVerified (both refs) by BPD-screen score:\n")
    print(table(BPDscr = bpd_scr[obs_Y_B == 1L], verified = both[obs_Y_B == 1L]))
    ##
    cat("\nCategory counts (empty categories can be strongly prior-sensitive):\n")
    for (j in 1:4) {
          tb <- table(factor(y[obs_mask[, j] == 1L, j], levels = 1:n_cat[j]))
          cat(sprintf("  %-4s %2d cats, %2d empty, min non-empty cell %d\n",
                      colnames(y)[j], n_cat[j], sum(tb == 0), min(tb[tb > 0])))
    }
    ##
    ## ---- empirical phase-2 selection by max standardised screen, for the simulator to mimic:
    ##
    s_A <- (y[, "Y_A"] - 1) / (n_cat[["Y_A"]] - 1)
    s_B <- (y[, "Y_B"] - 1) / (n_cat[["Y_B"]] - 1)
    s_max <- pmax(s_A, s_B)
    sel_ok <- obs_Y_A == 1L & obs_Y_B == 1L
    sel_by_smax <- tapply(both[sel_ok], s_max[sel_ok], mean)  ## simulator has both screens observed
    cat("\nPr(verified | max standardised screen):\n"); print(round(sel_by_smax, 3))
}
##
## -| --------- 1b. Phase-one modelling groups and explicit target population  -----------------------------------------
##
## Groups use phase-one psychosis indicators and conduct / antisocial behaviour endorsements.
## Neither eligibility nor consent defines a prevalence group. The screen scores themselves stay
## in the likelihood; a group-specific normal screen model conditional on its own screening cutoff
## would require a different, truncated likelihood.
##
## ASPD is reconstructed from phase-one items using the published Table 6A and the age-16/17
## rule, and checked against EVERY recorded dvstrat before fitting. The six scored SCID-PQ criteria
## reproduce the archive; adding YInAct does not. Missing dvstrat is never used as an eligibility proxy.
## Three ASPD bands (1, 2-3, 4-9) are crossed with psychosis, pooling the two upper psychosis bands.
## A separate sixth group retains respondents with an entirely unanswered antisocial questionnaire.
## These broad modelling groups pool official selection strata; they do not establish ignorability.
##
## Pooling consenters and non-consenters assumes that their reference outcomes are exchangeable
## conditional on the observed tests and these predictors. Coarsening the ASPD information also
## assumes any remaining selection dependence is ignorable for the fitted outcomes. Reference
## coverage is checked below; passing that check does not prove either assumption or identification.
##
## Applied as REQUIRE_REFERENCE_COVERAGE && !subset at both fn_reference_coverage() call sites, so a
## computational subset WARNS about groups with no references while a full-data run still stops. A
## 500-row subset gives group 6 a quota of three rows and only 2 of its 45 full-data members are
## verified, so the subset cannot be expected to carry a reference there. This is deliberately a
## property of the subset, not of the grouping: the full data has references in all six groups.
## Do not read prev_A[6] or prev_B[6] off a subset run; with no references they are prior and screens only.
##
REQUIRE_REFERENCE_COVERAGE <- TRUE
{
    grouping <- fn_apms_phase_one_groups(raw)
    psych_crit <- grouping$psych_crit
    pop <- grouping$pop; n_pops <- length(grouping$labels)
    stratum_levels <- grouping$labels
    eligible <- as.integer(v("eligible"))
    dvstrat <- as.integer(v("dvstrat"))
    consent <- as.integer(v("FollUpGrp") == 1)
    if (any(anyNA(eligible))) stop("!anyNA(eligible) is not TRUE")
    if (!all(eligible %in% 0:1)) stop("all(eligible %in% 0:1) is not TRUE")
    if (any(anyNA(consent))) stop("!anyNA(consent) is not TRUE")
    if (!all(v("FollUpGrp") %in% 1:2)) stop("all(v(\"FollUpGrp\") %in% 1:2) is not TRUE")
    fpop <- factor(pop, levels = seq_len(n_pops))
    sample_pop_count <- as.numeric(table(fpop))
    if (ESTIMAND_TARGET == "phase_one_sample") {
          target_row_weight <- rep(1.0, N_all)
    } else if (ESTIMAND_TARGET == "phase_one_weighted") {
          if (is.null(PHASE_ONE_WEIGHT_VAR)) stop("set PHASE_ONE_WEIGHT_VAR to the archive phase-one analysis weight.")
          target_row_weight <- as.numeric(v(PHASE_ONE_WEIGHT_VAR))
          if (!all(is.finite(target_row_weight))) stop("all(is.finite(target_row_weight)) is not TRUE")
          if (!all(target_row_weight > 0)) stop("all(target_row_weight > 0) is not TRUE")
          cat("\nWeighted standardisation assumes within-group transportability of fitted class probabilities.\n",
              "It does not itself account for residual informative sampling or survey clustering.\n")
    } else stop("unknown ESTIMAND_TARGET: ", ESTIMAND_TARGET)
    pop_weight <- as.numeric(tapply(target_row_weight, fpop, sum))
    strata_table <- data.frame(pop = seq_len(n_pops), group = stratum_levels,
                   n = sample_pop_count, target_share = pop_weight / sum(pop_weight),
                   both_refs = as.numeric(tapply(both, fpop, sum)),
                   any_ref = as.numeric(tapply(obs_R_A == 1L | obs_R_B == 1L, fpop, sum)),
                   n_ineligible = as.numeric(tapply(eligible == 0L, fpop, sum)),
                   n_nonconsent = as.numeric(tapply(consent == 0L, fpop, sum)),
                   frac_AQ_ge_5 = as.numeric(tapply(ifelse(obs_Y_A == 1L, aq20 >= 5, NA), fpop, mean, na.rm = TRUE)),
                   frac_BPD_ge_4 = as.numeric(tapply(bpd_scr >= 4, fpop, mean, na.rm = TRUE)))
    cat("\nPhase-one modelling groups (consent and eligibility pooled):\n")
    print(strata_table, row.names = FALSE, digits = 3)
    cat(sprintf("  %d respondents have no answered conduct / antisocial behaviour items; retained as unknown.\n",
                sum(is.na(grouping$asp_stratum))))
    cat(sprintf("  %d respondents have some unanswered items; bands count affirmative endorsements only.\n",
                sum(grouping$n_answered > 0L & grouping$n_answered < length(grouping$items))))
    cat(sprintf("  Reconstructed ASPD strata match all %d recorded values.\n", grouping$archived_strata_checked))
    cat("\nRecorded ASPD selection stratum by modelling group (diagnostic only):\n")
    print(table(group = pop, dvstrat = dvstrat, useNA = "ifany"))
    if (any((obs_R_A == 1L | obs_R_B == 1L) & (eligible == 0L | consent == 0L))) stop("!any((obs_R_A == 1L | obs_R_B == 1L) & (eligible == 0L | consent == 0L)) is not TRUE")
    utils::write.csv(strata_table, file.path(RUN_DIR, "APMS_group_design.csv"), row.names = FALSE)
    saveRDS(list(target = ESTIMAND_TARGET, strata = strata_table, pop = pop,
                 grouping = grouping, eligible = eligible, consent = consent, dvstrat = dvstrat,
                 reference_coverage_required = REQUIRE_REFERENCE_COVERAGE),
            file.path(RUN_DIR, "APMS_group_design.RDS"))
}
##
## -| --------- 1c. DESIGN-WEIGHTED targets, from the survey's own phase-two weights  -----------------------------------
##
## Reference-based benchmarks are comparators, not lower bounds on latent prevalence. Use each
## condition-specific weight with its matching derived case variable INCLUDING screened-out negatives.
## Archive labels pair BPDPH2 with BDPD_WT and com10pl with ASDwt. BPDPH2 codes 0 and 2 both
## mean negative, code 1 positive, and negative codes missing. These derived variables need not equal
## thresholding the unadjusted phase-two reference score; print the cross-tabs below.
##
BENCHMARK_ASD_CASE_VAR <- "com10pl"
BENCHMARK_ASD_POSITIVE_VALUE <- 1
BENCHMARK_BPD_CASE_VAR <- "BPDPH2"
BENCHMARK_BPD_POSITIVE_VALUE <- 1
##
{
    w_B <- as.numeric(v("bdpd_wt"))
    w_A <- as.numeric(v("ASDwt"))
    ##
    ok_B <- obs_R_B == 1L & !is.na(w_B) & w_B > 0
    ok_A <- obs_R_A == 1L & !is.na(w_A) & w_A > 0
    ##
    weighted_benchmark <- function(case_var, positive_value, weights) {
          if (is.null(case_var)) return(NA_real_)
          j <- which(tolower(names(raw)) == tolower(case_var))
          if (length(j) != 1L) { warning("benchmark case variable not found: ", case_var); return(NA_real_) }
          cc <- as.numeric(raw[[j]])
          ok <- is.finite(weights) & weights > 0 & is.finite(cc) & cc >= 0
          if (!any(ok)) return(NA_real_)
          sum(weights[ok] * (cc[ok] == positive_value)) / sum(weights[ok])
    }
    DESIGN_WEIGHTED <- c(prev_A = weighted_benchmark(BENCHMARK_ASD_CASE_VAR, BENCHMARK_ASD_POSITIVE_VALUE, w_A),
                         prev_B = weighted_benchmark(BENCHMARK_BPD_CASE_VAR, BENCHMARK_BPD_POSITIVE_VALUE, w_B))
    cat("\nReference-based weighted benchmarks (NA = pairing not configured / available):\n")
    print(DESIGN_WEIGHTED)
    cat("\nRaw reference threshold vs archive-derived case variable (all respondents):\n")
    print(table(SCID_5 = ifelse(obs_R_B == 1L, bpd_crit >= 5, NA),
                BPDPH2 = v("BPDPH2"), useNA = "ifany"))
    print(table(ADOS_10 = ifelse(obs_R_A == 1L, ados >= 10, NA),
                com10pl = v("com10pl"), useNA = "ifany"))
    ## Screen association is descriptive; it does not prescribe a direction of model-ladder change.
    scr_ok <- obs_Y_A == 1L & obs_Y_B == 1L
    SCREEN_CORR <- cor(aq20[scr_ok], bpd_scr[scr_ok], method = "spearman")
    cat(sprintf("  screen-screen Spearman corr    : %.3f  (n = %d)\n", SCREEN_CORR, sum(scr_ok)))
}
##
## -| --------- 2c. Stratum covariates on the screens (accuracy NON-invariance)  -----------------------------------------
##
## Shared screen accuracy is the starting model: groups may differ in prevalence, while the
## conditional score distributions are shared. Free group shifts previously traded off against
## prevalence in groups without references. Reintroducing shifts is a modelling change to assess
## separately; it is not needed to account for eligibility derived from the observed screens.
##
STRATUM_COVARIATES <- TRUE
##
## Which tests get the group dummies when STRATUM_COVARIATES is TRUE: 1 = ADOS-4, 2 = SCID-II, 3 = AQ-20, 4 = BPD screen.
## All four tests receive regularised phase-one ASPD/psychosis stratum shifts (SCID-II Cluster B / Criterion 9 overlap;
## ADOS-4 psychosis negative-symptom overlap, Bastiaansen et al. 2011).
##
STRATUM_COVARIATE_TESTS <- c(1L, 2L, 3L, 4L)
##
## ---- CLASS-PREVALENCE PRIOR: explicit marginal / association beliefs. A log_OR prior centred at 0
## regularises towards independence on that scale; it is not uninformative. All observed response
## patterns inform association. Zero joint-positive cells do not make a likelihood flat; a hierarchical
## association variance, if added, need not shrink to zero simply because the data are sparse.
##
USE_OR_PRIOR <- TRUE
##
## -| --------- PRIORS ON TEST ACCURACY  --------------------------------------------------------------------------------
##
## Nominal accuracy factors are jointly restricted by stochastic ordering in Stan. Inspect the actual
## anchor and population priors with RUN_PRIOR_CHECK. Shape is a separate belief: shape_sd controls
## scores within each side and changes the ROC curve away from the specified clinical cutoff.
## Small positive alphas are valid; the helper refuses to strengthen a belief unless explicitly requested.
##
## NOTE these are used TWICE - once for the ordinal alpha via fn_alpha_from_target(), once for M5's
## binary references via fn_probit_prior_from_target() - which is why they are named constants rather
## than inlined. fn_build_stan_data_real() hard-errors if the REF_*_PROBIT objects are missing.
##
REF_ASD_Se_prior <- list(target_mean = 0.925,   target_interval = c(0.80, 0.98))   ## ADOS,       cut 10
REF_ASD_Sp_prior <- list(target_mean = 0.99,  target_interval = c(0.95, 0.995))
REF_BPD_Se_prior <- list(target_mean = 0.925,   target_interval = c(0.80, 0.98))   ## SCID-II BPD, cut 5
REF_BPD_Sp_prior <- list(target_mean = 0.99,  target_interval = c(0.95, 0.995))
##
N <- nrow(y)
N
##
ALPHA_PRESENT <- list(
      ## ---- REFERENCES. A clinician-administered diagnostic interview that catches fewer than half of
      ## cases is not a reference standard; these priors rule that out without dictating the answer.
      ## Used by M6-M10 (ordinal references); M3/M4 pin the references perfect and ignore this.
      ref_ASD    = fn_alpha_from_target(n_categories = 25, default_cutoff = 11, shape_centre = 16, alpha_floor = 0.125, floor_policy = "increase_concentration",
                                      target_mean = REF_ASD_Se_prior$target_mean,
                                      prior_n_pseudo_cases = 50),
                                      # target_interval = REF_ASD_Se_prior$target_interval),   ## ADOS 0-24,    cut 10
      ref_BPD    = fn_alpha_from_target(n_categories = 10, default_cutoff =  6, shape_centre =  6, alpha_floor = 0.125, floor_policy = "increase_concentration",
                                      target_mean = REF_BPD_Se_prior$target_mean,
                                      prior_n_pseudo_cases = 50),
                                      # target_interval = REF_BPD_Se_prior$target_interval),   ## criteria 0-9, cut 5
      ##
      ## ---- SCREENS. Weaker: their accuracy is what the paper estimates. Every model view:
      ##
      screen_ASD = fn_alpha_from_target(n_categories = 21, default_cutoff = 11, shape_centre = 14, alpha_floor = 0.125, floor_policy = "increase_concentration",
                                      target_mean = 0.90, 
                                      # target_interval = c(0.60, 0.99)),   ## AQ-20 0-20, cut 10
                                        prior_n_pseudo_cases = 25),
      screen_BPD = fn_alpha_from_target(n_categories = 10, default_cutoff =  6, shape_centre =  8, alpha_floor = 0.125, floor_policy = "increase_concentration",
                                      target_mean = 0.90,
                                      # target_interval = c(0.60, 0.99))    ## screen 0-9, cut 5
                                         prior_n_pseudo_cases = 25)
)
## ALPHA_PRESENT <- NULL      ## <- flat everywhere (alpha = 1), for the comparison
##
## ---- ABSENT class. NULL retains the base Dirichlet(1) factor, which can still influence accuracy.
##
ALPHA_ABSENT <- list(
      ref_ASD    = fn_alpha_from_target(n_categories = 25, default_cutoff = 11, shape_centre = 1, alpha_floor = 0.001, floor_policy = "increase_concentration",
                                      target_mean = REF_ASD_Sp_prior$target_mean,
                                      prior_n_pseudo_cases = 50, 
                                      latent_class = "absent"),
      ref_BPD    = fn_alpha_from_target(n_categories = 10, default_cutoff =  6, shape_centre = 1, alpha_floor = 0.001, floor_policy = "increase_concentration",
                                      target_mean = REF_BPD_Sp_prior$target_mean,
                                      prior_n_pseudo_cases = 50,
                                      latent_class = "absent"),
      ##
      ## ---- SCREENS. Weaker: their accuracy is what the paper estimates. Every model view:
      ##
      screen_ASD = fn_alpha_from_target(n_categories = 21, default_cutoff = 11, shape_centre = 14, alpha_floor = 0.125, floor_policy = "increase_concentration",
                                      target_mean = 0.80, 
                                      # target_interval = c(0.60, 0.97), 
                                      prior_n_pseudo_cases = 25, 
                                      latent_class = "absent"),
      screen_BPD = fn_alpha_from_target(n_categories = 10, default_cutoff =  6, shape_centre =  8, alpha_floor = 0.125, floor_policy = "increase_concentration",
                                      target_mean = 0.80, 
                                      # target_interval = c(0.60, 0.97),
                                      prior_n_pseudo_cases = 25, 
                                      latent_class = "absent")
)
## ALPHA_ABSENT <- NULL       ## <- flat everywhere
##
## ---- M5: the nominal probit-normal MEAN is matched correctly; inspect achieved intervals and the
## actual ordered prior. Matching input beliefs does not make binary and ordinal prior families identical.
##
cat("\n---- M5 binary-reference priors, derived from the SAME beliefs as the ordinal alpha above ----\n")
REF_ASD_Se_binary_prior <- fn_probit_prior_from_target(REF_ASD_Se_prior$target_mean, ALPHA_PRESENT$ref_ASD$achieved_interval)
REF_ASD_Sp_binary_prior <- fn_probit_prior_from_target(REF_ASD_Sp_prior$target_mean, ALPHA_ABSENT$ref_ASD$achieved_interval)
REF_BPD_Se_binary_prior <- fn_probit_prior_from_target(REF_BPD_Se_prior$target_mean, ALPHA_PRESENT$ref_BPD$achieved_interval)
REF_BPD_Sp_binary_prior <- fn_probit_prior_from_target(REF_BPD_Sp_prior$target_mean, ALPHA_ABSENT$ref_BPD$achieved_interval)
##
ALPHA_FLOOR_MIN <- 0.0000000000000001      ## user-chosen numerical floor, not an HMC prohibition below 1
##
## ---- to inspect any vector before running anything:
##
# fn_plot_alpha(ALPHA_PRESENT$ref_ASD,    label = "ADOS present (D+)")
# fn_plot_alpha(ALPHA_ABSENT$ref_ASD,     label = "ADOS absent  (D-)")
# fn_plot_alpha(ALPHA_PRESENT$ref_BPD,    label = "SCID-BPD present (D+)")
# fn_plot_alpha(ALPHA_ABSENT$ref_BPD,     label = "SCID-BPD absent  (D-)")
# fn_plot_alpha(ALPHA_PRESENT$screen_ASD, label = "AQ-20 present (D+)")
# fn_plot_alpha(ALPHA_PRESENT$screen_BPD, label = "BPD screen present (D+)")
##
## ---- screen thresholds for the diagnostic grid in GQ (raw score >= k):
##
GRID_THR_A <- c(6L, 8L, 10L, 12L, 14L)      ## AQ-20; 10 is Brugha's cut
GRID_THR_B <- c(3L, 4L, 5L, 6L, 7L)         ## borderline criterion count; 5 is the DSM cut
##
## Explicit choices: no pooling is the default. No automatic binning or node change.
##
# # COVARIATE_PROFILE <- "expanded_11"  ## optional
# COVARIATE_PROFILE <- "expanded_11" 
##
# POOL_CORRELATIONS_ACROSS_CLASSES <- FALSE
# CORRELATION_BOUNDS <- "pair_specific"  ## pair-specific bounds; "legacy" restores earlier -0.5/1 bounds
# source(file.path(BASE_DIR, "R_bridge_covariates_v2.R"))
##
## -| --------- REPLACE THE WHOLE COVARIATE SECTION WITH THIS  ---------------------------------------
##
## In the bridge, DELETE these lines:
##
##     COVARIATE_PROFILE <- "expanded_11"
##     POOL_CORRELATIONS_ACROSS_CLASSES <- FALSE
##     CORRELATION_BOUNDS <- "pair_specific"
##     source(file.path(BASE_DIR, "R_bridge_covariates_v2.R"))
##
## and paste this in their place. The bug was that the source() call ran unconditionally, so it
## overwrote everything the pooled branch had just set and the "pooled" run silently fitted the full
## covariate model. The source is now INSIDE the adjusted branch, and there is a hard check after it
## that stops rather than letting that happen again silently.
##
COVARIATE_MODEL <- "pooled"          ## "pooled" or "adjusted"
##
POOL_CORRELATIONS_ACROSS_CLASSES <- FALSE
# CORRELATION_BOUNDS <- "pair_specific"
##
##
## -| --------- CORRELATION LOWER BOUNDS: three options  ---------------------------------------------
##
## The upper bound is +1 everywhere. What differs is WHICH pairs get a lower bound of 0 (residual
## dependence forced non-negative) rather than -1 (free to be negative).
##
##   "force_pos_corr_only_for_same_condition"
##        Floors only pairs measuring the SAME condition:
##              AQ-20 x ADOS          (both autism)
##              BPD screen x SCID     (both BPD)
##        Leaves the two same-test-type cross-condition pairs FREE:
##              SCID x ADOS           (both references, different conditions)
##              AQ-20 x BPD screen    (both screens, different conditions)
##        Use when two instruments administered together are allowed to correlate
##        negatively, i.e. shared method is not taken as a reason to forbid it.
##
##   "force_pos_corr_only_for_same_condition_or_same_test_type"
##        Floors a pair if it shares the condition OR the test type. Four of six:
##              AQ-20 x ADOS          same condition (autism)
##              BPD screen x SCID     same condition (BPD)
##              SCID x ADOS           same type (both clinician-administered references)
##              AQ-20 x BPD screen    same type (both self-report screens)
##        Free, because they share neither:
##              BPD screen x ADOS
##              AQ-20 x SCID
##        Those two are where the negative estimates appeared (-0.14, -0.18), and the mechanism
##        is specific: self-report minimisation against observed presentation.
##
##   "force_pos_corr_for_everything"
##        All six floored at 0. The most restrictive, and it ASSERTS that no pair of these four
##        instruments can share negative residual dependence at fixed latent class.
##
## NOTE these are substantive prior restrictions, not derived facts. A floor of 0 says a negative
## value is impossible, which is stronger than saying it is unlikely.
##
## The bounds are DERIVED from test_condition and the reference/screen split rather than written as
## a list of index pairs, so they stay correct if the test layout ever changes.
##
# CORRELATION_BOUNDS <- "force_pos_corr_only_for_same_condition"
CORRELATION_BOUNDS <- "force_pos_corr_only_for_same_condition_or_same_test_type"
# CORRELATION_BOUNDS <- "force_pos_corr_for_everything"
##
{
      if (!all(CORRELATION_BOUNDS %in% c("force_pos_corr_only_for_same_condition",
                                          "force_pos_corr_only_for_same_condition_or_same_test_type",
                                          "force_pos_corr_for_everything"))) stop("CORRELATION_BOUNDS %in% c(\"force_pos_corr_only_for_same_condition\", \"force_pos_corr_only_for_same_condition_or_same_test_type\", \"force_pos_corr_for_everything\") is not TRUE")
      CORR_FORCE_POSITIVE <- 0L    ## the per-pair bounds below do the work; this global override stays off
      lb_corr <- to3d(matrix(-1.0, n_tests, n_tests), n_class)
      ub_corr <- to3d(matrix(+1.0, n_tests, n_tests), n_class)
      ##
      ## tests 1:n_binary_ref_tests are the references, the rest are screens. With the fixed column
      ## order 1 = R_A, 2 = R_B, 3 = Y_A, 4 = Y_B that is the first two.
      is_reference_test <- seq_len(n_tests) <= 2L
      ##
      bound_reason <- matrix("", n_tests, n_tests)
      for (i in 2:n_tests) for (j in 1:(i - 1)) {
            same_condition <- test_condition[i] == test_condition[j]
            same_test_type <- is_reference_test[i] == is_reference_test[j]
            floor_this_pair <- switch(CORRELATION_BOUNDS,
                  "force_pos_corr_only_for_same_condition"                    = same_condition,
                  "force_pos_corr_only_for_same_condition_or_same_test_type"  = same_condition || same_test_type,
                  "force_pos_corr_for_everything"                             = TRUE)
            if (floor_this_pair) for (cc in seq_len(n_class)) lb_corr[cc, i, j] <- 0.0
            bound_reason[i, j] <- paste0(
                  if (same_condition) "same condition" else if (same_test_type) "same test type" else "neither",
                  if (floor_this_pair) "  -> floored at 0" else "  -> free, lower bound -1")
      }
      ##
      cat(sprintf("\n==== CORRELATION_BOUNDS = %s ====\n", CORRELATION_BOUNDS))
      test_name <- if (exists("TEST_LABELS")) TEST_LABELS else sprintf("test_%d", seq_len(n_tests))
      for (i in 2:n_tests) for (j in 1:(i - 1))
            cat(sprintf("  %-22s x %-22s  [%5.2f, %4.2f]   %s\n",
                        test_name[i], test_name[j], lb_corr[1, i, j], ub_corr[1, i, j], bound_reason[i, j]))
      cat(sprintf("  %d of %d pairs floored at 0.\n", sum(lb_corr[1, , ][lower.tri(lb_corr[1, , ])] == 0),
                  n_tests * (n_tests - 1) / 2))
} 
##
if (COVARIATE_MODEL == "pooled") {
      ##
      ## No accuracy covariates and no prevalence covariates. The five stratum dummies go too: they
      ## ARE accuracy covariates on the screens, so leaving them in is not a pooled model. The
      ## six-group hierarchy on latent prevalence STAYS - that is the survey design, not a covariate.
      n_covariates_max                <- 1L
      X_cov                           <- array(0.0, dim = c(4L, N_all, 1L))
      n_covs_per_outcome              <- rep(0L, 4L)
      covariate_active                <- array(0L,  dim = c(2L, 1L, 4L))
      prior_beta_cov_mean             <- array(0.0, dim = c(2L, 1L, 4L))
      prior_beta_cov_sd               <- array(1.0, dim = c(2L, 1L, 4L))   ## unused; must still be proper
      COVARIATE_EFFECTS_BY_OWN_STATUS <- FALSE
      covariate_labels                <- character(0)
      ##
      X_prevalence                 <- matrix(0.0, nrow = N_all, ncol = 0L)
      n_prevalence_covariates      <- 0L
      prior_beta_prevalence_A_mean <- numeric(0); prior_beta_prevalence_A_sd <- numeric(0)
      prior_beta_prevalence_B_mean <- numeric(0); prior_beta_prevalence_B_sd <- numeric(0)
      prevalence_covariate_labels  <- character(0)
      COVARIATE_PROFILE            <- "pooled_no_covariates"
      ##
} else if (COVARIATE_MODEL == "adjusted") {
      ##
      COVARIATE_PROFILE <- "expanded_11"
      source(file.path(BASE_DIR, "R_bridge_covariates_v2.R"))
      ##
} else stop("COVARIATE_MODEL must be 'pooled' or 'adjusted'")
##
## ---- HARD CHECK. This is what was missing: a pooled run that silently fits the full model
## produces plausible output and is only detectable by reading the covariate section of the report.
{
      cat(sprintf("\n==== COVARIATE_MODEL = %s ====\n", COVARIATE_MODEL))
      cat(sprintf("  n_covariates_max        %d\n", n_covariates_max))
      cat(sprintf("  n_covs_per_outcome      %s\n", paste(n_covs_per_outcome, collapse = ", ")))
      cat(sprintf("  active accuracy cells   %d\n", sum(covariate_active == 1L)))
      cat(sprintf("  prevalence covariates   %d\n", n_prevalence_covariates))
      cat(sprintf("  own-status split        %s\n", COVARIATE_EFFECTS_BY_OWN_STATUS))
      if (COVARIATE_MODEL == "pooled") {
            if (sum(covariate_active == 1L) != 0L)
                  stop("POOLED run has ", sum(covariate_active == 1L), " active accuracy coefficients. ",
                       "Something after this block is overwriting the covariate objects - most likely a ",
                       "stray source() of R_bridge_covariates_v2.R. Delete it.")
            if (any(n_covs_per_outcome != 0L))
                  stop("POOLED run has n_covs_per_outcome = ", paste(n_covs_per_outcome, collapse = ", "),
                       "; it must be 0, 0, 0, 0.")
            if (n_prevalence_covariates != 0L)
                  stop("POOLED run has ", n_prevalence_covariates, " prevalence covariates; it must have 0.")
            cat("  -> pooled confirmed: Se_ord will equal Se_anchor_ord exactly.\n")
      } else {
            if (sum(covariate_active == 1L) == 0L)
                  stop("ADJUSTED run has NO active accuracy coefficients; R_bridge_covariates_v2.R did not run.")
            cat(sprintf("  -> adjusted confirmed: %d active accuracy coefficients\n", sum(covariate_active == 1L)))
      }
}
##
# if (CORRELATION_BOUNDS == "pair_specific") {
#       CORR_FORCE_POSITIVE <- 0L
#       lb_corr <- to3d(matrix(-1.0, n_tests, n_tests), n_class)
#       ub_corr <- to3d(matrix( 1.0, n_tests, n_tests), n_class)
#       for (cc in seq_len(n_class)) for (pair in list(c(3,1), c(4,2), c(2,1), c(4,3)))
#             lb_corr[cc, pair[1], pair[2]] <- 0.0
# } else if (CORRELATION_BOUNDS != "legacy") stop("unknown CORRELATION_BOUNDS")
##
## ---- and keep the runs apart, or the second overwrites the first
## RUN_DIR <- tempfile(pattern = paste0("apms07_", COVARIATE_MODEL, "_"),
##                     tmpdir = file.path(BASE_DIR, "cmdstan_out"))
##
##
## =====================================================================================
## SEPARATELY: the group-6 AQ coefficient
## =====================================================================================
##
## beta_cov_by_own_status[1,41,3] is the ABSENT-status AQ coefficient for the stratum-6 dummy. It is
## flagged in M4 and M6; the present-status one only in M6. Absent-status governs the false-positive
## rate over the ~98% who do not have the condition, so it is the more consistently unstable of the
## two. Group 6 has 19 AQ observations.
##
## This is an identification problem, so it is not fixed by sampling longer. Four options, and the
## first two are NOT recommended:
##
##   (a) Fold group 6 into group 1. This asserts that respondents with no answered SCID-PQ items
##       resemble the lowest-ASPD non-psychosis group - a claim about the missingness mechanism,
##       not a computational fix. The grouping code deliberately keeps them separate.
##
##   (b) Drop the stratum-6 dummy from the screens. This asserts group 6's screen accuracy is
##       identical to group 1's. Same objection: a substantive assumption chosen because the
##       parameter samples badly.
##
##   (c) TIGHTEN THE STRATUM PRIOR. The stratum dummies sit at SD 0.5 - the widest in the model, and
##       the only covariates not following the shrinkage logic applied to everything else. At SD 0.5
##       a coefficient informed by 19 observations is free to wander. Bringing them to 0.25 is
##       consistent with the rest of the specification and is a stated prior choice rather than a
##       structural assertion:
##
##           STRATUM_PRIOR_SD <- 0.25      ## was 0.5
##
##   (d) REPORT THE WIDTH. prev_A[6] at [0.008, 0.806] on 45 people with almost no references is an
##       honest answer. The problem is not that it is wide, it is that Se_ord weights by
##       survey weight TIMES latent-case probability, and prev_A[6] varying by a factor of ~115
##       across draws overwhelms group 6's 0.56% survey share in the upper tail. So report Se_ord
##       with group 6 in (the target population as defined) and note its contribution, rather than
##       removing the group.
##
## (c) and (d) are compatible and are what I would do. The principled version of (c) is a
## hierarchical prior across the five stratum coefficients so group 6 borrows from the others -
## same logic as the correlation pooling - but that is a Stan change, not a bridge setting.
##
# if (CORRELATION_BOUNDS == "pair_specific") {
#     CORR_FORCE_POSITIVE <- 0L
#     lb_corr <- to3d(matrix(-1.0, n_tests, n_tests), n_class)
#     ub_corr <- to3d(matrix(1.0, n_tests, n_tests), n_class)
#     for (cc in seq_len(n_class)) for (pair in list(c(3,1),c(4,2),c(2,1),c(4,3)))
#         lb_corr[cc,pair[1],pair[2]] <- 0.0
# } else if (CORRELATION_BOUNDS != "legacy") stop("unknown CORRELATION_BOUNDS")
##
lb_corr[1, , ] ## class 1
ub_corr[1, , ] ## class 1
##
## -| --------- 2. BASE Stan data list (the M6 view: all ordinal, accuracy estimated, all six correlations +ve)  --------
##
{
    n_binary_tests  <- 0
    n_ordinal_tests <- 4
    class_D <- rbind(c(0L ,0L), c(1L, 0L), c(0L, 1L), c(1L, 1L))
    test_condition <- c(1L, 2L, 1L, 2L)
    ##
    ## correlation structure: ALL SIX free (and forced positive) - the default for imperfect references.
    ## Test order 1=R_A 2=R_B 3=Y_A 4=Y_B. Pairs (row, col) with row > col.
    ##
    free_pairs <- list(c(2, 1), c(3, 1), c(4, 1), c(3, 2), c(4, 2), c(4, 3))
    known_values_indicator <- matrix(0, n_tests, n_tests);
    known_values <- matrix(0.0, n_tests, n_tests)
    ##
    for (i in 2:n_tests) { 
        for (j in 1:(i - 1)) { 
        known_values_indicator[i, j] <- 1
      }
    }
    for (pr in free_pairs) { 
       known_values_indicator[pr[1], pr[2]] <- 0
    }
    ##
    known_values_list           <- to3d(known_values,  n_class)
    known_values_indicator_list <- to3d(known_values_indicator, n_class)
    ##
    max_cat <- max(n_cat)
    ##
    ## one matrix per OWN-condition status (absent / present), flat for both:
    ## Stan: array[2] matrix[max_cat, n_ord]  <-  R array with dims (2, max_cat, n_ord)
    prior_dirichlet_alpha <- array(0, dim = c(2, max_cat, n_ordinal_tests))
    for (s in 1:2) {
      for (j in 1:n_ordinal_tests) {
        prior_dirichlet_alpha[s, 1:n_cat[j], j] <- 1.0   ## flat
      }
    }
    ##
    ##
    ## -| --------- ASSOCIATION PARAMETERISATION  ---------------------------------------------------------------------------
    ##
    ## USE_COND_PREV_PRIOR = TRUE puts the association prior DIRECTLY on the population conditional
    ## probability Pr(BPD | autism), which is the quantity reported as Pr_B_given_A_overall. FALSE keeps
    ## the earlier normal prior on the shared log odds ratio, so both routes stay runnable and comparable.
    ##
    ## Why the switch exists: with the prevalence hierarchy below, no (prior_log_OR_mean, prior_log_OR_sd)
    ## reproduces a stated interval for Pr(BPD | autism). About 7% of prior draws have a Frechet ceiling
    ## min(prev_A, prev_B) / prev_A under 2.5%, and those draws cannot reach 2.5% at any odds ratio.
    ##
    ## In this mode mu_logit_B / sigma_logit_B / z_logit_B describe the BACKGROUND Pr(BPD | not autistic),
    ## and the marginal prev_B_par is derived. Keeping PREV_B_BACKGROUND_CENTRE at the marginal centre
    ## therefore RAISES the implied marginal BPD prevalence. The prior check below prints by how much;
    ## lower this number to put the implied marginal where the old marginal centre was.
    ##
    USE_COND_PREV_PRIOR   <- TRUE
    PREV_B_BACKGROUND_CENTRE <- 0.01 
    PR_B_GIVEN_A_BELIEF   <- c(2.5, 50.0)/100    ## central 95% interval for Pr(BPD | ASD), population level
    median(PR_B_GIVEN_A_BELIEF)
    PREV_B_BACKGROUND_CENTRE*100
    ##
    PR_B_GIVEN_A_PRIOR <- fn_logit_normal_from_interval(PR_B_GIVEN_A_BELIEF)
    ##
    cat(sprintf("\nPr(BPD | autism) prior: median %.4f, central 95%% %.4f - %.4f  [logit N(%.4f, %.4f)]\n",
                PR_B_GIVEN_A_PRIOR$median, PR_B_GIVEN_A_PRIOR$achieved_interval[1],
                PR_B_GIVEN_A_PRIOR$achieved_interval[2],
                PR_B_GIVEN_A_PRIOR$logit_mean, PR_B_GIVEN_A_PRIOR$logit_sd))
    ##
    stan_data_base <- list(
          N = N_all, 
          n_tests = n_tests,
          n_class = n_class,
          class_D = class_D, 
          test_condition = test_condition,
          ##
          allow_cross_loading = rep(0, n_tests),
          is_perfect_ref = rep(0, n_tests),
          perfect_ref_M = 8.0,
          ##
          n_binary_tests  = n_binary_tests, 
          n_ordinal_tests = n_ordinal_tests,
          n_cat_per_ord_test = unname(n_cat),
          n_thr_per_ord_test = unname(n_cat) - 1,
          ##
          y = y,                                        ## -1 = missing
          n_pops = n_pops,                              ## phase-two selection strata, see Section 1b
          pop = pop,
          pop_weight = pop_weight,                      ## population share of each stratum
          ##
          ## ---- covariates. Built in R_bridge_covariates_v2.R, which emits the 3-D prior arrays:
##
          ## prior_beta_cov_sd is array(2, n_covariates_max, n_tests), NOT a matrix. A matrix is
          ## silently promoted to "same prior in both own-status slices", which discards the
          ## 0.125 / 0.25 split and, because Se_ord / Sp_ord are population-standardised, drags a
          ## nominal Sp of 0.9975 down to about 0.96. Check with the covariate-shift block the prior
          ## report prints under the accuracy table.
          n_covariates_max   = n_covariates_max,
          X                  = X_cov,
          n_covs_per_outcome = n_covs_per_outcome,
          ##
          corr_force_positive = CORR_FORCE_POSITIVE,
          known_values_list = known_values_list,
          known_values_indicator_list = known_values_indicator_list,
          lb_corr = lb_corr, 
          ub_corr = ub_corr,
          ##
          overflow_threshold =  +7.5, 
          underflow_threshold = -7.5,
          C_raw_lower = -15.0,
          C_raw_upper = +2.5,
          ##
          prior_only = 0,
          prior_beta_mean = rbind(rep(0.0, n_tests),     ## own-condition ABSENT  (row 1)  - as prior_beta_mean[c,t] in the 2-class file
                                  rep(0.0, n_tests)),    ## own-condition PRESENT (row 2)
          prior_beta_sd   = rbind(rep(1.0, n_tests),
                                  rep(1.0, n_tests)),
          ##
          prior_delta_cross_sd = rep(0.25, n_tests),
          ##
          prior_beta_cov_mean = prior_beta_cov_mean,
          prior_beta_cov_sd   = prior_beta_cov_sd,
          covariate_active = covariate_active,
          covariate_effects_by_own_status = as.integer(COVARIATE_EFFECTS_BY_OWN_STATUS),
          X_prevalence = X_prevalence,
          prior_beta_prevalence_A_mean = prior_beta_prevalence_A_mean,
          prior_beta_prevalence_A_sd = prior_beta_prevalence_A_sd,
          prior_beta_prevalence_B_mean = prior_beta_prevalence_B_mean,
          prior_beta_prevalence_B_sd = prior_beta_prevalence_B_sd,
          pool_correlations_across_classes = as.integer(POOL_CORRELATIONS_ACROSS_CLASSES),
          prior_LKJ_global = 2.0, prior_LKJ_departure = 10.0,
          prior_lambda_shape_a = 1.0, prior_lambda_shape_b = 4.0,
          covariate_labels = covariate_labels,
          prevalence_covariate_labels = prevalence_covariate_labels,
          covariate_profile = COVARIATE_PROFILE,
          ##
          ## ---- EDIT 1. Reporting labels, so nothing downstream is hardcoded to APMS. R-side
          ## metadata: fn_stan_input() strips these three before the Stan JSON is written.
          condition_labels         = CONDITION_LABELS,
          test_labels              = TEST_LABELS,
          clinical_cutoff_category = CLINICAL_CUTOFF_CATEGORY,
          ##
          prior_dirichlet_alpha = prior_dirichlet_alpha,
          ##
          ## fixed clinical thresholds the DIAGNOSED-co-occurrence GQ block uses for the references,
          ## regardless of which model view is fitted (so "diagnosed" always means "ADOS >= 10 / SCID-II
          ## criteria >= 5", never a threshold that drifts with the model):
          ##
          ref_cutoff_category_A = unname(ref_thr_cat[["R_A"]]),
          ref_cutoff_category_B = unname(ref_thr_cat[["R_B"]]),
          ##
          prior_LKJ = matrix(4.0, n_class, 1),
          ##
          ## Explicit marginal / association priors:
          ##
          use_OR_prior  = as.integer(USE_OR_PRIOR),   ## set at the top, with the other switches
          log_OR_shared = 1,      ## ONE association across strata - see below
          ##
          ## Exchangeable stratum margins. Hypermeans are not guaranteed population-weighted means.
          ## These centres are contextual prior choices; inspect the induced overall prior.
          ##
          prior_mu_logit_A_mean = qlogis(0.05), ## ---- Background/sample prev of ASD (TRUE/LATENT PREV - NOT DIAGNOSED PREV!!!)
          prior_mu_logit_A_sd   = 0.5, ## ---- mu_logit_A -> prevalence of autism in each of the 6 subgroups
          ## under USE_COND_PREV_PRIOR this centre is the BACKGROUND Pr(B | not A), not the marginal:
          prior_mu_logit_B_mean = qlogis(if (USE_COND_PREV_PRIOR) PREV_B_BACKGROUND_CENTRE else 0.02), 
          prior_mu_logit_B_sd   = 0.75, ## ---- SD around the MEAN | Note: mu_logit_B -> prevalence of BPD ** given no autism ** in each group
          prior_sigma_logit_sd  = 0.75,  ## ---- Between-group-SD | Note: mu_logit_B -> prevalence of BPD ** given no autism ** in each group
          ##
          ## Regularising association prior; assess sensitivity to its scale. Read only when
          ## use_cond_prior = 0; retained unchanged so the odds-ratio route stays reproducible.
          ##
          prior_log_OR_mean = 0.0,
          prior_log_OR_sd   = 2.0,
          ##
          ## ---- Prior placed on the population Pr(B | A) itself; read only when use_cond_prior = 1.
          ##
          use_cond_prior      = as.integer(USE_COND_PREV_PRIOR),
          prior_logit_Q_mean  = PR_B_GIVEN_A_PRIOR$logit_mean,
          prior_logit_Q_sd    = PR_B_GIVEN_A_PRIOR$logit_sd, ## SD around the MEAN (i.e. SD around the mean, population-level Pr(B|A))
          ##
          ## kept for use_OR_prior = 0, so the earlier fits remain reproducible:
          prior_prev_dirichlet = c(25, 2, 2, 1),     ## order 00 (none), 10 (autism-only), 01 (BPD-only), 11 (autism + BPD); weakly informative
                                                     ## alternative four-cell prior when use_OR_prior = 0
          ##
          Phi_type = 1,
          baseline_case = matrix(0.0, n_tests, n_covariates_max),   ## all dummies 0 = the reference stratum (pop 1)
          ##
          ## ---- DIAGNOSTIC grid (GQ). Thresholds are in the model's own indexing: "positive" means
          ## category > k, i.e. raw score >= k. The AQ list brackets Brugha's 10; the borderline list
          ## brackets the DSM 5-criteria cut. Cost is n_grid_A * n_grid_B * n_class * n_quad_nodes per
          ## draw PER STANDARDISATION PROFILE, so see EDIT 3 below.
          n_grid_A = length(GRID_THR_A),
          n_grid_B = length(GRID_THR_B),
          grid_thr_A = GRID_THR_A,
          grid_thr_B = GRID_THR_B,
          n_quad_nodes = 64,
          ##
          ## per-subject class probabilities: N x 4 per draw, so off unless needed
          save_subject_probs = 0,
          ##
          ## ---- reduce_sum chunk_size (ignored by the serial file but harmless to pass):
##
          chunk_size = fn_chunk_size_from_chunks(N_all, fn_num_chunks_stan(N_all, n_tests)),
          ##
          ## ---- LOO: marginal log_lik via GHK Monte Carlo in GQ (0 = skip). Set for the application fits;
          ## the subset smoke test overrides it to 0 below.
          n_loo_draws = 0## enable after the first fit is established; avoids costly LOO during diagnosis
    )
    ##
    ## ---- Accuracy priors go IN THE DATA, here, once (fn_attach_accuracy_priors).
    ##
    ## fn_build_stan_data_real() no longer reads ALPHA_PRESENT / ALPHA_ABSENT /
    ## REF_* / ALPHA_FLOOR_MIN out of the global environment: anything that built model
    ## data without those objects in scope - a PSOCK worker, a re-used helper, a fresh
    ## session - silently got FLAT priors instead. Attached here they travel with the data
    ## through subsetting, the per-model builders and across workers, and a base that lacks
    ## them is a hard error rather than a quiet coin-flip prior.
    ##
    stan_data_base <- fn_attach_accuracy_priors(
        stan_data     = stan_data_base,
        alpha_present = list(ALPHA_PRESENT$ref_ASD, ALPHA_PRESENT$ref_BPD,
                             ALPHA_PRESENT$screen_ASD, ALPHA_PRESENT$screen_BPD),
        alpha_absent  = list(ALPHA_ABSENT$ref_ASD, ALPHA_ABSENT$ref_BPD,
                             ALPHA_ABSENT$screen_ASD, ALPHA_ABSENT$screen_BPD),
        binary_reference_priors = list(R_A = list(Se = REF_ASD_Se_binary_prior, Sp = REF_ASD_Sp_binary_prior),
                                       R_B = list(Se = REF_BPD_Se_binary_prior, Sp = REF_BPD_Sp_binary_prior)),
        alpha_floor_min = ALPHA_FLOOR_MIN)
    ##
    ## survey_weight is REQUIRED now that covariates vary within a stratum: the standardisation set is
    ## per-subject rather than one row per stratum, so it cannot be built from pop_weight alone.
    stan_data_base <- fn_complete_stan_data(stan_data_base, survey_weight = target_row_weight)
    stan_data_base <- fn_build_standardisation_set(stan_data_base, target_row_weight)
    ##
    ## ---- EDIT 3. The PPV grid calls biv_norm_upper once per
    ## (profile x n_grid_A x n_grid_B x n_class x n_quad_nodes). With about 5,980 distinct covariate
    ## profiles that is roughly 76 million normal-CDF evaluations per draw - about 41 minutes of
    ## generated quantities per model, and about 94% of all GQ time. Everything else is linear in the
    ## profile count and costs minutes.
    ##
    ## This gives the GRID its own smaller set by probability-proportional-to-size subsampling, so it
    ## stays an UNBIASED estimate of the same quantity with Monte Carlo error rather than a bias. ONLY
    ## ppv_* and p_screen_both_pos are affected: prev_*_overall, pi_11_overall, Pr_B_given_A_overall,
    ## log_OR, Se_ord, Sp_ord and the diagnosed-co-occurrence block stay exact.
    ##
    ## n_grid_profiles = NULL keeps every profile (exact, and about 41 min).
    stan_data_base <- fn_build_grid_standardisation_set(stan_data_base, n_grid_profiles = 1000L)
    ##
    ## ---- what the prevalence / association block actually implies, BEFORE any data. This is a
    ## closed-form simulation of that block only; it is not a prior-only MCMC run and says nothing
    ## about the cutpoint, ordering or accuracy priors.
    ##
    fn_prior_check_cond_prevalence(stan_data_base, n_prior_draws = 1000L)
    ##
    cat(sprintf("reduce_sum: N = %d -> %d chunks -> chunk_size %d\n", N_all,
                fn_num_chunks_stan(N_all, n_tests), stan_data_base$chunk_size))
}
##
## -| --------- 2b. Model configurations, from the base list  -------------------------------------------------------------
##
##   M3  binary refs (dichotomised at the clinical thresholds), treated as PERFECT; conditional independence
##   M4  as M3, screen-screen correlation free
##   M5  binary refs, accuracy ESTIMATED; all six correlations free (+ve)
##   M6  ORDINAL refs, accuracy estimated; all six correlations free (+ve)             <- the base list
##   M7  as M6 + cross-loading on the autism screen (0,0,1,0)
##   M8  as M6 + cross-loading on the BPD screen    (0,0,0,1)
##   M9  as M6 + both screens                        (0,0,1,1)
##   M10 as M6 + all four (saturated)                (1,1,1,1)
##
## ---- COMPILE. force_recompile matters: cmdstanr reuses a cached .exe whenever it is newer than the
## .stan file, WITHOUT checking that the cached binary was built with the same cpp_options. An exe
## built once without stan_threads is then reused forever, reduce_sum runs serially, and the only
## symptom is a warning at sample() time that is easy to scroll past. Set FORCE_RECOMPILE once after
## changing cpp_options (or after any Stan edit that must be certain to have landed), then back to FALSE.
##
## SET THIS TRUE ONCE after replacing the .stan files: the data block gained
## n_grid_standardisation / grid_standardisation_position / grid_standardisation_weight.
##
FORCE_RECOMPILE <- FALSE
##
mod <- cmdstan_model( STAN_FILE, 
                      cpp_options = list(stan_threads = TRUE),
                      force_recompile = FORCE_RECOMPILE)
##
## ---- Re-open the executable to check its ACTUAL compile flags. CmdStanR 0.8.0 can
## return uppercase STAN_THREADS here; its sample() check expects lowercase stan_threads.
## Do not use exe_info(): that method is not available in this CmdStanR version.
{
      .info <- cmdstanr::cmdstan_model(exe_file = mod$exe_file())$cpp_options()
      .thread_flags <- .info[tolower(names(.info)) == "stan_threads"]
      if (!length(.thread_flags) || !all(unlist(sapply(.thread_flags, isTRUE))))
            stop("The executable does not report STAN_THREADS=true. Recompile it in the parent before fitting.")
      cat("\ncompiled exe: STAN_THREADS = true   (", mod$exe_file(), ")\n", sep = "")
}
##
## -| --------- 4. Fit each model to the FULL data, one at a time  ------------------------------------------------------------
##
MODEL_CONFIGS <- c("M3_perfect_CI",
                   "M4_perfect_dep",
                   "M5_imperfect_bin",
                   "M6_imperfect_ord")
                   # "M7_crossload_A",
                   # "M8_crossload_B",
                   # "M9_crossload_screens",
                   # "M10_crossload_all")
##
# summary_list[["M6_imperfect_ord"]][grepl("anchor", summary_list[["M6_imperfect_ord"]]$variable), ] %>% print(n = 1000)
##

##
# MODEL_CONFIGS <- "M8_crossload_B"
##
## Subsets are for computation checks. The full sample is needed for the application; class information
## comes from all observed response patterns and the assumptions, not just the reference-positive count.
##
subset <- TRUE ; N_subset <- 2500  ## subset size, used by fn_stan_data_for_model() on both paths:
# subset <- FALSE
##
# MODELS_TO_FIT <- "M3_perfect_CI"    ## first establish the shared-accuracy fit; then M6 / MODEL_CONFIGS
MODELS_TO_FIT <- MODEL_CONFIGS
##
{
    FIT_CHAINS   <- 16
    FIT_WARMUP   <- 250
    FIT_SAMPLING <- 100
    FIT_ADAPT_DELTA <- 0.65
    FIT_MAX_TREEDEPTH <- 7
    ##
    print(FIT_CHAINS*length(MODELS_TO_FIT))
}
##
## One set of settings for both serial and parallel paths. These functions retain the runner's
## interface but do not silently override FIT_SAMPLING or FIT_MAX_TREEDEPTH by model.
##
fn_sampling_for_model <- function(model_i) {
      if (!all(model_i %in% MODEL_CONFIGS)) stop("model_i %in% MODEL_CONFIGS is not TRUE")
      as.integer(FIT_SAMPLING)
}
fn_treedepth_for_model <- function(model_i) {
      if (!all(model_i %in% MODEL_CONFIGS)) stop("model_i %in% MODEL_CONFIGS is not TRUE")
      as.integer(FIT_MAX_TREEDEPTH)
}
##
RUN_PARALLEL <- TRUE
N_CORES      <- 64
##
## ---- convergence GATE. Passing it establishes the checked sampling diagnostics, not model fit.
## Reference coverage and the observed-vs-predicted screen checks are reported separately.
max_rhat_thr <- 1.25
min_ESS_thr  <- 50
##
## Limit concurrent chains to FIT_CHAINS. Extra CPU capacity must not silently increase the
## number of chains / total saved draws when fewer models are selected.
fn_chains_for_parallel <- function(n_models, n_cores = N_CORES, threads = THREADS_PER_CHAIN, reserve = 1L) {
      available <- as.integer(floor((n_cores - reserve) / (n_models * threads)))
      if (available < 1L) stop("Not enough configured cores for one chain per model; use RUN_PARALLEL = FALSE.")
      min(as.integer(FIT_CHAINS), available)
}
##
## ---- Reported quantities and structural parameters are monitored; fixed entries are handled by the gate.
##
{
    MAIN_VARS <- c("pi_11_overall", "pi_10_overall", "pi_01_overall", "pi_00_overall",
                   "prev_A_overall", "prev_B_overall", "Pr_B_given_A_overall", "Pr_A_given_B_overall",
                   "log_OR_comorbid_overall", "pi_11_under_independence_overall", "prev_overall",
                   ##
                   ## Within-stratum association differs from association after mixing strata.
                   "log_OR_par", "prev_A_par", "prev_B_par",
                   "mu_logit_A", "mu_logit_B", "sigma_logit_A", "sigma_logit_B",
                   "pi_11", "pi_10", "pi_01", "pi_00",
                   "prev_A", "prev_B", "Pr_B_given_A", "Pr_A_given_B", "log_OR_comorbid",
                   "expected_class_count",
                   "Se_bin", "Sp_bin", "Se_ord", "Sp_ord",
                   "p_screen_both_pos", "ppv_A_given_Bpos", "ppv_A_given_Bneg",
                   "ppv_B_given_Apos", "ppv_B_given_Aneg", "ppv_both_given_bothpos", "ppv_A_ratio_B",
                   ##
                   ## ---- DIAGNOSED (not true-status) co-occurrence, at the references' own clinical
                   ## thresholds (ADOS >= 10, SCID-II criteria >= 5), accounting for imperfect reference
                   ## accuracy and residual correlation Omega[c,1,2]. Contrast against Pr_B_given_A_overall /
                   ## Pr_A_given_B_overall above, which are the TRUE-status versions of the same question.
                   "p_refA_pos_overall", "p_refB_pos_overall", "p_ref_both_pos_overall",
                   "Pr_diagnosed_B_given_diagnosed_A_overall", "Pr_diagnosed_A_given_diagnosed_B_overall")
    ##
    ## ---- structural parameters retained for DGM extraction, with rhat / ess too:
    ##
    OTHER_VARS <- c("beta_own_out", "beta_out", "delta_cross_out", "beta_cov_by_own_status",
                    "C_vec_out", "d_present_out", "Omega")
    ##
    ## ---- structural parameters to inspect when a fit misbehaves (included in MAIN_VARS below):
    ##
    DIAG_VARS <- c("Omega", "d_present_out", "beta_cov_by_own_status")
    ##
    MAIN_VARS <- unique(c(MAIN_VARS, OTHER_VARS, "Se_anchor_ord", "Sp_anchor_ord"))
    OTHER_VARS <- character(0)
    ## beta_prevalence_A_out / _B_out are the REPORTED names; the printers fall back to the raw
    ## parameter names if only those are monitored.
    if (n_prevalence_covariates > 0) MAIN_VARS <- c(MAIN_VARS, "beta_prevalence_A_out", "beta_prevalence_B_out")
    if (POOL_CORRELATIONS_ACROSS_CLASSES) MAIN_VARS <- c(MAIN_VARS, "Omega_global", "lambda_class")
    MAIN_VARS <- unique(c(MAIN_VARS, "min_effective_separation"))
    SUMMARY_VARS <- MAIN_VARS
}
##
{
    fits <- list(); summary_list <- list(); stan_data_by_model <- list(); wall_time <- list()
    fit_gate_by_model <- list()
    n_sampling_by_model <- list()
}
##
## -| --------- EDIT 4: THE PRIOR-ONLY RUN, now actually executed  ----------------------------------
##
## RUN_PRIOR_CHECK was TRUE but the block reading it was commented out, so it never ran. This is the
## same report the posterior gets - population estimands, the full prior ROC curve, correlations,
## covariate slopes, the PPV grid - so prior and posterior are directly comparable.
##
## n_prior_rows subsets FIRST: prior_only bypasses the likelihood entirely, so N buys nothing except
## a bigger generated-quantities pass. The subsample is PPS-weighted, so the population quantities
## stay unbiased.
##
## WHAT TO LOOK AT. Section 2 prints the covariate shift SD per test and slice directly under the
## Se / Sp table. Se_ord / Sp_ord are population-standardised, so every active covariate adds
## sum_k x_k beta_k to the latent predictor and accuracy is averaged over that spread: a shift SD
## near 1.6 drags a nominal Sp of 0.9975 to about 0.93, a shift near 0.4 leaves it at about 0.995.
## If Sp comes back near the stated 0.9975 with a small shift, the priors are wired correctly. If
## it is still low WITH a small shift, the residual is the stochastic-ordering constraint and is
## worth reporting.
##
MODELS_TO_FIT_FOR_PRIOR_PRED_CHECK <- "M6_imperfect_ord"
RUN_PRIOR_CHECK <- T
##
prior_checks <- list()
if (RUN_PRIOR_CHECK) {
      for (model_i in MODELS_TO_FIT_FOR_PRIOR_PRED_CHECK) {
            prior_dir <- file.path(RUN_DIR, paste0(model_i, "_prior"))
            dir.create(prior_dir, recursive = TRUE, showWarnings = FALSE)
            stan_data_subset <- fn_stan_data_for_model( model_i = model_i, 
                                                        use_subset = TRUE)
            stan_data_subset = fn_build_stan_data_real( base = stan_data_subset, 
                                                        model_config = model_i)
            prior_checks[[model_i]] <-  fn_check_prior_accuracy(  mod = mod, 
                                                                  stan_data = fn_build_stan_data_real(stan_data_subset, model_i),
                                                                  label             = model_i,
                                                                  n_chains          = PRIOR_CHECK_CHAINS,
                                                                  n_warmup          = PRIOR_CHECK_WARMUP,
                                                                  n_sampling        = PRIOR_CHECK_SAMPLING,
                                                                  seed              = SEED,
                                                                  output_dir        = prior_dir,
                                                                  threads_per_chain = THREADS_PER_CHAIN,
                                                                  n_prior_rows      = PRIOR_CHECK_ROWS,   ## NULL keeps all 7,403 rows
                                                                  accuracy_window   = NULL,               ## NULL prints every threshold
                                                                  test_labels       = TEST_LABELS,
                                                                  condition_labels  = CONDITION_LABELS)
      }
      saveRDS(prior_checks, file.path(RUN_DIR, "prior_checks.RDS"))
}
##
## -| --------- 4b. Run all the models CONCURRENTLY  -------------------------------------------------------------------
##
##   (1) A CmdStanModel object cannot be exported to a PSOCK worker - it wraps a compiled executable
##       and an environment. The parent compiles once (the `mod` object above) and each worker
##       re-attaches to the SAME current executable using its source path and cached compile
##       options. The parent builds first; workers reject stale files before opening the cache.
##
##   (2) A CmdStanMCMC fit cannot be returned across workers either - it is a handle on CSV files.
##       Each worker therefore summarises and saveRDS's its own fit and returns the summary tibbles
##       plus the CSV paths; the parent re-attaches with as_cmdstan_fit(), which is what the
##       PSIS-LOO section needs. Each model writes to its own output_dir, so nothing collides and
##       the draws are still there afterwards.
##
if (RUN_PARALLEL && length(MODELS_TO_FIT) > 1L) {

      library(foreach)
      library(doParallel)
      library(parallel)
      ##
      n_models   <- length(MODELS_TO_FIT)
      par_chains <- fn_chains_for_parallel(n_models)
      cat(sprintf("\n==== PARALLEL: %d models x %d chains x %d threads = %d of %d cores ====\n",
                  n_models, par_chains, THREADS_PER_CHAIN,
                  n_models * par_chains * THREADS_PER_CHAIN, N_CORES))
      ##
      ## ---- every job built in the PARENT, so the .dta is read once and all workers get identical
      ## data lists and inits:
      ##
      jobs <- lapply(MODELS_TO_FIT, function(mi) {
            n_s   <- fn_sampling_for_model(mi)
            tree  <- fn_treedepth_for_model(mi)
            sd_mi <- fn_stan_data_for_model(mi)          ## honours `subset`, same as the serial path
            fn_reference_coverage(sd_mi, mi, require_coverage = REQUIRE_REFERENCE_COVERAGE && !subset,
                                  output_file = file.path(RUN_DIR, paste0(mi, "_reference_coverage.csv")))
            list(model_i       = mi,
                 stan_data     = sd_mi,
                 init          = fn_make_inits(sd_mi, prev0 = c(0.985, 0.010, 0.004, 0.001)),
                 n_sampling    = n_s,
                 max_treedepth = tree,
                 output_dir    = file.path(RUN_DIR, mi))
      })
      cat(sprintf("  data: N = %d per model (subset = %s)   prevalence prior = %s   ref prior = %s\n",
                  jobs[[1]]$stan_data$N, subset,
                  if (USE_OR_PRIOR) "hierarchical logit-normal + log_OR~N(0,2)" else "Dirichlet",
                  if (!is.null(ALPHA_PRESENT)) "smooth bumps (see fn_print_alpha below)" else "flat"))
      names(jobs) <- MODELS_TO_FIT
      ##
      ## ---- THE PRIORS, ON SCREEN, BEFORE ANY SAMPLING. Every model's alpha vectors and what they imply.
      ##
      for (mi in MODELS_TO_FIT) fn_print_alpha(jobs[[mi]]$stan_data, mi)
      cat("\n")
      for (j in jobs) dir.create(j$output_dir, recursive = TRUE, showWarnings = FALSE)
      ##
      EXE_FILE <- mod$exe_file()
      if (!all(file.exists(EXE_FILE))) stop("file.exists(EXE_FILE) is not TRUE")
      ##
      minimal_env <- list2env(list())
      minimal_env$fn_stan_input     <- fn_stan_input
      minimal_env$jobs              <- jobs
      minimal_env$EXE_FILE          <- EXE_FILE
      minimal_env$STAN_FILE         <- normalizePath(STAN_FILE, mustWork = TRUE)
      minimal_env$MAIN_VARS         <- MAIN_VARS
      minimal_env$OTHER_VARS        <- OTHER_VARS
      minimal_env$par_chains        <- par_chains
      minimal_env$THREADS_PER_CHAIN <- THREADS_PER_CHAIN
      minimal_env$FIT_WARMUP        <- FIT_WARMUP
      minimal_env$FIT_ADAPT_DELTA   <- FIT_ADAPT_DELTA
      minimal_env$FIT_MAX_TREEDEPTH <- FIT_MAX_TREEDEPTH
      minimal_env$SEED              <- SEED
      minimal_env$subset            <- subset
      minimal_env$USE_REDUCE_SUM    <- USE_REDUCE_SUM
      minimal_env$RUN_DIR           <- RUN_DIR
      ##
      cl <- makeCluster(n_models, type = "PSOCK", outfile = "")
      registerDoParallel(cl)
      clusterExport(cl, ls(envir = minimal_env), envir = minimal_env)
      ##
      par_results <- foreach(ii = seq_len(n_models),
                             .errorhandling = "pass") %dopar% {

            tryCatch({

                  require(cmdstanr); require(posterior); require(dplyr)
                  cmdstanr::set_cmdstan_path()
                  ##
                  job   <- jobs[[ii]]
                  ## The parent already compiled this file. The cached source-file path also
                  ## records lowercase stan_threads in CmdStanR 0.8.0; exe_file alone does not.
                  if (!file.exists(STAN_FILE) || !file.exists(EXE_FILE) ||
                      file.mtime(EXE_FILE) < file.mtime(STAN_FILE))
                        stop("Stan source / executable changed; recompile in the parent before launching workers.")
                  mod_w <- cmdstanr::cmdstan_model(stan_file = STAN_FILE, exe_file = EXE_FILE,
                                                   cpp_options = list(stan_threads = TRUE),
                                                   force_recompile = FALSE)
                  if (!all(normalizePath(mod_w$exe_file()) == normalizePath(EXE_FILE))) stop("normalizePath(mod_w$exe_file()) == normalizePath(EXE_FILE) is not TRUE")
                  if (!isTRUE(mod_w$cpp_options()$stan_threads)) stop("isTRUE(mod_w$cpp_options()$stan_threads) is not TRUE")
                  ##
                  t0 <- Sys.time()
                  fit <- mod_w$sample(data              = fn_stan_input(job$stan_data),
                                      output_dir        = job$output_dir,
                                      seed              = SEED,
                                      init              = job$init,
                                      refresh           = 25,
                                      chains            = par_chains,
                                      parallel_chains   = par_chains,
                                      threads_per_chain = THREADS_PER_CHAIN,
                                      iter_warmup       = FIT_WARMUP,
                                      iter_sampling     = job$n_sampling,
                                      max_treedepth     = job$max_treedepth,
                                      adapt_delta       = FIT_ADAPT_DELTA)
                  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
                  ##
                  sm_main  <- fit$summary(variables = MAIN_VARS,
                                          "median", "mean", "sd", ~quantile(.x, c(0.025, 0.975)), "rhat", "ess_bulk")
                  sm <- sm_main
                  ##
                  saveRDS(list(summary = sm, stan_data = job$stan_data, wall_time_min = mins),
                          file = file.path(RUN_DIR, paste0("apms07_fit_Stan_", job$model_i, "subset_", subset, ".RDS")))
                  ##
                  cat(sprintf("  [worker %d] %-22s done in %5.1f min   max rhat %.3f   min ess %.0f\n",
                              ii, job$model_i, mins,
                              max(sm_main$rhat, na.rm = TRUE), min(sm_main$ess_bulk, na.rm = TRUE)))
                  ##
                  list(model_i     = job$model_i,
                       status      = "completed",
                       summary     = sm,
                       stan_data   = job$stan_data,
                       n_sampling  = job$n_sampling,
                       wall_time   = mins,
                       diagnostics = fit$diagnostic_summary(),
                       csv_files   = fit$output_files())

            }, error = function(e) {
                  cat(sprintf("\n  [worker %d] ERROR: %s\n", ii, e$message))
                  list(model_i = jobs[[ii]]$model_i, status = "error", error = e$message)
            })

      }
      ##
      stopCluster(cl)
      gc(reset = TRUE, full = TRUE)
      ##
      ## ---- collect. A model that failed is reported and dropped, never silently skipped.
      ##
      for (r in par_results) {

            if (is.null(r$status) || r$status != "completed") {
                  cat(sprintf("\n  MODEL FAILED: %s - %s\n",
                              if (is.null(r$model_i)) "?" else r$model_i,
                              if (is.null(r$error)) paste(utils::capture.output(print(r)), collapse = " ") else r$error))
                  next
            }
            mi <- r$model_i
            summary_list[[mi]]        <- r$summary
            stan_data_by_model[[mi]]  <- r$stan_data
            wall_time[[mi]]           <- r$wall_time
            n_sampling_by_model[[mi]] <- r$n_sampling
            fits[[mi]]                <- cmdstanr::as_cmdstan_fit(r$csv_files)
            ##
            fit_gate_by_model[[mi]] <- fn_report_fit(model_i = mi, summary_table = r$summary, diagnostics = r$diagnostics,
                          wall_time_minutes = r$wall_time, fit_object = fits[[mi]],
                          stan_data_local = r$stan_data)

      }

} else {
##
## ---- SERIAL path: one model at a time, used when RUN_PARALLEL is FALSE or there is only one model
## to fit. Same reporting as the parallel path, via fn_report_fit().
##
for (model_i in MODELS_TO_FIT) {
  
      FIT_SAMPLING      <- fn_sampling_for_model(model_i)
      FIT_MAX_TREEDEPTH <- fn_treedepth_for_model(model_i)   ## same rule as the parallel path
      ##
      ## Record the actual sampling count - the PSIS-LOO block below builds chain_id
      ## for it; chain IDs for LOO are taken from the saved draws array.
      ##
      n_sampling_by_model[[model_i]] <- FIT_SAMPLING
      ##
      cat("\n\n================================  ", model_i, "  ================================\n")
      cat(sprintf("  config: n_pops = %d, covariate columns = %d, subset = %s, prevalence prior = %s, ref prior = %s\n",
                  n_pops, n_covariates_max, subset,
                  if (USE_OR_PRIOR) "hierarchical logit-normal + log_OR~N(0,2)" else "Dirichlet",
                  if (!is.null(ALPHA_PRESENT)) "smooth bumps (see fn_print_alpha below)" else "flat"))
      ##
      sd_mc <- fn_stan_data_for_model(model_i)      ## honours `subset`, same as the parallel path
      fn_reference_coverage(sd_mc, model_i, require_coverage = REQUIRE_REFERENCE_COVERAGE && !subset,
                            output_file = file.path(RUN_DIR, paste0(model_i, "_reference_coverage.csv")))
      cat(sprintf("  data: N = %d (subset = %s)\n", sd_mc$N, subset))
      fn_print_alpha(sd_mc, model_i)                ## the priors, on screen, before any sampling
      ##
      stan_data_by_model[[model_i]] <- sd_mc
      ##
      ## inits: rare classes, and for the binary-ref models start the refs well separated
      init_mc <- fn_make_inits(sd_mc, prev0 = c(0.985, 0.010, 0.004, 0.001))
      ##
      model_dir <- file.path(RUN_DIR, model_i)
      dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
      t0 <- Sys.time()
      ##
      fits[[model_i]] <- mod$sample(data = fn_stan_input(sd_mc),
                               output_dir = model_dir,
                               seed = SEED,
                               init = init_mc,
                               refresh = 25,
                               chains = FIT_CHAINS,
                               parallel_chains = FIT_CHAINS,
                               threads_per_chain = THREADS_PER_CHAIN,
                               iter_warmup = FIT_WARMUP,
                               iter_sampling = FIT_SAMPLING,
                               adapt_delta = FIT_ADAPT_DELTA,
                               max_treedepth = FIT_MAX_TREEDEPTH)
      ##
      wall_time[[model_i]] <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
      ##
      ## ---- Keep structural summaries as well as reported estimands. Both sets get diagnostics;
      ## absent structural summaries would otherwise break DGM extraction after a successful fit.
      ##
      sm_main  <- fits[[model_i]]$summary(variables = MAIN_VARS,
                                          "median", "mean", "sd", ~quantile(.x, c(0.025, 0.975)), "rhat", "ess_bulk")
      summary_list[[model_i]] <- sm_main
      ##
      ## ---- reporting and the convergence gate: the SAME function the parallel path uses.
      ##
      fit_gate_by_model[[model_i]] <- fn_report_fit(model_i = model_i, summary_table = summary_list[[model_i]],
                    diagnostics = fits[[model_i]]$diagnostic_summary(),
                    wall_time_minutes = wall_time[[model_i]], fit_object = fits[[model_i]],
                    stan_data_local = sd_mc)
      ##
      saveRDS(list(summary = summary_list[[model_i]], 
                   stan_data = sd_mc, 
                   wall_time_min = wall_time[[model_i]]),
              file = file.path(RUN_DIR, paste0("apms07_fit_Stan_", model_i, "subset_", subset, ".RDS")))
      ##
      print( summary_list[[model_i]], n = 600)

}
}
##
print(summary_list[["M6_imperfect_ord"]], n = Inf)
##
## -| --------- 5. Keep failed fits for diagnosis; no required direction of model-ladder change  --------------------------
##
all_summaries <- summary_list
reportable_models <- names(fit_gate_by_model)[unlist(sapply(fit_gate_by_model, function(z) isTRUE(z[["gate_passed"]] == 1)))]
saveRDS(list(summaries = all_summaries, gates = fit_gate_by_model, stan_data_by_model = stan_data_by_model,
             prior_checks = prior_checks, target = ESTIMAND_TARGET, strata = strata_table,
             csv_files = lapply(fits, function(f) f$output_files())), file.path(RUN_DIR, "all_fits_and_diagnostics.RDS"))
if (subset) stop("computational subset complete; all fits / diagnostics saved in ", RUN_DIR,
                 ". Set subset <- FALSE for application / LOO / DGM output.")
summary_list <- summary_list[reportable_models]
if (!length(summary_list)) stop("no model passed the convergence gate; all fits / diagnostics saved in ", RUN_DIR)
cat("\nReference-based weighted estimates are comparators, not lower bounds on latent prevalence.\n",
    "Adding dependence need not lower prevalence. No change can also be an informative result.\n")
##
## -| --------- 5b. THE FULL REPORT, per model  ------------------------------------------------------
##
## Eight sections: population estimands, the full Se / Sp ROC curve at every threshold, the
## per-class correlation matrices, covariate slopes by own-status, cross-loadings, per-group
## prevalence, cutpoints with the ordering check, the PPV grid, and anything still badly behaved.
## Same function the prior-only run uses, so the two are directly comparable.
##
for (model_i in names(summary_list)) {
      fn_print_all_priors(stan_data_by_model[[model_i]], model_i,
                          test_labels = TEST_LABELS, condition_labels = CONDITION_LABELS,
                          show_alpha_vectors = FALSE, run_prevalence_prior_check = FALSE)
      fn_print_all_posteriors(summary_list[[model_i]], stan_data_by_model[[model_i]], model_i,
                              test_labels = TEST_LABELS, condition_labels = CONDITION_LABELS)
}
##
## -| --------- 6. Application table: every fitted model side by side  --------------------------------------------------------
##
fmt3 <- function(g, v, d = 4, scale = 100) sprintf(paste0("%.", d, "f (%.", d, "f, %.", d, "f)"), scale*g(v)$median, scale*g(v)$`2.5%`, scale*g(v)$`97.5%`)
app_tbl <- do.call(rbind, lapply(names(summary_list), function(model_i) {
      g <- function(v) summary_list[[model_i]][summary_list[[model_i]]$variable == v, ]
      data.frame(model      = model_i,
                 target     = ESTIMAND_TARGET,
                 prev_A     = fmt3(g, "prev_A_overall"),
                 prev_B     = fmt3(g, "prev_B_overall"),
                 pi_11      = fmt3(g, "pi_11_overall", 5),
                 Pr_B_g_A   = fmt3(g, "Pr_B_given_A_overall", 3),
                 Pr_A_g_B   = fmt3(g, "Pr_A_given_B_overall", 3),
                 log_OR     = fmt3(g, "log_OR_comorbid_overall", 2, scale = 1),
                 xl_YA_abs  = if (nrow(g("delta_cross_out[1,3]"))) sprintf("%.2f", g("delta_cross_out[1,3]")$median) else "-",
                 xl_YB_abs  = if (nrow(g("delta_cross_out[1,4]"))) sprintf("%.2f", g("delta_cross_out[1,4]")$median) else "-",
                 Om34_c1    = sprintf("%.2f", g("Omega[1,3,4]")$median),
                 max_rhat   = sprintf("%.3f", max(summary_list[[model_i]]$rhat, na.rm = TRUE)),
                 min_ess    = sprintf("%.0f", min(summary_list[[model_i]]$ess_bulk, na.rm = TRUE)),
                 mins       = sprintf("%.1f", wall_time[[model_i]]),
                 stringsAsFactors = FALSE)
}))
cat("\n==== APPLICATION: APMS 2007, all models ====\n")
print(app_tbl, row.names = FALSE, right = FALSE)
##
## ---- LOO-IC per model (PSIS-LOO on the MARGINAL log_lik). M3/M4 vs M5-M10 are not strictly the same
## data (binary vs ordinal reference columns), so compare within {M3, M4, M5} and within {M6-M10}.
##
library(loo)
loo_by_model <- list()
for (model_i in reportable_models) {
      ll_array <- fits[[model_i]]$draws("log_lik", format = "draws_array")
      ll <- posterior::as_draws_matrix(ll_array)
      if (all(ll == 0)) next
      n_s <- dim(ll_array)[1]; n_ch <- dim(ll_array)[2]
      r_eff <- loo::relative_eff(exp(ll), chain_id = rep(seq_len(n_ch), each = n_s))
      loo_by_model[[model_i]] <- loo::loo(ll, r_eff = r_eff)
      cat(sprintf("  %-22s elpd_loo %9.1f (se %5.1f)   p_loo %6.1f   k-hat > 0.7: %d / %d\n", model_i,
                  loo_by_model[[model_i]]$estimates["elpd_loo", "Estimate"], loo_by_model[[model_i]]$estimates["elpd_loo", "SE"],
                  loo_by_model[[model_i]]$estimates["p_loo", "Estimate"],
                  sum(loo::pareto_k_values(loo_by_model[[model_i]]) > 0.7), stan_data_by_model[[model_i]]$N))
}
if (length(loo_by_model) > 1) {
      ord_models <- intersect(c("M6_imperfect_ord", "M7_crossload_A", "M8_crossload_B", "M9_crossload_screens", "M10_crossload_all"), names(loo_by_model))
      if (length(ord_models) > 1) { cat("\n---- loo_compare, ordinal-reference models ----\n"); print(loo::loo_compare(loo_by_model[ord_models])) }
      bin_models <- intersect(c("M3_perfect_CI", "M4_perfect_dep", "M5_imperfect_bin"), names(loo_by_model))
      if (length(bin_models) > 1) { cat("\n---- loo_compare, binary-reference models ----\n"); print(loo::loo_compare(loo_by_model[bin_models])) }
}
##
## -| --------- 7. Posterior medians -> DGM arguments, one set per model (M6-M10 are the ones simulated from)  -----------------
##
fn_extract_DGM_params <- function(model_i) {

      sm <- summary_list[[model_i]]; sd <- stan_data_by_model[[model_i]]
      med <- function(v) { s <- sm[grepl(paste0("^", v), sm$variable), ]; structure(s$median, names = s$variable) }
      n_thr_mc <- sd$n_thr_per_ord_test

      ## The current one-population simulator combines overall class shares with anchor cutpoints.
      ## This is an approximation when stratum shifts are nonzero; it does not recreate APMS or
      ## validate selection assumptions. The full fitted design is retained in the returned list:
      pi_med <- c(pi_00 = sm$median[sm$variable == "pi_00_overall"],
                  pi_10 = sm$median[sm$variable == "pi_10_overall"],
                  pi_01 = sm$median[sm$variable == "pi_01_overall"],
                  pi_11 = sm$median[sm$variable == "pi_11_overall"])
      pi_med <- pi_med / sum(pi_med)
      prev_A <- pi_med[["pi_11"]] + pi_med[["pi_10"]]
      prev_B <- pi_med[["pi_11"]] + pi_med[["pi_01"]]

      ## beta_own_out[s, t] and delta_cross_out[s, t]: 2 x 4 each
      beta_own_med    <- matrix(NA_real_, 2, n_tests)
      delta_cross_med <- matrix(NA_real_, 2, n_tests)
      for (s in 1:2) for (tt in 1:n_tests) {
            beta_own_med[s, tt]    <- sm$median[sm$variable == sprintf("beta_own_out[%d,%d]", s, tt)]
            delta_cross_med[s, tt] <- sm$median[sm$variable == sprintf("delta_cross_out[%d,%d]", s, tt)]
      }
      simulable <- sd$n_ordinal_tests == 4L

      ## cutpoints C_vec_out[s, k], split by test (ordinal tests only):
      C_true <- vector("list", 2L)
      for (s in 1:2) {
            C_flat <- sapply(seq_len(sum(n_thr_mc)), function(k)
                             sm$median[sm$variable == sprintf("C_vec_out[%d,%d]", s, k)])
            C_true[[s]] <- split(C_flat, rep(seq_along(n_thr_mc), n_thr_mc))
      }
      names(C_true) <- c("absent", "present")

      ## class-specific correlation matrices, nearPD-projected:
      Omega_list_med <- lapply(1:n_class, function(cc) {
            Om <- matrix(NA_real_, n_tests, n_tests)
            for (i in 1:n_tests) for (j in 1:n_tests)
                  Om[i, j] <- sm$median[sm$variable == sprintf("Omega[%d,%d,%d]", cc, i, j)]
            Om <- (Om + t(Om)) / 2
            as.matrix(Matrix::nearPD(Om, corr = TRUE)$mat)
      })
      names(Omega_list_med) <- c("00", "10", "01", "11")

      list(
            model = model_i,
            simulable = simulable,
            single_population_approximation = sd$n_pops > 1L || any(sd$n_covs_per_outcome > 0L) || sd$n_prevalence_covariates > 0L,
            parameter_summary_approximation = TRUE,     ## componentwise posterior medians are not one joint draw
            fitted_stratum_design = list(pop_weight = sd$pop_weight, standardisation_index = sd$standardisation_index,
                                          standardisation_weight = sd$standardisation_weight,
                                          covariate_posterior_medians = med("beta_cov_by_own_status"),
                                          prevalence_posterior_medians = med("beta_prevalence"),
                                          stan_data = sd),
            true_prev_A = prev_A,
            true_prev_B = prev_B,
            true_Pr_B_given_A = pi_med[["pi_11"]] / prev_A,
            n_cat_per_ord_test = sd$n_cat_per_ord_test,
            ref_thr_cat = unname(ref_thr_cat),
            scr_thr_cat = unname(scr_thr_cat),
            beta_own_true = beta_own_med,
            delta_cross_true = delta_cross_med,          ## FITTED - this is what makes each arm's truth its model's estimate
            C_true = C_true,
            Omega_list = Omega_list_med,
            verification = "two_phase",
            ver_target_n = sum(both),
            sel_by_smax_empirical = sel_by_smax,
            source = sprintf("APMS 2007 (UKDS SN 6379), model %s, posterior medians", model_i),
            collapsing = "none - category = raw score + 1",
            seed = SEED
      )
}
##
DGM_params_by_model <- lapply(names(summary_list), fn_extract_DGM_params)
names(DGM_params_by_model) <- names(summary_list)
##
saveRDS(list(DGM_params_by_model = DGM_params_by_model,
             loo_by_model = loo_by_model,
             summaries = summary_list,
             gates = fit_gate_by_model, prior_checks = prior_checks,
             target = ESTIMAND_TARGET, phase_one_weight_var = PHASE_ONE_WEIGHT_VAR,
             strata = strata_table, design_weighted = DESIGN_WEIGHTED, run_dir = RUN_DIR,
             stan_data_by_model = stan_data_by_model,
             app_tbl = app_tbl,
             wall_time = wall_time),
        file = OUT_RDS)
cat("\n==== written:", OUT_RDS, "  (DGM params for:", paste(names(DGM_params_by_model), collapse = ", "), ") ====\n")


