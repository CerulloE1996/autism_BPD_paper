# autism_BPD_paper

Code, figures and summary tables for the companion methodological and applied papers on co-morbidity latent class
multivariate ordinal probit (CLC-MVOP) modelling of autism and borderline personality disorder (BPD) in the Adult
Psychiatric Morbidity Survey 2007 (APMS 2007). The four tests (ADOS-4, SCID-II, AQ-20 and the BPD screen) are modelled
with CLC-MVOP models fitted using [BayesMVP](https://github.com/CerulloE1996/BayesMVP) (an extension of
[NicoStan](https://github.com/CerulloE1996/NicoStan), see https://cerulloe1996.github.io/NicoStan/).

## Data

The APMS 2007 data are not included. They are available from the UK Data Service (Study Number 6379), on application.
The scripts read the archive file `apms07arch.dta` from the paper's folder.

The saved model fits are not included either, because they contain the participants' covariates. The scripts for the tables and
figures of the APMS analysis read them from `real_APMS_CLC_MVOP_fits/`, and `R_run_APMS_CLC_real_data_BayesMVP.R` reads one
of them for its starting values.

## Files

Data and model fits:

- `R_bridge_APMS_2007.R`: reads the APMS 2007 archive and builds the data, covariates and priors of the latent class
  models. It sources `R_bridge_covariates_v2.R` (the accuracy and prevalence covariates and their missing indicators),
  which sources `R_covariates_expanded.R` (the expanded 11-covariate set).
- `R_run_APMS_CLC_real_data_BayesMVP.R`: fits each CLC-MVOP model to the APMS 2007 data and computes its marginal LOO.
  Configured via the named R list `inputs_of_this_fit` (with upper-case keys) before sourcing in the project directory.
- `R_run_APMS_CLC_prior_only_check.R`: prior-only fits, to check the marginal Se / Sp priors. Run by sourcing the script
  in the project directory after setting `inputs_of_this_fit` to a named R list with 6 keys (`config_name`, `corr_mode`,
  `output_dir`, `n_burnin`, `n_iter`, and `seed`).
- `R_run_APMS_CLC_locked_priors_BayesMVP.R`: locked-prior fits (full or prior-only). Run by sourcing in the project
  directory after setting `inputs_of_this_fit` to a named R list with 10 required keys (`prior_set_name`, `corr_mode`,
  `use_label_constraint`, `prior_only`, `output_dir`, `n_chains_burnin`, `n_chains_sampling`, `n_burnin`, `n_iter`,
  and `seed`).
- `R_fn_build_locked_APMS_4_prior_sets.R`: the prior sets.
- `R_fn_sim_4class_joint_LC_MVOP_data.R`, `R_fn_put_a_CLC_fit_in_the_original_test_order.R`,
  `R_locked_APMS_middle_bands.R`, `R_min_ESS_over_the_clinical_bands_and_the_prevalences.R`: functions used by the
  fits.

Tables and figures (outputs in `paper_tables_of_the_locked_baseline/` and `sensitivity_fits_of_LOO_1/`):

- `R_table_the_posteriors_of_the_best_CLC_fits_side_by_side.R`
- `R_table_the_nonzero_accuracy_covariates_of_the_best_CLC_fits.R`
- `R_table_the_prevalence_covariate_odds_ratios_of_the_best_CLC_fits.R`
- `R_table_the_sensitivity_fits_of_LOO_1.R`
- `R_figure_1_latent_prevalence_and_comorbidity_across_the_models.R`
- `R_figure_2_ROC_curves_of_the_4_tests.R`
- `R_figure_3_cross_condition_specificity_collapse.R`
- `R_figure_4_latent_prevalence_odds_ratios_and_test_accuracy_shifts.R`
- `R_figure_5_marginal_LOO_comparison_of_the_models.R`
- `sensitivity_fits_of_LOO_1/LOO_of_the_pooled_covariate_effects_fits.tsv` and
  `sensitivity_fits_of_LOO_1/clinical_estimates_of_the_pooled_covariate_effects_fits.tsv`: the exact re-LOO and the clinical-band
  estimates of the fits with partially pooled covariate effects (their table, and the two
  `APMS_marginal_pooling_*.pdf` figures drawn by `R_figure_5_marginal_LOO_comparison_of_the_models.R`).
- `R_prove_the_marginal_LOO_of_BayesMVP_matches_Stan.R`, `R_fn_sim_bin_COVID_19_LC_MVP_data.R`,
  `R_fn_sim_mixed_bin_ord_LC_MVOP_data.R`: verifies BayesMVP marginal LOO against Stan.

Simulation study (summary CSVs and figures in `sim_study_CLC_MVOP_LKJ3_3_final/`):

- `settings_of_the_CLC_MVOP_sim_study_every_cell_on_the_local_HPC.R` and
  `sim_study_CLC_MVOP_LKJ3_3_final/override_settings_for_LKJ3_3_final.R`: the settings of every cell (the tracked files
  retain the initial-stage `MCSE_target = 0.50` and `min_runs_needed = 30`; the published 312-cell final results used a
  separate `CLC_SIM_SETTINGS_FILE` override targeting at most `0.25` percentage points for the largest of the three
  parameter-group jackknife MCSEs, covering clinical-band Se, clinical-band Sp, and prevalences, with no fixed minimum
  replicate count).
- `make_the_CLC_DGMs_with_no_calibration_and_check_them_by_simulating.R`: the data-generating models, from the real
  fits.
- `CLC_MVOP_run_sims.R`, `CLC_MVOP_sim_helpers.R`, `R_fn_simulate_CLC_MVOP_data.R`,
  `CLC_MVOP_set_the_sampling_iterations_of_every_cell_from_the_pilot.R`: the simulation runner and its functions.
- `R_table_the_CLC_MVOP_sim_results_for_the_paper.R`: compiles the cell-level summary CSVs and LaTeX tables
  in `sim_study_CLC_MVOP_LKJ3_3_final/` (the six summary PNG figures `Sim_study_RMSE_*.png`, `Sim_study_Bias_*.png`,
  and `Sim_study_Coverage_*.png` are also stored in `sim_study_CLC_MVOP_LKJ3_3_final/`).

## Author

Enzo Cerullo
