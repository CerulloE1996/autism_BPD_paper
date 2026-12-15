# ============================================================================================================
# Main Execution Script for the CLC-MVOP Simulation Study (MetaOrdDTA's MetaOrdDTA_run_sims_ALICE.R, adapted to the CLC-MVOP)
# ============================================================================================================
##
## Every cell: DGM x N x verification fraction x fitted model x prior set (the tables of the settings file). Each cell first runs
## its pilot (n_pilot_seeds seeds at n_iter_of_the_pilot iterations); from its pilot, as MetaOrdDTA's
## set_the_sampling_iterations_of_every_cell_from_the_pilot.R, the cell's own iterations (fn_settings_of_a_cell_from_its_pilot),
## or, with more than max_share_dropped of its pilot fits dropped (R-hat or divergence), its pilot again at the fixing sampler
## settings (adapt_delta 0.95, learning rate 0.025). Then its main run, one cell at a time, its seeds handed to the workers one at a
## time until its MCSE target is met (check_MCSE_status_CLC); a cell with more than 10% of its fits dropped (from 30 on) goes back
## to its pilot at the fixing settings, once; still over 10% there, it must be fixed and starts no more fits. Every decision is
## written to the cells table (settings_of_every_cell_of_the_CLC_MVOP_sim.csv in the output folder), so a run that stops carries on
## from there when it is started again; a seed already fitted is never fitted again.
##
## ---- The settings of this run: ONE file, named by CLC_SIM_SETTINGS_FILE in the environment. Every setting below is written out in
##      that file; none has a value here, and the program stops if one is missing or one too many is given.
##
## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( CLC_SIM_SETTINGS_FILE = NULL,
                        CLC_SIM_OUTPUT_DIR = NULL,
                        CLC_SIM_DGMS = NULL,
                        CLC_SIM_MODELS = NULL,
                        CLC_SIM_NS = NULL,
                        CLC_SIM_PRIOR_SETS = NULL,
                        CLC_SIM_PARTS = NULL,
                        CLC_SIM_CELL_RANGE = NULL,
                        CLC_SIM_ONE_PROCESS_PER_CELL = NULL,
                        CLC_SIM_N_THREADS = NULL,
                        CLC_SIM_PORT_START = NULL,
                        CLC_SIM_PILOTS_ONLY = NULL)
}

settings_file_of_this_run <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_SETTINGS_FILE"]])) inputs[["CLC_SIM_SETTINGS_FILE"]] else (""))
if (!(nchar(settings_file_of_this_run) > 0)) stop("CLC_SIM_SETTINGS_FILE is not set")
if (!all(file.exists(settings_file_of_this_run))) stop("file.exists(settings_file_of_this_run) is not TRUE")
sim_settings <- list2env(list())
source(settings_file_of_this_run, local = sim_settings)
sim_settings <- as.list(sim_settings)
names_of_the_settings <- c("script_dir_use", "rscript_path", "n_threads", "n_chains_per_worker", "port_start",
                           "table_of_the_DGMs", "sample_sizes", "verification_fractions", "verification_fractions_with_no_top_up", "scale_of_the_APMS_probability", "n_copies_of_the_population_for_the_top_up",
                           "table_of_the_models", "table_of_the_prior_sets", "settings_of_every_fit",
                           "n_pilot_seeds", "n_iter_of_the_pilot", "adapt_delta_first", "learning_rate_first",
                           "adapt_delta_of_the_fix", "learning_rate_of_the_fix", "max_share_dropped",
                           "max_n_iter", "min_ESS_aimed_at_of_each_N", "max_Rhat", "max_percent_divergent",
                           "MCSE_target", "min_runs_needed", "first_seed_of_the_main_run", "n_seeds_per_cell")
if (!setequal(names(sim_settings), names_of_the_settings)) {
      stop("settings missing from the settings file: ", paste(setdiff(names_of_the_settings, names(sim_settings)), collapse = ", "),
           "; settings it should not have: ", paste(setdiff(names(sim_settings), names_of_the_settings), collapse = ", "))
}
if (!(sim_settings$max_n_iter <= 10000)) stop("max_n_iter is over 10000")
if (!(sim_settings$n_iter_of_the_pilot <= 1000)) stop("n_iter_of_the_pilot is over 1000")
print(sim_settings)
##
## ============================================================================================================
## ---- Parallel execution
## ============================================================================================================
{
    require(parallel)
    require(doParallel)
    require(foreach)
}
##
script_dir_use <- sim_settings$script_dir_use
output_dir <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_OUTPUT_DIR"]])) inputs[["CLC_SIM_OUTPUT_DIR"]] else (file.path(script_dir_use, "sim_study_CLC_MVOP")))
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
source(file.path(script_dir_use, "R_fn_simulate_CLC_MVOP_data.R"))
source(file.path(script_dir_use, "CLC_MVOP_sim_helpers.R"))
##
## ---- Every DGM, made once (its parameters, true values and top-up probabilities), then read by every worker
##
file_of_the_DGMs <- file.path(output_dir, "DGMs_of_the_CLC_MVOP_sim_study.rds")
## (made again when the settings file's DGMs, their files, the verification fractions or the scale differ from the file's)
DGMs_made_with_these_settings <- FALSE
if (file.exists(file_of_the_DGMs)) {
      DGMs <- readRDS(file_of_the_DGMs)
      ## (the file is checked on the DGMs this run fits, CLC_SIM_DGMS, else every DGM of the settings: a file that holds them as the
      ##  settings make them is this run's file, whatever other DGMs it holds or does not hold yet)
      names_of_the_DGMs_of_this_run <- if ((if (exists("inputs") && !is.null(inputs[["CLC_SIM_DGMS"]])) inputs[["CLC_SIM_DGMS"]] else ("")) != "") strsplit(gsub(" ", "", (if (exists("inputs") && !is.null(inputs[["CLC_SIM_DGMS"]])) inputs[["CLC_SIM_DGMS"]] else (""))), ",")[[1]] else sim_settings$table_of_the_DGMs$name
      rows_of_this_run <- sim_settings$table_of_the_DGMs[sim_settings$table_of_the_DGMs$name %in% names_of_the_DGMs_of_this_run, ]
      DGMs_made_with_these_settings <- all(rows_of_this_run$name %in% names(DGMs$by_DGM)) &&
                                       identical(as.character(sapply(DGMs$by_DGM[rows_of_this_run$name], function(d) d$DGM_file)), rows_of_this_run$DGM_file) &&
                                       identical(as.character(sapply(DGMs$by_DGM[rows_of_this_run$name], function(d) d$fit_file)), rows_of_this_run$fit_file) &&
                                       isTRUE(all.equal(DGMs$scale_of_the_APMS_probability, sim_settings$scale_of_the_APMS_probability)) &&
                                       all(sapply(DGMs$by_DGM[rows_of_this_run$name], function(d) isTRUE(all.equal(d$top_up$verification_fraction, sim_settings$verification_fractions))))
      ## (a level with no top-up has a top-up probability of exactly 0 in the file: a file whose level carries the same label but
      ##  was made with a top-up is not this run's file)
      for (name_of_the_DGM in intersect(rows_of_this_run$name, names(DGMs$by_DGM))) {
            top_up_of_the_file <- DGMs$by_DGM[[name_of_the_DGM]]$top_up
            for (fraction_with_no_top_up in sim_settings$verification_fractions_with_no_top_up) {
                  at_this_fraction <- which(top_up_of_the_file$verification_fraction == fraction_with_no_top_up)
                  if (length(at_this_fraction) != 1L ||
                      !isTRUE(top_up_of_the_file$top_up_probability[at_this_fraction] == 0)) {
                        DGMs_made_with_these_settings <- FALSE
                  }
            }
      }
      if (!DGMs_made_with_these_settings) cat(file_of_the_DGMs, "does not match the requested settings\n")
}
if (!DGMs_made_with_these_settings) {
      DGMs <- fn_build_the_DGMs_of_the_sim_study( table_of_the_DGMs = sim_settings$table_of_the_DGMs,
                                                  verification_fractions = sim_settings$verification_fractions,
                                                  verification_fractions_with_no_top_up = sim_settings$verification_fractions_with_no_top_up,
                                                  scale_of_the_APMS_probability = sim_settings$scale_of_the_APMS_probability,
                                                  n_copies_of_the_population_for_the_top_up = sim_settings$n_copies_of_the_population_for_the_top_up,
                                                  script_dir_use = script_dir_use,
                                                  file_of_the_DGMs = file_of_the_DGMs)
}
for (name_of_the_DGM in names(DGMs$by_DGM)) {
      write.csv(data.frame(estimand = names(DGMs$by_DGM[[name_of_the_DGM]]$truth), truth = as.numeric(DGMs$by_DGM[[name_of_the_DGM]]$truth)),
                file.path(output_dir, paste0("true_values_of_", name_of_the_DGM, ".csv")), row.names = FALSE)
}
##
## ---- The cells, and the table of their stage and settings (made once, then read and carried on)
##
cells <- expand.grid(prior_set = sim_settings$table_of_the_prior_sets$prior_set,
                     model = sim_settings$table_of_the_models$model,
                     verification = sim_settings$verification_fractions,
                     N = sim_settings$sample_sizes,
                     DGM = sim_settings$table_of_the_DGMs$name,
                     stringsAsFactors = FALSE)
cells <- cells[, c("DGM", "N", "verification", "model", "prior_set")]
cells <- merge(cells, sim_settings$table_of_the_models, by = "model", sort = FALSE)
## (each model only on its own DGM, or on each DGM of its comma-separated list)
keep <- logical(nrow(cells))
for (i in seq_len(nrow(cells))) keep[i] <- cells$DGM[i] %in% strsplit(cells$DGM_of_the_model[i], ",")[[1]]
cells <- cells[keep, ]
cells <- merge(cells, sim_settings$table_of_the_prior_sets, by = "prior_set", sort = FALSE)
## (the clinical priors of a cell are exactly those of the real fit its DGM was drawn from, and the fit is checked against that fit)
is_clin <- cells$prior_set == "clin"
cells$fit_of_the_prior_set[is_clin] <- sim_settings$table_of_the_DGMs$fit_file[match(cells$DGM[is_clin], sim_settings$table_of_the_DGMs$name)]
## (likewise the weak priors of a cell are those of the weak-set real fit of the same model, when the settings name one per DGM in
##  the column weak_fit_file of table_of_the_DGMs; else the weak prior set's one fit)
if ("weak_fit_file" %in% names(sim_settings$table_of_the_DGMs)) {
      is_weak <- cells$prior_set == "weak"
      cells$fit_of_the_prior_set[is_weak] <- sim_settings$table_of_the_DGMs$weak_fit_file[match(cells$DGM[is_weak], sim_settings$table_of_the_DGMs$name)]
}
## (a model whose own prior fits the settings name in table_of_the_models, columns fit_of_the_clin_priors and fit_of_the_weak_priors,
##  takes those: the 2LC models, whose correlation prior is read from a real fit with separate correlations)
if (all(c("fit_of_the_clin_priors", "fit_of_the_weak_priors") %in% names(cells))) {
      own <- is_clin & !is.na(cells$fit_of_the_clin_priors)
      cells$fit_of_the_prior_set[own] <- cells$fit_of_the_clin_priors[own]
      own <- (cells$prior_set == "weak") & !is.na(cells$fit_of_the_weak_priors)
      cells$fit_of_the_prior_set[own] <- cells$fit_of_the_weak_priors[own]
}
## (every CLC fit with the four tests ordinal is fitted in the test order of the real fit its DGM was drawn from, the same order
##  for every seed, not the order each fit's short pre-burnin estimates)
test_order_of_each_DGM <- sapply(sim_settings$table_of_the_DGMs$fit_file, function(f) paste(readRDS(file.path(script_dir_use, "real_APMS_CLC_MVOP_fits", f))$test_perm, collapse = ","))
in_the_DGM_order <- (cells$runner == "CLC") & (cells$tests_of_the_ordinal_slots == "1,2,3,4")
cells$settings_of_the_model[in_the_DGM_order] <- paste0(cells$settings_of_the_model[in_the_DGM_order], " APMS_TEST_ORDER_OF_THE_DGM=",
                                                        test_order_of_each_DGM[match(cells$DGM[in_the_DGM_order], sim_settings$table_of_the_DGMs$name)])
cells <- cells[order(match(cells$DGM, sim_settings$table_of_the_DGMs$name), cells$N, cells$verification,
                     match(cells$model, sim_settings$table_of_the_models$model), match(cells$prior_set, sim_settings$table_of_the_prior_sets$prior_set)), ]
cells$cell <- sprintf("%s_N%d_V%d_%s_%s", cells$DGM, cells$N, round(100 * cells$verification), cells$model, cells$prior_set)
rownames(cells) <- cells$cell
models_env <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_MODELS"]])) inputs[["CLC_SIM_MODELS"]] else (""))
shard_suffix <- ""
if (((models_env) != "")) {
      wanted_models <- gsub("^\\s+|\\s+$", "", strsplit(models_env, ",")[[1]])
      bad_models <- setdiff(wanted_models, unique(cells$model))
      if (length(bad_models) > 0L) stop(paste0("Invalid CLC_SIM_MODELS: ", paste(bad_models, collapse = ", ")))
      cells <- cells[cells$model %in% wanted_models, , drop = FALSE]
      shard_suffix <- paste0(shard_suffix, "_models_", paste(wanted_models, collapse = "_"))
      cat(sprintf("Model-filtered run: %s (%d cells)\n", paste(wanted_models, collapse = ","), nrow(cells)))
}
dgms_env <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_DGMS"]])) inputs[["CLC_SIM_DGMS"]] else (""))
if (((dgms_env) != "")) {
      wanted_dgms <- gsub("^\\s+|\\s+$", "", strsplit(dgms_env, ",")[[1]])
      bad_dgms <- setdiff(wanted_dgms, unique(cells$DGM))
      if (length(bad_dgms) > 0L) stop(paste0("Invalid CLC_SIM_DGMS: ", paste(bad_dgms, collapse = ", ")))
      cells <- cells[cells$DGM %in% wanted_dgms, , drop = FALSE]
      shard_suffix <- paste0(shard_suffix, "_dgms_", paste(wanted_dgms, collapse = "_"))
      cat(sprintf("DGM-filtered run: %s (%d cells)\n", paste(wanted_dgms, collapse = ","), nrow(cells)))
}
ns_env <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_NS"]])) inputs[["CLC_SIM_NS"]] else (""))
if (((ns_env) != "")) {
      wanted_ns <- as.integer(gsub("^\\s+|\\s+$", "", strsplit(ns_env, ",")[[1]]))
      bad_ns <- setdiff(wanted_ns, unique(as.integer(cells$N)))
      if (any(is.na(wanted_ns)) || (length(bad_ns) > 0L)) stop(paste0("Invalid CLC_SIM_NS: ", ns_env))
      cells <- cells[as.integer(cells$N) %in% wanted_ns, , drop = FALSE]
      shard_suffix <- paste0(shard_suffix, "_Ns_", paste(wanted_ns, collapse = "_"))
      cat(sprintf("N-filtered run: %s (%d cells)\n", paste(wanted_ns, collapse = ","), nrow(cells)))
}
prior_sets_env <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_PRIOR_SETS"]])) inputs[["CLC_SIM_PRIOR_SETS"]] else (""))
if (prior_sets_env != "") {
      wanted_prior_sets <- strsplit(prior_sets_env, ",")[[1]]
      if (!all(wanted_prior_sets %in% cells$prior_set)) stop(paste0("Invalid CLC_SIM_PRIOR_SETS: ", prior_sets_env))
      cells <- cells[cells$prior_set %in% wanted_prior_sets, , drop = FALSE]
      shard_suffix <- paste0(shard_suffix, "_priors_", paste(wanted_prior_sets, collapse = "_"))
      cat(sprintf("Prior-set-filtered run: %s (%d cells)\n", paste(wanted_prior_sets, collapse = ","), nrow(cells)))
}
## ---- CLC_SIM_PARTS: several "DGMs:models:Ns" parts in one queue of cells ("+" between parts, "," inside a field), so that a lane's
##      next part starts on the threads its earlier parts' finished cells free, never after the slowest cell of the part before it
parts_env <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_PARTS"]])) inputs[["CLC_SIM_PARTS"]] else (""))
if (parts_env != "") {
      parts <- strsplit(strsplit(parts_env, "+", fixed = TRUE)[[1]], ":", fixed = TRUE)
      keep <- rep(FALSE, nrow(cells))
      for (part in parts) {
            keep <- keep | ((cells$DGM %in% strsplit(part[1], ",")[[1]]) & (cells$model %in% strsplit(part[2], ",")[[1]]) &
                            (as.integer(cells$N) %in% as.integer(strsplit(part[3], ",")[[1]])))
      }
      cells <- cells[keep, , drop = FALSE]
      shard_suffix <- paste0(shard_suffix, "_parts_", gsub("[^A-Za-z0-9]+", "_", gsub("CLC_", "", parts_env)))
      cat(sprintf("Part-filtered run: %s (%d cells)\n", parts_env, nrow(cells)))
}
cell_range_env <- (if (exists("inputs") && !is.null(inputs[["CLC_SIM_CELL_RANGE"]])) inputs[["CLC_SIM_CELL_RANGE"]] else (""))
if (((cell_range_env) != "")) {
      bounds <- as.integer(strsplit(cell_range_env, ":")[[1]])
      if ((length(bounds) != 2L) || any(is.na(bounds)) || (bounds[1] < 1L) || (bounds[2] > nrow(cells)) || (bounds[1] > bounds[2])) {
            stop(paste0("Invalid CLC_SIM_CELL_RANGE: ", cell_range_env, " (total cells = ", nrow(cells), ")"))
      }
      cells <- cells[bounds[1]:bounds[2], , drop = FALSE]
      shard_suffix <- paste0(shard_suffix, sprintf("_cells_%d_%d", bounds[1], bounds[2]))
      cat(sprintf("Sharded run: cells %d..%d (%d cells)\n", bounds[1], bounds[2], nrow(cells)))
}
## ---- CLC_SIM_ONE_PROCESS_PER_CELL=1: one driver per cell, all at once, each with its share of the threads and its own ports, so
##      that each cell goes from its own pilots to its own main run without waiting for the pilots of the other cells
if (((if (exists("inputs") && !is.null(inputs[["CLC_SIM_ONE_PROCESS_PER_CELL"]])) inputs[["CLC_SIM_ONE_PROCESS_PER_CELL"]] else ("0")) == "1") && (cell_range_env == "") && (nrow(cells) > 1L)) {
      ## (each driver gets at least one fit's chains; with more cells than the threads give drivers, e.g. 96 cells on 52 threads, the cells
      ##  queue and the next one starts as soon as any driver ends, so no thread waits for another cell's slowest fit)
      n_threads_of_the_run <- as.integer((if (exists("inputs") && !is.null(inputs[["CLC_SIM_N_THREADS"]])) inputs[["CLC_SIM_N_THREADS"]] else ("")))
      n_threads_of_each_cell <- max(sim_settings$n_chains_per_worker, floor(n_threads_of_the_run / nrow(cells)))
      n_drivers_at_once <- max(1L, floor(n_threads_of_the_run / n_threads_of_each_cell))
      port_start_of_the_run <- as.integer((if (exists("inputs") && !is.null(inputs[["CLC_SIM_PORT_START"]])) inputs[["CLC_SIM_PORT_START"]] else ("11800")))
      cat(sprintf("%d cells, %d drivers at once, %d threads each\n", nrow(cells), n_drivers_at_once, n_threads_of_each_cell))
      fn_run_the_driver_of_a_cell <- function(i) {
            env_of_the_cell <- c(sprintf("CLC_SIM_CELL_RANGE=%d:%d", i, i), sprintf("CLC_SIM_N_THREADS=%d", n_threads_of_each_cell),
                                 sprintf("CLC_SIM_PORT_START=%d", port_start_of_the_run + 200L * (i - 1L)), "CLC_SIM_ONE_PROCESS_PER_CELL=0")
            log_of_the_cell <- file.path(output_dir, sprintf("log_of_the_driver_of_cell_%d_%s.txt", i, cells$cell[i]))
            cat(sprintf("cell %d (%s): its own driver, %d threads, log %s\n", i, cells$cell[i], n_threads_of_each_cell, log_of_the_cell))
            system2(sim_settings$rscript_path, file.path(script_dir_use, "CLC_MVOP_run_sims.R"), stdout = log_of_the_cell, stderr = log_of_the_cell,
                    env = env_of_the_cell)
      }
      parallel::mclapply(seq_len(nrow(cells)), fn_run_the_driver_of_a_cell, mc.cores = n_drivers_at_once, mc.preschedule = FALSE)
      cat("every cell's driver has ended\n")
      q(save = "no")
}
file_of_the_cells_table <-file.path(output_dir, paste0("settings_of_every_cell_of_the_CLC_MVOP_sim", shard_suffix, ".csv"))
if (file.exists(file_of_the_cells_table)) {
      cells_table <- read.csv(file_of_the_cells_table, stringsAsFactors = FALSE)
      new_cells <- setdiff(cells$cell, cells_table$cell)
} else {
      cells_table <- NULL
      new_cells <- cells$cell
}
if (length(new_cells) > 0) {
      cells_table <- rbind(cells_table, data.frame(cell = new_cells, stage = "pilot", n_iter = sim_settings$n_iter_of_the_pilot,
                                                   adapt_delta = sim_settings$adapt_delta_first, learning_rate = sim_settings$learning_rate_first,
                                                   pilot_fits = NA, pilot_dropped = NA, kept_fits = NA, fits = NA, MCSE = NA, note = "", stringsAsFactors = FALSE))
}
rownames(cells_table) <- cells_table$cell
write.csv(cells_table, file_of_the_cells_table, row.names = FALSE)
##
## (the name of a cell's files at its settings: the pilot's, or the main run's at its iterations)
fn_file_name_string <- function(cell, stage, n_iter, adapt_delta, learning_rate) {
      return(sprintf("%s%s_it%d_AD%.2f_LR%s", if (stage == "pilot") "pilot_" else "", cell, n_iter, adapt_delta, format(learning_rate)))
}
##
## (a free port for the workers, never one another program holds)
fn_no_socket <- function(condition) NULL
##
## ---- Run a list of seeds (each one a cell, a seed and the cell's settings) on the workers, each handed out when a worker is free;
##      a seed whose cell's MCSE target is met (or that must be fixed) returns at once
##
fn_run_the_seeds_on_the_workers <- function(jobs, name_of_the_log) {

      for (fns in unique(sapply(jobs, function(job) job$file_name_string))) {
            file_of_the_gate_log <- file.path(output_dir, paste0("gate_of_every_fit_", fns, ".csv"))
            if (!file.exists(file_of_the_gate_log)) {
                  writeLines(paste0("\"", c("seed", "min_ESS", "min_ESS_threshold", "n_divergent", "n_transitions", "percent_divergent", "max_Rhat", "kept",
                                            "n_iter", "adapt_delta", "learning_rate", "status"), "\"", collapse = ","), con = file_of_the_gate_log)
            }
      }
      ## (never more than 48 fits at once, whatever the thread count: more could overload the local HPC)
      n_workers <- min(length(jobs), floor(sim_settings$n_threads / sim_settings$n_chains_per_worker), 48)
      ##
      ## Set up minimal environment
      ##
      minimal_env <- list2env(list())
      minimal_env$script_dir_use <- script_dir_use
      minimal_env$output_dir <- output_dir
      minimal_env$file_of_the_DGMs <- file_of_the_DGMs
      minimal_env$sim_settings <- sim_settings
      minimal_env$jobs <- jobs
      ##
      port_of_the_workers <- NA
      for (port in sim_settings$port_start:11999) {
            socket <- tryCatch(serverSocket(port), error = fn_no_socket)
            if (!is.null(socket)) {
                  close(socket)
                  port_of_the_workers <- port
                  break
            }
      }
      ## Check precompiled .so files exist ONCE before spawning parallel workers (avoids concurrent-compile races)
      lib_entry <- grep("^APMS_FROZEN_LIBRARY=", sim_settings$settings_of_every_fit, value = TRUE)
      main_lib_path <- if (length(lib_entry) >= 1L) sub("^APMS_FROZEN_LIBRARY=", "", lib_entry[1L]) else .libPaths()[1L]
      so_needed <- character(0)
      for (job_chk in jobs) {
            model_tokens <- strsplit(job_chk$cell$settings_of_the_model, " ")[[1]]
            model_lib_entry <- grep("^APMS_FROZEN_LIBRARY=", model_tokens, value = TRUE)
            lib_of_job <- if (length(model_lib_entry) >= 1L) sub("^APMS_FROZEN_LIBRARY=", "", model_lib_entry[length(model_lib_entry)]) else main_lib_path
            if (job_chk$cell$runner == "CLC") so_needed <- c(so_needed, file.path(lib_of_job, "BayesMVP", "stan_models", "CLC_MVOP_cpp_skeleton_nuisance_u_raw_nuisance_first_model.so"))
            if (job_chk$cell$runner == "2LC") so_needed <- c(so_needed, file.path(lib_of_job, "BayesMVP", "stan_models", "LC_MVOP_cpp_skeleton_model.so"))
      }
      so_needed <- unique(so_needed)
      missing_so <- so_needed[!file.exists(so_needed)]
      if (length(missing_so) > 0L) {
            stop(sprintf("Precompile required .so files once before launching %d workers; missing: %s", n_workers, paste(missing_so, collapse = ", ")))
      }
      ## Create cluster and run
      cl <- makeCluster( n_workers,
                         type = "PSOCK",
                         outfile = file.path(output_dir, paste0("log_of_the_workers_", name_of_the_log, ".txt")),
                         port = port_of_the_workers)
      clusterExport(cl, "main_lib_path", envir = environment())
      worker_libs <- unlist(clusterEvalQ(cl, { .libPaths(c(main_lib_path, .libPaths())); normalizePath(.libPaths()[1L], mustWork = FALSE) }))
      expected_lib <- normalizePath(main_lib_path, mustWork = FALSE)
      if (!all(worker_libs == expected_lib)) {
            stopCluster(cl)
            stop(sprintf("Worker .libPaths()[1] mismatch: expected %s, got %s", expected_lib, paste(unique(worker_libs), collapse = ", ")))
      }
      registerDoParallel(cl)
      clusterExport(cl,
                    ls(envir = minimal_env),
                    envir = minimal_env)
      ##
      ## (foreach gives each seed to whichever worker is free, through doParallel's clusterApplyLB, so no worker waits for another)
      batch_results <- foreach(ii = seq_along(jobs),
                               .errorhandling = "pass") %dopar% {

                                 job <- jobs[[ii]]
                                 file_of_the_MCSE_target_met <- file.path(output_dir, paste0("MCSE_target_met_flag_", job$file_name_string, ".flag"))
                                 ## ---- A seed not yet started returns at once when its cell's MCSE target is met:
                                 if (file.exists(file_of_the_MCSE_target_met)) {
                                       return(list(seed = job$seed,
                                                   status = "not fitted: MCSE target met or the cell must be fixed"))
                                 }
                                 ## Load the helpers and the DGMs (once per worker)
                                 if (!exists("helpers_of_the_sim_study_are_sourced", envir = globalenv())) {
                                       source(file.path(script_dir_use, "R_fn_simulate_CLC_MVOP_data.R"))
                                       source(file.path(script_dir_use, "CLC_MVOP_sim_helpers.R"))
                                       assign("DGMs", readRDS(file_of_the_DGMs), envir = globalenv())
                                       assign("helpers_of_the_sim_study_are_sourced", TRUE, envir = globalenv())
                                 }
                                 ## Call sim fn
                                 result <- run_one_CLC_MVOP_sim( cell = job$cell,
                                                                 seed = job$seed,
                                                                 n_iter = job$n_iter,
                                                                 adapt_delta = job$adapt_delta,
                                                                 learning_rate = job$learning_rate,
                                                                 file_name_string = job$file_name_string,
                                                                 min_ESS_threshold = job$min_ESS_threshold,
                                                                 max_Rhat = sim_settings$max_Rhat,
                                                                 max_percent_divergent = sim_settings$max_percent_divergent,
                                                                 target_MCSE_RMSE = sim_settings$MCSE_target,
                                                                 min_runs_needed = sim_settings$min_runs_needed,
                                                                 DGMs = DGMs,
                                                                 settings_of_every_fit = sim_settings$settings_of_every_fit,
                                                                 rscript_path = sim_settings$rscript_path,
                                                                 script_dir_use = script_dir_use,
                                                                 output_dir = output_dir)
                                 ## ---- Once the cell's MCSE target is met (or it must be fixed), no worker starts another of its seeds:
                                 if (isTRUE(result$stopped_early) && !job$is_pilot) {
                                       file.create(file_of_the_MCSE_target_met)
                                 }
                                 return(list(seed = job$seed,
                                             status = "completed",
                                             result = result))
                               }
      stopCluster(cl)
      gc(reset = TRUE, full = TRUE)
      n_errors <- sum(sapply(batch_results, inherits, what = "error"))
      if (n_errors > 0) cat(sprintf("%d seeds ended with an error (log_of_the_workers_%s.txt)\n", n_errors, name_of_the_log))
      ## (each different error message once, with how many seeds had it and the first seed's cell, so an error is never silent)
      if (n_errors > 0) {
            which_errors <- which(sapply(batch_results, inherits, what = "error"))
            messages_of_the_errors <- sapply(batch_results[which_errors], conditionMessage)
            for (m in unique(messages_of_the_errors)) {
                  first <- which_errors[match(m, messages_of_the_errors)]
                  cat(sprintf("  %d seeds: %s (first: %s, seed %s)\n", sum(messages_of_the_errors == m), m, jobs[[first]]$file_name_string, jobs[[first]]$seed))
            }
      }
      return(batch_results)

}
##
## (the seeds of a cell already in its gate logs: never fitted again)
fn_seeds_already_fitted <- function(fns) {
      seed_files <- list.files(path = output_dir, pattern = paste0("^gate_seed_[0-9]+_", fns, "[.]csv$"), full.names = TRUE)
      seeds_seen <- integer(0)
      if (length(seed_files) > 0L) {
            seeds_seen <- c(seeds_seen, as.integer(sub("^gate_seed_([0-9]+)_.*$", "\\1", basename(seed_files))))
      }
      legacy_file <- file.path(output_dir, paste0("gate_of_every_fit_", fns, ".csv"))
      if (file.exists(legacy_file)) {
            g_leg <- try(read.csv(legacy_file, stringsAsFactors = FALSE), silent = TRUE)
            if (!inherits(g_leg, "try-error") && (nrow(g_leg) > 0L)) seeds_seen <- c(seeds_seen, as.integer(g_leg$seed))
      }
      return(unique(seeds_seen[!is.na(seeds_seen)]))
}
fn_job <- function(cell, seed, stage, n_iter, adapt_delta, learning_rate) {
      return(list(cell = as.list(cells[cell, ]), seed = seed, n_iter = n_iter, adapt_delta = adapt_delta, learning_rate = learning_rate, is_pilot = (stage == "pilot"),
                  file_name_string = fn_file_name_string(cell, stage, n_iter, adapt_delta, learning_rate),
                  min_ESS_threshold = sim_settings$min_ESS_aimed_at_of_each_N[[as.character(cells[cell, "N"])]]))
}
## (the fixing settings are taken once: a cell already at them that is still over the limit must be fixed)
fn_cell_can_take_the_fix <- function(cell) {
      return((cells_table[cell, "adapt_delta"] < sim_settings$adapt_delta_of_the_fix) || (cells_table[cell, "learning_rate"] > sim_settings$learning_rate_of_the_fix))
}
##
## ============================================================================================================
## ---- The pilots, then the main runs, until every cell is done, must be fixed, or has used its seeds
## ============================================================================================================
repeat {

      ## ---- Every cell at its pilot: all their seeds at once
      cells_at_the_pilot <- cells_table$cell[cells_table$stage == "pilot"]
      if (length(cells_at_the_pilot) > 0) {
            jobs <- list()
            for (cell in cells_at_the_pilot) {
                  fns <- fn_file_name_string(cell, "pilot", sim_settings$n_iter_of_the_pilot, cells_table[cell, "adapt_delta"], cells_table[cell, "learning_rate"])
                  n_pilot_this_cell <- if (is.list(sim_settings$n_pilot_seeds)) as.integer(sim_settings$n_pilot_seeds[[as.character(cells[cell, "N"])]]) else as.integer(sim_settings$n_pilot_seeds)
                  for (seed in setdiff(seq_len(n_pilot_this_cell), fn_seeds_already_fitted(fns))) {
                        jobs[[length(jobs) + 1]] <- fn_job(cell, seed, "pilot", sim_settings$n_iter_of_the_pilot, cells_table[cell, "adapt_delta"], cells_table[cell, "learning_rate"])
                  }
            }
            cat(sprintf("\n========== PILOTS: %d cells, %d seeds to fit ==========\n", length(cells_at_the_pilot), length(jobs)))
            if (length(jobs) > 0) fn_run_the_seeds_on_the_workers(jobs, paste0("pilots", shard_suffix))
            for (cell in cells_at_the_pilot) {
                  fns <- fn_file_name_string(cell, "pilot", sim_settings$n_iter_of_the_pilot, cells_table[cell, "adapt_delta"], cells_table[cell, "learning_rate"])
                  pilot <- fn_settings_of_a_cell_from_its_pilot( file_name_string_of_the_pilot = fns,
                                                                 min_ESS_threshold = sim_settings$min_ESS_aimed_at_of_each_N[[as.character(cells[cell, "N"])]],
                                                                 max_Rhat = sim_settings$max_Rhat,
                                                                 max_percent_divergent = sim_settings$max_percent_divergent,
                                                                 max_n_iter = sim_settings$max_n_iter,
                                                                 n_chains = sim_settings$n_chains_per_worker,
                                                                 output_dir = output_dir)
                  cells_table[cell, "pilot_fits"] <- pilot$n_pilot_fits
                  cells_table[cell, "pilot_dropped"] <- pilot$n_dropped_by_Rhat_or_divergence
                  ## (adapt_delta goes up only for divergences, never for ESS: the share of the pilot's fits dropped for divergences
                  ##  alone decides it; a pilot with no fit left to set n_iter from must be fixed)
                  ## (a pilot with no fit at all, e.g. every seed ended with an error, has no share: that cell must be fixed, and the
                  ##  other cells go on)
                  if (is.na(pilot$share_dropped_by_divergence)) {
                        cells_table[cell, "stage"] <- "must be fixed"
                        cells_table[cell, "note"] <- "pilot: no fit of the cell ended (every seed ended with an error): MUST BE FIXED"
                        next
                  }
                  if (pilot$share_dropped_by_divergence > sim_settings$max_share_dropped) {
                        if (fn_cell_can_take_the_fix(cell)) {
                              cells_table[cell, "note"] <- sprintf("pilot at adapt_delta %.2f, learning rate %s: %d of %d dropped for divergences, pilot again at %.2f, %s",
                                                                   cells_table[cell, "adapt_delta"], format(cells_table[cell, "learning_rate"]), round(pilot$share_dropped_by_divergence * pilot$n_pilot_fits), pilot$n_pilot_fits,
                                                                   sim_settings$adapt_delta_of_the_fix, format(sim_settings$learning_rate_of_the_fix))
                              cells_table[cell, "adapt_delta"] <- sim_settings$adapt_delta_of_the_fix
                              cells_table[cell, "learning_rate"] <- sim_settings$learning_rate_of_the_fix
                        } else {
                              cells_table[cell, "stage"] <- "must be fixed"
                              cells_table[cell, "note"] <- sprintf("pilot at adapt_delta %.2f, learning rate %s: %d of %d dropped for divergences: MUST BE FIXED",
                                                                   cells_table[cell, "adapt_delta"], format(cells_table[cell, "learning_rate"]), round(pilot$share_dropped_by_divergence * pilot$n_pilot_fits), pilot$n_pilot_fits)
                        }
                  } else if (is.na(pilot$n_iter)) {
                        cells_table[cell, "stage"] <- "must be fixed"
                        cells_table[cell, "note"] <- sprintf("pilot at adapt_delta %.2f: no fit of its %d left to set n_iter from: MUST BE FIXED", cells_table[cell, "adapt_delta"], pilot$n_pilot_fits)
                  } else {
                        cells_table[cell, "stage"] <- "main"
                        cells_table[cell, "n_iter"] <- pilot$n_iter
                        cells_table[cell, "note"] <- sprintf("pilot (AD=%.2f): %d of %d dropped, median min ESS %.0f at %d iterations: %d iterations for ~85%% at min ESS %d",
                                                             cells_table[cell, "adapt_delta"], pilot$n_dropped_by_Rhat_or_divergence, pilot$n_pilot_fits, pilot$min_ESS_median, sim_settings$n_iter_of_the_pilot,
                                                             pilot$n_iter, sim_settings$min_ESS_aimed_at_of_each_N[[as.character(cells[cell, "N"])]])
                  }
                  cat(sprintf("PILOT %s: %s\n", cell, cells_table[cell, "note"]))
                  write.csv(cells_table, file_of_the_cells_table, row.names = FALSE)
            }
            next
      }

      ## ---- Stop after pilots if CLC_SIM_PILOTS_ONLY=1
      if ((if (exists("inputs") && !is.null(inputs[["CLC_SIM_PILOTS_ONLY"]])) inputs[["CLC_SIM_PILOTS_ONLY"]] else ("0")) == "1") {
            cat("CLC_SIM_PILOTS_ONLY=1: all pilot stages finished; stopping before main runs.\n")
            break
      }

      ## ---- The main runs, one cell at a time (MetaOrdDTA's order)
      cells_at_the_main_run <- cells_table$cell[cells_table$stage == "main"]
      if (length(cells_at_the_main_run) == 0) break
      for (cell in cells_at_the_main_run) {
            n_iter <- cells_table[cell, "n_iter"]
            adapt_delta <- cells_table[cell, "adapt_delta"]
            learning_rate <- cells_table[cell, "learning_rate"]
            fns <- fn_file_name_string(cell, "main", n_iter, adapt_delta, learning_rate)
            cat(sprintf("\n========== Processing: %s, %d iterations a chain, adapt_delta %.2f, learning rate %s ==========\n", cell, n_iter, adapt_delta, format(learning_rate)))
            min_ESS_thr_cell <- sim_settings$min_ESS_aimed_at_of_each_N[[as.character(cells[cell, "N"])]]
            source(file.path(script_dir_use, "CLC_MVOP_sim_helpers.R"))
            outs <- check_MCSE_status_CLC(file_name_string = fns, min_runs_needed = sim_settings$min_runs_needed, target_MCSE_RMSE = sim_settings$MCSE_target, output_dir = output_dir,
                                          min_ESS_threshold = min_ESS_thr_cell, max_Rhat = sim_settings$max_Rhat, max_percent_divergent = sim_settings$max_percent_divergent)
            if (!isTRUE(outs$mcse_met) && !isTRUE(outs$cell_must_be_fixed)) {
                  pat_prior_gates <- paste0("^gate_seed_[0-9]+_", gsub("[.]", "[.]", cell), "_it[0-9]+_AD[0-9.]+_LR[0-9.]+[.]csv$")
                  prior_gate_files <- list.files(path = output_dir, pattern = pat_prior_gates, full.names = TRUE)
                  seeds_prior_iter <- if (length(prior_gate_files) > 0L) as.integer(sub("^gate_seed_([0-9]+)_.*$", "\\1", basename(prior_gate_files))) else integer(0)
                  seeds <- setdiff(sim_settings$first_seed_of_the_main_run:(sim_settings$first_seed_of_the_main_run + sim_settings$n_seeds_per_cell - 1), unique(c(fn_seeds_already_fitted(fns), seeds_prior_iter[!is.na(seeds_prior_iter)])))
                  ## (N 7500: one full round of fits a cell at its n_iter, then the cell is left for a look at the end ("just do one full
                  ##  round for N=7500, and then we can re-assess whether we need more at the end"); a round is the 48 fits the local
                  ##  HPC runs at once (never more than 48 fits at once))
                  if (cells[cell, "N"] == 7500) seeds <- head(seeds, max(0, 48 - length(fn_seeds_already_fitted(fns))))
                  file_of_the_MCSE_target_met <- file.path(output_dir, paste0("MCSE_target_met_flag_", fns, ".flag"))
                  unlink(file_of_the_MCSE_target_met)
                  jobs <- list()
                  for (seed in seeds) jobs[[length(jobs) + 1]] <- fn_job(cell, seed, "main", n_iter, adapt_delta, learning_rate)
                  if (length(jobs) > 0) fn_run_the_seeds_on_the_workers(jobs, fns)
                  unlink(file_of_the_MCSE_target_met)
                  source(file.path(script_dir_use, "CLC_MVOP_sim_helpers.R"))
                  outs <- check_MCSE_status_CLC(file_name_string = fns, min_runs_needed = sim_settings$min_runs_needed, target_MCSE_RMSE = sim_settings$MCSE_target, output_dir = output_dir,
                                                min_ESS_threshold = min_ESS_thr_cell, max_Rhat = sim_settings$max_Rhat, max_percent_divergent = sim_settings$max_percent_divergent)
            }
            cells_table[cell, "kept_fits"] <- outs$n_sims
            cells_table[cell, "fits"] <- outs$n_fits
            cells_table[cell, "MCSE"] <- outs$MCSE_val
            if (isTRUE(outs$mcse_met)) {
                  cells_table[cell, "stage"] <- "done"
            } else if (isTRUE(outs$cell_needs_a_higher_adapt_delta) && fn_cell_can_take_the_fix(cell)) {
                  ## (no pilot again: the main run goes on at once at the fix's adapt_delta and learning rate, its n_iter kept)
                  cells_table[cell, "note"] <- sprintf("main run at adapt_delta %.2f, learning rate %s: over 20%% of its %d fits dropped for divergences: main run again at %.2f, %s, no pilot",
                                                       adapt_delta, format(learning_rate), outs$n_fits,
                                                       sim_settings$adapt_delta_of_the_fix, format(sim_settings$learning_rate_of_the_fix))
                  cells_table[cell, "stage"] <- "main"
                  cells_table[cell, "adapt_delta"] <- sim_settings$adapt_delta_of_the_fix
                  cells_table[cell, "learning_rate"] <- sim_settings$learning_rate_of_the_fix
            } else if (isTRUE(outs$cell_must_be_fixed) && !grepl("iterations raised once", cells_table[cell, "note"]) && (n_iter < sim_settings$max_n_iter)) {
                  ## (troublesome for anything but divergences (R-hat, min ESS): more iterations, once, no pilot: n_iter x (min ESS aimed
                  ##  at / the 25% quantile of its fits' min ESS) x 1.2, at least 1.5 x n_iter, rounded up to 50, at most max_n_iter;
                  ##  troublesome again after that, it is skipped)
                  gates_of_the_cell <- list.files(output_dir, pattern = paste0("^gate_seed_[0-9]+_", gsub("[.]", "[.]", fns), "[.]csv$"), full.names = TRUE)
                  ## (the min ESS of the fits whose chains agree (R-hat at most max_Rhat) only: a fit with chains stuck apart has a min ESS
                  ##  near 10 whatever its length, so it would drag the 25% quantile down and send n_iter to max_n_iter for nothing;
                  ##  a fit that ended without a file has no min ESS and is not counted)
                  min_ESS_of_each_fit <- NULL
                  n_fitted_of_the_cell <- 0
                  for (g in gates_of_the_cell) {
                        x <- read.csv(g, stringsAsFactors = FALSE)
                        if (!is.na(x$min_ESS[nrow(x)])) n_fitted_of_the_cell <- n_fitted_of_the_cell + 1
                        if (!is.na(x$min_ESS[nrow(x)]) && is.finite(x$max_Rhat[nrow(x)]) && (x$max_Rhat[nrow(x)] <= sim_settings$max_Rhat)) min_ESS_of_each_fit <- c(min_ESS_of_each_fit, x$min_ESS[nrow(x)])
                  }
                  n_iter_new <- n_iter * 1.5
                  if (length(min_ESS_of_each_fit) >= 10) n_iter_new <- max(n_iter_new, 1.2 * n_iter * min_ESS_thr_cell / max(1, quantile(min_ESS_of_each_fit, 0.25)))
                  n_iter_new <- min(sim_settings$max_n_iter, 50 * ceiling(n_iter_new / 50))
                  cells_table[cell, "note"] <- sprintf("main run at %d iterations: %d of its %d fitted fits kept: iterations raised once to %d, no pilot", n_iter, outs$n_sims, n_fitted_of_the_cell, n_iter_new)
                  cells_table[cell, "stage"] <- "main"
                  cells_table[cell, "n_iter"] <- n_iter_new
            } else if (isTRUE(outs$cell_must_be_fixed)) {
                  cells_table[cell, "stage"] <- "must be fixed"
                  cells_table[cell, "note"] <- sprintf("main run at adapt_delta %.2f, learning rate %s: over 20%% of its %d fits dropped by R-hat, divergences or a crash: MUST BE FIXED",
                                                       adapt_delta, format(learning_rate), outs$n_fits)
            } else if (cells[cell, "N"] == 7500) {
                  cells_table[cell, "stage"] <- "one round done"
            } else {
                  cells_table[cell, "stage"] <- "seeds used up"
            }
            cat(sprintf("FINAL %s: %s, %d fits, %d kept, MCSE = %.3f\n", cell, cells_table[cell, "stage"], outs$n_fits, outs$n_sims, outs$MCSE_val))
            write.csv(cells_table, file_of_the_cells_table, row.names = FALSE)
      }

}
print(cells_table[, c("cell", "stage", "n_iter", "adapt_delta", "learning_rate", "pilot_dropped", "kept_fits", "fits", "MCSE")], row.names = FALSE)
cat("EVERY CELL OF THE CLC-MVOP SIM STUDY IS DONE, MUST BE FIXED, OR HAS USED ITS SEEDS\n")
