# Run-driver logic for scripts/run_all.R (R3b item 4, narrowed by section 6 of the R3b instructions).
#
# PRIMARY pass: scripts 01-09 in the repository with the adopted binding stage (binding_stage.txt, J), 03b after 03 (the
#   structural scenarios, R5 D3), and 05b after 05 (required: data/params/baseline_bounds.csv cites its output,
#   younger_floor_stability.csv).
# SENSITIVITY passes: for stages A2 and A, scripts 04, 05, 06, 07 (summary mode) and 08 in a WORK COPY of R/, scripts/
#   and data/ whose output/results holds only the stage's exposure cache, its binding parameters, pet_metrics.csv and a
#   binding_stage.txt naming the stage. Every script sets v5.root to its working directory, so the work copy's freeze
#   manifest (and its stage B, test-file pins) is its OWN file: the sensitivity passes can never write to or trip the
#   primary manifest. Results are copied to output/results/sensitivity_stage_<S>/ afterwards; nothing in the primary
#   output/results is written by a pass, and the driver checks that by hashing before and after.
# SUMMARY: output/results/sensitivity_summary.csv (occupancy at 4.5 mg, primary elpd with its Monte Carlo SE, the
#   pairwise contrasts and the responder p-values, per stage).
# SCENARIO passes (R5 D3): the same work-copy design, one per non-reference scenario in scenario_grid.csv, fed by the folder
#   output/results/scenarios/<id>/ that 03b wrote; results go to output/results/scenario_<id>/. The training-crossover pass
#   (R5 D4) is the reference scenario with V5_TRAINING_MODEL=crossover. scenario_summary.csv collects the scenarios. The
#   REPORT steps (13-16, 10-12) run in the root after every pass, and the package record (script 99, SESSION_INFO_STEP) last.
#
# Each script runs in its own Rscript process with the working directory set to the pass's root, so that no state
# (global functions re-sourced by source_all(), options, the RNG kind) carries from one script into the next.

# 03b (R5 D3) recalibrates every structural scenario right after 03 and writes the scenario-pass inputs.
PRIMARY_STEPS <- c("01_fit_pk.R", "02_binding_bottomup.R", "03_test_pet.R", "03b_scenarios.R", "04_fit_hypotheses.R",
                   "05_calibrate_variability.R", "05b_younger_floor_study.R", "06_test_trials.R", "06b_test_extended.R",
                   "07_virtual_trials.R", "08_test_cytokines.R", "09_sobol.R")
# Run in the root after every pass (R5 D10): the report steps read the passes' outputs. 12 reads primary outputs only.
REPORT_STEPS <- c("13_evidence_and_design.R", "14_pet_design_washout.R", "15_prior_sensitivity.R", "16_prospective_predictions.R",
                  "10_figures.R", "11_tables.R", "12_derived_quantities.R")
# The package record (R5 D15, ruling R1): the LAST step of run_all.R, after the report steps; it alone writes
# output/results/package_versions.csv and output/results/sessionInfo.txt (R/session_info.R).
SESSION_INFO_STEP <- "99_session_info.R"
# Scenario passes (R5 D3): one per non-reference scenario; the co-reference also runs the extra steps (script 07 in summary mode).
SCENARIO_STEPS <- c("04_fit_hypotheses.R", "05_calibrate_variability.R", "06_test_trials.R", "06b_test_extended.R")
COREFERENCE_EXTRA_STEPS <- c("07_virtual_trials.R", "08_test_cytokines.R")
COREFERENCE_STEP_ENV <- list("07_virtual_trials.R" = c(V5_SCRIPT07_MODE = "summary"))
# Training-crossover pass (R5 D4): the reference scenario re-run with the crossover training likelihood (script 04, Task 12).
TRAINING_CROSSOVER_ENV <- c(V5_TRAINING_MODEL = "crossover")
TRAINING_CROSSOVER_DIR <- "sensitivity_training_crossover"
# Ruling R13: step scripts that later tasks create exist as stubs carrying this marker (first line and in the stop() message).
PENDING_STUB_MARKER <- "R5-PENDING-STUB"
# Figures and tables only present results: they run after every pass (REPORT_STEPS); if one fails, the failure is logged,
# the remaining report steps still run, and the driver stops at the end naming it.
DEFERRED_FAIL_STEPS <- c("10_figures.R", "11_tables.R")
SENSITIVITY_STAGES <- c("A2", "A")
SENSITIVITY_STEPS <- c("04_fit_hypotheses.R", "05_calibrate_variability.R", "06_test_trials.R",
                       "07_virtual_trials.R", "08_test_cytokines.R")
SENSITIVITY_STEP_ENV <- list("07_virtual_trials.R" = c(V5_SCRIPT07_MODE = "summary"))
SENSITIVITY_COPY_DIRS <- c("R", "scripts", "data")
# Files a sensitivity pass needs from the primary pass (written by scripts 02 and 03).
sensitivity_inputs <- function(stage) c(sprintf("exposure_cache_%s.rds", stage), sprintf("binding_params_%s.rds", stage),
                                        "pet_metrics.csv")
# Not copied back: the inputs (identical to the primary's copies) and the full virtual-trial file (~500 MB; the 1%
# sample virtual_trials_sample.csv is kept, as for the primary pass). The work copy's manifest is kept under a name
# that cannot be mistaken for the primary one.
SENSITIVITY_NO_COPY <- c("virtual_trials.csv", "pet_metrics.csv")
SENSITIVITY_MANIFEST_NAME <- "freeze_manifest_sensitivity_pass.csv"

results_dir <- function(root) file.path(root, "output", "results")
primary_manifest <- function(root) file.path(results_dir(root), "freeze_manifest.csv")

sensitivity_dir <- function(root, stage) {
  if (!stage %in% SENSITIVITY_STAGES)
    stop("sensitivity stage must be one of ", paste(SENSITIVITY_STAGES, collapse = ", "), " (got '", stage, "')", call. = FALSE)
  file.path(results_dir(root), paste0("sensitivity_stage_", stage))
}

ARCHIVE_HINT <- paste("A clean re-run requires archiving the previous outputs first: move output/results, output/figures",
                      "and output/logs to ../_archive/<name>_<YYYYMMDD_HHMMSS>/ (nothing is deleted), then run",
                      "Rscript scripts/run_all.R again from model_v5/.")

# Refuse to start over existing results: the primary freeze manifest (as before) and any sensitivity or scenario output.
check_clean_start <- function(root, stages = SENSITIVITY_STAGES) {
  if (file.exists(primary_manifest(root)))
    stop("A freeze manifest already exists (output/results/freeze_manifest.csv). ", ARCHIVE_HINT, call. = FALSE)
  old <- vapply(stages, function(s) dir.exists(sensitivity_dir(root, s)), TRUE)
  if (any(old))
    stop("Sensitivity output already exists (", paste(basename(vapply(stages[old], sensitivity_dir, "", root = root)), collapse = ", "),
         "). ", ARCHIVE_HINT, call. = FALSE)
  d <- list.dirs(results_dir(root), recursive = FALSE, full.names = FALSE)
  d <- d[grepl("^scenario_", d) | d %in% c("scenarios", TRAINING_CROSSOVER_DIR)]   # `scenarios` is 03b's input folder
  if (length(d)) stop("Scenario output already exists (", paste(d, collapse = ", "), "). ", ARCHIVE_HINT, call. = FALSE)
  invisible(TRUE)
}

rscript_path <- function() file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

set_env_vars <- function(vars) {
  if (!length(vars)) return(list())
  old <- Sys.getenv(names(vars), unset = NA, names = TRUE)
  do.call(Sys.setenv, as.list(vars))
  as.list(old)
}
restore_env_vars <- function(old) for (nm in names(old)) if (is.na(old[[nm]])) Sys.unsetenv(nm) else
  do.call(Sys.setenv, stats::setNames(list(old[[nm]]), nm))

# Run one script in its own Rscript process, working directory `wd`, stdout and stderr to `log_file`.
run_step <- function(script, wd, log_file, env = character(0), rscript = rscript_path()) {
  if (!file.exists(file.path(wd, "scripts", script))) stop("script not found: ", file.path(wd, "scripts", script), call. = FALSE)
  dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)
  log_file <- normalizePath(log_file, winslash = "/", mustWork = FALSE)
  old_wd <- setwd(wd); on.exit(setwd(old_wd), add = TRUE)
  old_env <- set_env_vars(env); on.exit(restore_env_vars(old_env), add = TRUE)
  t0 <- Sys.time()
  status <- system2(rscript, shQuote(file.path("scripts", script)), stdout = log_file, stderr = log_file)
  list(status = as.integer(status), seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")), log = log_file)
}

append_timing <- function(file, pass, step, seconds, status, note = "") {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  row <- data.frame(pass = pass, step = step, seconds = round(seconds, 1), status = status, note = note,
                    finished_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"))
  utils::write.table(row, file, sep = "\t", row.names = FALSE, quote = FALSE,
                     col.names = !file.exists(file), append = file.exists(file))
}

# Environment for one step: the pass-wide variables, overridden by the step's own on a clash.
merge_env <- function(pass_env, step_env) {
  v <- c(pass_env, step_env)
  if (!length(v)) return(character(0))
  v[!duplicated(names(v), fromLast = TRUE)]
}

# Run a list of steps in `wd`, logging each; stop at the first failure, except for a deferred (figure/table) step, whose
# failure is logged and returned so the caller can stop at the end.
run_steps <- function(steps, wd, pass, log_dir, timing_file, step_env = list(), deferred = DEFERRED_FAIL_STEPS,
                      rscript = rscript_path(), echo = TRUE, extra_env = NULL) {
  failed <- character(0)
  for (s in steps) {
    if (echo) cat(sprintf("\n==> [%s] %s\n", pass, s))
    env <- merge_env(extra_env, step_env[[s]])
    r <- run_step(s, wd, file.path(log_dir, sub("[.]R$", ".log", s)), env = env, rscript = rscript)
    ok <- r$status == 0L
    note <- if (length(env)) paste(names(env), env, sep = "=", collapse = " ") else ""
    append_timing(timing_file, pass, s, r$seconds, if (ok) "ok" else if (s %in% deferred) "FAILED (deferred; run continued)" else "FAILED", note)
    if (echo) cat(sprintf("    %s in %.1f min (log: %s)\n", if (ok) "done" else "FAILED", r$seconds / 60, r$log))
    if (!ok) {
      tail_txt <- utils::tail(readLines(r$log, warn = FALSE), 15)
      if (s %in% deferred) { warning("step ", s, " failed (", pass, "); continuing, the driver stops at the end. Log: ", r$log, call. = FALSE)
                             failed <- c(failed, s); next }
      stop("step ", s, " failed in the ", pass, " pass (exit status ", r$status, "). Log: ", r$log,
           "\nLast lines:\n", paste(tail_txt, collapse = "\n"), call. = FALSE)
    }
  }
  invisible(failed)
}

hash_dir_files <- function(dir) {
  f <- list.files(dir, full.names = TRUE, recursive = FALSE)
  f <- f[!dir.exists(f)]
  stats::setNames(vapply(f, sha_file, ""), basename(f))
}

# Build a pass's work copy: R/, scripts/ and data/ from `root`, and an output/results holding only `input_files` (a named
# character vector: the names are file names inside the work copy's output/results, the values are source paths) and a
# binding_stage.txt. `label` opens every error message. `extra_env` (named character vector) is recorded in the marker file;
# the pass runner applies it to every step.
prepare_pass_workspace <- function(root, label, input_files, work, binding_stage = "J", extra_env = NULL) {
  res <- results_dir(root); nm <- names(input_files)
  if (is.null(nm) || anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm)) stop(label, ": input_files needs distinct names", call. = FALSE)
  if (any(nm %in% c("binding_stage.txt", "freeze_manifest.csv"))) stop(label, ": binding_stage.txt and the manifest are not inputs", call. = FALSE)
  miss <- unname(input_files)[!file.exists(input_files)]
  if (length(miss)) stop(label, ": missing input file(s): ", paste(miss, collapse = ", "), call. = FALSE)
  nres <- normalizePath(res, winslash = "/", mustWork = FALSE); nwork <- normalizePath(work, winslash = "/", mustWork = FALSE)
  if (normalizePath(dirname(work), winslash = "/", mustWork = FALSE) == nres || startsWith(nwork, paste0(nres, "/")))
    stop("the work copy must not live inside output/results", call. = FALSE)
  if (dir.exists(work)) unlink(work, recursive = TRUE, force = TRUE)
  dir.create(file.path(work, "output", "results"), recursive = TRUE)
  for (d in SENSITIVITY_COPY_DIRS) {
    if (!dir.exists(file.path(root, d))) stop(label, ": missing directory ", file.path(root, d), call. = FALSE)
    if (!isTRUE(file.copy(file.path(root, d), work, recursive = TRUE)))
      stop(label, ": failed to copy directory ", d, " into the work copy", call. = FALSE)
  }
  cp <- file.copy(unname(input_files), file.path(work, "output", "results", nm))
  if (!all(cp)) stop(label, ": failed to copy input(s) ", paste(nm[!cp], collapse = ", "), call. = FALSE)
  writeLines(binding_stage, file.path(work, "output", "results", "binding_stage.txt"))
  if (file.exists(file.path(work, "output", "results", "freeze_manifest.csv")))
    stop("work copy unexpectedly holds a freeze manifest", call. = FALSE)
  writeLines(c(sprintf("Work copy for %s, created %s from %s.", label, format(Sys.time()), root),
               "Its freeze manifest is this copy's own; the primary manifest is never read or written by this pass.",
               sprintf("binding_stage.txt: %s", binding_stage),
               sprintf("input %s <- %s", nm, unname(input_files)),
               if (length(extra_env)) sprintf("env %s=%s", names(extra_env), extra_env)),
             file.path(work, "SENSITIVITY_WORK_COPY.txt"))
  invisible(work)
}

# Build the work copy for one sensitivity stage. Stops naming any missing input; never uses another stage's files.
prepare_sensitivity_workspace <- function(root, stage, work) {
  if (!stage %in% SENSITIVITY_STAGES) stop("unknown sensitivity stage '", stage, "'", call. = FALSE)
  res <- results_dir(root); label <- paste("sensitivity pass", stage)
  sf <- file.path(res, "binding_stage.txt")
  if (!file.exists(sf)) stop(label, ": missing input ", sf, " (run the primary pass first)", call. = FALSE)
  adopted <- readLines(sf, warn = FALSE)[1]
  if (identical(adopted, stage)) stop(label, ": this is the ADOPTED stage, which the primary pass already ran", call. = FALSE)
  inp <- stats::setNames(file.path(res, sensitivity_inputs(stage)), sensitivity_inputs(stage))
  prepare_pass_workspace(root, label, inp, work, binding_stage = stage)
}

# The test files a pass pinned (stage T) must be byte-identical to the ones the primary pass pinned.
check_test_pins <- function(sens_manifest, primary_manifest_file, label = "sensitivity pass") {
  if (!file.exists(sens_manifest)) stop(label, " wrote no freeze manifest (script 04 freezes stage B)", call. = FALSE)
  s <- utils::read.csv(sens_manifest, stringsAsFactors = FALSE); s <- s[s$stage == "T", ]
  if (!file.exists(primary_manifest_file)) return(invisible(s))
  p <- utils::read.csv(primary_manifest_file, stringsAsFactors = FALSE); p <- p[p$stage == "T", ]
  m <- merge(data.frame(f = basename(s$file), s = s$sha256), data.frame(f = basename(p$file), p = p$sha256), by = "f")
  bad <- m$f[m$s != m$p]
  if (length(bad)) stop(label, " read test file(s) that differ from the primary pass: ", paste(bad, collapse = ", "), call. = FALSE)
  invisible(m)
}

# The README line of a pass whose script 04 extended failing chains (ruling R29; mcmc_extension.csv exists only then).
MCMC_EXTENSION_README_LINE <- "The MCMC chain-extension rule (ruling R29) ran in this pass: see mcmc_extension.csv."

# Copy a finished pass's work-copy results to `dest` (never into output/results itself), without the `no_copy` files, and
# write the README (with MCMC_EXTENSION_README_LINE when the copied results include mcmc_extension.csv). The work copy's
# freeze manifest is kept as SENSITIVITY_MANIFEST_NAME.
collect_pass_outputs <- function(work, dest, root, dest_pattern, dest_what, no_copy, readme) {
  if (normalizePath(dirname(dest), winslash = "/", mustWork = FALSE) != normalizePath(results_dir(root), winslash = "/", mustWork = FALSE) ||
      !grepl(dest_pattern, basename(dest)))
    stop(dest_what, " (got ", dest, ")", call. = FALSE)
  if (dir.exists(dest) && length(list.files(dest, all.files = TRUE, no.. = TRUE)))
    stop("refusing to overwrite existing output in ", dest, ". ", ARCHIVE_HINT, call. = FALSE)
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  f <- list.files(file.path(work, "output", "results"), full.names = TRUE); f <- f[!dir.exists(f)]
  f <- f[!basename(f) %in% no_copy]
  man <- f[basename(f) == "freeze_manifest.csv"]; f <- setdiff(f, man)
  ok <- file.copy(f, dest)
  if (!all(ok)) stop("could not copy: ", paste(basename(f[!ok]), collapse = ", "), call. = FALSE)
  if (length(man)) file.copy(man, file.path(dest, SENSITIVITY_MANIFEST_NAME))
  if ("mcmc_extension.csv" %in% basename(f)) readme <- c(readme, MCMC_EXTENSION_README_LINE)
  writeLines(readme, file.path(dest, "README.md"))
  invisible(dest)
}

# Copy a finished pass's results to output/results/sensitivity_stage_<S>/ (never into output/results itself).
collect_sensitivity_outputs <- function(work, dest, stage, steps, root) {
  collect_pass_outputs(work, dest, root, "^sensitivity_stage_", "sensitivity outputs must go to output/results/sensitivity_stage_<S>/",
    no_copy = c(SENSITIVITY_NO_COPY, sensitivity_inputs(stage)[1]),   # the cache is an input
    readme = c(
      sprintf("# Sensitivity pass: binding stage %s (not the adopted stage)", stage),
      "",
      sprintf("Written by scripts/run_all.R on %s.", format(Sys.time(), "%Y-%m-%d %H:%M")),
      sprintf("Scripts run, in a work copy of R/, scripts/ and data/: %s.", paste(steps, collapse = ", ")),
      "Script 07 ran in SUMMARY mode (V5_SCRIPT07_MODE=summary): virtual-trial summary and responder scores only;",
      "no power curves and no SD-sensitivity calibration runs. Script 09 (Sobol) is not run in sensitivity passes.",
      sprintf("Inputs taken from the primary pass: %s; binding_stage.txt set to %s.", paste(sensitivity_inputs(stage), collapse = ", "), stage),
      sprintf("The work copy's own freeze manifest is kept here as %s; the primary manifest was never touched.", SENSITIVITY_MANIFEST_NAME),
      "virtual_trials.csv (full) is not kept; virtual_trials_sample.csv is."))
}

# The guarantees every downstream pass shares (R17): run the steps in the work copy, then check that the primary results
# (and `guard_dirs`, the pass's own input folders) are byte-identical to before, that the primary manifest is untouched and
# that the pass pinned the same test files; then collect and clean up. `label` opens every message.
run_guarded_pass <- function(root, label, work, steps, log_dir, timing_file, pass, step_env, extra_env, guard_dirs,
                             collect, keep_work, rscript, echo) {
  before <- hash_pass_guard(root, guard_dirs)
  man_before <- if (file.exists(primary_manifest(root))) sha_file(primary_manifest(root)) else NA_character_
  run_steps(steps, work, pass, log_dir, timing_file, step_env = step_env, deferred = character(0), rscript = rscript, echo = echo,
            extra_env = extra_env)
  after <- hash_pass_guard(root, guard_dirs)
  changed <- union(setdiff(names(after), names(before)), names(before)[before != after[names(before)] | is.na(after[names(before)])])
  if (length(changed)) stop(label, " changed primary output(s): ", paste(changed, collapse = ", "), call. = FALSE)
  man_after <- if (file.exists(primary_manifest(root))) sha_file(primary_manifest(root)) else NA_character_
  if (!identical(man_before, man_after)) stop(label, " changed the primary freeze manifest", call. = FALSE)
  check_test_pins(file.path(work, "output", "results", "freeze_manifest.csv"), primary_manifest(root), label = label)
  collect()
  if (!keep_work) unlink(work, recursive = TRUE, force = TRUE)
  invisible(TRUE)
}

run_sensitivity_pass <- function(root, stage, steps = SENSITIVITY_STEPS, step_env = SENSITIVITY_STEP_ENV,
                                 work_base = file.path(root, "output", "sensitivity_work"),
                                 log_dir = file.path(root, "output", "logs", paste0("sensitivity_stage_", stage)),
                                 timing_file = file.path(root, "output", "logs", "run_timing.txt"),
                                 keep_work = FALSE, rscript = rscript_path(), echo = TRUE) {
  dest <- sensitivity_dir(root, stage)
  if (dir.exists(dest)) stop("refusing to overwrite existing sensitivity output in ", dest, ". ", ARCHIVE_HINT, call. = FALSE)
  work <- file.path(work_base, paste0("stage_", stage))
  prepare_sensitivity_workspace(root, stage, work)
  run_guarded_pass(root, paste("sensitivity pass", stage), work, steps, log_dir, timing_file, paste0("sensitivity_", stage), step_env, NULL,
                   character(0), function() collect_sensitivity_outputs(work, dest, stage, steps, root), keep_work, rscript, echo)
  invisible(dest)
}

# ---- sensitivity_summary.csv ----
STAGE_ROLE <- c(J = "PRIMARY: adopted; Kd and koff scales calibrated jointly on all 11 PET rows (post hoc)",
                A2 = "SENSITIVITY: Kd scale calibrated on the Rabiner rows only (koff in vitro)",
                A = "SENSITIVITY: bottom-up in vitro binding (the held-out PET test of this stage failed)")
SENSITIVITY_SUMMARY_BAND_NOTE <- "lo/hi: binding-only Laplace 95% band (the binding + PK band is not reported; design D3)"

sensitivity_summary <- function(root, stages = SENSITIVITY_STAGES) {
  res <- results_dir(root)
  rd <- function(f) { if (!file.exists(f)) stop("sensitivity summary: missing input ", f, call. = FALSE)
    utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE) }
  adopted <- { f <- file.path(res, "binding_stage.txt"); if (!file.exists(f)) stop("sensitivity summary: missing input ", f, call. = FALSE)
               readLines(f, warn = FALSE)[1] }
  occ <- rd(file.path(res, "steady_state_occupancy_by_stage.csv"))
  unc <- if (file.exists(file.path(res, sprintf("occupancy_uncertainty_%s.csv", adopted))))
    rd(file.path(res, sprintf("occupancy_uncertainty_%s.csv", adopted))) else NULL
  row <- function(stage, metric, item, value, se_obs = NA_real_, mcse = NA_real_, lo = NA_real_, hi = NA_real_, note = "")
    data.frame(stage = stage, stage_role = if (stage %in% names(STAGE_ROLE)) STAGE_ROLE[[stage]] else "", metric = metric,
               item = item, value = value, se_observation_level = se_obs, mcse_monte_carlo = mcse, lo = lo, hi = hi,
               note = note, stringsAsFactors = FALSE)
  out <- list()
  for (sg in c(adopted, stages)) {
    dir <- if (sg == adopted) res else sensitivity_dir(root, sg)
    if (!dir.exists(dir)) stop("sensitivity summary: missing directory ", dir, call. = FALSE)
    o <- occ[occ$stage == sg & abs(occ$dose_mg - 4.5) < 1e-9, ]
    if (nrow(o) != 1) stop("sensitivity summary: steady_state_occupancy_by_stage.csv has no single 4.5 mg row for stage ", sg, call. = FALSE)
    # the reported band is the binding-only one; the binding + PK band is not reported (design D3; R5 verification M3)
    b <- if (sg == adopted && !is.null(unc)) unc[unc$uncertainty_source %in% "binding_only" & abs(unc$dose_mg - 4.5) < 1e-9, ] else NULL
    out[[length(out) + 1]] <- row(sg, "mean_steady_state_occupancy_4.5mg", "4.5 mg once daily", o$mean_RO,
      lo = if (length(b) && nrow(b) == 1) b$mean_RO_lo95 else NA_real_, hi = if (length(b) && nrow(b) == 1) b$mean_RO_hi95 else NA_real_,
      note = if (length(b) && nrow(b) == 1) SENSITIVITY_SUMMARY_BAND_NOTE else "point value (no band computed for this stage)")
    el <- rd(file.path(dir, "test_elpd.csv"))
    out[[length(out) + 1]] <- row(sg, "elpd_primary", el$hypothesis, el$elpd_primary, mcse = el$mcse_elpd_primary,
                                  note = el$primary_endpoints)
    tp <- rd(file.path(dir, "test_predictions.csv"))
    cmf <- file.path(dir, "test_elpd_contrast_mcse.csv")
    ct <- elpd_contrasts(tp, if (file.exists(cmf)) rd(cmf) else NULL)
    out[[length(out) + 1]] <- row(sg, "elpd_contrast_a_minus_b", paste(ct$hypothesis_a, "-", ct$hypothesis_b), ct$elpd_diff_a_minus_b,
                                  se_obs = ct$se_diff_observation_level, mcse = ct$mcse_diff_monte_carlo,
                                  note = ifelse(ct$se_collapsed_flag, ct$flag_note, sprintf("diff/SE %.2f (n = %d)", ct$ratio_diff_over_se, ct$n_obs)))
    rs <- rd(file.path(dir, "responder_scores.csv"))
    out[[length(out) + 1]] <- row(sg, "responder_ppp_two_sided", sprintf("%s %s %d%% cut", rs$hypothesis, rs$trial, rs$cut_pct),
                                  rs$ppp_two_sided, note = sprintf("observed diff %+.3f; predicted median %+.3f", rs$obs_diff, rs$pred_diff_median))
    vs <- rd(file.path(dir, "virtual_summary.csv")); vs <- vs[vs$omega_mult == 1, ]
    out[[length(out) + 1]] <- row(sg, "virtual_diff_ppp_two_sided", sprintf("%s %s", vs$hypothesis, vs$trial), vs$ppp_two_sided,
                                  lo = vs$diff_lo90, hi = vs$diff_hi90,
                                  note = sprintf("observed %+.3f; simulated median %+.3f (lo/hi: 90%% interval)", vs$obs_diff, vs$diff_median))
  }
  do.call(rbind, out)
}

# ---- structural scenarios (R5 D3, D4) ----
SCENARIO_INPUT_FILES <- c("exposure_cache_J.rds", "binding_params_J.rds", "pet_metrics.csv", "binding_stage.txt")   # written by 03b
# Not copied back from a scenario or training-crossover pass: the inputs identical to their sources and the full virtual trials.
SCENARIO_NO_COPY <- c("virtual_trials.csv", "exposure_cache_J.rds", "pet_metrics.csv", "pk_fit.rds")

scenario_dir <- function(root, id) file.path(results_dir(root), paste0("scenario_", id))
scenario_input_dir <- function(root, id) file.path(results_dir(root), "scenarios", id)

# The scenarios of the run, from scenario_grid.csv (written by 03b). A smoke-run grid is refused: it holds only a subset
# of scenarios, computed with 20 Laplace draws, and is never a pipeline result.
read_scenario_grid <- function(root, what = "scenario pass") {
  f <- file.path(results_dir(root), "scenario_grid.csv")
  if (!file.exists(f)) stop(what, ": missing input ", f, " (run script 03b first)", call. = FALSE)
  g <- utils::read.csv(f, stringsAsFactors = FALSE)
  need <- c("id", "pk_structure", "kpuu_BN", "is_reference", "is_coreference", "smoke_run")
  if (length(setdiff(need, names(g)))) stop(what, ": scenario_grid.csv lacks column(s) ", paste(setdiff(need, names(g)), collapse = ", "), call. = FALSE)
  if (any(as.logical(g$smoke_run))) stop(what, ": scenario_grid.csv is from a smoke run (smoke_run = TRUE); rerun script 03b without V5_03B_SMOKE", call. = FALSE)
  if (sum(as.logical(g$is_reference)) != 1) stop(what, ": scenario_grid.csv must have exactly one reference scenario", call. = FALSE)
  g$is_reference <- as.logical(g$is_reference); g$is_coreference <- as.logical(g$is_coreference)
  g
}

# Ruling R12: a scenario pass gets 03b's four files for the scenario plus the pass's PK fit under the name pk_fit.rds.
# The folder must agree with the grid (scenario id, PK structure, PK fit file, kpuu_BN) and hold stage J.
scenario_pass_inputs <- function(root, id, grid = read_scenario_grid(root)) {
  i <- match(id, grid$id); label <- paste("scenario pass", id)
  if (is.na(i)) stop("scenario '", id, "' is not in scenario_grid.csv (", paste(grid$id, collapse = ", "), ")", call. = FALSE)
  if (grid$is_reference[i]) stop("scenario '", id, "' is the reference scenario: the primary pass IS its pass", call. = FALSE)
  st <- grid$pk_structure[i]
  if (!st %in% names(SCENARIO_PK_FILES)) stop(label, ": unknown pk_structure '", st, "' in scenario_grid.csv (expected ",
                                              paste(names(SCENARIO_PK_FILES), collapse = ", "), ")", call. = FALSE)
  d <- scenario_input_dir(root, id); fs <- file.path(d, SCENARIO_INPUT_FILES)
  if (any(!file.exists(fs))) stop(label, ": missing input file(s): ", paste(fs[!file.exists(fs)], collapse = ", "), call. = FALSE)
  stage <- readLines(file.path(d, "binding_stage.txt"), warn = FALSE)[1]
  if (!identical(stage, "J")) stop(label, ": ", file.path(d, "binding_stage.txt"), " says '", stage, "', expected J", call. = FALSE)
  bp <- readRDS(file.path(d, "binding_params_J.rds")); pk <- SCENARIO_PK_FILES[[st]]
  bad <- c(if (!identical(as.character(bp$scenario), id)) sprintf("scenario = '%s' (grid: %s)", paste(bp$scenario, collapse = ","), id),
           if (!identical(as.character(bp$pk_structure), st)) sprintf("pk_structure = '%s' (grid: %s)", paste(bp$pk_structure, collapse = ","), st),
           if (!identical(as.character(bp$pk_fit_file), pk)) sprintf("pk_fit_file = '%s' (grid: %s)", paste(bp$pk_fit_file, collapse = ","), pk),
           if (!(is.numeric(bp$kpuu_BN) && length(bp$kpuu_BN) == 1 && isTRUE(all.equal(bp$kpuu_BN, grid$kpuu_BN[i]))))
             sprintf("kpuu_BN = %s (grid: %s)", paste(format(bp$kpuu_BN), collapse = ","), format(grid$kpuu_BN[i])))
  if (length(bad)) stop(label, ": ", file.path(d, "binding_params_J.rds"), " disagrees with scenario_grid.csv: ", paste(bad, collapse = "; "), call. = FALSE)
  files <- c(stats::setNames(file.path(d, setdiff(SCENARIO_INPUT_FILES, "binding_stage.txt")), setdiff(SCENARIO_INPUT_FILES, "binding_stage.txt")),
             pk_fit.rds = file.path(results_dir(root), pk))
  list(files = files, binding_stage = stage, row = grid[i, ], input_dir = d, stage_file = file.path(d, "binding_stage.txt"))
}

# Fail-fast check, right after the primary pass: the grid is usable, exactly one co-reference exists, and every non-reference
# scenario's inputs validate (so that a bad last folder cannot cost a rerun of the passes).
validate_scenario_inputs <- function(root) {
  grid <- read_scenario_grid(root, "scenario validation")
  if (sum(grid$is_coreference) != 1) stop("scenario validation: scenario_grid.csv must have exactly one co-reference scenario (got ",
                                          sum(grid$is_coreference), ")", call. = FALSE)
  for (id in grid$id[!grid$is_reference]) scenario_pass_inputs(root, id, grid)
  invisible(grid)
}

# Hashes of the primary results (top level) and of any extra folders (the pass's own inputs), keyed by relative path.
hash_pass_guard <- function(root, extra_dirs = character(0)) {
  h <- hash_dir_files(results_dir(root))
  for (d in extra_dirs) { x <- hash_dir_files(d); if (length(x)) names(x) <- file.path(basename(dirname(d)), basename(d), names(x)); h <- c(h, x) }
  h
}

# Shared runner of the scenario and training-crossover passes: work copy, then run_guarded_pass(). pre_collect (optional): a
# function of the work copy, called after the steps and the guards and before anything is collected; it stops the pass on failure.
run_workspace_pass <- function(root, label, pass, dest, input_files, binding_stage, extra_env, steps, step_env, guard_dirs, readme,
                               work_base, log_dir, timing_file, keep_work, rscript, echo, pre_collect = NULL) {
  if (dir.exists(dest)) stop("refusing to overwrite existing output in ", dest, ". ", ARCHIVE_HINT, call. = FALSE)
  work <- file.path(work_base, pass)
  prepare_pass_workspace(root, label, input_files, work, binding_stage = binding_stage, extra_env = extra_env)
  run_guarded_pass(root, label, work, steps, log_dir, timing_file, pass, step_env, extra_env, guard_dirs,
                   function() {
                     if (!is.null(pre_collect)) pre_collect(work)
                     collect_pass_outputs(work, dest, root, "^(scenario_|sensitivity_training_crossover$)",
                                          "pass outputs must go to output/results/scenario_<id>/ or output/results/sensitivity_training_crossover/",
                                          no_copy = SCENARIO_NO_COPY, readme = readme)
                   },
                   keep_work, rscript, echo)
  invisible(dest)
}

# The training likelihood a pass's script 04 fitted (R5 D10): its mcmc_diagnostics.csv must report `expected` in the
# training_model column on every row. A missing file or column, an empty table or any other value stops the pass.
check_pass_training_model <- function(work, expected, label) {
  f <- file.path(results_dir(work), "mcmc_diagnostics.csv")
  if (!file.exists(f)) stop(label, ": script 04 wrote no mcmc_diagnostics.csv (", f, ")", call. = FALSE)
  d <- utils::read.csv(f, stringsAsFactors = FALSE); tm <- d[["training_model"]]
  if (!nrow(d) || is.null(tm) || anyNA(tm) || any(tm != expected))
    stop(label, ": mcmc_diagnostics.csv must report training_model = '", expected, "' on every row (found: ",
         if (is.null(tm)) "no training_model column" else if (!nrow(d)) "no rows" else paste(unique(tm), collapse = ", "), ")",
         call. = FALSE)
  invisible(TRUE)
}

# Pass READMEs name their source files relative to the model root (design D15; the convention of manifest_rel_path(),
# R/freeze.R), so no machine-specific path reaches the public repository (R5 verification M6). Every occurrence of `root`
# followed by "/" is removed from `lines`; case-insensitively on Windows, whose file system is. `root` may carry a trailing
# slash. The controller applies this same function to the READMEs of a run written before the fix.
relativize_readme_paths <- function(lines, root) {
  r <- sub("/+$", "", normalizePath(root, winslash = "/", mustWork = FALSE))
  # the root as a literal PCRE pattern (\Q...\E); a "\E" inside the root itself is kept literal
  pat <- paste0("\\Q", gsub("\\E", "\\E\\\\E\\Q", paste0(r, "/"), fixed = TRUE), "\\E")
  gsub(pat, "", lines, perl = TRUE, ignore.case = .Platform$OS.type == "windows")
}

pass_readme <- function(title, row, input_files, binding_stage, steps, step_env, extra_env, extra_lines = character(0), stage_file = NULL,
                        root) {
  env <- c(extra_env, unlist(step_env))
  relativize_readme_paths(c(title, "",
    sprintf("Written by scripts/run_all.R on %s.", format(Sys.time(), "%Y-%m-%d %H:%M")),
    sprintf("Scenario: %s (PK structure %s, kpuu_BN %s).", row$id, row$pk_structure, format(row$kpuu_BN)),
    sprintf("Scripts run, in a work copy of R/, scripts/ and data/: %s.", paste(steps, collapse = ", ")),
    "Inputs (file in the work copy's output/results <- source):", sprintf("- %s <- %s", names(input_files), unname(input_files)),
    if (!is.null(stage_file)) sprintf("- binding_stage.txt <- %s (content: %s).", stage_file, binding_stage) else sprintf("- binding_stage.txt set to %s.", binding_stage),
    if (length(extra_env)) sprintf("Environment applied to every step: %s.", paste(names(extra_env), extra_env, sep = "=", collapse = " ")),
    if (length(step_env)) sprintf("Environment for %s only: %s.", names(step_env), vapply(step_env, function(v) paste(names(v), v, sep = "=", collapse = " "), "")),
    if (length(env) == 0) "No environment variables were set for the steps.",
    extra_lines,
    sprintf("The work copy's own freeze manifest is kept here as %s; the primary manifest was never touched.", SENSITIVITY_MANIFEST_NAME),
    "Not kept: virtual_trials.csv (full), and the inputs identical to their sources (exposure_cache_J.rds, pet_metrics.csv, pk_fit.rds)."),
    root)
}

# One downstream pass for a non-reference scenario. Writes to output/results/scenario_<id>/ and nowhere else.
run_scenario_pass <- function(root, id, steps = SCENARIO_STEPS, step_env = list(),
                              work_base = file.path(root, "output", "sensitivity_work"),
                              log_dir = file.path(root, "output", "logs", paste0("scenario_", id)),
                              timing_file = file.path(root, "output", "logs", "run_timing.txt"),
                              keep_work = FALSE, rscript = rscript_path(), echo = TRUE) {
  inp <- scenario_pass_inputs(root, id)
  extra <- intersect(COREFERENCE_EXTRA_STEPS, steps)
  readme <- pass_readme(sprintf("# Scenario pass: %s", id), inp$row, inp$files, inp$binding_stage, steps, step_env, NULL,
                        if (length(extra)) sprintf("Beyond the standard scenario steps this pass also ran %s (the co-reference scenario).", paste(extra, collapse = ", ")),
                        stage_file = inp$stage_file, root = root)
  run_workspace_pass(root, paste("scenario pass", id), paste0("scenario_", id), scenario_dir(root, id), inp$files, inp$binding_stage, NULL, steps, step_env,
                     guard_dirs = inp$input_dir, readme = readme, work_base = work_base, log_dir = log_dir, timing_file = timing_file,
                     keep_work = keep_work, rscript = rscript, echo = echo)
}

# The reference scenario re-run with the crossover training likelihood (V5_TRAINING_MODEL=crossover on every step), from the
# primary pass's own files (ruling R12). Writes to output/results/sensitivity_training_crossover/, but only once the pass's
# mcmc_diagnostics.csv shows that script 04 fitted the crossover likelihood on every chain (check_pass_training_model()).
run_training_crossover_pass <- function(root, steps = SCENARIO_STEPS,
                                        work_base = file.path(root, "output", "sensitivity_work"),
                                        log_dir = file.path(root, "output", "logs", "training_crossover"),
                                        timing_file = file.path(root, "output", "logs", "run_timing.txt"),
                                        keep_work = FALSE, rscript = rscript_path(), echo = TRUE) {
  grid <- read_scenario_grid(root, "training-crossover pass"); ref <- grid[grid$is_reference, ]
  res <- results_dir(root); nm <- c("exposure_cache_J.rds", "binding_params_J.rds", "pet_metrics.csv", "pk_fit.rds")
  files <- stats::setNames(file.path(res, nm), nm)
  readme <- pass_readme("# Training-crossover pass (reference scenario, crossover training likelihood)", ref, files, "J", steps, list(),
                        TRAINING_CROSSOVER_ENV, "V5_TRAINING_MODEL=crossover selects the crossover training likelihood.", root = root)
  run_workspace_pass(root, "training-crossover pass", "training_crossover", file.path(res, TRAINING_CROSSOVER_DIR), files, "J", TRAINING_CROSSOVER_ENV, steps, list(),
                     guard_dirs = character(0), readme = readme, work_base = work_base, log_dir = log_dir, timing_file = timing_file,
                     keep_work = keep_work, rscript = rscript, echo = echo,
                     pre_collect = function(work) check_pass_training_model(work, TRAINING_CROSSOVER_ENV[["V5_TRAINING_MODEL"]],
                                                                            "training-crossover pass"))
}

# ---- scenario_summary.csv: one row per scenario; the reference row comes from the primary outputs ----
scenario_summary <- function(root) {
  res <- results_dir(root); grid <- read_scenario_grid(root, "scenario summary")
  rd <- function(f) { if (!file.exists(f)) stop("scenario summary: missing input ", f, call. = FALSE)
    utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE) }
  one <- function(x, what) { if (length(x) != 1 || is.na(x)) stop("scenario summary: expected one value for ", what, call. = FALSE); x }
  ce <- rd(file.path(res, "scenario_central_exclusion.csv")); ce <- ce[ce$window == "primary", ]
  occ <- rd(file.path(res, "scenario_occupancy.csv")); occ <- occ[abs(occ$dose_mg - 4.5) < 1e-9, ]
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    id <- grid$id[i]; dir <- if (grid$is_reference[i]) res else scenario_dir(root, id)
    if (!dir.exists(dir)) stop("scenario summary: missing directory ", dir, call. = FALSE)
    el <- rd(file.path(dir, "test_elpd.csv")); ex <- rd(file.path(dir, "test_extended_elpd.csv")); ex <- ex[ex$set == "extended", ]
    e <- function(h) as.numeric(one(el$elpd_primary[el$hypothesis == h], paste("elpd", h, id)))
    x <- function(h) as.numeric(one(ex$elpd[ex$hypothesis == h], paste("extended elpd", h, id)))
    el_h <- c(H0 = e("H0"), H1 = e("H1"), H2 = e("H2"), H3 = e("H3"))
    out <- data.frame(id = id, pk_structure = grid$pk_structure[i], kpuu_BN = grid$kpuu_BN[i],
                      d2_consistent = as.logical(one(ce$consistent[ce$id == id], paste("d2 consistent", id))),
                      stringsAsFactors = FALSE)
    out[["mean_RO_4.5"]] <- as.numeric(one(occ$mean_RO[occ$id == id], paste("mean_RO at 4.5 mg", id)))
    for (h in names(el_h)) out[[paste0("elpd_", h)]] <- el_h[[h]]
    out$lr_H0_H1 <- exp(el_h[["H0"]] - el_h[["H1"]]); out$lr_H0_H3 <- exp(el_h[["H0"]] - el_h[["H3"]]); out$lr_H1_H3 <- exp(el_h[["H1"]] - el_h[["H3"]])
    for (h in c("H0", "H1", "H3")) out[[paste0("elpd_ext_", h)]] <- x(h)
    out })
  out <- do.call(rbind, rows)
  utils::write.csv(out, file.path(res, "scenario_summary.csv"), row.names = FALSE)
  out
}

# ---- pre-flight (ruling R13): every listed step script must exist and no longer be a pending stub ----
check_step_scripts <- function(root, steps = unique(c(PRIMARY_STEPS, REPORT_STEPS, SCENARIO_STEPS, COREFERENCE_EXTRA_STEPS, SENSITIVITY_STEPS,
                                                      SESSION_INFO_STEP))) {
  f <- file.path(root, "scripts", steps); gone <- !file.exists(f)
  stub <- !gone & vapply(f, function(x) file.exists(x) && any(grepl(PENDING_STUB_MARKER, readLines(x, warn = FALSE), fixed = TRUE)), TRUE)
  msg <- c(if (any(gone)) paste0("missing step script(s): ", paste(steps[gone], collapse = ", ")),
           if (any(stub)) paste0("pending stub(s) not yet implemented: ", paste(steps[stub], collapse = ", ")))
  if (length(msg)) stop(paste(msg, collapse = "; "), call. = FALSE)
  invisible(TRUE)
}
