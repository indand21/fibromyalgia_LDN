# One-command pipeline: Rscript scripts/run_all.R (run from model_v5/).
#   0. Pre-flight: every listed step script exists and is not a pending stub (ruling R13).
#   1. PRIMARY pass, scripts 01-09 with the adopted binding stage (binding_stage.txt, stage J), with 03b after 03 (the
#      structural scenarios, R5 D3), 05b after 05 (the curated data/params/baseline_bounds.csv cites its output) and 06b
#      after 06 (the extended test set).
#   2. SENSITIVITY passes for binding stages A2 and A: scripts 04, 05, 06, 07 (summary mode) and 08 in a work copy, results
#      in output/results/sensitivity_stage_<S>/, with the work copy's own freeze manifest (never the primary one).
#   3. SCENARIO passes (R5 D3): the co-reference (linear PK at the reference kpuu_BN) with the extra steps 07 (summary mode)
#      and 08, then the other non-reference scenarios of scenario_grid.csv; results in output/results/scenario_<id>/.
#   4. TRAINING-CROSSOVER pass (R5 D4): the reference scenario with V5_TRAINING_MODEL=crossover.
#   5. SUMMARIES: output/results/sensitivity_summary.csv and output/results/scenario_summary.csv.
#   6. REPORT steps (13-16, then figures 10, tables 11 and derived quantities 12) in the root. If figures (10) or tables
#      (11) fail, the failure is logged and the driver stops at the end naming the failed step.
#   7. PACKAGE RECORD, LAST (R5 D15, ruling R1): script 99 attaches every pipeline package in its own process and writes
#      output/results/package_versions.csv and the full output/results/sessionInfo.txt (the only writer of either file).
# Per-script wall-clock times go to output/logs/run_timing.txt and per-script logs to output/logs/. The logic lives in
# R/pipeline.R (tested in test-pipeline.R) and R/session_info.R (tested in test-session-info.R).
stopifnot(file.exists("R/utils.R"))
options(v5.root = normalizePath(".", winslash = "/")); source("R/utils.R"); source_all()
root <- v5_root()
Sys.setenv(V5_SCRIPT07_MODE = "full")   # primary pass always runs script 07 in full; a leftover shell value must not skip power
# 03b's smoke switch is for scratch copies only: a value left in the shell would make the production 03b a 20-draw subset
# run that still exits 0 and freezes stage S (every step inherits this environment through system2()).
Sys.unsetenv("V5_03B_SMOKE")
# V5_TRAINING_MODEL selects the crossover training likelihood in script 04; only the training-crossover pass sets it. A value left in
# the shell would turn every step of every pass into a crossover fit that still exits 0.
Sys.unsetenv("V5_TRAINING_MODEL")
check_clean_start(root)   # refuses to run over an existing freeze manifest, sensitivity or scenario output (with archiving advice)
check_step_scripts(root)  # ruling R13: refuses to start while a listed step script is missing or still a pending stub
dir.create("output/results", recursive = TRUE, showWarnings = FALSE)
dir.create("output/logs", recursive = TRUE, showWarnings = FALSE)
timing <- file.path(root, "output", "logs", "run_timing.txt")
if (file.exists(timing)) stop("output/logs/run_timing.txt already exists. ", ARCHIVE_HINT)
t_start <- Sys.time()

# 1. primary pass
failed <- run_steps(PRIMARY_STEPS, root, "primary", file.path(root, "output", "logs"), timing)
stage <- readLines("output/results/binding_stage.txt")[1]
if (stage %in% SENSITIVITY_STAGES) warning("the adopted stage is ", stage, ", which is also a sensitivity stage; that pass is skipped")
# fail fast: validate every scenario pass input (and the single co-reference) before the long sensitivity passes
validate_scenario_inputs(root)

# 2. sensitivity passes (the adopted stage is never re-run)
for (sg in setdiff(SENSITIVITY_STAGES, stage)) {
  cat(sprintf("\n==== sensitivity pass: binding stage %s ====\n", sg))
  run_sensitivity_pass(root, sg, timing_file = timing)
}

# 3. scenario passes: the co-reference first (with the extra steps), then the other non-reference scenarios
grid <- read_scenario_grid(root)   # validated right after the primary pass
coref <- grid$id[grid$is_coreference]
cat(sprintf("\n==== scenario pass (co-reference): %s ====\n", coref))
run_scenario_pass(root, coref, steps = c(SCENARIO_STEPS, COREFERENCE_EXTRA_STEPS), step_env = COREFERENCE_STEP_ENV, timing_file = timing)
for (id in setdiff(grid$id[!grid$is_reference], coref)) {
  cat(sprintf("\n==== scenario pass: %s ====\n", id))
  run_scenario_pass(root, id, timing_file = timing)
}

# 4. training-crossover pass (reference scenario, V5_TRAINING_MODEL=crossover)
cat("\n==== training-crossover pass ====\n")
run_training_crossover_pass(root, timing_file = timing)

# 5. summaries: across binding stages and across scenarios
t0 <- Sys.time()
ss <- sensitivity_summary(root, setdiff(SENSITIVITY_STAGES, stage))
write.csv(ss, "output/results/sensitivity_summary.csv", row.names = FALSE)
append_timing(timing, "summary", "sensitivity_summary.csv", as.numeric(difftime(Sys.time(), t0, units = "secs")), "ok")
print(ss[ss$metric %in% c("mean_steady_state_occupancy_4.5mg", "elpd_primary"), c("stage", "metric", "item", "value", "mcse_monte_carlo")],
      digits = 4, row.names = FALSE)
t0 <- Sys.time()
sc <- scenario_summary(root)   # writes output/results/scenario_summary.csv
append_timing(timing, "summary", "scenario_summary.csv", as.numeric(difftime(Sys.time(), t0, units = "secs")), "ok")
print(sc, digits = 4, row.names = FALSE)

# 6. report steps, after every pass (figures 10 and tables 11 stay deferred-fail)
failed <- c(failed, run_steps(REPORT_STEPS, root, "report", file.path(root, "output", "logs"), timing))

# 7. the package record, LAST (ruling R1): package_versions.csv and sessionInfo.txt; a failure is reported at the end
failed <- c(failed, run_steps(SESSION_INFO_STEP, root, "session", file.path(root, "output", "logs"), timing, deferred = SESSION_INFO_STEP))

append_timing(timing, "total", "run_all.R", as.numeric(difftime(Sys.time(), t_start, units = "secs")), "ok")
if (length(failed)) stop("the pipeline ran to the end, but these steps FAILED and must be rerun after a fix: ",
                         paste(failed, collapse = ", "), " (logs in output/logs/)")
cat(sprintf("\nPipeline finished in %.1f h. Timings: %s\n", as.numeric(difftime(Sys.time(), t_start, units = "hours")), timing))
