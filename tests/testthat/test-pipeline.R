# R3b item 4 and section 6: the run driver's sensitivity-path logic (output directories, no overwrite of primary
# results, the freeze behaviour) and script 07's summary mode. Every pass runs real Rscript processes on small fake
# scripts in a temporary model root; nothing touches the repository's output/.

repo <- normalizePath(file.path("..", ".."), winslash = "/")

wcsv <- function(d, f) { dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE); utils::write.csv(d, f, row.names = FALSE); f }
prov <- function(d) cbind(d, source = "fake", location = "fake", verified = "yes")

# A temporary model root: the real R/ (the fake scripts use source_all() and freeze_stage()), fake data, fake scripts,
# and a primary output/results as the primary pass would leave it (stage J adopted, a primary manifest with stage T pins).
fake_root <- function(scripts) {
  root <- normalizePath(tempfile("v5root_"), winslash = "/", mustWork = FALSE); dir.create(root)
  file.copy(file.path(repo, "R"), root, recursive = TRUE)
  wcsv(prov(data.frame(x = 1:3)), file.path(root, "data", "test", "fake_test.csv"))
  wcsv(prov(data.frame(x = 1)), file.path(root, "data", "training", "fake_train.csv"))
  dir.create(file.path(root, "scripts"))
  for (nm in names(scripts)) writeLines(scripts[[nm]], file.path(root, "scripts", nm))
  res <- file.path(root, "output", "results"); dir.create(res, recursive = TRUE)
  writeLines("J", file.path(res, "binding_stage.txt"))
  for (sg in c("A", "A2", "J")) { saveRDS(list(stage = sg), file.path(res, sprintf("exposure_cache_%s.rds", sg)))
                                  saveRDS(list(stage = sg), file.path(res, sprintf("binding_params_%s.rds", sg))) }
  wcsv(data.frame(stage = "A", RMSE = 30), file.path(res, "pet_metrics.csv"))
  wcsv(data.frame(hypothesis = "H0", elpd_primary = -0.5, who = "PRIMARY"), file.path(res, "test_elpd.csv"))
  man <- file.path(res, "freeze_manifest.csv")
  old_opt <- options(v5.root = root); on.exit(options(old_opt), add = TRUE)  # the real scripts set v5.root to their work copy
  freeze_stage("B", file.path(root, "data", "training", "fake_train.csv"), manifest = man)
  read_test_data(file.path(root, "data", "test", "fake_test.csv"), "B", manifest = man)   # pins stage T
  root
}

HDR <- 'options(v5.root = normalizePath(".", winslash = "/")); source("R/utils.R"); source_all()'
fake_steps <- list(
  "04_fit_hypotheses.R" = c(HDR,
    'stage <- readLines("output/results/binding_stage.txt")[1]',
    'cache <- readRDS(sprintf("output/results/exposure_cache_%s.rds", stage))',
    'saveRDS(list(stage = stage, cache_stage = cache$stage), "output/results/posterior_H0.rds")',
    'freeze_stage("B", c("output/results/posterior_H0.rds", "output/results/binding_stage.txt"))'),
  "06_test_trials.R" = c(HDR,
    'tt <- read_test_data("data/test/fake_test.csv", "B")',
    'write.csv(data.frame(hypothesis = "H0", elpd_primary = -nrow(tt), who = "SENSITIVITY"), "output/results/test_elpd.csv", row.names = FALSE)'),
  "07_virtual_trials.R" = c(
    'writeLines(Sys.getenv("V5_SCRIPT07_MODE", "full"), "output/results/script07_mode.txt")',
    'write.csv(data.frame(x = 1), "output/results/virtual_summary.csv", row.names = FALSE)',
    'write.csv(data.frame(x = 1), "output/results/virtual_trials.csv", row.names = FALSE)'))
STEPS3 <- names(fake_steps)

test_that("sensitivity outputs go to output/results/sensitivity_stage_<S>/ and only stages A2 and A are allowed", {
  expect_equal(sensitivity_dir("/x", "A2"), file.path("/x", "output", "results", "sensitivity_stage_A2"))
  expect_equal(sensitivity_dir("/x", "A"), file.path("/x", "output", "results", "sensitivity_stage_A"))
  expect_error(sensitivity_dir("/x", "J"), "must be one of")
  expect_error(sensitivity_dir("/x", "B"), "must be one of")
  expect_setequal(SENSITIVITY_STAGES, c("A2", "A"))
})

test_that("the sensitivity passes run 04, 05, 06, 08 and 07 in summary mode, never 09, 10 or 11", {
  expect_setequal(SENSITIVITY_STEPS, c("04_fit_hypotheses.R", "05_calibrate_variability.R", "06_test_trials.R",
                                       "07_virtual_trials.R", "08_test_cytokines.R"))
  expect_false(any(grepl("^(09|10|11)_", SENSITIVITY_STEPS)))
  expect_equal(unname(SENSITIVITY_STEP_ENV[["07_virtual_trials.R"]]), "summary")
  expect_equal(names(SENSITIVITY_STEP_ENV[["07_virtual_trials.R"]]), "V5_SCRIPT07_MODE")
  # every step list names scripts that exist (R13: those later tasks create exist as pending stubs)
  for (s in unique(c(SENSITIVITY_STEPS, PRIMARY_STEPS, REPORT_STEPS, SCENARIO_STEPS, COREFERENCE_EXTRA_STEPS)))
    expect_true(file.exists(file.path(repo, "scripts", s)), info = s)
  expect_equal(PRIMARY_STEPS, c("01_fit_pk.R", "02_binding_bottomup.R", "03_test_pet.R", "03b_scenarios.R", "04_fit_hypotheses.R",
                                "05_calibrate_variability.R", "05b_younger_floor_study.R", "06_test_trials.R", "06b_test_extended.R",
                                "07_virtual_trials.R", "08_test_cytokines.R", "09_sobol.R"))
  expect_equal(REPORT_STEPS, c("13_evidence_and_design.R", "14_pet_design_washout.R", "15_prior_sensitivity.R",
                               "16_prospective_predictions.R", "10_figures.R", "11_tables.R", "12_derived_quantities.R"))
  expect_equal(SCENARIO_STEPS, c("04_fit_hypotheses.R", "05_calibrate_variability.R", "06_test_trials.R", "06b_test_extended.R"))
  expect_equal(COREFERENCE_EXTRA_STEPS, c("07_virtual_trials.R", "08_test_cytokines.R"))
  expect_equal(unname(COREFERENCE_STEP_ENV[["07_virtual_trials.R"]]), "summary")
  expect_equal(PRIMARY_STEPS[1:6], c("01_fit_pk.R", "02_binding_bottomup.R", "03_test_pet.R", "03b_scenarios.R", "04_fit_hypotheses.R",
                                     "05_calibrate_variability.R"))
  expect_equal(which(PRIMARY_STEPS == "05b_younger_floor_study.R"), which(PRIMARY_STEPS == "05_calibrate_variability.R") + 1L)
  expect_setequal(DEFERRED_FAIL_STEPS, c("10_figures.R", "11_tables.R"))   # 05b is a required step (its output is cited)
})

test_that("the driver refuses to start over a freeze manifest or existing sensitivity output, and says how to archive", {
  root <- normalizePath(tempfile("clean_"), winslash = "/", mustWork = FALSE); dir.create(file.path(root, "output", "results"), recursive = TRUE)
  expect_silent(check_clean_start(root))
  writeLines("x", file.path(root, "output", "results", "freeze_manifest.csv"))
  expect_error(check_clean_start(root), "freeze manifest already exists.*archiv")
  unlink(file.path(root, "output", "results", "freeze_manifest.csv"))
  dir.create(file.path(root, "output", "results", "sensitivity_stage_A2"))
  expect_error(check_clean_start(root), "Sensitivity output already exists.*sensitivity_stage_A2.*archiv")
})

test_that("check_clean_start refuses leftover scenario output", {
  mk <- function() { r <- normalizePath(tempfile("clean_"), winslash = "/", mustWork = FALSE)
                     dir.create(file.path(r, "output", "results"), recursive = TRUE); r }
  for (d in c("scenario_linear_k0.1", "sensitivity_training_crossover", "scenarios")) {
    root <- mk(); dir.create(file.path(root, "output", "results", d))
    expect_error(check_clean_start(root), paste0("Scenario output already exists.*", d, ".*archiv"), info = d)
  }
  root <- mk()   # plain files named scenario_* (03b's CSVs) are not leftover passes
  writeLines("x", file.path(root, "output", "results", "scenario_grid.csv"))
  expect_silent(check_clean_start(root))
})

test_that("run_all.R guards first, then runs the primary pass, the sensitivity passes and the summary", {
  s <- readLines(file.path(repo, "scripts", "run_all.R")); txt <- paste(s, collapse = "\n")
  first <- function(p) which(grepl(p, s, fixed = TRUE))[1]
  expect_true(is.finite(first("check_clean_start(root)")))
  expect_lt(first("check_clean_start(root)"), first("run_steps("))
  expect_lt(first("run_steps("), first("run_sensitivity_pass("))
  expect_lt(first("run_sensitivity_pass("), first("sensitivity_summary("))
  for (p in c("sensitivity_summary.csv", "run_timing.txt", "sessionInfo.txt", "setdiff(SENSITIVITY_STAGES, stage)"))
    expect_true(grepl(p, txt, fixed = TRUE), info = p)
})

test_that("run_all.R clears 03b's smoke switch before any step runs, and its header names 03b", {
  s <- readLines(file.path(repo, "scripts", "run_all.R")); txt <- paste(s, collapse = "\n")
  first <- function(p) which(grepl(p, s, fixed = TRUE))[1]
  # a V5_03B_SMOKE=1 left in the shell after a scratch smoke run would turn the production 03b into a 20-draw subset run
  # (run_step() starts every script with system2(), which inherits this process's environment)
  expect_true(is.finite(first("Sys.unsetenv(\"V5_03B_SMOKE\")")))
  expect_lt(first("Sys.unsetenv(\"V5_03B_SMOKE\")"), first("run_steps("))
  expect_lt(first("Sys.unsetenv(\"V5_03B_SMOKE\")"), first("run_sensitivity_pass("))
  expect_true(grepl("03b", txt, fixed = TRUE))
})

test_that("a work copy holds only the stage's inputs, names the stage, and has no freeze manifest", {
  root <- fake_root(fake_steps); work <- file.path(root, "output", "sensitivity_work", "stage_A2")
  prepare_sensitivity_workspace(root, "A2", work)
  wres <- file.path(work, "output", "results")
  expect_setequal(list.files(wres), c("binding_stage.txt", sensitivity_inputs("A2")))
  expect_equal(readLines(file.path(wres, "binding_stage.txt")), "A2")
  expect_false(file.exists(file.path(wres, "freeze_manifest.csv")))
  expect_true(all(dir.exists(file.path(work, c("R", "scripts", "data")))))
  expect_equal(readRDS(file.path(wres, "exposure_cache_A2.rds"))$stage, "A2")       # never another stage's cache
  expect_error(prepare_sensitivity_workspace(root, "J", work), "unknown sensitivity stage")
  unlink(file.path(root, "output", "results", "binding_params_A2.rds"))
  expect_error(prepare_sensitivity_workspace(root, "A2", work), "missing input file.*binding_params_A2.rds")
  expect_error(prepare_sensitivity_workspace(root, "A", file.path(root, "output", "results", "w")), "must not live inside output/results")
  writeLines("A", file.path(root, "output", "results", "binding_stage.txt"))
  expect_error(prepare_sensitivity_workspace(root, "A", work), "ADOPTED stage")
})

test_that("a sensitivity pass writes only to its own directory and its own manifest; the primary results and manifest are untouched", {
  root <- fake_root(fake_steps); res <- file.path(root, "output", "results")
  before <- hash_dir_files(res); man_rows <- utils::read.csv(file.path(res, "freeze_manifest.csv"))
  tf <- file.path(root, "output", "logs", "run_timing.txt")
  run_sensitivity_pass(root, "A2", steps = STEPS3, timing_file = tf, echo = FALSE)
  dest <- sensitivity_dir(root, "A2")
  # primary outputs and the primary manifest are byte-identical; no file was added to output/results itself
  expect_identical(hash_dir_files(res), before)
  expect_equal(utils::read.csv(file.path(res, "freeze_manifest.csv")), man_rows)
  expect_equal(utils::read.csv(file.path(res, "test_elpd.csv"))$who, "PRIMARY")
  # the pass's own results, from its own stage
  expect_equal(utils::read.csv(file.path(dest, "test_elpd.csv"))$who, "SENSITIVITY")
  expect_equal(readRDS(file.path(dest, "posterior_H0.rds"))$cache_stage, "A2")
  expect_equal(readLines(file.path(dest, "binding_stage.txt")), "A2")
  expect_equal(readLines(file.path(dest, "script07_mode.txt")), "summary")            # the driver's switch reached 07
  # the pass froze stage B in its OWN manifest, pinned the same test file, and kept that manifest under a distinct name
  expect_false(file.exists(file.path(dest, "freeze_manifest.csv")))
  sm <- utils::read.csv(file.path(dest, SENSITIVITY_MANIFEST_NAME))
  expect_true(all(c("B", "T") %in% sm$stage))
  expect_equal(sm$sha256[sm$stage == "T"], man_rows$sha256[man_rows$stage == "T"])
  expect_false(any(grepl("^([A-Za-z]:|/)", sm$file)))                              # R5 D15: root-relative, no machine-specific paths
  expect_false(any(grepl("sensitivity_work", sm$file, fixed = TRUE)))               # relative to the work copy's own root
  # the pass hashes its OWN work-copy files, never the primary's: the primary binding_stage.txt says "J", the work copy's
  # says "A2", so the frozen row's sha256 must equal the hash of "A2" and differ from the primary file's hash
  prim_stage <- file.path(res, "binding_stage.txt"); a2 <- tempfile(); writeLines("A2", a2)
  bs <- sm[sm$stage == "B" & sm$file == "output/results/binding_stage.txt", ]
  expect_equal(nrow(bs), 1)
  expect_equal(bs$sha256, sha_file(a2))
  expect_false(identical(bs$sha256, sha_file(prim_stage)))
  # inputs and the full virtual-trial file are not copied back; a README is written; the work copy is removed
  expect_false(any(c("exposure_cache_A2.rds", "virtual_trials.csv", "pet_metrics.csv") %in% list.files(dest)))
  expect_true(file.exists(file.path(dest, "README.md")))
  expect_false(dir.exists(file.path(root, "output", "sensitivity_work", "stage_A2")))
  # per-step timings and logs
  tm <- utils::read.delim(tf)
  expect_equal(tm$step, STEPS3); expect_true(all(tm$status == "ok")); expect_equal(unique(tm$pass), "sensitivity_A2")
  expect_true(all(file.exists(file.path(root, "output", "logs", "sensitivity_stage_A2", sub("[.]R$", ".log", STEPS3)))))
  # never overwrites an existing sensitivity directory, and the clean-start guard now refuses
  expect_error(run_sensitivity_pass(root, "A2", steps = STEPS3, timing_file = tf, echo = FALSE), "refusing to overwrite")
  unlink(file.path(res, "freeze_manifest.csv"))
  expect_error(check_clean_start(root), "Sensitivity output already exists")
})

test_that("a pass that writes into the primary output/results is stopped and nothing is collected", {
  bad <- fake_steps
  bad[["06_test_trials.R"]] <- c(bad[["06_test_trials.R"]],
    'write.csv(data.frame(x = 2), "../../results/test_elpd.csv", row.names = FALSE)')   # work copy is output/sensitivity_work/stage_A2
  root <- fake_root(bad)
  expect_error(run_sensitivity_pass(root, "A2", steps = STEPS3, timing_file = tempfile(), echo = FALSE), "changed primary output.*test_elpd.csv")
  expect_false(dir.exists(sensitivity_dir(root, "A2")))
})

test_that("a failing step stops the pass with its log; a figure/table failure is logged, the run continues and is reported", {
  st <- fake_steps; st[["06_test_trials.R"]] <- 'stop("deliberate failure in 06")'
  root <- fake_root(st); tf <- tempfile()
  expect_error(run_sensitivity_pass(root, "A2", steps = STEPS3, timing_file = tf, echo = FALSE), "06_test_trials.R failed.*deliberate failure")
  expect_false(dir.exists(sensitivity_dir(root, "A2")))
  writeLines('stop("figure failure")', file.path(root, "scripts", "10_figures.R"))
  writeLines('writeLines("ran", "after.txt")', file.path(root, "scripts", "11_tables.R"))
  writeLines('stop("05b failure")', file.path(root, "scripts", "05b_younger_floor_study.R"))
  tf2 <- tempfile()
  expect_warning(failed <- run_steps(c("10_figures.R", "11_tables.R"), root, "primary", file.path(root, "logs"), tf2, echo = FALSE),
                 "step 10_figures.R failed")
  expect_equal(failed, "10_figures.R")
  expect_true(file.exists(file.path(root, "after.txt")))
  expect_equal(utils::read.delim(tf2)$status, c("FAILED (deferred; run continued)", "ok"))
  expect_error(run_steps(c("05b_younger_floor_study.R", "11_tables.R"), root, "primary", file.path(root, "logs"), tempfile(), echo = FALSE),
               "05b_younger_floor_study.R failed.*05b failure")                          # 05b is required
  rs <- paste(readLines(file.path(repo, "scripts", "run_all.R")), collapse = " ")
  expect_false(grepl("V5_SKIP_05B", rs, fixed = TRUE))
  expect_match(rs, "these steps FAILED", fixed = TRUE)
})

test_that("test-file pins of a pass must match the primary pass's pins", {
  d <- tempfile(); dir.create(d); withr::local_options(v5.root = d); f1 <- file.path(d, "a", "t.csv"); f2 <- file.path(d, "b", "t.csv")
  wcsv(prov(data.frame(x = 1)), f1); wcsv(prov(data.frame(x = 2)), f2); tr <- wcsv(prov(data.frame(y = 1)), file.path(d, "tr.csv"))
  m1 <- file.path(d, "m1.csv"); m2 <- file.path(d, "m2.csv")
  freeze_stage("B", tr, manifest = m1); read_test_data(f1, "B", manifest = m1)
  freeze_stage("B", tr, manifest = m2); read_test_data(f2, "B", manifest = m2)
  expect_error(check_test_pins(m2, m1), "differ from the primary pass: t.csv")
  expect_silent(check_test_pins(m1, m1))
  expect_error(check_test_pins(file.path(d, "none.csv"), m1), "wrote no freeze manifest")
})

# ---- script 07 summary mode (the one permitted edit to R3a's scripts) ----
# The REAL script 07 runs in a temporary root whose R/ is the real one plus a stub file sourced last (zzz_), which replaces
# the simulation functions with cheap deterministic ones and records which task sets and power runs were requested.
stub_07 <- c(
  'read_test_data <- function(file, stage, manifest = NULL) readRDS(file.path(v5_root(), "fake_tt.rds"))',
  'default_n_workers <- function() 1L',
  'effect_eligibility <- function(fits, cache, day = 84, threshold_pp = 0.5) data.frame(hypothesis = c("H0", "H1", "H2", "H3"),',
  '  day = day, net_effect_pp = c(0, 5, 0, 5), threshold_pp = threshold_pp, eligible = c(FALSE, TRUE, FALSE, TRUE),',
  '  sobol_role = "stub", power_role = c("type I error check (no drug term)", "power", "not run", "power"))',
  'run_vt_task <- function(task) {',
  '  cat(task$meta$set, "\\n", file = file.path(v5_root(), "vt_calls.txt"), append = TRUE)',
  '  d <- (seq_len(40) - 20) / 20',
  '  v <- data.frame(draw = rep(1:4, each = 10), rep = rep(1:10, 4), diff = d, sd_ldn = 1, sd_pbo = 1)',
  '  for (cut in c(15, 30, 50)) { v[[paste0("resp", cut, "_ldn")]] <- 0.45 - cut / 200 + d / 20; v[[paste0("resp", cut, "_pbo")]] <- 0.35 - cut / 200 + d / 20 }',
  '  attr(v, "pain_end_clip") <- data.frame(arm = c("ldn", "placebo"), low = 0, high = 0, draw = 1)',
  '  attr(v, "baseline_parent") <- list(mu = 6, sigma = 1.5, matched = TRUE)',
  '  v }',
  'power_curves <- function(fits, oms, designs, cache, hyps, ns, n_rep, n_draws, map, roles) {',
  '  cat("power\\n", file = file.path(v5_root(), "power_calls.txt"), append = TRUE)',
  '  do.call(rbind, lapply(c("H0", hyps), function(h) data.frame(hypothesis = h, role = "stub", trial = "final", n_per_arm = ns,',
  '    rej_rate_with_model_unc = 0.05, rej_rate_sampling_only = 0.05, crit_diff_with_model_unc = -1, crit_diff_sampling_only = -1,',
  '    n_reps = n_rep))) }')

fake_tt <- function() {
  base <- data.frame(trial = "final", schedule = c("0:4.5", "0:0"), day = 84, baseline_nrs = c(6.3, 6.2), baseline_sd = c(1.3, 1.6),
                     n = c(50, 50), lo95 = NA_real_, hi95 = NA_real_, location = "", stringsAsFactors = FALSE)
  ch <- cbind(base, arm = c("ldn", "placebo"), endpoint = "change_nrs", estimand = "change from baseline", mean = c(-1.3, -0.9), se = 0.2)
  df <- cbind(base[1, ], arm = "ldn", endpoint = "diff_nrs", estimand = "difference in change", mean = -0.4, se = 0.28)
  rs <- do.call(rbind, lapply(c(15, 30, 50), function(cut) { k <- c(ldn = 20, placebo = 13) - (cut - 15) / 5
    cbind(base, arm = c("ldn", "placebo"), endpoint = paste0("resp", cut), estimand = "responders", mean = k / 50, se = NA_real_) }))
  rs$location <- sprintf("(%d of 50)", as.integer(round(rs$mean * 50)))
  rbind(ch, df, rs)
}

run_07 <- function(mode) {
  root <- normalizePath(tempfile("s07_"), winslash = "/", mustWork = FALSE); dir.create(root)
  file.copy(file.path(repo, "R"), root, recursive = TRUE)
  writeLines(stub_07, file.path(root, "R", "zzz_test_stubs.R"))
  dir.create(file.path(root, "scripts")); file.copy(file.path(repo, "scripts", "07_virtual_trials.R"), file.path(root, "scripts"))
  dir.create(file.path(root, "data", "params"), recursive = TRUE)
  file.copy(file.path(repo, "data", "params", "baseline_bounds.csv"), file.path(root, "data", "params"))
  res <- file.path(root, "output", "results"); dir.create(res, recursive = TRUE)
  writeLines("J", file.path(res, "binding_stage.txt")); saveRDS(list(), file.path(res, "exposure_cache_J.rds"))
  for (h in c("H0", "H1", "H2", "H3")) saveRDS(list(draws = matrix(0, 10, 1, dimnames = list(NULL, "mu_p"))), file.path(res, sprintf("posterior_%s.rds", h)))
  om <- data.frame(hypothesis = c("H0", "H1", "H2", "H3"), omega_p = 2, omega_e = 0.01)
  wcsv(om, file.path(res, "omegas.csv"))
  wcsv(rbind(cbind(calibration = "primary: x", om), cbind(calibration = "SENSITIVITY: y", transform(om, omega_p = 0.7))),
       file.path(res, "omegas_sd_sensitivity.csv"))
  saveRDS(fake_tt(), file.path(root, "fake_tt.rds"))
  r <- run_step("07_virtual_trials.R", root, file.path(root, "s07.log"), env = if (is.null(mode)) character(0) else c(V5_SCRIPT07_MODE = mode))
  list(root = root, res = res, status = r$status, log = readLines(r$log, warn = FALSE),
       calls = if (file.exists(file.path(root, "vt_calls.txt"))) trimws(readLines(file.path(root, "vt_calls.txt"))) else character(0),
       power = file.exists(file.path(root, "power_calls.txt")))
}
POWER_FILES <- c("power_curve.csv", "power_null_check.csv", "power_curve_sd_sensitivity.csv", "virtual_summary_sd_sensitivity.csv")

test_that("script 07 in summary mode writes the summary and responder files and no power or SD-sensitivity file", {
  r <- run_07("summary")
  expect_equal(r$status, 0L, info = paste(utils::tail(r$log, 20), collapse = "\n"))
  for (f in c("virtual_summary.csv", "responder_scores.csv", "virtual_trials_sample.csv", "effect_eligibility.csv"))
    expect_true(file.exists(file.path(r$res, f)), info = f)
  for (f in POWER_FILES) expect_false(file.exists(file.path(r$res, f)), info = f)
  expect_false(r$power)                                         # power_curves() never called
  expect_false("sd_sens" %in% r$calls)                          # no SD-sensitivity virtual trials
  expect_setequal(unique(r$calls), c("main", "resp"))
  rs <- utils::read.csv(file.path(r$res, "responder_scores.csv"))
  expect_equal(nrow(rs), 4 * 3)                                  # 4 hypotheses x 3 cuts for the one fake trial
  expect_true(all(c("ppp_two_sided", "obs_diff") %in% names(rs)))
})

test_that("script 07 without the switch (full mode) still writes the power and SD-sensitivity files; a bad mode stops", {
  r <- run_07(NULL)
  expect_equal(r$status, 0L, info = paste(utils::tail(r$log, 20), collapse = "\n"))
  for (f in c("virtual_summary.csv", "responder_scores.csv", POWER_FILES)) expect_true(file.exists(file.path(r$res, f)), info = f)
  expect_true(r$power); expect_true("sd_sens" %in% r$calls)
  b <- run_07("fast")
  expect_false(b$status == 0L)
  expect_true(any(grepl("V5_SCRIPT07_MODE must be 'full' or 'summary'", b$log, fixed = TRUE)))
})

# ---- R5 D3/D4/D10: scenario passes, training-crossover pass, report steps ----
SC_IDS <- c("fpdose_k0.1", "fpdose_k1", "linear_k0.1", "linear_k1")
sc_grid <- function(smoke = FALSE) data.frame(id = SC_IDS, pk_structure = c("fp_dose", "fp_dose", "linear", "linear"),
  kpuu_BN = c(0.1, 1, 0.1, 1), is_reference = c(TRUE, FALSE, FALSE, FALSE), is_coreference = c(FALSE, FALSE, TRUE, FALSE), smoke_run = smoke)

sc_steps <- list(
  "04_fit_hypotheses.R" = c(HDR,
    'writeLines(sha_file("output/results/pk_fit.rds"), "output/results/pk_sha.txt")',
    'writeLines(Sys.getenv("V5_TRAINING_MODEL", "none"), "output/results/training_mode.txt")',
    # like the real script 04 (Task 12): the training likelihood of every chain, which the training-crossover pass verifies
    'write.csv(data.frame(hypothesis = rep(c("H0", "H1"), each = 2), chain = 1:2, training_model = Sys.getenv("V5_TRAINING_MODEL", "arms")), "output/results/mcmc_diagnostics.csv", row.names = FALSE)',
    'writeLines(readLines("output/results/binding_stage.txt")[1], "output/results/stage_seen.txt")',
    'freeze_stage("B", c("output/results/exposure_cache_J.rds", "output/results/binding_stage.txt"))'),
  "05_calibrate_variability.R" = 'write.csv(data.frame(x = 1), "output/results/omegas.csv", row.names = FALSE)',
  "06_test_trials.R" = c(HDR,
    'tt <- read_test_data("data/test/fake_test.csv", "B")',
    'write.csv(data.frame(hypothesis = c("H0","H1","H2","H3"), elpd_primary = c(-1, -2, -3, -4), who = "PASS"), "output/results/test_elpd.csv", row.names = FALSE)'),
  "06b_test_extended.R" = 'write.csv(data.frame(set = c("primary", "extended", "extended", "extended"), hypothesis = c("H0", "H0", "H1", "H3"), elpd = c(-1, -10, -20, -30), mcse = 0.1), "output/results/test_extended_elpd.csv", row.names = FALSE)',
  "07_virtual_trials.R" = c('writeLines(Sys.getenv("V5_SCRIPT07_MODE", "full"), "output/results/script07_mode.txt")',
                            'write.csv(data.frame(x = 1), "output/results/virtual_trials.csv", row.names = FALSE)'),
  "08_test_cytokines.R" = 'write.csv(data.frame(x = 1), "output/results/cytokines.csv", row.names = FALSE)')
SC_STEPS4 <- SCENARIO_STEPS

# fake_root() plus what 03b leaves: the grid, the per-scenario input folders, the two PK fits and the scenario CSVs.
scenario_root <- function(scripts = sc_steps, smoke = FALSE) {
  root <- fake_root(scripts); res <- file.path(root, "output", "results")
  wcsv(sc_grid(smoke), file.path(res, "scenario_grid.csv"))
  for (id in SC_IDS) { d <- file.path(res, "scenarios", id); dir.create(d, recursive = TRUE)
    saveRDS(list(id = id), file.path(d, "exposure_cache_J.rds"))
    g <- sc_grid()[match(id, SC_IDS), ]
    saveRDS(list(scenario = id, pk_structure = g$pk_structure, pk_fit_file = SCENARIO_PK_FILES[[g$pk_structure]], kpuu_BN = g$kpuu_BN),
            file.path(d, "binding_params_J.rds"))
    wcsv(data.frame(id = id, RMSE = 12), file.path(d, "pet_metrics.csv")); writeLines("J", file.path(d, "binding_stage.txt")) }
  saveRDS(list(tag = "fp_dose", dose_model = "fp_dose"), file.path(res, "pk_fit.rds"))
  saveRDS(list(tag = "linear", dose_model = "linear"), file.path(res, "pk_fit_linear.rds"))
  wcsv(do.call(rbind, lapply(SC_IDS, function(id) data.frame(id = id, window = c("primary", "sensitivity"), consistent = c(id != "fpdose_k1", FALSE)))),
       file.path(res, "scenario_central_exclusion.csv"))
  wcsv(do.call(rbind, lapply(seq_along(SC_IDS), function(i) data.frame(id = SC_IDS[i], dose_mg = c(1.5, 4.5, 6), mean_RO = c(0.5, 0.8, 0.9) - i / 100))),
       file.path(res, "scenario_occupancy.csv"))
  wcsv(data.frame(hypothesis = c("H0", "H1", "H2", "H3"), elpd_primary = c(-0.5, -1.5, -2.5, -3.5), who = "PRIMARY"), file.path(res, "test_elpd.csv"))
  wcsv(data.frame(set = c("primary", "extended", "extended", "extended"), hypothesis = c("H0", "H0", "H1", "H3"), elpd = c(-9, -5, -6, -8), mcse = 0.1),
       file.path(res, "test_extended_elpd.csv"))
  root
}

test_that("scenario pass copies its inputs and never writes primary results", {
  root <- scenario_root(); res <- file.path(root, "output", "results"); tf <- file.path(root, "output", "logs", "run_timing.txt")
  before <- hash_dir_files(res); sbefore <- hash_dir_files(file.path(res, "scenarios", "linear_k1"))
  run_scenario_pass(root, "linear_k1", steps = SC_STEPS4, timing_file = tf, echo = FALSE)
  expect_identical(hash_dir_files(res), before)                                  # nothing added to or changed in output/results
  expect_identical(hash_dir_files(file.path(res, "scenarios", "linear_k1")), sbefore)
  dest <- scenario_dir(root, "linear_k1")
  expect_equal(dest, file.path(res, "scenario_linear_k1"))
  # R12: the linear PK fit reached the work copy as pk_fit.rds, byte for byte
  expect_equal(readLines(file.path(dest, "pk_sha.txt")), sha_file(file.path(res, "pk_fit_linear.rds")))
  expect_equal(readLines(file.path(dest, "stage_seen.txt")), "J")
  expect_equal(readLines(file.path(dest, "training_mode.txt")), "none")             # a scenario pass never trains in crossover mode
  expect_equal(readRDS(file.path(dest, "binding_params_J.rds"))$scenario, "linear_k1")   # the scenario's own binding parameters
  expect_equal(utils::read.csv(file.path(dest, "test_elpd.csv"))$who[1], "PASS")
  expect_true(file.exists(file.path(dest, "test_extended_elpd.csv")))
  # inputs identical to their sources and the full virtual-trial file are not copied back; the work copy's manifest is kept
  expect_false(any(c("exposure_cache_J.rds", "pet_metrics.csv", "pk_fit.rds", "virtual_trials.csv") %in% list.files(dest)))
  expect_false(file.exists(file.path(dest, "freeze_manifest.csv")))
  sm <- utils::read.csv(file.path(dest, SENSITIVITY_MANIFEST_NAME)); expect_true(all(c("B", "T") %in% sm$stage))
  txt <- paste(readLines(file.path(dest, "README.md")), collapse = "\n")
  # source paths relative to the model root, never the machine's absolute path (design D15; R5 verification M6)
  for (p in c("linear_k1", "linear", "kpuu_BN", "- pk_fit.rds <- output/results/pk_fit_linear.rds",
              "- exposure_cache_J.rds <- output/results/scenarios/linear_k1/exposure_cache_J.rds",
              "- binding_stage.txt <- output/results/scenarios/linear_k1/binding_stage.txt (content: J).", SC_STEPS4))
    expect_true(grepl(p, txt, fixed = TRUE), info = p)
  expect_false(grepl(root, txt, fixed = TRUE)); expect_false(grepl("[A-Za-z]:/", txt))
  expect_false(grepl(MCMC_EXTENSION_README_LINE, txt, fixed = TRUE))            # the extension rule did not run in this pass
  expect_false(dir.exists(file.path(root, "output", "sensitivity_work", "scenario_linear_k1")))
  tm <- utils::read.delim(tf); expect_equal(tm$step, SC_STEPS4); expect_equal(unique(tm$pass), "scenario_linear_k1"); expect_true(all(tm$status == "ok"))
  expect_true(all(file.exists(file.path(root, "output", "logs", "scenario_linear_k1", sub("[.]R$", ".log", SC_STEPS4)))))
  expect_error(run_scenario_pass(root, "linear_k1", steps = SC_STEPS4, timing_file = tf, echo = FALSE), "refusing to overwrite")
  # an fp_dose scenario gets the root pk_fit.rds
  run_scenario_pass(root, "fpdose_k1", steps = SC_STEPS4, timing_file = tf, echo = FALSE)
  expect_equal(readLines(file.path(scenario_dir(root, "fpdose_k1"), "pk_sha.txt")), sha_file(file.path(res, "pk_fit.rds")))
  expect_identical(hash_dir_files(res)[names(before)], before)
})

# R5 verification M6: pass READMEs carry no machine-specific path, and say when the chain-extension rule (ruling R29) ran.
test_that("relativize_readme_paths removes the model root from source paths and leaves everything else alone", {
  root <- normalizePath(tempfile("rel root (v1.2)+x_"), winslash = "/", mustWork = FALSE)   # spaces, dots, parentheses, plus
  l <- c("# Scenario pass: linear_k1", "",
         paste0("- pk_fit.rds <- ", root, "/output/results/pk_fit_linear.rds"),
         paste0("- binding_stage.txt <- ", root, "/output/results/scenarios/linear_k1/binding_stage.txt (content: J)."),
         paste0("two paths: ", root, "/a.csv and ", root, "/b/c.csv"),
         paste0("a sibling folder is not the root: ", root, "_old/x.csv"),
         "No environment variables were set for the steps.")
  r <- relativize_readme_paths(l, root)
  expect_equal(r[3], "- pk_fit.rds <- output/results/pk_fit_linear.rds")
  expect_equal(r[4], "- binding_stage.txt <- output/results/scenarios/linear_k1/binding_stage.txt (content: J).")
  expect_equal(r[5], "two paths: a.csv and b/c.csv")
  expect_equal(r[6], l[6])
  expect_equal(r[c(1, 2, 7)], l[c(1, 2, 7)])
  expect_identical(relativize_readme_paths(l, paste0(root, "/")), r)              # a trailing slash on the root changes nothing
  if (.Platform$OS.type == "windows") expect_equal(relativize_readme_paths(toupper(l[3]), root), "- PK_FIT.RDS <- OUTPUT/RESULTS/PK_FIT_LINEAR.RDS")
  expect_identical(relativize_readme_paths(r, root), r)                          # idempotent: an already relative README is unchanged
})

test_that("a pass README says when the MCMC chain-extension rule (ruling R29) ran, and only then", {
  expect_equal(MCMC_EXTENSION_README_LINE, "The MCMC chain-extension rule (ruling R29) ran in this pass: see mcmc_extension.csv.")
  st <- sc_steps
  st[["04_fit_hypotheses.R"]] <- c(st[["04_fit_hypotheses.R"]],
    'write.csv(data.frame(hypothesis = "H1", factor = 2, passes_after = TRUE), "output/results/mcmc_extension.csv", row.names = FALSE)')
  root <- scenario_root(st)
  run_scenario_pass(root, "linear_k1", steps = SC_STEPS4, timing_file = tempfile(), echo = FALSE)
  d <- scenario_dir(root, "linear_k1")
  expect_true(file.exists(file.path(d, "mcmc_extension.csv")))
  rl <- readLines(file.path(d, "README.md"))
  expect_equal(sum(rl == MCMC_EXTENSION_README_LINE), 1L)
  expect_false(any(grepl(root, rl, fixed = TRUE)))
  root2 <- scenario_root(); run_scenario_pass(root2, "linear_k1", steps = SC_STEPS4, timing_file = tempfile(), echo = FALSE)   # no record
  expect_false(any(readLines(file.path(scenario_dir(root2, "linear_k1"), "README.md")) == MCMC_EXTENSION_README_LINE))
})

test_that("a scenario work copy holds the folder's four files plus the pass's PK fit under the name pk_fit.rds", {
  root <- scenario_root(); res <- file.path(root, "output", "results")
  for (id in c("linear_k0.1", "fpdose_k1")) {
    work <- file.path(root, "output", "sensitivity_work", id); inp <- scenario_pass_inputs(root, id)
    prepare_pass_workspace(root, paste("scenario pass", id), inp$files, work, binding_stage = inp$binding_stage)
    w <- file.path(work, "output", "results")
    expect_setequal(list.files(w), c(SCENARIO_INPUT_FILES, "pk_fit.rds"))
    src <- file.path(res, if (grepl("^linear", id)) "pk_fit_linear.rds" else "pk_fit.rds")
    expect_equal(sha_file(file.path(w, "pk_fit.rds")), sha_file(src), info = id)
    expect_equal(readRDS(file.path(w, "binding_params_J.rds"))$scenario, id)
    expect_false(file.exists(file.path(w, "freeze_manifest.csv")))
  }
})

test_that("prepare_pass_workspace renames inputs, records extra_env, refuses missing inputs and a work copy inside output/results", {
  root <- scenario_root(); res <- file.path(root, "output", "results"); work <- file.path(root, "output", "sensitivity_work", "w")
  inp <- c("pk_fit.rds" = file.path(res, "pk_fit_linear.rds"), "pet_metrics.csv" = file.path(res, "pet_metrics.csv"))
  prepare_pass_workspace(root, "unit", inp, work, binding_stage = "J", extra_env = c(V5_TRAINING_MODEL = "crossover"))
  expect_setequal(list.files(file.path(work, "output", "results")), c("pk_fit.rds", "pet_metrics.csv", "binding_stage.txt"))
  marker <- paste(readLines(file.path(work, "SENSITIVITY_WORK_COPY.txt")), collapse = "\n")
  expect_match(marker, "V5_TRAINING_MODEL=crossover", fixed = TRUE); expect_match(marker, "pk_fit_linear.rds", fixed = TRUE)
  expect_error(prepare_pass_workspace(root, "unit", c(a.rds = file.path(res, "nope.rds")), work), "unit: missing input file.*nope.rds")
  expect_error(prepare_pass_workspace(root, "unit", inp, file.path(res, "w")), "must not live inside output/results")
})

test_that("a scenario pass refuses the reference, unknown ids and a smoke-run grid", {
  root <- scenario_root(); tf <- tempfile()
  expect_error(run_scenario_pass(root, "fpdose_k0.1", steps = SC_STEPS4, timing_file = tf, echo = FALSE), "reference.*primary pass")
  expect_error(run_scenario_pass(root, "nope", steps = SC_STEPS4, timing_file = tf, echo = FALSE), "not in scenario_grid.csv")
  expect_error(run_training_crossover_pass(scenario_root(smoke = TRUE), steps = SC_STEPS4, timing_file = tf, echo = FALSE), "smoke")
  expect_error(run_scenario_pass(scenario_root(smoke = TRUE), "linear_k1", steps = SC_STEPS4, timing_file = tf, echo = FALSE), "smoke")
  expect_error(scenario_summary(scenario_root(smoke = TRUE)), "smoke")
  unlink(file.path(root, "output", "results", "scenarios", "linear_k1", "pet_metrics.csv"))
  expect_error(run_scenario_pass(root, "linear_k1", steps = SC_STEPS4, timing_file = tf, echo = FALSE), "missing input file.*pet_metrics.csv")
})

test_that("a scenario pass that writes into its own scenarios/<id> inputs is stopped and nothing is collected", {
  bad <- sc_steps; bad[["05_calibrate_variability.R"]] <- 'writeLines("x", "../../results/scenarios/linear_k1/binding_stage.txt")'
  root <- scenario_root(bad)
  expect_error(run_scenario_pass(root, "linear_k1", steps = SC_STEPS4, timing_file = tempfile(), echo = FALSE), "changed primary output.*binding_stage.txt")
  expect_false(dir.exists(scenario_dir(root, "linear_k1")))
})

test_that("the co-reference pass runs the extra steps with script 07 in summary mode; a per-step env wins over the pass env", {
  root <- scenario_root()
  run_scenario_pass(root, "linear_k0.1", steps = c(SC_STEPS4, COREFERENCE_EXTRA_STEPS), step_env = COREFERENCE_STEP_ENV,
                    timing_file = tempfile(), echo = FALSE)
  d <- scenario_dir(root, "linear_k0.1")
  expect_equal(readLines(file.path(d, "script07_mode.txt")), "summary"); expect_true(file.exists(file.path(d, "cytokines.csv")))
  expect_false(file.exists(file.path(d, "virtual_trials.csv")))
  writeLines('writeLines(Sys.getenv("PASS_VAR"), "pv.txt")', file.path(root, "scripts", "zz_env.R"))
  run_steps("zz_env.R", root, "p", file.path(root, "lg"), tempfile(), step_env = list("zz_env.R" = c(PASS_VAR = "step")),
            extra_env = c(PASS_VAR = "pass"), echo = FALSE)
  expect_equal(readLines(file.path(root, "pv.txt")), "step")
  run_steps("zz_env.R", root, "p", file.path(root, "lg"), tempfile(), extra_env = c(PASS_VAR = "pass"), echo = FALSE)
  expect_equal(readLines(file.path(root, "pv.txt")), "pass")
})

test_that("the training-crossover pass uses the root inputs, the crossover env on every step, and its own directory", {
  root <- scenario_root(); res <- file.path(root, "output", "results"); tf <- file.path(root, "output", "logs", "run_timing.txt")
  before <- hash_dir_files(res)
  run_training_crossover_pass(root, steps = SC_STEPS4, timing_file = tf, echo = FALSE)
  d <- file.path(res, "sensitivity_training_crossover")
  expect_identical(hash_dir_files(res)[names(before)], before)
  expect_equal(readLines(file.path(d, "training_mode.txt")), "crossover")
  expect_equal(readLines(file.path(d, "pk_sha.txt")), sha_file(file.path(res, "pk_fit.rds")))
  expect_equal(readRDS(file.path(d, "binding_params_J.rds"))$stage, "J")         # the root binding parameters (fake_root's), not a scenario's
  txt <- paste(readLines(file.path(d, "README.md")), collapse = "\n")
  for (p in c("V5_TRAINING_MODEL=crossover", "fpdose_k0.1", SC_STEPS4, "- pk_fit.rds <- output/results/pk_fit.rds")) expect_true(grepl(p, txt, fixed = TRUE), info = p)
  expect_false(grepl(root, txt, fixed = TRUE))                                  # relative paths (design D15)
  expect_equal(unique(utils::read.delim(tf)$pass), "training_crossover")
  expect_true(all(file.exists(file.path(root, "output", "logs", "training_crossover", sub("[.]R$", ".log", SC_STEPS4)))))
  expect_false(any(c("pk_fit.rds", "exposure_cache_J.rds") %in% list.files(d)))
  expect_equal(unique(utils::read.csv(file.path(d, "mcmc_diagnostics.csv"))$training_model), "crossover")
  expect_error(run_training_crossover_pass(root, steps = SC_STEPS4, timing_file = tf, echo = FALSE), "refusing to overwrite")
})

test_that("check_pass_training_model needs mcmc_diagnostics.csv with the expected training_model on every row", {
  work <- normalizePath(tempfile("tm_"), winslash = "/", mustWork = FALSE); dir.create(file.path(work, "output", "results"), recursive = TRUE)
  f <- file.path(work, "output", "results", "mcmc_diagnostics.csv")
  expect_error(check_pass_training_model(work, "crossover", "unit pass"), "^unit pass: script 04 wrote no mcmc_diagnostics.csv")
  wcsv(data.frame(hypothesis = "H0", chain = 1:2), f)
  expect_error(check_pass_training_model(work, "crossover", "unit pass"), "training_model = 'crossover' on every row.*no training_model column")
  wcsv(data.frame(hypothesis = "H0", chain = 1:2, training_model = c("crossover", "arms")), f)
  expect_error(check_pass_training_model(work, "crossover", "unit pass"), "training_model = 'crossover' on every row.*found: crossover, arms")
  wcsv(data.frame(hypothesis = "H0", chain = 1:2, training_model = c("crossover", NA)), f)
  expect_error(check_pass_training_model(work, "crossover", "unit pass"), "on every row")
  wcsv(data.frame(hypothesis = character(0), chain = integer(0), training_model = character(0)), f)
  expect_error(check_pass_training_model(work, "crossover", "unit pass"), "on every row")
  wcsv(data.frame(hypothesis = "H0", chain = 1:2, training_model = "crossover"), f)
  expect_true(check_pass_training_model(work, "crossover", "unit pass"))
})

test_that("the training-crossover pass stops before collection when script 04 did not train under the crossover likelihood", {
  st <- sc_steps   # a script 04 that ignores V5_TRAINING_MODEL and fits the arms model
  st[["04_fit_hypotheses.R"]] <- sub('Sys.getenv("V5_TRAINING_MODEL", "arms")', '"arms"', st[["04_fit_hypotheses.R"]], fixed = TRUE)
  expect_true(any(grepl('training_model = "arms")', st[["04_fit_hypotheses.R"]], fixed = TRUE)))
  root <- scenario_root(st); res <- file.path(root, "output", "results"); before <- hash_dir_files(res)
  expect_error(run_training_crossover_pass(root, steps = SC_STEPS4, timing_file = tempfile(), echo = FALSE),
               "training-crossover pass: mcmc_diagnostics.csv must report training_model = 'crossover' on every row.*found: arms")
  expect_false(dir.exists(file.path(res, TRAINING_CROSSOVER_DIR)))                 # nothing collected
  expect_identical(hash_dir_files(res), before)
  # a scenario pass does not train in crossover mode and is not checked for it
  run_scenario_pass(root, "linear_k1", steps = SC_STEPS4, timing_file = tempfile(), echo = FALSE)
  expect_equal(unique(utils::read.csv(file.path(scenario_dir(root, "linear_k1"), "mcmc_diagnostics.csv"))$training_model), "arms")
})

test_that("scenario_summary has one row per scenario and takes the reference from the primary", {
  root <- scenario_root(); res <- file.path(root, "output", "results")
  for (id in setdiff(SC_IDS, "fpdose_k0.1")) {
    k <- match(id, SC_IDS)
    wcsv(data.frame(hypothesis = c("H0", "H1", "H2", "H3"), elpd_primary = -c(1, 2, 3, 4) * k), file.path(scenario_dir(root, id), "test_elpd.csv"))
    wcsv(data.frame(set = c("primary", "extended", "extended", "extended"), hypothesis = c("H0", "H0", "H1", "H3"),
                    elpd = -c(0, 1, 2, 3) * k, mcse = 0.1), file.path(scenario_dir(root, id), "test_extended_elpd.csv")) }
  s <- scenario_summary(root)
  expect_equal(names(s), c("id", "pk_structure", "kpuu_BN", "d2_consistent", "mean_RO_4.5", "elpd_H0", "elpd_H1", "elpd_H2", "elpd_H3",
                           "lr_H0_H1", "lr_H0_H3", "lr_H1_H3", "elpd_ext_H0", "elpd_ext_H1", "elpd_ext_H3"))
  expect_equal(s$id, SC_IDS); expect_equal(nrow(s), 4)
  ref <- s[s$id == "fpdose_k0.1", ]
  expect_equal(c(ref$elpd_H0, ref$elpd_H1, ref$elpd_H2, ref$elpd_H3), c(-0.5, -1.5, -2.5, -3.5))     # from the primary test_elpd.csv
  expect_equal(c(ref$elpd_ext_H0, ref$elpd_ext_H1, ref$elpd_ext_H3), c(-5, -6, -8))
  expect_equal(ref$lr_H0_H1, exp(-0.5 + 1.5)); expect_equal(ref$lr_H0_H3, exp(3)); expect_equal(ref$lr_H1_H3, exp(2))
  l1 <- s[s$id == "linear_k1", ]; expect_equal(l1$elpd_H1, -8); expect_equal(l1$elpd_ext_H3, -12); expect_equal(l1$pk_structure, "linear")
  expect_equal(s$d2_consistent, c(TRUE, FALSE, TRUE, TRUE)); expect_equal(ref[["mean_RO_4.5"]], 0.8 - 1 / 100)
  expect_equal(utils::read.csv(file.path(res, "scenario_summary.csv"), check.names = FALSE)$id, SC_IDS)
  unlink(file.path(scenario_dir(root, "linear_k1"), "test_extended_elpd.csv"))
  expect_error(scenario_summary(root), "missing input.*test_extended_elpd.csv")
})

test_that("no step script is still a pending stub, and the pre-flight names missing or still-stubbed scripts", {
  # 06b, 13, 14, 15 and 16 are implemented (Tasks 8-11 and 13; test-heldout-extended.R, test-evidence.R,
  # test-occupancy-design.R, test-prior-sens.R and test-prospective.R check that no marker remains), so the pre-flight passes
  # for every step list of the real repository
  expect_silent(check_step_scripts(repo))
  for (s in unique(c(PRIMARY_STEPS, REPORT_STEPS, SCENARIO_STEPS, COREFERENCE_EXTRA_STEPS, SENSITIVITY_STEPS)))
    expect_false(any(grepl(PENDING_STUB_MARKER, readLines(file.path(repo, "scripts", s)), fixed = TRUE)), info = s)
  root <- normalizePath(tempfile("pf_"), winslash = "/", mustWork = FALSE); dir.create(file.path(root, "scripts"), recursive = TRUE)
  steps <- c("a.R", "b.R", "c.R")
  writeLines("x <- 1", file.path(root, "scripts", "a.R"))
  writeLines(c("# R5-PENDING-STUB (created by Task 9)", "stop('Task 9')"), file.path(root, "scripts", "b.R"))
  writeLines(c("x <- 1", "# R5-PENDING-STUB (created by Task 9)"), file.path(root, "scripts", "c.R"))   # marker on a later line
  expect_error(check_step_scripts(root, steps), "pending stub.*b.R, c.R")
  unlink(file.path(root, "scripts", "c.R"))
  expect_error(check_step_scripts(root, steps), "missing.*c.R")
  expect_error(check_step_scripts(root, steps), "pending stub.*b.R")
  writeLines(c("﻿# R5-PENDING-STUB (created by Task 9)", "stop('x')"), file.path(root, "scripts", "b.R"))   # BOM before the marker
  expect_error(check_step_scripts(root, steps), "pending stub.*b.R")
  writeLines("y <- 2", file.path(root, "scripts", "b.R")); writeLines("z <- 3", file.path(root, "scripts", "c.R"))
  expect_silent(check_step_scripts(root, steps))
})

test_that("report steps run after all passes, in order", {
  expect_equal(REPORT_STEPS[1:4], c("13_evidence_and_design.R", "14_pet_design_washout.R", "15_prior_sensitivity.R", "16_prospective_predictions.R"))
  expect_setequal(DEFERRED_FAIL_STEPS, c("10_figures.R", "11_tables.R"))
  root <- fake_root(list()); for (s in REPORT_STEPS) writeLines(sprintf('cat("%s\\n", file = "order.txt", append = TRUE)', s), file.path(root, "scripts", s))
  run_steps(REPORT_STEPS, root, "report", file.path(root, "lg"), tempfile(), echo = FALSE)
  expect_equal(trimws(readLines(file.path(root, "order.txt"))), REPORT_STEPS)
  s <- readLines(file.path(repo, "scripts", "run_all.R")); txt <- paste(s, collapse = "\n")
  first <- function(p) { i <- which(grepl(p, s, fixed = TRUE))[1]; expect_true(is.finite(i), info = p); i }
  idx <- c(first("check_step_scripts("), first("run_steps(PRIMARY_STEPS"), first("run_sensitivity_pass("), first("COREFERENCE_EXTRA_STEPS"),
           first("run_scenario_pass(root, id"), first("run_training_crossover_pass("), first("sensitivity_summary("), first("scenario_summary("),
           first("run_steps(REPORT_STEPS"), first("run_steps(SESSION_INFO_STEP"))   # script 99 last (ruling R1; test-session-info.R)
  expect_equal(idx, sort(idx))
  expect_lt(first("check_step_scripts("), first("run_steps(PRIMARY_STEPS"))
  expect_true(grepl("Sys.unsetenv(\"V5_03B_SMOKE\")", txt, fixed = TRUE))
  expect_true(grepl("Sys.unsetenv(\"V5_TRAINING_MODEL\")", txt, fixed = TRUE))
  expect_lt(first("Sys.unsetenv(\"V5_TRAINING_MODEL\")"), first("run_steps(PRIMARY_STEPS"))
  expect_lt(first("run_steps(PRIMARY_STEPS"), first("validate_scenario_inputs(root)"))    # fail fast, before the sensitivity passes
  expect_lt(first("validate_scenario_inputs(root)"), first("run_sensitivity_pass("))
  expect_true(any(grepl("run_scenario_pass(root, coref", s, fixed = TRUE) & grepl("step_env = COREFERENCE_STEP_ENV", s, fixed = TRUE)))
})

test_that("a scenario pass stops when the folder disagrees with the grid, with an unknown PK structure or a non-J stage", {
  tf <- tempfile(); id <- "linear_k1"
  bp_file <- function(root) file.path(root, "output", "results", "scenarios", id, "binding_params_J.rds")
  edit_bp <- function(root, ...) { b <- readRDS(bp_file(root)); a <- list(...); for (n in names(a)) b[[n]] <- a[[n]]; saveRDS(b, bp_file(root)) }
  cases <- list(list(scenario = "linear_k0.1", "scenario = 'linear_k0.1'"), list(pk_structure = "fp_dose", "pk_structure = 'fp_dose'"),
                list(pk_fit_file = "pk_fit.rds", "pk_fit_file = 'pk_fit.rds'"), list(kpuu_BN = 0.5, "kpuu_BN = 0.5"))
  for (cs in cases) {
    root <- scenario_root(); do.call(edit_bp, c(list(root), cs[-length(cs)]))
    expect_error(run_scenario_pass(root, id, steps = SC_STEPS4, timing_file = tf, echo = FALSE), paste0("scenario pass linear_k1.*disagrees.*", cs[[length(cs)]]), fixed = FALSE)
    expect_error(validate_scenario_inputs(root), "disagrees")
    expect_false(dir.exists(scenario_dir(root, id)))
  }
  root <- scenario_root(); writeLines("A", file.path(root, "output", "results", "scenarios", id, "binding_stage.txt"))
  expect_error(run_scenario_pass(root, id, steps = SC_STEPS4, timing_file = tf, echo = FALSE), "says 'A', expected J")
  root <- scenario_root(); g <- sc_grid(); g$pk_structure[4] <- "quadratic"; wcsv(g, file.path(root, "output", "results", "scenario_grid.csv"))
  expect_error(run_scenario_pass(root, id, steps = SC_STEPS4, timing_file = tf, echo = FALSE), "unknown pk_structure 'quadratic'")
})

test_that("validate_scenario_inputs checks every non-reference folder and the single co-reference", {
  root <- scenario_root(); expect_s3_class(validate_scenario_inputs(root), "data.frame")
  unlink(file.path(root, "output", "results", "scenarios", "fpdose_k1", "exposure_cache_J.rds"))   # a bad folder anywhere is found
  expect_error(validate_scenario_inputs(root), "scenario pass fpdose_k1: missing input file.*exposure_cache_J.rds")
  root <- scenario_root(); g <- sc_grid(); g$is_coreference <- FALSE; wcsv(g, file.path(root, "output", "results", "scenario_grid.csv"))
  expect_error(validate_scenario_inputs(root), "exactly one co-reference")
  expect_error(validate_scenario_inputs(scenario_root(smoke = TRUE)), "smoke")
})

test_that("a failing step in a scenario pass stops it, names the pass and collects nothing", {
  st <- sc_steps; st[["05_calibrate_variability.R"]] <- 'stop("deliberate failure in 05")'
  root <- scenario_root(st); res <- file.path(root, "output", "results"); before <- hash_dir_files(res)
  expect_error(run_scenario_pass(root, "linear_k1", steps = SC_STEPS4, timing_file = tempfile(), echo = FALSE), "05_calibrate_variability.R failed in the scenario_linear_k1 pass.*deliberate failure")
  expect_false(dir.exists(scenario_dir(root, "linear_k1"))); expect_identical(hash_dir_files(res), before)
})

test_that("test-pin errors carry the pass label", {
  expect_error(check_test_pins(file.path(tempfile(), "none.csv"), tempfile(), label = "scenario pass x"), "^scenario pass x wrote no freeze manifest")
  expect_error(check_test_pins(file.path(tempfile(), "none.csv"), tempfile()), "^sensitivity pass wrote no freeze manifest")
})
