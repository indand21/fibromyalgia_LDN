# R5 D1-D3 (Task 6): structural scenarios (PK structure x kpuu_BN), the human central-exclusion check (Yancey-Wrona 2011)
# and the calibration steps that scripts 03 and 03b share.
withr::local_options(v5.root = normalizePath(file.path("..", ".."), winslash = "/"))
repo <- normalizePath(file.path("..", ".."), winslash = "/")

invitro <- function(kpuu_BN = 1) binding_params(Kd_NTX = 0.47, Kd_BN = 2.12, koff_NTX = 21, koff_BN = 2, keq = 2, kpuu_BN = kpuu_BN)
fast_pk <- function() modifyList(pk_default(), list(Q = 1e-6, CL = 60, V1 = 400, CLm = 60, Vm = 800, fu_NTX = 0.8, fu_BN = 0.8))
bn_pk <- function() modifyList(pk_default(), list(CLm = 65.6, Vm = 1046, fu_BN = 0.79))   # R4-like metabolite disposition
stage_j_like <- function(kpuu_BN) scale_binding(invitro(kpuu_BN), kd_scale = 0.3, koff_scale = 0.0012)
syn_rows <- function() data.frame(study = c("Rabiner 2011", "Lee 1988", "Weerts 2008"), dose_mg = c(5, 50, 50),
  regimen = c("single", "single", "daily"), n_doses = c(1L, 1L, 3L), time_h = c(4, 48, 24),
  reference = c("absolute", PET_NORM_REF, "absolute"), occupancy_pct = NA_real_, sd = NA_real_, stringsAsFactors = FALSE)
pet11 <- function() data.frame(study = c(rep("Lee 1988", 4), "Weerts 2008", rep("Rabiner 2011", 6)),
  dose_mg = c(50, 50, 50, 50, 50, 2, 5, 5, 15, 50, 50), regimen = c(rep("single", 4), "daily", rep("single", 6)),
  n_doses = c(1L, 1L, 1L, 1L, 3L, rep(1L, 6)), time_h = c(48, 72, 120, 168, 24, rep(4, 6)),
  reference = c(rep(PET_NORM_REF, 4), rep("absolute", 7)), occupancy_pct = c(90, 81, 47, 31, 95, 25, 44, 57, 60, 90, 96),
  sd = c(NA, NA, NA, NA, 5, rep(NA, 6)), stringsAsFactors = FALSE)
bc_fixture <- function() data.frame(analyte = rep(c("NTX", "BN"), each = 2), species = "human", target = rep(c("DOR", "KOR"), 2),
  quantity = "Ki", value = c(60, 0.19, 90, 1.5), unit = "nM", source = "fixture", location = "fixture", verified = "yes",
  stringsAsFactors = FALSE)

# ---- the scenario grid ----
test_that("grid has 10 unique scenarios with one reference and one co-reference", {
  g <- scenario_grid(); expect_equal(nrow(g), 10); expect_false(anyDuplicated(g$id) > 0)
  expect_equal(sum(g$is_reference), 1); expect_equal(sum(g$is_coreference), 1)
  expect_equal(g$id[g$is_reference], "fpdose_k0.1")
  expect_equal(g$id[g$is_coreference], "linear_k0.1")
  expect_named(g, c("id", "pk_structure", "kpuu_BN", "is_reference", "is_coreference"))
  k <- c("1", "0.3", "0.1", "0.03", "0")
  expect_setequal(g$id, c(paste0("fpdose_k", k), paste0("linear_k", k)))
  expect_equal(as.vector(table(g$pk_structure)[c("fp_dose", "linear")]), c(5, 5))
})

test_that("scenario ids format each kpuu_BN on its own (no common padding) and reject unknown PK structures", {
  expect_equal(scenario_id("fp_dose", 0.1), "fpdose_k0.1"); expect_equal(scenario_id("linear", 0), "linear_k0")
  expect_equal(scenario_id(c("fp_dose", "linear", "linear"), c(1, 0.03, 0.3)), c("fpdose_k1", "linear_k0.03", "linear_k0.3"))
  expect_error(scenario_id("parent_loss", 1), "pk_structure")
  o <- read_model_options(); o$kpuu_bn_reference <- 0.2
  expect_error(scenario_grid(o), "kpuu_bn_reference")
})

test_that("the scenario PK fits must be the structures their labels claim", {
  d <- tempfile(); dir.create(d)
  fp <- list(par = modifyList(pk_default(), list(fp = 0.95, fp0 = 0.99, fp_D50 = 30)))
  lin <- list(par = modifyList(pk_default(), list(fp = 0.95)))
  saveRDS(fp, file.path(d, "pk_fit.rds")); saveRDS(lin, file.path(d, "pk_fit_linear.rds"))
  f <- scenario_pk_fits(d)
  expect_named(f, c("fp_dose", "linear")); expect_equal(f$fp_dose$par$fp0, 0.99)
  saveRDS(lin, file.path(d, "pk_fit.rds"))
  expect_error(scenario_pk_fits(d), "dose model")
  unlink(file.path(d, "pk_fit_linear.rds"))
  expect_error(scenario_pk_fits(d), "pk_fit_linear.rds")
})

# ---- D2: 20 mg 6-beta-naltrexol IV over 0.5 h ----
test_that("simulate_bn_iv conserves the dose", {
  p <- pk_default(); s <- simulate_bn_iv(20, 0.5, seq(0, 240, 0.05), p)
  expect_true(all(s$Cu_NTX == 0))
  # AUC of total BN times metabolite clearance equals the dose in nmol within 1%
  tot <- s$Cu_BN / p$fu_BN
  auc <- sum(diff(s$time) * (head(tot, -1) + tail(tot, -1)) / 2)
  expect_equal(auc * p$CLm, mg_to_nmol(20, "BN"), tolerance = 0.01)
  expect_equal(s$Cu_BN[1], 0)
  expect_equal(s$time[which.max(s$Cu_BN)], 0.5)                  # the peak is at the end of the infusion
})

test_that("simulate_bn_iv matches a numerical solution of the metabolite compartment with a zero-order input", {
  p <- bn_pk(); tt <- c(0, 0.1, 0.25, 0.5, 0.75, 1, 2, 6, 24)
  s <- simulate_bn_iv(20, 0.5, tt, p)
  expect_equal(s$time, tt)
  rate <- mg_to_nmol(20, "BN") / 0.5; k <- p$CLm / p$Vm
  on <- deSolve::lsoda(c(Am = 0), tt[tt <= 0.5], function(t, y, q) list(rate - k * y), NULL, rtol = 1e-10, atol = 1e-8)
  off <- deSolve::lsoda(c(Am = unname(on[nrow(on), "Am"])), tt[tt >= 0.5], function(t, y, q) list(-k * y), NULL, rtol = 1e-10, atol = 1e-8)
  am <- c(on[, "Am"], off[-1, "Am"])
  expect_equal(s$Cp_BN, unname(am) / p$Vm, tolerance = 1e-6)
  expect_equal(s$Cu_BN, p$fu_BN * unname(am) / p$Vm, tolerance = 1e-6)
  expect_true(all(s$Cp_NTX == 0))
})

test_that("central exclusion is zero at kpuu 0 and monotone in kpuu", {
  o <- read_model_options(); p <- bn_pk()
  z <- central_exclusion(stage_j_like(0), p, o)
  expect_equal(z$max_RO_BN, 0); expect_true(z$consistent)
  # max_RO_BN strictly increasing over kpuu = 0.03, 0.1, 0.3, 1 (stage-J-like scales)
  v <- vapply(c(0.03, 0.1, 0.3, 1), function(k) central_exclusion(stage_j_like(k), p, o)$max_RO_BN, 0)
  expect_true(all(v > 0)); expect_true(all(diff(v) > 0))
  r <- central_exclusion(stage_j_like(1), p, o)
  expect_gte(r$t_at_max_h, o$central_exclusion_window_h[1]); expect_lte(r$t_at_max_h, o$central_exclusion_window_h[2])
  expect_identical(r$consistent, r$max_RO_BN < o$central_exclusion_threshold)
  expect_equal(r$window_h, o$central_exclusion_window_h)
  w <- central_exclusion(stage_j_like(1), p, o, window = o$central_exclusion_window_h_sensitivity)
  expect_gte(w$max_RO_BN, r$max_RO_BN)                           # the sensitivity window contains the primary one
  expect_equal(w$window_h, o$central_exclusion_window_h_sensitivity)
})

test_that("with fast brain entry and fast binding, BN-alone occupancy is the equilibrium value at the unbound plasma level", {
  o <- read_model_options(); p <- bn_pk()
  bp <- binding_params(Kd_NTX = 0.47, Kd_BN = 2.12, koff_NTX = 2000, koff_BN = 2000, keq = 500, kpuu_BN = 0.1)
  r <- central_exclusion(bp, p, o)
  t1 <- o$central_exclusion_window_h[1]
  cu <- simulate_bn_iv(o$central_exclusion_dose_mg, o$central_exclusion_infusion_h, t1, p)
  expect_equal(r$t_at_max_h, t1)                                 # plasma falls after the infusion: maximum at the window start
  expect_equal(r$max_RO_BN, equilibrium_occupancy(0, cu$Cu_BN[cu$time == t1], 0.47, 2.12, 0.1), tolerance = 1e-3)
})

# ---- one scenario's recalibration ----
test_that("fit_scenario recovers known scales on synthetic PET rows", {
  pk <- fast_pk(); rows <- syn_rows()
  # rows generated at kd_scale 0.5, koff_scale 0.01 (kpuu_BN 0.1); bp_invitro carries another kpuu, which must be replaced
  rows$occupancy_pct <- predict_pet(scale_binding(invitro(0.1), 0.5, 0.01), rows, pk)
  # One of script 03's starts (the stage-A2 Kd scale, koff scale 0.01). With only three rows the surface is nearly flat at
  # fast koff, and the other start (koff scale 0.1) ends in a secondary minimum; that is why the scripts use several starts.
  f <- fit_scenario(pk, kpuu_BN = 0.1, bp_invitro = invitro(1), pet = rows, keq = 2, start = c(NA, log(0.01)))
  expect_equal(f$fitJ$kd_scale, 0.5, tolerance = 0.05); expect_equal(f$fitJ$koff_scale, 0.01, tolerance = 0.05)
  expect_true(f$fitJ$hessian_pd)
  expect_true(all(c("bpA", "predA", "fitA2", "fitJ", "bpJ", "metrics") %in% names(f)))
  expect_equal(f$bpA$kpuu_BN, 0.1); expect_equal(f$bpJ$kpuu_BN, 0.1)
  expect_equal(f$bpJ$stage, "J"); expect_equal(f$bpJ$keq, 2); expect_equal(f$bpJ$kd_scale, f$fitJ$kd_scale)
  expect_equal(f$predA, predict_pet(invitro(0.1), rows, pk))
  expect_equal(f$start[1], log(f$fitA2$kd_scale))                # NA start = the stage-A2 Kd scale (script 03's convention)
  expect_equal(f$fitA2$pred, predict_pet(f$fitA2$bp, rows, pk))
  expect_named(f$metrics, c("stage", "n", "RMSE", "MAE", "n_within_15", "rows", "wSSE"))
  expect_equal(f$metrics$stage, c("A", "A2 held-out", "A held-out (matched)", "A2 all", "A2 calibration", "A calibration",
                                  "J all", "J Rabiner", "J Lee + Weerts"))
  # scenario_pet_fit.csv rows: the brief's columns first; the stage-J row is the fit's own RMSE and weighted SSE
  pf <- scenario_pet_fit_rows("x", f, c(A = 1, A2 = 2, J = 3))
  expect_equal(names(pf)[1:10], c("id", "stage", "rmse", "mae", "wsse", "n_within_15", "kd_scale", "koff_scale", "hessian_pd", "ed50_4h_mg"))
  expect_equal(pf$stage, c("A", "A2", "J")); expect_equal(pf$ed50_4h_mg, c(1, 2, 3))
  expect_equal(pf$rmse[3], f$fitJ$rmse); expect_equal(pf$wsse[3], f$fitJ$wsse)
  expect_equal(pf$kd_scale, c(1, f$fitA2$kd_scale, f$fitJ$kd_scale)); expect_equal(pf$koff_scale, c(1, 1, f$fitJ$koff_scale))
  expect_equal(pf$Kd_NTX_nM, 0.47 * pf$kd_scale); expect_equal(pf$hessian_pd, c(NA, NA, TRUE))
})

test_that("a scenario without a positive-definite stage-J Hessian gets NA band rows, not an error", {
  b <- scenario_band_rows("linear_k0", NULL, c(0.5, 0.7, 0.8), c(1.5, 4.5, 6), 20261105, 2, 500)
  expect_equal(b$id, rep("linear_k0", 3)); expect_equal(b$mean_RO_point, c(0.5, 0.7, 0.8))
  expect_true(all(is.na(b$mean_RO_lo95))); expect_equal(b$n_draws, c(0, 0, 0)); expect_match(b$method[1], "not positive definite")
  M <- cbind(dose_1.5 = c(0.4, 0.5, 0.6), dose_4.5 = c(0.6, 0.7, 0.8), dose_6 = c(0.7, 0.8, 0.9), n_warn = 0)
  ok <- scenario_band_rows("fpdose_k1", M, c(0.5, 0.7, 0.8), c(1.5, 4.5, 6), 20261105, 2, 3)
  expect_identical(ok[, -1], occupancy_band_rows(M, c(0.5, 0.7, 0.8), c(1.5, 4.5, 6), "binding_only", 20261105, 2))
  expect_equal(names(b), names(ok))
})

test_that("each scenario is fitted from script 03's two starts and from script 03's stage-J optimum; the lowest wSSE wins", {
  fit03 <- list(fits = list("2" = list(log_scales = c(log_kd_scale = -1.2, log_koff_scale = -6.8))))
  st <- scenario_starts(fit03, keq = 2)
  expect_equal(nrow(st), 3)
  expect_equal(st$log_koff0, c(log(J_KOFF_STARTS), -6.8)); expect_equal(st$log_kd0, c(NA, NA, -1.2))
  expect_error(scenario_starts(fit03, keq = 8), "keq")
  g <- scenario_grid(); jobs <- scenario_fit_jobs(g[1:2, ], st)
  expect_equal(nrow(jobs), 6); expect_equal(jobs$id, rep(g$id[1:2], each = 3)); expect_equal(jobs$start, rep(st$start, 2))
  fake <- lapply(c(5, 3, 4, 9, 8, 7), function(w) list(fitJ = list(wsse = w)))
  sel <- scenario_select_fits(fake, jobs)
  expect_named(sel, g$id[1:2])
  expect_equal(sel[[1]]$fitJ$wsse, 3); expect_equal(sel[[2]]$fitJ$wsse, 7)
  expect_equal(sel[[1]]$n_starts, 3); expect_equal(sel[[1]]$start_wsse_spread, 2)
  expect_equal(unname(sel[[2]]$start_wsse), c(9, 8, 7))
})

test_that("scenario_summaries gives the stage-J cache, steady-state occupancy, ED50s, DOR/KOR and both D2 windows", {
  o <- read_model_options(); p <- fast_pk()
  bpA <- invitro(0.1)
  fit <- list(bpA = bpA, fitA2 = list(bp = modifyList(bpA, scale_binding(bpA, 3, 1))), bpJ = scale_binding(bpA, 2, 0.5))
  s <- scenario_summaries(fit, p, c(0, 4.5, 50), bc_fixture(), o)
  expect_equal(names(s$cache), c("0", "4.5", "50"))
  expect_equal(s$occupancy$dose_mg, c(0, 4.5, 50)); expect_true(all(c("swing", "share_BN") %in% names(s$occupancy)))
  expect_named(s$ed50, c("A", "A2", "J")); expect_true(all(s$ed50 > 0))
  expect_lt(s$ed50[["A"]], s$ed50[["J"]])                          # Kd scale 2 (stage J here) is less potent than in vitro
  expect_equal(nrow(s$dor_kor), 4); expect_equal(unique(s$dor_kor$stage), "J")
  expect_named(s$d2, c("primary", "sensitivity"))
  expect_equal(s$d2$primary$window_h, o$central_exclusion_window_h)
  expect_equal(s$d2$sensitivity$window_h, o$central_exclusion_window_h_sensitivity)
  expect_equal(s$d2$primary$max_RO_BN, central_exclusion(fit$bpJ, p, o)$max_RO_BN)
  d <- scenario_d2_rows("fpdose_k0.1", "fp_dose", 0.1, s$d2, o)
  expect_equal(d$window, c("primary", "sensitivity")); expect_equal(d$max_RO_BN, c(s$d2$primary$max_RO_BN, s$d2$sensitivity$max_RO_BN))
  expect_true(all(c("id", "pk_structure", "kpuu_BN", "window_start_h", "window_end_h", "max_RO_BN", "t_at_max_h", "consistent") %in% names(d)))
  # fix round 1 (minor 3): the notes are built from opts and the computed windows, so they cannot contradict the numbers
  expect_match(d$note[1], sprintf("%g-%g h", o$central_exclusion_window_h[1], o$central_exclusion_window_h[2]), fixed = TRUE)
  expect_match(d$note[2], sprintf("%g-%g h", o$central_exclusion_window_h_sensitivity[1], o$central_exclusion_window_h_sensitivity[2]), fixed = TRUE)
  expect_match(d$note[1], "US patent 8748448 B2, Example 8", fixed = TRUE); expect_match(d$note[1], "ruling R6", fixed = TRUE)
  expect_true(all(grepl(sprintf("%g mg 6-beta-naltrexol IV over %g h", o$central_exclusion_dose_mg, o$central_exclusion_infusion_h), d$note, fixed = TRUE)))
  o2 <- o; o2$central_exclusion_dose_mg <- 10; o2$central_exclusion_infusion_h <- 1
  d10 <- scenario_d2_rows("fpdose_k0.1", "fp_dose", 0.1, s$d2, o2)
  expect_true(all(grepl("10 mg 6-beta-naltrexol IV over 1 h", d10$note, fixed = TRUE))); expect_false(any(grepl("20 mg", d10$note, fixed = TRUE)))
})

test_that("a smoke run computes fpdose_k1, the reference and the guard scenario, and flags scenario_grid.csv (fix round 1)", {
  g <- scenario_grid()
  full <- scenario_run_set(g, smoke = FALSE, guard_id = "fpdose_k0.1")
  expect_equal(full$id, g$id); expect_identical(full$smoke_run, rep(FALSE, nrow(g)))
  expect_equal(names(full), c(names(g), "smoke_run"))
  sm <- scenario_run_set(g, smoke = TRUE, guard_id = "fpdose_k1")                 # R4 outputs: script 03 ran at kpuu 1
  expect_setequal(sm$id, c("fpdose_k1", "fpdose_k0.1")); expect_identical(sm$smoke_run, rep(TRUE, 2))
  # after a design-D3 fallback the reference moves, and the smoke set follows the grid (no hard-coded pair)
  o <- read_model_options(); o$kpuu_bn_reference <- 0.03; g3 <- scenario_grid(o)
  expect_setequal(scenario_run_set(g3, TRUE, "fpdose_k0.03")$id, c("fpdose_k1", "fpdose_k0.03"))
  expect_setequal(scenario_run_set(g3, TRUE, "fpdose_k0.1")$id, c("fpdose_k1", "fpdose_k0.03", "fpdose_k0.1"))
  expect_equal(sum(scenario_run_set(g3, TRUE, "fpdose_k0.03")$is_reference), 1)
})

test_that("ruling R11: outside smoke mode, 03b stops before calibration if script 03 did not run at the reference kpuu_BN", {
  o <- read_model_options()                                                      # reference 0.1
  expect_match(scenario_primary_note(list(kpuu_BN = 0.1), o, smoke = FALSE), "is the reference scenario fpdose_k0.1", fixed = TRUE)
  expect_match(scenario_primary_note(list(kpuu_BN = 0.1), o, smoke = TRUE), "is the reference scenario fpdose_k0.1", fixed = TRUE)
  # a legacy binding_params_J.rds (no kpuu_BN) means 1
  expect_error(scenario_primary_note(list(kd_scale = 0.3), o, smoke = FALSE),
               "primary pass \\(scripts 02 and 03\\) did not run at the reference kpuu_BN.*V5_03B_SMOKE=1")
  expect_error(scenario_primary_note(list(kpuu_BN = 0.3), o, smoke = FALSE), "kpuu_BN = 0.3")
  w <- scenario_primary_note(list(kd_scale = 0.3), o, smoke = TRUE)               # smoke mode: a WARNING line, no stop
  expect_match(w, "^WARNING: "); expect_match(w, "kpuu_BN = 1 ", fixed = TRUE); expect_match(w, "did not run at the reference kpuu_BN", fixed = TRUE)
})

test_that("the stage-A2 check compares the guard scenario's A2 Kd scale with script 03's within a relative 1e-4", {
  ok <- scenario_a2_check(6.3 * (1 + 5e-5), 6.3)
  expect_true(ok$pass); expect_match(ok$message, "PASS"); expect_match(ok$message, "binding_params_A2.rds", fixed = TRUE)
  bad <- scenario_a2_check(6.3 * (1 + 2e-4), 6.3)
  expect_false(bad$pass); expect_match(bad$message, "FAIL"); expect_equal(bad$rel_diff, 2e-4, tolerance = 1e-6)
  expect_true(scenario_a2_check(6.300895, 6.300895)$pass)
  expect_false(scenario_a2_check(NA_real_, 6.3)$pass)
})

test_that("ruling R14: the guard scenario's band draws from script 03's stage-J Laplace fit, every other scenario from its own", {
  # the refitted optimum agrees with 03's within the R2 tolerance, but the numerical Laplace covariance there differs by
  # about 5%, so only 03's own mode and covariance reproduce script 03's band exactly
  fit03 <- list(fits = list("2" = list(log_scales = c(log_kd_scale = 1, log_koff_scale = 2), cov = diag(2), hessian_pd = TRUE)))
  fj <- function(w, ls, cv) list(fitJ = list(wsse = w, log_scales = c(log_kd_scale = ls, log_koff_scale = 4), cov = cv * diag(2), hessian_pd = TRUE))
  sf <- list(jobs = data.frame(id = c("fpdose_k1", "fpdose_k0.1"), start = "a", stringsAsFactors = FALSE),
             fits = list(fj(1, 1 + 1e-7, 0.95), fj(2, 3, 2)), keq = 2, guard = list(id = "fpdose_k1"))
  expect_identical(scenario_laplace_fit("fpdose_k1", sf, fit03), fit03$fits[["2"]])
  expect_identical(scenario_laplace_fit("fpdose_k0.1", sf, fit03), sf$fits[[2]]$fitJ)
  sf$keq <- 8; expect_error(scenario_laplace_fit("fpdose_k1", sf, fit03), "keq")
  s3b <- paste(readLines(file.path(repo, "scripts", "03b_scenarios.R")), collapse = "\n")
  expect_true(grepl("scenario_laplace_fit(", s3b, fixed = TRUE)); expect_true(grepl("laplace_from", s3b, fixed = TRUE))
})

test_that("ruling R14: scripts 03 and 03b take the band seed from one shared constant (03's value unchanged)", {
  expect_equal(OCC_BAND_SEED, 20261001)
  s03 <- readLines(file.path(repo, "scripts", "03_test_pet.R")); s3b <- readLines(file.path(repo, "scripts", "03b_scenarios.R"))
  expect_true(any(grepl("UNC_SEED <- OCC_BAND_SEED", s03, fixed = TRUE)))
  expect_true(any(grepl("BAND_SEED <- OCC_BAND_SEED", s3b, fixed = TRUE)))
  expect_false(any(grepl("SEED <- [0-9]", c(s03, s3b))))                              # no literal seed left in either script
})

# ---- guards, the D2 fallback and the headline ----
test_that("the consistency guard reads 03's kpuu_BN (a legacy file means 1) and uses a relative tolerance of 1e-4", {
  expect_equal(scenario_guard_kpuu(list(kd_scale = 1)), 1)
  expect_equal(scenario_guard_kpuu(list(kpuu_BN = 0.1)), 0.1)
  ref <- list(kd_scale = 0.3, koff_scale = 0.001, keq = 2)
  ok <- scenario_consistency_check(list(kd_scale = 0.3 * (1 + 5e-5), koff_scale = 0.001 * (1 - 5e-5), keq = 2), ref)
  expect_true(ok$pass); expect_match(ok$message, "PASS")
  bad <- scenario_consistency_check(list(kd_scale = 0.3 * (1 + 2e-4), koff_scale = 0.001, keq = 2), ref)
  expect_false(bad$pass); expect_match(bad$message, "kd_scale"); expect_match(bad$message, "FAIL")
  expect_false(scenario_consistency_check(list(kd_scale = 0.3, koff_scale = 0.001, keq = 8), ref)$pass)
})

ce_fixture <- function(g, primary_max, sens_max) {
  mk <- function(w, v, a, b) data.frame(id = g$id, pk_structure = g$pk_structure, kpuu_BN = g$kpuu_BN, window = w,
    window_start_h = a, window_end_h = b, max_RO_BN = v, t_at_max_h = 2, threshold = 0.5, consistent = v < 0.5, stringsAsFactors = FALSE)
  rbind(mk("primary", primary_max, 1, 2), mk("sensitivity", sens_max, 0.5, 6))
}

test_that("the D2 reference check passes the reference, or names the largest passing fp_dose grid value", {
  g <- scenario_grid()
  fp <- g$pk_structure == "fp_dose"
  # fp_dose: kpuu 1, 0.3, 0.1 fail and 0.03, 0 pass; linear_k1 passes (must be ignored: the fallback is fp_dose only)
  prim <- ifelse(fp, c(0.9, 0.7, 0.55, 0.2, 0)[match(g$kpuu_BN, c(1, 0.3, 0.1, 0.03, 0))], 0.3)
  rc <- scenario_reference_check(g, ce_fixture(g, prim, rep(0, 10)))   # the sensitivity window passes everything: ignored
  expect_false(rc$pass); expect_equal(rc$fallback_kpuu_BN, 0.03); expect_equal(rc$fallback_id, "fpdose_k0.03")
  expect_equal(rc$lines[1], "FAIL"); expect_true(any(grepl("fallback_kpuu_BN: 0.03", rc$lines, fixed = TRUE)))
  ok <- scenario_reference_check(g, ce_fixture(g, ifelse(g$kpuu_BN <= 0.1, 0.1, 0.9), rep(0.9, 10)))
  expect_true(ok$pass); expect_equal(ok$lines[1], "PASS"); expect_true(is.na(ok$fallback_kpuu_BN))
  expect_error(scenario_reference_check(g[-which(g$is_reference), ], ce_fixture(g, prim, prim)[-which(g$is_reference), ]), "reference")
})

test_that("the headline range spans the D2-consistent scenarios of both PK structures at 4.5 mg", {
  g <- scenario_grid()
  occ <- data.frame(id = rep(g$id, each = 2), stage = "J", dose_mg = rep(c(1.5, 4.5), 10), mean_RO = NA_real_, stringsAsFactors = FALSE)
  ro <- stats::setNames(seq(0.50, 0.95, length.out = 10), g$id)
  occ$mean_RO[occ$dose_mg == 4.5] <- ro; occ$mean_RO[occ$dose_mg == 1.5] <- 0.01
  prim <- ifelse(g$kpuu_BN <= 0.1, 0.1, 0.9); sens <- ifelse(g$kpuu_BN == 0, 0, 0.9)
  h <- scenario_headline(occ, ce_fixture(g, prim, sens), g)
  expect_equal(h$d2_window, c("primary", "sensitivity"))
  hp <- h[h$d2_window == "primary", ]
  ok <- g$id[g$kpuu_BN <= 0.1]
  expect_equal(hp$n_consistent, 6)
  expect_equal(hp$min_mean_RO, min(ro[ok])); expect_equal(hp$min_id, names(which.min(ro[ok])))
  expect_equal(hp$max_mean_RO, max(ro[ok])); expect_equal(hp$max_id, names(which.max(ro[ok])))
  expect_equal(hp$pk_structures, "fp_dose;linear")
  expect_equal(hp$reference_id, "fpdose_k0.1"); expect_equal(hp$reference_mean_RO, ro[["fpdose_k0.1"]]); expect_true(hp$reference_consistent)
  expect_equal(hp$coreference_mean_RO, ro[["linear_k0.1"]])
  hs <- h[h$d2_window == "sensitivity", ]
  expect_equal(hs$n_consistent, 2); expect_equal(sort(c(hs$min_id, hs$max_id)), c("fpdose_k0", "linear_k0"))
  none <- scenario_headline(occ, ce_fixture(g, rep(0.9, 10), rep(0.9, 10)), g)
  expect_equal(none$n_consistent, c(0, 0)); expect_true(all(is.na(none$min_mean_RO)))
})

# ---- calibration steps shared with script 03: the refactor must leave script 03's numbers unchanged ----
# Each legacy block below is script 03's inline code as it stood before Task 6 (verbatim apart from where its inputs come
# from); the shared function must return an IDENTICAL object.
test_that("pet_metrics_table and pet_fit_metrics reproduce script 03's inline metrics exactly", {
  pet <- pet11(); n <- nrow(pet)
  pr <- withr::with_seed(7, list(A = stats::runif(n, 0, 100), A2 = stats::runif(n, 0, 100), J = stats::runif(n, 0, 100)))
  predA <- pr$A; predA2 <- pr$A2; fitJ <- list(pred = pr$J)
  metrics <- function(rows, pred, stage, label = "all") data.frame(stage = stage, n = nrow(rows), RMSE = sqrt(mean((pred - rows$occupancy_pct)^2)),
    MAE = mean(abs(pred - rows$occupancy_pct)), n_within_15 = sum(abs(pred - rows$occupancy_pct) <= 15), rows = label,
    wSSE = pet_wsse_from_pred(pred, rows))
  is_rab <- grepl("Rabiner", pet$study); rab <- pet[is_rab, ]; rest <- pet[!is_rab, ]
  mA <- metrics(pet, predA, "A", "all rows (held-out: stage A fits no PET row)")
  m <- rbind(mA,
             metrics(rest, predA2[!is_rab], "A2 held-out", "held-out rows only (n = 5)"),
             metrics(rest, predA[!is_rab], "A held-out (matched)", "same held-out rows as A2 held-out"),
             metrics(pet, predA2, "A2 all", "all rows (6 calibration + 5 held-out)"),
             metrics(rab, predA2[is_rab], "A2 calibration", "calibration rows (Rabiner; fitted)"),
             metrics(rab, predA[is_rab], "A calibration", "calibration rows (Rabiner; not fitted under A)"),
             metrics(pet, fitJ$pred, "J all", "all rows (all are calibration data for J)"),
             metrics(rab, fitJ$pred[is_rab], "J Rabiner", "Rabiner rows (calibration)"),
             metrics(rest, fitJ$pred[!is_rab], "J Lee + Weerts", "Lee 1988 and Weerts 2008 rows (calibration)"))
  expect_identical(pet_metrics_table(pet, predA, predA2, fitJ$pred), m)
  expect_identical(pet_fit_metrics(pet, predA, "A", PET_METRICS_A_LABEL), mA)
  expect_identical(pet_is_rabiner(pet), is_rab)
})

test_that("fit_stage_a2 reproduces script 03's inline stage-A2 fit exactly", {
  pk <- list(par = fast_pk())
  bpA <- c(invitro(0.1), list(koff_source = "k", koff_NTX_source = "kn", koff_BN_source = "kb", Kd_NTX_source = "dn", Kd_BN_source = "db"))
  rab <- data.frame(study = "Rabiner 2011", dose_mg = c(2, 5, 15), regimen = "single", n_doses = 1L, time_h = 4, reference = "absolute",
                    sd = NA_real_, stringsAsFactors = FALSE)
  rab$occupancy_pct <- predict_pet(scale_binding(bpA, 4, 1), rab, pk$par) + c(1, -2, 1)
  predict_pet_rows <- function(bp, rows) predict_pet(bp, rows, pk$par)
  sseA2 <- function(ls) sum((predict_pet_rows(scale_binding(bpA, exp(ls), 1), rab) - rab$occupancy_pct)^2)
  lsA2 <- stats::optimize(sseA2, c(-6, 6))$minimum
  bpA2 <- modifyList(bpA, scale_binding(bpA, exp(lsA2), 1))
  a2 <- fit_stage_a2(bpA, rab, pk$par)
  expect_identical(a2$bp, bpA2); expect_identical(a2$kd_scale, bpA2$kd_scale); expect_identical(a2$log_kd_scale, lsA2)
  expect_equal(a2$kd_scale, 4, tolerance = 0.1)
})

test_that("stage_j_params reproduces script 03's inline stage-J parameter list exactly (with and without kpuu_BN in stage A)", {
  for (legacy_A in c(FALSE, TRUE)) {
    bpA <- c(invitro(0.1), list(koff_source = "k", koff_NTX_source = "kn", koff_BN_source = "kb", Kd_NTX_source = "dn", Kd_BN_source = "db"))
    if (legacy_A) bpA$kpuu_BN <- NULL                              # an R4 binding_params_A.rds has no kpuu_BN
    ls <- c(log_kd_scale = log(0.3), log_koff_scale = log(0.0012)); cv <- matrix(c(0.2, 0.15, 0.15, 0.16), 2, dimnames = list(names(ls), names(ls)))
    fitJ <- list(log_scales = ls, kd_scale = 0.3, koff_scale = 0.0012, cov = cv, se_log = sqrt(diag(cv)), bp = scale_binding(bpA, 0.3, 0.0012, 2))
    keq_choice <- list(reason = "default kept")
    bpJ <- modifyList(bpA, fitJ$bp)
    bpJ$stage <- "J"; bpJ$keq_reason <- keq_choice$reason
    bpJ$log_scales <- fitJ$log_scales; bpJ$log_scales_cov <- fitJ$cov; bpJ$log_scales_se <- fitJ$se_log
    bpJ$Kd_NTX_source <- paste0("stage J: in vitro pooled Ki x kd_scale ", signif(fitJ$kd_scale, 4), " (fitted to all 11 PET rows); in vitro: ", bpA$Kd_NTX_source)
    bpJ$Kd_BN_source <- paste0("stage J: in vitro Ki x kd_scale ", signif(fitJ$kd_scale, 4), " (shared with NTX); in vitro: ", bpA$Kd_BN_source)
    bpJ$koff_NTX_source <- paste0("stage J: ", bpA$koff_NTX, " per h x koff_scale ", signif(fitJ$koff_scale, 4), " (fitted to all 11 PET rows); base: ", bpA$koff_NTX_source)
    bpJ$koff_BN_source <- paste0("stage J: ", bpA$koff_BN, " per h x koff_scale ", signif(fitJ$koff_scale, 4), " (shared with NTX); base: ", bpA$koff_BN_source)
    bpJ$koff_source <- "stage J: koff scale fitted jointly with the Kd scale to all 11 PET rows (post-hoc, exploratory)"
    expect_identical(stage_j_params(bpA, fitJ, keq_choice$reason), bpJ, info = paste("legacy stage A:", legacy_A))
  }
})

test_that("dor_kor_occupancy reproduces script 03's inline DOR/KOR block exactly", {
  bc <- bc_fixture(); stage <- "J"
  acache <- list("4.5" = data.frame(hour = 0:2, Cu_NTX = c(1, 2, 3), Cu_BN = c(4, 5, 7), RO = 0.5),
                 "50" = data.frame(hour = 0:2, Cu_NTX = c(10, 20, 30), Cu_BN = c(40, 50, 70), RO = 0.9))
  bps <- list(J = list(kd_scale = 0.3, kpuu_BN = 0.1))
  kd_sc <- if (!is.null(bps[[stage]]$kd_scale)) bps[[stage]]$kd_scale else 1
  ki <- function(an, tg) kd_sc * pool_binding(bc, an, tg, "Ki")$value
  dk <- do.call(rbind, lapply(c(4.5, 50), function(d) { pr <- acache[[as.character(d)]]
    do.call(rbind, lapply(c("DOR", "KOR"), function(tg) data.frame(stage = stage, dose_mg = d, target = tg,
      mean_occupancy = equilibrium_occupancy(mean(pr$Cu_NTX), mean(pr$Cu_BN), ki("NTX", tg), ki("BN", tg),
      bps[[stage]]$kpuu_BN)))) }))
  expect_identical(dor_kor_occupancy(acache, bc, bps[[stage]], stage), dk)
  # a binding list without kpuu_BN (an R4 file) is read as kpuu_BN = 1 instead of failing
  expect_equal(dor_kor_occupancy(acache, bc, list(kd_scale = 0.3), stage), dor_kor_occupancy(acache, bc, list(kd_scale = 0.3, kpuu_BN = 1), stage))
})

test_that("occupancy_draw and occupancy_band_rows reproduce script 03's Laplace-band job and summary exactly", {
  pk <- list(par = fast_pk(), pars = c("CL", "CLm")); bp0 <- invitro(0.1); doses <- c(1.5, 4.5); UNC_SEED <- 11; keq <- 2
  dJ <- laplace_draws(c(log_kd_scale = log(3), log_koff_scale = log(0.5)), diag(c(0.01, 0.01)), 3, seed = 1)
  dPK <- matrix(c(log(55), log(65), log(60), log(62), log(58), log(61)), 3, byrow = TRUE, dimnames = list(NULL, c("CL", "CLm")))
  unc_job <- function(i, dJ, dPK, pk, bp0, keq, doses) {
    p <- if (is.null(dPK)) pk$par else pk_from_theta(dPK[i, ], pk$par, pk$pars)
    v <- ss_mean_occupancy(doses, p, scale_binding(bp0, exp(dJ[i, 1]), exp(dJ[i, 2]), keq))
    c(v, n_warn = attr(v, "n_warn"))
  }
  res_unc <- list(binding_only = do.call(rbind, lapply(1:3, unc_job, dJ = dJ, dPK = NULL, pk = pk, bp0 = bp0, keq = keq, doses = doses)),
                  binding_and_pk = do.call(rbind, lapply(1:3, unc_job, dJ = dJ, dPK = dPK, pk = pk, bp0 = bp0, keq = keq, doses = doses)))
  new <- list(binding_only = do.call(rbind, lapply(1:3, occupancy_draw, dJ = dJ, dPK = NULL, pk = pk, bp0 = bp0, keq = keq, doses = doses)),
              binding_and_pk = do.call(rbind, lapply(1:3, occupancy_draw, dJ = dJ, dPK = dPK, pk = pk, bp0 = bp0, keq = keq, doses = doses)))
  expect_identical(new, res_unc)
  point <- c(dose_1.5 = 0.4, dose_4.5 = 0.6); UNC_DOSES <- doses; fitJ <- list(keq = keq)
  unc <- do.call(rbind, lapply(names(res_unc), function(nm) { M <- res_unc[[nm]]
    do.call(rbind, lapply(seq_along(UNC_DOSES), function(j) { q <- summarise_draws(M[, j])
      data.frame(stage = "J", dose_mg = UNC_DOSES[j], uncertainty_source = nm, mean_RO_point = point[[j]],
                 mean_RO_median = q[["median"]], mean_RO_lo95 = q[["lo95"]], mean_RO_hi95 = q[["hi95"]],
                 n_draws = q[["n"]], n_draws_requested = nrow(M), n_draws_not_steady = sum(M[, "n_warn"] > 0), seed = UNC_SEED,
                 method = if (nm == "binding_only") "Laplace (multivariate normal) on log kd_scale, log koff_scale; PK at its point estimate"
                          else "binding Laplace draws x independent PK Laplace draws (transformed PK parameters); APPROXIMATE: it ignores the PK-binding correlation, which widens the interval but also shifts it, so it is not a strict superset of the binding-only interval",
                 keq = fitJ$keq) })) }))
  expect_identical(do.call(rbind, lapply(names(new), function(nm) occupancy_band_rows(new[[nm]], point, UNC_DOSES, nm, UNC_SEED, fitJ$keq))), unc)
})

test_that("best_fit_by_wsse picks the fit script 03 picked", {
  f <- list(list(wsse = 3, a = 1), list(wsse = 2, a = 2), list(wsse = 2.5, a = 3))
  expect_identical(best_fit_by_wsse(f), f[[which.min(vapply(f, `[[`, 0, "wsse"))]])
  expect_identical(best_fit_by_wsse(f, c(1, 9, 9)), f[[1]])
  expect_equal(J_KOFF_STARTS, c(0.01, 0.1))
})

test_that("script 03 calls the shared calibration functions, so the equivalences above cover its outputs", {
  s <- paste(readLines(file.path(repo, "scripts", "03_test_pet.R")), collapse = "\n")
  for (fn in c("fit_stage_a2(", "stage_j_params(", "pet_metrics_table(", "pet_fit_metrics(", "dor_kor_occupancy(",
               "occupancy_band_rows(", "occupancy_draw", "best_fit_by_wsse(", "J_KOFF_STARTS"))
    expect_true(grepl(fn, s, fixed = TRUE), info = fn)
  for (old in c("sseA2 <-", "unc_job <-", "metrics <- function", "koff0 = c(0.01, 0.1)", "grepl(\"Rabiner\""))
    expect_false(grepl(old, s, fixed = TRUE), info = old)
})

test_that("script 03b runs right after script 03 in the primary pass and documents its smoke-only switch", {
  expect_equal(which(PRIMARY_STEPS == "03b_scenarios.R"), which(PRIMARY_STEPS == "03_test_pet.R") + 1L)
  s <- readLines(file.path(repo, "scripts", "03b_scenarios.R"))
  first <- function(p) which(grepl(p, s, fixed = TRUE))[1]
  expect_true(is.finite(first("SMOKE <- identical(Sys.getenv(\"V5_03B_SMOKE\"), \"1\")")))   # anywhere in the file
  expect_true(any(grepl("^#.*V5_03B_SMOKE=1", s)))                                            # and documented in a comment
  txt <- paste(s, collapse = "\n")
  for (p in c("read_test_data(\"data/test/pet_occupancy.csv\", \"A\")", "freeze_stage(\"S\"", "scenario_reference_check(",
              "scenario_consistency_check(", "scenario_a2_check(", "scenario_run_set(", "scenario_primary_note(",
              "BAND_DOSES <- HEADLINE_DOSE", "binding_params_A2.rds"))
    expect_true(grepl(p, txt, fixed = TRUE), info = p)
  # R11 stops before any fit; the fits are saved (evidence) before the guards can stop (fix round 1, minor 4)
  expect_lt(first("scenario_primary_note("), first("scenario_fit_jobs("))
  expect_lt(first("\"scenario_fits.rds\""), first("if (!guard$pass || !guard_a2$pass)"))
  expect_lt(first("if (!guard$pass || !guard_a2$pass)"), first("scenario_summary_job"))
  # the D2 reference check (and its stop) comes after every output file is written and frozen
  writes <- grepl("write.csv(", s, fixed = TRUE) | grepl("saveRDS(", s, fixed = TRUE) | grepl("freeze_stage(", s, fixed = TRUE)
  expect_gt(first("scenario_reference_check("), max(which(writes)))
})
