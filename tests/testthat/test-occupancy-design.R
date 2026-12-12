# R5 D13 (Task 10, script 14): PET/PK study design, washout and onset.
repo <- normalizePath(file.path("..", ".."), winslash = "/")
withr::local_options(v5.root = repo)
od_pk <- function() modifyList(pk_default(), list(Q = 1e-6, CL = 150, V1 = 300, CLm = 150, Vm = 400, fu_NTX = 0.8, fu_BN = 0.8))   # fast clearance: isolates the binding rate
od_bp <- function(kd_scale = 1, koff_scale = 1, kpuu_BN = 1)
  scale_binding(binding_params(Kd_NTX = 0.47, Kd_BN = 2.12, koff_NTX = 21, koff_BN = 2, keq = 2, kpuu_BN = kpuu_BN), kd_scale, koff_scale)

test_that("pet_protocols lists single and 28-dose daily protocols with the scan times of design D13", {
  p <- pet_protocols()
  expect_named(p, c("protocol", "dose_mg", "regimen", "n_doses", "time_h"))
  expect_equal(nrow(p), 10); expect_false(anyDuplicated(p$protocol) > 0)
  s <- p[p$regimen == "single", ]; d <- p[p$regimen == "daily", ]
  expect_setequal(paste(s$dose_mg, s$time_h), c(outer(c(1.5, 4.5), c(2, 4, 24), paste)))
  expect_true(all(s$n_doses == 1)); expect_true(all(d$n_doses == 28))
  expect_setequal(paste(d$dose_mg, d$time_h), c(outer(c(1.5, 4.5), c(2, 24), paste)))
})

test_that("predict_protocols returns percent occupancy that follows predict_pet and rises with dose", {
  p <- pet_protocols(); bp <- od_bp(0.3, 0.05); pk <- pk_default()
  v <- predict_protocols(bp, pk, p)
  expect_length(v, nrow(p)); expect_true(all(v >= 0 & v <= 100))
  expect_equal(v, predict_pet(bp, p, pk))
  expect_true(all(v[p$dose_mg == 4.5] > v[p$dose_mg == 1.5]))
})

test_that("precomputed PK solves (pet_pk_sims) give bit-identical predictions, and predict_pet's default is unchanged", {
  p <- pet_protocols(); pk <- pk_default(); sims <- pet_pk_sims(p, pk)
  expect_length(sims, 4); expect_setequal(names(sims), c("1.5|single|1", "4.5|single|1", "1.5|daily|28", "4.5|daily|28"))
  for (bp in list(od_bp(0.3, 0.05), od_bp(2, 0.5, kpuu_BN = 0.3))) {
    expect_identical(predict_protocols(bp, pk, p, sims), predict_protocols(bp, pk, p))
    expect_identical(predict_pet(bp, p, pk, pk_sims = sims), predict_pet(bp, p, pk))
  }
  # rows with a normalized reference (Lee 1988) go through the same groups
  r <- data.frame(dose_mg = c(50, 5), regimen = "single", n_doses = 1L, time_h = c(48, 4), reference = c(PET_NORM_REF, "absolute"))
  expect_identical(predict_pet(od_bp(0.3, 0.05), r, pk, pk_sims = pet_pk_sims(r, pk)), predict_pet(od_bp(0.3, 0.05), r, pk))
  # a draw task returns the same numbers with and without the shared solves
  dJ <- cbind(c(-1.2, -1), c(-3, -3.2))
  expect_identical(design_draw_task(dJ, od_bp(1, 1), pk, p, 2, sims), design_draw_task(dJ, od_bp(1, 1), pk, p, 2))
})

test_that("washout times increase as the threshold falls, with NA when a threshold is never reached in 30 days", {
  w <- washout_times(od_bp(0.3, 0.05), pk_default(), 4.5)
  expect_named(w, c("threshold", "hours_after_last_dose")); expect_equal(w$threshold, c(0.5, 0.2, 0.1))
  expect_false(anyNA(w$hours_after_last_dose)); expect_true(all(diff(w$hours_after_last_dose) > 0))
  expect_equal(washout_times(od_bp(0.3, 0.05), pk_default(), 4.5, thresholds = 0.2)$hours_after_last_dose, w$hours_after_last_dose[2], tolerance = 1e-6)
  slow <- washout_times(od_bp(0.3, 1e-5), pk_default(), 4.5, thresholds = 0.1, n_doses = 30)   # essentially irreversible binding
  expect_true(is.na(slow$hours_after_last_dose))
})

test_that("with fast binding every washout is under 48 h and onset is at most 2 days", {
  for (d in c(1.5, 4.5)) {
    w <- washout_times(od_bp(), od_pk(), d); expect_true(all(w$hours_after_last_dose < 48), info = d)
    expect_lte(onset_days(od_bp(), od_pk(), d), 2)
  }
})

test_that("onset is slower under slow dissociation and is whole days", {
  fast <- onset_days(od_bp(0.3, 1), pk_default(), 1.5); slow <- onset_days(od_bp(0.3, 0.01), pk_default(), 1.5)
  expect_gt(slow, fast); expect_equal(slow, round(slow))
  expect_lte(onset_days(od_bp(0.3, 0.01), pk_default(), 1.5, frac = 0.5), slow)
})

test_that("washout and onset can share one regimen solve with the same answers", {
  bp <- od_bp(0.3, 0.05); pk <- pk_default(); n <- 20L
  occ <- design_regimen_occupancy(bp, pk, 1.5, n)
  expect_equal(washout_times(bp, pk, 1.5, n_doses = n, occ = occ), washout_times(bp, pk, 1.5, n_doses = n))
  expect_equal(onset_days(bp, pk, 1.5, n_doses = n, occ = occ), onset_days(bp, pk, 1.5, n_doses = n))
  expect_error(washout_times(bp, pk, 1.5, occ = occ), "n_doses")
  t <- design_summary_task(list(id = "x", bp = bp, pkp = pk), 1.5, c(0.5, 0.2), 0.9, n)
  expect_equal(t$washout, washout_times(bp, pk, 1.5, c(0.5, 0.2), n_doses = n)); expect_equal(t$onset, onset_days(bp, pk, 1.5, n_doses = n))
  expect_equal(t$n_doses, n)
})

test_that("the certified dose count and the steady-state prediction come from the exposure cache", {
  prof <- function(ro, n) structure(data.frame(hour = seq(0, 24, by = 0.25), RO = ro), n_doses = n)
  cache <- list("1.5" = prof(seq(0.5, 0.8, length.out = 97), 39L), "4.5" = prof(rep(0.9, 97), 29L))
  expect_equal(design_cache_n_doses(cache, 1.5), 39L); expect_equal(design_cache_n_doses(cache, 4.5), 29L)
  expect_error(design_cache_n_doses(cache, 6), "6 mg"); expect_error(design_cache_n_doses(list("1.5" = data.frame(hour = 0, RO = 0)), 1.5), "certified")
  p <- pet_protocols(); ss <- design_ss_pred(cache, p)
  expect_true(all(is.na(ss[p$regimen == "single"]))); expect_false(anyNA(ss[p$regimen == "daily"]))
  expect_equal(ss[p$protocol == "daily28_4.5mg_24h"], 90); expect_equal(ss[p$protocol == "daily28_4.5mg_2h"], 90)
  expect_equal(ss[p$protocol == "daily28_1.5mg_24h"], 80); expect_equal(ss[p$protocol == "daily28_1.5mg_2h"], 100 * cache[["1.5"]]$RO[9])
  expect_error(design_ss_pred(cache[1], p), "4.5 mg")
})

test_that("classify_structure separates well-separated predictions and cannot separate identical ones", {
  set.seed(1); a <- rnorm(500, 20, 2); b <- rnorm(500, 80, 2)
  k <- classify_structure(a, b, sd_pet = 10, n_grid = c(4, 8, 12))
  expect_named(k, c("n", "p_correct_if_a", "p_correct_if_b")); expect_equal(k$n, c(4, 8, 12))
  expect_true(all(k$p_correct_if_a > 0.99 & k$p_correct_if_b > 0.99))
  s <- classify_structure(a, a, sd_pet = 10, n_grid = c(4, 12))
  expect_true(all(abs(s$p_correct_if_a - 0.5) < 0.02 & abs(s$p_correct_if_b - 0.5) < 0.02))
  # two INDEPENDENT samples from one distribution are not separable either (no reliance on the tie rule)
  x <- rnorm(2000, 50, 3); y <- rnorm(2000, 50, 3)
  ind <- classify_structure(x, y, sd_pet = 10, n_grid = c(4, 12))
  expect_true(all(abs(ind$p_correct_if_a - 0.5) < 0.03 & abs(ind$p_correct_if_b - 0.5) < 0.03))
  # an intermediate separation: accuracy rises with n, and the seed makes it reproducible
  m <- classify_structure(rnorm(500, 40, 3), rnorm(500, 55, 3), 10, c(4, 6, 8, 10, 12))
  expect_true(all(diff(m$p_correct_if_a) > 0) && all(diff(m$p_correct_if_b) > 0))
  expect_identical(classify_structure(a, b, 10, 4), classify_structure(a, b, 10, 4))
  expect_error(classify_structure(c(a, NA), b, 10, 4), "finite")
})

test_that("scenario_laplace_fit applies the start selection and ruling R14a in one place, with its provenance label", {
  mk <- function(wsse, ls, cv = 1) list(wsse = wsse, log_scales = c(log_kd_scale = ls, log_koff_scale = ls + 1), cov = cv * diag(2), hessian_pd = TRUE)
  fit03 <- list(fits = list("2" = mk(5, 9, 0.5)))
  sf <- list(jobs = data.frame(id = rep(c("fpdose_k1", "fpdose_k0.1"), each = 3), start = rep(c("a", "b", "c"), 2), stringsAsFactors = FALSE),
             fits = list(list(fitJ = mk(9, 1), bpA = "k1a"), list(fitJ = mk(7, 2), bpA = "k1b"), list(fitJ = mk(8, 3), bpA = "k1c"),
                         list(fitJ = mk(6, 4), bpA = "k01a"), list(fitJ = mk(3, 5), bpA = "k01b"), list(fitJ = mk(4, 6), bpA = "k01c")),
             keq = 2, guard = list(id = "fpdose_k1"))
  expect_identical(scenario_laplace_fit("fpdose_k1", sf, fit03), fit03$fits[["2"]])                    # the guard scenario: script 03's own fit
  expect_identical(scenario_laplace_fit("fpdose_k0.1", sf, fit03), sf$fits[[5]]$fitJ)                  # otherwise the lowest-WSSE start
  expect_equal(scenario_laplace_from("fpdose_k1", sf), "script 03 stage-J fit (binding_fit_J.rds)")
  expect_equal(scenario_laplace_from("fpdose_k0.1", sf), "this scenario's stage-J fit")
  expect_equal(scenario_selected_fit("fpdose_k1", sf)$bpA, "k1b")                                      # selection ignores the guard rule
  sf$keq <- 8; expect_error(scenario_laplace_fit("fpdose_k1", sf, fit03), "keq")
  sf$keq <- 2; expect_error(scenario_laplace_fit("nope", sf, fit03), "nope")
  s3b <- paste(readLines(file.path(repo, "scripts", "03b_scenarios.R")), collapse = "\n")
  expect_true(grepl("scenario_laplace_fit(", s3b, fixed = TRUE)); expect_true(grepl("scenario_laplace_from", s3b, fixed = TRUE))
  expect_true(grepl("scenario_laplace_fit(", paste(readLines(file.path(repo, "R", "occupancy_design.R")), collapse = "\n"), fixed = TRUE))   # design_scenario_inputs()
})

# ---- design_scenario_inputs: a complete synthetic layout, then one defect at a time ----
od_root <- function(grid_ids = "fpdose_k1", smoke = FALSE, bp_edit = identity, sf_keq = 2) {
  root <- normalizePath(tempfile("od_"), winslash = "/", mustWork = FALSE); res <- file.path(root, "output", "results"); dir.create(res, recursive = TRUE)
  fp <- list(par = modifyList(pk_default(), list(fp = 0.95, fp0 = 0.99, fp_D50 = 30))); lin <- list(par = pk_default())
  saveRDS(fp, file.path(res, "pk_fit.rds")); saveRDS(lin, file.path(res, "pk_fit_linear.rds"))
  fitJ <- list(wsse = 1, log_scales = c(log_kd_scale = -1, log_koff_scale = -3), cov = 0.01 * diag(2), hessian_pd = TRUE)
  bpA <- binding_params(Kd_NTX = 0.47, Kd_BN = 2.12, koff_NTX = 21, koff_BN = 2, keq = 2, kpuu_BN = 1)
  ids <- c("fpdose_k1", "linear_k1")
  saveRDS(list(jobs = data.frame(id = ids, start = "a", stringsAsFactors = FALSE), fits = list(list(fitJ = fitJ, bpA = bpA), list(fitJ = fitJ, bpA = bpA)),
               keq = sf_keq, guard = list(id = "fpdose_k1"), smoke = smoke), file.path(res, "scenario_fits.rds"))
  saveRDS(list(fits = list("2" = fitJ)), file.path(res, "binding_fit_J.rds"))
  prof <- function(n) structure(data.frame(hour = seq(0, 24, by = 0.25), RO = 0.7), n_doses = n)
  for (i in seq_along(ids)) {
    d <- file.path(res, "scenarios", ids[i]); dir.create(d, recursive = TRUE)
    bp <- od_bp(0.3, 0.05); bp$scenario <- ids[i]; bp$pk_structure <- c("fp_dose", "linear")[i]; bp$pk_fit_file <- c("pk_fit.rds", "pk_fit_linear.rds")[i]
    saveRDS(if (i == 1) bp_edit(bp) else bp, file.path(d, "binding_params_J.rds"))
    saveRDS(list("1.5" = prof(39L), "4.5" = prof(29L), "6" = prof(20L)), file.path(d, "exposure_cache_J.rds"))
  }
  g <- data.frame(id = ids, pk_structure = c("fp_dose", "linear"), kpuu_BN = 1, is_reference = c(TRUE, FALSE), is_coreference = c(FALSE, TRUE), smoke_run = FALSE)
  list(root = root, res = res, grid = g[g$id %in% grid_ids, ])
}

test_that("design_scenario_inputs returns each scenario's own binding, PK, Laplace fit, provenance label and design-dose cache", {
  o <- od_root(c("fpdose_k1", "linear_k1")); x <- design_scenario_inputs(o$root, o$grid)
  expect_equal(names(x$scenarios), c("fpdose_k1", "linear_k1")); expect_equal(x$keq, 2)
  f <- x$scenarios$fpdose_k1; l <- x$scenarios$linear_k1
  expect_equal(f$pkp$fp0, 0.99); expect_null(l$pkp$fp0)                                     # each scenario gets its structure's PK
  expect_equal(f$laplace_from, "script 03 stage-J fit (binding_fit_J.rds)"); expect_equal(l$laplace_from, "this scenario's stage-J fit")
  expect_equal(names(f$cache), c("1.5", "4.5")); expect_equal(design_cache_n_doses(f$cache, 1.5), 39L)
})

test_that("design_scenario_inputs stops, naming the file or the disagreement, on every defective input", {
  o <- od_root(); rel <- function(...) file.path("output", "results", ...)
  for (f in list(c("scenario_fits.rds"), c("binding_fit_J.rds"), c("scenarios", "fpdose_k1", "binding_params_J.rds"),
                 c("scenarios", "fpdose_k1", "exposure_cache_J.rds"), c("pk_fit_linear.rds"))) {
    o2 <- od_root(); unlink(do.call(file.path, as.list(c(o2$res, f))))                      # no fallback: the other scenario's files are present
    expect_error(design_scenario_inputs(o2$root, o2$grid), paste(f, collapse = "/"), fixed = TRUE, info = paste(f, collapse = "/"))
  }
  expect_error(design_scenario_inputs(od_root(smoke = TRUE)$root, o$grid), "smoke run")
  oo <- od_root(); expect_error(design_scenario_inputs(oo$root, transform(oo$grid, id = "fpdose_k0.3")), "fpdose_k0.3")   # the file of that id is missing
  # in a complete layout the grid asks for a scenario scenario_fits.rds does not hold
  o3 <- od_root(); sf <- readRDS(file.path(o3$res, "scenario_fits.rds")); sf$jobs <- sf$jobs[sf$jobs$id != "fpdose_k1", ]; saveRDS(sf, file.path(o3$res, "scenario_fits.rds"))
  expect_error(design_scenario_inputs(o3$root, o3$grid), "lacks scenario.*fpdose_k1")
  expect_error(design_scenario_inputs(od_root(bp_edit = function(b) { b$scenario <- "linear_k1"; b })$root, o$grid), "scenario = 'linear_k1'")
  expect_error(design_scenario_inputs(od_root(bp_edit = function(b) { b$pk_fit_file <- "pk_fit_linear.rds"; b })$root, o$grid), "pk_fit_file = 'pk_fit_linear.rds'")
  expect_error(design_scenario_inputs(od_root(bp_edit = function(b) { b$kpuu_BN <- 0.3; b })$root, o$grid), "kpuu_BN = 0.3")
  expect_error(design_scenario_inputs(od_root(sf_keq = 8)$root, o$grid), "keq = 2.*8")
  # the PK dose-model check of scenario_pk_fits() applies
  o4 <- od_root(); saveRDS(list(par = pk_default()), file.path(o4$res, "pk_fit.rds"))
  expect_error(design_scenario_inputs(o4$root, o4$grid), "dose model")
})

test_that("draw tasks cover every draw once, and are empty when no scenario has draws", {
  t <- design_draw_tasks(c("a", "b"), 60L, 25L)
  expect_equal(t$from[t$id == "a"], c(1, 26, 51)); expect_equal(t$to[t$id == "a"], c(25, 50, 60)); expect_equal(nrow(t), 6)
  z <- design_draw_tasks(character(0), 500L); expect_equal(nrow(z), 0); expect_named(z, c("id", "from", "to"))
})

test_that("design_protocol_table maps the Laplace quantiles, carries ss_pred_pct, and writes NA rows without draws", {
  p <- pet_protocols(); s <- list(id = "x", pk_structure = "fp_dose", kpuu_BN = 0.3, laplace_from = "this scenario's stage-J fit")
  set.seed(2); M <- sapply(seq_len(nrow(p)), function(j) rnorm(200, 10 * j, 1)); colnames(M) <- p$protocol; M[3, 2] <- NA
  ss <- c(rep(NA_real_, 6), 1:4)
  d <- design_protocol_table(s, p, point = 10 * seq_len(nrow(p)), ss_pred = ss, M = M, n_requested = 200, seed = 7, note = "NOTE")
  expect_equal(nrow(d), 10); expect_equal(d$protocol, p$protocol); expect_equal(d$pred_pct, 10 * 1:10); expect_equal(d$ss_pred_pct, ss)
  expect_true(all(d$true_lo95 < d$draw_median & d$draw_median < d$true_hi95))
  expect_equal(d$true_lo95[1], unname(quantile(M[, 1], 0.025)), tolerance = 1e-12); expect_equal(d$true_hi95[10], unname(quantile(M[, 10], 0.975)), tolerance = 1e-12)
  expect_equal(d$n_draws, c(200, 199, rep(200, 8))); expect_true(all(d$n_draws_requested == 200)); expect_true(all(d$seed == 7))
  expect_equal(unique(d$laplace_from), s$laplace_from); expect_equal(unique(d$note), "NOTE")
  n <- design_protocol_table(s, p, 1:10, ss, NULL, 200, 7, "NOTE")
  expect_true(all(is.na(n$true_lo95) & is.na(n$true_hi95) & is.na(n$draw_median))); expect_true(all(n$n_draws == 0)); expect_equal(n$pred_pct, 1:10)
  expect_match(n$note[1], "Hessian is not positive definite"); expect_match(n$note[1], "NOTE")
})

test_that("design_classification_table pairs fp_dose with linear only at kpuu_BN values that have both, and writes NA rows without draws", {
  g <- data.frame(id = c("fpdose_k1", "fpdose_k0.3", "linear_k1", "fpdose_k0"), pk_structure = c("fp_dose", "fp_dose", "linear", "fp_dose"),
                  kpuu_BN = c(1, 0.3, 1, 0), stringsAsFactors = FALSE)
  p <- pet_protocols()[c(1, 8), ]; set.seed(3)
  mk <- function(mu) sapply(seq_len(nrow(p)), function(j) rnorm(100, mu, 2))
  dr <- list(fpdose_k1 = mk(80), fpdose_k0.3 = mk(70), linear_k1 = mk(40), fpdose_k0 = NULL)
  cl <- design_classification_table(g, p, dr, sd_pet = 10, n_grid = c(4, 12), n_sim = 2000, seed = 5, note = "NOTE")
  expect_equal(unique(cl$kpuu_BN), 1); expect_equal(nrow(cl), 2 * 2); expect_equal(unique(cl$id_a), "fpdose_k1"); expect_equal(unique(cl$id_b), "linear_k1")
  expect_true(all(cl$p_correct_if_fp_dose > 0.9 & cl$p_correct_if_linear > 0.9)); expect_equal(cl$p_correct_mean, (cl$p_correct_if_fp_dose + cl$p_correct_if_linear) / 2)
  expect_equal(cl$sd_cohort_mean_pp, 10 / sqrt(c(4, 12, 4, 12))); expect_true(all(cl$n_sim == 2000 & cl$seed == 5))
  g2 <- rbind(g, data.frame(id = "linear_k0", pk_structure = "linear", kpuu_BN = 0))                   # a pair where one structure has no draws
  na <- design_classification_table(g2, p, c(dr, list(linear_k0 = mk(30))), 10, c(4, 12), 2000, 5, "NOTE")
  expect_true(all(is.na(na$p_correct_if_fp_dose[na$kpuu_BN == 0]))); expect_false(anyNA(na$p_correct_if_fp_dose[na$kpuu_BN == 1]))
  expect_match(na$note[na$kpuu_BN == 0][1], "NA: no finite Laplace draws")
})

test_that("the notes are built from the constants and options they describe", {
  a <- design_notes(500L, 10, 20000L, 720, 0.9, c(4L, 6L)); b <- design_notes(250L, 7.5, 1000L, 480, 0.8, c(5L, 7L, 9L))
  expect_match(a$design, "500 binding-Laplace draws"); expect_match(b$design, "250 binding-Laplace draws")
  expect_match(a$design, "10 percentage points"); expect_match(b$design, "7.5 percentage points")
  expect_match(a$classification, "SD 10 / sqrt\\(n\\)"); expect_match(b$classification, "SD 7.5 / sqrt\\(n\\)")
  expect_match(a$classification, "20000 simulated"); expect_match(b$classification, "1000 simulated"); expect_match(b$classification, "n = 5, 7, 9")
  expect_match(a$washout, "within 30 days"); expect_match(b$washout, "within 20 days")
  expect_match(a$onset, "reaches 90 percent"); expect_match(b$onset, "reaches 80 percent")
  expect_match(a$washout, "UPPER BOUND"); expect_match(a$onset, "n_doses_certified_upper_bound")
  expect_match(a$design, "Only the seed"); expect_match(a$design, "differ by scenario")
  expect_false(grepl("steady-state peak", a$design, fixed = TRUE))
  for (t in unlist(a)) expect_false(grepl("[–—]|isation|ised\\b", t))                       # no broad dashes, no British -isation/-ised
})

test_that("scripts 03, 03b and 14 take the band's draw count from one constant", {
  expect_equal(OCC_BAND_N_DRAWS, 500L)
  rd <- function(f) paste(readLines(file.path(repo, "scripts", f)), collapse = "\n")
  expect_true(grepl("OCC_BAND_N_DRAWS", rd("03_test_pet.R"), fixed = TRUE)); expect_true(grepl("OCC_BAND_N_DRAWS", rd("03b_scenarios.R"), fixed = TRUE))
  expect_true(grepl("OCC_BAND_N_DRAWS", rd("14_pet_design_washout.R"), fixed = TRUE))
})

test_that("script 14 is implemented (no stub marker) and writes the four D13 outputs through the shared helpers", {
  l <- readLines(file.path(repo, "scripts", "14_pet_design_washout.R"))
  expect_false(any(grepl("R5-PENDING-STUB", l, fixed = TRUE)))
  s <- paste(l, collapse = "\n")
  for (f in c("pet_design.csv", "pet_design_classification.csv", "occupancy_washout.csv", "occupancy_onset.csv", "swing", "OCC_BAND_SEED", "design_scenario_inputs("))
    expect_true(grepl(f, s, fixed = TRUE), info = f)
  expect_false(grepl("scenario_fits.rds", paste(l[!grepl("^#", l)], collapse = "\n"), fixed = TRUE))   # the fits object is read once, in design_scenario_inputs()
  expect_false(grepl("steady-state (peak|trough)(/| and | \\()", s))
})
