# R3b: Table 2 labels by computation, the held-out contrasts with both SEs, and the sensitivity summary.

priors <- read_dataset(file.path("..", "..", "data", "priors", "placebo_priors.csv"))

# SD of a 1-D density known up to a constant on a grid
grid_sd <- function(x, logd) { w <- exp(logd - max(logd)); w <- w / sum(w); m <- sum(w * x); sqrt(sum(w * (x - m)^2)) }

test_that("the closed-form prior SDs match the priors actually used by log_prior()", {
  for (h in c("H0", "H1", "H2", "H3")) {
    p0 <- init_par(h, "t1")
    # the marginal prior of log_tau integrates eta out (the N(0, tau) density of eta integrates to 1), so the eta term is
    # removed for it; for every other parameter tau is held fixed and the eta term is a constant
    lp_marg <- function(p) log_prior(p, h, priors, "t1") - stats::dnorm(p[["eta_t1"]], 0, exp(p[["log_tau"]]), log = TRUE)
    for (v in setdiff(names(p0), "eta_t1")) {
      x <- seq(-20, 12, length.out = 4001)   # long left tail for the log of a half-normal
      lp <- vapply(x, function(z) { p <- p0; p[[v]] <- z; lp_marg(p) }, 0)
      expect_equal(grid_sd(x[is.finite(lp)], lp[is.finite(lp)]), prior_sd_on_sampler_scale(v, priors), tolerance = 2e-3, info = paste(h, v))
    }
  }
  # eta_<trial>: marginal of N(0, tau) with tau ~ half-normal(0.5)
  set.seed(1); tau <- abs(stats::rnorm(4e5, 0, 0.5)); eta <- stats::rnorm(4e5, 0, tau)
  expect_equal(stats::sd(eta), prior_sd_on_sampler_scale("eta_final", priors), tolerance = 0.01)
  expect_equal(prior_sd_on_sampler_scale("log_kpbo", priors), 0.00833 / 0.106, tolerance = 1e-6)
  expect_error(prior_sd_on_sampler_scale("log_new_thing", priors), "no prior SD defined")
})

test_that("every sampled parameter of every hypothesis has a prior SD (labels are never typed by hand)", {
  for (h in c("H0", "H1", "H2", "H3"))
    expect_true(all(is.finite(prior_sd_on_sampler_scale(names(init_par(h, c("younger2013", "final"))), priors))), info = h)
})

test_that("posterior parameters are labelled prior-determined at a posterior/prior SD ratio of 0.9 or more", {
  lab <- posterior_source_type(c(0.123, 0.08, 0.43, 0.899, 0.9), c(0.1206, 0.0786, 0.5, 1, 1))
  expect_equal(lab[1], "prior-determined (posterior SD / prior SD = 1.02)")
  expect_equal(lab[2], "prior-determined (posterior SD / prior SD = 1.02)")
  expect_match(lab[3], "^fitted \\(training; posterior SD / prior SD = 0.86\\)$")
  expect_match(lab[4], "^fitted")                      # 0.899 < 0.9 even though it prints as 0.90
  expect_match(lab[5], "^prior-determined")
})

tp_fake <- function(lpd) {   # lpd: named list hypothesis -> c(final, innova)
  do.call(rbind, lapply(names(lpd), function(h) data.frame(hypothesis = h, trial = c("final", "innova"), endpoint = "diff_nrs",
    day = c(84, 90), role = "primary", lpd = lpd[[h]])))
}

test_that("contrasts carry the observation-level SE (n = 2) and the Monte Carlo SE, and flag a collapsed SE", {
  tp <- tp_fake(list(H1 = c(-1.0, -1.2), H3 = c(-1.532, -1.609), H0 = c(-0.3, -0.4)))
  tp <- rbind(tp, transform(tp[1, ], role = "secondary", day = 180, lpd = -99))     # secondary rows are ignored
  cm <- data.frame(hypothesis_a = c("H0", "H0", "H1"), hypothesis_b = c("H1", "H3", "H3"), mcse_diff = c(0.04, 0.07, 0.05))
  ct <- elpd_contrasts(tp, cm)
  r <- ct[ct$hypothesis_a == "H1" & ct$hypothesis_b == "H3", ]
  d <- c(0.532, 0.409)
  expect_equal(r$elpd_diff_a_minus_b, sum(d))
  expect_equal(r$se_diff_observation_level, abs(d[1] - d[2]))                     # n = 2: sd * sqrt(2) = |d1 - d2|
  expect_equal(r$mcse_diff_monte_carlo, 0.05)
  expect_equal(r$ratio_diff_over_mcse, sum(d) / 0.05)
  expect_true(r$se_collapsed_flag); expect_match(r$flag_note, "COLLAPSED SE")
  expect_match(r$per_trial_lpd_diff, "final d84 \\+0.532; innova d90 \\+0.409")
  # differences of opposite sign: large SE, no flag
  ct2 <- elpd_contrasts(tp_fake(list(H0 = c(0, 0), H1 = c(-0.5, 0.4))))
  expect_false(ct2$se_collapsed_flag); expect_true(is.na(ct2$mcse_diff_monte_carlo))
  expect_match(ct2$note, "unstable in both directions")
  expect_error(elpd_contrasts(tp[, -6]), "lack column")
})

test_that("sensitivity_summary reports occupancy, elpd with MCSE, contrasts and responder p-values for every stage", {
  root <- normalizePath(tempfile("ssum_"), winslash = "/", mustWork = FALSE); res <- file.path(root, "output", "results")
  dir.create(res, recursive = TRUE); writeLines("J", file.path(res, "binding_stage.txt"))
  w <- function(d, f) utils::write.csv(d, f, row.names = FALSE)
  w(data.frame(stage = c("A", "A2", "J"), dose_mg = 4.5, mean_RO = c(0.93, 0.43, 0.76), peak_RO = NA, trough_RO = NA, adopted = c(FALSE, FALSE, TRUE)),
    file.path(res, "steady_state_occupancy_by_stage.csv"))
  w(data.frame(stage = "J", dose_mg = c(4.5, 4.5), uncertainty_source = c("binding_only", "binding_and_pk"), mean_RO_lo95 = c(0.61, 0.60),
               mean_RO_hi95 = c(0.87, 0.88)), file.path(res, "occupancy_uncertainty_J.csv"))
  fill <- function(dir, shift) {
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    w(data.frame(hypothesis = c("H0", "H1"), elpd_primary = c(-0.7, -1.8) + shift, mcse_elpd_primary = c(0.001, 0.04),
                 primary_endpoints = "final d84 + innova d90"), file.path(dir, "test_elpd.csv"))
    w(tp_fake(list(H0 = c(-0.3, -0.4) + shift, H1 = c(-0.9, -0.9) + shift)), file.path(dir, "test_predictions.csv"))
    w(data.frame(hypothesis_a = "H0", hypothesis_b = "H1", mcse_diff = 0.03), file.path(dir, "test_elpd_contrast_mcse.csv"))
    w(data.frame(hypothesis = "H1", trial = "final", cut_pct = 30, ppp_two_sided = 0.45 + shift, obs_diff = 0.15, pred_diff_median = 0.07),
      file.path(dir, "responder_scores.csv"))
    w(data.frame(hypothesis = "H1", trial = "final", omega_mult = c(1, 2), ppp_two_sided = c(0.9, 0.8), obs_diff = -0.4,
                 diff_median = -0.5, diff_lo90 = -1, diff_hi90 = 0), file.path(dir, "virtual_summary.csv"))
  }
  fill(res, 0); fill(file.path(res, "sensitivity_stage_A2"), -1); fill(file.path(res, "sensitivity_stage_A"), -0.5)
  s <- sensitivity_summary(root)
  expect_setequal(unique(s$stage), c("J", "A2", "A"))
  occ <- s[s$metric == "mean_steady_state_occupancy_4.5mg", ]
  # the reported band is the binding-only one, never the binding + PK band (design D3; R5 verification M3)
  expect_equal(occ$value[occ$stage == "A2"], 0.43); expect_equal(occ$lo[occ$stage == "J"], 0.61); expect_equal(occ$hi[occ$stage == "J"], 0.87)
  expect_equal(occ$note[occ$stage == "J"], "lo/hi: binding-only Laplace 95% band (the binding + PK band is not reported; design D3)")
  expect_equal(occ$note[occ$stage == "A2"], "point value (no band computed for this stage)")
  el <- s[s$metric == "elpd_primary" & s$stage == "A2", ]
  expect_equal(el$value, c(-1.7, -2.8)); expect_equal(el$mcse_monte_carlo, c(0.001, 0.04))
  ct <- s[s$metric == "elpd_contrast_a_minus_b" & s$stage == "J", ]
  expect_equal(ct$value, 1.1); expect_equal(ct$se_observation_level, 0.1); expect_equal(ct$mcse_monte_carlo, 0.03)
  expect_equal(s$value[s$metric == "responder_ppp_two_sided" & s$stage == "A"], -0.05)
  expect_equal(nrow(s[s$metric == "virtual_diff_ppp_two_sided", ]), 3)            # omega_mult 1 only
  expect_match(unique(s$stage_role[s$stage == "J"]), "^PRIMARY")
  unlink(file.path(res, "sensitivity_stage_A", "responder_scores.csv"))
  expect_error(sensitivity_summary(root), "missing input .*sensitivity_stage_A/responder_scores.csv")
})

# ---- scripts 10 and 11 (R3b): adopted stage only, clear stops, no Jansen S1, required outputs ----
test_that("scripts 10 and 11 stop with a message naming a missing input", {
  repo <- normalizePath(file.path("..", ".."), winslash = "/")
  root <- normalizePath(tempfile("figtab_"), winslash = "/", mustWork = FALSE); dir.create(root)
  file.copy(file.path(repo, c("R", "scripts", "data")), root, recursive = TRUE)
  dir.create(file.path(root, "output", "results"), recursive = TRUE)
  for (s in c("10_figures.R", "11_tables.R")) {
    r <- run_step(s, root, file.path(root, paste0(s, ".log")))
    expect_false(r$status == 0L, info = s)
    expect_true(any(grepl("missing input file[(]s[)]:.*binding_stage.txt", readLines(r$log, warn = FALSE))), info = s)
  }
  writeLines("J", file.path(root, "output", "results", "binding_stage.txt"))
  r <- run_step("11_tables.R", root, file.path(root, "t.log"))
  expect_true(any(grepl("missing input file[(]s[)]:.*stage_decision.csv", readLines(r$log, warn = FALSE))))
})

test_that("figures and tables use the adopted stage's files, never Jansen's S1, and write every required output", {
  s10 <- paste(readLines(file.path("..", "..", "scripts", "10_figures.R")), collapse = "\n")
  s11 <- paste(readLines(file.path("..", "..", "scripts", "11_tables.R")), collapse = "\n")
  for (s in list(s10, s11)) {
    expect_match(s, 'readLines(file.path(res, "binding_stage.txt"))[1]', fixed = TRUE)
    expect_false(grepl("$S1_jansen|[[\"S1_jansen", s, fixed = TRUE))                      # never read for display
    expect_false(grepl('"S1_jansen"', s, fixed = TRUE))
  }
  for (f in c("fig1_schematic", "fig2_pk_pet", "fig3_training_fits", "fig4_heldout", "fig5_cytokines", "fig6_virtual_trials",
              "fig7_occupancy", "fig8_power", "figS1_sobol", "figS2_power_sd_sensitivity", "figure_notes.csv",
              "sobol_seed_agreement.csv", "occupancy_uncertainty_%s.csv", "steady_state_occupancy_by_stage.csv", "true_lo90"))
    expect_true(grepl(f, s10, fixed = TRUE), info = f)
  expect_match(s10, 'compression = "lzw"', fixed = TRUE); expect_match(s10, "dpi = 300", fixed = TRUE)
  expect_match(s10, "Sobol 2007", fixed = TRUE); expect_match(s10, "Saltelli", fixed = TRUE)
  for (f in c("table1_module_screen.csv", "table2_parameters.csv", "table2_footnotes.csv", "table3_heldout.csv", "test_elpd_contrasts.csv",
              "table4_virtual.csv", "tableS_occupancy_sensitivity.csv", "tableS_identifiability.csv", "tableS_sd_sensitivity.csv",
              "tableS_responder_calibrations.csv", "tableS_pk_structure.csv", "tableS_bruun_check.csv", "tableS_sobol.csv",
              "posterior_source_type(", "elpd_contrasts(", "pbo_emax_logit", "consistency check, not a candidate calibration",
              "koff_provenance.csv", "pk_fit_notes.txt", "stage_decision.csv"))
    expect_true(grepl(f, s11, fixed = TRUE), info = f)
})

# ---- R4 fix round 1 (review I4, I9): Fig 3 labels and Fig 6 layers ----
test_that("arm_label gives observed and predicted rows of Fig 3 the same category", {
  arms <- data.frame(trial = "younger2013", arm = c("placebo", "ldn_4.5mg"), day = c(28, 84), stringsAsFactors = FALSE)
  lab <- arm_label(arms$trial, arms$arm, arms$day)
  expect_equal(lab, c("Younger 2013\nPlacebo (day 28)", "Younger 2013\nLDN 4.5 mg (day 84)"))
  pred <- arms[rep(1:2, 4), ]                                     # one row per hypothesis, as script 10 builds them
  expect_setequal(unique(arm_label(pred$trial, pred$arm, pred$day)), lab)
  expect_equal(arm_label("final2023", "ldn", 84), "Final 2023\nLDN (day 84)")   # arm name without a dose: no crash
  s10 <- paste(readLines(file.path("..", "..", "scripts", "10_figures.R")), collapse = "\n")
  expect_match(s10, "day = a$day", fixed = TRUE)
  expect_match(s10, "arms$arm_id <- arm_label(arms$trial, arms$arm, arms$day)", fixed = TRUE)
  expect_match(s10, "pred_rows$arm_id <- arm_label(pred_rows$trial, pred_rows$arm, pred_rows$day)", fixed = TRUE)
  expect_match(s10, "identical(sort(unique(pred_rows$arm_id)), sort(unique(arms$arm_id)))", fixed = TRUE)
})

test_that("Fig 6: the zero line has its own data, the simulated count is computed, and the unused legend frame is gone", {
  s10 <- paste(readLines(file.path("..", "..", "scripts", "10_figures.R")), collapse = "\n")
  expect_match(s10, "geom_hline(data = data.frame(y = 0)", fixed = TRUE)
  expect_false(grepl("5000 simulated", s10, fixed = TRUE))
  expect_false(grepl("ob6_leg", s10, fixed = TRUE))
})

# ---- R5 (Task 14): labels and American spelling (ruling R3), the target-engagement ladder, scenario values (reference from
# script 03's files), key quantities traceable to a file and column, missing inputs ----
test_that("BRITISH_MARKERS is the manuscript gate's list (manuscript/check_consistency.py, ruling R3)", {
  expect_identical(BRITISH_MARKERS, c("anaesthesi", "randomis", "modelling", "tumour", "minimis", "maximis",
    "characterise", "characterisation", "behaviour", "haemo", "oedema", "ageing", "labelled", "organis", "colour", "favour",
    "centre", "fibre", "defence", "licence", "catalogue"))
})

test_that("british_hits flags British forms, ignores American ones and the listed exceptions", {
  expect_setequal(british_hits(c("Sensitisation", "percent blockade normalised", "posterior labelled", "point favours LDN",
                                 "non-factorising", "summarises", "randomised", "SDs digitised from Figure 4")),
                  c("isation", "sensitis", "normalis", "labelled", "favour", "factoris", "summaris", "randomis", "digitis"))
  expect_length(british_hits(c("sensitization", "normalized", "labeled", "favors", "organism: human", "analyses", "gray", "optimistic")), 0)
  expect_equal(british_hits("Equalising it fits the PET data"), "equalis")              # R5 verification M5 (script 03's note)
  expect_length(british_hits("Equalizing it fits the PET data"), 0)
})

test_that("figure label strings contain no British spellings", {
  labs <- unlist(REPORT_LABELS, use.names = FALSE)
  expect_gt(length(labs), 10)
  expect_length(british_hits(labs), 0)
  expect_identical(HYP_LABELS[["H1"]], "H1: MOR blockade with adaptation")           # design D14
  expect_false(any(grepl("intermittent", labs, ignore.case = TRUE)))
  expect_setequal(names(HYP_LABELS), c("H0", "H1", "H2", "H3"))
  expect_setequal(names(CLASS_LABELS), c("null", "H1", "H3"))
})

# Every string literal of R/ and scripts/ (the text that reaches figures, legends, CSV notes and logs). Data keys and parsers of
# curated data text are listed with their reason; nothing else may carry a British form.
test_that("string literals in R/ and scripts/ carry no British spelling outside the listed data keys", {
  allow <- data.frame(file = c("R/pet.R", "R/heldout_data.R", "R/data_io.R", "R/data_io.R", "scripts/08_test_cytokines.R", "scripts/11_tables.R"),
                      text = c("normalised to 1 h scan", "favour", "unrecognised", "digitised", "point_favours", "point_favours"),
                      reason = c("value of the reference column of data/test/pet_occupancy.csv (frozen test data)",
                                 "parses the curated QST text of data/test (favours LDN)", "error messages tested in test-data.R",
                                 "curated vocabulary value of the `verified` column of the data CSVs (read_dataset())",
                                 "column name of qst_test.csv", "column name of qst_test.csv"), stringsAsFactors = FALSE)
  root <- file.path("..", "..")
  files <- c(file.path("R", list.files(file.path(root, "R"), pattern = "[.]R$")),
             file.path("scripts", list.files(file.path(root, "scripts"), pattern = "[.]R$")))
  bad <- character(0)
  for (f in files) {
    pd <- utils::getParseData(parse(file.path(root, f), keep.source = TRUE))
    s <- pd$text[pd$token == "STR_CONST"]
    s <- s[!gsub("^[\"']|[\"']$", "", s) %in% c(BRITISH_MARKERS, BRITISH_MARKERS_EXTRA)]   # the marker list itself (R/reporting.R)
    for (x in allow$text[allow$file == f]) s <- gsub(x, "", s, fixed = TRUE)
    h <- british_hits(s)
    if (length(h)) bad <- c(bad, sprintf("%s: %s", f, paste(h, collapse = ", ")))
  }
  expect_identical(bad, character(0), info = paste(bad, collapse = " | "))
})

test_that("with_hyp_label adds the D14 hypothesis labels next to the codes and leaves other values alone", {
  d <- data.frame(hypothesis = c("H1", "H0", "all (hypothesis-independent)"), x = 1:3, stringsAsFactors = FALSE)
  o <- with_hyp_label(d)
  expect_identical(names(o), c("hypothesis", "hypothesis_label", "x"))
  expect_identical(o$hypothesis_label, c("H1: MOR blockade with adaptation", HYP_LABELS[["H0"]], "all (hypothesis-independent)"))
  expect_identical(with_hyp_label(data.frame(y = 1)), data.frame(y = 1))            # no hypothesis column: unchanged
})

ladder_inputs <- function() {
  prof <- function(s) data.frame(hour = 0:24, Cu_NTX = s * (0.1 + sin(pi * (0:24) / 24)), Cu_BN = s * (3 + 8 * sin(pi * (0:24) / 24)))
  list(profiles = list(fp_dose = prof(1), linear = prof(0.5)), kpuu_grid = c(1, 0.3, 0.1, 0.03, 0),
       affinity = data.frame(target = c("MOR", "MOR", "KOR", "DOR"), analyte = c("NTX", "BN", "NTX", "NTX"), kd_nM = c(0.47, 2.12, 0.19, 60),
                             stringsAsFactors = FALSE),
       kd_in_vivo = data.frame(analyte = c("NTX", "BN"), lo = c(0.14, 0.62), hi = c(0.8, 3.6), reference = c(0.143, 0.644), stringsAsFactors = FALSE),
       tlr4_ic50_nM = 105500)
}

test_that("ladder_data has one row per marker and positive concentrations", {
  x <- ladder_inputs()
  d <- do.call(ladder_data, x)
  # 2 analytes x 2 PK structures in plasma; brain 6-beta-naltrexol for every kpuu_BN > 0; 4 in vitro constants; 2 in vivo Kd
  # ranges; TLR4; OGFr
  expect_equal(nrow(d), 4 + 4 + 4 + 2 + 1 + 1)
  expect_false(anyDuplicated(d$marker) > 0)
  expect_true(all(is.finite(d$lo) & is.finite(d$hi) & d$lo > 0 & d$hi >= d$lo))
  ex <- d[d$group == "exposure", ]
  expect_equal(ex$lo[ex$marker == "plasma_NTX_fp_dose"], min(x$profiles$fp_dose$Cu_NTX))
  expect_equal(ex$hi[ex$marker == "plasma_BN_linear"], max(x$profiles$linear$Cu_BN))
  expect_equal(ex$hi[ex$marker == "brain_BN_kpuu_0.1"], 0.1 * max(x$profiles$fp_dose$Cu_BN))   # reference PK, equilibrium partition
  expect_false(any(grepl("kpuu_0$", d$marker)))                                             # kpuu_BN 0: no brain 6-beta-naltrexol
  af <- d[d$group == "affinity", ]
  mor <- af[af$marker == "kd_MOR_NTX_in_vitro", ]
  expect_equal(c(mor$iso10, mor$iso50, mor$iso90), 0.47 * c(1 / 9, 1, 9))                  # C = Kd p / (1 - p)
  iv <- af[af$marker == "kd_MOR_BN_stage_J", ]
  expect_equal(c(iv$lo, iv$hi, iv$iso50), c(0.62, 3.6, 0.644))
  tl <- d[d$marker == "ic50_TLR4_NTX", ]
  expect_equal(tl$lo, 105500); expect_match(tl$label, "(+)-naltrexone, murine BV-2", fixed = TRUE)
  og <- d[d$marker == "OGFr", ]
  expect_match(og$label, "no measured affinity")
  expect_true(og$lo <= min(d$lo[d$marker != "OGFr"]) && og$hi >= max(d$hi[d$marker != "OGFr"]))
  expect_length(british_hits(d$label), 0)
  expect_error(ladder_data(x$profiles["linear"], x$kpuu_grid, x$affinity, x$kd_in_vivo, x$tlr4_ic50_nM), "fp_dose")
})

# Fake script-03 (reference) and script-03b (all scenarios) outputs at 4.5 mg for a three-scenario grid.
scen_inputs <- function(ref_shift = 0) {
  grid <- data.frame(id = c("fpdose_k1", "fpdose_k0.1", "linear_k0.1"), pk_structure = c("fp_dose", "fp_dose", "linear"),
                     kpuu_BN = c(1, 0.1, 0.1), is_reference = c(FALSE, TRUE, FALSE), is_coreference = c(FALSE, FALSE, TRUE),
                     smoke_run = FALSE, stringsAsFactors = FALSE)
  occ <- function(id, m) data.frame(id = id, stage = "J", dose_mg = c(1.5, 4.5), mean_RO = m - c(0.1, 0), peak_RO = m + 0.02,
                                    trough_RO = m - 0.03, swing = 0.05, share_BN = 0.3, n_doses_to_steady_state = 40)
  s03b <- list(
    occ = rbind(occ("fpdose_k1", 0.92), occ("fpdose_k0.1", 0.86), occ("linear_k0.1", 0.83)),
    band = data.frame(id = grid$id, stage = "J", dose_mg = 4.5, uncertainty_source = "binding_only", mean_RO_point = c(0.92, 0.86, 0.83),
                      mean_RO_lo95 = c(0.82, 0.77, 0.72), mean_RO_hi95 = c(0.97, 0.92, 0.90)),
    dor_kor = rbind(data.frame(id = grid$id, stage = "J", dose_mg = 4.5, target = "DOR", mean_occupancy = c(0.10, 0.06, 0.04)),
                    data.frame(id = grid$id, stage = "J", dose_mg = 4.5, target = "KOR", mean_occupancy = c(0.92, 0.85, 0.80))),
    ce = rbind(data.frame(id = grid$id, window = "primary", window_start_h = 1, window_end_h = 2, dose_mg = 20, infusion_h = 0.5, threshold = 0.5,
                          max_RO_BN = c(0.6, 0.02, 0.01), t_at_max_h = 2, consistent = c(FALSE, TRUE, TRUE)),
               data.frame(id = grid$id, window = "sensitivity", window_start_h = 0.5, window_end_h = 6, dose_mg = 20, infusion_h = 0.5, threshold = 0.5,
                          max_RO_BN = c(0.7, 0.08, 0.04), t_at_max_h = 6, consistent = c(FALSE, TRUE, TRUE))),
    pet_fit = data.frame(id = rep(grid$id, each = 2), stage = c("A", "J"), wsse = c(90, 14, 90, 16, 90, 18), ed50_4h_mg = 5,
                         Kd_NTX_nM = c(0.47, 0.14, 0.47, 0.07, 0.47, 0.2), Kd_BN_nM = c(2.12, 0.6, 2.12, 0.3, 2.12, 0.9),
                         koff_NTX_per_h = 0.02, koff_BN_per_h = 0.002))
  ref03 <- list(
    occ = data.frame(dose_mg = c(1.5, 4.5), mean_RO = c(0.76, 0.86) + ref_shift, peak_RO = 0.88 + ref_shift, trough_RO = 0.82 + ref_shift),
    band = data.frame(stage = "J", dose_mg = c(4.5, 4.5), uncertainty_source = c("binding_only", "binding_and_pk"), mean_RO_point = 0.86 + ref_shift,
                      mean_RO_lo95 = c(0.771, 0.70), mean_RO_hi95 = c(0.921, 0.95)),
    dor_kor = data.frame(stage = "J", dose_mg = 4.5, target = c("DOR", "KOR"), mean_occupancy = c(0.061, 0.851)),
    bp = list(Kd_NTX = 0.071, Kd_BN = 0.31, koff_NTX = 0.021, koff_BN = 0.0021),
    pet_metrics = data.frame(stage = c("A", "J all"), wSSE = c(90, 16.1)),
    ed50 = data.frame(stage = c("A", "J"), model_ed50_mg = c(1, 5.06)))
  list(grid = grid, ref03 = ref03, s03b = s03b)
}

test_that("scenario_values takes the reference from script 03's files and the other scenarios from 03b's", {
  x <- scen_inputs()
  v <- scenario_values(x$grid, x$ref03, x$s03b, dose = 4.5)
  expect_identical(v$id, x$grid$id)
  r <- v[v$id == "fpdose_k0.1", ]
  expect_equal(c(r$mean_RO, r$band_lo95, r$band_hi95, r$KOR, r$DOR, r$Kd_NTX_nM, r$wsse_pet, r$ed50_4h_mg),
               c(0.86, 0.771, 0.921, 0.851, 0.061, 0.071, 16.1, 5.06))                       # script 03's values, not 03b's
  expect_equal(r$swing_RO, 0.88 - 0.82)
  expect_match(r$value_source, "script 03")
  o <- v[v$id == "linear_k0.1", ]
  expect_equal(c(o$mean_RO, o$band_lo95, o$KOR, o$Kd_BN_nM, o$wsse_pet), c(0.83, 0.72, 0.80, 0.9, 18))
  expect_equal(v$d2_consistent_primary, c(FALSE, TRUE, TRUE)); expect_equal(v$d2_max_RO_BN_sensitivity[1], 0.7)
  expect_false(any(grepl("binding_and_pk|binding \\+ PK", names(v))))
  # 03 and 03b describe the same reference fit (agreement about 2e-7): a larger gap means files from different runs
  expect_error(scenario_values(x$grid, scen_inputs(ref_shift = 0.01)$ref03, x$s03b), "disagree")
  bad <- x$s03b; bad$occ <- bad$occ[bad$occ$id != "linear_k0.1", ]
  expect_error(scenario_values(x$grid, x$ref03, bad), "linear_k0.1")
})

test_that("table_key_quantities has at most 10 rows, each traceable to a source file and column", {
  x <- scen_inputs()
  sv <- scenario_values(x$grid, x$ref03, x$s03b)
  inp <- list(
    "scenario_headline.csv" = data.frame(d2_window = c("primary", "sensitivity"), min_mean_RO = c(0.83, 0.83), max_mean_RO = c(0.86, 0.86)),
    "occupancy_uncertainty_J.csv" = x$ref03$band,
    "scenario_occupancy_band.csv" = x$s03b$band,
    "table_scenarios.csv" = sv,
    "heldout_likelihood_ratios.csv" = data.frame(scenario = rep(c("fpdose_k0.1", "linear_k0.1"), each = 3), contrast = c("H0:H1", "H0:H3", "H1:H3"),
                                                 lr_total = c(2.5, 6.1, 2.4, 5.5, 6, 1.1), lr_final = 1, lr_innova = 2),
    "model_recovery_confusion.csv" = data.frame(scenario = "fpdose_k0.1", assignment = rep(c("odd_chains_generate", "even_chains_generate", "pooled"), each = 3),
                                                truth = "H1", best = c("null", "H1", "H3"), prob = c(0.35, 0.41, 0.24, 0.33, 0.43, 0.24, 0.34, 0.42, 0.24)),
    "scenario_central_exclusion.csv" = x$s03b$ce)
  kq <- key_quantities(inp, x$grid)
  expect_lte(nrow(kq), 10); expect_gte(nrow(kq), 8)
  expect_false(anyDuplicated(kq$quantity) > 0)
  for (i in seq_len(nrow(kq))) {
    files <- strsplit(kq$source_file[i], "; ", fixed = TRUE)[[1]]
    expect_true(all(files %in% names(inp)), info = kq$quantity[i])
    for (k in c("value", "lo", "hi")) {
      v <- kq[[k]][i]; col <- kq[[paste0(k, "_column")]][i]
      if (is.na(v)) { expect_true(is.na(col) || col == "", info = paste(kq$quantity[i], k)); next }
      found <- any(vapply(files, function(f) col %in% names(inp[[f]]) &&
                            any(abs(suppressWarnings(as.numeric(inp[[f]][[col]])) - v) < 1e-12, na.rm = TRUE), TRUE))
      expect_true(found, info = paste(kq$quantity[i], k, col))
    }
  }
  r <- kq[kq$quantity == "model_recovery_p_correct_H1_reference", ]
  expect_equal(c(r$value, r$lo, r$hi), c(0.42, 0.41, 0.43))                                   # pooled, per-assignment range (R22a)
  h <- kq[kq$quantity == "mean_occupancy_4.5mg_headline_range", ]
  expect_equal(c(h$lo, h$hi), c(0.83, 0.86))
  expect_length(british_hits(unlist(kq[vapply(kq, is.character, TRUE)])), 0)
})

# Fix round 1 (review minor 1): the wide tables show hypotheses as codes, so their notes define them with the D14 labels.
test_that("the notes of table_scenarios, table_lr_provenance and table_key_quantities carry the H1 label", {
  x <- scen_inputs(); sv <- scenario_values(x$grid, x$ref03, x$s03b)
  ssum <- data.frame(id = x$grid$id, elpd_H0 = -0.7, elpd_H1 = -1.6, elpd_H2 = -0.7, elpd_H3 = -2.5, lr_H0_H1 = 2.6, lr_H0_H3 = 6.1, lr_H1_H3 = 2.4,
                     elpd_ext_H0 = -0.6, elpd_ext_H1 = -2, elpd_ext_H3 = -3.5)
  ts <- scenario_table(sv, ssum, x$grid, x$s03b$ce)
  expect_match(ts$note[1], "H1: MOR blockade with adaptation", fixed = TRUE)
  expect_match(ts$note[1], "after 20 mg IV over 0.5 h; consistent below 0.5) on the primary (1-2 h) and sensitivity (0.5-6 h)", fixed = TRUE)
  expect_error(scenario_table(sv, ssum[-1, ], x$grid, x$s03b$ce), "fpdose_k1")
  ids <- x$grid$id[x$grid$is_reference | x$grid$is_coreference]
  prov <- data.frame(scenario = x$grid$id, analysis = "a", pk_structure = x$grid$pk_structure, binding_stage = "J", kpuu_BN = x$grid$kpuu_BN,
                     label = "post hoc", reason = "r", elpd_H0 = -0.7, elpd_H1 = -1.6, elpd_H3 = -2.5, lr_H0_H1 = 2.6, lr_H0_H3 = 6.1, source_file = "s")
  lr <- do.call(rbind, lapply(ids, function(id) data.frame(scenario = id, contrast = c("H0:H1", "H0:H3"), lr_total = 2, lr_final = 1, lr_innova = 2)))
  w <- do.call(rbind, lapply(ids, function(id) data.frame(scenario = id, class = c("null", "H1", "H3"), weight = c(0.6, 0.3, 0.1))))
  pt <- lr_provenance_table(prov, lr, w, x$grid)
  expect_true(all(grepl("H1: MOR blockade with adaptation", pt$note, fixed = TRUE)))
  inp <- list("scenario_headline.csv" = data.frame(d2_window = "primary", min_mean_RO = 0.83, max_mean_RO = 0.86), "occupancy_uncertainty_J.csv" = x$ref03$band,
              "scenario_occupancy_band.csv" = x$s03b$band, "table_scenarios.csv" = sv,
              "heldout_likelihood_ratios.csv" = lr, "model_recovery_confusion.csv" = data.frame(scenario = "fpdose_k0.1",
                assignment = c("odd_chains_generate", "even_chains_generate", "pooled"), truth = "H1", best = "H1", prob = c(0.41, 0.43, 0.42)),
              "scenario_central_exclusion.csv" = x$s03b$ce)
  kq <- key_quantities(inp, x$grid)
  hyp_rows <- grepl("^lr_|^model_recovery", kq$quantity)
  expect_true(all(grepl("H1: MOR blockade with adaptation", kq$note[hyp_rows], fixed = TRUE)))
  expect_false(any(grepl("intermittent", kq$note)))
})

# Fix round 1 (review minor 4): caption numbers come from the data; a missing protocol stops instead of printing NA or Inf.
test_that("fig_pet_design stops when the trough protocol or a single draw count is missing", {
  pd <- data.frame(id = "a", pk_structure = "fp_dose", kpuu_BN = 1, protocol = c("single_1.5mg_2h", "daily28_1.5mg_24h"), dose_mg = 1.5,
                   regimen = c("single", "daily"), n_doses = c(1L, 28L), time_h = c(2, 24), pred_pct = 50, ss_pred_pct = c(NA, 60),
                   true_lo95 = 40, true_hi95 = 60, n_draws_requested = 500)
  no_trough <- pd; no_trough$dose_mg <- c(1.5, 4.5)           # the daily scans are not at the lowest dose
  expect_error(fig_pet_design(no_trough, data.frame(), NULL, 10), "no trough scan")
  expect_error(fig_pet_design(pd[1, ], data.frame(), NULL, 10), "one daily dose count")
  pd2 <- pd; pd2$n_draws_requested <- c(500, 20)
  expect_error(fig_pet_design(pd2, data.frame(), NULL, 10), "one n_draws_requested")
})

test_that("script 12 takes the headline from scenario_values() and no longer names the binding + PK band", {
  s12 <- paste(readLines(file.path("..", "..", "scripts", "12_derived_quantities.R")), collapse = "\n")
  expect_match(s12, "sv <- scenario_values(grid, svi$ref03, svi$s03b, 4.5)", fixed = TRUE)
  expect_false(grepl("binding + PK", s12, fixed = TRUE))
  expect_match(s12, "n_score", fixed = TRUE)
})

test_that("scripts 10, 11 and 12 stop naming the missing R5 inputs before any work", {
  repo <- normalizePath(file.path("..", ".."), winslash = "/")
  root <- normalizePath(tempfile("r5rep_"), winslash = "/", mustWork = FALSE); dir.create(root)
  file.copy(file.path(repo, c("R", "scripts", "data")), root, recursive = TRUE)
  dir.create(file.path(root, "output", "results"), recursive = TRUE)
  writeLines("J", file.path(root, "output", "results", "binding_stage.txt"))
  want <- list("10_figures.R" = c("scenario_occupancy.csv", "heldout_likelihood_ratios.csv", "model_recovery_lr.csv", "pet_design.csv",
                                  "prior_posterior_marginals.csv", "test_extended_elpd.csv"),
               "11_tables.R" = c("scenario_grid.csv", "provenance_table.csv", "test_extended_predictions.csv", "scenario_summary.csv"),
               "12_derived_quantities.R" = c("scenario_headline.csv", "occupancy_washout.csv", "h1_peak_dose.csv", "uq_predictions.csv"))
  for (s in names(want)) {
    r <- run_step(s, root, file.path(root, paste0(s, ".log")))
    log <- paste(readLines(r$log, warn = FALSE), collapse = " ")
    expect_false(r$status == 0L, info = s)
    expect_match(log, "missing input file(s):", fixed = TRUE, info = s)
    for (f in want[[s]]) expect_true(grepl(f, log, fixed = TRUE), info = paste(s, f))
  }
})

test_that("the binding + PK band and the prior-determined fraction are gone from figures and tables (design D3, D7)", {
  s10 <- paste(readLines(file.path("..", "..", "scripts", "10_figures.R")), collapse = "\n")
  s11 <- paste(readLines(file.path("..", "..", "scripts", "11_tables.R")), collapse = "\n")
  for (s in list(s10, s11)) expect_false(grepl("binding_and_pk|binding \\+ PK", s))
  expect_match(s11, 'setdiff(names(pl), "prior_determined_fraction")', fixed = TRUE)
  for (f in c("fig_ladder", "graphical_abstract", "fig_occupancy_scenarios", "fig_heldout_lr", "fig_discriminability", "fig_pet_design",
              "fig_washout", "fig_prior_posterior", "fig_prior_sensitivity", "fig_extended_heldout"))
    expect_true(grepl(sprintf('"%s"', f), s10, fixed = TRUE), info = f)
  for (f in c("table_key_quantities.csv", "table_scenarios.csv", "table_lr_provenance.csv", "table_extended.csv"))
    expect_true(grepl(f, s11, fixed = TRUE), info = f)
})

# ---- R5 run verification, fix round 1 (Task 16): computed wording (I1, M3, M4, M5), provenance rows (I3), figures (I2, M8, M9) ----
test_that("wsse_comparison_phrase: worse, better or about as well on the 3.84 criterion; a difference at the threshold counts", {
  thr <- stats::qchisq(0.95, 1)
  expect_equal(thr, 3.841459, tolerance = 1e-6)
  w <- wsse_comparison_phrase(19.4, 14.8)                                      # R4 (kpuu_BN 1): the equal-koff refit fit worse
  expect_equal(w$direction, "worse")
  expect_identical(w$text, "fits the PET data worse (weighted SSE 19.4 against 14.8), so the data favor the assumed ratio")
  s <- wsse_comparison_phrase(16.0151, 16.3199)                                # R5 (kpuu_BN 0.1): 0.30 lower, far below 3.84
  expect_equal(s$direction, "similar")
  expect_identical(s$text, paste("fits the PET data about as well (weighted SSE 16.0 against 16.3; difference below 3.84), so the PET data do not",
                                 "discriminate the assumed ratio"))
  b <- wsse_comparison_phrase(10, 16.3199)
  expect_equal(b$direction, "better")
  expect_identical(b$text, "fits the PET data better (weighted SSE 10.0 against 16.3), so the data favor equal base rates over the assumed ratio")
  # the boundary: a difference exactly equal to the threshold counts as worse (alt - ref) or better (ref - alt)
  expect_equal(wsse_comparison_phrase(thr, 0)$direction, "worse"); expect_equal(wsse_comparison_phrase(0, thr)$direction, "better")
  expect_equal(wsse_comparison_phrase(20, 16, threshold = 4)$direction, "worse"); expect_equal(wsse_comparison_phrase(16, 20, threshold = 4)$direction, "better")
  expect_equal(wsse_comparison_phrase(19.99, 16, threshold = 4)$direction, "similar")
  expect_equal(wsse_comparison_phrase(16, 19.99, threshold = 4)$direction, "similar")
  expect_match(wsse_comparison_phrase(16, 17, threshold = 4)$text, "difference below 4.00", fixed = TRUE)
  expect_error(wsse_comparison_phrase(NA, 16), "finite"); expect_error(wsse_comparison_phrase(c(15, 16), 16), "finite")
  expect_length(british_hits(c(w$text, s$text, b$text)), 0)
})

test_that("pet_gof_sd_phrase words the stage-J fit by its chi-squared upper-tail P (consistent at P >= 0.05)", {
  g <- pet_gof_sd_phrase(16.31994, 9, 10)                                      # the R5 stage-J fit: P = 0.06
  expect_equal(g$p, stats::pchisq(16.31994, 9, lower.tail = FALSE)); expect_true(g$consistent)
  expect_identical(g$text, "consistent with the documented default sd of 10 percentage points for the rows that report none (chi-squared P = 0.06)")
  h <- pet_gof_sd_phrase(25, 9, 10)
  expect_false(h$consistent)
  expect_identical(h$text, sprintf(paste("larger than expected under the documented default sd of 10 percentage points (chi-squared P = %.3f), so the",
                                         "assumed sds may be optimistic"), stats::pchisq(25, 9, lower.tail = FALSE)))
  q <- stats::qchisq(0.95, 9)
  expect_true(pet_gof_sd_phrase(q - 1e-6, 9, 10)$consistent); expect_false(pet_gof_sd_phrase(q + 1e-6, 9, 10)$consistent)
  expect_error(pet_gof_sd_phrase(NA_real_, 9, 10), "finite"); expect_error(pet_gof_sd_phrase(16, 0, 10), "degrees of freedom")
  expect_length(british_hits(c(g$text, h$text)), 0)
})

test_that("the binding + PK rows of occupancy_uncertainty_J.csv say the band is not reported (design D3); other rows keep their note", {
  src <- c("binding_only", "binding_only", "binding_and_pk", "binding_and_pk", NA)
  n <- occupancy_band_notes(src, "")
  expect_equal(n[c(1, 2, 5)], c("", "", ""))
  expect_true(all(n[3:4] == OCC_BAND_PK_NOTE))
  expect_match(OCC_BAND_PK_NOTE, paste("^Not reported \\(design D3\\): it holds the PET-calibrated binding fixed while the PK varies, and recalibration",
                                       "moves occupancy the other way, so it is directionally misleading; kept for completeness"))
  m <- occupancy_band_notes(src, "A base note.")
  expect_equal(m[1], "A base note."); expect_equal(m[3], paste("A base note.", OCC_BAND_PK_NOTE))
  expect_length(occupancy_band_notes(character(0), ""), 0)
})

test_that("scripts 03, 10 and 11 word the equal-koff comparison and script 03's notes by computation, never by a fixed claim", {
  rd <- function(f) paste(readLines(file.path("..", "..", "scripts", f)), collapse = "\n")
  s03 <- rd("03_test_pet.R"); s10 <- rd("10_figures.R"); s11 <- rd("11_tables.R")
  for (s in list(s03, s10, s11)) {
    expect_match(s, "wsse_comparison_phrase(", fixed = TRUE)
    expect_false(grepl("fits the PET data WORSE|worse PET fit", s))
  }
  expect_false(grepl("Equalising", s03, fixed = TRUE))
  expect_match(s03, "pet_gof_sd_phrase(fitJ$wsse, j_df, PET_DEFAULT_SD)", fixed = TRUE)
  expect_false(grepl("Being close to 1", s03, fixed = TRUE))
  expect_match(s03, "unc$note <- occupancy_band_notes(unc$uncertainty_source, paste(unc_note, collapse = \" \"))", fixed = TRUE)
  expect_match(s03, "only the binding-only band is reported", fixed = TRUE); expect_match(s03, "OCC_BAND_PK_NOT_REPORTED_REASON", fixed = TRUE)
})

test_that("lr_provenance_table keeps this run's stage A and A2 rows (no scenario: no per-trial LRs or weights) and names them in its note", {
  x <- scen_inputs(); ids <- x$grid$id[x$grid$is_reference | x$grid$is_coreference]
  prov <- data.frame(scenario = c(x$grid$id, NA, NA), analysis = c("a", "b", "c", "This run: stage A binding", "This run: stage A2 binding"),
                     pk_structure = c(x$grid$pk_structure, "fp_dose", "fp_dose"), binding_stage = c("J", "J", "J", "A", "A2"),
                     kpuu_BN = c(x$grid$kpuu_BN, 0.1, 0.1), label = c("post hoc", "added at review (2026-11)", "added at review (2026-11)", "post hoc", "post hoc"),
                     reason = "r", elpd_H0 = -0.6690123, elpd_H1 = c(-1.6, -2, -2.2, -3.3127118, -3.0921598), elpd_H3 = -2.4804132,
                     lr_H0_H1 = 1, lr_H0_H3 = 1, source_file = "s", stringsAsFactors = FALSE)
  prov$lr_H0_H1 <- exp(prov$elpd_H0 - prov$elpd_H1); prov$lr_H0_H3 <- exp(prov$elpd_H0 - prov$elpd_H3)
  lr <- do.call(rbind, lapply(ids, function(id) data.frame(scenario = id, contrast = c("H0:H1", "H0:H3"), lr_total = 2, lr_final = 1, lr_innova = 2)))
  w <- do.call(rbind, lapply(ids, function(id) data.frame(scenario = id, class = c("null", "H1", "H3"), weight = c(0.6, 0.3, 0.1))))
  pt <- lr_provenance_table(prov, lr, w, x$grid)
  expect_equal(nrow(pt), 5)
  now <- pt[grepl("^This run", pt$analysis), ]
  expect_true(all(is.na(now$lr_H0_H1_final)) && all(is.na(now$weight_null)))
  expect_equal(round(now$lr_H0_H1, 2), c(14.07, 11.28)); expect_equal(round(now$lr_H0_H3, 2), c(6.12, 6.12))
  expect_equal(now$lr_H1_H3, exp(now$elpd_H1 - now$elpd_H3))
  expect_true(all(grepl("Rows named 'This run' are this run's binding-stage A and A2 sensitivity passes", pt$note, fixed = TRUE)))
})

test_that("fig_occupancy_scenarios draws the swing as panel B, not an inset, and keeps every Rabiner point and key clear of the data", {
  suppressWarnings({ withr::local_package("ggplot2"); withr::local_package("patchwork") })   # "built under R 4.5.3" notices
  src <- paste(readLines(file.path("..", "..", "R", "figures_r5.R")), collapse = "\n")
  expect_false(grepl("inset_element(", src, fixed = TRUE))
  x <- scen_inputs(); sv <- scenario_values(x$grid, x$ref03, x$s03b)
  curves <- do.call(rbind, lapply(seq_len(nrow(x$grid)), function(i) data.frame(id = x$grid$id[i], pk_structure = x$grid$pk_structure[i],
    kpuu_BN = x$grid$kpuu_BN[i], dose_mg = c(0.1, 1, 4.5, 50), mean_RO = c(0.05, 0.5, 0.86, 0.99) - i / 100, peak_RO = NA, trough_RO = NA)))
  rab <- data.frame(dose_mg = c(2, 5, 5, 15, 50, 50), occupancy_pct = c(27, 45, 58, 61, 91, 97))
  f <- fig_occupancy_scenarios(curves, sv, x$grid, rab, data.frame(d2_window = "primary", min_mean_RO = 0.74, max_mean_RO = 0.92))
  expect_s3_class(f$plot, "patchwork")
  main <- f$plot[[1]]; swing <- f$plot[[2]]
  expect_equal(nrow(ggplot2::layer_data(main, 3)), 6)                         # the 6 Rabiner points, in panel A
  expect_equal(main$theme$legend.position, "bottom"); expect_equal(swing$theme$legend.position, "bottom")
  expect_match(main$labels$title, "^a "); expect_match(swing$labels$title, "^b ")
  expect_equal(f$notes$panel, c("A", "B"))
  expect_match(f$notes$note[1], "(all 6 observations)", fixed = TRUE); expect_match(f$notes$note[2], "peak minus trough")
  expect_false(any(grepl("Inset", f$notes$note)))
})

test_that("fig_pet_design B: one facet per dose and the protocol coded by color, linetype and marker together", {
  suppressWarnings({ withr::local_package("ggplot2"); withr::local_package("patchwork") })   # "built under R 4.5.3" notices
  pr <- data.frame(regimen = c("single", "single", "single", "daily", "daily"), time_h = c(2, 4, 24, 2, 24), n_doses = c(1L, 1L, 1L, 28L, 28L))
  pd <- do.call(rbind, lapply(c(1.5, 4.5), function(d) data.frame(id = "fpdose_k0.1", pk_structure = "fp_dose", kpuu_BN = 0.1,
    protocol = sprintf("%s_%gmg_%gh", pr$regimen, d, pr$time_h), dose_mg = d, pr, pred_pct = 50, ss_pred_pct = ifelse(pr$regimen == "daily", 60, NA),
    true_lo95 = 40, true_hi95 = 60, n_draws_requested = 500)))
  cls <- do.call(rbind, lapply(c(4, 8), function(n) data.frame(kpuu_BN = 0.1, protocol = pd$protocol, dose_mg = pd$dose_mg, regimen = pd$regimen,
                                                              time_h = pd$time_h, n = n, p_correct_mean = 0.56 + n / 100)))
  f <- fig_pet_design(pd, cls, data.frame(kpuu_BN = 0.1, is_reference = TRUE), 10)
  pb <- f$plot[[2]]
  for (a in c("colour", "linetype", "shape")) expect_equal(rlang::as_label(pb$mapping[[a]]), "proto", info = a)
  pts <- ggplot2::layer_data(pb, 2); lns <- ggplot2::layer_data(pb, 1)
  expect_equal(length(unique(pts$PANEL)), 2)                                    # 1.5 and 4.5 mg
  expect_equal(nrow(unique(pts[, c("colour", "shape")])), 5); expect_equal(length(unique(lns$linetype)), 5)
  expect_equal(nrow(unique(pts[pts$PANEL == 1, c("colour", "shape")])), 5)       # within a panel every protocol is distinct
  expect_false(any(PET_PROTOCOL_COLORS %in% PK_COLORS))                         # panel A's PK colors keep their meaning
  expect_match(f$notes$note[2], "one panel per dose", fixed = TRUE)
})

test_that("graphical_abstract: the key of the PET points sits below the panel, and the panel says the band is a steady state", {
  suppressWarnings({ withr::local_package("ggplot2"); withr::local_package("patchwork") })   # "built under R 4.5.3" notices
  x <- scen_inputs(); sv <- scenario_values(x$grid, x$ref03, x$s03b)
  curves <- do.call(rbind, lapply(seq_len(nrow(x$grid)), function(i) data.frame(id = x$grid$id[i], pk_structure = x$grid$pk_structure[i],
    kpuu_BN = x$grid$kpuu_BN[i], dose_mg = c(0.25, 1, 4.5, 10), mean_RO = c(0.2, 0.5, 0.86, 0.95) - i / 100, peak_RO = NA, trough_RO = NA)))
  rab <- data.frame(dose_mg = c(2, 5, 5, 15, 50, 50), occupancy_pct = c(27, 45, 58, 61, 91, 97))
  lr <- data.frame(scenario = "fpdose_k0.1", contrast = c("H0:H1", "H0:H3"), lr_total = c(3.77, 6.12), lr_final = 1, lr_innova = 2)
  f <- graphical_abstract(curves, sv, x$grid, rab, lr, data.frame(d2_window = "primary", min_mean_RO = 0.74, max_mean_RO = 0.92))
  pa <- f$plot[[1]]
  expect_equal(pa$theme$legend.position, "bottom")
  expect_match(pa$labels$title, "steady-state", fixed = TRUE)
  expect_equal(ggplot2::get_guide_data(pa, "shape")$.label, "Rabiner 2011 PET, single dose (not steady state)")   # the key's label
})

test_that("figure cosmetics (R5 verification M8): right margins, the Younger 2013 box, the figS2 legends", {
  s10 <- paste(readLines(file.path("..", "..", "scripts", "10_figures.R")), collapse = "\n")
  src <- paste(readLines(file.path("..", "..", "R", "figures_r5.R")), collapse = "\n")
  expect_match(s10, "plot.margin = wide_right_margin()", fixed = TRUE)          # fig7_occupancy B
  expect_match(src, "plot.margin = wide_right_margin()", fixed = TRUE)          # fig_discriminability B
  expect_equal(as.numeric(wide_right_margin()), c(5.5, 22, 5.5, 5.5))
  expect_match(s10, 'box("tr_eff", 5.85, 8.55,', fixed = TRUE)                   # wider than the H boxes (6.0 to 8.4)
  expect_match(s10, 'legend.box = "vertical", legend.spacing.y = unit(1, "mm"), legend.margin = margin(0, 0, 0, 0)', fixed = TRUE)
})

test_that("fig1: the H2/H3 plasma-NTX fork sits well left of the Younger 2013 training bracket (fix review m4)", {
  s10 <- paste(readLines(file.path("..", "..", "scripts", "10_figures.R")), collapse = "\n")
  bracket_x <- 5.7; fork_x <- 5.45                                               # bracket: yr_path; fork: h23_path end and the two arrow tails
  expect_match(s10, sprintf("yr_path <- rbind(ar(5.85, 8.5, %s, 8.5), ar(%s, 8.5, %s, 2.9))", bracket_x, bracket_x, bracket_x), fixed = TRUE)
  expect_match(s10, sprintf("ar(1.2, 3.25, %s, 3.25))", fork_x), fixed = TRUE)
  expect_match(s10, sprintf("ar(%s, 3.25, 6.0, 3.9), ar(%s, 3.25, 6.0, 3.0)", fork_x, fork_x), fixed = TRUE)
  expect_gte(bracket_x - fork_x, 0.25)                                           # at least the pre-M8 clearance (0.2)
  expect_gt(fork_x, 5.4)                                                         # right of the binding box (3.0 to 5.4)
})

# Neurotherapeutics artwork rules: lowercase panel letters in the artwork, vector PDF beside the PNG and TIFF.
test_that("plot titles start with lowercase panel letters and save_fig also writes a cairo_pdf", {
  srcs <- c(figures_r5 = file.path("..", "..", "R", "figures_r5.R"), script10 = file.path("..", "..", "scripts", "10_figures.R"))
  txt <- vapply(srcs, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), "")
  upper <- "title = (sprintf\\()?\"[A-Z]  "; lower <- "title = (sprintf\\()?\"a  "
  for (nm in names(txt)) expect_false(grepl(upper, txt[[nm]]), info = nm)
  expect_true(any(vapply(txt, function(s) grepl(lower, s), TRUE)))
  expect_match(txt[["script10"]], "cairo_pdf", fixed = TRUE)
  expect_match(txt[["script10"]], "\\.pdf\"")
})
