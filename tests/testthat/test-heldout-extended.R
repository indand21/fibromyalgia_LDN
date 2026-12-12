# R5 D8 (Task 8): extended held-out scoring -- de Paula 2023, Bested 2023 and the Abou-Raya 2013 sensitivity.
xp <- function(...) file.path("..", "..", ...)
ext_file <- function() read_dataset(xp("data", "test", "extended_trials.csv"))

# Two-arm parallel fixture on the 0-10 scale: each arm's day-1 (baseline) and day-21 mean with its SE.
two_arm <- function(ldn_end = 5.5, pbo_end = 5.6) data.frame(
  trial = "fx", arm = rep(c("ldn_4.5mg", "placebo"), each = 2), schedule = rep(c("0:4.5", "0:0"), each = 2),
  day = c(1, 21, 1, 21), mean = c(7.0, ldn_end, 6.0, pbo_end), se = c(0.30, 0.50, 0.40, 0.45), sd = NA_real_,
  n = rep(c(20, 25), each = 2), scale = "0-10")

test_that("depaula_observation: hand-computed difference in mean change and its SE for a two-arm fixture", {
  o <- depaula_observation(two_arm(), rho = 0.5)
  # LDN change 5.5 - 7.0 = -1.5 with SE sqrt(0.30^2 + 0.50^2 - 2 * 0.5 * 0.30 * 0.50) = sqrt(0.19);
  # placebo change 5.6 - 6.0 = -0.4 with SE sqrt(0.40^2 + 0.45^2 - 2 * 0.5 * 0.40 * 0.45) = sqrt(0.1825)
  expect_equal(o$mean, -1.1)
  expect_equal(o$se, sqrt(0.19 + 0.1825))
  expect_equal(depaula_observation(two_arm(), rho = 0)$se, sqrt(0.30^2 + 0.50^2 + 0.40^2 + 0.45^2))
  expect_equal(o$levels$level, c("ldn", "placebo"))
  expect_equal(o$levels$baseline_nrs, c(7.0, 6.0))                 # each level's day-1 mean, for predict_trial()
  expect_equal(o$levels$schedule, c("0:4.5", "0:0"))
})

test_that("a negative contrast means benefit: a larger LDN change gives mean < 0, a larger placebo change mean > 0", {
  expect_lt(depaula_observation(two_arm(ldn_end = 5.5, pbo_end = 5.6), 0.5)$mean, 0)   # LDN -1.5 vs placebo -0.4
  expect_gt(depaula_observation(two_arm(ldn_end = 6.8, pbo_end = 5.0), 0.5)$mean, 0)   # LDN -0.2 vs placebo -1.0
})

test_that("arms of one drug level are pooled with n weights (the tDCS factor)", {
  four <- data.frame(arm = rep(c("ldn_a", "ldn_b", "placebo_a", "placebo_b"), each = 2),
                     schedule = rep(c("0:4.5", "0:4.5", "0:0", "0:0"), each = 2), day = c(1, 21),
                     mean = c(7.0, 5.5, 6.0, 5.0, 6.0, 5.6, 6.4, 5.4),
                     se = c(0.30, 0.50, 0.20, 0.40, 0.40, 0.45, 0.50, 0.60), sd = NA_real_,
                     n = rep(c(20, 30, 25, 15), each = 2), scale = "0-10")
  o <- depaula_observation(four, rho = 0.5)
  # per-arm SE^2 of change at rho 0.5: LDN 0.19 and 0.12; placebo 0.1825 and 0.31
  # pooled LDN change (20 * -1.5 + 30 * -1.0) / 50 = -1.2, SE sqrt(20^2 * 0.19 + 30^2 * 0.12) / 50
  # pooled placebo change (25 * -0.4 + 15 * -1.0) / 40 = -0.625, SE sqrt(25^2 * 0.1825 + 15^2 * 0.31) / 40
  expect_equal(o$mean, -1.2 - -0.625)
  expect_equal(o$se, sqrt(184 / 50^2 + 183.8125 / 40^2))
  expect_equal(o$levels$baseline_nrs, c((20 * 7.0 + 30 * 6.0) / 50, (25 * 6.0 + 15 * 6.4) / 40))
  expect_equal(o$levels$n, c(50, 40))
})

test_that("the curated de Paula 2023 observation (four arms, rho 0.5) matches the hand computation", {
  et <- ext_file(); o <- depaula_observation(et[et$trial == "depaula2023", ], 0.5)
  # LDN: tDCS (n 21) 7.05 -> 5.52, sham (n 22) 6.67 -> 6.12; placebo: tDCS (n 22) 6.14 -> 5.50, sham (n 21) 6.23 -> 5.20
  expect_equal(o$mean, (21 * -1.53 + 22 * -0.55) / 43 - (22 * -0.64 + 21 * -1.03) / 43)
  se2 <- function(a, b, r) a^2 + b^2 - 2 * r * a * b
  expect_equal(o$se, sqrt((21^2 * se2(0.34, 0.55, 0.5) + 22^2 * se2(0.32, 0.44, 0.5)) / 43^2 +
                          (22^2 * se2(0.33, 0.49, 0.5) + 21^2 * se2(0.35, 0.45, 0.5)) / 43^2))
  expect_lt(o$mean, 0)
  expect_lt(depaula_observation(et[et$trial == "depaula2023", ], 0.7)$se, o$se)   # a higher correlation narrows it
  expect_error(depaula_observation(et[et$trial == "depaula2023" & et$day == 1, ], 0.5), "day")
})

test_that("Abou-Raya (Ruling R19): LDN minus placebo in mean change at day 168 on 0-10, SE from SD/sqrt(n) at rho 0.5", {
  et <- ext_file(); o <- change_difference_observation(et[et$trial == "abouraya2013", ], 0.5)
  expect_equal(o$mean, (45.5 - 65.6) / 10 - (55.3 - 66.0) / 10)
  s <- function(sd) sd / sqrt(37) / 10
  se2 <- function(a, b) s(a)^2 + s(b)^2 - 2 * 0.5 * s(a) * s(b)
  expect_equal(o$se, sqrt(se2(13.5, 14.1) + se2(13.5, 13.9)))
  expect_equal(o$levels$baseline_nrs, c(6.56, 6.60))
  expect_equal(o$end_day, 168)
})

test_that("ext_to_nrs puts SPIR (0-30) and VAS 0-100 on the 0-10 scale and refuses an unknown scale", {
  expect_equal(ext_to_nrs(c(-0.23, 65.6, 7.05), c("0-30", "0-100", "0-10")), c(-0.23 / 3, 6.56, 7.05))
  expect_error(ext_to_nrs(1, "0-5"), "scale")
})

test_that("Bested observation (Rulings R4, R5): the mean row is scored on 0-10, the median row has no SE", {
  et <- ext_file(); b <- et[et$trial == "bested2023", ]
  m <- bested_observation(b[b$role == "extended", ])
  expect_equal(m$obs, -0.23 / 3)
  expect_equal(m$se, 6.48 / sqrt(45) / 3)
  expect_equal(round(c(m$obs, m$se), 3), c(-0.077, 0.322))
  md <- bested_observation(b[b$role == "descriptive_only", ])
  expect_equal(md$obs, -0.33 / 3)
  expect_true(is.na(md$se))
})

test_that("Bested baseline (Ruling R16a): Table 7 BA1 mean on 0-10, the model's assumed SD, default bounds", {
  et <- ext_file(); b <- et[et$trial == "bested2023", ]
  expect_true(all(b$baseline_mean == 16.85) && all(is.na(b$baseline_sd)))
  bb <- bested_baseline(b[b$role == "extended", ])
  expect_equal(bb$mean, 16.85 / 3)
  expect_equal(bb$sd, ASSUMED_BASELINE_SD)
  expect_equal(ASSUMED_BASELINE_SD, 1.5)
  expect_equal(bb$bounds, DEFAULT_BASE_BOUNDS)
  expect_equal(bested_baseline(b[b$role == "extended", ], bounds = c(1, 10))$bounds, c(1, 10))
})

test_that("Bested design: the documented sequences and the R16a assessment windows", {
  et <- ext_file(); d <- bested_design(et[et$trial == "bested2023" & et$role == "extended", ])
  expect_setequal(setdiff(names(d), c("window", "assessments")), c("ldn_first", "placebo_first"))
  dose <- function(s) dose_by_day(parse_schedule(s), 56)
  expect_equal(dose(d$ldn_first$schedule), dose("0:4.5;21:0"))        # data/README.md: day 0 = first dosing day
  expect_equal(dose(d$placebo_first$schedule), dose("0:0;35:4.5"))
  expect_equal(d$ldn_first$n_days, 56)
  a <- d$assessments
  expect_equal(a$label, c("BA1", "OA1", "BA2", "OA2"))
  expect_equal(a$day, c(0, 20, 35, 55))                                  # windows 18-20, 33-35 and 53-55
  expect_equal(a$window_days, rep(3, 4))
})

# Hand-built simulation rows: assessments carry the estimand; condition_end rows hold absurd values that must be ignored.
hand_sim <- function() {
  a <- function(subject, sequence, vals) data.frame(subject = subject, sequence = sequence, kind = "assessment",
    label = c("BA1", "OA1", "BA2", "OA2"), day = c(0, 20, 35, 55), pain0 = vals[1], pain = vals, stringsAsFactors = FALSE)
  ce <- function(subject, sequence) data.frame(subject = subject, sequence = sequence, kind = "condition_end",
    label = c("ldn", "placebo"), day = c(21, 56), pain0 = 0, pain = c(100, -100), stringsAsFactors = FALSE)
  rbind(a(1, "ldn_first", c(6.0, 4.0, 5.5, 5.0)),      # LDN 6.0 -> 4.0 (-2.0); placebo 5.5 -> 5.0 (-0.5)
        a(2, "placebo_first", c(7.0, 6.0, 6.8, 5.0)),  # placebo 7.0 -> 6.0 (-1.0); LDN 6.8 -> 5.0 (-1.8)
        a(3, "ldn_first", c(5.0, 5.0, 5.0, 4.0)),      # LDN no change; placebo 5.0 -> 4.0 (-1.0)
        ce(1, "ldn_first"), ce(2, "placebo_first"), ce(3, "ldn_first"))
}

test_that("crossover_change_contrast: change from each period's baseline, mapped to the condition by sequence", {
  et <- ext_file(); d <- bested_design(et[et$trial == "bested2023" & et$role == "extended", ])
  cc <- crossover_change_contrast(hand_sim(), d)
  bs <- cc$by_subject[order(cc$by_subject$subject), ]
  expect_equal(bs$sequence, c("ldn_first", "placebo_first", "ldn_first"))
  expect_equal(bs$active_change, c(-2.0, -1.8, 0))     # LDN: period 1 in LDN-first, period 2 in placebo-first
  expect_equal(bs$control_change, c(-0.5, -1.0, -1.0))
  expect_equal(bs$within, c(-1.5, -0.8, 1.0))          # negative favors LDN; subject 3 favors placebo
  expect_equal(cc$mean_diff, mean(c(-1.5, -0.8, 1.0)))
  expect_equal(cc$median_diff, -0.8)
  # the absolute condition-end contrast of crossover_contrasts() is a different estimand
  expect_false(isTRUE(all.equal(unname(crossover_contrasts(hand_sim())$within), bs$within)))
  bad <- hand_sim(); bad <- bad[!(bad$subject == 2 & bad$label == "BA2"), ]
  expect_error(crossover_change_contrast(bad, d), "BA2")
})

# A small pharmacology for the simulation tests (as in test-crossover.R).
fx_pkp <- pk_default()
fx_bp <- scale_binding(binding_params(0.47, 2.12, 21, 2, 2, kpuu_BN = 0.1), 0.3, 0.00116)
fx_fit <- function(hyp, n = 4, log_sigma_rel = log(0.05)) {
  d <- cbind(mu_p = logit(seq(0.10, 0.20, length.out = n)), log_tau = log(0.3), log_kpbo = log(0.1), log_kout = log(0.1),
             log_sigma_rel = log_sigma_rel)
  if (hyp == "H3") d <- cbind(d, logit_Emax = logit(0.5))
  list(hyp = hyp, fixed = list(IC50_TLR4 = NA_real_, Kd_OGFr = 0.1), draws = d)
}
fx_oms <- data.frame(hypothesis = c("H0", "H3"), omega_p = 0.5, omega_e = c(0, 0.3), sd_res = 0.48)
fx_rho <- read_model_options(xp("data", "params", "model_options.csv"))$depaula_rho     # the curated values, base case first
# Built once for the file: the steady-state cache (as script 03 builds it) and one score_extended() run on H0 and H3.
fx_cache <- local({ v <- NULL; function() { if (is.null(v)) v <<- exposure_cache(c(0, 4.5), fx_pkp, fx_bp, max_doses = EXPOSURE_MAX_DOSES); v } })
fx_score <- function(map = lapply) score_extended(list(H0 = fx_fit("H0"), H3 = fx_fit("H3")), ext_file(), fx_cache(), fx_pkp,
                                                  fx_bp, fx_oms, fx_rho, n_draws = 4, seed = 61, n_per_seq = 50, map = map)
fx_scored <- local({ v <- NULL; function() { if (is.null(v)) v <<- fx_score(); v } })

test_that("simulated Bested contrast: centered on zero under H0 (balanced sequences) and negative for an active drug", {
  et <- ext_file(); row <- et[et$trial == "bested2023" & et$role == "extended", ]
  d <- bested_design(row); pr <- crossover_profiles(d, fx_pkp, fx_bp)
  th0 <- list(kout = 0.1, kpbo = 0.1); th3 <- c(th0, Emax = 0.5, Kd_OGFr = 0.1)
  run <- function(h, th) crossover_change_contrast(simulate_crossover(h, th, d, fx_pkp, fx_bp, 0.3, 2000, 0.5, 0.3,
                                                     5.6, 1.5, 0.48, seed = 4, profiles = pr), d)
  expect_lt(abs(run("H0", th0)$mean_diff), 0.06)
  expect_lt(run("H3", th3)$mean_diff, -0.1)
})

test_that("de Paula direction: when the LDN level improves more, the predicted difference is below zero", {
  # Placebo rows come first and the LDN arms start LOWER (6.0 against 6.5), so under H0 the baseline-proportional placebo
  # response gives the placebo level the larger change (difference > 0); a negative H3 difference can then only come from
  # the drug acting on the LDN level. Swapping the subtraction or the level order makes both expectations fail.
  rows <- data.frame(arm = rep(c("placebo_a", "placebo_b", "ldn_a", "ldn_b"), each = 2),
                     schedule = rep(c("0:0", "0:0", "0:4.5", "0:4.5"), each = 2), day = c(1, 21),
                     mean = c(6.5, 6.0, 6.5, 6.1, 6.0, 4.5, 6.0, 4.8), se = 0.3, sd = NA_real_, n = 20, scale = "0-10")
  o <- depaula_observation(rows, fx_rho[1])
  expect_equal(o$levels$level, c("ldn", "placebo"))
  expect_equal(o$levels$baseline_nrs, c(6.0, 6.5))
  expect_lt(o$mean, 0)                                                             # observed: LDN improves more
  d3 <- predict_change_difference(fx_fit("H3", log_sigma_rel = -Inf), o, fx_cache(), n_draws = 4, seed = 1)
  d0 <- predict_change_difference(fx_fit("H0", log_sigma_rel = -Inf), o, fx_cache(), n_draws = 4, seed = 1)
  expect_true(all(d3 < 0))
  expect_true(all(d0 > 0))
})

test_that("score_extended: one row per estimand and hypothesis, paired and reproducible draws, scheduling-independent", {
  s <- fx_scored()
  expect_true(all(c("trial", "role", "hypothesis", "obs", "se", "pred_median", "pred_lo90", "pred_hi90", "true_lo90",
                    "true_hi90", "inside90", "lpd", "lpd_mcse", "rho", "n_draws", "n_per_seq", "scored_in",
                    "interval_definition", "note") %in% names(s)))
  expect_false(any(c("lo90", "hi90") %in% names(s)))     # ruling R20: script 06's interval names only
  expect_equal(nrow(s), 2 * 6)                          # de Paula x 3 rho, Bested mean and median, Abou-Raya
  for (h in c("H0", "H3")) {
    x <- s[s$hypothesis == h, ]
    dp <- x[x$trial == "depaula2023", ]
    expect_equal(dp$rho, fx_rho)
    expect_equal(dp$role, c("extended", rep("extended_rho_sensitivity", length(fx_rho) - 1)))
    expect_equal(sum(x$trial == "depaula2023" & x$role == "extended"), 1)   # a filter on role counts de Paula once
    expect_equal(length(unique(dp$pred_median)), 1)      # one prediction, three observation SEs
    expect_equal(length(unique(dp$obs)), 1)
    expect_equal(length(unique(dp$se)), length(fx_rho))
    md <- x[x$trial == "bested2023" & x$role == "descriptive_only", ]
    expect_true(is.na(md$lpd) && is.na(md$se) && is.na(md$lpd_mcse))
    expect_true(is.na(md$pred_lo90) && is.na(md$pred_hi90) && is.na(md$inside90))   # no SE: no predictive interval
    expect_true(is.finite(md$true_lo90) && is.finite(md$true_hi90))
    expect_equal(md$interval_definition, HELDOUT_INTERVAL_DEF_NOSE)
    expect_match(md$scored_in, "^none")
    sc <- x[is.finite(x$se), ]
    expect_true(all(sc$interval_definition == HELDOUT_INTERVAL_DEF))
    expect_true(all(sc$pred_hi90 - sc$pred_lo90 > sc$true_hi90 - sc$true_lo90))   # observation error widens it
    bm <- x[x$trial == "bested2023" & x$role == "extended", ]
    expect_equal(bm$n_per_seq, 50); expect_true(is.finite(bm$lpd) && is.finite(bm$lpd_mcse))
    expect_equal(x$obs[x$trial == "abouraya2013"], -0.94)
    expect_equal(x$scored_in[x$trial == "abouraya2013"], "extended_plus_sensitivity")
    expect_true(all(x$n_draws == 4))
  }
  expect_equal(s$obs[s$trial == "bested2023" & s$role == "extended"], rep(-0.23 / 3, 2))
  expect_identical(fx_score(), s)                                               # reproducible from the seed
  expect_identical(fx_score(function(X, FUN) rev(lapply(rev(X), FUN))), s)      # any task order gives the same numbers
  expect_lt(s$pred_median[s$hypothesis == "H3" & s$trial == "bested2023" & s$role == "extended"],
            s$pred_median[s$hypothesis == "H0" & s$trial == "bested2023" & s$role == "extended"])
  expect_error(score_extended(list(H0 = fx_fit("H0")), ext_file(), fx_cache(), fx_pkp, fx_bp, fx_oms, c(0.5, 1.5)), "rho")
})

test_that("chain: score_extended() output into extended_elpd_sets() gives the documented set composition", {
  s <- fx_scored()
  prim <- data.frame(hypothesis = c("H0", "H3"), elpd_primary = c(-0.7, -2.5), mcse_elpd_primary = c(0.001, 0.07),
                     primary_endpoints = "final d84 + innova d90")
  e <- extended_elpd_sets(s, prim)
  expect_setequal(unique(e$set), c("primary", "extended", "extended_plus_sensitivity", sprintf("extended_depaula_rho_%g", fx_rho[-1])))
  for (h in c("H0", "H3")) {
    x <- s[s$hypothesis == h, ]; pe <- prim$elpd_primary[prim$hypothesis == h]; pm <- prim$mcse_elpd_primary[prim$hypothesis == h]
    pick <- function(trial, role, rho = NULL) { i <- x$trial == trial & x$role == role & (if (is.null(rho)) TRUE else x$rho == rho)
      stopifnot(sum(i) == 1); x[i, ] }
    dp1 <- pick("depaula2023", "extended", fx_rho[1]); bm <- pick("bested2023", "extended")
    ab <- pick("abouraya2013", "sensitivity_only")
    g <- function(set, col = "elpd") e[[col]][e$set == set & e$hypothesis == h]
    expect_equal(g("primary"), pe)
    expect_equal(g("extended"), pe + dp1$lpd + bm$lpd)                          # primary + de Paula at rho[1] + Bested mean
    expect_equal(g("extended", "mcse"), sqrt(pm^2 + dp1$lpd_mcse^2 + bm$lpd_mcse^2))
    expect_equal(g("extended_plus_sensitivity"), pe + dp1$lpd + bm$lpd + ab$lpd)   # Abou-Raya only here
    for (r in fx_rho[-1])
      expect_equal(g(sprintf("extended_depaula_rho_%g", r)), pe + pick("depaula2023", "extended_rho_sensitivity", r)$lpd + bm$lpd)
    others <- e$components[e$hypothesis == h & e$set != "extended_plus_sensitivity"]
    expect_false(any(grepl("abouraya2013", others, fixed = TRUE)))
    expect_true(grepl("abouraya2013", g("extended_plus_sensitivity", "components"), fixed = TRUE))
  }
  expect_equal(e$lr_hypothesis_over_H0[e$set == "extended" & e$hypothesis == "H3"],
               exp(e$elpd[e$set == "extended" & e$hypothesis == "H3"] - e$elpd[e$set == "extended" & e$hypothesis == "H0"]))
  expect_match(e$mcse_note[1], "APPROXIMATION")
})

# Synthetic per-trial scores for the set arithmetic.
fake_pred <- function() {
  one <- function(h, k) data.frame(trial = c("depaula2023", "depaula2023", "depaula2023", "bested2023", "bested2023", "abouraya2013"),
    role = c("extended", "extended_rho_sensitivity", "extended_rho_sensitivity", "extended", "descriptive_only",
             "sensitivity_only"), hypothesis = h,
    rho = c(0.5, 0.3, 0.7, NA, NA, 0.5), lpd = c(-1, -1.2, -0.9, -2, NA, -3) * k, lpd_mcse = c(0.01, 0.01, 0.01, 0.02, NA, 0.03),
    scored_in = c("extended; extended_plus_sensitivity", "extended_depaula_rho_0.3", "extended_depaula_rho_0.7",
                  "extended; extended_plus_sensitivity; extended_depaula_rho_0.3; extended_depaula_rho_0.7",
                  "none (descriptive only)", "extended_plus_sensitivity"), stringsAsFactors = FALSE)
  rbind(one("H0", 1), one("H1", 2))
}
fake_primary <- data.frame(hypothesis = c("H0", "H1"), elpd_primary = c(-0.7, -1.6), mcse_elpd_primary = c(0.001, 0.04),
                           primary_endpoints = "final d84 + innova d90")

test_that("extended_elpd_sets: primary + de Paula (rho 0.5) + Bested, MCSE root-sum-of-squares, LR against H0", {
  e <- extended_elpd_sets(fake_pred(), fake_primary)
  expect_true(all(c("set", "hypothesis", "elpd", "mcse", "lr_hypothesis_over_H0", "mcse_note", "lr_note") %in% names(e)))
  expect_setequal(unique(e$set), c("primary", "extended", "extended_plus_sensitivity", "extended_depaula_rho_0.3",
                                   "extended_depaula_rho_0.7"))
  for (h in c("H0", "H1")) expect_equal(sum(e$set == "extended" & e$hypothesis == h), 1)   # scenario_summary() needs one
  g <- function(set, h, col = "elpd") e[[col]][e$set == set & e$hypothesis == h]
  expect_equal(g("primary", "H1"), -1.6)                                       # read from test_elpd.csv, not recomputed
  expect_equal(g("primary", "H1", "mcse"), 0.04)
  expect_equal(g("extended", "H1"), -1.6 - 2 - 4)
  expect_equal(g("extended", "H1", "mcse"), sqrt(0.04^2 + 0.01^2 + 0.02^2))
  expect_equal(g("extended_plus_sensitivity", "H1"), -1.6 - 2 - 4 - 6)
  expect_equal(g("extended_plus_sensitivity", "H1", "mcse"), sqrt(0.04^2 + 0.01^2 + 0.02^2 + 0.03^2))
  expect_equal(g("extended_depaula_rho_0.3", "H1"), -1.6 - 2.4 - 4)
  expect_equal(g("extended_depaula_rho_0.7", "H0"), -0.7 - 0.9 - 2)
  expect_equal(g("extended", "H1", "lr_hypothesis_over_H0"), exp((-1.6 - 2 - 4) - (-0.7 - 1 - 2)))
  expect_equal(g("extended", "H0", "lr_hypothesis_over_H0"), 1)
  expect_error(extended_elpd_sets(fake_pred(), fake_primary[1, ]), "H1")
})

test_that("reading the extended trials before stage B is frozen errors (temporary manifest)", {
  r <- withr::local_tempdir(); withr::local_options(v5.root = r)
  dir.create(file.path(r, "data", "test"), recursive = TRUE)
  f <- file.path(r, "data", "test", "extended_trials.csv"); file.copy(xp("data", "test", "extended_trials.csv"), f)
  train <- file.path(r, "train.csv")
  write.csv(data.frame(x = 1, source = "Younger 2013", location = "Table 2", verified = "yes"), train, row.names = FALSE)
  m <- file.path(r, "manifest.csv")
  freeze_stage("A", train, manifest = m)                                       # an earlier stage is frozen, B is not
  expect_error(assert_frozen("B", m), "has not been frozen")
  expect_error(read_test_data(f, "B", manifest = m), "has not been frozen")
  expect_false(any(read.csv(m)$stage == "T"))                                  # nothing was read, so nothing was pinned
  freeze_stage("B", train, manifest = m)
  expect_equal(nrow(read_test_data(f, "B", manifest = m)), 14)
  expect_true(any(read.csv(m)$stage == "T" & grepl("extended_trials.csv", read.csv(m)$file)))
})

test_that("script 06b: no stub marker, the stage-B gate, test data only through read_test_data, PK only from pk_fit.rds", {
  s <- readLines(xp("scripts", "06b_test_extended.R"))
  expect_false(any(grepl(PENDING_STUB_MARKER, s, fixed = TRUE)))
  expect_true(any(grepl("assert_frozen(\"B\")", s, fixed = TRUE)))
  expect_true(any(grepl("read_test_data(\"data/test/extended_trials.csv\", \"B\")", s, fixed = TRUE)))
  hit <- grepl("data/test", s, fixed = TRUE) | grepl("data\\test", s, fixed = TRUE)
  expect_true(all(grepl("read_test_data(", s[hit], fixed = TRUE)))
  expect_false(any(grepl("read_dataset\\(\"data/test|read\\.csv\\(\"data/test", s)))
  expect_true(any(grepl("output/results/pk_fit.rds", s, fixed = TRUE)))     # ruling R12
  expect_false(any(grepl("pk_fit_linear", s, fixed = TRUE)))
  expect_true(any(grepl("with_cluster(", s, fixed = TRUE)))                 # ruling R15
})
