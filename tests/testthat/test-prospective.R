# R5 D12 (Task 13, script 16): prospective predictions for ACTRN12623000172606 (UQ) and NCT07285473 (UAB) and the deposit
# bundle (ruling R26: between-sequence differences at weeks 12 and 6, LDN-last minus LDN-first, and the change from baseline
# per sequence; the UAB ordering per dose at steady state).
repo <- normalizePath(file.path("..", ".."), winslash = "/")
uq_file <- file.path(repo, "data", "prospective", "uq_actrn12623000172606.csv")
uab_file <- file.path(repo, "data", "prospective", "uab_nct07285473.csv")

# ---- a small pharmacology (as in test-crossover.R) and fixture posteriors ----
pp_pkp <- pk_default()
pp_bp <- scale_binding(binding_params(0.47, 2.12, 21, 2, 2, kpuu_BN = 0.1), 0.3, 0.00116)
pp_design <- function() uq_design_from_csv(uq_file)
pp_profiles <- local({ v <- NULL; function() { if (is.null(v)) v <<- crossover_profiles(pp_design(), pp_pkp, pp_bp); v } })
pp_fit <- function(hyp, n = 3, log_sigma_rel = log(0.05), kA = 0.2, emax = 0.5) {
  d <- cbind(mu_p = logit(seq(0.10, 0.20, length.out = n)), log_tau = log(0.3), log_kpbo = log(0.1), log_kout = log(0.1),
             log_sigma_rel = log_sigma_rel)
  if (hyp != "H0") d <- cbind(d, logit_Emax = logit(emax))
  if (hyp == "H1") d <- cbind(d, log_kA = log(kA), log_gamma = 0)
  list(hyp = hyp, fixed = list(IC50_TLR4 = NA_real_, Kd_OGFr = 0.1), draws = d, chain = rep(1:2, length.out = n))
}
pp_om <- list(omega_p = 0.5, omega_e = 0.3, sd_res = 0.48)
pp_base <- list(mean = 6.9, sd = 1.5, bounds = c(0, 10))
pp_predict <- function(fit, n_per_seq = 2000, n_draws = 3, seed = 1717, ...)
  predict_uq(fit, fit$hyp, pp_design(), pp_pkp, pp_bp, pp_om, pp_base, pp_profiles(), n_per_seq = n_per_seq, n_draws = n_draws,
             seed = seed, ...)
est_of <- function(p, e, n = NULL) { d <- attr(p, "draws"); d[[e]][if (is.null(n)) TRUE else d$n_per_seq == n] }

# ---- the UQ design ----
test_that("UQ design windows end on days 42 and 84", {
  d <- pp_design()
  expect_equal(d$assessments$label, c("wk0", "wk6", "wk12"))
  expect_equal(d$assessments$day, c(0, 42, 84))                    # weeks 0, 6 and 12 of the trial (day 0 = first capsule)
  expect_equal(d$assessments$window_days, c(7, 7, 7))              # 7-day average pain
  expect_equal(d$ldn_first$schedule, "0:1.5;7:3;14:4.5;56:0")      # LDN 8 weeks with the 2-week ramp, then placebo 4 weeks
  expect_equal(d$ldn_last$schedule, "0:0;28:1.5;35:3;42:4.5")      # placebo 4 weeks, then LDN; no washout
  expect_equal(c(d$ldn_first$n_days, d$ldn_last$n_days), c(84, 84))  # the day-84 visit lies inside both sequences
  expect_equal(attr(d, "primary_week"), 12)
  # noise-free subjects: an assessment on day k is baseline x the mean relative pain of simulator days k - 6 .. k
  # (row d + 1 = day d), so the windows end ON days 42 and 84; the day-0 assessment is the baseline itself
  th <- list(kout = 0.1, kpbo = 0.1, Emax = 0.5, Kd_OGFr = 0.1)
  s <- simulate_crossover("H3", th, d, pp_pkp, pp_bp, 0.15, 2, 0, 0, 6, 0, 0, profiles = pp_profiles())
  for (sq in c("ldn_first", "ldn_last")) {
    rel <- simulate_arm("H3", th, parse_schedule(d[[sq]]$schedule), 84, list(), 0.15,
                        prof_by_day = pp_profiles()[[crossover_profile_key(d[[sq]]$schedule, 84)]])$rel
    at <- function(lab) s$pain[s$sequence == sq & s$kind == "assessment" & s$label == lab]
    expect_equal(at("wk0"), c(6, 6))
    expect_equal(at("wk6"), rep(6 * mean(rel[(36:42) + 1]), 2))
    expect_equal(at("wk12"), rep(6 * mean(rel[(78:84) + 1]), 2))
    if (sq == "ldn_last") expect_false(isTRUE(all.equal(at("wk6")[1], 6 * mean(rel[(35:41) + 1]))))   # one day earlier differs
  }
})

test_that("uq_design_from_csv refuses a label that contradicts its condition order, a washout, and other visit weeks", {
  x <- read_dataset(uq_file); f <- tempfile(fileext = ".csv")
  bad <- function(edit) { y <- edit(x); write.csv(y, f, row.names = FALSE); f }
  expect_error(uq_design_from_csv(bad(function(y) { y$order[y$sequence == "ldn_first"] <- 3 - y$order[y$sequence == "ldn_first"]; y })),
               "ldn_first")
  expect_error(uq_design_from_csv(bad(function(y) { y$washout_days <- 7; y })), "washout")
  expect_error(uq_design_from_csv(bad(function(y) { y$assessment_weeks <- "0;4;12"; y })), "weeks")
  expect_error(uq_design_from_csv(bad(function(y) { y$sequence[y$sequence == "ldn_last"] <- "group_2"; y })), "ldn_last")
  expect_error(uq_design_from_csv(bad(function(y) { y$days[y$condition == "placebo"] <- 21; y })), "84")
})

# ---- estimands and their sign ----
hand_sim <- function() {
  one <- function(sq, subj, wk0, wk6, wk12) data.frame(subject = subj, sequence = sq, kind = "assessment",
    label = c("wk0", "wk6", "wk12"), day = c(0, 42, 84), pain0 = wk0, pain = c(wk0, wk6, wk12), stringsAsFactors = FALSE)
  rbind(one("ldn_first", 1, 7, 4, 6), one("ldn_first", 2, 6, 5, 6),      # LDN-first: wk0 6.5, wk6 4.5, wk12 6.0
        one("ldn_last", 3, 6, 6, 4), one("ldn_last", 4, 8, 7, 5))         # LDN-last:  wk0 7.0, wk6 6.5, wk12 4.5
}

test_that("estimands are LDN-last minus LDN-first by sequence label, whatever the design-list order (sign order)", {
  e <- uq_estimands(hand_sim())
  expect_named(e, UQ_ESTIMANDS)
  expect_equal(UQ_ESTIMANDS[1], "wk12_between_seq")
  expect_equal(unname(e[c("wk12_between_seq", "wk6_between_seq")]), c(4.5 - 6.0, 6.5 - 4.5))
  expect_equal(unname(e[c("wk6_change_ldn_first", "wk6_change_ldn_last", "wk12_change_ldn_first", "wk12_change_ldn_last")]),
               c(4.5 - 6.5, 6.5 - 7.0, 6.0 - 6.5, 4.5 - 7.0))
  # ruling R28: the change differences, LDN-last change minus LDN-first change, from the same trial
  expect_equal(unname(e[c("wk12_change_between_seq", "wk6_change_between_seq")]),
               c((4.5 - 7.0) - (6.0 - 6.5), (6.5 - 7.0) - (4.5 - 6.5)))
  expect_equal(unname(UQ_ESTIMAND_ROLES[c("wk12_between_seq", "wk12_change_between_seq", "wk6_between_seq", "wk6_change_ldn_first")]),
               c("primary", "primary_if_level_difference_unreported", "secondary", "secondary"))
  rev_sim <- hand_sim()[nrow(hand_sim()):1, ]                                  # LDN-last rows first
  expect_equal(uq_estimands(rev_sim), e)
  # crossover_contrasts() subtracts in list order (first sequence minus second), so it flips with the row order
  b1 <- crossover_contrasts(hand_sim())$between; b2 <- crossover_contrasts(rev_sim)$between
  expect_equal(b1$diff[b1$label == "wk12"], -b2$diff[b2$label == "wk12"])
  expect_error(uq_estimands(hand_sim()[hand_sim()$label != "wk6", ]), "wk6")
})

test_that("week-12 between-sequence estimand is negative under an active hypothesis (H3) and ~0 under H0", {
  # R26: on LDN at week 12 (LDN-last) against 4 weeks off LDN (LDN-first); H3 has no adaptation, so the effect follows the
  # exposure and the LDN-last sequence has less pain. The placebo course is the same in both sequences (capsules from day 0).
  h3 <- est_of(pp_predict(pp_fit("H3")), "wk12_between_seq")
  h0 <- est_of(pp_predict(pp_fit("H0")), "wk12_between_seq")
  expect_true(all(h3 < -0.5))
  expect_lt(abs(mean(h0)), 0.15)
  expect_true(all(est_of(pp_predict(pp_fit("H3")), "wk6_between_seq") > 0))   # week 6: LDN-first has had more LDN
})

test_that("under H1 the week-12 sign follows the adaptation rate, as the model implies", {
  # H1's drug term is Emax x adaptation x (free receptor fraction)^gamma. With SLOW adaptation (kA 0.02/day) the adaptation
  # built on LDN persists after LDN-first stops at day 56 while occupancy falls through the partial range, so LDN-first has
  # LESS pain at week 12 than LDN-last on 4.5 mg (high occupancy, few free receptors): a positive contrast. With FAST
  # adaptation (kA 1/day) the adaptation decays within days of stopping, so the contrast is negative, as under H3.
  slow <- est_of(pp_predict(pp_fit("H1", kA = 0.02)), "wk12_between_seq")
  fast <- est_of(pp_predict(pp_fit("H1", kA = 1)), "wk12_between_seq")
  expect_true(all(slow > 0.3))
  expect_true(all(fast < 0))
})

test_that("predict_uq: predictive quantiles of the OBSERVED estimand per n, reproducible and scheduling-independent", {
  rev_map <- function(X, FUN) rev(lapply(rev(X), FUN))
  p <- pp_predict(pp_fit("H3", n = 6), n_per_seq = c(45, 30), n_draws = 6, block = 4L)
  qs <- c("pred_q05", "pred_q25", "pred_q50", "pred_q75", "pred_q95")
  expect_equal(names(p), c("hypothesis", "estimand", "n_per_seq", "pred_mean", "pred_sd", qs, "pred_skewness", "pred_excess_kurtosis"))
  expect_false(any(c("mean", "sd", "q05", "lo90", "hi90", "true_lo90", "pred_lo90") %in% names(p)))   # ruling R28 names only
  expect_equal(nrow(p), 2 * length(UQ_ESTIMANDS))
  expect_equal(p$n_per_seq, rep(c(45, 30), each = length(UQ_ESTIMANDS)))
  expect_equal(p$estimand, rep(UQ_ESTIMANDS, 2))
  expect_true(all(p$hypothesis == "H3"))
  d <- attr(p, "draws")
  expect_equal(names(d), c("hypothesis", "draw", "posterior_row", "n_per_seq", UQ_ESTIMANDS))
  expect_equal(nrow(d), 12); expect_equal(sort(unique(d$draw)), 1:6); expect_equal(sort(unique(d$posterior_row)), 1:6)
  expect_equal(d$wk12_change_between_seq, d$wk12_change_ldn_last - d$wk12_change_ldn_first)   # per draw, same trial
  x <- est_of(p, "wk6_change_ldn_last", 30); r <- p[p$estimand == "wk6_change_ldn_last" & p$n_per_seq == 30, ]
  expect_equal(c(r$pred_mean, r$pred_sd), c(mean(x), sd(x)))
  expect_equal(unname(unlist(r[, qs])), unname(quantile(x, c(0.05, 0.25, 0.5, 0.75, 0.95))))
  m2 <- mean((x - mean(x))^2)
  expect_equal(c(r$pred_skewness, r$pred_excess_kurtosis), c(mean((x - mean(x))^3) / m2^1.5, mean((x - mean(x))^4) / m2^2 - 3))
  expect_true(all(p$pred_q05 <= p$pred_q25 & p$pred_q25 <= p$pred_q50 & p$pred_q50 <= p$pred_q75 & p$pred_q75 <= p$pred_q95))
  p2 <- pp_predict(pp_fit("H3", n = 6), n_per_seq = c(45, 30), n_draws = 6, block = 2L, map = rev_map)
  expect_identical(attr(p2, "draws"), d)                                  # per-draw streams: blocks and order do not matter
  p3 <- pp_predict(pp_fit("H3", n = 6), n_per_seq = c(45, 30), n_draws = 6, seed = 1718)
  expect_false(isTRUE(all.equal(attr(p3, "draws"), d)))
  # the sampling noise of n_per_seq subjects per sequence is part of the prediction
  big <- est_of(pp_predict(pp_fit("H0", n = 8), n_per_seq = 2000, n_draws = 8), "wk12_between_seq")
  small <- est_of(pp_predict(pp_fit("H0", n = 8), n_per_seq = 30, n_draws = 8), "wk12_between_seq")
  expect_gt(sd(small), 3 * sd(big))
  expect_error(predict_uq(pp_fit("H0"), "H1", pp_design(), pp_pkp, pp_bp, pp_om, pp_base, pp_profiles()), "H0")
})

test_that("the trial-level model-structure residual moves the change from baseline, not the between-sequence difference", {
  # as in predict_trial(): ONE residual per trial-draw, shared by both sequences, on the post-baseline assessments
  a <- attr(pp_predict(pp_fit("H0", log_sigma_rel = log(0.3)), n_per_seq = 200), "draws")
  b <- attr(pp_predict(pp_fit("H0", log_sigma_rel = -Inf), n_per_seq = 200), "draws")
  d_change <- abs(a$wk12_change_ldn_first - b$wk12_change_ldn_first)
  d_between <- abs(a$wk12_between_seq - b$wk12_between_seq)
  expect_true(all(d_change > 10 * d_between))
  # the same shift (residual x mean baseline) in both sequences' change: one term per trial, not per sequence
  expect_equal(a$wk12_change_ldn_last - b$wk12_change_ldn_last, a$wk12_change_ldn_first - b$wk12_change_ldn_first, tolerance = 0.1)
})

# ---- the deposited scoring rule (ruling R28) ----
sc_preds <- function() {
  g <- expand.grid(n_per_seq = c(45, 30), estimand = UQ_ESTIMANDS, class = c("null", "H1", "H3"), scenario = c("ref", "coref"),
                   stringsAsFactors = FALSE)
  g$pred_mean <- c(null = 0, H1 = 0.5, H3 = -0.5)[g$class] + ifelse(g$scenario == "coref", 0.1, 0)
  g$pred_sd <- ifelse(g$n_per_seq == 45, 0.4, 0.5)
  g
}
rep_df <- function(...) data.frame(..., stringsAsFactors = FALSE)

test_that("uq_score: primary precedence, normal lpd at the nearest n per estimand, primary-only LRs (ruling R28)", {
  pr <- sc_preds()
  r <- uq_score(pr, rep_df(estimand = c("wk12_between_seq", "wk12_change_between_seq", "wk6_between_seq"), value = c(-0.6, 0.3, 0.2),
                           n_analyzed_per_seq = c(44, 44, 33), adjusted = FALSE))
  expect_equal(r$primary_estimand, "wk12_between_seq")
  s <- r$scores
  x <- s[s$scenario == "ref" & s$class == "H3" & s$estimand == "wk12_between_seq", ]
  expect_equal(x$lpd, dnorm(-0.6, -0.5, 0.4, log = TRUE)); expect_equal(x$n_per_seq, 45)      # a normal density, no kernel
  expect_equal(unique(s$n_per_seq[s$estimand == "wk6_between_seq"]), 30)                        # n matched per estimand
  expect_true(all(is.na(s$lpd[s$estimand == "wk12_change_between_seq"])))                       # fallback only as the primary
  expect_match(unique(s$status[s$estimand == "wk12_change_between_seq"]), "level difference is the primary")
  expect_equal(unique(s$status[s$estimand == "wk6_between_seq"]), "scored: secondary")
  lr <- r$primary_lr
  expect_equal(lr$contrast, rep(c("null:H1", "null:H3", "H1:H3"), 2)); expect_equal(unique(lr$estimand), "wk12_between_seq")
  l <- function(cls, sc) dnorm(-0.6, c(null = 0, H1 = 0.5, H3 = -0.5)[[cls]] + (sc == "coref") * 0.1, 0.4, log = TRUE)
  expect_equal(lr$lr[lr$scenario == "ref" & lr$contrast == "null:H3"], exp(l("null", "ref") - l("H3", "ref")))
  expect_equal(lr$lr[lr$scenario == "coref" & lr$contrast == "H1:H3"], exp(l("H1", "coref") - l("H3", "coref")))
  r2 <- uq_score(pr, rep_df(estimand = c("wk12_between_seq", "wk6_between_seq"), value = c(-0.6, 5), n_analyzed_per_seq = c(44, 33),
                            adjusted = FALSE))
  expect_equal(r2$primary_lr, lr)                                                               # secondaries never move it
  # the level difference only covariate-adjusted: the unadjusted change difference is the primary
  r3 <- uq_score(pr, rep_df(estimand = c("wk12_between_seq", "wk12_change_between_seq"), value = c(-0.6, 0.3), n_analyzed_per_seq = 44,
                            adjusted = c(TRUE, FALSE)))
  expect_equal(r3$primary_estimand, "wk12_change_between_seq"); expect_equal(unique(r3$primary_lr$estimand), "wk12_change_between_seq")
  expect_equal(unique(r3$scores$status[r3$scores$adjusted]), "unscored: covariate-adjusted")
  expect_true(all(is.na(r3$scores$lpd[r3$scores$adjusted])))
  # no unadjusted primary: no primary LR; secondaries are still scored one by one
  r4 <- uq_score(pr, rep_df(estimand = c("wk12_between_seq", "wk6_between_seq"), value = c(-0.6, 0.2), n_analyzed_per_seq = 40,
                            adjusted = c(TRUE, FALSE)))
  expect_true(is.na(r4$primary_estimand)); expect_equal(nrow(r4$primary_lr), 0)
  expect_true(all(is.finite(r4$scores$lpd[r4$scores$estimand == "wk6_between_seq"])))
  n_of <- function(n) unique(uq_score(pr, rep_df(estimand = "wk12_between_seq", value = 0, n_analyzed_per_seq = n, adjusted = FALSE))$scores$n_per_seq)
  expect_equal(vapply(c(20, 37, 37.5, 38, 90), n_of, 0), c(30, 30, 45, 45, 45))                 # nearest; a tie goes to 45
  expect_error(uq_score(pr, rep_df(estimand = "within_subject", value = 0, n_analyzed_per_seq = 45, adjusted = FALSE)), "within_subject")
})

# ---- the UQ baseline (Task 9's design baseline) ----
pp_tp <- function() {
  one <- function(h) data.frame(hypothesis = h, trial = c("final", "innova"), endpoint = "diff_nrs", day = c(84, 90),
                                observed = c(-0.34, 0.31), obs_se = c(0.31, 0.42), role = "primary", lpd = -0.5,
                                stringsAsFactors = FALSE)
  do.call(rbind, lapply(c("H0", "H1", "H2", "H3"), one))
}
test_that("uq_baseline: the pooled FINAL/INNOVA baseline mean and SD by hand; bounds from a curated UQ row, else the default", {
  hd <- heldout_primary_design(pp_tp(), read_dataset(file.path(repo, "data", "test", "trials_test.csv")))
  b <- uq_baseline(hd, read_baseline_bounds(file.path(repo, "data", "params", "baseline_bounds.csv")))
  expect_equal(b$mean, (49 * 6.3 + 50 * 6.2 + 47 * 7.66 + 49 * 7.47) / 195)     # design_baseline(): n-weighted
  expect_equal(b$sd, sqrt((48 * 1.30^2 + 49 * 1.60^2 + 46 * 1.55^2 + 48 * 1.66^2) / (48 + 49 + 46 + 48)))   # pooled SD
  expect_equal(b$bounds, DEFAULT_BASE_BOUNDS)                                   # no UQ row is curated
  expect_match(b$bounds_source, "no row")
  bt <- data.frame(trial = "uq_fibromyalgia_crossover", lower_nrs = 4, upper_nrs = 10)
  expect_equal(uq_baseline(hd, bt)$bounds, c(4, 10))
  hd$rows$final$baseline_sd <- NA
  expect_error(uq_baseline(hd, NULL), "baseline_sd")
})

# ---- UAB: the ordering per dose at steady state ----
# Steady-state profiles whose occupancy and concentration rise with dose. At steady state the H1 drug-only effect is
# Emax x RO x mean((1 - RO)^gamma): with gamma 1 it falls from 1.5 mg (0.75 x 0.25) to 6 mg (0.97 x 0.03); with gamma 0.2 it
# peaks at 3 mg. Under H3 it is Emax x Cu / (Kd + Cu), rising with dose.
uab_cache <- list("1.5" = data.frame(hour = 0:24, Cu_NTX = 0.3, Cu_BN = 0, RO = 0.75),
                  "3" = data.frame(hour = 0:24, Cu_NTX = 0.6, Cu_BN = 0, RO = 0.85),
                  "4.5" = data.frame(hour = 0:24, Cu_NTX = 0.9, Cu_BN = 0, RO = 0.95),
                  "6" = data.frame(hour = 0:24, Cu_NTX = 1.2, Cu_BN = 0, RO = 0.97))
uab_fit <- function(hyp, log_gamma = 0, n = 4) {
  f <- pp_fit(hyp, n = n); f$draws[, "log_kout"] <- log(0.3)
  if (hyp == "H1") { f$draws[, "log_kA"] <- log(0.5); f$draws[, "log_gamma"] <- log_gamma }
  f$fixed$Kd_OGFr <- 0.3; f
}

test_that("uab_ordering: H1 non-increasing with its peak at 1.5 mg, H3 increasing, the null flat", {
  h1 <- uab_ordering(uab_fit("H1"), "H1", uab_cache, day = 84, n_draws = 4)
  cols <- c("p_nonincreasing", "p_increasing", "p_peak_at_1.5", "p_flat", "p_other")
  expect_equal(names(h1), c("hypothesis", cols, "n_draws"))
  expect_equal(unlist(h1[, cols]), c(p_nonincreasing = 1, p_increasing = 0, p_peak_at_1.5 = 1, p_flat = 0, p_other = 0))
  e <- attr(h1, "effects"); expect_equal(dim(e), c(4, 4))
  expect_equal(e[1, ], 0.5 * c(0.75, 0.85, 0.95, 0.97) * c(0.25, 0.15, 0.05, 0.03), tolerance = 1e-6)   # at equilibrium by day 84
  h3 <- uab_ordering(uab_fit("H3"), "H3", uab_cache, day = 84, n_draws = 4)
  expect_equal(unlist(h3[, cols]), c(p_nonincreasing = 0, p_increasing = 1, p_peak_at_1.5 = 0, p_flat = 0, p_other = 0))
  h0 <- uab_ordering(uab_fit("H0"), "H0", uab_cache, day = 84, n_draws = 4)
  expect_equal(unlist(h0[, cols]), c(p_nonincreasing = 1, p_increasing = 0, p_peak_at_1.5 = 0, p_flat = 1, p_other = 0))   # flat is non-increasing
  mix <- uab_fit("H1", n = 4); mix$draws[, "log_gamma"] <- log(c(1, 0.2, 1, 0.2))           # half the draws peak at 3 mg
  m <- uab_ordering(mix, "H1", uab_cache, day = 84, n_draws = 4, map = function(X, FUN) rev(lapply(rev(X), FUN)), block = 1L)
  expect_equal(c(m$p_nonincreasing, m$p_peak_at_1.5, m$p_increasing, m$p_other), c(0.5, 0.5, 0, 0.5))   # the 3 mg peaks are "other"
  expect_equal(m$p_other, 1 - m$p_nonincreasing - m$p_increasing)
  expect_equal(attr(m, "effects")[2, 2] > attr(m, "effects")[2, 1], TRUE)
  expect_error(uab_ordering(uab_fit("H1"), "H1", uab_cache[c("1.5", "3")], day = 84), "4.5 mg")
  expect_error(uab_ordering(uab_fit("H1"), "H3", uab_cache, day = 84), "H1")
})

test_that("uab_doses_from_csv: the registered doses, refused once a dose order or duration is registered", {
  u <- uab_doses_from_csv(uab_file)
  expect_equal(u$doses, c(1.5, 3, 4.5, 6)); expect_equal(u$registry_id, "NCT07285473")
  x <- read_dataset(uab_file); x$dose_order <- 1:4; f <- tempfile(fileext = ".csv"); write.csv(x, f, row.names = FALSE)
  expect_error(uab_doses_from_csv(f), "dose order")
})

# ---- inputs: the two reference scenarios ----
pp_root <- function() {
  root <- normalizePath(tempfile("pros_"), winslash = "/", mustWork = FALSE); res <- file.path(root, "output", "results")
  co <- file.path(res, "scenario_linear_k0.1"); inp <- file.path(res, "scenarios", "linear_k0.1")
  for (d in c(res, co, inp)) dir.create(d, recursive = TRUE)
  write.csv(data.frame(id = c("fpdose_k0.1", "linear_k0.1"), pk_structure = c("fp_dose", "linear"), kpuu_BN = 0.1,
                       is_reference = c(TRUE, FALSE), is_coreference = c(FALSE, TRUE), smoke_run = FALSE),
            file.path(res, "scenario_grid.csv"), row.names = FALSE)
  writeLines("J", file.path(res, "binding_stage.txt")); writeLines("J", file.path(inp, "binding_stage.txt"))
  for (d in c(res, co)) {
    for (f in c("test_predictions.csv", "test_elpd.csv", "omegas.csv")) writeLines("x", file.path(d, f))
    for (h in c("H0", "H1", "H3")) saveRDS(list(where = d), file.path(d, sprintf("posterior_%s.rds", h)))
  }
  saveRDS("ref cache", file.path(res, "exposure_cache_J.rds")); saveRDS("coref cache", file.path(inp, "exposure_cache_J.rds"))
  writeLines("x", file.path(inp, "pet_metrics.csv"))
  saveRDS(list(kpuu_BN = 0.1, who = "reference"), file.path(res, "binding_params_J.rds"))
  saveRDS(list(kpuu_BN = 0.1, scenario = "linear_k0.1", pk_structure = "linear", pk_fit_file = "pk_fit_linear.rds", who = "co-reference"),
          file.path(inp, "binding_params_J.rds"))
  saveRDS(list(par = modifyList(pk_default(), list(fp = 0.95, fp0 = 0.99, fp_D50 = 30))), file.path(res, "pk_fit.rds"))
  saveRDS(list(par = pk_default()), file.path(res, "pk_fit_linear.rds"))
  root
}

test_that("prospective_scenario_inputs: the reference from the primary pass, the co-reference from its pass and 03b's folder", {
  root <- pp_root(); res <- file.path(root, "output", "results")
  s <- prospective_scenario_inputs(root)
  expect_equal(vapply(s, `[[`, "", "id"), c("fpdose_k0.1", "linear_k0.1"))
  expect_equal(vapply(s, `[[`, "", "role"), c("reference", "co-reference"))
  expect_equal(c(s[[1]]$bp$who, s[[2]]$bp$who), c("reference", "co-reference"))
  expect_equal(readRDS(s[[2]]$cache_file), "coref cache")
  expect_equal(s[[1]]$pkp$fp0, 0.99); expect_null(s[[2]]$pkp$fp0)               # each scenario its own PK structure
  expect_equal(basename(c(s[[1]]$pk_file, s[[2]]$pk_file)), c("pk_fit.rds", "pk_fit_linear.rds"))
  expect_equal(normalizePath(s[[2]]$omegas_file, winslash = "/"),
               normalizePath(file.path(res, "scenario_linear_k0.1", "omegas.csv"), winslash = "/"))
  expect_true(all(file.exists(unlist(lapply(s, `[[`, "files")))))               # every file the script reads, for inputs_sha256.csv
  unlink(file.path(res, "scenario_linear_k0.1", "omegas.csv"))
  expect_error(prospective_scenario_inputs(root), "scenario_linear_k0.1/omegas.csv")
  root <- pp_root(); res <- file.path(root, "output", "results")
  bp <- readRDS(file.path(res, "scenarios", "linear_k0.1", "binding_params_J.rds")); bp$kpuu_BN <- 1
  saveRDS(bp, file.path(res, "scenarios", "linear_k0.1", "binding_params_J.rds"))
  expect_error(prospective_scenario_inputs(root), "kpuu_BN")                     # 03b's folder must agree with the grid
  root <- pp_root(); res <- file.path(root, "output", "results")
  saveRDS(list(kpuu_BN = 1), file.path(res, "binding_params_J.rds"))
  expect_error(prospective_scenario_inputs(root), "reference")                   # the primary pass ran at another kpuu_BN
  root <- pp_root(); res <- file.path(root, "output", "results")
  file.copy(file.path(res, "pk_fit.rds"), file.path(res, "pk_fit_linear.rds"), overwrite = TRUE)
  expect_error(prospective_scenario_inputs(root), "dose model")
  root <- pp_root(); unlink(file.path(root, "output", "results", "scenarios", "linear_k0.1", "exposure_cache_J.rds"))
  expect_error(prospective_scenario_inputs(root), "scenarios/linear_k0.1/exposure_cache_J.rds")   # never another scenario's cache
})

test_that("prospective_cache_check: the PK and binding reproduce the exposure cache exactly, other binding does not", {
  cache <- exposure_cache(c(0, 4.5), pp_pkp, pp_bp, max_doses = EXPOSURE_MAX_DOSES)
  expect_equal(prospective_cache_check(cache, pp_pkp, pp_bp), 0)
  other <- scale_binding(binding_params(0.47, 2.12, 21, 2, 2, kpuu_BN = 0.1), 3, 0.00116)    # a 10-fold Kd scale
  expect_gt(prospective_cache_check(cache, pp_pkp, other), 0.01)
  expect_gt(prospective_cache_check(cache, utils::modifyList(pp_pkp, list(CL = 2 * pp_pkp$CL)), pp_bp), 0.01)   # other PK
  expect_error(prospective_cache_check(cache["0"], pp_pkp, pp_bp), "4.5 mg")
})

# ---- the deposit bundle ----
# A model root with two inputs, one test file and a freeze manifest that pins the test file under stage T (with a hash that
# is deliberately NOT the file's own, to show that the bundle takes the pin and does not re-read the file).
pp_bundle_root <- function(pin = TRUE) {
  root <- normalizePath(tempfile("root_"), winslash = "/", mustWork = FALSE); dir.create(root)
  writeLines("a", file.path(root, "in_a.csv")); saveRDS(1:3, file.path(root, "in_b.rds")); writeLines("t", file.path(root, "test_x.csv"))
  write.csv(data.frame(stage = c("B", if (pin) "T"), file = c("in_a.csv", if (pin) "test_x.csv"), sha256 = c("x", if (pin) "pinnedhash"),
                       frozen_at = "2026-11-11T00:00:00"), file.path(root, "manifest.csv"), row.names = FALSE)
  root
}
pp_bundle <- function(dir, git = list(commit = strrep("ab12", 10), dirty = FALSE), root = pp_bundle_root()) {
  preds <- data.frame(scenario = "s", class = "null", estimand = "wk12_between_seq", n_per_seq = 45, pred_mean = 0, pred_sd = 1,
                      pred_q05 = -1.6, pred_q25 = -0.7, pred_q50 = 0, pred_q75 = 0.7, pred_q95 = 1.6)
  ord <- data.frame(scenario = "s", class = "H1", p_nonincreasing = 0.9, p_increasing = 0, p_peak_at_1.5 = 0.8, p_flat = 0, p_other = 0.1)
  draws <- data.frame(scenario = "s", scenario_role = "reference", class = "null", n_per_seq = 45, draw = 1:3,
                      wk12_between_seq = c(-0.1, 0, 0.1))
  withr::with_options(list(v5.root = root), write_prospective_bundle(dir, preds, ord, prospective_scoring_rule_md(c(45, 30)),
    c(design = file.path(root, "in_a.csv"), posterior = file.path(root, "in_b.rds")), draws = draws,
    design_md = c("## Designs and assumptions", "UQ and UAB."), root = root, git = git,
    test_inputs = c(trials_test = file.path(root, "test_x.csv")), manifest = file.path(root, "manifest.csv")))
  list(root = root, readme = readLines(file.path(dir, "README.md")))
}

test_that("bundle README contains the commit hash and the scoring rule", {
  dir <- file.path(tempfile("bundle_"), "output", "prospective"); b <- pp_bundle(dir)
  txt <- paste(b$readme, collapse = "\n")
  expect_match(txt, strrep("ab12", 10), fixed = TRUE)
  expect_match(txt, "## Scoring rule", fixed = TRUE)
  # ruling R28: the normal density on pred_mean and pred_sd, the primary and its fallback, adjusted and unreported estimands
  expect_match(txt, "dnorm(y, pred_mean, pred_sd, log = TRUE)", fixed = TRUE)
  expect_match(txt, "-log(pred_sd) - log(2 pi) / 2 - (y - pred_mean)^2 / (2 pred_sd^2)", fixed = TRUE)
  expect_false(grepl("bw.nrd0", txt, fixed = TRUE))                              # no kernel density
  expect_match(txt, "exp(lpd_a - lpd_b)", fixed = TRUE)
  expect_match(txt, "**Primary estimand.** `wk12_between_seq`", fixed = TRUE)
  expect_match(txt, "only the unadjusted difference in CHANGE from baseline at week 12, score `wk12_change_between_seq`", fixed = TRUE)
  expect_match(txt, "Covariate-adjusted estimates", fixed = TRUE)
  expect_match(txt, "Precedence: the unadjusted level difference; else the unadjusted change difference; else the primary is unscored", fixed = TRUE)
  expect_match(txt, "from the PRIMARY estimand alone", fixed = TRUE)
  expect_match(txt, "An unreported estimand is unscored", fixed = TRUE)
  expect_match(txt, "FOR THAT ESTIMAND", fixed = TRUE)
  expect_match(txt, "never combined", fixed = TRUE)
  expect_match(txt, "UAB ordering is deposited as descriptive and is formally unscored", fixed = TRUE)
  expect_match(txt, "The authors have no access to unblinded data", fixed = TRUE)
  expect_match(txt, "## Designs and assumptions", fixed = TRUE)
  expect_false(grepl("uncommitted|could not be determined", txt))
  expect_setequal(list.files(dir), names(PROSPECTIVE_FILES))                    # exactly the files the README lists
  for (f in names(PROSPECTIVE_FILES)) expect_match(txt, sprintf("- `%s`:", f), fixed = TRUE)
  sha <- read.csv(file.path(dir, "inputs_sha256.csv"), stringsAsFactors = FALSE)
  expect_equal(names(sha), c("file", "role", "sha256", "bytes", "hash_source"))
  expect_equal(sha$file, c("in_a.csv", "in_b.rds", "test_x.csv"))              # relative to the model root
  expect_equal(sha$role, c("design", "posterior", "trials_test"))
  expect_equal(sha$sha256[1:2], unname(vapply(file.path(b$root, c("in_a.csv", "in_b.rds")), sha_file, "")))
  expect_equal(sha$sha256[3], "pinnedhash")                                     # the stage-T pin, not a re-read of the file
  expect_match(sha$hash_source[3], "stage-T pin")
  expect_match(paste(readLines(file.path(dir, "sessionInfo.txt")), collapse = "\n"), "R version")
  expect_equal(read.csv(file.path(dir, "uq_predictions.csv"))$pred_q95, 1.6)
  expect_equal(read.csv(file.path(dir, "uq_predictive_draws.csv"))$scenario_role[1], "reference")
  british <- "favour|labell|normalis|colour|behaviour|centre|modell|randomis|sensitis|analys(e|ing) |licence|programme"
  expect_false(grepl(british, txt, ignore.case = TRUE))
  dir2 <- file.path(tempfile("bundle_"), "p"); b2 <- pp_bundle(dir2, git = list(commit = "unknown", dirty = NA))
  expect_match(paste(b2$readme, collapse = "\n"), "Code commit: unknown", fixed = TRUE)
  dir3 <- file.path(tempfile("bundle_"), "p"); b3 <- pp_bundle(dir3, git = list(commit = strrep("cd34", 10), dirty = TRUE))
  expect_match(paste(b3$readme, collapse = "\n"), "uncommitted", fixed = TRUE)
  dir4 <- file.path(tempfile("bundle_"), "p"); b4 <- pp_bundle(dir4, git = list(commit = strrep("ef56", 10), dirty = NA))
  expect_match(paste(b4$readme, collapse = "\n"), "could not be determined", fixed = TRUE)
  expect_error(write_prospective_bundle(dir3, data.frame(), data.frame(), "", c(x = file.path(tempdir(), "no_such_file.csv")),
                                        draws = data.frame(), root = tempdir(), git = list(commit = "unknown", dirty = NA)),
               "no_such_file.csv")
  expect_error(pp_bundle(file.path(tempfile("bundle_"), "p"), root = pp_bundle_root(pin = FALSE)), "stage-T pin")   # no pin: stop
})

test_that("write_prospective_bundle writes only into an empty directory or over its own previous bundle", {
  dir <- file.path(tempfile("bundle_"), "p"); pp_bundle(dir)
  b <- pp_bundle(dir, git = list(commit = strrep("9a", 20), dirty = FALSE))      # over its own previous bundle: replaced
  expect_match(paste(b$readme, collapse = "\n"), strrep("9a", 20), fixed = TRUE)
  expect_setequal(list.files(dir), names(PROSPECTIVE_FILES))
  writeLines("mine", file.path(dir, "notes.txt"))                                 # anything else: refused, nothing removed
  expect_error(pp_bundle(dir), "notes.txt")
  expect_true(all(file.exists(file.path(dir, c(names(PROSPECTIVE_FILES), "notes.txt")))))
  unlink(file.path(dir, "notes.txt")); dir.create(file.path(dir, "old"))
  expect_error(pp_bundle(dir), "holds old,", fixed = TRUE)
  unlink(file.path(dir, "old"), recursive = TRUE)
  expect_error(pp_bundle(dir, root = pp_bundle_root(pin = FALSE)), "stage-T pin")   # inputs are checked before anything is removed
  expect_setequal(list.files(dir), names(PROSPECTIVE_FILES))
  expect_match(paste(readLines(file.path(dir, "README.md")), collapse = "\n"), strrep("9a", 20), fixed = TRUE)
})

test_that("prospective_git_state: the repository HEAD, or 'unknown' with a warning when git or git status fails", {
  g <- prospective_git_state(repo)
  head <- system2(Sys.which("git"), c("-C", shQuote(repo), "rev-parse", "HEAD"), stdout = TRUE)
  expect_equal(g$commit, head)
  expect_true(is.logical(g$dirty) && length(g$dirty) == 1 && !is.na(g$dirty))
  nogit <- normalizePath(tempfile("nogit_"), winslash = "/", mustWork = FALSE); dir.create(nogit)
  expect_warning(u <- prospective_git_state(nogit), "unknown")
  expect_equal(u$commit, "unknown"); expect_true(is.na(u$dirty))
  hash <- strrep("a1", 20)
  failing_status <- function(args) if (args[1] == "rev-parse") hash else structure(character(0), status = 128L)
  expect_warning(s <- prospective_git_state("x", run = failing_status), "git status failed")
  expect_equal(s$commit, hash); expect_true(is.na(s$dirty))                       # unknown, not clean
  expect_false(prospective_git_state("x", run = function(args) if (args[1] == "rev-parse") hash else character(0))$dirty)
  expect_true(prospective_git_state("x", run = function(args) if (args[1] == "rev-parse") hash else " M R/x.R")$dirty)
})

test_that("script 16: no stub marker, the stage-B gate, test data only through read_test_data, scenarios from the grid", {
  s <- readLines(file.path(repo, "scripts", "16_prospective_predictions.R"))
  expect_false(any(grepl(PENDING_STUB_MARKER, s, fixed = TRUE)))
  expect_true(any(grepl("assert_frozen(\"B\")", s, fixed = TRUE)))
  # the test file is named once (TT_FILE, also hashed into inputs_sha256.csv) and read only through read_test_data()
  hit <- grepl("data/test", s, fixed = TRUE) | grepl("data\\test", s, fixed = TRUE)
  expect_equal(sum(hit), 1)
  expect_match(s[hit], "^TT_FILE <- \"data/test/trials_test.csv\"")
  expect_true(any(grepl("read_test_data(TT_FILE, \"B\")", s, fixed = TRUE)))
  expect_false(any(grepl("(read\\.csv|read_dataset|readRDS|readLines)\\(TT_FILE", s)))
  expect_true(any(grepl("prospective_scenario_inputs(", s, fixed = TRUE)))      # reads scenario_grid.csv; refuses a smoke grid
  expect_false(any(grepl("fpdose_k|linear_k", s)))                              # scenario ids are never hard-coded
  expect_true(any(grepl("with_cluster(", s, fixed = TRUE)))
  expect_true(any(grepl("crossover_profiles(", s, fixed = TRUE)))               # ruling R15: profiles once per scenario
  for (f in c("uq_design_from_csv(", "uab_doses_from_csv(", "uq_baseline(", "predict_uq(", "uab_ordering(",
              "primary_lpd_check(", "prospective_cache_check(", "write_prospective_bundle(", "output/prospective",
              "test_inputs = c(trials_test = TT_FILE)", "UQ_ESTIMAND_ROLES", "scenario_role = r$s$role"))
    expect_true(any(grepl(f, s, fixed = TRUE)), info = f)
})
