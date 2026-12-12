# R5 D8: extended held-out scoring (script 06b), a SUPPLEMENTARY test; the primary held-out test of script 06 (FINAL and
# INNOVA) is unchanged. The trials come from data/test/extended_trials.csv, read only through read_test_data() once stage
# B is frozen:
#   de Paula 2023   parallel; the two arms of each drug level are pooled across the tDCS factor; the difference in mean
#                   change from day 1 to day 21 (role `extended`);
#   Bested 2023     crossover, simulated with the crossover simulator (D9); the scored estimand is the MEAN within-subject
#                   difference in change from each period's baseline (rulings R4, R5, R16a); the median row is descriptive;
#   Abou-Raya 2013  parallel, abstract only; the difference in mean change at day 168 (role `sensitivity_only`; ruling R19).
# Every contrast is LDN minus placebo on the 0-10 scale, so a negative value favors LDN.

EXT_TRIALS <- c(depaula = "depaula2023", bested = "bested2023", abouraya = "abouraya2013")
EXT_SCALE_DIVISOR <- c("0-10" = 1, "0-30" = 3, "0-100" = 10)
EXT_SET_EXTENDED <- "extended"
EXT_SET_PLUS <- "extended_plus_sensitivity"
ext_rho_set <- function(rho) sprintf("extended_depaula_rho_%g", rho)

# A value on the 0-10 scale: SPIR 0-30 / 3 (ruling R5: the mean of its three 0-10 ratings, treated as a 0-10 NRS) and
# VAS 0-100 / 10.
ext_to_nrs <- function(x, scale) {
  bad <- setdiff(unique(scale), names(EXT_SCALE_DIVISOR))
  if (length(bad) || anyNA(scale))
    stop("ext_to_nrs: unknown scale ", paste(c(bad, if (anyNA(scale)) "NA"), collapse = ", "), " (expected ",
         paste(names(EXT_SCALE_DIVISOR), collapse = ", "), ")")
  x / unname(EXT_SCALE_DIVISOR[scale])
}

is_placebo_schedule <- function(schedule) vapply(schedule, function(s) all(parse_schedule(s)$dose_mg == 0), TRUE, USE.NAMES = FALSE)

# The extended file split into the rows each estimand uses, with the roles checked (Bested is scored once: ruling R4).
ext_trial_rows <- function(ext) {
  miss <- setdiff(EXT_TRIALS, ext$trial)
  if (length(miss)) stop("extended_trials.csv lacks trial(s) ", paste(miss, collapse = ", "))
  extra <- setdiff(ext$trial, EXT_TRIALS)
  if (length(extra)) stop("extended_trials.csv has trial(s) without an estimand in R/heldout_extended.R: ", paste(extra, collapse = ", "))
  b <- ext[ext$trial == EXT_TRIALS[["bested"]], , drop = FALSE]
  bm <- b[b$role == "extended", , drop = FALSE]; bmd <- b[b$role == "descriptive_only", , drop = FALSE]
  if (nrow(bm) != 1 || !startsWith(bm$estimand, "mean ")) stop("Bested 2023 needs exactly one scored mean row (role extended; ruling R4)")
  if (nrow(bmd) != 1 || !startsWith(bmd$estimand, "median ")) stop("Bested 2023 needs exactly one descriptive median row (ruling R4)")
  dp <- ext[ext$trial == EXT_TRIALS[["depaula"]], , drop = FALSE]
  ab <- ext[ext$trial == EXT_TRIALS[["abouraya"]], , drop = FALSE]
  if (any(dp$role != "extended")) stop("every de Paula 2023 row must have role extended")
  if (any(ab$role != "sensitivity_only")) stop("every Abou-Raya 2013 row must have role sensitivity_only")
  list(depaula = dp, bested_mean = bm, bested_median = bmd, abouraya = ab)
}

# ---- parallel trials: difference in mean change (de Paula 2023; Abou-Raya 2013, ruling R19) ----
# LDN minus placebo in mean change between the trial's two days (the earlier is the baseline), on 0-10. Per arm,
#   change = mean(end) - mean(base),   SE = sqrt(se_base^2 + se_end^2 - 2 rho se_base se_end),
# where a time point's SE is the reported one or, when only an SD is reported, SD / sqrt(n) (Abou-Raya; assumes no
# dropout). The arms of one drug level (placebo = a schedule that never doses) are pooled with n weights,
#   change = sum(n_i change_i) / sum(n_i),   SE = sqrt(sum(n_i^2 SE_i^2)) / sum(n_i),
# and the level's baseline, which predict_trial() needs, is the n-weighted mean of its arms' baseline means. The LDN arms
# must share one schedule, because they are predicted as one arm.
change_difference_observation <- function(rows, rho) {
  days <- sort(unique(rows$day))
  if (length(days) != 2) stop("change_difference_observation: need exactly two days (baseline and endpoint), found day(s) ",
                              paste(days, collapse = ", "))
  point_se <- function(r) if (is.finite(r$se)) ext_to_nrs(r$se, r$scale) else ext_to_nrs(r$sd, r$scale) / sqrt(r$n)
  arms <- do.call(rbind, lapply(unique(rows$arm), function(a) {
    b <- rows[rows$arm == a & rows$day == days[1], , drop = FALSE]; e <- rows[rows$arm == a & rows$day == days[2], , drop = FALSE]
    if (nrow(b) != 1 || nrow(e) != 1)
      stop("change_difference_observation: arm '", a, "' needs one row on day ", days[1], " and one on day ", days[2])
    if (b$n != e$n || b$schedule != e$schedule || b$scale != e$scale)
      stop("change_difference_observation: arm '", a, "' has different n, schedule or scale on its two days")
    s1 <- point_se(b); s2 <- point_se(e)
    if (!is.finite(s1) || !is.finite(s2)) stop("change_difference_observation: arm '", a, "' has no SE or SD on a day")
    data.frame(arm = a, schedule = b$schedule, placebo = is_placebo_schedule(b$schedule), n = b$n,
               baseline = ext_to_nrs(b$mean, b$scale), change = ext_to_nrs(e$mean - b$mean, b$scale),
               se = sqrt(s1^2 + s2^2 - 2 * rho * s1 * s2), stringsAsFactors = FALSE)
  }))
  ldn <- arms[!arms$placebo, , drop = FALSE]; pbo <- arms[arms$placebo, , drop = FALSE]
  if (!nrow(ldn) || !nrow(pbo)) stop("change_difference_observation: need at least one LDN and one placebo arm")
  if (length(unique(ldn$schedule)) != 1) stop("change_difference_observation: the LDN arms do not share one schedule")
  pool <- function(level, x) data.frame(level = level, schedule = x$schedule[1], n = sum(x$n),
    baseline_nrs = sum(x$n * x$baseline) / sum(x$n), change = sum(x$n * x$change) / sum(x$n),
    se = sqrt(sum(x$n^2 * x$se^2)) / sum(x$n), stringsAsFactors = FALSE)
  lv <- rbind(pool("ldn", ldn), pool("placebo", pbo))
  list(mean = lv$change[1] - lv$change[2], se = sqrt(lv$se[1]^2 + lv$se[2]^2), base_day = days[1], end_day = days[2],
       levels = lv, arms = arms)
}

# D8: de Paula 2023, day-1 (pre-dose) baseline to day 21 (before any tDCS), the arms pooled across the tDCS factor.
depaula_observation <- function(rows, rho) {
  if (!setequal(unique(rows$day), c(1, 21)))
    stop("depaula_observation: de Paula rows must be on day 1 (baseline) and day 21, found day(s) ",
         paste(sort(unique(rows$day)), collapse = ", "))
  change_difference_observation(rows, rho)
}

# Per-draw predicted difference in change, LDN minus placebo, for a parallel trial: predict_trial() with one row per drug
# level (its schedule and pooled baseline) at the endpoint day, so the two levels share the new-trial placebo ceiling and
# the model-structure residual of each draw.
predict_change_difference <- function(fit, obs, cache, n_draws, seed) {
  rows <- data.frame(schedule = obs$levels$schedule, day = obs$end_day, baseline_nrs = obs$levels$baseline_nrs,
                     stringsAsFactors = FALSE)
  p <- predict_trial(fit, rows, cache, n_draws = n_draws, seed = seed)
  pm <- split(p$pred, p$row)                     # level 1 = LDN, level 2 = placebo (change_difference_observation())
  pm[["1"]] - pm[["2"]]
}

# ---- Bested 2023: the crossover estimand (rulings R4, R5, R16a) ----
# A Table 6 row on 0-10 (SPIR / 3). The mean row's SE is SD / sqrt(n) / 3 (no SE is reported; the paired 95% CI agrees
# with it); the median row has no SE, so it is descriptive only.
bested_observation <- function(row) {
  stopifnot(nrow(row) == 1)
  se <- if (is.finite(row$se)) ext_to_nrs(row$se, row$scale) else
    if (is.finite(row$sd)) ext_to_nrs(row$sd, row$scale) / sqrt(row$n) else NA_real_
  list(obs = ext_to_nrs(row$mean, row$scale), se = se)
}

# Ruling R16a: the simulated population's baseline. Mean: the curated baseline_mean (Table 7 BA1, the simple mean of the
# two sequences' period-1 baselines) on 0-10. SD: the curated baseline_sd if any, else the model's assumed baseline SD
# (Table 7 gives no patient-level SD). Bounds: those passed in (a curated Bested row of baseline_bounds.csv), else
# DEFAULT_BASE_BOUNDS.
bested_baseline <- function(row, bounds = NULL) {
  stopifnot(nrow(row) == 1)
  if (!is.finite(row$baseline_mean)) stop("bested_baseline: the Bested row has no baseline_mean (ruling R16a: Table 7 BA1)")
  has_sd <- is.finite(row$baseline_sd)
  list(mean = ext_to_nrs(row$baseline_mean, row$scale),
       sd = if (has_sd) ext_to_nrs(row$baseline_sd, row$scale) else ASSUMED_BASELINE_SD,
       bounds = if (is.null(bounds)) DEFAULT_BASE_BOUNDS else bounds,
       sd_source = if (has_sd) "curated baseline_sd" else "the model's assumed baseline SD; no patient-level SD is reported")
}

# Rulings R5 and R16a: the Bested crossover in the simulator's day convention. Day 0 is the pre-dose baseline and a
# rating on paper day k (it recalls the last 24 h) is simulator day k - 1. Sequences: LDN-first = LDN, washout, placebo;
# placebo-first = placebo, washout, LDN (period and washout lengths and the LDN schedule from the curated row).
# Assessments, each a mean over endpoint_window_days days: BA1 = the pre-dose baseline (day 0), OA1 = days 18-20,
# BA2 = days 33-35 (the last washout days), OA2 = days 53-55.
bested_design <- function(row) {
  p <- row$period_days; w <- row$washout_days; k <- row$endpoint_window_days
  if (!all(is.finite(c(p, w, k)))) stop("bested_design: the Bested row needs period_days, washout_days and endpoint_window_days")
  seq_of <- function(conditions, schedules) data.frame(condition = conditions, days = c(p, w, p), schedule = schedules,
                                                       stringsAsFactors = FALSE)
  crossover_design(list(ldn_first = seq_of(c("ldn", "washout", "placebo"), c(row$schedule, "0:0", "0:0")),
                        placebo_first = seq_of(c("placebo", "washout", "ldn"), c("0:0", "0:0", row$schedule))),
                   endpoint_window_days = k,
                   assessments = data.frame(label = c("BA1", "OA1", "BA2", "OA2"), day = c(0, p - 1, p + w, 2 * p + w - 1),
                                            window_days = k))
}

# The within-subject estimand of rulings R4 and R5 from a simulate_crossover() result: per subject,
#   (active endpoint - active period baseline) - (control endpoint - control period baseline),
# negative = less pain on the active condition. A condition's period baseline is the assessment on its start day and its
# endpoint is the one assessment inside the condition (start_day < day <= end_day), both from design$assessments; so the
# sequence decides which period belongs to which condition, and the condition_end rows are not used. (crossover_contrasts()
# gives the absolute condition-end difference instead, a different estimand.)
crossover_change_contrast <- function(sim, design, active = "ldn", control = "placebo") {
  asm <- design$assessments
  by <- lapply(setdiff(names(design), c("window", "assessments")), function(sq) {
    per <- design[[sq]]$periods
    s <- sim[sim$sequence == sq & sim$kind == "assessment", , drop = FALSE]
    label_of <- function(ok, what, cond) {
      if (sum(ok) != 1) stop("crossover_change_contrast: condition '", cond, "' of sequence '", sq, "' needs exactly one ",
                             what, " assessment (found ", sum(ok), ")")
      asm$label[ok]
    }
    rows_of <- function(label) {
      x <- s[s$label == label, , drop = FALSE]
      if (!nrow(x) || anyDuplicated(x$subject))
        stop("crossover_change_contrast: sequence '", sq, "' needs one '", label, "' assessment row per subject")
      x
    }
    change <- function(cond) {
      i <- which(per$condition == cond)
      if (length(i) != 1) stop("crossover_change_contrast: condition '", cond, "' must occur once in sequence '", sq, "'")
      b <- rows_of(label_of(asm$day == per$start_day[i], "baseline", cond))
      e <- rows_of(label_of(asm$day > per$start_day[i] & asm$day <= per$end_day[i], "endpoint", cond))
      j <- match(e$subject, b$subject)
      if (anyNA(j)) stop("crossover_change_contrast: sequence '", sq, "' has subjects without a '", b$label[1], "' row")
      data.frame(subject = e$subject, change = e$pain - b$pain[j])
    }
    a <- change(active); k <- change(control); j <- match(a$subject, k$subject)
    if (anyNA(j)) stop("crossover_change_contrast: sequence '", sq, "' has subjects without both conditions")
    data.frame(subject = a$subject, sequence = sq, active_change = a$change, control_change = k$change[j],
               within = a$change - k$change[j], stringsAsFactors = FALSE)
  })
  by <- do.call(rbind, by)
  list(by_subject = by, mean_diff = mean(by$within), median_diff = stats::median(by$within))
}

# One block of Bested posterior draws, run on a worker (ruling R15). Each draw runs in its OWN L'Ecuyer stream from
# task_seeds(), the same stream for every hypothesis, so the numbers depend only on the seed and the draw, never on the
# worker, the worker count or the scheduling. Per draw: a new-trial placebo ceiling pmax = inv_logit(mu_p + N(0, tau)),
# as in predict_trial(); n_per_seq subjects per sequence with the hypothesis's omegas (precomputed profiles); then the
# population mean and median of the within-subject differences. The model-structure residual of predict_trial() is not
# drawn: a trial-level shift moves both periods' changes alike and cancels in this contrast, pooled over equal sequences.
bested_draws_task <- function(task) {
  out <- vapply(seq_len(nrow(task$pars)), function(k) with_task_seed(task$streams[[k]], {
    par <- task$pars[k, ]
    th <- theta_from(par, task$hyp, task$fixed)
    pm <- inv_logit(par[["mu_p"]] + stats::rnorm(1, 0, exp(par[["log_tau"]])))
    sim <- simulate_crossover(task$hyp, th, task$design, task$pkp, task$bp, pm, task$n_per_seq, task$om$omega_p,
                              task$om$omega_e, task$base$mean, task$base$sd, task$om$sd_res,
                              base_bounds = task$base$bounds, profiles = task$profiles)
    cc <- crossover_change_contrast(sim, task$design)
    c(mean = cc$mean_diff, median = cc$median_diff)
  }), c(mean = 0, median = 0))
  t(out)
}

ext_omega <- function(oms, h) {
  r <- oms[oms$hypothesis == h, , drop = FALSE]
  if (nrow(r) != 1) stop("expected one omegas.csv row for ", h, " (found ", nrow(r), ")")
  list(omega_p = r$omega_p, omega_e = r$omega_e, sd_res = r$sd_res)
}

# The Bested draws of every hypothesis: the posterior thinned as predict_trial() thins it, blocks of draws as tasks for
# `map` (lapply, or a cluster map function(X, FUN) parallel::parLapplyLB(cl, X, FUN)), and one draw-by-2 matrix (mean,
# median) per hypothesis.
predict_bested <- function(fits, design, profiles, pkp, bp, oms, base, n_draws, n_per_seq, seed, map = lapply, block = 100L) {
  streams <- task_seeds(seed, n_draws)
  blocks <- split(seq_len(n_draws), ceiling(seq_len(n_draws) / block))
  tasks <- list(); owner <- character(0)
  for (h in names(fits)) {
    f <- thin_fit(fits[[h]], n_draws); om <- ext_omega(oms, h)
    for (b in blocks) {
      tasks[[length(tasks) + 1L]] <- list(hyp = f$hyp, fixed = f$fixed, pars = f$draws[b, , drop = FALSE], streams = streams[b],
                                          design = design, profiles = profiles, pkp = pkp, bp = bp, om = om, base = base,
                                          n_per_seq = n_per_seq)
      owner <- c(owner, h)
    }
  }
  res <- map(tasks, bested_draws_task)
  lapply(stats::setNames(nm = names(fits)), function(h) do.call(rbind, res[owner == h]))
}

# ---- scoring ----
# One row of test_extended_predictions.csv: the observation, a summary of the prediction draws and, when the row has an
# SE, its lpd with the Monte Carlo SE (elpd_mcse()). The interval columns are script 06's (ruling R20, from
# heldout_intervals()): true_lo90/true_hi90 for the TRUE value (model draws), pred_lo90/pred_hi90 the posterior predictive
# interval for the OBSERVED value (model draws plus N(0, se)), inside90 against the predictive interval; without an SE
# (the Bested median) the predictive columns are NA. iv_seed fixes the observation-error draws.
ext_score_row <- function(trial, role, hypothesis, estimand, rho, obs, se, draws, n_draws, n_per_seq, scored_in, note, iv_seed) {
  iv <- heldout_intervals(obs, draws, se, iv_seed)
  scored <- is.finite(se)
  data.frame(trial = trial, role = role, hypothesis = hypothesis, estimand = estimand, rho = rho, obs = obs, se = se,
             pred_median = stats::median(draws), pred_lo90 = iv$pred_lo90, pred_hi90 = iv$pred_hi90,
             true_lo90 = iv$true_lo90, true_hi90 = iv$true_hi90, inside90 = iv$inside90,
             lpd = if (scored) lpd_normal(obs, draws, se) else NA_real_,
             lpd_mcse = if (scored) elpd_mcse(obs, cbind(draws), se)$mcse else NA_real_,
             n_draws = n_draws, n_per_seq = n_per_seq, scored_in = scored_in, interval_definition = iv$interval_definition,
             note = note, stringsAsFactors = FALSE)
}

# fits: named list of posteriors (H0..H3); ext: extended_trials.csv as read; cache, pkp, bp: the pass's exposure cache, PK
# parameters and binding parameters; oms: omegas.csv; rho: model_options.csv depaula_rho (the base case first, then the
# sensitivities; no default, so the curated values are the only source); base_bounds: the Bested baseline bounds (NULL =
# DEFAULT_BASE_BOUNDS); abouraya_rho: ruling R19 (0.5); map: how the Bested draw blocks run (lapply, or a cluster map).
# Seeds: de Paula seed + 1 and Abou-Raya seed + 3 (predict_trial(), the same for every hypothesis), Bested
# task_seeds(seed + 2), interval seeds 10000 * seed + k. Roles: the de Paula row at rho[1] keeps role `extended`; the rows
# at the other rho values get `extended_rho_sensitivity`, so a filter on role counts de Paula once.
score_extended <- function(fits, ext, cache, pkp, bp, oms, rho, n_draws = 1000, seed = 61, n_per_seq = 4000,
                           n_draws_bested = n_draws, base_bounds = NULL, abouraya_rho = 0.5, map = lapply) {
  if (is.null(names(fits)) || any(!nzchar(names(fits)))) stop("score_extended: fits must be a named list (H0, H1, ...)")
  if (!length(rho) || any(!is.finite(rho)) || any(abs(rho) > 1))
    stop("score_extended: rho must be the depaula_rho correlations (finite, in [-1, 1]), the base case first")
  tr <- ext_trial_rows(ext)
  dp <- lapply(rho, function(r) depaula_observation(tr$depaula, r))
  ab <- change_difference_observation(tr$abouraya, abouraya_rho)
  bm <- bested_observation(tr$bested_mean); bmd <- bested_observation(tr$bested_median)
  base <- bested_baseline(tr$bested_mean, base_bounds)
  design <- bested_design(tr$bested_mean)
  bested <- predict_bested(fits, design, crossover_profiles(design, pkp, bp), pkp, bp, oms, base, n_draws_bested, n_per_seq,
                           seed + 2L, map)
  lv <- dp[[1]]$levels; al <- ab$levels; b1 <- tr$bested_mean
  note_dp <- sprintf(paste(
    "de Paula 2023: arms pooled across the tDCS factor with n weights (LDN n %d, placebo n %d); observed difference in mean",
    "change from day 1 to day 21, SE from the reported day-1 and day-21 SEs with a correlation rho between them (depaula_rho;",
    "%g is the base case, the others are sensitivities); predicted with predict_trial() at model day %g, schedule %s against",
    "%s, each drug level at its pooled day-1 baseline (LDN %.3f, placebo %.3f); the reported day is the model day, as script",
    "06 does for parallel trials (FINAL d84, INNOVA d90; Bested's one-day shift follows its own day numbering), and whether",
    "the day-21 capsule preceded the assessment is not reported; the rho sensitivity rows have role",
    "extended_rho_sensitivity"), lv$n[1], lv$n[2], rho[1], dp[[1]]$end_day, lv$schedule[1], lv$schedule[2],
    lv$baseline_nrs[1], lv$baseline_nrs[2])
  note_bested <- function(stat) sprintf(paste(
    "Bested 2023 (rulings R4, R5, R16a): SPIR / 3 treated as a 0-10 NRS; SE = SD / sqrt(n) / 3 = %g / sqrt(%d) / 3.",
    "Predicted by simulating the crossover with %d subjects per sequence (LDN-first %s, placebo-first %s; day 0 = first",
    "dosing day): per subject (LDN endpoint - LDN period baseline) - (placebo endpoint - placebo period baseline), the",
    "endpoints the mean of simulator days 18-20 (period 1) and 53-55 (period 2), the period baselines the pre-dose baseline",
    "(period 1) and days 33-35 (period 2); then the population %s over subjects per posterior draw. Simulated baseline: mean",
    "%.3f (Table 7 BA1, the simple mean of the two sequences' period-1 baselines, %g on SPIR, / 3), SD %g (%s), bounds",
    "[%g, %g]. Per draw: a new-trial placebo ceiling as in predict_trial() and the hypothesis's omega_p, omega_e and sd_res",
    "(omegas.csv); the model-structure residual is not drawn because it cancels in this within-trial contrast"),
    b1$sd, b1$n, n_per_seq, design$ldn_first$schedule, design$placebo_first$schedule, stat, base$mean, b1$baseline_mean,
    base$sd, base$sd_source, base$bounds[1], base$bounds[2])
  note_ab <- sprintf(paste(
    "Abou-Raya 2013 (abstract only; ruling R19): observed difference in mean change from day 0 to day %g, VAS 0-100 / 10;",
    "SE of each day's arm mean = SD / sqrt(n) (n = randomized per arm, which assumes no dropout), per-arm SE of change with rho %g;",
    "predicted with predict_trial() at model day %g, each arm at its own baseline (LDN %.2f, placebo %.2f)"),
    ab$end_day, abouraya_rho, ab$end_day, al$baseline_nrs[1], al$baseline_nrs[2])
  est_bested <- "within-subject difference (LDN minus placebo) in change from each period's baseline, SPIR / 3"
  k_b <- length(rho)                                      # interval-seed offsets: de Paula 1..k_b, then Bested, Abou-Raya
  rows <- lapply(names(fits), function(h) {
    d_dp <- predict_change_difference(fits[[h]], dp[[1]], cache, n_draws, seed + 1L)
    d_ab <- predict_change_difference(fits[[h]], ab, cache, n_draws, seed + 3L)
    rbind(
      do.call(rbind, lapply(seq_along(rho), function(j) ext_score_row(
        EXT_TRIALS[["depaula"]], if (j == 1) "extended" else "extended_rho_sensitivity", h,
        "difference in mean change from day 1 to day 21, LDN minus placebo (arms pooled across the tDCS factor)",
        rho[j], dp[[j]]$mean, dp[[j]]$se, d_dp, n_draws, NA_integer_,
        if (j == 1) paste(EXT_SET_EXTENDED, EXT_SET_PLUS, sep = "; ") else ext_rho_set(rho[j]), note_dp, 10000L * seed + j))),
      ext_score_row(EXT_TRIALS[["bested"]], "extended", h, paste("population mean", est_bested), NA_real_, bm$obs, bm$se,
                    bested[[h]][, "mean"], n_draws_bested, n_per_seq,
                    paste(c(EXT_SET_EXTENDED, EXT_SET_PLUS, ext_rho_set(rho[-1])), collapse = "; "), note_bested("mean"),
                    10000L * seed + k_b + 1L),
      ext_score_row(EXT_TRIALS[["bested"]], "descriptive_only", h, paste("population median", est_bested), NA_real_, bmd$obs,
                    bmd$se, bested[[h]][, "median"], n_draws_bested, n_per_seq, "none (descriptive only, ruling R4)",
                    paste(note_bested("median"), "| DESCRIPTIVE ONLY (ruling R4): the paper's primary (Wilcoxon) summary, no SE, never scored"),
                    10000L * seed + k_b + 2L),
      ext_score_row(EXT_TRIALS[["abouraya"]], "sensitivity_only", h,
                    sprintf("difference in mean change from day 0 to day %g, LDN minus placebo", ab$end_day), abouraya_rho,
                    ab$mean, ab$se, d_ab, n_draws, NA_integer_, EXT_SET_PLUS, note_ab, 10000L * seed + k_b + 3L))
  })
  do.call(rbind, rows)
}

# test_extended_elpd.csv: per hypothesis, the primary elpd as script 06 wrote it (test_elpd.csv, not recomputed) and each
# set that adds the extended trials whose scored_in names it. A set's MCSE is APPROXIMATED by the root sum of squares of
# the primary MCSE and the added lpd_mcse values. That ignores the covariance between trials: every trial is scored on the
# same thinned posterior draws (theta), although its other random numbers come from its own seed. Script 06's joint
# elpd_mcse() keeps such covariance; here the primary's draws are not available.
extended_elpd_sets <- function(pred, primary) {
  hyps <- unique(pred$hypothesis)
  miss <- setdiff(hyps, primary$hypothesis)
  if (length(miss)) stop("extended_elpd_sets: test_elpd.csv has no primary elpd for ", paste(miss, collapse = ", "))
  if (!"H0" %in% hyps) stop("extended_elpd_sets: the likelihood ratios need H0")
  members <- strsplit(pred$scored_in, "; ", fixed = TRUE)
  rho_sets <- sort(unique(grep("^extended_depaula_rho_", unlist(members), value = TRUE)))
  sets <- c(EXT_SET_EXTENDED, EXT_SET_PLUS, rho_sets)
  set_note <- function(s) if (s == EXT_SET_EXTENDED) "SUPPLEMENTARY (design D8): the primary set plus de Paula 2023 and Bested 2023" else
    if (s == EXT_SET_PLUS) "SENSITIVITY: the extended set plus Abou-Raya 2013 (abstract only)" else
      sprintf("SENSITIVITY: the extended set with the de Paula baseline-to-day-21 correlation at rho %s", sub("^extended_depaula_rho_", "", s))
  out <- list()
  for (h in hyps) {
    p <- primary[primary$hypothesis == h, , drop = FALSE]
    if (nrow(p) != 1) stop("extended_elpd_sets: expected one test_elpd.csv row for ", h)
    pe <- if ("primary_endpoints" %in% names(p)) p$primary_endpoints else "primary endpoints"
    out[[length(out) + 1L]] <- data.frame(set = "primary", hypothesis = h, elpd = p$elpd_primary, mcse = p$mcse_elpd_primary,
      components = pe, set_note = "PRIMARY held-out test (script 06), read from test_elpd.csv, not recomputed", stringsAsFactors = FALSE)
    for (s in sets) {
      x <- pred[pred$hypothesis == h & vapply(members, function(m) s %in% m, TRUE), , drop = FALSE]
      if (!nrow(x) || any(!is.finite(x$lpd) | !is.finite(x$lpd_mcse)))
        stop("extended_elpd_sets: set ", s, " for ", h, " has no rows or a row without a finite lpd and lpd_mcse")
      comp <- paste0(x$trial, ifelse(is.na(x$rho), "", sprintf(" (rho %g)", x$rho)))
      out[[length(out) + 1L]] <- data.frame(set = s, hypothesis = h, elpd = p$elpd_primary + sum(x$lpd),
        mcse = sqrt(p$mcse_elpd_primary^2 + sum(x$lpd_mcse^2)), components = paste(c(pe, comp), collapse = " + "),
        set_note = set_note(s), stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, out)
  h0 <- out[out$hypothesis == "H0", ]
  out$lr_hypothesis_over_H0 <- exp(out$elpd - h0$elpd[match(out$set, h0$set)])
  out$lr_note <- "lr_hypothesis_over_H0 = exp(elpd of this hypothesis - elpd of H0) in the same set; below 1 favors H0"
  added <- pred$lpd_mcse[is.finite(pred$lpd_mcse)]
  out$mcse_note <- sprintf(paste("mcse = Monte Carlo (posterior-draw) standard error of the set's elpd. The primary set's is",
    "mcse_elpd_primary of test_elpd.csv. An extended set's is an APPROXIMATION: the square root of the sum of squares of that",
    "and of each added trial's lpd_mcse (test_extended_predictions.csv), which ignores the covariance between trials (they",
    "are scored on the same thinned posterior draws, although their other random numbers come from separate seeds); script",
    "06's joint elpd_mcse() keeps that covariance. The largest added lpd_mcse in this file is %.3f. Not an observation-level SE."),
    if (length(added)) max(added) else NA_real_)
  out <- out[order(match(out$set, c("primary", sets)), match(out$hypothesis, hyps)), ]
  rownames(out) <- NULL
  out[, c("set", "hypothesis", "elpd", "mcse", "lr_hypothesis_over_H0", "components", "set_note", "lr_note", "mcse_note")]
}
