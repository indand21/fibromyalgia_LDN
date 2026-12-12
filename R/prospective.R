# R5 design D12 (script 16, a report step): prospective predictions for two registered, ongoing trials, written as a deposit
# bundle (output/prospective/) that the authors deposit before either trial reports. Rulings R7, R8 and R26:
#   UQ  ACTRN12623000172606  fibromyalgia; two-sequence crossover over 12 weeks, no washout; pain at weeks 0, 6 and 12.
#       Estimands: the between-sequence differences at weeks 12 and 6 (LDN-last minus LDN-first, the order fixed by sequence
#       label, never by design-list position), in level and (ruling R28) in change from baseline, and the change from baseline
#       per sequence at weeks 6 and 12. The within-subject condition-end contrast is not measurable at the registered visits and
#       is not predicted. Each is predicted as the OBSERVED estimand of a trial with n_per_seq participants per sequence (model
#       draws plus sampling noise); the deposited scoring rule (uq_score()) is a normal density on its pred_mean and pred_sd.
#   UAB NCT07285473          ME/CFS, fatigue endpoint; 1.5/3/4.5/6 mg with the dose order and durations unregistered. Only the
#       ORDER of the true drug-only effect across doses at steady state is predicted (mechanism level, endpoint-agnostic),
#       as a description: it is formally unscored (ruling R28).
# Classes (D5): null (H0; H2, TLR4 at its measured potency, predicts what H0 predicts and is merged into it), H1 and H3
# (EVIDENCE_CLASSES, R/evidence.R), each under the reference and the co-reference scenario.

UQ_SEQUENCES <- c(first = "ldn_first", last = "ldn_last")
UQ_WEEKS <- c(0, 6, 12)
UQ_ESTIMANDS <- c("wk12_between_seq", "wk12_change_between_seq", "wk6_between_seq", "wk6_change_between_seq",
                  "wk6_change_ldn_first", "wk6_change_ldn_last", "wk12_change_ldn_first", "wk12_change_ldn_last")
UQ_ESTIMAND_DEFINITIONS <- c(
  wk12_between_seq = paste("unadjusted difference in week-12 mean pain, LDN-last sequence minus LDN-first sequence; at week 12",
                           "LDN-last has had 6 weeks of 4.5 mg after its titration and LDN-first 4 weeks of placebo after 8 weeks",
                           "of LDN; negative = less pain in the LDN-last sequence"),
  wk12_change_between_seq = paste("unadjusted difference in the mean change in pain from week 0 to week 12, LDN-last minus LDN-first",
                                  "(= wk12_change_ldn_last - wk12_change_ldn_first of the same simulated trial)"),
  wk6_between_seq = paste("unadjusted difference in week-6 mean pain, LDN-last minus LDN-first; at week 6 LDN-first has had 4 weeks",
                          "of 4.5 mg after its titration and LDN-last 4 weeks of placebo and the 2-week titration; positive = less",
                          "pain in the LDN-first sequence"),
  wk6_change_between_seq = paste("unadjusted difference in the mean change in pain from week 0 to week 6, LDN-last minus LDN-first",
                                 "(= wk6_change_ldn_last - wk6_change_ldn_first of the same simulated trial)"),
  wk6_change_ldn_first = "LDN-first sequence: mean change in pain from week 0 to week 6 (negative = improvement)",
  wk6_change_ldn_last = "LDN-last sequence: mean change in pain from week 0 to week 6 (negative = improvement)",
  wk12_change_ldn_first = "LDN-first sequence: mean change in pain from week 0 to week 12 (negative = improvement)",
  wk12_change_ldn_last = "LDN-last sequence: mean change in pain from week 0 to week 12 (negative = improvement)")
# Ruling R28: the PRIMARY is the unadjusted week-12 level difference; the unadjusted week-12 change difference is scored in its
# place only when the trial reports no unadjusted level difference; every other estimand is SECONDARY (scored one by one).
UQ_PRIMARY_ESTIMAND <- "wk12_between_seq"
UQ_PRIMARY_FALLBACK <- "wk12_change_between_seq"
UQ_ESTIMAND_ROLES <- stats::setNames(ifelse(UQ_ESTIMANDS == UQ_PRIMARY_ESTIMAND, "primary",
  ifelse(UQ_ESTIMANDS == UQ_PRIMARY_FALLBACK, "primary_if_level_difference_unreported", "secondary")), UQ_ESTIMANDS)
UQ_TRIAL <- "uq_fibromyalgia_crossover"
UAB_TIE_TOL <- 1e-10                          # drug-only effects closer than this count as equal (H0's are exactly 0)
UAB_D12_PREDICTION <- c(null = "flat", H1 = "non-increasing from 1.5 mg upward", H3 = "increasing")

# ---- UQ: the design ----
# The crossover design of the curated registry file (data/prospective/uq_actrn12623000172606.csv; one row per sequence x
# condition): sequences ldn_first (LDN, then placebo) and ldn_last (placebo, then LDN), each ONE continuous schedule from
# day 0 (the first capsule), and the assessments wk0, wk6 and wk12 on days 0, 42 and 84, each the mean of the 7 daily values
# ending on that day (simulate_crossover()'s win_mean(): days 36-42 and 78-84; the day-0 assessment is the baseline). The
# label of each sequence must match its condition order, both sequences must last to the week-12 visit, and the registry's
# "no washout" is required (a washout is not modeled here).
uq_design_from_csv <- function(file) {
  x <- read_dataset(file)
  need <- c("trial", "registry_id", "sequence", "order", "condition", "days", "schedule_within_condition", "washout_days",
            "assessment_weeks", "assessment_window_days", "primary_week", "target_n", "retrieved")
  miss <- setdiff(need, names(x))
  if (length(miss)) stop("uq_design_from_csv: ", basename(file), " lacks column(s) ", paste(miss, collapse = ", "), call. = FALSE)
  one <- function(col) { v <- unique(x[[col]])
    if (length(v) != 1 || is.na(v)) stop("uq_design_from_csv: ", col, " must be one value shared by every row", call. = FALSE)
    v }
  weeks <- as.numeric(strsplit(as.character(one("assessment_weeks")), ";", fixed = TRUE)[[1]])
  if (!isTRUE(all.equal(weeks, UQ_WEEKS)))
    stop("uq_design_from_csv: the estimands need assessment weeks ", paste(UQ_WEEKS, collapse = ";"), " (found ",
         one("assessment_weeks"), ")", call. = FALSE)
  w <- as.numeric(one("assessment_window_days")); pw <- as.numeric(one("primary_week"))
  if (!pw %in% weeks[-1]) stop("uq_design_from_csv: primary_week ", pw, " is not a post-baseline assessment week", call. = FALSE)
  if (any(x$washout_days != 0)) stop("uq_design_from_csv: a washout is not modeled (the registry states none)", call. = FALSE)
  for (sq in UQ_SEQUENCES) if (!sq %in% x$sequence) stop("uq_design_from_csv: no rows for sequence ", sq, call. = FALSE)
  if (!all(x$sequence %in% UQ_SEQUENCES))
    stop("uq_design_from_csv: unknown sequence(s) ", paste(setdiff(x$sequence, UQ_SEQUENCES), collapse = ", "), call. = FALSE)
  seqs <- lapply(stats::setNames(nm = unname(UQ_SEQUENCES)), function(sq) {
    s <- x[x$sequence == sq, , drop = FALSE]; s <- s[order(s$order), , drop = FALSE]
    if (nrow(s) != 2 || !setequal(s$condition, c("ldn", "placebo")))
      stop("uq_design_from_csv: sequence ", sq, " needs one ldn and one placebo condition", call. = FALSE)
    pbo <- is_placebo_schedule(s$schedule_within_condition)
    if (any(pbo != (s$condition == "placebo")))
      stop("uq_design_from_csv: sequence ", sq, " has a placebo condition that doses or an LDN condition that does not", call. = FALSE)
    data.frame(condition = s$condition, days = s$days, schedule = s$schedule_within_condition, stringsAsFactors = FALSE)
  })
  if (seqs$ldn_first$condition[1] != "ldn" || seqs$ldn_last$condition[2] != "ldn")
    stop("uq_design_from_csv: the label of sequence ldn_first or ldn_last contradicts its condition order", call. = FALSE)
  d <- crossover_design(seqs, w, data.frame(label = paste0("wk", weeks), day = 7 * weeks, window_days = w))
  n <- vapply(unname(UQ_SEQUENCES), function(sq) d[[sq]]$n_days, 0)
  if (any(n != 7 * max(weeks)))
    stop("uq_design_from_csv: each sequence must last ", 7 * max(weeks), " days, to the week-", max(weeks), " visit (found ",
         paste(n, collapse = " and "), ")", call. = FALSE)
  ldn <- seqs$ldn_first[seqs$ldn_first$condition == "ldn", ]
  structure(d, trial = one("trial"), registry_id = one("registry_id"), retrieved = one("retrieved"), primary_week = pw,
            target_n = one("target_n"), ldn_schedule = ldn$schedule, ldn_days = ldn$days,
            placebo_days = seqs$ldn_first$days[seqs$ldn_first$condition == "placebo"])
}

# "0:1.5;7:3;14:4.5" over 56 days -> "1.5 mg daily for 7 days, then 3 mg daily for 7 days, then 4.5 mg daily for 42 days".
schedule_text <- function(schedule, days) {
  s <- parse_schedule(schedule)
  paste(sprintf("%g mg daily for %g days", s$dose_mg, diff(c(s$start_day, days))), collapse = ", then ")
}

# ---- UQ: the estimands of one simulated trial (ruling R26) ----
# From simulate_crossover()'s assessment rows. The subtraction is fixed by sequence LABEL (LDN-last minus LDN-first), never by
# the order of the sequences in the design (crossover_contrasts()$between$diff is first minus second in list order). Every
# simulated subject has every assessment, so the mean change of a sequence is the difference of its assessment means.
uq_estimands <- function(sim) {
  a <- sim[sim$kind == "assessment", , drop = FALSE]
  m <- function(sq, wk) {
    x <- a$pain[a$sequence == sq & a$label == paste0("wk", wk)]
    if (!length(x)) stop("uq_estimands: no 'wk", wk, "' assessment for sequence '", sq, "'", call. = FALSE)
    mean(x)
  }
  f <- UQ_SEQUENCES[["first"]]; l <- UQ_SEQUENCES[["last"]]
  ch <- c(wk6_change_ldn_first = m(f, 6) - m(f, 0), wk6_change_ldn_last = m(l, 6) - m(l, 0),
          wk12_change_ldn_first = m(f, 12) - m(f, 0), wk12_change_ldn_last = m(l, 12) - m(l, 0))
  c(wk12_between_seq = m(l, 12) - m(f, 12), wk12_change_between_seq = ch[["wk12_change_ldn_last"]] - ch[["wk12_change_ldn_first"]],
    wk6_between_seq = m(l, 6) - m(f, 6), wk6_change_between_seq = ch[["wk6_change_ldn_last"]] - ch[["wk6_change_ldn_first"]], ch)
}

# ---- UQ: the baseline (ruling R26) ----
# The design baseline of Task 9's dose-ordering design: the n-weighted FINAL/INNOVA baseline mean (design_baseline()) and the
# pooled within-arm SD of the same arms (design_baseline_sd()), from heldout_primary_design(). Bounds: a curated UQ row of
# data/params/baseline_bounds.csv when one exists, else DEFAULT_BASE_BOUNDS (as script 06b does for Bested).
uq_baseline <- function(hd, bounds = NULL, trial = UQ_TRIAL) {
  curated <- !is.null(bounds) && tolower(trial) %in% tolower(bounds$trial)
  list(mean = design_baseline(hd), sd = design_baseline_sd(hd),
       bounds = if (curated) baseline_bounds_for(bounds, trial) else DEFAULT_BASE_BOUNDS,
       bounds_source = if (curated) sprintf("the curated %s row of data/params/baseline_bounds.csv", trial) else
         sprintf("the physical 0-10 range (DEFAULT_BASE_BOUNDS): data/params/baseline_bounds.csv has no row for %s", trial))
}

# ---- UQ: predictive draws (ruling R15 for the cost) ----
# One block of posterior draws, run on a worker. Each draw runs in its OWN L'Ecuyer stream from task_seeds(), re-installed for
# each n_per_seq, so the numbers depend only on the seed and the draw (never on the worker, the worker count, the block or
# the scheduling) and every n shares the draw's trial-level terms. Per draw, as predict_trial() does for a new trial: a placebo
# ceiling pmax = inv_logit(mu_p + N(0, tau^2)) and ONE model-structure residual z sigma_rel, shared by both sequences and added
# to the relative pain of every post-baseline assessment (in a between-sequence difference it is multiplied by the difference
# of the two sequences' mean baselines and nearly cancels; in a change from baseline it does not);
# then n_per_seq subjects per sequence with persistent random effects (simulate_crossover(), precomputed profiles) and the
# OBSERVED estimands of that trial.
uq_draws_task <- function(task) {
  rows <- lapply(seq_len(nrow(task$pars)), function(k) {
    par <- task$pars[k, ]
    th <- theta_from(par, task$hyp, task$fixed)
    sigma_rel <- if ("log_sigma_rel" %in% names(par)) exp(par[["log_sigma_rel"]]) else 0
    est <- vapply(task$n_per_seq, function(n) with_task_seed(task$streams[[k]], {
      pm <- inv_logit(par[["mu_p"]] + stats::rnorm(1, 0, exp(par[["log_tau"]])))
      z <- stats::rnorm(1)
      sim <- simulate_crossover(task$hyp, th, task$design, task$pkp, task$bp, pm, n, task$om$omega_p, task$om$omega_e,
                                task$base$mean, task$base$sd, task$om$sd_res, base_bounds = task$base$bounds,
                                profiles = task$profiles)
      post <- sim$kind == "assessment" & sim$day > 0
      sim$pain[post] <- sim$pain[post] + z * sigma_rel * sim$pain0[post]
      uq_estimands(sim)
    }), stats::setNames(numeric(length(UQ_ESTIMANDS)), UQ_ESTIMANDS))
    data.frame(draw = task$draw[k], n_per_seq = task$n_per_seq, t(est), row.names = NULL)
  })
  do.call(rbind, rows)
}

# The predictive distribution of each UQ estimand for one hypothesis and scenario: n_draws posterior draws thinned as
# predict_trial() thins them (thin_fit()), in blocks sent through `map` (lapply, or a cluster map
# function(X, FUN) parallel::parLapplyLB(cl, X, FUN)). om: list(omega_p, omega_e, sd_res) of the hypothesis (ext_omega());
# base: uq_baseline(); profiles: crossover_profiles(design, pkp, bp), computed once per scenario (ruling R15).
# Returns one row per n_per_seq and estimand, describing the posterior predictive distribution of the OBSERVED estimand (model
# draws plus the sampling noise of n_per_seq subjects per sequence; ruling R28's pred_ names): pred_mean, pred_sd (the normal
# that the deposited scoring rule uses), the quantiles pred_q05-pred_q95, and pred_skewness and pred_excess_kurtosis (how far
# that normal holds; predictive_shape()), with the draws themselves as attr(, "draws").
predict_uq <- function(fit, hyp, design, pkp, bp, om, base, profiles = NULL, n_per_seq = c(45, 30), n_draws = 1000, seed = 1717,
                       map = lapply, block = 100L) {
  if (!identical(fit$hyp, hyp)) stop("predict_uq: the posterior is ", fit$hyp, ", not ", hyp, call. = FALSE)
  if (is.null(profiles)) profiles <- crossover_profiles(design, pkp, bp)
  f <- thin_fit(fit, n_draws); streams <- task_seeds(seed, n_draws)
  blocks <- split(seq_len(n_draws), ceiling(seq_len(n_draws) / block))
  tasks <- lapply(unname(blocks), function(b) list(hyp = hyp, fixed = f$fixed, pars = f$draws[b, , drop = FALSE], draw = b,
    streams = streams[b], design = design, profiles = profiles, pkp = pkp, bp = bp, om = om, base = base, n_per_seq = n_per_seq))
  d <- do.call(rbind, map(tasks, uq_draws_task))
  d <- d[order(match(d$n_per_seq, n_per_seq), d$draw), , drop = FALSE]
  d <- data.frame(hypothesis = hyp, draw = d$draw, posterior_row = f$draw_index[d$draw], d[, c("n_per_seq", UQ_ESTIMANDS)],
                  row.names = NULL, stringsAsFactors = FALSE)
  probs <- c(0.05, 0.25, 0.5, 0.75, 0.95)
  out <- do.call(rbind, lapply(n_per_seq, function(n) do.call(rbind, lapply(UQ_ESTIMANDS, function(e) {
    x <- d[[e]][d$n_per_seq == n]; q <- stats::quantile(x, probs, names = FALSE); sh <- predictive_shape(x)
    data.frame(hypothesis = hyp, estimand = e, n_per_seq = n, pred_mean = mean(x), pred_sd = stats::sd(x), pred_q05 = q[1],
               pred_q25 = q[2], pred_q50 = q[3], pred_q75 = q[4], pred_q95 = q[5], pred_skewness = sh[["skewness"]],
               pred_excess_kurtosis = sh[["excess_kurtosis"]], stringsAsFactors = FALSE) }))))
  rownames(out) <- NULL
  structure(out, draws = d)
}

# Moment shape of a predictive sample: skewness m3 / m2^(3/2) and excess kurtosis m4 / m2^2 - 3, with m_k the k-th central
# moment of the draws (0 and 0 for a normal).
predictive_shape <- function(x) {
  d <- x - mean(x); m2 <- mean(d^2)
  c(skewness = mean(d^3) / m2^1.5, excess_kurtosis = mean(d^4) / m2^2 - 3)
}

# ---- UQ: the deposited scoring rule (ruling R28), executable ----
# preds: uq_predictions.csv (scenario, class, estimand, n_per_seq, pred_mean, pred_sd); reported: one row per reported result,
# data.frame(estimand, value (on 0-10, LDN-last minus LDN-first for a difference), n_analyzed_per_seq (the mean number analyzed
# per sequence FOR THAT ESTIMAND), adjusted (TRUE for a covariate-adjusted estimate)). The rule:
#   - covariate-adjusted estimates are not scored; an unreported estimand is unscored;
#   - PRIMARY: the unadjusted wk12_between_seq; if it is not reported, the unadjusted wk12_change_between_seq; else none. The
#     fallback is scored only as the primary;
#   - every other estimand is SECONDARY: scored and reported on its own, never combined with another;
#   - n: the deposited n_per_seq nearest n_analyzed_per_seq (a tie goes to the larger);
#   - lpd = log N(value; pred_mean, pred_sd) of that class, scenario, estimand and n;
#   - the primary LR between classes, per scenario: exp(lpd_a - lpd_b) of the PRIMARY estimand alone (none if it is unscored).
# Returns list(scores (one row per reported estimand, scenario and class: status, n_per_seq used, pred_mean, pred_sd, lpd),
# primary_estimand (NA if none), primary_lr (scenario, contrast, estimand, lr; no rows if no primary)).
uq_score <- function(preds, reported) {
  need <- c("estimand", "value", "n_analyzed_per_seq", "adjusted")
  if (length(setdiff(need, names(reported)))) stop("uq_score: reported needs columns ", paste(need, collapse = ", "), call. = FALSE)
  bad <- setdiff(reported$estimand, UQ_ESTIMANDS)
  if (length(bad)) stop("uq_score: unknown estimand(s) ", paste(bad, collapse = ", "), call. = FALSE)
  if (anyDuplicated(reported[, c("estimand", "adjusted")])) stop("uq_score: one row per estimand and adjustment", call. = FALSE)
  if (any(!is.finite(reported$value) | !is.finite(reported$n_analyzed_per_seq)))
    stop("uq_score: every reported value and n_analyzed_per_seq must be finite", call. = FALSE)
  un <- reported[!reported$adjusted, , drop = FALSE]
  primary <- if (UQ_PRIMARY_ESTIMAND %in% un$estimand) UQ_PRIMARY_ESTIMAND else if (UQ_PRIMARY_FALLBACK %in% un$estimand)
    UQ_PRIMARY_FALLBACK else NA_character_
  status <- ifelse(reported$adjusted, "unscored: covariate-adjusted",
    ifelse(reported$estimand == UQ_PRIMARY_FALLBACK & !identical(primary, UQ_PRIMARY_FALLBACK),
           "unscored: the unadjusted week-12 level difference is the primary",
           ifelse(reported$estimand %in% primary, "scored: primary", "scored: secondary")))
  n_grid <- sort(unique(preds$n_per_seq))
  nearest <- function(n) { d <- abs(n_grid - n); max(n_grid[d == min(d)]) }
  keys <- unique(preds[, c("scenario", "class")])
  scores <- do.call(rbind, lapply(seq_len(nrow(reported)), function(i) {
    r <- reported[i, ]; n <- nearest(r$n_analyzed_per_seq); ok <- startsWith(status[i], "scored")
    do.call(rbind, lapply(seq_len(nrow(keys)), function(k) {
      p <- preds[preds$scenario == keys$scenario[k] & preds$class == keys$class[k] & preds$estimand == r$estimand &
                 preds$n_per_seq == n, , drop = FALSE]
      if (nrow(p) != 1) stop("uq_score: no single prediction for ", r$estimand, " at n_per_seq ", n, " (", keys$scenario[k], ", ",
                             keys$class[k], ")", call. = FALSE)
      data.frame(scenario = keys$scenario[k], class = keys$class[k], estimand = r$estimand, adjusted = r$adjusted,
                 status = status[i], value = r$value, n_analyzed_per_seq = r$n_analyzed_per_seq, n_per_seq = n,
                 pred_mean = p$pred_mean, pred_sd = p$pred_sd,
                 lpd = if (ok) stats::dnorm(r$value, p$pred_mean, p$pred_sd, log = TRUE) else NA_real_, stringsAsFactors = FALSE)
    }))
  }))
  cls <- unique(keys$class); pr <- utils::combn(cls, 2)
  lr <- if (is.na(primary)) data.frame(scenario = character(0), contrast = character(0), estimand = character(0), lr = numeric(0)) else
    do.call(rbind, lapply(unique(keys$scenario), function(s) {
      l <- scores[scores$scenario == s & scores$estimand == primary & !scores$adjusted, , drop = FALSE]
      lp <- stats::setNames(l$lpd, l$class)
      data.frame(scenario = s, contrast = paste(pr[1, ], pr[2, ], sep = ":"), estimand = primary,
                 lr = exp(lp[pr[1, ]] - lp[pr[2, ]]), row.names = NULL, stringsAsFactors = FALSE) }))
  list(scores = scores, primary_estimand = primary, primary_lr = lr)
}

# ---- UAB: the ordering per dose at steady state (rulings R8, R26) ----
# The registered doses of the curated file (data/prospective/uab_nct07285473.csv). It stops once the file registers a dose
# order or the days at each dose: the steady-state ordering assumes neither is registered.
uab_doses_from_csv <- function(file) {
  x <- read_dataset(file)
  miss <- setdiff(c("registry_id", "dose_mg", "dose_order", "days_at_dose", "primary_endpoint", "retrieved"), names(x))
  if (length(miss)) stop("uab_doses_from_csv: ", basename(file), " lacks column(s) ", paste(miss, collapse = ", "), call. = FALSE)
  if (length(unique(x$registry_id)) != 1) stop("uab_doses_from_csv: expected one trial", call. = FALSE)
  if (any(!is.na(x$dose_order)) || any(!is.na(x$days_at_dose)))
    stop("uab_doses_from_csv: ", basename(file), " now registers a dose order or the days at each dose; the steady-state ",
         "ordering (ruling R8) assumes neither is registered, so the UAB prediction must be revisited", call. = FALSE)
  list(doses = sort(unique(as.numeric(x$dose_mg))), registry_id = x$registry_id[1], primary_endpoint = x$primary_endpoint[1],
       retrieved = x$retrieved[1])
}

uab_effects_task <- function(task) t(vapply(seq_len(nrow(task$draws)), function(i)
  drug_only_effect(task$hyp, theta_from(task$draws[i, ], task$hyp, task$fixed), task$doses, task$day, task$cache),
  numeric(length(task$doses))))

# Per posterior draw (n_draws, thinned as predict_trial() thins them), the drug-only effect at `day` of once-daily dosing at each
# dose on its steady-state profile (drug_only_effect(); Pmax 0, so neither the baseline nor the placebo response enters:
# pain = baseline x S x (1 - placebo), and the ordering of doses is that of S). Probabilities over the draws, with differences
# within `tol` counted as equal: p_nonincreasing (the effect never rises from one dose to the next higher; a flat profile
# counts), p_increasing (it rises strictly at every step), p_peak_at_<lowest dose> (the lowest dose is strictly the largest),
# p_flat (all equal; part of p_nonincreasing) and p_other = 1 - p_nonincreasing - p_increasing (any other profile, e.g. a
# peak at 3 mg). These are probabilities of the TRUE, noise-free ordering (ruling R28). The draws x doses effects are
# attr(, "effects").
uab_ordering <- function(fit, hyp, cache, doses = c(1.5, 3, 4.5, 6), day, n_draws = 1000, map = lapply, block = 100L,
                         tol = UAB_TIE_TOL) {
  if (!identical(fit$hyp, hyp)) stop("uab_ordering: the posterior is ", fit$hyp, ", not ", hyp, call. = FALSE)
  if (length(doses) < 2 || is.unsorted(doses, strictly = TRUE)) stop("uab_ordering: doses must be at least two, increasing", call. = FALSE)
  miss <- setdiff(as.character(doses), names(cache))
  if (length(miss)) stop("uab_ordering: the exposure cache has no profile for ", paste0(miss, " mg", collapse = ", "), call. = FALSE)
  f <- thin_fit(fit, n_draws)
  blocks <- split(seq_len(n_draws), ceiling(seq_len(n_draws) / block))
  tasks <- lapply(unname(blocks), function(b) list(hyp = hyp, fixed = f$fixed, draws = f$draws[b, , drop = FALSE], doses = doses,
                                                   day = day, cache = cache[as.character(doses)]))
  E <- do.call(rbind, map(tasks, uab_effects_task))
  dE <- E[, -1, drop = FALSE] - E[, -ncol(E), drop = FALSE]
  noninc <- apply(dE <= tol, 1, all); inc <- apply(dE > tol, 1, all)              # disjoint: no step is both <= tol and > tol
  out <- data.frame(hypothesis = hyp, p_nonincreasing = mean(noninc), p_increasing = mean(inc),
                    p_peak = mean(E[, 1] > apply(E[, -1, drop = FALSE], 1, max) + tol),
                    p_flat = mean(apply(E, 1, function(e) max(e) - min(e) <= tol)), p_other = mean(!noninc & !inc),
                    n_draws = n_draws, stringsAsFactors = FALSE)
  names(out)[names(out) == "p_peak"] <- paste0("p_peak_at_", format(doses[1]))
  structure(out, effects = E)
}

# ---- inputs: the two reference scenarios ----
# Script 16's inputs for the reference (the primary pass: output/results, the exposure cache and binding parameters of the stage
# in binding_stage.txt) and the co-reference (its pass, output/results/scenario_<id>/, with the exposure cache and binding
# parameters of 03b's folder output/results/scenarios/<id>/). Reuses evidence_scenario_inputs() (posteriors H0, H1, H3, test
# files, cache; exactly one co-reference), scenario_pk_fits() (both PK fits, each checked to have the dose model its name
# claims) and scenario_pass_inputs() (the co-reference's binding parameters against the grid: id, PK structure and file,
# kpuu_BN). The reference's binding parameters must carry the grid's reference kpuu_BN (ruling R11). Stops naming any missing
# file; never falls back to another scenario's files. Each scenario's `files` are the files the script reads for it.
prospective_scenario_inputs <- function(root, grid = read_scenario_grid(root, "script 16")) {
  what <- "script 16"; res <- results_dir(root)
  ev <- evidence_scenario_inputs(root, grid, what)
  pk <- lapply(scenario_pk_fits(res), `[[`, "par")
  lapply(ev, function(s) {
    i <- match(s$id, grid$id); pk_file <- file.path(res, SCENARIO_PK_FILES[[s$pk_structure]])
    if (s$role == "reference") {
      stage_file <- file.path(res, "binding_stage.txt")
      bp_file <- file.path(res, sprintf("binding_params_%s.rds", readLines(stage_file, warn = FALSE)[1]))
      if (!file.exists(bp_file)) stop(what, ": missing input ", bp_file, call. = FALSE)
      bp <- readRDS(bp_file); k <- scenario_guard_kpuu(bp)
      if (!isTRUE(all.equal(k, grid$kpuu_BN[i])))
        stop(sprintf(paste("%s: the reference scenario %s has kpuu_BN %s in scenario_grid.csv, but %s has kpuu_BN %s (a file",
                           "without kpuu_BN means 1), so the primary pass is not the reference scenario (ruling R11)"),
                     what, s$id, format(grid$kpuu_BN[i]), bp_file, format(k)), call. = FALSE)
    } else {
      inp <- scenario_pass_inputs(root, s$id, grid)
      stage_file <- inp$stage_file; bp_file <- inp$files[["binding_params_J.rds"]]; bp <- readRDS(bp_file)
    }
    om <- file.path(s$dir, "omegas.csv")
    if (!file.exists(om)) stop(what, ": missing input ", om, " (script 05 of the ", s$role, " scenario's pass)", call. = FALSE)
    files <- c(stats::setNames(file.path(s$dir, sprintf("posterior_%s.rds", names(EVIDENCE_CLASSES))),
                               sprintf("posterior_%s", names(EVIDENCE_CLASSES))),
               omegas = om, test_predictions = file.path(s$dir, "test_predictions.csv"), exposure_cache = s$cache_file,
               binding_params = bp_file, binding_stage = stage_file, pk_fit = pk_file)
    c(s, list(bp = bp, bp_file = bp_file, pkp = pk[[s$pk_structure]], pk_file = pk_file, omegas_file = om, files = files))
  })
}

# The PK fit and binding parameters that the UQ simulation uses reproduce the scenario's exposure cache, which the posteriors
# were fitted with: the largest absolute difference in occupancy between the cached profile at `dose` and exposure_profile()
# at the cache's own certified dose count (0 when they belong together). exposure_profile()'s "not at steady state" warning is
# muffled: other parameters need another dose count, and the difference returned already reports the mismatch.
prospective_cache_check <- function(cache, pkp, bp, dose = 4.5) {
  n <- design_cache_n_doses(cache, dose)
  p <- withCallingHandlers(exposure_profile(dose, pkp, bp, n_doses = n, max_doses = n), warning = function(w)
    if (grepl("not at steady state", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning"))
  max(abs(p$RO - cache[[as.character(dose)]]$RO))
}

# ---- the README's sections, built from the objects they describe ----
prospective_design_md <- function(design, base, uab, scen, n_per_seq, n_draws, seed, uab_day, root = v5_root(), tol = UAB_TIE_TOL) {
  rel <- function(p) manifest_rel_path(p, root)
  asm <- design$assessments; pw <- attr(design, "primary_week")
  win <- function(wk) { d <- asm$day[asm$label == paste0("wk", wk)]; sprintf("days %g-%g", d - asm$window_days[1] + 1, d) }
  scen_rows <- vapply(scen, function(s) sprintf("| %s | %s | %s | %s | `%s` | `%s` | `%s` | `%s` |", s$id, s$role, s$pk_structure,
    format(s$kpuu_BN), rel(s$dir), rel(s$cache_file), rel(s$bp_file), rel(s$pk_file)), "")
  c("## Designs and assumptions", "",
    sprintf("### UQ: %s (fibromyalgia; registry record retrieved %s)", attr(design, "registry_id"), attr(design, "retrieved")),
    sprintf(paste("- **Design** (`data/prospective/uq_actrn12623000172606.csv`, curated from the ANZCTR record): a double-blind,",
                  "two-sequence crossover over %g weeks without washout. LDN period: %s. Placebo period: %g days, placed first or last.",
                  "Pain: average pain over the last 7 days (0-10) at weeks %s; week %g is the primary time point; target n %s."),
            max(UQ_WEEKS), schedule_text(attr(design, "ldn_schedule"), attr(design, "ldn_days")), attr(design, "placebo_days"),
            paste(UQ_WEEKS, collapse = ", "), pw, format(attr(design, "target_n"))),
    sprintf(paste("- **Sequences as simulated** (day 0 = the first capsule; schedule = start day:mg): `ldn_first` `%s` and",
                  "`ldn_last` `%s`. The sequence labels are ours: the registry does not say which group takes placebo first."),
            design$ldn_first$schedule, design$ldn_last$schedule),
    sprintf(paste("- **Visits.** The week-k assessment is the mean of the 7 daily pain values ending on day 7k (week 6: %s; week",
                  "12: %s), where the simulator's day d is the pain state after d days of capsules; the week-0 assessment is the",
                  "pre-dose baseline. Each assessment adds N(0, sd_res^2 / 7) measurement noise."), win(6), win(12)),
    sprintf(paste("- **Baseline:** mean %.3f (0-10), the baseline mean of the dose-ordering design of script 13",
                  "(design_baseline(): the n-weighted mean of the FINAL and INNOVA arms' baselines); SD %.3f, the pooled within-arm",
                  "SD of the same arms' baseline SDs (design_baseline_sd(), added for this prediction; script 13 uses no SD).",
                  "Both from the primary held-out rows of data/test/trials_test.csv (FINAL day 84, INNOVA day 90). Bounds [%g, %g]:",
                  "%s. The parent normal is moment-matched so that the truncated distribution has this mean and SD."),
            base$mean, base$sd, base$bounds[1], base$bounds[2], base$bounds_source),
    sprintf(paste("- **Per posterior draw** (%d draws per class, evenly spaced over the training posterior's rows, as",
                  "predict_trial() thins them): a new-trial placebo ceiling pmax = inv_logit(mu_p + N(0, tau^2)), as in",
                  "predict_trial(); one trial-level model-structure residual (z sigma_rel), shared by both sequences and added to",
                  "the relative pain of every post-baseline assessment, as predict_trial() adds it to every arm; %s participants",
                  "per sequence, each with one baseline, placebo ceiling and Emax that persist across both periods, with the",
                  "class's omega_p, omega_e and sd_res (omegas.csv of the scenario's pass); exposure from one continuous PK and",
                  "binding simulation of each sequence's schedule (time_resolved_profiles(), computed once per sequence and",
                  "scenario). Random numbers: one L'Ecuyer stream per draw (task_seeds(%d)), the same for every class, scenario",
                  "and n."), n_draws, paste(n_per_seq, collapse = " or "), seed),
    paste("- **Posteriors:** the training posteriors of each scenario's pass, the posteriors scored on the held-out trials,",
          "not reweighted by the held-out results; this trial is scored on the same footing as FINAL and INNOVA."),
    "",
    sprintf("### UAB: %s (ME/CFS; registry record retrieved %s)", uab$registry_id, uab$retrieved),
    sprintf(paste("- **UAB is a trial in myalgic encephalomyelitis/chronic fatigue syndrome (ME/CFS) with a fatigue endpoint**",
                  "(%s). This deposit makes a mechanism-level dose-ordering prediction from a fibromyalgia pain model: it predicts",
                  "only the ORDER of the drug effect across the registered doses (%s mg), not its size on a fatigue scale."),
            uab$primary_endpoint, paste(uab$doses, collapse = ", ")),
    sprintf(paste("- The dose order and the time at each dose are not registered (`data/prospective/uab_nct07285473.csv`), so",
                  "each dose is predicted at steady state: once-daily dosing on the dose's steady-state exposure profile (the",
                  "scenario's exposure cache) from day 0, with the effect read at day %g, the primary held-out endpoint day."), uab_day),
    paste("- **Effect** = the drug-only effect 1 - S(day), without the placebo term. In the model pain = baseline x S x (1 - placebo",
          "response), so the ordering of the doses depends neither on the baseline nor on the placebo response: the prediction",
          "is endpoint-agnostic within the proportional model, which is what carries it from pain to fatigue (an assumption)."),
    paste("- **The probabilities refer to the TRUE, noise-free ordering** of the drug-only effect at steady state, over the",
          "posterior draws; they are not probabilities of the ordering the trial will observe."),
    paste("- **Descriptive, formally UNSCORED.** The UAB ordering is deposited as a description of what each class implies and is",
          "not scored: the trial has a single group, so every dose comparison is within patients over time; the dose order is not",
          "registered, so dose is confounded with time; and its endpoint is fatigue, which this pain model does not predict."),
    sprintf(paste("- **Categories** (`uab_ordering.csv`), per posterior draw, with differences within %g counted as equal:"), tol),
    "  - `p_nonincreasing`: the effect never rises from one dose to the next higher dose. It INCLUDES flat profiles.",
    "  - `p_increasing`: the effect rises at every step.",
    sprintf("  - `p_peak_at_%s`: %g mg has a strictly larger effect than every other dose (such a profile counts in `p_nonincreasing` or in `p_other`).",
            format(uab$doses[1]), uab$doses[1]),
    "  - `p_flat`: all doses have the same effect (part of `p_nonincreasing`).",
    "  - `p_other` = 1 - `p_nonincreasing` - `p_increasing`: any other profile, e.g. a peak at 3 mg.",
    sprintf("  - Design D12's predictions: H1 %s; H3 %s; null %s.", UAB_D12_PREDICTION[["H1"]], UAB_D12_PREDICTION[["H3"]],
            UAB_D12_PREDICTION[["null"]]),
    "",
    "### Estimands and signs (UQ)", "",
    "| estimand | role in the scoring rule | definition |", "|---|---|---|",
    sprintf("| `%s` | %s | %s |", UQ_ESTIMANDS, UQ_ESTIMAND_ROLES[UQ_ESTIMANDS], UQ_ESTIMAND_DEFINITIONS[UQ_ESTIMANDS]),
    "",
    paste("- Between-sequence differences are LDN-last minus LDN-first, fixed by the sequence labels. Changes from baseline are",
          "week-k minus week-0 pain. All estimands of one simulated trial come from the same participants."),
    "- **Columns of `uq_predictions.csv`** (one row per scenario, class, estimand and `n_per_seq`):",
    paste("  - `pred_mean`, `pred_sd`: mean and SD of the posterior predictive distribution of the OBSERVED estimand in a trial",
          "with `n_per_seq` participants per sequence (model draws plus that trial's sampling noise). The scoring rule uses them."),
    "  - `pred_q05`, `pred_q25`, `pred_q50`, `pred_q75`, `pred_q95`: quantiles of the same predictive distribution.",
    paste("  - `pred_skewness`, `pred_excess_kurtosis`: its moment skewness (m3 / m2^(3/2)) and excess kurtosis (m4 / m2^2 - 3),",
          "both 0 for a normal: how far the normal density of the scoring rule holds."),
    "  - `estimand_role`: primary, primary_if_level_difference_unreported or secondary (see the scoring rule).",
    paste("  - No interval for the TRUE value of an estimand is deposited: every pred_ column describes the OBSERVED estimand, so",
          "the paired true_/pred_ intervals of this project's held-out test files have no counterpart here."),
    "- `uq_predictive_draws.csv` holds the draws behind these summaries, as supporting data; the scoring rule does not use them.",
    paste("- Under H1 the drug term is Emax x adaptation x (free receptor fraction)^gamma. After LDN stops, occupancy falls through",
          "the partial range while the adaptation decays at its own rate, so H1 can predict LESS pain in the weeks after stopping",
          "than on 4.5 mg (high occupancy, few free receptors): a positive week-12 difference. How large depends on the",
          "adaptation rate; the class rows of `uq_predictions.csv` give the predicted distribution."),
    "",
    "### Classes and scenarios", "",
    paste("- **Classes:** null (H0), H1 (MOR blockade with adaptation) and H3 (opioid growth factor receptor). H2 (TLR4 at its",
          "measured potency) predicts what H0 predicts and is merged into the null class, so it is not predicted separately."),
    "- **Scenarios** (`output/results/scenario_grid.csv`; paths relative to the model root):", "",
    "| scenario | role | PK structure | kpuu_BN | posteriors and omegas | exposure cache | binding parameters | PK fit |",
    "|---|---|---|---|---|---|---|---|", scen_rows)
}

# Result tables for the README: the primary and week-6 between-sequence estimands at the largest n per sequence (median and
# 90% range of the predictive distribution, with its SD and skewness) and the UAB ordering probabilities, per scenario and class.
prospective_summary_md <- function(preds, ordering) {
  n <- max(preds$n_per_seq); p <- preds[preds$n_per_seq == n, , drop = FALSE]
  est <- c(UQ_PRIMARY_ESTIMAND, UQ_PRIMARY_FALLBACK, "wk6_between_seq")
  keys <- unique(p[, c("scenario", "scenario_role", "class")])
  cell <- function(k, e) { r <- p[p$scenario == keys$scenario[k] & p$class == keys$class[k] & p$estimand == e, , drop = FALSE]
    sprintf("%.2f [%.2f, %.2f]; SD %.2f; skew %.2f", r$pred_q50, r$pred_q05, r$pred_q95, r$pred_sd, r$pred_skewness) }
  md_row <- function(...) paste("|", paste(c(...), collapse = " | "), "|")
  pk <- grep("^p_peak_at_", names(ordering), value = TRUE)
  c(sprintf(paste("## Predictions at a glance (UQ: %d participants per sequence; pred_q50 [pred_q05, pred_q95], pred_sd and",
                  "pred_skewness of the predictive distribution of the observed estimand)"), n), "",
    md_row("scenario (role)", "class", sprintf("`%s`", est)), md_row(rep("---", 2 + length(est))),
    vapply(seq_len(nrow(keys)), function(k) md_row(sprintf("%s (%s)", keys$scenario[k], keys$scenario_role[k]), keys$class[k],
                                                 vapply(est, function(e) cell(k, e), "")), ""),
    "", "UAB ordering (posterior probabilities of the true ordering; descriptive, unscored):", "",
    md_row("scenario (role)", "class", "P(non-increasing)", "P(increasing)", sprintf("P(peak at %s mg)", sub("^p_peak_at_", "", pk)),
           "P(flat)", "P(other)"), md_row(rep("---", 7)),
    vapply(seq_len(nrow(ordering)), function(i) with(ordering[i, ], md_row(sprintf("%s (%s)", scenario, scenario_role), class,
      sprintf("%.3f", p_nonincreasing), sprintf("%.3f", p_increasing), sprintf("%.3f", ordering[[pk]][i]), sprintf("%.3f", p_flat),
      sprintf("%.3f", p_other))), ""),
    "", "All numbers, every estimand and both n per sequence: `uq_predictions.csv` and `uab_ordering.csv`.")
}

# The scoring rule fixed in the deposit (design D12, ruling R28); uq_score() implements it.
prospective_scoring_rule_md <- function(n_per_seq) {
  n <- sort(n_per_seq, decreasing = TRUE)
  sec <- UQ_ESTIMANDS[UQ_ESTIMAND_ROLES == "secondary"]
  c("## Scoring rule (fixed in this deposit, before either trial reports)", "",
    paste("The rule scores the UQ trial (ACTRN12623000172606) only. The UAB ordering is deposited as descriptive and is formally",
          "unscored (see the UAB section). `uq_score()` in `R/prospective.R` at the commit below implements this rule."), "",
    paste("1. **Mapping.** Map the trial's two allocation groups onto `ldn_first` (LDN, then placebo) and `ldn_last` (placebo,",
          "then LDN) by the order in which each group received LDN. Express each reported between-group difference as LDN-last",
          "minus LDN-first and each change from baseline as week-k minus week-0 pain, on the 0-10 scale of the registered item."),
    sprintf(paste("2. **Primary estimand.** `%s`: the unadjusted difference in week-12 mean pain, LDN-last minus LDN-first, which",
                  "matches the registered analysis (between-group differences in measurements, Student t-test). If the trial",
                  "reports only the unadjusted difference in CHANGE from baseline at week 12, score `%s` (LDN-last change minus",
                  "LDN-first change, deposited per draw from the same simulated trials) instead. Covariate-adjusted estimates",
                  "(e.g. adjusted for baseline) are not scored. Precedence: the unadjusted level difference; else the unadjusted",
                  "change difference; else the primary is unscored. `%s` is scored only in this fallback role."),
            UQ_PRIMARY_ESTIMAND, UQ_PRIMARY_FALLBACK, UQ_PRIMARY_FALLBACK),
    sprintf(paste("3. **Secondary estimands:** %s. Each reported one is scored and reported on its own; secondary scores are",
                  "never combined with each other or with the primary, because all estimands come from the same participants",
                  "and are correlated."), paste0("`", sec, "`", collapse = ", ")),
    sprintf(paste("4. **n.** For each estimand, n = the mean number of participants analyzed per sequence FOR THAT ESTIMAND,",
                  "matched to the nearest deposited `n_per_seq` (%s; a tie goes to %d)."), paste(rev(n), collapse = " or "), n[1]),
    paste("5. **Density.** With y the reported value and `pred_mean`, `pred_sd` from `uq_predictions.csv` for that class,",
          "scenario, estimand and n: lpd = log N(y; pred_mean, pred_sd) = -log(pred_sd) - log(2 pi) / 2 - (y - pred_mean)^2 /",
          "(2 pred_sd^2). In R: `lpd <- dnorm(y, pred_mean, pred_sd, log = TRUE)`. `pred_skewness` and `pred_excess_kurtosis`",
          "show how far this normal approximation holds; the draws in `uq_predictive_draws.csv` are supporting data only."),
    paste("6. **Primary likelihood ratios.** For classes a and b (null, H1, H3), LR(a:b) = exp(lpd_a - lpd_b), computed per",
          "scenario (reference and co-reference separately) from the PRIMARY estimand alone; above 1 favors class a."),
    paste("7. **Unreported estimands.** An unreported estimand is unscored. If neither unadjusted primary difference is reported,",
          "no primary likelihood ratio is computed and the trial is recorded as unscored on its primary; secondary scores are then",
          "still reported one by one, and they never stand in for the primary."),
    paste("8. **Classes.** null = H0; H2 (TLR4 at its measured potency) predicts what H0 predicts and is merged into the null class."))
}

# ---- the bundle ----
# Runs git in `root`; NULL when git is not installed or the call errors (a failed command keeps its "status" attribute).
git_output <- function(root, args, git = Sys.which("git")) {
  if (!nzchar(git)) return(NULL)
  tryCatch(suppressWarnings(system2(git, c("-C", shQuote(root), args), stdout = TRUE, stderr = FALSE)), error = function(e) NULL)
}

# The code commit of `root` (git rev-parse HEAD) and whether R/, scripts/ or data/ had uncommitted changes (TRUE/FALSE; NA when
# git status fails). Without git, or outside a git repository, the commit is "unknown" (dirty NA). Each fallback warns.
# `run` (one character vector of git arguments -> git_output()) is replaceable for tests.
prospective_git_state <- function(root = v5_root(), run = function(args) git_output(root, args)) {
  ok <- function(x) !is.null(x) && is.null(attr(x, "status"))
  h <- run(c("rev-parse", "HEAD"))
  if (!ok(h) || length(h) != 1 || !grepl("^[0-9a-f]{40}$", h)) {
    warning("prospective bundle: git is unavailable or ", root, " is not a git repository; the code commit is recorded as 'unknown'",
            call. = FALSE)
    return(list(commit = "unknown", dirty = NA))
  }
  st <- run(c("status", "--porcelain", "--", "R", "scripts", "data"))
  if (!ok(st)) {
    warning("prospective bundle: git status failed in ", root, "; whether R/, scripts/ or data/ had uncommitted changes is recorded as unknown",
            call. = FALSE)
    return(list(commit = h, dirty = NA))
  }
  list(commit = h, dirty = length(st) > 0)
}

# Exactly the files write_prospective_bundle() writes; it writes no other.
PROSPECTIVE_FILES <- c(
  "README.md" = "this protocol: designs, assumptions, estimands and signs, the scoring rule and provenance",
  "uq_predictions.csv" = paste("UQ: per scenario, class, estimand and n per sequence, the posterior predictive distribution of the",
                               "OBSERVED estimand (pred_mean, pred_sd, pred_q05-pred_q95, pred_skewness, pred_excess_kurtosis)"),
  "uq_predictive_draws.csv" = "UQ: the predictive draws behind those summaries (one row per scenario, class, n per sequence and draw); supporting data, not used by the scoring rule",
  "uab_ordering.csv" = "UAB: per scenario and class, the posterior probabilities of each category of the true ordering (descriptive, unscored)",
  "inputs_sha256.csv" = "every input file read, relative to the model root, with its SHA-256 and where the hash comes from",
  "sessionInfo.txt" = "the R session that wrote the bundle")

# Writes the bundle to `dir`: README.md (the design, summary and scoring-rule sections passed in, the statement that the authors
# have no access to unblinded data, the code commit and the file list), the three CSVs, inputs_sha256.csv and sessionInfo.txt.
#   inputs:      named vector of files (names = roles), hashed now with sha_file();
#   test_inputs: named vector of test-data files, NOT re-read: their hash is the freeze manifest's stage-T pin
#                (test_pin_sha256(); stops if a file has no pin).
# Paths are stored relative to `root`. Directory rule: `dir` must be absent, empty or hold only a previous bundle (files named in
# PROSPECTIVE_FILES), which is removed first; anything else stops the call. Every input is checked before anything is removed.
write_prospective_bundle <- function(dir = "output/prospective", preds, ordering, scoring_rule_md, inputs, draws,
                                     design_md = character(0), summary_md = character(0), root = v5_root(),
                                     git = prospective_git_state(root), test_inputs = character(0), manifest = manifest_path()) {
  all_in <- c(inputs, test_inputs)
  if (is.null(names(all_in)) || any(!nzchar(names(all_in)))) stop("write_prospective_bundle: inputs need role names", call. = FALSE)
  miss <- all_in[!file.exists(all_in)]
  if (length(miss)) stop("write_prospective_bundle: missing input file(s): ", paste(miss, collapse = ", "), call. = FALSE)
  sha <- data.frame(file = vapply(all_in, manifest_rel_path, "", root = root, USE.NAMES = FALSE), role = names(all_in),
                    sha256 = c(vapply(inputs, sha_file, "", USE.NAMES = FALSE),
                               vapply(test_inputs, test_pin_sha256, "", manifest = manifest, USE.NAMES = FALSE)),
                    bytes = unname(file.size(all_in)),
                    hash_source = rep(c("sha256 of the file when the bundle was written", "freeze manifest stage-T pin (not re-read)"),
                                      c(length(inputs), length(test_inputs))), stringsAsFactors = FALSE)
  if (dir.exists(dir)) {
    have <- list.files(dir, all.files = TRUE, no.. = TRUE)
    other <- setdiff(have, names(PROSPECTIVE_FILES))
    if (length(other))
      stop("write_prospective_bundle: ", dir, " holds ", paste(other, collapse = ", "), ", which is not part of a previous bundle; ",
           "the bundle is written only into an absent or empty directory or over its own previous bundle", call. = FALSE)
    unlink(file.path(dir, have))
  }
  commit <- if (identical(git$commit, "unknown"))
    "Code commit: unknown (git was not available or the model root is not a git repository)." else
    c(sprintf("Code commit: `%s` (git rev-parse HEAD of the model repository when this bundle was written).", git$commit),
      if (isTRUE(git$dirty)) paste("WARNING: R/, scripts/ or data/ had uncommitted changes when this bundle was written, so the",
                                   "commit alone does not reproduce it."),
      if (is.na(git$dirty)) paste("WARNING: whether R/, scripts/ or data/ had uncommitted changes could not be determined (git",
                                  "status failed)."))
  readme <- c("# Prospective predictions for ACTRN12623000172606 (UQ) and NCT07285473 (UAB)", "",
    sprintf("Written by scripts/16_prospective_predictions.R on %s (R5 design D12).", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
    "**The authors have no access to unblinded data from either trial.**", "",
    design_md, "", summary_md, "", scoring_rule_md, "",
    "## Provenance", "", paste("-", commit),
    paste("- Input files and their SHA-256: `inputs_sha256.csv` (paths relative to the model root). Test data are not re-read:",
          "their hash is the pin the freeze manifest recorded when the pipeline first read them (column `hash_source`)."),
    "- R session: `sessionInfo.txt`.", "",
    "## Files", "", sprintf("- `%s`: %s.", names(PROSPECTIVE_FILES), PROSPECTIVE_FILES))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(preds, file.path(dir, "uq_predictions.csv"), row.names = FALSE)
  utils::write.csv(draws, file.path(dir, "uq_predictive_draws.csv"), row.names = FALSE)
  utils::write.csv(ordering, file.path(dir, "uab_ordering.csv"), row.names = FALSE)
  utils::write.csv(sha, file.path(dir, "inputs_sha256.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(dir, "sessionInfo.txt"))
  writeLines(readme, file.path(dir, "README.md"))
  invisible(dir)
}
