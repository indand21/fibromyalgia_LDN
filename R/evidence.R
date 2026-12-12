# R5 design D5, D6 and D11 (script 13, a report step): the held-out evidence re-expressed as likelihood ratios and pseudo-BMA
# weights, the provenance of every analysis variant (ruling R18), a model-recovery design analysis and a dose-ordering design
# proposal. Script 13 computes each for both reference scenarios (scenario_grid.csv: is_reference and is_coreference).
#
# Classes (D5): H2, TLR4 at its measured potency, predicts what H0 predicts, so it is merged into the null class, which H0
# represents. The classes are null (H0), H1 and H3. Every contrast is LDN minus placebo, so a negative value is a benefit.

EVIDENCE_HYPS <- c("H0", "H1", "H2", "H3")
EVIDENCE_CLASSES <- c(H0 = "null", H1 = "H1", H3 = "H3")
PRIMARY_TRIALS <- c("final", "innova")
PROVENANCE_LABELS <- c("pre-specified", "post hoc", "added at review (2026-11)")

# ---- D5: likelihood ratios and pseudo-BMA weights ----
# LR_ab = exp(elpd_a - elpd_b) for every pair a < b of the named hypotheses in `elpd` ("H0:H1", ...), in total and per trial.
# per_trial: data.frame(hypothesis, trial, lpd) of the primary endpoints (test_predictions.csv, endpoint diff_nrs, role
# primary). Each hypothesis's FINAL and INNOVA lpd must add up to its elpd. Without per_trial, lr_final and lr_innova are NA.
lr_table <- function(elpd, per_trial = NULL) {
  h <- names(elpd)
  if (is.null(h) || any(!nzchar(h)) || anyDuplicated(h)) stop("lr_table: elpd must be a named vector (H0, H1, ...)", call. = FALSE)
  lp <- matrix(NA_real_, length(h), length(PRIMARY_TRIALS), dimnames = list(h, PRIMARY_TRIALS))
  if (!is.null(per_trial)) {
    tr <- tolower(per_trial$trial)
    for (x in h) for (t in PRIMARY_TRIALS) {
      v <- per_trial$lpd[per_trial$hypothesis == x & tr == t]
      if (length(v) != 1 || !is.finite(v))
        stop("lr_table: need one finite primary lpd for ", x, " in ", t, " (found ", length(v), ")", call. = FALSE)
      lp[x, t] <- v
    }
    bad <- abs(rowSums(lp) - elpd) > 1e-6
    if (any(bad)) stop("lr_table: the per-trial lpd do not add up to the elpd for ", paste(h[bad], collapse = ", "), call. = FALSE)
  }
  a <- utils::combn(h, 2)[1, ]; b <- utils::combn(h, 2)[2, ]
  data.frame(contrast = paste(a, b, sep = ":"), lr_total = unname(exp(elpd[a] - elpd[b])),
             lr_final = unname(exp(lp[a, "final"] - lp[b, "final"])), lr_innova = unname(exp(lp[a, "innova"] - lp[b, "innova"])),
             stringsAsFactors = FALSE)
}

# Pseudo-BMA weights (D5): exp(elpd) normalized over equally weighted classes, each represented by ONE hypothesis. H2 joins
# the null class by being left out (its elpd is H0's within Monte Carlo error).
pseudo_bma <- function(elpd, classes = list(null = "H0", H1 = "H1", H3 = "H3")) {
  m <- vapply(names(classes), function(k) {
    x <- classes[[k]]
    if (length(x) != 1) stop("pseudo_bma: class ", k, " must name one hypothesis (a duplicate joins a class by being left out)", call. = FALSE)
    if (!x %in% names(elpd)) stop("pseudo_bma: no elpd for ", x, call. = FALSE)
    elpd[[x]] }, 0)
  w <- exp(m - max(m))
  w / sum(w)
}

# ---- the primary held-out design of script 06 (FINAL d84, INNOVA d90), for new simulations ----
# Per trial: the observation and its SE exactly as script 06 scored them (test_predictions.csv, its primary diff_nrs rows;
# never re-derived) and the change_nrs arm rows of trials_test.csv on that day, which predict_trial() simulates (LDN arm
# first, placebo second: the predicted difference is column 1 minus column 2). The rows keep baseline_sd when the file has
# it (design_baseline_sd()).
heldout_primary_design <- function(tp, tt) {
  pr <- tp[tp$endpoint == "diff_nrs" & tp$role == "primary", , drop = FALSE]
  tr <- tolower(pr$trial)
  obs <- do.call(rbind, lapply(PRIMARY_TRIALS, function(t) {
    x <- unique(pr[tr == t, c("day", "observed", "obs_se"), drop = FALSE])
    if (nrow(x) != 1 || !all(is.finite(unlist(x))) || x$obs_se <= 0)
      stop("heldout_primary_design: trial ", t, " needs one primary diff_nrs row (day, observed, obs_se > 0) shared by every ",
           "hypothesis in test_predictions.csv (found ", nrow(x), " distinct)", call. = FALSE)
    data.frame(trial = t, day = x$day, obs = x$observed, se = x$obs_se, stringsAsFactors = FALSE)
  }))
  rows <- lapply(stats::setNames(nm = PRIMARY_TRIALS), function(t) {
    a <- tt[tolower(tt$trial) == t & tt$day == obs$day[obs$trial == t] & tt$endpoint == "change_nrs", , drop = FALSE]
    if (sum(a$arm == "placebo") != 1 || sum(a$arm != "placebo") != 1)
      stop("heldout_primary_design: trial ", t, " day ", obs$day[obs$trial == t], " needs one LDN and one placebo change_nrs ",
           "row in trials_test.csv (found ", nrow(a), ")", call. = FALSE)
    if (any(!is.finite(a$baseline_nrs) | !is.finite(a$n)))
      stop("heldout_primary_design: trial ", t, " arm rows need a baseline_nrs and an n", call. = FALSE)
    keep <- c("trial", "arm", "schedule", "day", "baseline_nrs", "n", if ("baseline_sd" %in% names(a)) "baseline_sd")
    a <- a[order(a$arm == "placebo"), keep, drop = FALSE]                     # a missing base column is an error
    rownames(a) <- NULL
    a
  })
  list(obs = obs, rows = rows)
}

# D11: the individual SD of change implied by FINAL and INNOVA. A trial's difference SE is SD * sqrt(1/n_ldn + 1/n_pbo), so
# SD_t = se_t / sqrt(1/n_ldn + 1/n_pbo); the trials are pooled with n_ldn + n_pbo - 2 degrees of freedom each.
pooled_sd_change <- function(design) {
  sd_t <- vapply(PRIMARY_TRIALS, function(t) design$obs$se[design$obs$trial == t] / sqrt(sum(1 / design$rows[[t]]$n)), 0)
  df <- vapply(PRIMARY_TRIALS, function(t) sum(design$rows[[t]]$n) - 2, 0)
  structure(sqrt(sum(df * sd_t^2) / sum(df)), by_trial = sd_t)
}

# The design's baseline pain: the n-weighted mean baseline of the FINAL and INNOVA arms.
design_baseline <- function(design) {
  a <- do.call(rbind, design$rows)
  sum(a$n * a$baseline_nrs) / sum(a$n)
}

# Its spread (script 16's UQ baseline, ruling R26): the pooled within-arm SD of the same arms' baseline_sd,
# sqrt(sum((n - 1) sd^2) / sum(n - 1)).
design_baseline_sd <- function(design) {
  a <- do.call(rbind, design$rows)
  if (is.null(a$baseline_sd) || any(!is.finite(a$baseline_sd)))
    stop("design_baseline_sd: every FINAL and INNOVA arm row needs a finite baseline_sd (trials_test.csv)", call. = FALSE)
  sqrt(sum((a$n - 1) * a$baseline_sd^2) / sum(a$n - 1))
}

# ---- prediction machinery: predict_trial() itself, in reproducible blocks ----
# The integer seed of one stream (a family of predictions for one trial); block b of the stream uses stream * 1000 + b.
# Distinct for every family and trial (1-9) and block (1-999) of one base seed; a base seed up to 21473 keeps every block seed
# below 2^31.
stream_seed <- function(seed, family, trial) {
  if (seed < 1 || seed > 21473 || family > 9 || trial > 9) stop("stream_seed: seed outside 1-21473 or family/trial above 9", call. = FALSE)
  as.integer(seed) * 100L + as.integer(family) * 10L + as.integer(trial)
}

# One block: predict_trial() on exactly the block's posterior rows (n_draws = the number of rows, so it uses each once, in
# order), with its own seed under a pinned Mersenne-Twister stream (with_mt_seed). Per draw that is a new-trial placebo
# ceiling and ONE trial-level model-structure residual shared by the arms. Returns a draws x arms matrix.
predict_block_task <- function(task) {
  n <- nrow(task$fit$draws)
  p <- with_mt_seed(task$seed, predict_trial(task$fit, task$rows, task$cache, n_draws = n, seed = task$seed))
  matrix(p$pred, nrow = n)
}

# Several prediction jobs, each list(fit, draw_rows, rows, seed): the rows `rows` (the arms of one new trial) predicted for the
# posterior rows `draw_rows`, in blocks of `block` draws sent through `map` (lapply, or a cluster map
# function(X, FUN) parallel::parLapplyLB(cl, X, FUN)). A repeated draw row gets its own trial-level draws. The numbers depend
# only on the seeds and the block size, never on the worker or on the scheduling. Returns one draws x arms matrix per job.
predict_jobs <- function(jobs, cache, map = lapply, block = 500L) {
  tasks <- list(); owner <- integer(0)
  for (j in seq_along(jobs)) {
    jb <- jobs[[j]]; f <- jb$fit
    blocks <- split(seq_along(jb$draw_rows), ceiling(seq_along(jb$draw_rows) / block))
    if (length(blocks) > 999L) stop("predict_jobs: more than 999 blocks in one job; raise `block`", call. = FALSE)
    for (b in seq_along(blocks))
      tasks[[length(tasks) + 1L]] <- list(fit = list(hyp = f$hyp, fixed = f$fixed, draws = f$draws[jb$draw_rows[blocks[[b]]], , drop = FALSE]),
                                          rows = jb$rows, cache = cache, seed = jb$seed * 1000L + b)
    owner <- c(owner, rep(j, length(blocks)))
  }
  res <- map(tasks, predict_block_task)
  lapply(seq_along(jobs), function(j) do.call(rbind, res[owner == j]))
}

# ---- scoring helpers ----
row_logsumexp <- function(d) {
  m <- d[cbind(seq_len(nrow(d)), max.col(d, ties.method = "first"))]
  m + log(rowSums(exp(d - m)))
}

# lpd_normal() for many observations at once: log mean_s N(y_i; draws_s, se) for every y_i (with weights w: the weighted
# mixture), in chunks of rows so the y x draws matrix stays small.
lpd_normal_vec <- function(y, draws, se, w = NULL, chunk = max(1L, floor(4e6 / length(draws)))) {
  lw <- if (is.null(w)) rep(-log(length(draws)), length(draws)) else log(w / sum(w))
  if (length(lw) != length(draws)) stop("lpd_normal_vec: w needs one weight per draw", call. = FALSE)
  out <- numeric(length(y))
  for (st in seq(1L, length(y), by = chunk)) {
    i <- st:min(length(y), st + chunk - 1L)
    d <- stats::dnorm(outer(y[i], draws, "-"), 0, se, log = TRUE) + rep(lw, each = length(i))
    out[i] <- row_logsumexp(d)
  }
  out
}

# The best-scoring column of each row of L (rows = synthetic data sets, columns = classes); exact ties are split at random
# from the ambient RNG (callers pin it with with_mt_seed).
best_class <- function(L) {
  mx <- do.call(pmax, as.data.frame(L))
  max.col(matrix(stats::runif(length(L)), nrow(L)) * (L == mx), ties.method = "first")
}

# ---- generating and scoring draws from different chains (ruling R22) ----
# The Adaptive Metropolis sampler stores every iteration, rejected proposals included, so neighbouring rows of one chain often
# hold the SAME parameter vector (82-87% of lag-1 rows in the R4 posteriors) and an odd/even ROW split shares values between
# the two sets. A design analysis therefore generates from the odd-numbered chains (the 1st, 3rd, ... of the sorted chain ids)
# and scores on the even-numbered ones. Returns the rows and the chain ids of each set; stops on fewer than 2 chains.
chain_split <- function(fit, what) {
  ch <- fit$chain
  if (is.null(ch) || length(ch) != nrow(fit$draws))
    stop(what, ": the ", fit$hyp, " posterior needs one chain id per draw (fit$chain) to split its draws by chain (ruling R22)", call. = FALSE)
  ids <- sort(unique(ch))
  if (length(ids) < 2)
    stop(what, ": the ", fit$hyp, " posterior has ", length(ids), " chain; generating and scoring draws need at least 2 chains ",
         "(ruling R22)", call. = FALSE)
  gen_ids <- ids[seq(1, length(ids), by = 2)]; gen <- ch %in% gen_ids
  list(gen = which(gen), score = which(!gen), gen_chains = gen_ids, score_chains = setdiff(ids, gen_ids))
}

# The value-level check of ruling R22: no parameter vector (a row of draws) of the generating rows `a` is among the scoring
# rows `b`. Keys hold every value to 17 significant digits.
assert_no_shared_draws <- function(draws, a, b, what) {
  key <- function(r) { m <- draws[unique(r), , drop = FALSE]
    do.call(paste, c(lapply(seq_len(ncol(m)), function(j) sprintf("%.17g", m[, j])), sep = "|")) }
  n <- sum(key(a) %in% key(b))
  if (n) stop(what, ": ", n, " generating parameter vector(s) also appear among the scoring draws; the two sets must not ",
              "share values (ruling R22)", call. = FALSE)
  invisible(TRUE)
}

# ---- D5: model recovery (a post hoc design analysis, added at review (2026-11)) ----
# fits: H0 (labeled null), H1 and H3, sharing one chain layout (fit$chain; script 04 samples every hypothesis alike); rows:
# the arm rows of each held-out trial, named by trial (heldout_primary_design()$rows); obs_se: the SE of each trial's observed
# difference (the primary score's), named by trial.
# Two chain ASSIGNMENTS are run and pooled (ruling R22a, cross-fitting): odd_chains_generate (the odd-numbered chains generate,
# the even-numbered score; ruling R22) and even_chains_generate (the reverse). Each assignment, with the full n_sim:
#   generation: n_sim synthetic data sets per truth, each from ONE posterior draw of the generating chains used for every
#     trial (evenly spaced over those chains' rows), each trial's predicted difference with its own new-trial placebo ceiling
#     and residual (predict_trial()), plus N(0, obs_se) noise (one noise matrix per assignment, shared by the truths);
#   scoring: lpd_normal() of each trial's synthetic difference on n_score predictive draws from the scoring chains (the same
#     for every truth), summed over the two independent trials;
#   the generating and scoring sets share no parameter vector (asserted for every posterior); ties are split at random;
#   obs (the actual observed difference of each trial, named by trial) is scored on the assignment's OWN scoring draws, so the
#     observed and the simulated statistics carry the same Monte Carlo error.
# Pooled with equal weight: the confusion probabilities and the tail probabilities are the means of the two assignments' (for
# the confusion, the same as pooling all 2 n_sim results); the pooled LR sample is the union of the two thinned samples; a
# pooled `observed` is NA because each assignment scores the observation on its own draws. Seeds: odd_chains_generate uses
# stream families 1 (generation) and 2 (scoring), noise seed `seed` and tie seed `seed + 1` (round 1's numbers);
# even_chains_generate uses families 3 and 4 and seeds `seed + 2` and `seed + 3`.
# Returns list(confusion = (assignment, truth, best, prob), lr = (assignment, truth, sim, lr_null_h1, lr_null_h3, lr_h1_h3), each
# assignment thinned to n_keep per truth, tail = (assignment, truth, statistic, observed, p_at_least_observed, p_gt_10,
# p_lt_0.1); observed and p_at_least_observed are NA without obs), with attributes gen_rows, score_rows, gen_chains,
# score_chains and observed_lpd, each a list by assignment, and n_sim and n_score (per assignment).
RECOVERY_ASSIGNMENTS <- c("odd_chains_generate", "even_chains_generate")
model_recovery <- function(fits, rows, cache, obs_se, n_sim, n_score = 1000, seed = 1313, obs = NULL, map = lapply,
                           n_keep = 2000L, block = 500L) {
  if (is.null(names(fits)) || length(fits) != length(EVIDENCE_CLASSES) || !setequal(names(fits), names(EVIDENCE_CLASSES)))
    stop("model_recovery: fits must be H0 (labeled null), H1 and H3", call. = FALSE)
  fits <- fits[names(EVIDENCE_CLASSES)]; cls <- unname(EVIDENCE_CLASSES)
  trials <- names(rows)
  if (is.null(trials) || is.null(names(obs_se)) || !setequal(trials, names(obs_se)) || any(!is.finite(obs_se) | obs_se <= 0))
    stop("model_recovery: rows and obs_se must be named by the same trials, with positive SEs", call. = FALSE)
  se <- obs_se[trials]
  if (!is.null(obs) && (is.null(names(obs)) || !setequal(names(obs), trials) || any(!is.finite(obs))))
    stop("model_recovery: obs needs a finite observed difference for each trial of rows, named by trial", call. = FALSE)
  stat <- c("lr_null_h1", "lr_null_h3", "lr_h1_h3")
  if (!all(vapply(fits[-1], function(f) identical(f$chain, fits[[1]]$chain), TRUE)))
    stop("model_recovery: the H0, H1 and H3 posteriors must share one chain layout (fit$chain)", call. = FALSE)
  sp <- chain_split(fits[[1]], "model_recovery")
  asg <- list(odd_chains_generate = list(gen = sp$gen, score = sp$score, gen_chains = sp$gen_chains, score_chains = sp$score_chains,
                                         fam = c(1L, 2L), seed = seed),
              even_chains_generate = list(gen = sp$score, score = sp$gen, gen_chains = sp$score_chains, score_chains = sp$gen_chains,
                                          fam = c(3L, 4L), seed = seed + 2L))
  for (a in names(asg)) {
    asg[[a]]$gen_rows <- asg[[a]]$gen[round(seq(1, length(asg[[a]]$gen), length.out = n_sim))]
    asg[[a]]$score_rows <- asg[[a]]$score[round(seq(1, length(asg[[a]]$score), length.out = n_score))]
    for (k in seq_along(fits))
      assert_no_shared_draws(fits[[k]]$draws, asg[[a]]$gen_rows, asg[[a]]$score_rows, paste("model_recovery,", a, names(fits)[k]))
  }
  jobs <- list(); key <- character(0)                 # both assignments in ONE map call, so the cluster balances them
  for (a in names(asg)) for (k in seq_along(fits)) for (i in seq_along(trials)) {
    jobs <- c(jobs, list(list(fit = fits[[k]], draw_rows = asg[[a]]$gen_rows, rows = rows[[i]], seed = stream_seed(seed, asg[[a]]$fam[1], i)),
                         list(fit = fits[[k]], draw_rows = asg[[a]]$score_rows, rows = rows[[i]], seed = stream_seed(seed, asg[[a]]$fam[2], i))))
    key <- c(key, paste(a, k, i, c("gen", "score")))
  }
  dif <- stats::setNames(lapply(predict_jobs(jobs, cache, map, block), function(m) m[, 1] - m[, 2]), key)
  lr_of <- function(Lk, s) switch(s, lr_null_h1 = exp(Lk[, "null"] - Lk[, "H1"]), lr_null_h3 = exp(Lk[, "null"] - Lk[, "H3"]),
                                  lr_h1_h3 = exp(Lk[, "H1"] - Lk[, "H3"]))
  keep <- unique(round(seq(1, n_sim, length.out = min(n_keep, n_sim))))
  one <- function(a) {
    # lpd of each row of y (results x trials) under every class, on this assignment's scoring draws, summed over the trials
    score <- function(y) matrix(vapply(seq_along(fits), function(j)
      Reduce(`+`, lapply(seq_along(trials), function(i) lpd_normal_vec(y[, i], dif[[paste(a, j, i, "score")]], se[[i]]))),
      numeric(nrow(y))), nrow(y), dimnames = list(NULL, cls))
    noise <- with_mt_seed(asg[[a]]$seed, matrix(stats::rnorm(n_sim * length(trials)), n_sim))
    L <- lapply(seq_along(fits), function(k)
      score(matrix(vapply(seq_along(trials), function(i) dif[[paste(a, k, i, "gen")]] + se[[i]] * noise[, i], numeric(n_sim)), n_sim)))
    Lobs <- if (is.null(obs)) NULL else score(matrix(obs[trials], 1))
    bad <- sum(!is.finite(unlist(L))) + sum(!is.finite(Lobs))      # a NaN would silently leave a confusion row below 1
    if (bad) stop("model_recovery (", a, "): ", bad, " non-finite lpd value(s); check the predictions and the SEs", call. = FALSE)
    best <- with_mt_seed(asg[[a]]$seed + 1L, lapply(L, best_class))
    list(confusion = do.call(rbind, lapply(seq_along(cls), function(k)
           data.frame(assignment = a, truth = cls[k], best = cls, prob = tabulate(best[[k]], length(cls)) / n_sim, stringsAsFactors = FALSE))),
         lr = do.call(rbind, lapply(seq_along(cls), function(k) {
           x <- matrix(vapply(stat, function(s) lr_of(L[[k]], s)[keep], numeric(length(keep))), length(keep), dimnames = list(NULL, stat))
           data.frame(assignment = a, truth = cls[k], sim = keep, x, stringsAsFactors = FALSE) })),
         tail = do.call(rbind, lapply(seq_along(cls), function(k) do.call(rbind, lapply(stat, function(s) {
           x <- lr_of(L[[k]], s); o <- if (is.null(Lobs)) NA_real_ else unname(lr_of(Lobs, s))
           data.frame(assignment = a, truth = cls[k], statistic = s, observed = o,
                      p_at_least_observed = if (is.na(o)) NA_real_ else mean(x >= o), p_gt_10 = mean(x > 10),
                      p_lt_0.1 = mean(x < 0.1), stringsAsFactors = FALSE) })))),
         observed_lpd = if (is.null(Lobs)) NULL else Lobs[1, ])
  }
  res <- lapply(stats::setNames(nm = names(asg)), one)
  pool <- function(part, by, cols) {                  # equal-weight mean of the two assignments, row by row
    a <- res[[1]][[part]]; b <- res[[2]][[part]]
    if (!identical(a[by], b[by])) stop("model_recovery: the two assignments' ", part, " rows do not align", call. = FALSE)
    p <- a; p$assignment <- "pooled"
    for (cc in cols) p[[cc]] <- (a[[cc]] + b[[cc]]) / 2
    p
  }
  conf <- rbind(res[[1]]$confusion, res[[2]]$confusion, pool("confusion", c("truth", "best"), "prob"))
  tl <- pool("tail", c("truth", "statistic"), c("p_at_least_observed", "p_gt_10", "p_lt_0.1")); tl$observed <- NA_real_
  lrp <- rbind(res[[1]]$lr, res[[2]]$lr); lrp$assignment <- "pooled"
  out <- list(confusion = conf, lr = rbind(res[[1]]$lr, res[[2]]$lr, lrp), tail = rbind(res[[1]]$tail, res[[2]]$tail, tl))
  for (p in names(out)) rownames(out[[p]]) <- NULL
  structure(out, gen_rows = lapply(asg, function(x) sort(unique(x$gen_rows))),
            score_rows = lapply(asg, function(x) sort(unique(x$score_rows))), gen_chains = lapply(asg, `[[`, "gen_chains"),
            score_chains = lapply(asg, `[[`, "score_chains"), n_sim = n_sim, n_score = n_score,
            observed_lpd = lapply(res, `[[`, "observed_lpd"))
}

# ---- D11: the post-test posterior ----
# Relative efficiency of MCMC draws for PSIS (ruling R23): loo::relative_eff() of the importance ratios, chain by chain. The
# Adaptive Metropolis chains are autocorrelated even after thinning (r_eff of the parameters 0.07-0.69 on 4,000 thinned
# draws), so r_eff = 1 would overstate the effective sample size. loo needs equally long chains numbered 1..K, so the chains
# are renumbered and, when their lengths differ, cut to the shortest (draws kept in sampling order) for this estimate only.
psis_r_eff <- function(log_ratios, chain) {
  if (is.null(chain) || length(chain) != length(log_ratios))
    stop("psis_r_eff: one chain id per draw is needed (the thinned fit's $chain; ruling R23)", call. = FALSE)
  ids <- sort(unique(chain)); cid <- match(chain, ids); m <- min(tabulate(cid, length(ids)))
  if (m < 4) stop("psis_r_eff: every chain needs at least 4 draws to estimate r_eff", call. = FALSE)
  keep <- unlist(lapply(seq_along(ids), function(j) which(cid == j)[seq_len(m)]))
  loo::relative_eff(exp(log_ratios[keep] - max(log_ratios)), chain_id = cid[keep])
}

# Importance weights of the draws of `fit` (pass it thinned; it must carry $chain) after the held-out FINAL and INNOVA results:
# each draw's held-out log likelihood sum_t log N(obs_t; d_t, se_t), with d_t its predicted difference from predict_trial()
# (one new-trial placebo ceiling and residual per trial; stream family 1 of `seed`). Weighting by that unbiased one-draw
# estimate is exact importance sampling over (draw, trial-level terms), so the weights target the post-test posterior of the
# draws. The ratios are PSIS-smoothed (loo::psis with r_eff from psis_r_eff()). Returns the weights, Pareto k, r_eff, n_eff
# (PSIS's effective sample size, which accounts for the autocorrelation through r_eff), kish_ess_independent (1 / sum(w^2),
# the importance-sampling ESS the same weights would have on INDEPENDENT draws; an overstatement here) and the log likelihoods.
# loo's high-k warning is muffled because script 13 reports k and warns itself.
post_test_weights <- function(fit, hyp, rows, obs, cache, seed = 1212, map = lapply, block = 500L) {
  if (!identical(fit$hyp, hyp)) stop("post_test_weights: the posterior is ", fit$hyp, ", not ", hyp, call. = FALSE)
  trials <- names(rows); o <- obs[match(trials, obs$trial), , drop = FALSE]
  if (is.null(trials) || anyNA(o$trial) || any(!is.finite(o$obs) | !is.finite(o$se) | o$se <= 0))
    stop("post_test_weights: obs needs a finite observation and a positive SE for each trial of rows (",
         paste(trials, collapse = ", "), ")", call. = FALSE)
  n <- nrow(fit$draws)
  pm <- predict_jobs(lapply(seq_along(trials), function(i)
    list(fit = fit, draw_rows = seq_len(n), rows = rows[[i]], seed = stream_seed(seed, 1L, i))), cache, map, block)
  ll <- Reduce(`+`, lapply(seq_along(trials), function(i) stats::dnorm(o$obs[i], pm[[i]][, 1] - pm[[i]][, 2], o$se[i], log = TRUE)))
  if (diff(range(ll)) == 0)            # nothing to reweight (constant ratios have no r_eff)
    return(list(w = rep(1 / n, n), pareto_k = NA_real_, r_eff = NA_real_, n_eff = NA_real_, kish_ess_independent = n, loglik = ll))
  r_eff <- psis_r_eff(ll, fit$chain)
  ps <- withCallingHandlers(loo::psis(ll, r_eff = r_eff), warning = function(w)
    if (grepl("Pareto k", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning"))
  w <- as.vector(stats::weights(ps, log = FALSE, normalize = TRUE))
  list(w = w, pareto_k = ps$diagnostics$pareto_k, r_eff = r_eff, n_eff = ps$diagnostics$n_eff,
       kish_ess_independent = 1 / sum(w^2), loglik = ll)
}

# ---- D11: dose-ordering design ----
# The joint lpd of a trial's k dose-versus-placebo contrasts: log sum_s w_s MVN(c_i; m_s, Sigma) for the rows c_i of C. Each
# contrast is a dose arm minus the SHARED placebo arm of a trial with n per arm and individual SD of change sd, so the
# contrasts are correlated: Sigma = (sd^2 / n)(I + J). By Sherman-Morrison Sigma^-1 = (n / sd^2)(I - J / (k + 1)) and
# log|Sigma| = k log(sd^2 / n) + log(k + 1). M: the predicted contrasts per draw; w: their weights.
contrast_mvn_lpd <- function(C, M, w, sd, n) {
  k <- ncol(C); v <- sd^2 / n
  rr <- outer(rowSums(C^2), rowSums(M^2), "+") - 2 * tcrossprod(C, M)          # sum_d (c_d - m_d)^2
  sr <- outer(rowSums(C), rowSums(M), "-")                                    # sum_d (c_d - m_d)
  q <- (rr - sr^2 / (k + 1)) / v
  -0.5 * (k * log(2 * pi) + k * log(v) + log(k + 1)) + row_logsumexp(-0.5 * q + rep(log(w), each = nrow(C)))
}

weighted_quantile <- function(x, w, p) {
  o <- order(x); cw <- cumsum(w[o]) / sum(w)
  vapply(p, function(q) x[o][which(cw >= q - 1e-12)[1]], 0)
}

# fits_post: H0 (null), H1 and H3 post-test posteriors, each a thinned fit with its chains ($chain) whose $weights
# (post_test_weights()$w; uniform if absent) weight its draws. A new trial: placebo and once-daily `doses` (sorted; the top dose
# is the comparator) at `day`, all arms at baseline_nrs, predicted per draw with predict_trial() (arms share the new-trial
# placebo ceiling and residual; stream family 1 of `seed`, the same for every class). Rows (metric):
#   predicted_difference   per class and dose: the weighted mean, median (pred_median) and 90% interval (true_lo90, true_hi90)
#                          of the dose-minus-placebo difference in mean change (NRS; negative = benefit). The interval is for
#                          the TRUE difference (model uncertainty, no observation error): script 06's naming (ruling R20);
#   p_benefit_ge_mcid      P(benefit = -difference >= mcid) per class, dose and mcid;
#   assurance_low_vs_top   per class, lower dose and n per arm: the weighted mean over draws of the power of a two-sided level
#                          `alpha` z-test of the lower-dose arm against the top-dose arm (SE sd_change * sqrt(2 / n));
#   p_correct_class        per true class and n: P(the true class has the highest joint lpd of the trial's three correlated
#                          dose-versus-placebo contrasts, contrast_mvn_lpd()). n_sim trials per truth from the draws of its
#                          odd-numbered chains (sampled by weight), each arm mean plus N(0, sd_change^2 / n) (the same standard
#                          normals for every truth and n), scored on each class's even-numbered chains (weights renormalized;
#                          ruling R22: no parameter vector shared with the generating draws); ties split at random.
# Every row carries kish_ess_independent = 1 / sum(w^2) of its class's weights: the importance-sampling ESS of INDEPENDENT
# draws, an overstatement for MCMC draws (report post_test_weights()$n_eff as the effective sample size).
dose_ordering <- function(fits_post, cache, doses = c(0.5, 1.5, 4.5), day = 84, n_grid = c(50, 100, 200, 400), sd_change, mcid,
                          n_sim = 2000, seed = 1414, baseline_nrs, map = lapply, block = 500L, alpha = 0.05) {
  if (is.null(names(fits_post)) || length(fits_post) != length(EVIDENCE_CLASSES) || !setequal(names(fits_post), names(EVIDENCE_CLASSES)))
    stop("dose_ordering: fits_post must be H0 (labeled null), H1 and H3", call. = FALSE)
  fits_post <- fits_post[names(EVIDENCE_CLASSES)]; cls <- unname(EVIDENCE_CLASSES)
  doses <- sort(doses)
  if (length(doses) < 2) stop("dose_ordering: need at least two doses (the top dose is the comparator)", call. = FALSE)
  miss <- setdiff(as.character(c(0, doses)), names(cache))
  if (length(miss)) stop("dose_ordering: the exposure cache has no profile for ", paste0(miss, " mg", collapse = ", "), call. = FALSE)
  rows <- data.frame(arm = c("placebo", paste(doses, "mg")), schedule = paste0("0:", c(0, doses)), day = day,
                     baseline_nrs = baseline_nrs, stringsAsFactors = FALSE)
  pm <- predict_jobs(lapply(fits_post, function(f) list(fit = f, draw_rows = seq_len(nrow(f$draws)), rows = rows,
                                                        seed = stream_seed(seed, 1L, 1L))), cache, map, block)
  D <- lapply(pm, function(m) m[, -1, drop = FALSE] - m[, 1])                 # dose minus placebo, per draw
  W <- lapply(fits_post, function(f) {
    w <- if (is.null(f$weights)) rep(1, nrow(f$draws)) else f$weights
    if (length(w) != nrow(f$draws) || any(!is.finite(w) | w < 0) || sum(w) <= 0)
      stop("dose_ordering: ", f$hyp, " needs one non-negative weight per draw", call. = FALSE)
    w / sum(w) })
  kish <- vapply(W, function(w) 1 / sum(w^2), 0)
  out <- list()
  add <- function(metric, k, dose_mg = NA_real_, contrast = NA_character_, n_per_arm = NA_real_, mcid_nrs = NA_real_,
                  value = NA_real_, mean = NA_real_, q = rep(NA_real_, 3))
    out[[length(out) + 1L]] <<- data.frame(metric = metric, hypothesis = cls[k], dose_mg = dose_mg, contrast = contrast,
      n_per_arm = n_per_arm, mcid_nrs = mcid_nrs, value = value, mean = mean, pred_median = q[2], true_lo90 = q[1],
      true_hi90 = q[3], kish_ess_independent = kish[[k]], stringsAsFactors = FALSE)
  for (k in seq_along(cls)) for (d in seq_along(doses)) {
    x <- D[[k]][, d]; w <- W[[k]]
    add("predicted_difference", k, doses[d], mean = sum(w * x), q = weighted_quantile(x, w, c(0.05, 0.5, 0.95)))
    for (m in mcid) add("p_benefit_ge_mcid", k, doses[d], mcid_nrs = m, value = sum(w * (-x >= m)))
  }
  top <- length(doses); z <- stats::qnorm(1 - alpha / 2)
  for (k in seq_along(cls)) for (d in seq_len(top - 1)) for (n in n_grid) {
    delta <- D[[k]][, d] - D[[k]][, top]; se <- sd_change * sqrt(2 / n)
    add("assurance_low_vs_top", k, doses[d], contrast = sprintf("%g mg vs %g mg", doses[d], doses[top]), n_per_arm = n,
        value = sum(W[[k]] * (stats::pnorm(delta / se - z) + stats::pnorm(-delta / se - z))))
  }
  sp <- lapply(fits_post, chain_split, what = "dose_ordering")                # generating and scoring chains (ruling R22)
  for (k in seq_along(cls)) assert_no_shared_draws(fits_post[[k]]$draws, sp[[k]]$gen, sp[[k]]$score, paste("dose_ordering,", cls[k]))
  g <- with_mt_seed(seed, list(
    idx = lapply(seq_along(cls), function(k) { o <- sp[[k]]$gen; o[sample.int(length(o), n_sim, replace = TRUE, prob = W[[k]][o])] }),
    e = matrix(stats::rnorm(n_sim * (top + 1)), n_sim)))
  L <- list()
  for (k in seq_along(cls)) for (n in n_grid) {
    C <- D[[k]][g$idx[[k]], , drop = FALSE] + (g$e[, -1, drop = FALSE] - g$e[, 1]) * sd_change / sqrt(n)
    L[[length(L) + 1L]] <- list(k = k, n = n, L = matrix(vapply(seq_along(cls), function(j) {
      e <- sp[[j]]$score; contrast_mvn_lpd(C, D[[j]][e, , drop = FALSE], W[[j]][e] / sum(W[[j]][e]), sd_change, n) }, numeric(n_sim)), n_sim))
  }
  best <- with_mt_seed(seed + 1L, lapply(L, function(x) best_class(x$L)))
  for (i in seq_along(L)) add("p_correct_class", L[[i]]$k, n_per_arm = L[[i]]$n, value = mean(best[[i]] == L[[i]]$k))
  do.call(rbind, out)
}

# Posterior of the dose at which H1's drug-only effect (1 - relative pain without placebo) at `day` peaks over `dose_grid`
# (each dose needs a cache profile). n_draws posterior draws are sampled with replacement, with probabilities fit$weights
# when present (a post-test fit) and uniformly otherwise. Returns the quantiles (type 1, so they are grid doses) and
# P(peak at or below each grid dose).
h1_peak_dose <- function(fit, cache, dose_grid, day = 84, n_draws = 400, seed = 1515, map = lapply,
                         probs = c(0.05, 0.25, 0.5, 0.75, 0.95)) {
  if (!identical(fit$hyp, "H1")) stop("h1_peak_dose: needs the H1 posterior (got ", fit$hyp, ")", call. = FALSE)
  dose_grid <- sort(unique(dose_grid))
  miss <- setdiff(as.character(dose_grid), names(cache))
  if (length(miss)) stop("h1_peak_dose: the exposure cache has no profile for ", paste0(miss, " mg", collapse = ", "), call. = FALSE)
  idx <- with_mt_seed(seed, sample.int(nrow(fit$draws), n_draws, replace = TRUE, prob = fit$weights))
  tasks <- lapply(unname(split(idx, ceiling(seq_along(idx) / 50L))), function(ix)
    list(hyp = fit$hyp, fixed = fit$fixed, draws = fit$draws[ix, , drop = FALSE], cache = cache, dose_grid = dose_grid, day = day))
  pk <- unlist(map(tasks, peak_dose_task))
  data.frame(quantity = c(sprintf("peak_dose_q%02d", round(100 * probs)), rep("p_peak_at_or_below", length(dose_grid))),
             dose_mg = c(rep(NA_real_, length(probs)), dose_grid),
             value = c(stats::quantile(pk, probs, type = 1, names = FALSE), vapply(dose_grid, function(g) mean(pk <= g), 0)),
             n_draws = n_draws, stringsAsFactors = FALSE)
}

peak_dose_task <- function(task) vapply(seq_len(nrow(task$draws)), function(i) {
  th <- theta_from(task$draws[i, ], task$hyp, task$fixed)
  task$dose_grid[which.max(drug_only_effect(task$hyp, th, task$dose_grid, task$day, task$cache))]
}, 0)

# The drug-only effect (1 - relative pain without placebo: Pmax 0) at `day` of once-daily dosing at each of `doses`, every
# day on the dose's steady-state profile in `cache` (h1_peak_dose(); uab_ordering() in R/prospective.R).
drug_only_effect <- function(hyp, th, doses, day, cache) vapply(doses, function(d)
  1 - simulate_arm(hyp, th, parse_schedule(paste0("0:", d)), day, cache, 0)$rel[day + 1L], 0)

# ---- D6: provenance of every analysis variant (ruling R18) ----
# The archive root: <root>/run_archive (public-repository layout), else <root>/../run_archive (local layout).
resolve_archive_root <- function(root = v5_root()) {
  r <- normalizePath(root, winslash = "/", mustWork = FALSE)
  cand <- c(file.path(r, "run_archive"), file.path(dirname(r), "run_archive"))
  hit <- cand[dir.exists(cand)]
  if (!length(hit)) stop("archive root not found: neither ", cand[1], " nor ", cand[2], " exists (ruling R18)", call. = FALSE)
  normalizePath(hit[1], winslash = "/")
}

# The archived variants (ruling R18), each scored by its own run's test_elpd.csv; source_file is relative to the archive root.
# All predate the 6-beta-naltrexol brain partition, so kpuu_BN = 1 (free entry).
ARCHIVED_ANALYSES <- data.frame(
  analysis = c("As planned: stage A binding, high-dose-only PK", "High-dose-only PK, stage J binding",
               "Linear PK with the Bested 2023 low-dose data, stage J binding", "R4 primary PK (dose-dependent first pass), stage A binding",
               "R4 primary PK (dose-dependent first pass), stage A2 binding"),
  pk_structure = c("high_dose_only", "high_dose_only", "linear", "fp_dose", "fp_dose"),
  binding_stage = c("A", "J", "J", "A", "A2"),
  label = c("pre-specified", "post hoc", "post hoc", "post hoc", "post hoc"),
  reason = c("the configuration fixed before any held-out result: bottom-up in vitro binding, PK fitted to the Verebey 100 mg data only",
             "binding recalibrated jointly on all 11 PET rows after stage A failed its held-out PET test",
             "PK refitted with the Bested 2023 low-dose data under the linear structure, the other side of the occupancy bracket (R4)",
             "PK refitted with the Bested 2023 low-dose data, dose-dependent first pass adopted by the R4 rule; bottom-up binding",
             "the R4 PK with the Kd scale calibrated on the Rabiner 2011 PET rows only"),
  source_file = c("clean_run_2026-10-08_preR4_verified/results/sensitivity_stage_A/test_elpd.csv",
                  "clean_run_2026-10-08_preR4_verified/results/test_elpd.csv",
                  "linear_bested_pk_sensitivity_2026-10-08/results/test_elpd.csv",
                  "r4_primary_run_2026-10-08/results/sensitivity_stage_A/test_elpd.csv",
                  "r4_primary_run_2026-10-08/results/sensitivity_stage_A2/test_elpd.csv"),
  stringsAsFactors = FALSE)

# This run's binding-stage sensitivity passes (design D6: every analysis variant, current values from this run; R5 verification
# I3): stages A and A2 under the primary pass's PK and kpuu_BN, i.e. the reference scenario's, each scored by its own pass's
# test_elpd.csv (output/results/sensitivity_stage_<S>/). They are not the archived R4 stage A and A2 rows (kpuu_BN 1), which
# stay. analysis: sprintf() template of the reference PK structure and kpuu_BN; reason: of the reference kpuu_BN.
CURRENT_SENSITIVITY_ANALYSES <- data.frame(
  binding_stage = c("A", "A2"),
  analysis = c("This run: stage A binding (bottom-up, in vitro), reference PK (%s) and kpuu_BN %s",
               "This run: stage A2 binding (Kd scale on the Rabiner 2011 rows only), reference PK (%s) and kpuu_BN %s"),
  reason = c("sensitivity pass of this run at the reference kpuu_BN %s: the bottom-up binding failed its held-out PET test, so stage J was adopted",
             "sensitivity pass of this run at the reference kpuu_BN %s: the Rabiner-only bound of the binding calibration (Kd scale fitted to the Rabiner 2011 PET rows only)"),
  stringsAsFactors = FALSE)

# The reason of a current scenario's row (g: one row of scenario_grid.csv).
scenario_reason <- function(g) {
  k <- format(g$kpuu_BN)
  if (g$is_reference)
    return(sprintf("reference scenario (the primary pass): %s PK, 6-beta-naltrexol brain partition kpuu_BN = %s (design D1, D3)", g$pk_structure, k))
  if (g$is_coreference)
    return(sprintf("co-reference scenario: %s PK at the reference brain partition kpuu_BN = %s (design D3)", g$pk_structure, k))
  if (isTRUE(all.equal(g$kpuu_BN, 1)))
    return(sprintf("the R4 %s configuration (stage J, free 6-beta-naltrexol brain entry), recomputed in this run",
                   if (g$pk_structure == "fp_dose") "primary (dose-dependent first pass)" else paste(g$pk_structure, "PK")))
  sprintf("structural scenario: 6-beta-naltrexol brain partition kpuu_BN = %s under %s PK (design D1, D3)", k, g$pk_structure)
}

# The primary-score definition of script 06 (test_elpd.csv, primary_endpoints): every elpd compared here must rest on it.
PRIMARY_ENDPOINTS <- "final d84 + innova d90"
check_primary_endpoints <- function(d, what) {
  pe <- d$primary_endpoints
  if (is.null(pe) || anyNA(pe) || any(pe != PRIMARY_ENDPOINTS))
    stop(what, ": the elpd must be the primary held-out score (primary_endpoints \"", PRIMARY_ENDPOINTS, "\"); found ",
         if (is.null(pe)) "no primary_endpoints column" else paste0("\"", paste(unique(pe), collapse = "\", \""), "\""), call. = FALSE)
  invisible(TRUE)
}

# One row per archived variant, one per current scenario (scenario_grid.csv, values from scenario_summary.csv, stage J) and one
# per binding-stage sensitivity pass of this run (CURRENT_SENSITIVITY_ANALYSES, post hoc; source_file relative to the model root).
# A current scenario at kpuu_BN = 1 repeats a configuration that predates the review (R4) and is labeled post hoc; every other
# scenario was added at review. LRs are recomputed from the elpd. Every test_elpd.csv read here must hold the primary score
# (check_primary_endpoints()); scenario_summary.csv has no such column, its elpd being scenario_summary()'s copies of each
# pass's elpd_primary. Stops naming any missing input.
provenance_table <- function(root, archive_root) {
  rd <- function(f) { if (!file.exists(f)) stop("provenance table: missing input ", f, call. = FALSE)
    utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE) }
  # elpd of H0, H1 and H3 from a test_elpd.csv (one row per hypothesis) or from one scenario_summary.csv row (elpd_<H> columns)
  elpd_of <- function(d, what) vapply(c("H0", "H1", "H3"), function(h) {
    v <- if ("hypothesis" %in% names(d)) d$elpd_primary[d$hypothesis == h] else d[[paste0("elpd_", h)]]
    if (length(v) != 1 || !is.finite(v)) stop("provenance table: no single elpd for ", h, " in ", what, call. = FALSE)
    v }, 0)
  prov_row <- function(scenario, analysis, pk, stage, kpuu, label, reason, e, src)
    data.frame(scenario = scenario, analysis = analysis, pk_structure = pk, binding_stage = stage, kpuu_BN = kpuu, label = label,
               reason = reason, elpd_H0 = e[["H0"]], elpd_H1 = e[["H1"]], elpd_H3 = e[["H3"]], lr_H0_H1 = exp(e[["H0"]] - e[["H1"]]),
               lr_H0_H3 = exp(e[["H0"]] - e[["H3"]]), source_file = src, stringsAsFactors = FALSE)
  a <- ARCHIVED_ANALYSES
  arch <- lapply(seq_len(nrow(a)), function(i) {
    d <- rd(file.path(archive_root, a$source_file[i]))
    check_primary_endpoints(d, paste("provenance table,", a$source_file[i]))
    prov_row(NA_character_, a$analysis[i], a$pk_structure[i], a$binding_stage[i], 1, a$label[i], a$reason[i],
             elpd_of(d, a$source_file[i]), a$source_file[i]) })
  grid <- read_scenario_grid(root, "provenance table")
  sf <- "output/results/scenario_summary.csv"; ss <- rd(file.path(root, sf))
  cur <- lapply(seq_len(nrow(grid)), function(i) {
    g <- grid[i, ]; s <- ss[ss$id == g$id, , drop = FALSE]
    if (nrow(s) != 1) stop("provenance table: scenario_summary.csv needs one row for scenario ", g$id, call. = FALSE)
    reason <- scenario_reason(g)
    if ("d2_consistent" %in% names(s) && identical(as.logical(s$d2_consistent), FALSE))
      reason <- paste0(reason, "; not consistent with the human central-exclusion study (design D2)")
    role <- if (g$is_reference) " (reference)" else if (g$is_coreference) " (co-reference)" else ""
    prov_row(g$id, paste0("Scenario ", g$id, role), g$pk_structure, "J", g$kpuu_BN,
        if (isTRUE(all.equal(g$kpuu_BN, 1))) "post hoc" else "added at review (2026-11)", reason,
        elpd_of(s, paste("scenario_summary.csv, scenario", g$id)), sf)
  })
  ref <- grid[grid$is_reference, , drop = FALSE]; k <- format(ref$kpuu_BN)
  cs <- CURRENT_SENSITIVITY_ANALYSES
  sens <- lapply(seq_len(nrow(cs)), function(i) {
    src <- paste0("output/results/sensitivity_stage_", cs$binding_stage[i], "/test_elpd.csv")
    d <- rd(file.path(root, src))
    check_primary_endpoints(d, paste("provenance table,", src))
    prov_row(NA_character_, sprintf(cs$analysis[i], ref$pk_structure, k), ref$pk_structure, cs$binding_stage[i], ref$kpuu_BN, "post hoc",
             sprintf(cs$reason[i], k), elpd_of(d, src), src) })
  out <- do.call(rbind, c(arch, cur, sens))
  if (!all(out$label %in% PROVENANCE_LABELS)) stop("provenance table: unknown label", call. = FALSE)
  out
}

# ---- script 13's inputs for the two reference scenarios ----
# The reference: the primary pass (output/results; the exposure cache of the stage in binding_stage.txt). The co-reference: its
# scenario pass (output/results/scenario_<id>/), whose exposure cache is not copied back, so it is read from 03b's input
# folder (output/results/scenarios/<id>/exposure_cache_J.rds; scenario passes run stage J). Stops naming every missing file;
# never falls back to another scenario's files. `what` opens every message (script 16 reuses this).
evidence_scenario_inputs <- function(root, grid = read_scenario_grid(root, what), what = "script 13") {
  if (sum(grid$is_coreference) != 1)
    stop(what, ": scenario_grid.csv must have exactly one co-reference scenario (found ", sum(grid$is_coreference), ")", call. = FALSE)
  res <- results_dir(root)
  one <- function(i, role) {
    id <- grid$id[i]
    if (role == "reference") {
      sf <- file.path(res, "binding_stage.txt")
      if (!file.exists(sf)) stop(what, ": missing input ", sf, call. = FALSE)
      dir <- res; cache <- file.path(res, sprintf("exposure_cache_%s.rds", readLines(sf, warn = FALSE)[1]))
    } else { dir <- scenario_dir(root, id); cache <- file.path(scenario_input_dir(root, id), "exposure_cache_J.rds") }
    f <- c(file.path(dir, c("test_predictions.csv", "test_elpd.csv", sprintf("posterior_%s.rds", names(EVIDENCE_CLASSES)))), cache)
    if (any(!file.exists(f)))
      stop(what, ": missing input file(s) for the ", role, " scenario ", id, ": ", paste(f[!file.exists(f)], collapse = ", "), call. = FALSE)
    list(id = id, role = role, pk_structure = grid$pk_structure[i], kpuu_BN = grid$kpuu_BN[i], dir = dir, cache_file = cache)
  }
  list(one(which(grid$is_reference), "reference"), one(which(grid$is_coreference), "co-reference"))
}

# Script 06's per-trial predictive seed (its pred_seed()): 7 + the trial's position among the trials of trials_test.csv, the
# same for every hypothesis, so the predictive draws are paired across hypotheses. primary_lpd_check() and script 15 use it.
heldout_seed <- function(trial, tt) 7L + match(tolower(trial), unique(tolower(tt$trial)))

# Script 06's primary lpd reproduced for one posterior (its predict_trial() seeds, heldout_seed(); 1000 draws): the largest
# absolute difference from test_predictions.csv. A check that the posteriors, the exposure cache and the rows read here are those
# the pass scored, and that heldout_seed() is script 06's seed.
primary_lpd_check <- function(fit, design, cache, tp, tt) {
  max(vapply(PRIMARY_TRIALS, function(t) {
    s <- heldout_seed(t, tt)
    p <- with_mt_seed(s, predict_trial(fit, design$rows[[t]], cache, seed = s))
    d <- p$pred[p$row == 1] - p$pred[p$row == 2]; o <- design$obs[design$obs$trial == t, ]
    ref <- tp$lpd[tp$hypothesis == fit$hyp & tolower(tp$trial) == t & tp$endpoint == "diff_nrs" & tp$role == "primary"]
    if (length(ref) != 1) stop("primary_lpd_check: no single primary lpd for ", fit$hyp, " in ", t, call. = FALSE)
    abs(lpd_normal(o$obs, d, o$se) - ref) }, 0))
}
