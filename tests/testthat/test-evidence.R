# R5 D5, D6, D11 (Task 9, script 13): likelihood ratios and pseudo-BMA weights, the provenance table, model recovery, the
# post-test posterior and the dose-ordering design.
repo <- normalizePath(file.path("..", ".."), winslash = "/")

test_that("lr_table and pseudo_bma follow exp(elpd) with H2 merged", {
  e <- c(H0 = -0.669, H1 = -1.619, H2 = -0.669, H3 = -2.480)
  expect_equal(lr_table(e)$lr_total[lr_table(e)$contrast == "H0:H1"], exp(0.950), tolerance = 1e-6)
  w <- pseudo_bma(e); expect_equal(sum(w), 1); expect_equal(unname(w["null"]), 0.645, tolerance = 1e-3)
})

# ---- synthetic pharmacology: a steady-state cache whose occupancy and concentration rise with dose ----
ev_cache <- list("0" = data.frame(hour = 0:24, Cu_NTX = 0, Cu_BN = 0, RO = 0),
                 "0.25" = data.frame(hour = 0:24, Cu_NTX = 0.05, Cu_BN = 0, RO = 0.3),
                 "0.5" = data.frame(hour = 0:24, Cu_NTX = 0.1, Cu_BN = 0, RO = 0.5),
                 "1.5" = data.frame(hour = 0:24, Cu_NTX = 0.3, Cu_BN = 0, RO = 0.75),
                 "4.5" = data.frame(hour = 0:24, Cu_NTX = 0.9, Cu_BN = 0, RO = 0.95))
# Under H1 with gamma = 1 the steady-state effect is Emax * RO * (1 - RO): largest at 0.5 mg (0.25), then 0.25 mg (0.21),
# 1.5 mg (0.19) and 4.5 mg (0.05). Under H3 it is Emax * Cu / (Kd + Cu), rising with dose (Kd 0.3: 0.25, 0.5, 0.75).
# Four chains stored one after another, as script 04 stores them (chain 1's rows first).
ev_fit <- function(hyp, n = 60, emax = 0.6, log_gamma = 0) {
  d <- cbind(mu_p = logit(seq(0.10, 0.25, length.out = n)), log_tau = log(0.3), log_kpbo = log(0.1), log_kout = log(0.3),
             log_sigma_rel = log(0.03))
  if (hyp != "H0") d <- cbind(d, logit_Emax = logit(seq(emax / 2, emax, length.out = n)))
  if (hyp == "H1") d <- cbind(d, log_kA = log(0.5), log_gamma = log_gamma)
  list(hyp = hyp, fixed = list(IC50_TLR4 = 1e9, Kd_OGFr = 0.3), draws = d, chain = rep(1:4, each = ceiling(n / 4))[seq_len(n)])
}
ev_arms <- function(baseline = 6, dose = 4.5) data.frame(arm = c("ldn", "placebo"), schedule = c(paste0("0:", dose), "0:0"),
                                                         day = 20, baseline_nrs = baseline, stringsAsFactors = FALSE)
# Two held-out trials: at 0.5 mg H1 and H3 predict the same benefit, at 4.5 mg H3 predicts far more; the null predicts none.
ev_rows <- list(final = ev_arms(6, 0.5), innova = ev_arms(7, 4.5))
ev_se <- c(final = 0.3, innova = 0.4)
ev_fits <- function(n = 60) list(H0 = ev_fit("H0", n), H1 = ev_fit("H1", n), H3 = ev_fit("H3", n))

test_that("model recovery uses disjoint generating and scoring draws", {
  # ruling R22: the odd-numbered chains (1, 3) generate and the even-numbered chains (2, 4) score; rows 1-15, 16-30, 31-45 and
  # 46-60 are chains 1-4
  # ruling R22a: both chain assignments run, each disjoint within itself
  res <- model_recovery(ev_fits(), ev_rows, ev_cache, ev_se, n_sim = 300, n_score = 40, seed = 5)
  g <- attr(res, "gen_rows"); s <- attr(res, "score_rows")
  expect_named(g, c("odd_chains_generate", "even_chains_generate")); expect_named(s, names(g))
  for (a in names(g)) expect_length(intersect(g[[a]], s[[a]]), 0)
  expect_equal(g$odd_chains_generate, c(1:15, 31:45))         # every draw of chains 1 and 3 generates ...
  expect_equal(s$odd_chains_generate, c(16:30, 46:60))        # ... and every draw of chains 2 and 4 scores
  expect_equal(g$even_chains_generate, c(16:30, 46:60)); expect_equal(s$even_chains_generate, c(1:15, 31:45))   # and reversed
  expect_equal(attr(res, "gen_chains"), list(odd_chains_generate = c(1, 3), even_chains_generate = c(2, 4)))
  expect_equal(attr(res, "score_chains"), list(odd_chains_generate = c(2, 4), even_chains_generate = c(1, 3)))
  # the split is checked by VALUE: a scoring draw that repeats a generating draw's parameter vector stops the analysis
  f <- ev_fits(); f$H1$draws[16, ] <- f$H1$draws[1, ]
  expect_error(model_recovery(f, ev_rows, ev_cache, ev_se, n_sim = 300, n_score = 40, seed = 5), "H1.*1 generating parameter vector")
  one <- ev_fits(); for (k in names(one)) one[[k]]$chain <- rep(1, 60)
  expect_error(model_recovery(one, ev_rows, ev_cache, ev_se, n_sim = 10, n_score = 10), "at least 2 chains")
  odd <- ev_fits(); odd$H3$chain <- rep(1:2, each = 30)
  expect_error(model_recovery(odd, ev_rows, ev_cache, ev_se, n_sim = 10, n_score = 10), "one chain layout")
})

test_that("the chain split survives repeated sampler states that an odd/even row split would share (ruling R22)", {
  # Adaptive Metropolis stores rejections, so a chain repeats its state: here every state appears twice in a row
  f <- ev_fits(64); for (k in names(f)) f[[k]]$draws <- f[[k]]$draws[rep(seq(1, 64, by = 2), each = 2), ]
  expect_error(assert_no_shared_draws(f$H3$draws, seq(1, 64, by = 2), seq(2, 64, by = 2), "rows"), "32 generating")
  res <- model_recovery(f, ev_rows, ev_cache, ev_se, n_sim = 64, n_score = 32, seed = 2)
  expect_equal(attr(res, "gen_rows")$odd_chains_generate, c(1:16, 33:48))
  expect_equal(attr(res, "gen_rows")$even_chains_generate, c(17:32, 49:64))
})

test_that("identical hypotheses give chance-level recovery", {
  f <- ev_fit("H3", n = 40)
  res <- model_recovery(list(H0 = f, H1 = f, H3 = f), ev_rows, ev_cache, ev_se, n_sim = 2000, n_score = 30, seed = 9)
  expect_equal(nrow(res$confusion), 3 * 9)                     # two chain assignments and their pool
  expect_true(all(abs(res$confusion$prob - 1 / 3) < 0.05))    # ties split at random
})

ASG <- c("odd_chains_generate", "even_chains_generate")

test_that("model recovery: classes, confusion rows that sum to one, the LR sample and the tail probabilities", {
  res <- model_recovery(ev_fits(), ev_rows, ev_cache, ev_se, n_sim = 300, n_score = 30, seed = 5,
                        obs = c(innova = 0.1, final = -0.3))
  cf <- res$confusion
  expect_named(cf, c("assignment", "truth", "best", "prob"))
  expect_equal(unique(cf$assignment), c(ASG, "pooled"))        # ruling R22a: both chain assignments and their pool
  expect_setequal(cf$truth, c("null", "H1", "H3")); expect_setequal(cf$best, c("null", "H1", "H3"))   # H0 is labeled null
  for (a in unique(cf$assignment)) for (t in unique(cf$truth)) expect_equal(sum(cf$prob[cf$assignment == a & cf$truth == t]), 1)
  pr <- function(a) cf$prob[cf$assignment == a]
  expect_equal(pr("pooled"), (pr(ASG[1]) + pr(ASG[2])) / 2)    # the pooled confusion is the mean of the two assignments
  expect_false(isTRUE(all.equal(pr(ASG[1]), pr(ASG[2]))))     # two genuinely different runs
  lr <- res$lr
  expect_named(lr, c("assignment", "truth", "sim", "lr_null_h1", "lr_null_h3", "lr_h1_h3"))
  for (a in ASG) expect_equal(as.vector(table(lr$truth[lr$assignment == a])[c("null", "H1", "H3")]), rep(300, 3))   # all kept
  # the pooled LR sample is the union of the two assignments' samples
  pl <- lr[lr$assignment == "pooled", -1]; un <- rbind(lr[lr$assignment == ASG[1], -1], lr[lr$assignment == ASG[2], -1])
  rownames(pl) <- rownames(un) <- NULL
  expect_equal(pl, un)
  expect_true(all(lr$lr_null_h1 > 0) && all(is.finite(lr$lr_null_h3)))
  expect_equal(lr$lr_h1_h3, lr$lr_null_h3 / lr$lr_null_h1, tolerance = 1e-10)       # one set of summed lpd per pair
  tl <- res$tail
  expect_true(all(c("assignment", "truth", "statistic", "observed", "p_at_least_observed", "p_gt_10") %in% names(tl)))
  expect_equal(nrow(tl), 3 * 9)
  # per assignment, the observations are scored on that assignment's own scoring draws (block seeds of family 2 or 4)
  expect_equal(attr(res, "score_rows")[[ASG[1]]], c(16:30, 46:60))       # n_score = 30 scoring rows, each used once
  for (a in ASG) {
    sco <- attr(res, "score_rows")[[a]]; fam <- if (a == ASG[1]) 2 else 4
    lpd_obs <- vapply(ev_fits(), function(f) sum(vapply(1:2, function(i) {
      m <- predict_jobs(list(list(fit = f, draw_rows = sco, rows = ev_rows[[i]], seed = stream_seed(5, fam, i))), ev_cache)[[1]]
      lpd_normal(c(-0.3, 0.1)[i], m[, 1] - m[, 2], ev_se[[i]]) }, 0)), 0)
    expect_equal(unname(attr(res, "observed_lpd")[[a]]), unname(lpd_obs))
    obs_lr <- c(lr_null_h1 = exp(lpd_obs[["H0"]] - lpd_obs[["H1"]]), lr_null_h3 = exp(lpd_obs[["H0"]] - lpd_obs[["H3"]]),
                lr_h1_h3 = exp(lpd_obs[["H1"]] - lpd_obs[["H3"]]))
    ta <- tl[tl$assignment == a, ]; la <- lr[lr$assignment == a, ]
    for (i in seq_len(nrow(ta))) {                            # hand check against the assignment's full LR sample
      x <- la[[ta$statistic[i]]][la$truth == ta$truth[i]]
      expect_equal(ta$observed[i], obs_lr[[ta$statistic[i]]], tolerance = 1e-10)
      expect_equal(ta$p_at_least_observed[i], mean(x >= ta$observed[i]))
      expect_equal(ta$p_gt_10[i], mean(x > 10)); expect_equal(ta$p_lt_0.1[i], mean(x < 0.1))
    }
    # the confusion matrix is the argmax of the same summed lpd: the null class scores best exactly when it beats both
    nl <- la[la$truth == "null", ]
    expect_equal(cf$prob[cf$assignment == a & cf$truth == "null" & cf$best == "null"], mean(nl$lr_null_h1 > 1 & nl$lr_null_h3 > 1))
  }
  # the pooled tail: each p is the mean of the two assignments' p; observed is NA (each assignment scores it on its own draws)
  tp <- tl[tl$assignment == "pooled", ]; t1 <- tl[tl$assignment == ASG[1], ]; t2 <- tl[tl$assignment == ASG[2], ]
  expect_true(all(is.na(tp$observed)))
  for (cc in c("p_at_least_observed", "p_gt_10", "p_lt_0.1")) expect_equal(tp[[cc]], (t1[[cc]] + t2[[cc]]) / 2)
  # in this fixture the null is recovered more often than not, and H3 wins more often when it is true than under the null
  pc <- cf[cf$assignment == "pooled", ]
  expect_gt(pc$prob[pc$truth == "null" & pc$best == "null"], 0.5)
  expect_gt(pc$prob[pc$truth == "H3" & pc$best == "H3"], pc$prob[pc$truth == "null" & pc$best == "H3"])
  # no observed LR: the tail keeps its rows with NA where the observation is needed
  r0 <- model_recovery(ev_fits(), ev_rows, ev_cache, ev_se, n_sim = 50, n_score = 10, seed = 5)
  expect_true(all(is.na(r0$tail$observed) & is.na(r0$tail$p_at_least_observed)))
  expect_error(model_recovery(ev_fits()[c("H0", "H1")], ev_rows, ev_cache, ev_se, n_sim = 10), "H0.*H1.*H3")
})

test_that("model recovery thins the LR sample to n_keep per truth and is reproducible", {
  a <- model_recovery(ev_fits(), ev_rows, ev_cache, ev_se, n_sim = 120, n_score = 20, seed = 3, n_keep = 40)
  for (asg in ASG) expect_equal(as.vector(table(a$lr$truth[a$lr$assignment == asg])), rep(40, 3))
  expect_equal(as.vector(table(a$lr$truth[a$lr$assignment == "pooled"])), rep(80, 3))
  b <- model_recovery(ev_fits(), ev_rows, ev_cache, ev_se, n_sim = 120, n_score = 20, seed = 3, n_keep = 40)
  expect_identical(a, b)
  other <- model_recovery(ev_fits(), ev_rows, ev_cache, ev_se, n_sim = 120, n_score = 20, seed = 4, n_keep = 40)
  expect_false(identical(a$lr, other$lr))
})

test_that("model recovery on a cluster gives the same numbers as sequential at a fixed block size (worker-count independent)", {
  # the block size is fixed (7) in both runs: block seeds depend on it, so results depend on the block size, never on the workers
  a <- model_recovery(ev_fits(), ev_rows, ev_cache, ev_se, n_sim = 90, n_score = 16, seed = 7, block = 7L)
  b <- with_cluster(2, function(cl) model_recovery(ev_fits(), ev_rows, ev_cache, ev_se, n_sim = 90, n_score = 16, seed = 7,
                                                   block = 7L, map = function(X, FUN) parallel::parLapplyLB(cl, X, FUN)),
                    root = repo)
  expect_identical(a, b)
})

test_that("predict_jobs reproduces predict_trial() draw for draw (the same machinery: new-trial pmax and residual)", {
  f <- ev_fit("H1", n = 12)
  p <- predict_trial(f, ev_arms(), ev_cache, n_draws = 12, seed = 77)
  m <- predict_block_task(list(fit = f, rows = ev_arms(), cache = ev_cache, seed = 77L))
  expect_equal(m[, 1], p$pred[p$row == 1]); expect_equal(m[, 2], p$pred[p$row == 2])
  j <- predict_jobs(list(list(fit = f, draw_rows = c(2L, 5L, 5L), rows = ev_arms(), seed = 4L)), ev_cache, block = 2L)[[1]]
  expect_equal(dim(j), c(3L, 2L))
  one <- predict_block_task(list(fit = list(hyp = "H1", fixed = f$fixed, draws = f$draws[c(2, 5), ]), rows = ev_arms(),
                                 cache = ev_cache, seed = 4L * 1000L + 1L))
  expect_equal(j[1:2, ], one)                                  # block 1 = rows 2 and 5 with block seed 4 * 1000 + 1
  expect_false(isTRUE(all.equal(j[2, ], j[3, ])))              # the repeated row gets its own placebo and residual draws
})

test_that("lpd_normal_vec equals lpd_normal for every observation, also in chunks and with weights", {
  set.seed(2); d <- stats::rnorm(500, -0.3, 0.7); y <- c(-3, -0.34, 0, 0.31, 5)
  v <- lpd_normal_vec(y, d, 0.31, chunk = 2)
  expect_equal(v, vapply(y, function(o) lpd_normal(o, d, 0.31), 0), tolerance = 1e-12)
  w <- stats::runif(500)
  expect_equal(lpd_normal_vec(y, d, 0.31, w = w), log(vapply(y, function(o) sum(w / sum(w) * stats::dnorm(o, d, 0.31)), 0)),
               tolerance = 1e-12)
})

test_that("best_class picks the row maximum and splits exact ties at random", {
  L <- rbind(c(-1, -2, -3), c(-5, -4, -6), c(-2, -2, -9))
  set.seed(1); b <- replicate(400, best_class(L))
  expect_true(all(b[1, ] == 1) && all(b[2, ] == 2))
  expect_true(all(b[3, ] %in% 1:2)); expect_gt(mean(b[3, ] == 1), 0.4); expect_lt(mean(b[3, ] == 1), 0.6)
})

test_that("lr_table: per-trial ratios from the per-trial lpd, which must add up to the elpd", {
  e <- c(H0 = -0.7, H1 = -1.6, H2 = -0.7, H3 = -2.5)
  pt <- data.frame(hypothesis = rep(names(e), each = 2), trial = rep(c("final", "innova"), 4),
                   lpd = c(-0.5, -0.2, 0.7, -2.3, -0.5, -0.2, -1.0, -1.5))
  lr <- lr_table(e, pt)
  expect_named(lr, c("contrast", "lr_total", "lr_final", "lr_innova"))
  expect_equal(lr$contrast, c("H0:H1", "H0:H2", "H0:H3", "H1:H2", "H1:H3", "H2:H3"))
  r <- lr[lr$contrast == "H0:H1", ]
  expect_equal(c(r$lr_total, r$lr_final, r$lr_innova), exp(c(-0.7 + 1.6, -0.5 - 0.7, -0.2 + 2.3)))
  expect_equal(r$lr_final * r$lr_innova, r$lr_total)
  expect_true(all(is.na(lr_table(e)$lr_final)))
  bad <- pt; bad$lpd[1] <- -0.4
  expect_error(lr_table(e, bad), "do not add up")
  expect_error(lr_table(e, pt[-1, ]), "H0.*final")
  expect_error(lr_table(unname(e)), "named")
})

test_that("pseudo_bma: normalized exp(elpd) over the classes, one hypothesis per class", {
  e <- c(H0 = -1, H1 = -2, H2 = -1, H3 = -3)
  w <- pseudo_bma(e)
  expect_named(w, c("null", "H1", "H3"))
  expect_equal(unname(w), exp(c(-1, -2, -3)) / sum(exp(c(-1, -2, -3))))
  expect_equal(unname(pseudo_bma(e, list(a = "H1", b = "H3"))), exp(c(-2, -3)) / sum(exp(c(-2, -3))))
  expect_error(pseudo_bma(e, list(null = c("H0", "H2"))), "one hypothesis")
  expect_error(pseudo_bma(e, list(null = "H9")), "H9")
})

# ---- the primary held-out design: observations from script 06's output, arm rows from trials_test.csv ----
tt_real <- function() read_dataset(file.path(repo, "data", "test", "trials_test.csv"))
tp_fixture <- function() {
  se_f <- (0.27 - -0.95) / 3.92; se_i <- (1.31 - -0.32) / 3.92           # script 06: SE from the 95% CI
  one <- function(h) data.frame(hypothesis = h, trial = c("final", "final", "innova", "innova", "innova"),
    endpoint = c("change_nrs:ldn_6mg", "diff_nrs", "diff_nrs", "diff_nrs_adjusted_level", "diff_nrs"),
    day = c(84, 84, 90, 90, 180), observed = c(-1.3, -0.34, -0.33 - -0.64, 0.49, -0.06),
    obs_se = c(0.23, se_f, se_i, se_i, 0.43), role = c("arm", "primary", "primary", "sensitivity", "secondary"),
    lpd = c(-1, -0.5, -0.2, -0.9, -0.3), stringsAsFactors = FALSE)
  do.call(rbind, lapply(c("H0", "H1", "H2", "H3"), one))
}

test_that("heldout_primary_design: observations and SEs as script 06 scored them, arm rows of the primary days", {
  d <- heldout_primary_design(tp_fixture(), tt_real())
  expect_equal(d$obs$trial, c("final", "innova")); expect_equal(d$obs$day, c(84, 90))
  expect_equal(d$obs$obs, c(-0.34, 0.31)); expect_equal(d$obs$se, c(1.22, 1.63) / 3.92)
  expect_named(d$rows, c("final", "innova"))
  expect_equal(d$rows$final$arm, c("ldn_6mg", "placebo")); expect_equal(d$rows$final$schedule, c("0:1.5;7:3;14:4.5;21:6", "0:0"))
  expect_equal(d$rows$innova$baseline_nrs, c(7.66, 7.47)); expect_equal(d$rows$innova$day, c(90, 90))
  expect_equal(d$rows$innova$n, c(47, 49))
  bad <- tp_fixture(); bad$observed[bad$hypothesis == "H3" & bad$role == "primary" & bad$trial == "final"] <- 0
  expect_error(heldout_primary_design(bad, tt_real()), "final")
  expect_error(heldout_primary_design(tp_fixture()[tp_fixture()$trial != "innova", ], tt_real()), "innova")
  expect_error(heldout_primary_design(tp_fixture(), tt_real()[tt_real()$arm != "placebo", ]), "placebo")
  # base columns are required (never dropped silently); baseline_sd is kept only when the file has it (script 16)
  expect_equal(names(d$rows$final), c("trial", "arm", "schedule", "day", "baseline_nrs", "n", "baseline_sd"))
  no_sd <- tt_real(); no_sd$baseline_sd <- NULL
  expect_equal(names(heldout_primary_design(tp_fixture(), no_sd)$rows$innova), c("trial", "arm", "schedule", "day", "baseline_nrs", "n"))
  no_sched <- tt_real(); no_sched$schedule <- NULL
  expect_error(heldout_primary_design(tp_fixture(), no_sched), "undefined columns")
})

test_that("pooled_sd_change and design_baseline: the FINAL and INNOVA values by hand (design D11)", {
  d <- heldout_primary_design(tp_fixture(), tt_real())
  sd_f <- (1.22 / 3.92) / sqrt(1 / 49 + 1 / 50); sd_i <- (1.63 / 3.92) / sqrt(1 / 47 + 1 / 49)
  expect_equal(as.vector(pooled_sd_change(d)), sqrt((97 * sd_f^2 + 94 * sd_i^2) / 191))
  expect_equal(attr(pooled_sd_change(d), "by_trial"), c(final = sd_f, innova = sd_i))
  expect_equal(round(as.vector(pooled_sd_change(d)), 2), 1.81)
  expect_equal(design_baseline(d), (49 * 6.3 + 50 * 6.2 + 47 * 7.66 + 49 * 7.47) / 195)
})

# ---- post-test posterior (D11) ----
test_that("post_test_weights: PSIS-smoothed held-out likelihood weights favor the draws that predicted the result", {
  f0 <- ev_fit("H3", n = 200, emax = 0.6)
  f <- f0; set.seed(11); f$draws <- f$draws[sample(200), ]       # well-mixed chains
  ob <- data.frame(trial = c("final", "innova"), obs = c(0, 0), se = c(0.3, 0.4))     # no effect was observed
  pw <- post_test_weights(f, "H3", ev_rows, ob, ev_cache, seed = 3)
  expect_length(pw$w, 200); expect_equal(sum(pw$w), 1); expect_true(all(pw$w > 0))
  expect_true(is.finite(pw$pareto_k)); expect_gt(pw$n_eff, 1); expect_lte(pw$n_eff, 200)
  # ruling R23: r_eff comes from the chains, and PSIS's n_eff is the independent-draw (Kish) ESS times r_eff
  expect_equal(pw$r_eff, psis_r_eff(pw$loglik, f$chain))
  expect_equal(pw$kish_ess_independent, 1 / sum(pw$w^2))
  expect_equal(pw$n_eff, pw$kish_ess_independent * pw$r_eff)
  # strongly autocorrelated chains (each chain's draws in increasing Emax order): r_eff far below 1, n_eff far below Kish
  pa <- post_test_weights(f0, "H3", ev_rows, ob, ev_cache, seed = 3)
  expect_lt(pa$r_eff, 0.5); expect_lt(pa$n_eff, pa$kish_ess_independent / 2)
  emax <- inv_logit(f$draws[, "logit_Emax"])
  expect_lt(sum(pw$w * emax), mean(emax))                      # smaller drug effects gain weight
  expect_true(all(diff(pw$w[order(pw$loglik)]) >= -1e-15))    # smoothing keeps the order (truncation may tie the top weights)
  # the log likelihood is that of the predictions predict_trial() makes for these draws (one trial-level draw per trial)
  pred <- function(i) predict_jobs(list(list(fit = f, draw_rows = seq_len(200), rows = ev_rows[[i]], seed = stream_seed(3, 1, i))),
                                   ev_cache)[[1]]
  mf <- pred(1); mi <- pred(2)
  expect_equal(pw$loglik, stats::dnorm(0, mf[, 1] - mf[, 2], 0.3, log = TRUE) + stats::dnorm(0, mi[, 1] - mi[, 2], 0.4, log = TRUE))
  expect_error(post_test_weights(f, "H1", ev_rows, ob, ev_cache), "H3")
  expect_error(post_test_weights(f, "H3", ev_rows, ob[1, ], ev_cache), "innova")
  f$chain <- NULL
  expect_error(post_test_weights(f, "H3", ev_rows, ob, ev_cache), "chain")
})

test_that("psis_r_eff: loo::relative_eff of the ratios chain by chain, equal-length chains cut to the shortest", {
  set.seed(4); ll <- cumsum(stats::rnorm(40, 0, 0.3))           # autocorrelated log ratios
  ch <- rep(c(3, 7), each = 20)                                  # any chain ids: renumbered 1..K for loo
  expect_equal(psis_r_eff(ll, ch), loo::relative_eff(exp(ll - max(ll)), chain_id = rep(1:2, each = 20)))
  uneq <- c(rep(1, 18), rep(2, 22))                              # unequal lengths: each chain's first 18 draws
  expect_equal(psis_r_eff(ll, uneq), loo::relative_eff(exp(ll[c(1:18, 19:36)] - max(ll)), chain_id = rep(1:2, each = 18)))
  expect_error(psis_r_eff(ll, NULL), "chain")
  expect_error(psis_r_eff(ll, c(rep(1, 37), 2, 2, 2)), "at least 4")
})

test_that("thin_fit keeps the thinned draws' chains (ruling R23)", {
  f <- ev_fit("H1", n = 60); th <- thin_fit(f, 20)
  expect_equal(th$chain, f$chain[th$draw_index]); expect_length(th$chain, 20)
  expect_null(thin_fit(within(f, rm(chain)), 20)$chain)
})

# ---- dose-ordering design (D11) ----
test_that("contrast_mvn_lpd is the multivariate normal mixture density of contrasts that share the placebo arm", {
  set.seed(3); C <- matrix(stats::rnorm(6), 2); M <- matrix(stats::rnorm(12), 4); w <- c(0.1, 0.2, 0.3, 0.4)
  S <- (1.8^2 / 50) * (diag(3) + 1)                            # each contrast is arm minus the shared placebo arm
  dm <- function(x, m) -0.5 * (3 * log(2 * pi) + as.numeric(determinant(S)$modulus) + drop(t(x - m) %*% solve(S, x - m)))
  ref <- vapply(1:2, function(i) log(sum(w * exp(vapply(1:4, function(s) dm(C[i, ], M[s, ]), 0)))), 0)
  expect_equal(contrast_mvn_lpd(C, M, w, sd = 1.8, n = 50), ref, tolerance = 1e-10)
})

ev_post <- function(n = 100) ev_fits(n)

test_that("dose_ordering: zero under the null, opposite orderings under H1 and H3, and the design metrics", {
  d <- dose_ordering(ev_post(), ev_cache, day = 30, n_grid = c(10, 400), sd_change = 1.8, mcid = c(1, 0.5), n_sim = 300,
                     seed = 2, baseline_nrs = 6)
  pd <- d[d$metric == "predicted_difference", ]
  expect_equal(nrow(pd), 9)
  # ruling R20: the interval of the TRUE difference carries script 06's names; nothing here is a predictive interval
  expect_true(all(c("pred_median", "true_lo90", "true_hi90") %in% names(d)))
  expect_false(any(c("lo90", "hi90", "q05", "q50", "q95", "pred_lo90", "pred_hi90") %in% names(d)))
  expect_true(all(pd[pd$hypothesis == "null", c("mean", "pred_median", "true_lo90", "true_hi90")] == 0))   # no drug term
  h1 <- pd[pd$hypothesis == "H1", ]; h3 <- pd[pd$hypothesis == "H3", ]
  expect_lt(h1$mean[h1$dose_mg == 0.5], h1$mean[h1$dose_mg == 4.5])   # H1: more benefit (more negative) at the low dose
  expect_lt(h3$mean[h3$dose_mg == 4.5], h3$mean[h3$dose_mg == 0.5])   # H3: more benefit at 4.5 mg
  expect_true(all(pd$true_lo90 <= pd$pred_median & pd$pred_median <= pd$true_hi90))
  mc <- d[d$metric == "p_benefit_ge_mcid", ]
  expect_equal(nrow(mc), 9 * 2); expect_true(all(mc$value[mc$hypothesis == "null"] == 0))
  m1 <- mc[mc$mcid_nrs == 1, ]; m05 <- mc[mc$mcid_nrs == 0.5, ]
  expect_equal(paste(m1$hypothesis, m1$dose_mg), paste(m05$hypothesis, m05$dose_mg))
  expect_true(all(m05$value >= m1$value))                        # a smaller MCID is reached at least as often
  expect_true(any(m05$value > m1$value))
  as <- d[d$metric == "assurance_low_vs_top", ]
  expect_setequal(unique(as$contrast), c("0.5 mg vs 4.5 mg", "1.5 mg vs 4.5 mg"))
  expect_equal(as$value[as$hypothesis == "null"], rep(0.05, 4), tolerance = 1e-12)       # no difference: the test's size
  expect_true(all(as$value[as$hypothesis != "null" & as$n_per_arm == 400] > as$value[as$hypothesis != "null" & as$n_per_arm == 10]))
  pc <- d[d$metric == "p_correct_class", ]
  expect_equal(nrow(pc), 3 * 2)
  expect_true(all(pc$value[pc$n_per_arm == 400] > 0.9))         # well-separated classes are recovered with a large trial
  expect_true(all(pc$value[pc$n_per_arm == 400] >= pc$value[pc$n_per_arm == 10]))
  expect_true(all(d$kish_ess_independent[d$metric == "predicted_difference"] > 99.99))   # uniform weights: number of draws
  expect_error(dose_ordering(ev_post(), ev_cache, doses = c(0.5, 2), day = 30, n_grid = 10, sd_change = 1.8, mcid = 1,
                             n_sim = 10, baseline_nrs = 6), "2 mg")
  one <- ev_post(); one$H1$chain <- rep(1, 100)                   # ruling R22: the design analysis needs two chains too
  expect_error(dose_ordering(one, ev_cache, day = 30, n_grid = 10, sd_change = 1.8, mcid = 1, n_sim = 10, baseline_nrs = 6),
               "at least 2 chains")
})

test_that("dose_ordering uses the post-test weights", {
  p <- ev_post(); e <- inv_logit(p$H3$draws[, "logit_Emax"])
  p$H3$weights <- ifelse(e < stats::median(e), 1, 1e-9); p$H3$weights <- p$H3$weights / sum(p$H3$weights)
  a <- dose_ordering(ev_post(), ev_cache, day = 30, n_grid = 10, sd_change = 1.8, mcid = 1, n_sim = 50, seed = 2, baseline_nrs = 6)
  b <- dose_ordering(p, ev_cache, day = 30, n_grid = 10, sd_change = 1.8, mcid = 1, n_sim = 50, seed = 2, baseline_nrs = 6)
  k <- function(x) x$mean[x$metric == "predicted_difference" & x$hypothesis == "H3" & x$dose_mg == 4.5]
  expect_gt(k(b), k(a))                                          # weight on the smaller effects: less benefit predicted
  expect_lt(b$kish_ess_independent[b$metric == "predicted_difference" & b$hypothesis == "H3"][1], 51)
})

test_that("h1_peak_dose: quantiles of the peak dose and P(peak at or below each grid dose), weighted by the post-test weights", {
  grid <- c(0.25, 0.5, 1.5, 4.5)
  p <- h1_peak_dose(ev_fit("H1", n = 30), ev_cache, grid, day = 30, n_draws = 40, seed = 1)
  expect_true(all(c("quantity", "dose_mg", "value") %in% names(p)))
  q <- p[grepl("^peak_dose_q", p$quantity), ]
  expect_equal(q$quantity, c("peak_dose_q05", "peak_dose_q25", "peak_dose_q50", "peak_dose_q75", "peak_dose_q95"))
  expect_true(all(q$value == 0.5))                               # Emax RO (1 - RO) peaks at 0.5 mg for every draw
  cdf <- p[p$quantity == "p_peak_at_or_below", ]
  expect_equal(cdf$dose_mg, grid); expect_equal(cdf$value, c(0, 1, 1, 1))
  # two kinds of draws: gamma 1 peaks at 0.5 mg, gamma 0.1 at 4.5 mg; the weights decide which are sampled
  f <- ev_fit("H1", n = 40); f$draws[21:40, "log_gamma"] <- log(0.1)
  f$weights <- c(rep(0, 20), rep(1 / 20, 20))
  w <- h1_peak_dose(f, ev_cache, grid, day = 30, n_draws = 50, seed = 1)
  expect_equal(w$value[w$quantity == "peak_dose_q05"], 4.5)
  f$weights <- NULL; u <- h1_peak_dose(f, ev_cache, grid, day = 30, n_draws = 400, seed = 1)
  expect_lt(abs(u$value[u$quantity == "p_peak_at_or_below" & u$dose_mg == 0.5] - 0.5), 0.1)   # half the draws each way
  expect_equal(u$value[u$quantity == "p_peak_at_or_below" & u$dose_mg == 4.5], 1)
  expect_error(h1_peak_dose(ev_fit("H3"), ev_cache, grid), "H1")
  expect_error(h1_peak_dose(ev_fit("H1"), ev_cache, c(0.5, 3)), "3 mg")
})

# ---- provenance (D6, ruling R18) ----
prov_wcsv <- function(d, f) { dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE); utils::write.csv(d, f, row.names = FALSE) }
prov_elpd <- function(e) data.frame(hypothesis = c("H0", "H1", "H2", "H3"), elpd_primary = e, mcse_elpd_primary = 0.01,
                                    primary_endpoints = "final d84 + innova d90")
prov_root <- function(layout = c("repo", "sibling")) {
  layout <- match.arg(layout)
  top <- normalizePath(tempfile("prov_"), winslash = "/", mustWork = FALSE); root <- file.path(top, "model_v5")
  res <- file.path(root, "output", "results"); dir.create(res, recursive = TRUE)
  prov_wcsv(data.frame(id = c("fpdose_k0.1", "fpdose_k1", "linear_k0.1", "linear_k1"), pk_structure = c("fp_dose", "fp_dose", "linear", "linear"),
                       kpuu_BN = c(0.1, 1, 0.1, 1), is_reference = c(TRUE, FALSE, FALSE, FALSE),
                       is_coreference = c(FALSE, FALSE, TRUE, FALSE), smoke_run = FALSE), file.path(res, "scenario_grid.csv"))
  prov_wcsv(data.frame(id = c("fpdose_k0.1", "fpdose_k1", "linear_k0.1", "linear_k1"), pk_structure = c("fp_dose", "fp_dose", "linear", "linear"),
                       kpuu_BN = c(0.1, 1, 0.1, 1), d2_consistent = c(TRUE, FALSE, TRUE, TRUE), mean_RO_4.5 = 0.8,
                       elpd_H0 = -0.7, elpd_H1 = c(-1.5, -1.6, -2.3, -2.4), elpd_H2 = -0.7, elpd_H3 = c(-2.4, -2.5, -2.4, -2.5),
                       lr_H0_H1 = 1, lr_H0_H3 = 1, lr_H1_H3 = 1, elpd_ext_H0 = -1, elpd_ext_H1 = -2, elpd_ext_H3 = -3),
            file.path(res, "scenario_summary.csv"))
  arch <- if (layout == "repo") file.path(root, "run_archive") else file.path(top, "run_archive")
  prov_wcsv(prov_elpd(c(-0.669, -2.115, -0.669, -2.571)), file.path(arch, "clean_run_2026-10-08_preR4_verified", "results", "sensitivity_stage_A", "test_elpd.csv"))
  prov_wcsv(prov_elpd(c(-0.669, -2.338, -0.669, -2.571)), file.path(arch, "clean_run_2026-10-08_preR4_verified", "results", "test_elpd.csv"))
  prov_wcsv(prov_elpd(c(-0.669, -2.372, -0.669, -2.466)), file.path(arch, "linear_bested_pk_sensitivity_2026-10-08", "results", "test_elpd.csv"))
  prov_wcsv(prov_elpd(c(-0.669, -2.0, -0.669, -2.6)), file.path(arch, "r4_primary_run_2026-10-08", "results", "sensitivity_stage_A", "test_elpd.csv"))
  prov_wcsv(prov_elpd(c(-0.669, -3.1, -0.669, -2.6)), file.path(arch, "r4_primary_run_2026-10-08", "results", "sensitivity_stage_A2", "test_elpd.csv"))
  # this run's binding-stage sensitivity passes (design D6; R5 verification I3): the R5 run's values
  prov_wcsv(prov_elpd(c(-0.6690123, -3.3127118, -0.6687131, -2.4804132)), file.path(res, "sensitivity_stage_A", "test_elpd.csv"))
  prov_wcsv(prov_elpd(c(-0.6690123, -3.0921598, -0.6687131, -2.4804132)), file.path(res, "sensitivity_stage_A2", "test_elpd.csv"))
  list(root = root, archive = arch)
}

test_that("resolve_archive_root: <root>/run_archive first, then <root>/../run_archive, else an error naming both", {
  r <- prov_root("repo"); expect_equal(resolve_archive_root(r$root), normalizePath(r$archive, winslash = "/"))
  dir.create(file.path(dirname(r$root), "run_archive"))           # both exist: the public-repo layout wins
  expect_equal(resolve_archive_root(r$root), normalizePath(r$archive, winslash = "/"))
  s <- prov_root("sibling"); expect_equal(resolve_archive_root(s$root), normalizePath(s$archive, winslash = "/"))
  unlink(s$archive, recursive = TRUE)
  expect_error(resolve_archive_root(s$root), "run_archive.*run_archive")
})

test_that("provenance_table: the archived variants and every current scenario, labeled, with LRs and source files", {
  r <- prov_root("sibling"); p <- provenance_table(r$root, resolve_archive_root(r$root))
  expect_equal(names(p), c("scenario", "analysis", "pk_structure", "binding_stage", "kpuu_BN", "label", "reason", "elpd_H0",
                           "elpd_H1", "elpd_H3", "lr_H0_H1", "lr_H0_H3", "source_file"))
  expect_equal(nrow(p), 5 + 4 + 2)                                   # archived, current scenarios, this run's stages A and A2
  expect_true(all(p$label %in% c("pre-specified", "post hoc", "added at review (2026-11)")))
  expect_equal(sum(p$label == "pre-specified"), 1)
  ps <- p[p$label == "pre-specified", ]
  expect_equal(c(ps$pk_structure, ps$binding_stage, ps$kpuu_BN), c("high_dose_only", "A", "1"))
  expect_equal(ps$source_file, "clean_run_2026-10-08_preR4_verified/results/sensitivity_stage_A/test_elpd.csv")
  expect_equal(ps$lr_H0_H1, exp(-0.669 + 2.115)); expect_equal(ps$lr_H0_H3, exp(-0.669 + 2.571))
  # the archived R4 stage A2 row stays (kpuu_BN 1); this run's stage A2 row is a separate row at the reference kpuu_BN
  a2 <- p[p$binding_stage == "A2" & p$kpuu_BN == 1, ]
  expect_equal(c(a2$pk_structure, a2$label, a2$source_file),
               c("fp_dose", "post hoc", "r4_primary_run_2026-10-08/results/sensitivity_stage_A2/test_elpd.csv"))
  expect_equal(a2$lr_H0_H1, exp(-0.669 + 3.1))
  r4a <- p[p$binding_stage == "A" & p$pk_structure == "fp_dose" & p$kpuu_BN == 1, ]
  expect_equal(r4a$source_file, "r4_primary_run_2026-10-08/results/sensitivity_stage_A/test_elpd.csv")
  now <- p[grepl("^This run", p$analysis), ]
  expect_equal(now$binding_stage, c("A", "A2"))
  expect_true(all(is.na(now$scenario)))                              # not a scenario: no per-trial LRs or weights downstream
  expect_equal(now$pk_structure, c("fp_dose", "fp_dose")); expect_equal(now$kpuu_BN, c(0.1, 0.1))   # the reference scenario's
  expect_equal(now$label, c("post hoc", "post hoc"))
  expect_equal(now$source_file, c("output/results/sensitivity_stage_A/test_elpd.csv", "output/results/sensitivity_stage_A2/test_elpd.csv"))
  expect_equal(now$lr_H0_H1, exp(-0.6690123 - c(-3.3127118, -3.0921598)))
  expect_equal(round(now$lr_H0_H1, 2), c(14.07, 11.28)); expect_equal(round(now$lr_H0_H3, 2), c(6.12, 6.12))   # the R5 values
  expect_match(now$analysis[1], "stage A binding.*fp_dose.*kpuu_BN 0.1"); expect_match(now$analysis[2], "stage A2 binding.*Rabiner")
  expect_match(now$reason[1], "failed its held-out PET test"); expect_match(now$reason[2], "Rabiner-only bound")
  expect_true(all(grepl("kpuu_BN 0.1", now$reason)))
  cur <- p[!is.na(p$scenario), ]
  expect_equal(cur$scenario, c("fpdose_k0.1", "fpdose_k1", "linear_k0.1", "linear_k1"))
  expect_true(all(cur$source_file == "output/results/scenario_summary.csv" & cur$binding_stage == "J"))
  expect_equal(cur$label, c("added at review (2026-11)", "post hoc", "added at review (2026-11)", "post hoc"))
  expect_equal(cur$lr_H0_H1, exp(-0.7 - c(-1.5, -1.6, -2.3, -2.4)))   # recomputed from the elpd
  expect_match(cur$reason[1], "reference"); expect_match(cur$reason[3], "co-reference")
  expect_match(cur$reason[2], "central-exclusion")                   # d2_consistent FALSE is stated
  expect_true(all(nzchar(p$reason)))
  expect_false(any(grepl("favour|labell|normalis|colour", p$reason)))  # American spelling
  unlink(file.path(r$archive, "r4_primary_run_2026-10-08", "results", "sensitivity_stage_A2", "test_elpd.csv"))
  expect_error(provenance_table(r$root, r$archive), "sensitivity_stage_A2/test_elpd.csv")
  bad <- prov_elpd(c(-0.669, -3.1, -0.669, -2.6)); bad$primary_endpoints <- "final d84 + innova d90, d180, d365"
  prov_wcsv(bad, file.path(r$archive, "r4_primary_run_2026-10-08", "results", "sensitivity_stage_A2", "test_elpd.csv"))
  expect_error(provenance_table(r$root, r$archive), "sensitivity_stage_A2/test_elpd.csv: the elpd must be the primary held-out score")
  r3 <- prov_root("repo"); unlink(file.path(r3$root, "output", "results", "sensitivity_stage_A", "test_elpd.csv"))   # this run's pass
  expect_error(provenance_table(r3$root, r3$archive), "missing input .*output/results/sensitivity_stage_A/test_elpd.csv")
  r2 <- prov_root("repo"); unlink(file.path(r2$root, "output", "results", "scenario_summary.csv"))
  expect_error(provenance_table(r2$root, r2$archive), "scenario_summary.csv")
  g <- utils::read.csv(file.path(r2$root, "output", "results", "scenario_grid.csv")); g$smoke_run <- TRUE
  prov_wcsv(g, file.path(r2$root, "output", "results", "scenario_grid.csv"))
  expect_error(provenance_table(r2$root, r2$archive), "smoke")
})

test_that("evidence_scenario_inputs: the reference from the primary pass, the co-reference from its pass and 03b's cache", {
  r <- prov_root("repo"); res <- file.path(r$root, "output", "results")
  writeLines("J", file.path(res, "binding_stage.txt"))
  for (f in c("test_predictions.csv", "test_elpd.csv")) { writeLines("x", file.path(res, f))
    dir.create(file.path(res, "scenario_linear_k0.1"), showWarnings = FALSE); writeLines("x", file.path(res, "scenario_linear_k0.1", f)) }
  for (h in c("H0", "H1", "H3")) { saveRDS(1, file.path(res, sprintf("posterior_%s.rds", h)))
    saveRDS(1, file.path(res, "scenario_linear_k0.1", sprintf("posterior_%s.rds", h))) }
  saveRDS(1, file.path(res, "exposure_cache_J.rds"))
  expect_error(evidence_scenario_inputs(r$root), "scenarios/linear_k0.1/exposure_cache_J.rds")   # never another scenario's cache
  dir.create(file.path(res, "scenarios", "linear_k0.1"), recursive = TRUE)
  saveRDS(2, file.path(res, "scenarios", "linear_k0.1", "exposure_cache_J.rds"))
  s <- evidence_scenario_inputs(r$root)
  expect_equal(vapply(s, `[[`, "", "id"), c("fpdose_k0.1", "linear_k0.1"))
  expect_equal(vapply(s, `[[`, "", "role"), c("reference", "co-reference"))
  expect_equal(normalizePath(s[[1]]$dir, winslash = "/"), normalizePath(res, winslash = "/"))
  expect_equal(normalizePath(s[[2]]$dir, winslash = "/"), normalizePath(file.path(res, "scenario_linear_k0.1"), winslash = "/"))
  expect_equal(readRDS(s[[2]]$cache_file), 2)
  unlink(file.path(res, "scenario_linear_k0.1", "posterior_H1.rds"))
  expect_error(evidence_scenario_inputs(r$root), "scenario_linear_k0.1/posterior_H1.rds")
  g <- utils::read.csv(file.path(res, "scenario_grid.csv")); g$is_coreference <- FALSE
  prov_wcsv(g, file.path(res, "scenario_grid.csv"))
  expect_error(evidence_scenario_inputs(r$root), "co-reference")
})

test_that("script 13: no stub marker, the stage-B gate, test data only through read_test_data, scenarios from the grid", {
  s <- readLines(file.path(repo, "scripts", "13_evidence_and_design.R"))
  expect_false(any(grepl(PENDING_STUB_MARKER, s, fixed = TRUE)))
  expect_true(any(grepl("assert_frozen(\"B\")", s, fixed = TRUE)))
  expect_true(any(grepl("read_test_data(\"data/test/trials_test.csv\", \"B\")", s, fixed = TRUE)))
  hit <- grepl("data/test", s, fixed = TRUE) | grepl("data\\test", s, fixed = TRUE)
  expect_true(all(grepl("read_test_data(", s[hit], fixed = TRUE)))
  expect_true(any(grepl("evidence_scenario_inputs(", s, fixed = TRUE)))   # reads scenario_grid.csv; refuses a smoke grid
  expect_false(any(grepl("fpdose_k|linear_k", s)))                        # scenario ids are never hard-coded
  expect_true(any(grepl("with_cluster(", s, fixed = TRUE)))
  expect_true(any(grepl("model_recovery_n_sim", s, fixed = TRUE)) && any(grepl("mcid_nrs", s, fixed = TRUE)))
  expect_true(any(grepl("needs positive finite value(s) for", s, fixed = TRUE)))   # the option keys are validated
  expect_true(any(grepl("pareto_k > PARETO_K_RELIABLE", s, fixed = TRUE)))         # ruling R23: a high k is warned about
  expect_true(any(grepl("check_primary_endpoints(", s, fixed = TRUE)))
  for (f in c("heldout_likelihood_ratios.csv", "heldout_weights.csv", "provenance_table.csv", "model_recovery_confusion.csv",
              "model_recovery_lr.csv", "model_recovery_tail.csv", "dose_ordering_design.csv", "h1_peak_dose.csv"))
    expect_true(any(grepl(f, s, fixed = TRUE)), info = f)
})
