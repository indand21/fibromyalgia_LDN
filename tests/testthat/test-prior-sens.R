# R5 D7 (Task 11, script 15): power-scaling prior sensitivity of the posteriors and of the held-out elpd, and the prior
# sampler that shares log_prior()'s specification.
repo <- normalizePath(file.path("..", ".."), winslash = "/")
ps_priors <- read_dataset(file.path(repo, "data", "priors", "placebo_priors.csv"))
PS_TRIALS <- c("younger2013", "final")                 # two training trials, so two eta terms

# Draws scattered around the initial values, stored chain after chain as script 04 stores them.
ps_fit <- function(hyp, n = 10, n_chains = 2, seed = 1, drop_kd = FALSE, sd = 0.7) {
  p0 <- init_par(hyp, PS_TRIALS)
  if (drop_kd) p0 <- p0[names(p0) != "log10_Kd_OGFr"]
  d <- with_mt_seed(seed, t(vapply(seq_len(n), function(i) p0 + stats::rnorm(length(p0), 0, sd), p0)))
  list(hyp = hyp, draws = d, chain = rep(seq_len(n_chains), each = ceiling(n / n_chains))[seq_len(n)])
}

test_that("group log priors sum to log_prior, for every hypothesis (10 draws)", {
  expect_equal(prior_groups("H0")$drug, character(0))
  expect_equal(prior_groups("H1")$drug, c("logit_Emax", "log_kA", "log_gamma"))
  expect_equal(prior_groups("H2")$drug, "logit_Emax")
  expect_equal(prior_groups("H3")$drug, c("logit_Emax", "log10_Kd_OGFr"))
  for (h in c("H0", "H1", "H2", "H3"))
    expect_setequal(prior_groups(h)$placebo, c("mu_p", "log_tau", "eta", "log_kpbo", "log_kout", "log_sigma_rel"))
  expect_error(prior_groups("H9"), "H9")
  for (h in c("H0", "H1", "H2", "H3")) for (kd in if (h == "H3") c(FALSE, TRUE) else FALSE) {
    f <- ps_fit(h, drop_kd = kd)
    g <- draw_log_prior_groups(f, h, ps_priors, PS_TRIALS, prior_groups(h))
    expect_equal(dim(g), c(10L, 2L)); expect_equal(colnames(g), c("drug", "placebo"))
    lp <- vapply(seq_len(10), function(i) log_prior(f$draws[i, ], h, ps_priors, PS_TRIALS), 0)
    expect_true(all(is.finite(lp)))
    expect_lt(max(abs(rowSums(g) - lp)), 1e-10)
  }
  # the drug group holds exactly the drug terms: by hand for H1 (Emax ~ U(0, 1) on the logit scale, kA, gamma)
  d <- ps_fit("H1")$draws
  g1 <- draw_log_prior_groups(ps_fit("H1"), "H1", ps_priors, PS_TRIALS, prior_groups("H1"))
  z <- d[, "logit_Emax"]
  hand <- stats::plogis(z, log.p = TRUE) + stats::plogis(-z, log.p = TRUE) +
    stats::dnorm(d[, "log_kA"], log(0.1), 1, log = TRUE) + stats::dnorm(d[, "log_gamma"], 0, 0.5, log = TRUE)
  expect_lt(max(abs(g1[, "drug"] - hand)), 1e-12)
  expect_true(all(draw_log_prior_groups(ps_fit("H0"), "H0", ps_priors, PS_TRIALS, prior_groups("H0"))[, "drug"] == 0))
  # a prior term that no group claims stops the decomposition instead of dropping it
  bad <- prior_groups("H1"); bad$placebo <- setdiff(bad$placebo, "log_kout")
  expect_error(draw_log_prior_groups(ps_fit("H1"), "H1", ps_priors, PS_TRIALS, bad), "log_kout")
})

# A thinned fit with four chains, its group log priors, and held-out predictions that move with Emax, so the drug prior
# changes the held-out score.
ps_heldout <- function(n = 400) {
  f <- ps_fit("H1", n = n, n_chains = 4, seed = 3, sd = 0.3)
  f$log_prior_groups <- draw_log_prior_groups(f, "H1", ps_priors, PS_TRIALS, prior_groups("H1"))
  e <- inv_logit(f$draws[, "logit_Emax"])
  pred <- with_mt_seed(5, cbind(final = -2 * e + stats::rnorm(n, 0, 0.2), innova = -1.5 * e + stats::rnorm(n, 0, 0.2)))
  list(fit = f, heldout = list(obs = data.frame(trial = c("final", "innova"), obs = c(-0.34, 0.31), se = c(0.31, 0.42),
                                                stringsAsFactors = FALSE), pred = pred))
}

test_that("alpha = 1 leaves elpd unchanged; other alphas reweight by PSIS-smoothed prior ratios with r_eff from the chains", {
  x <- ps_heldout(); f <- x$fit; ho <- x$heldout
  base <- sum(vapply(1:2, function(i) lpd_normal(ho$obs$obs[i], ho$pred[, i], ho$obs$se[i]), 0))
  for (g in c("drug", "placebo")) {
    one <- powerscale_elpd(f, "H1", g, alphas = 1, heldout = ho)
    expect_lt(abs(one$elpd - base), 1e-10)
    expect_true(is.na(one$pareto_k))                   # prior^0 = 1 for every draw: nothing to smooth
  }
  r <- powerscale_elpd(f, "H1", "drug", heldout = ho)
  expect_equal(names(r)[1:4], c("group", "alpha", "elpd", "pareto_k"))
  expect_equal(r$alpha, c(0.8, 0.9, 1.1, 1.25)); expect_true(all(r$group == "drug"))
  expect_true(all(is.finite(r$elpd) & is.finite(r$pareto_k)))
  expect_false(isTRUE(all.equal(r$elpd, rep(base, 4))))
  # by hand at alpha = 1.25: ratios prior_drug^0.25, PSIS-smoothed with r_eff from the chain ids (ruling R23)
  lr <- 0.25 * f$log_prior_groups[, "drug"]
  ps <- loo::psis(lr, r_eff = psis_r_eff(lr, f$chain))
  w <- as.vector(stats::weights(ps, log = FALSE, normalize = TRUE))
  hand <- sum(vapply(1:2, function(i) log(sum(w * stats::dnorm(ho$obs$obs[i], ho$pred[, i], ho$obs$se[i]))), 0))
  expect_lt(abs(r$elpd[r$alpha == 1.25] - hand), 1e-10)
  expect_equal(r$pareto_k[r$alpha == 1.25], ps$diagnostics$pareto_k)
  # an empty group (H0 has no drug prior term): NA rows with a note, no error
  f0 <- ps_fit("H0", n = 400, n_chains = 4, seed = 3, sd = 0.3)
  f0$log_prior_groups <- draw_log_prior_groups(f0, "H0", ps_priors, PS_TRIALS, prior_groups("H0"))
  e0 <- powerscale_elpd(f0, "H0", "drug", heldout = ho)
  expect_equal(nrow(e0), 4); expect_true(all(is.na(e0$elpd) & is.na(e0$pareto_k)))
  expect_true(all(grepl("no drug prior term", e0$note)))
  expect_true(all(is.finite(powerscale_elpd(f0, "H0", "placebo", heldout = ho)$elpd)))
  # the weights need the draws' chains (ruling R23)
  nc <- f; nc$chain <- NULL
  expect_error(powerscale_elpd(nc, "H1", "drug", heldout = ho), "chain")
  expect_error(powerscale_elpd(f, "H3", "drug", heldout = ho), "H3")
})

test_that("sample_prior draws the priors log_prior() evaluates: analytic mean and SD of every prior family", {
  n <- 40000
  d1 <- sample_prior(n, "H1", ps_priors, PS_TRIALS, seed = 11)
  d3 <- sample_prior(n, "H3", ps_priors, PS_TRIALS, seed = 12)
  expect_equal(colnames(d1), names(init_par("H1", PS_TRIALS))); expect_equal(nrow(d1), n)
  expect_equal(colnames(d3), names(init_par("H3", PS_TRIALS)))
  # mean and SD within 5 Monte Carlo SEs (the SE of the SD from the sample's own fourth moment)
  moments_ok <- function(x, m, s, what) {
    se_m <- s / sqrt(length(x)); se_s <- sqrt(max(mean((x - mean(x))^4) - stats::var(x)^2, 0) / length(x)) / (2 * s)
    expect_true(abs(mean(x) - m) < 5 * se_m, info = paste(what, "mean", mean(x), "vs", m))
    expect_true(abs(stats::sd(x) - s) < 5 * se_s, info = paste(what, "SD", stats::sd(x), "vs", s))
  }
  # normal
  moments_ok(d1[, "mu_p"], logit(0.1114), 0.1206, "mu_p")
  moments_ok(d1[, "log_kpbo"], log(0.106), 0.00833 / 0.106, "log_kpbo")
  moments_ok(d1[, "log_kout"], log(0.1), 1, "log_kout")
  moments_ok(d1[, "log_kA"], log(0.1), 1, "log_kA")
  moments_ok(d1[, "log_gamma"], 0, 0.5, "log_gamma")
  moments_ok(d3[, "log10_Kd_OGFr"], 0, 2, "log10_Kd_OGFr")
  # half-normal(s) on the natural scale: mean s sqrt(2 / pi), SD s sqrt(1 - 2 / pi)
  moments_ok(exp(d1[, "log_tau"]), 0.5 * sqrt(2 / pi), 0.5 * sqrt(1 - 2 / pi), "tau")
  moments_ok(exp(d3[, "log_sigma_rel"]), 0.05 * sqrt(2 / pi), 0.05 * sqrt(1 - 2 / pi), "sigma_rel")
  # uniform: Emax ~ U(0, 1)
  moments_ok(inv_logit(d1[, "logit_Emax"]), 0.5, sqrt(1 / 12), "Emax H1")
  moments_ok(inv_logit(d3[, "logit_Emax"]), 0.5, sqrt(1 / 12), "Emax H3")
  # hierarchical normal: eta | tau ~ N(0, tau), so eta / tau ~ N(0, 1) and the marginal SD is sqrt(E tau^2) = 0.5
  for (t in PS_TRIALS) {
    moments_ok(d1[, paste0("eta_", t)], 0, 0.5, paste("eta", t))
    moments_ok(d1[, paste0("eta_", t)] / exp(d1[, "log_tau"]), 0, 1, paste("eta / tau", t))
  }
  # the two trials' etas are independent given tau: their standardized values are uncorrelated (SE of r: 1 / sqrt(n))
  expect_lt(abs(stats::cor(d1[, "eta_younger2013"] / exp(d1[, "log_tau"]), d1[, "eta_final"] / exp(d1[, "log_tau"]))), 5 / sqrt(n))
  # on the sampler's own scale every column has the closed-form prior SD that test-reporting.R checks against log_prior()
  for (v in colnames(d1)) expect_equal(stats::sd(d1[, v]), prior_sd_on_sampler_scale(v, ps_priors), tolerance = 0.03, info = v)
  # H0 has no drug parameter; a fit without a free Kd has no Kd column; every draw lies in log_prior()'s support
  expect_equal(colnames(sample_prior(5, "H0", ps_priors, PS_TRIALS, seed = 1)), names(init_par("H0", PS_TRIALS)))
  nokd <- setdiff(names(init_par("H3", PS_TRIALS)), "log10_Kd_OGFr")
  expect_equal(colnames(sample_prior(5, "H3", ps_priors, PS_TRIALS, par_names = nokd, seed = 1)), nokd)
  expect_true(all(is.finite(apply(d3[1:200, ], 1, log_prior, hyp = "H3", priors = ps_priors, trials = PS_TRIALS))))
  expect_identical(sample_prior(50, "H3", ps_priors, PS_TRIALS, seed = 2), sample_prior(50, "H3", ps_priors, PS_TRIALS, seed = 2))
  expect_false(identical(sample_prior(50, "H3", ps_priors, PS_TRIALS, seed = 2), sample_prior(50, "H3", ps_priors, PS_TRIALS, seed = 3)))
  expect_error(sample_prior(10, "H1", ps_priors, PS_TRIALS, par_names = c("mu_p", "log_new"), seed = 1), "log_new")
  expect_error(sample_prior(10, "H1", ps_priors[ps_priors$parameter != "kpbo_per_day", ], PS_TRIALS, seed = 1), "kpbo_per_day")
})

# ---- ruling R24: log_prior() from the shared specification reproduces the R4 function, the MCMC target of script 04 ----
# The R4 log_prior() (git 4b372a3, R/hypotheses.R), verbatim. At implementation the refactored function was also compared on
# every stored R4 posterior draw (4 x 120,000): bit-identical for all four hypotheses (Task 11 report).
log_prior_r4 <- function(par, hyp, priors, trials) {
  need <- c("pbo_rel_mean", "pbo_logit_sd", "kpbo_per_day")
  miss <- setdiff(need, priors$parameter)
  if (length(miss)) stop("priors missing required parameter(s): ", paste(miss, collapse = ", "))
  pv <- function(nm, col = "value") priors[[col]][priors$parameter == nm]
  kp <- log_scale_prior(priors, "kpbo_per_day")
  tau <- exp(par[["log_tau"]])
  lp <- stats::dnorm(par[["mu_p"]], logit(pv("pbo_rel_mean")), pv("pbo_logit_sd"), log = TRUE) +
    stats::dnorm(tau, 0, 0.5, log = TRUE) + par[["log_tau"]] +
    sum(stats::dnorm(par[paste0("eta_", trials)], 0, tau, log = TRUE)) +
    stats::dnorm(par[["log_kpbo"]], kp$mean, kp$sd, log = TRUE) +
    stats::dnorm(par[["log_kout"]], log(0.1), 1, log = TRUE) +
    stats::dnorm(exp(par[["log_sigma_rel"]]), 0, 0.05, log = TRUE) + par[["log_sigma_rel"]]
  if (hyp != "H0") { z <- par[["logit_Emax"]]
                     lp <- lp + stats::plogis(z, log.p = TRUE) + stats::plogis(-z, log.p = TRUE) }
  if (hyp == "H1") lp <- lp + stats::dnorm(par[["log_kA"]], log(0.1), 1, log = TRUE) +
    stats::dnorm(par[["log_gamma"]], 0, 0.5, log = TRUE)
  if ("log10_Kd_OGFr" %in% names(par)) lp <- lp + stats::dnorm(par[["log10_Kd_OGFr"]], 0, 2, log = TRUE)
  lp
}

test_that("log_prior() from the shared prior specification reproduces the R4 log_prior() bit for bit, every prior term", {
  # every hypothesis, H3 with and without a free Kd, one training trial (as fitted) and two; wide scatter reaches every term's tails
  seen <- character(0)
  for (tr in list("younger2013", PS_TRIALS)) for (h in c("H0", "H1", "H2", "H3")) for (kd in if (h == "H3") c(FALSE, TRUE) else FALSE) {
    p0 <- init_par(h, tr); if (kd) p0 <- p0[names(p0) != "log10_Kd_OGFr"]
    d <- with_mt_seed(7, t(vapply(1:60, function(i) p0 + stats::rnorm(length(p0), 0, 2), p0)))
    for (pr in list(ps_priors, ps_priors[c(3, 1, 2, 4, 5), ])) {          # row order of the curated file does not matter
      new <- apply(d, 1, log_prior, hyp = h, priors = pr, trials = tr)
      old <- apply(d, 1, log_prior_r4, hyp = h, priors = pr, trials = tr)
      expect_true(all(is.finite(old)))
      expect_identical(new, old, info = paste(h, length(tr), "trial(s)", if (kd) "Kd fixed" else ""))
      expect_lt(max(abs(new - old) / abs(old)), 1e-12)
    }
    seen <- union(seen, names(log_prior_terms(d[1, ], h, ps_priors, tr)))
  }
  expect_setequal(seen, names(prior_spec(ps_priors)))                    # every term of the specification was exercised
  # the terms add up to log_prior(), and every prior family is one the sampler can draw
  p <- init_par("H1", PS_TRIALS); lt <- log_prior_terms(p, "H1", ps_priors, PS_TRIALS)
  expect_equal(names(lt), c("mu_p", "log_tau", "eta", "log_kpbo", "log_kout", "log_sigma_rel", "logit_Emax", "log_kA", "log_gamma"))
  expect_lt(abs(sum(lt) - log_prior(p, "H1", ps_priors, PS_TRIALS)), 1e-12)
  expect_true(all(vapply(prior_spec(ps_priors), function(x) x$family, "") %in% c("normal", "half_normal", "hierarchical", "uniform_logit")))
  dup <- rbind(ps_priors, ps_priors[ps_priors$parameter == "pbo_logit_sd", ])
  expect_error(log_prior(p, "H1", dup, PS_TRIALS), "exactly one finite 'pbo_logit_sd'")
})

# ---- the training likelihood priorsense power-scales: the per-trial JOINT density (ruling R24) ----
ps_cache <- list("0" = data.frame(hour = 0:24, Cu_NTX = 0, Cu_BN = 0, RO = 0),
                 "0.5" = data.frame(hour = 0:24, Cu_NTX = 0.1, Cu_BN = 0, RO = 0.5),
                 "4.5" = data.frame(hour = 0:24, Cu_NTX = 0.9, Cu_BN = 0, RO = 0.95))
ps_arms <- data.frame(trial = rep(c("T", "U"), each = 2), arm = c("pbo", "ldn", "pbo", "ldn"), schedule = c("0:0", "0:4.5", "0:0", "0:0.5"),
                      day = c(28, 28, 20, 20), outcome = "pct_reduction", baseline_nrs = 6, mean = c(12, 25, 8, 15), se = c(2, 2, 3, 3),
                      stringsAsFactors = FALSE)
ps_fit2 <- function(n = 8) {
  p0 <- init_par("H1", c("T", "U")); p0[["log_sigma_rel"]] <- log(0.1)
  d <- with_mt_seed(4, t(vapply(seq_len(n), function(i) p0 + stats::rnorm(length(p0), 0, 0.3), p0)))
  list(hyp = "H1", fixed = list(IC50_TLR4 = 1e5, Kd_OGFr = NA), draws = d, chain = rep(1:2, each = n / 2), trials = c("T", "U"))
}

test_that("the training log-likelihood per trial is the JOINT density of the trial's arms; the trials add up to the fitted likelihood", {
  f <- ps_fit2()
  ll <- powerscale_sim_task(list(kind = "loglik", fit = f, arms = ps_arms, cache = ps_cache))
  expect_equal(dim(ll), c(8L, 2L)); expect_equal(colnames(ll), c("T", "U"))
  joint <- apply(f$draws, 1, function(p) log_lik_arms(p, "H1", ps_arms, ps_cache, f$fixed))
  expect_equal(rowSums(ll), joint, tolerance = 1e-12)
  expect_equal(ll[, "U"], apply(f$draws, 1, function(p) log_lik_arms(p, "H1", ps_arms[ps_arms$trial == "U", ], ps_cache, f$fixed)))
  # NOT the pointwise leave-one-out conditionals, which do not add up to the likelihood the posterior was fitted with
  cond <- apply(f$draws, 1, function(p) sum(log_lik_arms(p, "H1", ps_arms, ps_cache, f$fixed, pointwise = TRUE)))
  expect_gt(max(abs(rowSums(ll) - cond)), 0.01)
})

test_that("powerscale_simulations: predictions at script 06's per-trial seeds, paired across hypotheses, the same on a cluster", {
  tt <- data.frame(trial = c("final", "final", "innova"), stringsAsFactors = FALSE)
  expect_equal(heldout_seed(c("final", "INNOVA"), tt), c(8L, 9L))         # script 06: 7 + position in trials_test.csv
  # the guard that script 15 runs on script 06's lpd uses the same helper, so it checks the seeds actually used here
  expect_true(any(grepl("heldout_seed(t, tt)", deparse(primary_lpd_check), fixed = TRUE)))
  arm <- function(dose) data.frame(arm = c("ldn", "placebo"), schedule = c(paste0("0:", dose), "0:0"), day = 20, baseline_nrs = 6,
                                   stringsAsFactors = FALSE)
  rows <- list(final = arm(0.5), innova = arm(4.5))
  f1 <- ps_fit2(); f0 <- f1; f0$hyp <- "H0"; f0$draws <- f0$draws[, names(init_par("H0", c("T", "U")))]
  fits <- list(H1 = f1, H0 = f0)
  s <- powerscale_simulations(fits, ps_arms, rows, tt, ps_cache, block = 3L)
  expect_named(s$pred, c("H1", "H0")); expect_equal(dim(s$pred$H1), c(8L, 2L)); expect_equal(colnames(s$pred$H1), c("final", "innova"))
  p <- predict_trial(f1, rows$innova, ps_cache, n_draws = 8, seed = 9)
  expect_equal(s$pred$H1[, "innova"], p$pred[p$row == 1] - p$pred[p$row == 2])
  expect_equal(s$loglik$H1, powerscale_sim_task(list(kind = "loglik", fit = f1, arms = ps_arms, cache = ps_cache)))   # blocks rejoined
  expect_true(all(s$pred$H0 == 0))                                        # no drug term: the arms differ by nothing
  cl <- with_cluster(2, function(cl) powerscale_simulations(fits, ps_arms, rows, tt, ps_cache, block = 3L,
                                                            map = function(X, FUN) parallel::parLapplyLB(cl, X, FUN)), root = repo)
  expect_identical(cl, s)
})

# A posterior-like sample: prior draws resampled by a one-trial likelihood that pins Emax and kout and ignores gamma, in four chains.
ps_diag_fit <- function(hyp = "H1") {
  pr <- sample_prior(20000, hyp, ps_priors, "younger2013", seed = 21)
  e <- if (hyp == "H0") rep(0.3, 20000) else inv_logit(pr[, "logit_Emax"])
  lw <- stats::dnorm(0.3, e, 0.1, log = TRUE) + stats::dnorm(pr[, "log_kout"], log(0.2), 0.3, log = TRUE)
  keep <- with_mt_seed(22, sample.int(20000, 400, prob = exp(lw - max(lw))))
  d <- pr[keep, , drop = FALSE]
  f <- list(hyp = hyp, draws = d, chain = rep(1:4, each = 100), trials = "younger2013", fixed = list(IC50_TLR4 = 1e5, Kd_OGFr = NA))
  f$log_prior_groups <- draw_log_prior_groups(f, hyp, ps_priors, f$trials, prior_groups(hyp))
  list(fit = f, ll = cbind(younger2013 = lw[keep]))
}

test_that("powerscale_diagnostics: priorsense per group, parameter and alpha; a prior-only parameter reads strong prior / weak likelihood", {
  x <- ps_diag_fit(); vars <- colnames(x$fit$draws)
  d <- powerscale_diagnostics(x$fit, x$ll)
  expect_equal(names(d), c("hypothesis", "group", "group_terms", "variable", "alpha", "mean", "median", "sd", "q5", "q95", "cjs_dist",
                           "pareto_k", "prior_sensitivity", "likelihood_sensitivity", "diagnosis", "note"))
  expect_equal(nrow(d), 2 * length(vars) * 5)
  expect_equal(sort(unique(d$alpha)), c(0.8, 0.9, 1, 1.1, 1.25))
  expect_equal(unique(d$group_terms[d$group == "drug"]), "logit_Emax; log_kA; log_gamma")
  b <- d[d$alpha == 1 & d$group == "drug", ]                              # alpha = 1: the unscaled posterior
  expect_equal(b$mean, unname(colMeans(x$fit$draws)[b$variable])); expect_true(all(b$cjs_dist == 0 & is.na(b$pareto_k)))
  s <- d[d$alpha != 1, ]
  expect_true(all(is.finite(s$pareto_k) & s$cjs_dist >= 0)); expect_true(all(s$pareto_k < 0.7))
  expect_true(all(d$diagnosis %in% c("-", "potential prior-data conflict", "potential strong prior / weak likelihood")))
  # the likelihood is the same whichever prior group is scaled
  expect_equal(d$likelihood_sensitivity[d$group == "drug"], d$likelihood_sensitivity[d$group == "placebo"])
  # gamma's prior N(0, 0.5) alone shapes its posterior: power-scaling the drug prior narrows it (alpha > 1) or widens it (alpha < 1)
  g <- d[d$group == "drug" & d$variable == "log_gamma", ]; g <- g[order(g$alpha), ]
  expect_true(all(diff(g$sd) < 0))
  expect_gte(g$prior_sensitivity[1], 0.05); expect_lt(g$likelihood_sensitivity[1], 0.05)
  expect_equal(g$diagnosis[1], "potential strong prior / weak likelihood")
  expect_lt(d$prior_sensitivity[d$group == "placebo" & d$variable == "log_gamma"][1], 0.05)   # the placebo priors do not touch it
  # H0: the drug group is empty, its rows are NA with a note
  x0 <- ps_diag_fit("H0"); d0 <- powerscale_diagnostics(x0$fit, x0$ll)
  e0 <- d0[d0$group == "drug", ]
  expect_equal(nrow(e0), 6 * 5); expect_true(all(is.na(e0$mean) & is.na(e0$prior_sensitivity) & is.na(e0$diagnosis)))
  expect_true(all(grepl("H0 has no drug prior term", e0$note)))
  expect_true(all(is.finite(d0$prior_sensitivity[d0$group == "placebo"])))
  # priorsense gets the chains: unequal chains are refused
  bad <- x$fit; bad$chain <- rep(1:4, c(99, 101, 100, 100))
  expect_error(powerscale_diagnostics(bad, x$ll), "equally long chains")
})

test_that("ruling R25: power-scaling the sampler-scale terms gives Beta(alpha, alpha) on Emax and HN(x)^alpha x^(alpha - 1) on tau", {
  # reweight prior draws by term^(alpha - 1), the term being what log_prior_terms() evaluates (sampler scale, Jacobian included)
  d <- sample_prior(20000, "H1", ps_priors, "younger2013", seed = 31)
  lt <- t(apply(d, 1, log_prior_terms, hyp = "H1", priors = ps_priors, trials = "younger2013"))
  wmom <- function(x, lw) { w <- exp(lw - max(lw)); w <- w / sum(w); m <- sum(w * x)
    list(mean = m, var = sum(w * (x - m)^2), ess = 1 / sum(w^2)) }
  emax <- inv_logit(d[, "logit_Emax"]); tau <- exp(d[, "log_tau"])
  for (a in c(0.8, 1.25)) {
    e <- wmom(emax, (a - 1) * lt[, "logit_Emax"])
    # Beta(alpha, alpha): mean 1/2, variance 1 / (4 (2 alpha + 1)); priorsense's natural-scale U(0, 1)^alpha would stay U(0, 1)
    se_v <- sqrt(1 / 80 / e$ess)                                 # SE of a variance near the uniform's (fourth central moment 1/80)
    expect_lt(abs(e$mean - 0.5), 5 * sqrt(1 / 12 / e$ess))
    expect_lt(abs(e$var - 1 / (4 * (2 * a + 1))), 5 * se_v)
    expect_gt(abs(e$var - 1 / 12), 10 * se_v)
    # tau: density proportional to HN(x; 0.5)^alpha x^(alpha - 1); the natural-scale HN(x; 0.5)^alpha alone has another mean
    tm <- wmom(tau, (a - 1) * lt[, "log_tau"])
    f <- function(x, k) x^k * stats::dnorm(x, 0, 0.5)^a * x^(a - 1)
    target <- stats::integrate(f, 0, Inf, k = 1)$value / stats::integrate(f, 0, Inf, k = 0)$value
    natural <- 0.5 / sqrt(a) * sqrt(2 / pi)
    se_m <- sqrt(tm$var / tm$ess)
    expect_lt(abs(tm$mean - target), 5 * se_m); expect_gt(abs(tm$mean - natural), 10 * se_m)
  }
  # the statement travels with every note (one constant) and every header that describes the power-scaling
  expect_true(all(vapply(c("sampler's scale", "Jacobians", "Beta(alpha, alpha)", "HN(x)^alpha * x^(alpha - 1)", "natural-scale",
                           "cannot be power-scaled"), function(k) grepl(k, PS_CONVENTION_NOTE, fixed = TRUE), TRUE)))
  src <- paste(readLines(file.path(repo, "R", "prior_sens.R")), collapse = "\n")
  expect_gte(lengths(regmatches(src, gregexpr("Beta(alpha, alpha)", src, fixed = TRUE))), 4)   # header, constant, two functions
  s15 <- readLines(file.path(repo, "scripts", "15_prior_sensitivity.R"))
  expect_true(any(grepl("Beta(alpha, alpha)", s15[startsWith(s15, "#")], fixed = TRUE)))        # the script header
  expect_equal(sum(grepl("PS_CONVENTION_NOTE", s15, fixed = TRUE)), 2)                         # NOTE_DIAG and NOTE_ELPD
})

test_that("prior_posterior_marginals: n prior draws from sample_prior() and n thinned posterior draws per parameter, with groups", {
  f <- ps_diag_fit()$fit
  m <- prior_posterior_marginals(f, ps_priors, n = 50, seed = 3)
  expect_equal(names(m), c("hypothesis", "parameter", "group", "distribution", "draw", "value"))
  expect_equal(nrow(m), 2 * 50 * ncol(f$draws))
  pr <- m[m$distribution == "prior", ]; po <- m[m$distribution == "posterior", ]
  expect_equal(pr$value, as.vector(sample_prior(50, "H1", ps_priors, "younger2013", par_names = colnames(f$draws), seed = 3)))
  expect_equal(po$value, as.vector(thin_fit(f, 50)$draws))
  expect_equal(unique(m$group[m$parameter %in% c("logit_Emax", "log_kA", "log_gamma")]), "drug")
  expect_equal(unique(m$group[m$parameter %in% c("mu_p", "eta_younger2013", "log_sigma_rel")]), "placebo")
  expect_equal(as.vector(table(m$parameter, m$distribution)), rep(50L, 2 * ncol(f$draws)))
})

test_that("the marginals file is wide (hypothesis__parameter__distribution, 6 significant digits) and marginals_long() pivots it back", {
  x1 <- ps_diag_fit(); x0 <- ps_diag_fit("H0")
  long <- rbind(prior_posterior_marginals(x0$fit, ps_priors, n = 40, seed = 3), prior_posterior_marginals(x1$fit, ps_priors, n = 40, seed = 4))
  w <- marginals_wide(long)
  expect_equal(dim(w), c(40L, 2L * (6L + 9L)))
  expect_equal(names(w)[1:2], c("H0__mu_p__prior", "H0__log_tau__prior"))
  expect_true(all(c("H1__logit_Emax__posterior", "H1__eta_younger2013__prior", "H0__log_sigma_rel__posterior") %in% names(w)))
  expect_equal(w$H1__logit_Emax__posterior, signif(long$value[long$hypothesis == "H1" & long$parameter == "logit_Emax" &
                                                                long$distribution == "posterior"], 6))
  f <- tempfile(fileext = ".csv"); utils::write.csv(w, f, row.names = FALSE)
  back <- marginals_long(utils::read.csv(f))                   # the documented way to read the file
  ref <- long; ref$value <- signif(ref$value, 6)
  expect_equal(back, ref, tolerance = 1e-12)
  expect_error(marginals_long(data.frame(a = 1)), "hypothesis")
  bad <- long; bad$parameter[1] <- "log__x"
  expect_error(marginals_wide(bad), "contains")
})

test_that("script 15: no stub marker, the stage-B gate, test data only through read_test_data, R23 warnings, the three outputs", {
  s <- readLines(file.path(repo, "scripts", "15_prior_sensitivity.R")); txt <- paste(s, collapse = "\n")
  expect_false(any(grepl(PENDING_STUB_MARKER, s, fixed = TRUE)))
  expect_true(any(grepl("assert_frozen(\"B\")", s, fixed = TRUE)))
  expect_true(any(grepl("read_test_data(\"data/test/trials_test.csv\", \"B\")", s, fixed = TRUE)))
  hit <- grepl("data/test", s, fixed = TRUE) | grepl("data\\test", s, fixed = TRUE)
  expect_true(all(grepl("read_test_data(", s[hit], fixed = TRUE)))
  expect_false(grepl("scenario_grid|fpdose_k|linear_k", txt))           # the reference scenario only: the root's primary pass
  for (k in c("with_cluster(", "thin_fit, n_draws = PS_DRAWS", "PS_DRAWS <- 4000L", "MARGINAL_DRAWS <- 2000L", "primary_lpd_check(",
              "check_primary_endpoints(", "pareto_k > PARETO_K_RELIABLE", "heldout_primary_design(", "elpd_primary_reported",
              "prior_sensitivity.csv", "prior_sensitivity_elpd.csv", "prior_posterior_marginals.csv"))
    expect_true(grepl(k, txt, fixed = TRUE), info = k)
  expect_true(grepl("JOINT training log-likelihood", txt, fixed = TRUE))   # ruling R24, stated in the CSV note
  expect_true(grepl("Monte Carlo error only", txt, fixed = TRUE))
  expect_true(grepl("independent-draw Monte Carlo SEs", txt, fixed = TRUE) && grepl("optimistic", txt, fixed = TRUE))
  expect_true(grepl("marginals_wide(marg_out", txt, fixed = TRUE) && grepl("marginals_long()", txt, fixed = TRUE))
  expect_true(grepl("setdiff(c(\"hypothesis\", \"elpd_primary\", \"mcse_elpd_primary\"), names(el))", txt, fixed = TRUE))
  expect_false(grepl("favour|labell|normalis|colour|behaviour|modell|optimis(e|ed|ing|ation)|randomis", gsub("summarise_draws", "", txt)))
})
