# Script 15 (R5 design D7): prior sensitivity, a REPORT step run in the root after every pass (REPORT_STEPS in R/pipeline.R), on the
# REFERENCE scenario only: the primary pass's posteriors (output/results/posterior_H0..H3.rds) with the exposure cache of the stage in
# binding_stage.txt. The drug-term priors (Emax, kA, gamma, Kd_OGFr) and the placebo/disease priors are power-scaled separately at
# alpha 0.8, 0.9, 1.1 and 1.25 (R/prior_sens.R; priorsense 1.2.0, ruling R24). No prior is changed: every power-scaled quantity
# importance-reweights the existing draws. Power-scaling acts on log_prior()'s terms on the SAMPLER's scale, the log and logit
# Jacobians included, so the groups add up to log_prior() (ruling R25): power-scaling Emax's U(0, 1) prior means Beta(alpha, alpha)
# on Emax, and the half-normal scale priors of tau and sigma_rel become HN(x)^alpha * x^(alpha - 1). This departs from priorsense's
# documented natural-scale convention, under which a uniform prior cannot be power-scaled at all. Outputs:
#   prior_sensitivity.csv          priorsense diagnostics per hypothesis, prior group, parameter and alpha;
#   prior_sensitivity_elpd.csv     the primary held-out elpd (FINAL d84 + INNOVA d90) under importance weights, with Pareto k;
#   prior_posterior_marginals.csv  2,000 prior and 2,000 thinned posterior draws per parameter, for plotting: WIDE, one column per
#                                  hypothesis, parameter and distribution (H1__logit_Emax__posterior; marginals_long() pivots it).
# Gate: stage B must be frozen (its manifest holds the posteriors, the training arms, the priors and the cache), and trials_test.csv is
# read only through read_test_data(). The held-out observations and SEs are script 06's own (test_predictions.csv), never re-derived;
# the training arms, fixed parameters and cache are script 04's.
options(v5.root = normalizePath(".", winslash = "/")); source("R/utils.R"); source_all()
t_start <- Sys.time()
assert_frozen("B")                                   # the gate: no test file is read before stage B is frozen
RES <- "output/results"
HYPS <- c("H0", "H1", "H2", "H3")
PS_DRAWS <- 4000L                                    # thinned draws per hypothesis: priorsense and the power-scaled elpd
MARGINAL_DRAWS <- 2000L                              # prior and posterior draws per parameter in prior_posterior_marginals.csv
MARGINAL_DIGITS <- 6L                                # significant digits of the (plotting-only) marginal draws
PRIOR_SEED <- 1501L                                  # sample_prior() seed of H0; H1, H2 and H3 use the next ones
ELPD_ALPHAS <- sort(c(PS_ALPHAS, 1))                 # alpha = 1: the unweighted elpd on the same draws
need <- file.path(RES, c("binding_stage.txt", "test_predictions.csv", "test_elpd.csv", sprintf("posterior_%s.rds", HYPS)))
if (any(!file.exists(need))) stop("script 15: missing input file(s): ", paste(need[!file.exists(need)], collapse = ", "), call. = FALSE)
stage <- readLines(file.path(RES, "binding_stage.txt"), warn = FALSE)[1]
cache_file <- file.path(RES, sprintf("exposure_cache_%s.rds", stage))
if (!file.exists(cache_file)) stop("script 15: missing input file: ", cache_file, call. = FALSE)
cache <- readRDS(cache_file)
arms_all <- read_dataset("data/training/efficacy_training.csv")
arms <- arms_all[is.finite(arms_all$se), , drop = FALSE]    # the arms script 04 fitted (no dispersion: excluded, never imputed)
priors <- read_dataset("data/priors/placebo_priors.csv")
fits <- lapply(stats::setNames(nm = HYPS), function(h) readRDS(file.path(RES, sprintf("posterior_%s.rds", h))))
for (f in fits) if (!identical(f$trials, unique(arms$trial)))
  stop("script 15: the ", f$hyp, " posterior was fitted on trial(s) ", paste(f$trials, collapse = ", "), ", not on the training arms ",
       "with a reported dispersion (", paste(unique(arms$trial), collapse = ", "), ")", call. = FALSE)
tt <- read_test_data("data/test/trials_test.csv", "B")
tp <- utils::read.csv(file.path(RES, "test_predictions.csv"), stringsAsFactors = FALSE)
el <- utils::read.csv(file.path(RES, "test_elpd.csv"), stringsAsFactors = FALSE)
if (length(miss <- setdiff(c("hypothesis", "elpd_primary", "mcse_elpd_primary"), names(el))))
  stop("script 15: ", file.path(RES, "test_elpd.csv"), " lacks column(s) ", paste(miss, collapse = ", "), call. = FALSE)
check_primary_endpoints(el, file.path(RES, "test_elpd.csv"))
design <- heldout_primary_design(tp, tt)
dev <- primary_lpd_check(fits$H1, design, cache, tp, tt)    # H1 depends on the cache: the files must belong together
if (!(dev < 1e-8))
  stop(sprintf(paste("script 15: the H1 primary lpd does not reproduce test_predictions.csv (largest difference %.3g); the posterior,",
                     "the exposure cache (%s) and the held-out rows do not belong together"), dev, cache_file), call. = FALSE)

# ---- per-draw quantities on the thinned draws (chains kept: ruling R23) ----
th <- lapply(fits, thin_fit, n_draws = PS_DRAWS)
for (h in HYPS) th[[h]]$log_prior_groups <- draw_log_prior_groups(th[[h]], h, priors, fits[[h]]$trials, prior_groups(h))
n_workers <- default_n_workers(); t_sim <- Sys.time()
sim <- with_cluster(n_workers, function(cl)
  powerscale_simulations(th, arms, design$rows, tt, cache, map = function(X, FUN) parallel::parLapplyLB(cl, X, FUN)))
cat(sprintf("training likelihood and held-out predictions of %d x %d draws: %.1f min on %d worker(s)\n", length(HYPS), PS_DRAWS,
            as.numeric(difftime(Sys.time(), t_sim, units = "mins")), n_workers))

# ---- the three tables ----
n_fmt <- function(x) formatC(x, format = "d", big.mark = ",")
n_chains <- paste(unique(vapply(th, function(f) length(unique(f$chain)), 1L)), collapse = "/")
GROUPS_TXT <- sprintf("drug = the prior terms %s, as the hypothesis has them (group_terms); placebo = every other prior term (%s)",
                      paste(unique(unlist(lapply(HYPS, function(h) prior_groups(h)$drug))), collapse = ", "),
                      paste(prior_groups("H0")$placebo, collapse = ", "))
NOTE_DIAG <- sprintf(paste(
  "Prior sensitivity by power-scaling (R5 D7; priorsense 1.2.0, Kallioinen et al. 2024): one prior group at a time is raised to the",
  "power alpha on %s thinned training-posterior draws per hypothesis (their %s MCMC chains kept). %s. %s No prior is changed:",
  "rows with alpha other than 1 describe the posterior importance-reweighted by prior_group^(alpha - 1) (Pareto-smoothed): its",
  "weighted mean, median, sd, 5%% and 95%% quantiles (q5, q95), its CJS distance from the unscaled posterior (cjs_dist) and the Pareto",
  "k of its weights (above %.1f: unreliable); alpha = 1 rows are the unscaled posterior. prior_sensitivity and likelihood_sensitivity",
  "are priorsense's sensitivities (gradient of the CJS distance in log2(alpha) between alpha %g and %g) to the group prior and to",
  "the training likelihood; diagnosis: potential prior-data conflict when both reach %g, potential strong prior / weak likelihood",
  "when only the prior exceeds it. The likelihood is the per-trial JOINT training log-likelihood that enters the posterior (for each",
  "training trial, %s, the density of all its arms under the trial-shared model-structure residual), not the pointwise leave-one-out",
  "conditionals, which do not add up to it. Parameters on the sampler's scale. prior_posterior_marginals.csv holds %s prior and %s",
  "thinned posterior draws per parameter on the same scale, WIDE: one row per draw and one column per hypothesis, parameter and",
  "distribution, named <hypothesis>__<parameter>__<distribution> (e.g. H1__logit_Emax__posterior), values to %d significant digits.",
  "Row i of the columns of one hypothesis and distribution is one joint draw (rows are not paired across hypotheses, nor between",
  "prior and posterior); marginals_long() in R/prior_sens.R pivots the file to long form (hypothesis, parameter, group, distribution,",
  "draw, value). The prior draws come from the specification that log_prior() evaluates (prior_spec())."),
  n_fmt(PS_DRAWS), n_chains, GROUPS_TXT, PS_CONVENTION_NOTE, PARETO_K_RELIABLE, PS_SENS_ALPHAS[["lower"]], PS_SENS_ALPHAS[["upper"]],
  PS_SENS_THRESHOLD, paste(unique(arms$trial), collapse = ", "), n_fmt(MARGINAL_DRAWS), n_fmt(MARGINAL_DRAWS), MARGINAL_DIGITS)
NOTE_ELPD <- sprintf(paste(
  "Primary held-out elpd (FINAL day 84 + INNOVA day 90; the observations and SEs script 06 scored) under power-scaling of one prior",
  "group (R5 D7). elpd = sum over the two trials of log sum_s w_s N(obs | pred_s, se): w = the ratios prior_group^(alpha - 1),",
  "PSIS-smoothed (loo::psis, r_eff from the MCMC chains; ruling R23), over %s thinned training-posterior draws; pred_s = each draw's",
  "predicted LDN-minus-placebo difference from predict_trial() at script 06's per-trial seeds. %s No prior is changed. delta_elpd =",
  "elpd minus elpd_alpha1, the unweighted elpd of the same draws (alpha = 1). elpd_alpha1 and elpd_primary_reported (test_elpd.csv:",
  "script 06, 1,000 draws) estimate the same score on different draws and differ by Monte Carlo error only. mcse_elpd_alpha1 and",
  "mcse_elpd_primary_reported are independent-draw Monte Carlo SEs (sd / sqrt(S) of the per-draw influence, as script 06 computes",
  "them): they treat the autocorrelated MCMC draws as independent and are therefore optimistic. pareto_k above %.1f: the reweighting",
  "is unreliable; n_eff = PSIS effective sample size (r_eff from the chains). %s."),
  n_fmt(PS_DRAWS), PS_CONVENTION_NOTE, PARETO_K_RELIABLE, GROUPS_TXT)
elpd_out <- list(); diag_out <- list(); marg_out <- list()
for (i in seq_along(HYPS)) {
  h <- HYPS[i]; grp <- prior_groups(h); terms <- attr(th[[h]]$log_prior_groups, "terms")
  pred <- sim$pred[[h]][, design$obs$trial, drop = FALSE]
  mc <- elpd_mcse(design$obs$obs, pred, design$obs$se)                  # the unweighted elpd and its Monte Carlo SE
  e <- do.call(rbind, lapply(names(grp), function(g) powerscale_elpd(th[[h]], h, g, alphas = ELPD_ALPHAS,
                                                                     heldout = list(obs = design$obs, pred = pred))))
  base <- e$elpd[e$alpha == 1 & is.finite(e$elpd)]                      # alpha = 1 (every non-empty group: the same number)
  if (!length(base) || any(abs(base - mc$elpd) > 1e-10))
    stop("script 15: ", h, ": the elpd at alpha = 1 is not the unweighted elpd of the same draws", call. = FALSE)
  rep_el <- el[el$hypothesis == h, , drop = FALSE]
  if (nrow(rep_el) != 1 || !is.finite(rep_el$elpd_primary) || !is.finite(rep_el$mcse_elpd_primary))
    stop("script 15: test_elpd.csv needs one row with a finite elpd_primary and mcse_elpd_primary for ", h, call. = FALSE)
  elpd_out[[h]] <- data.frame(hypothesis = h, group = e$group,
    group_terms = vapply(e$group, function(g) paste(terms[[g]], collapse = "; "), "", USE.NAMES = FALSE), alpha = e$alpha, elpd = e$elpd,
    delta_elpd = e$elpd - base[1], pareto_k = e$pareto_k, n_eff = e$n_eff, elpd_alpha1 = base[1], mcse_elpd_alpha1 = mc$mcse,
    elpd_primary_reported = rep_el$elpd_primary, mcse_elpd_primary_reported = rep_el$mcse_elpd_primary, n_draws = PS_DRAWS,
    note = ifelse(nzchar(e$note), paste0(e$note, ". ", NOTE_ELPD), NOTE_ELPD), stringsAsFactors = FALSE)
  d <- powerscale_diagnostics(th[[h]], sim$loglik[[h]])
  d$note <- ifelse(nzchar(d$note), paste0(d$note, ". ", NOTE_DIAG), NOTE_DIAG)
  diag_out[[h]] <- cbind(d[, setdiff(names(d), "note")], n_draws = PS_DRAWS, note = d$note, stringsAsFactors = FALSE)
  marg_out[[h]] <- prior_posterior_marginals(fits[[h]], priors, MARGINAL_DRAWS, seed = PRIOR_SEED + i - 1L)
}
elpd_out <- do.call(rbind, elpd_out); diag_out <- do.call(rbind, diag_out); marg_out <- do.call(rbind, marg_out)
rownames(elpd_out) <- rownames(diag_out) <- rownames(marg_out) <- NULL

# ---- ruling R23: a Pareto k above the reliability threshold is warned about (the k is in the tables) ----
warn_k <- function(d, what) {
  b <- d[is.finite(d$pareto_k) & d$pareto_k > PARETO_K_RELIABLE, , drop = FALSE]
  if (nrow(b)) warning(sprintf("%s: Pareto k above %.1f (importance weights unreliable) for %s", what, PARETO_K_RELIABLE,
                               paste(unique(sprintf("%s %s prior, alpha %g (k %.2f)", b$hypothesis, b$group, b$alpha, b$pareto_k)),
                                     collapse = "; ")), call. = FALSE)
}
warn_k(elpd_out, "prior_sensitivity_elpd.csv")
warn_k(diag_out, "prior_sensitivity.csv")

write.csv(diag_out, file.path(RES, "prior_sensitivity.csv"), row.names = FALSE)
write.csv(elpd_out, file.path(RES, "prior_sensitivity_elpd.csv"), row.names = FALSE)
write.csv(marginals_wide(marg_out, digits = MARGINAL_DIGITS), file.path(RES, "prior_posterior_marginals.csv"), row.names = FALSE)

# ---- log ----
s <- unique(diag_out[!is.na(diag_out$diagnosis), c("hypothesis", "group", "variable", "prior_sensitivity", "likelihood_sensitivity", "diagnosis")])
cat(sprintf("\npriorsense diagnosis (sensitivity threshold %g):\n", PS_SENS_THRESHOLD)); print(s, digits = 3, row.names = FALSE)
cat("\npower-scaled primary held-out elpd:\n")
print(elpd_out[, c("hypothesis", "group", "alpha", "elpd", "delta_elpd", "pareto_k", "n_eff")], digits = 4, row.names = FALSE)
print(unique(elpd_out[, c("hypothesis", "elpd_alpha1", "mcse_elpd_alpha1", "elpd_primary_reported", "mcse_elpd_primary_reported")]),
      digits = 4, row.names = FALSE)
k <- diag_out[is.finite(diag_out$pareto_k), ]
cat(sprintf("\nlargest Pareto k: elpd weights %.2f, priorsense power-scaling %.2f\n", max(elpd_out$pareto_k, na.rm = TRUE),
            if (nrow(k)) max(k$pareto_k) else NA_real_))
cat(sprintf("15 run time %.1f min on %d worker(s).\n", as.numeric(difftime(Sys.time(), t_start, units = "mins")), n_workers))
