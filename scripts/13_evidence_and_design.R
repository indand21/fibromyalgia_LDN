# Script 13 (R5 design D5, D6, D11): a REPORT step, run in the root after every pass (REPORT_STEPS in R/pipeline.R). It
# works on both reference scenarios of scenario_grid.csv: the reference is the primary pass (output/results); the
# co-reference is its scenario pass (output/results/scenario_<id>/), whose exposure cache comes from 03b's input folder.
#   D5   the primary held-out evidence (FINAL d84, INNOVA d90) re-expressed as likelihood ratios, in total and per trial, and
#        as pseudo-BMA weights over the classes null (H0, with H2 merged), H1 and H3; a model-recovery design analysis.
#   D6   the provenance table of every analysis variant: archived values from run_archive/ (ruling R18) and the current
#        scenarios from scenario_summary.csv.
#   D11  a dose-ordering design proposal on the post-test posterior (the training posterior importance-reweighted by the
#        FINAL and INNOVA likelihoods, PSIS-smoothed, with Pareto k), and the posterior of H1's peak dose.
# Gate: stage B must be frozen, and trials_test.csv is read only through read_test_data(). From the test data come the FINAL
# and INNOVA arm rows that predict_trial() simulates and their n and baselines; the observations and their SEs are script
# 06's own (test_predictions.csv), never re-derived. Every simulation goes through predict_trial() on a PSOCK cluster, in
# blocks with fixed seeds (R/evidence.R). Budget: at most 20 min on the default workers.
options(v5.root = normalizePath(".", winslash = "/")); source("R/utils.R"); source_all()
t_start <- Sys.time()
assert_frozen("B")                                   # the gate: no test file is read before stage B is frozen
RES <- "output/results"
POST_TEST_DRAWS <- 4000L                             # thinned training draws reweighted into the post-test posterior
DOSE_N_SIM <- 2000L                                  # simulated trials per true class and n in the dose-ordering design
PEAK_DOSE_GRID <- c(0.1, 0.25, 0.5, 0.75, 1.5, 2, 3, 4.5, 6)   # mg; every dose has a profile in the exposure caches
SEED <- c(recovery = 1313L, post_test = 1212L, dose = 1414L, peak = 1515L)
opt <- read_model_options()
for (k in c("model_recovery_n_sim", "mcid_nrs"))     # a missing MCID would silently drop every p_benefit_ge_mcid row
  if (!length(opt[[k]]) || any(!is.finite(opt[[k]])) || any(opt[[k]] <= 0))
    stop("script 13: data/params/model_options.csv needs positive finite value(s) for ", k, call. = FALSE)
if (length(opt$model_recovery_n_sim) != 1 || opt$model_recovery_n_sim != round(opt$model_recovery_n_sim))
  stop("script 13: model_recovery_n_sim must be one whole number", call. = FALSE)
scen <- evidence_scenario_inputs(".")                # reads scenario_grid.csv, refuses a smoke grid, names any missing input
archive_root <- resolve_archive_root(".")
tt <- read_test_data("data/test/trials_test.csv", "B")
n_workers <- default_n_workers(); timing <- list()
tick <- function(what, t0) { timing[[length(timing) + 1L]] <<- data.frame(step = what, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  cat(sprintf("  %s: %.1f min\n", what, utils::tail(timing, 1)[[1]]$minutes)) }

# ---- D6: provenance (no simulation) ----
prov <- provenance_table(".", archive_root)

# ---- D5 and D11 for one reference scenario ----
run_scenario <- function(s, map) {
  cat(sprintf("\n== %s scenario %s (%s PK, kpuu_BN %s)\n", s$role, s$id, s$pk_structure, format(s$kpuu_BN)))
  rd <- function(f) utils::read.csv(file.path(s$dir, f), stringsAsFactors = FALSE)
  tp <- rd("test_predictions.csv"); el <- rd("test_elpd.csv")
  cache <- readRDS(s$cache_file)
  fits <- lapply(stats::setNames(nm = names(EVIDENCE_CLASSES)), function(h) readRDS(file.path(s$dir, sprintf("posterior_%s.rds", h))))
  design <- heldout_primary_design(tp, tt)
  t0 <- Sys.time(); dev <- primary_lpd_check(fits$H1, design, cache, tp, tt)    # H1 depends on the cache: the files belong together
  if (!(dev < 1e-8))
    stop(sprintf(paste("%s: the H1 primary lpd does not reproduce test_predictions.csv (largest difference %.3g); the posterior,",
                       "the exposure cache (%s) and the held-out rows do not belong together"), s$id, dev, s$cache_file), call. = FALSE)
  tick(paste(s$id, "reproduction of the primary H1 lpd"), t0)
  check_primary_endpoints(el, file.path(s$dir, "test_elpd.csv"))
  elpd <- stats::setNames(el$elpd_primary[match(EVIDENCE_HYPS, el$hypothesis)], EVIDENCE_HYPS)
  if (anyNA(elpd)) stop(s$id, ": test_elpd.csv lacks a primary elpd for ", paste(EVIDENCE_HYPS[is.na(elpd)], collapse = ", "), call. = FALSE)
  lr <- lr_table(elpd, tp[tp$endpoint == "diff_nrs" & tp$role == "primary", c("hypothesis", "trial", "lpd")])
  w <- pseudo_bma(elpd)
  heldout_lr <- c(lr_null_h1 = exp(elpd[["H0"]] - elpd[["H1"]]), lr_null_h3 = exp(elpd[["H0"]] - elpd[["H3"]]),
                  lr_h1_h3 = exp(elpd[["H1"]] - elpd[["H3"]]))
  t0 <- Sys.time()
  mr <- model_recovery(fits, design$rows, cache, stats::setNames(design$obs$se, design$obs$trial), n_sim = opt$model_recovery_n_sim,
                       seed = SEED[["recovery"]], obs = stats::setNames(design$obs$obs, design$obs$trial), map = map)
  mr$tail$heldout_lr <- unname(heldout_lr[mr$tail$statistic])     # the reported LR, for reference
  tick(paste(s$id, "model recovery"), t0)
  t0 <- Sys.time()
  post <- lapply(fits, function(f) {
    th <- thin_fit(f, POST_TEST_DRAWS)               # keeps the draws' chains for PSIS's r_eff (ruling R23)
    pw <- post_test_weights(th, f$hyp, design$rows, design$obs, cache, seed = SEED[["post_test"]], map = map)
    th$weights <- pw$w; th$pareto_k <- pw$pareto_k; th$r_eff <- pw$r_eff; th$n_eff <- pw$n_eff
    if (is.finite(pw$pareto_k) && pw$pareto_k > PARETO_K_RELIABLE)
      warning(sprintf(paste("%s: the post-test reweighting of %s has Pareto k %.2f > %.1f, so its importance weights are",
                            "unreliable; its dose-ordering and peak-dose rows carry that k"), s$id, f$hyp, pw$pareto_k,
                      PARETO_K_RELIABLE), call. = FALSE)
    th })
  sdc <- pooled_sd_change(design); base <- design_baseline(design)
  dd <- dose_ordering(post, cache, sd_change = as.vector(sdc), mcid = opt$mcid_nrs, n_sim = DOSE_N_SIM, seed = SEED[["dose"]],
                      baseline_nrs = base, map = map)
  pk <- rbind(cbind(posterior = "training", h1_peak_dose(fits$H1, cache, PEAK_DOSE_GRID, seed = SEED[["peak"]], map = map),
                    n_eff = NA_real_, pareto_k = NA_real_),
              cbind(posterior = "post-test", h1_peak_dose(post$H1, cache, PEAK_DOSE_GRID, seed = SEED[["peak"]], map = map),
                    n_eff = post$H1$n_eff, pareto_k = post$H1$pareto_k))
  tick(paste(s$id, "post-test posterior, dose ordering and peak dose"), t0)
  list(s = s, elpd = elpd, lr = lr, w = w, mr = mr, post = post, dd = dd, pk = pk, sdc = sdc, base = base, design = design)
}
R <- with_cluster(n_workers, function(cl) {
  map <- function(X, FUN) parallel::parLapplyLB(cl, X, FUN)
  lapply(scen, run_scenario, map = map)
})

# ---- outputs: every table exists before any file is written ----
tag <- function(r, d) cbind(scenario = r$s$id, scenario_role = r$s$role, d, stringsAsFactors = FALSE)
NOTE_LR <- paste("LR = exp(elpd_a - elpd_b) for the contrast a:b on the primary held-out endpoints (FINAL day 84, INNOVA day 90;",
  "elpd_primary of test_elpd.csv, per-trial lpd of test_predictions.csv); above 1 favors a. A monotone re-expression of the",
  "primary statistic, not a new test. H2 (TLR4 at its measured potency) predicts what H0 predicts, so H0:H2 is close to 1.")
lr_out <- do.call(rbind, lapply(R, function(r) tag(r, cbind(r$lr, note = NOTE_LR))))
w_out <- do.call(rbind, lapply(R, function(r) tag(r, data.frame(class = names(r$w), hypothesis = c("H0", "H1", "H3"),
  elpd = unname(r$elpd[c("H0", "H1", "H3")]), weight = unname(r$w),
  note = sprintf(paste("pseudo-BMA weight: exp(elpd) normalized over the equally weighted classes null, H1 and H3; the null class",
    "is H0, with H2 merged as its duplicate (elpd_H2 - elpd_H0 = %+.4f). Conditional on the training posteriors; not a",
    "posterior model probability. Stacking is not reported (degenerate with two held-out endpoints)."),
    r$elpd[["H2"]] - r$elpd[["H0"]])))))
NOTE_MR <- function(r) { ch <- function(x) paste(x, collapse = " and "); g <- attr(r$mr, "gen_chains"); sc <- attr(r$mr, "score_chains")
  sprintf(paste(
  "Post hoc design analysis, added at review (2026-11). Cross-fitted over two chain assignments (ruling R22a):",
  "odd_chains_generate (MCMC chain ids %s generate, %s score) and even_chains_generate (%s generate, %s score); `pooled` is their",
  "equal-weight mean (the same as pooling all %d results per truth) and is the value tables and text quote, with the two",
  "assignments as its range. Per assignment and true class, %d synthetic FINAL d84 and INNOVA d90 results, each from ONE",
  "posterior draw of the generating chains used for both trials, with a new-trial placebo ceiling and model-structure residual per",
  "trial (predict_trial()) and N(0, SE) observation noise at the SEs of the primary score (FINAL %.4f, INNOVA %.4f); each scored",
  "with lpd_normal() on %d predictive draws from the scoring chains and summed over the two trials. Within an assignment the",
  "generating and scoring draws share no parameter vector (checked value by value), because the Metropolis sampler stores",
  "repeated states. prob = P(class `best` scores highest | truth); null = H0 (H2 merged); ties split at random. The observed",
  "outcomes are used only to locate them in the simulated distributions (model_recovery_tail.csv)."),
  ch(g$odd_chains_generate), ch(sc$odd_chains_generate), ch(g$even_chains_generate), ch(sc$even_chains_generate),
  2L * attr(r$mr, "n_sim"), attr(r$mr, "n_sim"), r$design$obs$se[1], r$design$obs$se[2], attr(r$mr, "n_score")) }
conf_out <- do.call(rbind, lapply(R, function(r) tag(r, cbind(r$mr$confusion,
  n_sim = ifelse(r$mr$confusion$assignment == "pooled", 2L, 1L) * attr(r$mr, "n_sim"), n_score = attr(r$mr, "n_score"),
  note = NOTE_MR(r)))))
mrlr_out <- do.call(rbind, lapply(R, function(r) tag(r, r$mr$lr)))
NOTE_TAIL <- paste("lr_null_h1 = exp(lpd_null - lpd_H1) etc., from the summed lpd of the synthetic results",
  "(model_recovery_confusion.csv). model_recovery_lr.csv holds a sample of them: per chain assignment, thinned to 2,000 per",
  "truth; its `pooled` rows are the union of the two assignments' samples (4,000 per truth, equal weight). Per assignment,",
  "observed = the same statistic for the actual FINAL and INNOVA results, scored on that assignment's own scoring draws, so",
  "that observed and simulated values share their Monte Carlo error; p_at_least_observed = P(LR >= observed | truth);",
  "p_gt_10 = P(LR > 10 | truth), strong evidence for the first class of the statistic; p_lt_0.1 = P(LR < 1/10 | truth),",
  "strong evidence for the second. `pooled` rows (ruling R22a; quoted in tables and text, with the two assignments as range):",
  "each p is the mean of the two assignments' p, and observed is NA because each assignment scores the observation on its own",
  "draws. heldout_lr = the reported held-out LR (heldout_likelihood_ratios.csv), which differs from observed by Monte Carlo",
  "error only.")
tail_out <- do.call(rbind, lapply(R, function(r) tag(r, cbind(r$mr$tail, note = NOTE_TAIL))))
NOTE_DOSE <- function(r) sprintf(paste(
  "Post hoc design proposal, added at review (2026-11). A new trial of placebo and once-daily 0.5, 1.5 and 4.5 mg, day 84,",
  "baseline %.3f (the n-weighted FINAL and INNOVA baseline), predicted per draw of the post-test posterior (%d thinned training",
  "draws importance-reweighted by the FINAL and INNOVA likelihoods, PSIS-smoothed with r_eff from the MCMC chains) with",
  "predict_trial(). n_eff = PSIS effective sample size of the class's post-test draws (allows for their autocorrelation);",
  "kish_ess_independent = 1/sum(w^2), the importance-sampling ESS the weights would have on independent draws (an overstatement",
  "here); pareto_k above 0.7 means the reweighting is unreliable. Differences are dose minus placebo in mean change (NRS;",
  "negative = benefit); pred_median and true_lo90/true_hi90 are the median and 90%% interval of the TRUE difference (model",
  "uncertainty only). Individual SD of change %.3f, pooled from the SDs implied by the FINAL and INNOVA difference SEs and arm",
  "sizes (FINAL %.3f, INNOVA %.3f); the INNOVA SE is the one script 06 scores with, borrowed from the 95%% CI of INNOVA's",
  "LMM-adjusted difference in LEVEL (an approximation for the unadjusted difference in change), and it feeds the pooled SD.",
  "p_benefit_ge_mcid = P(benefit >= mcid_nrs); assurance_low_vs_top = posterior-averaged power of a two-sided 5%% test of the",
  "lower dose against 4.5 mg; p_correct_class = P(the true class has the highest joint lpd, the multivariate normal lpd of the",
  "three dose-versus-placebo contrasts, correlated through the shared placebo arm) in %d simulated trials per truth and n,",
  "generated from the odd-numbered chains' post-test draws and scored on the even-numbered chains' (no shared parameter",
  "vector). null = H0 (H2 merged)."),
  r$base, POST_TEST_DRAWS, as.vector(r$sdc), attr(r$sdc, "by_trial")[["final"]], attr(r$sdc, "by_trial")[["innova"]], DOSE_N_SIM)
dose_out <- do.call(rbind, lapply(R, function(r) {
  cls <- unname(EVIDENCE_CLASSES[names(r$post)])
  k <- stats::setNames(vapply(r$post, function(f) f$pareto_k, 0), cls); ne <- stats::setNames(vapply(r$post, function(f) f$n_eff, 0), cls)
  tag(r, cbind(r$dd, n_eff = unname(ne[r$dd$hypothesis]), pareto_k = unname(k[r$dd$hypothesis]), note = NOTE_DOSE(r))) }))
NOTE_PEAK <- paste("Posterior of the dose at which H1's drug-only effect (1 - relative pain without placebo) at day 84 peaks on the",
  "grid 0.1-6 mg, from 400 posterior draws: the training posterior, or the post-test posterior (sampled by its PSIS weights;",
  "n_eff and pareto_k of those weights, as in dose_ordering_design.csv). peak_dose_qNN = quantiles (grid doses);",
  "p_peak_at_or_below = P(peak dose <= dose_mg). A peak at 6 mg means the effect still rises at the top of the grid.")
pk_out <- do.call(rbind, lapply(R, function(r) tag(r, cbind(r$pk, note = NOTE_PEAK))))
prov_out <- cbind(prov, note = paste("LRs recomputed as exp(elpd_H0 - elpd_H1) and exp(elpd_H0 - elpd_H3) on the primary held-out",
  "endpoints. source_file is relative to the archive root (run_archive/) for archived rows and to the model root otherwise;",
  "labels: pre-specified, post hoc (with its reason) or added at review (2026-11)."))

write.csv(lr_out, file.path(RES, "heldout_likelihood_ratios.csv"), row.names = FALSE)
write.csv(w_out, file.path(RES, "heldout_weights.csv"), row.names = FALSE)
write.csv(prov_out, file.path(RES, "provenance_table.csv"), row.names = FALSE)
write.csv(conf_out, file.path(RES, "model_recovery_confusion.csv"), row.names = FALSE)
write.csv(mrlr_out, file.path(RES, "model_recovery_lr.csv"), row.names = FALSE)
write.csv(tail_out, file.path(RES, "model_recovery_tail.csv"), row.names = FALSE)
write.csv(dose_out, file.path(RES, "dose_ordering_design.csv"), row.names = FALSE)
write.csv(pk_out, file.path(RES, "h1_peak_dose.csv"), row.names = FALSE)

# ---- log ----
for (r in R) {
  cat(sprintf("\n== %s (%s)\n", r$s$id, r$s$role))
  print(r$lr, digits = 4, row.names = FALSE)
  cat("pseudo-BMA weights:", sprintf("%s %.3f", names(r$w), r$w), "\n")
  cf <- r$mr$confusion; dg <- cf[cf$truth == cf$best, ]
  for (a in unique(dg$assignment)) cat(sprintf("model recovery, P(best = truth), %s: %s\n", a,
                                               paste(sprintf("%s %.4f", dg$truth[dg$assignment == a], dg$prob[dg$assignment == a]), collapse = ", ")))
  print(r$mr$tail[r$mr$tail$assignment == "pooled", ], digits = 3, row.names = FALSE)
  cat(sprintf("post-test: %s\n", paste(sprintf("%s n_eff %.0f of %d (r_eff %.2f), Pareto k %.2f", names(r$post),
                                             vapply(r$post, `[[`, 0, "n_eff"), POST_TEST_DRAWS, vapply(r$post, `[[`, 0, "r_eff"),
                                             vapply(r$post, `[[`, 0, "pareto_k")), collapse = "; ")))
  print(r$dd[r$dd$metric %in% c("predicted_difference", "p_correct_class"), c("metric", "hypothesis", "dose_mg", "n_per_arm", "value",
                                                                                "mean", "true_lo90", "true_hi90")], digits = 3, row.names = FALSE)
  print(r$pk[grepl("^peak_dose_q", r$pk$quantity), c("posterior", "quantity", "value")], row.names = FALSE)
}
print(prov[, c("analysis", "label", "lr_H0_H1", "lr_H0_H3")], digits = 3, row.names = FALSE)
print(do.call(rbind, timing), digits = 3, row.names = FALSE)
cat(sprintf("13 run time %.1f min on %d worker(s).\n", as.numeric(difftime(Sys.time(), t_start, units = "mins")), n_workers))
