# Script 16 (R5 design D12; rulings R7, R8, R26): prospective predictions for two registered, ongoing trials, written as a
# deposit bundle in output/prospective/ that the authors deposit (Zenodo) before either trial reports. A REPORT step, run in
# the root after every pass (REPORT_STEPS in R/pipeline.R), on both reference scenarios of scenario_grid.csv: the reference is
# the primary pass (output/results); the co-reference is its scenario pass (output/results/scenario_<id>/), whose exposure
# cache and binding parameters come from 03b's folder (output/results/scenarios/<id>/) and whose PK is pk_fit_linear.rds.
#   UQ  ACTRN12623000172606: the crossover simulated per posterior draw (simulate_crossover(), profiles once per scenario,
#       ruling R15); the observed between-sequence differences at weeks 12 and 6 (LDN-last minus LDN-first, in level and in
#       change from baseline) and the change from baseline per sequence, for 45 and 30 participants per sequence, summarized
#       by the normal (pred_mean, pred_sd) that the deposited scoring rule uses (ruling R28; uq_score()).
#   UAB NCT07285473: the ordering of the drug-only effect across the registered doses at steady state, day 84; descriptive and
#       formally unscored (ruling R28).
# Classes: null (H0; H2 merged), H1 and H3. Gate: stage B must be frozen; trials_test.csv (the FINAL/INNOVA design baseline) is
# read only through read_test_data(). Before predicting, each scenario's files are checked to belong together: script 06's H1
# primary lpd is reproduced from the posterior and the exposure cache, and the PK fit and binding parameters reproduce the
# cache. Budget: at most 20 min on the default workers.
options(v5.root = normalizePath(".", winslash = "/")); source("R/utils.R"); source_all()
t_start <- Sys.time()
assert_frozen("B")                                   # the gate: no test file is read before stage B is frozen
OUT <- "output/prospective"
UQ_FILE <- "data/prospective/uq_actrn12623000172606.csv"
UAB_FILE <- "data/prospective/uab_nct07285473.csv"
TT_FILE <- "data/test/trials_test.csv"               # test data: read only through read_test_data(); hashed for the bundle
N_DRAWS <- 1000L                                     # posterior draws per class and scenario (UQ and UAB)
N_PER_SEQ <- c(45L, 30L)                             # participants per sequence: the registered target (90) and a shortfall
UAB_DAY <- 84                                        # the primary held-out endpoint day (ruling R26)
SEED <- 1717L                                        # UQ: one L'Ecuyer stream per draw, shared by classes, scenarios and n
scen <- prospective_scenario_inputs(".")             # reads scenario_grid.csv, refuses a smoke grid, names any missing input
tt <- read_test_data(TT_FILE, "B")
design <- uq_design_from_csv(UQ_FILE)
uab <- uab_doses_from_csv(UAB_FILE)
ref <- scen[[which(vapply(scen, `[[`, "", "role") == "reference")]]
base <- uq_baseline(heldout_primary_design(utils::read.csv(ref$files[["test_predictions"]], stringsAsFactors = FALSE), tt),
                    read_baseline_bounds(), attr(design, "trial"))    # Task 9's design baseline (ruling R26)
n_workers <- default_n_workers(); timing <- list()
tick <- function(what, t0) { timing[[length(timing) + 1L]] <<- data.frame(step = what, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  cat(sprintf("  %s: %.2f min\n", what, utils::tail(timing, 1)[[1]]$minutes)) }

run_scenario <- function(s, map) {
  cat(sprintf("\n== %s scenario %s (%s PK, kpuu_BN %s)\n", s$role, s$id, s$pk_structure, format(s$kpuu_BN)))
  fits <- lapply(stats::setNames(nm = names(EVIDENCE_CLASSES)), function(h) readRDS(s$files[[paste0("posterior_", h)]]))
  cache <- readRDS(s$cache_file); oms <- utils::read.csv(s$omegas_file, stringsAsFactors = FALSE)
  tp <- utils::read.csv(s$files[["test_predictions"]], stringsAsFactors = FALSE)
  t0 <- Sys.time()
  dev <- primary_lpd_check(fits$H1, heldout_primary_design(tp, tt), cache, tp, tt)   # posterior and cache belong together
  if (!(dev < 1e-8))
    stop(sprintf(paste("%s: the H1 primary lpd does not reproduce test_predictions.csv (largest difference %.3g); the posterior,",
                       "the exposure cache (%s) and the held-out rows do not belong together"), s$id, dev, s$cache_file), call. = FALSE)
  cdev <- prospective_cache_check(cache, s$pkp, s$bp)                                   # PK, binding and cache belong together
  if (!(cdev < 1e-9))
    stop(sprintf("%s: the PK fit (%s) and binding parameters (%s) do not reproduce the exposure cache (largest occupancy difference %.3g)",
                 s$id, s$pk_file, s$bp_file, cdev), call. = FALSE)
  tick(paste(s$id, "input checks"), t0)
  t0 <- Sys.time(); prof <- crossover_profiles(design, s$pkp, s$bp); tick(paste(s$id, "time-resolved profiles (once)"), t0)
  t0 <- Sys.time()
  uq <- lapply(names(fits), function(h) predict_uq(fits[[h]], h, design, s$pkp, s$bp, ext_omega(oms, h), base, prof,
                                                   n_per_seq = N_PER_SEQ, n_draws = N_DRAWS, seed = SEED, map = map))
  tick(paste(s$id, "UQ predictive draws"), t0)
  t0 <- Sys.time()
  ord <- lapply(names(fits), function(h) uab_ordering(fits[[h]], h, cache, uab$doses, UAB_DAY, n_draws = N_DRAWS, map = map))
  tick(paste(s$id, "UAB ordering"), t0)
  list(s = s, uq = uq, ord = ord, lpd_dev = dev, cache_dev = cdev)
}
R <- with_cluster(n_workers, function(cl) {
  map <- function(X, FUN) parallel::parLapplyLB(cl, X, FUN)
  lapply(scen, run_scenario, map = map)
})

# ---- tables: every table exists before any file is written ----
tag <- function(r, h, d) cbind(scenario = r$s$id, scenario_role = r$s$role, pk_structure = r$s$pk_structure,
                               kpuu_BN = r$s$kpuu_BN, class = unname(EVIDENCE_CLASSES[h]), d, stringsAsFactors = FALSE)
NOTE_UQ <- paste("Prospective prediction (R5 design D12), deposited before the trial reports. Every pred_ column describes the",
  "posterior predictive distribution of the OBSERVED estimand in a trial with n_per_seq participants per sequence (model draws plus",
  "its sampling noise): pred_mean and pred_sd (the normal of the scoring rule), the quantiles pred_q05-pred_q95, and pred_skewness",
  "and pred_excess_kurtosis (how far that normal holds); no true-value interval is deposited. Between-sequence differences are",
  "LDN-last minus LDN-first (sequence labels ours); changes are week-k minus week-0 pain (0-10). estimand_role and the scoring rule",
  "(ruling R28): README.md. null = H0 with H2 merged.")
preds <- do.call(rbind, lapply(R, function(r) do.call(rbind, lapply(r$uq, function(p) {
  h <- p$hypothesis[1]
  tag(r, h, cbind(p[, 1:2], estimand_role = unname(UQ_ESTIMAND_ROLES[p$estimand]), p[, -(1:2)], n_draws = N_DRAWS,
                  definition = unname(UQ_ESTIMAND_DEFINITIONS[p$estimand]), note = NOTE_UQ)) }))))
draws <- do.call(rbind, lapply(R, function(r) do.call(rbind, lapply(r$uq, function(p) {
  d <- attr(p, "draws")
  cbind(scenario = r$s$id, scenario_role = r$s$role, class = unname(EVIDENCE_CLASSES[d$hypothesis[1]]), d, stringsAsFactors = FALSE) }))))
NOTE_UAB <- sprintf(paste("Prospective prediction (R5 design D12), DESCRIPTIVE and formally UNSCORED (ruling R28: single-group design,",
  "unregistered dose order confounded with time, fatigue endpoint). UAB (NCT07285473) is an ME/CFS trial with a fatigue endpoint;",
  "this is a mechanism-level dose ordering from a fibromyalgia pain model. The probabilities refer to the TRUE, noise-free ordering of",
  "the drug-only effect (1 - S, no placebo term) at day %g of once-daily dosing at steady state at each dose, over %d posterior",
  "draws; differences within %g count as equal. p_nonincreasing includes flat profiles (p_flat); p_other = 1 - p_nonincreasing -",
  "p_increasing (any other profile, e.g. a peak at 3 mg). The dose order and durations are not registered. null = H0 with H2 merged."),
  UAB_DAY, N_DRAWS, UAB_TIE_TOL)
ordering <- do.call(rbind, lapply(R, function(r) do.call(rbind, lapply(r$ord, function(o) {
  h <- o$hypothesis[1]
  tag(r, h, cbind(o, d12_prediction = UAB_D12_PREDICTION[[EVIDENCE_CLASSES[[h]]]], day = UAB_DAY,
                  doses_mg = paste(uab$doses, collapse = ";"), note = NOTE_UAB)) }))))
rownames(preds) <- rownames(draws) <- rownames(ordering) <- NULL
inputs <- c(uq_design = UQ_FILE, uab_design = UAB_FILE,
            baseline_bounds = "data/params/baseline_bounds.csv", scenario_grid = "output/results/scenario_grid.csv",
            freeze_manifest = "output/results/freeze_manifest.csv",
            unlist(lapply(scen, function(s) stats::setNames(s$files, paste(s$role, names(s$files))))))
inputs <- inputs[!duplicated(normalizePath(inputs, winslash = "/"))]

write_prospective_bundle(OUT, preds, ordering, prospective_scoring_rule_md(N_PER_SEQ), inputs, draws = draws,
                         design_md = prospective_design_md(design, base, uab, scen, N_PER_SEQ, N_DRAWS, SEED, UAB_DAY),
                         summary_md = prospective_summary_md(preds, ordering),
                         test_inputs = c(trials_test = TT_FILE))     # hashed from its stage-T pin, not re-read

# ---- log ----
cat(sprintf("\nUQ baseline: mean %.3f, SD %.3f, bounds [%g, %g]\n", base$mean, base$sd, base$bounds[1], base$bounds[2]))
for (r in R) cat(sprintf("%s: H1 primary lpd reproduced to %.2g; cache reproduced to %.2g\n", r$s$id, r$lpd_dev, r$cache_dev))
w <- preds[preds$estimand %in% c(UQ_PRIMARY_ESTIMAND, UQ_PRIMARY_FALLBACK, "wk6_between_seq"), ]
print(w[, c("scenario", "class", "estimand", "n_per_seq", "pred_mean", "pred_sd", "pred_q05", "pred_q50", "pred_q95", "pred_skewness",
            "pred_excess_kurtosis")], digits = 3, row.names = FALSE)
cat(sprintf("predictive skewness over all rows: %.3f to %.3f; excess kurtosis %.3f to %.3f\n", min(preds$pred_skewness),
            max(preds$pred_skewness), min(preds$pred_excess_kurtosis), max(preds$pred_excess_kurtosis)))
print(ordering[, c("scenario", "class", "p_nonincreasing", "p_increasing", grep("^p_peak_at_", names(ordering), value = TRUE), "p_flat",
                   "p_other")], digits = 3, row.names = FALSE)
print(do.call(rbind, timing), digits = 3, row.names = FALSE)
cat(sprintf("16 run time %.1f min on %d worker(s); bundle written to %s.\n", as.numeric(difftime(Sys.time(), t_start, units = "mins")),
            n_workers, OUT))
