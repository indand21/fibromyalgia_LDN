# Script 06b (R5 design D8): the extended held-out test, a SUPPLEMENTARY score. It runs right after script 06, whose
# primary held-out test (FINAL d84 + INNOVA d90) is unchanged and is read here from test_elpd.csv, never recomputed. It
# also runs in every scenario pass and in the training-crossover pass, inside the pass's work copy.
#   de Paula 2023   parallel, the arms of each drug level pooled across the tDCS factor: LDN minus placebo in mean change
#                   from day 1 to day 21, SE at the depaula_rho base case (model_options.csv), the others as sensitivities;
#   Bested 2023     crossover, simulated with the crossover simulator: the population MEAN within-subject difference in
#                   change from each period's baseline (rulings R4, R5, R16a); the median is predicted for the descriptive
#                   row only;
#   Abou-Raya 2013  abstract only, LDN minus placebo in mean change at day 168: the sensitivity set only (ruling R19).
# Gate: stage B must be frozen, and the extended test file is read only through read_test_data(). PK: the pass's own fit,
# output/results/pk_fit.rds (ruling R12); binding and exposure: binding_params_<stage>.rds and exposure_cache_<stage>.rds
# of the stage in binding_stage.txt, as script 06 reads them. Compute (ruling R15): the Bested profiles are computed once
# per run and the Bested draws run on a PSOCK cluster, one L'Ecuyer stream per draw.
# Outputs: output/results/test_extended_predictions.csv (one row per estimand and hypothesis) and test_extended_elpd.csv
# (sets primary, extended, extended_plus_sensitivity and the de Paula rho sensitivities, with likelihood ratios against H0).
options(v5.root = normalizePath(".", winslash = "/")); source("R/utils.R"); source_all()
t_start <- Sys.time()
assert_frozen("B")                              # the gate: no extended test file is read before stage B is frozen
RES <- "output/results"
HYPS <- c("H0", "H1", "H2", "H3")
N_DRAWS <- 1000L           # posterior draws per hypothesis for de Paula and Abou-Raya (as script 06)
BESTED_N_DRAWS <- 1000L    # Bested posterior draws per hypothesis (ruling R15: reduce first, never below 250)
BESTED_N_PER_SEQ <- 4000L  # simulated subjects per Bested sequence (ruling R15: reduce second, never below 1000)
SEED <- 61L
need <- c("binding_stage.txt", "pk_fit.rds", "omegas.csv", "test_elpd.csv", sprintf("posterior_%s.rds", HYPS))
miss <- need[!file.exists(file.path(RES, need))]
if (length(miss)) stop("06b needs output/results/", paste(miss, collapse = ", "), " (scripts 01-06 write them)")
stage <- readLines(file.path(RES, "binding_stage.txt"))[1]
cache <- readRDS(file.path(RES, sprintf("exposure_cache_%s.rds", stage)))
bp <- readRDS(file.path(RES, sprintf("binding_params_%s.rds", stage)))
pkp <- readRDS("output/results/pk_fit.rds")$par      # ruling R12: the pass's PK fit, always under this name
ext <- read_test_data("data/test/extended_trials.csv", "B")
fits <- lapply(stats::setNames(nm = HYPS), function(h) readRDS(file.path(RES, sprintf("posterior_%s.rds", h))))
oms <- read.csv(file.path(RES, "omegas.csv"))
primary <- read.csv(file.path(RES, "test_elpd.csv"))
rho <- read_model_options()$depaula_rho
bounds <- read_baseline_bounds()                     # a curated Bested row would replace DEFAULT_BASE_BOUNDS (none exists)
bested_bounds <- if ("bested2023" %in% tolower(bounds$trial)) baseline_bounds_for(bounds, "bested2023") else NULL

n_workers <- default_n_workers(); bested_sec <- 0
pred <- with_cluster(n_workers, function(cl) {
  timed_map <- function(X, FUN) {                    # score_extended() uses `map` only for the Bested draw blocks
    t0 <- Sys.time(); r <- parallel::parLapplyLB(cl, X, FUN)
    bested_sec <<- bested_sec + as.numeric(difftime(Sys.time(), t0, units = "secs")); r }
  score_extended(fits, ext, cache, pkp, bp, oms = oms, rho = rho, n_draws = N_DRAWS, seed = SEED,
                 n_per_seq = BESTED_N_PER_SEQ, n_draws_bested = BESTED_N_DRAWS, base_bounds = bested_bounds, map = timed_map)
})
elpd <- extended_elpd_sets(pred, primary)            # both tables exist before either file is written
write.csv(pred, file.path(RES, "test_extended_predictions.csv"), row.names = FALSE)
write.csv(elpd, file.path(RES, "test_extended_elpd.csv"), row.names = FALSE)

print(pred[, c("hypothesis", "trial", "role", "rho", "obs", "se", "pred_median", "pred_lo90", "pred_hi90", "inside90",
               "lpd", "lpd_mcse")], digits = 3, row.names = FALSE)
print(elpd[, c("set", "hypothesis", "elpd", "mcse", "lr_hypothesis_over_H0")], digits = 4, row.names = FALSE)
n_bested <- BESTED_N_DRAWS * length(HYPS)
cat(sprintf(paste("06b run time %.1f min on %d worker(s); Bested simulation %.1f min for %d draws x %d hypotheses at %d",
                  "subjects per sequence: %.3f s per draw (wall) and %.2f worker-seconds per draw.\n"),
            as.numeric(difftime(Sys.time(), t_start, units = "mins")), n_workers, bested_sec / 60, BESTED_N_DRAWS,
            length(HYPS), BESTED_N_PER_SEQ, bested_sec / n_bested, bested_sec * n_workers / n_bested))
