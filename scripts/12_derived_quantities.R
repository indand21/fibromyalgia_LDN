# Derived quantities the manuscript cites that no earlier script writes (first computed by hand in the R4 run
# verification, .superpowers/sdd/2026-09-29-ldn-qsp-v5/R4-run-verification-report.md). Reads ONLY primary outputs in
# output/results, plus the R5 report files of scripts 03b, 13, 14 and 16 (never a held-out test-data file, never the freeze
# manifest, never a pass folder) and writes one file:
#   output/results/derived_quantities.csv   quantity, value, lo, hi, unit, definition, source_files
# Rows:
#   (a) the PK Laplace draws (PK uncertainty only) of script 03's occupancy_uncertainty_J.csv (laplace_draws(pk$theta, PK covariance, n,
#       seed = UNC_SEED + 1), with n and UNC_SEED read back from occupancy_uncertainty_J.csv): fraction with fp0 < 0.95
#       (reversed dose dependence of first pass) and the oral bioavailability at 4.5 mg over those draws;
#   (b) minimum tail ESS (posterior::ess_tail) per hypothesis H0-H3 over the sampled parameters, and which parameter;
#   (c) posterior distribution of the day-84 net effect (net_effect_par, the effect_eligibility.csv definition) over
#       400 evenly thinned draws, for H1 and H3 (deterministic subset; no seed involved);
#   (d) mean steady-state unbound plasma naltrexone (nM) over one dosing interval at 1.5, 4.5 and 6 mg once daily, from
#       the adopted stage's exposure cache (unbound NTX depends on the PK only, so it is the same in every stage cache).
#   (e) absolute MOR occupancy (%) of the adopted binding stage 1, 2, 3 and 4 h after a single 50 mg dose under the
#       adopted PK (predict_pet), i.e. the absolute occupancy at the Lee 1988 1 h normalization reference.
# R5 rows (Task 14; scenario ids from scenario_grid.csv; the reference's values from script 03's files, the others from 03b's):
#   (f) the headline: range of mean steady-state occupancy at 4.5 mg over the D2-consistent scenarios, per D2 window;
#   (g) reference and co-reference mean steady-state occupancy, with the binding-only band where one exists;
#   (h) D2: maximum 6-beta-naltrexol-alone MOR occupancy of the reference and co-reference, range and count per window;
#   (i) the swing (steady-state peak minus trough), reference and co-reference, and its range at 4.5 mg;
#   (j) washout (hours below 0.5, 0.2 and 0.1) and onset (days to 90% of steady state), reference and co-reference;
#   (k) model-recovery probabilities, pooled over the two chain assignments, with their range (ruling R22a);
#   (l) quantiles of H1's peak dose, training and post-test posteriors;
#   (m) prospective-prediction medians (pred_q50: the predictive median of the OBSERVED estimand; ruling R28), UQ trial.
options(v5.root = normalizePath(".", winslash = "/")); source("R/utils.R"); source_all()
options(warning.length = 8170)   # a missing-input message names every missing file
res <- "output/results"
t0 <- Sys.time()

check_inputs <- function(f) {
  miss <- f[!file.exists(f)]
  if (length(miss)) stop("Derived-quantities script cannot run; missing input file(s): ", paste(miss, collapse = ", "), call. = FALSE)
  invisible(f)
}
need <- function(...) check_inputs(file.path(res, c(...)))
FP0_THRESHOLD <- 0.95; F_DOSE <- 4.5            # (a)
NET_DAY <- 84; NET_HYPS <- c("H1", "H3"); NET_N_DRAWS <- 400   # (c)
CU_DOSES <- c(1.5, 4.5, 6)                      # (d)
LEE_DOSE <- 50; LEE_TIMES <- 1:4                # (e)
HYPS <- paste0("H", 0:3)

PROSPECTIVE <- "output/prospective"
R5_FILES <- c("scenario_grid.csv", "scenario_headline.csv", "scenario_occupancy.csv", "scenario_occupancy_band.csv", "scenario_central_exclusion.csv",
              "steady_state_occupancy_J.csv", "occupancy_washout.csv", "occupancy_onset.csv", "model_recovery_confusion.csv",
              "model_recovery_tail.csv", "h1_peak_dose.csv")
need("binding_stage.txt")
stage <- readLines(file.path(res, "binding_stage.txt"), warn = FALSE)[1]
check_inputs(c(file.path(res, unique(c("pk_fit.rds", "occupancy_uncertainty_J.csv", sprintf("posterior_%s.rds", HYPS), R5_FILES, SCENARIO_VALUE_FILES(stage)))),
               file.path(PROSPECTIVE, "uq_predictions.csv")))
cache_file <- sprintf("exposure_cache_%s.rds", stage); need(cache_file)
pk <- readRDS(file.path(res, "pk_fit.rds"))
cache <- readRDS(file.path(res, cache_file))
fits <- lapply(stats::setNames(nm = HYPS), function(h) readRDS(file.path(res, sprintf("posterior_%s.rds", h))))
rows <- list()

# ---- (a) PK Laplace draws (PK uncertainty only) ----
unc <- utils::read.csv(file.path(res, "occupancy_uncertainty_J.csv"), stringsAsFactors = FALSE)
bpk <- unc[!is.na(unc$uncertainty_source) & unc$uncertainty_source == "binding_and_pk", , drop = FALSE]
src_a <- c("pk_fit.rds", "occupancy_uncertainty_J.csv")
if (nrow(bpk) && isTRUE(pk$hessian_summary$pd)) {
  unc_seed <- unique(bpk$seed); n_draws <- unique(bpk$n_draws_requested)
  if (length(unc_seed) != 1 || length(n_draws) != 1) stop("occupancy_uncertainty_J.csv: binding_and_pk rows disagree on seed or n_draws_requested")
  pkd <- pk_laplace_draw_summary(pk, n_draws, seed = unc_seed + 1, dose_mg = F_DOSE)
  how <- sprintf("the %d PK Laplace draws (PK uncertainty only) of script 03 (laplace_draws(pk$theta, pk$hessian_summary$cov, %d, seed = %d + 1 = %d), back-transformed with pk_from_theta)",
                 n_draws, n_draws, unc_seed, unc_seed + 1)
  qF <- stats::quantile(pkd$F, c(0.5, 0.025, 0.975), names = FALSE)
  rows <- c(rows, list(
    dq_row("pk_draws_fraction_fp0_below_0.95", mean(pkd$fp0 < FP0_THRESHOLD), unit = "fraction",
           definition = paste0("Fraction of ", how, " with fp0 < ", FP0_THRESHOLD, " (first pass at low dose below the 100 mg value: reversed dose dependence)"),
           source_files = src_a),
    dq_row("pk_draws_bioavailability_4.5mg", qF[1], qF[2], qF[3], unit = "fraction",
           definition = paste0("Oral bioavailability F at 4.5 mg (pk_bioavailability) over ", how, ": median, lo/hi = 2.5th/97.5th percentiles"),
           source_files = src_a)))
} else {
  rows <- c(rows, list(
    dq_row("pk_draws_fraction_fp0_below_0.95", NA, unit = "fraction", definition = "NOT COMPUTED: script 03 drew no PK Laplace draws (PK Hessian not positive definite)", source_files = src_a),
    dq_row("pk_draws_bioavailability_4.5mg", NA, unit = "fraction", definition = "NOT COMPUTED: script 03 drew no PK Laplace draws (PK Hessian not positive definite)", source_files = src_a)))
}

# ---- (b) minimum tail ESS per hypothesis ----
for (h in HYPS) {
  e <- min_ess_tail(fits[[h]])
  rows <- c(rows, list(dq_row(sprintf("min_ess_tail_%s", h), e$value, unit = "draws",
    definition = sprintf("Minimum tail ESS (posterior::ess_tail, %d chains x %d draws) over the %d sampled parameters of %s; attained by parameter %s. Not part of the convergence gate (rhat <= 1.05, bulk ESS >= 400)",
                         length(unique(fits[[h]]$chain)), nrow(fits[[h]]$draws) / length(unique(fits[[h]]$chain)), ncol(fits[[h]]$draws), h, e$parameter),
    source_files = sprintf("posterior_%s.rds", h))))
}

# ---- (c) posterior distribution of the day-84 net effect ----
for (h in NET_HYPS) {
  ne <- net_effect_draws(fits[[h]], cache, NET_DAY, NET_N_DRAWS)
  q <- stats::quantile(ne, c(0.5, 0.05, 0.95), names = FALSE)
  rows <- c(rows, list(dq_row(sprintf("net_effect_d%d_posterior_%s", NET_DAY, h), q[1], q[2], q[3], unit = "pp",
    definition = sprintf("Net effect at day %d (placebo minus LDN 4.5 mg relative pain x 100; net_effect_par, the effect_eligibility.csv definition, which evaluates it at the posterior-median parameters) over %d evenly thinned posterior draws of %s (rows round(seq(1, %d, length.out = %d)), chains in stored order): median, lo/hi = 5th/95th percentiles",
                         NET_DAY, length(ne), h, nrow(fits[[h]]$draws), NET_N_DRAWS),
    source_files = c(sprintf("posterior_%s.rds", h), cache_file))))
}

# ---- (d) mean steady-state unbound plasma naltrexone ----
for (d in CU_DOSES) {
  key <- as.character(d)
  if (is.null(cache[[key]])) stop(cache_file, " has no profile for ", d, " mg")
  rows <- c(rows, list(dq_row(sprintf("mean_unbound_ntx_%smg", key), mean_unbound_ntx(cache[[key]]), unit = "nM",
    definition = sprintf("Mean unbound plasma naltrexone (Cu_NTX) over one steady-state dosing interval [0, 24) h at %s mg once daily under the adopted PK (exposure cache of the adopted binding stage %s; Cu_NTX does not depend on the binding stage)", key, stage),
    source_files = c(cache_file, "binding_stage.txt"))))
}

# ---- (e) absolute MOR occupancy after a single 50 mg dose (Lee 1988 1 h normalization reference) ----
bp_file <- sprintf("binding_params_%s.rds", stage); need(bp_file)
bp <- readRDS(file.path(res, bp_file))
lee_rows <- data.frame(study = "Lee 1988 1 h reference", dose_mg = LEE_DOSE, regimen = "single", time_h = LEE_TIMES,
                       reference = "absolute", n_doses = 1, stringsAsFactors = FALSE)
lee_occ <- predict_pet(bp, lee_rows, pk$par)
for (j in seq_along(LEE_TIMES)) {
  rows <- c(rows, list(dq_row(sprintf("mor_occupancy_abs_%gmg_single_%dh", LEE_DOSE, LEE_TIMES[j]), lee_occ[j], unit = "%",
    definition = sprintf("Absolute MOR occupancy (stage %s binding, adopted PK; predict_pet with reference = absolute) %d h after a single %g mg dose: the absolute occupancy at Lee 1988's 1 h normalization reference (Lee rows are reported relative to the 1 h scan)",
                         stage, LEE_TIMES[j], LEE_DOSE),
    source_files = c("pk_fit.rds", bp_file, "binding_stage.txt"))))
}

# ======================= R5 rows (Task 14) =======================
rdr <- function(f) utils::read.csv(file.path(res, f), stringsAsFactors = FALSE)
grid <- read_scenario_grid(".", "script 12")
ref <- grid$id[grid$is_reference]; coref <- grid$id[grid$is_coreference]
roles <- c(reference = ref, coreference = coref)
one <- function(x, what) { if (length(x) != 1 || is.na(x)) stop("script 12: expected one value for ", what, call. = FALSE); x }
add <- function(...) rows[[length(rows) + 1]] <<- dq_row(...)
at <- function(d, dose) abs(d$dose_mg - dose) < 1e-9

# ---- (f) the headline range: scenario_values() (the reference from script 03's files, the others from 03b's), checked against
# 03b's scenario_headline.csv within REF_03_03B_TOL ----
svi <- scenario_value_inputs(res, stage)
sv <- scenario_values(grid, svi$ref03, svi$s03b, 4.5)
hl <- rdr("scenario_headline.csv")
for (w in hl$d2_window) { h <- hl[hl$d2_window == w, ]
  ok <- sv[[paste0("d2_consistent_", w)]] %in% TRUE
  if (!any(ok)) stop("script 12: no scenario is D2-consistent on the ", w, " window", call. = FALSE)
  lo <- min(sv$mean_RO[ok]); hi <- max(sv$mean_RO[ok])
  if (abs(lo - h$min_mean_RO) > REF_03_03B_TOL || abs(hi - h$max_mean_RO) > REF_03_03B_TOL)
    stop(sprintf("script 12: the %s-window headline range %.6f-%.6f (scenario_values) disagrees with scenario_headline.csv %.6f-%.6f", w, lo, hi,
                 h$min_mean_RO, h$max_mean_RO), call. = FALSE)
  add(sprintf("mean_occupancy_4.5mg_headline_%s", w), sv$mean_RO[sv$id == ref], lo, hi, "fraction",
      sprintf("Mean steady-state MOR occupancy at 4.5 mg once daily (stage J): value = reference scenario %s (script 03's file); lo/hi = range over the %d scenarios consistent with the central-exclusion check D2 on the %s window (%g-%g h), both PK structures (%s at lo, %s at hi; the reference's value from script 03, the others' from script 03b; equal to scenario_headline.csv within %g).%s",
              ref, sum(ok), w, h$window_start_h, h$window_end_h, sv$id[ok][which.min(sv$mean_RO[ok])], sv$id[ok][which.max(sv$mean_RO[ok])], REF_03_03B_TOL,
              if (w == "primary") " The headline (design D3)." else " Sensitivity, not the headline."),
      c(SCENARIO_VALUE_FILES(stage), "scenario_headline.csv")) }

# ---- (g) reference and co-reference occupancy; (i) the swing ----
ss <- rdr("steady_state_occupancy_J.csv"); so <- rdr("scenario_occupancy.csv"); ub <- rdr("occupancy_uncertainty_J.csv"); sb <- rdr("scenario_occupancy_band.csv")
ce <- rdr("scenario_central_exclusion.csv")
for (d in CU_DOSES) {
  r <- ss[at(ss, d), ]; b <- ub[at(ub, d) & ub$uncertainty_source == "binding_only", ]
  add(sprintf("mean_occupancy_%gmg_reference", d), one(r$mean_RO, "reference occupancy"), one(b$mean_RO_lo95, "band"), b$mean_RO_hi95, "fraction",
      sprintf("Mean steady-state MOR occupancy at %g mg once daily, reference scenario %s (script 03, stage J); lo/hi = binding-only 95%% Laplace band (PK at its point estimate)", d, ref),
      c("steady_state_occupancy_J.csv", "occupancy_uncertainty_J.csv"))
  o <- so[so$id == coref & at(so, d), ]; cb <- sb[sb$id == coref & at(sb, d) & sb$uncertainty_source == "binding_only", ]
  add(sprintf("mean_occupancy_%gmg_coreference", d), one(o$mean_RO, "co-reference occupancy"), if (nrow(cb)) cb$mean_RO_lo95 else NA, if (nrow(cb)) cb$mean_RO_hi95 else NA, "fraction",
      sprintf("Mean steady-state MOR occupancy at %g mg once daily, co-reference scenario %s (script 03b, stage J); lo/hi = binding-only 95%% Laplace band%s", d, coref,
              if (nrow(cb)) "" else " (none: script 03b computes the band at 4.5 mg only, ruling R10)"),
      c("scenario_occupancy.csv", "scenario_occupancy_band.csv"))
}
ok <- ce$id[ce$window == "primary" & ce$consistent %in% TRUE]
for (d in c(1.5, 4.5)) {
  r <- ss[at(ss, d), ]; o <- so[so$id == coref & at(so, d), ]
  sw_all <- c(stats::setNames(r$peak_RO - r$trough_RO, ref), stats::setNames(so$swing[at(so, d) & so$id != ref], so$id[at(so, d) & so$id != ref]))[ok]
  add(sprintf("swing_%gmg_reference", d), one(r$peak_RO - r$trough_RO, "reference swing"), min(sw_all), max(sw_all), "fraction",
      sprintf("Steady-state peak minus trough MOR occupancy at %g mg once daily (stage J), reference scenario %s (script 03: peak_RO - trough_RO); lo/hi = range over the %d D2-consistent scenarios (primary window; the others from script 03b's swing)", d, ref, length(ok)),
      c("steady_state_occupancy_J.csv", "scenario_occupancy.csv", "scenario_central_exclusion.csv"))
  add(sprintf("swing_%gmg_coreference", d), one(o$swing, "co-reference swing"), unit = "fraction",
      definition = sprintf("Steady-state peak minus trough MOR occupancy at %g mg once daily (stage J), co-reference scenario %s (script 03b)", d, coref),
      source_files = "scenario_occupancy.csv")
}

# ---- (h) the central-exclusion check D2 ----
for (w in unique(ce$window)) { cw <- ce[ce$window == w, ]
  for (k in names(roles)) add(sprintf("d2_max_BN_occupancy_%s_%s", w, k), one(cw$max_RO_BN[cw$id == roles[[k]]], paste("D2", w, k)), min(cw$max_RO_BN), max(cw$max_RO_BN), "fraction",
    sprintf("Design D2: maximum predicted 6-beta-naltrexol-alone MOR occupancy in the simulated Yancey-Wrona 2011 study (%g mg IV over %g h), %s window %g-%g h after the start of the infusion, %s scenario %s; lo/hi = range over all %d scenarios; consistent below %g",
            cw$dose_mg[1], cw$infusion_h[1], w, cw$window_start_h[1], cw$window_end_h[1], k, roles[[k]], nrow(cw), cw$threshold[1]),
    "scenario_central_exclusion.csv")
  add(sprintf("d2_n_consistent_%s", w), sum(cw$consistent %in% TRUE), unit = "scenarios",
      definition = sprintf("Number of the %d scenarios consistent with the central-exclusion check D2 on the %s window", nrow(cw), w),
      source_files = "scenario_central_exclusion.csv") }

# ---- (j) washout and onset ----
wo <- rdr("occupancy_washout.csv"); on <- rdr("occupancy_onset.csv")
for (k in names(roles)) for (d in sort(unique(wo$dose_mg))) {
  for (th in sort(unique(wo$threshold), decreasing = TRUE)) {
    v <- wo$hours_after_last_dose[wo$id == roles[[k]] & at(wo, d) & wo$threshold == th]
    if (length(v) != 1) stop("script 12: occupancy_washout.csv needs one row for ", roles[[k]], " at ", d, " mg, threshold ", th, call. = FALSE)
    add(sprintf("washout_%gmg_below_%g_%s", d, th, k), v, unit = "h",
        definition = sprintf("Hours after the last steady-state dose of %g mg once daily until MOR occupancy falls to %g and stays below it, %s scenario %s (script 14); NA = not within %g days",
                             d, th, k, roles[[k]], DESIGN_WASHOUT_HORIZON_H / 24), source_files = "occupancy_washout.csv")
  }
  add(sprintf("onset_%gmg_%s", d, k), one(on$onset_days[on$id == roles[[k]] & at(on, d)], paste("onset", k, d)), unit = "days",
      definition = sprintf("Dosing day (first dose = day 1) whose interval-mean MOR occupancy first reaches %g%% of its steady-state value at %g mg once daily, %s scenario %s (script 14)",
                           100 * on$frac[1], d, k, roles[[k]]), source_files = "occupancy_onset.csv")
}

# ---- (k) model recovery (pooled, with the range of the two chain assignments) ----
mc <- rdr("model_recovery_confusion.csv"); mt <- rdr("model_recovery_tail.csv")
for (k in names(roles)) {
  for (tr in c("null", "H1", "H3")) {
    x <- mc[mc$scenario == roles[[k]] & mc$truth == tr & mc$best == tr, ]
    add(sprintf("model_recovery_p_correct_%s_%s", tr, k), one(x$prob[x$assignment == "pooled"], paste("pooled recovery", tr, k)),
        min(x$prob[x$assignment != "pooled"]), max(x$prob[x$assignment != "pooled"]), "probability",
        sprintf("Post hoc design analysis: probability that the true class %s scores best on synthetic FINAL d84 and INNOVA d90 results, %s scenario %s; value pooled over the two chain assignments, lo/hi = the two assignments (ruling R22a)", tr, k, roles[[k]]),
        "model_recovery_confusion.csv")
  }
  for (st in c("lr_null_h1", "lr_null_h3")) {
    x <- mt[mt$scenario == roles[[k]] & mt$truth == "null" & mt$statistic == st, ]
    add(sprintf("model_recovery_p_%s_gt_10_if_null_%s", sub("^lr_", "", st), k), one(x$p_gt_10[x$assignment == "pooled"], paste("p_gt_10", st, k)),
        min(x$p_gt_10[x$assignment != "pooled"]), max(x$p_gt_10[x$assignment != "pooled"]), "probability",
        sprintf(paste("Post hoc design analysis: P(%s > 10 | the null is true), %s scenario %s; pooled over the two chain assignments, lo/hi = the two",
                      "assignments (ruling R22a). A Monte Carlo quantity that depends on the number of predictive draws each synthetic result is scored on",
                      "(n_score = %d, model_recovery_confusion.csv): log(mean density) over finite draws is biased downward, most for H3, so P(LR null:H3 > 10 | null)",
                      "falls as n_score grows (Task 9 sensitivity); quote it as approximate"),
                sub("^lr_", "LR ", st), k, roles[[k]], one(unique(mc$n_score[mc$scenario == roles[[k]]]), paste("n_score", k))),
        c("model_recovery_tail.csv", "model_recovery_confusion.csv"))
  }
}

# ---- (l) H1 peak dose ----
pk1 <- rdr("h1_peak_dose.csv")
for (k in names(roles)) for (po in unique(pk1$posterior)) {
  q <- pk1[pk1$scenario == roles[[k]] & pk1$posterior == po, ]; v <- function(n) one(q$value[q$quantity == n], paste(n, po, k))
  add(sprintf("h1_peak_dose_%s_%s", gsub("-", "_", po), k), v("peak_dose_q50"), v("peak_dose_q05"), v("peak_dose_q95"), "mg",
      sprintf("Dose at which H1's drug-only effect at day 84 peaks (grid doses), %s posterior, %s scenario %s: median, lo/hi = 5th/95th percentiles (script 13)", po, k, roles[[k]]),
      "h1_peak_dose.csv")
}

# ---- (m) prospective-prediction medians (UQ, ACTRN12623000172606) ----
uq <- utils::read.csv(file.path(PROSPECTIVE, "uq_predictions.csv"), stringsAsFactors = FALSE)
for (k in names(roles)) for (est in c("wk12_between_seq", "wk6_between_seq")) for (cl in c("null", "H1", "H3")) {
  x <- uq[uq$scenario == roles[[k]] & uq$estimand == est & uq$class == cl & uq$n_per_seq == max(uq$n_per_seq), ]
  if (nrow(x) != 1) stop("script 12: uq_predictions.csv needs one row for ", est, ", class ", cl, ", ", roles[[k]], call. = FALSE)
  add(sprintf("prospective_uq_%s_%s_%s", est, cl, k), x$pred_q50, x$pred_q05, x$pred_q95, "NRS points",
      sprintf("Deposited prospective prediction (ruling R28) for the UQ trial: %s (LDN-last minus LDN-first), class %s, %s scenario %s, %d per sequence; value = pred_q50, the predictive median of the OBSERVED estimand (%s); lo/hi = pred_q05/pred_q95",
              est, cl, k, roles[[k]], x$n_per_seq, if (x$pred_q50 > 0) "positive" else if (x$pred_q50 < 0) "negative" else "zero"),
      "output/prospective/uq_predictions.csv")
}

out <- do.call(rbind, rows)
stopifnot(identical(names(out), DERIVED_COLS))
utils::write.csv(out, file.path(res, "derived_quantities.csv"), row.names = FALSE)
print(out[, c("quantity", "value", "lo", "hi", "unit")], digits = 4, row.names = FALSE)
cat(sprintf("12_derived_quantities: %d rows written to %s in %.1f s\n", nrow(out), file.path(res, "derived_quantities.csv"),
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))
