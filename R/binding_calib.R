# Joint binding calibration (stage J; review C1, C4, M8; controller ruling 2026-10-01).
# Two scales are fitted jointly against ALL PET rows, on the log scale:
#   kd_scale   multiplies BOTH dissociation constants (Kd_NTX, Kd_BN)  -> potency (in vitro -> in vivo transfer)
#   koff_scale multiplies BOTH dissociation rates (koff_NTX, koff_BN)   -> duration (the Lee 1988 168 h tail)
# kon = koff / Kd is recomputed, so a Kd scale alone leaves koff unchanged and slows kon.
# PET thereby becomes CALIBRATION data for binding; this is post-hoc and exploratory (the bottom-up stage A, which was
# not fitted to any PET row, is the only genuine held-out PET test).

# Precision weights: the reported SD where finite, otherwise a documented default of 10 percentage points. The default
# applies to the Rabiner 2011 digitised single-subject points (no dispersion) and to Lee 1988 (dispersion reported as SEM
# with n = 3-5 only; SEM is not an SD of a single observation and is not converted here).
PET_DEFAULT_SD <- 10
pet_precision_sd <- function(sd, default = PET_DEFAULT_SD) ifelse(is.finite(sd), sd, default)

pet_wsse_from_pred <- function(pred, rows) sum(((pred - rows$occupancy_pct) / pet_precision_sd(rows$sd))^2)
pet_wsse <- function(bp, rows, pk_par) pet_wsse_from_pred(predict_pet(bp, rows, pk_par), rows)

scale_binding <- function(bp0, kd_scale = 1, koff_scale = 1, keq = bp0$keq,
                          kpuu_BN = if (is.null(bp0$kpuu_BN)) 1 else bp0$kpuu_BN) {
  b <- binding_params(Kd_NTX = bp0$Kd_NTX * kd_scale, Kd_BN = bp0$Kd_BN * kd_scale,
                      koff_NTX = bp0$koff_NTX * koff_scale, koff_BN = bp0$koff_BN * koff_scale, keq = keq, kpuu_BN = kpuu_BN)
  b$kd_scale <- kd_scale; b$koff_scale <- koff_scale
  b
}

J_PAR_NAMES <- c("log_kd_scale", "log_koff_scale")

# Minimise the precision-weighted SSE over (log kd_scale, log koff_scale) at a fixed keq. The WSSE is -2 log-likelihood for
# Gaussian errors with known SD, so the Laplace covariance of the log scales is solve(hessian / 2).
fit_binding_joint <- function(bp0, rows, pk_par, keq = 2, start = c(log(10), log(0.1))) {
  stopifnot(all(c("dose_mg", "regimen", "time_h", "reference", "occupancy_pct", "sd") %in% names(rows)))
  obj <- function(ls) {
    v <- pet_wsse(scale_binding(bp0, exp(ls[1]), exp(ls[2]), keq), rows, pk_par)
    if (!is.finite(v)) 1e10 else v
  }
  o1 <- stats::optim(start, obj, method = "Nelder-Mead", control = list(reltol = 1e-10, maxit = 500))
  o2 <- stats::optim(o1$par, obj, method = "BFGS", control = list(reltol = 1e-12, maxit = 200))
  best <- if (o2$value <= o1$value) o2 else o1
  ls <- stats::setNames(best$par, J_PAR_NAMES)
  H <- stats::optimHess(ls, obj); dimnames(H) <- list(J_PAR_NAMES, J_PAR_NAMES)
  ev <- eigen(H / 2, symmetric = TRUE)$values
  pd <- all(is.finite(ev)) && min(ev) > 0
  cov <- if (pd) solve(H / 2) else matrix(NA_real_, 2, 2, dimnames = dimnames(H))
  bp <- scale_binding(bp0, exp(ls[[1]]), exp(ls[[2]]), keq)
  pred <- predict_pet(bp, rows, pk_par)
  list(log_scales = ls, kd_scale = exp(ls[[1]]), koff_scale = exp(ls[[2]]), keq = keq,
       se_log = stats::setNames(sqrt(diag(cov)), J_PAR_NAMES), cov = cov, hessian = H, hessian_eigen = ev, hessian_pd = pd,
       wsse = pet_wsse_from_pred(pred, rows), rmse = sqrt(mean((pred - rows$occupancy_pct)^2)), pred = pred,
       sd_used = pet_precision_sd(rows$sd), convergence = best$convergence, bp = bp)
}

# Multivariate normal draws (Laplace approximation). A seed, if given, is applied locally (the caller's RNG state is kept).
# A seed pins the GENERATOR as well as the seed (R1 fix round 4): otherwise the draws depend on whatever RNGkind happens to
# be in force, which parallel::clusterSetRNGStream() can change (see rng_state() in R/parallel.R). The caller's RNG state,
# kind included, is restored on exit.
LAPLACE_RNG_KIND <- "Mersenne-Twister"
laplace_draws <- function(mode, cov, n, seed = NULL, kind = LAPLACE_RNG_KIND) {
  R <- tryCatch(chol(cov), error = function(e) stop("laplace_draws: covariance is not positive definite"))
  if (!is.null(seed)) {
    st <- rng_state()                                  # captured BEFORE set.seed(); restored on exit
    on.exit(rng_restore(st), add = TRUE)
    set.seed(seed, kind = kind)
  }
  z <- matrix(stats::rnorm(n * length(mode)), n, length(mode))
  d <- sweep(z %*% R, 2, mode, "+")
  colnames(d) <- names(mode)
  d
}

# Median and 95% interval of a set of draws. `n` is the number of NON-missing draws the quantiles are actually based on.
summarise_draws <- function(values, probs = c(0.5, 0.025, 0.975)) {
  ok <- is.finite(values)
  q <- stats::quantile(values[ok], probs, names = FALSE)
  c(median = q[1], lo95 = q[2], hi95 = q[3], n = sum(ok))
}

# Single-dose dose giving 50% absolute occupancy at time_h (the Rabiner 2011 ED50 estimand: scans under 8 h post dose).
occupancy_ed50 <- function(bp, pk_par, time_h = 4, lower = 1e-3, upper = 1e3) {
  f <- function(ld) predict_pet(bp, data.frame(dose_mg = exp(ld), regimen = "single", time_h = time_h, reference = "absolute"),
                                pk_par) - 50
  exp(stats::uniroot(f, log(c(lower, upper)), tol = 1e-8)$root)
}

# Mean steady-state occupancy (same definition as steady_state_occupancy(): mean over one 24 h interval of the exposure
# profile, dosing extended up to EXPOSURE_MAX_DOSES until steady state) at each dose. Used per Laplace draw; the count of
# doses still not at steady state (warnings) is returned as attribute "n_warn".
ss_mean_occupancy <- function(doses, pk_par, bp) {
  nw <- 0L
  v <- withCallingHandlers(
    vapply(doses, function(d) mean(exposure_profile(d, pk_par, bp, max_doses = EXPOSURE_MAX_DOSES)$RO), 0),
    warning = function(w) { nw <<- nw + 1L; invokeRestart("muffleWarning") })
  structure(stats::setNames(v, paste0("dose_", doses)), n_warn = nw)
}

# ---- Calibration steps shared by scripts 03 (the primary) and 03b (structural scenarios; R5 D3) ----
# Each function is script 03's former inline code, moved here unchanged so that 03b runs the SAME steps; test-scenarios.R
# checks that every one returns an object identical to that inline code, so script 03's outputs are unchanged.
pet_is_rabiner <- function(pet) grepl("Rabiner", pet$study)

# koff-scale starting values of the stage-J fit (the Kd-scale start is the stage-A2 scale).
J_KOFF_STARTS <- c(0.01, 0.1)

# The fit with the lowest weighted SSE among fits of the same model from different starts.
best_fit_by_wsse <- function(fits, wsse = vapply(fits, `[[`, 0, "wsse")) fits[[which.min(wsse)]]

# RMSE/MAE/n_within_15 as before; wSSE (precision-weighted SSE, sd = reported sd or 10 points) added.
pet_fit_metrics <- function(rows, pred, stage, label = "all") data.frame(stage = stage, n = nrow(rows), RMSE = sqrt(mean((pred - rows$occupancy_pct)^2)),
  MAE = mean(abs(pred - rows$occupancy_pct)), n_within_15 = sum(abs(pred - rows$occupancy_pct) <= 15), rows = label,
  wSSE = pet_wsse_from_pred(pred, rows))
PET_METRICS_A_LABEL <- "all rows (held-out: stage A fits no PET row)"

# pet_metrics.csv: stage A (held-out), A2 and J predictions scored on all rows and on the Rabiner / other subsets.
pet_metrics_table <- function(pet, predA, predA2, predJ) {
  is_rab <- pet_is_rabiner(pet); rab <- pet[is_rab, ]; rest <- pet[!is_rab, ]
  rbind(pet_fit_metrics(pet, predA, "A", PET_METRICS_A_LABEL),
        pet_fit_metrics(rest, predA2[!is_rab], "A2 held-out", "held-out rows only (n = 5)"),
        pet_fit_metrics(rest, predA[!is_rab], "A held-out (matched)", "same held-out rows as A2 held-out"),
        pet_fit_metrics(pet, predA2, "A2 all", "all rows (6 calibration + 5 held-out)"),
        pet_fit_metrics(rab, predA2[is_rab], "A2 calibration", "calibration rows (Rabiner; fitted)"),
        pet_fit_metrics(rab, predA[is_rab], "A calibration", "calibration rows (Rabiner; not fitted under A)"),
        pet_fit_metrics(pet, predJ, "J all", "all rows (all are calibration data for J)"),
        pet_fit_metrics(rab, predJ[is_rab], "J Rabiner", "Rabiner rows (calibration)"),
        pet_fit_metrics(rest, predJ[!is_rab], "J Lee + Weerts", "Lee 1988 and Weerts 2008 rows (calibration)"))
}

# Stage A2 (sensitivity): ONE Kd scale (koff unchanged) fitted to the Rabiner rows, unweighted, over log scale (-6, 6).
fit_stage_a2 <- function(bpA, rows, pk_par) {
  sse <- function(ls) sum((predict_pet(scale_binding(bpA, exp(ls), 1), rows, pk_par) - rows$occupancy_pct)^2)
  ls <- stats::optimize(sse, c(-6, 6))$minimum
  bp <- modifyList(bpA, scale_binding(bpA, exp(ls), 1))
  list(log_kd_scale = ls, kd_scale = bp$kd_scale, bp = bp)
}

# The stage-J binding list (binding_params_J.rds): stage A's list with the fitted scales, their Laplace covariance and
# the provenance of every constant.
stage_j_params <- function(bpA, fitJ, keq_reason) {
  bpJ <- modifyList(bpA, fitJ$bp)
  bpJ$stage <- "J"; bpJ$keq_reason <- keq_reason
  bpJ$log_scales <- fitJ$log_scales; bpJ$log_scales_cov <- fitJ$cov; bpJ$log_scales_se <- fitJ$se_log
  bpJ$Kd_NTX_source <- paste0("stage J: in vitro pooled Ki x kd_scale ", signif(fitJ$kd_scale, 4), " (fitted to all 11 PET rows); in vitro: ", bpA$Kd_NTX_source)
  bpJ$Kd_BN_source <- paste0("stage J: in vitro Ki x kd_scale ", signif(fitJ$kd_scale, 4), " (shared with NTX); in vitro: ", bpA$Kd_BN_source)
  bpJ$koff_NTX_source <- paste0("stage J: ", bpA$koff_NTX, " per h x koff_scale ", signif(fitJ$koff_scale, 4), " (fitted to all 11 PET rows); base: ", bpA$koff_NTX_source)
  bpJ$koff_BN_source <- paste0("stage J: ", bpA$koff_BN, " per h x koff_scale ", signif(fitJ$koff_scale, 4), " (shared with NTX); base: ", bpA$koff_BN_source)
  bpJ$koff_source <- "stage J: koff scale fitted jointly with the Kd scale to all 11 PET rows (post-hoc, exploratory)"
  bpJ
}

# DOR/KOR descriptive equilibrium occupancy at the steady-state mean unbound concentrations of an exposure cache, with the
# in vitro Ki scaled by the stage's Kd scale (1 if it has none) and 6-beta-naltrexol entering the brain at kpuu_BN (1 if
# the list predates kpuu_BN).
dor_kor_occupancy <- function(cache, bc, bp, stage, doses = c(4.5, 50)) {
  kd_sc <- if (!is.null(bp$kd_scale)) bp$kd_scale else 1
  kpuu <- if (!is.null(bp$kpuu_BN)) bp$kpuu_BN else 1
  ki <- function(an, tg) kd_sc * pool_binding(bc, an, tg, "Ki")$value
  do.call(rbind, lapply(doses, function(d) { pr <- cache[[as.character(d)]]
    do.call(rbind, lapply(c("DOR", "KOR"), function(tg) data.frame(stage = stage, dose_mg = d, target = tg,
      mean_occupancy = equilibrium_occupancy(mean(pr$Cu_NTX), mean(pr$Cu_BN), ki("NTX", tg), ki("BN", tg), kpuu)))) }))
}

# One Laplace draw of mean steady-state occupancy (a PSOCK job: every input travels in the arguments). Row i of dJ holds
# log kd_scale and log koff_scale; dPK (or NULL: PK at its point estimate) holds transformed PK parameters.
occupancy_draw <- function(i, dJ, dPK, pk, bp0, keq, doses) {
  p <- if (is.null(dPK)) pk$par else pk_from_theta(dPK[i, ], pk$par, pk$pars)
  v <- ss_mean_occupancy(doses, p, scale_binding(bp0, exp(dJ[i, 1]), exp(dJ[i, 2]), keq))
  c(v, n_warn = attr(v, "n_warn"))
}

# Seed of the binding-only Laplace occupancy band, ONE value for scripts 03 (its UNC_SEED) and 03b (ruling R14), so the
# reference scenario's 4.5 mg band in 03b reproduces script 03's binding-only band.
OCC_BAND_SEED <- 20261001
# ...and of the draw count: laplace_draws() fills its matrix column-major, so a different n changes every row's second coordinate;
# scripts 03 and 14 use this count, and 03b too outside smoke mode (a smoke run uses 20 draws).
OCC_BAND_N_DRAWS <- 500L

OCC_BAND_METHOD <- c(
  binding_only = "Laplace (multivariate normal) on log kd_scale, log koff_scale; PK at its point estimate",
  binding_and_pk = "binding Laplace draws x independent PK Laplace draws (transformed PK parameters); APPROXIMATE: it ignores the PK-binding correlation, which widens the interval but also shifts it, so it is not a strict superset of the binding-only interval")

# Design D3: the binding + PK band is dropped from reporting; occupancy_uncertainty_J.csv keeps it, and its rows say why
# (R5 verification M3). The same reason is quoted in pet_test_note.txt.
OCC_BAND_PK_NOT_REPORTED_REASON <- paste(
  "it holds the PET-calibrated binding fixed while the PK varies, and recalibration moves occupancy the other way, so it is",
  "directionally misleading; kept for completeness")
OCC_BAND_PK_NOTE <- paste0("Not reported (design D3): ", OCC_BAND_PK_NOT_REPORTED_REASON,
                           ". The reported band is the binding-only band (uncertainty_source binding_only).")
# The note column of the Laplace band rows: `note` (script 03's unc_note) on every row, and OCC_BAND_PK_NOTE added to the
# binding + PK rows.
occupancy_band_notes <- function(source, note = "") {
  out <- rep_len(as.character(note), length(source))
  pk <- source %in% "binding_and_pk"
  out[pk] <- trimws(paste(out[pk], OCC_BAND_PK_NOTE))
  out
}

# Median and 95% interval of the draws (rows of M from occupancy_draw) at each dose, one row per dose.
occupancy_band_rows <- function(M, point, doses, source, seed, keq)
  do.call(rbind, lapply(seq_along(doses), function(j) { q <- summarise_draws(M[, j])
    data.frame(stage = "J", dose_mg = doses[j], uncertainty_source = source, mean_RO_point = point[[j]],
               mean_RO_median = q[["median"]], mean_RO_lo95 = q[["lo95"]], mean_RO_hi95 = q[["hi95"]],
               n_draws = q[["n"]], n_draws_requested = nrow(M), n_draws_not_steady = sum(M[, "n_warn"] > 0), seed = seed,
               method = OCC_BAND_METHOD[[source]], keq = keq) }))

# Identifiability statement written into the stage-J outputs (fit output, stage_decision.csv, pet_test_note.txt).
LEE_TAIL_NOTE <- paste(
  "The Lee 1988 blockade tail (30% of the 1 h value at 168 h after 50 mg) can be explained either by slow MOR dissociation",
  "(the stage-J explanation: a shared koff scale) or by a long terminal plasma phase of naltrexone/6-beta-naltrexol. The",
  "adopted two-compartment PK has a terminal phase of about 10 h, well short of the apparent 96 h half-life Verebey 1976 reports",
  "from 24 to 72 h in its abstract (held out of the primary fit as pk_summary_sensitivity_terminal.csv, since the abstract",
  "does not say which dose it follows).",
  "Slow dissociation pushes steady-state occupancy at 1.5-6 mg UP: receptor-bound drug carries over between daily doses, so",
  "occupancy accumulates and the peak-trough swing flattens. A long terminal PK phase pushes it DOWN, towards the",
  "rapid-equilibrium (A2-like) values: the tail is then made by low persisting concentrations that occupy receptors after",
  "50 mg but are 10-30 times lower after 1.5-6 mg, so they add little occupancy at low doses.",
  "The terminal-phase sensitivity fit (R1 fix round 3) is the one direct test of this in these data, and it PARTLY separates",
  "them: given the 24-72 h values the PK reaches a 23 h terminal phase, the fitted koff scale becomes less",
  "extreme, the PET fit improves, and occupancy at 4.5 mg falls (occupancy_sensitivity_J.csv) -- the predicted direction.",
  "It is not decisive, because that PK costs a large increase in weighted SSE against the reported 10 h half-lives (which are",
  "a 0-24 h biexponential estimand, not the model's terminal slope), so the data are internally inconsistent on this point.",
  "Slow dissociation still carries most of the tail under every analysis: koff_NTX stays far below the in vitro",
  "value (koff_provenance.csv). Occupancy at 4.5 mg should therefore be read across both analyses, not from the primary alone.")
