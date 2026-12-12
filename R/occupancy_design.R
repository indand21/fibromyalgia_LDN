# PET/PK study design, washout and onset (R5 design D13; script 14). Occupancy is a fraction (0-1) except where a function
# says percent; PET protocols and the classification work in percent, as the PET data do.

# Candidate PET protocols: single 1.5 and 4.5 mg scanned 2, 4 and 24 h after the dose; 28 daily doses (one dose a day,
# scanned 2 h (peak) and 24 h (trough) after the last). `time_h` is hours after the last dose, the convention of
# predict_pet(). 28 doses is the brief's count; it is NOT always steady state when dissociation is slow (fpdose_k1 needs 39
# doses at 1.5 mg), so pet_design.csv also gives ss_pred_pct, the certified steady-state prediction at the same scan time.
PET_DESIGN_DOSES <- c(1.5, 4.5)
PET_DESIGN_DAILY_DOSES <- 28L
DESIGN_N_GRID <- c(4L, 6L, 8L, 10L, 12L)                 # cohort sizes of the classification
DESIGN_CLASS_SEED <- 1616L; DESIGN_CLASS_N_SIM <- 20000L
DESIGN_WASHOUT_THRESHOLDS <- c(0.5, 0.2, 0.1)            # occupancy fractions
DESIGN_WASHOUT_HORIZON_H <- 720                          # 30 days
DESIGN_ONSET_FRAC <- 0.9
DESIGN_DRAW_CHUNK <- 25L                                 # Laplace draws per parallel task
pet_protocols <- function() {
  single <- expand.grid(time_h = c(2, 4, 24), dose_mg = PET_DESIGN_DOSES, KEEP.OUT.ATTRS = FALSE)
  daily <- expand.grid(time_h = c(2, 24), dose_mg = PET_DESIGN_DOSES, KEEP.OUT.ATTRS = FALSE)
  single$regimen <- "single"; single$n_doses <- 1L
  daily$regimen <- "daily"; daily$n_doses <- PET_DESIGN_DAILY_DOSES
  p <- rbind(single, daily)
  p$protocol <- sprintf("%s_%gmg_%gh", ifelse(p$regimen == "single", "single", paste0("daily", p$n_doses)), p$dose_mg, p$time_h)
  rownames(p) <- NULL
  p[, c("protocol", "dose_mg", "regimen", "n_doses", "time_h")]
}

# Absolute MOR occupancy (percent) predicted for each protocol row, for binding list `bp` and PK parameters `pkp`. `pk_sims`
# (pet_pk_sims(protocols, pkp)) reuses the PK solves across binding parameter sets; the result is identical with or without it.
predict_protocols <- function(bp, pkp, protocols, pk_sims = NULL) predict_pet(bp, protocols, pkp, pk_sims)

# Probability of classifying the PK structure correctly from a PET cohort mean. pred_a and pred_b are draws of the cohort-mean
# PREDICTION (percent) under structure a and b (the binding-Laplace draws). A simulated cohort mean is a randomly chosen
# draw of the true structure plus N(0, sd_pet^2 / n), n subjects with per-subject SD sd_pet; it is assigned to the structure
# with the nearer predictive mean (the mean of that structure's draws). Common random numbers across n; a tie counts half.
classify_structure <- function(pred_a, pred_b, sd_pet, n_grid, n_sim = DESIGN_CLASS_N_SIM, seed = DESIGN_CLASS_SEED) {
  if (!length(pred_a) || !length(pred_b) || !all(is.finite(c(pred_a, pred_b))))
    stop("classify_structure: the predictions must be non-empty and finite", call. = FALSE)
  stopifnot(length(sd_pet) == 1, sd_pet >= 0, all(n_grid > 0), n_sim >= 1)
  ma <- mean(pred_a); mb <- mean(pred_b)
  u <- with_mt_seed(seed, list(ia = sample.int(length(pred_a), n_sim, replace = TRUE), ib = sample.int(length(pred_b), n_sim, replace = TRUE),
                               za = stats::rnorm(n_sim), zb = stats::rnorm(n_sim)))
  hit <- function(x, near, far) { d <- abs(x - near) - abs(x - far); (sum(d < 0) + 0.5 * sum(d == 0)) / n_sim }
  do.call(rbind, lapply(n_grid, function(n) {
    se <- sd_pet / sqrt(n)
    data.frame(n = n, p_correct_if_a = hit(pred_a[u$ia] + se * u$za, ma, mb), p_correct_if_b = hit(pred_b[u$ib] + se * u$zb, mb, ma))
  }))
}

# Doses needed to reach steady state at `dose_mg` (exposure_profile()'s certified count). Used when no frozen exposure cache is
# at hand; script 14 takes the count from the scenario's exposure_cache_J.rds instead (design_cache_n_doses()).
design_ss_doses <- function(bp, pkp, dose_mg, tau = 24)
  attr(exposure_profile(dose_mg, pkp, bp, tau = tau, max_doses = EXPOSURE_MAX_DOSES), "n_doses")

# One regimen solve shared by washout and onset: `n_doses` once-daily doses, then no dosing for `horizon_h`, occupancy on a
# `step` grid. The onset's grid (0 to tau * n_doses) is a prefix of it.
design_regimen_occupancy <- function(bp, pkp, dose_mg, n_doses, horizon_h = DESIGN_WASHOUT_HORIZON_H, tau = 24, step = 0.25) {
  n <- as.integer(n_doses)
  simulate_occupancy(simulate_pk(dose_mg, seq(0, tau * (n - 1) + horizon_h, by = step), pkp, tau, n), bp)
}
design_resolve_regimen <- function(bp, pkp, dose_mg, n_doses, occ, horizon_h, tau, step) {
  if (!is.null(occ) && is.null(n_doses)) stop("n_doses is required with a precomputed occupancy", call. = FALSE)
  n <- if (is.null(n_doses)) design_ss_doses(bp, pkp, dose_mg, tau) else as.integer(n_doses)
  list(n = n, occ = if (is.null(occ)) design_regimen_occupancy(bp, pkp, dose_mg, n, horizon_h, tau, step) else occ)
}

# Washout: dose `dose_mg` once daily to steady state (n_doses, default the certified count), then stop. For each threshold
# (an absolute occupancy fraction), hours after the last dose until occupancy has fallen to the threshold and stays below it:
# the last time the post-dose occupancy is at or above the threshold (linear interpolation on the 0.25 h grid). 0 if occupancy
# never reaches the threshold after the last dose (the trough and the peak are both below it); NA if it is still at or above
# the threshold after `horizon_h` (30 days). `occ` (design_regimen_occupancy()) reuses a solve.
washout_times <- function(bp, pkp, dose_mg, thresholds = DESIGN_WASHOUT_THRESHOLDS, n_doses = NULL, horizon_h = DESIGN_WASHOUT_HORIZON_H,
                          tau = 24, step = 0.25, occ = NULL) {
  stopifnot(dose_mg > 0, all(thresholds > 0))
  r <- design_resolve_regimen(bp, pkp, dose_mg, n_doses, occ, horizon_h, tau, step)
  t0 <- tau * (r$n - 1)
  w <- r$occ$time >= t0; t <- r$occ$time[w] - t0; ro <- r$occ$RO[w]
  data.frame(threshold = thresholds, hours_after_last_dose = vapply(thresholds, function(th) {
    above <- which(ro >= th)
    if (!length(above)) return(0)
    j <- max(above)
    if (j == length(ro)) return(NA_real_)
    t[j] + (ro[j] - th) / (ro[j] - ro[j + 1]) * (t[j + 1] - t[j])
  }, 0))
}

# Onset: dose `dose_mg` once daily from time 0; the dosing day k is the first whose interval-mean occupancy (trapezoid mean
# over [tau (k - 1), tau k]) reaches `frac` of the steady-state interval mean (the last of n_doses, default the certified
# count). Returns a whole number of days; NA at zero occupancy. `occ` (design_regimen_occupancy()) reuses a solve.
onset_days <- function(bp, pkp, dose_mg, frac = DESIGN_ONSET_FRAC, n_doses = NULL, tau = 24, step = 0.25, occ = NULL) {
  stopifnot(dose_mg > 0, frac > 0, frac <= 1)
  r <- design_resolve_regimen(bp, pkp, dose_mg, n_doses, occ, DESIGN_WASHOUT_HORIZON_H, tau, step)
  m <- vapply(seq_len(r$n), function(k) { w <- r$occ$time >= tau * (k - 1) & r$occ$time <= tau * k
    t <- r$occ$time[w]; v <- r$occ$RO[w]; sum(diff(t) * (head(v, -1) + tail(v, -1)) / 2) / tau }, 0)
  if (!(m[r$n] > 0)) return(NA_real_)
  as.numeric(which(m >= frac * m[r$n])[1])
}

# ---- the frozen exposure cache (03b) ----

# The dose count that exposure_profile() certified for `dose_mg` in a scenario's exposure cache. exposure_profile() starts at 14
# doses and jumps ahead with a 20% margin, so this is an UPPER BOUND on the doses to steady state, not the time to it.
design_cache_n_doses <- function(cache, dose_mg) {
  p <- cache[[as.character(dose_mg)]]
  n <- if (is.null(p)) NULL else attr(p, "n_doses")
  if (is.null(n) || !is.finite(n)) stop("exposure_cache_J.rds holds no certified dose count for ", dose_mg, " mg", call. = FALSE)
  as.integer(n)
}
# Steady-state prediction (percent) at the scan time of each daily protocol row, from the cache's one-interval profile at that
# dose (hour = hours after the dose; the last hour of the interval equals hour 0 at steady state). NA for single-dose rows.
design_ss_pred <- function(cache, protocols) {
  vapply(seq_len(nrow(protocols)), function(i) {
    if (protocols$regimen[i] != "daily") return(NA_real_)
    p <- cache[[as.character(protocols$dose_mg[i])]]
    if (is.null(p)) stop("exposure_cache_J.rds holds no profile for ", protocols$dose_mg[i], " mg", call. = FALSE)
    j <- which(abs(p$hour - protocols$time_h[i]) < 1e-9)
    if (length(j) != 1) stop("exposure_cache_J.rds: no profile point at ", protocols$time_h[i], " h for ", protocols$dose_mg[i], " mg", call. = FALSE)
    100 * p$RO[j]
  }, 0)
}

# ---- script 14 inputs ----

# Everything script 14 reads for the scenarios of `grid` (read_scenario_grid()): scenario_fits.rds and binding_fit_J.rds (03b
# and 03), each scenario's binding_params_J.rds and exposure_cache_J.rds (03b's input folder) and the two PK fits (read through
# scenario_pk_fits(), which checks the dose model of each). A missing file is named; there is no fallback to another
# scenario's files. Returns the scenarios by id: the stage-J binding list `bp`, the PK parameters `pkp`, the stage-A list `bp0`
# that the Laplace scales multiply, the Laplace fit `laplace` and its provenance label `laplace_from` (scenario_laplace_fit(),
# scenario_laplace_from()), and the exposure cache `cache` restricted to the design doses.
design_scenario_inputs <- function(root, grid, doses = PET_DESIGN_DOSES) {
  res <- results_dir(root)
  if (anyNA(SCENARIO_PK_FILES[grid$pk_structure])) stop("script 14: unknown pk_structure in scenario_grid.csv", call. = FALSE)
  fixed <- file.path(res, c("scenario_fits.rds", "binding_fit_J.rds"))
  d <- scenario_input_dir(root, grid$id)
  bp_f <- file.path(d, "binding_params_J.rds"); cache_f <- file.path(d, "exposure_cache_J.rds")
  need <- c(fixed, bp_f, cache_f, file.path(res, unname(SCENARIO_PK_FILES)))
  if (any(!file.exists(need))) stop("script 14: missing input file(s): ", paste(need[!file.exists(need)], collapse = ", "), call. = FALSE)
  sf <- readRDS(fixed[1]); fit03 <- readRDS(fixed[2])
  if (isTRUE(sf$smoke)) stop("script 14: scenario_fits.rds is from a smoke run; rerun script 03b without V5_03B_SMOKE", call. = FALSE)
  if (length(setdiff(grid$id, sf$jobs$id))) stop("script 14: scenario_fits.rds lacks scenario(s) ", paste(setdiff(grid$id, sf$jobs$id), collapse = ", "), call. = FALSE)
  pk_par <- lapply(scenario_pk_fits(res), `[[`, "par")
  scen <- lapply(seq_len(nrow(grid)), function(i) {
    id <- grid$id[i]; bp <- readRDS(bp_f[i]); pk <- SCENARIO_PK_FILES[[grid$pk_structure[i]]]
    bad <- c(if (!identical(as.character(bp$scenario), id)) sprintf("scenario = '%s'", paste(bp$scenario, collapse = ",")),
             if (!identical(as.character(bp$pk_fit_file), pk)) sprintf("pk_fit_file = '%s' (expected %s)", paste(bp$pk_fit_file, collapse = ","), pk),
             if (!(is.numeric(bp$kpuu_BN) && length(bp$kpuu_BN) == 1 && isTRUE(all.equal(bp$kpuu_BN, grid$kpuu_BN[i]))))
               sprintf("kpuu_BN = %s (grid: %s)", paste(format(bp$kpuu_BN), collapse = ","), format(grid$kpuu_BN[i])),
             if (!(is.numeric(bp$keq) && length(bp$keq) == 1 && isTRUE(all.equal(bp$keq, sf$keq))))
               sprintf("keq = %s (scenario_fits.rds: %s; the point prediction uses the first, the Laplace draws the second)", paste(format(bp$keq), collapse = ","), paste(format(sf$keq), collapse = ",")))
    if (length(bad)) stop("script 14: ", bp_f[i], " disagrees with scenario_grid.csv or scenario_fits.rds: ", paste(bad, collapse = "; "), call. = FALSE)
    cache <- readRDS(cache_f[i])
    list(id = id, pk_structure = grid$pk_structure[i], kpuu_BN = grid$kpuu_BN[i], bp = bp, pkp = pk_par[[grid$pk_structure[i]]],
         bp0 = scenario_selected_fit(id, sf)$bpA, laplace = scenario_laplace_fit(id, sf, fit03), laplace_from = scenario_laplace_from(id, sf),
         cache = cache[as.character(doses)])
  })
  list(scenarios = stats::setNames(scen, grid$id), keq = sf$keq)
}

# ---- parallel tasks ----

# The Laplace-draw tasks: ids x chunks of `chunk` rows of n_draws (zero rows when no scenario has draws).
design_draw_tasks <- function(ids, n_draws, chunk = DESIGN_DRAW_CHUNK) {
  if (!length(ids)) return(data.frame(id = character(0), from = integer(0), to = integer(0), stringsAsFactors = FALSE))
  t <- do.call(rbind, lapply(ids, function(id) data.frame(id = id, from = seq(1L, n_draws, by = chunk), stringsAsFactors = FALSE)))
  t$to <- pmin(t$from + chunk - 1L, n_draws)
  t
}

# One task of the Laplace-draw predictions: rows `dJ` (log kd_scale, log koff_scale) of one scenario -> a matrix of protocol
# predictions (percent), one row per draw, NA for a draw whose simulation fails. `pk_sims`: the PK solves, shared by all draws.
design_draw_task <- function(dJ, bp0, pkp, protocols, keq, pk_sims = NULL) {
  t(vapply(seq_len(nrow(dJ)), function(i)
    tryCatch(predict_protocols(scale_binding(bp0, exp(dJ[i, 1]), exp(dJ[i, 2]), keq), pkp, protocols, pk_sims),
             error = function(e) rep(NA_real_, nrow(protocols))), numeric(nrow(protocols))))
}

# One washout-and-onset task for one scenario and dose, from ONE regimen solve; n_doses is the certified count of the cache.
design_summary_task <- function(sc, dose_mg, thresholds, frac, n_doses, horizon_h = DESIGN_WASHOUT_HORIZON_H) {
  occ <- design_regimen_occupancy(sc$bp, sc$pkp, dose_mg, n_doses, horizon_h)
  list(id = sc$id, dose_mg = dose_mg, n_doses = n_doses,
       washout = washout_times(sc$bp, sc$pkp, dose_mg, thresholds, n_doses = n_doses, horizon_h = horizon_h, occ = occ),
       onset = onset_days(sc$bp, sc$pkp, dose_mg, frac, n_doses = n_doses, occ = occ))
}

# ---- output tables (script 14) ----

# The notes of the four CSVs, built from the constants and options they describe.
design_notes <- function(n_draws, sd_pet, n_sim, horizon_h, frac, n_grid) {
  ss <- paste("Once-daily dosing to steady state with the dose count certified by exposure_profile() in the scenario's exposure cache (n_doses_certified_upper_bound):",
              "that count starts at 14 doses and jumps ahead with a 20 percent margin, so it is an UPPER BOUND on the doses needed, not the time to steady state.",
              "Stage-J binding parameters and the scenario's PK fit.")
  list(design = paste(
         "Predicted absolute MOR occupancy (percent) for the protocol: the point prediction uses the scenario's stage-J binding parameters and its PK fit.",
         sprintf("true_lo95 and true_hi95 are the 2.5%% and 97.5%% quantiles of %d binding-Laplace draws of the stage-J log Kd and log koff scales (draw_median is their median).", n_draws),
         "Only the seed (OCC_BAND_SEED) is shared across scenarios, as common random numbers; the draws themselves differ by scenario, each using its own Laplace mode and covariance.",
         sprintf("They are model-uncertainty intervals for the TRUE mean occupancy, not predictive intervals for an observed cohort mean (which would add the PET measurement SD, %g percentage points per subject).", sd_pet),
         "The daily protocols are scans after 28 daily doses (peak 2 h, trough 24 h after the last dose); that is not always steady state when dissociation is slow.",
         "ss_pred_pct is the certified steady-state prediction at the same scan time, from the scenario's exposure cache (NA for single-dose protocols)."),
       classification = paste(
         "Probability of assigning a PET cohort mean to the correct PK structure (fp_dose or linear) by the nearer predictive mean, at this kpuu_BN and protocol.",
         sprintf("The cohort mean of n subjects (n = %s) is the predicted occupancy (a binding-Laplace draw under the true structure) plus normal noise with SD %g / sqrt(n) percentage points (per-subject PET SD %g percentage points).",
                 paste(n_grid, collapse = ", "), sd_pet, sd_pet),
         sprintf("Each structure's predictive mean is the mean of its Laplace draws; %d simulated cohorts per structure, common random numbers across n.", n_sim)),
       washout = paste(
         "Hours after the last steady-state dose until MOR occupancy (a fraction) falls to the threshold and stays below it (the last time at or above it); 0 if it never reaches the threshold after the last dose;",
         sprintf("NA if it has not fallen below within %g days.", horizon_h / 24), ss),
       onset = paste(
         sprintf("First dosing day (counting the first dose as day 1) whose interval-mean MOR occupancy reaches %g percent of the steady-state interval mean.", 100 * frac), ss))
}

# pet_design.csv rows of one scenario `s` (id, pk_structure, kpuu_BN, laplace_from): the point prediction, the Laplace quantiles
# of the draw matrix M (draws x protocols; NULL when the stage-J Hessian is not positive definite: NA interval and a note), and
# ss_pred_pct.
design_protocol_table <- function(s, prot, point, ss_pred, M, n_requested, seed, note) {
  q <- if (is.null(M)) matrix(NA_real_, 4, nrow(prot)) else vapply(seq_len(nrow(prot)), function(j) summarise_draws(M[, j]), numeric(4))
  data.frame(id = s$id, pk_structure = s$pk_structure, kpuu_BN = s$kpuu_BN, prot, pred_pct = point, ss_pred_pct = ss_pred,
             true_lo95 = q[2, ], true_hi95 = q[3, ], draw_median = q[1, ], n_draws = if (is.null(M)) 0 else q[4, ], n_draws_requested = n_requested,
             seed = seed, laplace_from = s$laplace_from,
             note = if (is.null(M)) paste("NA interval: the stage-J Hessian is not positive definite, so no Laplace draws are possible.", note) else note,
             stringsAsFactors = FALSE, row.names = NULL)
}

# pet_design_classification.csv: fp_dose (a) against linear (b) at each kpuu_BN that has both structures in `grid`, per protocol
# and cohort size. `draws` are the draw matrices by scenario id (NULL entries: no draws, NA rows). Non-finite draws are dropped.
design_classification_table <- function(grid, prot, draws, sd_pet, n_grid, n_sim, seed, note) {
  fin <- function(M, j) { v <- M[, j]; v[is.finite(v)] }
  out <- lapply(sort(unique(grid$kpuu_BN)), function(k) {
    ia <- grid$id[grid$pk_structure == "fp_dose" & grid$kpuu_BN == k]; ib <- grid$id[grid$pk_structure == "linear" & grid$kpuu_BN == k]
    if (length(ia) != 1 || length(ib) != 1) return(NULL)
    do.call(rbind, lapply(seq_len(nrow(prot)), function(j) {
      Ma <- draws[[ia]]; Mb <- draws[[ib]]
      base <- data.frame(kpuu_BN = k, prot[j, ], structure_a = "fp_dose", structure_b = "linear", id_a = ia, id_b = ib, n = n_grid,
                         sd_pet_pp = sd_pet, sd_cohort_mean_pp = sd_pet / sqrt(n_grid), stringsAsFactors = FALSE, row.names = NULL)
      if (is.null(Ma) || is.null(Mb) || !length(fin(Ma, j)) || !length(fin(Mb, j)))
        return(cbind(base, mean_pred_fp_dose = NA_real_, mean_pred_linear = NA_real_, p_correct_if_fp_dose = NA_real_, p_correct_if_linear = NA_real_,
                     p_correct_mean = NA_real_, n_sim = n_sim, seed = seed,
                     note = paste("NA: no finite Laplace draws for one structure (stage-J Hessian not positive definite).", note)))
      a <- fin(Ma, j); b <- fin(Mb, j); r <- classify_structure(a, b, sd_pet, n_grid, n_sim, seed)
      cbind(base, mean_pred_fp_dose = mean(a), mean_pred_linear = mean(b), p_correct_if_fp_dose = r$p_correct_if_a, p_correct_if_linear = r$p_correct_if_b,
            p_correct_mean = (r$p_correct_if_a + r$p_correct_if_b) / 2, n_sim = n_sim, seed = seed, note = note)
    })) })
  do.call(rbind, out)
}
