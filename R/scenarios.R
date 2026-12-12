# Structural scenarios (R5 design D1-D3; script 03b). A scenario crosses a PK structure -- the adopted dose-dependent first
# pass (`fp_dose`, output/results/pk_fit.rds) or the linear model (`linear`, pk_fit_linear.rds) -- with kpuu_BN, the unbound
# brain-to-plasma partition of 6-beta-naltrexol (grid and reference in data/params/model_options.csv). Every scenario is
# recalibrated on the PET rows with script 03's own steps (R/binding_calib.R) and checked against the human
# central-exclusion study (D2; Yancey-Wrona 2011: 6-beta-naltrexol up to 20 mg IV over 30 min had no central effect).
SCENARIO_PK_FILES <- c(fp_dose = "pk_fit.rds", linear = "pk_fit_linear.rds")
SCENARIO_ID_PREFIX <- c(fp_dose = "fpdose", linear = "linear")

# "fpdose_k0.1", "linear_k0", ...: each kpuu_BN is formatted on its own (format() of a whole vector pads 1 to "1.00").
scenario_id <- function(pk_structure, kpuu_BN) {
  bad <- setdiff(pk_structure, names(SCENARIO_ID_PREFIX))
  if (length(bad)) stop("scenario_id: pk_structure must be one of ", paste(names(SCENARIO_ID_PREFIX), collapse = ", "),
                        " (got ", paste(bad, collapse = ", "), ")", call. = FALSE)
  paste0(unname(SCENARIO_ID_PREFIX[pk_structure]), "_k", vapply(kpuu_BN, format, ""))
}

# The scenarios, fp_dose first and kpuu_BN in grid order. The reference is fp_dose at kpuu_bn_reference (design D3); the
# co-reference is linear PK at the same kpuu_BN.
scenario_grid <- function(opts = read_model_options()) {
  k <- opts$kpuu_bn_grid; ref <- opts$kpuu_bn_reference
  if (!length(k) || anyNA(k) || any(k < 0) || anyDuplicated(k)) stop("kpuu_bn_grid must hold distinct non-negative values", call. = FALSE)
  if (length(ref) != 1 || !ref %in% k) stop("kpuu_bn_reference (", paste(ref, collapse = ", "), ") is not a kpuu_bn_grid value", call. = FALSE)
  st <- rep(names(SCENARIO_PK_FILES), each = length(k)); kk <- rep(k, times = length(SCENARIO_PK_FILES))
  data.frame(id = scenario_id(st, kk), pk_structure = st, kpuu_BN = kk, is_reference = st == "fp_dose" & kk == ref,
             is_coreference = st == "linear" & kk == ref, stringsAsFactors = FALSE)
}

# The scenarios one run of script 03b computes, with the `smoke_run` flag that scenario_grid.csv carries (frozen under
# stage S, so a scenario pass can refuse a smoke grid). A smoke run (V5_03B_SMOKE=1; scratch copies only) computes
# fpdose_k1, the reference and the consistency-guard scenario, taken from the grid so that a design-D3 fallback is followed.
scenario_run_set <- function(grid, smoke, guard_id) {
  keep <- if (isTRUE(smoke)) grid$id %in% unique(c("fpdose_k1", grid$id[grid$is_reference], guard_id)) else rep(TRUE, nrow(grid))
  run <- grid[keep, , drop = FALSE]
  run$smoke_run <- isTRUE(smoke)
  rownames(run) <- NULL
  run
}

# Ruling R11: the primary pass (scripts 02 and 03) must have calibrated at the reference kpuu_BN, so that the primary
# outputs ARE the reference scenario. Outside smoke mode a mismatch stops 03b before any fit; in smoke mode (legacy outputs
# in a scratch copy) it is returned as a WARNING line for the log and scenario_reference_check.txt.
scenario_primary_note <- function(bpJ03, opts, smoke) {
  k03 <- scenario_guard_kpuu(bpJ03); ref <- opts$kpuu_bn_reference; ref_id <- scenario_id("fp_dose", ref)
  if (isTRUE(all.equal(k03, ref))) return(sprintf("The primary pass (script 03) is the reference scenario %s.", ref_id))
  msg <- sprintf("the primary pass (scripts 02 and 03) did not run at the reference kpuu_BN: binding_params_J.rds has kpuu_BN = %s (a file without kpuu_BN means 1) but data/params/model_options.csv has kpuu_bn_reference = %s, so the primary outputs are not the reference scenario %s (ruling R11). Rerun scripts 02 and 03 at the reference; running 03b on such legacy outputs (a scratch copy) needs V5_03B_SMOKE=1.",
                 format(k03), format(ref), ref_id)
  if (!isTRUE(smoke)) stop(msg, call. = FALSE)
  paste("WARNING:", msg)
}

# The two PK fits by structure, checked to be what their labels claim: a rerun of script 01 that adopted another dose
# model would otherwise mislabel every scenario.
scenario_pk_fits <- function(res_dir) {
  fits <- lapply(SCENARIO_PK_FILES, function(f) {
    p <- file.path(res_dir, f)
    if (!file.exists(p)) stop("scenario PK fit missing: ", p, call. = FALSE)
    readRDS(p) })
  dm <- vapply(fits, function(f) pk_dose_model_of(f$par), "")
  if (!identical(unname(dm), names(SCENARIO_PK_FILES)))
    stop("scenario PK fits: ", paste(sprintf("%s has dose model %s", SCENARIO_PK_FILES, dm), collapse = "; "), "; expected ",
         paste(sprintf("%s for %s", names(SCENARIO_PK_FILES), SCENARIO_PK_FILES), collapse = " and "), call. = FALSE)
  fits
}

# 6-beta-naltrexol given intravenously as a zero-order infusion, with no parent: the metabolite compartment of
# simulate_pk() (one compartment; volume Vm, clearance CLm, unbound fraction fu_BN), solved exactly. Same columns as
# simulate_pk() (nM); time 0 is always included. The metabolite disposition is APPARENT (fm fixed at 1 in the PK fit), so
# if less than all of the parent forms 6-beta-naltrexol these concentrations are low by that fraction. The dose is
# converted with the free-base molecular weight (no salt correction).
simulate_bn_iv <- function(dose_mg, infusion_h, times, pkp) {
  stopifnot(length(dose_mg) == 1, dose_mg >= 0, length(infusion_h) == 1, infusion_h > 0)
  k <- pkp$CLm / pkp$Vm; rate <- mg_to_nmol(dose_mg, "BN") / infusion_h
  t <- sort(unique(c(0, times)))
  am <- rate / k * (1 - exp(-k * pmin(t, infusion_h))) * exp(-k * pmax(t - infusion_h, 0))
  cm <- am / pkp$Vm
  data.frame(time = t, Cp_NTX = 0, Cp_BN = cm, Cu_NTX = 0, Cu_BN = pkp$fu_BN * cm)
}

# D2: the maximum predicted BN-alone MOR occupancy over a window after the START of the infusion (dose and duration from
# model_options.csv), with the scenario's metabolite disposition (pkp) and its kpuu_BN, keq and stage-J BN binding (bp).
# Consistent if that maximum is below central_exclusion_threshold. The default window is the primary one,
# central_exclusion_window_h (1-2 h, the documented test times; ruling R6); pass central_exclusion_window_h_sensitivity
# for the 0.5-6 h sensitivity. Occupancy is evaluated every `step` hours.
central_exclusion <- function(bp, pkp, opts, window = opts$central_exclusion_window_h, step = 0.01) {
  stopifnot(length(window) == 2, window[1] >= 0, window[2] > window[1])
  inf_h <- opts$central_exclusion_infusion_h
  tt <- sort(unique(c(round(seq(0, window[2], by = step), 10), inf_h, window)))
  occ <- simulate_occupancy(simulate_bn_iv(opts$central_exclusion_dose_mg, inf_h, tt, pkp), bp)
  w <- occ$time >= window[1] & occ$time <= window[2]
  i <- which.max(occ$R_BN[w]); m <- occ$R_BN[w][i]
  list(max_RO_BN = m, t_at_max_h = occ$time[w][i], consistent = m < opts$central_exclusion_threshold, window_h = window)
}

# Consistency guard (ruling R2): the scenario that repeats script 03's calibration -- the adopted PK structure (fp_dose) at
# the kpuu_BN 03 used -- must reproduce 03's stage-J scales within a relative `tol`, at the same keq.
scenario_guard_kpuu <- function(bpJ03) if (is.null(bpJ03$kpuu_BN)) 1 else bpJ03$kpuu_BN   # a pre-kpuu_BN file means 1
scenario_consistency_check <- function(bp, bp03, tol = 1e-4) {
  rel <- c(kd_scale = bp$kd_scale / bp03$kd_scale - 1, koff_scale = bp$koff_scale / bp03$koff_scale - 1)
  pass <- all(is.finite(rel)) && all(abs(rel) < tol) && isTRUE(all.equal(bp$keq, bp03$keq))
  list(pass = pass, rel_diff = rel,
       message = sprintf("Consistency guard (ruling R2): stage-J kd_scale %.6g against script 03's %.6g (relative difference %.2e), koff_scale %.6g against %.6g (%.2e), keq %g against %g; tolerance %g relative: %s",
                         bp$kd_scale, bp03$kd_scale, rel[["kd_scale"]], bp$koff_scale, bp03$koff_scale, rel[["koff_scale"]],
                         bp$keq, bp03$keq, tol, if (pass) "PASS" else "FAIL"))
}
# Exact stage-A2 check (fix round 1): the guard scenario's stage-A2 Kd scale against script 03's binding_params_A2.rds. The
# A2 fit does not depend on the stage-J start, so it must equal script 03's.
scenario_a2_check <- function(kd_scale, kd_scale03, tol = 1e-4) {
  rel <- kd_scale / kd_scale03 - 1
  pass <- isTRUE(is.finite(rel) && abs(rel) < tol)
  list(pass = pass, rel_diff = rel,
       message = sprintf("Stage-A2 check: kd_scale %.6g against script 03's binding_params_A2.rds %.6g (relative difference %.2e); tolerance %g relative: %s",
                         kd_scale, kd_scale03, rel, tol, if (pass) "PASS" else "FAIL"))
}

# One structural scenario from one stage-J start, with script 03's steps: stage A = the in vitro binding with the scenario's
# kpuu_BN (predictions only; no PET row is fitted), stage A2 = one Kd scale fitted to the Rabiner rows, stage J = Kd and koff
# scales fitted jointly to all rows at the fixed keq. `start` = c(log kd_scale, log koff_scale); an NA log kd_scale is
# replaced by the log of the stage-A2 Kd scale (script 03's convention).
fit_scenario <- function(pkp, kpuu_BN, bp_invitro, pet, keq, start) {
  stopifnot(length(start) == 2, is.finite(start[2]))
  bpA <- modifyList(bp_invitro, list(kpuu_BN = kpuu_BN))
  predA <- predict_pet(bpA, pet, pkp)
  fitA2 <- fit_stage_a2(bpA, pet[pet_is_rabiner(pet), , drop = FALSE], pkp)
  fitA2$pred <- predict_pet(fitA2$bp, pet, pkp)
  if (is.na(start[1])) start[1] <- log(fitA2$kd_scale)
  fitJ <- fit_binding_joint(bpA, pet, pkp, keq = keq, start = start)
  bpJ <- stage_j_params(bpA, fitJ, sprintf("keq fixed at %g per h, the primary (script 03) choice; not refitted per scenario", keq))
  list(kpuu_BN = kpuu_BN, keq = keq, start = start, bpA = bpA, predA = predA, fitA2 = fitA2, fitJ = fitJ, bpJ = bpJ,
       metrics = pet_metrics_table(pet, predA, fitA2$pred, fitJ$pred))
}

# Stage-J starts, the same for every scenario: script 03's two (the stage-A2 Kd scale with koff scale 0.01 or 0.1) and
# script 03's stage-J optimum at the adopted keq (ruling R2). The lowest weighted SSE over the starts is kept.
scenario_starts <- function(fit03, keq) {
  opt <- fit03$fits[[as.character(keq)]]$log_scales
  if (is.null(opt)) stop("binding_fit_J.rds holds no stage-J fit at keq = ", keq, call. = FALSE)
  data.frame(start = c(sprintf("stage-A2 Kd scale, koff scale %g", J_KOFF_STARTS), "script 03 stage-J optimum"),
             log_kd0 = c(rep(NA_real_, length(J_KOFF_STARTS)), opt[[1]]), log_koff0 = c(log(J_KOFF_STARTS), opt[[2]]),
             stringsAsFactors = FALSE)
}
scenario_fit_jobs <- function(run, starts) {
  ix <- expand.grid(s = seq_len(nrow(starts)), r = seq_len(nrow(run)))
  data.frame(run[ix$r, c("id", "pk_structure", "kpuu_BN")], starts[ix$s, ], row.names = NULL, stringsAsFactors = FALSE)
}
# One fit task (a PSOCK job: every input travels in the arguments); pk_par is a list of PK parameter lists by structure.
scenario_fit_job <- function(i, jobs, pk_par, bp_invitro, pet, keq) {
  t0 <- Sys.time()
  f <- fit_scenario(pk_par[[jobs$pk_structure[i]]], jobs$kpuu_BN[i], bp_invitro, pet, keq, c(jobs$log_kd0[i], jobs$log_koff0[i]))
  f$id <- jobs$id[i]; f$start_label <- jobs$start[i]; f$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  f
}
# Per scenario (named, in the order of `jobs`): the fit with the lowest stage-J weighted SSE, with every start's value.
scenario_select_fits <- function(all_fits, jobs) {
  ids <- unique(jobs$id)
  stats::setNames(lapply(ids, function(id) {
    f <- all_fits[jobs$id == id]; w <- vapply(f, function(x) x$fitJ$wsse, 0)
    b <- best_fit_by_wsse(f, w)
    b$n_starts <- length(f); b$start_wsse <- stats::setNames(w, jobs$start[jobs$id == id]); b$start_wsse_spread <- diff(range(w))
    b }), ids)
}

# Everything a scenario needs after its stage-J fit: the stage-J exposure cache on the dose grid (with the dose count each
# profile needed to reach steady state), steady-state occupancy, the single-dose occupancy ED50 at `ed50_time_h` for stages
# A, A2 and J, DOR/KOR occupancy, and D2 on the primary and sensitivity windows. Warnings (a profile not at steady state, an
# ED50 that cannot be bracketed) are collected and returned instead of being lost on a worker.
scenario_summaries <- function(fit, pkp, dose_grid, bc, opts, ed50_time_h = 4) {
  warns <- character(0)
  cache <- withCallingHandlers(exposure_cache(dose_grid, pkp, fit$bpJ, max_doses = EXPOSURE_MAX_DOSES),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  ed50 <- vapply(list(A = fit$bpA, A2 = fit$fitA2$bp, J = fit$bpJ), function(bp) tryCatch(occupancy_ed50(bp, pkp, ed50_time_h),
    error = function(e) { warns <<- c(warns, paste("ED50:", conditionMessage(e))); NA_real_ }), 0)
  list(cache = cache, occupancy = steady_state_occupancy(cache), n_doses = vapply(cache, function(z) attr(z, "n_doses"), 0L),
       ed50 = ed50, dor_kor = dor_kor_occupancy(cache, bc, fit$bpJ, "J"),
       d2 = list(primary = central_exclusion(fit$bpJ, pkp, opts, opts$central_exclusion_window_h),
                 sensitivity = central_exclusion(fit$bpJ, pkp, opts, opts$central_exclusion_window_h_sensitivity)),
       warnings = warns)
}
scenario_summary_job <- function(id, fits, pk_par, pk_structure_of, dose_grid, bc, opts, ed50_time_h = 4)
  scenario_summaries(fits[[id]], pk_par[[pk_structure_of[[id]]]], dose_grid, bc, opts, ed50_time_h)

# ---- output tables ----
or_na <- function(x) if (is.null(x)) NA else x

# scenario_pet_fit.csv rows: fit to all PET rows per stage, the scales, and the single-dose ED50 at 4 h.
scenario_pet_fit_rows <- function(id, fit, ed50) {
  m <- fit$metrics; at <- function(st) m[m$stage == st, , drop = FALSE]
  a <- at("A"); a2 <- at("A2 all"); j <- at("J all"); fJ <- fit$fitJ; bps <- list(fit$bpA, fit$fitA2$bp, fit$bpJ)
  data.frame(id = id, stage = c("A", "A2", "J"), rmse = c(a$RMSE, a2$RMSE, j$RMSE), mae = c(a$MAE, a2$MAE, j$MAE),
             wsse = c(a$wSSE, a2$wSSE, j$wSSE), n_within_15 = c(a$n_within_15, a2$n_within_15, j$n_within_15),
             kd_scale = c(1, fit$fitA2$kd_scale, fJ$kd_scale), koff_scale = c(1, 1, fJ$koff_scale),
             hessian_pd = c(NA, NA, fJ$hessian_pd), ed50_4h_mg = unname(ed50[c("A", "A2", "J")]),
             keq = vapply(bps, `[[`, 0, "keq"), Kd_NTX_nM = vapply(bps, `[[`, 0, "Kd_NTX"), Kd_BN_nM = vapply(bps, `[[`, 0, "Kd_BN"),
             koff_NTX_per_h = vapply(bps, `[[`, 0, "koff_NTX"), koff_BN_per_h = vapply(bps, `[[`, 0, "koff_BN"),
             log_kd_scale_se = c(NA, NA, fJ$se_log[[1]]), log_koff_scale_se = c(NA, NA, fJ$se_log[[2]]),
             n_starts = c(NA, NA, or_na(fit$n_starts)), start_wsse_spread = c(NA, NA, or_na(fit$start_wsse_spread)),
             best_start = c(NA, NA, or_na(fit$start_label)), stringsAsFactors = FALSE)
}

# The stage-J fit of scenario `id` after start selection (lowest weighted SSE over the stages-J starts), from the object 03b
# saves as scenario_fits.rds (`jobs`, `fits`, `keq`, `guard`). The fit carries bpA (the scenario's stage-A binding list, the
# base of every Kd and koff scale), fitJ and the other per-start fields of fit_scenario().
scenario_selected_fit <- function(id, sf) {
  ix <- which(sf$jobs$id == id)
  if (!length(ix)) stop("scenario_fits.rds holds no stage-J fit for scenario '", id, "'", call. = FALSE)
  scenario_select_fits(sf$fits[ix], sf$jobs[ix, , drop = FALSE])[[id]]
}

# The Laplace fit (log_scales mode, cov, hessian_pd) that scenario `id`'s Laplace draws come from, in ONE place for 03b's
# band and script 14 (ruling R14). The consistency-guard scenario (sf$guard$id) -- the reference in a pipeline run (ruling
# R11) -- uses script 03's own fit (fit03 = binding_fit_J.rds at the adopted keq; ruling R14a): its refitted optimum agrees
# with 03's within the R2 tolerance, but the numerical Laplace covariance at that optimum differs by about 5%, so only 03's
# own mode and covariance reproduce script 03's band exactly. Every other scenario uses its selected start's fitJ.
scenario_uses_fit03 <- function(id, sf) identical(id, sf$guard$id)
# The provenance label of that choice (the laplace_from column of scenario_occupancy_band.csv and pet_design.csv).
scenario_laplace_from <- function(id, sf)
  if (scenario_uses_fit03(id, sf)) "script 03 stage-J fit (binding_fit_J.rds)" else "this scenario's stage-J fit"
scenario_laplace_fit <- function(id, sf, fit03) {
  if (!scenario_uses_fit03(id, sf)) return(scenario_selected_fit(id, sf)$fitJ)
  f <- fit03$fits[[as.character(sf$keq)]]
  if (is.null(f)) stop("binding_fit_J.rds holds no stage-J fit at keq = ", sf$keq, call. = FALSE)
  f
}

# scenario_occupancy_band.csv rows of one scenario: script 03's band summary, or NA rows when the stage-J Hessian is not
# positive definite (no Laplace draws possible).
scenario_band_rows <- function(id, M, point, doses, seed, keq, n_requested) {
  out <- if (!is.null(M)) occupancy_band_rows(M, point, doses, "binding_only", seed, keq) else
    data.frame(stage = "J", dose_mg = doses, uncertainty_source = "binding_only", mean_RO_point = unname(point),
               mean_RO_median = NA_real_, mean_RO_lo95 = NA_real_, mean_RO_hi95 = NA_real_, n_draws = 0, n_draws_requested = n_requested,
               n_draws_not_steady = NA_real_, seed = seed,
               method = "none: the stage-J Hessian is not positive definite, so no Laplace draws are possible", keq = keq)
  cbind(id = id, out, stringsAsFactors = FALSE)
}

# scenario_central_exclusion.csv rows of one scenario: one per window (primary, sensitivity). The note is built from opts
# and the window actually evaluated, so its text cannot contradict the numeric columns.
scenario_d2_note <- function(window, window_h, opts)
  paste(if (window == "primary")
          sprintf("PRIMARY window (headline filter): %g-%g h after the start of the infusion, the documented test times (US patent 8748448 B2, Example 8; ruling R6).", window_h[1], window_h[2])
        else sprintf("SENSITIVITY window: %g-%g h after the start of the infusion, the pre-stated window (ruling R6).", window_h[1], window_h[2]),
        sprintf("%g mg 6-beta-naltrexol IV over %g h, no parent, with the scenario's metabolite disposition (CLm, Vm, fu_BN; apparent, fm fixed at 1, free-base dose), kpuu_BN, keq and stage-J binding; consistent = maximum BN-alone MOR occupancy in the window below %g.",
                opts$central_exclusion_dose_mg, opts$central_exclusion_infusion_h, opts$central_exclusion_threshold))
scenario_d2_rows <- function(id, pk_structure, kpuu_BN, d2, opts)
  do.call(rbind, lapply(names(d2), function(w) data.frame(id = id, pk_structure = pk_structure, kpuu_BN = kpuu_BN, window = w,
    window_start_h = d2[[w]]$window_h[1], window_end_h = d2[[w]]$window_h[2], dose_mg = opts$central_exclusion_dose_mg,
    infusion_h = opts$central_exclusion_infusion_h, max_RO_BN = d2[[w]]$max_RO_BN, t_at_max_h = d2[[w]]$t_at_max_h,
    threshold = opts$central_exclusion_threshold, consistent = d2[[w]]$consistent,
    note = scenario_d2_note(w, d2[[w]]$window_h, opts), stringsAsFactors = FALSE)))

# Headline (design D3): the range of mean steady-state occupancy at `dose` over the D2-consistent scenarios, BOTH PK
# structures pooled, with the ids at each end. One row per D2 window; the primary-window row is the headline.
scenario_headline <- function(occ, ce, grid, dose = 4.5) {
  o <- occ[occ$stage == "J" & abs(occ$dose_mg - dose) < 1e-9, , drop = FALSE]
  ro <- stats::setNames(o$mean_RO, o$id)
  at <- function(id) if (!is.na(id) && id %in% names(ro)) ro[[id]] else NA_real_
  first <- function(x) if (length(x)) x[1] else NA_character_
  ref <- first(grid$id[grid$is_reference]); coref <- first(grid$id[grid$is_coreference])
  wins <- intersect(c("primary", "sensitivity"), unique(ce$window))
  do.call(rbind, lapply(wins, function(w) {
    cw <- ce[ce$window == w, , drop = FALSE]
    ok <- cw$id[cw$consistent %in% TRUE & cw$id %in% names(ro)]; v <- ro[ok]; has <- length(v) > 0
    data.frame(d2_window = w, role = if (w == "primary") "HEADLINE" else "sensitivity",
               window_start_h = cw$window_start_h[1], window_end_h = cw$window_end_h[1], dose_mg = dose, n_consistent = length(v),
               min_mean_RO = if (has) min(v) else NA_real_, min_id = if (has) names(v)[which.min(v)] else NA_character_,
               max_mean_RO = if (has) max(v) else NA_real_, max_id = if (has) names(v)[which.max(v)] else NA_character_,
               pk_structures = paste(sort(unique(grid$pk_structure[grid$id %in% ok])), collapse = ";"), ids_consistent = paste(ok, collapse = ";"),
               reference_id = ref, reference_mean_RO = at(ref), reference_consistent = ref %in% ok,
               coreference_id = coref, coreference_mean_RO = at(coref), coreference_consistent = coref %in% ok,
               note = sprintf("Mean steady-state MOR occupancy at %g mg once daily (stage J): range over the scenarios consistent with the human central-exclusion check (D2) on the %g-%g h window, both PK structures pooled.%s",
                              dose, cw$window_start_h[1], cw$window_end_h[1],
                              if (w == "primary") " The headline." else " Sensitivity to the D2 window (ruling R6); not the headline."),
               stringsAsFactors = FALSE)
  }))
}

# D2 check of the reference scenario (design D3 fallback), on the PRIMARY window. If the reference fails, the fallback is
# the largest fp_dose grid kpuu_BN that passes. `lines` is the text of scenario_reference_check.txt (first line PASS or FAIL).
scenario_reference_check <- function(grid, ce) {
  pr <- ce[ce$window == "primary", , drop = FALSE]
  ref <- grid[grid$is_reference, , drop = FALSE]
  r <- pr[pr$id %in% ref$id, , drop = FALSE]
  if (nrow(ref) != 1 || nrow(r) != 1) stop("scenario_reference_check: no primary-window D2 result for the reference scenario", call. = FALSE)
  detail <- sprintf("reference %s (pk_structure %s, kpuu_BN %s): maximum BN-alone MOR occupancy %.4f at %.2f h, primary window %g-%g h after the start of the infusion; threshold %g",
                    r$id, r$pk_structure, format(r$kpuu_BN), r$max_RO_BN, r$t_at_max_h, r$window_start_h, r$window_end_h, r$threshold)
  if (isTRUE(r$consistent))
    return(list(pass = TRUE, reference_id = r$id, fallback_kpuu_BN = NA_real_, fallback_id = NA_character_,
                lines = c("PASS", paste0(detail, ": consistent."))))
  cand <- pr[pr$pk_structure == "fp_dose" & pr$consistent %in% TRUE, , drop = FALSE]
  fb <- if (nrow(cand)) cand[which.max(cand$kpuu_BN), , drop = FALSE] else NULL
  list(pass = FALSE, reference_id = r$id, fallback_kpuu_BN = if (is.null(fb)) NA_real_ else fb$kpuu_BN,
       fallback_id = if (is.null(fb)) NA_character_ else fb$id,
       lines = c("FAIL", paste0(detail, ": NOT consistent."),
                 if (is.null(fb)) "fallback_kpuu_BN: NA (no fp_dose scenario that was run passes the primary-window check)"
                 else sprintf("fallback_kpuu_BN: %s (%s, the largest fp_dose grid kpuu_BN that passes the primary-window check)", format(fb$kpuu_BN), fb$id),
                 "Design D3 fallback: set kpuu_bn_reference to the fallback value in data/params/model_options.csv and rerun the primary pass."))
}
