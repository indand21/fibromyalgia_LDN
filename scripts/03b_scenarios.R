# Script 03b: structural scenarios (R5 design D1-D3); runs after scripts/03_test_pet.R.
# A scenario crosses a PK structure -- the adopted dose-dependent first pass (fp_dose, pk_fit.rds) or the linear model
# (linear, pk_fit_linear.rds) -- with kpuu_BN, the unbound brain-to-plasma partition of 6-beta-naltrexol (grid and
# reference in data/params/model_options.csv): 10 scenarios. Each is recalibrated on the PET rows with script 03's own
# steps (R/binding_calib.R): stage A predictions (in vitro binding at the scenario's kpuu_BN), the stage-A2 Kd scale on the
# Rabiner rows, and the stage-J Kd and koff scales on all rows at script 03's adopted keq. Stage J is fitted from three
# starts (script 03's two, plus script 03's stage-J optimum; ruling R2) and the lowest weighted SSE is kept. Then, per
# scenario: the stage-J exposure cache on script 03's dose grid; steady-state occupancy (mean, peak, trough, swing, the
# 6-beta-naltrexol share); the binding-only Laplace band at 4.5 mg ONLY (design D3, ruling R10; 500 draws seeded with
# script 03's band seed OCC_BAND_SEED, ruling R14, the same draws for every scenario; the consistency-guard scenario -- the
# reference in a pipeline run -- draws from script 03's own stage-J Laplace fit, so its band reproduces script 03's
# binding-only band at 4.5 mg exactly; the reference's 1.5 and 6 mg band is script 03's); DOR/KOR occupancy; the
# single-dose ED50 at 4 h; and the human central-exclusion check D2: 6-beta-naltrexol IV at the dose and infusion time of
# model_options.csv (Yancey-Wrona 2011: 20 mg over 0.5 h), the maximum BN-alone MOR occupancy on the primary window
# (1-2 h after the start of the infusion, ruling R6) and on the 0.5-6 h sensitivity window; consistent if below the
# threshold (0.5).
#
# Outputs. output/results/scenarios/<id>/: exposure_cache_J.rds, binding_params_J.rds, pet_metrics.csv (script 03's
# schema) and binding_stage.txt (J), the inputs of a scenario pass. output/results/: scenario_grid.csv (with smoke_run),
# scenario_pet_fit.csv, scenario_occupancy.csv, scenario_occupancy_band.csv, scenario_central_exclusion.csv,
# scenario_dor_kor.csv, scenario_headline.csv (range of mean occupancy at 4.5 mg over the D2-consistent scenarios of both
# PK structures; the primary-window row is the headline), scenario_fits.rds (every start, written before the guards) and
# scenario_reference_check.txt. Freeze stage "S": every per-scenario binding_params_J.rds and exposure_cache_J.rds, and
# scenario_grid.csv.
# Guards, in order. (1) Ruling R11, before any fit: outside smoke mode the script stops unless script 03 calibrated at
# kpuu_bn_reference (binding_params_J.rds$kpuu_BN; a file without it means 1), so that the primary outputs ARE the
# reference scenario; in smoke mode a mismatch is a WARNING line (log and scenario_reference_check.txt). (2) Consistency
# (ruling R2), right after the fits, which are saved to scenario_fits.rds first: the fp_dose scenario at the kpuu_BN script
# 03 used must reproduce 03's stage-J scales (binding_params_J.rds) and its stage-A2 Kd scale (binding_params_A2.rds)
# within a relative 1e-4, else the script stops. (3) D2 fallback (design D3), LAST, after every output is written and
# frozen: if the reference scenario fails D2 on the primary window, scenario_reference_check.txt names the largest fp_dose
# grid kpuu_BN that passes and the script stops (the reference then moves to that value and the primary pass is rerun);
# otherwise the file says PASS.
# SMOKE RUNS ONLY: the environment variable V5_03B_SMOKE=1 restricts the run to fpdose_k1, the reference and the guard
# scenario, with 20 Laplace draws, for scratch copies; scenario_grid.csv then says smoke_run = TRUE. The pipeline never sets
# it, and scripts/run_all.R clears it.
options(v5.root = normalizePath(".", winslash = "/")); source("R/utils.R"); source_all()
t_start <- Sys.time()
mins <- function(t0) as.numeric(difftime(Sys.time(), t0, units = "mins"))
say <- function(...) { cat(sprintf(...), "\n", sep = ""); flush(stdout()) }
RES <- "output/results"; SDIR <- file.path(RES, "scenarios")
SMOKE <- identical(Sys.getenv("V5_03B_SMOKE"), "1")
HEADLINE_DOSE <- 4.5; ED50_TIME_H <- 4
BAND_DOSES <- HEADLINE_DOSE; BAND_SEED <- OCC_BAND_SEED; N_DRAWS <- if (SMOKE) 20L else OCC_BAND_N_DRAWS   # rulings R10, R14
N_WORKERS <- default_n_workers()

opts <- read_model_options()
pk_fits <- scenario_pk_fits(RES); pk_par <- lapply(pk_fits, `[[`, "par")      # fp_dose: pk_fit.rds; linear: pk_fit_linear.rds
bp_invitro <- readRDS(file.path(RES, "binding_params_A.rds"))                   # stage A (in vitro), written by script 02
fit03 <- readRDS(file.path(RES, "binding_fit_J.rds")); bpJ03 <- readRDS(file.path(RES, "binding_params_J.rds"))
bpA2_03 <- readRDS(file.path(RES, "binding_params_A2.rds"))
pet <- read_test_data("data/test/pet_occupancy.csv", "A")                       # the PET rows, read exactly as script 03 reads them
bc <- read_dataset("data/params/binding_constants.csv")
keq <- fit03$keq_choice$keq                                                      # script 03's adopted keq, not refitted here
dose_grid <- as.numeric(names(readRDS(file.path(RES, "exposure_cache_A.rds")))) # script 03's dose grid
if (!all(c(HEADLINE_DOSE, 50) %in% dose_grid)) stop("the exposure dose grid lacks the headline and band dose (4.5 mg) or the DOR/KOR dose (50 mg)")
grid <- scenario_grid(opts)
primary_note <- scenario_primary_note(bpJ03, opts, SMOKE)                        # ruling R11: outside smoke mode, a mismatch stops here
guard_id <- scenario_id("fp_dose", scenario_guard_kpuu(bpJ03))
if (!guard_id %in% grid$id) stop("script 03 calibrated at kpuu_BN = ", scenario_guard_kpuu(bpJ03),
                                 ", which is not a grid value: the consistency guard (ruling R2) has no scenario to compare")
run <- scenario_run_set(grid, SMOKE, guard_id)
if (SMOKE) say("SMOKE RUN (V5_03B_SMOKE=1): scenarios %s only, %d Laplace draws. Not a pipeline run.", paste(run$id, collapse = ", "), N_DRAWS)
say("%s", primary_note)

# ---- 1. calibration: one task per scenario and start, load-balanced (the fits use no random numbers) ----
t1 <- Sys.time()
jobs <- scenario_fit_jobs(run, scenario_starts(fit03, keq))
all_fits <- with_cluster(min(nrow(jobs), N_WORKERS), function(cl)
  parallel::parLapplyLB(cl, seq_len(nrow(jobs)), scenario_fit_job, jobs = jobs, pk_par = pk_par, bp_invitro = bp_invitro,
                        pet = pet, keq = keq, chunk.size = 1L))
fits <- scenario_select_fits(all_fits, jobs)
t_fit <- mins(t1)
say("Calibration: %d stage-J fits (%d scenarios x %d starts) in %.1f min.", nrow(jobs), nrow(run), nrow(jobs) %/% nrow(run), t_fit)
# Ruling R2 guard (stage-J scales) and the exact stage-A2 check, at the scenario that repeats script 03's calibration. Every
# start is saved first, so a failing guard leaves its evidence in scenario_fits.rds.
guard <- scenario_consistency_check(fits[[guard_id]]$bpJ, bpJ03)
guard_a2 <- scenario_a2_check(fits[[guard_id]]$fitA2$kd_scale, bpA2_03$kd_scale)
guard_msg <- sprintf("%s [scenario %s]", c(guard$message, guard_a2$message), guard_id)
sf <- list(jobs = jobs, fits = all_fits, selected_start = vapply(fits, `[[`, "", "start_label"), keq = keq,
           guard = c(guard, id = guard_id), guard_a2 = guard_a2, primary_note = primary_note, smoke = SMOKE, n_draws = N_DRAWS)
saveRDS(sf, file.path(RES, "scenario_fits.rds"))
for (m in guard_msg) say("%s", m)
if (!guard$pass || !guard_a2$pass) stop(paste(guard_msg, collapse = " "))

# ---- 2. per scenario: stage-J exposure cache, steady-state occupancy, ED50, DOR/KOR and the central-exclusion check ----
t2 <- Sys.time()
sums <- with_cluster(min(nrow(run), N_WORKERS), function(cl)
  parallel::parLapplyLB(cl, run$id, scenario_summary_job, fits = fits, pk_par = pk_par,
                        pk_structure_of = stats::setNames(run$pk_structure, run$id), dose_grid = dose_grid, bc = bc, opts = opts,
                        ed50_time_h = ED50_TIME_H, chunk.size = 1L))
names(sums) <- run$id
for (id in run$id) for (w in sums[[id]]$warnings) say("warning [%s]: %s", id, w)
t_sum <- mins(t2)
say("Scenario summaries (exposure caches, ED50, DOR/KOR, D2) in %.1f min.", t_sum)

# ---- 3. outputs that do not need the band, written before it (the band is by far the longest step) ----
write.csv(run, file.path(RES, "scenario_grid.csv"), row.names = FALSE)
for (id in run$id) {
  d <- file.path(SDIR, id); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  bp <- fits[[id]]$bpJ
  bp$scenario <- id; bp$pk_structure <- run$pk_structure[run$id == id]; bp$pk_fit_file <- SCENARIO_PK_FILES[[bp$pk_structure]]
  saveRDS(bp, file.path(d, "binding_params_J.rds"))
  saveRDS(sums[[id]]$cache, file.path(d, "exposure_cache_J.rds"))
  write.csv(fits[[id]]$metrics, file.path(d, "pet_metrics.csv"), row.names = FALSE)
  writeLines("J", file.path(d, "binding_stage.txt"))
}
pet_fit <- do.call(rbind, lapply(run$id, function(id) scenario_pet_fit_rows(id, fits[[id]], sums[[id]]$ed50)))
write.csv(pet_fit, file.path(RES, "scenario_pet_fit.csv"), row.names = FALSE)
occ <- do.call(rbind, lapply(run$id, function(id) { o <- sums[[id]]$occupancy
  data.frame(id = id, stage = "J", o[, c("dose_mg", "mean_RO", "peak_RO", "trough_RO", "swing", "share_BN")],
             n_doses_to_steady_state = unname(sums[[id]]$n_doses), stringsAsFactors = FALSE) }))
write.csv(occ, file.path(RES, "scenario_occupancy.csv"), row.names = FALSE)
ce <- do.call(rbind, lapply(run$id, function(id) scenario_d2_rows(id, run$pk_structure[run$id == id], run$kpuu_BN[run$id == id], sums[[id]]$d2, opts)))
write.csv(ce, file.path(RES, "scenario_central_exclusion.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(run$id, function(id) cbind(id = id, sums[[id]]$dor_kor, stringsAsFactors = FALSE))),
          file.path(RES, "scenario_dor_kor.csv"), row.names = FALSE)
hl <- scenario_headline(occ, ce, run, HEADLINE_DOSE)
r5 <- sort(pet$occupancy_pct[pet_is_rabiner(pet) & pet$dose_mg == 5])
hl$anchor <- sprintf("Measured anchor (single dose, not steady state): Rabiner 2011 PET, %s percent MOR occupancy after 5 mg.", paste(r5, collapse = " and "))
write.csv(hl, file.path(RES, "scenario_headline.csv"), row.names = FALSE)
print(pet_fit[pet_fit$stage == "J", c("id", "rmse", "wsse", "kd_scale", "koff_scale", "hessian_pd", "ed50_4h_mg", "start_wsse_spread", "best_start")],
      digits = 4, row.names = FALSE)
print(merge(occ[occ$dose_mg == HEADLINE_DOSE, c("id", "mean_RO", "peak_RO", "trough_RO", "swing", "share_BN")],
            ce[ce$window == "primary", c("id", "max_RO_BN", "t_at_max_h", "consistent")], by = "id", sort = FALSE), digits = 4, row.names = FALSE)
print(hl[, c("d2_window", "n_consistent", "min_mean_RO", "min_id", "max_mean_RO", "max_id")], digits = 4, row.names = FALSE)
flush(stdout())

# ---- 4. binding-only Laplace band at 4.5 mg per scenario: draws load-balanced over the workers (each draw is ----
# ---- deterministic, so the scheduling cannot change a number); script 03's band seed for every scenario       ----
t3 <- Sys.time()
band_draws <- with_cluster(N_WORKERS, function(cl) lapply(stats::setNames(nm = run$id), function(id) {
  f <- scenario_laplace_fit(id, sf, fit03)                                     # the guard scenario draws from 03's own fit (R14a); shared with script 14
  if (!isTRUE(f$hessian_pd)) { say("  band %s: stage-J Hessian not positive definite, no draws", id); return(NULL) }
  dJ <- laplace_draws(f$log_scales, f$cov, N_DRAWS, seed = BAND_SEED)
  M <- do.call(rbind, parallel::parLapplyLB(cl, seq_len(N_DRAWS), occupancy_draw, dJ = dJ, dPK = NULL,
                                            pk = list(par = pk_par[[run$pk_structure[run$id == id]]]), bp0 = fits[[id]]$bpA,
                                            keq = keq, doses = BAND_DOSES, chunk.size = 1L))
  say("  band %s: %d draws (%.1f min since the band started)", id, N_DRAWS, mins(t3))
  M }), seed = BAND_SEED)
t_band <- mins(t3)
band <- do.call(rbind, lapply(run$id, function(id) { o <- sums[[id]]$occupancy
  scenario_band_rows(id, band_draws[[id]], o$mean_RO[match(BAND_DOSES, o$dose_mg)], BAND_DOSES, BAND_SEED, keq, N_DRAWS) }))
band$laplace_from <- unname(vapply(band$id, scenario_laplace_from, "", sf = sf))   # the same label script 14 reports
band$note <- paste("Binding-only band at 4.5 mg only (design D3; ruling R10): Laplace draws of the stage-J log Kd and log koff scales with the PK at the scenario's point estimate.",
                   "Seed: script 03's band seed (OCC_BAND_SEED; ruling R14), the same for every scenario (common random numbers). The consistency-guard scenario (the reference in a pipeline run) draws from script 03's own stage-J mode and Laplace covariance (laplace_from), so its band reproduces script 03's binding-only band at 4.5 mg exactly; the reference's 1.5 and 6 mg band is script 03's (occupancy_uncertainty_J.csv).",
                   "The binding + PK band is not computed for scenarios (design D3).")
write.csv(band, file.path(RES, "scenario_occupancy_band.csv"), row.names = FALSE)

# ---- 5. freeze ----
freeze_stage("S", c(file.path(SDIR, run$id, "binding_params_J.rds"), file.path(SDIR, run$id, "exposure_cache_J.rds"),
                    file.path(RES, "scenario_grid.csv")))
say("03b run time: %.1f min (calibration %.1f, scenario summaries %.1f, Laplace band %.1f); %d scenarios, %d stage-J fits, %d draws per scenario, %d workers%s.",
    mins(t_start), t_fit, t_sum, t_band, nrow(run), nrow(jobs), N_DRAWS, N_WORKERS, if (SMOKE) " (SMOKE RUN)" else "")

# ---- 6. D2 check of the reference scenario (design D3 fallback): LAST, every output above is written and frozen ----
rc <- scenario_reference_check(run, ce)
writeLines(c(rc$lines, guard_msg, primary_note, if (SMOKE) "SMOKE RUN (V5_03B_SMOKE=1): not a pipeline result."),
           file.path(RES, "scenario_reference_check.txt"))
say("Central-exclusion check of the reference: %s", paste(rc$lines, collapse = " "))
if (!rc$pass) stop("the reference scenario fails the central-exclusion check (D2); see output/results/scenario_reference_check.txt. ",
                   paste(rc$lines[-1], collapse = " "))
