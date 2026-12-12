# Script 14 (R5 design D13): PET/PK study design, washout and onset. A REPORT step, run in the root after every pass (REPORT_STEPS
# in R/pipeline.R). It works on every scenario of scenario_grid.csv (PK structure x kpuu_BN; script 03b), with each scenario's
# stage-J binding parameters (scenarios/<id>/binding_params_J.rds), its frozen exposure cache (exposure_cache_J.rds) and its PK
# fit (pk_fit.rds for fp_dose, pk_fit_linear.rds for linear). A missing input stops the script and names the file; no scenario
# falls back to another's files.
#   Protocols      pet_protocols(): single 1.5 and 4.5 mg scanned at 2, 4 and 24 h; 28 daily doses scanned 2 h (peak) and 24 h
#                  (trough) after the last. 28 doses are not always steady state (slow dissociation), so ss_pred_pct gives the
#                  certified steady-state prediction at the same scan time. pet_design.csv: absolute MOR occupancy (percent)
#                  for every scenario x protocol, the point prediction from the scenario's stage-J parameters and the 2.5% and
#                  97.5% quantiles of OCC_BAND_N_DRAWS Laplace draws of the stage-J log Kd and log koff scales (the band's
#                  draws: laplace_draws() with OCC_BAND_SEED, ruling R14; the consistency-guard scenario, the reference in a
#                  pipeline run, draws from script 03's own stage-J fit, ruling R14a, through the same helper as 03b's band:
#                  scenario_laplace_fit(), with the label scenario_laplace_from()). A scenario whose stage-J Hessian is not
#                  positive definite gets NA rows with a note. The PK is solved once per PK structure and protocol group and
#                  shared by all draws (pet_pk_sims()).
#   Classification pet_design_classification.csv: for each kpuu_BN with both PK structures in the grid and each protocol, the
#                  probability that a PET cohort mean of n subjects (n = 4, 6, 8, 10, 12; per-subject SD pet_sd_pp, so the cohort
#                  mean SD is pet_sd_pp / sqrt(n)) is classified as the right PK structure, fp_dose against linear, by the
#                  nearer predictive mean, with the binding-Laplace prediction uncertainty.
#   Washout        occupancy_washout.csv: once daily at 1.5 and 4.5 mg to the certified dose count, then stop; hours after the
#                  last dose until occupancy falls to 0.5, 0.2 and 0.1 and stays below (NA: not within 30 days).
#   Onset          occupancy_onset.csv: days from the first dose until the interval-mean occupancy reaches 90 percent of its
#                  steady-state value. Washout and onset share one regimen solve per scenario and dose.
#   Swing          the steady-state peak-to-trough difference (the "sustained, not intermittent, blockade" statement) is
#                  already reported by 03b (scenario_occupancy.csv, column swing) and is not repeated here.
options(v5.root = normalizePath(".", winslash = "/")); source("R/utils.R"); source_all()
t_start <- Sys.time()
mins <- function(t0) as.numeric(difftime(Sys.time(), t0, units = "mins"))
say <- function(...) { cat(sprintf(...), "\n", sep = ""); flush(stdout()) }
RES <- "output/results"
N_DRAWS <- OCC_BAND_N_DRAWS; BAND_SEED <- OCC_BAND_SEED     # the band's draw count and seed (ruling R14)
N_WORKERS <- default_n_workers()

opts <- read_model_options()
SD_PET <- opts$pet_sd_pp
if (length(SD_PET) != 1 || !is.finite(SD_PET) || SD_PET <= 0) stop("script 14: data/params/model_options.csv needs one positive pet_sd_pp", call. = FALSE)
grid <- read_scenario_grid(".", "script 14")
inp <- design_scenario_inputs(".", grid); scen <- inp$scenarios
prot <- pet_protocols()
notes <- design_notes(N_DRAWS, SD_PET, DESIGN_CLASS_N_SIM, DESIGN_WASHOUT_HORIZON_H, DESIGN_ONSET_FRAC, DESIGN_N_GRID)
say("Script 14: %d scenarios, %d protocols, %d Laplace draws per scenario, %d workers.", nrow(grid), nrow(prot), N_DRAWS, N_WORKERS)

# ---- PK solved once per PK structure and protocol group; point predictions (stage-J parameters) ----
t1 <- Sys.time()
structures <- unique(grid$pk_structure)
pk_sims <- lapply(stats::setNames(nm = structures), function(st) pet_pk_sims(prot, scen[[grid$id[match(st, grid$pk_structure)]]]$pkp))
point <- lapply(scen, function(s) predict_protocols(s$bp, s$pkp, prot, pk_sims[[s$pk_structure]]))
say("PK solves and point predictions: %.1f min.", mins(t1))

# ---- washout and onset, one task per scenario and dose; the dose count is the cache's certified count ----
t2 <- Sys.time()
wtasks <- expand.grid(id = grid$id, dose_mg = PET_DESIGN_DOSES, stringsAsFactors = FALSE)
wtasks$n_doses <- mapply(function(id, d) design_cache_n_doses(scen[[id]]$cache, d), wtasks$id, wtasks$dose_mg)
wo <- with_cluster(min(nrow(wtasks), N_WORKERS), function(cl)
  parallel::parLapplyLB(cl, seq_len(nrow(wtasks)), function(i, wtasks, scen, th, fr)
    design_summary_task(scen[[wtasks$id[i]]], wtasks$dose_mg[i], th, fr, wtasks$n_doses[i]),
    wtasks = wtasks, scen = scen, th = DESIGN_WASHOUT_THRESHOLDS, fr = DESIGN_ONSET_FRAC, chunk.size = 1L))
say("Washout and onset: %.1f min.", mins(t2))

# ---- Laplace draws of every protocol prediction, per scenario ----
t3 <- Sys.time()
dJ <- lapply(scen, function(s) if (isTRUE(s$laplace$hessian_pd)) laplace_draws(s$laplace$log_scales, s$laplace$cov, N_DRAWS, seed = BAND_SEED) else NULL)
has_draws <- !vapply(dJ, is.null, NA)
for (id in names(dJ)[!has_draws]) say("  %s: stage-J Hessian not positive definite, no Laplace draws", id)
dtasks <- design_draw_tasks(names(dJ)[has_draws], N_DRAWS)
pieces <- if (!nrow(dtasks)) list() else with_cluster(N_WORKERS, function(cl)
  parallel::parLapplyLB(cl, seq_len(nrow(dtasks)), function(i, dtasks, dJ, scen, prot, keq, pk_sims)
    design_draw_task(dJ[[dtasks$id[i]]][dtasks$from[i]:dtasks$to[i], , drop = FALSE], scen[[dtasks$id[i]]]$bp0, scen[[dtasks$id[i]]]$pkp,
                     prot, keq, pk_sims[[scen[[dtasks$id[i]]]$pk_structure]]),
    dtasks = dtasks, dJ = dJ, scen = scen, prot = prot, keq = inp$keq, pk_sims = pk_sims, chunk.size = 1L))
draws <- lapply(stats::setNames(nm = names(scen)), function(id) {
  if (is.null(dJ[[id]])) return(NULL)
  m <- do.call(rbind, pieces[dtasks$id == id]); colnames(m) <- prot$protocol; m })
say("Laplace draws of the protocol predictions: %.1f min.", mins(t3))

# ---- pet_design.csv ----
design <- do.call(rbind, lapply(names(scen), function(id)
  design_protocol_table(scen[[id]], prot, point[[id]], design_ss_pred(scen[[id]]$cache, prot), draws[[id]], N_DRAWS, BAND_SEED, notes$design)))
write.csv(design, file.path(RES, "pet_design.csv"), row.names = FALSE)

# ---- pet_design_classification.csv: fp_dose against linear at each kpuu_BN that has both ----
t4 <- Sys.time()
cls <- design_classification_table(grid, prot, draws, SD_PET, DESIGN_N_GRID, DESIGN_CLASS_N_SIM, DESIGN_CLASS_SEED, notes$classification)
write.csv(cls, file.path(RES, "pet_design_classification.csv"), row.names = FALSE)
say("Classification: %.1f min.", mins(t4))

# ---- occupancy_washout.csv and occupancy_onset.csv ----
meta <- function(id) data.frame(id = id, pk_structure = scen[[id]]$pk_structure, kpuu_BN = scen[[id]]$kpuu_BN, stringsAsFactors = FALSE)
wash <- do.call(rbind, lapply(wo, function(z) data.frame(meta(z$id), dose_mg = z$dose_mg, z$washout, n_doses_certified_upper_bound = z$n_doses,
                                                         note = notes$washout, stringsAsFactors = FALSE)))
onset <- do.call(rbind, lapply(wo, function(z) data.frame(meta(z$id), dose_mg = z$dose_mg, frac = DESIGN_ONSET_FRAC, onset_days = z$onset,
                                                          n_doses_certified_upper_bound = z$n_doses, note = notes$onset, stringsAsFactors = FALSE)))
wash <- wash[order(match(wash$id, grid$id), wash$dose_mg, -wash$threshold), ]; onset <- onset[order(match(onset$id, grid$id), onset$dose_mg), ]
write.csv(wash, file.path(RES, "occupancy_washout.csv"), row.names = FALSE)
write.csv(onset, file.path(RES, "occupancy_onset.csv"), row.names = FALSE)

# ---- console summary ----
tr <- design[design$protocol %in% c("daily28_1.5mg_24h", "daily28_4.5mg_24h"), c("id", "protocol", "pred_pct", "ss_pred_pct", "true_lo95", "true_hi95")]
print(tr, digits = 4, row.names = FALSE)
print(onset[, c("id", "dose_mg", "onset_days")], row.names = FALSE)
say("Script 14 run time: %.1f min; %d scenarios, %d Laplace draws per scenario, %d workers.", mins(t_start), nrow(grid), N_DRAWS, N_WORKERS)
