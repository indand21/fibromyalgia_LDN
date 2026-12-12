# R5 report tables (scripts 10, 11 and 12): pure functions of result tables, no random numbers; the one reader,
# scenario_value_inputs(), loads the files scenario_values() needs (the scripts check them up front).
# Scenario ids always come from scenario_grid.csv (read_scenario_grid()); none is written here. The REFERENCE scenario's values
# come from script 03's files and the other scenarios' from script 03b's: both describe the reference fit (they agree to about
# 2e-7, and the binding-only band at 4.5 mg is identical by ruling R14a), and scenario_values() checks that they agree.

REF_03_03B_TOL <- 1e-4          # absolute tolerance on mean occupancy at the dose between 03's and 03b's reference rows
scenario_role <- function(grid) ifelse(grid$is_reference, "reference", ifelse(grid$is_coreference, "co-reference", ""))

# One row per scenario of `grid` at `dose` (mg once daily, stage J, steady state): occupancy (mean, peak, trough, swing = peak
# minus trough), the 6-beta-naltrexol share of bound receptors, the binding-only 95% Laplace band, KOR and DOR occupancy, the
# central-exclusion check D2 on both windows, the stage-J in vivo binding constants, the PET fit and the single-dose ED50 at 4 h.
#   ref03  list(occ = steady_state_occupancy_J.csv, band = occupancy_uncertainty_J.csv, dor_kor = dor_kor_occupancy_active.csv,
#               bp = binding_params_J.rds, pet_metrics = pet_metrics.csv, ed50 = occupancy_ed50_by_stage.csv)
#   s03b   list(occ = scenario_occupancy.csv, band = scenario_occupancy_band.csv, dor_kor = scenario_dor_kor.csv,
#               ce = scenario_central_exclusion.csv, pet_fit = scenario_pet_fit.csv)
# share_BN and D2 exist only in 03b's files (03 computes neither), so they are 03b's for every scenario.
scenario_values <- function(grid, ref03, s03b, dose = 4.5, tol = REF_03_03B_TOL) {
  at <- function(d) abs(d$dose_mg - dose) < 1e-9
  one <- function(d, id, what) {
    if (nrow(d) != 1) stop(sprintf("scenario_values: expected one row for scenario %s in %s (found %d)", id, what, nrow(d)), call. = FALSE)
    d }
  val <- function(x, id, what) {
    if (length(x) != 1 || !is.finite(x)) stop(sprintf("scenario_values: expected one finite value for scenario %s: %s", id, what), call. = FALSE)
    x }
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    g <- grid[i, ]; id <- g$id
    o <- one(s03b$occ[s03b$occ$id == id & at(s03b$occ), , drop = FALSE], id, sprintf("scenario_occupancy.csv at %g mg", dose))
    cp <- one(s03b$ce[s03b$ce$id == id & s03b$ce$window == "primary", , drop = FALSE], id, "scenario_central_exclusion.csv (primary window)")
    cs <- one(s03b$ce[s03b$ce$id == id & s03b$ce$window == "sensitivity", , drop = FALSE], id, "scenario_central_exclusion.csv (sensitivity window)")
    if (isTRUE(g$is_reference)) {
      r3 <- one(ref03$occ[at(ref03$occ), , drop = FALSE], id, sprintf("steady_state_occupancy_J.csv at %g mg", dose))
      if (abs(r3$mean_RO - o$mean_RO) > tol)
        stop(sprintf(paste("scenario_values: the reference %s's mean occupancy at %g mg disagrees between script 03 (%.6f) and script 03b",
                           "(%.6f): the files come from different runs"), id, dose, r3$mean_RO, o$mean_RO), call. = FALSE)
      b <- one(ref03$band[at(ref03$band) & ref03$band$uncertainty_source == "binding_only", , drop = FALSE], id, "occupancy_uncertainty_J.csv (binding_only)")
      dk <- ref03$dor_kor[at(ref03$dor_kor), , drop = FALSE]
      v <- data.frame(mean_RO = r3$mean_RO, peak_RO = r3$peak_RO, trough_RO = r3$trough_RO,
                      band_lo95 = b$mean_RO_lo95, band_hi95 = b$mean_RO_hi95,
                      KOR = val(dk$mean_occupancy[dk$target == "KOR"], id, "KOR occupancy (dor_kor_occupancy_active.csv)"),
                      DOR = val(dk$mean_occupancy[dk$target == "DOR"], id, "DOR occupancy (dor_kor_occupancy_active.csv)"),
                      Kd_NTX_nM = ref03$bp$Kd_NTX, Kd_BN_nM = ref03$bp$Kd_BN, koff_NTX_per_h = ref03$bp$koff_NTX, koff_BN_per_h = ref03$bp$koff_BN,
                      wsse_pet = val(ref03$pet_metrics$wSSE[ref03$pet_metrics$stage == "J all"], id, "stage J all-row wSSE (pet_metrics.csv)"),
                      ed50_4h_mg = val(ref03$ed50$model_ed50_mg[ref03$ed50$stage == "J"], id, "stage-J ED50 (occupancy_ed50_by_stage.csv)"),
                      value_source = paste("script 03 (steady_state_occupancy_J.csv, occupancy_uncertainty_J.csv, dor_kor_occupancy_active.csv,",
                                           "binding_params_J.rds, pet_metrics.csv, occupancy_ed50_by_stage.csv); share_BN and D2 from script 03b"),
                      stringsAsFactors = FALSE)
    } else {
      b <- one(s03b$band[s03b$band$id == id & at(s03b$band) & s03b$band$uncertainty_source == "binding_only", , drop = FALSE], id, "scenario_occupancy_band.csv")
      dk <- s03b$dor_kor[s03b$dor_kor$id == id & at(s03b$dor_kor), , drop = FALSE]
      pf <- one(s03b$pet_fit[s03b$pet_fit$id == id & s03b$pet_fit$stage == "J", , drop = FALSE], id, "scenario_pet_fit.csv (stage J)")
      v <- data.frame(mean_RO = o$mean_RO, peak_RO = o$peak_RO, trough_RO = o$trough_RO, band_lo95 = b$mean_RO_lo95, band_hi95 = b$mean_RO_hi95,
                      KOR = val(dk$mean_occupancy[dk$target == "KOR"], id, "KOR occupancy (scenario_dor_kor.csv)"),
                      DOR = val(dk$mean_occupancy[dk$target == "DOR"], id, "DOR occupancy (scenario_dor_kor.csv)"),
                      Kd_NTX_nM = pf$Kd_NTX_nM, Kd_BN_nM = pf$Kd_BN_nM, koff_NTX_per_h = pf$koff_NTX_per_h, koff_BN_per_h = pf$koff_BN_per_h,
                      wsse_pet = pf$wsse, ed50_4h_mg = pf$ed50_4h_mg,
                      value_source = paste("script 03b (scenario_occupancy.csv, scenario_occupancy_band.csv, scenario_dor_kor.csv,",
                                           "scenario_pet_fit.csv, scenario_central_exclusion.csv)"), stringsAsFactors = FALSE)
    }
    data.frame(id = id, pk_structure = g$pk_structure, kpuu_BN = g$kpuu_BN, role = scenario_role(g), dose_mg = dose,
               v[, c("mean_RO", "peak_RO", "trough_RO")], swing_RO = v$peak_RO - v$trough_RO, share_BN = o$share_BN,
               v[, c("band_lo95", "band_hi95", "KOR", "DOR")],
               d2_max_RO_BN_primary = cp$max_RO_BN, d2_t_at_max_h_primary = cp$t_at_max_h, d2_consistent_primary = as.logical(cp$consistent),
               d2_max_RO_BN_sensitivity = cs$max_RO_BN, d2_consistent_sensitivity = as.logical(cs$consistent),
               v[, c("Kd_NTX_nM", "Kd_BN_nM", "koff_NTX_per_h", "koff_BN_per_h", "wsse_pet", "ed50_4h_mg", "value_source")],
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# The inputs of scenario_values() from output/results (`res`): script 03's reference files for the adopted `stage` and 03b's
# scenario files. Shared by scripts 10, 11 and 12, so all three apply the same reference-from-03 rule.
scenario_value_inputs <- function(res, stage) {
  rd <- function(f) { p <- file.path(res, f)
    if (!file.exists(p)) stop("scenario_value_inputs: missing input file ", p, call. = FALSE)
    if (grepl("[.]rds$", f)) readRDS(p) else utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE) }
  list(ref03 = list(occ = rd(sprintf("steady_state_occupancy_%s.csv", stage)), band = rd(sprintf("occupancy_uncertainty_%s.csv", stage)),
                    dor_kor = rd("dor_kor_occupancy_active.csv"), bp = rd(sprintf("binding_params_%s.rds", stage)), pet_metrics = rd("pet_metrics.csv"),
                    ed50 = rd("occupancy_ed50_by_stage.csv")),
       s03b = list(occ = rd("scenario_occupancy.csv"), band = rd("scenario_occupancy_band.csv"), dor_kor = rd("scenario_dor_kor.csv"),
                   ce = rd("scenario_central_exclusion.csv"), pet_fit = rd("scenario_pet_fit.csv")))
}
SCENARIO_VALUE_FILES <- function(stage) c(sprintf(c("steady_state_occupancy_%s.csv", "occupancy_uncertainty_%s.csv", "binding_params_%s.rds"), stage),
  "dor_kor_occupancy_active.csv", "pet_metrics.csv", "occupancy_ed50_by_stage.csv", "scenario_occupancy.csv", "scenario_occupancy_band.csv",
  "scenario_dor_kor.csv", "scenario_central_exclusion.csv", "scenario_pet_fit.csv")

# table_scenarios.csv: scenario_values() with each scenario's held-out elpd and likelihood ratios (scenario_summary.csv) and a note
# whose numbers come from the D2 rows (`ce`, scenario_central_exclusion.csv) and whose last sentence defines the hypotheses.
scenario_table <- function(sv, ssum, grid, ce) {
  cols <- c(paste0("elpd_", c("H0", "H1", "H2", "H3")), "lr_H0_H1", "lr_H0_H3", "lr_H1_H3", "elpd_ext_H0", "elpd_ext_H1", "elpd_ext_H3")
  if (length(setdiff(c("id", cols), names(ssum)))) stop("scenario_table: scenario_summary.csv lacks ", paste(setdiff(c("id", cols), names(ssum)), collapse = ", "), call. = FALSE)
  k <- match(sv$id, ssum$id)
  if (anyNA(k)) stop("scenario_table: scenario_summary.csv lacks scenario(s) ", paste(sv$id[is.na(k)], collapse = ", "), call. = FALSE)
  cw <- function(w) { r <- ce[ce$window == w, , drop = FALSE]
    if (!nrow(r)) stop("scenario_table: scenario_central_exclusion.csv has no ", w, " window", call. = FALSE); r[1, ] }
  ts <- cbind(scenario = scenario_label(grid, sv$id), sv, ssum[k, cols], stringsAsFactors = FALSE)
  ts$note <- sprintf(paste("Stage J at %g mg once daily, steady state (fractions). swing_RO = peak_RO - trough_RO; band = binding-only 95%% Laplace band",
    "(the PK at its point estimate); KOR and DOR = equilibrium occupancy; d2_* = the human central-exclusion check D2 (maximum",
    "6-beta-naltrexol-alone MOR occupancy after %g mg IV over %g h; consistent below %g) on the primary (%g-%g h) and sensitivity (%g-%g h)",
    "windows; Kd and koff = stage-J in vivo constants; wsse_pet = weighted SSE of the stage-J fit to all PET rows; elpd and LR = primary",
    "held-out score of the scenario's pass (scenario_summary.csv; LR = exp(elpd_a - elpd_b)); elpd_ext = the extended held-out set (design",
    "D8). value_source names the files of each row. %s"), sv$dose_mg[1], cw("primary")$dose_mg, cw("primary")$infusion_h, cw("primary")$threshold,
    cw("primary")$window_start_h, cw("primary")$window_end_h, cw("sensitivity")$window_start_h, cw("sensitivity")$window_end_h, HYP_KEY_NOTE)
  rownames(ts) <- NULL
  ts
}

# Mean steady-state occupancy over the dose grid per scenario (long: id, dose_mg, mean_RO, peak_RO, trough_RO), the reference
# from script 03's steady_state_occupancy_J.csv and the others from 03b's scenario_occupancy.csv.
scenario_occupancy_curves <- function(grid, occ03, occ03b) {
  cols <- c("dose_mg", "mean_RO", "peak_RO", "trough_RO")
  do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    id <- grid$id[i]
    d <- if (isTRUE(grid$is_reference[i])) occ03[, cols] else occ03b[occ03b$id == id, cols]
    if (!nrow(d)) stop("scenario_occupancy_curves: no occupancy rows for scenario ", id, call. = FALSE)
    data.frame(id = id, pk_structure = grid$pk_structure[i], kpuu_BN = grid$kpuu_BN[i], d, stringsAsFactors = FALSE)
  }))
}

# ---- table_key_quantities.csv: at most 10 numbers the manuscript leads with, each traced to ONE file and its columns ----
# `inp`: named list of data frames keyed by file name ("scenario_headline.csv", the reference band file `ref_band_file`,
# "scenario_occupancy_band.csv", "table_scenarios.csv" (scenario_values() plus labels), "heldout_likelihood_ratios.csv",
# "model_recovery_confusion.csv", "scenario_central_exclusion.csv"). value_column / lo_column / hi_column name the column each
# number is read from; `selection` says which rows.
KEY_QUANTITY_COLS <- c("quantity", "value", "lo", "hi", "unit", "interval", "scenario", "source_file", "value_column", "lo_column",
                       "hi_column", "selection", "note")
key_quantities <- function(inp, grid, ref_band_file = "occupancy_uncertainty_J.csv", dose = 4.5) {
  need <- c("scenario_headline.csv", ref_band_file, "scenario_occupancy_band.csv", "table_scenarios.csv", "heldout_likelihood_ratios.csv",
            "model_recovery_confusion.csv", "scenario_central_exclusion.csv")
  if (length(setdiff(need, names(inp)))) stop("key_quantities: missing input table(s) ", paste(setdiff(need, names(inp)), collapse = ", "), call. = FALSE)
  ref <- grid$id[grid$is_reference]; coref <- grid$id[grid$is_coreference]
  if (length(ref) != 1 || length(coref) != 1) stop("key_quantities: scenario_grid.csv needs one reference and one co-reference", call. = FALSE)
  at <- function(d) abs(d$dose_mg - dose) < 1e-9
  one <- function(d, what) { if (nrow(d) != 1) stop("key_quantities: expected one row of ", what, " (found ", nrow(d), ")", call. = FALSE); d }
  kq <- function(quantity, value, lo, hi, unit, interval, scenario, file, vcol, lcol, hcol, selection, note)
    data.frame(quantity = quantity, value = value, lo = lo, hi = hi, unit = unit, interval = interval, scenario = scenario, source_file = file,
               value_column = vcol, lo_column = lcol, hi_column = hcol, selection = selection, note = note, stringsAsFactors = FALSE)
  hp <- one(inp[["scenario_headline.csv"]][inp[["scenario_headline.csv"]]$d2_window == "primary", , drop = FALSE], "scenario_headline.csv (primary window)")
  rb <- inp[[ref_band_file]]; rb <- one(rb[at(rb) & rb$uncertainty_source == "binding_only", , drop = FALSE], paste(ref_band_file, "(binding_only)"))
  cb <- inp[["scenario_occupancy_band.csv"]]
  cb <- one(cb[cb$id == coref & at(cb) & cb$uncertainty_source == "binding_only", , drop = FALSE], "scenario_occupancy_band.csv (co-reference)")
  ts <- inp[["table_scenarios.csv"]]; ok <- ts[ts$d2_consistent_primary %in% TRUE, , drop = FALSE]
  if (!nrow(ok)) stop("key_quantities: no D2-consistent scenario in table_scenarios.csv", call. = FALSE)
  tr <- one(ts[ts$id == ref, , drop = FALSE], "table_scenarios.csv (reference)")
  rng <- function(col, quantity, unit, what)
    kq(quantity, tr[[col]], min(ok[[col]]), max(ok[[col]]), unit, "value: reference; lo-hi: range over the D2-consistent scenarios (primary window)",
       ref, "table_scenarios.csv", col, col, col, "id == reference; d2_consistent_primary == TRUE for the range",
       sprintf("%s at %g mg once daily, stage J; %d of %d scenarios D2-consistent, both PK structures. Reference value from script 03's files, the others from script 03b's.",
               what, dose, nrow(ok), nrow(ts)))
  lr <- inp[["heldout_likelihood_ratios.csv"]]
  lr_row <- function(contrast) {
    r <- one(lr[lr$scenario == ref & lr$contrast == contrast, , drop = FALSE], paste("heldout_likelihood_ratios.csv", contrast))
    c2 <- one(lr[lr$scenario == coref & lr$contrast == contrast, , drop = FALSE], paste("heldout_likelihood_ratios.csv co-reference", contrast))
    kq(sprintf("lr_%s_reference", sub(":", "_", contrast)), r$lr_total, NA_real_, NA_real_, "ratio", "point (no interval)", ref,
       "heldout_likelihood_ratios.csv", "lr_total", NA_character_, NA_character_, sprintf("scenario == reference; contrast == %s", contrast),
       sprintf("Predictive likelihood ratio %s (above 1 favors %s) on the primary held-out endpoints: FINAL %.2f, INNOVA %.2f; co-reference total %.2f. %s",
               contrast, sub(":.*$", "", contrast), r$lr_final, r$lr_innova, c2$lr_total, HYP_KEY_NOTE))
  }
  mr <- inp[["model_recovery_confusion.csv"]]; mr <- mr[mr$scenario == ref & mr$truth == "H1" & mr$best == "H1", , drop = FALSE]
  pooled <- one(mr[mr$assignment == "pooled", , drop = FALSE], "model_recovery_confusion.csv (pooled, truth H1)")
  per <- mr$prob[mr$assignment != "pooled"]
  if (length(per) != 2) stop("key_quantities: model_recovery_confusion.csv needs the two chain assignments for truth H1", call. = FALSE)
  ce <- inp[["scenario_central_exclusion.csv"]]; cp <- ce[ce$window == "primary", , drop = FALSE]
  cr <- one(cp[cp$id == ref, , drop = FALSE], "scenario_central_exclusion.csv (reference, primary window)")
  thr <- if ("threshold" %in% names(cp)) sprintf(" (consistent below %g)", cp$threshold[1]) else ""
  out <- rbind(
    kq("mean_occupancy_4.5mg_headline_range", NA_real_, hp$min_mean_RO, hp$max_mean_RO, "fraction",
       "range over the D2-consistent scenarios (primary window), both PK structures", "D2-consistent scenarios", "scenario_headline.csv",
       NA_character_, "min_mean_RO", "max_mean_RO", "d2_window == primary",
       "The headline (design D3): mean steady-state MOR occupancy at 4.5 mg once daily, stage J. Anchor: the measured single-dose PET (Rabiner 2011), not steady state."),
    kq("mean_occupancy_4.5mg_reference", rb$mean_RO_point, rb$mean_RO_lo95, rb$mean_RO_hi95, "fraction", "binding-only 95% Laplace band", ref,
       ref_band_file, "mean_RO_point", "mean_RO_lo95", "mean_RO_hi95", sprintf("uncertainty_source == binding_only; dose_mg == %g", dose),
       "Reference scenario, script 03 (stage J); the band holds the PK at its point estimate."),
    kq("mean_occupancy_4.5mg_coreference", cb$mean_RO_point, cb$mean_RO_lo95, cb$mean_RO_hi95, "fraction", "binding-only 95% Laplace band", coref,
       "scenario_occupancy_band.csv", "mean_RO_point", "mean_RO_lo95", "mean_RO_hi95", sprintf("id == co-reference; uncertainty_source == binding_only; dose_mg == %g", dose),
       "Co-reference scenario (linear PK at the reference kpuu_BN), script 03b."),
    rng("swing_RO", "swing_4.5mg", "fraction", "Steady-state peak minus trough MOR occupancy (sustained blockade)"),
    rng("KOR", "kor_occupancy_4.5mg", "fraction", "KOR equilibrium occupancy"),
    rng("DOR", "dor_occupancy_4.5mg", "fraction", "DOR equilibrium occupancy"),
    lr_row("H0:H1"), lr_row("H0:H3"),
    kq("model_recovery_p_correct_H1_reference", pooled$prob, min(per), max(per), "probability", "pooled; lo-hi: the two chain assignments", ref,
       "model_recovery_confusion.csv", "prob", "prob", "prob", "scenario == reference; truth == H1; best == H1; assignment pooled (value) and the two assignments (range)",
       paste("Post hoc design analysis: probability that H1 scores best on synthetic FINAL and INNOVA results generated under H1 (ruling R22a: pooled over the two chain assignments).",
             HYP_KEY_NOTE)),
    kq("central_exclusion_max_BN_occupancy", cr$max_RO_BN, min(cp$max_RO_BN), max(cp$max_RO_BN), "fraction",
       "value: reference; lo-hi: range over all scenarios", ref, "scenario_central_exclusion.csv", "max_RO_BN", "max_RO_BN", "max_RO_BN",
       "window == primary; id == reference for the value",
       sprintf("Design D2: maximum predicted 6-beta-naltrexol-alone MOR occupancy in the simulated Yancey-Wrona 2011 study, primary window%s; %d of %d scenarios consistent.",
               thr, sum(cp$consistent %in% TRUE), nrow(cp))))
  out[, KEY_QUANTITY_COLS]
}

# ---- table_lr_provenance.csv: every analysis variant with its likelihood ratios (design D5, D6) ----
# prov: provenance_table.csv (script 13); lr: heldout_likelihood_ratios.csv; w: heldout_weights.csv; crossover: the
# training-crossover pass's test_elpd.csv (design D10) or NULL; grid: scenario_grid.csv. The two reference scenarios get their
# per-trial LRs and pseudo-BMA weights; the training-crossover pass is one more variant, added at review.
lr_provenance_table <- function(prov, lr, w, grid, crossover = NULL, crossover_source = NA_character_) {
  need <- c("scenario", "analysis", "pk_structure", "binding_stage", "kpuu_BN", "label", "reason", "elpd_H0", "elpd_H1", "elpd_H3",
            "lr_H0_H1", "lr_H0_H3", "source_file")
  if (length(setdiff(need, names(prov)))) stop("lr_provenance_table: provenance_table.csv lacks ", paste(setdiff(need, names(prov)), collapse = ", "), call. = FALSE)
  out <- prov[, need]
  if (!is.null(crossover)) {
    e <- stats::setNames(crossover$elpd_primary[match(c("H0", "H1", "H3"), crossover$hypothesis)], c("H0", "H1", "H3"))
    if (anyNA(e)) stop("lr_provenance_table: the training-crossover test_elpd.csv lacks a primary elpd for H0, H1 or H3", call. = FALSE)
    ref <- grid[grid$is_reference, ]
    out <- rbind(out, data.frame(scenario = NA_character_, analysis = sprintf("Training crossover: Younger 2013 fitted as a crossover (reference scenario %s)", ref$id),
      pk_structure = ref$pk_structure, binding_stage = "J", kpuu_BN = ref$kpuu_BN, label = "added at review (2026-11)",
      reason = "design D10: the training likelihood simulates both Younger 2013 sequences (sensitivity; the primary fit treats the conditions as parallel arms)",
      elpd_H0 = e[["H0"]], elpd_H1 = e[["H1"]], elpd_H3 = e[["H3"]], lr_H0_H1 = exp(e[["H0"]] - e[["H1"]]), lr_H0_H3 = exp(e[["H0"]] - e[["H3"]]),
      source_file = crossover_source, stringsAsFactors = FALSE))
  }
  out$lr_H1_H3 <- exp(out$elpd_H1 - out$elpd_H3)
  get_lr <- function(id, contrast, col) { v <- lr[[col]][lr$scenario %in% id & lr$contrast == contrast]; if (length(v) == 1) v else NA_real_ }
  get_w <- function(id, cls) { v <- w$weight[w$scenario %in% id & w$class == cls]; if (length(v) == 1) v else NA_real_ }
  for (ct in c("H0:H1", "H0:H3")) for (tr in c("final", "innova"))
    out[[sprintf("lr_%s_%s", sub(":", "_", ct), tr)]] <- vapply(out$scenario, get_lr, 0, contrast = ct, col = paste0("lr_", tr))
  for (cls in c("null", "H1", "H3")) out[[paste0("weight_", cls)]] <- vapply(out$scenario, get_w, 0, cls = cls)
  for (id in grid$id[grid$is_reference | grid$is_coreference]) {
    k <- which(out$scenario %in% id)
    if (length(k) != 1 || anyNA(unlist(out[k, c("lr_H0_H1_final", "weight_null")])))
      stop("lr_provenance_table: no single provenance row with LRs and weights for reference scenario ", id, call. = FALSE)
  }
  out$note <- paste("LR = exp(elpd_a - elpd_b) on the primary held-out endpoints (FINAL day 84 + INNOVA day 90); above 1 favors the first",
                    "hypothesis. Per-trial LRs and pseudo-BMA weights (classes null = H0 with H2 merged, H1, H3; equally weighted) are",
                    "computed for the reference and co-reference scenarios only (script 13). label: pre-specified, post hoc (with its",
                    "reason) or added at review (2026-11). Rows named 'This run' are this run's binding-stage A and A2 sensitivity passes at",
                    "the reference kpuu_BN; the R4 stage A and A2 rows are archived values at kpuu_BN 1.", HYP_KEY_NOTE)
  out
}

# ---- table_extended.csv: the extended held-out tests (design D8; supplementary) ----
# pred: test_extended_predictions.csv and elpd: test_extended_elpd.csv of the reference (primary pass); summary:
# scenario_summary.csv (elpd of the extended set per scenario). Long format with a `block` column.
extended_table <- function(pred, elpd, summary, grid) {
  pc <- c("hypothesis", "trial", "estimand", "role", "rho", "obs", "se", "pred_median", "pred_lo90", "pred_hi90", "true_lo90", "true_hi90",
          "inside90", "lpd", "lpd_mcse")
  if (length(setdiff(pc, names(pred)))) stop("extended_table: test_extended_predictions.csv lacks ", paste(setdiff(pc, names(pred)), collapse = ", "), call. = FALSE)
  ec <- c("set", "hypothesis", "elpd", "mcse", "components", "lr_hypothesis_over_H0")
  if (length(setdiff(ec, names(elpd)))) stop("extended_table: test_extended_elpd.csv lacks ", paste(setdiff(ec, names(elpd)), collapse = ", "), call. = FALSE)
  ref <- grid$id[grid$is_reference]
  blank <- function(n) rep(NA_real_, n)
  b1 <- data.frame(block = "per-trial prediction (reference scenario)", scenario = ref, set = NA_character_, pred[, pc],
                   elpd = blank(nrow(pred)), mcse = blank(nrow(pred)), lr_hypothesis_over_H0 = blank(nrow(pred)), components = NA_character_,
                   stringsAsFactors = FALSE)
  b2 <- data.frame(block = "set score (reference scenario)", scenario = ref, set = elpd$set, hypothesis = elpd$hypothesis, trial = NA_character_,
                   estimand = NA_character_, role = NA_character_, rho = NA_real_, obs = NA_real_, se = NA_real_, pred_median = NA_real_,
                   pred_lo90 = NA_real_, pred_hi90 = NA_real_, true_lo90 = NA_real_, true_hi90 = NA_real_, inside90 = NA, lpd = NA_real_,
                   lpd_mcse = NA_real_, elpd = elpd$elpd, mcse = elpd$mcse, lr_hypothesis_over_H0 = elpd$lr_hypothesis_over_H0,
                   components = elpd$components, stringsAsFactors = FALSE)
  sx <- c("elpd_ext_H0", "elpd_ext_H1", "elpd_ext_H3")
  if (length(setdiff(c("id", sx), names(summary)))) stop("extended_table: scenario_summary.csv lacks ", paste(setdiff(c("id", sx), names(summary)), collapse = ", "), call. = FALSE)
  s <- summary[match(grid$id, summary$id), , drop = FALSE]
  if (anyNA(s$id)) stop("extended_table: scenario_summary.csv lacks scenario(s) ", paste(grid$id[is.na(s$id)], collapse = ", "), call. = FALSE)
  b3 <- do.call(rbind, lapply(c("H0", "H1", "H3"), function(h) data.frame(block = "extended-set score by scenario", scenario = s$id, set = "extended",
    hypothesis = h, trial = NA_character_, estimand = NA_character_, role = NA_character_, rho = NA_real_, obs = NA_real_, se = NA_real_,
    pred_median = NA_real_, pred_lo90 = NA_real_, pred_hi90 = NA_real_, true_lo90 = NA_real_, true_hi90 = NA_real_, inside90 = NA,
    lpd = NA_real_, lpd_mcse = NA_real_, elpd = s[[paste0("elpd_ext_", h)]], mcse = NA_real_,
    lr_hypothesis_over_H0 = exp(s[[paste0("elpd_ext_", h)]] - s$elpd_ext_H0), components = "scenario_summary.csv", stringsAsFactors = FALSE)))
  out <- rbind(b1, b2, b3)
  out$note <- paste("SUPPLEMENTARY (design D8); the primary held-out test is unchanged. Sets: primary (FINAL + INNOVA), extended (plus de Paula",
                    "2023 and Bested 2023), extended_plus_sensitivity (plus Abou-Raya 2013, abstract only) and the de Paula rho sensitivities",
                    "(extended_depaula_rho_*; role extended_rho_sensitivity). pred_lo90/pred_hi90: posterior predictive interval for the OBSERVED",
                    "value (inside90 is judged against it); true_lo90/true_hi90: interval of the TRUE value (ruling R20).",
                    "lr_hypothesis_over_H0 = exp(elpd - elpd of H0) in the same set; below 1 favors H0.")
  rownames(out) <- NULL
  out
}
