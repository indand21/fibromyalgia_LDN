# Reporting helpers shared by scripts 10 and 11 and by the run driver's sensitivity summary (R3b).
# Pure functions of result tables: no file access, no random numbers.

# ---- R5 labels (design D14) and American spelling (design D14, ruling R3) ----
# Every hypothesis code shown in a figure, legend or table carries one of these labels. H1 is "MOR blockade with adaptation"
# (the word "intermittent" is dropped, design D14); H2 (TLR4 at its measured potency) predicts what H0 predicts, so the held-out
# evidence merges it into the null class (design D5).
HYP_LABELS <- c(H0 = "H0: null (placebo only)", H1 = "H1: MOR blockade with adaptation",
                H2 = "H2: TLR4 (predicts as H0)", H3 = "H3: OGFr")
CLASS_LABELS <- c(null = "null (H0; H2 identical)", H1 = "H1: MOR blockade with adaptation", H3 = "H3: OGFr")
TRIAL_LABELS <- c(final = "FINAL (day 84)", innova = "INNOVA (day 90)", total = "total (FINAL + INNOVA)")
# The daily PET protocols are scans after a fixed number of daily doses (28; script 14), not steady state; `daily` is a sprintf()
# template for that count, taken from the data.
PET_REGIMEN_LABELS <- c(single = "single dose", daily = "after %d daily doses")
LADDER_GROUP_LABELS <- c(exposure = "Exposure, once daily at steady state (trough to peak)", affinity = "Affinity (Kd or IC50; ticks: 10, 50, 90% occupancy)",
                         none = "No measured affinity")
# The sentence every table note carries where hypotheses appear only as codes (design D14: the H1 label in every table).
HYP_KEY_NOTE <- paste0("Hypotheses: ", paste(HYP_LABELS, collapse = "; "), ". Classes of the held-out evidence: ",
                       paste(sprintf("%s = %s", names(CLASS_LABELS), CLASS_LABELS), collapse = "; "), ".")
# All label vectors above, for the spelling test (tests/testthat/test-reporting.R).
REPORT_LABELS <- list(hypothesis = HYP_LABELS, class = CLASS_LABELS, trial = TRIAL_LABELS,
                      pet_regimen = PET_REGIMEN_LABELS, ladder_group = LADDER_GROUP_LABELS, hypothesis_key = HYP_KEY_NOTE)

# The gate's list (manuscript/check_consistency.py, BRITISH_MARKERS; ruling R3), copied verbatim, plus the British forms this
# code base has produced (the "-isation" family, "summarise", "factorise", ...). Matching is case-insensitive on substrings;
# the exceptions are American words that contain a marker ("organism" contains "organis").
BRITISH_MARKERS <- c("anaesthesi", "randomis", "modelling", "tumour", "minimis", "maximis",
                     "characterise", "characterisation", "behaviour", "haemo", "oedema", "ageing", "labelled", "organis", "colour",
                     "favour", "centre", "fibre", "defence", "licence", "catalogue")
BRITISH_MARKERS_EXTRA <- c("isation", "sensitis", "normalis", "factoris", "summaris", "analysed", "analysing", "recognis", "parameteris",
                           "standardis", "utilis", "visualis", "stabilis", "penalis", "categoris", "prioritis", "antagonis", "signalling",
                           "modelled", "labelling", "digitis", "equalis")
BRITISH_MARKER_EXCEPTIONS <- c("organism")
# The markers found in `x` (a character vector; NA ignored), each once.
british_hits <- function(x) {
  x <- tolower(as.character(x[!is.na(x)]))
  for (e in BRITISH_MARKER_EXCEPTIONS) x <- gsub(e, "", x, fixed = TRUE)
  m <- c(BRITISH_MARKERS, BRITISH_MARKERS_EXTRA)
  m[vapply(m, function(k) any(grepl(k, x, fixed = TRUE)), TRUE)]
}

# ---- the PET fit of the equal-koff refit against the adopted fit (R5 verification I1) ----
# The weighted SSE is a chi-squared statistic, so the criterion of the keq decision, 3.84 (the 95% point of chi-squared on 1 df),
# decides whether the refit fits worse, better or about as well; a difference exactly at the threshold counts as worse or
# better. One function for scripts 03 (occupancy_sensitivity_J.csv), 10 (fig7_occupancy B) and 11
# (tableS_occupancy_sensitivity.csv), so no text carries a fixed ranking claim. alt_wsse: the refit with koff_BN base = koff_NTX;
# ref_wsse: the adopted fit (the assumed 10:1 ratio). `text` continues a sentence whose subject is the refit.
WSSE_COMPARISON_TEXT <- c(
  worse = "fits the PET data worse (weighted SSE %.1f against %.1f), so the data favor the assumed ratio",
  better = "fits the PET data better (weighted SSE %.1f against %.1f), so the data favor equal base rates over the assumed ratio",
  similar = "fits the PET data about as well (weighted SSE %.1f against %.1f; difference below %.2f), so the PET data do not discriminate the assumed ratio")
wsse_comparison_phrase <- function(alt_wsse, ref_wsse, threshold = stats::qchisq(0.95, 1)) {
  ok <- function(x) length(x) == 1 && is.numeric(x) && is.finite(x)
  if (!ok(alt_wsse) || !ok(ref_wsse) || !ok(threshold) || threshold <= 0)
    stop("wsse_comparison_phrase: needs one finite weighted SSE for each fit and a positive threshold", call. = FALSE)
  d <- alt_wsse - ref_wsse
  direction <- if (d >= threshold) "worse" else if (-d >= threshold) "better" else "similar"
  text <- if (direction == "similar") sprintf(WSSE_COMPARISON_TEXT[["similar"]], alt_wsse, ref_wsse, threshold) else
    sprintf(WSSE_COMPARISON_TEXT[[direction]], alt_wsse, ref_wsse)
  list(direction = direction, text = text)
}

# ---- the goodness-of-fit wording of the stage-J PET fit (pet_test_note.txt; R5 verification M4) ----
# The weighted SSE is a chi-squared statistic on `df` degrees of freedom when the assumed sds are right, so its upper-tail P
# decides the wording: P >= alpha is consistent with the documented default sd, P < alpha says the assumed sds may be optimistic.
pet_gof_sd_phrase <- function(wsse, df, default_sd, alpha = 0.05) {
  if (length(wsse) != 1 || !is.finite(wsse) || wsse < 0 || length(df) != 1 || !is.finite(df) || df <= 0)
    stop("pet_gof_sd_phrase: needs one finite non-negative weighted SSE and positive degrees of freedom", call. = FALSE)
  p <- stats::pchisq(wsse, df, lower.tail = FALSE)
  consistent <- p >= alpha
  list(p = p, consistent = consistent, text = if (consistent)
    sprintf("consistent with the documented default sd of %g percentage points for the rows that report none (chi-squared P = %.2f)", default_sd, p) else
    sprintf("larger than expected under the documented default sd of %g percentage points (chi-squared P = %.3f), so the assumed sds may be optimistic",
            default_sd, p))
}

# The label of hypothesis codes (unknown values are returned unchanged), and a table with a hypothesis_label column right after
# its `hypothesis` column (design D14: the H1 label in every table).
hyp_label <- function(h) ifelse(h %in% names(HYP_LABELS), unname(HYP_LABELS[as.character(h)]), as.character(h))
with_hyp_label <- function(d) {
  if (!"hypothesis" %in% names(d) || "hypothesis_label" %in% names(d)) return(d)
  i <- match("hypothesis", names(d))
  out <- cbind(d[, seq_len(i), drop = FALSE], hypothesis_label = hyp_label(d$hypothesis), stringsAsFactors = FALSE)
  if (i < ncol(d)) out <- cbind(out, d[, (i + 1):ncol(d), drop = FALSE], stringsAsFactors = FALSE)
  out
}

# A scenario's display label from its scenario_grid.csv row(s), e.g. "fp_dose PK, kpuu_BN 0.1 (reference)".
scenario_label <- function(grid, id = grid$id) {
  g <- grid[match(id, grid$id), , drop = FALSE]
  if (anyNA(g$id)) stop("scenario_label: scenario(s) not in scenario_grid.csv: ", paste(id[is.na(g$id)], collapse = ", "), call. = FALSE)
  role <- ifelse(g$is_reference, " (reference)", ifelse(g$is_coreference, " (co-reference)", ""))
  sprintf("%s PK, kpuu_BN %s%s", g$pk_structure, vapply(g$kpuu_BN, format, ""), role)
}

# ---- the target-engagement ladder (Figure: fig_ladder) ----
# One row per marker on a common nM axis: unbound plasma naltrexone (NTX) and 6-beta-naltrexol (BN) over one steady-state
# dosing interval (trough to peak) under each PK structure; brain BN for every kpuu_BN > 0 of the grid under the reference PK
# structure, at the equilibrium partition kpuu_BN x unbound plasma BN (the keq lag is ignored; kpuu_BN 0 has no brain BN and
# no row); the in vitro affinities; the range of the stage-J in vivo MOR Kd over the D2-consistent scenarios (point: the
# reference); the TLR4 IC50 and an OGFr band with no measured affinity, which spans the whole axis. Affinity rows carry the
# concentrations of 10, 50 and 90% occupancy of a single ligand, C = Kd p / (1 - p): Kd / 9, Kd and 9 Kd.
#   profiles     named list by PK structure of one steady-state interval at the dose (columns Cu_NTX, Cu_BN; nM)
#   affinity     data.frame(target, analyte, kd_nM): in vitro constants
#   kd_in_vivo   data.frame(analyte, lo, hi, reference): stage-J MOR Kd (nM)
LADDER_ISO_P <- c(iso10 = 0.1, iso50 = 0.5, iso90 = 0.9)
ladder_data <- function(profiles, kpuu_grid, affinity, kd_in_vivo, tlr4_ic50_nM, reference_structure = "fp_dose", dose_mg = 4.5) {
  if (!reference_structure %in% names(profiles))
    stop("ladder_data: no exposure profile for the reference PK structure ", reference_structure, call. = FALSE)
  an <- c(NTX = "NTX", BN = "6-beta-naltrexol")
  row <- function(marker, label, group, lo, hi, point = NA_real_)
    data.frame(marker = marker, label = label, group = group, lo = lo, hi = hi, point = point, stringsAsFactors = FALSE)
  rows <- list()
  for (a in names(an)) for (st in names(profiles)) {
    v <- profiles[[st]][[paste0("Cu_", a)]]
    if (is.null(v) || !length(v)) stop("ladder_data: the ", st, " profile has no Cu_", a, " column", call. = FALSE)
    rows[[length(rows) + 1]] <- row(sprintf("plasma_%s_%s", a, st), sprintf("Unbound plasma %s, %g mg (%s PK)", an[[a]], dose_mg, st),
                                    "exposure", min(v), max(v), mean(v))
  }
  bn <- profiles[[reference_structure]]$Cu_BN
  for (k in kpuu_grid[kpuu_grid > 0])
    rows[[length(rows) + 1]] <- row(sprintf("brain_BN_kpuu_%s", format(k)), sprintf("Brain 6-beta-naltrexol, kpuu_BN %s (%s PK)", format(k), reference_structure),
                                    "exposure", k * min(bn), k * max(bn), k * mean(bn))
  for (i in seq_len(nrow(affinity))) { a <- affinity[i, ]
    rows[[length(rows) + 1]] <- row(sprintf("kd_%s_%s_in_vitro", a$target, a$analyte), sprintf("%s Kd, %s (in vitro)", a$target, an[[a$analyte]]),
                                    "affinity", a$kd_nM, a$kd_nM, a$kd_nM) }
  for (i in seq_len(nrow(kd_in_vivo))) { a <- kd_in_vivo[i, ]
    rows[[length(rows) + 1]] <- row(sprintf("kd_MOR_%s_stage_J", a$analyte), sprintf("MOR Kd, %s (stage J in vivo; D2-consistent range)", an[[a$analyte]]),
                                    "affinity", a$lo, a$hi, a$reference) }
  rows[[length(rows) + 1]] <- row("ic50_TLR4_NTX", "TLR4 IC50, (+)-naltrexone, murine BV-2", "affinity", tlr4_ic50_nM, tlr4_ic50_nM, tlr4_ic50_nM)
  d <- do.call(rbind, rows)
  span <- c(min(d$lo), max(d$hi)) * c(1 / 3, 3)
  d <- rbind(d, row("OGFr", "OGFr: no measured affinity", "none", span[1], span[2]))
  for (k in names(LADDER_ISO_P)) d[[k]] <- ifelse(d$group == "affinity", d$point * LADDER_ISO_P[[k]] / (1 - LADDER_ISO_P[[k]]), NA_real_)
  if (any(!is.finite(d$lo) | !is.finite(d$hi) | d$lo <= 0 | d$hi < d$lo)) stop("ladder_data: non-positive or inverted concentration range", call. = FALSE)
  d$order <- seq_len(nrow(d))
  rownames(d) <- NULL
  d
}

# ---- Prior SD of every sampled parameter, on the scale the sampler uses (Table 2 relabel, review M1) ----
# Closed forms of the priors log_prior() evaluates, per family of their one specification (prior_spec(), R/hypotheses.R);
# tested against log_prior() by numerical integration.
#   normal         N(mean, sd)                                                 -> sd (mu_p, log_kpbo, log_kout, log_kA, log_gamma, ...)
#   half_normal    exp(x) ~ half-normal(s), so x = log s + log|Z|              -> sqrt(pi^2 / 8) = 1.111, whatever s (log_tau, log_sigma_rel)
#   hierarchical   eta | tau ~ N(0, tau), tau = exp(<scale>) ~ half-normal(s)  -> marginal sqrt(E[tau^2]) = s = 0.5 (eta_<trial>)
#   uniform_logit  Emax ~ U(0, 1), so logit(Emax) is standard logistic         -> pi / sqrt(3) = 1.814 (logit_Emax)
PRIOR_SD_HALFNORMAL_LOG <- sqrt(pi^2 / 8)
prior_sd_on_sampler_scale <- function(variable, priors) {
  s <- prior_spec(priors)
  one <- function(v) {
    p <- s[[if (startsWith(v, "eta_")) "eta" else v]]
    if (is.null(p))
      stop("prior_sd_on_sampler_scale: no prior SD defined for parameter '", v,
           "'; add its prior to prior_spec() (Table 2 labels are computed, never typed by hand)", call. = FALSE)
    switch(p$family, normal = p$sd, half_normal = PRIOR_SD_HALFNORMAL_LOG, hierarchical = s[[p$scale]]$sd,
           uniform_logit = pi / sqrt(3),
           stop("prior_sd_on_sampler_scale: no closed-form SD for the prior family '", p$family, "'", call. = FALSE))
  }
  vapply(variable, one, 0, USE.NAMES = FALSE)
}

# Table 2 source_type by computation (controller ruling, R3b item 3): posterior SD / prior SD >= threshold means the
# two training observations did not narrow the prior, so the parameter is labeled prior-determined.
PRIOR_DETERMINED_RATIO <- 0.9
posterior_source_type <- function(post_sd, prior_sd, threshold = PRIOR_DETERMINED_RATIO) {
  r <- post_sd / prior_sd
  ifelse(!is.finite(r), "fitted (training; posterior / prior SD ratio not computable)",
         ifelse(r >= threshold, sprintf("prior-determined (posterior SD / prior SD = %.2f)", r),
                sprintf("fitted (training; posterior SD / prior SD = %.2f)", r)))
}

# ---- Pairwise held-out elpd contrasts on the PRIMARY observations ----
# diff = sum of per-observation lpd differences; se_diff = sd(per-observation differences) * sqrt(n) (the
# loo-compare observation-level SE); mcse_diff = Monte Carlo SE of the same difference from paired predictive draws
# (script 06, test_elpd_contrast_mcse.csv). With n = 2, se_diff = |d1 - d2| exactly, so it is unstable in BOTH
# directions: tiny when the two per-trial differences happen to agree, large when they disagree in sign. A ratio
# |diff / se_diff| >= 3 can only arise when the two differences share a sign and agree within a factor of 2, i.e. from
# a collapsed SE; such rows are flagged (controller ruling: the H1-vs-H3 ratio of 11.4 is not strong evidence).
SE_COLLAPSE_RATIO <- 3
elpd_contrasts <- function(tp, cm = NULL) {
  need <- c("hypothesis", "trial", "endpoint", "day", "role", "lpd")
  miss <- setdiff(need, names(tp))
  if (length(miss)) stop("elpd_contrasts: test predictions lack column(s) ", paste(miss, collapse = ", "), call. = FALSE)
  pr <- tp[tp$endpoint == "diff_nrs" & tp$role == "primary", c("hypothesis", "trial", "day", "lpd")]
  if (!nrow(pr)) stop("elpd_contrasts: no primary diff_nrs rows", call. = FALSE)
  key <- unique(pr[c("trial", "day")]); key <- key[order(tolower(key$trial), key$day), ]
  n_obs <- nrow(key)
  lp <- function(h) { x <- pr[pr$hypothesis == h, ]
    v <- x$lpd[match(paste(key$trial, key$day), paste(x$trial, x$day))]
    if (anyNA(v)) stop("elpd_contrasts: hypothesis ", h, " lacks a primary lpd for some trial", call. = FALSE)
    v }
  mc <- function(a, b) { if (is.null(cm)) return(NA_real_)
    v <- cm$mcse_diff[cm$hypothesis_a == a & cm$hypothesis_b == b]; if (length(v) == 1) v else NA_real_ }
  hh <- sort(unique(pr$hypothesis)); out <- list()
  for (i in seq_along(hh)) for (j in seq_along(hh)) if (i < j) {
    d <- lp(hh[i]) - lp(hh[j]); est <- sum(d); se <- stats::sd(d) * sqrt(n_obs); m <- mc(hh[i], hh[j])
    ratio <- est / se
    collapsed <- n_obs <= 2 && is.finite(ratio) && abs(ratio) >= SE_COLLAPSE_RATIO
    out[[length(out) + 1]] <- data.frame(hypothesis_a = hh[i], hypothesis_b = hh[j], elpd_diff_a_minus_b = est,
      se_diff_observation_level = se, n_obs = n_obs, ratio_diff_over_se = ratio,
      mcse_diff_monte_carlo = m, ratio_diff_over_mcse = est / m,
      per_trial_lpd_diff = paste(sprintf("%s d%g %+.3f", key$trial, key$day, d), collapse = "; "),
      se_collapsed_flag = collapsed,
      flag_note = if (collapsed) sprintf("RATIO INFLATED BY A COLLAPSED SE: the %d per-trial differences agree in sign and size, so se_diff = |d1 - d2| is spuriously small; not strong evidence", n_obs) else "",
      se_kind = paste("se_diff_observation_level = SE over the n held-out primary endpoints (loo-compare style);",
                      "mcse_diff_monte_carlo = Monte Carlo (posterior-predictive draw) SE of the same difference, from paired draws"),
      note = sprintf("PRIMARY endpoints only (%s). With n = %d the observation-level SE is unstable in both directions (spuriously small when the per-trial differences agree, large when they disagree); indicative only, not decisive.",
                     paste(sprintf("%s d%g", key$trial, key$day), collapse = ", "), n_obs),
      stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

# ---- Fig 3 axis categories (R4 fix round 1, review I4): ONE function labels both the observed arms and the posterior
# predictions, from the same trial, arm and day columns, so the two layers always share their x categories.
# "younger2013", "ldn_4.5mg", 84 -> "Younger 2013\nLDN 4.5 mg (day 84)"; an arm name without a dose gives "LDN".
arm_label <- function(trial, arm, day) {
  t <- trimws(gsub("\\s+", " ", gsub("(\\d{4})", " \\1", tools::toTitleCase(gsub("([a-z])(\\d)", "\\1 \\2", trial)))))
  dose <- vapply(seq_along(arm), function(i) {
    m <- regmatches(arm[i], regexpr("[0-9]+([.][0-9]+)?", arm[i]))
    if (length(m)) paste0(" ", m, " mg") else "" }, "")
  a <- ifelse(arm == "placebo", "Placebo", paste0("LDN", dose))
  paste0(t, "\n", a, " (day ", day, ")")
}

# D50 values at which the adopted dose-dependent PK's refit sits on its parameter boundary (fp0 or floss0 -> 1), read from
# pk_dose_model_comparison.csv (R4 verification: such a refit has a near-singular Hessian and must be flagged, not shown
# as an ordinary sensitivity).
d50_boundary <- function(res_dir, dose_model) {
  f <- file.path(res_dir, "pk_dose_model_comparison.csv")
  if (!file.exists(f)) stop("missing input: ", f, call. = FALSE)
  d <- utils::read.csv(f, stringsAsFactors = FALSE)
  d$fp_D50_mg[d$dose_model == dose_model & as.logical(d$at_boundary) %in% TRUE & is.finite(d$fp_D50_mg)]
}
