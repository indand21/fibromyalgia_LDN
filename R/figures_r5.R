# R5 figures (script 10): one builder per figure. Each takes result tables (already read and checked by script 10) and returns
# list(plot, notes, w, h): the ggplot/patchwork object, its caption notes with the numbers computed from the same data
# (data.frame(panel, note)) and its size in mm. ggplot2 and patchwork must be attached (script 10 does it). No file access.

HYP_COLORS <- c(H0 = "#999999", H1 = "#0072B2", H2 = "#E69F00", H3 = "#009E73")        # Okabe-Ito; observed data always black
CLASS_COLORS <- c(null = "#999999", H1 = "#0072B2", H3 = "#009E73")
PK_COLORS <- c(fp_dose = "#D55E00", linear = "#56B4E9")
# PET protocols of fig_pet_design B, in protocol order (single doses by scan time, then daily doses): Okabe-Ito colors other
# than the PK colors and their near neighbor orange first, each with its own linetype.
PET_PROTOCOL_COLORS <- c("#0072B2", "#009E73", "#CC79A7", "#000000", "#999999", "#E69F00", "#F0E442")
PET_PROTOCOL_LINETYPES <- c("solid", "22", "dotted", "dotdash", "longdash", "twodash", "4C88C488")
# Caption notes by panel; the panel name `whole` (a note on the whole figure) is written as an empty panel.
fig_notes <- function(...) { x <- list(...); data.frame(panel = ifelse(names(x) == "whole", "", names(x)), note = unlist(x, use.names = FALSE), stringsAsFactors = FALSE) }
pct <- function(x, d = 1) sprintf(paste0("%.", d, "f"), 100 * x)
fmt_lr <- function(x) ifelse(x >= 10 | x < 0.1, sprintf("%.3g", x), sprintf("%.2f", x))
log_breaks_nM <- 10^(-3:6)
log_labels_nM <- function(x) parse(text = sprintf("10^%d", round(log10(x))))   # 10^-3 ... 10^6: no long numbers to collide
contrast_label <- function(ct) { p <- strsplit(ct, ":", fixed = TRUE)
  vapply(p, function(z) paste(ifelse(z == "H0", "null", z), collapse = " : "), "") }
# plot.margin of a right-hand panel whose x-axis title is wider than the panel: the default 5.5 pt on three sides and `r_pt`
# on the right, so the title clears the image edge (R5 verification M8; fig7_occupancy B, fig_discriminability B).
wide_right_margin <- function(r_pt = 22) ggplot2::margin(5.5, r_pt, 5.5, 5.5)

# ---- fig_ladder: the target-engagement ladder (ladder_data(), R/reporting.R) ----
fig_ladder <- function(ld, kpuu_grid, dose_mg = 4.5) {
  # a discrete y axis per facet (free scales), so each panel shows only its own rows
  ld$y <- factor(ld$label, levels = rev(ld$label))
  ld$grp <- factor(unname(LADDER_GROUP_LABELS[ld$group]), levels = unname(LADDER_GROUP_LABELS))
  ex <- ld[ld$group == "exposure", ]; af <- ld[ld$group == "affinity", ]; no <- ld[ld$group == "none", ]
  rng <- af[af$hi > af$lo, ]
  iso <- do.call(rbind, lapply(names(LADDER_ISO_P), function(k) data.frame(y = af$y, grp = af$grp, x = af[[k]], p = LADDER_ISO_P[[k]])))
  top <- iso[iso$y == af$y[1], ]
  xl <- range(c(ld$lo, ld$hi, iso$x))
  p <- ggplot() +
    geom_tile(data = no, aes(x = sqrt(lo * hi), y = y, width = log10(hi / lo)), height = 0.7, fill = "grey88") +
    geom_text(data = no, aes(x = sqrt(lo * hi), y = y, label = "no measured affinity: no occupancy can be computed"), size = 2.3, colour = "grey30") +
    geom_segment(data = af, aes(x = iso10, xend = iso90, y = y, yend = y), colour = "#D55E00", linewidth = 0.4, alpha = 0.6) +
    geom_point(data = iso, aes(x = x, y = y), shape = "|", size = 2.6, colour = "#D55E00") +
    geom_text(data = top, aes(x = x, y = y, label = sprintf("%g%%", 100 * p)), nudge_y = 0.45, size = 2.1, colour = "#D55E00") +
    geom_segment(data = rng, aes(x = lo, xend = hi, y = y, yend = y), colour = "#D55E00", linewidth = 2.2, alpha = 0.55) +
    geom_point(data = af, aes(x = point, y = y), colour = "#D55E00", shape = 18, size = 2.6) +
    geom_segment(data = ex, aes(x = lo, xend = hi, y = y, yend = y), colour = "#0072B2", linewidth = 2.2, alpha = 0.75) +
    geom_point(data = ex, aes(x = point, y = y), colour = "black", size = 1.2) +
    facet_grid(grp ~ ., scales = "free_y", space = "free_y", labeller = label_wrap_gen(22)) +
    scale_y_discrete(expand = expansion(add = c(0.6, 0.8))) +
    scale_x_log10(breaks = log_breaks_nM, labels = log_labels_nM) + coord_cartesian(xlim = xl) +
    labs(x = "Concentration or affinity constant (nM, log scale)", y = NULL,
         title = sprintf("Target engagement at %g mg once daily: exposures against affinities", dose_mg)) +
    theme(axis.text.y = element_text(size = 6.3), strip.text.y = element_text(size = 6.3, angle = 0), plot.title = element_text(size = 8.5),
          panel.grid.major.y = element_blank())
  pl <- function(m) ld[ld$marker == m, ]
  ivn <- pl("kd_MOR_NTX_stage_J"); ivb <- pl("kd_MOR_BN_stage_J")
  ntx_fp <- pl("plasma_NTX_fp_dose"); bn_fp <- pl("plasma_BN_fp_dose")
  list(plot = p, w = 180, h = 120, notes = fig_notes(
    whole = sprintf(paste("Bars: unbound concentrations over one steady-state dosing interval at %g mg once daily (trough to peak; point: interval mean), plasma",
      "naltrexone (NTX) and 6-beta-naltrexol (BN) under both PK structures (unbound plasma NTX %s-%s nM and BN %s-%s nM under the dose-dependent first pass), and",
      "brain BN at the equilibrium partition kpuu_BN x unbound plasma BN for kpuu_BN %s (reference PK structure; kpuu_BN 0 gives no brain BN and has no bar).",
      "Diamonds: affinity constants; in vitro Ki pooled from data/params/binding_constants.csv; the stage-J in vivo MOR Kd as its range over the",
      "D2-consistent scenarios (NTX %s-%s nM, BN %s-%s nM; diamond: the reference). Ticks: the concentrations of 10, 50 and 90%% occupancy of a single",
      "ligand at that constant (Kd/9, Kd, 9 Kd). TLR4: functional IC50 of (+)-naltrexone in murine BV-2 microglia. OGFr: no measured affinity of naltrexone."),
      dose_mg, signif(ntx_fp$lo, 2), signif(ntx_fp$hi, 2), signif(bn_fp$lo, 2), signif(bn_fp$hi, 2),
      paste(vapply(kpuu_grid[kpuu_grid > 0], format, ""), collapse = ", "), signif(ivn$lo, 2), signif(ivn$hi, 2), signif(ivb$lo, 2), signif(ivb$hi, 2))))
}

# ---- fig_occupancy_scenarios: stage-J dose-occupancy, both PK structures at the reference kpuu_BN, D2-consistent range ----
fig_occupancy_scenarios <- function(curves, sv, grid, rab, hl, dose_range = c(0.1, 60)) {
  ok <- sv$id[sv$d2_consistent_primary %in% TRUE]
  cv <- curves[curves$dose_mg >= dose_range[1] & curves$dose_mg <= dose_range[2], ]
  band <- do.call(rbind, lapply(split(cv[cv$id %in% ok, ], cv$dose_mg[cv$id %in% ok]), function(d)
    data.frame(dose_mg = d$dose_mg[1], lo = min(d$mean_RO), hi = max(d$mean_RO))))
  refs <- grid$id[grid$is_reference | grid$is_coreference]
  ln <- cv[cv$id %in% refs, ]; ln$curve <- scenario_label(grid, ln$id)
  main <- ggplot() +
    geom_ribbon(data = band, aes(dose_mg, ymin = 100 * lo, ymax = 100 * hi, fill = "Range over the D2-consistent scenarios"), alpha = 0.25) +
    geom_line(data = ln, aes(dose_mg, 100 * mean_RO, colour = curve), linewidth = 0.7) +
    geom_point(data = rab, aes(dose_mg, occupancy_pct, shape = "Rabiner 2011, single dose, scan at 4 h (not steady state)"), size = 1.8) +
    scale_fill_manual(values = "grey40", name = NULL) + scale_shape_manual(values = 1, name = NULL) +
    scale_colour_manual(values = stats::setNames(unname(PK_COLORS[grid$pk_structure[match(refs, grid$id)]]), scenario_label(grid, refs)), name = NULL) +
    scale_x_log10(breaks = c(0.1, 0.25, 0.5, 1, 1.5, 3, 4.5, 10, 20, 50), labels = c("0.1", "0.25", "0.5", "1", "1.5", "3", "4.5", "10", "20", "50")) +
    coord_cartesian(ylim = c(0, 100)) +
    guides(colour = guide_legend(order = 1, ncol = 1), fill = guide_legend(order = 2), shape = guide_legend(order = 3)) +
    labs(x = "Dose, once daily (mg, log scale)", y = "Mean steady-state MOR occupancy (%)", title = "a  Stage-J occupancy across the structural scenarios") +
    theme(legend.position = "bottom", legend.box = "vertical", legend.box.just = "left", legend.text = element_text(size = 6),
          legend.key.size = unit(3, "mm"), legend.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0), plot.title = element_text(size = 8.5))
  # The swing is panel B, not an inset, and every key sits below its panel: an inset over the main panel hid a Rabiner observation
  # (R5 verification I2), and no region of the main panel is free of data, curves or the band for every run.
  sw <- sv; kfmt <- function(k) vapply(k, format, "")
  sw$kp <- factor(kfmt(sw$kpuu_BN), levels = kfmt(sort(unique(sw$kpuu_BN), decreasing = TRUE)))
  sw$d2 <- ifelse(sw$d2_consistent_primary %in% TRUE, "D2-consistent", "not D2-consistent")
  swing <- ggplot(sw, aes(kp, 100 * swing_RO, colour = pk_structure, shape = d2)) +
    geom_point(size = 1.8, position = position_dodge(width = 0.45)) +
    scale_colour_manual(values = PK_COLORS, name = NULL, labels = function(s) paste(s, "PK")) +
    scale_shape_manual(values = c("D2-consistent" = 16, "not D2-consistent" = 1), name = NULL) +
    coord_cartesian(ylim = c(0, max(20, 100 * max(sw$swing_RO) * 1.15))) +
    guides(colour = guide_legend(order = 1, ncol = 1), shape = guide_legend(order = 2, ncol = 1)) +
    labs(x = "kpuu_BN", y = "Steady-state peak minus trough (pp)", title = "b  Swing at 4.5 mg") +
    theme(plot.title = element_text(size = 8.5), legend.position = "bottom", legend.box = "vertical", legend.box.just = "left",
          legend.text = element_text(size = 6), legend.key.size = unit(3, "mm"), legend.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0))
  p <- main + swing + plot_layout(widths = c(2.4, 1))
  hp <- hl[hl$d2_window == "primary", ]
  list(plot = p, w = 180, h = 105, notes = fig_notes(
    A = sprintf(paste("Lines: stage-J mean steady-state MOR occupancy (once daily) at the reference kpuu_BN under both PK structures (%s). Shaded: the range over",
      "the %d scenarios consistent with the human central-exclusion check D2 (primary window), both PK structures pooled; at 4.5 mg it spans %s-%s%% (headline).",
      "Open circles: Rabiner 2011 single-dose occupancy scanned at 4 h (all %d observations), the measured anchor, not a steady-state mean. Reference values from",
      "script 03's files, other scenarios from script 03b's."),
      paste(scenario_label(grid, refs), collapse = "; "), length(ok), pct(hp$min_mean_RO), pct(hp$max_mean_RO), nrow(rab)),
    B = sprintf(paste("Steady-state peak minus trough occupancy at 4.5 mg by kpuu_BN (filled: D2-consistent; color: PK structure), %s-%s percentage points",
      "over the D2-consistent scenarios."), pct(min(sw$swing_RO[sw$id %in% ok])), pct(max(sw$swing_RO[sw$id %in% ok])))))
}

# ---- fig_heldout_lr: held-out predictions with per-trial and total likelihood ratios (H2 drawn as H0) ----
fig_heldout_lr <- function(tp, lr, grid) {
  pr <- tp[tp$endpoint == "diff_nrs" & tp$role == "primary" & tp$hypothesis %in% c("H0", "H1", "H3"), ]
  h2 <- tp[tp$endpoint == "diff_nrs" & tp$role == "primary" & tp$hypothesis == "H2", ]
  pr$trial_lab <- unname(TRIAL_LABELS[tolower(pr$trial)])
  pr$row <- factor(ifelse(pr$hypothesis == "H0", "null: H0 (= H2)", unname(HYP_LABELS[pr$hypothesis])),
                   levels = rev(c("null: H0 (= H2)", HYP_LABELS[["H1"]], HYP_LABELS[["H3"]])))
  ob <- unique(pr[, c("trial_lab", "observed", "obs_se")])
  pa <- ggplot(pr) + geom_vline(xintercept = 0, linetype = "dotted") +
    geom_rect(data = ob, aes(xmin = observed - 1.96 * obs_se, xmax = observed + 1.96 * obs_se, ymin = -Inf, ymax = Inf), fill = "grey85", inherit.aes = FALSE) +
    geom_vline(data = ob, aes(xintercept = observed), colour = "black", linewidth = 0.6) +
    geom_linerange(aes(y = row, xmin = pred_lo90, xmax = pred_hi90, colour = hypothesis), linewidth = 2.6, alpha = 0.35) +
    geom_linerange(aes(y = row, xmin = true_lo90, xmax = true_hi90, colour = hypothesis), linewidth = 0.7) +
    geom_point(aes(pred_median, row, colour = hypothesis), size = 1.6) +
    facet_wrap(~trial_lab, ncol = 2) + scale_colour_manual(values = HYP_COLORS, guide = "none") +
    labs(x = "LDN minus placebo, change in pain NRS (points)", y = NULL,
         title = "a  Held-out trials: observed (black line, 95% CI shaded) and predicted (wide: 90% predictive; thin: 90% true)") +
    theme(plot.title = element_text(size = 7.5), axis.text.y = element_text(size = 6.5))
  ids <- grid$id[grid$is_reference | grid$is_coreference]
  l <- lr[lr$scenario %in% ids & lr$contrast %in% c("H0:H1", "H0:H3", "H1:H3"), ]
  ll <- do.call(rbind, lapply(c("final", "innova", "total"), function(k)
    data.frame(scenario = l$scenario, contrast = contrast_label(l$contrast), part = unname(TRIAL_LABELS[k]), lr = l[[paste0("lr_", k)]], stringsAsFactors = FALSE)))
  ll$scen <- factor(scenario_label(grid, ll$scenario), levels = scenario_label(grid, ids))
  ll$contrast <- factor(ll$contrast, levels = rev(contrast_label(c("H0:H1", "H0:H3", "H1:H3"))))
  ll$part <- factor(ll$part, levels = unname(TRIAL_LABELS))
  lim <- range(c(0.05, 20, ll$lr)) * c(0.8, 1.25)
  pb <- ggplot(ll, aes(lr, contrast, shape = part, colour = part)) +
    annotate("rect", xmin = 1e-6, xmax = 0.1, ymin = -Inf, ymax = Inf, fill = "grey93") + annotate("rect", xmin = 10, xmax = 1e6, ymin = -Inf, ymax = Inf, fill = "grey93") +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_point(size = 2, position = position_dodge(width = 0.5)) +
    facet_wrap(~scen, ncol = 2) + scale_x_log10(breaks = c(0.1, 0.3, 1, 3, 10), labels = c("0.1", "0.3", "1", "3", "10")) +
    coord_cartesian(xlim = lim) +
    scale_shape_manual(values = c(1, 2, 16), name = NULL) + scale_colour_manual(values = c("grey35", "grey35", "black"), name = NULL) +
    labs(x = "Predictive likelihood ratio (log scale; above 1 favors the first class)", y = NULL,
         title = "b  Likelihood ratios per trial and in total (shaded: beyond 10 or 1/10)") +
    theme(plot.title = element_text(size = 7.5), legend.position = "bottom")
  ref <- lr[lr$scenario == grid$id[grid$is_reference], ]
  g <- function(ct, col) ref[[col]][ref$contrast == ct]
  list(plot = pa / pb + plot_layout(heights = c(1, 1.1)), w = 180, h = 140, notes = fig_notes(
    A = sprintf(paste("Primary held-out endpoints of the reference scenario (FINAL day 84, INNOVA day 90). Black line and shading: observed LDN minus placebo",
      "difference in NRS change with its 95%% CI (+/- 1.96 x the SE used for scoring). Wide pale bar: posterior predictive 90%% interval for the OBSERVED",
      "difference (inside90 is judged against it); thin bar: 90%% interval of the TRUE difference; point: predictive median. H2 (TLR4 at its measured potency)",
      "predicts what H0 predicts (largest difference in predictive median %.3f points), so it is drawn as H0."),
      max(abs(h2$pred_median - pr$pred_median[pr$hypothesis == "H0"][match(paste(h2$trial, h2$day), paste(pr$trial, pr$day)[pr$hypothesis == "H0"])]))),
    B = sprintf(paste("Predictive likelihood ratios LR = exp(elpd_a - elpd_b) per trial and in total, for the reference and co-reference scenarios",
      "(heldout_likelihood_ratios.csv); null = H0 with H2 merged. Reference: null : H1 %s (FINAL %s, INNOVA %s), null : H3 %s, H1 : H3 %s."),
      fmt_lr(g("H0:H1", "lr_total")), fmt_lr(g("H0:H1", "lr_final")), fmt_lr(g("H0:H1", "lr_innova")), fmt_lr(g("H0:H3", "lr_total")),
      fmt_lr(g("H1:H3", "lr_total")))))
}

# ---- fig_discriminability: model recovery (confusion, LR distributions) and the dose-ordering design ----
fig_discriminability <- function(conf, mrlr, tail, dose, peak, grid) {
  ids <- grid$id[grid$is_reference | grid$is_coreference]; ref <- grid$id[grid$is_reference]
  cls_lab <- c(null = "null", H1 = "H1", H3 = "H3")
  cf <- conf[conf$scenario %in% ids, ]
  rg <- stats::aggregate(prob ~ scenario + truth + best, cf[cf$assignment != "pooled", ], function(x) c(min(x), max(x)))
  po <- merge(cf[cf$assignment == "pooled", c("scenario", "truth", "best", "prob")], data.frame(rg[, 1:3], lo = rg$prob[, 1], hi = rg$prob[, 2]))
  po$scen <- factor(scenario_label(grid, po$scenario), levels = scenario_label(grid, ids))
  po$lab <- sprintf("%.2f\n(%.2f-%.2f)", po$prob, po$lo, po$hi)
  po$truth <- factor(po$truth, levels = rev(names(cls_lab))); po$best <- factor(po$best, levels = names(cls_lab))
  pa <- ggplot(po, aes(best, truth, fill = prob)) + geom_tile(colour = "white") + geom_text(aes(label = lab), size = 2.2, lineheight = 0.85) +
    facet_wrap(~scen, ncol = 1) + scale_fill_gradient(low = "white", high = "#0072B2", limits = c(0, 1), name = "P(best | truth)",
                                                      guide = guide_colourbar(title.position = "top", title.hjust = 0.5)) +
    labs(x = "Class scoring best", y = "True class", title = "a  Model recovery (pooled; range: chain assignments)") +
    theme(plot.title = element_text(size = 7.5), legend.position = "bottom", legend.key.width = unit(6, "mm"), legend.key.height = unit(2.5, "mm"),
          legend.title = element_text(size = 6.5), panel.grid = element_blank())
  st <- c(lr_null_h1 = "null : H1", lr_null_h3 = "null : H3", lr_h1_h3 = "H1 : H3")
  m <- mrlr[mrlr$scenario == ref & mrlr$assignment == "pooled", ]
  ml <- do.call(rbind, lapply(names(st), function(s) data.frame(truth = m$truth, stat = st[[s]], x = log10(m[[s]]), stringsAsFactors = FALSE)))
  ml$stat <- factor(ml$stat, levels = st); ml$truth <- factor(ml$truth, levels = names(CLASS_COLORS))
  xr <- stats::quantile(ml$x[is.finite(ml$x)], c(0.01, 0.99), names = FALSE); xr <- c(min(xr[1], -1.5), max(xr[2], 1.5))
  tl <- tail[tail$scenario == ref & tail$assignment == "pooled", ]
  obs <- unique(data.frame(stat = factor(st[tl$statistic], levels = st), x = log10(tl$heldout_lr)))
  pb <- ggplot(ml, aes(x, colour = truth)) + geom_density(linewidth = 0.5, adjust = 1.2, key_glyph = "path") +
    geom_vline(data = obs, aes(xintercept = x), linetype = "dashed") + geom_vline(xintercept = c(-1, 1), colour = "grey70", linewidth = 0.3) +
    facet_wrap(~stat, ncol = 1, scales = "free_y") + scale_colour_manual(values = CLASS_COLORS, name = "True class") +
    coord_cartesian(xlim = xr) +
    labs(x = "log10 likelihood ratio (dashed: observed; gray: 1/10 and 10)", y = "Density",
         title = "b  Likelihood ratios under each truth (reference; central 98%)") +
    theme(plot.title = element_text(size = 7.5), legend.position = "bottom", axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          plot.margin = wide_right_margin())
  dd <- dose[dose$metric == "predicted_difference" & dose$scenario %in% ids, ]
  dd$scen <- factor(scenario_label(grid, dd$scenario), levels = scenario_label(grid, ids))
  pk <- peak[peak$scenario %in% ids & peak$posterior == "post-test" & grepl("^peak_dose_q", peak$quantity), ]
  pkw <- do.call(rbind, lapply(ids, function(id) { q <- pk[pk$scenario == id, ]; v <- function(k) q$value[q$quantity == k]
    data.frame(scenario = id, q05 = v("peak_dose_q05"), q50 = v("peak_dose_q50"), q95 = v("peak_dose_q95")) }))
  pkw$scen <- factor(scenario_label(grid, pkw$scenario), levels = scenario_label(grid, ids))
  ytop <- max(dd$true_hi90, 0) + 0.15
  pc <- ggplot(dd, aes(dose_mg, pred_median, colour = hypothesis)) + geom_hline(yintercept = 0, linetype = "dotted") +
    geom_ribbon(aes(ymin = true_lo90, ymax = true_hi90, fill = hypothesis), colour = NA, alpha = 0.15) +
    geom_line() + geom_point(size = 1.3) +
    geom_segment(data = pkw, aes(x = q05, xend = q95, y = ytop, yend = ytop), colour = CLASS_COLORS[["H1"]], linewidth = 0.8, inherit.aes = FALSE) +
    geom_point(data = pkw, aes(x = q50, y = ytop), colour = CLASS_COLORS[["H1"]], shape = 25, fill = CLASS_COLORS[["H1"]], size = 2, inherit.aes = FALSE) +
    facet_wrap(~scen, ncol = 2) + scale_x_log10(breaks = sort(unique(c(dd$dose_mg, 0.25, 0.75, 3, 6))), labels = function(x) format(x, drop0trailing = TRUE, trim = TRUE)) +
    scale_colour_manual(values = CLASS_COLORS, name = NULL, labels = function(k) unname(CLASS_LABELS[k])) +
    scale_fill_manual(values = CLASS_COLORS, guide = "none") +
    labs(x = "Dose, once daily (mg, log scale)", y = "Dose minus placebo, NRS change at day 84",
         title = "c  Dose ordering on the post-test posterior (triangle and bar: H1 peak dose, median and 90% interval)") +
    theme(plot.title = element_text(size = 7.5), legend.position = "bottom")
  pr <- function(tr) { r <- po[po$scenario == ref & po$truth == tr & po$best == tr, ]; sprintf("%.2f (%.2f-%.2f)", r$prob, r$lo, r$hi) }
  pkr <- pkw[pkw$scenario == ref, ]
  list(plot = (pa | pb) / pc + plot_layout(heights = c(1.25, 1), widths = c(1, 1.1)), w = 180, h = 190, notes = fig_notes(
    A = sprintf(paste("Post hoc design analysis (model recovery): probability that each class scores best on synthetic FINAL and INNOVA results generated",
      "under each true class; pooled over the two chain assignments (ruling R22a), with their range in brackets. Reference diagonal: null %s, H1 %s, H3 %s."),
      pr("null"), pr("H1"), pr("H3")),
    B = sprintf(paste("Distributions of the synthetic log10 likelihood ratios under each truth (reference scenario, pooled sample of both chain assignments);",
      "dashed: the observed held-out LR (null : H1 %s, null : H3 %s, H1 : H3 %s)."),
      fmt_lr(tl$heldout_lr[tl$statistic == "lr_null_h1"][1]), fmt_lr(tl$heldout_lr[tl$statistic == "lr_null_h3"][1]), fmt_lr(tl$heldout_lr[tl$statistic == "lr_h1_h3"][1])),
    C = sprintf(paste("Post hoc design proposal: predicted day-84 difference from placebo (median and 90%% interval of the TRUE difference; negative = benefit) at",
      "%s mg once daily on the post-test posterior, under H1, H3 and the null. Triangle and bar: H1's peak dose on the post-test posterior",
      "(reference: median %g mg, 90%% interval %g-%g mg)."), paste(sort(unique(dd$dose_mg)), collapse = ", "), pkr$q50, pkr$q05, pkr$q95)))
}

# ---- fig_pet_design: predicted PET occupancy per protocol and scenario; classification of the PK structure ----
fig_pet_design <- function(pd, cls, grid, sd_pet) {
  # the caption's numbers come from the rows: the draw count, the daily dose count, and the trough protocol of the lowest dose
  daily <- pd[pd$regimen == "daily", , drop = FALSE]
  n_draws <- unique(pd$n_draws_requested); n_daily <- unique(daily$n_doses)
  if (length(n_draws) != 1 || length(n_daily) != 1)
    stop("fig_pet_design: pet_design.csv needs one n_draws_requested and one daily dose count (found ", paste(n_draws, collapse = ", "), "; ",
         paste(n_daily, collapse = ", "), ")", call. = FALSE)
  trough <- daily[daily$dose_mg == min(pd$dose_mg) & daily$time_h == max(daily$time_h), , drop = FALSE]
  if (!nrow(trough)) stop("fig_pet_design: pet_design.csv has no trough scan (daily regimen, latest scan time) at its lowest dose", call. = FALSE)
  kfmt <- function(k) vapply(k, format, "")
  pd$scen_pk <- factor(pd$pk_structure, levels = names(PK_COLORS)); pd$kp <- factor(kfmt(pd$kpuu_BN), levels = kfmt(sort(unique(pd$kpuu_BN), decreasing = TRUE)))
  reg_lab <- function(regimen) ifelse(regimen == "single", PET_REGIMEN_LABELS[["single"]], sprintf(PET_REGIMEN_LABELS[["daily"]], n_daily))
  wrap2 <- function(x) sub("^(\\S+ \\S+) ", "\\1\n", x)                      # "after 28 daily doses" -> "after 28\ndaily doses"
  when_lab <- function(regimen, time_h) sprintf("%s\nscan %g h", wrap2(reg_lab(regimen)), time_h)
  lv <- unique(pd[order(pd$regimen != "single", pd$time_h), c("regimen", "time_h")])   # single doses first, then by scan time
  pd$when <- factor(when_lab(pd$regimen, pd$time_h), levels = unique(when_lab(lv$regimen, lv$time_h)))
  pd$dose_lab <- sprintf("%g mg", pd$dose_mg)
  ss <- pd[pd$regimen == "daily", ]
  pa <- ggplot(pd, aes(when, pred_pct, colour = scen_pk, shape = kp, group = interaction(scen_pk, kp))) +
    geom_errorbar(aes(ymin = true_lo95, ymax = true_hi95), width = 0, position = position_dodge(width = 0.75), linewidth = 0.3) +
    geom_point(position = position_dodge(width = 0.75), size = 1.4) +
    geom_point(data = ss, aes(y = ss_pred_pct), shape = 4, size = 1.1, colour = "black", position = position_dodge(width = 0.75), show.legend = FALSE) +
    facet_wrap(~dose_lab) + scale_colour_manual(values = PK_COLORS, name = "PK structure") + scale_shape_manual(values = c(16, 17, 15, 18, 1), name = "kpuu_BN") +
    coord_cartesian(ylim = c(0, 100)) +
    labs(x = NULL, y = "Predicted MOR occupancy (%)", title = "a  Predicted occupancy per PET protocol (x: certified steady state at the same scan time)") +
    theme(axis.text.x = element_text(size = 5.5, lineheight = 0.9), plot.title = element_text(size = 7.5), legend.box = "horizontal",
          legend.title = element_text(size = 7), legend.text = element_text(size = 6.5))
  ref_k <- grid$kpuu_BN[grid$is_reference]
  cc <- cls[abs(cls$kpuu_BN - ref_k) < 1e-12 & is.finite(cls$p_correct_mean), ]
  # Panel B (R5 verification M8): one facet per dose, as in panel A, and the protocol (regimen and scan time) coded three ways at
  # once (Okabe-Ito color without panel A's PK colors, linetype, and shape: filled after a single dose, open after daily doses),
  # so every line is distinguishable in print and in grayscale.
  plv <- unique(cc[order(cc$regimen != "single", cc$time_h), c("regimen", "time_h")])
  proto_lab <- function(regimen, time_h) sprintf("%s, scan %g h", reg_lab(regimen), time_h)
  cc$proto <- factor(proto_lab(cc$regimen, cc$time_h), levels = unique(proto_lab(plv$regimen, plv$time_h)))
  cc$dose_lab <- sprintf("%g mg", cc$dose_mg)
  np <- nlevels(cc$proto); single <- plv$regimen == "single"
  if (np > length(PET_PROTOCOL_COLORS)) stop("fig_pet_design: more PET protocols (", np, ") than distinct line codes (", length(PET_PROTOCOL_COLORS), ")", call. = FALSE)
  shp <- c(c(16, 17, 15, 18)[seq_len(sum(single))], c(1, 2, 0, 5)[seq_len(sum(!single))])
  if (anyNA(shp)) stop("fig_pet_design: at most four single-dose and four daily PET protocols can be coded", call. = FALSE)
  pb <- ggplot(cc, aes(n, p_correct_mean, colour = proto, linetype = proto, shape = proto)) + geom_line(linewidth = 0.5) + geom_point(size = 1.5) +
    facet_wrap(~dose_lab) +
    scale_colour_manual(values = unname(PET_PROTOCOL_COLORS[seq_len(np)]), name = NULL) +
    scale_linetype_manual(values = PET_PROTOCOL_LINETYPES[seq_len(np)], name = NULL) + scale_shape_manual(values = shp, name = NULL) +
    scale_x_continuous(breaks = sort(unique(cls$n))) + coord_cartesian(ylim = c(0.5, 1)) +
    labs(x = "Subjects per PET cohort", y = "P(correct PK structure)",
         title = sprintf("b  Classifying fp_dose against linear PK (kpuu_BN %s)", format(ref_k))) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE), linetype = guide_legend(nrow = 2, byrow = TRUE), shape = guide_legend(nrow = 2, byrow = TRUE)) +
    theme(plot.title = element_text(size = 7.5), legend.position = "bottom", legend.text = element_text(size = 6), legend.key.width = unit(8, "mm"),
          legend.key.height = unit(3, "mm"), legend.key.spacing.y = unit(0, "mm"))
  best <- cls[is.finite(cls$p_correct_mean) & cls$n == max(cls$n), ]; best <- best[which.max(best$p_correct_mean), ]
  list(plot = pa / pb + plot_layout(heights = c(1.3, 1)), w = 180, h = 160, notes = fig_notes(
    A = sprintf(paste("Predicted absolute MOR occupancy for single %s mg doses scanned at %s h and for scans %s h after %d daily doses (%s, NOT steady",
      "state: dissociation is slow), for every scenario; bars: 95%% binding-Laplace interval of the TRUE occupancy (%d draws); x: the certified steady-state",
      "prediction at the same scan time (ss_pred_pct). %s mg, scan %g h after %d daily doses: %s-%s%% over the scenarios."),
      paste(sort(unique(pd$dose_mg)), collapse = " and "), paste(sort(unique(pd$time_h[pd$regimen == "single"])), collapse = ", "),
      paste(sort(unique(daily$time_h)), collapse = " and "), n_daily, sprintf(PET_REGIMEN_LABELS[["daily"]], n_daily), n_draws,
      format(trough$dose_mg[1]), trough$time_h[1], n_daily, sprintf("%.1f", min(trough$pred_pct)), sprintf("%.1f", max(trough$pred_pct))),
    B = sprintf(paste("Probability of assigning a cohort-mean PET result to the correct PK structure (nearer predictive mean), per protocol (one panel",
      "per dose; color, line and marker: the protocol; filled markers: single dose, open: daily doses), at the reference kpuu_BN; per-subject PET SD %g percentage points plus the binding-Laplace prediction uncertainty. Best protocol at n = %d over all kpuu_BN: %s",
      "(kpuu_BN %s), %.2f."), sd_pet, max(cls$n), best$protocol, format(best$kpuu_BN), best$p_correct_mean)))
}

# ---- fig_washout: washout after stopping at steady state, and onset ----
fig_washout <- function(wo, on, grid, horizon_h = DESIGN_WASHOUT_HORIZON_H) {
  lab <- function(id) scenario_label(grid, id)
  wo$scen <- factor(lab(wo$id), levels = rev(lab(grid$id))); on$scen <- factor(lab(on$id), levels = rev(lab(grid$id)))
  wo$thr <- factor(sprintf("below %g%%", 100 * wo$threshold), levels = sprintf("below %g%%", 100 * sort(unique(wo$threshold), decreasing = TRUE)))
  wo$censored <- !is.finite(wo$hours_after_last_dose); wo$days <- ifelse(wo$censored, horizon_h / 24, wo$hours_after_last_dose / 24)
  wo$dose_lab <- sprintf("stop after %g mg", wo$dose_mg); on$dose_lab <- sprintf("start %g mg", on$dose_mg)
  pa <- ggplot(wo, aes(days, scen, colour = thr)) +
    geom_point(aes(shape = censored, size = censored), position = position_dodge(width = 0.5)) +
    facet_wrap(~dose_lab) + scale_size_manual(values = c("FALSE" = 1.5, "TRUE" = 3.2), guide = "none") + scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 62), labels = c("FALSE" = "reached", "TRUE" = sprintf("not within %g days", horizon_h / 24)), name = NULL) +
    scale_colour_manual(values = c("#E69F00", "#0072B2", "#009E73"), name = "Occupancy") +
    labs(x = "Days after the last steady-state dose", y = NULL, title = "a  Washout: time until MOR occupancy falls and stays below the threshold") +
    theme(plot.title = element_text(size = 7.5), axis.text.y = element_text(size = 6))
  pb <- ggplot(on, aes(onset_days, scen)) + geom_point(size = 1.5, colour = "black") + facet_wrap(~dose_lab) +
    labs(x = "Dosing day", y = NULL, title = sprintf("b  Onset: first day whose interval-mean occupancy reaches %g%% of steady state", 100 * on$frac[1])) +
    theme(plot.title = element_text(size = 7.5), axis.text.y = element_text(size = 6))
  ref <- grid$id[grid$is_reference]
  w5 <- wo[wo$id == ref & wo$threshold == 0.5, ]
  list(plot = pa / pb + plot_layout(heights = c(1.3, 1)), w = 180, h = 170, notes = fig_notes(
    A = sprintf(paste("Once daily to the dose count certified by the exposure cache (an upper bound on the doses to steady state, not the time to it), then",
      "stopped; time until occupancy falls to the threshold and stays below it. '>': not within %g days. Reference scenario: below 50%% after %s h (1.5 mg) and",
      "%s h (4.5 mg)."), horizon_h / 24, sprintf("%.0f", w5$hours_after_last_dose[w5$dose_mg == 1.5]), sprintf("%.0f", w5$hours_after_last_dose[w5$dose_mg == 4.5])),
    B = sprintf("Days from the first dose until the interval-mean occupancy reaches %g%% of its steady-state value; %g-%g days over the scenarios and doses.",
                100 * on$frac[1], min(on$onset_days, na.rm = TRUE), max(on$onset_days, na.rm = TRUE))))
}

# ---- fig_prior_posterior: prior and posterior marginals (sampler scale) ----
fig_prior_posterior <- function(marg) {
  marg$panel <- sprintf("%s: %s", marg$hypothesis, marg$parameter)
  marg <- marg[is.finite(marg$value), ]
  # keep each panel's x range to the central 99.5% of its draws, so a heavy prior tail does not flatten the posterior
  lim <- stats::aggregate(value ~ panel, marg, function(v) stats::quantile(v, c(0.0025, 0.9975)))
  marg <- merge(marg, data.frame(panel = lim$panel, lo = lim$value[, 1], hi = lim$value[, 2]))
  marg <- marg[marg$value >= marg$lo & marg$value <= marg$hi, ]
  n_panel <- length(unique(marg$panel))
  p <- ggplot(marg, aes(value, colour = distribution, linetype = distribution)) + geom_density(linewidth = 0.45, adjust = 1.1, key_glyph = "path") +
    facet_wrap(~panel, scales = "free", ncol = 5) +
    scale_colour_manual(values = c(prior = "grey45", posterior = "#0072B2"), name = NULL) +
    scale_linetype_manual(values = c(prior = "dashed", posterior = "solid"), name = NULL) +
    labs(x = "Value on the sampler's scale", y = "Density", title = "Prior and posterior marginals of the sampled parameters") +
    theme(strip.text = element_text(size = 5.5), axis.text = element_text(size = 5), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          plot.title = element_text(size = 8))
  list(plot = p, w = 180, h = max(90, 26 * ceiling(n_panel / 5) + 25), notes = fig_notes(
    whole = sprintf(paste("Prior (dashed; drawn from the priors log_prior() evaluates) and training posterior (solid; thinned draws) of every sampled parameter of",
      "the reference scenario's hypotheses, on the sampler's scale (log, logit or log10 transforms as named), %d panels; x range: the central 99.5%% of each",
      "panel's draws. Source: prior_posterior_marginals.csv."), n_panel)))
}

# ---- fig_prior_sensitivity: power-scaling diagnostics and the held-out elpd under power-scaled priors ----
fig_prior_sensitivity <- function(ps, pse, threshold = 0.05) {
  d <- unique(ps[is.finite(ps$prior_sensitivity), c("hypothesis", "group", "variable", "prior_sensitivity", "likelihood_sensitivity", "diagnosis")])
  d$label <- sprintf("%s: %s", d$hypothesis, d$variable)
  d$flag <- ifelse(is.na(d$diagnosis) | d$diagnosis == "-", "no flag", d$diagnosis)
  other <- setdiff(sort(unique(d$flag)), "no flag")
  flag_colors <- c("no flag" = "#999999", stats::setNames(c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00")[seq_along(other)], other))
  pa <- ggplot(d, aes(prior_sensitivity, likelihood_sensitivity, colour = flag, shape = group)) +
    geom_vline(xintercept = threshold, linetype = "dashed", colour = "grey50") + geom_hline(yintercept = threshold, linetype = "dashed", colour = "grey50") +
    geom_point(size = 1.6, alpha = 0.85) +
    scale_colour_manual(values = flag_colors, name = "priorsense") +
    labs(x = "Prior sensitivity (CJS distance per log alpha)", y = "Likelihood sensitivity", shape = "Prior group",
         title = "a  Power-scaling sensitivity of each parameter (dashed: threshold)") +
    guides(colour = guide_legend(ncol = 1, order = 2), shape = guide_legend(ncol = 1, order = 1)) +
    theme(plot.title = element_text(size = 7.5), legend.position = "bottom", legend.box = "horizontal", legend.text = element_text(size = 6),
          legend.title = element_text(size = 6.5), legend.key.spacing.y = unit(0, "mm"))
  e <- pse[is.finite(pse$elpd), ]
  e$k_flag <- ifelse(is.finite(e$pareto_k) & e$pareto_k > 0.7, "Pareto k > 0.7", "Pareto k <= 0.7")
  # H2 predicts as H0, so its line is dashed on top of H0's
  pb <- ggplot(e, aes(alpha, elpd, colour = hypothesis, linetype = hypothesis)) + geom_line() + geom_point(aes(shape = k_flag), size = 1.5) +
    facet_wrap(~group) + scale_colour_manual(values = HYP_COLORS, labels = function(h) hyp_label(h), name = NULL) +
    scale_linetype_manual(values = c(H0 = "solid", H1 = "solid", H2 = "22", H3 = "solid"), labels = function(h) hyp_label(h), name = NULL) +
    scale_shape_manual(values = c("Pareto k <= 0.7" = 16, "Pareto k > 0.7" = 4), name = NULL, drop = FALSE) +
    labs(x = "Power-scaling alpha (sampler scale)", y = "Held-out elpd (FINAL + INNOVA)", title = "b  Held-out elpd under power-scaled priors") +
    guides(colour = guide_legend(ncol = 2, order = 1), linetype = guide_legend(ncol = 2, order = 1), shape = guide_legend(order = 2)) +
    theme(plot.title = element_text(size = 7.5), legend.text = element_text(size = 6), legend.key.width = unit(6, "mm"))
  rng <- do.call(rbind, lapply(split(e, e$hypothesis), function(x) data.frame(h = x$hypothesis[1], r = diff(range(x$elpd)))))
  list(plot = pa / pb + plot_layout(heights = c(1, 1)), w = 180, h = 160, notes = fig_notes(
    A = sprintf(paste("priorsense power-scaling diagnostics (version 1.2.0) of the reference posteriors, the drug-term and the placebo/disease prior groups",
      "power-scaled separately, on the sampler's scale (ruling R25: Beta(alpha, alpha) on Emax, and HN(x)^alpha * x^(alpha - 1) for the half-normal scale",
      "priors of tau and sigma_rel). %d of %d parameter-group rows carry a priorsense flag",
      "(threshold %g)."), sum(d$flag != "no flag"), nrow(d), threshold),
    B = sprintf(paste("Primary held-out elpd recomputed under importance weights at alpha %s (power-scaled on the sampler's scale: Beta(alpha, alpha) on Emax,",
      "HN(x)^alpha * x^(alpha - 1) for the half-normal scale priors);",
      "largest change over alpha per hypothesis: %s; %d of %d rows with Pareto k > 0.7."),
      paste(sort(unique(e$alpha)), collapse = ", "), paste(sprintf("%s %.2f", rng$h, rng$r), collapse = ", "), sum(e$k_flag != "Pareto k <= 0.7"), nrow(e))))
}

# ---- fig_extended_heldout: the extended held-out tests (supplementary, design D8) ----
# rho: model_options.csv depaula_rho (base case first, then the sensitivities; the extended_depaula_rho_<r> sets of 06b).
fig_extended_heldout <- function(pred, elpd, rho) {
  if (length(rho) < 1 || anyNA(rho)) stop("fig_extended_heldout: needs model_options.csv depaula_rho (base case first)", call. = FALSE)
  rho_sens <- rho[-1]; rho_sets <- sprintf("extended_depaula_rho_%s", vapply(rho_sens, format, ""))
  miss <- setdiff(c("primary", "extended", rho_sets, "extended_plus_sensitivity"), elpd$set)
  if (length(miss)) stop("fig_extended_heldout: test_extended_elpd.csv lacks set(s) ", paste(miss, collapse = ", "), call. = FALSE)
  tl <- c(depaula2023 = "de Paula 2023 (day 21)", bested2023 = "Bested 2023 (crossover)", abouraya2013 = "Abou-Raya 2013 (abstract only;\nsensitivity set)")
  pr <- pred[pred$role != "extended_rho_sensitivity" & is.finite(pred$lpd), ]
  pr$trial_lab <- factor(ifelse(pr$trial %in% names(tl), tl[pr$trial], pr$trial), levels = unname(tl))
  pr$hyp <- factor(sub(": ", ":\n", hyp_label(pr$hypothesis)), levels = rev(sub(": ", ":\n", hyp_label(c("H0", "H1", "H2", "H3")))))
  ob <- unique(pr[, c("trial_lab", "obs", "se")])
  pa <- ggplot(pr) + geom_vline(xintercept = 0, linetype = "dotted") +
    geom_rect(data = ob, aes(xmin = obs - 1.96 * se, xmax = obs + 1.96 * se, ymin = -Inf, ymax = Inf), fill = "grey85", inherit.aes = FALSE) +
    geom_vline(data = ob, aes(xintercept = obs), linewidth = 0.6) +
    geom_linerange(aes(y = hyp, xmin = pred_lo90, xmax = pred_hi90, colour = hypothesis), linewidth = 2.4, alpha = 0.35) +
    geom_linerange(aes(y = hyp, xmin = true_lo90, xmax = true_hi90, colour = hypothesis), linewidth = 0.7) +
    geom_point(aes(pred_median, hyp, colour = hypothesis), size = 1.5) +
    facet_wrap(~trial_lab, ncol = 3, scales = "free_x") + scale_colour_manual(values = HYP_COLORS, guide = "none") +
    labs(x = "LDN minus placebo (NRS points, 0-10)", y = NULL, title = "a  Extended held-out trials: observed (black, 95% CI) and predicted") +
    theme(plot.title = element_text(size = 7.5), axis.text.y = element_text(size = 6, lineheight = 0.9))
  sets <- c(primary = "primary (FINAL + INNOVA)", extended = "extended (+ de Paula, Bested)",
            stats::setNames(sprintf("extended, de Paula rho %s", vapply(rho_sens, format, "")), rho_sets),
            extended_plus_sensitivity = "extended + Abou-Raya (sensitivity)")
  e <- elpd[elpd$hypothesis %in% c("H1", "H3") & elpd$set %in% names(sets), ]
  e$set_lab <- factor(unname(sets[e$set]), levels = rev(unname(sets)))
  pb <- ggplot(e, aes(lr_hypothesis_over_H0, set_lab, colour = hypothesis)) + geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_point(size = 2, position = position_dodge(width = 0.4)) + scale_x_log10() +
    scale_colour_manual(values = HYP_COLORS, labels = function(h) hyp_label(h), name = NULL) +
    labs(x = "Likelihood ratio against H0 (log scale; below 1 favors H0)", y = NULL, title = "b  Scores of the held-out sets") +
    theme(plot.title = element_text(size = 7.5), legend.position = "bottom")
  g <- function(s, h) e$lr_hypothesis_over_H0[e$set == s & e$hypothesis == h]
  list(plot = pa / pb + plot_layout(heights = c(1.3, 1)), w = 180, h = 130, notes = fig_notes(
    A = sprintf(paste("Supplementary extended held-out tests (design D8): de Paula 2023 (4.5 mg against placebo for 21 days, arms pooled across the tDCS factor;",
      "baseline-to-day-21 correlation %s), Bested 2023 (crossover, mean within-patient difference / 3 on the 0-10 scale) and Abou-Raya 2013 (abstract only,",
      "sensitivity set only). Wide pale bar: posterior predictive 90%% interval for the OBSERVED value; thin bar: 90%% interval of the TRUE value; point: median."),
      format(rho[1])),
    B = sprintf(paste("Likelihood ratio of H1 and H3 against H0 per set: extended (primary plus de Paula and Bested) H1 %s, H3 %s; with Abou-Raya H1 %s, H3 %s;",
      "de Paula correlation %s as sensitivities."), fmt_lr(g("extended", "H1")), fmt_lr(g("extended", "H3")),
      fmt_lr(g("extended_plus_sensitivity", "H1")), fmt_lr(g("extended_plus_sensitivity", "H3")), paste(vapply(rho_sens, format, ""), collapse = " and "))))
}

# ---- graphical_abstract: at least 1328 x 531 px, readable at 13 x 5 cm ----
graphical_abstract <- function(curves, sv, grid, rab, lr, hl) {
  ok <- sv$id[sv$d2_consistent_primary %in% TRUE]
  cv <- curves[curves$dose_mg >= 0.25 & curves$dose_mg <= 10 & curves$id %in% ok, ]
  xmax <- max(c(10, rab$dose_mg)) * 1.15                                     # every Rabiner point inside the axis
  band <- do.call(rbind, lapply(split(cv, cv$dose_mg), function(d) data.frame(dose_mg = d$dose_mg[1], lo = min(d$mean_RO), hi = max(d$mean_RO))))
  hp <- hl[hl$d2_window == "primary", ]
  th <- theme_bw(base_size = 7) + theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 7.5, face = "bold"))
  # The band is a steady-state prediction and the PET points are single doses: the title says so, and the key of the points sits
  # below the panel, where it cannot be read as an observation (R5 verification M9).
  pa <- ggplot(band) + geom_ribbon(aes(dose_mg, ymin = 100 * lo, ymax = 100 * hi), fill = "#0072B2", alpha = 0.35) +
    geom_point(data = rab, aes(dose_mg, occupancy_pct, shape = "Rabiner 2011 PET, single dose (not steady state)"), size = 1.3) +
    scale_shape_manual(values = 1, name = NULL) +
    annotate("segment", x = 4.5, xend = 4.5, y = 100 * hp$min_mean_RO, yend = 100 * hp$max_mean_RO, linewidth = 1, colour = "#D55E00") +
    annotate("text", x = 10, y = 12, label = sprintf("4.5 mg/day:\n%s-%s%% occupied", pct(hp$min_mean_RO, 0), pct(hp$max_mean_RO, 0)),
             size = 2.4, hjust = 1, colour = "#D55E00") +
    scale_x_log10(breaks = c(0.25, 1, 4.5, 10, 50), labels = c("0.25", "1", "4.5", "10", "50")) +
    coord_cartesian(xlim = c(0.25, xmax), ylim = c(0, 100)) +
    labs(x = "Dose (mg/day)", y = "Brain MOR occupancy (%)", title = "Predicted steady-state MOR occupancy") + th +
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
          legend.text = element_text(size = 6), legend.key.size = unit(2.5, "mm"))
  ref <- grid$id[grid$is_reference]
  l <- lr[lr$scenario == ref & lr$contrast %in% c("H0:H1", "H0:H3"), ]
  l$lab <- c("H0:H1" = "null vs H1:\nMOR blockade\nwith adaptation", "H0:H3" = "null vs H3:\nOGFr")[l$contrast]
  xl <- 10^c(min(-1, floor(log10(min(l$lr_total)))), max(2, ceiling(log10(max(l$lr_total))) + 1))   # every LR inside the axis
  xb <- 10^seq(log10(xl[1]), log10(xl[2]))
  pb <- ggplot(l, aes(lr_total, lab)) + geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_segment(aes(x = 1, xend = lr_total, yend = lab), linewidth = 2.2, colour = "grey45") +
    # the label sits right of the bar for LR >= 1 and right of the dashed line for LR < 1, so it never leaves the panel
    geom_text(aes(x = pmax(lr_total, 1), label = paste("LR", fmt_lr(lr_total))), hjust = -0.15, size = 2.4) +
    scale_x_log10(limits = xl, breaks = xb, labels = format(xb, drop0trailing = TRUE, scientific = FALSE, trim = TRUE)) +
    labs(x = "Likelihood ratio (held-out FINAL, INNOVA)", y = NULL, title = "Held-out trials: null against mechanisms") + th +
    theme(axis.text.y = element_text(size = 6.3))
  list(plot = pa + pb + plot_layout(widths = c(1, 1.15)), w = 130, h = 50, notes = fig_notes(
    whole = sprintf(paste("Graphical abstract. Left: range of stage-J mean steady-state MOR occupancy over the D2-consistent scenarios (%s-%s%% at 4.5 mg); open",
      "circles: Rabiner 2011 single-dose PET. Right: predictive likelihood ratios of the null against H1 and H3 on the primary held-out endpoints, reference",
      "scenario (%s and %s)."), pct(hp$min_mean_RO), pct(hp$max_mean_RO), fmt_lr(l$lr_total[l$contrast == "H0:H1"]), fmt_lr(l$lr_total[l$contrast == "H0:H3"]))))
}
