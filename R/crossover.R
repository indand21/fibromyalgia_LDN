# R5 D9: crossover simulator. Each subject has ONE draw of baseline pain and random effects (placebo ceiling, Emax) that
# persists across every period of the subject's sequence; daily noise-free pain comes from simulate_arm_vec() with
# time-resolved exposure profiles (time_resolved_profiles()), computed once per unique sequence schedule.

# Shift a relative schedule string ("0:1.5;7:3") to start at `offset` days.
.offset_schedule_entries <- function(schedule, offset) {
  parts <- strsplit(strsplit(schedule, ";", fixed = TRUE)[[1]], ":", fixed = TRUE)
  vapply(parts, function(p) paste0(format(as.numeric(p[1]) + offset, trim = TRUE, scientific = FALSE), ":", p[2]), "")
}

# sequences: named list of data.frames (condition, days, schedule relative to the condition start).
# Returns one element per sequence (schedule, periods, n_days) plus `window` and `assessments`
# (label, day, window_days). A condition's window ends on its last day (end_day = start_day + days).
crossover_design <- function(sequences, endpoint_window_days, assessments = NULL) {
  stopifnot(is.list(sequences), !is.null(names(sequences)), all(nzchar(names(sequences))),
            length(endpoint_window_days) == 1, endpoint_window_days >= 1)
  if (any(names(sequences) %in% c("window", "assessments"))) stop("sequence names 'window' and 'assessments' are reserved")
  out <- lapply(sequences, function(s) {
    miss <- setdiff(c("condition", "days", "schedule"), names(s))
    if (length(miss)) stop("sequence lacks column(s): ", paste(miss, collapse = ", "))
    if (any(s$days < endpoint_window_days)) stop("a condition is shorter than the endpoint window")
    start <- c(0, cumsum(s$days))[seq_len(nrow(s))]
    ent <- unlist(Map(.offset_schedule_entries, as.character(s$schedule), start), use.names = FALSE)
    list(schedule = paste(ent, collapse = ";"),
         periods = data.frame(condition = as.character(s$condition), start_day = start, end_day = start + s$days,
                              stringsAsFactors = FALSE),
         n_days = sum(s$days))
  })
  if (is.null(assessments)) assessments <- data.frame(label = character(), day = numeric(), window_days = numeric())
  miss <- setdiff(c("label", "day", "window_days"), names(assessments))
  if (length(miss)) stop("assessments lacks column(s): ", paste(miss, collapse = ", "))
  assessments$label <- as.character(assessments$label)
  out$window <- endpoint_window_days
  out$assessments <- assessments
  out
}

crossover_profile_key <- function(schedule, n_days) paste(schedule, n_days, sep = "|")

# Ruling R15: the time-resolved profiles of every sequence schedule of `design`, computed ONCE (about 1 s per 56-day
# schedule) so that simulate_crossover(profiles = ) can reuse them for every posterior draw and hypothesis. Keyed like
# the simulator's own memo; the PK and binding parameters are kept as attributes, and simulate_crossover() refuses
# profiles that were computed from other parameters. Each sequence's list carries its stack_profiles() form (Task 15a), which
# makes simulate_arm_vec() compute the per-day summaries in one pass (identical results).
crossover_profiles <- function(design, pkp, bp) {
  out <- list()
  for (sq in setdiff(names(design), c("window", "assessments"))) {
    ds <- design[[sq]]; key <- crossover_profile_key(ds$schedule, ds$n_days)
    if (is.null(out[[key]])) out[[key]] <- stack_profiles(time_resolved_profiles(ds$schedule, ds$n_days, pkp, bp))
  }
  structure(out, pkp = pkp, bp = bp)
}

# profiles (optional, ruling R15): the output of crossover_profiles() for this design, pkp and bp. NULL (the default)
# computes the profiles inside the call, as before; the random numbers drawn are the same either way.
simulate_crossover <- function(hyp, th, design, pkp, bp, pmax_trial, n_per_seq, omega_p, omega_e,
                               base_mean, base_sd, sd_res, seed = NULL, base_bounds = DEFAULT_BASE_BOUNDS,
                               profiles = NULL) {
  if (!is.null(seed)) set.seed(seed)
  stopifnot(length(pmax_trial) == 1, length(base_bounds) == 2)
  seqs <- setdiff(names(design), c("window", "assessments"))
  asm <- design$assessments
  prof_memo <- new.env(parent = emptyenv())            # time_resolved_profiles() once per unique schedule string
  if (!is.null(profiles)) {
    if (!identical(attr(profiles, "pkp"), pkp) || !identical(attr(profiles, "bp"), bp))
      stop("simulate_crossover: `profiles` were computed with other PK or binding parameters")
    for (k in names(profiles)) prof_memo[[k]] <- profiles[[k]]
  }
  profs_for <- function(sch, n_days) {
    key <- crossover_profile_key(sch, n_days)
    if (is.null(prof_memo[[key]])) {
      if (!is.null(profiles)) stop("simulate_crossover: `profiles` has no entry for schedule ", key)
      prof_memo[[key]] <- stack_profiles(time_resolved_profiles(sch, n_days, pkp, bp))
    }
    prof_memo[[key]]
  }
  win_mean <- function(rel, pain0, end_day, w) {      # rel has row d + 1 = day d
    days <- seq.int(max(end_day - w + 1, 1), end_day)
    pain0 * colMeans(rel[days + 1, , drop = FALSE])
  }
  rows <- list(); sid0 <- 0L
  for (sq in seqs) {
    ds <- design[[sq]]; n <- n_per_seq
    if (nrow(asm) && any(asm$day > ds$n_days)) stop("an assessment day lies beyond the end of sequence '", sq, "'")
    ind <- draw_individual_effects(th, pmax_trial, n, omega_p, omega_e, base_mean, base_sd, base_bounds)
    rel <- simulate_arm_vec(hyp, th, parse_schedule(ds$schedule), ds$n_days, list(), ind$pmax_i, ind$emax_i,
                            profs_for(ds$schedule, ds$n_days))
    subj <- sid0 + seq_len(n); sid0 <- sid0 + n
    mk <- function(kind, label, day, w, mu) data.frame(subject = subj, sequence = sq, kind = kind, label = label,
      day = day, pain0 = ind$pain0, pain = mu + stats::rnorm(n, 0, sd_res / sqrt(w)), stringsAsFactors = FALSE)
    for (i in seq_len(nrow(ds$periods)))
      rows[[length(rows) + 1L]] <- mk("condition_end", ds$periods$condition[i], ds$periods$end_day[i], design$window,
                                      win_mean(rel, ind$pain0, ds$periods$end_day[i], design$window))
    for (i in seq_len(nrow(asm))) {                    # day 0: baseline pain plus noise (no capsule taken yet)
      mu <- if (asm$day[i] == 0) ind$pain0 else win_mean(rel, ind$pain0, asm$day[i], asm$window_days[i])
      rows[[length(rows) + 1L]] <- mk("assessment", asm$label[i], asm$day[i], asm$window_days[i], mu)
    }
  }
  do.call(rbind, rows)
}

# Within-subject active minus control (condition-end rows; a repeated condition is averaged per subject) and the
# between-sequence difference of assessment-day means (first sequence minus second).
crossover_contrasts <- function(sim, active = "ldn", control = "placebo") {
  ce <- sim[sim$kind == "condition_end", ]
  per <- function(cond) { x <- ce[ce$label == cond, ]; tapply(x$pain, x$subject, mean) }
  a <- per(active); b <- per(control)
  ids <- intersect(names(a), names(b))
  within <- a[ids] - b[ids]
  within <- stats::setNames(as.numeric(within), ids)
  as_ <- sim[sim$kind == "assessment", ]
  between <- NULL
  if (nrow(as_)) {
    sqs <- unique(sim$sequence)
    key <- unique(as_[, c("label", "day")])
    m <- function(sq) vapply(seq_len(nrow(key)), function(i)
      mean(as_$pain[as_$sequence == sq & as_$label == key$label[i] & as_$day == key$day[i]]), 0)
    between <- data.frame(key, row.names = NULL)
    for (sq in sqs) between[[paste0("mean_", sq)]] <- m(sq)
    if (length(sqs) >= 2) between$diff <- between[[paste0("mean_", sqs[1])]] - between[[paste0("mean_", sqs[2])]]
  }
  list(within = within, mean_diff = mean(within), median_diff = stats::median(within), between = between)
}
