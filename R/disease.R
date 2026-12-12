dose_by_day <- function(schedule, n_days) {
  if (n_days < 1) stop("n_days must be >= 1")
  schedule$dose_mg[findInterval(seq_len(n_days) - 1, schedule$start_day)]
}

get_prof <- function(cache, dose) {
  key <- as.character(dose)
  if (is.null(cache[[key]])) stop("exposure cache has no profile for dose ", key, " mg")
  cache[[key]]
}

# Only for parameters a hypothesis does not use: NULL or NA means "parameter not used by this hypothesis": Inf makes its term 0.
theta_or <- function(x, default) if (is.null(x) || is.na(x)) default else x

# Returns daily drug inhibition terms (vector over subjects) and updated adaptation state A.
daily_inh <- function(hyp, theta, m, A, Emax) {
  switch(hyp,
    H0 = list(inh = 0 * Emax, A = A),
    H1 = { A <- A + (1 - exp(-theta$kA)) * (m$mRO - A); list(inh = Emax * A * m$free_term, A = A) },
    H2 = list(inh = Emax * m$tlr4, A = A),
    H3 = list(inh = Emax * m$ogfr, A = A),
    stop("unknown hypothesis ", hyp))
}
# The profile_means() fields daily_inh() reads under each hypothesis (the stacked path computes only these; a field it
# omitted would reach daily_inh() as NULL and stop the recursion with a zero-length replacement, never pass silently).
DAILY_INH_FIELDS <- list(H0 = character(), H1 = c("mRO", "free_term"), H2 = "tlr4", H3 = "ogfr")

# Task 15a (performance only): the theta-independent part of profile_means() for every day of a prof_by_day list, stacked ONCE
# where the profiles are precomputed (crossover_profiles(), ruling R15) and attached as the list's "stacked" attribute: RO and
# Cu_NTX over each day's dosing interval (hour < max(hour), as profile_means() takes it) as interval-point x day matrices.
# simulate_arm_vec() then computes the per-day summaries of all days in one pass. The source columns are kept (the same
# vectors, not copies) so that simulate_arm_vec() can check cheaply that the list still holds the profiles the stack was built
# from. A list that cannot be stacked (days of unequal length, non-double RO or Cu_NTX) is returned as a plain list.
stack_profiles <- function(prof_by_day) {
  attr(prof_by_day, "stacked") <- NULL
  if (!is.list(prof_by_day) || !length(prof_by_day)) return(prof_by_day)
  src <- lapply(c(hour = "hour", RO = "RO", Cu_NTX = "Cu_NTX"), function(k) lapply(prof_by_day, .subset2, k))
  len <- lengths(src$hour)
  ok <- function(v, is_type) all(vapply(v, is_type, NA)) && identical(lengths(v), len)
  if (!(ok(src$hour, is.numeric) && ok(src$RO, is.double) && ok(src$Cu_NTX, is.double))) return(prof_by_day)
  w <- lapply(src$hour, function(h) h < max(h))
  if (length(unique(vapply(w, sum, 0L))) != 1) return(prof_by_day)
  pick <- function(v) matrix(unlist(Map(`[`, v, w), use.names = FALSE), ncol = length(prof_by_day))
  attr(prof_by_day, "stacked") <- list(RO = pick(src$RO), Cu_NTX = pick(src$Cu_NTX), src = src)
  prof_by_day
}

# The per-day profile_means() fields `fields` of days 1..n_days from a stack_profiles() form, bit-identical to calling
# profile_means() day by day: the same element-wise arithmetic, and mean.default() (what mean() dispatches to) per column, never
# colMeans(), whose single pass can differ in the last bit. Stops when the list no longer holds the profiles the stack was built
# from (a day changed or replaced after stacking).
stacked_means <- function(prof_by_day, n_days, fields, gamma, IC50_TLR4, Kd_OGFr) {
  st <- attr(prof_by_day, "stacked"); d <- seq_len(n_days)
  same <- function(k) identical(lapply(prof_by_day[d], .subset2, k), st$src[[k]][d])
  if (!(same("hour") && same("RO") && same("Cu_NTX")))
    stop("prof_by_day: its \"stacked\" attribute does not match the profiles (a day was changed after stack_profiles()); ",
         "rebuild it with stack_profiles() or remove the attribute", call. = FALSE)
  RO <- st$RO; Cu <- st$Cu_NTX
  if (n_days < ncol(RO)) { RO <- RO[, d, drop = FALSE]; Cu <- Cu[, d, drop = FALSE] }
  cm <- function(M) vapply(d, function(j) mean.default(M[, j]), 0)
  term <- list(mRO = function() RO, free_term = function() (1 - RO)^gamma, tlr4 = function() Cu / (IC50_TLR4 + Cu),
               ogfr = function() Cu / (Kd_OGFr + Cu))
  stats::setNames(lapply(fields, function(f) cm(term[[f]]())), fields)
}

# prof_by_day (optional, R5 D9): list of at least n_days exposure profiles; day d uses prof_by_day[[d]] (e.g. from
# time_resolved_profiles()) instead of the steady-state profile of that day's dose in `cache`. NULL = unchanged behavior.
# A prof_by_day carrying a stack_profiles() form takes the vectorized path (identical results); a plain list runs
# profile_means() day by day.
simulate_arm_vec <- function(hyp, theta, schedule, n_days, cache, Pmax_vec, Emax_vec, prof_by_day = NULL) {
  req <- list(H0 = character(), H1 = c("kA", "gamma"), H2 = "IC50_TLR4", H3 = "Kd_OGFr")[[hyp]]
  if (is.null(req)) stop("unknown hypothesis ", hyp)
  need <- c("kout", "kpbo", req)
  ok <- vapply(need, function(k) { v <- theta[[k]]; is.numeric(v) && length(v) == 1 && is.finite(v) }, logical(1))
  if (!all(ok)) stop(hyp, " requires finite theta: ", paste(need[!ok], collapse = ", "))
  n <- length(Pmax_vec); stopifnot(length(Emax_vec) == n)
  stopifnot(all(Pmax_vec >= 0 & Pmax_vec < 1))
  if (hyp != "H0" && (anyNA(Emax_vec) || any(Emax_vec < 0 | Emax_vec > 1)))
    stop(hyp, " requires Emax in [0, 1]")
  doses <- dose_by_day(schedule, n_days)
  pm <- function(prof) profile_means(prof, gamma = theta_or(theta$gamma, 1),
    IC50_TLR4 = theta_or(theta$IC50_TLR4, Inf), Kd_OGFr = theta_or(theta$Kd_OGFr, Inf))
  if (is.null(prof_by_day)) {
    means <- lapply(unique(doses), function(d) pm(get_prof(cache, d)))
    names(means) <- as.character(unique(doses))
    mean_of <- function(d) means[[as.character(doses[d])]]
  } else {
    if (!is.list(prof_by_day) || length(prof_by_day) < n_days)
      stop("prof_by_day must be a list of at least n_days = ", n_days, " profiles")
    if (is.null(attr(prof_by_day, "stacked"))) {
      means <- lapply(prof_by_day[seq_len(n_days)], pm)
      mean_of <- function(d) means[[d]]
    } else {
      mv <- stacked_means(prof_by_day, n_days, DAILY_INH_FIELDS[[hyp]], gamma = theta_or(theta$gamma, 1),
                          IC50_TLR4 = theta_or(theta$IC50_TLR4, Inf), Kd_OGFr = theta_or(theta$Kd_OGFr, Inf))
      mean_of <- function(d) lapply(mv, .subset, d)
    }
  }
  S <- matrix(1, n_days + 1, n); A <- rep(0, n); decay <- exp(-theta$kout)
  for (d in seq_len(n_days)) {
    r <- daily_inh(hyp, theta, mean_of(d), A, Emax_vec)
    A <- r$A; target <- 1 - pmin(r$inh, 0.999)  # numerical guard only; Emax <= 1 and occupancy terms <= 1 keep inh < 1 in practice
    S[d + 1, ] <- target + (S[d, ] - target) * decay
  }
  t <- 0:n_days
  Pbo <- outer(1 - exp(-theta$kpbo * t), Pmax_vec)
  S * (1 - Pbo)
}

simulate_arm <- function(hyp, theta, schedule, n_days, cache, Pmax, prof_by_day = NULL) {
  if (is.null(theta$Emax) && hyp != "H0") stop(hyp, " requires theta$Emax")
  Emax <- if (is.null(theta$Emax)) 0 else theta$Emax
  rel <- simulate_arm_vec(hyp, theta, schedule, n_days, cache, Pmax, Emax, prof_by_day)[, 1]
  Pbo <- Pmax * (1 - exp(-theta$kpbo * (0:n_days)))
  data.frame(day = 0:n_days, S = rel / (1 - Pbo), Pbo = Pbo, rel = rel)
}

arm_outcome <- function(sim, day, outcome, baseline_nrs) {
  i <- match(day, sim$day)
  # review M5: a day outside the simulation used to return NA silently
  if (anyNA(i)) stop("arm_outcome: day ", paste(day[is.na(i)], collapse = ", "), " was not simulated (simulation covers days ",
                     min(sim$day), "-", max(sim$day), ")")
  rel <- sim$rel[i]
  switch(outcome,
    pct_reduction = 100 * (1 - rel),
    change_nrs = baseline_nrs * (rel - 1),
    stop("unknown outcome ", outcome))
}
