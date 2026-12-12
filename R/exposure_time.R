# R5 D9: time-resolved exposure. ONE continuous PK + binding simulation over a whole dosing schedule (once daily at hour 0),
# split into daily profiles with the same columns as an exposure_cache() profile, so the disease simulators can take
# `prof_by_day` instead of the steady-state profile of each day's dose.
#
# PK: the ODE is linear at a fixed dose and fp(D) depends only on each dose's SIZE, so the plasma time course is the sum of
# single-dose responses (each with its own fp(D)) shifted by 24 h per day. Binding is NONLINEAR (saturable competition), so
# occupancy comes from ONE simulate_occupancy() call on the summed unbound-concentration profile, never from summed occupancies.
# Day d (1-based) covers hours [24 (d-1), 24 d] and uses the dose dose_by_day(schedule, n_days)[d]; the profile includes
# both endpoints (hour 0 and 24), like a cache profile.
time_resolved_profiles <- function(schedule, n_days, pkp, bp, step = 0.25) {
  if (is.character(schedule)) schedule <- parse_schedule(schedule)
  stopifnot(n_days >= 1, step > 0)
  per_day <- 24 / step
  if (abs(per_day - round(per_day)) > 1e-9) stop("step must divide 24 h")
  per_day <- as.integer(round(per_day))
  doses <- dose_by_day(schedule, n_days)
  N <- n_days * per_day + 1L
  times <- (seq_len(N) - 1L) * step
  Cu_NTX <- numeric(N); Cu_BN <- numeric(N)
  for (D in unique(doses[doses > 0])) {
    s1 <- simulate_pk(D, times, pkp)
    if (nrow(s1) != N) stop("time_resolved_profiles: unexpected single-dose grid")
    for (k in which(doses == D)) {
      sh <- (k - 1L) * per_day                 # grid shift of the dose given at hour 24 (k - 1)
      idx <- seq_len(N - sh)
      Cu_NTX[sh + idx] <- Cu_NTX[sh + idx] + s1$Cu_NTX[idx]
      Cu_BN[sh + idx] <- Cu_BN[sh + idx] + s1$Cu_BN[idx]
    }
  }
  pk <- data.frame(time = times, Cu_NTX = Cu_NTX, Cu_BN = Cu_BN)
  if (all(doses == 0)) {
    z <- numeric(N); occ <- data.frame(RO = z, R_NTX = z, R_BN = z)
  } else occ <- simulate_occupancy(pk, bp)
  lapply(seq_len(n_days), function(d) {
    ix <- ((d - 1L) * per_day + 1L):(d * per_day + 1L)
    data.frame(hour = times[ix] - 24 * (d - 1L), Cu_NTX = Cu_NTX[ix], Cu_BN = Cu_BN[ix],
               RO = occ$RO[ix], RO_NTX = occ$R_NTX[ix], RO_BN = occ$R_BN[ix])
  })
}
