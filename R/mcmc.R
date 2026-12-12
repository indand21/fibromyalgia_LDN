# Adaptive Metropolis (Haario, Saksman & Tamminen 2001, Bernoulli 7:223).
am_sample <- function(logpost, init, n_iter = 20000, n_burn = 10000, seed = 1, adapt_start = 1000) {
  set.seed(seed)
  d <- length(init); x <- init; lp <- logpost(x)
  if (!is.finite(lp)) stop("log posterior not finite at init")
  draws <- matrix(NA_real_, n_iter, d, dimnames = list(NULL, names(init)))
  mu <- x; C <- matrix(0, d, d); prop_cov <- diag(0.01, d); sc <- 2.38^2 / d; acc <- 0
  for (i in seq_len(n_iter)) {
    L <- t(chol(sc * prop_cov + diag(1e-6, d)))
    y <- x + drop(L %*% stats::rnorm(d)); names(y) <- names(init)
    lpy <- logpost(y)
    if (is.finite(lpy) && log(stats::runif(1)) < lpy - lp) { x <- y; lp <- lpy; acc <- acc + 1 }
    draws[i, ] <- x
    delta <- x - mu; mu <- mu + delta / i; C <- C + tcrossprod(delta, x - mu)
    if (i >= adapt_start) prop_cov <- C / (i - 1)
  }
  list(draws = draws[(n_burn + 1):n_iter, , drop = FALSE], accept = acc / n_iter)
}

# ONE chain, seeded per CHAIN (not per worker): its jitter comes from seed + k and its sampler from seed + 100 * k,
# both under an explicitly installed Mersenne-Twister / Inversion / Rejection stream whose state is restored afterwards. A chain therefore
# depends only on (seed, k) -- not on which worker ran it, how many workers there were, or what the ambient RNG
# state and kind happened to be. That is what makes the parallel fit of script 04 bit-identical to the sequential one
# (a per-worker L'Ecuyer stream could not be: results would then depend on the worker count and task scheduling).
run_chain <- function(logpost, init, n_iter, n_burn, seed, k, jitter = 0.5) {
  with_mt_seed(seed + k, {
    x0 <- init + stats::rnorm(length(init), 0, jitter)
    while (!is.finite(logpost(x0))) x0 <- init + stats::rnorm(length(init), 0, jitter / 2)
    am_sample(logpost, x0, n_iter, n_burn, seed = seed + 100 * k)
  })
}

combine_chains <- function(chains) {
  n_chains <- length(chains)
  arr <- simplify2array(lapply(chains, `[[`, "draws"))          # iter x par x chain
  arr <- aperm(arr, c(1, 3, 2))                                 # iter x chain x par
  dr <- posterior::as_draws_array(arr)
  # plain numeric matrix (not draws_matrix) so that draws[i, ] is a named numeric vector and par[["mu_p"]] works
  list(draws = do.call(rbind, lapply(chains, `[[`, "draws")),
       summary = as.data.frame(posterior::summarise_draws(dr, "mean", "sd", ~quantile(.x, c(0.025, 0.5, 0.975)), "rhat", "ess_bulk")),
       accept = vapply(chains, `[[`, 0, "accept"),
       chain = rep(seq_len(n_chains), times = vapply(chains, function(ch) nrow(ch$draws), 0L)))
}

# map_chains lets a caller run the independent chains in parallel (for example
# `function(X, FUN) parallel::parLapply(cl, X, FUN)`); the result is identical to the sequential default.
run_chains <- function(logpost, init, n_chains = 4, n_iter = 20000, n_burn = 10000, seed = 2026, jitter = 0.5,
                       map_chains = lapply) {
  # Force every argument BEFORE the closure goes to map_chains: an unforced promise points at the caller's
  # environment (often the global one), which a PSOCK worker does not have (R2 fix round 1, Minor 1).
  force(logpost); force(init); force(n_iter); force(n_burn); force(seed); force(jitter)
  combine_chains(map_chains(seq_len(n_chains),
                            function(k) run_chain(logpost, init, n_iter, n_burn, seed, k, jitter)))
}

# ---- The convergence gate of script 04, and its chain-extension rule (R5 run, ruling R29) ----
# A posterior summary row (posterior::summarise_draws: rhat, ess_bulk) fails the gate when rhat > 1.05, ess_bulk < 400 or
# either is NA. Script 04 freezes nothing unless every row of every hypothesis passes.
MCMC_GATE_MAX_RHAT <- 1.05
MCMC_GATE_MIN_ESS <- 400
mcmc_gate_fails <- function(summary)
  is.na(summary$rhat) | is.na(summary$ess_bulk) | summary$rhat > MCMC_GATE_MAX_RHAT | summary$ess_bulk < MCMC_GATE_MIN_ESS

# Extension rule: a hypothesis whose chains fail the gate has ALL its chains re-run at factor x n_iter (burn-in factor x
# n_burn, so half the chain is still discarded), with the same per-chain seeds, so the longer chain repeats the original
# trajectory and continues it. Factors are of the ORIGINAL length and are tried in turn until the hypothesis passes. The
# adaptive Metropolis sampler can stall for thousands of iterations where the placebo heterogeneity tau approaches 0 (a
# funnel), which is what a longer chain averages out. Hypotheses that pass are never re-run, so a fit that passes first
# time is exactly the fit without this rule.
MCMC_EXTEND_FACTORS <- c(2, 4)

# min / max over the finite values: an NA ess_bulk or rhat is what makes a row fail the gate, so the record's summaries of
# the failing rows must not turn NA because of it (NA only when no failing row has a value).
na_min <- function(x) if (any(!is.na(x))) min(x, na.rm = TRUE) else NA_real_
na_max <- function(x) if (any(!is.na(x))) max(x, na.rm = TRUE) else NA_real_

# chains: the per-chain results (run_chain()) in the row order of `tasks` (columns h and k, one row per chain);
# run_tasks(task_list) runs a list of tasks (list(h, k, n_iter, n_burn)) and returns their chains in that order.
# Returns list(chains, record): record is NULL when nothing was re-run, else one row per hypothesis and factor tried.
extend_failing_chains <- function(chains, tasks, run_tasks, n_iter, n_burn, factors = MCMC_EXTEND_FACTORS) {
  if (length(chains) != nrow(tasks)) stop("extend_failing_chains: one chain per task row is needed", call. = FALSE)
  failing <- function(h) { s <- combine_chains(chains[tasks$h == h])$summary; s[mcmc_gate_fails(s), , drop = FALSE] }
  rows <- list()
  for (fct in factors) {
    bad <- Filter(function(h) nrow(failing(h)) > 0, unique(tasks$h))
    if (!length(bad)) break
    before <- lapply(stats::setNames(bad, bad), failing)
    idx <- which(tasks$h %in% bad)
    tl <- lapply(idx, function(i) list(h = tasks$h[i], k = tasks$k[i], n_iter = n_iter * fct, n_burn = n_burn * fct))
    t0 <- Sys.time()
    new <- run_tasks(tl)
    if (length(new) != length(idx)) stop("extend_failing_chains: run_tasks returned ", length(new), " chains for ", length(idx), " tasks", call. = FALSE)
    chains[idx] <- new
    mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    rows[[length(rows) + 1L]] <- do.call(rbind, lapply(bad, function(h) data.frame(
      hypothesis = h, factor = fct, n_iter = n_iter * fct, n_burn = n_burn * fct,
      failing_before = paste(before[[h]]$variable, collapse = "; "),
      min_ess_bulk_before = na_min(before[[h]]$ess_bulk), max_rhat_before = na_max(before[[h]]$rhat),
      passes_after = nrow(failing(h)) == 0, minutes = mins, stringsAsFactors = FALSE)))
  }
  list(chains = chains, record = if (length(rows)) do.call(rbind, rows) else NULL)
}
