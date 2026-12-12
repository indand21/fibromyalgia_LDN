test_that("adaptive Metropolis recovers a correlated Gaussian", {
  S <- matrix(c(1, 0.8, 0.8, 1), 2); Si <- solve(S)
  lp <- function(x) -0.5 * drop(t(x - c(1, -2)) %*% Si %*% (x - c(1, -2)))
  r <- am_sample(lp, c(a = 0, b = 0), n_iter = 30000, n_burn = 5000, seed = 1)
  expect_equal(unname(colMeans(r$draws)), c(1, -2), tolerance = 0.1)
  expect_equal(unname(apply(r$draws, 2, sd)), c(1, 1), tolerance = 0.1)
  expect_gt(r$accept, 0.1); expect_lt(r$accept, 0.6)
})

test_that("run_chains reports rhat and ess", {
  lp <- function(x) -0.5 * sum(x^2)
  r <- run_chains(lp, c(a = 0), n_chains = 4, n_iter = 6000, n_burn = 2000)
  expect_true(all(c("rhat", "ess_bulk") %in% names(r$summary)))
  expect_lt(max(r$summary$rhat), 1.05)
})

test_that("run_chains returns a chain id per draw row", {
  r <- run_chains(function(x) -0.5 * sum(x^2), c(a = 0), n_chains = 3, n_iter = 500, n_burn = 100)
  expect_equal(length(r$chain), nrow(r$draws)); expect_equal(sort(unique(r$chain)), 1:3)
})

# ---- R2 item 5: chains are seeded PER CHAIN, so a parallel fit reproduces the sequential one exactly ----
test_that("run_chain depends only on the seed and the chain index, not on the ambient RNG state or kind", {
  lp <- function(x) -0.5 * sum(x^2)
  a <- run_chain(lp, c(a = 0), n_iter = 400, n_burn = 100, seed = 2026, k = 2)
  set.seed(999); invisible(stats::runif(37))
  b <- run_chain(lp, c(a = 0), n_iter = 400, n_burn = 100, seed = 2026, k = 2)
  set.seed(5, kind = "L'Ecuyer-CMRG")
  c3 <- run_chain(lp, c(a = 0), n_iter = 400, n_burn = 100, seed = 2026, k = 2)
  set.seed(1, kind = "Mersenne-Twister")
  expect_identical(a$draws, b$draws); expect_identical(a$draws, c3$draws)
  d <- run_chain(lp, c(a = 0), n_iter = 400, n_burn = 100, seed = 2026, k = 3)
  expect_false(identical(a$draws, d$draws))
})

test_that("run_chains with a parallel mapper is identical to the sequential run", {
  lp <- function(x) -0.5 * sum(x^2)
  seq_fit <- run_chains(lp, c(a = 0, b = 0), n_chains = 4, n_iter = 600, n_burn = 200)
  root <- normalizePath(file.path("..", ".."), winslash = "/")
  par_fit <- with_cluster(2, function(cl) run_chains(lp, c(a = 0, b = 0), n_chains = 4, n_iter = 600, n_burn = 200,
                            map_chains = function(X, FUN) parallel::parLapply(cl, X, FUN)), root = root)
  expect_identical(seq_fit$draws, par_fit$draws)
  expect_identical(seq_fit$accept, par_fit$accept)
  expect_identical(seq_fit$chain, par_fit$chain)
})

test_that("combine_chains assembles a chain id per draw and a posterior summary", {
  lp <- function(x) -0.5 * sum(x^2)
  ch <- lapply(1:3, function(k) run_chain(lp, c(a = 0), n_iter = 400, n_burn = 100, seed = 7, k = k))
  f <- combine_chains(ch)
  expect_equal(nrow(f$draws), 3 * 300)
  expect_equal(sort(unique(f$chain)), 1:3)
  expect_true(all(c("rhat", "ess_bulk") %in% names(f$summary)))
})

# ---- R2 fix round 1, Minor 1: arguments given as VARIABLES must reach the workers ----
# A promise for an argument whose expression is a global variable points at the caller's global environment, which
# a PSOCK worker does not have; run_chains() must force its arguments before handing the closure to map_chains.
test_that("run_chains with a parallel mapper works when its arguments are global variables", {
  root <- normalizePath(file.path("..", ".."), winslash = "/")
  assign("r2fx_lp", function(x) -0.5 * sum(x^2), envir = globalenv())
  assign("r2fx_init", c(a = 0, b = 0), envir = globalenv())
  assign("r2fx_n", 300L, envir = globalenv())
  on.exit(rm(list = c("r2fx_lp", "r2fx_init", "r2fx_n"), envir = globalenv()), add = TRUE)
  seq_fit <- eval(quote(run_chains(r2fx_lp, r2fx_init, n_chains = 2, n_iter = r2fx_n, n_burn = 100)), globalenv())
  par_fit <- with_cluster(2, function(cl) {
    mapper <- function(X, FUN) parallel::parLapply(cl, X, FUN)
    eval(substitute(run_chains(r2fx_lp, r2fx_init, n_chains = 2, n_iter = r2fx_n, n_burn = 100, map_chains = M),
                    list(M = mapper)), globalenv())
  }, root = root)
  expect_identical(seq_fit$draws, par_fit$draws)
})

# ---- R2 fix round 1, Minor 2: the seed pins the normal and sample kinds too ----
test_that("run_chain is identical whatever normal.kind and sample.kind are in force", {
  lp <- function(x) -0.5 * sum(x^2)
  a <- run_chain(lp, c(a = 0), n_iter = 300, n_burn = 100, seed = 2026, k = 1)
  old <- RNGkind()
  RNGkind(normal.kind = "Box-Muller"); suppressWarnings(RNGkind(sample.kind = "Rounding"))
  b <- suppressWarnings(run_chain(lp, c(a = 0), n_iter = 300, n_burn = 100, seed = 2026, k = 1))  # restoring "Rounding" warns
  expect_identical(RNGkind()[2:3], c("Box-Muller", "Rounding"))     # the caller's kinds are restored
  suppressWarnings(do.call(RNGkind, as.list(old))); set.seed(1)
  expect_identical(a$draws, b$draws)
})

# ---- R5 run, ruling R29: the convergence gate as a function, and the chain-extension rule of script 04 ----
test_that("mcmc_gate_fails flags rhat > 1.05, ess_bulk < 400 and NA, and nothing else", {
  s <- data.frame(variable = c("ok", "rhat", "ess", "na_rhat", "na_ess", "edge"),
                  rhat = c(1.01, 1.06, 1.00, NA, 1.00, 1.05), ess_bulk = c(900, 900, 399, 900, NA, 400))
  expect_equal(mcmc_gate_fails(s), c(FALSE, TRUE, TRUE, TRUE, TRUE, FALSE))
  expect_equal(c(MCMC_GATE_MAX_RHAT, MCMC_GATE_MIN_ESS), c(1.05, 400))
})

test_that("a longer chain with the same seed repeats the shorter chain's trajectory before continuing it", {
  lp <- function(x) -0.5 * sum(x^2)
  a <- run_chain(lp, c(a = 0, b = 0), n_iter = 400, n_burn = 0, seed = 2026, k = 3)
  b <- run_chain(lp, c(a = 0, b = 0), n_iter = 800, n_burn = 0, seed = 2026, k = 3)
  expect_identical(b$draws[1:400, ], a$draws)
})

# Fake chains: a "good" chain is white noise; a "stuck" chain sits far from the others (rhat >> 1.05).
fake_chain <- function(seed, shift = 0, n = 2000) {
  set.seed(seed); list(draws = matrix(stats::rnorm(n) + shift, n, 1, dimnames = list(NULL, "x")), accept = 0.2)
}
ext_tasks <- data.frame(h = rep(c("H0", "H1"), each = 2), k = c(1, 2, 1, 2), stringsAsFactors = FALSE)

test_that("extend_failing_chains changes nothing and runs nothing when every hypothesis passes the gate", {
  ch <- lapply(1:4, fake_chain)
  calls <- 0L
  r <- extend_failing_chains(ch, ext_tasks, function(tl) { calls <<- calls + 1L; stop("must not run") }, n_iter = 100, n_burn = 50)
  expect_identical(r$chains, ch); expect_null(r$record); expect_equal(calls, 0L)
})

test_that("extend_failing_chains re-runs only the failing hypothesis's chains, at factor x n_iter and n_burn, and records it", {
  ch <- list(fake_chain(1), fake_chain(2), fake_chain(3), fake_chain(4, shift = 5))   # H1 chain 2 stuck
  seen <- list()
  run <- function(tl) { seen[[length(seen) + 1L]] <<- tl; lapply(seq_along(tl), function(i) fake_chain(100 + i)) }
  r <- extend_failing_chains(ch, ext_tasks, run, n_iter = 100, n_burn = 50, factors = c(2, 4))
  expect_length(seen, 1L)                                                     # passed after the first extension
  expect_equal(vapply(seen[[1]], `[[`, "", "h"), c("H1", "H1"))
  expect_equal(vapply(seen[[1]], function(t) as.integer(t$k), 0L), c(1L, 2L))
  expect_equal(vapply(seen[[1]], `[[`, 0, "n_iter"), c(200, 200)); expect_equal(vapply(seen[[1]], `[[`, 0, "n_burn"), c(100, 100))
  expect_identical(r$chains[1:2], ch[1:2])                                     # H0 untouched
  expect_identical(r$chains[[3]], fake_chain(101)); expect_identical(r$chains[[4]], fake_chain(102))
  expect_equal(nrow(r$record), 1L)
  expect_equal(r$record$hypothesis, "H1"); expect_equal(r$record$factor, 2); expect_equal(r$record$n_iter, 200)
  expect_equal(r$record$n_burn, 100); expect_equal(r$record$failing_before, "x"); expect_true(r$record$passes_after)
  expect_gt(r$record$max_rhat_before, 1.05)
})

# R29 parked Minor 2: an NA ess_bulk or rhat makes a row fail; the record's min / max must not turn NA because of it.
test_that("the extension record summarizes the failing rows over their finite values (an NA row does not make it NA)", {
  two_par <- function(seed, shift = 0, const_y = FALSE, n = 2000) { set.seed(seed)
    list(draws = cbind(x = stats::rnorm(n) + shift, y = if (const_y) rep(1, n) else stats::rnorm(n)), accept = 0.2) }
  # H1: chain 2 stuck on x (rhat >> 1.05) and y constant in both chains (rhat and ess_bulk NA): two failing rows
  ch <- list(two_par(1), two_par(2), two_par(3, const_y = TRUE), two_par(4, shift = 5, const_y = TRUE))
  s <- combine_chains(ch[3:4])$summary
  expect_true(is.na(s$rhat[s$variable == "y"]) && is.na(s$ess_bulk[s$variable == "y"]))
  r <- extend_failing_chains(ch, ext_tasks, function(tl) lapply(seq_along(tl), function(i) two_par(200 + i)), n_iter = 100, n_burn = 50)
  expect_equal(r$record$failing_before, "x; y")
  expect_true(is.finite(r$record$min_ess_bulk_before)); expect_true(is.finite(r$record$max_rhat_before))
  expect_equal(r$record$min_ess_bulk_before, s$ess_bulk[s$variable == "x"])
  expect_equal(r$record$max_rhat_before, s$rhat[s$variable == "x"])
  expect_true(r$record$passes_after)
  expect_identical(na_min(c(NA, 3, 1)), 1); expect_identical(na_max(c(NA, 3, 1)), 3)
  expect_identical(na_min(c(NA_real_, NA_real_)), NA_real_); expect_identical(na_max(NA_real_), NA_real_)   # no value: NA, no warning
})

# R29 parked Minor 1: a stale mcmc_extension.csv from an earlier run never survives a rerun of script 04.
test_that("script 04 deletes mcmc_extension.csv before the extension rule runs, and writes it only when the rule ran", {
  s <- readLines(file.path("..", "..", "scripts", "04_fit_hypotheses.R"))
  first <- function(p) which(grepl(p, s, fixed = TRUE))[1]
  expect_true(is.finite(first('unlink("output/results/mcmc_extension.csv")')))
  expect_lt(first('unlink("output/results/mcmc_extension.csv")'), first("ext <- extend_failing_chains("))
  expect_lt(first("ext <- extend_failing_chains("), first('write.csv(ext$record, "output/results/mcmc_extension.csv"'))
  expect_match(s[first('write.csv(ext$record, "output/results/mcmc_extension.csv"') - 1L], "if (!is.null(ext$record)) {", fixed = TRUE)
})

test_that("extend_failing_chains tries each factor in turn and reports a hypothesis that still fails", {
  ch <- list(fake_chain(1), fake_chain(2), fake_chain(3), fake_chain(4, shift = 5))
  seen <- list()
  run <- function(tl) { seen[[length(seen) + 1L]] <<- tl; list(fake_chain(7), fake_chain(8, shift = 5)) }   # never mixes
  r <- extend_failing_chains(ch, ext_tasks, run, n_iter = 100, n_burn = 50, factors = c(2, 4))
  expect_length(seen, 2L)
  expect_equal(vapply(seen[[2]], `[[`, 0, "n_iter"), c(400, 400))           # factors are of the ORIGINAL length
  expect_equal(r$record$factor, c(2, 4)); expect_equal(r$record$passes_after, c(FALSE, FALSE))
  expect_true(any(mcmc_gate_fails(combine_chains(r$chains[3:4])$summary)))   # script 04's gate still stops on it
})
