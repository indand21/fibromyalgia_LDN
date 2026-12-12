# Task 15a: the stacked per-day profile summaries of simulate_arm_vec() (stack_profiles(), attached by crossover_profiles()) must
# reproduce the plain-list path (one profile_means() per day) BIT FOR BIT: identical(), never all.equal().
sp_pkp <- pk_default()
sp_bp <- scale_binding(binding_params(0.47, 2.12, 21, 2, 2, kpuu_BN = 0.1), 0.3, 0.00116)
# The real designs: Younger 2013 (placebo 28 days, LDN 4.5 mg 84 days, both orders) and Bested (21-day periods, 14-day washout).
sp_younger <- younger2013_crossover_design(data.frame(trial = "younger2013", arm = c("placebo", "ldn_4.5mg"),
                                                      schedule = c("0:0", "0:4.5"), day = c(28, 84), outcome = "pct_reduction"))
sp_bested <- bested_design(data.frame(period_days = 21, washout_days = 14, endpoint_window_days = 3, schedule = "0:4.5"))
.sp <- new.env()
sp_profiles <- function(which) {                     # computed once for the file
  if (is.null(.sp[[which]])) .sp[[which]] <- crossover_profiles(if (which == "younger") sp_younger else sp_bested, sp_pkp, sp_bp)
  .sp[[which]]
}
sp_plain <- function(p) { attr(p, "stacked") <- NULL; p }   # the same profiles as a plain list: the per-day fallback path
sp_seqs <- function(design) setdiff(names(design), c("window", "assessments"))

test_that("crossover_profiles() stacks every sequence's profiles once (RO and Cu_NTX over hour < max(hour))", {
  for (which in c("younger", "bested")) {
    pr <- sp_profiles(which); design <- if (which == "younger") sp_younger else sp_bested
    for (sq in sp_seqs(design)) {
      p <- pr[[crossover_profile_key(design[[sq]]$schedule, design[[sq]]$n_days)]]
      st <- attr(p, "stacked")
      expect_false(is.null(st))
      expect_equal(dim(st$RO), c(96L, design[[sq]]$n_days))            # 0.25 h grid: 96 points in [0, 24)
      w <- p[[7]]$hour < max(p[[7]]$hour)
      expect_identical(st$RO[, 7], p[[7]]$RO[w])
      expect_identical(st$Cu_NTX[, 7], p[[7]]$Cu_NTX[w])
    }
  }
  expect_identical(attr(sp_profiles("younger"), "pkp"), sp_pkp)            # the R15 parameter attributes are kept
  expect_identical(attr(sp_profiles("younger"), "bp"), sp_bp)
})

test_that("stacked and plain-list paths are identical: H0-H3, gamma != 1, finite and Inf IC50/Kd, both designs, random thetas", {
  ths <- with_mt_seed(1515, replicate(4, list(kout = exp(stats::rnorm(1, log(0.1), 0.7)), kpbo = exp(stats::rnorm(1, log(0.1), 0.5)),
                                               kA = exp(stats::rnorm(1, log(0.1), 1)), gamma = exp(stats::rnorm(1, 0, 0.7)),
                                               IC50_TLR4 = 10^stats::rnorm(1, 0, 1), Kd_OGFr = 10^stats::rnorm(1, -1, 1)),
                                      simplify = FALSE))
  ths[[1]]$gamma <- 1; ths[[2]]$gamma <- 2.3
  ths[[3]]$IC50_TLR4 <- Inf; ths[[3]]$Kd_OGFr <- Inf                 # Inf wherever the hypothesis does not need the constant
  ths[[4]]$IC50_TLR4 <- NA; ths[[4]]$Kd_OGFr <- NULL                 # unused constants given as NA / absent (theta_or())
  pm <- c(0.05, 0.2, 0.45); em <- c(0, 0.37, 1)
  n_checked <- 0L
  for (which in c("younger", "bested")) {
    design <- if (which == "younger") sp_younger else sp_bested
    for (sq in sp_seqs(design)) {
      ds <- design[[sq]]; p <- sp_profiles(which)[[crossover_profile_key(ds$schedule, ds$n_days)]]
      expect_false(is.null(attr(p, "stacked")))
      sch <- parse_schedule(ds$schedule)
      for (h in c("H0", "H1", "H2", "H3")) for (th in ths) {
        if (h == "H2" && !isTRUE(is.finite(th$IC50_TLR4))) th$IC50_TLR4 <- 0.7    # the hypothesis's own constant must be finite
        if (h == "H3" && !isTRUE(is.finite(th$Kd_OGFr))) th$Kd_OGFr <- 0.03
        for (nd in c(ds$n_days, 30L)) {                                # also fewer days than profiles (as virtual.R does)
          expect_identical(simulate_arm_vec(h, th, sch, nd, list(), pm, em, p),
                           simulate_arm_vec(h, th, sch, nd, list(), pm, em, sp_plain(p)))
          n_checked <- n_checked + 1L
        }
      }
    }
  }
  expect_equal(n_checked, 2L * 2L * 4L * 4L * 2L)
})

test_that("daily_inh() reads only the DAILY_INH_FIELDS the stacked path computes", {
  full <- list(mRO = 0.6, free_term = 0.3, tlr4 = 0.2, ogfr = 0.4)
  th <- list(kA = 0.3)
  for (h in c("H0", "H1", "H2", "H3"))
    expect_identical(daily_inh(h, th, full[DAILY_INH_FIELDS[[h]]], c(0.1, 0.2), c(0.5, 1)),
                     daily_inh(h, th, full, c(0.1, 0.2), c(0.5, 1)))
})

test_that("the crossover consumers give identical results with stacked and plain profiles", {
  pr <- sp_profiles("younger"); plain <- structure(lapply(pr, sp_plain), pkp = sp_pkp, bp = sp_bp)
  fx <- list(IC50_TLR4 = 1000, Kd_OGFr = NA)
  for (h in c("H0", "H1", "H2", "H3")) {
    p <- init_par(h, "younger2013")
    if (h != "H0") p[["logit_Emax"]] <- logit(0.6)
    if (h == "H1") { p[["log_kA"]] <- log(0.07); p[["log_gamma"]] <- log(1.7) }
    if (h == "H3") p[["log10_Kd_OGFr"]] <- -1.3
    expect_identical(younger2013_crossover_endpoints(p, h, fx, sp_younger, pr),
                     younger2013_crossover_endpoints(p, h, fx, sp_younger, plain))
  }
  bpr <- sp_profiles("bested"); bplain <- structure(lapply(bpr, sp_plain), pkp = sp_pkp, bp = sp_bp)
  th3 <- list(kout = 0.1, kpbo = 0.1, Emax = 0.5, Kd_OGFr = 0.1)
  run <- function(prof) simulate_crossover("H3", th3, sp_bested, sp_pkp, sp_bp, 0.3, 30, 0.5, 0.3, 5.6, 1.5, 0.48, seed = 4,
                                           profiles = prof)
  expect_identical(run(bpr), run(bplain))
  expect_identical(run(bpr), run(NULL))                              # profiles computed inside the call
})

test_that("the plain-list fallback and the cache path are unchanged", {
  p <- sp_plain(sp_profiles("bested")[[1]])
  th <- list(kout = 0.2, kpbo = 0.1, kA = 0.3, gamma = 1.4, Emax = 0.5)
  # the plain list runs one profile_means() per day, exactly as before Task 15a
  pmd <- lapply(p, profile_means, gamma = 1.4, IC50_TLR4 = Inf, Kd_OGFr = Inf)
  S <- 1; A <- 0; rel <- 1
  for (d in seq_along(p)) { A <- A + (1 - exp(-th$kA)) * (pmd[[d]]$mRO - A)
                            tg <- 1 - pmin(th$Emax * A * pmd[[d]]$free_term, 0.999); S <- tg + (S - tg) * exp(-th$kout)
                            rel <- c(rel, S) }
  got <- simulate_arm_vec("H1", th, parse_schedule("0:4.5"), length(p), list(), 0, th$Emax, p)[, 1]
  expect_identical(got, rel)
  # stack_profiles() leaves a list it cannot stack (unequal interval lengths) as a plain list
  ragged <- list(data.frame(hour = 0:24, RO = 0.3, Cu_NTX = 1), data.frame(hour = seq(0, 24, 0.5), RO = 0.3, Cu_NTX = 1))
  expect_null(attr(stack_profiles(ragged), "stacked"))
  expect_identical(stack_profiles(ragged), ragged)
  int_ro <- rep(list(data.frame(hour = 0:24, RO = 0L, Cu_NTX = 1)), 3)       # integer RO: mean() would differ, so not stacked
  expect_null(attr(stack_profiles(int_ro), "stacked"))
  # prof_by_day = NULL (the steady-state cache) does not touch the stacked code
  cache <- list("0" = data.frame(hour = 0:24, Cu_NTX = 0, Cu_BN = 0, RO = 0), "4.5" = data.frame(hour = 0:24, Cu_NTX = 1, Cu_BN = 0, RO = 0.4))
  pbd <- stack_profiles(rep(list(cache[["4.5"]]), 30))
  expect_false(is.null(attr(pbd, "stacked")))
  expect_identical(simulate_arm_vec("H1", th, parse_schedule("0:4.5"), 30, cache, c(0.1, 0.2), c(0.4, 0.5)),
                   simulate_arm_vec("H1", th, parse_schedule("0:4.5"), 30, cache, c(0.1, 0.2), c(0.4, 0.5), pbd))
})

test_that("a stacked form paired with changed profiles is refused; subsetting drops it (fallback)", {
  p <- sp_profiles("bested")[[1]]
  th <- list(kout = 0.2, kpbo = 0.1, kA = 0.3, gamma = 1.4, Emax = 0.5)
  sim <- function(x, nd = 56) simulate_arm_vec("H1", th, parse_schedule("0:4.5"), nd, list(), 0.2, 0.5, x)
  changed <- p; changed[[5]]$RO <- 0                                   # `[[<-` keeps the list's attributes
  expect_false(is.null(attr(changed, "stacked")))
  expect_error(sim(changed), "stacked")
  swapped <- p; swapped[[5]] <- p[[6]]
  expect_error(sim(swapped), "stacked")
  cu <- p; cu[[40]]$Cu_NTX <- cu[[40]]$Cu_NTX * 2
  expect_error(simulate_arm_vec("H3", list(kout = 0.2, kpbo = 0.1, Kd_OGFr = 0.1), parse_schedule("0:4.5"), 56, list(), 0.2, 0.5, cu),
               "stacked")
  hr <- p; hr[[3]]$hour <- hr[[3]]$hour + 0                            # same values in a new vector: still accepted
  expect_identical(sim(hr), sim(p))
  same <- p; same[[5]] <- p[[5]]                                       # the same profile put back: accepted
  expect_identical(sim(same), sim(p))
  sub <- p[1:20]                                                       # `[` drops the attribute: plain-list fallback
  expect_null(attr(sub, "stacked"))
  expect_identical(sim(sub, 20), sim(p, 20))
})
