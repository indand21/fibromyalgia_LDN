xo_pkp <- pk_default()
xo_bp <- scale_binding(binding_params(0.47, 2.12, 21, 2, 2, kpuu_BN = 0.1), 0.3, 0.00116)
xo_th <- list(kout = 0.1, kpbo = 0.1, Emax = 0.5, kA = 0.2, gamma = 1, Kd_OGFr = 0.1)
# equal condition durations so that period (time-on-study) effects cancel across the two sequences
xo_seqs <- function() list(
  pbo_first = data.frame(condition = c("placebo", "ldn"), days = c(14, 14), schedule = c("0:0", "0:1.5;7:3")),
  ldn_first = data.frame(condition = c("ldn", "placebo"), days = c(14, 14), schedule = c("0:1.5;7:3", "0:0")))

test_that("design builder offsets schedules and ends windows on the last day", {
  d <- crossover_design(list(pbo_first = data.frame(condition = c("placebo", "ldn"), days = c(28, 84),
                                                   schedule = c("0:0", "0:1.5;7:3;14:4.5"))), endpoint_window_days = 3)
  expect_equal(d$pbo_first$schedule, "0:0;28:1.5;35:3;42:4.5")
  expect_equal(d$pbo_first$periods$end_day, c(28, 112))
  expect_equal(d$pbo_first$periods$start_day, c(0, 28))
  expect_equal(d$pbo_first$n_days, 112)
  expect_equal(d$window, 3)
  expect_equal(nrow(d$assessments), 0)
})

test_that("subjects share baseline and random effects across periods", {
  d <- crossover_design(xo_seqs(), 3, assessments = data.frame(label = "wk0", day = 0, window_days = 3))
  s <- simulate_crossover("H3", xo_th, d, xo_pkp, xo_bp, 0.3, 50, 0.5, 0.5, 6, 1.5, 0.48, seed = 1)
  expect_named(s, c("subject", "sequence", "kind", "label", "day", "pain0", "pain"))
  expect_equal(length(unique(s$subject)), 100)
  expect_true(all(tapply(s$pain0, s$subject, function(x) length(unique(x))) == 1))
  expect_equal(sum(s$kind == "assessment"), 100)
  d0 <- simulate_crossover("H3", xo_th, d, xo_pkp, xo_bp, 0.3, 50, 0, 0, 6, 0, 0, seed = 1)
  for (sq in c("pbo_first", "ldn_first")) {
    x <- d0[d0$sequence == sq, ]
    for (lab in unique(x$label)) expect_equal(length(unique(round(x$pain[x$label == lab], 10))), 1)
  }
  # assessment at day 0 is baseline pain (no noise when sd_res = 0)
  expect_equal(d0$pain[d0$kind == "assessment"], d0$pain0[d0$kind == "assessment"])
})

test_that("H0 within-subject contrast is centred on zero with balanced sequences", {
  d <- crossover_design(xo_seqs(), 3)
  s <- simulate_crossover("H0", xo_th, d, xo_pkp, xo_bp, 0.3, 2000, 0.5, 0, 6, 1.5, 0.48, seed = 2)
  cc <- crossover_contrasts(s)
  expect_equal(length(cc$within), 4000)
  expect_lt(abs(cc$mean_diff), 0.1)
})

test_that("precomputed profiles reproduce the simulation exactly and are refused when they do not fit (R15)", {
  d <- crossover_design(xo_seqs(), 3, assessments = data.frame(label = c("a", "b"), day = c(0, 21), window_days = 3))
  pr <- crossover_profiles(d, xo_pkp, xo_bp)
  expect_setequal(names(pr), paste(c(d$pbo_first$schedule, d$ldn_first$schedule), 28, sep = "|"))
  run <- function(...) simulate_crossover("H3", xo_th, d, xo_pkp, xo_bp, 0.3, 40, 0.5, 0.5, 6, 1.5, 0.48, seed = 9, ...)
  expect_identical(run(profiles = pr), run())                       # same seed: byte-identical with or without
  other_bp <- utils::modifyList(xo_bp, list(Kd_NTX = 2 * xo_bp$Kd_NTX))
  expect_error(simulate_crossover("H3", xo_th, d, xo_pkp, other_bp, 0.3, 40, 0.5, 0.5, 6, 1.5, 0.48, seed = 9, profiles = pr),
               "other PK or binding parameters")
  partial <- pr; partial[[2]] <- NULL                               # keeps the parameter attributes
  expect_error(run(profiles = partial), "no entry for")             # a schedule of the design is missing
})

test_that("an active H3 lowers pain on LDN (negative contrast)", {
  d <- crossover_design(xo_seqs(), 3, assessments = data.frame(label = c("a", "b"), day = c(0, 21), window_days = 3))
  s <- simulate_crossover("H3", xo_th, d, xo_pkp, xo_bp, 0.3, 200, 0.3, 0.3, 6, 1.5, 0.48, seed = 3)
  cc <- crossover_contrasts(s)
  expect_lt(cc$mean_diff, 0)
  expect_lt(cc$median_diff, 0)
  expect_equal(nrow(cc$between), 2)
  expect_true(all(c("label", "day", "diff") %in% names(cc$between)))
})
