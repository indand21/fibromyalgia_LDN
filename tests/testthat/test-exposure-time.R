test_that("time-resolved profiles converge to the steady-state cache", {
  bp <- scale_binding(binding_params(0.47, 2.12, 21, 2, 2, kpuu_BN = 0.1), 0.3, 0.00116)
  tr <- time_resolved_profiles("0:4.5", 150, pk_default(), bp)
  ss <- exposure_profile(4.5, pk_default(), bp, max_doses = EXPOSURE_MAX_DOSES)
  expect_equal(mean(tr[[150]]$RO), mean(ss$RO[ss$hour < 24]), tolerance = 2e-3)
  expect_lt(mean(tr[[1]]$RO), mean(tr[[28]]$RO))
  expect_length(tr, 150)
  expect_named(tr[[1]], c("hour", "Cu_NTX", "Cu_BN", "RO", "RO_NTX", "RO_BN"))
  expect_equal(range(tr[[7]]$hour), c(0, 24))
})

test_that("prof_by_day equal to the steady-state profile reproduces the cache path", {
  bp <- scale_binding(binding_params(0.47, 2.12, 21, 2, 2, kpuu_BN = 0.1), 0.3, 0.00116)
  cache <- exposure_cache(4.5, pk_default(), bp, max_doses = EXPOSURE_MAX_DOSES)
  th <- list(kout = 0.05, kpbo = 0.1, kA = 0.2, gamma = 1, Emax = 0.4)
  sch <- parse_schedule("0:4.5")
  pbd <- rep(list(cache[["4.5"]]), 30)
  expect_identical(simulate_arm("H1", th, sch, 30, cache, 0.3, prof_by_day = pbd),
                   simulate_arm("H1", th, sch, 30, cache, 0.3))
  expect_identical(simulate_arm_vec("H1", th, sch, 30, cache, c(0.2, 0.3), c(0.3, 0.5), prof_by_day = pbd),
                   simulate_arm_vec("H1", th, sch, 30, cache, c(0.2, 0.3), c(0.3, 0.5)))
  expect_error(simulate_arm("H1", th, sch, 30, cache, 0.3, prof_by_day = pbd[1:10]), "prof_by_day")
  # a different profile per day is actually used
  pb2 <- pbd; pb2[[30]] <- cache[["4.5"]]; pb2[[30]]$RO <- 0; pb2[[30]]$RO_NTX <- 0; pb2[[30]]$RO_BN <- 0
  expect_false(identical(simulate_arm("H1", th, sch, 30, cache, 0.3, prof_by_day = pb2)$rel,
                         simulate_arm("H1", th, sch, 30, cache, 0.3)$rel))
})

test_that("time-resolved PK matches the event-driven multi-dose simulation and handles dose changes", {
  p <- modifyList(pk_default(), list(fp0 = 0.8, fp_D50 = 10))
  bp <- scale_binding(binding_params(0.47, 2.12, 21, 2, 2, kpuu_BN = 0.1), 0.3, 0.00116)
  tr <- time_resolved_profiles("0:4.5", 10, p, bp)
  ref <- simulate_pk(4.5, seq(0, 240, by = 0.25), p, tau = 24, n_doses = 10)
  ref <- ref[!duplicated(ref$time), ]
  got <- do.call(rbind, lapply(1:10, function(d) transform(tr[[d]], t = hour + 24 * (d - 1))))
  i <- match(round(got$t, 6), round(ref$time, 6))
  expect_equal(got$Cu_NTX, ref$Cu_NTX[i], tolerance = 1e-5)
  expect_equal(got$Cu_BN, ref$Cu_BN[i], tolerance = 1e-5)
  # dose change: day indexing matches dose_by_day (change on start_day 3 -> days 4+ use the new dose)
  tc <- time_resolved_profiles("0:1.5;3:4.5", 6, p, bp)
  t1 <- time_resolved_profiles("0:1.5", 6, p, bp)
  expect_equal(tc[[3]], t1[[3]])
  expect_gt(max(tc[[4]]$Cu_NTX), max(t1[[4]]$Cu_NTX))
  # placebo
  z <- time_resolved_profiles("0:0", 3, p, bp)
  expect_true(all(z[[2]]$RO == 0 & z[[2]]$Cu_NTX == 0))
})
