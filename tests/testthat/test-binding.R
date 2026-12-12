const_pk <- function(c_ntx, c_bn, tmax = 200) data.frame(time = seq(0, tmax, 0.5), Cu_NTX = c_ntx, Cu_BN = c_bn)

test_that("single ligand at C = Kd reaches 50% occupancy", {
  bp <- binding_params(Kd_NTX = 0.5, Kd_BN = 5, koff_NTX = 2, koff_BN = 2, keq = 5)
  o <- simulate_occupancy(const_pk(0.5, 0), bp)
  expect_equal(tail(o$RO, 1), 0.5, tolerance = 1e-3)
})

test_that("two competing ligands reach the analytic equilibrium", {
  bp <- binding_params(0.5, 5, 2, 2, 5)
  o <- simulate_occupancy(const_pk(0.3, 4), bp)
  expect_equal(tail(o$RO, 1), equilibrium_occupancy(0.3, 4, 0.5, 5), tolerance = 1e-3)
})

test_that("occupancy is bounded in [0, 1]", {
  bp <- binding_params(0.5, 5, 2, 2, 5)
  o <- simulate_occupancy(const_pk(1e4, 1e4), bp)
  expect_true(all(o$RO >= -1e-9 & o$RO <= 1 + 1e-9))
})

test_that("kpuu_BN = 1 reproduces the default binding exactly", {
  bp1 <- binding_params(0.47, 2.12, 21, 2, 2)
  bp2 <- binding_params(0.47, 2.12, 21, 2, 2, kpuu_BN = 1)
  pk <- simulate_pk(4.5, seq(0, 72, 0.25), pk_default(), 24, 3)
  expect_identical(simulate_occupancy(pk, bp1)$RO, simulate_occupancy(pk, bp2)$RO)
})
test_that("kpuu_BN = 0 keeps metabolite binding at zero", {
  pk <- simulate_pk(4.5, seq(0, 72, 0.25), pk_default(), 24, 3)
  o <- simulate_occupancy(pk, binding_params(0.47, 2.12, 21, 2, 2, kpuu_BN = 0))
  expect_lt(max(abs(o$R_BN)), 1e-12)
})
test_that("brain BN equilibrates to kpuu times plasma", {
  pk <- data.frame(time = seq(0, 48, 0.25), Cu_NTX = 0, Cu_BN = 10)
  o <- simulate_occupancy(pk, binding_params(0.47, 2.12, 21, 2, 2, kpuu_BN = 0.1))
  expect_equal(tail(o$Cb_BN, 1), 1, tolerance = 1e-3)
})
test_that("equilibrium_occupancy scales BN by kpuu", {
  expect_equal(equilibrium_occupancy(0, 10, 1, 1, kpuu_BN = 0.1), 0.5)
})
test_that("scale_binding preserves kpuu_BN and accepts an override", {
  bp <- binding_params(0.47, 2.12, 21, 2, 2, kpuu_BN = 0.1)
  expect_equal(scale_binding(bp, 2, 0.5)$kpuu_BN, 0.1)
  expect_equal(scale_binding(bp, 2, 0.5, kpuu_BN = 0.3)$kpuu_BN, 0.3)
  bp_old <- bp; bp_old$kpuu_BN <- NULL
  expect_equal(scale_binding(bp_old)$kpuu_BN, 1)
})
