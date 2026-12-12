# Tests run from tests/testthat, so point the project root at model_v5 for the default options path.
withr::local_options(v5.root = normalizePath(file.path("..", ".."), winslash = "/"))

test_that("read_model_options parses the grid and reference", {
  o <- read_model_options()
  expect_equal(o$kpuu_bn_grid, c(1, 0.3, 0.1, 0.03, 0)); expect_equal(o$kpuu_bn_reference, 0.1)
  # Ruling R6: the window mimics the experiment's test times (1 and 2 h after the infusion start);
  # the pre-stated 0.5-6 h placeholder is kept as a sensitivity
  expect_equal(o$central_exclusion_window_h, c(1, 2))
  expect_equal(o$central_exclusion_window_h_sensitivity, c(0.5, 6))
})

test_that("model_options.csv labels the abstract-only and patent-derived central-exclusion rows", {
  mo <- read_dataset(file.path(v5_root(), "data", "params", "model_options.csv"))
  v <- stats::setNames(mo$verified, mo$key)
  expect_equal(unname(v[c("central_exclusion_dose_mg", "central_exclusion_infusion_h")]), c("abstract", "abstract"))
  expect_equal(unname(v["central_exclusion_window_h"]), "secondary")
  expect_equal(unname(v["central_exclusion_window_h_sensitivity"]), "assumption")
  expect_match(mo$source[mo$key == "central_exclusion_window_h"], "8748448", fixed = TRUE)
  r <- mo$rationale[mo$key == "depaula_rho"]                 # de Paula 2023 is a parallel trial
  expect_match(r, "parallel"); expect_false(grepl("crossover", r, ignore.case = TRUE))
})

test_that("read_model_options returns every documented key with its value", {
  o <- read_model_options()
  expect_equal(o$central_exclusion_threshold, 0.5); expect_equal(o$central_exclusion_dose_mg, 20)
  expect_equal(o$central_exclusion_infusion_h, 0.5); expect_equal(o$training_crossover_rho, 0.5)
  expect_equal(o$depaula_rho, c(0.5, 0.3, 0.7)); expect_equal(o$mcid_nrs, c(1, 0.5))
  expect_equal(o$model_recovery_n_sim, 20000); expect_equal(o$pet_sd_pp, 10)
})
