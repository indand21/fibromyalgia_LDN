# R5 design D15: the package record. run_all.R calls scripts/99_session_info.R LAST (ruling R1); it loads every package the
# pipeline uses and writes output/results/package_versions.csv and the full output/results/sessionInfo.txt, exactly once.

repo <- normalizePath(file.path("..", ".."), winslash = "/")

test_that("package_versions lists every pipeline package with a non-empty version", {
  expect_setequal(PIPELINE_PACKAGES, c("deSolve", "digest", "posterior", "loo", "sensitivity", "priorsense", "ggplot2", "patchwork",
                                       "parallel", "testthat"))
  v <- package_versions()
  expect_s3_class(v, "data.frame")
  expect_identical(names(v), c("package", "version"))
  expect_identical(v$package, PIPELINE_PACKAGES)
  expect_type(v$version, "character")
  expect_false(anyNA(v$version))
  expect_true(all(nzchar(v$version)))
  expect_true(all(grepl("^[0-9]+([.-][0-9]+)+$", v$version)))
  expect_identical(v$version, vapply(PIPELINE_PACKAGES, function(p) as.character(utils::packageVersion(p)), "", USE.NAMES = FALSE))
  expect_identical(v$version[v$package == "priorsense"], "1.2.0")   # ruling R24: the archived release, pinned
})

test_that("package_versions takes any package list and stops naming a package that is not installed", {
  expect_identical(package_versions(c("stats", "digest"))$package, c("stats", "digest"))
  expect_error(package_versions(c("digest", "noSuchPkgV5a", "noSuchPkgV5b")), "not installed: noSuchPkgV5a, noSuchPkgV5b")
  expect_error(package_versions(character(0)), "no package")
})

test_that("write_session_record writes package_versions.csv and the full sessionInfo.txt with every package attached", {
  # in a separate R process, so that attaching the packages cannot mask anything in this test session
  out <- normalizePath(tempfile("session_"), winslash = "/", mustWork = FALSE)
  code <- sprintf("for (f in list.files('%s/R', pattern = '[.]R$', full.names = TRUE)) source(f); write_session_record('%s')", repo, out)
  status <- system2(rscript_path(), c("-e", shQuote(code)), stdout = FALSE, stderr = FALSE)
  expect_equal(status, 0L)
  v <- utils::read.csv(file.path(out, "package_versions.csv"), stringsAsFactors = FALSE, colClasses = "character")
  expect_identical(v, package_versions())
  si <- readLines(file.path(out, "sessionInfo.txt"))
  expect_match(si[1], "^R version 4[.]5[.]1")
  attached <- si[(grep("^other attached packages", si) + 1):length(si)]
  blank <- which(!nzchar(attached))[1]
  if (!is.na(blank)) attached <- attached[seq_len(blank - 1)]
  expect_gt(length(attached), 0)
  for (p in setdiff(PIPELINE_PACKAGES, "parallel"))   # parallel is a base package: sessionInfo lists it among the base packages
    expect_true(any(grepl(sprintf("\\b%s_%s\\b", p, as.character(utils::packageVersion(p))), attached)), info = p)
  expect_true(any(grepl("\\bparallel\\b", si[grep("^attached base packages", si) + 1])))
  expect_error(write_session_record(out, "noSuchPkgV5a"), "not installed: noSuchPkgV5a")
})

test_that("script 99 writes the record through write_session_record into output/results", {
  s <- readLines(file.path(repo, "scripts", "99_session_info.R"))
  code <- s[!grepl("^\\s*#", s)]
  expect_true(any(grepl("write_session_record(", code, fixed = TRUE)))
  expect_true(any(grepl("source_all()", code, fixed = TRUE)))
  expect_false(any(grepl("PENDING", s)))
})

test_that("run_all.R calls script 99 last and writes sessionInfo.txt nowhere else (ruling R1)", {
  expect_identical(SESSION_INFO_STEP, "99_session_info.R")
  expect_false(SESSION_INFO_STEP %in% c(PRIMARY_STEPS, REPORT_STEPS, SCENARIO_STEPS, COREFERENCE_EXTRA_STEPS, SENSITIVITY_STEPS))
  expect_true(SESSION_INFO_STEP %in% eval(formals(check_step_scripts)$steps))   # the pre-flight checks that it exists
  s <- readLines(file.path(repo, "scripts", "run_all.R"))
  code <- sub("#.*$", "", s)
  expect_false(any(grepl("sessionInfo(", code, fixed = TRUE)))                    # the driver itself no longer writes it
  calls <- which(grepl("run_steps(", code, fixed = TRUE) | grepl("run_[a-z_]*pass[(]", code))
  si <- which(grepl("run_steps(SESSION_INFO_STEP", code, fixed = TRUE))
  expect_length(si, 1L)
  expect_identical(max(calls), si)                                                  # no step or pass runs after it
  expect_gt(si, which(grepl("run_steps(REPORT_STEPS", code, fixed = TRUE)))
  expect_true(grepl("deferred = SESSION_INFO_STEP", code[si], fixed = TRUE))       # a failure is reported at the end, not fatal
})
