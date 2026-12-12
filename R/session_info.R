# The package record (R5 design D15). scripts/99_session_info.R, the LAST step of run_all.R (ruling R1), calls
# write_session_record(): it attaches every package the pipeline uses and writes output/results/package_versions.csv and the
# full output/results/sessionInfo.txt, the only place either file is written.

# Every package the pipeline scripts and tests use (base R's stats, utils and tools aside). priorsense is the archived 1.2.0
# release (ruling R24). withr is used by the tests only and comes with testthat.
PIPELINE_PACKAGES <- c("deSolve", "digest", "posterior", "loo", "sensitivity", "priorsense", "ggplot2", "patchwork", "parallel",
                       "testthat")

# The installed version of each package: a data.frame with columns package and version (character), in the order given.
# Stops naming every package that is not installed.
package_versions <- function(pkgs = PIPELINE_PACKAGES) {
  if (!length(pkgs)) stop("package_versions: no package given", call. = FALSE)
  pkgs <- as.character(pkgs)
  miss <- pkgs[!vapply(pkgs, function(p) nzchar(system.file(package = p)), TRUE)]
  if (length(miss)) stop("package_versions: package(s) not installed: ", paste(miss, collapse = ", "), call. = FALSE)
  data.frame(package = pkgs, version = vapply(pkgs, function(p) as.character(utils::packageVersion(p)), "", USE.NAMES = FALSE),
             stringsAsFactors = FALSE)
}

# Attach every package in `pkgs`, then write package_versions.csv and sessionInfo.txt (capture.output(sessionInfo()), so the
# attached packages are listed with their versions) to `dir`. Attaching changes the search path of the calling session, so
# call it from its own process (script 99). Returns the version table invisibly.
write_session_record <- function(dir = file.path(v5_root(), "output", "results"), pkgs = PIPELINE_PACKAGES) {
  v <- package_versions(pkgs)   # stops before anything is attached or written if a package is missing
  for (p in pkgs) suppressPackageStartupMessages(library(p, character.only = TRUE))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(v, file.path(dir, "package_versions.csv"), row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(dir, "sessionInfo.txt"))
  invisible(v)
}
