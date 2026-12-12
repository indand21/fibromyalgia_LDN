# Script 99 (R5 design D15): the package record, the LAST step of run_all.R (ruling R1). In its own R process it attaches every
# package the pipeline uses (PIPELINE_PACKAGES, R/session_info.R) and writes
#   output/results/package_versions.csv   package, version
#   output/results/sessionInfo.txt        the full sessionInfo() of that process (R version, platform, locale, attached packages)
# No other step writes either file.
options(v5.root = normalizePath(".", winslash = "/")); source("R/utils.R"); source_all()
v <- write_session_record(file.path(v5_root(), "output", "results"))
print(v, row.names = FALSE)
cat("Wrote output/results/package_versions.csv and output/results/sessionInfo.txt\n")
