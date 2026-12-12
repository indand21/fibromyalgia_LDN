manifest_path <- function() file.path(v5_root(), "output", "results", "freeze_manifest.csv")

sha_file <- function(f) digest::digest(f, algo = "sha256", file = TRUE)

# ---- root-relative manifest paths (R5 D15) ----
# Manifest rows store "/"-separated paths relative to the project root so a public clone validates on any machine.
# Legacy rows hold absolute paths and are still honoured in place. The root is always v5_root().
# Pipeline work copies set v5.root to their own directory, so the same rule holds there.
manifest_root <- function(manifest) v5_root()  # kept as a seam; the root is always the project root
is_abs_path <- function(p) grepl("^([A-Za-z]:[/\\]|[/\\]|~)", p)
manifest_rel_path <- function(file, root = v5_root()) {
  f <- normalizePath(file, winslash = "/", mustWork = FALSE)
  r <- sub("/+$", "", normalizePath(root, winslash = "/", mustWork = FALSE))
  pre <- paste0(r, "/")
  ok <- if (.Platform$OS.type == "windows") startsWith(tolower(f), tolower(pre)) else startsWith(f, pre)
  if (!ok) stop("file is outside the project root and cannot be stored as a relative path: ", basename(file),
                " (root: ", r, ")", call. = FALSE)
  substring(f, nchar(pre) + 1L)
}
manifest_abs_path <- function(path, root = v5_root()) {
  ifelse(is_abs_path(path), path, file.path(root, path))
}

freeze_stage <- function(stage, files, manifest = manifest_path()) {
  stopifnot(length(files) > 0)
  if (!all(file.exists(files))) stop("cannot freeze missing files: ", paste(files[!file.exists(files)], collapse = ", "))
  rows <- data.frame(stage = stage, file = vapply(files, manifest_rel_path, "", root = manifest_root(manifest), USE.NAMES = FALSE),
                     sha256 = vapply(files, sha_file, ""),
                     frozen_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), row.names = NULL)
  old <- if (file.exists(manifest)) utils::read.csv(manifest, stringsAsFactors = FALSE) else rows[0, ]
  if (stage %in% old$stage)
    stop("Stage '", stage, "' is already frozen; log a CHANGELOG entry and use a new stage name")
  dir.create(dirname(manifest), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(rbind(old, rows), manifest, row.names = FALSE)
  invisible(rows)
}

assert_frozen <- function(stage, manifest = manifest_path()) {
  if (!file.exists(manifest)) stop("No freeze manifest: stage '", stage, "' has not been frozen")
  m <- utils::read.csv(manifest, stringsAsFactors = FALSE)
  m <- m[m$stage == stage, ]
  if (nrow(m) == 0) stop("Stage '", stage, "' has not been frozen")
  ab <- manifest_abs_path(m$file, manifest_root(manifest))
  now <- vapply(ab, function(f) if (file.exists(f)) sha_file(f) else NA_character_, "", USE.NAMES = FALSE)
  bad <- m$file[is.na(now) | now != m$sha256]
  if (length(bad)) stop("Frozen files changed or missing since freeze: ", paste(basename(bad), collapse = ", "))
  invisible(TRUE)
}

# Test files are hashed into the manifest under stage "T" on their FIRST read (after the guarding stage is
# verified) and re-verified on every later read; a changed test file stops the pipeline.
TEST_STAGE <- "T"
# Rows of manifest table `m` that name `file`: its relative key, or a legacy absolute row.
manifest_rows_for <- function(m, file, root) {
  key <- manifest_rel_path(file, root); abs_key <- normalizePath(file, winslash = "/")
  m$file == key | (is_abs_path(m$file) & m$file == abs_key)
}
pin_test_file <- function(file, manifest = manifest_path()) {
  if (!file.exists(file)) stop("test data file not found: ", file)
  root <- manifest_root(manifest)
  key <- manifest_rel_path(file, root); h <- sha_file(file)
  m <- utils::read.csv(manifest, stringsAsFactors = FALSE)
  same <- manifest_rows_for(m, file, root)
  prev <- m[m$stage == TEST_STAGE & same, , drop = FALSE]
  if (nrow(prev) > 1) stop("freeze manifest has duplicate test-file rows for ", basename(file))
  if (nrow(prev) == 1) {
    if (prev$sha256 != h)
      stop("Test data file changed since its first read: ", basename(file), " (manifest stage '", TEST_STAGE, "')")
    return(invisible(TRUE))
  }
  utils::write.csv(rbind(m, data.frame(stage = TEST_STAGE, file = key, sha256 = h,
                                       frozen_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"))),
                   manifest, row.names = FALSE)
  invisible(TRUE)
}

# The SHA-256 that the manifest pinned for a test file under stage T on its first read (script 16's inputs_sha256.csv records
# test data by this pin instead of re-reading the file). Stops if the file has no single pin.
test_pin_sha256 <- function(file, manifest = manifest_path()) {
  if (!file.exists(manifest)) stop("no freeze manifest (", manifest, "): ", basename(file), " has no stage-", TEST_STAGE, " pin", call. = FALSE)
  m <- utils::read.csv(manifest, stringsAsFactors = FALSE)
  hit <- m$stage == TEST_STAGE & manifest_rows_for(m, file, manifest_root(manifest))
  if (sum(hit) != 1)
    stop(basename(file), " has ", sum(hit), " stage-", TEST_STAGE, " pin(s) in the freeze manifest (expected 1; it is pinned when ",
         "read_test_data() first reads it)", call. = FALSE)
  m$sha256[hit]
}

read_test_data <- function(file, stage, manifest = manifest_path()) {
  assert_frozen(stage, manifest)
  pin_test_file(file, manifest)
  read_dataset(file)
}
