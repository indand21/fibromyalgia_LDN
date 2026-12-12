# Curated modeling options (data/params/model_options.csv). Values are numeric; ';'-separated values become vectors.
read_model_options <- function(file = file.path(v5_root(), "data", "params", "model_options.csv")) {
  d <- read_dataset(file)
  stats::setNames(lapply(d$value, function(v) as.numeric(strsplit(as.character(v), ";", fixed = TRUE)[[1]])), d$key)
}
