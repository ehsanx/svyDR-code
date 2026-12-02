args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript application/check_sld012_derivation.R [raw directory]")
raw <- if (length(args)) args[1] else "raw-nhanes"

hours <- function(x) {
  text <- trimws(as.character(x))
  readable <- !is.na(text) & grepl("^[0-9]{1,2}:[0-9]{2}$", text)
  time <- rep(NA_real_, length(text))
  time[readable] <- as.numeric(sub(":.*$", "", text[readable])) +
    as.numeric(sub("^.*:", "", text[readable])) / 60
  time
}

for (cycle in c("I", "J")) {
  name <- paste0("SLQ_", cycle)
  data <- readRDS(file.path(raw, paste0(name, ".rds")))
  stopifnot(all(c("SLQ300", "SLQ310", "SLD012") %in% names(data)))
  elapsed <- (hours(data$SLQ310) - hours(data$SLQ300)) %% 24
  released <- data$SLD012
  comparable <- !is.na(elapsed) & !is.na(released)
  stopifnot(any(comparable))
  rounded <- floor(2 * elapsed[comparable] + 0.5) / 2
  available <- !is.na(released)
  cat(sprintf("%s: %d of %d comparable records match the rounded elapsed time\n",
              name, sum(released[comparable] == rounded), sum(comparable)))
  cat(sprintf("  Released duration available without both readable clock times: %d\n",
              sum(available & is.na(elapsed))))
  cat(sprintf("  Released durations outside the half-hour grid: %d\n",
              sum(available & (2 * released) %% 1 != 0)))
}
