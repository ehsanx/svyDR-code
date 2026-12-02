args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 1L)
Sys.setenv(SVY_SOURCE_ONLY = "1")
source(file.path("simulation", "arc", "main_run.R"))
root <- svy_root()
out <- normalizePath(Sys.getenv("SVY_RESULTS", file.path(root, "output", "simulation")), winslash = "/", mustWork = TRUE)
T <- utils::read.delim(args[1], colClasses = c("character", "integer", "integer", "integer"))
stopifnot(identical(names(T), c("scenario", "blocks", "k_from", "k_to")))

expected_releases <- function(scenario, H, k) {
  switch(scenario,
         B = if (k <= KE && H == 60L) c("B", "B", "B", "E", "E", "E") else if (k <= KE) c("B", "B", "E", "E") else c("B", "B"),
         E4 = c("E4", "E4", "E4w", "E4w"),
         rep(scenario, 2L))
}

missing_lines <- integer(0); bad <- character(0); parts <- list()
for (i in seq_len(nrow(T))) {
  tk <- T[i, ]
  reps <- expand.grid(j = seq_len(NSAM), k = tk$k_from:tk$k_to)
  f <- result_file(out, tk$scenario, tk$blocks, reps$k, reps$j)
  have <- file.exists(f)
  if (!all(have)) { missing_lines <- c(missing_lines, i); next }
  rows <- lapply(seq_along(f), function(r) {
    x <- readRDS(f[r])
    want <- expected_releases(tk$scenario, tk$blocks, reps$k[r])
    if (!identical(as.character(x$scenario), want) || any(x$pop != reps$k[r]) || any(x$sam != reps$j[r]) || any(x$blocks != tk$blocks))
      bad <<- c(bad, sprintf("%s: rows %s, expected %s", f[r], paste(x$scenario, collapse = ","), paste(want, collapse = ",")))
    x$task <- i
    x
  })
  parts[[length(parts) + 1L]] <- do.call(rbind, rows)
}
if (length(missing_lines)) {
  M <- T[missing_lines, ]; M$line <- missing_lines
  utils::write.table(M, file.path(out, "MISSING.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  n_miss <- sum(vapply(missing_lines, function(i) {
    tk <- T[i, ]; reps <- expand.grid(j = seq_len(NSAM), k = tk$k_from:tk$k_to)
    sum(!file.exists(result_file(out, tk$scenario, tk$blocks, reps$k, reps$j))) }, numeric(1)))
  stop(sprintf("COMPLETENESS: %d replicates missing in %d tasks (lines %s); written results/MISSING.tsv.",
               n_miss, length(missing_lines), paste(utils::head(missing_lines, 20), collapse = ",")), call. = FALSE)
}
if (length(bad)) stop("COMPLETENESS: replicates with unexpected rows:\n", paste(utils::head(bad, 20), collapse = "\n"), call. = FALSE)
R <- do.call(rbind, parts); rownames(R) <- NULL
key <- paste(R$scenario, R$blocks, R$pop, R$sam, R$rule, R$nw)
if (anyDuplicated(key)) stop("COMPLETENESS: a fit appears twice: ", key[anyDuplicated(key)], call. = FALSE)
if (file.exists(file.path(out, "MISSING.tsv"))) file.remove(file.path(out, "MISSING.tsv"))
attr(R, "complete") <- TRUE
attr(R, "manifest") <- c(
  sprintf("tasks file %s (SHA-256 %s): %d lines", basename(args[1]), sha256_file(args[1]), nrow(T)),
  sprintf("engine simulation/arc/main_run.R SHA-256 %s", sha256_file(file.path(root, "simulation", "arc", "main_run.R"))),
  sprintf("replicates %d, rows %d", nrow(unique(R[, c("task", "pop", "sam")])), nrow(R)))
saveRDS(R, file.path(out, "main_run_results.rds"))
cat(paste0(attr(R, "manifest"), "\n"), sep = "")
tab <- table(paste(R$scenario, "at", R$blocks), R$rule)
print(tab)
cat("written:", file.path(out, "main_run_results.rds"), "\n")
