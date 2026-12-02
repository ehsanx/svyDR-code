folder <- "simulation/masking"
archive <- Sys.getenv("MASKING_ARCHIVE", file.path("results", "masking.rds"))
Sys.setenv(SVY_SOURCE_ONLY = "1")
source("simulation/arc/main_run.R")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Expected at most one scratch directory")
if (length(args) == 1L) {
  files <- file.path(args[1], sprintf("rep-%03d.rds", 1:400))
  stopifnot(all(file.exists(files)))
  parts <- lapply(files, readRDS)
  signature <- unname(sha256_file(c(file.path(folder, "run.R"), "simulation/arc/main_run.R")))
  stopifnot(all(vapply(parts, function(part) identical(unname(part$signature), signature), logical(1))))
  result <- list(signature = signature, rows = do.call(rbind, lapply(parts, function(part) part$rows)))
} else {
  result <- readRDS(archive)
}
d <- result$rows
stopifnot(nrow(d) == 3200L, all(d$seed_index == 1000L + d$replicate), !anyDuplicated(d[c("replicate", "learner", "rate")]), all(is.finite(d$estimate)),
          all(d$variance > 0), all(d$fixed_variance > 0), length(unique(d$truth)) == 1L,
          setequal(d$learner, c("logistic", "ensemble")), all(d$covered == (abs(d$estimate - d$truth) <= qt(0.975, 30) * sqrt(d$variance))))
for (learner in unique(d$learner)) {
  a <- d[d$learner == learner, ]
  n <- 400L
  stopifnot(setequal(a$replicate, seq_len(n)), setequal(a$rate, c(0, .05, .10, .20)),
            all(table(a$replicate, a$rate) == 1L))
}
if (length(args) == 1L) save_rep(result, file.path(args[1], "masking.rds"))
mcse <- function(x) sd(x) / sqrt(length(x))
ratio <- function(x, y) {
  r <- mean(x) / mean(y)
  c(r, mcse(x - r * y) / mean(y))
}
wilson <- function(p, n) {
  z <- qnorm(.975)
  (p + z^2 / (2*n) + c(-1, 1) * z * sqrt(p*(1-p)/n + z^2/(4*n^2))) / (1+z^2/n)
}
cat("Segment-swapping sensitivity, data model 2 B, 60 blocks, rule S\n")
cat(sprintf("Model centre %.9f | %d GLM and %d ensemble fits\n", unique(d$truth), sum(d$learner=="logistic"), sum(d$learner=="ensemble")))
cat("Monte Carlo SE in parentheses; Wilson 95% intervals for coverage.\n")
cat("Variance ratio = mean estimated variance / empirical variance. Bias and estimate changes on the prevalence-difference scale.\n")
for (learner in c("ensemble", "logistic")) {
  cat("\n", learner, "\n", sep = "")
  a <- d[d$learner == learner, ]
  zero <- a[a$rate == 0, ]
  cat("rate   n    moved people/weight   bias (MCSE)        variance ratio (MCSE)   coverage (MCSE) [95% interval]\n")
  for (r in sort(unique(a$rate))) {
    b <- a[a$rate == r, ]
    n <- nrow(b)
    vr <- ratio(b$variance, (b$estimate - mean(b$estimate))^2 * n / (n-1))
    cov <- mean(b$covered)
    bounds <- wilson(cov, n)
    cat(sprintf("%3.0f%% %3d     %.4f / %.4f    %+.6f (%.6f)     %.3f (%.3f)       %.4f (%.4f) [%.4f, %.4f]\n",
                100*r, n, mean(b$persons_moved), mean(b$weight_moved), mean(b$estimate-b$truth), mcse(b$estimate),
                vr[1], vr[2], cov, mcse(b$covered), bounds[1], bounds[2]))
  }
  cat("Paired changes from intact: variance components in percent of mean intact estimated variance; coverage change in percentage points.\n")
  cat("rate   mean estimate change (MCSE)   RMS change   regrouped scores % (MCSE)   refitting % (MCSE)    coverage change (MCSE)\n")
  for (r in sort(unique(a$rate))) {
    b <- a[a$rate == r, ]
    z <- zero[match(b$replicate, zero$replicate), ]
    change <- b$estimate - z$estimate
    labels <- b$fixed_variance - z$fixed_variance
    fits <- b$variance - z$variance - labels
    lv <- 100 * ratio(labels, z$variance)
    fv <- 100 * ratio(fits, z$variance)
    dc <- 100 * (as.integer(b$covered) - as.integer(z$covered))
    cat(sprintf("%3.0f%%        %+.7f (%.7f)    %.7f       %+.3f (%.3f)           %+.3f (%.3f)          %+.2f (%.2f)\n",
                100*r, mean(change), mcse(change), sqrt(mean(change^2)), lv[1], lv[2], fv[1], fv[2], mean(dc), mcse(dc)))
  }
}
