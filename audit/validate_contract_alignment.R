args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 3)
repo <- args[1]; commit <- args[2]; scratch <- args[3]
dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
scratch <- tempfile("svytmle-", tmpdir = normalizePath(scratch, winslash = "/", mustWork = TRUE))
dir.create(scratch)
src <- file.path(scratch, "source"); lib <- file.path(scratch, "library")
dir.create(src); dir.create(lib)
tarfile <- file.path(scratch, "svytmle.tar")
full <- system2("git", c("-C", shQuote(repo), "rev-parse", "--verify", shQuote(paste0(commit, "^{commit}"))), stdout = TRUE)
stopifnot(length(full) == 1L, grepl("^[0-9a-f]{40}$", full))
stopifnot(system2("git", c("-C", shQuote(repo), "archive", "--format=tar", "-o", shQuote(tarfile), full)) == 0)
utils::untar(tarfile, exdir = src)
log <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--no-docs", "--no-multiarch",
                                                 paste0("--library=", shQuote(lib)), shQuote(src)), stdout = TRUE, stderr = TRUE)
stopifnot(any(grepl("DONE \\(svytmle\\)", log)))
.libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages({ library(survey); library(SuperLearner); library(svytmle) })
source("audit/reference_estimators.R")

cat("== Validation of svytmle against the reference calculation ==\n")
cat("Package revision", full, "\n")
cat("R", as.character(getRversion()), "| svytmle", as.character(packageVersion("svytmle")), "| tmle", as.character(packageVersion("tmle")),
    "| SuperLearner", as.character(packageVersion("SuperLearner")), "| survey", as.character(packageVersion("survey")),
    "| gam", as.character(packageVersion("gam")), "| glmnet", as.character(packageVersion("glmnet")), "\n")
cat("tolerances: fitted values 1e-10 | AIPW, S_a(0), J_a 1e-12 | TMLE estimate, standard error, targeted fit 1e-8 | fluctuation 1e-6 | folds exact\n")

n_fail <- 0L; n_pass <- 0L
ok <- function(label, cond, detail = "") {
  cond <- isTRUE(cond)
  if (cond) n_pass <<- n_pass + 1L else n_fail <<- n_fail + 1L
  cat(sprintf("  [%s] %s%s\n", if (cond) "PASS" else "FAIL", label, if (nzchar(detail)) paste0("  (", detail, ")") else ""))
}
mx <- function(a, b) max(abs(a - b))
quiet <- function(expr) suppressMessages(suppressWarnings(expr))
LIB <- c("SL.glm", "SL.gam", "SL.glmnet")

make_data <- function(seed, n_strata = 30L, psu_per = rep(2L, n_strata), m = 60L) {
  set.seed(seed)
  rows <- vector("list", sum(psu_per)); k <- 0L
  for (h in seq_len(n_strata)) for (j in seq_len(psu_per[h])) {
    mm <- m + sample.int(21L, 1L) - 11L
    u  <- rnorm(1, 0, 0.3); v <- rnorm(1, 0, 0.3)
    x1 <- rnorm(mm, 0.15 * (h %% 4), 1); x2 <- runif(mm); x3 <- rbinom(mm, 1, 0.45)
    f  <- factor(sample(c("a", "b", "c", "d"), mm, TRUE, c(0.45, 0.25, 0.2, 0.1)), levels = c("a", "b", "c", "d"))
    A  <- rbinom(mm, 1, plogis(-1.1 + 0.5 * x1 - 0.4 * x1^2 / 3 + 0.6 * x2 + 0.3 * x3 + 0.4 * (f == "b") + v))
    Y  <- rbinom(mm, 1, plogis(-0.5 + 0.5 * A + 0.4 * x1 - 0.5 * x2 + 0.3 * x3 * x1 - 0.5 * (f == "d") + u))
    w  <- runif(1, 800, 2500) * c(0.4, 1, 2.2)[1L + (x2 > 0.3) + (x2 > 0.75)] * runif(mm, 0.8, 1.25)
    k <- k + 1L
    rows[[k]] <- data.frame(stratum = h, psu = j, x1, x2, x3, f, A, Y, w)
  }
  d <- do.call(rbind, rows)
  d$dom <- d$x1 > -1.0
  d$dom_gap <- d$dom & !(d$stratum == 7L & d$psu == 2L)
  d
}
design_of <- function(d) svydesign(ids = ~psu, strata = ~stratum, weights = ~w, data = d, nest = TRUE)
COVS <- c("x1", "x2", "x3", "f")

compare <- function(d, des, rule, weighted, domain, seed, library = LIB, label, check_fits = TRUE, time_it = FALSE) {
  cat(sprintf("\n-- %s --\n", label))
  rows <- if (is.null(domain)) seq_len(nrow(d)) else which(d[[domain]])
  V <- if (rule == "S") 2L else 5L
  fr <- if (rule == "S") "psu_within_strata" else "whole_strata"
  nw <- if (weighted) "survey" else "unweighted"
  t0 <- proc.time()[3]
  set.seed(seed)
  fit <- quiet(svytmle(des, "Y", "A", COVS, learners = library, arms = "cf",
                       subset = if (is.null(domain)) NULL else stats::as.formula(paste0("~", domain)),
                       cf_folds = V, g_bound = 0.05, level = 0.95, nuisance_weights = nw,
                       fold_rule = fr, strict_folds = TRUE, aipw = TRUE, return_oof = TRUE))
  rng_pkg <- .Random.seed
  t_pkg <- proc.time()[3] - t0
  o <- fit$oof
  cat(sprintf("  rows analysed %d of %d | PSUs with analysed rows %d | folds used %d | scope: rule %s, covered %s%s\n",
              nrow(o), nrow(d), nrow(fit$folds), fit$cf_diagnostics$folds_used, fit$scope$rule, fit$scope$covered,
              if (time_it) sprintf(" | package call %.0f s", t_pkg) else ""))
  ok("the returned rows are the analysed rows of the design, in order", identical(o$row, rows))
  ok("exposure, outcome and weight returned with the fitted values are those of the data",
     all(o$A == d$A[rows]) && all(o$Y == d$Y[rows]) && mx(o$weight, d$w[rows]) == 0)

  set.seed(seed)
  fold_ref <- if (rule == "S") ref$folds_within(d$stratum[rows], d$psu[rows], V) else ref$folds_whole(d$stratum[rows], d$psu[rows], V)
  ok("folds equal an independent draw with the same seed", identical(as.integer(o$fold), as.integer(fold_ref)))
  k <- unique(data.frame(s = d$stratum[rows], c = d$psu[rows], f = fold_ref))
  ok("the fold of every PSU, as returned, is that partition",
     identical(fit$folds$fold[match(paste(k$s, k$c), paste(fit$folds$stratum, fit$folds$psu))], as.integer(k$f)))
  if (rule == "S") ok("rule (S): one PSU of every stratum with two analysed PSUs in each of two folds",
                      all(tapply(k$f, k$s, function(f) length(f) == 1L || setequal(f, 1:2))))
  else ok("rule (W): both PSUs of a stratum in one fold, six strata per fold",
          all(tapply(k$f, k$s, function(f) length(unique(f)) == 1L)) && all(table(tapply(k$f, k$s, function(f) f[1])) == 6L))

  if (check_fits) {
    X <- ref$encode(d[rows, COVS])
    ok("the encoded covariate columns are those the package reports", identical(names(X), fit$covariate_columns))
    tw <- if (weighted) function(tr, v) ref$train_weights(d$w[rows], d$stratum[rows], d$psu[rows], fold_ref, v) else NULL
    t0 <- proc.time()[3]
    raw <- quiet(ref$oof_superlearner(X, d$Y[rows], d$A[rows], fold_ref, library, tw))
    t_ref <- proc.time()[3] - t0
    rng_ref <- .Random.seed
    ok("out-of-fold outcome fits equal direct calls of the learners", mx(o$Q1_raw, raw$Q1) < 1e-10 && mx(o$Q0_raw, raw$Q0) < 1e-10,
       sprintf("largest difference %.1e", max(mx(o$Q1_raw, raw$Q1), mx(o$Q0_raw, raw$Q0))))
    ok("out-of-fold propensity fits equal direct calls of the learners", mx(o$g_raw, raw$g) < 1e-10,
       sprintf("largest difference %.1e", mx(o$g_raw, raw$g)))
    ok("the generator is in the same state after the reference's fits as after the package call", identical(rng_pkg, rng_ref))
    if (weighted) {
      tr1 <- which(fold_ref != 1L)
      ok(if (rule == "W") "training weights, whole strata held out: the weights over their mean (factor 1)"
         else "training weights, two PSUs per stratum: the weights over their mean (the factor is the constant 2)",
         mx(tw(tr1, 1L), d$w[rows][tr1] / mean(d$w[rows][tr1])) < 1e-12)
    }
    if (time_it) cat(sprintf("  reference fits %.0f s\n", t_ref))
  }

  r <- ref$estimate(d$Y[rows], d$A[rows], d$w[rows], list(Q1 = o$Q1_raw, Q0 = o$Q0_raw, g = o$g_raw),
                    rows, d$stratum, d$psu, d$w)
  ai <- fit$results[fit$results$method == "AIPW-CF", ]; tm <- fit$results[fit$results$method == "Fully-Aware-CF", ]
  cat(sprintf("  package:   TMLE %.10f (se %.10f) | AIPW %.10f (se %.10f) | fluctuation %.6f, %.6f\n",
              tm$b, tm$se, ai$b, ai$se, fit$targeting$epsilon[["a0"]], fit$targeting$epsilon[["a1"]]))
  cat(sprintf("  reference: TMLE %.10f (se %.10f) | AIPW %.10f (se %.10f) | fluctuation %.6f, %.6f\n",
              r$tmle[["psi"]], sqrt(r$tmle[["var"]]), r$aipw[["psi"]], sqrt(r$aipw[["var"]]), r$eps[["a0"]], r$eps[["a1"]]))
  ok("truncated and clipped fitted values", mx(o$g, r$g) == 0 && mx(o$Q1, r$Q1) == 0 && mx(o$Q0, r$Q0) == 0)
  ok("AIPW estimate", abs(ai$b - r$aipw[["psi"]]) < 1e-12, sprintf("difference %.1e", ai$b - r$aipw[["psi"]]))
  ok("AIPW variance estimate, on the full design", abs(ai$se^2 - r$aipw[["var"]]) < 1e-12, sprintf("difference %.1e", ai$se^2 - r$aipw[["var"]]))
  ok("TMLE estimate", abs(tm$b - r$tmle[["psi"]]) < 1e-8, sprintf("difference %.1e", tm$b - r$tmle[["psi"]]))
  ok("TMLE standard error, on the full design", abs(tm$se - sqrt(r$tmle[["var"]])) < 1e-8, sprintf("difference %.1e", tm$se - sqrt(r$tmle[["var"]])))
  ok("fluctuation", mx(fit$targeting$epsilon, r$eps) < 1e-6, sprintf("largest difference %.1e", mx(fit$targeting$epsilon, r$eps)))
  ok("score at zero, S_a(0), both arms", mx(fit$targeting$score0, r$score0) < 1e-12, sprintf("largest difference %.1e", mx(fit$targeting$score0, r$score0)))
  ok("information, J_a, both arms", mx(fit$targeting$information, r$information) < 1e-12, sprintf("largest difference %.1e", mx(fit$targeting$information, r$information)))
  ok("targeted fit, not clipped after targeting", mx(o$Q1_star, r$Q1s) < 1e-8 && mx(o$Q0_star, r$Q0s) < 1e-8,
     sprintf("largest difference %.1e", max(mx(o$Q1_star, r$Q1s), mx(o$Q0_star, r$Q0s))))
  ok("both targeting equations solved by the package", all(fit$targeting$solved),
     sprintf("scores at the fluctuation %.1e, %.1e", fit$targeting$score_at_epsilon[["a0"]], fit$targeting$score_at_epsilon[["a1"]]))
  ok("share of raw propensities outside the truncation bounds", identical(fit$cf_diagnostics$g_raw_outside, r$g_outside),
     sprintf("%.4f", r$g_outside))
  ok("internal bound of tmle as passed, and inactive", identical(fit$cf_diagnostics$tmle_gbound, r$internal_bound) && !fit$cf_diagnostics$tmle_gbound_active,
     sprintf("%.5f against a truncation level of 0.05", r$internal_bound))
  n_psu_dom <- nrow(fit$folds); n_str <- length(unique(d$stratum))
  ok("degrees of freedom: PSUs with analysed rows minus strata, for both", identical(tm$df, ai$df) && tm$df == n_psu_dom - n_str,
     sprintf("%d", tm$df))
  ok("interval: estimate plus or minus the t quantile times the standard error",
     abs(tm$ucl - (tm$b + qt(0.975, tm$df) * tm$se)) < 1e-12 && abs(ai$lcl - (ai$b - qt(0.975, ai$df) * ai$se)) < 1e-12)
  ok("versions recorded with the fit", identical(fit$versions[["tmle"]], as.character(packageVersion("tmle"))) &&
       identical(fit$versions[["SuperLearner"]], as.character(packageVersion("SuperLearner"))) &&
       identical(fit$versions[["survey"]], as.character(packageVersion("survey"))))
  invisible(fit)
}

d <- make_data(20261123L); des <- design_of(d)
cat(sprintf("\ndata set 1: %d persons, %d strata, %d PSUs | exposed %.3f | outcome %.3f | weight CV %.2f | in `dom` %.3f\n",
            nrow(d), length(unique(d$stratum)), nrow(unique(d[, c("stratum", "psu")])), mean(d$A), mean(d$Y), sd(d$w) / mean(d$w), mean(d$dom)))
fits <- list(); i <- 0L
for (rule in c("S", "W")) for (weighted in c(TRUE, FALSE)) for (domain in list(NULL, "dom")) {
  i <- i + 1L
  fits[[i]] <- compare(d, des, rule, weighted, domain, seed = 100L + i,
                       label = sprintf("%d. rule (%s), %s fits, %s; pinned library", i, rule, if (weighted) "weighted" else "unweighted",
                                       if (is.null(domain)) "whole sample" else "subpopulation"))
}

cat("\n-- 9. subpopulation with a PSU that holds none of its members: rule (S), weighted fits --\n")
f9 <- compare(d, des, "S", TRUE, "dom_gap", seed = 109L, label = "9. (details)")
ok("a PSU without members: 59 PSUs have folds, and the variance is still on 30 pairs",
   nrow(f9$folds) == 59L && !f9$scope$covered && any(grepl("no member of the subpopulation", f9$scope$why_not)))

cat("\n-- 10. a library of one learner against plain glm(), no SuperLearner --\n")
for (rule in c("S", "W")) for (weighted in c(TRUE, FALSE)) {
  V <- if (rule == "S") 2L else 5L
  set.seed(200L)
  f <- quiet(svytmle(des, "Y", "A", COVS, learners = "SL.glm", cf_folds = V, nuisance_weights = if (weighted) "survey" else "unweighted",
                     fold_rule = if (rule == "S") "psu_within_strata" else "whole_strata", strict_folds = TRUE, return_oof = TRUE))
  o <- f$oof; X <- ref$encode(d[, COVS])
  tw <- if (weighted) function(tr, v) ref$train_weights(d$w, d$stratum, d$psu, o$fold, v) else NULL
  g <- ref$oof_glm(X, d$Y, d$A, o$fold, tw)
  ok(sprintf("rule (%s), %s fits: fitted values equal glm() on the training folds", rule, if (weighted) "weighted" else "unweighted"),
     max(mx(o$Q1_raw, g$Q1), mx(o$Q0_raw, g$Q0), mx(o$g_raw, g$g)) < 1e-10,
     sprintf("largest difference %.1e", max(mx(o$Q1_raw, g$Q1), mx(o$Q0_raw, g$Q0), mx(o$g_raw, g$g))))
}

cat("\n-- 11. a stratum with three PSUs: training weights carry the factor (PSUs of the stratum) / (PSUs in training) --\n")
pp <- rep(2L, 30L); pp[c(4L, 19L)] <- 3L
d3 <- make_data(77L, psu_per = pp); des3 <- design_of(d3)
set.seed(300L)
f3 <- quiet(svytmle(des3, "Y", "A", COVS, learners = "SL.glm", cf_folds = 2L, nuisance_weights = "survey", aipw = TRUE, return_oof = TRUE))
o <- f3$oof; X <- ref$encode(d3[, COVS])
g3 <- ref$oof_glm(X, d3$Y, d3$A, o$fold, function(tr, v) ref$train_weights(d3$w, d3$stratum, d3$psu, o$fold, v))
ok("fitted values equal glm() with those training weights", max(mx(o$Q1_raw, g3$Q1), mx(o$g_raw, g3$g)) < 1e-10,
   sprintf("largest difference %.1e", max(mx(o$Q1_raw, g3$Q1), mx(o$g_raw, g3$g))))
gp <- ref$oof_glm(X, d3$Y, d3$A, o$fold, function(tr, v) d3$w[tr] / mean(d3$w[tr]))
ok("and differ from fits with plain training weights, as they should", mx(o$g_raw, gp$g) > 1e-6)
r3 <- ref$estimate(d3$Y, d3$A, d3$w, list(Q1 = o$Q1_raw, Q0 = o$Q0_raw, g = o$g_raw), seq_len(nrow(d3)), d3$stratum, d3$psu, d3$w)
ok("estimates with the general between-PSU variance formula", abs(f3$results$b[2] - r3$aipw[["psi"]]) < 1e-12 &&
     abs(f3$results$se[2]^2 - r3$aipw[["var"]]) < 1e-12 && abs(f3$results$se[1] - sqrt(r3$tmle[["var"]])) < 1e-8)
ok("reported as outside the configuration the theory covers", !f3$scope$covered)

cat("\n-- 12. saved folds, shared fits and old-style calls --\n")
set.seed(101L)
old <- quiet(svytmle(des, "Y", "A", COVS, learners = LIB, arms = "cf", cf_folds = 2L, g_bound = 0.05, level = 0.95,
                     nuisance_weights = "survey"))
rng_old <- .Random.seed
set.seed(101L)
new <- quiet(svytmle(des, "Y", "A", COVS, learners = LIB, arms = "cf", cf_folds = 2L, g_bound = 0.05, level = 0.95,
                     nuisance_weights = "survey", fold_rule = "psu_within_strata", strict_folds = TRUE, aipw = TRUE, return_oof = TRUE))
ok("the call without the added arguments gives the same TMLE row, folds and generator state",
   identical(old$results, new$results[1, ]) && identical(old$folds, new$folds) && identical(rng_old, .Random.seed))
ok("and it is the fit of comparison 1", identical(new$results, fits[[1]]$results))
set.seed(101L)
again <- quiet(svytmle(des, "Y", "A", COVS, learners = LIB, arms = "cf", cf_folds = 2L, nuisance_weights = "survey", folds = new$folds, aipw = TRUE))
ok("same seed with the saved folds reproduces the fit exactly", identical(again$results, new$results))
set.seed(555L)
other <- quiet(svytmle(des, "Y", "A", COVS, learners = LIB, arms = "cf", cf_folds = 2L, nuisance_weights = "unweighted", folds = new$folds, aipw = TRUE))
ok("the saved folds are used under another seed and another weighting of the fits", identical(other$folds, new$folds))
set.seed(102L)
sg <- quiet(svytmle(des, "Y", "A", COVS, learners = "SL.glm", cf_folds = 2L, aipw = TRUE))
set.seed(9L)
ag <- quiet(svyaipw(des, "Y", "A", COVS, learners = "SL.glm", cf_folds = 2L, arms = "cf", folds = sg$folds))
ok("the AIPW row equals svyaipw() on the same folds (one learner, so no further randomness)",
   abs(sg$results$b[2] - ag$results$b) < 1e-12 && abs(sg$results$se[2] - ag$results$se) < 1e-12)
e5 <- tryCatch({ svytmle(des, "Y", "A", COVS, learners = "SL.glm", strict_folds = TRUE); "accepted" }, error = function(e) conditionMessage(e))
ok("strict mode refuses the default of five folds on two-PSU strata", !identical(e5, "accepted"), substr(e5, 1, 70))
set.seed(103L)
d5 <- quiet(svytmle(des, "Y", "A", COVS, learners = "SL.glm"))
ok("without strict mode five folds become two, silently, as before; the fit says so in its new fields",
   d5$cf_diagnostics$folds_requested == 5L && d5$cf_diagnostics$folds_used == 2L && !d5$scope$covered)

cat("\n-- 13. the size of the application: 30 strata of two PSUs, about 175 persons each; rule (S), weighted fits, subpopulation --\n")
dL <- make_data(424242L, m = 175L); desL <- design_of(dL)
cat(sprintf("data set 2: %d persons | exposed %.3f | outcome %.3f | weight CV %.2f | in `dom` %.3f\n",
            nrow(dL), mean(dL$A), mean(dL$Y), sd(dL$w) / mean(dL$w), mean(dL$dom)))
fL <- compare(dL, desL, "S", TRUE, "dom", seed = 20261123L, label = "13. (details)", time_it = TRUE)

cat(sprintf("\n== %d checks: %d passed, %d failed ==\n", n_pass + n_fail, n_pass, n_fail))
if (n_fail > 0L) cat("DISCREPANCIES FOUND: see the lines marked FAIL above.\n") else cat("The package and the reference agree to the stated tolerances in every comparison.\n")
