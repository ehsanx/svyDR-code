args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L, args[3] == "estimate")
driver <- parse("application/analysis_2015_2018.R")
primary_call <- quote(P <- fit_one(d$analysed, label = "primary: TMLE, rule (S), weighted fits"))
boundary <- which(vapply(driver, identical, logical(1), y = primary_call))
stopifnot(length(boundary) == 1L)

eval(driver[seq_len(boundary)], globalenv())
archived <- readLines("results/nhanes.txt", warn = FALSE)
saved <- readRDS("results/nhanes-folds.rds")
stopifnot(identical(capture.output(show(P)), archived[startsWith(archived, P$label)]),
          identical(saved, P$fit$folds), requireNamespace("ranger", quietly = TRUE))

LIB <- c(LIB, "SL.ranger")
expanded <- fit_one(d$analysed, folds = saved, label = "Random forest: primary library plus SL.ranger")
stopifnot(identical(expanded$fit$folds, saved), identical(expanded$fit$oof$row, an),
          expanded$n == P$n, expanded$df == P$df, all(expanded$fit$targeting$solved))

source("audit/reference_estimators.R")
analysis <- d[an, ]
x <- ref$encode(analysis[COVX])
set.seed(SEED)
fold <- ref$folds_within(analysis$SDMVSTRA, analysis$SDMVPSU, 2L)
oof <- expanded$fit$oof
stopifnot(identical(fold, as.integer(oof$fold)))
diagnostic <- list()
xa <- data.frame(A = analysis$A, x)
for (v in sort(unique(fold))) {
  tr <- fold != v
  wt <- ref$train_weights(analysis$w, analysis$SDMVSTRA, analysis$SDMVPSU, fold, v)
  fit_ensemble <- function(y, predictors) {
    withCallingHandlers(
      SuperLearner(y[tr], predictors[tr, ], family = binomial(), SL.library = LIB, obsWeights = wt),
      warning = function(w) {
        if (grepl("non-integer #successes in a binomial glm", conditionMessage(w), fixed = TRUE)) {
          invokeRestart("muffleWarning")
        }
      }
    )
  }

  fits <- list(outcome = fit_ensemble(analysis$Y, xa), propensity = fit_ensemble(analysis$A, x))
  held <- xa[!tr, , drop = FALSE]
  held$A <- 1
  q1 <- as.numeric(predict(fits$outcome, newdata = held)$pred)
  held$A <- 0
  q0 <- as.numeric(predict(fits$outcome, newdata = held)$pred)
  g <- as.numeric(predict(fits$propensity, newdata = x[!tr, , drop = FALSE])$pred)
  stopifnot(max(abs(q1 - oof$Q1_raw[!tr]), abs(q0 - oof$Q0_raw[!tr]), abs(g - oof$g_raw[!tr])) < 1e-10)
  for (target in c("outcome", "propensity")) {
    ensemble <- fits[[target]]
    forest <- match("SL.ranger_All", ensemble$libraryNames)
    stopifnot(!is.na(forest), !any(ensemble$errorsInCVLibrary), !any(ensemble$errorsInLibrary))
    diagnostic[[length(diagnostic) + 1L]] <- data.frame(fold = v, target = target, weight = ensemble$coef[forest])
  }
}
show(P)
show(expanded)
cat(sprintf("Change (expanded minus primary), percentage points: estimate %+.4f, SE %+.4f\n",
            100 * (expanded$est - P$est), 100 * (expanded$se - P$se)))
cat(sprintf("ranger %s; 500 trees per forest, default probability forest with survey case weights.\n",
            packageVersion("ranger")))
print(do.call(rbind, diagnostic), row.names = FALSE, digits = 5)
cat("All 60 saved unit assignments matched; all four independent ensemble refits reproduced the held-out predictions.\n")
