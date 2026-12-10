args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L, args[3] == "estimate")
driver <- parse("application/analysis_2015_2018.R")
primary_call <- quote(P <- fit_one(d$analysed, label = "primary: TMLE, rule (S), weighted fits"))
boundary <- which(vapply(driver, identical, logical(1), y = primary_call))
stopifnot(length(boundary) == 1L)

eval(driver[seq_len(boundary)], envir = globalenv())
source("audit/reference_estimators.R")

fit <- P$fit
saved <- readRDS("results/nhanes-folds.rds")
assert_fold_rule(fit, rule = "S", V = 2L, strata = d$SDMVSTRA, psu = d$SDMVPSU)
stopifnot(identical(fit$folds, saved), identical(fit$oof$row, an), isTRUE(fit$scope$covered))

analysis <- d[an, ]
set.seed(SEED)
fold <- ref$folds_within(analysis$SDMVSTRA, analysis$SDMVPSU, 2L)
stopifnot(identical(fold, as.integer(fit$oof$fold)))
x <- ref$encode(analysis[COVX])
stopifnot(identical(names(x), fit$covariate_columns))
training_weights <- function(tr, v) ref$train_weights(analysis$w, analysis$SDMVSTRA, analysis$SDMVPSU, fold, v)
pred <- ref$oof_superlearner(x, analysis$Y, analysis$A, fold, LIB, training_weights)
reference <- ref$estimate(analysis$Y, analysis$A, analysis$w, pred, an, d$SDMVSTRA, d$SDMVPSU, d$w, G_BOUND)

prediction_diff <- max(abs(pred$Q1 - fit$oof$Q1_raw), abs(pred$Q0 - fit$oof$Q0_raw), abs(pred$g - fit$oof$g_raw))
tmle_diff <- abs(P$est - reference$tmle[["psi"]])
se_diff <- abs(P$se - sqrt(reference$tmle[["var"]]))
aipw_diff <- abs(P$aipw - reference$aipw[["psi"]])
stopifnot(prediction_diff < 1e-10, tmle_diff < 1e-8, se_diff < 1e-8, aipw_diff < 1e-12)

archived <- readLines("results/nhanes.txt", warn = FALSE)
primary_line <- startsWith(archived, P$label)
stopifnot(sum(primary_line) == 1L, identical(capture.output(show(P)), archived[primary_line]))

cat(sprintf("All %d saved units matched, one per fold in each of %d pairs.\n", nrow(saved), length(unique(saved$stratum))))
cat(sprintf("Smallest categorical-level count in a primary training fold: %d\n", min(fit$level_counts$n_train)))
cat(sprintf("Maximum absolute prediction difference: %.3g\n", prediction_diff))
cat(sprintf("Absolute differences: TMLE %.3g, paired TMLE SE %.3g, AIPW %.3g\n", tmle_diff, se_diff, aipw_diff))
cat("Archived primary result reproduced.\n")
show(P)
