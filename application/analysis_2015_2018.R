args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2)
RAW <- args[1]; LIBDIR <- normalizePath(args[2], winslash = "/")
MODE <- if (length(args) >= 3) args[3] else "check"
QUICK <- length(args) >= 4 && args[4] == "quick"
stopifnot(MODE %in% c("check", "estimate"))
ROOT <- normalizePath(".", winslash = "/")
.libPaths(c(LIBDIR, .libPaths()))
suppressPackageStartupMessages({ library(survey); library(SuperLearner); library(svytmle) })
source(file.path(ROOT, "audit", "assert_fold_rule.R"))
options(width = 200, survey.lonely.psu = "fail")
LIB <- c("SL.glm", "SL.gam", "SL.glmnet"); G_BOUND <- 0.05; SEED <- 20261123L
SEEDS_20 <- 20261124L + 0:19
COVS <- c("age", "sex", "race6", "educ", "pir", "cycle", "smk", "married", "pa")
ASSIGN <- c(educ = "SomeCollPlus", smk = "Never", married = "MarriedPartner", pa = "No")

rd <- function(t) readRDS(file.path(RAW, paste0(t, ".rds")))
na_if_in <- function(x, codes) { x[x %in% codes] <- NA; x }
dpq <- paste0("DPQ", sprintf("%03d", seq(10, 90, 10)))
one <- function(suf) {
  d <- rd(paste0("DEMO_", suf))[, c("SEQN", "RIDSTATR", "SDDSRVYR", "SDMVSTRA", "SDMVPSU", "WTMEC2YR", "RIDAGEYR",
                                    "RIAGENDR", "RIDRETH1", "RIDRETH3", "DMDEDUC2", "INDFMPIR", "DMDMARTL", "RIDEXPRG")]
  for (t in list(c("SLQ", "SLD012"), c("BMX", "BMXBMI"), c("SMQ", "SMQ020", "SMQ040"), c("PAQ", "PAQ650", "PAQ665"), c("DPQ", dpq))) {
    x <- rd(paste0(t[1], "_", suf))
    d <- merge(d, x[, c("SEQN", t[-1])], by = "SEQN", all.x = TRUE)
  }
  d
}
d <- rbind(one("I"), one("J"))
d <- d[d$RIDSTATR == 2 & !is.na(d$WTMEC2YR) & d$WTMEC2YR > 0, ]
d$w <- d$WTMEC2YR / 2
d$age <- d$RIDAGEYR
d$sex <- factor(d$RIAGENDR, 1:2, c("Male", "Female"))
d$race6 <- factor(c("MexAm", "OtherHisp", "NHWhite", "NHBlack", NA, "NHAsian", "Other")[d$RIDRETH3],
                  levels = c("NHWhite", "NHBlack", "MexAm", "OtherHisp", "NHAsian", "Other"))
e <- na_if_in(d$DMDEDUC2, c(7, 9))
d$educ <- factor(ifelse(e <= 2, "LtHS", ifelse(e == 3, "HS", "SomeCollPlus")), levels = c("LtHS", "HS", "SomeCollPlus"))
d$pir <- d$INDFMPIR
d$cycle <- factor(d$SDDSRVYR)
ever <- na_if_in(d$SMQ020, c(7, 9)); cur <- na_if_in(d$SMQ040, c(7, 9))
smk <- rep(NA_character_, nrow(d))
smk[ever %in% 2] <- "Never"; smk[ever %in% 1 & cur %in% 3] <- "Former"; smk[ever %in% 1 & cur %in% c(1, 2)] <- "Current"
d$smk <- factor(smk, levels = c("Never", "Former", "Current"))
m <- na_if_in(d$DMDMARTL, c(77, 99))
d$married <- factor(ifelse(is.na(m), NA, ifelse(m %in% c(1, 6), "MarriedPartner", "Not")), levels = c("Not", "MarriedPartner"))
p1 <- na_if_in(d$PAQ650, c(7, 9)); p2 <- na_if_in(d$PAQ665, c(7, 9))
d$pa <- factor(ifelse(p1 == 1 | p2 == 1, "Yes", "No"), levels = c("No", "Yes"))
M <- sapply(dpq, function(cn) na_if_in(d[[cn]], c(7, 9)))
d$phq <- factor(ifelse(rowSums(is.na(M)) > 0, "NotAvailable", ifelse(rowSums(M) >= 10, "Yes", "No")), levels = c("No", "Yes", "NotAvailable"))
d$slp <- d$SLD012

d$eligible <- d$age >= 20 & !(d$RIDEXPRG %in% 1)
d$bmi_obs <- !is.na(d$BMXBMI)
d$analysed <- d$eligible & !is.na(d$slp) & d$bmi_obs
d$A <- ifelse(is.na(d$slp), 0L, as.integer(d$slp < 7))
if (MODE == "estimate") {
  d$Y <- ifelse(d$bmi_obs, as.integer(d$BMXBMI >= 30), 0L)
} else {

  set.seed(1L)
  eta <- function(a) qlogis(0.40) + 0.20 * a + 0.012 * (d$age - 50) + 0.15 * (d$sex == "Female") - 0.10 * (d$cycle == levels(d$cycle)[2])
  d$Y <- rbinom(nrow(d), 1, plogis(eta(d$A)))
  ix <- which(d$analysed)
  truth <- sum(d$w[ix] * (plogis(eta(1)) - plogis(eta(0)))[ix]) / sum(d$w[ix])
}
d$BMXBMI <- NULL

an <- which(d$analysed)
share <- sapply(d[an, COVS], function(x) mean(is.na(x)))
d$imputed <- FALSE
for (nm in names(ASSIGN)) {
  if (share[[nm]] >= 0.01) stop(nm, " is missing for ", round(100 * share[[nm]], 2), "% of the analysed. The analysis requires less than 1%.")
  miss <- is.na(d[[nm]]); d$imputed <- d$imputed | (miss & d$analysed); d[[nm]][miss] <- ASSIGN[[nm]]
}
stopifnot(share[["pir"]] >= 0.01)
d$pir_nr <- as.numeric(is.na(d$pir)); d$pir[is.na(d$pir)] <- 0
COVX <- c(setdiff(COVS, "pir"), "pir", "pir_nr")
d$race6[is.na(d$race6) & !d$analysed] <- "Other"
stopifnot(!anyNA(d[an, COVX]))
n_imp_values <- sum(vapply(names(ASSIGN), function(nm) {
  o <- switch(nm, educ = is.na(na_if_in(d$DMDEDUC2, c(7, 9))), smk = is.na(smk), married = is.na(m), pa = is.na(ifelse(p1 == 1 | p2 == 1, 1, 0)))
  sum(o & d$analysed) }, numeric(1)))

wshare <- function(ix) 100 * sum(d$w[ix]) / sum(d$w[d$eligible])
cat(sprintf("== NHANES 2015-2018, short weekday sleep and obesity: %s ==\n", if (MODE == "check") "CHECK on a SYNTHETIC outcome (no estimate of the association)" else "THE ANALYSIS"))
cat(sprintf("%s | svytmle %s | tmle %s | SuperLearner %s | survey %s | gam %s | glmnet %s\n", R.version.string,
            as.character(packageVersion("svytmle")), as.character(packageVersion("tmle")), as.character(packageVersion("SuperLearner")),
            as.character(packageVersion("survey")), as.character(packageVersion("gam")), as.character(packageVersion("glmnet"))))
cat(sprintf("examined persons (the design): %d in %d variance strata and %d units | population of interest (adults not known to be pregnant): %d | analysed (sleep hours and BMI): %d (%.1f%% weighted)\n",
            nrow(d), length(unique(d$SDMVSTRA)), nrow(unique(d[, c("SDMVSTRA", "SDMVPSU")])), sum(d$eligible), length(an), wshare(an)))
cat(sprintf("exposed (under 7 hours) among the analysed: %.1f%% weighted | income ratio not reported: %.1f%% | values filled in by the fixed rule: %d in %d persons\n",
            100 * sum(d$w[an] * d$A[an]) / sum(d$w[an]), 100 * share[["pir"]], n_imp_values, sum(d$imputed)))
cat(sprintf("women whose pregnancy status could not be ascertained, analysed: %d\n", sum(d$analysed & d$RIDEXPRG %in% 3)))

des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w, nest = TRUE, data = d)
fit_one <- function(sub, covs = COVX, nw = "survey", rule = "S", seed = SEED, folds = NULL, label = "", design = des, data = d) {
  V <- if (rule == "S") 2L else 5L
  set.seed(seed)
  msgs <- character(0)
  fit <- withCallingHandlers(
    svytmle(design, "Y", "A", covs, learners = LIB, subset = sub, arms = "cf", cf_folds = V, g_bound = G_BOUND, level = 0.95,
            nuisance_weights = nw, fold_rule = if (rule == "S") "psu_within_strata" else "whole_strata", strict_folds = TRUE,
            folds = folds, aipw = TRUE, return_oof = TRUE, fold_disagreement = TRUE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  assert_fold_rule(fit, rule, V, strata = data$SDMVSTRA[sub], psu = data$SDMVPSU[sub])
  tm <- fit$results[fit$results$method == "Fully-Aware-CF", ]; ai <- fit$results[fit$results$method == "AIPW-CF", ]
  list(fit = fit, label = label, n = sum(sub), est = tm$b, se = tm$se, df = tm$df, lo = tm$b - qt(0.975, tm$df) * tm$se,
       hi = tm$b + qt(0.975, tm$df) * tm$se, lo_n = tm$b - qnorm(0.975) * tm$se, hi_n = tm$b + qnorm(0.975) * tm$se,
       aipw = ai$b, aipw_se = ai$se, warn = unique(substr(msgs, 1, 70)))
}
show <- function(r) cat(sprintf("%-62s n %5d | TMLE %+.4f (se %.4f; t on %d df [%+.4f, %+.4f]; normal [%+.4f, %+.4f]) | AIPW %+.4f (se %.4f)\n",
                                r$label, r$n, r$est, r$se, r$df, r$lo, r$hi, r$lo_n, r$hi_n, r$aipw, r$aipw_se))
reported <- function(r) {
  f <- r$fit; tg <- f$targeting; o <- f$oof; sub <- which(d$analysed)
  if (length(o$fold) == nrow(d)) o <- lapply(o, function(x) if (length(x) == nrow(d)) x[sub] else x)
  cat("  reported with the estimate; these describe the computation and establish no condition:\n")
  for (a in c("a0", "a1"))
    cat(sprintf("    arm %s: fluctuation %+.5f (truncation level %.2f, within: %s) | S_a(0) %+.3e | J_a %.4f | bound e|S_a(0)|/J_a %.3e | solved: %s\n",
                a, tg$epsilon[[a]], G_BOUND, tg$within_truncation[[a]], tg$score0[[a]], tg$information[[a]],
                exp(1) * abs(tg$score0[[a]]) / tg$information[[a]], tg$solved[[a]]))
  cat(sprintf("    TMLE - AIPW: %+.3f standard errors | difference of the standard errors: %+.3f standard errors\n",
              (r$est - r$aipw) / r$se, (r$se - r$aipw_se) / r$se))
  if (!is.null(f$fold_disagreement)) cat("    disagreement between the folds' fits:", paste(utils::capture.output(print(f$fold_disagreement)), collapse = " "), "\n")
  y <- d$Y[sub]; a <- d$A[sub]; w <- d$w[sub]
  ll <- function(p, z) -(z * log(pmax(p, 1e-12)) + (1 - z) * log(pmax(1 - p, 1e-12)))
  for (v in sort(unique(o$fold))) {
    i <- o$fold == v; qa <- ifelse(a[i] == 1, o$Q1_raw[i], o$Q0_raw[i])
    cat(sprintf("    fold %d: held-out weighted log-loss, outcome fit %.4f, propensity fit %.4f | propensity truncated: %d | outcome fit clipped: %d\n",
                v, sum(w[i] * ll(qa, y[i])) / sum(w[i]), sum(w[i] * ll(o$g_raw[i], a[i])) / sum(w[i]),
                sum(o$g_raw[i] < G_BOUND | o$g_raw[i] > 1 - G_BOUND), sum(o$Q1_raw[i] < 1e-3 | o$Q1_raw[i] > 1 - 1e-3 | o$Q0_raw[i] < 1e-3 | o$Q0_raw[i] > 1 - 1e-3)))
  }
  uw <- tapply(w, paste(d$SDMVSTRA[sub], d$SDMVPSU[sub]), sum)
  cat(sprintf("    largest share of the analysed weight total held by one variance unit: %.4f | covered configuration: %s | warnings: %s\n",
              max(uw) / sum(uw), f$scope$covered, if (length(r$warn)) paste(r$warn, collapse = " | ") else "none"))
}

cat("\n==================== The primary analysis ====================\n")
P <- fit_one(d$analysed, label = "primary: TMLE, rule (S), weighted fits")
show(P); reported(P)
if (MODE == "check") cat(sprintf("  SYNTHETIC check: the contrast of the synthetic model is %+.4f; the estimate is %.2f standard errors from it\n", truth, (P$est - truth) / P$se))
output <- Sys.getenv("SVY_OUTPUT", "output")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
saveRDS(P$fit$folds, file.path(output, sprintf("nhanes-folds-%s.rds", MODE)))

cat("\n==================== Sensitivity analyses ====================\n")
S <- list()
S[["1"]] <- fit_one(d$analysed, nw = "unweighted", folds = P$fit$folds, label = "1. nuisance fits without weights")
if (!QUICK) {
  S[["2"]] <- fit_one(d$analysed, covs = c(COVX, "phq"), label = "2. PHQ-9 indicator added, with a category 'not available'")
  S[["3"]] <- fit_one(d$analysed & d$slp <= 9, label = "3. adults with at most 9 hours")
  S[["4"]] <- fit_one(d$analysed & d$pir_nr == 0, covs = setdiff(COVX, "pir_nr"), label = "4. reported income ratio only")
  S[["5"]] <- fit_one(d$analysed & !(d$RIDEXPRG %in% 3), label = "5. women of unknown pregnancy status left out")

  for (cy in levels(d$cycle)) {
    dc <- d[d$cycle == cy, ]
    dsc <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w, nest = TRUE, data = dc)
    S[[paste0("6.", cy)]] <- fit_one(dc$analysed, covs = setdiff(COVX, "cycle"), design = dsc, data = dc,
                                    label = sprintf("6. cycle %s only, on its own 2-year design (description)", cy))
  }
}
S[["9"]] <- fit_one(d$analysed, rule = "W", label = "9. whole variance strata as folds, rule (W), five folds")
if (!QUICK) S[["10"]] <- fit_one(d$analysed & !d$imputed, label = "10. persons with a filled-in covariate value left out")
for (r in S) show(r)
if (!QUICK) {
  cat("8. twenty further fold draws (seeds 20261124 to 20261143):\n")
  E8 <- vapply(SEEDS_20, function(s) { r <- fit_one(d$analysed, seed = s); c(r$est, r$se) }, numeric(2))
  cat(sprintf("   estimates: min %+.4f, median %+.4f, max %+.4f; standard deviation over the draws %.4f (%.2f of the primary standard error)\n",
              min(E8[1, ]), median(E8[1, ]), max(E8[1, ]), sd(E8[1, ]), sd(E8[1, ]) / P$se))
}

cat("\n7. Availability sensitivity\n")

fu <- P$fit$folds; key <- paste(d$SDMVSTRA, d$SDMVPSU); fold_of <- fu$fold[match(key, paste(fu$stratum, fu$psu))]
el <- which(d$eligible)
X <- as.data.frame(model.matrix(~ ., d[, COVX])[, -1, drop = FALSE]); names(X) <- make.names(names(X))
stopifnot(nrow(X) == nrow(d))
tau <- rep(NA_real_, nrow(d))
for (v in sort(unique(fold_of[an]))) {
  tr <- an[fold_of[an] != v]; te <- el[fold_of[el] %in% v]
  set.seed(SEED + v)
  sl <- suppressWarnings(SuperLearner(d$Y[tr], cbind(A = d$A[tr], X[tr, ]), family = binomial(), SL.library = LIB,
                                      obsWeights = d$w[tr] / mean(d$w[tr])))
  p1 <- predict(sl, newdata = cbind(A = 1, X[te, ]), onlySL = TRUE)$pred; p0 <- predict(sl, newdata = cbind(A = 0, X[te, ]), onlySL = TRUE)$pred
  tau[te] <- p1 - p0
}
avg <- function(ix) sum(d$w[ix] * tau[ix]) / sum(d$w[ix])
el_f <- el[!is.na(tau[el])]
cat(sprintf("   (a) averaged over the population of interest: %+.4f (%d adults; %d not in a fold of the primary fit); over the analysed: %+.4f; difference %+.4f\n",
            avg(el_f), length(el_f), length(el) - length(el_f), avg(an), avg(el_f) - avg(an)))
oo <- P$fit$oof; if (length(oo$fold) == nrow(d)) oo <- lapply(oo, function(x) if (length(x) == nrow(d)) x[an] else x)
cat(sprintf("       consistency: the same average over the analysed from the package's own out-of-fold fits of the primary analysis %+.4f\n",
            sum(d$w[an] * (oo$Q1_raw - oo$Q0_raw)) / sum(d$w[an])))
cat("       (these are averages of untargeted fits; only their difference is the quantity of sensitivity analysis 7(a))\n")

d$no_slp <- as.numeric(is.na(d$slp))
des_b <- subset(svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w, nest = TRUE, data = d), eligible & bmi_obs)
gb <- svyglm(as.formula(paste("Y ~ no_slp +", paste(COVX, collapse = " + "))), design = des_b, family = quasibinomial())
cb <- summary(gb)$coefficients["no_slp", ]
cat(sprintf("   (b) adults with BMI and without sleep hours: %d; log odds ratio of obesity for them, given the covariates, %+.3f (se %.3f)\n",
            sum(d$eligible & d$bmi_obs & d$no_slp == 1), cb[["Estimate"]], cb[["Std. Error"]]))
if (MODE == "check") cat("\nCHECK MODE: every figure above is computed on a SYNTHETIC outcome and says nothing about sleep and obesity.\n")
