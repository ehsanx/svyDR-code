args <- commandArgs(trailingOnly = TRUE)
f <- if (length(args) >= 1L) args[1] else file.path("results", "main_run_results.rds")
R <- readRDS(f)
if (!isTRUE(attr(R, "complete"))) stop("these results are not marked complete by simulation/arc/collect.R: nothing is computed from part of the run")
C0 <- 0.93; Z_LIM <- 2
TOL <- c(d_aipw = 1e-12, d_aipw_var = 1e-12, d_tmle = 1e-8, d_tmle_se = 1e-8, d_eps = 1e-6, d_score0 = 1e-12, d_info = 1e-12)

PLAN <- data.frame(scenario = c("A", "B", "A", "B", "C", "C", "E", "E", "E4", "E4", "E4w", "E4w", "stress-A", "stress-A", "stress-B"),
                   blocks = c(60, 60, 30, 30, 60, 30, 60, 30, 60, 30, 60, 30, 60, 30, 60),
                   reps = c(4000, 4000, 2000, 2000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000))
R$cell <- paste(R$scenario, R$blocks)
have <- tapply(paste(R$pop, R$sam), R$cell, function(x) length(unique(x)))
for (i in seq_len(nrow(PLAN))) {
  cl <- paste(PLAN$scenario[i], PLAN$blocks[i])
  if (!cl %in% names(have) || have[[cl]] != PLAN$reps[i])
    stop(sprintf("cell %s has %s replicates, expected %d", cl, if (cl %in% names(have)) have[[cl]] else 0, PLAN$reps[i]))
}
w6 <- R[R$rule == "W", ]
stopifnot(setequal(unique(w6$cell), c("B 60", "E 60")), nrow(w6) == 2000L)

pop_se <- function(x, pop) { m <- tapply(x, pop, mean); sd(m) / sqrt(length(m)) }
coverage <- function(ind, pop, c0 = C0) {
  p <- mean(ind); s <- pop_se(ind, pop); K <- length(unique(pop)); m <- length(ind) / K
  inside <- p > 0 && p < 1 && s > 0
  n_eff <- if (inside) p * (1 - p) / s^2 else Inf
  s0 <- if (inside) s * sqrt(c0 * (1 - c0) / (p * (1 - p))) else 0
  if (is.finite(n_eff)) {
    ctr <- (p + Z_LIM^2 / (2 * n_eff)) / (1 + Z_LIM^2 / n_eff)
    hw <- Z_LIM * sqrt(p * (1 - p) / n_eff + Z_LIM^2 / (4 * n_eff^2)) / (1 + Z_LIM^2 / n_eff)
    L <- ctr - hw; U <- ctr + hw
  } else { L <- U <- p }
  cls <- if (p - 2 * s0 >= c0) "adequate" else if (p + 2 * s0 < c0) "inadequate" else "inconclusive"
  icc <- if (inside) (s^2 * K * m / (p * (1 - p)) - 1) / (m - 1) else NA_real_
  list(p = p, s = s, L = L, U = U, cls = cls, n_eff = n_eff, icc = icc, n = length(ind), K = K)
}
fmt_cov <- function(cv) sprintf("%.4f (%.4f) [%.4f, %.4f] %s", cv$p, cv$s, cv$L, cv$U, cv$cls)
ratio_se <- function(v, e2, pop) {
  r <- mean(v) / mean(e2); g <- tapply(v, pop, mean) - r * tapply(e2, pop, mean)
  c(r = r, se = sd(g) / sqrt(length(g)) / mean(e2))
}

ESTN <- c("1 oracle", "2 AIPW, rule (S), weighted fits", "3 TMLE, rule (S), weighted fits (the application's)",
          "4 AIPW, rule (S), unweighted fits", "5 TMLE, rule (S), unweighted fits", "6 TMLE, rule (W), weighted fits")
key_cols <- c("scenario", "blocks", "pop", "sam", "model", "Psi", "Psi_N")
mk <- function(d, est, b, v, alt, extra = NULL) {
  x <- d[, key_cols]; x$est <- est; x$b <- b; x$v <- v; x$alt_v <- alt; x$oracle <- d$oracle
  if (is.null(extra)) { x$aipw_same <- NA_real_; x$fluct <- NA_real_; x$eQ <- NA_real_; x$eg <- NA_real_; x$pf <- NA_real_; x$pc <- NA_real_ }
  else { x$aipw_same <- extra$aipw; x$fluct <- pmax(abs(extra$eps0), abs(extra$eps1)); x$eQ <- extra$eQ_max; x$eg <- extra$eg_max
         x$pf <- extra$prod_fold; x$pc <- extra$prod_cross }
  x
}
Sw <- R[R$rule == "S" & R$nw == "survey", ]; Su <- R[R$rule == "S" & R$nw == "unweighted", ]; Ww <- R[R$rule == "W", ]
EST <- rbind(mk(Sw, 1L, Sw$oracle, Sw$oracle_var, Sw$alt_oracle_var),
             mk(Sw, 2L, Sw$aipw, Sw$aipw_var, Sw$alt_aipw_var, Sw), mk(Sw, 3L, Sw$tmle, Sw$tmle_var, Sw$alt_tmle_var, Sw),
             mk(Su, 4L, Su$aipw, Su$aipw_var, Su$alt_aipw_var, Su), mk(Su, 5L, Su$tmle, Su$tmle_var, Su$alt_tmle_var, Su),
             mk(Ww, 6L, Ww$tmle, Ww$tmle_var, Ww$alt_tmle_var, Ww))
EST$aipw_same[EST$est %in% c(2L, 4L)] <- NA_real_
EST$component <- ifelse(EST$model == 1L, "stress test", "baseline")
EST$se <- sqrt(EST$v)
EST$qt <- qt(0.975, EST$blocks / 2); EST$qn <- qnorm(0.975)
EST$cov_t_m <- abs(EST$b - EST$Psi) <= EST$qt * EST$se
EST$cov_t_d <- abs(EST$b - EST$Psi_N) <= EST$qt * EST$se
EST$cov_n_m <- abs(EST$b - EST$Psi) <= EST$qn * EST$se
EST$cov_n_d <- abs(EST$b - EST$Psi_N) <= EST$qn * EST$se
CELLS <- unique(EST[, c("component", "scenario", "blocks")])
CELLS <- CELLS[order(CELLS$component, match(CELLS$scenario, c("A", "B", "C", "E", "E4", "E4w", "stress-A", "stress-B")), -CELLS$blocks), ]

cat("Main simulation\n")
cat(sprintf("floor %.2f for a nominal 0.95; limits: Wilson's with z = %d on the effective number of replicates; standard errors from population means\n", C0, Z_LIM))
TASKS <- utils::read.delim(file.path("simulation", "arc", "tasks.tsv"))
n_pop <- sum(TASKS$k_to - TASKS$k_from + 1L); n_sam <- length(unique(R$sam))
cat(sprintf("task manifest: %d tasks, %s population instances, %d draws each: %s underlying draws; some releases reuse the same draws\n",
            nrow(TASKS), format(n_pop, big.mark = ","), n_sam, format(n_pop * n_sam, big.mark = ",")))
cat(sprintf("aggregate: %s saved estimator rows, %s with a separate package fit and %s reconstructed without one\n",
            format(nrow(R), big.mark = ","), format(sum(!R$shortcut), big.mark = ","), format(sum(R$shortcut), big.mark = ",")))

cat("\n==================== PART I: implementation checks ====================\n")
cat("tolerances: AIPW estimate and variance, S_a(0), J_a 1e-12; TMLE estimate and standard error 1e-8; fluctuation 1e-6; folds exact\n")
cat("\n-- 1. The package against the reference, every fit (the shortcut rows of estimator 6 in E have no package fit of their own) --\n")
R$fitcell <- paste0(R$cell, ", rule ", R$rule, ", ", R$nw)
for (cl in unique(R$fitcell)) {
  d <- R[R$fitcell == cl & !R$shortcut, ]
  if (!nrow(d)) next
  worst <- vapply(names(TOL), function(nm) max(d[[nm]]), numeric(1)); over <- sum(vapply(names(TOL), function(nm) sum(d[[nm]] > TOL[[nm]]), numeric(1)))
  cat(sprintf("%-28s %5d fits | over a tolerance: %d | largest: %s\n", cl, nrow(d), over,
              paste(sprintf("%s %.1e", names(worst), worst), collapse = ", ")))
}
cat(sprintf("\n-- 2. Folds and flags over all %d package fits --\n", sum(!R$shortcut)))
P <- R[!R$shortcut, ]
cat(sprintf("folds equal to an independent draw: %d | g share equal: %d | fold rule asserted: %d | covered configuration: %d | df = blocks/2: %d\n",
            sum(P$folds_ok), sum(P$share_ok), sum(P$fold_rule_asserted), sum(P$covered), sum(P$df == P$blocks / 2)))
cat(sprintf("both targeting equations solved: %d | fluctuation within the truncation level: %d | largest score left %.1e\n",
            sum(P$solved), sum(P$within), max(P$resid)))
nw_out <- aggregate(within ~ fitcell, P, function(x) sum(!x)); nw_out <- nw_out[nw_out$within > 0, ]
if (nrow(nw_out)) { cat("fits without the flag 'within', by cell:\n"); print(nw_out, row.names = FALSE) }
dfit <- R$d_fit[!is.na(R$d_fit)]
cat(sprintf("direct refits of the learners (first sample of every 50th population): %d, largest difference %.1e\n", length(dfit), if (length(dfit)) max(dfit) else NA))
cat(sprintf("raw outcome predictions outside the clipping bounds: %d fits | largest share of raw propensities outside the bounds %.4f; smallest raw propensity %.4f\n",
            sum(P$q_out > 0), max(P$g_out), min(P$g_raw_min)))
cat("\n-- 3. Warnings, by message and cell --\n")
W <- P[P$n_warn > 0, ]
if (nrow(W)) print(aggregate(list(fits = W$n_warn), list(message = W$warn, cell = W$cell), length), row.names = FALSE) else cat("none\n")
cat("\n-- 4. Targets of Section 2 (one row per replicate) --\n")
U <- R[!duplicated(R[, c("scenario", "blocks", "pop", "sam")]), ]
for (cl in unique(U$cell)) {
  d <- U[U$cell == cl, ]
  cat(sprintf("%-12s exposure %.4f outcome %.4f in the populations | n %d to %d, persons per PSU %d to %d | weight CV %.2f | g0 %.3f to %.3f\n",
              cl, mean(d$pop_exposure), mean(d$pop_outcome), min(d$n), max(d$n), min(d$n_psu_min), max(d$n_psu_max), mean(d$w_cv), min(d$g0_min), max(d$g0_max)))
}
cat("\n-- 5. Time and memory --\n")
tt <- aggregate(secs ~ cell + rule + nw, P, mean)
names(tt)[4] <- "mean seconds per fit"
print(tt, row.names = FALSE)
cat(sprintf("processor-hours in fits %.0f, in replicates %.0f | largest peak memory of a replicate: R %.0f MB, resident %s MB\n",
            sum(P$secs) / 3600, sum(U$secs_replicate) / 3600, max(U$mem_peak_mb), if (all(is.na(U$rss_peak_mb))) "NA" else sprintf("%.0f", max(U$rss_peak_mb, na.rm = TRUE))))

cat("\n==================== PART II: the estimators ====================\n")
cat("Coverage: estimate (Monte Carlo standard error) [score limits] classification against the floor.\n")
cat("Part III summarizes the 60-block baseline settings.\n")
GATE <- list()
for (r in seq_len(nrow(CELLS))) {
  cs <- CELLS[r, ]
  cat(sprintf("\n-- %s, scenario %s, %d blocks --\n", cs$component, cs$scenario, cs$blocks))
  for (e in sort(unique(EST$est[EST$component == cs$component & EST$scenario == cs$scenario & EST$blocks == cs$blocks]))) {
    d <- EST[EST$component == cs$component & EST$scenario == cs$scenario & EST$blocks == cs$blocks & EST$est == e, ]
    em <- d$b - d$Psi; ed <- d$b - d$Psi_N
    rm_ <- ratio_se(d$v, em^2, d$pop); rd_ <- ratio_se(d$v, ed^2, d$pop)
    ctm <- coverage(d$cov_t_m, d$pop); ctd <- coverage(d$cov_t_d, d$pop)
    cnm <- coverage(d$cov_n_m, d$pop); cnd <- coverage(d$cov_n_d, d$pop)
    if (cs$component == "baseline" && cs$blocks == 60 && e == 3L && cs$scenario %in% c("A", "B"))
      GATE[[cs$scenario]] <- list(model = ctm, design = ctd)
    cat(sprintf("%s: %d replicates, %d populations\n", ESTN[e], nrow(d), length(unique(d$pop))))
    cat(sprintf("   model centre:  bias %+.5f (%.5f)  sd %.5f  mean variance estimate / MSE %.3f (%.3f)\n",
                mean(em), pop_se(em, d$pop), sd(d$b), rm_[["r"]], rm_[["se"]]))
    cat(sprintf("   design centre: bias %+.5f (%.5f)  sd of (estimate - centre) %.5f  mean variance estimate / MSE %.3f (%.3f)\n",
                mean(ed), pop_se(ed, d$pop), sd(ed), rd_[["r"]], rd_[["se"]]))
    cat(sprintf("   coverage, t on %d df:  model centre %s | design centre %s\n", cs$blocks / 2, fmt_cov(ctm), fmt_cov(ctd)))
    cat(sprintf("   coverage, normal:      model centre %s | design centre %s\n", fmt_cov(cnm), fmt_cov(cnd)))
    cat(sprintf("   effective replicates and intraclass correlation (t, model centre): %.0f, %.3f\n", ctm$n_eff, ctm$icc))
    if (e > 1L) {
      dd <- (d$b - d$oracle) / d$se
      cat(sprintf("   distance from the oracle / se: mean %+.4f (%.4f), root mean square %.3f, 90th percentile of |.| %.3f\n",
                  mean(dd), pop_se(dd, d$pop), sqrt(mean(dd^2)), unname(stats::quantile(abs(dd), 0.9))))
    }
    if (e %in% c(3L, 5L, 6L)) {
      ta <- (d$b - d$aipw_same) / d$se
      cat(sprintf("   TMLE - AIPW on the same fits / se: mean %+.4f, largest |.| %.3f | fluctuation: mean %.4f, largest %.4f\n",
                  mean(ta), max(abs(ta)), mean(d$fluct), max(d$fluct)))
    }
    cat(sprintf("   (design centre - model centre) / se: mean %+.3f, sd %.3f\n", mean((d$Psi_N - d$Psi) / d$se), sd((d$Psi_N - d$Psi) / d$se)))
  }
}

cat("\n-- Errors of the fits against the true pooled regressions, at 30 and 60 blocks side by side --\n")
cat("weighted root mean square distance over the held-out persons, the larger of the folds; products against the estimator's standard error;\n")
cat("means with their standard errors from population means\n")
FE <- EST[EST$est %in% c(3L, 5L, 6L), ]
for (cs in unique(paste(FE$component, FE$scenario, FE$est, sep = "|"))) {
  pr <- strsplit(cs, "|", fixed = TRUE)[[1]]
  line <- character(0)
  for (H in c(30, 60)) {
    d <- FE[FE$component == pr[1] & FE$scenario == pr[2] & FE$est == as.integer(pr[3]) & FE$blocks == H, ]
    if (!nrow(d)) { line <- c(line, sprintf("%d blocks: not run", H)); next }
    line <- c(line, sprintf("%d blocks: outcome %.4f (%.4f) propensity %.4f (%.4f) product in a fold / se %.4f (%.4f) across folds / se %.4f (%.4f)", H,
                            mean(d$eQ), pop_se(d$eQ, d$pop), mean(d$eg), pop_se(d$eg, d$pop), mean(d$pf / d$se), pop_se(d$pf / d$se, d$pop),
                            mean(d$pc / d$se), pop_se(d$pc / d$se, d$pop)))
  }
  cat(sprintf("%s, %s, estimator %s fits:\n   %s\n   %s\n", pr[1], pr[2], pr[3], line[1], line[2]))
}

cat("\n-- The two releases of the certainty strata, sample by sample --\n")
cat("variance estimate with whole PSUs minus with the split release; mean (standard error from population means), against the model\n")
suppressMessages({ source(file.path("simulation", "dgp.R")); source(file.path("simulation", "dgp2.R")) })
for (pair in list(c("B", "E", "B"), c("E4w", "E4", "E4"))) {
  for (H in c(60, 30)) {
    sf <- dgp2_shortfall_E(dgp2_params(pair[3], H))
    cat(sprintf("%s minus %s at %d blocks (model: %.2e, of which shortfall %.2e and fixed difference %.2e):\n", pair[1], pair[2], H,
                sf$whole_minus_split, sf$shortfall, sf$fixed_difference))
    for (e in 1:6) {
      a <- EST[EST$scenario == pair[1] & EST$blocks == H & EST$est == e, ]; b <- EST[EST$scenario == pair[2] & EST$blocks == H & EST$est == e, ]
      if (!nrow(a) || !nrow(b)) next
      m <- merge(a[, c("pop", "sam", "v", "alt_v")], b[, c("pop", "sam", "v", "alt_v")], by = c("pop", "sam"), suffixes = c(".w", ".s"))
      dv <- m$v.w - m$v.s; da <- m$alt_v.s - m$v.s
      cat(sprintf("   estimator %d: %d samples, separate fits %.2e (%.2e)%s\n", e, nrow(m), mean(dv), pop_se(dv, m$pop),
                  if (all(!is.na(da))) sprintf(" | same fits, labels changed %.2e (%.2e)", mean(da), pop_se(da, m$pop)) else ""))
    }
  }
}

cat("\n==================== PART III: baseline coverage at 60 blocks ====================\n")
cat("Estimator 3 (TMLE, rule (S), weighted fits), the interval with the t quantile on 30 degrees of freedom, scenarios A and B of the baseline at 60 blocks.\n")
for (sc in c("A", "B")) {
  g <- GATE[[sc]]
  cat(sprintf("%s: model centre %s; s %.4f, effective replicates %.0f, intraclass correlation %.3f\n", sc, fmt_cov(g$model), g$model$s, g$model$n_eff, g$model$icc))
  cat(sprintf("   design centre %s\n", fmt_cov(g$design)))
}
