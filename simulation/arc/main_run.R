PINNED <- c(svytmle = "0.1.3.9000", tmle = "2.1.1", SuperLearner = "2.0.29", survey = "4.4.8",
            gam = "1.22.6", glmnet = "4.1.10", nnls = "1.6")
FROZEN <- c("simulation/dgp.R" = "1be6d44b96deb1a9b1e9a0ba1f444c66e0a20283b697e538d48bdfb5ec9feb45",
            "simulation/dgp2.R" = "87aa5aca45f24e9908c871e134485859899d8d2e9b67c60356727ada48df0eb8",
            "audit/reference_estimators.R" = "022188ed13a8899d31ed1ac30cef3dfb37792cf47787f95bee0e6b6d48469d52",
            "audit/assert_fold_rule.R" = "9ea1d7a0e47ca064066f0b11465fa3cbbb77e69f0525ac8033df6da28141da3b")
KE <- 1250L
NSAM <- 4L
LIB <- c("SL.glm", "SL.gam", "SL.glmnet"); COVS <- c("age", "sex", "grp", "inc", "nr")
TOL_SHORTCUT <- c(d_tmle = 1e-8, d_tmle_se = 1e-8)

svy_root <- function() normalizePath(Sys.getenv("SVY_ROOT", "."), winslash = "/")

sha256_file <- function(f) {
  if (exists("sha256sum", envir = asNamespace("tools"), inherits = FALSE)) return(unname(tools::sha256sum(f)))
  vapply(f, function(x) sub("[ *].*$", "", system2("sha256sum", shQuote(x), stdout = TRUE)[1]), "", USE.NAMES = FALSE)
}

installed_version <- function(package) {
  path <- find.package(package, quiet = TRUE)
  if (!length(path)) return("missing")
  as.character(package_version(read.dcf(file.path(path[1L], "DESCRIPTION"), fields = "Version")[1L, 1L]))
}

svy_setup <- function(root = svy_root()) {
  lib <- Sys.getenv("SVY_LIB", "")
  if (nzchar(lib)) .libPaths(c(normalizePath(lib, winslash = "/", mustWork = TRUE), .libPaths()))
  found <- vapply(names(FROZEN), function(f) {
    p <- file.path(root, f); if (file.exists(p)) sha256_file(p) else NA_character_ }, "")
  bad <- names(FROZEN)[is.na(found) | found != FROZEN]
  if (length(bad)) stop("ASSERTION: a frozen file differs from its recorded SHA-256 or is missing: ", paste(bad, collapse = ", "))
  ver <- vapply(names(PINNED), installed_version, "")
  bad <- names(PINNED)[ver == "missing" | ver != vapply(PINNED, function(v) as.character(package_version(v)), "")]
  if (length(bad))
    stop("ASSERTION: not the pinned version: ", paste(sprintf("%s %s (pinned %s)", bad, ver[bad], PINNED[bad]), collapse = "; "))
  suppressPackageStartupMessages({ library(survey); library(SuperLearner); library(svytmle) })
  for (f in c("simulation/dgp.R", "simulation/dgp2.R", "audit/reference_estimators.R", "audit/assert_fold_rule.R"))
    source(file.path(root, f), local = globalenv())
  invisible(ver)
}

svy_describe <- function(root = svy_root()) {
  ver <- vapply(names(PINNED), installed_version, "")
  c(sprintf("%s | %s", R.version.string, paste(sprintf("%s %s", names(ver), ver), collapse = " | ")),
    sprintf("SHA-256: this engine %s | input checksums verified",
            substr(sha256_file(file.path(root, "simulation", "arc", "main_run.R")), 1, 16)))
}

result_file <- function(out, scenario, H, k, j) file.path(out, sprintf("%s_H%d", scenario, H), sprintf("k%04d_j%d.rds", k, j))
fail_file <- function(out, scenario, H, k, j) file.path(out, "failed", sprintf("%s_H%d_k%04d_j%d.txt", scenario, H, k, j))
save_rep <- function(x, f) {
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(f, ".tmp", Sys.getpid())
  saveRDS(x, tmp)
  if (!file.rename(tmp, f)) stop("cannot move ", tmp, " to ", f)
}

pair_var <- function(z, stratum, unit) {
  t <- rowsum(z, paste(stratum, unit, sep = "."))[, 1]; s <- sub("\\..*$", "", names(t))
  sum(tapply(t, s, function(x) { stopifnot(length(x) == 2L); (x[1] - x[2])^2 }))
}

run_fit <- function(s, unit_col, seed, nw, rule, folds = NULL, folds_expected = NULL, check_fits = FALSE, alt_col = NULL) {
  des <- eval(bquote(survey::svydesign(ids = ~.(as.name(unit_col)), strata = ~vstratum, weights = ~w, data = s, nest = TRUE)))
  V <- if (rule == "S") 2L else 5L
  msgs <- character(0)
  t0 <- proc.time()[3]
  set.seed(seed)
  fit <- withCallingHandlers(
    svytmle(des, "Y", "A", COVS, learners = LIB, arms = "cf", cf_folds = V, g_bound = 0.05, level = 0.95,
            nuisance_weights = nw, fold_rule = if (rule == "S") "psu_within_strata" else "whole_strata",
            strict_folds = TRUE, folds = folds, aipw = TRUE, return_oof = TRUE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  secs <- proc.time()[3] - t0

  assert_fold_rule(fit, rule, V, strata = s$vstratum, psu = s[[unit_col]])
  o <- fit$oof
  if (is.null(folds_expected)) {
    set.seed(seed)
    folds_expected <- if (rule == "S") ref$folds_within(s$vstratum, s[[unit_col]], V) else ref$folds_whole(s$vstratum, s[[unit_col]], V)
  }
  r <- ref$estimate(s$Y, s$A, s$w, list(Q1 = o$Q1_raw, Q0 = o$Q0_raw, g = o$g_raw), seq_len(nrow(s)),
                    s$vstratum, s[[unit_col]], s$w)
  d_fit <- NA_real_
  if (check_fits) {
    tw <- if (nw == "survey") function(tr, v) ref$train_weights(s$w, s$vstratum, s[[unit_col]], folds_expected, v) else NULL
    raw <- suppressWarnings(ref$oof_superlearner(ref$encode(s[, COVS]), s$Y, s$A, folds_expected, LIB, tw))
    d_fit <- max(abs(o$Q1_raw - raw$Q1), abs(o$Q0_raw - raw$Q0), abs(o$g_raw - raw$g))
  }
  alt <- c(NA_real_, NA_real_)
  if (!is.null(alt_col)) {
    ra <- ref$estimate(s$Y, s$A, s$w, list(Q1 = o$Q1_raw, Q0 = o$Q0_raw, g = o$g_raw), seq_len(nrow(s)),
                       s$vstratum, s[[alt_col]], s$w)
    alt <- c(ra$tmle[["var"]], ra$aipw[["var"]])
  }
  tm <- fit$results[fit$results$method == "Fully-Aware-CF", ]; ai <- fit$results[fit$results$method == "AIPW-CF", ]

  eQ <- eg <- numeric(0)
  for (v in sort(unique(o$fold))) {
    i <- o$fold == v; wv <- s$w[i]
    eQ <- c(eQ, sqrt(sum(wv * ((o$Q1[i] - s$Q01[i])^2 + (o$Q0[i] - s$Q00[i])^2)) / sum(wv)))
    eg <- c(eg, sqrt(sum(wv * (o$g[i] - s$g0[i])^2) / sum(wv)))
  }
  ft <- fit$folds[order(fit$folds$stratum, fit$folds$psu), ]
  list(row = data.frame(
    nw = nw, rule = rule, labels = unit_col, shortcut = FALSE,
    tmle = tm$b, tmle_var = tm$se^2, aipw = ai$b, aipw_var = ai$se^2, df = tm$df,
    alt_tmle_var = alt[1], alt_aipw_var = alt[2],
    d_aipw = abs(ai$b - r$aipw[["psi"]]), d_aipw_var = abs(ai$se^2 - r$aipw[["var"]]),
    d_tmle = abs(tm$b - r$tmle[["psi"]]), d_tmle_se = abs(tm$se - sqrt(r$tmle[["var"]])),
    d_eps = max(abs(fit$targeting$epsilon - r$eps)), d_score0 = max(abs(fit$targeting$score0 - r$score0)),
    d_info = max(abs(fit$targeting$information - r$information)), d_fit = d_fit,
    folds_ok = identical(as.integer(o$fold), as.integer(folds_expected)),
    share_ok = identical(fit$cf_diagnostics$g_raw_outside, r$g_outside),
    fold_rule_asserted = TRUE,
    eps0 = fit$targeting$epsilon[["a0"]], eps1 = fit$targeting$epsilon[["a1"]],
    S0_0 = fit$targeting$score0[["a0"]], S0_1 = fit$targeting$score0[["a1"]],
    J_0 = fit$targeting$information[["a0"]], J_1 = fit$targeting$information[["a1"]],
    resid = max(abs(fit$targeting$score_at_epsilon)), solved = all(fit$targeting$solved),
    within = all(fit$targeting$within_truncation), g_out = fit$cf_diagnostics$g_raw_outside,
    q_out = fit$cf_diagnostics$q_raw_outside, g_raw_min = fit$cf_diagnostics$g_raw_min, g_raw_max = fit$cf_diagnostics$g_raw_max,
    eQ_max = max(eQ), eg_max = max(eg), prod_fold = max(eQ * eg), prod_cross = max(eQ) * max(eg),
    covered = fit$scope$covered, secs = secs, n_warn = length(msgs),
    warn = paste(unique(substr(msgs, 1, 60)), collapse = " | "),
    fold_key = paste(ft$fold, collapse = ""), stringsAsFactors = FALSE),
    folds = fit$folds, fold_vec = o$fold, oof = o)
}

one_replicate <- function(scenario, H, k, j) {
  t_task <- proc.time()[3]; invisible(gc(reset = TRUE))
  stopifnot(scenario %in% c("A", "B", "C", "E4", "stress-A", "stress-B"), H %in% c(60L, 30L), j >= 1L, j <= 9L)
  model <- if (startsWith(scenario, "stress-")) 1L else 2L
  sc <- sub("^stress-", "", scenario)
  if (model == 2L) {
    p <- dgp2_params(sc, H); Psi <- dgp2_centre(p)$Psi
    t_pop <- system.time(P <- dgp2_population(p, seed = 1000000L + k))[["elapsed"]]
  } else {
    p <- dgp_params(sc, H); Psi <- dgp_centre(p)$Psi
    t_pop <- system.time(P <- dgp_population(p, seed = 1000000L + k))[["elapsed"]]
  }
  s <- dgp_sample(P, p, seed = 2000000L + 10L * k + j)
  s <- dgp_release_E(s, seed = 3000000L + 10L * k + j)
  seed <- 5000000L + 100L * k + j
  npsu <- table(paste(s$vstratum, s$vunit))
  meta <- data.frame(blocks = H, pop = k, sam = j, Psi = Psi, Psi_N = P$Psi_N, pop_exposure = P$exposure,
                     pop_outcome = P$outcome, n = nrow(s), n_psu_min = min(npsu), n_psu_max = max(npsu),
                     w_cv = sd(s$w) / mean(s$w), exposed_w = sum(s$w * s$A) / sum(s$w),
                     outcome_w = sum(s$w * s$Y) / sum(s$w), g0_min = min(s$g0), g0_max = max(s$g0), t_pop = t_pop)
  psi_or <- sum(s$w * s$phi) / sum(s$w); z <- s$w * (s$phi - psi_or) / sum(s$w)
  rm(P); invisible(gc())
  first <- k <= KE
  releases <- switch(scenario,
                     B = if (first) c(B = "vunit", E = "vunit_E") else c(B = "vunit"),
                     E4 = c(E4 = "vunit_E", E4w = "vunit"),
                     stats::setNames("vunit", scenario))
  with_alt <- scenario %in% c("B", "E4")
  W_here <- scenario == "B" && H == 60L && first
  other <- function(uc) if (uc == "vunit") "vunit_E" else "vunit"
  rows <- list(); fW <- NULL
  for (rel in names(releases)) {
    uc <- releases[[rel]]; ac <- if (with_alt) other(uc) else NULL
    v_or <- pair_var(z, s$vstratum, s[[uc]])
    v_or_alt <- if (with_alt) pair_var(z, s$vstratum, s[[ac]]) else NA_real_
    chk <- j == 1L && k %% 50L == 1L
    f_w <- run_fit(s, uc, seed, "survey", "S", check_fits = chk, alt_col = ac)
    f_u <- run_fit(s, uc, seed, "unweighted", "S", folds = f_w$folds, folds_expected = f_w$fold_vec, alt_col = ac)
    rr <- list(f_w$row, f_u$row)
    if (W_here && rel == "B") {
      fW <- run_fit(s, uc, seed, "survey", "W", alt_col = ac)
      rr[[3]] <- fW$row
    }
    if (W_here && rel == "E") {

      bad <- unlist(fW$row[names(TOL_SHORTCUT)]) > TOL_SHORTCUT
      if (any(bad)) stop(sprintf("ASSERTION: the reference does not reproduce the package's rule (W) fit on the labels of B (%s)",
                                 paste(sprintf("%s %.2e", names(TOL_SHORTCUT), unlist(fW$row[names(TOL_SHORTCUT)])), collapse = ", ")))
      o <- fW$oof
      rs <- ref$estimate(s$Y, s$A, s$w, list(Q1 = o$Q1_raw, Q0 = o$Q0_raw, g = o$g_raw), seq_len(nrow(s)),
                         s$vstratum, s$vunit_E, s$w)
      sr <- fW$row
      sr$labels <- "vunit_E"; sr$shortcut <- TRUE
      sr$tmle <- rs$tmle[["psi"]]; sr$tmle_var <- rs$tmle[["var"]]; sr$aipw <- rs$aipw[["psi"]]; sr$aipw_var <- rs$aipw[["var"]]
      sr$alt_tmle_var <- fW$row$tmle_var; sr$alt_aipw_var <- fW$row$aipw_var
      sr[c("d_aipw", "d_aipw_var", "d_tmle", "d_tmle_se", "d_eps", "d_score0", "d_info", "d_fit")] <- NA_real_
      sr$secs <- 0
      rr[[3]] <- sr
    }
    rows[[length(rows) + 1L]] <- cbind(scenario = rel, model = model, meta, oracle = psi_or, oracle_var = v_or,
                                       alt_oracle_var = v_or_alt, do.call(rbind, rr), row.names = NULL)
  }
  out <- do.call(rbind, rows)
  g <- gc()
  out$mem_peak_mb <- sum(g[, 6])
  out$rss_peak_mb <- if (file.exists("/proc/self/status")) {
    l <- grep("^VmHWM", readLines("/proc/self/status"), value = TRUE); as.numeric(gsub("[^0-9]", "", l)) / 1024 } else NA_real_
  out$secs_replicate <- proc.time()[3] - t_task
  out
}

main <- function(args) {
  root <- svy_root()
  out <- normalizePath(Sys.getenv("SVY_RESULTS", file.path(root, "output", "simulation")), winslash = "/", mustWork = FALSE)
  cores <- as.integer(Sys.getenv("SVY_CORES", Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
  if (is.na(cores) || cores < 1L || .Platform$OS.type == "windows") cores <- 1L
  st <- tryCatch({ svy_setup(root); 0L }, error = function(e) {
    message(conditionMessage(e)); if (grepl("^ASSERTION", conditionMessage(e))) 3L else 1L })
  if (st) quit(save = "no", status = st)
  cat(paste0("[main run] ", svy_describe(root), "\n"), sep = "")
  if (length(args) >= 1L && args[1] == "task") {
    stopifnot(length(args) >= 3L)
    T <- utils::read.delim(args[2], colClasses = c("character", "integer", "integer", "integer"))
    stopifnot(identical(names(T), c("scenario", "blocks", "k_from", "k_to")))
    i <- as.integer(args[3])
    mx <- Sys.getenv("SLURM_ARRAY_TASK_MAX")
    if (nzchar(mx) && as.integer(mx) > nrow(T)) {
      message(sprintf("the array reaches task %s but the tasks file has %d lines", mx, nrow(T))); quit(save = "no", status = 1L) }
    if (is.na(i) || i < 1L || i > nrow(T)) { message("no line ", args[3], " in ", args[2]); quit(save = "no", status = 1L) }
    tk <- T[i, ]
    reps <- expand.grid(j = seq_len(NSAM), k = tk$k_from:tk$k_to)
    files <- result_file(out, tk$scenario, tk$blocks, reps$k, reps$j)
    todo <- which(!file.exists(files))
    cat(sprintf("[task %d] %s at %d blocks, populations %d to %d: %d replicates, %d already done, %d to run on %d cores\n",
                i, tk$scenario, tk$blocks, tk$k_from, tk$k_to, nrow(reps), nrow(reps) - length(todo), length(todo), cores))
    run1 <- function(r) {
      t0 <- proc.time()[3]
      res <- tryCatch({
        x <- one_replicate(tk$scenario, tk$blocks, reps$k[r], reps$j[r]); save_rep(x, files[r])
        cat(sprintf("%s %s H=%d k=%d j=%d: %d rows, %.0f s, peak %.0f MB\n", format(Sys.time(), "%H:%M:%S"), tk$scenario,
                    tk$blocks, reps$k[r], reps$j[r], nrow(x), proc.time()[3] - t0, x$mem_peak_mb[1]))
        "ok" }, error = function(e) paste("ERROR:", conditionMessage(e)))
      ff <- fail_file(out, tk$scenario, tk$blocks, reps$k[r], reps$j[r])
      if (identical(res, "ok")) { if (file.exists(ff)) unlink(ff) } else {
        dir.create(dirname(ff), recursive = TRUE, showWarnings = FALSE); writeLines(res, ff)
        cat(sprintf("%s %s H=%d k=%d j=%d FAILED: %s\n", format(Sys.time(), "%H:%M:%S"), tk$scenario, tk$blocks,
                    reps$k[r], reps$j[r], res)) }
      res
    }
    res <- if (cores > 1L) parallel::mclapply(todo, run1, mc.cores = cores, mc.preschedule = FALSE) else lapply(todo, run1)
    ok <- vapply(res, function(x) identical(x, "ok"), logical(1))
    asserted <- vapply(res, function(x) is.character(x) && grepl("ASSERTION|fold rule \\(", x[1]), logical(1))
    cat(sprintf("[task %d] finished %s: %d of %d replicates written, %d failed%s\n", i, format(Sys.time(), "%H:%M:%S"),
                sum(ok), length(todo), sum(!ok), if (any(asserted)) " (a simulation input or design check failed)" else ""))
    quit(save = "no", status = if (any(asserted)) 3L else if (!all(ok)) 1L else 0L)
  } else if (length(args) >= 5L && args[1] == "one") {
    sc <- args[2]; H <- as.integer(args[3]); k <- as.integer(args[4]); j <- as.integer(args[5])
    f <- result_file(out, sc, H, k, j)
    if (file.exists(f)) { cat("exists, not computed again:", f, "\n"); quit(save = "no", status = 0L) }
    x <- one_replicate(sc, H, k, j); save_rep(x, f)
    print(x[, c("scenario", "rule", "nw", "tmle", "tmle_var", "aipw", "oracle", "secs")], row.names = FALSE)
    cat(sprintf("written: %s (%.0f s, peak %.0f MB)\n", f, x$secs_replicate[1], x$mem_peak_mb[1]))
  } else {
    message("usage: main_run.R task <tasks file> <line> | one <scenario> <blocks> <k> <j>"); quit(save = "no", status = 1L)
  }
}

if (!identical(Sys.getenv("SVY_SOURCE_ONLY"), "1")) main(commandArgs(trailingOnly = TRUE))
