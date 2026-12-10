Sys.setenv(SVY_SOURCE_ONLY = "1")
source("simulation/arc/main_run.R")
.libPaths(c(Sys.getenv("SVY_LIB", "rlib"), .libPaths()))
invisible(lapply(names(PINNED), loadNamespace))
svy_setup()
params <- dgp2_params("B", 60L)
truth <- dgp2_centre(params)$Psi

make_swaps <- function(s, units, seed) {
  set.seed(seed)
  partner <- integer(nrow(units))
  left <- which(units$fold == 1L)
  right <- which(units$fold == 2L)
  repeat {
    paired <- sample(right)
    if (all(units$stratum[left] != units$stratum[paired])) break
  }
  partner[left] <- paired
  partner[paired] <- left
  priority <- integer(nrow(s))
  segment <- integer(nrow(s))
  by_block <- split(seq_len(nrow(s)), s$block)
  for (b in left) {
    shared_order <- sample.int(20L)
    for (unit in c(b, partner[b])) {
      rows <- by_block[[as.character(unit)]]
      id <- sample(rep_len(seq_len(20L), length(rows)))
      by_age <- order(tapply(s$age[rows], id, mean))
      segment[rows] <- (unit - 1L) * 20L + id
      priority[rows] <- shared_order[match(id, by_age)]
    }
  }
  stopifnot(all(partner[partner] == seq_len(nrow(units))), length(unique(segment)) == 1200L,
            all(vapply(split(priority, segment), function(x) length(unique(x)) == 1L, logical(1))))
  list(partner = partner, segment = segment, priority = priority)
}

estimate <- function(s, raw) {
  ref$estimate(s$Y, s$A, s$w, raw, seq_len(nrow(s)), s$vstratum, s$vunit, s$w)
}

one <- function(i) {
  pop <- dgp2_population(params, 7100000L + i)
  s <- dgp_sample(pop, params, 7200000L + i)
  rm(pop)
  invisible(gc())
  set.seed(7300000L + i)
  original_fold <- ref$folds_within(s$vstratum, s$vunit, 2L)
  units <- unique(data.frame(block = s$block, stratum = s$vstratum, psu = s$vunit, fold = original_fold))
  units <- units[order(units$block), ]
  stopifnot(all(units$block == seq_len(60L)), all(table(units$stratum, units$fold) == 1L))
  swaps <- make_swaps(s, units, 7400000L + i)
  x <- ref$encode(s[COVS])
  results <- list()
  intact <- list()
  for (count in c(0L, 1L, 2L, 4L)) {
    moved <- swaps$priority <= count
    destination <- s$block
    destination[moved] <- swaps$partner[s$block[moved]]
    rel <- s
    rel$vstratum <- units$stratum[destination]
    rel$vunit <- units$psu[destination]
    fold <- units$fold[destination]
    stopifnot(length(unique(swaps$segment[moved])) == 60L * count,
              all((fold != original_fold) == moved), all((rel$vstratum != s$vstratum) == moved),
              length(unique(destination)) == 60L)
    train_weights <- function(tr, v) ref$train_weights(rel$w, rel$vstratum, rel$vunit, fold, v)
    raw <- list(logistic = ref$oof_glm(x, s$Y, s$A, fold, train_weights))
    fit <- run_fit(rel, "vunit", 7300000L + i, "survey", "S", folds = units[c("stratum", "psu", "fold")],
                   folds_expected = fold)
    check <- fit$row
    stopifnot(check$folds_ok, check$fold_rule_asserted, check$solved, check$df == 30L,
              check$d_tmle < 1e-8, check$d_tmle_se < 1e-8, check$d_aipw < 1e-12, check$d_aipw_var < 1e-12)
    raw$ensemble <- list(Q1 = fit$oof$Q1_raw, Q0 = fit$oof$Q0_raw, g = fit$oof$g_raw)
    if (count == 0L) intact <- raw
    for (learner in names(raw)) {
      current <- estimate(rel, raw[[learner]])
      original <- if (count == 0L) current else estimate(rel, intact[[learner]])
      point <- current$tmle[["psi"]]
      variance <- current$tmle[["var"]]
      if (learner == "ensemble") {
        point <- check$tmle
        variance <- check$tmle_var
      }
      stopifnot(is.finite(point), variance > 0, max(abs(current$score_at_eps)) < 1e-8)
      if (count == 0L) stopifnot(abs(sqrt(original$tmle[["var"]]) - sqrt(variance)) < 1e-8)
      results[[length(results) + 1L]] <- data.frame(
        replicate = i, learner = learner, rate = count / 20, persons_moved = mean(moved),
        weight_moved = sum(s$w[moved]) / sum(s$w), truth = truth, estimate = point,
        variance = variance, fixed_variance = original$tmle[["var"]],
        covered = abs(point - truth) <= qt(0.975, 30L) * sqrt(variance))
    }
  }
  do.call(rbind, results)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3L) stop("Usage: run.R first last results_directory")
  first <- as.integer(args[1])
  last <- as.integer(args[2])
  stopifnot(first >= 1L, first <= last, last <= 400L)
  dir.create(args[3], recursive = TRUE, showWarnings = FALSE)
  signature <- sha256_file(c("simulation/masking/run.R", "simulation/arc/main_run.R"))
  for (replicate in seq.int(first, last)) {
    dest <- file.path(args[3], sprintf("rep-%03d.rds", replicate))
    if (file.exists(dest)) {
      previous <- readRDS(dest)
      stopifnot(identical(previous$signature, signature), all(previous$rows$replicate == replicate))
    } else {
      rows <- one(1000L + replicate)
      rows$seed_index <- rows$replicate
      rows$replicate <- replicate
      save_rep(list(signature = signature, rows = rows), dest)
    }
    cat("Completed replicate", replicate, "\n")
  }
}
