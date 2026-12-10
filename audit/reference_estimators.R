ref <- new.env()

ref$folds_within <- function(strata, psu, V) {
  key <- unique(data.frame(s = strata, c = psu, stringsAsFactors = FALSE))
  key <- key[order(key$s), ]
  m <- table(key$s)
  V_eff <- max(2L, min(as.integer(V), as.integer(min(m))))
  f <- integer(nrow(key))
  for (h in sort(unique(key$s))) { ix <- which(key$s == h); f[ix] <- sample(rep_len(1:V_eff, length(ix))) }
  f[match(paste(strata, psu, sep = "\r"), paste(key$s, key$c, sep = "\r"))]
}

ref$folds_whole <- function(strata, psu, V) {
  us <- sort(unique(strata))
  V_eff <- max(2L, min(as.integer(V), length(us)))
  sf <- sample(rep_len(1:V_eff, length(us)))
  sf[match(strata, us)]
}

ref$train_weights <- function(w, strata, psu, fold, v) {
  tr <- which(fold != v)
  key <- paste(strata, psu, sep = "\r")
  m_all <- tapply(key, strata, function(x) length(unique(x)))
  m_tr  <- tapply(key[tr], strata[tr], function(x) length(unique(x)))
  s <- as.character(strata[tr])
  wt <- w[tr] * as.numeric(m_all[s]) / as.numeric(m_tr[s])
  wt / mean(wt)
}

ref$clip <- function(x, lo, hi) pmin(pmax(x, lo), hi)

ref$aipw <- function(Y, A, w, Q1, Q0, g) {
  D <- A * (Y - Q1) / g - (1 - A) * (Y - Q0) / (1 - g) + Q1 - Q0
  psi <- sum(w * D) / sum(w)
  list(psi = psi, score = D - psi)
}

ref$tmle <- function(Y, A, w, Q1, Q0, g, lower = 0) {
  g1 <- pmax(g, lower); g0 <- pmax(1 - g, lower); N <- sum(w)
  S <- function(sel, Qa, ga, t) sum(w[sel] * (Y[sel] - plogis(qlogis(Qa[sel]) + t / ga[sel])) / ga[sel]) / N
  solve_arm <- function(sel, Qa, ga) {
    lq <- qlogis(Qa[sel]); ws <- w[sel]; ys <- Y[sel]; gs <- ga[sel]; t <- 0; it <- 0L
    repeat {
      p <- plogis(lq + t / gs)
      step <- sum(ws * (ys - p) / gs) / sum(ws * p * (1 - p) / gs^2)
      t <- t + step; it <- it + 1L
      if (abs(step) < 1e-15 || it >= 200L) break
    }
    t
  }
  s1 <- A == 1; s0 <- A == 0
  e1 <- solve_arm(s1, Q1, g1); e0 <- solve_arm(s0, Q0, g0)
  Q1s <- plogis(qlogis(Q1) + e1 / g1); Q0s <- plogis(qlogis(Q0) + e0 / g0)
  psi <- sum(w * (Q1s - Q0s)) / N
  list(psi = psi,
       score = A / g1 * (Y - Q1s) - (1 - A) / g0 * (Y - Q0s) + Q1s - Q0s - psi,
       eps = c(a0 = e0, a1 = e1), Q1s = Q1s, Q0s = Q0s,
       score0 = c(a0 = S(s0, Q0, g0, 0), a1 = S(s1, Q1, g1, 0)),
       information = c(a0 = sum(w[s0] * Q0[s0] * (1 - Q0[s0]) / g0[s0]^2) / N,
                       a1 = sum(w[s1] * Q1[s1] * (1 - Q1[s1]) / g1[s1]^2) / N),
       score_at_eps = c(a0 = S(s0, Q0, g0, e0), a1 = S(s1, Q1, g1, e1)))
}

ref$var_design <- function(z, rows, strata, psu, w) {
  N <- sum(w[rows])
  zc <- z - sum(w[rows] * z) / N
  tot <- numeric(length(w)); tot[rows] <- w[rows] * zc / N
  key <- paste(strata, psu, sep = "\r")
  t_psu <- tapply(tot, key, sum)
  s_psu <- tapply(as.character(strata), key, function(x) x[1])
  sum(tapply(t_psu, s_psu, function(t) length(t) / (length(t) - 1) * sum((t - mean(t))^2)))
}

ref$estimate <- function(Y, A, w_rows, raw, rows, strata, psu, w, g_bound = 0.05, q_clip = 1e-3) {
  g  <- ref$clip(raw$g, g_bound, 1 - g_bound)
  Q1 <- ref$clip(raw$Q1, q_clip, 1 - q_clip); Q0 <- ref$clip(raw$Q0, q_clip, 1 - q_clip)
  n  <- length(Y)
  ai <- ref$aipw(Y, A, w_rows, Q1, Q0, g)
  tm <- ref$tmle(Y, A, w_rows, Q1, Q0, g, lower = 5 / sqrt(n) / log(n))
  list(aipw = c(psi = ai$psi, var = ref$var_design(ai$score, rows, strata, psu, w)),
       tmle = c(psi = tm$psi, var = ref$var_design(tm$score, rows, strata, psu, w)),
       eps = tm$eps, score0 = tm$score0, information = tm$information, score_at_eps = tm$score_at_eps,
       g_outside = mean(raw$g < g_bound | raw$g > 1 - g_bound),
       internal_bound = 5 / sqrt(n) / log(n), Q1s = tm$Q1s, Q0s = tm$Q0s, g = g, Q1 = Q1, Q0 = Q0)
}

ref$oof_superlearner <- function(X, Y, A, fold, library, train_w = NULL) {
  n <- length(Y); Q1 <- Q0 <- g <- numeric(n)
  XA <- data.frame(A = A, X); X1 <- data.frame(A = 1, X); X0 <- data.frame(A = 0, X)
  cvc <- if (length(library) == 1L) list(V = 2L) else list()
  for (v in sort(unique(fold))) {
    tr <- which(fold != v); ho <- which(fold == v)
    wt <- if (is.null(train_w)) rep(1, length(tr)) else train_w(tr, v)
    fq <- SuperLearner::SuperLearner(Y = Y[tr], X = XA[tr, ], family = stats::binomial(), SL.library = library,
                                     obsWeights = wt, cvControl = cvc)
    fg <- SuperLearner::SuperLearner(Y = A[tr], X = X[tr, ], family = stats::binomial(), SL.library = library,
                                     obsWeights = wt, cvControl = cvc)
    Q1[ho] <- as.numeric(stats::predict(fq, newdata = X1[ho, ])$pred)
    Q0[ho] <- as.numeric(stats::predict(fq, newdata = X0[ho, ])$pred)
    g[ho]  <- as.numeric(stats::predict(fg, newdata = X[ho, ])$pred)
  }
  list(Q1 = Q1, Q0 = Q0, g = g)
}

ref$oof_glm <- function(X, Y, A, fold, train_w = NULL) {
  n <- length(Y); Q1 <- Q0 <- g <- numeric(n)
  XA <- data.frame(A = A, X)
  fq <- stats::reformulate(names(XA), "Y"); fg <- stats::reformulate(names(X), "A")
  for (v in sort(unique(fold))) {
    tr <- which(fold != v); ho <- which(fold == v)
    wt <- if (is.null(train_w)) rep(1, length(tr)) else train_w(tr, v)
    mq <- suppressWarnings(stats::glm(fq, family = stats::binomial(), data = data.frame(Y = Y[tr], XA[tr, , drop = FALSE]), weights = wt))
    mg <- suppressWarnings(stats::glm(fg, family = stats::binomial(), data = data.frame(A = A[tr], X[tr, , drop = FALSE]), weights = wt))
    Q1[ho] <- suppressWarnings(stats::predict(mq, data.frame(A = 1, X[ho, , drop = FALSE]), type = "response"))
    Q0[ho] <- suppressWarnings(stats::predict(mq, data.frame(A = 0, X[ho, , drop = FALSE]), type = "response"))
    g[ho]  <- suppressWarnings(stats::predict(mg, X[ho, , drop = FALSE], type = "response"))
  }
  list(Q1 = Q1, Q0 = Q0, g = g)
}

ref$encode <- function(covdf) {
  mm <- stats::model.matrix(~ ., data = droplevels(covdf))[, -1, drop = FALSE]
  colnames(mm) <- make.names(colnames(mm), unique = TRUE)
  as.data.frame(mm)
}
