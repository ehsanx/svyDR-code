expit <- stats::plogis; logit <- stats::qlogis
delta <- 0.05; qclip <- 0.001

cat("==================== A. A simulated sample ====================\n")
set.seed(20261122)
Hs <- 30; d <- do.call(rbind, lapply(1:Hs, function(h) do.call(rbind, lapply(1:2, function(j) {
  n <- sample(80:120, 1); u <- rnorm(1, 0, 0.3)
  x1 <- rnorm(n, u); x2 <- rbinom(n, 1, 0.4)
  A <- rbinom(n, 1, expit(-0.6 + 0.5 * x1 - 0.4 * x2 + 0.3 * u))
  Y <- rbinom(n, 1, expit(-0.4 + 0.5 * A + 0.6 * x1 + 0.3 * x2 + 0.4 * u))
  data.frame(h = h, j = j, x1 = x1, x2 = x2, A = A, Y = Y, w = runif(n, 0.5, 2) * (1 + 0.3 * x2))
}))))
key <- unique(d[, c("h", "j")]); key$fold <- ave(seq_len(nrow(key)), key$h, FUN = function(ix) sample(1:2))
d$fold <- key$fold[match(paste(d$h, d$j), paste(key$h, key$j))]
Q1 <- Q0 <- g <- numeric(nrow(d))
for (v in 1:2) {
  tr <- d$fold != v; ho <- d$fold == v
  mg <- stats::glm(A ~ x1 + x2, data = d[tr, ], family = stats::binomial())
  mq <- stats::glm(Y ~ A + x1 + x2, data = d[tr, ], family = stats::binomial())
  g[ho] <- stats::predict(mg, d[ho, ], type = "response")
  Q1[ho] <- stats::predict(mq, transform(d[ho, ], A = 1), type = "response")
  Q0[ho] <- stats::predict(mq, transform(d[ho, ], A = 0), type = "response")
}
g <- pmin(pmax(g, delta), 1 - delta); Q1 <- pmin(pmax(Q1, qclip), 1 - qclip); Q0 <- pmin(pmax(Q0, qclip), 1 - qclip)
w <- d$w; A <- d$A; Y <- d$Y; Nhat <- sum(w)
ga <- list(`0` = 1 - g, `1` = g); Qa <- list(`0` = Q0, `1` = Q1)
S <- function(a, t) { k <- as.character(a); sum(w * (A == a) / ga[[k]] * (Y - expit(logit(Qa[[k]]) + t / ga[[k]]))) / Nhat }
J <- function(a) { k <- as.character(a); sum(w * (A == a) * Qa[[k]] * (1 - Qa[[k]]) / ga[[k]]^2) / Nhat }
eps <- sapply(0:1, function(a) stats::uniroot(function(t) S(a, t), c(-5, 5), tol = 1e-13)$root)
H0 <- (1 - A) / (1 - g); H1 <- A / g; QA <- ifelse(A == 1, Q1, Q0)
fit <- suppressWarnings(stats::glm(Y ~ -1 + H0 + H1 + offset(logit(QA)), family = stats::quasibinomial(), weights = w))
cat(sprintf("A1  eps from the two separate equations: (%.8f, %.8f); from the joint weighted logistic fit: (%.8f, %.8f); max difference %.1e\n",
            eps[1], eps[2], stats::coef(fit)[1], stats::coef(fit)[2], max(abs(eps - stats::coef(fit)))))
Q1s <- expit(logit(Q1) + eps[2] / g); Q0s <- expit(logit(Q0) + eps[1] / (1 - g))
phi <- function(q1, q0) (A / g - (1 - A) / (1 - g)) * (Y - ifelse(A == 1, q1, q0)) + q1 - q0
psi_aipw <- sum(w * phi(Q1, Q0)) / Nhat
psi_plug <- sum(w * (Q1s - Q0s)) / Nhat
psi_score <- sum(w * phi(Q1s, Q0s)) / Nhat
cat(sprintf("A2  targeted estimate, plug-in %.10f; as the weighted mean of the score at the fluctuated fit %.10f; difference %.1e\n",
            psi_plug, psi_score, psi_plug - psi_score))
for (a in 0:1) {
  rhs <- exp(1) * abs(S(a, 0)) / J(a)
  cat(sprintf("A3  arm %d: S_a(0) = %+.6f, J_a = %.5f, |eps_a| = %.6f, bound e|S_a(0)|/J_a = %.6f (applies when at most delta = %.2f: %s; holds: %s)\n",
              a, S(a, 0), J(a), abs(eps[a + 1]), rhs, delta, rhs <= delta, abs(eps[a + 1]) <= rhs))
}
pv <- function(f) { z <- tapply(w * (f - sum(w * f) / Nhat), paste(d$h, d$j), sum) / Nhat
  hh <- sub(" .*", "", names(z)); sum(tapply(z, hh, function(x) (x[1] - x[2])^2)) }
cat(sprintf("A4  AIPW %.6f, targeted %.6f, difference %+.6f; root of the paired variance estimate: AIPW scores %.6f, targeted scores %.6f\n",
            psi_aipw, psi_plug, psi_plug - psi_aipw, sqrt(pv(phi(Q1, Q0))), sqrt(pv(phi(Q1s, Q0s)))))
cat(sprintf("    largest pointwise change of the score %.6f; the bound (|eps_0| + |eps_1|) / (4 delta^2) = %.4f\n",
            max(abs(phi(Q1s, Q0s) - phi(Q1, Q0))), sum(abs(eps)) / (4 * delta^2)))

cat("\n==================== B. Two folds whose errors sit in different folds (limit calculation) ====================\n")
p <- rep(1 / 6, 6)
g0 <- c(0.25, 0.30, 0.40, 0.50, 0.60, 0.70)
Q01 <- c(0.30, 0.35, 0.45, 0.50, 0.60, 0.70); Q00 <- c(0.20, 0.25, 0.30, 0.40, 0.45, 0.50)
dg <- c(1, 1, 1, 0.5, 0.5, 0.5); dq1 <- c(1, 0.5, -0.5, 1, -1, 0.5); dq0 <- c(-1, 1, 0.5, -0.5, 1, -0.5)
truth <- sum(p * (Q01 - Q00))
Pphi <- function(q1, q0, gg) sum(p * (q1 + g0 / gg * (Q01 - q1) - q0 - (1 - g0) / (1 - gg) * (Q00 - q0)))
cat(sprintf("truth %.6f\n", truth))
cat("      t   e_g(fold 1)  e_Q(fold 2)   AIPW bias   fold-specific TMLE bias   pooled TMLE bias   pooled bias / t^2   pooled bias / (e_Q e_g)     eps_0       eps_1\n")
for (t in c(0.8, 0.4, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001)) {
  g1 <- expit(logit(g0) + t * dg)
  q21 <- expit(logit(Q01) + t * dq1); q20 <- expit(logit(Q00) + t * dq0)
  eg <- sqrt(sum(p * (g1 - g0)^2)); eq <- sqrt(sum(p * ((q21 - Q01)^2 + (q20 - Q00)^2)))
  aipw <- 0.5 * Pphi(Q01, Q00, g1) + 0.5 * Pphi(q21, q20, g0)

  s1 <- function(e, q1, gg) sum(p * g0 / gg * (Q01 - expit(logit(q1) + e / gg)))
  s0 <- function(e, q0, gg) sum(p * (1 - g0) / (1 - gg) * (Q00 - expit(logit(q0) + e / (1 - gg))))
  rt <- function(f) stats::uniroot(f, c(-20, 20), tol = 1e-14)$root
  e1 <- rt(function(e) 0.5 * s1(e, Q01, g1) + 0.5 * s1(e, q21, g0))
  e0 <- rt(function(e) 0.5 * s0(e, Q00, g1) + 0.5 * s0(e, q20, g0))
  plug <- function(e1, e0, q1, q0, gg) sum(p * (expit(logit(q1) + e1 / gg) - expit(logit(q0) + e0 / (1 - gg))))
  pooled <- 0.5 * plug(e1, e0, Q01, Q00, g1) + 0.5 * plug(e1, e0, q21, q20, g0)
  f1 <- c(rt(function(e) s1(e, Q01, g1)), rt(function(e) s0(e, Q00, g1)))
  f2 <- c(rt(function(e) s1(e, q21, g0)), rt(function(e) s0(e, q20, g0)))
  foldsp <- 0.5 * plug(f1[1], f1[2], Q01, Q00, g1) + 0.5 * plug(f2[1], f2[2], q21, q20, g0)
  cat(sprintf("%7.3f   %9.3e    %9.3e   %+.2e      %+.2e           %+.3e         %+.5f           %+.4f              %+.3e  %+.3e\n",
              t, eg, eq, aipw - truth, foldsp - truth, pooled - truth, (pooled - truth) / t^2, (pooled - truth) / (eq * eg), e0, e1))
}
cat("In every row the fold-wise products e_Q,v e_g,v are zero, so condition (N3) holds trivially.\n")

cat("\n==================== C. The model step for the targeting functions (the lemma of that title in the technical appendix) ====================\n")

set.seed(20261123)
K <- 7; Hb <- 12; dl <- 0.05; nconf <- 400
worst_id <- 0; worst_zero <- 0; ratio_a <- 0; ratio_b <- 0; same_fit <- 0; maxA <- 0
for (r in 1:nconf) {
  V <- sample(2:3, 1)
  rho <- runif(Hb, 0.5, 2); rho <- rho / sum(rho)
  pb <- t(sapply(1:Hb, function(b) { z <- rexp(K); z / sum(z) }))
  gb <- matrix(runif(Hb * K, 0.15, 0.75), Hb, K)
  Qb1 <- matrix(runif(Hb * K, 0.1, 0.9), Hb, K); Qb0 <- matrix(runif(Hb * K, 0.1, 0.9), Hb, K)
  p0 <- colSums(rho * pb); lam <- sweep(pb, 2, p0, "/")
  g0 <- colSums(rho * lam * gb); Q01c <- colSums(rho * lam * gb * Qb1) / g0; Q00c <- colSums(rho * lam * (1 - gb) * Qb0) / (1 - g0)
  al <- list(lam * (1 - sweep(gb, 2, g0, "/")), -lam * (1 - sweep(1 - gb, 2, 1 - g0, "/")),
             lam * gb * sweep(Qb1, 2, Q01c), -lam * (1 - gb) * sweep(Qb0, 2, Q00c))
  worst_zero <- max(worst_zero, abs(unlist(lapply(al, function(x) colSums(rho * x)))))
  ip <- function(x, y) sum(p0 * x * y); nrm <- function(x) sqrt(ip(x, x))
  fold <- sample(rep(1:V, length.out = Hb)); tt <- runif(1, -dl, dl)
  same <- r %% 4 == 0
  sc <- runif(1, 0.01, 0.2)
  mk <- function() list(g = pmin(pmax(g0 + runif(K, -sc, sc), dl), 1 - dl),
                        q1 = pmin(pmax(Q01c + runif(K, -sc, sc), 0.001), 0.999), q0 = pmin(pmax(Q00c + runif(K, -sc, sc), 0.001), 0.999))
  fits <- if (same) rep(list(mk()), V) else lapply(1:V, function(v) mk())
  eQ <- sapply(fits, function(f) sqrt(ip(f$q1 - Q01c, f$q1 - Q01c) + ip(f$q0 - Q00c, f$q0 - Q00c)))
  eg <- sapply(fits, function(f) nrm(f$g - g0))
  lhs <- matrix(0, V, 4); rhs_id <- matrix(0, V, 4); nA <- numeric(V)
  for (v in 1:V) {
    B <- which(fold == v); f <- fits[[v]]; if (!length(B)) next
    Av <- lapply(al, function(x) colSums(rho[B] * x[B, , drop = FALSE]))
    nA[v] <- sqrt(sum(sapply(Av, function(x) ip(x, x))))
    part1 <- colSums(rho[B] * lam[B, , drop = FALSE] * gb[B, , drop = FALSE]); part0 <- colSums(rho[B] * lam[B, , drop = FALSE] * (1 - gb[B, , drop = FALSE]))
    D1 <- expit(logit(f$q1) + tt / f$g) - f$q1; D0 <- expit(logit(f$q0) + tt / (1 - f$g)) - f$q0
    lhs[v, ] <- c(sum(sapply(B, function(b) rho[b] * sum(pb[b, ] * gb[b, ] / f$g * (Qb1[b, ] - f$q1)))),
                  sum(sapply(B, function(b) rho[b] * sum(pb[b, ] * (1 - gb[b, ]) / (1 - f$g) * (Qb0[b, ] - f$q0)))),
                  sum(sapply(B, function(b) rho[b] * sum(pb[b, ] * (1 - gb[b, ] / f$g) * D1))),
                  sum(sapply(B, function(b) rho[b] * sum(pb[b, ] * (1 - (1 - gb[b, ]) / (1 - f$g)) * D0))))
    rhs_id[v, ] <- c(ip(Av[[3]], 1 / f$g) - sum(p0 * part1 * (f$q1 - Q01c) / f$g),
                     -ip(Av[[4]], 1 / (1 - f$g)) - sum(p0 * part0 * (f$q0 - Q00c) / (1 - f$g)),
                     ip(Av[[1]], D1) - sum(p0 * part1 * (1 / f$g - 1 / g0) * D1),
                     -ip(Av[[2]], D0) - sum(p0 * part0 * (1 / (1 - f$g) - 1 / (1 - g0)) * D0))
  }
  worst_id <- max(worst_id, abs(lhs - rhs_id)); maxA <- max(maxA, sum(nA))
  tot <- abs(colSums(lhs))
  bound_a <- sum(nA * eg / dl^2 + eQ / dl)
  bound_b <- abs(tt) * sum(nA * (2 * (exp(1) - 1) / dl * max(eQ) + max(eg) / (2 * dl^2)) + eg / (4 * dl^3))
  ratio_a <- max(ratio_a, tot[1:2] / bound_a); ratio_b <- max(ratio_b, tot[3:4] / bound_b)
  if (same) {
    f <- fits[[1]]
    D1 <- expit(logit(f$q1) + tt / f$g) - f$q1; D0 <- expit(logit(f$q0) + tt / (1 - f$g)) - f$q0
    pooled <- c(sum(p0 * g0 / f$g * (Q01c - f$q1)), sum(p0 * (1 - g0) / (1 - f$g) * (Q00c - f$q0)),
                sum(p0 * (1 - g0 / f$g) * D1), sum(p0 * (1 - (1 - g0) / (1 - f$g)) * D0))
    same_fit <- max(same_fit, abs(colSums(lhs) - pooled))
  }
}
cat(sprintf("%d random configurations with two or three folds; largest sum over folds of |A_v|: %.2f\n", nconf, maxA))
cat(sprintf("largest entry of sum_b rho_b alpha_b: %.1e; largest difference between the two sides of the four identities: %.1e\n", worst_zero, worst_id))
cat(sprintf("largest ratio of left side to bound: (a) %.3f, (b) %.3f (both must be at most 1)\n", ratio_a, ratio_b))
cat(sprintf("same fit in every fold (%d configurations): largest difference from the pooled-law integral %.1e\n", nconf %/% 4, same_fit))
