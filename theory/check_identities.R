set.seed(1)
nC <- 3
run_one <- function(H) {
  rho <- runif(H, 0.5, 2); rho <- rho / sum(rho)
  pc  <- matrix(runif(H * nC, 0.2, 1), H, nC); pc <- pc / rowSums(pc)
  gb  <- matrix(runif(H * nC, 0.15, 0.85), H, nC)
  Qb1 <- matrix(runif(H * nC), H, nC); Qb0 <- matrix(runif(H * nC), H, nC)
  p0  <- colSums(rho * pc)
  g0  <- colSums(rho * pc * gb) / p0
  Q01 <- colSums(rho * pc * gb * Qb1) / colSums(rho * pc * gb)
  Q00 <- colSums(rho * pc * (1 - gb) * Qb0) / colSums(rho * pc * (1 - gb))
  delta <- min(g0, 1 - g0) * 0.9

  g  <- pmin(pmax(g0 + runif(nC, -0.1, 0.1), delta), 1 - delta)
  Q1 <- pmin(pmax(Q01 + runif(nC, -0.2, 0.2), 0), 1); Q0 <- pmin(pmax(Q00 + runif(nC, -0.2, 0.2), 0), 1)
  e1 <- Q1 - Q01; e0 <- Q0 - Q00; u <- 1 / g - 1 / g0; ub <- 1 / (1 - g) - 1 / (1 - g0)

  Pphi <- function(b, Q1, Q0, g) sum(pc[b, ] * (Q1 - Q0 + gb[b, ] / g * (Qb1[b, ] - Q1) - (1 - gb[b, ]) / (1 - g) * (Qb0[b, ] - Q0)))
  lb <- sapply(1:H, function(b) sum(pc[b, ] * ((1 - gb[b, ] / g0) * e1 - (1 - (1 - gb[b, ]) / (1 - g0)) * e0 +
                                                gb[b, ] * u * (Qb1[b, ] - Q01) - (1 - gb[b, ]) * ub * (Qb0[b, ] - Q00))))
  rb <- sapply(1:H, function(b) sum(pc[b, ] * (-gb[b, ] * u * e1 + (1 - gb[b, ]) * ub * e0)))
  d1 <- max(abs(sapply(1:H, function(b) Pphi(b, Q1, Q0, g) - Pphi(b, Q01, Q00, g0)) - (lb + rb)))
  d2 <- abs(sum(rho * lb))

  lam <- t(t(pc) / p0)
  alpha <- array(0, c(H, 4, nC))
  alpha[, 1, ] <- lam * (1 - t(t(gb) / g0)); alpha[, 2, ] <- -lam * (1 - t(t(1 - gb) / (1 - g0)))
  alpha[, 3, ] <- lam * gb * t(t(Qb1) - Q01); alpha[, 4, ] <- -lam * (1 - gb) * t(t(Qb0) - Q00)
  x <- rbind(e1, e0, u, ub)
  ip <- function(a, y) sum(t(t(a * y) * p0))
  d3a <- max(abs(sapply(1:H, function(b) ip(alpha[b, , ], x)) - lb))
  d3b <- max(abs(apply(alpha * rho, c(2, 3), sum)))
  nrm2 <- sapply(1:H, function(b) ip(alpha[b, , ], alpha[b, , ]))
  beta2 <- sum(rho^2 * nrm2)

  d4 <- sapply(c(H / 2, H / 3)[c(TRUE, H %% 3 == 0)], function(m) {
    S <- combn(H, m)
    mean(apply(S, 2, function(s) { A <- apply(alpha[s, , , drop = FALSE] * rho[s], c(2, 3), sum); ip(A, A) })) -
      m * (H - m) / (H * (H - 1)) * beta2
  })
  chi2 <- sapply(1:H, function(b) sum(lam[b, ]^2 * p0) - 1)
  d5 <- max(nrm2 - (2 / delta^2 + 2) * (1 + chi2))
  nm <- function(f) sqrt(sum(f^2 * p0))
  d6 <- sum(rho * abs(rb)) - (nm(u) * nm(e1) + nm(ub) * nm(e0))
  c(H = H, expansion = d1, orthogonality = d2, representer = d3a, zero_sum = d3b,
    partition_moment = max(abs(d4)), norm_bound_slack = d5, product_bound_slack = d6)
}
res <- t(sapply(c(4, 6, 6, 12), run_one))
cat("Checks (1)-(6). The first five columns after H should be zero to rounding; the two slack columns should be <= 0.\n")
print(signif(res, 3))

cat("\nCheck (7). Example 1: one block with share H^(-1/2), the rest equal, block scores +/- share.\n")
for (H in c(1e2, 1e4, 1e6)) {
  s1 <- H^(-1/2); sr <- (1 - s1) / (H - 1); v <- s1^2 + (H - 1) * sr^2
  cat(sprintf("  H = %8.0f : share of leading variance held by block 1 = %.4f ; |zeta_1| / sigma_H = %.4f\n", H, s1^2 / v, s1 / sqrt(v)))
}
