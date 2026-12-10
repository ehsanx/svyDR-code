args <- commandArgs(trailingOnly = TRUE)
R <- if (length(args) >= 1) as.integer(args[1]) else 20000L
set.seed(20261121)

simulate <- function(label, rho, q, p, m1, m2, pairs, R) {
  H <- length(rho)
  stopifnot(abs(sum(rho) - 1) < 1e-10, nrow(pairs) == H / 2)
  t1 <- rho * q * m1; t2 <- rho * (1 - q) * m2
  PsiN <- sum(t1 + t2)

  z1 <- (t1 - rho * q * PsiN) / p; z2 <- (t2 - rho * (1 - q) * PsiN) / (1 - p)
  mu <- t1 + t2 - rho * PsiN
  sig2 <- sum(p * (1 - p) * (z1 - z2)^2)
  M2 <- sum((mu[pairs[, 1]] - mu[pairs[, 2]])^2)
  share_gap <- max(abs(rho[pairs[, 1]] - rho[pairs[, 2]]))
  lind <- max(p * (1 - p) * (z1 - z2)^2) / sig2
  draw1 <- matrix(runif(R * H) < rep(p, each = R), R, H)
  Tk <- ifelse(draw1, rep(t1 / p, each = R), rep(t2 / (1 - p), each = R))
  Nk <- ifelse(draw1, rep(rho * q / p, each = R), rep(rho * (1 - q) / (1 - p), each = R))
  Nhat <- rowSums(Nk)
  psihat <- rowSums(Tk) / Nhat
  zhat <- (Tk - Nk * psihat) / Nhat
  vhat <- rowSums((zhat[, pairs[, 1], drop = FALSE] - zhat[, pairs[, 2], drop = FALSE])^2)
  err <- psihat - PsiN
  out <- c(H = H, share_gap = share_gap, largest_var_share = lind, M2_over_sig2 = M2 / sig2,
           var_err_over_sig2 = mean(err^2) / sig2,
           mean_ratio = mean(vhat) / sig2, q05_ratio = unname(quantile(vhat / sig2, 0.05)),
           P_ratio_below_0.8 = mean(vhat < 0.8 * sig2),
           coverage95 = mean(abs(err) <= qnorm(0.975) * sqrt(vhat)))
  cat(sprintf("%-46s H=%5d gap=%.3f topshare=%.3f M2/s2=%8.3f  err2/s2=%.3f  v/s2: mean=%.3f q05=%.3f P(<0.8)=%.3f  cover=%.3f\n",
              label, H, share_gap, lind, M2 / sig2, out[["var_err_over_sig2"]], out[["mean_ratio"]],
              out[["q05_ratio"]], out[["P_ratio_below_0.8"]], out[["coverage95"]]))
  invisible(out)
}

seq_pairs <- function(idx) matrix(idx, ncol = 2, byrow = TRUE)

cat("replicates per line:", R, "\n\n")

for (H in c(60L, 400L, 4000L)) {
  cat("---- H =", H, "----\n")
  half <- rep(0.5, H)

  theta <- rnorm(H, 0, 0.5)
  simulate("A regular, between-pair differences", rep(1 / H, H), half, half, theta + 1, theta - 1,
           seq_pairs(1:H), R)

  rs <- 0.6 / (H - 2); rho <- c(0.3, 0.1, rep(rs, H - 2))
  m1 <- c(0.8, -0.9, rep(1, H - 2)); m2 <- c(0.8, -0.9, rep(-1, H - 2))
  simulate("B unbalanced pair with large fixed difference", rho, half, half, m1, m2, seq_pairs(1:H), R)

  m1[1:2] <- c(0.8, -0.9) + 3 * rs / c(0.3, 0.1); m2[1:2] <- c(0.8, -0.9) - 3 * rs / c(0.3, 0.1)
  simulate("C as B, the pair also has sampling variance", rho, half, half, m1, m2, seq_pairs(1:H), R)

  w <- rep(c(3, 1), H / 2); rho <- w / sum(w)
  q <- runif(H, 0.3, 0.7); theta <- rnorm(H, 0, 0.5)
  simulate("D random weight totals, shares 3:1 in each pair", rho, q, half, theta + 1, theta - 1,
           seq_pairs(1:H), R)

  rs <- 0.25 / (H - 2); rho <- c(0.5, 0.25, rep(rs, H - 2))
  simulate("E Unbalanced shares within a pair: ratio limit 1 + Z^2/16, cover .975", rho, half, half,
           c(0, 0, rep(1, H - 2)), c(0, 0, rep(-1, H - 2)), seq_pairs(1:H), R)

  rho <- c(H^-0.5, rep((1 - H^-0.5) / (H - 1), H - 1))
  simulate("F Example 1: dominant block, (O2) fails", rho, half, half, rep(1, H), rep(-1, H),
           seq_pairs(1:H), R)

  k <- 2L * max(1L, as.integer(round(H^0.25 / 2)))
  rho_h <- 2 * H^-0.75; rs <- (1 - k * rho_h) / (H - k)
  rho <- c(rep(rho_h, k), rep(rs, H - k)); p <- c(rep(H^-0.5, k), rep(0.5, H - k))
  simulate(sprintf("G Example 2: %d rare heavy PSUs, (O2) fails", k), rho, half, p, rep(1, H), rep(-1, H),
           seq_pairs(1:H), R)
  cat("\n")
}
cat("Reference limits: E mean ratio 1.0625, coverage 0.975; G coverage about 0.83 for large H\n")
cat("(Phi(0.96) - Phi(-2.96) =", round(pnorm(0.96) - pnorm(-2.96), 4), "when the shift equals one regular sd).\n")
