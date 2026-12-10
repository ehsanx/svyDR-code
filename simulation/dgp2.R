stopifnot(exists("dgp"), exists("dgp_params"), exists("dgp_sample"), exists("dgp_release_E"))
dgp2 <- new.env()

dgp2_params <- function(scenario = c("A", "B", "C", "E", "E4"), H = 60L) {
  scenario <- match.arg(scenario)
  p1 <- dgp_params(if (scenario == "C") "C" else "A", H)
  hetero <- scenario %in% c("B", "E", "E4")
  p <- p1[c("H", "HS", "HC", "N_block", "psu_share", "take", "informative_R", "p_female", "p_notrep")]
  p$scenario <- scenario; p$model <- 2L

  p$a0 <- -1.6639; p$a_z <- -0.32; p$a_sex <- 0.20; p$a_grp <- c(0, 0.90, 0.10, 0.30); p$a_inc <- -0.16; p$a_nr <- 0.10
  p$b0 <- -0.4972; p$b_z <- 0.15; p$b_sex <- 0.10; p$b_grp <- c(0, 0.45, 0.30, -0.90); p$b_inc <- -0.10; p$b_nr <- 0.05
  p$c0 <- 0.2118

  p$rho_A <- 0.030
  p$rho_L <- if (hetero) 0.040 else 0.030; p$w_L <- if (hetero) 0.30 else 0
  p$rho_D <- if (hetero) 0.0125 else 0.007; p$w_D <- if (hetero) 0.44 else 0
  p$cert_D_mult <- if (scenario == "E4") 4 else 1
  if (hetero) {
    p$type <- data.frame(p_old = rep(0.25, 4),
                         dg = c(0.16, -0.12, 0.06, -0.10), d1 = c(0.12, -0.07, 0.18, -0.23),
                         d0 = c(-0.135, 0.114, 0.123, -0.102))
    p$pG <- matrix(c(0.62, 0.13, 0.17, 0.08), 4, 4, byrow = TRUE)
    block_type <- rep_len(1:4, H)
  } else {
    p$type <- data.frame(p_old = 0.25, dg = 0, d1 = 0, d0 = 0)
    p$pG <- rbind(c(0.62, 0.13, 0.17, 0.08))
    block_type <- rep(1L, H)
  }
  stopifnot(abs(colSums(p$type[c("dg", "d1", "d0")])) < 1e-12,
            length(unique(p$type$p_old)) == 1L, nrow(unique(p$pG)) == 1L)
  p$block <- p1$block; p$block$type <- block_type
  p$type_share <- as.numeric(table(factor(block_type, levels = seq_len(nrow(p$type))))) / H
  p
}

dgp2$lin_A <- function(p, age, sex, grp, inc, nr)
  p$a0 + p$a_z * (age - 50) / 15 + p$a_sex * sex + p$a_grp[grp] + p$a_inc * (inc - 2.5) * (1 - nr) + p$a_nr * nr
dgp2$lin_Y0 <- function(p, age, sex, grp, inc, nr)
  p$b0 + p$b_z * (age - 50) / 15 + p$b_sex * sex + p$b_grp[grp] + p$b_inc * (inc - 2.5) * (1 - nr) + p$b_nr * nr

dgp2_eta0 <- function(p, age, sex, grp, inc, nr) {
  l0 <- dgp2$lin_Y0(p, age, sex, grp, inc, nr)
  list(g0 = plogis(dgp2$lin_A(p, age, sex, grp, inc, nr)), Q1 = plogis(l0 + p$c0), Q0 = plogis(l0))
}

dgp2$tilt_weight <- function(p, k) 1 / (nrow(p$type) * p$type_share[k])
dgp2_type_reg <- function(p, k, age, sex, grp, inc, nr) {
  e <- dgp2_eta0(p, age, sex, grp, inc, nr); t <- p$type
  u <- dgp2$tilt_weight(p, k)
  pA  <- e$g0 * (1 + t$dg[k] * u)
  p11 <- e$g0 * e$Q1 * (1 + t$d1[k] * u)
  p01 <- (1 - e$g0) * e$Q0 * (1 + t$d0[k] * u)
  list(g = pA, Q1 = p11 / pA, Q0 = p01 / (1 - pA))
}

dgp2_centre <- function(p, n_age = 24L, n_inc = 24L) {
  psi <- pA <- pY <- 0
  for (k in which(p$type_share > 0)) {
    nd <- dgp$cov_nodes(p, k, n_age, n_inc)
    e <- dgp2_eta0(p, nd$age, nd$sex, nd$grp, nd$inc, nd$nr)
    psi <- psi + p$type_share[k] * sum(nd$w * (e$Q1 - e$Q0))
    pA  <- pA  + p$type_share[k] * sum(nd$w * e$g0)
    pY  <- pY  + p$type_share[k] * sum(nd$w * (e$g0 * e$Q1 + (1 - e$g0) * e$Q0))
  }
  cr <- expand.grid(age = c(20, 80), sex = 0:1, grp = 1:4, inc = c(0, 5), nr = 0:1); cr$inc[cr$nr == 1] <- 0
  e <- dgp2_eta0(p, cr$age, cr$sex, cr$grp, cr$inc, cr$nr)
  list(Psi = psi, exposure = pA, outcome = pY, g0_min = min(e$g0), g0_max = max(e$g0))
}

dgp2_population <- function(p, seed) {
  set.seed(seed)
  H <- p$H; M <- length(p$psu_share)
  psu_tab <- do.call(rbind, lapply(seq_len(H), function(b) {
    if (p$block$certainty[b]) data.frame(block = b, psu = 1L, size = p$N_block, prob = 1)
    else data.frame(block = b, psu = seq_len(M), size = as.integer(round(p$N_block * p$psu_share)), prob = p$psu_share)
  }))
  stopifnot(all(tapply(psu_tab$size, psu_tab$block, sum) == p$N_block))
  J <- nrow(psu_tab); cert <- p$block$certainty[psu_tab$block]; ty <- p$block$type[psu_tab$block]
  sL <- rnorm(H); sD <- rnorm(H)
  psu_tab$zA <- rnorm(J); zL <- rnorm(J); zD <- rnorm(J)
  psu_tab$tL <- ifelse(cert, zL, sqrt(1 - p$w_L) * zL + sqrt(p$w_L) * sL[psu_tab$block])
  psu_tab$tD <- ifelse(cert, zD, sqrt(1 - p$w_D) * zD + sqrt(p$w_D) * sD[psu_tab$block])
  psu_tab$rho_D <- p$rho_D * ifelse(cert, p$cert_D_mult, 1)
  psu_tab$id <- seq_len(J)
  pid <- rep.int(psu_tab$id, psu_tab$size); N <- length(pid); tyi <- ty[pid]
  cumG <- t(apply(p$pG, 1, cumsum))
  ug <- runif(N)
  grp <- 1L + (ug > cumG[tyi, 1]) + (ug > cumG[tyi, 2]) + (ug > cumG[tyi, 3])
  sex <- as.integer(runif(N) < p$p_female)
  old <- runif(N) < p$type$p_old[tyi]
  age <- ifelse(old, 60 + 20 * runif(N), 20 + 40 * runif(N))
  nr  <- as.integer(runif(N) < p$p_notrep)
  inc <- ifelse(nr == 1L, 0, 5 * runif(N))
  r <- dgp2_type_reg(p, tyi, age, sex, grp, inc, nr)
  stopifnot(min(r$g, r$Q1, r$Q0) > 0.001, max(r$g, r$Q1, r$Q0) < 0.999)
  A <- as.integer(sqrt(p$rho_A) * psu_tab$zA[pid] + sqrt(1 - p$rho_A) * rnorm(N) <= qnorm(r$g))
  rD <- psu_tab$rho_D[pid]
  LY <- sqrt(p$rho_L) * psu_tab$tL[pid] + (2 * A - 1) * sqrt(rD) * psu_tab$tD[pid] + sqrt(1 - p$rho_L - rD) * rnorm(N)
  Y <- as.integer(LY <= qnorm(ifelse(A == 1L, r$Q1, r$Q0)))
  e <- dgp2_eta0(p, age, sex, grp, inc, nr)
  phi <- (A / e$g0 - (1 - A) / (1 - e$g0)) * (Y - ifelse(A == 1L, e$Q1, e$Q0)) + e$Q1 - e$Q0
  pop <- data.frame(pid = pid, block = psu_tab$block[pid], age = age, sex = sex, grp = grp, inc = inc, nr = nr,
                    A = A, Y = Y, g0 = e$g0, Q01 = e$Q1, Q00 = e$Q0, phi = phi)
  cell <- (grp - 1L) * 2L + as.integer(old) + 1L
  list(pop = pop, psu = psu_tab, cell = cell, rows_by_psu = split(seq_len(N), pid),
       Psi_N = mean(phi), tau_N = mean(e$Q1 - e$Q0), exposure = mean(A), outcome = mean(Y), seed = seed)
}

dgp2$psu_mean_score <- function(p, k, rho_D = p$rho_D, n_age = 16L, n_inc = 12L) {
  nd <- dgp$cov_nodes(p, k, n_age, n_inc)
  e <- dgp2_eta0(p, nd$age, nd$sex, nd$grp, nd$inc, nd$nr)
  r <- dgp2_type_reg(p, k, nd$age, nd$sex, nd$grp, nd$inc, nd$nr)
  qg <- qnorm(r$g); q1 <- qnorm(r$Q1); q0 <- qnorm(r$Q0); tau <- sum(nd$w * (e$Q1 - e$Q0))
  sA <- sqrt(p$rho_A); sL <- sqrt(p$rho_L); sD <- sqrt(rho_D); dA <- sqrt(1 - p$rho_A); dY <- sqrt(1 - p$rho_L - rho_D)
  function(zA, tL, tD) vapply(seq_along(zA), function(i) {
    gi <- pnorm((qg - sA * zA[i]) / dA)
    m1 <- pnorm((q1 - sL * tL[i] - sD * tD[i]) / dY)
    m0 <- pnorm((q0 - sL * tL[i] + sD * tD[i]) / dY)
    tau + sum(nd$w * (gi / e$g0 * (m1 - e$Q1) - (1 - gi) / (1 - e$g0) * (m0 - e$Q0)))
  }, numeric(1))
}

dgp2_shortfall_E <- function(p, n_gh = 14L, n_age = 16L, n_inc = 12L) {
  gh <- dgp$gauss_hermite(n_gh)
  g3 <- expand.grid(ia = seq_len(n_gh), il = seq_len(n_gh), id = seq_len(n_gh))
  w3 <- gh$w[g3$ia] * gh$w[g3$il] * gh$w[g3$id]
  cb <- which(p$block$certainty)
  per_block <- vapply(cb, function(b) {
    f <- dgp2$psu_mean_score(p, p$block$type[b], rho_D = p$rho_D * p$cert_D_mult, n_age = n_age, n_inc = n_inc)
    ebar <- f(gh$x[g3$ia], gh$x[g3$il], gh$x[g3$id])
    m <- sum(w3 * ebar)
    c(mean = m, var = sum(w3 * (ebar - m)^2))
  }, numeric(2))
  rho <- 1 / p$H
  shortfall <- sum(rho^2 * per_block["var", ])
  fixed <- sum(tapply(rho * per_block["mean", ], p$block$pair[cb], function(m) (m[1] - m[2])^2))
  list(var_block_mean = per_block["var", ], mean_block_score = per_block["mean", ], share = rho,
       shortfall = shortfall, fixed_difference = fixed, whole_minus_split = shortfall + fixed)
}

dgp2$score_var <- function(p, n_age = 24L, n_inc = 24L) {
  m2 <- 0; m1 <- 0
  for (k in which(p$type_share > 0)) {
    nd <- dgp$cov_nodes(p, k, n_age, n_inc)
    e <- dgp2_eta0(p, nd$age, nd$sex, nd$grp, nd$inc, nd$nr); r <- dgp2_type_reg(p, k, nd$age, nd$sex, nd$grp, nd$inc, nd$nr)
    tau <- e$Q1 - e$Q0

    s11 <- tau + (1 - e$Q1) / e$g0; s10 <- tau - e$Q1 / e$g0; s01 <- tau - (1 - e$Q0) / (1 - e$g0); s00 <- tau + e$Q0 / (1 - e$g0)
    pr <- cbind(r$g * r$Q1, r$g * (1 - r$Q1), (1 - r$g) * r$Q0, (1 - r$g) * (1 - r$Q0)); sc <- cbind(s11, s10, s01, s00)
    m1 <- m1 + p$type_share[k] * sum(nd$w * rowSums(pr * sc)); m2 <- m2 + p$type_share[k] * sum(nd$w * rowSums(pr * sc^2))
  }
  m2 - m1^2
}
dgp2_var_centre <- function(p, n_strata = 4000L, seed = 1L) {
  set.seed(seed)
  M <- length(p$psu_share); sv <- dgp2$score_var(p)
  vk <- vapply(which(p$type_share > 0), function(k) {
    f <- dgp2$psu_mean_score(p, k, n_age = 12L, n_inc = 8L)
    zA <- rnorm(n_strata * M)
    tL <- sqrt(1 - p$w_L) * rnorm(n_strata * M) + sqrt(p$w_L) * rep(rnorm(n_strata), each = M)
    tD <- sqrt(1 - p$w_D) * rnorm(n_strata * M) + sqrt(p$w_D) * rep(rnorm(n_strata), each = M)
    e <- matrix(f(zA, tL, tD), nrow = M)
    fc <- dgp2$psu_mean_score(p, k, rho_D = p$rho_D * p$cert_D_mult, n_age = 12L, n_inc = 8L)
    c(stratum = var(colSums(e * p$psu_share)), psu = var(as.vector(e)),
      certainty = var(fc(rnorm(n_strata), rnorm(n_strata), rnorm(n_strata))))
  }, numeric(3))
  ty <- p$block$type
  v_block <- ifelse(p$block$certainty, vk["certainty", ty], vk["stratum", ty]) + (sv - mean(vk["psu", ])) / p$N_block
  list(by_type = vk, score_var = sv, var_Psi_N = sum(v_block) / p$H^2, sd_Psi_N = sqrt(sum(v_block)) / p$H)
}

model_constants <- function(p, reg, eta0, V_W = 5L, n_age = 24L, n_inc = 24L) {
  K <- nrow(p$type)
  nd <- lapply(seq_len(K), function(k) dgp$cov_nodes(p, k, n_age, n_inc))
  w0 <- Reduce(`+`, lapply(seq_len(K), function(k) p$type_share[k] * nd[[k]]$w))
  x <- nd[[1]]; e <- eta0(p, x$age, x$sex, x$grp, x$inc, x$nr)
  al <- lapply(seq_len(K), function(k) {
    r <- reg(p, k, x$age, x$sex, x$grp, x$inc, x$nr); lam <- nd[[k]]$w / w0
    list(a = cbind(lam * (1 - r$g / e$g0), -lam * (1 - (1 - r$g) / (1 - e$g0)),
                   lam * r$g * (r$Q1 - e$Q1), -lam * (1 - r$g) * (r$Q0 - e$Q0)),
         mu = sum(nd[[k]]$w * (r$g / e$g0 * (r$Q1 - e$Q1) - (1 - r$g) / (1 - e$g0) * (r$Q0 - e$Q0) + e$Q1 - e$Q0)),
         chi2 = sum(w0 * (lam - 1)^2))
  })
  nrm2 <- function(a) sum(w0 * a^2)
  rho <- 1 / p$H; ty <- p$block$type
  pr <- split(seq_len(p$H), p$block$pair); P <- length(pr)
  list(beta_H = sqrt(sum(vapply(ty, function(k) nrm2(rho * al[[k]]$a), numeric(1)))),
       beta_S = sqrt(0.5 * sum(vapply(pr, function(b) nrm2(rho * (al[[ty[b[1]]]]$a - al[[ty[b[2]]]]$a)), numeric(1)))),
       beta_W = sqrt((P - P / V_W) / (P - 1) * sum(vapply(pr, function(b) nrm2(rho * (al[[ty[b[1]]]]$a + al[[ty[b[2]]]]$a)), numeric(1)))),
       mu = vapply(al, `[[`, numeric(1), "mu"), chi2 = vapply(al, `[[`, numeric(1), "chi2"),
       M2 = sum(vapply(pr, function(b) (rho * (al[[ty[b[1]]]]$mu - al[[ty[b[2]]]]$mu))^2, numeric(1))))
}
dgp2_constants <- function(p, ...) model_constants(p, dgp2_type_reg, dgp2_eta0, ...)

dgp1_type_reg <- function(p, k, age, sex, grp, inc, nr) {
  tk <- p$type[k, ]
  la <- dgp$lin_A(p, age, sex, grp, inc, nr); l0 <- dgp$lin_Y0(p, age, sex, grp, inc, nr); ld <- dgp$lin_D(p, age)
  list(g = dgp$h_direct(la + tk$alpha, p$sd_v),
       Q1 = dgp$h_direct(l0 + tk$beta + ld + tk$gamma, sqrt(p$sd_u_tot^2 + tk$sd_d_tot^2)),
       Q0 = dgp$h_direct(l0 + tk$beta, p$sd_u_tot))
}
dgp1_constants <- function(p, ...) model_constants(p, dgp1_type_reg, function(...) dgp_eta0(..., exact = TRUE), ...)

dgp2_check <- function(p) {
  cr <- expand.grid(age = seq(20, 80, by = 1), sex = 0:1, grp = 1:4, inc = c(0, 1.25, 2.5, 3.75, 5), nr = 0:1)
  cr$inc[cr$nr == 1] <- 0; cr <- unique(cr)
  e <- dgp2_eta0(p, cr$age, cr$sex, cr$grp, cr$inc, cr$nr)
  sw <- sg <- sgq <- s1 <- s1q <- 0; lo <- 1; hi <- 0; glo <- 1; ghi <- 0; cell_min <- 1
  for (k in which(p$type_share > 0)) {
    wk <- p$type_share[k] * p$pG[k, cr$grp] * ifelse(cr$age >= 60, p$type$p_old[k] / 20, (1 - p$type$p_old[k]) / 40)
    r <- dgp2_type_reg(p, k, cr$age, cr$sex, cr$grp, cr$inc, cr$nr)
    sw <- sw + wk; sg <- sg + wk * r$g; sgq <- sgq + wk * r$g * r$Q1; s1 <- s1 + wk * (1 - r$g); s1q <- s1q + wk * (1 - r$g) * r$Q0
    lo <- min(lo, r$g, r$Q1, r$Q0); hi <- max(hi, r$g, r$Q1, r$Q0); glo <- min(glo, r$g); ghi <- max(ghi, r$g)

    cell_min <- min(cell_min, r$g * r$Q1, r$g * (1 - r$Q1), (1 - r$g) * r$Q0, (1 - r$g) * (1 - r$Q0))
  }
  u <- dgp2$tilt_weight(p, which(p$type_share > 0))
  c1 <- dgp2_centre(p, 24L, 24L); c2 <- dgp2_centre(p, 40L, 40L)
  list(pooled_error = max(abs(sg / sw - e$g0), abs(sgq / sg - e$Q1), abs(s1q / s1 - e$Q0)),
       type_prob_min = lo, type_prob_max = hi, type_g_min = glo, type_g_max = ghi, joint_prob_min = cell_min,
       tilt_weight_min = min(u), tilt_weight_max = max(u), quadrature_error = abs(c1$Psi - c2$Psi))
}
