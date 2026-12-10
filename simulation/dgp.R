dgp <- new.env()

dgp$gauss_hermite <- function(n) {
  k <- seq_len(n - 1); J <- matrix(0, n, n); J[cbind(k, k + 1)] <- sqrt(k); J[cbind(k + 1, k)] <- sqrt(k)
  e <- eigen(J, symmetric = TRUE); o <- order(e$values)
  list(x = e$values[o], w = e$vectors[1, o]^2)
}
dgp$gauss_legendre <- function(n) {
  k <- seq_len(n - 1); b <- k / sqrt(4 * k^2 - 1); J <- matrix(0, n, n); J[cbind(k, k + 1)] <- b; J[cbind(k + 1, k)] <- b
  e <- eigen(J, symmetric = TRUE); o <- order(e$values)
  list(x = (e$values[o] + 1) / 2, w = e$vectors[1, o]^2)
}
dgp$GH <- dgp$gauss_hermite(64)

dgp$h_direct <- function(mu, s) {
  if (s == 0) return(plogis(mu))
  out <- numeric(length(mu))
  for (q in seq_along(dgp$GH$x)) out <- out + dgp$GH$w[q] * plogis(mu + s * dgp$GH$x[q])
  out
}

dgp$h_tables <- new.env()
dgp$h <- function(mu, s) {
  if (s == 0) return(plogis(mu))
  key <- format(s, digits = 15)
  f <- dgp$h_tables[[key]]
  if (is.null(f)) {
    grid <- seq(-16, 16, by = 0.01)
    f <- stats::splinefun(grid, dgp$h_direct(grid, s), method = "fmm")
    assign(key, f, envir = dgp$h_tables)
  }
  stopifnot(all(abs(mu) < 16))
  f(mu)
}

dgp_params <- function(scenario = c("A", "B", "C", "E", "E4"), H = 60L) {
  scenario <- match.arg(scenario)
  stopifnot(H %in% c(30L, 60L))
  HC <- if (H == 60L) 4L else 2L; HS <- H - HC
  hetero <- scenario %in% c("B", "E", "E4")
  p <- list(
    scenario = scenario, H = as.integer(H), HS = HS, HC = HC,
    N_block = 20000L, psu_share = c(0.12, 0.16, 0.20, 0.24, 0.28), take = 22L,
    informative_R = if (scenario == "C") 2 else 1,

    p_female = 0.51, p_notrep = 0.12,

    a0 = -1.72, a_z = -0.25, a_z2 = 0.13, a_sex = 0.10, a_grp = c(0, 0.45, 0.10, 0.25),
    a_inc = -0.18, a_nr = 0.10, a_int = 0.45,

    b0 = -0.20, b_z = 0.15, b_z2 = -0.25, b_sex = 0.10, b_grp = c(0, 0.45, 0.30, -0.90),
    b_inc = -0.10, b_nr = 0.05, b_int = 0.30, c0 = 0.231, c_z = 0.10,

    sd_v = 0.30, sd_u = 0.30, sd_d = 0.25,
    sd_us = if (hetero) 0.20 else 0, sd_ds = if (hetero) 0.25 else 0,
    cert_d_mult = if (scenario == "E4") 2 else 1)

  if (hetero) {
    p$type <- data.frame(alpha = c(0.20, -0.20, 0.10, -0.10), beta = c(-0.15, 0.15, 0.25, -0.25),
                         gamma = c(0.08, -0.08, 0, 0), p_old = c(0.22, 0.28, 0.20, 0.30))
    p$pG <- rbind(c(0.70, 0.10, 0.13, 0.07), c(0.54, 0.16, 0.21, 0.09),
                  c(0.52, 0.20, 0.20, 0.08), c(0.72, 0.06, 0.14, 0.08))
    block_type <- rep_len(1:4, H)
  } else {
    p$type <- data.frame(alpha = 0, beta = 0, gamma = 0, p_old = 0.25)
    p$pG <- rbind(c(0.62, 0.13, 0.17, 0.08))
    block_type <- rep(1L, H)
  }
  certainty <- seq_len(H) > HS
  p$type$sd_d_tot <- sqrt(p$sd_d^2 + p$sd_ds^2)
  if (p$cert_d_mult != 1) {
    k0 <- nrow(p$type)
    extra <- p$type[block_type[certainty], ]; extra$sd_d_tot <- p$cert_d_mult * extra$sd_d_tot
    p$pG <- rbind(p$pG, p$pG[block_type[certainty], , drop = FALSE])
    p$type <- rbind(p$type, extra)
    block_type[certainty] <- k0 + seq_len(sum(certainty))
  }
  rownames(p$type) <- NULL
  p$sd_u_tot <- sqrt(p$sd_u^2 + p$sd_us^2)
  p$block <- data.frame(block = seq_len(H), type = block_type, certainty = certainty,
                        pair = (seq_len(H) + 1L) %/% 2L, unit = 2L - seq_len(H) %% 2L)
  p$type_share <- as.numeric(table(factor(block_type, levels = seq_len(nrow(p$type))))) / H
  p
}

dgp$lin_A <- function(p, age, sex, grp, inc, nr) {
  z <- (age - 50) / 15
  p$a0 + p$a_z * z + p$a_z2 * z^2 + p$a_sex * sex + p$a_grp[grp] + p$a_inc * (inc - 2.5) * (1 - nr) +
    p$a_nr * nr + p$a_int * (sex - 0.5) * z
}
dgp$lin_Y0 <- function(p, age, sex, grp, inc, nr) {
  z <- (age - 50) / 15
  p$b0 + p$b_z * z + p$b_z2 * z^2 + p$b_sex * sex + p$b_grp[grp] + p$b_inc * (inc - 2.5) * (1 - nr) +
    p$b_nr * nr + p$b_int * (sex - 0.5) * z
}
dgp$lin_D <- function(p, age) p$c0 + p$c_z * (age - 50) / 15

dgp_eta0 <- function(p, age, sex, grp, inc, nr, exact = FALSE) {
  hf <- if (exact) dgp$h_direct else dgp$h
  la <- dgp$lin_A(p, age, sex, grp, inc, nr); l0 <- dgp$lin_Y0(p, age, sex, grp, inc, nr); ld <- dgp$lin_D(p, age)
  old <- age >= 60
  sw <- sg <- sgq1 <- s1g <- s1gq0 <- numeric(length(age))
  for (k in seq_len(nrow(p$type))) {
    if (p$type_share[k] == 0) next
    tk <- p$type[k, ]
    wk <- p$type_share[k] * p$pG[k, grp] * ifelse(old, tk$p_old / 20, (1 - tk$p_old) / 40)
    gk <- hf(la + tk$alpha, p$sd_v)
    q1 <- hf(l0 + tk$beta + ld + tk$gamma, sqrt(p$sd_u_tot^2 + tk$sd_d_tot^2))
    q0 <- hf(l0 + tk$beta, p$sd_u_tot)
    sw <- sw + wk; sg <- sg + wk * gk; sgq1 <- sgq1 + wk * gk * q1
    s1g <- s1g + wk * (1 - gk); s1gq0 <- s1gq0 + wk * (1 - gk) * q0
  }
  list(g0 = sg / sw, Q1 = sgq1 / sg, Q0 = s1gq0 / s1g)
}

dgp$cov_nodes <- function(p, k, n_age = 24L, n_inc = 24L) {
  gl_a <- dgp$gauss_legendre(n_age); gl_i <- dgp$gauss_legendre(n_inc)
  tk <- p$type[k, ]
  ages <- rbind(data.frame(age = 20 + 40 * gl_a$x, wa = (1 - tk$p_old) * gl_a$w),
                data.frame(age = 60 + 20 * gl_a$x, wa = tk$p_old * gl_a$w))
  incs <- rbind(data.frame(inc = 5 * gl_i$x, nr = 0, wi = (1 - p$p_notrep) * gl_i$w),
                data.frame(inc = 0, nr = 1, wi = p$p_notrep))
  g <- expand.grid(ia = seq_len(nrow(ages)), ii = seq_len(nrow(incs)), sex = 0:1, grp = 1:4)
  data.frame(age = ages$age[g$ia], sex = g$sex, grp = g$grp, inc = incs$inc[g$ii], nr = incs$nr[g$ii],
             w = ages$wa[g$ia] * incs$wi[g$ii] * ifelse(g$sex == 1, p$p_female, 1 - p$p_female) * p$pG[k, g$grp])
}

dgp_centre <- function(p, n_age = 24L, n_inc = 24L) {
  psi <- pA <- pY <- 0; gmin <- Inf; gmax <- -Inf
  for (k in seq_len(nrow(p$type))) {
    if (p$type_share[k] == 0) next
    nd <- dgp$cov_nodes(p, k, n_age, n_inc)
    e <- dgp_eta0(p, nd$age, nd$sex, nd$grp, nd$inc, nd$nr, exact = TRUE)
    psi <- psi + p$type_share[k] * sum(nd$w * (e$Q1 - e$Q0))
    pA  <- pA  + p$type_share[k] * sum(nd$w * e$g0)
    pY  <- pY  + p$type_share[k] * sum(nd$w * (e$g0 * e$Q1 + (1 - e$g0) * e$Q0))
    gmin <- min(gmin, e$g0); gmax <- max(gmax, e$g0)
  }

  cr <- expand.grid(age = seq(20, 80, by = 0.5), sex = 0:1, grp = 1:4, inc = c(0, 2.5, 5), nr = 0:1)
  cr$inc[cr$nr == 1] <- 0
  e <- dgp_eta0(p, cr$age, cr$sex, cr$grp, cr$inc, cr$nr, exact = TRUE)
  list(Psi = psi, exposure = pA, outcome = pY, g0_min = min(gmin, e$g0), g0_max = max(gmax, e$g0))
}

dgp_population <- function(p, seed) {
  set.seed(seed)
  H <- p$H; M <- length(p$psu_share)
  psu_tab <- do.call(rbind, lapply(seq_len(H), function(b) {
    if (p$block$certainty[b]) data.frame(block = b, psu = 1L, size = p$N_block, prob = 1)
    else data.frame(block = b, psu = seq_len(M), size = as.integer(round(p$N_block * p$psu_share)), prob = p$psu_share)
  }))
  stopifnot(all(tapply(psu_tab$size, psu_tab$block, sum) == p$N_block))
  J <- nrow(psu_tab); cert <- p$block$certainty[psu_tab$block]; ty <- p$block$type[psu_tab$block]

  s_u <- rnorm(H, 0, p$sd_us); s_d <- rnorm(H, 0, p$sd_ds)
  psu_tab$v <- rnorm(J, 0, p$sd_v)
  u_psu <- rnorm(J, 0, p$sd_u); d_psu <- rnorm(J, 0, p$sd_d)
  u_cert <- rnorm(J, 0, p$sd_u_tot); d_cert <- rnorm(J, 0, p$type$sd_d_tot[ty])
  psu_tab$u <- ifelse(cert, u_cert, u_psu + s_u[psu_tab$block])
  psu_tab$d <- ifelse(cert, d_cert, d_psu + s_d[psu_tab$block])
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
  la <- dgp$lin_A(p, age, sex, grp, inc, nr) + p$type$alpha[tyi] + psu_tab$v[pid]
  A  <- as.integer(runif(N) < plogis(la))
  ly <- dgp$lin_Y0(p, age, sex, grp, inc, nr) + p$type$beta[tyi] + psu_tab$u[pid] +
        A * (dgp$lin_D(p, age) + p$type$gamma[tyi] + psu_tab$d[pid])
  Y  <- as.integer(runif(N) < plogis(ly))
  e  <- dgp_eta0(p, age, sex, grp, inc, nr)
  phi <- (A / e$g0 - (1 - A) / (1 - e$g0)) * (Y - ifelse(A == 1L, e$Q1, e$Q0)) + e$Q1 - e$Q0
  pop <- data.frame(pid = pid, block = psu_tab$block[pid], age = age, sex = sex, grp = grp, inc = inc, nr = nr,
                    A = A, Y = Y, g0 = e$g0, Q01 = e$Q1, Q00 = e$Q0, phi = phi)
  cell <- (grp - 1L) * 2L + as.integer(old) + 1L
  list(pop = pop, psu = psu_tab, cell = cell, rows_by_psu = split(seq_len(N), pid),
       Psi_N = mean(phi), tau_N = mean(e$Q1 - e$Q0), exposure = mean(A), outcome = mean(Y), seed = seed)
}

dgp_sample <- function(P, p, seed) {
  set.seed(seed)
  M <- length(p$psu_share)
  drawn <- vapply(seq_len(p$H), function(b) {
    ids <- P$psu$id[P$psu$block == b]
    if (length(ids) == 1L) ids else ids[sample.int(M, 1L, prob = p$psu_share)]
  }, integer(1))
  out <- vector("list", p$H)
  for (b in seq_len(p$H)) {
    j <- drawn[b]; rows <- P$rows_by_psu[[j]]
    w1 <- 1 / P$psu$prob[j]
    cellj <- P$cell[rows]
    take <- integer(0); wt <- numeric(0)
    for (cc in 1:8) {
      rc <- rows[cellj == cc]
      if (!length(rc)) next
      if (p$informative_R == 1) {
        n_c <- min(p$take, length(rc))
        sel <- if (length(rc) > n_c) rc[sample.int(length(rc), n_c)] else rc
        take <- c(take, sel); wt <- c(wt, rep(w1 * length(rc) / n_c, length(sel)))
      } else {

        y <- P$pop$Y[rc]; r1 <- rc[y == 1L]; r0 <- rc[y == 0L]
        n_c <- min(p$take, length(rc))
        n1 <- round(n_c * p$informative_R * length(r1) / (p$informative_R * length(r1) + length(r0)))
        n1 <- max(min(n1, length(r1)), n_c - length(r0)); n0 <- n_c - n1
        if (n1 > 0) { s1 <- if (length(r1) > n1) r1[sample.int(length(r1), n1)] else r1
                      take <- c(take, s1); wt <- c(wt, rep(w1 * length(r1) / n1, n1)) }
        if (n0 > 0) { s0 <- if (length(r0) > n0) r0[sample.int(length(r0), n0)] else r0
                      take <- c(take, s0); wt <- c(wt, rep(w1 * length(r0) / n0, n0)) }
      }
    }
    d <- P$pop[take, ]
    d$w <- wt; d$vstratum <- p$block$pair[b]; d$vunit <- p$block$unit[b]; d$certainty <- p$block$certainty[b]
    out[[b]] <- d
  }
  s <- do.call(rbind, out)
  rownames(s) <- NULL
  s$grp <- factor(s$grp, levels = 1:4, labels = c("g1", "g2", "g3", "g4"))
  s
}

dgp_release_E <- function(s, seed) {
  set.seed(seed)
  unit <- s$vunit
  for (b in unique(s$block[s$certainty])) {
    ix <- which(s$block == b)
    for (cell in split(ix, s$w[ix])) {
      first <- sample.int(2L, 1L)
      unit[cell] <- sample(rep_len(c(first, 3L - first), length(cell)))
    }
  }
  s$vunit_E <- unit
  s
}

dgp_shortfall_E <- function(p, n_gh = 14L, n_age = 16L, n_inc = 12L) {
  gh <- dgp$gauss_hermite(n_gh)
  g3 <- expand.grid(iv = seq_len(n_gh), iu = seq_len(n_gh), id = seq_len(n_gh))
  w3 <- gh$w[g3$iv] * gh$w[g3$iu] * gh$w[g3$id]
  cb <- which(p$block$certainty)
  per_block <- vapply(cb, function(b) {
    k <- p$block$type[b]; tk <- p$type[k, ]
    nd <- dgp$cov_nodes(p, k, n_age, n_inc)
    e <- dgp_eta0(p, nd$age, nd$sex, nd$grp, nd$inc, nd$nr, exact = TRUE)
    la <- dgp$lin_A(p, nd$age, nd$sex, nd$grp, nd$inc, nd$nr) + tk$alpha
    l0 <- dgp$lin_Y0(p, nd$age, nd$sex, nd$grp, nd$inc, nd$nr) + tk$beta
    ld <- dgp$lin_D(p, nd$age) + tk$gamma
    tau <- sum(nd$w * (e$Q1 - e$Q0))
    ebar <- vapply(seq_len(nrow(g3)), function(i) {
      v <- p$sd_v * gh$x[g3$iv[i]]; u <- p$sd_u_tot * gh$x[g3$iu[i]]; d <- tk$sd_d_tot * gh$x[g3$id[i]]
      gi <- plogis(la + v); m1 <- plogis(l0 + u + ld + d); m0 <- plogis(l0 + u)
      tau + sum(nd$w * (gi / e$g0 * (m1 - e$Q1) - (1 - gi) / (1 - e$g0) * (m0 - e$Q0)))
    }, numeric(1))
    m <- sum(w3 * ebar)
    c(mean = m, var = sum(w3 * (ebar - m)^2))
  }, numeric(2))
  rho <- 1 / p$H
  shortfall <- sum(rho^2 * per_block["var", ])
  fixed <- sum(tapply(rho * per_block["mean", ], p$block$pair[cb], function(m) (m[1] - m[2])^2))
  list(var_block_mean = per_block["var", ], mean_block_score = per_block["mean", ], share = rho,
       shortfall = shortfall, fixed_difference = fixed, whole_minus_split = shortfall + fixed)
}

dgp_check <- function(p) {
  mu <- seq(-9, 9, length.out = 4001)
  s_all <- unique(c(p$sd_v, p$sd_u_tot, sqrt(p$sd_u_tot^2 + p$type$sd_d_tot^2)))
  spline_err <- max(vapply(s_all, function(s) max(abs(dgp$h(mu, s) - dgp$h_direct(mu, s))), numeric(1)))
  gh2 <- dgp$gauss_hermite(96)
  h96 <- function(m, s) { o <- numeric(length(m)); for (q in seq_along(gh2$x)) o <- o + gh2$w[q] * plogis(m + s * gh2$x[q]); o }
  gh_err <- max(vapply(s_all, function(s) max(abs(h96(mu, s) - dgp$h_direct(mu, s))), numeric(1)))
  c1 <- dgp_centre(p, 24L, 24L); c2 <- dgp_centre(p, 40L, 40L)
  list(spline_error = spline_err, hermite_error = gh_err, Psi_24 = c1$Psi, Psi_40 = c2$Psi,
       quadrature_error = abs(c1$Psi - c2$Psi))
}
