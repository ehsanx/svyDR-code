set.seed(20261122)
H <- 12; V <- 3; dimn <- 4
a <- matrix(rnorm(H * dimn) * rep(runif(H, 0.2, 2), dimn), H, dimn)
a <- sweep(a, 2, colMeans(a))
stopifnot(max(abs(colSums(a))) < 1e-12)
pairs <- matrix(1:H, ncol = 2, byrow = TRUE)
ss <- function(x) sum(x^2)
fold_sum <- function(fold) sum(sapply(sort(unique(fold)), function(v) ss(colSums(a[fold == v, , drop = FALSE]))))

R <- 400000

m <- H / V
mc_U <- mean(replicate(R, fold_sum(sample(rep(1:V, each = m)))))
th_U <- (H - m) / (H - 1) * sum(a^2)

P <- H / 2; mp <- P / V
mc_W <- mean(replicate(R, { fp <- sample(rep(1:V, each = mp)); fold_sum(rep(fp, each = 2)) }))
abar <- a[pairs[, 1], ] + a[pairs[, 2], ]
th_W <- (P - mp) / (P - 1) * sum(abar^2)

grid <- as.matrix(expand.grid(rep(list(0:1), P)))
ex_S <- mean(apply(grid, 1, function(z) { fold <- integer(H); fold[pairs[, 1]] <- 1 + z; fold[pairs[, 2]] <- 2 - z; fold_sum(fold) }))
adif <- a[pairs[, 1], ] - a[pairs[, 2], ]
th_S <- 0.5 * sum(adif^2)

cat(sprintf("sum |a_b|^2 = %.6f\n", sum(a^2)))
cat(sprintf("(U) Monte Carlo %.5f  formula %.5f  ratio %.4f\n", mc_U, th_U, mc_U / th_U))
cat(sprintf("(W) Monte Carlo %.5f  formula %.5f  ratio %.4f   bound 2 sum|a|^2 = %.5f\n", mc_W, th_W, mc_W / th_W, 2 * sum(a^2)))
cat(sprintf("(S) exact       %.5f  formula %.5f  difference %.2e   bound sum|a|^2 = %.5f\n", ex_S, th_S, ex_S - th_S, sum(a^2)))

x1 <- rnorm(dimn); x2 <- rnorm(dimn)
z <- grid[5, ]; fold <- integer(H); fold[pairs[, 1]] <- 1 + z; fold[pairs[, 2]] <- 2 - z
A1 <- colSums(a[fold == 1, ]); A2 <- colSums(a[fold == 2, ])
cat(sprintf("two folds: <A1,x1> + <A2,x2> - <A1,x1-x2> = %.2e\n", sum(A1 * x1) + sum(A2 * x2) - sum(A1 * (x1 - x2))))
