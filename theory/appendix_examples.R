# Limiting coverage in the four worked examples of the technical appendix, from the formulas given there.
# Base R only. Exit status 1 if a value differs from the appendix at its printed precision.
z95 <- 1.960; z50 <- 0.674
ok <- TRUE
show <- function(label, value, reported) {
  agree <- sprintf("%.3f", value) == reported
  ok <<- ok && agree
  cat(sprintf("  %-30s %.4f   appendix %s   %s\n", label, value, reported, if (agree) "agrees" else "DIFFERS"))
}
cat("Limiting coverage of the interval estimate +/- z (variance estimate)^(1/2)\n")

cat("\nExample \"A dominant block\": limit (e + Z) / 2^(1/2), coverage Phi(2^(1/2) z - 1) + Phi(2^(1/2) z + 1) - 1\n")
dominant <- function(z) pnorm(sqrt(2) * z - 1) + pnorm(sqrt(2) * z + 1) - 1
show("z = 1.960 (95% level)", dominant(z95), "0.962")
show("z = 0.674 (50% level)", dominant(z50), "0.456")

cat("\nExample \"Rare heavy PSUs\": limit Z - kappa with kappa = 1, coverage Phi(z - kappa) - Phi(-z - kappa)\n")
kappa <- 1
show("z = 1.960", pnorm(z95 - kappa) - pnorm(-z95 - kappa), "0.830")

cat("\nExample \"Equal weight totals in every sample\": R Poisson with mean lambda = 5, covered when |R - lambda| <= z R^(1/2)\n")
lambda <- 5; R <- 0:100
covered <- R[abs(R - lambda) <= z95 * sqrt(R)]
stopifnot(all(diff(covered) == 1L))
show(sprintf("z = 1.960, R from %d to %d", min(covered), max(covered)), sum(dpois(covered, lambda)), "0.870")

cat("\nExample \"Unbalanced shares within a pair\": variance ratio 1 + Z^2/16, covered when |Z| <= z (1 - z^2/16)^(-1/2)\n")
edge <- z95 / sqrt(1 - z95^2 / 16)
stopifnot(abs(edge^2 - z95^2 * (1 + edge^2 / 16)) < 1e-12)
show(sprintf("z = 1.960, |Z| <= %.4f", edge), 2 * pnorm(edge) - 1, "0.975")

cat(sprintf("\nAll values agree with the appendix at its printed precision: %s\n", ok))
if (!ok) quit(status = 1L)
