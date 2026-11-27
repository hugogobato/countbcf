# Independent numerical checks for the shared count-model leaf kernel.
# Run against an installed package from the current source.
library(countbcf)
gig <- getFromNamespace("gig_norm", "countbcf")

# Integrate on log(x), centered at the mode of the transformed integrand.
# This reference does not use Bessel functions or the sampler's mixture code.
log_integral <- function(lambda, chi, psi) {
  if (chi == 0) return(lgamma(lambda) - lambda * log(psi / 2))
  if (psi == 0) return(lgamma(-lambda) + lambda * log(chi / 2))
  mode_x <- if (lambda >= 0)
    (lambda + sqrt(lambda^2 + chi * psi)) / psi else
    chi / (sqrt(lambda^2 + chi * psi) - lambda)
  center <- log(mode_x)
  f <- function(t) lambda * t - (chi * exp(-t) + psi * exp(t)) / 2
  peak <- f(center)
  peak + log(integrate(function(u) exp(f(center + u) - peak),
    -40, 40, rel.tol = 1e-10, subdivisions = 1000L)$value)
}
cases <- expand.grid(lambda = c(-300, -50.01, -50, -49.99, -1, 0, 1,
  49.99, 50, 50.01, 250, 1000), chi = c(.02, 2, 500), psi = c(.04, 4, 600))
actual <- mapply(gig, cases$lambda, cases$chi, cases$psi)
expected <- mapply(log_integral, cases$lambda, cases$chi, cases$psi)
stopifnot(all(is.finite(actual)), max(abs(actual - expected)) < 2e-7)
cat("GIG log-integral grid: ", nrow(cases), " cases; maximum absolute error = ",
    format(max(abs(actual - expected)), digits = 7), "\n", sep = "")
for (p in c(.1, 1, 250)) {
  stopifnot(abs(gig(p, 0, 7) - log_integral(p, 0, 7)) < 1e-10,
    abs(gig(-p, 7, 0) - log_integral(-p, 7, 0)) < 1e-10)
}

# Check the marginal leaf likelihood and posterior mixture probability
# against direct integration of the symmetric Gamma/inverse-Gamma prior.
c0 <- 250.5
d0 <- exp(digamma(c0))
for (s in c(200, 201, 250, 300, 301, 500)) {
  exposure <- 400
  a <- gig(s + c0, 0, 2 * (d0 + exposure))
  b <- gig(s - c0, 2 * d0, 2 * exposure)
  lse <- function(x, y) max(x, y) + log1p(exp(-abs(x - y)))
  marginal <- lse(a, b) - gig(c0, 0, 2 * d0) - log(2)
  qa <- log_integral(s + c0, 0, 2 * (d0 + exposure))
  qb <- log_integral(s - c0, 2 * d0, 2 * exposure)
  reference <- lse(qa, qb) - log_integral(c0, 0, 2 * d0) - log(2)
  stopifnot(abs(marginal - reference) < 2e-7,
    abs(plogis(a - b) - plogis(qa - qb)) < 2e-7)
}

# Regression for zero/one/all-zero ZIP/ZINB data. Previously no-zero data
# could index beyond the vector and the last zero was never reassigned.
# Raw state diagnostics verify every observed zero is eligible for updating.
set.seed(142)
x <- matrix(seq(-1, 1, length.out = 40), ncol = 1)
z <- rep(0:1, 20)
for (model in c("zipoisson", "zinb")) {
  for (nzero in c(0L, 1L, 40L)) {
    y <- rep(1, 40)
    if (nzero > 0) y[seq_len(nzero)] <- 0
    fit <- countbcf(y = y, z = z, x_control = x, x_moderate = x,
      x_zero = x, x_pos = x, pihat = rep(.5, 40), count_model = model,
      nburn = 100, nsim = 20, ntree_control = 3, ntree_moderate = 2,
      nztree_control = 3, nztree_moderate = 2, debug = TRUE,
      update_interval = 10000)
    stopifnot(fit$raw_fit$n_zero == nzero,
      all(is.finite(fit$mu_f_post)), all(is.finite(fit$mu_f0_post)),
      all(is.finite(fit$mu_f1_post)))
    # The shared count-BART backend needs the same zero-block regression.
    # Set its irrelevant Gaussian working-scale inputs explicitly for
    # constant outcomes; this test targets the count kernel and zero block.
    bart <- count_bart(y = y, x = cbind(x, z), a0 = 1, lambda = 1,
      nburn = 100, nsim = 10, ntree = 3, nztree = 3, debug = TRUE,
      return_trees = FALSE, count_model = model, update_interval = 10000)
    stopifnot(bart$raw_fit$n_zero == nzero, all(is.finite(bart$f_post)))
  }
}
cat("Count-kernel quadrature, mixture and zero-block regression checks passed.\n")
