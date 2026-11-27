# Storage-only regression: compact Gaussian BCF draws must reproduce retained
# forests without changing the random stream, posterior fits or response units.
library(countbcf)
set.seed(815)
n <- 55L
x <- cbind(a = rnorm(n), b = rep(0:1, length.out = n))
pihat <- plogis(.4 * x[, 1] - .2 * x[, 2])
z <- rbinom(n, 1, pihat)
y <- 7 + .7 * x[, 1] + z * (1 + x[, 1] / 3) + rnorm(n, sd = .8)
# Input is intentionally neither outcome-sorted nor covariate-sorted.
for (inc in c("none", "control", "moderate", "both")) {
  for (hyper in c(TRUE, FALSE)) {
    args <- list(y = y, z = z, x_control = x,
      x_moderate = x[, 1, drop = FALSE], pihat = pihat,
      include_pi = inc, nburn = 100L, nsim = 24L, nthin = 2L,
      ntree_control = 6L, ntree_moderate = 3L,
      use_muscale = hyper, use_tauscale = hyper,
      update_interval = 10000L, debug = TRUE)
    set.seed(752)
    full <- do.call(bcf_binary, args) # TRUE remains the default.
    full_seed <- .Random.seed
    set.seed(752)
    compact <- do.call(bcf_binary, c(args, list(return_trees = FALSE)))
    stopifnot(identical(full_seed, .Random.seed))
    for (nm in c("sigma", "yhat", "mu_scale", "tau_scale", "mu_post", "tau_post",
                 "random_effects", "random_effects_sd"))
      stopifnot(identical(full[[nm]], compact[[nm]]))
    xc <- if (inc %in% c("control", "both")) cbind(x, pihat) else x
    xm <- if (inc %in% c("moderate", "both"))
      cbind(x[, 1, drop = FALSE], pihat) else x[, 1, drop = FALSE]
    tree_tau <- get_forest_fit(full$moderate_fit, xm)
    tree_mu <- mean(y) + get_forest_fit(full$control_fit, xc)
    stopifnot(isTRUE(all.equal(unname(compact$tau_post), unname(tree_tau), tolerance = 1e-12)),
      isTRUE(all.equal(unname(compact$mu_post), unname(tree_mu), tolerance = 1e-12)),
      max(abs(compact$yhat - compact$mu_post - sweep(compact$tau_post, 2, z, "*"))) < 1e-10,
      is.null(compact$control_fit), is.null(compact$moderate_fit),
      all(vapply(compact$raw_fit$tree_trace, is.null, logical(1))),
      all(vapply(compact$raw_fit$tree_streams, is.null, logical(1))),
      all(vapply(compact$raw_fit$tree_serials, is.null, logical(1))),
      identical(full$control_fit$str, full$raw_fit$tree_streams[[1]]),
      identical(full$moderate_fit$str, full$raw_fit$tree_streams[[2]]))
  }
}
cat("Gaussian storage checks passed: unchanged RNG/fits/scales, original row order, " ,
    "response-unit coefficients matching retained-forest predictions, and no compact tree history.\n", sep = "")
