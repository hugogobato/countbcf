#!/usr/bin/env Rscript
# Standalone smoke test for the installed `countbcf` package.
# Verifies:
#   1. All four countbcf likelihoods ("poisson", "nb", "zipoisson", "zinb")
#   2. Zero-block edge cases (0, 1, and all zeros) for ZI models
#   3. Default own-tree moderator prior (a0_moderate = NULL) and explicit NA opt-out
#   4. Gaussian BCF comparator (bcf_binary + get_forest_fit)

suppressPackageStartupMessages(library(countbcf))

set.seed(2026)
n <- 40L
x <- cbind(rnorm(n), rnorm(n), rbinom(n, 1L, 0.5))
pihat <- plogis(0.4 * x[, 1] - 0.3 * x[, 2])
z <- rbinom(n, 1L, pihat)
y <- ifelse(rbinom(n, 1L, 0.25) == 1L, 0L, rpois(n, exp(0.6 + 0.3 * x[, 1] + 0.25 * z)))

# 1. All four countbcf models
for (model in c("poisson", "nb", "zipoisson", "zinb")) {
  fit <- countbcf(
    y = y, z = z, x_control = x, x_moderate = x, x_zero = x, x_pos = x,
    pihat = pihat, count_model = model,
    nburn = 10, nsim = 10, ntree_control = 10, ntree_moderate = 5,
    nztree_control = 10, nztree_moderate = 5,
    update_interval = 1000, return_trees = FALSE
  )
  stopifnot(
    identical(dim(fit$mu_f_post), c(10L, n)),
    identical(dim(fit$tau_f_post), c(10L, n)),
    all(is.finite(fit$mu_f_post)),
    all(is.finite(fit$tau_f_post))
  )
  if (model %in% c("zipoisson", "zinb")) {
    stopifnot(
      all(is.finite(fit$mu_f0_post)),
      all(is.finite(fit$tau_f0_post)),
      all(is.finite(fit$mu_f1_post)),
      all(is.finite(fit$tau_f1_post))
    )
  }
  if (model %in% c("nb", "zinb")) {
    stopifnot(length(fit$kappa) == 10L, all(is.finite(fit$kappa)), all(fit$kappa > 0))
  }
}

# 2. Zero-block edge cases for ZI models (0, 1, and all observations equal to zero)
for (zi_model in c("zipoisson", "zinb")) {
  for (n_zero in c(0L, 1L, n)) {
    y_edge <- rep(1L, n)
    if (n_zero > 0L) y_edge[seq_len(n_zero)] <- 0L
    fit <- countbcf(
      y = y_edge, z = z, x_control = x, pihat = pihat,
      count_model = zi_model, nburn = 3, nsim = 3,
      ntree_control = 10, ntree_moderate = 5,
      nztree_control = 10, nztree_moderate = 5,
      update_interval = 1000
    )
    stopifnot(
      all(is.finite(fit$mu_f_post)), all(is.finite(fit$tau_f_post)),
      all(is.finite(fit$mu_f0_post)), all(is.finite(fit$tau_f0_post)),
      all(is.finite(fit$mu_f1_post)), all(is.finite(fit$tau_f1_post))
    )
  }
}

# 3. Prior calibration defaults and historical shared-prior opt-out
stopifnot(identical(formals(countbcf::countbcf)$base_moderate, 0.95))
fit_default <- countbcf(
  y = y, z = z, x_control = x, pihat = pihat,
  count_model = "poisson", nburn = 2, nsim = 2,
  update_interval = 1000, debug = TRUE
)
fit_shared <- countbcf(
  y = y, z = z, x_control = x, pihat = pihat,
  count_model = "poisson", nburn = 2, nsim = 2,
  update_interval = 1000, debug = TRUE, a0_moderate = NA_real_
)
a0_auto <- 0.5 * log(max(as.numeric(quantile(y, 0.95)), 1))
stopifnot(
  abs(trigamma(fit_default$const_args$leaf_c) - a0_auto^2 / 250) < 1e-8,
  abs(trigamma(fit_default$const_args$bart_specs[[2L]]$leaf_c) - a0_auto^2 / 50) < 1e-8,
  is.null(fit_shared$const_args$bart_specs[[2L]]$leaf_c)
)

# 4. Gaussian BCF comparator
gfit <- bcf_binary(
  y = as.numeric(y), z = z, x_control = x, x_moderate = x, pihat = pihat,
  nburn = 10, nsim = 10, include_pi = "control", sighat = sd(y),
  update_interval = 1000
)
tau_g <- get_forest_fit(gfit$moderate_fit, x)
stopifnot(identical(dim(tau_g), c(10L, n)), all(is.finite(tau_g)))

cat("All countbcf package smoke tests passed.\n")
