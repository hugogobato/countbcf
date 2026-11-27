#' Corrected Synthetic DGPs for CountBCF Count and Zero-Inflated Benchmarks
#'
#' Fixes five design flaws identified in the 2026-11-18 audit:
#'   1. Finite all-order moments in nonlinear designs by replacing unbounded
#'      0.4 * X2 * X3 with bounded 0.5 * tanh(X2) * tanh(X3).
#'   2. Orthogonal/decorrelated linear heterogeneity tau_h(X) so
#'      cor(mu_c, tau_h) = 0 and effects are not 72-73% negative.
#'   3. High-precision 1,000,000-draw population ATE calibration (cached).
#'   4. Fixed binary covariate columns X[, 4] ~ Bern(0.6), X[, 5] ~ Bern(0.4)
#'      regardless of ambient dimension p >= 5 (making signal cols p-invariant).
#'   5. Shared fresh cohort seeds 41001:41100 (41001:41020 = 20-rep pilot;
#'      41021:41100 = 80-rep completion) across all compared methods.

sigmoid <- function(x) 1 / (1 + exp(-x))

.true_propensity <- function(X) sigmoid(0.5 * X[, 1] - 0.4 * X[, 2])

DGP_SPECS <- list(
  linear_poisson_cate = list(
    study = "count", family = "linear", count_model = "poisson", kappa = NA_real_,
    f_mu_count = function(X) 1.0 + 0.5 * X[, 1] - 0.3 * X[, 2] + 0.2 * X[, 3],
    f_tau_het  = function(X) 0.30 * X[, 1] + 0.30 * X[, 2] - 0.30 * X[, 3],
    f_mu_zi = NULL, f_tau_zi = NULL
  ),
  nonlinear_poisson_cate = list(
    study = "count", family = "nonlinear", count_model = "poisson", kappa = NA_real_,
    f_mu_count = function(X) {
      0.8 + 0.6 * sin(X[, 1]) + 0.5 * tanh(X[, 2]) * tanh(X[, 3]) + 0.5 * (X[, 4] > 0)
    },
    f_tau_het  = function(X) {
      0.80 * sin(X[, 1]) + 0.50 * (X[, 2] > 0) * X[, 3] - 0.40 * X[, 5]
    },
    f_mu_zi = NULL, f_tau_zi = NULL
  ),
  linear_nb_cate = list(
    study = "count", family = "linear", count_model = "nb", kappa = 2,
    f_mu_count = function(X) 1.0 + 0.5 * X[, 1] - 0.3 * X[, 2] + 0.2 * X[, 3],
    f_tau_het  = function(X) 0.30 * X[, 1] + 0.30 * X[, 2] - 0.30 * X[, 3],
    f_mu_zi = NULL, f_tau_zi = NULL
  ),
  nonlinear_nb_cate = list(
    study = "count", family = "nonlinear", count_model = "nb", kappa = 2,
    f_mu_count = function(X) {
      0.8 + 0.6 * sin(X[, 1]) + 0.5 * tanh(X[, 2]) * tanh(X[, 3]) + 0.5 * (X[, 4] > 0)
    },
    f_tau_het  = function(X) {
      0.80 * sin(X[, 1]) + 0.50 * (X[, 2] > 0) * X[, 3] - 0.40 * X[, 5]
    },
    f_mu_zi = NULL, f_tau_zi = NULL
  ),
  linear_zip_cate = list(
    study = "zi", family = "linear", count_model = "zipoisson", kappa = NA_real_,
    f_mu_count = function(X) 1.0 + 0.5 * X[, 1] - 0.3 * X[, 2] + 0.2 * X[, 3],
    f_tau_het  = function(X) 0.30 * X[, 1] + 0.30 * X[, 2] - 0.30 * X[, 3],
    f_mu_zi    = function(X) -1.0 + 0.5 * X[, 2],
    f_tau_zi   = function(X) -0.50 * X[, 1] + 0.30 * X[, 3] - 0.40 * X[, 4]
  ),
  nonlinear_zip_cate = list(
    study = "zi", family = "nonlinear", count_model = "zipoisson", kappa = NA_real_,
    f_mu_count = function(X) {
      0.8 + 0.6 * sin(X[, 1]) + 0.5 * tanh(X[, 2]) * tanh(X[, 3]) + 0.5 * (X[, 4] > 0)
    },
    f_tau_het  = function(X) {
      0.80 * sin(X[, 1]) + 0.50 * (X[, 2] > 0) * X[, 3] - 0.40 * X[, 5]
    },
    f_mu_zi    = function(X) -1.0 + 0.7 * abs(X[, 2]) - 0.5 * exp(-X[, 3]^2),
    f_tau_zi   = function(X) -0.60 * X[, 1] * X[, 4] + 0.40 * X[, 2] * (X[, 5] > 0)
  ),
  linear_zinb_cate = list(
    study = "zi", family = "linear", count_model = "zinb", kappa = 2,
    f_mu_count = function(X) 1.0 + 0.5 * X[, 1] - 0.3 * X[, 2] + 0.2 * X[, 3],
    f_tau_het  = function(X) 0.30 * X[, 1] + 0.30 * X[, 2] - 0.30 * X[, 3],
    f_mu_zi    = function(X) -1.0 + 0.5 * X[, 2],
    f_tau_zi   = function(X) -0.50 * X[, 1] + 0.30 * X[, 3] - 0.40 * X[, 4]
  ),
  nonlinear_zinb_cate = list(
    study = "zi", family = "nonlinear", count_model = "zinb", kappa = 2,
    f_mu_count = function(X) {
      0.8 + 0.6 * sin(X[, 1]) + 0.5 * tanh(X[, 2]) * tanh(X[, 3]) + 0.5 * (X[, 4] > 0)
    },
    f_tau_het  = function(X) {
      0.80 * sin(X[, 1]) + 0.50 * (X[, 2] > 0) * X[, 3] - 0.40 * X[, 5]
    },
    f_mu_zi    = function(X) -1.0 + 0.7 * abs(X[, 2]) - 0.5 * exp(-X[, 3]^2),
    f_tau_zi   = function(X) -0.60 * X[, 1] * X[, 4] + 0.40 * X[, 2] * (X[, 5] > 0)
  )
)

.CAL_CACHE <- new.env(parent = emptyenv())

#' Generate benchmark covariates with fixed binary indicators in cols 4 and 5
draw_covariates <- function(n, p = 5L) {
  p <- as.integer(p)
  if (p < 5L) stop("p must be at least 5")
  X <- matrix(stats::rnorm(n * 5L), nrow = n, ncol = 5L)
  X[, 4] <- stats::rbinom(n, 1L, 0.6)
  X[, 5] <- stats::rbinom(n, 1L, 0.4)
  if (p > 5L) {
    X <- cbind(X, matrix(stats::rnorm(n * (p - 5L)), nrow = n, ncol = p - 5L))
  }
  X
}

#' Calibrate log-rate intercept tau_const for population ATE target (cached)
calibrate_tau_const <- function(dgp_name, ate_target = 1.25, n_cal = 1000000L) {
  spec <- DGP_SPECS[[dgp_name]]
  if (is.null(spec)) stop("Unknown DGP: ", dgp_name)
  key <- sprintf("%s|%s|%.6f|%d", spec$study, spec$family, ate_target, as.integer(n_cal))
  if (exists(key, envir = .CAL_CACHE, inherits = FALSE)) {
    return(get(key, envir = .CAL_CACHE, inherits = FALSE))
  }

  old_seed <- if (exists(".Random.seed", envir = globalenv())) {
    get(".Random.seed", envir = globalenv())
  } else {
    NULL
  }
  on.exit({
    if (!is.null(old_seed)) {
      assign(".Random.seed", old_seed, envir = globalenv())
    }
  }, add = TRUE)

  seed_cal <- if (spec$study == "zi") 9999994L else 9999993L
  set.seed(seed_cal)
  Xc <- draw_covariates(as.integer(n_cal), 5L)
  mu_c <- spec$f_mu_count(Xc)
  het  <- spec$f_tau_het(Xc)

  if (spec$study == "count") {
    m0_c <- exp(mu_c)
    diff_fn <- function(tc) mean(m0_c * (exp(tc + het) - 1)) - ate_target
  } else {
    mz  <- spec$f_mu_zi(Xc)
    tz  <- spec$f_tau_zi(Xc)
    pz0 <- sigmoid(mz)
    pz1 <- sigmoid(mz + tz)
    diff_fn <- function(tc) {
      mean((1 - pz1) * exp(mu_c + tc + het) - (1 - pz0) * exp(mu_c)) - ate_target
    }
  }

  tc <- stats::uniroot(diff_fn, lower = -5, upper = 5,
                       extendInt = "yes", tol = 1e-8)$root
  assign(key, tc, envir = .CAL_CACHE)
  tc
}

#' Simulate one paired synthetic dataset for a given DGP and seed
draw_corrected_dgp <- function(dgp_name, n = 250L, p = 5L, seed, ate_target = 1.25,
                               n_cal = 1000000L) {
  spec <- DGP_SPECS[[dgp_name]]
  if (is.null(spec)) stop("Unknown DGP: ", dgp_name)
  tc <- calibrate_tau_const(dgp_name, ate_target = ate_target, n_cal = n_cal)

  set.seed(seed)
  X_sig <- draw_covariates(as.integer(n), 5L)
  pi_x <- .true_propensity(X_sig)
  Z <- stats::rbinom(as.integer(n), 1L, pi_x)

  log_lambda_0 <- spec$f_mu_count(X_sig)
  log_lambda_1 <- log_lambda_0 + tc + spec$f_tau_het(X_sig)
  log_lambda   <- ifelse(Z == 1L, log_lambda_1, log_lambda_0)
  lambda       <- exp(log_lambda)

  if (spec$study == "count") {
    Y <- if (is.na(spec$kappa)) {
      stats::rpois(as.integer(n), lambda)
    } else {
      stats::rnbinom(as.integer(n), size = spec$kappa, mu = lambda)
    }
    mu0 <- exp(log_lambda_0)
    mu1 <- exp(log_lambda_1)
    pct_struct_zero <- NA_real_
  } else {
    zi_logit_0 <- spec$f_mu_zi(X_sig)
    zi_logit_1 <- zi_logit_0 + spec$f_tau_zi(X_sig)
    p_zi_0 <- sigmoid(zi_logit_0)
    p_zi_1 <- sigmoid(zi_logit_1)
    p_zi   <- ifelse(Z == 1L, p_zi_1, p_zi_0)
    is_struct_zero <- stats::rbinom(as.integer(n), 1L, p_zi)
    Y_count <- if (is.na(spec$kappa)) {
      stats::rpois(as.integer(n), lambda)
    } else {
      stats::rnbinom(as.integer(n), size = spec$kappa, mu = lambda)
    }
    Y <- ifelse(is_struct_zero == 1L, 0L, Y_count)
    mu0 <- (1 - p_zi_0) * exp(log_lambda_0)
    mu1 <- (1 - p_zi_1) * exp(log_lambda_1)
    pct_struct_zero <- mean(is_struct_zero == 1L)
  }

  p <- as.integer(p)
  if (p < 5L) stop("p must be at least 5")
  X <- if (p > 5L) {
    cbind(X_sig, matrix(stats::rnorm(as.integer(n) * (p - 5L)), nrow = as.integer(n), ncol = p - 5L))
  } else {
    X_sig
  }

  cate <- mu1 - mu0
  list(
    study = spec$study,
    dgp = dgp_name,
    count_model = spec$count_model,
    kappa = spec$kappa,
    seed = as.integer(seed),
    y = as.integer(Y),
    z = as.integer(Z),
    x = X,
    pihat = pi_x,
    mu0 = mu0,
    mu1 = mu1,
    cate = cate,
    ate = mean(cate),
    tau_const = tc,
    pct_zero = mean(Y == 0L),
    pct_struct_zero = pct_struct_zero
  )
}
