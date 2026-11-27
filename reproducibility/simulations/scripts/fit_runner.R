#!/usr/bin/env Rscript
#' Run one (method, dgp) cell over a specified seed set on the corrected DGPs.
#'
#' Usage (from repository root):
#'   Rscript reproducibility/simulations/scripts/fit_runner.R \
#'     <sim_root> <method> <dgp> <seeds_spec> <out_prefix> [grf_threads] [N] [P] [ATE_TARGET]
#'
#' Optional environment overrides:
#'   CBCF_R_LIBRARY  Additional R library path prepended to .libPaths()
#'   CBCF_NBURN      MCMC burn-in iterations (default: 1000)
#'   CBCF_NSIM       MCMC saved draws / parametric MC draws (default: 1000)
#'   CBCF_NTHIN      MCMC thinning interval (default: 1)
#'
#' Example:
#'   Rscript reproducibility/simulations/scripts/fit_runner.R \
#'     reproducibility/simulations countbcf linear_poisson_cate 41001:41005 \
#'     reproducibility/simulations/results/raw/countbcf__linear_poisson_cate__41001_41005 1 250 5 1.25

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5L) {
  stop("Usage: fit_runner.R <sim_root> <method> <dgp> <seeds_spec> <out_prefix> [grf_threads] [N] [P] [ATE_TARGET]")
}

root        <- normalizePath(args[1L], mustWork = TRUE)
method      <- args[2L]
dgp_name    <- args[3L]
seeds_spec  <- args[4L]
out_prefix  <- args[5L]
grf_threads <- if (length(args) >= 6L) as.integer(args[6L]) else 1L
N_OBS       <- if (length(args) >= 7L) as.integer(args[7L]) else 250L
P_DIM       <- if (length(args) >= 8L) as.integer(args[8L]) else 5L
ATE_TARGET  <- if (length(args) >= 9L) as.numeric(args[9L]) else 1.25

FACTOR_VARIED <- if (N_OBS == 250L && P_DIM == 5L && abs(ATE_TARGET - 1.25) < 1e-8) {
  "REF"
} else if (P_DIM == 5L && abs(ATE_TARGET - 1.25) < 1e-8) {
  "N"
} else if (N_OBS == 250L && abs(ATE_TARGET - 1.25) < 1e-8) {
  "P"
} else if (N_OBS == 250L && P_DIM == 5L) {
  "ATE"
} else {
  "CUSTOM"
}

rlib_env <- Sys.getenv("CBCF_R_LIBRARY", unset = "")
if (nzchar(rlib_env) && dir.exists(rlib_env)) {
  .libPaths(c(rlib_env, .libPaths()))
}

source(file.path(root, "dgp", "corrected_dgps.R"))

spec <- DGP_SPECS[[dgp_name]]
if (is.null(spec)) stop("Unknown DGP: ", dgp_name)

parse_seeds <- function(spec_str) {
  parts <- strsplit(spec_str, ",", fixed = TRUE)[[1L]]
  out <- integer(0)
  for (pt in parts) {
    pt <- trimws(pt)
    if (grepl(":", pt, fixed = TRUE)) {
      ab <- as.integer(strsplit(pt, ":", fixed = TRUE)[[1L]])
      stopifnot(length(ab) == 2L, ab[1L] <= ab[2L])
      out <- c(out, seq.int(ab[1L], ab[2L]))
    } else if (nzchar(pt)) {
      out <- c(out, as.integer(pt))
    }
  }
  out
}

seeds <- parse_seeds(seeds_spec)
stopifnot(length(seeds) >= 1L)

NBURN <- as.integer(Sys.getenv("CBCF_NBURN", unset = "1000"))
NSIM  <- as.integer(Sys.getenv("CBCF_NSIM",  unset = "1000"))
NTHIN <- as.integer(Sys.getenv("CBCF_NTHIN", unset = "1"))
stopifnot(is.finite(NBURN), NBURN >= 1L, is.finite(NSIM), NSIM >= 1L, is.finite(NTHIN), NTHIN >= 1L)

#' Unified response-scale prediction contract for all GLMs
.glm_draws_contract <- function(draws, X0, X1, Z, link_mode = c("log", "zi"), pc = NULL) {
  link_mode <- match.arg(link_mode)
  if (is.null(dim(draws))) draws <- matrix(draws, nrow = NSIM)
  if (link_mode == "log") {
    mu0_post <- exp(draws %*% t(X0))
    mu1_post <- exp(draws %*% t(X1))
  } else {
    dc <- draws[, seq_len(pc), drop = FALSE]
    dz <- draws[, pc + seq_len(ncol(draws) - pc), drop = FALSE]
    lam0 <- exp(dc %*% t(X0))
    lam1 <- exp(dc %*% t(X1))
    pi0  <- stats::plogis(dz %*% t(X0))
    pi1  <- stats::plogis(dz %*% t(X1))
    mu0_post <- (1 - pi0) * lam0
    mu1_post <- (1 - pi1) * lam1
  }
  cate_post <- mu1_post - mu0_post
  z_mat <- matrix(Z, nrow = nrow(mu0_post), ncol = length(Z), byrow = TRUE)
  yhat  <- (1 - z_mat) * mu0_post + z_mat * mu1_post
  list(ate = rowMeans(cate_post), cate_post = cate_post, yhat_mean = colMeans(yhat))
}

.make_glm_df <- function(d) {
  p  <- ncol(d$x)
  xn <- paste0("X", seq_len(p))
  df <- data.frame(y = d$y, z = d$z, d$x)
  colnames(df) <- c("y", "z", xn)
  rhs <- paste0("z * (", paste(xn, collapse = " + "), ")")
  list(df = df, rhs = rhs)
}

fit_glm_poisson <- function(d) {
  prep <- .make_glm_df(d)
  form <- stats::as.formula(paste("y ~", prep$rhs))
  fit  <- stats::glm(form, family = stats::poisson(link = "log"), data = prep$df)
  beta <- stats::coef(fit)
  V    <- stats::vcov(fit)
  if (any(!is.finite(beta)) || any(!is.finite(V)) ||
      nrow(V) != length(beta) || ncol(V) != length(beta)) {
    stop("glm_poisson: non-finite or rank-deficient coefficients; p >= n?")
  }
  df0 <- prep$df; df0$z <- 0L
  df1 <- prep$df; df1$z <- 1L
  X0  <- stats::model.matrix(form, df0)
  X1  <- stats::model.matrix(form, df1)
  draws <- MASS::mvrnorm(n = NSIM, mu = beta, Sigma = V)
  .glm_draws_contract(draws, X0, X1, d$z, link_mode = "log")
}

fit_glm_nb <- function(d) {
  prep <- .make_glm_df(d)
  form <- stats::as.formula(paste("y ~", prep$rhs))
  fit  <- suppressWarnings(MASS::glm.nb(form, data = prep$df))
  beta <- stats::coef(fit)
  V    <- stats::vcov(fit)
  if (any(!is.finite(beta)) || any(!is.finite(V)) ||
      nrow(V) != length(beta) || ncol(V) != length(beta)) {
    stop("glm_nb: non-finite or rank-deficient coefficients; p >= n?")
  }
  df0 <- prep$df; df0$z <- 0L
  df1 <- prep$df; df1$z <- 1L
  X0  <- stats::model.matrix(form, df0)
  X1  <- stats::model.matrix(form, df1)
  draws <- MASS::mvrnorm(n = NSIM, mu = beta, Sigma = V)
  .glm_draws_contract(draws, X0, X1, d$z, link_mode = "log")
}

fit_glm_zi <- function(d, dist) {
  prep <- .make_glm_df(d)
  form <- stats::as.formula(paste("y ~", prep$rhs, "|", prep$rhs))
  fit  <- suppressWarnings(pscl::zeroinfl(form, data = prep$df, dist = dist))
  bc <- fit$coefficients$count
  bz <- fit$coefficients$zero
  pc <- length(bc); pz <- length(bz)
  b  <- c(bc, bz)
  V_full <- stats::vcov(fit)
  if (is.null(dim(V_full)) || nrow(V_full) < (pc + pz) || ncol(V_full) < (pc + pz)) {
    stop(sprintf("glm_%s: rank-deficient or incomplete vcov", if (dist == "poisson") "zip" else "zinb"))
  }
  V  <- V_full[seq_len(pc + pz), seq_len(pc + pz), drop = FALSE]
  if (any(!is.finite(b)) || any(!is.finite(V))) {
    stop(sprintf("glm_%s: non-finite coefficients/vcov", if (dist == "poisson") "zip" else "zinb"))
  }
  df0 <- prep$df; df0$z <- 0L
  df1 <- prep$df; df1$z <- 1L
  rhs_form <- stats::as.formula(paste("~", prep$rhs))
  X0 <- stats::model.matrix(rhs_form, df0)
  X1 <- stats::model.matrix(rhs_form, df1)
  if (ncol(X0) != pc) stop("glm_zi: design/coef mismatch")
  draws <- MASS::mvrnorm(n = NSIM, mu = b, Sigma = V)
  .glm_draws_contract(draws, X0, X1, d$z, link_mode = "zi", pc = pc)
}

fit_causal_forest <- function(d) {
  forest <- grf::causal_forest(
    X = d$x, Y = d$y, W = d$z,
    num.trees = 2000L, seed = 1L, num.threads = grf_threads
  )
  pred <- predict(forest, estimate.variance = TRUE)
  tau  <- pred$predictions
  v    <- pmax(pred$variance.estimates, 0)
  n    <- length(tau)
  cate_post <- matrix(
    stats::rnorm(NSIM * n, mean = rep(tau, each = NSIM), sd = rep(sqrt(v), each = NSIM)),
    nrow = NSIM, ncol = n
  )
  ate_est  <- grf::average_treatment_effect(forest, target.sample = "all")
  ate_post <- stats::rnorm(NSIM, mean = ate_est[["estimate"]], sd = ate_est[["std.err"]])
  yhat_mean <- as.numeric(forest$Y.hat + (d$z - forest$W.hat) * tau)
  list(ate = ate_post, cate_post = cate_post, yhat_mean = yhat_mean)
}

fit_countbcf <- function(d) {
  common_args <- list(
    y = d$y, z = d$z,
    x_control = d$x, x_moderate = d$x,
    pihat = d$pihat,
    nburn = NBURN, nsim = NSIM, nthin = NTHIN,
    count_model = d$count_model,
    include_pihat = "control",
    update_interval = max(1L, (NBURN + NSIM) %/% 2L),
    return_trees = FALSE
  )
  if (d$study == "zi") {
    common_args$x_zero <- d$x
    common_args$x_pos  <- d$x
  }
  fit <- do.call(countbcf::countbcf, common_args)
  if (d$study == "count") {
    mu0_post <- exp(fit$mu_f_post)
    mu1_post <- exp(fit$mu_f_post + fit$tau_f_post)
  } else {
    zi_logit_0 <- fit$mu_f0_post - fit$mu_f1_post
    zi_logit_1 <- (fit$mu_f0_post + fit$tau_f0_post) - (fit$mu_f1_post + fit$tau_f1_post)
    mu0_post <- (1 - sigmoid(zi_logit_0)) * exp(fit$mu_f_post)
    mu1_post <- (1 - sigmoid(zi_logit_1)) * exp(fit$mu_f_post + fit$tau_f_post)
  }
  cate_post <- mu1_post - mu0_post
  z_mat <- matrix(d$z, nrow = nrow(mu0_post), ncol = length(d$z), byrow = TRUE)
  yhat  <- (1 - z_mat) * mu0_post + z_mat * mu1_post
  list(ate = rowMeans(cate_post), cate_post = cate_post, yhat_mean = colMeans(yhat))
}

fit_bcf_gauss <- function(d) {
  fit <- countbcf::bcf_binary(
    y = d$y, z = d$z,
    x_control = d$x, x_moderate = d$x,
    pihat = d$pihat,
    nburn = NBURN, nsim = NSIM, nthin = NTHIN,
    include_pi = "control",
    sighat = stats::sd(d$y),
    update_interval = max(1L, (NBURN + NSIM) %/% 2L)
  )
  tau_post <- countbcf::get_forest_fit(fit$moderate_fit, d$x)
  list(ate = rowMeans(tau_post), cate_post = tau_post, yhat_mean = colMeans(fit$yhat))
}

FIT_DISPATCH <- list(
  glm_poisson   = fit_glm_poisson,
  glm_nb        = fit_glm_nb,
  glm_zip       = function(d) fit_glm_zi(d, "poisson"),
  glm_zinb      = function(d) fit_glm_zi(d, "negbin"),
  causal_forest = fit_causal_forest,
  countbcf      = fit_countbcf,
  bcf_gauss     = fit_bcf_gauss
)

fit_fn <- FIT_DISPATCH[[method]]
if (is.null(fit_fn)) stop("Unknown method: ", method)

if (method %in% c("glm_poisson", "glm_nb")) suppressPackageStartupMessages(library(MASS))
if (method %in% c("glm_zip", "glm_zinb"))   suppressPackageStartupMessages({ library(MASS); library(pscl) })
if (method == "causal_forest")              suppressPackageStartupMessages(library(grf))
if (method %in% c("countbcf", "bcf_gauss")) suppressPackageStartupMessages(library(countbcf))

summarize_fit <- function(res, d) {
  cate_post <- res$cate_post
  cate_mean <- colMeans(cate_post)
  cate_q025 <- apply(cate_post, 2L, stats::quantile, 0.025, names = FALSE)
  cate_q975 <- apply(cate_post, 2L, stats::quantile, 0.975, names = FALSE)
  cate_q250 <- apply(cate_post, 2L, stats::quantile, 0.250, names = FALSE)
  cate_q750 <- apply(cate_post, 2L, stats::quantile, 0.750, names = FALSE)
  true_mean_obs <- ifelse(d$z == 1L, d$mu1, d$mu0)

  ate_mean <- mean(res$ate)
  ate_q025 <- stats::quantile(res$ate, 0.025, names = FALSE)
  ate_q975 <- stats::quantile(res$ate, 0.975, names = FALSE)
  ate_cov  <- as.integer(ate_q025 <= d$ate && d$ate <= ate_q975)

  metrics_df <- data.frame(
    rmse_yhat       = sqrt(mean((res$yhat_mean - true_mean_obs)^2)),
    bias_yhat       = mean(res$yhat_mean - true_mean_obs),
    ate_mean        = ate_mean,
    ate_q025        = ate_q025,
    ate_q975        = ate_q975,
    ate_width       = as.numeric(ate_q975 - ate_q025),
    ate_coverage    = ate_cov,
    pehe            = sqrt(mean((cate_mean - d$cate)^2)),
    mae_cate        = mean(abs(cate_mean - d$cate)),
    cate_bias       = mean(cate_mean - d$cate),
    cate_cor        = suppressWarnings(stats::cor(cate_mean, d$cate)),
    cate_cov95      = mean(d$cate >= cate_q025 & d$cate <= cate_q975),
    cate_cov50      = mean(d$cate >= cate_q250 & d$cate <= cate_q750),
    cate_ci_width95 = mean(cate_q975 - cate_q025),
    stringsAsFactors = FALSE
  )

  bins <- ceiling(rank(d$cate, ties.method = "first") / (length(d$cate) / 5))
  qrows <- lapply(1:5, function(b) {
    idx <- which(bins == b)
    data.frame(
      truth_quintile = b,
      mean_truth     = mean(d$cate[idx]),
      mean_estimate  = mean(cate_mean[idx]),
      bias           = mean(cate_mean[idx] - d$cate[idx]),
      rmse           = sqrt(mean((cate_mean[idx] - d$cate[idx])^2)),
      coverage       = mean(d$cate[idx] >= cate_q025[idx] & d$cate[idx] <= cate_q975[idx]),
      width          = mean(cate_q975[idx] - cate_q025[idx]),
      stringsAsFactors = FALSE
    )
  })
  list(metrics = metrics_df, quintiles = do.call(rbind, qrows))
}

empty_metrics <- function() {
  data.frame(
    rmse_yhat = NA_real_, bias_yhat = NA_real_,
    ate_mean = NA_real_, ate_q025 = NA_real_, ate_q975 = NA_real_,
    ate_width = NA_real_, ate_coverage = NA_integer_,
    pehe = NA_real_, mae_cate = NA_real_, cate_bias = NA_real_,
    cate_cor = NA_real_, cate_cov95 = NA_real_, cate_cov50 = NA_real_,
    cate_ci_width95 = NA_real_,
    stringsAsFactors = FALSE
  )
}

metrics_csv   <- paste0(out_prefix, "_metrics.csv")
quintiles_csv <- paste0(out_prefix, "_quintiles.csv")
dir.create(dirname(metrics_csv), showWarnings = FALSE, recursive = TRUE)

# Resume cleanly if partial valid rows already exist in BOTH CSVs
done_seeds <- integer(0)
if (file.exists(metrics_csv) && file.exists(quintiles_csv)) {
  m_prev <- tryCatch(utils::read.csv(metrics_csv, stringsAsFactors = FALSE), error = function(e) NULL)
  q_prev <- tryCatch(utils::read.csv(quintiles_csv, stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.null(m_prev) && !is.null(q_prev) && nrow(m_prev) > 0 && nrow(q_prev) > 0) {
    q_counts <- table(q_prev$seed)
    valid_q_seeds <- as.integer(names(q_counts[q_counts == 5L]))
    done_seeds <- intersect(as.integer(m_prev$seed), valid_q_seeds)
    m_prev <- m_prev[m_prev$seed %in% done_seeds, , drop = FALSE]
    q_prev <- q_prev[q_prev$seed %in% done_seeds, , drop = FALSE]
    utils::write.csv(m_prev, metrics_csv, row.names = FALSE)
    utils::write.csv(q_prev, quintiles_csv, row.names = FALSE)
  } else {
    file.remove(metrics_csv)
    file.remove(quintiles_csv)
  }
}

m_written <- file.exists(metrics_csv) && length(done_seeds) > 0
q_written <- file.exists(quintiles_csv) && length(done_seeds) > 0

todo <- seeds[!(seeds %in% done_seeds)]
cat(sprintf("[%s] BEGIN method=%s dgp=%s N=%d P=%d ATE=%.2f nburn=%d nsim=%d total=%d todo=%d\n",
            format(Sys.time(), "%Y-%m-%d %H:%M:%S"), method, dgp_name,
            N_OBS, P_DIM, ATE_TARGET, NBURN, NSIM, length(seeds), length(todo)))

for (seed in todo) {
  d <- draw_corrected_dgp(dgp_name, n = N_OBS, p = P_DIM, seed = seed, ate_target = ATE_TARGET)
  sim_idx <- as.integer(seed - 41000L)
  batch_lbl <- if (seed <= 41020L) "batch20" else "batch80"

  set.seed(900000L + as.integer(seed) * 10L + 1L)
  t0 <- proc.time()[3]
  res <- tryCatch(fit_fn(d), error = function(e) list(error = conditionMessage(e)))
  elapsed <- as.numeric(proc.time()[3] - t0)

  base <- data.frame(
    factor_varied = FACTOR_VARIED,
    study = d$study,
    method = method,
    dgp = dgp_name,
    N = N_OBS,
    P = P_DIM,
    ate_target = ATE_TARGET,
    seed = as.integer(seed),
    sim = sim_idx,
    batch = batch_lbl,
    tau_const = d$tau_const,
    true_ate = d$ate,
    pct_zero = d$pct_zero,
    pct_struct_zero = d$pct_struct_zero,
    cate_sd_true = stats::sd(d$cate),
    max_abs_cate = max(abs(d$cate)),
    elapsed_sec = elapsed,
    stringsAsFactors = FALSE
  )

  q_meta <- data.frame(
    factor_varied = FACTOR_VARIED,
    study = d$study, method = method, dgp = dgp_name,
    N = N_OBS, P = P_DIM, ate_target = ATE_TARGET,
    seed = as.integer(seed), sim = sim_idx, batch = batch_lbl,
    stringsAsFactors = FALSE
  )

  if (!is.null(res$error)) {
    mrow <- cbind(base, empty_metrics(), error = res$error, stringsAsFactors = FALSE)
    qdf <- cbind(
      q_meta,
      data.frame(
        truth_quintile = 1:5,
        mean_truth = NA_real_, mean_estimate = NA_real_, bias = NA_real_,
        rmse = NA_real_, coverage = NA_real_, width = NA_real_,
        error = res$error, stringsAsFactors = FALSE
      ),
      stringsAsFactors = FALSE
    )
  } else {
    s <- summarize_fit(res, d)
    mrow <- cbind(base, s$metrics, error = NA_character_, stringsAsFactors = FALSE)
    qdf <- cbind(
      q_meta,
      s$quintiles,
      error = NA_character_,
      stringsAsFactors = FALSE
    )
  }

  utils::write.table(mrow, metrics_csv, sep = ",", row.names = FALSE,
                     col.names = !m_written, append = m_written)
  utils::write.table(qdf, quintiles_csv, sep = ",", row.names = FALSE,
                     col.names = !q_written, append = q_written)
  m_written <- TRUE
  q_written <- TRUE
  gc(FALSE)
}

cat(sprintf("[%s] END method=%s dgp=%s -> %s\n",
            format(Sys.time(), "%Y-%m-%d %H:%M:%S"), method, dgp_name, metrics_csv))
