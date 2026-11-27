#!/usr/bin/env Rscript
#' Independent numerical verification of the corrected synthetic DGPs:
#'   1. Calibration precision (1M-draw tau_const verified against 2M fresh MC draws)
#'   2. Moment / skewness / structural properties on 2M fresh draws
#'   3. Finite-sample N=250 tail & overlap checks across shared seeds 41001..41100
#'   4. Covariate-dimension invariance check (p = 5 vs p = 50, cols 4 & 5 binary)
#'
#' Run from the repository root:
#'   Rscript reproducibility/simulations/scripts/verify_dgps.R

args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
root <- if (length(file_arg) > 0) {
  normalizePath(file.path(dirname(file_arg[1]), ".."))
} else {
  normalizePath(file.path("reproducibility", "simulations"))
}
source(file.path(root, "dgp", "corrected_dgps.R"))

# 1. Calibration + 2M independent MC cross-check
set.seed(881001L)
N_MC <- 2000000L
X_mc <- draw_covariates(N_MC, 5L)

cal_rows <- list()
for (dgp in names(DGP_SPECS)) {
  spec <- DGP_SPECS[[dgp]]
  tc <- calibrate_tau_const(dgp, ate_target = 1.25, n_cal = 1000000L)
  mu_c <- spec$f_mu_count(X_mc)
  het  <- spec$f_tau_het(X_mc)
  if (spec$study == "count") {
    mu0 <- exp(mu_c)
    mu1 <- exp(mu_c + tc + het)
    pz0_mean <- 0
  } else {
    pz0 <- sigmoid(spec$f_mu_zi(X_mc))
    pz1 <- sigmoid(spec$f_mu_zi(X_mc) + spec$f_tau_zi(X_mc))
    mu0 <- (1 - pz0) * exp(mu_c)
    mu1 <- (1 - pz1) * exp(mu_c + tc + het)
    pz0_mean <- mean(pz0)
  }
  cate <- mu1 - mu0
  ate_mc <- mean(cate)
  mc_se  <- stats::sd(cate) / sqrt(N_MC)
  cal_rows[[dgp]] <- data.frame(
    dgp = dgp,
    study = spec$study,
    family = spec$family,
    tau_const = tc,
    cor_mu_tau = stats::cor(mu_c, het),
    E_mu0_mc = mean(mu0),
    E_pz0_mc = pz0_mean,
    E_ate_mc = ate_mc,
    mc_se = mc_se,
    z_diff_from_125 = (ate_mc - 1.25) / mc_se,
    frac_cate_neg = mean(cate < 0),
    q50_cate = stats::median(cate),
    q95_cate = as.numeric(stats::quantile(cate, 0.95)),
    q999_cate = as.numeric(stats::quantile(cate, 0.999)),
    E_cate_sq = mean(cate^2),
    E_cate_4th = mean(cate^4),
    max_abs_2M = max(abs(cate)),
    stringsAsFactors = FALSE
  )
}
cal_df <- do.call(rbind, cal_rows)
write.csv(cal_df, file.path(root, "dgp", "calibration_constants.csv"), row.names = FALSE)

# 2. 800-dataset finite-sample audit across exact cohort 41001..41100
cohort_rows <- list()
for (dgp in names(DGP_SPECS)) {
  for (seed in 41001:41100) {
    d <- draw_corrected_dgp(dgp, n = 250L, p = 5L, seed = seed, ate_target = 1.25)
    cohort_rows[[paste(dgp, seed)]] <- data.frame(
      study = d$study,
      dgp = dgp,
      seed = seed,
      batch = if (seed <= 41020L) "batch20" else "batch80",
      true_ate = d$ate,
      pct_zero = d$pct_zero,
      pct_struct_zero = d$pct_struct_zero,
      frac_treated = mean(d$z == 1L),
      cate_sd = stats::sd(d$cate),
      max_abs_cate = max(abs(d$cate)),
      top1_sig_share = max(d$cate^2) / sum(d$cate^2),
      max_y = max(d$y),
      stringsAsFactors = FALSE
    )
  }
}
cohort_df <- do.call(rbind, cohort_rows)

# 3. Verify p-invariance of signal cols and identical outcomes for p=5 vs p=50
for (dgp in c("linear_nb_cate", "nonlinear_nb_cate", "nonlinear_zinb_cate")) {
  d5  <- draw_corrected_dgp(dgp, n = 250L, p = 5L,  seed = 41001L)
  d50 <- draw_corrected_dgp(dgp, n = 250L, p = 50L, seed = 41001L)
  stopifnot(
    all(d50$x[, 4] %in% c(0, 1)),
    all(d50$x[, 5] %in% c(0, 1)),
    identical(d5$x, d50$x[, 1:5]),
    identical(d5$z, d50$z),
    identical(d5$y, d50$y),
    isTRUE(all.equal(d5$cate, d50$cate, tolerance = 1e-12))
  )
}

cat("=== Corrected DGP 2M-MC Verification ===\n")
print(cal_df[, c("dgp", "tau_const", "cor_mu_tau", "E_ate_mc", "z_diff_from_125",
                 "frac_cate_neg", "E_cate_sq", "E_cate_4th", "max_abs_2M")], digits = 4)
cat("\n=== Cohort 41001..41100 Summary ===\n")
for (dgp in names(DGP_SPECS)) {
  sub <- cohort_df[cohort_df$dgp == dgp, ]
  cat(sprintf("%-24s mean_ate=%.3f med_max=%.1f max_max=%.1f n_gt50=%d n_gt250=%d med_share=%.3f max_y=%d\n",
      dgp, mean(sub$true_ate), stats::median(sub$max_abs_cate), max(sub$max_abs_cate),
      sum(sub$max_abs_cate > 50), sum(sub$max_abs_cate > 250),
      stats::median(sub$top1_sig_share), max(sub$max_y)))
}
cat("p-invariance checks PASS\n")
