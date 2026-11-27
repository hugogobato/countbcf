#!/usr/bin/env Rscript
#' Generate summary and true-CATE quintile diagnostic figures from aggregated tables.
#'
#' Uses only base R graphics (no external package dependencies). Reads
#' summary_all.csv and quintiles_all.csv from --tables-dir (default:
#' reproducibility/simulations/results/tables) and writes PNG + PDF figures
#' to --out-dir (default: reproducibility/simulations/results/figures).
#'
#' Usage (from repository root):
#'   Rscript reproducibility/simulations/scripts/plot_results.R [tables_dir] [out_dir]

args <- commandArgs(trailingOnly = TRUE)
file_arg <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))])
sim_root <- if (length(file_arg) > 0L) {
  normalizePath(file.path(dirname(file_arg[1L]), ".."))
} else {
  normalizePath(file.path("reproducibility", "simulations"))
}

tables_dir <- if (length(args) >= 1L) args[1L] else file.path(sim_root, "results", "tables")
out_dir    <- if (length(args) >= 2L) args[2L] else file.path(sim_root, "results", "figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

summary_df   <- utils::read.csv(file.path(tables_dir, "summary_all.csv"), stringsAsFactors = FALSE)
quintiles_df <- utils::read.csv(file.path(tables_dir, "quintiles_all.csv"), stringsAsFactors = FALSE)

METHOD_COL <- c(
  countbcf      = "#1b5e20",
  bcf_gauss     = "#d95f02",
  glm_poisson   = "#7570b3",
  glm_nb        = "#e7298a",
  glm_zip       = "#7570b3",
  glm_zinb      = "#e7298a",
  causal_forest = "#1f78b4"
)
METHOD_PCH <- c(
  countbcf = 19, bcf_gauss = 15, glm_poisson = 17, glm_nb = 6,
  glm_zip = 17, glm_zinb = 6, causal_forest = 18
)
METHOD_LAB <- c(
  countbcf = "CountBCF", bcf_gauss = "Gaussian BCF",
  glm_poisson = "Poisson GLM", glm_nb = "NB GLM",
  glm_zip = "ZIP GLM", glm_zinb = "ZINB GLM",
  causal_forest = "Causal forest"
)

draw_ref_comparison <- function() {
  ref <- summary_df[summary_df$subset == "all_100" &
                      summary_df$N == 250 & summary_df$P == 5 &
                      abs(summary_df$ate_target - 1.25) < 1e-6 &
                      summary_df$r > 0, , drop = FALSE]
  if (nrow(ref) == 0L) return(invisible(NULL))

  old_par <- par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2.6, 1.0), oma = c(0, 0, 1.5, 0))
  on.exit(par(old_par), add = TRUE)

  studies <- list(
    list(study = "count", title = "Count DGPs",
         dgps = c("linear_poisson_cate", "nonlinear_poisson_cate", "linear_nb_cate", "nonlinear_nb_cate"),
         labs = c("Lin.\nPoisson", "Nonlin.\nPoisson", "Lin.\nNB", "Nonlin.\nNB"),
         methods = c("countbcf", "bcf_gauss", "glm_poisson", "glm_nb", "causal_forest")),
    list(study = "zi", title = "Zero-Inflated DGPs",
         dgps = c("linear_zip_cate", "nonlinear_zip_cate", "linear_zinb_cate", "nonlinear_zinb_cate"),
         labs = c("Lin.\nZIP", "Nonlin.\nZIP", "Lin.\nZINB", "Nonlin.\nZINB"),
         methods = c("countbcf", "bcf_gauss", "glm_zip", "glm_zinb", "causal_forest"))
  )

  for (st in studies) {
    sub_s <- ref[ref$study == st$study, , drop = FALSE]
    xs <- seq_along(st$dgps)

    # Panel 1: Mean PEHE
    yr <- range(sub_s$pehe_mean[is.finite(sub_s$pehe_mean)], na.rm = TRUE)
    plot(NA, xlim = c(0.8, 4.2), ylim = c(0, yr[2] * 1.15), xaxt = "n",
         xlab = "", ylab = "Mean PEHE", main = paste0(st$title, ": CATE Accuracy (PEHE)"),
         bty = "l", las = 1)
    grid(nx = NA, ny = NULL, col = "grey88", lty = 1)
    axis(1, at = xs, labels = st$labs, cex.axis = 0.85, padj = 0.4)
    for (m in st$methods) {
      ys <- vapply(st$dgps, function(d) {
        r <- sub_s[sub_s$dgp == d & sub_s$method == m, ]
        if (nrow(r) == 1L) r$pehe_mean else NA_real_
      }, numeric(1))
      ok <- is.finite(ys)
      if (any(ok)) {
        lines(xs[ok], ys[ok], type = "b", col = METHOD_COL[[m]], pch = METHOD_PCH[[m]], lwd = 2)
      }
    }
    legend("topleft", legend = unname(METHOD_LAB[st$methods]),
           col = unname(METHOD_COL[st$methods]), pch = unname(METHOD_PCH[st$methods]),
           lwd = 2, bty = "n", cex = 0.8, ncol = 2)

    # Panel 2: Empirical 95% CATE coverage
    plot(NA, xlim = c(0.8, 4.2), ylim = c(40, 102), xaxt = "n",
         xlab = "", ylab = "95% CATE Coverage (%)",
         main = paste0(st$title, ": Empirical CATE Coverage"),
         bty = "l", las = 1)
    grid(nx = NA, ny = NULL, col = "grey88", lty = 1)
    abline(h = 95, lty = 2, col = "grey40")
    axis(1, at = xs, labels = st$labs, cex.axis = 0.85, padj = 0.4)
    for (m in st$methods) {
      ys <- vapply(st$dgps, function(d) {
        r <- sub_s[sub_s$dgp == d & sub_s$method == m, ]
        if (nrow(r) == 1L) 100 * r$cate_cov95 else NA_real_
      }, numeric(1))
      ok <- is.finite(ys)
      if (any(ok)) {
        lines(xs[ok], ys[ok], type = "b", col = METHOD_COL[[m]], pch = METHOD_PCH[[m]], lwd = 2)
      }
    }
  }
  mtext("Corrected Synthetic Benchmark (N = 250, P = 5, Target ATE = 1.25, 100 Replicates)",
        outer = TRUE, cex = 1.05, font = 2)
}

draw_quintile_diagnostics <- function() {
  qref <- quintiles_df[quintiles_df$subset == "all_100" &
                         quintiles_df$method == "countbcf" &
                         quintiles_df$N == 250 & quintiles_df$P == 5 &
                         abs(quintiles_df$ate_target - 1.25) < 1e-6, , drop = FALSE]
  if (nrow(qref) == 0L) return(invisible(NULL))

  designs <- c(
    linear_nb_cate      = "Linear NB",
    nonlinear_nb_cate   = "Nonlinear NB",
    linear_zinb_cate    = "Linear ZINB",
    nonlinear_zinb_cate = "Nonlinear ZINB"
  )
  cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a")
  pchs <- c(19, 15, 17, 18)

  old_par <- par(mfrow = c(1, 2), mar = c(4.4, 4.4, 2.5, 1.0), oma = c(0, 0, 1.5, 0))
  on.exit(par(old_par), add = TRUE)

  sub_all <- qref[qref$dgp %in% names(designs), , drop = FALSE]
  yr <- range(sub_all$mean_bias, na.rm = TRUE)
  pad <- max(0.2, 0.12 * diff(yr))

  plot(NA, xlim = c(1, 5), ylim = c(yr[1] - pad, yr[2] + pad), xaxt = "n",
       xlab = "Within-dataset true-CATE quintile", ylab = "Mean CATE bias (count scale)",
       main = "CATE Bias by Truth Quintile", bty = "l", las = 1)
  grid(nx = NA, ny = NULL, col = "grey88", lty = 1)
  abline(h = 0, lty = 2, col = "grey40")
  axis(1, at = 1:5)
  for (i in seq_along(designs)) {
    d <- names(designs)[i]
    rr <- sub_all[sub_all$dgp == d, , drop = FALSE]
    rr <- rr[order(rr$truth_quintile), , drop = FALSE]
    lines(rr$truth_quintile, rr$mean_bias, type = "b", col = cols[i], pch = pchs[i], lwd = 2)
  }
  legend("bottomleft", legend = unname(designs), col = cols, pch = pchs, lwd = 2, bty = "n", cex = 0.85)

  plot(NA, xlim = c(1, 5), ylim = c(85, 101), xaxt = "n",
       xlab = "Within-dataset true-CATE quintile", ylab = "Mean 95% CATE coverage (%)",
       main = "95% CATE Coverage by Truth Quintile", bty = "l", las = 1)
  grid(nx = NA, ny = NULL, col = "grey88", lty = 1)
  abline(h = 95, lty = 2, col = "grey40")
  axis(1, at = 1:5)
  for (i in seq_along(designs)) {
    d <- names(designs)[i]
    rr <- sub_all[sub_all$dgp == d, , drop = FALSE]
    rr <- rr[order(rr$truth_quintile), , drop = FALSE]
    lines(rr$truth_quintile, 100 * rr$mean_cov95, type = "b", col = cols[i], pch = pchs[i], lwd = 2)
  }
  mtext("CountBCF True-CATE Quintile Diagnostics (NB & ZINB, N = 250, P = 5)",
        outer = TRUE, cex = 1.05, font = 2)
}

grDevices::png(file.path(out_dir, "ref_benchmark_comparison.png"), width = 1800, height = 1150, res = 180)
draw_ref_comparison()
grDevices::dev.off()

grDevices::pdf(file.path(out_dir, "ref_benchmark_comparison.pdf"), width = 10.5, height = 6.8)
draw_ref_comparison()
grDevices::dev.off()

grDevices::png(file.path(out_dir, "countbcf_quintile_diagnostics.png"), width = 1750, height = 740, res = 180)
draw_quintile_diagnostics()
grDevices::dev.off()

grDevices::pdf(file.path(out_dir, "countbcf_quintile_diagnostics.pdf"), width = 10.0, height = 4.2)
draw_quintile_diagnostics()
grDevices::dev.off()

cat("Wrote synthetic benchmark figures to", normalizePath(out_dir), "\n")
