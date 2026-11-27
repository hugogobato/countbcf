#!/usr/bin/env Rscript
# =====================================================================
# 02  Main CountBCF fits.
#
#  * 2 endpoints (all solid, stomach) x 3 dose contrasts (low / medium /
#    high vs the 0-<5 mGy in-city reference) x 2 chains.
#  * ATE / ATT on the excess-rate (EAR) and excess-relative-risk (ERR)
#    scales, with MCMC convergence diagnostics.
#  * subgroup CATEs reported WITH the (CATE - ATE) contrast, so a subgroup
#    counts as a finding only if its posterior credibly separates from the
#    global effect.
#  * the all-solid CountBCF ERR surface is put side by side with the refitted
#    Preston (2007) ERR model to isolate what is genuinely new.
# =====================================================================

source(file.path(Sys.getenv("CBCF_ROOT", "."), "Applied_Study/code/common.R"))
suppressMessages(library(countbcf))
stopifnot(requireNamespace("posterior", quietly = TRUE))

d <- read_lss()

SPECS <- tribble(
  ~endpoint, ~outcome,  ~dose_var,    ~nice,
  "solid",   "solid",   "cola02w10",  "All solid cancers (colon dose)",
  "stomach", "stomach", "stoa02w10",  "Stomach cancer (stomach dose)")
CONTRASTS <- c("low", "medium", "high")
CHAINS    <- seq_len(as.integer(Sys.getenv("CBCF_MAIN_NCHAINS", "4")))

jobs <- expand_grid(i = seq_len(nrow(SPECS)), treated = CONTRASTS, chain = CHAINS) %>%
  mutate(endpoint = SPECS$endpoint[i], outcome = SPECS$outcome[i],
         dose_var = SPECS$dose_var[i],
         nburn = ifelse(treated == "low", NBURN_LOW, NBURN_MAIN),
         nsim  = ifelse(treated == "low", NSIM_LOW,  NSIM_MAIN),
         nthin = ifelse(treated == "low", NTHIN_LOW, NTHIN_MAIN),
         update_interval = ifelse(treated == "low", 2000L, 1000L),
         label = paste(endpoint, treated, sep = ":"),
         job = paste(label, chain, sep = "/"))
selected_label <- Sys.getenv("CBCF_MAIN_LABEL")
if (nzchar(selected_label)) jobs <- jobs %>% filter(label == selected_label)
stopifnot(nrow(jobs) >= 2L)

n_w <- n_workers(nrow(jobs))
stamp("main fits: ", nrow(jobs), " chains on ", n_w, " workers",
      " (low: ", NBURN_LOW, "+", NSIM_LOW, "x", NTHIN_LOW,
      "; med/high: ", NBURN_MAIN, "+", NSIM_MAIN, "x", NTHIN_MAIN, ")")

run_job <- function(k) {
  j <- jobs[k, ]
  ds  <- build_ds(d, j$outcome, j$dose_var, band_var = "colon", include_nic = FALSE)
  sub <- contrast_ds(ds, j$treated)
  r <- fit_cbcf(sub, label = j$label, ps_spec = "main",
                nburn = j$nburn, nsim = j$nsim, nthin = j$nthin,
                update_interval = j$update_interval,
                seed = SEED + 1000L * j$chain, keep_draws = TRUE)
  r$chain <- j$chain; r$endpoint <- j$endpoint; r$treated <- j$treated
  r$nburn <- j$nburn; r$nsim <- j$nsim; r$nthin <- j$nthin
  r
}

t0 <- Sys.time()
# Schedule the longer low-dose chains first so workers finish evenly, then
# restore canonical job order for all downstream tables.
run_order <- order(jobs$treated != "low", seq_len(nrow(jobs)))
fits_ord <- mclapply(run_order, run_job,
                     mc.cores = n_w, mc.preschedule = FALSE)
fits <- vector("list", nrow(jobs))
fits[run_order] <- fits_ord
rm(fits_ord)
stamp("fits done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
bad <- vapply(fits, function(f) inherits(f, "try-error") || is.null(f$cells), logical(1))
if (any(bad)) { print(fits[bad]); stop("some chains failed") }
names(fits) <- jobs$job

# =====================================================================
# 1. Convergence diagnostics, then pool chains
# =====================================================================
statistic_draws <- list()
conv <- bind_rows(lapply(unique(jobs$label), function(lab) {
  ff <- fits[jobs$job[jobs$label == lab]]
  ch <- lapply(ff, function(f) draw_wmean(ear_mat(f$logmu, f$logrr), f$cells$pyr,
                                          which(f$cells$z == 1)))
  ch_err <- lapply(ff, function(f) draw_wmean(exp(f$logrr) - 1, f$cells$pyr,
                                              which(f$cells$z == 1)))
  # the standardised ERR is the footing the manuscript quotes, so it needs its
  # own R-hat / ESS rather than inheriting the per-cell channel's
  ch_serr <- lapply(ff, function(f) draw_serr(f$logmu, f$logrr, f$cells$pyr,
                                              which(f$cells$z == 1)))
  # ... and so does the city statistic, the one genuinely new modifier
  ch_city <- lapply(ff, function(f) {
    w <- f$cells$pyr; tr <- which(f$cells$z == 1)
    gi <- function(k) intersect(which(k), tr)
    draw_serr(f$logmu, f$logrr, w, gi(f$cells$city_f == "Nagasaki")) -
      draw_serr(f$logmu, f$logrr, w, gi(f$cells$city_f == "Hiroshima"))
  })
  ka <- lapply(ff, function(f) f$kappa)
  statistic_draws[[lab]] <<- list(att_ear = ch, att_cell_err = ch_err,
    att_band_err = ch_serr, city_band_err_difference = ch_city, kappa = ka)
  re_ear <- rhat_ess(ch); re_err <- rhat_ess(ch_err)
  re_ser <- rhat_ess(ch_serr); re_cty <- rhat_ess(ch_city)
  tibble(label = lab,
         rhat_att_ear = re_ear[["rhat"]],   ess_att_ear = re_ear[["ess"]],
         rhat_att_err = re_err[["rhat"]],   ess_att_err = re_err[["ess"]],
         rhat_att_serr = re_ser[["rhat"]],  ess_att_serr = re_ser[["ess"]],
         ess_tail_att_serr = re_ser[["ess_tail"]],
         mcse_att_serr = re_ser[["mcse"]],
         rhat_city_serr = re_cty[["rhat"]], ess_city_serr = re_cty[["ess"]],
         ess_tail_city_serr = re_cty[["ess_tail"]],
         mcse_city_serr = re_cty[["mcse"]],
         rhat_kappa = rhat_ess(ka)["rhat"],
         ess_kappa = rhat_ess(ka)["ess"],
         ess_tail_kappa = rhat_ess(ka)["ess_tail"],
         kappa_mean = mean(unlist(ka)),
         kappa_lo = quantile(unlist(ka), .025), kappa_hi = quantile(unlist(ka), .975))
}))
write_csv(conv, file.path(TAB, "T11_mcmc_convergence.csv"))
saveRDS(list(draws = statistic_draws,
  settings = list(nburn = NBURN_MAIN, nsim = NSIM_MAIN, nthin = NTHIN_MAIN,
    seeds = SEED + 1000L * CHAINS)), file.path(OUTDIR, "main_statistic_draws.rds"))
print(as.data.frame(conv), digits = 4)

# Rank-based diagnostics, endpoint MCSE screens, canonical-departure precision,
# and compact city-statistic draws for the extended low-dose chains.
low_quantities <- function(r) {
  cl <- add_bands(r$cells); tr <- which(cl$z == 1); w <- cl$pyr
  out <- list(
    ate_serr = draw_serr(r$logmu, r$logrr, w),
    att_serr = draw_serr(r$logmu, r$logrr, w, tr),
    att_ear  = draw_wmean(ear_mat(r$logmu, r$logrr), w, tr),
    kappa    = r$kappa)
  err <- exp(r$logrr) - 1
  out$att_err <- draw_wmean(err, w, tr)
  for (v in c("sex_f", "agex_b", "age_b", "city_f")) {
    for (lv in levels(cl[[v]])) {
      idx <- which(cl[[v]] == lv)
      out[[paste("subgroup_minus_cohort", v, lv, sep = ":")]] <-
        draw_serr(r$logmu, r$logrr, w, idx) - out$ate_serr
    }
  }
  hi <- intersect(tr, which(cl$city_f == "Hiroshima"))
  na <- intersect(tr, which(cl$city_f == "Nagasaki"))
  out$serr_hi <- draw_serr(r$logmu, r$logrr, w, hi)
  out$serr_na <- draw_serr(r$logmu, r$logrr, w, na)
  out$d_naga_hiro_serr <- out$serr_na - out$serr_hi
  idx <- unique(round(seq(1, nrow(cl), length.out = 7)))
  for (i in idx) {
    out[[paste0("unit_err:", i)]]   <- err[, i]
    out[[paste0("unit_logmu:", i)]] <- r$logmu[, i]
    out[[paste0("unit_logrr:", i)]] <- r$logrr[, i]
  }
  out
}

low_labels <- c("solid:low", "stomach:low")
low_qoi <- lapply(fits[jobs$job[jobs$label %in% low_labels]], low_quantities)
low_diag <- bind_rows(lapply(low_labels, function(lab) {
  jj <- jobs$job[jobs$label == lab]
  bind_rows(lapply(names(low_qoi[[jj[1]]]), function(nm) {
    X <- do.call(cbind, lapply(low_qoi[jj], `[[`, nm)); x <- as.numeric(X)
    qs <- quantile(x, c(.025, .975))
    mc <- posterior::mcse_quantile(X, probs = c(.025, .975))
    tibble(label = lab, quantity = nm, mean = mean(x),
           lo = unname(qs[1]), hi = unname(qs[2]),
           rhat = posterior::rhat(X),
           ess_bulk = posterior::ess_bulk(X), ess_tail = posterior::ess_tail(X),
           mcse_mean = posterior::mcse_mean(X),
           mcse_q025 = unname(mc[1]), mcse_q975 = unname(mc[2]),
           endpoint_mcse_fraction = max(mc) / diff(qs))
  }))
}))
write_csv(low_diag, file.path(TAB, "T11b_lowdose_rank_diagnostics.csv"))
low_gates <- low_diag %>% group_by(label) %>%
  summarise(max_rhat = max(rhat), min_bulk = min(ess_bulk),
            min_tail = min(ess_tail),
            max_endpoint_fraction = max(endpoint_mcse_fraction), .groups = "drop")
write_csv(low_gates, file.path(TAB, "T11c_lowdose_gate_summary.csv"))
print(as.data.frame(low_gates), digits = 4)
low_exceptions <- low_diag %>% filter(endpoint_mcse_fraction > 0.05)
write_csv(low_exceptions, file.path(TAB, "T11d_lowdose_precision_exceptions.csv"))
rm(low_qoi)

# Save compact city-statistic draws from solid:low so 08_city_footing.R reuses
# the exact same extended chains without refitting them.
extract_city_stats <- function(r) {
  cl <- r$cells; w <- cl$pyr; tr <- which(cl$z == 1); err <- exp(r$logrr) - 1
  gi <- function(f) intersect(which(f), tr)
  hiT <- gi(cl$city_f == "Hiroshima"); naT <- gi(cl$city_f == "Nagasaki")
  hiA <- which(cl$city_f == "Hiroshima"); naA <- which(cl$city_f == "Nagasaki")
  x <- list(
    err_hi = draw_wmean(err, w, hiT), err_na = draw_wmean(err, w, naT),
    serr_hi = draw_serr(r$logmu, r$logrr, w, hiT),
    serr_na = draw_serr(r$logmu, r$logrr, w, naT),
    att_err = draw_wmean(err, w, tr),
    att_serr = draw_serr(r$logmu, r$logrr, w, tr),
    ate_err = draw_wmean(err, w),
    ate_serr = draw_serr(r$logmu, r$logrr, w),
    cate_err_hi = draw_wmean(err, w, hiA), cate_err_na = draw_wmean(err, w, naA),
    cate_serr_hi = draw_serr(r$logmu, r$logrr, w, hiA),
    cate_serr_na = draw_serr(r$logmu, r$logrr, w, naA),
    base_hi = draw_wmean(exp(r$logmu) * 1e4, w, which(cl$city_f == "Hiroshima" & cl$z == 0)),
    base_na = draw_wmean(exp(r$logmu) * 1e4, w, which(cl$city_f == "Nagasaki" & cl$z == 0)))
  c(x, list(
    d_naga_hiro_err = x$err_na - x$err_hi,
    d_naga_hiro_serr = x$serr_na - x$serr_hi,
    sep_hi_err = x$cate_err_hi - x$ate_err,
    sep_na_err = x$cate_err_na - x$ate_err,
    sep_hi_serr = x$cate_serr_hi - x$ate_serr,
    sep_na_serr = x$cate_serr_na - x$ate_serr))
}
city_chains <- lapply(fits[jobs$job[jobs$label == "solid:low"]], extract_city_stats)
saveRDS(list(chains = city_chains, nburn = NBURN_LOW, nsim = NSIM_LOW,
             nthin = NTHIN_LOW, seeds = SEED + 1000L * CHAINS,
             estimand = "ratio of person-year-weighted counterfactual rates minus one"),
        file.path(OUTDIR, "city_statistic_draws.rds"))

# Canonical-comparator precision audit on the extended solid:low chains.
pf_audit <- readRDS(file.path(OUTDIR, "preston_fit.rds"))$preston_par
canon_chains <- lapply(fits[jobs$job[jobs$label == "solid:low"]], function(r) {
  cl <- add_bands(r$cells); p <- pf_audit$ERR; k <- pf_audit$p0
  pk <- ifelse(cl$sex == 2, p[k + 2], p[k + 1]) * cl$dose *
    exp(p[k + 3] * (cl$agex - 30) + p[k + 4] * log(cl$age / 70))
  q <- list()
  for (v in c("city_f", "tsx_b")) {
    for (lv in levels(cl[[v]])) {
      idx <- which(cl$z == 1 & cl[[v]] == lv)
      wr <- sweep(exp(r$logmu[, idx, drop = FALSE]), 2, cl$pyr[idx], "*")
      den <- rowSums(wr)
      cb <- rowSums(wr * (exp(r$logrr[, idx, drop = FALSE]) - 1)) / den
      ref <- as.numeric(wr %*% pk[idx]) / den
      q[[paste(v, lv, "minus_canonical", sep = ":")]] <- cb - ref
    }
  }
  q
})
canon_prec <- bind_rows(lapply(names(canon_chains[[1]]), function(nm) {
  X <- do.call(cbind, lapply(canon_chains, `[[`, nm)); x <- as.numeric(X)
  qs <- quantile(x, c(.025, .975))
  mc <- posterior::mcse_quantile(X, probs = c(.025, .975))
  tibble(quantity = nm, mean = mean(x), lo = unname(qs[1]), hi = unname(qs[2]),
         rhat = posterior::rhat(X), ess_bulk = posterior::ess_bulk(X),
         ess_tail = posterior::ess_tail(X), mcse_mean = posterior::mcse_mean(X),
         mcse_q025 = unname(mc[1]), mcse_q975 = unname(mc[2]),
         lo_over_mcse = unname(qs[1] / mc[1]),
         hi_over_mcse = unname(qs[2] / mc[2]),
         endpoint_mcse_fraction = max(mc) / diff(qs))
}))
write_csv(canon_prec, file.path(TAB, "T17c_lowdose_canonical_precision.csv"))
rm(city_chains, canon_chains, pf_audit)

# Pool the two chains for every label, freeing fits incrementally to cap RAM.
ord_labels <- unique(jobs$label)
pool <- vector("list", length(ord_labels))
names(pool) <- ord_labels
for (lab in ord_labels) {
  jj <- jobs$job[jobs$label == lab]
  ff <- fits[jj]
  pool[[lab]] <- list(
    label = lab, endpoint = ff[[1]]$endpoint, treated = ff[[1]]$treated,
    cells = ff[[1]]$cells,
    logmu = do.call(rbind, lapply(ff, `[[`, "logmu")),
    logrr = do.call(rbind, lapply(ff, `[[`, "logrr")),
    kappa = unlist(lapply(ff, `[[`, "kappa")))
  fits[jj] <- list(NULL)
  rm(ff)
}
rm(fits); gc(verbose = FALSE)

# =====================================================================
# 2. ATE / ATT table + convergence to the parametric yardstick
# =====================================================================
ate_tab <- bind_rows(lapply(pool, function(p)
  summarise_fit(p$cells, p$logmu, p$logrr, p$label) %>%
    mutate(endpoint = p$endpoint, treated = p$treated,
           kappa = mean(p$kappa), .before = 1)))
write_csv(ate_tab, file.path(TAB, "T12_countbcf_ate.csv"))
print(as.data.frame(ate_tab %>% dplyr::select(label, n_cells, cases, dose_contrast_Gy,
  base_rate, att_ear, att_ear_lo, att_ear_hi, att_serr, att_serr_lo, att_serr_hi,
  att_err, att_err_lo, att_err_hi, err_per_Gy, err_per_Gy_lo, err_per_Gy_hi,
  kappa)), digits = 4)

param <- read_csv(file.path(TAB, "T07_parametric_ate.csv"), show_col_types = FALSE)
converge <- bind_rows(
  param %>% filter(model %in% c("NB (adjusted)", "Poisson (adjusted)")) %>%
    transmute(endpoint, treated, method = model, ear, ear_lo, ear_hi, rr, rr_lo, rr_hi),
  ate_tab %>% transmute(endpoint, treated, method = "CountBCF (NB)",
                        ear = ate_ear, ear_lo = ate_ear_lo, ear_hi = ate_ear_hi,
                        rr = 1 + ate_serr, rr_lo = 1 + ate_serr_lo,
                        rr_hi = 1 + ate_serr_hi)) %>%
  arrange(endpoint, treated, method)
write_csv(converge, file.path(TAB, "T13_ate_convergence.csv"))
print(as.data.frame(converge), digits = 4)

# E-values for the CountBCF rate ratios
ev <- ate_tab %>%
  transmute(label, endpoint, treated, rr = 1 + att_serr,
            rr_lo = 1 + att_serr_lo, rr_hi = 1 + att_serr_hi,
            evalue_point = vapply(rr, evalue_pt, numeric(1)),
            evalue_ci = mapply(evalue_ci, rr_lo, rr_hi))
write_csv(ev, file.path(TAB, "T14_evalues.csv"))

# =====================================================================
# 3. Subgroup CATEs and the (CATE - ATE) separation test
# =====================================================================
stamp("subgroup tables")
BY <- list(c("sex_f"), c("agex_b"), c("age_b"), c("city_f"), c("tsx_b"),
           c("sex_f", "agex_b"), c("sex_f", "age_b"), c("city_f", "sex_f"),
           c("city_f", "agex_b"))

sg <- bind_rows(lapply(pool, function(p) {
  cl <- add_bands(p$cells)
  bind_rows(lapply(BY, function(b)
    subgroup_table(cl, p$logmu, p$logrr, b, label = p$label, treated_only = FALSE)))
}))
write_csv(sg, file.path(TAB, "T15_subgroup_cate.csv"))

stamp("subgroups separating from the ATE (95% CrI on CATE - ATE excludes 0):")
print(as.data.frame(sg %>% filter(enough, separates_err | separates_ear | separates_serr) %>%
  dplyr::select(label, by, subgroup, cases, serr, serr_lo, serr_hi,
                d_serr, d_serr_lo, d_serr_hi, separates_serr,
                err, d_err, d_err_lo, d_err_hi, separates_err,
                ear, d_ear, d_ear_lo, d_ear_hi, separates_ear)), digits = 3)

# Multiplicity accounting.  Every separation test run anywhere in the study is
# counted here, so the manuscript can quote the denominator rather than only
# the flags it chooses to tabulate.
mult <- sg %>% group_by(label) %>%
  summarise(n_tests = n(), n_with_enough_cases = sum(enough),
            n_sep_standardised = sum(enough & separates_serr),
            n_sep_percell = sum(enough & separates_err),
            n_sep_ear = sum(enough & separates_ear), .groups = "drop") %>%
  bind_rows(summarise(., label = "TOTAL", across(where(is.numeric), sum)))
write_csv(mult, file.path(TAB, "T15b_multiplicity_accounting.csv"))
print(as.data.frame(mult))

# per-cell CATE dump (compressed)
cells_out <- bind_rows(lapply(pool, function(p) {
  cl <- add_bands(p$cells)
  cl$err      <- colMeans(exp(p$logrr) - 1)
  cl$err_lo   <- apply(exp(p$logrr) - 1, 2, quantile, .025)
  cl$err_hi   <- apply(exp(p$logrr) - 1, 2, quantile, .975)
  em          <- ear_mat(p$logmu, p$logrr)
  cl$ear      <- colMeans(em)
  cl$ear_lo   <- apply(em, 2, quantile, .025)
  cl$ear_hi   <- apply(em, 2, quantile, .975)
  cl$base_rate <- colMeans(exp(p$logmu)) * 1e4
  cl$label    <- p$label
  cl
}))
write_csv(cells_out, file.path(TAB, "T16_countbcf_cate_cells.csv.gz"))

# how much of the per-cell heterogeneity is resolved by the posterior?
cell_res <- cells_out %>% filter(z == 1) %>% group_by(label) %>%
  summarise(n_treated_cells = n(),
            pct_err_gt0 = mean(err > 0), pct_err_CrI_excl0 = mean(err_lo > 0),
            pct_ear_CrI_excl0 = mean(ear_lo > 0),
            err_med = median(err), err_q10 = quantile(err, .10),
            err_q90 = quantile(err, .90),
            ear_med = median(ear), ear_q10 = quantile(ear, .10),
            ear_q90 = quantile(ear, .90), .groups = "drop")
write_csv(cell_res, file.path(TAB, "T16b_cell_level_heterogeneity.csv"))
print(as.data.frame(cell_res), digits = 3)

# =====================================================================
# 4. What is genuinely new relative to Preston's parametric ERR model?
# =====================================================================
stamp("CountBCF vs the refitted Preston ERR model")
# The Preston ERR surface is evaluated from the fitted parameters directly
# (beta_s * d * exp(alpha_e (e - 30) + alpha_a log(a/70))), so that every
# person-year cell gets the value implied by ITS own dose, sex, age at
# exposure and attained age -- no key matching, no within-band collapsing.
pf <- readRDS(file.path(OUTDIR, "preston_fit.rds"))$preston_par
preston_surface <- function(cl, kind = "ERR") {
  stopifnot(all(startsWith(cl$label, "solid:")))
  par <- pf[[kind]]; k <- pf$p0
  bs <- ifelse(cl$sex == 2, par[k + 2], par[k + 1])
  bs * cl$dose * exp(par[k + 3] * (cl$agex - 30) + par[k + 4] * log(cl$age / 70))
}

compare_preston <- function(p, by) {
  cl <- add_bands(p$cells)
  cl$preston_err <- preston_surface(cl, "ERR")
  cl$preston_ear <- preston_surface(cl, "EAR")
  tr <- which(cl$z == 1 & is.finite(cl$preston_err))
  if (!length(tr)) return(NULL)
  w <- cl$pyr
  err_draws <- exp(p$logrr) - 1
  ear_draws <- ear_mat(p$logmu, p$logrr)
  r0        <- exp(p$logmu)
  g <- do.call(interaction, c(as.list(cl[, by, drop = FALSE]),
                              list(drop = TRUE, sep = " | ")))
  bind_rows(lapply(levels(g), function(lv) {
    idx <- intersect(which(g == lv), tr)
    if (length(idx) < 2) return(NULL)
    cb  <- draw_wmean(err_draws, w, idx)
    cbe <- draw_wmean(ear_draws, w, idx)
    pk  <- weighted.mean(cl$preston_err[idx], w[idx])
    pke <- weighted.mean(cl$preston_ear[idx], w[idx])
    # baseline-rate standardised versions: both surfaces weighted by the same
    # CountBCF control-arm rate, so they are directly comparable to a GLM
    # rate ratio (and to Preston's own case-weighted summaries).
    wr  <- sweep(r0[, idx, drop = FALSE], 2, w[idx], "*")
    den <- rowSums(wr)
    cb_s <- rowSums(wr * err_draws[, idx, drop = FALSE]) / den
    pk_s <- as.numeric(wr %*% cl$preston_err[idx]) / den
    as_tibble(c(list(label = p$label, by = paste(by, collapse = " x "), subgroup = lv,
                     n_cells = length(idx), cases = sum(cl$outcome[idx]),
                     preston_err = pk, preston_ear = pke),
                qsum(cb, "cbcf_err"), qsum(cb - pk, "diff"),
                qsum(cbe, "cbcf_ear"), qsum(cbe - pke, "diff_ear"),
                qsum(cb_s, "cbcf_serr"), qsum(pk_s, "preston_serr"),
                qsum(cb_s - pk_s, "diff_serr")))
  }))
}

newness <- bind_rows(lapply(Filter(function(p) identical(p$endpoint, "solid"), pool), function(p)
  bind_rows(lapply(list("all", c("sex_f"), c("agex_b"), c("age_b"), c("city_f"),
                        c("tsx_b"), c("sex_f", "agex_b")), function(b) {
    if (identical(b, "all")) {
      p2 <- p; p2$cells$.all <- factor("overall")
      compare_preston(p2, ".all")
    } else compare_preston(p, b)
  })))) %>%
  mutate(departs = (diff_lo > 0) | (diff_hi < 0),
         departs_serr = (diff_serr_lo > 0) | (diff_serr_hi < 0),
         departs_ear  = (diff_ear_lo > 0) | (diff_ear_hi < 0))
write_csv(newness, file.path(TAB, "T17_vs_preston_model.csv"))
# The manuscript quotes departures on the STANDARDISED scale, so the print
# filter must select on departs_serr, not on the per-cell flag.  Both flags
# are shown so the two footings can never be conflated again.
stamp("subgroups whose CountBCF ERR departs from the Preston-model ERR:")
print(as.data.frame(newness %>% filter(departs_serr, cases >= 20) %>%
  dplyr::select(label, by, subgroup, cases,
                preston_serr, cbcf_serr, diff_serr, diff_serr_lo, diff_serr_hi,
                departs_serr,
                preston_err, cbcf_err, diff, diff_lo, diff_hi, departs)), digits = 3)
dep_count <- newness %>% group_by(label) %>%
  summarise(n_subgroups = n(), departs_standardised = sum(departs_serr),
            departs_percell = sum(departs), .groups = "drop")
write_csv(dep_count, file.path(TAB, "T17b_departure_counts.csv"))
print(as.data.frame(dep_count))

# cell-level agreement between the two surfaces (treated cells)
agree <- bind_rows(lapply(Filter(function(p) identical(p$endpoint, "solid"), pool), function(p) {
  cl <- p$cells
  pk <- preston_surface(cl, "ERR")
  tr <- which(cl$z == 1 & is.finite(pk))
  pke <- preston_surface(cl, "EAR")
  cb <- colMeans(exp(p$logrr) - 1)[tr]
  cbe <- colMeans(ear_mat(p$logmu, p$logrr))[tr]
  w  <- cl$pyr[tr]; pk <- pk[tr]; pke <- pke[tr]
  tibble(label = p$label, n = length(tr),
         cor_err_pearson = cor(cb, pk), cor_err_spearman = cor(cb, pk, method = "spearman"),
         wmean_err_cbcf = weighted.mean(cb, w), wmean_err_preston = weighted.mean(pk, w),
         wrmse_err = sqrt(weighted.mean((cb - pk)^2, w)),
         cor_ear_pearson = cor(cbe, pke), cor_ear_spearman = cor(cbe, pke, method = "spearman"),
         wmean_ear_cbcf = weighted.mean(cbe, w), wmean_ear_preston = weighted.mean(pke, w),
         wrmse_ear = sqrt(weighted.mean((cbe - pke)^2, w)))
}))
write_csv(agree, file.path(TAB, "T18_surface_agreement.csv"))
print(as.data.frame(agree), digits = 4)

# =====================================================================
# 5. Dose-response shape implied by the three band contrasts
# =====================================================================
shape <- ate_tab %>%
  transmute(endpoint, treated, dose_contrast_Gy,
            err = att_err, err_lo = att_err_lo, err_hi = att_err_hi,
            err_per_Gy, err_per_Gy_lo, err_per_Gy_hi,
            serr = att_serr, serr_lo = att_serr_lo, serr_hi = att_serr_hi,
            ear = att_ear, ear_lo = att_ear_lo, ear_hi = att_ear_hi)
write_csv(shape, file.path(TAB, "T19_dose_response_shape.csv"))
print(as.data.frame(shape), digits = 4)

saveRDS(lapply(pool, function(p) list(label = p$label, endpoint = p$endpoint,
                                      treated = p$treated, cells = p$cells,
                                      err_mean = colMeans(exp(p$logrr) - 1),
                                      ear_mean = colMeans(ear_mat(p$logmu, p$logrr)))),
        file.path(OUTDIR, "main_cells.rds"))
stamp("02 done -> ", TAB)
