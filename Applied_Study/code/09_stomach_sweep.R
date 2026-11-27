#!/usr/bin/env Rscript
# Stomach high-dose prior sensitivity using the same eleven unique settings
# as the all-solid sweep. Summaries include exposed-group standardized ERR,
# weighted cell-ERR variation and subgroup-minus-cohort interval counts.
# The count forests retain separate own-tree leaf calibration; joint scale
# multipliers change both a0 and a0_moderate. This is a sensitivity analysis
# of the specified model, not a search over models or a flatness guarantee.

source(file.path(Sys.getenv("CBCF_ROOT", "."), "Applied_Study/code/common.R"))
suppressMessages(library(countbcf))

d <- read_lss()

# The 49 separation tests per fit are the same nine groupings used in
# 02_countbcf_main.R, so the counts below sit on the same denominator as
# T15b_multiplicity_accounting.csv.
BY <- list(c("sex_f"), c("agex_b"), c("age_b"), c("city_f"), c("tsx_b"),
           c("sex_f", "agex_b"), c("sex_f", "age_b"), c("city_f", "sex_f"),
           c("city_f", "agex_b"))

score_fit <- function(r, spec) {
  cl <- add_bands(r$cells); w <- cl$pyr; tr <- which(cl$z == 1)
  err <- exp(r$logrr) - 1
  gi <- function(f) intersect(which(f), tr)
  sg <- function(k) draw_serr(r$logmu, r$logrr, w, gi(k))
  sm  <- sg(cl$sex_f == "Male");       sf  <- sg(cl$sex_f == "Female")
  sy  <- sg(cl$agex < 20);             so  <- sg(cl$agex >= 40)
  shi <- sg(cl$city_f == "Hiroshima"); sna <- sg(cl$city_f == "Nagasaki")

  # the separation tests, on the same footing and with the same 10-case
  # minimum as the main analysis
  st <- bind_rows(lapply(BY, function(b)
    subgroup_table(cl, r$logmu, r$logrr, b, label = spec, treated_only = FALSE)))
  st_ok <- st %>% filter(enough)

  as_tibble(c(list(spec = spec, n_cells = nrow(cl), cases = sum(cl$outcome),
                   treated_cases = sum(cl$outcome[tr]),
                   kappa = mean(r$kappa),
                   n_tests = nrow(st_ok),
                   n_sep_serr = sum(st_ok$separates_serr),
                   n_sep_percell = sum(st_ok$separates_err),
                   n_sep_ear = sum(st_ok$separates_ear),
                   max_abs_d_serr = max(abs(st_ok$d_serr)),
                   widest_d_serr_ci = max(st_ok$d_serr_hi - st_ok$d_serr_lo)),
              qsum(draw_serr(r$logmu, r$logrr, w, tr), "att_serr"),
              qsum(draw_wmean(err, w, tr), "att_err"),
              qsum(draw_wsd(err, w, tr), "het_sd_err"),
              qsum(sf - sm,  "d_serr_female_male"),
              qsum(sy - so,  "d_serr_young_old"),
              qsum(sna - shi, "d_serr_naga_hiro")))
}

run_spec <- function(sub, spec, ...) {
  r <- tryCatch(fit_cbcf(sub, label = spec, nburn = NBURN_SENS, nsim = NSIM_SENS, ...),
                error = function(e) { stamp("FAILED ", spec, ": ", conditionMessage(e)); NULL })
  if (is.null(r)) return(NULL)
  out <- score_fit(r, spec)
  rm(r); gc(verbose = FALSE)
  out
}

# The featured stomach contrast, identical to the main fit in 02: stomach
# cases, stomach dose for the per-Gy conversion, colon-dose banding.
ds_stom  <- build_ds(d, "stomach", "stoa02w10", band_var = "colon", include_nic = FALSE)
sub_stom <- contrast_ds(ds_stom, "high")
stamp("stomach high-dose contrast: ", nrow(sub_stom), " cells, ",
      sum(sub_stom$outcome), " cases, ",
      sum(sub_stom$outcome[sub_stom$z == 1]), " exposed cases")

grid <- bind_rows(
  tibble(spec = c("ntree_moderate=10", "ntree_moderate=25",
                  "final reference (ntree_moderate=50)",
                  "ntree_moderate=100", "ntree_moderate=200"),
         ntree_moderate = c(10, 25, 50, 100, 200),
         base_moderate = 0.95, power_moderate = 3,
         a0mult = 1, a0_moderate_mult = 1),
  tibble(spec = c("tau tree prior (0.05,4) tight", "historical tau tree prior (0.25,3)",
                  "tau tree prior (0.5,2) loose", "tau tree prior (0.95,2) mu-like"),
         ntree_moderate = 50,
         base_moderate = c(0.05, 0.25, 0.5, 0.95),
         power_moderate = c(4, 3, 2, 2),
         a0mult = 1, a0_moderate_mult = 1),
  tibble(spec = paste0("count scales x ", c(0.5, 2), " (mu and tau)"),
         ntree_moderate = 50,
         base_moderate = 0.95, power_moderate = 3,
         a0mult = c(0.5, 2), a0_moderate_mult = c(0.5, 2)))

# default a0 computed on this contrast's own outcome, exactly as in 03
a0_default <- 0.5 * (log(max(quantile(sub_stom$outcome, 0.95), 1)) -
                     mean(log(sub_stom$pyr)))
a0_default <- if (!is.finite(a0_default) || a0_default <= 0) 1 else a0_default
stamp("default a0 for the stomach contrast = ", signif(a0_default, 4))

stamp("stomach regularisation sweep: ", nrow(grid), " fits on ", n_workers(nrow(grid)), " workers")
res <- mclapply(seq_len(nrow(grid)), function(k) {
  g <- grid[k, ]
  run_spec(sub_stom, g$spec, ntree_moderate = g$ntree_moderate,
           base_moderate = g$base_moderate, power_moderate = g$power_moderate,
           a0 = a0_default * g$a0mult,
           a0_moderate = a0_default * g$a0_moderate_mult)
}, mc.cores = n_workers(nrow(grid)), mc.preschedule = FALSE)

S <- bind_rows(res) %>% left_join(grid, by = "spec") %>%
  mutate(family = "stomach tau regularisation", .before = 1)
stopifnot(!any(duplicated(grid %>% dplyr::select(ntree_moderate, base_moderate,
                                           power_moderate, a0mult,
                                           a0_moderate_mult))))
S$is_default_repeat <- FALSE
write_csv(S, file.path(TAB, "T41_stomach_regularisation.csv"))

print(as.data.frame(S %>% dplyr::select(spec, ntree_moderate, base_moderate,
  power_moderate, a0mult, a0_moderate_mult,
  att_serr, att_serr_lo, att_serr_hi,
  het_sd_err, het_sd_err_lo, het_sd_err_hi, n_sep_serr, n_sep_percell,
  max_abs_d_serr, widest_d_serr_ci)), digits = 3)
cat("\n-- subgroup contrasts on the standardised footing --\n")
print(as.data.frame(S %>% dplyr::select(spec, d_serr_female_male,
  d_serr_female_male_lo, d_serr_female_male_hi, d_serr_young_old,
  d_serr_young_old_lo, d_serr_young_old_hi, d_serr_naga_hiro,
  d_serr_naga_hiro_lo, d_serr_naga_hiro_hi)), digits = 3)
cat("\nrows that repeat the default specification: ", sum(S$is_default_repeat), "\n")
cat("specifications in which ANY subgroup separates on the standardised scale: ",
    sum(S$n_sep_serr > 0), " of ", nrow(S), "\n")
cat("range of het_sd_err across the sweep: ",
    signif(min(S$het_sd_err), 3), " to ", signif(max(S$het_sd_err), 3), "\n")
cat("range of att_serr across the sweep:   ",
    signif(min(S$att_serr), 3), " to ", signif(max(S$att_serr), 3), "\n")

stamp("09 done -> ", TAB)
