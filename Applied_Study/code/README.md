# CountBCF applied-study analysis

The analysis uses the public RERF Life Span Study incidence table
(`Applied_Study/lssinc07.csv`, 26,806 cells, 1958–1998). Run commands from the
repository root. Required R packages include the dependencies in `DESCRIPTION`
and dplyr, readr, tibble, tidyr, splines, MASS, ggplot2, posterior, ranger, pROC,
sandwich, lmtest, scales, coda, and boot. The scripts report missing optional dependencies.

## Running within the memory budget

Run the unified single-pass pipeline from the repository root. It installs the
captured local package source in an isolated temporary library before analysis
and reproduces all tables (`T01`–`T42d`), figures (`F01`–`F11`), compact
posterior archives, and provenance logs end-to-end:

```sh
CBCF_REQUIRE_FRESH=1 CBCF_OUTDIR="$PWD/Applied_Study/analysis/fresh_run" bash Applied_Study/code/run_all.sh
```

The default is one worker (`CBCF_CORES=1`), with native-library threads limited
to one (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`).
On multi-core machines with ample RAM, set `CBCF_CORES` (e.g. `CBCF_CORES=6`)
to parallelize independent chains and sensitivity fits within each stage; every
fit sets its own explicit seed so results are independent of `CBCF_CORES`, and
`n_workers()` automatically caps concurrency to leave an 8 GiB memory reserve
(using `CBCF_WORKER_MEM_GB`, default `2.5` GiB per worker). On Linux,
`run_all.sh` applies an 8 GiB per-process address-space limit by default
(`CBCF_MAX_MEMORY_GB=8`, overrideable). `CBCF_OUTDIR` selects the output
directory, `CBCF_REPRO_DESTINATION` selects where `export_reproducibility.py`
writes the verification bundle, and `CBCF_R_LIBRARY` can select the isolated
library. Set `CBCF_SKIP_PACKAGE_INSTALL=1` only when that library already
contains the intended source build. The runner preserves normal dependency
search paths and records the loaded package location. C++14 is required to
compile with current RcppArmadillo.

The age-30/70 comparison evaluates only eight prediction rows during sampling
(four target profiles and four training-row checks). It does not store full
forest histories. Its default profile budget is 5,000 burn-in iterations and
1,000 saved draws spaced ten iterations apart per chain. This budget retains
compact outputs. Diagnostics must be checked for each new run before its
quantiles are interpreted as credible intervals. The final-model revision profiles pass the recorded rank/ESS checks;
historical profiles showed substantial disagreement. Each new run requires
its own diagnostic assessment. For a fresh process per chain, use:

```sh
CBCF_PROFILE_CHAIN=1 CBCF_CORES=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 prlimit --as=6442450944 -- Rscript Applied_Study/code/10_profile_comparison.R
CBCF_PROFILE_CHAIN=2 CBCF_CORES=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 prlimit --as=6442450944 -- Rscript Applied_Study/code/10_profile_comparison.R
CBCF_PROFILE_SUMMARISE_ONLY=1 Rscript Applied_Study/code/10_profile_comparison.R
```

Checkpoints contain source, installed-binary, data, seed, and settings identities;
reuse is refused when these differ. A successful checkpoint is written atomically.
Use a fresh `CBCF_OUTDIR` for a clean rerun after a source change; do not
discard the archived revision draws. Both profile summary scripts warn when
R-hat exceeds 1.01 or bulk ESS is below 400. Passing these checks alone would
not establish convergence or interval calibration.

## Scripts and outputs

| Script | Purpose |
|---|---|
| `common.R` | Data construction, propensity specifications, fitting and posterior summaries. |
| `01_eda_parametric.R` | Cohort validation, descriptives, Poisson/NB comparisons, Preston ERR/EAR refits. |
| `02_countbcf_main.R` | Two endpoints, three dose contrasts, two chains (6,000 burn-in + 2,000 draws thinned by 10 for the low-dose contrasts; 2,000 + 1,000 for medium/high), average/subgroup summaries, low-dose rank/MCSE diagnostics (`T11b`–`T11d`, `T17c`), and compact `city_statistic_draws.rds`. |
| `03_sensitivity.R` | Prior and data-construction sensitivity analyses. |
| `04_overlap_cluster.R` | Propensity/overlap checks, trimming, a cohort-code mean-model sensitivity, and a parametric cluster bootstrap. The cohort code does not provide cluster-adjusted CountBCF intervals. |
| `06_attributable.R` | Excess cases and attributable fractions. |
| `07_lowdose_city.R` | Low-dose city contrast and sensitivity analyses. |
| `08_city_footing.R` | City posterior diagnostics (`T34`, `T34b`), quantile MCSEs, reference-group/distance sensitivities (`T36`–`T40b`), and E-values only for valid rate-ratio estimands (`T35`). Reuses `city_statistic_draws.rds` from stage `02` when matching; `CBCF_CITY_DIAGNOSTICS_ONLY=1` runs only the diagnostics. |
| `09_stomach_sweep.R` | Stomach prior sensitivity and subgroup-modification summaries. |
| `10_profile_comparison.R` | Posterior evaluation at exposure age 30 and attained age 70, separately by sex and city, with a defined city mixture and diagnostics. |
| `11_rebuild_posterior_tables.R` | Recomputes the final city diagnostics/E-values and fixed-profile tables from archived compact draws, without fitting. |
| `05_figures.R` | Rebuilds figures from final tables; run last. |
| `export_reproducibility.py` | Exports only whitelisted final artifacts and executable source to `reproducibility/`, with hashes. |

Tables, plots, logs and model objects are written under `Applied_Study/analysis`
unless `CBCF_OUTDIR` is set. The public export excludes manuscripts, internal
notes, correspondence and preliminary outputs, without changing `.gitignore`.

## Estimands and interpretation

With person-years as the offset, `exp(mu_f)` is the reference rate per
person-year. Cell ERR is `exp(tau_f)-1`; EAR is
`(exp(mu_f+tau_f)-exp(mu_f))*10000`. The `*_serr_*` columns are the ratio of
person-year-weighted counterfactual rates minus one. This ratio differs from
the weighted mean of cell ERRs. Cohort summaries average over both exposure
groups; exposed-group summaries average only over exposed cells.

These are binary dose-group contrasts. Dividing an ERR by the observed mean
dose contrast gives a descriptive per-Gy rescaling, not a continuous-dose
slope. The age-30/70 table preserves this distinction and identifies CountBCF
draw quantiles versus Preston 90% confidence intervals. Inspect R-hat/ESS
before interpreting the former as credible intervals. A difference
of two ERRs is not a rate ratio; E-values and per-Gy slopes are left undefined
for that quantity. Quantile uncertainty is estimated with `posterior::mcse_quantile`,
not the MCSE of a posterior mean.

Unknown doses, NIC survivors, and doses at least 2 Gy are excluded from the
primary contrasts. Dedicated sensitivities change these restrictions. Distance
is strongly related to dose assignment, so distance-adjusted comparisons can
have severe overlap limitations. The cohort identifier is an integer-valued
forest covariate; it changes the mean model without modeling within-cohort
sampling dependence. The package's existing random-effect arguments do not
supply a cluster-adjusted count likelihood.

## Final-model settings and provenance

The final run uses `base_moderate = 0.95`, `power_moderate = 3`, 250/50 count
trees and `a0_moderate = NULL` (resolved to `a0`, separately calibrated for
50 moderator trees). The `.25` depth sensitivity is distinguished from the `.95` reference; count-scale
multipliers change both prognostic and moderator scales. These sensitivities
assess a frozen specification and do not select a new model.

Use a fresh output directory with `CBCF_REQUIRE_FRESH=1` for a new pipeline.
The runner captures executable source and data hashes before execution, records
package versions, seeds, and MCMC budgets (including the integrated
26,000-transition low-dose chains and likelihood-profiled NB comparators), and
checks source/data/native-library identity before every stage. Completed stages
are reused only within that identity. The committed applied-study outputs in
`Applied_Study/analysis/` are generated directly by a single clean execution of
`bash Applied_Study/code/run_all.sh`. See `reproducibility/README.md` for the
replication bundle layout.
