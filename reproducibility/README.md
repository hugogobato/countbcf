# Reproducibility Guide

This guide documents how to reproduce both empirical studies in *CountBCF: Bayesian Causal Forests for Count and Zero-Inflated Count Outcomes*:

1. **Synthetic Monte Carlo study** (`reproducibility/simulations/`)
2. **Applied RERF Life Span Study (LSS) analysis** (`Applied_Study/code/`)

All commands below assume you run them from the **repository root**.

---

## Pinned installation for exact paper reproduction

To avoid depending on an unpinned `HEAD`, install from the pinned release tag (`v1.0.0`, corresponding to `DESCRIPTION` version `1.0.0`):

```r
install.packages("remotes")
remotes::install_github("hugogobato/ZI_BCF@v1.0.0")
```

Or check out the tagged commit locally and install from source:

```bash
git clone https://github.com/hugogobato/ZI_BCF.git
cd ZI_BCF
git checkout v1.0.0
R CMD INSTALL .
```

Verify the compiled package before running studies:

```bash
Rscript tests/smoke_test.R
Rscript tests/check_prediction_rows.R
```

---

## Reproducibility artifacts policy

This repository separates compact, inspectable artifacts tracked in Git from large binary or per-seed intermediate outputs that are regenerated on demand:

### Committed to Git

- **Executable source**: full `countbcf` R/C++ package (`R/`, `src/`, `man/`, `DESCRIPTION`, `NAMESPACE`, `tests/`) and both reproduction pipelines (`reproducibility/simulations/`, `Applied_Study/code/`).
- **Public input dataset**: RERF Life Span Study incidence table (`Applied_Study/lssinc07.csv`, 26,806 person-year cells, 1958–1998).
- **Compact synthetic summary tables**: `reproducibility/simulations/results/tables/` (`summary_all.csv`, `quintiles_all.csv`, `SUMMARY.md`, `comparators_count_corrected.tex`, `comparators_zi_corrected.tex`).
- **Compact applied summary CSV tables**: `Applied_Study/analysis/tables/T*.csv` (summary tables across all primary, sensitivity, subgroup, city, and profile analyses).
- **Environment & commit provenance**: `reproducibility/environment/` (`sessionInfo.txt`, `package_versions.csv`, `provenance.json`, `README.md`).

### Intentionally NOT committed to Git (and why)

- **Binary `.rds` posterior draw objects** (`Applied_Study/analysis/*.rds`) and **multi-megabyte cell-level `.csv.gz` dumps** (`Applied_Study/analysis/tables/*.csv.gz`).
- **Raw per-seed simulation CSVs, run logs, generated figures, and local backups** (`reproducibility/simulations/results/{raw,logs,figures,smoke,environment}/`, `Applied_Study/analysis/{logs,plots,figures}/`).
- **Rationale**: committing binary `.rds` objects and multi-megabyte compressed cell dumps bloats Git history and breaks text-diff auditability. Every excluded output is regenerated cleanly from the committed scripts and public data. When published on GitHub, archived posterior `.rds` objects can optionally be distributed as a compressed tarball asset attached to the tagged release (`v1.0.0`) so users who wish to rebuild downstream posterior tables (`Applied_Study/code/11_rebuild_posterior_tables.R`) without refitting MCMC chains can unpack them into `Applied_Study/analysis/`.

---

## Software requirements

### R packages

- **Core package (`countbcf`)**: `Rcpp`, `RcppArmadillo`, `Rcereal`, `GIGrvg`, `fastDummies`, `methods`
- **Synthetic benchmark comparators**: `MASS`, `pscl`, `grf`
- **Applied LSS analysis**: `dplyr`, `readr`, `tibble`, `tidyr`, `splines`, `MASS`, `ggplot2`, `posterior`, `ranger`, `pROC`, `sandwich`, `lmtest`, `scales`, `coda`, `boot`

### Python

- Python `>= 3.10` (standard library only; no third-party Python packages required).

### Recording environment & Git provenance

Capture or refresh `reproducibility/environment/{sessionInfo.txt,package_versions.csv,provenance.json}` on demand:

```bash
python3 reproducibility/simulations/scripts/record_environment.py
# Or when countbcf is installed in an isolated R library:
python3 reproducibility/simulations/scripts/record_environment.py --rlib /path/to/rlib
```

Every invocation of `run_benchmark.py` also automatically writes these three compact provenance files into `<out-dir>/environment/` (recording UTC timestamp, `git rev-parse HEAD`, tags at `HEAD`, dirty status, R/Python/`countbcf` versions, OS/CPU info, and CLI arguments, with graceful fallback outside a Git checkout).

---

## 1. Synthetic Monte Carlo study

### Layout

```text
reproducibility/
├── environment/
│   ├── README.md                 # Provenance format & refresh instructions
│   ├── sessionInfo.txt           # R sessionInfo() snapshot
│   ├── package_versions.csv      # Package,Version table for countbcf & study deps
│   └── provenance.json           # Git commit, tags, R/Python/countbcf, OS/CPU metadata
└── simulations/
    ├── DGP_SPECIFICATION.md          # Mathematical specification & 2M-draw verification summary
    ├── dgp/
    │   ├── corrected_dgps.R          # Single shared DGP implementation (8 designs, p-invariant)
    │   └── calibration_constants.csv # 1M-draw tau_const calibration & 2M-draw moment checks
    ├── scripts/
    │   ├── record_environment.py     # Standalone R/Python/countbcf/Git provenance recorder
    │   ├── verify_dgps.R             # Re-verify calibration, finite moments, and p-invariance
    │   ├── fit_runner.R              # Single-cell (method, dgp, N, P, ATE) R runner
    │   ├── run_benchmark.py          # Hardware-aware parallel runner (smoke / ref / ablations / all)
    │   ├── summarize_results.py      # Paired-cohort validator & CSV / Markdown / LaTeX aggregator
    │   └── plot_results.R            # Generates summary & quintile diagnostic figures (base R)
    └── results/
        └── tables/                   # Precomputed 100-rep summary tables from the paper
            ├── SUMMARY.md
            ├── summary_all.csv
            ├── quintiles_all.csv
            ├── comparators_count_corrected.tex
            └── comparators_zi_corrected.tex
```

### Design summary

- **8 DGPs**: 4 count (`linear_poisson_cate`, `nonlinear_poisson_cate`, `linear_nb_cate`, `nonlinear_nb_cate`) and 4 zero-inflated (`linear_zip_cate`, `nonlinear_zip_cate`, `linear_zinb_cate`, `nonlinear_zinb_cate`).
- **5 methods per study**: `countbcf`, `bcf_gauss` (Gaussian BCF), `causal_forest` (`grf`), plus `glm_poisson`/`glm_nb` (count study) or `glm_zip`/`glm_zinb` (ZI study).
- **Factor grid**: reference cell `(N = 250, P = 5, ATE = 1.25)` plus 6 one-at-a-time ablations (`N ∈ {100, 500}`, `P ∈ {50, 250}`, `ATE ∈ {0.50, 2.50}`).
- **Paired cohort**: identical dataset seeds `41001:41100` across every method (`100` replicates per cell; `28,000` total model fits across REF + ablations).

### Commands

#### Step A: Fast smoke test (~20 seconds)

Verifies end-to-end execution across `countbcf` and comparators on seed `41001` with a reduced MCMC budget (`nburn = 40, nsim = 40`), automatically writing provenance to `reproducibility/simulations/results/smoke/environment/`:

```bash
python3 reproducibility/simulations/scripts/run_benchmark.py --mode smoke
python3 reproducibility/simulations/scripts/summarize_results.py \
  --raw-dir reproducibility/simulations/results/smoke/raw \
  --out-dir reproducibility/simulations/results/smoke/tables
```

If `countbcf` is installed in a custom R library directory, pass `--rlib /path/to/rlib` to `run_benchmark.py` (or export `CBCF_R_LIBRARY=/path/to/rlib` when calling `fit_runner.R` directly).

#### Step B: Verify DGP calibration & invariance (~15 seconds)

```bash
Rscript reproducibility/simulations/scripts/verify_dgps.R
```

#### Step C: Rebuild figures from committed summary tables (~2 seconds)

```bash
Rscript reproducibility/simulations/scripts/plot_results.R
```

Outputs `ref_benchmark_comparison.{png,pdf}` and `countbcf_quintile_diagnostics.{png,pdf}` in `reproducibility/simulations/results/figures/`.

#### Step D: Run the full Monte Carlo benchmark

```bash
# 1. Fast comparators (GLMs + Causal Forest) on the REF cell (~2–5 minutes locally)
python3 reproducibility/simulations/scripts/run_benchmark.py \
  --mode ref --methods glm_poisson,glm_nb,glm_zip,glm_zinb,causal_forest

# 2. Bayesian forest methods (CountBCF + Gaussian BCF) on the REF cell
#    (40 cells x 100 replicates with nburn=1000, nsim=1000; multi-hour locally,
#     or parallelize across machines by passing --dgps and --seeds slices)
python3 reproducibility/simulations/scripts/run_benchmark.py \
  --mode ref --methods countbcf,bcf_gauss

# 3. Optional: all 6 ablation settings (N, P, ATE sweeps)
python3 reproducibility/simulations/scripts/run_benchmark.py --mode ablations

# 4. Aggregate all raw CSVs in results/raw/ into results/tables/ and rebuild figures
python3 reproducibility/simulations/scripts/summarize_results.py
Rscript reproducibility/simulations/scripts/plot_results.R
```

To run a single `(method, dgp)` slice directly in R:

```bash
Rscript reproducibility/simulations/scripts/fit_runner.R \
  reproducibility/simulations countbcf nonlinear_zinb_cate 41001:41010 \
  reproducibility/simulations/results/raw/countbcf__nonlinear_zinb_cate__N250_P5_ATE125__41001_41010 \
  1 250 5 1.25
```

`fit_runner.R` automatically resumes from completed seeds if interrupted.

---

## 2. Applied Life Span Study (LSS) analysis

The canonical applied analysis scripts live in `Applied_Study/code/` and read the public RERF Life Span Study incidence table at `Applied_Study/lssinc07.csv` (26,806 person-year cells, 1958–1998). Compact summary tables from the reference run are tracked under `Applied_Study/analysis/tables/T*.csv`.

### Running the full applied pipeline (single fresh run)

```bash
# Into a fresh dedicated output directory (recommended):
CBCF_REQUIRE_FRESH=1 CBCF_OUTDIR="$PWD/Applied_Study/analysis/clean_run" CBCF_CORES=1 \
  bash Applied_Study/code/run_all.sh

# Or into a fresh default Applied_Study/analysis directory:
CBCF_REQUIRE_FRESH=1 bash Applied_Study/code/run_all.sh
```

Notes:
- `run_all.sh` builds the local `countbcf` source into an isolated temporary R library, enforces a per-process 6 GiB memory limit (`prlimit`) and single-threaded BLAS/OpenMP, records full environment metadata (`sessionInfo.txt`, `package_versions.csv`, `loaded_package.txt`, source/data hashes), runs stages `01` through `10`, and generates all figures via `05_figures.R`.
- `CBCF_REQUIRE_FRESH=1` refuses to overwrite or mix with an existing nonempty output directory. Without it, completed stages are checkpointed by source/data/library identity so interrupted runs resume safely.
- See [Applied_Study/code/README.md](../Applied_Study/code/README.md) for per-stage descriptions, estimand definitions, and the independent two-chain age-30/70 profile runner (`10_profile_comparison.R`).

### Regenerating figures or posterior tables without refitting

```bash
# Rebuild all applied figures from the committed CSV summary tables:
CBCF_OUTDIR="$PWD/Applied_Study/analysis" Rscript Applied_Study/code/05_figures.R

# If you unpacked the optional release tarball of archived posterior .rds files
# into Applied_Study/analysis/, rebuild city diagnostics and profile tables:
CBCF_OUTDIR="$PWD/Applied_Study/analysis" Rscript Applied_Study/code/11_rebuild_posterior_tables.R
```
