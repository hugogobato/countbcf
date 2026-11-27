# countbcf

**Bayesian Causal Forests for Count and Zero-Inflated Count Outcomes.**

This repository contains:

1. **The `countbcf` R / C++ package** (`R/`, `src/`, `man/`, `DESCRIPTION`, `NAMESPACE`) — an installable R package implementing Bayesian Causal Forests for Poisson, Negative Binomial (NB), Zero-Inflated Poisson (ZIP), and Zero-Inflated Negative Binomial (ZINB) outcomes, along with the Gaussian BCF comparator (`bcf_binary`).
2. **Paper reproduction code and compact reference tables** (`reproducibility/` and `Applied_Study/`) — clean, self-contained scripts, environment provenance records, and compact summary tables to reproduce both the synthetic Monte Carlo study and the Life Span Study (LSS) applied analysis in:

   > Souto, H. G., Wang, E., Brenner, A. V., & Shuryak, I. (2026). *CountBCF: Bayesian Causal Forests for Count and Zero-Inflated Count Outcomes.*

`countbcf` extends the Bayesian Causal Forest (BCF) of Hahn, Murray, and Carvalho (2020) to count and zero-inflated count likelihoods by applying the $(\mu, \tau)$ causal decomposition on top of the log-linear BART backbone of Murray (2021) and the upstream `countbart` C++ sampler of Nathan B. Wikle and Corwin M. Zigler (<https://github.com/nbwikle/estimating-interference>).

---

## Installation

### System requirements

- **R** `>= 3.5.0` with a C++14-compatible compiler (`g++` / `clang++` on Linux/macOS; Rtools 4.3+ on Windows).
- Required R package dependencies (installed automatically): `Rcpp`, `RcppArmadillo`, `Rcereal`, `GIGrvg`, `fastDummies`, `methods`.

### Install from GitHub

For **exact reproduction of the paper** (pinned to the release tag matching `DESCRIPTION` version `1.0.0`, rather than an unpinned `HEAD`):

```r
install.packages("remotes")
remotes::install_github("hugogobato/ZI_BCF@v1.0.0")
library(countbcf)
```

For general users who want the latest development version on the default branch:

```r
remotes::install_github("hugogobato/ZI_BCF")
```

### Install from a checked-out tagged commit

```bash
git clone https://github.com/hugogobato/ZI_BCF.git
cd ZI_BCF
git checkout v1.0.0
R CMD INSTALL .
```

### Verify installation

```bash
Rscript tests/smoke_test.R
Rscript tests/check_prediction_rows.R
```

---

## Model overview

For a count outcome $Y_i$, binary treatment $Z_i \in \{0, 1\}$, covariates $X_i$, optional exposure `offset`, and optional propensity score estimate $\hat{\pi}_i = \widehat{P}(Z_i = 1 \mid X_i)$:

**Count models (`"poisson"`, `"nb"`):**

$$\log \mathbb{E}[Y_i \mid X_i, Z_i] = \log(\text{offset}_i) + \mu_f(X_i, \hat{\pi}_i) + Z_i \, \tau_f(X_i)$$

**Zero-inflated count models (`"zipoisson"`, `"zinb"`):**

$$\log \lambda(X_i, Z_i) = \log(\text{offset}_i) + \mu_f(X_i, \hat{\pi}_i) + Z_i \, \tau_f(X_i)$$
$$\operatorname{logit} P(S_i = 1 \mid X_i, Z_i) = \bigl(\mu_{f0}(X_i, \hat{\pi}_i) + Z_i \, \tau_{f0}(X_i)\bigr) - \bigl(\mu_{f1}(X_i, \hat{\pi}_i) + Z_i \, \tau_{f1}(X_i)\bigr)$$

where $S_i = 1$ denotes a structural zero and $Y_i \mid (S_i = 0) \sim \text{Poisson}(\lambda)$ or $\text{NegBin}(\lambda, \kappa)$. Count prognostic leaves (`ntree_control = 250`) and count moderating leaves (`ntree_moderate = 50`, `base_moderate = 0.95`, `power_moderate = 3`) are calibrated separately to their own tree counts (`a0_moderate = NULL` resolves to `a0`; pass `a0_moderate = NA` to use the legacy shared concentration).

---

## Quick start

```r
library(countbcf)

set.seed(1)
n  <- 500
p  <- 5
X  <- matrix(rnorm(n * p), n, p)
pi <- plogis(0.5 * X[, 1] - 0.4 * X[, 2])
Z  <- rbinom(n, 1, pi)

log_lambda <- 1 + 0.5 * X[, 1] - 0.3 * X[, 2] + Z * (0.30 + 0.20 * X[, 1])
p_zi       <- plogis(-1 + 0.5 * X[, 2] + Z * (-0.30 + 0.10 * X[, 3]))
Y          <- ifelse(rbinom(n, 1, p_zi) == 1, 0L, rpois(n, exp(log_lambda)))

fit <- countbcf(
  y           = Y,
  z           = Z,
  x_control   = X,
  x_moderate  = X,
  x_zero      = X,
  x_pos       = X,
  pihat       = pi,
  nburn       = 500,
  nsim        = 500,
  count_model = "zipoisson"
)

# Posterior draws of response-scale CATE and ATE
sigmoid <- function(u) 1 / (1 + exp(-u))
zi_0 <- fit$mu_f0_post - fit$mu_f1_post
zi_1 <- (fit$mu_f0_post + fit$tau_f0_post) - (fit$mu_f1_post + fit$tau_f1_post)
mu0  <- (1 - sigmoid(zi_0)) * exp(fit$mu_f_post)
mu1  <- (1 - sigmoid(zi_1)) * exp(fit$mu_f_post + fit$tau_f_post)

cate_post <- mu1 - mu0
ate_post  <- rowMeans(cate_post)
c(ate_mean = mean(ate_post), quantile(ate_post, c(0.025, 0.975)))
```

For non-ZI models (`"poisson"`, `"nb"`), the counterfactual means simplify to `exp(fit$mu_f_post)` and `exp(fit$mu_f_post + fit$tau_f_post)`. See `example/` for standalone comparison scripts against Gaussian BCF.

---

## Repository structure

```text
countbcf/
├── DESCRIPTION, NAMESPACE       # R package metadata and exports (Version 1.0.0)
├── R/                           # R interface (countbcf, count_bart, bcf_binary, helpers)
├── src/                         # C++ MCMC backend (Rcpp, RcppArmadillo, GIG, Cereal)
├── man/                         # Package documentation (.Rd)
├── tests/                       # Package smoke and prediction-row regression tests
│   ├── smoke_test.R
│   └── check_prediction_rows.R
├── example/                     # Minimal standalone usage scripts
├── reproducibility/
│   ├── README.md                # Full reproduction guide, policy, and software requirements
│   ├── environment/             # Plain-text R sessionInfo, package versions, Git provenance
│   └── simulations/             # Synthetic Monte Carlo benchmark (8 DGPs, 5 methods/study)
│       ├── DGP_SPECIFICATION.md
│       ├── dgp/                 # Shared corrected DGP definitions & calibration table
│       ├── scripts/             # DGP verifier, runner, provenance recorder, aggregator, plots
│       └── results/tables/      # Precomputed 100-rep reference & ablation summary tables
└── Applied_Study/
    ├── lssinc07.csv             # Public RERF Life Span Study incidence table (1958–1998)
    ├── code/                    # End-to-end applied LSS analysis pipeline & README
    └── analysis/tables/         # Compact applied summary CSV tables (T*.csv)
```

---

## Reproducibility policy

To keep the Git repository lightweight, auditable, and free of opaque binary bloat while preserving complete end-to-end reproducibility:

- **Committed to Git**:
  - Full R / C++ package source (`R/`, `src/`, `man/`, `DESCRIPTION`, `NAMESPACE`, `tests/`) and all reproduction scripts (`reproducibility/simulations/scripts/`, `Applied_Study/code/`).
  - The public RERF Life Span Study input table (`Applied_Study/lssinc07.csv`).
  - Compact synthetic Monte Carlo summary tables (`reproducibility/simulations/results/tables/`).
  - Compact applied-study summary CSV tables (`Applied_Study/analysis/tables/T*.csv`).
  - Plain-text environment and Git commit provenance (`reproducibility/environment/sessionInfo.txt`, `package_versions.csv`, `provenance.json`).
- **Intentionally NOT committed to Git**:
  - Binary `.rds` posterior draw objects (`Applied_Study/analysis/*.rds`), multi-megabyte cell-level `.csv.gz` dumps (`Applied_Study/analysis/tables/*.csv.gz`), raw per-seed simulation CSVs (`reproducibility/simulations/results/raw/`), run logs, and generated figures.
  - All excluded files are regenerated cleanly by running the committed scripts below. If you wish to rebuild downstream applied posterior tables (`Applied_Study/code/11_rebuild_posterior_tables.R`) without refitting MCMC chains, archived posterior `.rds` objects may optionally be downloaded from the tagged GitHub Release asset archive (`v1.0.0`) when published.

---

## Reproducing the paper

Detailed instructions, package requirements, and runtime budgets are provided in [reproducibility/README.md](reproducibility/README.md).

### 1. Synthetic Monte Carlo benchmark

**Fast smoke test (~20 seconds):** verifies `countbcf`, GLMs, DGP generation, provenance capture (`environment/{sessionInfo.txt,package_versions.csv,provenance.json}`), and summary aggregation on 1 seed (`41001`) with a small MCMC budget:

```bash
python3 reproducibility/simulations/scripts/run_benchmark.py --mode smoke
python3 reproducibility/simulations/scripts/summarize_results.py \
  --raw-dir reproducibility/simulations/results/smoke/raw \
  --out-dir reproducibility/simulations/results/smoke/tables
```

**Verify DGP calibration and `p`-invariance:**

```bash
Rscript reproducibility/simulations/scripts/verify_dgps.R
```

**Rebuild synthetic figures from committed summary tables (no model fitting):**

```bash
Rscript reproducibility/simulations/scripts/plot_results.R
```

**Run the full benchmark (100 paired replicates, seeds `41001..41100`):**

```bash
# Reference cell (N=250, P=5, ATE=1.25), all 8 DGPs and 5 methods per study
python3 reproducibility/simulations/scripts/run_benchmark.py --mode ref

# Optional: all 6 one-at-a-time ablation cells (N, P, ATE sweeps)
python3 reproducibility/simulations/scripts/run_benchmark.py --mode ablations

# Aggregate raw replicate CSVs into summary_all.csv, quintiles_all.csv, SUMMARY.md, and .tex tables
python3 reproducibility/simulations/scripts/summarize_results.py
Rscript reproducibility/simulations/scripts/plot_results.R
```

### 2. Applied Life Span Study (LSS) analysis

Run from the repository root (see [Applied_Study/code/README.md](Applied_Study/code/README.md) for memory guards, per-stage details, and estimand definitions):

```bash
# Clean single-run full reproduction into a fresh output directory
CBCF_REQUIRE_FRESH=1 CBCF_OUTDIR="$PWD/Applied_Study/analysis/clean_run" CBCF_CORES=1 \
  bash Applied_Study/code/run_all.sh
```

To run into a fresh default `Applied_Study/analysis` directory, use `CBCF_REQUIRE_FRESH=1 bash Applied_Study/code/run_all.sh`.

**Rebuild applied figures from committed CSV tables (no model fitting):**

```bash
CBCF_OUTDIR="$PWD/Applied_Study/analysis" Rscript Applied_Study/code/05_figures.R
```

### 3. Record local environment and commit provenance

```bash
python3 reproducibility/simulations/scripts/record_environment.py
```

---

## Citation

```bibtex
@unpublished{souto2026countbcf,
  author = {Souto, Hugo Gobato and Wang, Eric and Brenner, Alina V. and Shuryak, Igor},
  title  = {{CountBCF}: {B}ayesian Causal Forests for Count and
            Zero-Inflated Count Outcomes},
  year   = {2026}
}
```

## Acknowledgements

`countbcf` builds directly on the **`countbart`** R package by **Nathan B. Wikle** and **Corwin M. Zigler** (<https://github.com/nbwikle/estimating-interference>) and the log-linear BART formulation of **Jared S. Murray** (2021).

## Author & License

**Hugo Gobato Souto** — [hugo.souto@dell.com](mailto:hugo.souto@dell.com) — ORCID: <https://orcid.org/0000-0002-7039-0572>

Licensed under **GPL (>= 3)**.
