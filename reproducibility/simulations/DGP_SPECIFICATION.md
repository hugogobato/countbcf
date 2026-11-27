# Corrected Synthetic DGP Specification (`N = 250, p = 5, ATE_target = 1.25`)

All functions are implemented once in [dgp/corrected_dgps.R](dgp/corrected_dgps.R) and shared identically across local comparator runs and Colab `CountBCF`/`Gaussian BCF` notebooks.

## 1. Corrections Relative to Previous Benchmark

1. **Finite all-order moments in `nonlinear` designs:** Replaced the unbounded Gaussian product term `0.4 * X2 * X3` (which caused $\mathbb{E}[|\text{CATE}|^q] = \infty$ for $q \ge 2.5$ in count and $q > 2.5$ in ZI) with bounded `0.5 * tanh(X2) * tanh(X3)`:
   $$\mu_c^{\text{nl}}(x) = 0.8 + 0.6 \sin(x_1) + 0.5 \tanh(x_2)\tanh(x_3) + 0.5\,\mathbf{1}\{x_4 > 0\}.$$
2. **Decorrelated linear heterogeneity:** Replaced $\tau_h^{\text{lin}}(x) = 0.60 x_1 - 0.45 x_2 + 0.30 x_3$ ($\mathrm{cor}(\mu_c, \tau_h) = +0.9941$, yielding 72–73% negative CATEs and $\mathbb{E}[\text{CATE}^2] \approx 107.6$) with an exactly orthogonal direction to $\mu_c^{\text{lin}}(x) = 1.0 + 0.5 x_1 - 0.3 x_2 + 0.2 x_3$:
   $$\tau_h^{\text{lin}}(x) = 0.30 x_1 + 0.30 x_2 - 0.30 x_3,$$
   which satisfies $\mathrm{Cov}(\mu_c^{\text{lin}}, \tau_h^{\text{lin}}) = 0.5(0.30) - 0.3(0.30) + 0.2(-0.30) = 0$ identically.
3. **1,000,000-draw population ATE calibration:** Calibrates $\tau_0$ (`tau_const`) using $n_{\text{cal}} = 10^6$ draws (`tol = 1e-8`) instead of `n_cal = 5000`, removing the $+11.3\%$ / $-9.4\%$ linear calibration drift.
4. **Fixed binary covariate indexing (`p`-invariant signal columns):** Draws $X_1, X_2, X_3 \sim \mathcal{N}(0, 1)$, $X_4 \sim \text{Bern}(0.6)$, $X_5 \sim \text{Bern}(0.4)$ before generating $(Z, Y)$ and appending noise columns $X_6, \dots, X_p \sim \mathcal{N}(0,1)$, eliminating the `p > 5` binary-column shift bug and making $(Z, Y, \mu_0, \mu_1, \text{CATE})$ identical across $p \ge 5$.
5. **Single paired evaluation cohort:** All methods share identical dataset seeds `41001..41100`, partitioned cleanly into **Batch 1 (20 reps, `41001..41020`)** and **Batch 2 (80 reps, `41021..41100`)**.

## 2. Independent 2,000,000-Draw Verification and Cohort Audit

From [dgp/calibration_constants.csv](dgp/calibration_constants.csv) and `scripts/verify_dgps.R`:

| DGP | $\tau_0$ (`1M cal`) | $\mathrm{cor}(\mu_c, \tau_h)$ | 2M MC ATE ($\pm$ SE) | $\Pr(\text{CATE} < 0)$ | $\mathbb{E}[\text{CATE}^2]$ | $\mathbb{E}[\text{CATE}^4]$ | `41001..41100` Max $|\text{CATE}|$ (`>250`) |
|---|---:|---:|---:|---:|---:|---:|---|
| `linear_poisson_cate` | +0.1873 | -0.0001 | 1.246 ($\pm 0.0022$) | 36.0% | 11.61 | 5,728 | 62.2 (`0/100`) |
| `nonlinear_poisson_cate` | +0.0335 | +0.7459 | 1.250 ($\pm 0.0031$) | 56.4% | 20.32 | 18,715 | 189.2 (`0/100`) |
| `linear_nb_cate` | +0.1873 | -0.0001 | 1.246 ($\pm 0.0022$) | 36.0% | 11.61 | 5,728 | 62.2 (`0/100`) |
| `nonlinear_nb_cate` | +0.0335 | +0.7459 | 1.250 ($\pm 0.0031$) | 56.4% | 20.32 | 18,715 | 189.2 (`0/100`) |
| `linear_zip_cate` | +0.1918 | -0.0001 | 1.254 ($\pm 0.0022$) | 36.6% | 11.52 | 6,228 | 65.0 (`0/100`) |
| `nonlinear_zip_cate` | +0.0941 | +0.7459 | 1.251 ($\pm 0.0026$) | 53.2% | 14.95 | 8,600 | 144.0 (`0/100`) |
| `linear_zinb_cate` | +0.1918 | -0.0001 | 1.254 ($\pm 0.0022$) | 36.6% | 11.52 | 6,228 | 65.0 (`0/100`) |
| `nonlinear_zinb_cate` | +0.0941 | +0.7459 | 1.251 ($\pm 0.0026$) | 53.2% | 14.95 | 8,600 | 144.0 (`0/100`) |

All 2M-draw MC ATEs match `1.25` within $|z| \le 1.85$, median single-unit signal share $\max_i \tau_i^2 / \sum_j \tau_j^2$ drops to `0.158–0.199`, max count $Y$ across all 800 datasets is `153`, and `p=5` vs `p=50` invariance checks pass (`Rscript reproducibility/simulations/scripts/verify_dgps.R`).
