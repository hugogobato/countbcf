# Corrected Benchmark Summary

Aggregated across 28,000 paired simulation replicates (`seeds 41001..41100`, 8 DGPs, 5 methods per study, REF + 6 ablation cells).

## REF Benchmark (`N=250, P=5, ATE=1.25`, `seeds 41001..41100`, paired across methods)

| Study | Design | Method | $r$/$N_{\text{tot}}$ | ATE RMSE | ATE Cov95 | PEHE Mean | PEHE Med | CATE Cov95 | CATE Width |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| count | Linear Poisson | CountBCF | 100/100 | 0.298 | 96.0% | 1.335 | 1.311 | 97.6% | 4.81 |
| count | Linear Poisson | Gaussian BCF | 100/100 | 0.338 | 91.0% | 1.841 | 1.691 | 87.0% | 3.90 |
| count | Linear Poisson | Poisson GLM | 100/100 | 0.290 | 94.0% | 0.833 | 0.819 | 93.7% | 2.53 |
| count | Linear Poisson | NB GLM | 100/100 | 0.289 | 95.0% | 0.832 | 0.817 | 93.8% | 2.55 |
| count | Linear Poisson | Causal forest | 100/100 | 0.326 | 96.0% | 2.394 | 2.360 | 60.8% | 2.35 |
| count | Nonlinear Poisson | CountBCF | 100/100 | 0.329 | 94.0% | 1.907 | 1.727 | 96.6% | 5.38 |
| count | Nonlinear Poisson | Gaussian BCF | 100/100 | 0.421 | 87.0% | 3.004 | 2.653 | 84.0% | 4.99 |
| count | Nonlinear Poisson | Poisson GLM | 100/100 | 0.382 | 81.0% | 3.202 | 2.994 | 52.7% | 2.52 |
| count | Nonlinear Poisson | NB GLM | 100/100 | 0.418 | 96.0% | 3.849 | 3.412 | 75.6% | 3.62 |
| count | Nonlinear Poisson | Causal forest | 100/100 | 0.341 | 98.0% | 3.533 | 3.386 | 55.7% | 2.86 |
| count | Linear NB | CountBCF | 100/100 | 0.603 | 94.0% | 1.969 | 1.925 | 97.3% | 7.29 |
| count | Linear NB | Gaussian BCF | 100/100 | 0.672 | 81.0% | 3.396 | 3.120 | 87.5% | 6.14 |
| count | Linear NB | Poisson GLM | 100/100 | 0.543 | 66.0% | 1.668 | 1.485 | 71.5% | 2.54 |
| count | Linear NB | NB GLM | 100/100 | 0.558 | 93.0% | 1.561 | 1.567 | 95.2% | 4.70 |
| count | Linear NB | Causal forest | 100/100 | 0.595 | 94.0% | 2.507 | 2.500 | 69.2% | 3.37 |
| count | Nonlinear NB | CountBCF | 100/100 | 0.637 | 91.0% | 2.965 | 2.777 | 95.3% | 7.85 |
| count | Nonlinear NB | Gaussian BCF | 100/100 | 0.861 | 78.0% | 5.374 | 4.769 | 84.0% | 6.94 |
| count | Nonlinear NB | Poisson GLM | 100/100 | 0.731 | 54.0% | 3.663 | 3.526 | 48.3% | 2.53 |
| count | Nonlinear NB | NB GLM | 100/100 | 0.840 | 84.0% | 4.752 | 4.262 | 82.4% | 5.56 |
| count | Nonlinear NB | Causal forest | 100/100 | 0.692 | 97.0% | 3.661 | 3.494 | 65.4% | 3.98 |
| zi | Linear ZIP | CountBCF | 100/100 | 0.360 | 91.0% | 1.391 | 1.299 | 97.3% | 4.95 |
| zi | Linear ZIP | Gaussian BCF | 100/100 | 0.406 | 89.0% | 2.064 | 1.972 | 88.4% | 4.53 |
| zi | Linear ZIP | ZIP GLM | 99/100 | 0.349 | 92.9% | 0.979 | 0.932 | 95.9% | 3.23 |
| zi | Linear ZIP | ZINB GLM | 100/100 | 0.349 | 94.0% | 0.985 | 0.927 | 96.0% | 3.26 |
| zi | Linear ZIP | Causal forest | 100/100 | 0.415 | 94.0% | 2.402 | 2.324 | 63.4% | 2.56 |
| zi | Nonlinear ZIP | CountBCF | 100/100 | 0.390 | 92.0% | 2.018 | 1.775 | 95.9% | 5.46 |
| zi | Nonlinear ZIP | Gaussian BCF | 100/100 | 0.443 | 88.0% | 3.244 | 3.018 | 85.0% | 5.72 |
| zi | Nonlinear ZIP | ZIP GLM | 100/100 | 0.403 | 94.0% | 2.778 | 2.609 | 74.4% | 3.40 |
| zi | Nonlinear ZIP | ZINB GLM | 99/100 | 0.443 | 97.0% | 3.294 | 3.058 | 83.8% | 4.39 |
| zi | Nonlinear ZIP | Causal forest | 100/100 | 0.420 | 98.0% | 3.009 | 2.904 | 60.5% | 2.94 |
| zi | Linear ZINB | CountBCF | 100/100 | 0.520 | 97.0% | 2.020 | 1.941 | 96.6% | 7.23 |
| zi | Linear ZINB | Gaussian BCF | 100/100 | 0.617 | 87.0% | 3.327 | 3.073 | 87.4% | 5.87 |
| zi | Linear ZINB | ZIP GLM | 100/100 | 0.518 | 86.0% | 1.801 | 1.702 | 83.2% | 3.42 |
| zi | Linear ZINB | ZINB GLM | 90/100 | 0.592 | 98.9% | 1.810 | 1.738 | 94.9% | 5.31 |
| zi | Linear ZINB | Causal forest | 100/100 | 0.534 | 96.0% | 2.511 | 2.435 | 71.5% | 3.35 |
| zi | Nonlinear ZINB | CountBCF | 100/100 | 0.588 | 95.0% | 2.600 | 2.417 | 95.8% | 7.30 |
| zi | Nonlinear ZINB | Gaussian BCF | 100/100 | 0.731 | 81.0% | 4.958 | 4.234 | 84.8% | 6.39 |
| zi | Nonlinear ZINB | ZIP GLM | 100/100 | 0.580 | 82.0% | 3.099 | 2.869 | 70.3% | 3.69 |
| zi | Nonlinear ZINB | ZINB GLM | 79/100 | 0.606 | 96.2% | 4.037 | 3.466 | 89.6% | 7.05 |
| zi | Nonlinear ZINB | Causal forest | 100/100 | 0.591 | 98.0% | 3.120 | 2.923 | 66.4% | 3.59 |

## Ablation Cells (`N`, `P`, `ATE` sweeps, `seeds 41001..41100`, paired across methods)

| Factor | N | P | ATE | Study | Design | Method | $r$/$N_{\text{tot}}$ | ATE RMSE | ATE Cov95 | PEHE Mean | PEHE Med | CATE Cov95 | CATE Width |
|---|---:|---:|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| N | 100 | 5 | 1.25 | count | Linear Poisson | CountBCF | 100/100 | 0.480 | 97.0% | 1.608 | 1.571 | 97.8% | 6.38 |
| N | 100 | 5 | 1.25 | count | Linear Poisson | Gaussian BCF | 100/100 | 0.654 | 87.0% | 2.277 | 1.920 | 90.4% | 5.53 |
| N | 100 | 5 | 1.25 | count | Linear Poisson | Poisson GLM | 100/100 | 0.428 | 97.0% | 1.358 | 1.174 | 95.6% | 4.28 |
| N | 100 | 5 | 1.25 | count | Linear Poisson | NB GLM | 100/100 | 0.427 | 97.0% | 1.360 | 1.198 | 95.7% | 4.30 |
| N | 100 | 5 | 1.25 | count | Linear Poisson | Causal forest | 100/100 | 0.564 | 98.0% | 2.974 | 2.808 | 47.0% | 2.76 |
| N | 100 | 5 | 1.25 | count | Nonlinear Poisson | CountBCF | 100/100 | 0.537 | 95.0% | 2.228 | 2.034 | 94.9% | 6.74 |
| N | 100 | 5 | 1.25 | count | Nonlinear Poisson | Gaussian BCF | 100/100 | 0.688 | 89.0% | 3.222 | 2.976 | 87.5% | 6.53 |
| N | 100 | 5 | 1.25 | count | Nonlinear Poisson | Poisson GLM | 100/100 | 0.621 | 85.0% | 3.384 | 3.083 | 69.4% | 4.28 |
| N | 100 | 5 | 1.25 | count | Nonlinear Poisson | NB GLM | 100/100 | 0.608 | 94.0% | 3.660 | 3.394 | 83.3% | 5.75 |
| N | 100 | 5 | 1.25 | count | Nonlinear Poisson | Causal forest | 100/100 | 0.560 | 97.0% | 3.883 | 3.630 | 43.2% | 3.29 |
| N | 100 | 5 | 1.25 | count | Linear NB | CountBCF | 100/100 | 0.829 | 95.0% | 2.428 | 2.370 | 97.5% | 9.76 |
| N | 100 | 5 | 1.25 | count | Linear NB | Gaussian BCF | 100/100 | 1.043 | 85.0% | 3.751 | 3.025 | 89.6% | 7.66 |
| N | 100 | 5 | 1.25 | count | Linear NB | Poisson GLM | 100/100 | 0.847 | 70.0% | 2.900 | 2.528 | 72.7% | 4.41 |
| N | 100 | 5 | 1.25 | count | Linear NB | NB GLM | 100/100 | 0.930 | 97.0% | 3.062 | 2.596 | 93.2% | 8.03 |
| N | 100 | 5 | 1.25 | count | Linear NB | Causal forest | 100/100 | 0.955 | 98.0% | 3.078 | 2.895 | 63.8% | 4.13 |
| N | 100 | 5 | 1.25 | count | Nonlinear NB | CountBCF | 100/100 | 0.810 | 95.0% | 3.136 | 2.986 | 96.0% | 10.26 |
| N | 100 | 5 | 1.25 | count | Nonlinear NB | Gaussian BCF | 100/100 | 1.508 | 83.0% | 5.131 | 4.049 | 87.8% | 8.47 |
| N | 100 | 5 | 1.25 | count | Nonlinear NB | Poisson GLM | 100/100 | 1.002 | 68.0% | 4.461 | 4.101 | 56.3% | 4.36 |
| N | 100 | 5 | 1.25 | count | Nonlinear NB | NB GLM | 100/100 | 1.119 | 93.0% | 5.247 | 4.532 | 85.2% | 9.27 |
| N | 100 | 5 | 1.25 | count | Nonlinear NB | Causal forest | 100/100 | 0.922 | 96.0% | 3.989 | 3.678 | 60.7% | 4.69 |
| N | 100 | 5 | 1.25 | zi | Linear ZIP | CountBCF | 100/100 | 0.487 | 98.0% | 1.743 | 1.708 | 97.0% | 6.55 |
| N | 100 | 5 | 1.25 | zi | Linear ZIP | Gaussian BCF | 100/100 | 0.611 | 91.0% | 2.363 | 2.064 | 92.3% | 6.25 |
| N | 100 | 5 | 1.25 | zi | Linear ZIP | ZIP GLM | 81/100 | 0.639 | 97.5% | 1.723 | 1.526 | 96.4% | 6.08 |
| N | 100 | 5 | 1.25 | zi | Linear ZIP | ZINB GLM | 91/100 | 0.690 | 97.8% | 1.733 | 1.545 | 96.7% | 6.32 |
| N | 100 | 5 | 1.25 | zi | Linear ZIP | Causal forest | 100/100 | 0.594 | 99.0% | 2.977 | 2.785 | 51.0% | 3.06 |
| N | 100 | 5 | 1.25 | zi | Nonlinear ZIP | CountBCF | 100/100 | 0.588 | 93.0% | 2.222 | 2.115 | 95.8% | 7.09 |
| N | 100 | 5 | 1.25 | zi | Nonlinear ZIP | Gaussian BCF | 100/100 | 0.781 | 89.0% | 3.409 | 3.048 | 88.6% | 7.08 |
| N | 100 | 5 | 1.25 | zi | Nonlinear ZIP | ZIP GLM | 90/100 | 0.665 | 93.3% | 3.162 | 2.982 | 86.7% | 6.08 |
| N | 100 | 5 | 1.25 | zi | Nonlinear ZIP | ZINB GLM | 84/100 | 0.676 | 96.4% | 3.438 | 3.114 | 91.0% | 7.76 |
| N | 100 | 5 | 1.25 | zi | Nonlinear ZIP | Causal forest | 100/100 | 0.657 | 97.0% | 3.380 | 3.136 | 51.0% | 3.55 |
| N | 100 | 5 | 1.25 | zi | Linear ZINB | CountBCF | 100/100 | 0.782 | 98.0% | 2.437 | 2.356 | 96.1% | 9.44 |
| N | 100 | 5 | 1.25 | zi | Linear ZINB | Gaussian BCF | 100/100 | 0.868 | 86.0% | 3.673 | 3.046 | 89.5% | 7.57 |
| N | 100 | 5 | 1.25 | zi | Linear ZINB | ZIP GLM | 93/100 | 0.775 | 93.5% | 2.662 | 2.575 | 89.8% | 6.20 |
| N | 100 | 5 | 1.25 | zi | Linear ZINB | ZINB GLM | 55/100 | 0.807 | 98.2% | 2.862 | 2.749 | 95.7% | 9.57 |
| N | 100 | 5 | 1.25 | zi | Linear ZINB | Causal forest | 100/100 | 0.852 | 97.0% | 3.057 | 2.897 | 63.3% | 4.03 |
| N | 100 | 5 | 1.25 | zi | Nonlinear ZINB | CountBCF | 100/100 | 0.884 | 95.0% | 2.827 | 2.641 | 95.7% | 10.02 |
| N | 100 | 5 | 1.25 | zi | Nonlinear ZINB | Gaussian BCF | 100/100 | 1.192 | 87.0% | 4.268 | 3.551 | 88.0% | 7.94 |
| N | 100 | 5 | 1.25 | zi | Nonlinear ZINB | ZIP GLM | 95/100 | 1.039 | 86.3% | 4.085 | 3.415 | 81.1% | 6.78 |
| N | 100 | 5 | 1.25 | zi | Nonlinear ZINB | ZINB GLM | 48/100 | 1.219 | 95.8% | 5.144 | 4.211 | 92.6% | 13.18 |
| N | 100 | 5 | 1.25 | zi | Nonlinear ZINB | Causal forest | 100/100 | 0.933 | 96.0% | 3.455 | 3.198 | 61.6% | 4.28 |
| N | 500 | 5 | 1.25 | count | Linear Poisson | CountBCF | 100/100 | 0.179 | 97.0% | 1.065 | 1.055 | 98.3% | 3.94 |
| N | 500 | 5 | 1.25 | count | Linear Poisson | Gaussian BCF | 100/100 | 0.208 | 91.0% | 1.594 | 1.491 | 85.9% | 3.19 |
| N | 500 | 5 | 1.25 | count | Linear Poisson | Poisson GLM | 100/100 | 0.174 | 96.0% | 0.566 | 0.547 | 95.6% | 1.75 |
| N | 500 | 5 | 1.25 | count | Linear Poisson | NB GLM | 100/100 | 0.173 | 97.0% | 0.565 | 0.546 | 95.8% | 1.77 |
| N | 500 | 5 | 1.25 | count | Linear Poisson | Causal forest | 100/100 | 0.195 | 99.0% | 2.127 | 2.079 | 69.6% | 2.12 |
| N | 500 | 5 | 1.25 | count | Nonlinear Poisson | CountBCF | 100/100 | 0.188 | 99.0% | 1.431 | 1.390 | 96.7% | 4.36 |
| N | 500 | 5 | 1.25 | count | Nonlinear Poisson | Gaussian BCF | 100/100 | 0.255 | 90.0% | 2.560 | 2.398 | 78.7% | 3.91 |
| N | 500 | 5 | 1.25 | count | Nonlinear Poisson | Poisson GLM | 100/100 | 0.264 | 83.0% | 3.093 | 3.051 | 39.7% | 1.73 |
| N | 500 | 5 | 1.25 | count | Nonlinear Poisson | NB GLM | 100/100 | 0.282 | 95.0% | 3.789 | 3.707 | 66.6% | 2.58 |
| N | 500 | 5 | 1.25 | count | Nonlinear Poisson | Causal forest | 100/100 | 0.210 | 100.0% | 3.203 | 3.137 | 58.5% | 2.46 |
| N | 500 | 5 | 1.25 | count | Linear NB | CountBCF | 100/100 | 0.371 | 92.0% | 1.727 | 1.664 | 97.5% | 6.00 |
| N | 500 | 5 | 1.25 | count | Linear NB | Gaussian BCF | 100/100 | 0.420 | 89.0% | 3.443 | 3.247 | 84.1% | 4.91 |
| N | 500 | 5 | 1.25 | count | Linear NB | Poisson GLM | 100/100 | 0.361 | 67.0% | 1.328 | 1.222 | 65.8% | 1.76 |
| N | 500 | 5 | 1.25 | count | Linear NB | NB GLM | 100/100 | 0.380 | 94.0% | 1.237 | 1.167 | 92.9% | 3.29 |
| N | 500 | 5 | 1.25 | count | Linear NB | Causal forest | 100/100 | 0.372 | 98.0% | 2.243 | 2.176 | 76.4% | 3.01 |
| N | 500 | 5 | 1.25 | count | Nonlinear NB | CountBCF | 100/100 | 0.396 | 97.0% | 2.359 | 2.266 | 96.2% | 6.50 |
| N | 500 | 5 | 1.25 | count | Nonlinear NB | Gaussian BCF | 100/100 | 0.548 | 86.0% | 4.799 | 4.277 | 81.1% | 5.81 |
| N | 500 | 5 | 1.25 | count | Nonlinear NB | Poisson GLM | 100/100 | 0.451 | 58.0% | 3.350 | 3.263 | 36.9% | 1.75 |
| N | 500 | 5 | 1.25 | count | Nonlinear NB | NB GLM | 100/100 | 0.500 | 93.0% | 4.350 | 4.241 | 75.7% | 3.82 |
| N | 500 | 5 | 1.25 | count | Nonlinear NB | Causal forest | 100/100 | 0.412 | 100.0% | 3.272 | 3.209 | 66.8% | 3.44 |
| N | 500 | 5 | 1.25 | zi | Linear ZIP | CountBCF | 100/100 | 0.236 | 97.0% | 1.141 | 1.117 | 97.6% | 4.03 |
| N | 500 | 5 | 1.25 | zi | Linear ZIP | Gaussian BCF | 100/100 | 0.273 | 88.0% | 1.902 | 1.818 | 85.1% | 3.53 |
| N | 500 | 5 | 1.25 | zi | Linear ZIP | ZIP GLM | 100/100 | 0.244 | 94.0% | 0.698 | 0.682 | 94.6% | 2.18 |
| N | 500 | 5 | 1.25 | zi | Linear ZIP | ZINB GLM | 100/100 | 0.244 | 94.0% | 0.699 | 0.686 | 94.7% | 2.19 |
| N | 500 | 5 | 1.25 | zi | Linear ZIP | Causal forest | 100/100 | 0.270 | 96.0% | 2.139 | 2.132 | 71.2% | 2.26 |
| N | 500 | 5 | 1.25 | zi | Nonlinear ZIP | CountBCF | 100/100 | 0.301 | 90.0% | 1.537 | 1.471 | 97.3% | 4.56 |
| N | 500 | 5 | 1.25 | zi | Nonlinear ZIP | Gaussian BCF | 100/100 | 0.334 | 90.0% | 3.070 | 2.956 | 80.6% | 4.57 |
| N | 500 | 5 | 1.25 | zi | Nonlinear ZIP | ZIP GLM | 100/100 | 0.317 | 93.0% | 2.608 | 2.568 | 63.7% | 2.37 |
| N | 500 | 5 | 1.25 | zi | Nonlinear ZIP | ZINB GLM | 100/100 | 0.341 | 96.0% | 3.163 | 3.080 | 75.9% | 2.97 |
| N | 500 | 5 | 1.25 | zi | Nonlinear ZIP | Causal forest | 100/100 | 0.319 | 97.0% | 2.674 | 2.578 | 63.9% | 2.56 |
| N | 500 | 5 | 1.25 | zi | Linear ZINB | CountBCF | 100/100 | 0.392 | 94.0% | 1.705 | 1.661 | 97.1% | 5.85 |
| N | 500 | 5 | 1.25 | zi | Linear ZINB | Gaussian BCF | 100/100 | 0.437 | 82.0% | 3.547 | 3.291 | 83.8% | 4.79 |
| N | 500 | 5 | 1.25 | zi | Linear ZINB | ZIP GLM | 100/100 | 0.389 | 79.0% | 1.292 | 1.158 | 82.5% | 2.33 |
| N | 500 | 5 | 1.25 | zi | Linear ZINB | ZINB GLM | 99/100 | 0.407 | 94.9% | 1.205 | 1.128 | 94.5% | 3.58 |
| N | 500 | 5 | 1.25 | zi | Linear ZINB | Causal forest | 100/100 | 0.429 | 93.0% | 2.236 | 2.195 | 76.3% | 2.99 |
| N | 500 | 5 | 1.25 | zi | Nonlinear ZINB | CountBCF | 100/100 | 0.385 | 95.0% | 2.271 | 2.196 | 95.9% | 6.14 |
| N | 500 | 5 | 1.25 | zi | Nonlinear ZINB | Gaussian BCF | 100/100 | 0.423 | 90.0% | 4.334 | 4.096 | 82.4% | 5.63 |
| N | 500 | 5 | 1.25 | zi | Nonlinear ZINB | ZIP GLM | 100/100 | 0.423 | 82.0% | 2.766 | 2.711 | 62.1% | 2.54 |
| N | 500 | 5 | 1.25 | zi | Nonlinear ZINB | ZINB GLM | 95/100 | 0.507 | 96.8% | 3.873 | 3.514 | 83.5% | 4.77 |
| N | 500 | 5 | 1.25 | zi | Nonlinear ZINB | Causal forest | 100/100 | 0.385 | 97.0% | 2.767 | 2.706 | 69.2% | 3.13 |
| P | 250 | 50 | 1.25 | count | Linear Poisson | CountBCF | 100/100 | 0.441 | 90.0% | 1.984 | 1.942 | 95.8% | 7.32 |
| P | 250 | 50 | 1.25 | count | Linear Poisson | Gaussian BCF | 100/100 | 0.483 | 75.0% | 2.323 | 2.142 | 82.3% | 4.59 |
| P | 250 | 50 | 1.25 | count | Linear Poisson | Poisson GLM | 100/100 | 0.641 | 88.0% | 3.900 | 3.558 | 94.7% | 11.70 |
| P | 250 | 50 | 1.25 | count | Linear Poisson | NB GLM | 100/100 | 0.641 | 88.0% | 3.901 | 3.554 | 94.7% | 11.71 |
| P | 250 | 50 | 1.25 | count | Linear Poisson | Causal forest | 100/100 | 0.532 | 88.0% | 2.711 | 2.650 | 34.4% | 2.02 |
| P | 250 | 50 | 1.25 | count | Nonlinear Poisson | CountBCF | 100/100 | 0.380 | 96.0% | 2.523 | 2.259 | 97.7% | 8.15 |
| P | 250 | 50 | 1.25 | count | Nonlinear Poisson | Gaussian BCF | 100/100 | 0.515 | 78.0% | 3.653 | 3.401 | 83.2% | 6.43 |
| P | 250 | 50 | 1.25 | count | Nonlinear Poisson | Poisson GLM | 100/100 | 0.626 | 88.0% | 6.260 | 5.328 | 84.3% | 11.88 |
| P | 250 | 50 | 1.25 | count | Nonlinear Poisson | NB GLM | 100/100 | 0.631 | 89.0% | 6.269 | 5.308 | 85.6% | 12.29 |
| P | 250 | 50 | 1.25 | count | Nonlinear Poisson | Causal forest | 100/100 | 0.413 | 97.0% | 3.957 | 3.820 | 27.7% | 2.48 |
| P | 250 | 50 | 1.25 | count | Linear NB | CountBCF | 100/100 | 0.865 | 76.0% | 2.839 | 2.789 | 95.8% | 10.79 |
| P | 250 | 50 | 1.25 | count | Linear NB | Gaussian BCF | 100/100 | 0.882 | 63.0% | 4.145 | 3.912 | 84.7% | 7.84 |
| P | 250 | 50 | 1.25 | count | Linear NB | Poisson GLM | 100/100 | 1.637 | 72.0% | 9.936 | 7.327 | 75.0% | 14.53 |
| P | 250 | 50 | 1.25 | count | Linear NB | NB GLM | 100/100 | 1.556 | 85.0% | 9.717 | 7.394 | 82.9% | 18.11 |
| P | 250 | 50 | 1.25 | count | Linear NB | Causal forest | 100/100 | 0.863 | 82.0% | 2.941 | 2.871 | 41.2% | 2.89 |
| P | 250 | 50 | 1.25 | count | Nonlinear NB | CountBCF | 100/100 | 0.687 | 92.0% | 3.465 | 3.276 | 97.0% | 11.61 |
| P | 250 | 50 | 1.25 | count | Nonlinear NB | Gaussian BCF | 100/100 | 1.098 | 70.0% | 6.146 | 5.170 | 82.9% | 9.11 |
| P | 250 | 50 | 1.25 | count | Nonlinear NB | Poisson GLM | 100/100 | 2.397 | 64.0% | 13.668 | 9.483 | 67.7% | 14.91 |
| P | 250 | 50 | 1.25 | count | Nonlinear NB | NB GLM | 100/100 | 2.387 | 81.0% | 13.380 | 9.916 | 82.4% | 22.48 |
| P | 250 | 50 | 1.25 | count | Nonlinear NB | Causal forest | 100/100 | 0.797 | 97.0% | 4.119 | 3.983 | 36.7% | 3.48 |
| P | 250 | 50 | 1.25 | zi | Linear ZIP | CountBCF | 100/100 | 0.532 | 83.0% | 2.023 | 1.973 | 95.7% | 7.40 |
| P | 250 | 50 | 1.25 | zi | Linear ZIP | Gaussian BCF | 100/100 | 0.544 | 75.0% | 2.512 | 2.358 | 85.6% | 5.66 |
| P | 250 | 50 | 1.25 | zi | Linear ZIP | ZIP GLM | 1/100 | 1.798 | 100.0% | 5.615 | 5.615 | 100.0% | 25.72 |
| P | 250 | 50 | 1.25 | zi | Linear ZIP | ZINB GLM | 1/100 | 1.799 | 100.0% | 5.489 | 5.489 | 100.0% | 25.92 |
| P | 250 | 50 | 1.25 | zi | Linear ZIP | Causal forest | 100/100 | 0.699 | 77.0% | 2.761 | 2.717 | 33.9% | 2.24 |
| P | 250 | 50 | 1.25 | zi | Nonlinear ZIP | CountBCF | 100/100 | 0.431 | 96.0% | 2.379 | 2.210 | 97.9% | 8.29 |
| P | 250 | 50 | 1.25 | zi | Nonlinear ZIP | Gaussian BCF | 100/100 | 0.572 | 82.0% | 3.746 | 3.612 | 83.6% | 7.59 |
| P | 250 | 50 | 1.25 | zi | Nonlinear ZIP | ZIP GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 50 | 1.25 | zi | Nonlinear ZIP | ZINB GLM | 2/100 | 3.254 | 100.0% | 13.453 | 13.453 | 94.0% | 42.57 |
| P | 250 | 50 | 1.25 | zi | Nonlinear ZIP | Causal forest | 100/100 | 0.509 | 97.0% | 3.415 | 3.322 | 30.2% | 2.56 |
| P | 250 | 50 | 1.25 | zi | Linear ZINB | CountBCF | 100/100 | 0.741 | 84.0% | 2.668 | 2.589 | 95.8% | 10.47 |
| P | 250 | 50 | 1.25 | zi | Linear ZINB | Gaussian BCF | 100/100 | 0.872 | 67.0% | 4.223 | 3.766 | 85.0% | 7.82 |
| P | 250 | 50 | 1.25 | zi | Linear ZINB | ZIP GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 50 | 1.25 | zi | Linear ZINB | ZINB GLM | 2/100 | 7.183 | 50.0% | 21.958 | 21.958 | 95.4% | 66.74 |
| P | 250 | 50 | 1.25 | zi | Linear ZINB | Causal forest | 100/100 | 0.803 | 88.0% | 2.906 | 2.912 | 41.1% | 2.91 |
| P | 250 | 50 | 1.25 | zi | Nonlinear ZINB | CountBCF | 100/100 | 0.620 | 96.0% | 2.933 | 2.780 | 97.4% | 10.53 |
| P | 250 | 50 | 1.25 | zi | Nonlinear ZINB | Gaussian BCF | 100/100 | 0.905 | 80.0% | 5.863 | 5.206 | 81.7% | 8.46 |
| P | 250 | 50 | 1.25 | zi | Nonlinear ZINB | ZIP GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 50 | 1.25 | zi | Nonlinear ZINB | ZINB GLM | 4/100 | 67.851 | 75.0% | 296.479 | 47.052 | 94.0% | 250.12 |
| P | 250 | 50 | 1.25 | zi | Nonlinear ZINB | Causal forest | 100/100 | 0.674 | 97.0% | 3.528 | 3.355 | 39.1% | 3.19 |
| P | 250 | 250 | 1.25 | count | Linear Poisson | CountBCF | 100/100 | 0.617 | 82.0% | 2.296 | 2.260 | 93.7% | 7.82 |
| P | 250 | 250 | 1.25 | count | Linear Poisson | Gaussian BCF | 100/100 | 0.552 | 65.0% | 2.523 | 2.267 | 78.1% | 4.64 |
| P | 250 | 250 | 1.25 | count | Linear Poisson | Poisson GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | count | Linear Poisson | NB GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | count | Linear Poisson | Causal forest | 100/100 | 1.064 | 37.0% | 3.080 | 3.038 | 21.1% | 1.92 |
| P | 250 | 250 | 1.25 | count | Nonlinear Poisson | CountBCF | 100/100 | 0.416 | 97.0% | 2.651 | 2.462 | 97.5% | 8.73 |
| P | 250 | 250 | 1.25 | count | Nonlinear Poisson | Gaussian BCF | 100/100 | 0.600 | 75.0% | 3.878 | 3.642 | 80.3% | 6.84 |
| P | 250 | 250 | 1.25 | count | Nonlinear Poisson | Poisson GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | count | Nonlinear Poisson | NB GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | count | Nonlinear Poisson | Causal forest | 100/100 | 0.771 | 87.0% | 4.239 | 4.061 | 17.5% | 2.27 |
| P | 250 | 250 | 1.25 | count | Linear NB | CountBCF | 100/100 | 1.011 | 67.0% | 3.147 | 3.106 | 93.8% | 11.24 |
| P | 250 | 250 | 1.25 | count | Linear NB | Gaussian BCF | 100/100 | 1.060 | 54.0% | 4.433 | 4.230 | 81.8% | 8.27 |
| P | 250 | 250 | 1.25 | count | Linear NB | Poisson GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | count | Linear NB | NB GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | count | Linear NB | Causal forest | 100/100 | 1.327 | 60.0% | 3.232 | 3.143 | 29.0% | 2.78 |
| P | 250 | 250 | 1.25 | count | Nonlinear NB | CountBCF | 100/100 | 0.723 | 89.0% | 3.696 | 3.417 | 96.2% | 11.99 |
| P | 250 | 250 | 1.25 | count | Nonlinear NB | Gaussian BCF | 100/100 | 1.353 | 58.0% | 6.520 | 5.655 | 80.5% | 9.57 |
| P | 250 | 250 | 1.25 | count | Nonlinear NB | Poisson GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | count | Nonlinear NB | NB GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | count | Nonlinear NB | Causal forest | 100/100 | 1.104 | 90.0% | 4.348 | 4.245 | 25.4% | 3.24 |
| P | 250 | 250 | 1.25 | zi | Linear ZIP | CountBCF | 100/100 | 0.709 | 68.0% | 2.256 | 2.180 | 93.9% | 8.04 |
| P | 250 | 250 | 1.25 | zi | Linear ZIP | Gaussian BCF | 100/100 | 0.638 | 67.0% | 2.702 | 2.530 | 83.0% | 5.99 |
| P | 250 | 250 | 1.25 | zi | Linear ZIP | ZIP GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | zi | Linear ZIP | ZINB GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | zi | Linear ZIP | Causal forest | 100/100 | 1.150 | 34.0% | 3.101 | 3.059 | 21.2% | 2.08 |
| P | 250 | 250 | 1.25 | zi | Nonlinear ZIP | CountBCF | 100/100 | 0.459 | 96.0% | 2.497 | 2.300 | 98.0% | 8.93 |
| P | 250 | 250 | 1.25 | zi | Nonlinear ZIP | Gaussian BCF | 100/100 | 0.659 | 68.0% | 4.197 | 3.973 | 80.2% | 7.93 |
| P | 250 | 250 | 1.25 | zi | Nonlinear ZIP | ZIP GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | zi | Nonlinear ZIP | ZINB GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | zi | Nonlinear ZIP | Causal forest | 100/100 | 0.781 | 84.0% | 3.628 | 3.477 | 20.4% | 2.35 |
| P | 250 | 250 | 1.25 | zi | Linear ZINB | CountBCF | 100/100 | 0.915 | 71.0% | 2.878 | 2.776 | 94.4% | 11.21 |
| P | 250 | 250 | 1.25 | zi | Linear ZINB | Gaussian BCF | 100/100 | 1.060 | 56.0% | 4.708 | 4.300 | 81.5% | 8.21 |
| P | 250 | 250 | 1.25 | zi | Linear ZINB | ZIP GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | zi | Linear ZINB | ZINB GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | zi | Linear ZINB | Causal forest | 100/100 | 1.172 | 69.0% | 3.149 | 3.092 | 29.6% | 2.74 |
| P | 250 | 250 | 1.25 | zi | Nonlinear ZINB | CountBCF | 100/100 | 0.634 | 95.0% | 3.089 | 2.915 | 97.0% | 11.35 |
| P | 250 | 250 | 1.25 | zi | Nonlinear ZINB | Gaussian BCF | 100/100 | 1.121 | 63.0% | 6.287 | 5.852 | 80.3% | 8.98 |
| P | 250 | 250 | 1.25 | zi | Nonlinear ZINB | ZIP GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | zi | Nonlinear ZINB | ZINB GLM | 0/100 | -- | -- | -- | -- | -- | -- |
| P | 250 | 250 | 1.25 | zi | Nonlinear ZINB | Causal forest | 100/100 | 0.872 | 91.0% | 3.675 | 3.588 | 29.5% | 2.98 |
| ATE | 250 | 5 | 0.50 | count | Linear Poisson | CountBCF | 100/100 | 0.276 | 96.0% | 1.187 | 1.157 | 97.2% | 4.30 |
| ATE | 250 | 5 | 0.50 | count | Linear Poisson | Gaussian BCF | 100/100 | 0.329 | 88.0% | 1.669 | 1.538 | 87.9% | 3.64 |
| ATE | 250 | 5 | 0.50 | count | Linear Poisson | Poisson GLM | 100/100 | 0.266 | 95.0% | 0.779 | 0.751 | 94.3% | 2.43 |
| ATE | 250 | 5 | 0.50 | count | Linear Poisson | NB GLM | 100/100 | 0.267 | 94.0% | 0.779 | 0.754 | 94.4% | 2.45 |
| ATE | 250 | 5 | 0.50 | count | Linear Poisson | Causal forest | 100/100 | 0.324 | 95.0% | 2.011 | 1.943 | 64.8% | 2.13 |
| ATE | 250 | 5 | 0.50 | count | Nonlinear Poisson | CountBCF | 100/100 | 0.276 | 96.0% | 1.680 | 1.503 | 96.6% | 4.80 |
| ATE | 250 | 5 | 0.50 | count | Nonlinear Poisson | Gaussian BCF | 100/100 | 0.377 | 86.0% | 2.506 | 2.265 | 85.0% | 4.50 |
| ATE | 250 | 5 | 0.50 | count | Nonlinear Poisson | Poisson GLM | 100/100 | 0.343 | 85.0% | 2.632 | 2.478 | 60.7% | 2.41 |
| ATE | 250 | 5 | 0.50 | count | Nonlinear Poisson | NB GLM | 100/100 | 0.373 | 95.0% | 3.084 | 2.814 | 79.9% | 3.35 |
| ATE | 250 | 5 | 0.50 | count | Nonlinear Poisson | Causal forest | 100/100 | 0.304 | 99.0% | 2.891 | 2.772 | 59.8% | 2.47 |
| ATE | 250 | 5 | 0.50 | count | Linear NB | CountBCF | 100/100 | 0.582 | 89.0% | 1.726 | 1.663 | 96.8% | 6.25 |
| ATE | 250 | 5 | 0.50 | count | Linear NB | Gaussian BCF | 100/100 | 0.632 | 77.0% | 2.867 | 2.459 | 87.2% | 5.26 |
| ATE | 250 | 5 | 0.50 | count | Linear NB | Poisson GLM | 100/100 | 0.588 | 58.0% | 1.700 | 1.527 | 69.5% | 2.45 |
| ATE | 250 | 5 | 0.50 | count | Linear NB | NB GLM | 100/100 | 0.589 | 91.0% | 1.523 | 1.404 | 93.3% | 4.32 |
| ATE | 250 | 5 | 0.50 | count | Linear NB | Causal forest | 100/100 | 0.599 | 92.0% | 2.123 | 2.093 | 71.6% | 3.01 |
| ATE | 250 | 5 | 0.50 | count | Nonlinear NB | CountBCF | 100/100 | 0.558 | 94.0% | 2.483 | 2.301 | 95.8% | 6.88 |
| ATE | 250 | 5 | 0.50 | count | Nonlinear NB | Gaussian BCF | 100/100 | 0.685 | 79.0% | 3.939 | 3.627 | 87.1% | 6.18 |
| ATE | 250 | 5 | 0.50 | count | Nonlinear NB | Poisson GLM | 100/100 | 0.616 | 55.0% | 3.085 | 2.926 | 51.3% | 2.43 |
| ATE | 250 | 5 | 0.50 | count | Nonlinear NB | NB GLM | 100/100 | 0.668 | 92.0% | 3.886 | 3.416 | 84.9% | 5.06 |
| ATE | 250 | 5 | 0.50 | count | Nonlinear NB | Causal forest | 100/100 | 0.599 | 94.0% | 3.002 | 2.856 | 67.6% | 3.37 |
| ATE | 250 | 5 | 0.50 | zi | Linear ZIP | CountBCF | 100/100 | 0.375 | 86.0% | 1.241 | 1.171 | 96.8% | 4.24 |
| ATE | 250 | 5 | 0.50 | zi | Linear ZIP | Gaussian BCF | 100/100 | 0.423 | 81.0% | 1.715 | 1.627 | 88.5% | 3.91 |
| ATE | 250 | 5 | 0.50 | zi | Linear ZIP | ZIP GLM | 100/100 | 0.377 | 92.0% | 0.946 | 0.911 | 95.6% | 3.00 |
| ATE | 250 | 5 | 0.50 | zi | Linear ZIP | ZINB GLM | 100/100 | 0.376 | 91.0% | 0.945 | 0.900 | 95.6% | 3.02 |
| ATE | 250 | 5 | 0.50 | zi | Linear ZIP | Causal forest | 100/100 | 0.419 | 89.0% | 1.950 | 1.892 | 67.1% | 2.20 |
| ATE | 250 | 5 | 0.50 | zi | Nonlinear ZIP | CountBCF | 100/100 | 0.375 | 94.0% | 1.656 | 1.504 | 95.6% | 4.59 |
| ATE | 250 | 5 | 0.50 | zi | Nonlinear ZIP | Gaussian BCF | 100/100 | 0.427 | 89.0% | 2.489 | 2.324 | 87.4% | 4.66 |
| ATE | 250 | 5 | 0.50 | zi | Nonlinear ZIP | ZIP GLM | 100/100 | 0.387 | 88.0% | 2.177 | 2.011 | 77.4% | 3.10 |
| ATE | 250 | 5 | 0.50 | zi | Nonlinear ZIP | ZINB GLM | 96/100 | 0.400 | 95.8% | 2.493 | 2.281 | 85.1% | 3.87 |
| ATE | 250 | 5 | 0.50 | zi | Nonlinear ZIP | Causal forest | 100/100 | 0.384 | 97.0% | 2.306 | 2.209 | 65.4% | 2.43 |
| ATE | 250 | 5 | 0.50 | zi | Linear ZINB | CountBCF | 100/100 | 0.532 | 93.0% | 1.700 | 1.654 | 95.9% | 5.94 |
| ATE | 250 | 5 | 0.50 | zi | Linear ZINB | Gaussian BCF | 100/100 | 0.578 | 83.0% | 2.782 | 2.472 | 87.2% | 4.90 |
| ATE | 250 | 5 | 0.50 | zi | Linear ZINB | ZIP GLM | 100/100 | 0.533 | 81.0% | 1.616 | 1.489 | 84.4% | 3.16 |
| ATE | 250 | 5 | 0.50 | zi | Linear ZINB | ZINB GLM | 91/100 | 0.564 | 91.2% | 1.630 | 1.503 | 94.2% | 4.82 |
| ATE | 250 | 5 | 0.50 | zi | Linear ZINB | Causal forest | 100/100 | 0.580 | 91.0% | 2.036 | 1.997 | 72.2% | 2.89 |
| ATE | 250 | 5 | 0.50 | zi | Nonlinear ZINB | CountBCF | 100/100 | 0.486 | 96.0% | 2.038 | 1.921 | 95.6% | 6.14 |
| ATE | 250 | 5 | 0.50 | zi | Nonlinear ZINB | Gaussian BCF | 100/100 | 0.735 | 90.0% | 3.461 | 2.861 | 87.8% | 5.32 |
| ATE | 250 | 5 | 0.50 | zi | Nonlinear ZINB | ZIP GLM | 100/100 | 0.489 | 93.0% | 2.447 | 2.310 | 76.3% | 3.38 |
| ATE | 250 | 5 | 0.50 | zi | Nonlinear ZINB | ZINB GLM | 77/100 | 0.581 | 97.4% | 3.137 | 2.690 | 92.4% | 6.34 |
| ATE | 250 | 5 | 0.50 | zi | Nonlinear ZINB | Causal forest | 100/100 | 0.504 | 96.0% | 2.372 | 2.242 | 73.5% | 3.06 |
| ATE | 250 | 5 | 2.50 | count | Linear Poisson | CountBCF | 100/100 | 0.309 | 99.0% | 1.477 | 1.411 | 98.5% | 5.74 |
| ATE | 250 | 5 | 2.50 | count | Linear Poisson | Gaussian BCF | 100/100 | 0.370 | 89.0% | 2.144 | 2.013 | 86.9% | 4.45 |
| ATE | 250 | 5 | 2.50 | count | Linear Poisson | Poisson GLM | 100/100 | 0.281 | 98.0% | 0.819 | 0.804 | 96.1% | 2.70 |
| ATE | 250 | 5 | 2.50 | count | Linear Poisson | NB GLM | 100/100 | 0.283 | 98.0% | 0.820 | 0.803 | 96.1% | 2.71 |
| ATE | 250 | 5 | 2.50 | count | Linear Poisson | Causal forest | 100/100 | 0.337 | 100.0% | 3.002 | 2.935 | 58.3% | 2.77 |
| ATE | 250 | 5 | 2.50 | count | Nonlinear Poisson | CountBCF | 100/100 | 0.356 | 94.0% | 2.229 | 1.947 | 96.9% | 6.35 |
| ATE | 250 | 5 | 2.50 | count | Nonlinear Poisson | Gaussian BCF | 100/100 | 0.496 | 79.0% | 3.777 | 3.499 | 80.3% | 5.68 |
| ATE | 250 | 5 | 2.50 | count | Nonlinear Poisson | Poisson GLM | 100/100 | 0.447 | 79.0% | 4.176 | 4.034 | 43.8% | 2.67 |
| ATE | 250 | 5 | 2.50 | count | Nonlinear Poisson | NB GLM | 100/100 | 0.482 | 92.0% | 5.053 | 4.673 | 69.0% | 4.11 |
| ATE | 250 | 5 | 2.50 | count | Nonlinear Poisson | Causal forest | 100/100 | 0.414 | 99.0% | 4.636 | 4.395 | 50.1% | 3.47 |
| ATE | 250 | 5 | 2.50 | count | Linear NB | CountBCF | 100/100 | 0.636 | 96.0% | 2.521 | 2.365 | 97.6% | 9.07 |
| ATE | 250 | 5 | 2.50 | count | Linear NB | Gaussian BCF | 100/100 | 0.695 | 87.0% | 4.437 | 4.088 | 86.1% | 7.31 |
| ATE | 250 | 5 | 2.50 | count | Linear NB | Poisson GLM | 100/100 | 0.606 | 64.0% | 2.106 | 1.930 | 63.9% | 2.71 |
| ATE | 250 | 5 | 2.50 | count | Linear NB | NB GLM | 100/100 | 0.604 | 94.0% | 1.834 | 1.728 | 93.1% | 5.33 |
| ATE | 250 | 5 | 2.50 | count | Linear NB | Causal forest | 100/100 | 0.642 | 97.0% | 3.225 | 3.188 | 67.8% | 4.05 |
| ATE | 250 | 5 | 2.50 | count | Nonlinear NB | CountBCF | 100/100 | 0.678 | 95.0% | 3.750 | 3.610 | 95.0% | 9.63 |
| ATE | 250 | 5 | 2.50 | count | Nonlinear NB | Gaussian BCF | 100/100 | 0.921 | 77.0% | 7.055 | 6.029 | 81.1% | 8.19 |
| ATE | 250 | 5 | 2.50 | count | Nonlinear NB | Poisson GLM | 100/100 | 0.834 | 54.0% | 4.744 | 4.389 | 40.4% | 2.70 |
| ATE | 250 | 5 | 2.50 | count | Nonlinear NB | NB GLM | 100/100 | 0.885 | 92.0% | 5.944 | 5.316 | 78.4% | 6.35 |
| ATE | 250 | 5 | 2.50 | count | Nonlinear NB | Causal forest | 100/100 | 0.764 | 96.0% | 4.825 | 4.585 | 59.7% | 4.94 |
| ATE | 250 | 5 | 2.50 | zi | Linear ZIP | CountBCF | 100/100 | 0.401 | 96.0% | 1.710 | 1.617 | 98.1% | 6.22 |
| ATE | 250 | 5 | 2.50 | zi | Linear ZIP | Gaussian BCF | 100/100 | 0.565 | 83.0% | 2.896 | 2.482 | 86.7% | 5.43 |
| ATE | 250 | 5 | 2.50 | zi | Linear ZIP | ZIP GLM | 100/100 | 0.409 | 95.0% | 1.176 | 1.038 | 95.9% | 3.61 |
| ATE | 250 | 5 | 2.50 | zi | Linear ZIP | ZINB GLM | 100/100 | 0.409 | 94.0% | 1.176 | 1.027 | 95.9% | 3.62 |
| ATE | 250 | 5 | 2.50 | zi | Linear ZIP | Causal forest | 100/100 | 0.452 | 99.0% | 3.179 | 3.099 | 62.8% | 3.22 |
| ATE | 250 | 5 | 2.50 | zi | Nonlinear ZIP | CountBCF | 100/100 | 0.457 | 96.0% | 2.656 | 2.424 | 96.8% | 7.03 |
| ATE | 250 | 5 | 2.50 | zi | Nonlinear ZIP | Gaussian BCF | 100/100 | 0.597 | 85.0% | 4.793 | 4.469 | 80.3% | 6.90 |
| ATE | 250 | 5 | 2.50 | zi | Nonlinear ZIP | ZIP GLM | 100/100 | 0.473 | 92.0% | 3.821 | 3.647 | 67.2% | 3.95 |
| ATE | 250 | 5 | 2.50 | zi | Nonlinear ZIP | ZINB GLM | 100/100 | 0.506 | 98.0% | 4.601 | 4.138 | 79.7% | 5.16 |
| ATE | 250 | 5 | 2.50 | zi | Nonlinear ZIP | Causal forest | 100/100 | 0.478 | 100.0% | 4.161 | 4.002 | 54.9% | 3.83 |
| ATE | 250 | 5 | 2.50 | zi | Linear ZINB | CountBCF | 100/100 | 0.740 | 92.0% | 2.635 | 2.523 | 97.3% | 9.59 |
| ATE | 250 | 5 | 2.50 | zi | Linear ZINB | Gaussian BCF | 100/100 | 0.758 | 84.0% | 5.025 | 4.501 | 83.9% | 7.35 |
| ATE | 250 | 5 | 2.50 | zi | Linear ZINB | ZIP GLM | 100/100 | 0.650 | 78.0% | 2.236 | 2.082 | 81.6% | 3.80 |
| ATE | 250 | 5 | 2.50 | zi | Linear ZINB | ZINB GLM | 94/100 | 0.677 | 93.6% | 2.080 | 1.909 | 94.7% | 6.11 |
| ATE | 250 | 5 | 2.50 | zi | Linear ZINB | Causal forest | 100/100 | 0.711 | 95.0% | 3.365 | 3.321 | 67.9% | 4.30 |
| ATE | 250 | 5 | 2.50 | zi | Nonlinear ZINB | CountBCF | 100/100 | 0.679 | 96.0% | 3.518 | 3.273 | 95.8% | 10.19 |
| ATE | 250 | 5 | 2.50 | zi | Nonlinear ZINB | Gaussian BCF | 100/100 | 0.957 | 82.0% | 7.324 | 6.460 | 80.6% | 8.24 |
| ATE | 250 | 5 | 2.50 | zi | Nonlinear ZINB | ZIP GLM | 100/100 | 0.771 | 86.0% | 4.407 | 3.845 | 64.6% | 4.28 |
| ATE | 250 | 5 | 2.50 | zi | Nonlinear ZINB | ZINB GLM | 83/100 | 0.948 | 94.0% | 5.828 | 4.778 | 85.1% | 8.08 |
| ATE | 250 | 5 | 2.50 | zi | Nonlinear ZINB | Causal forest | 100/100 | 0.721 | 99.0% | 4.303 | 4.092 | 60.5% | 4.82 |
