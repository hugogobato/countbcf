# countbcf 1.0.2

Gaussian BCF now supports `bcf_binary(return_trees = FALSE)` to retain training
coefficient draws without forest histories or their text/binary serializations.
The default remains `TRUE` for prediction at new covariates. `mu_post` and
`tau_post` are returned in the original input row order and response units;
only `mu_post` includes the response mean. Gaussian simulation runners use
these coefficient draws directly. Fixed-seed regression checks compare the
compact result with retained-forest predictions and verify identical fitted
means, residual scales and sampler RNG states.

# countbcf 1.0.1

The shared count-model leaf kernel now removes the exponential scaling from
`R::bessel_k(x, nu, 2)` before calculating its log normalizing integral.
The missing subtraction of `x` previously inflated one branch of that integral
by `x`, creating a discontinuity at absolute order 50. This affected tree
Metropolis probabilities and Gamma/inverse-Gamma mixture weights in Poisson,
negative-binomial, ZIP and ZINB fits. Posterior outputs and CountBCF simulation
results produced with the previous kernel require recomputation.

ZIP/ZINB now count zero observations starting at zero. The previous count
omitted the final zero from latent assignments and could access outside the
data vector when no zeros were present. Constant count outcomes also receive
a positive Gaussian working scale, which is unused by the scalar count
likelihood but needed by the setup code.

`tests/check_count_kernels.R` compares the integral with independent numerical
quadrature, checks both sides of the order-50 boundary and the posterior
mixture weights, and exercises no-zero, one-zero and all-zero ZI data.
`tests/check_prediction_rows.R` verifies that prediction-only rows preserve
the fitted chain and reproduce training-row coefficients.

The age-30/70 analysis supports four independent chains and checks baseline
rates, log rate ratios, overall effects and dispersion as well as the sex-
specific profile contrasts. The applied runner processes one endpoint/dose
contrast at a time and records compact chain diagnostics. Resource guards and
the offline simulation runner bound memory, cap native threads and preserve
completed simulation seeds with strict source/environment identities.
