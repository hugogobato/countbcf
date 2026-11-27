# Count-kernel correction and numerical validation

The GIG integral used by both the tree Metropolis calculation and leaf mixture
weights is

`log Z(lambda,chi,psi) = log(2) - lambda/2*log(psi/chi) + log K_|lambda|(sqrt(chi*psi))`.

For absolute order below 50, the implementation called
`R::bessel_k(beta, abs(lambda), 2)` and used its logarithm without subtracting
`beta`. The R function returns `exp(beta)*K(beta)` when scaled. Thus this
branch inflated the log integral by `beta`, whereas the order-at-least-50
asymptotic branch used the unscaled value. The correction removes `beta`.
This restores the stated target; it does not alter the prior or estimand.
The scaling convention is documented in the
[R Bessel manual](https://stat.ethz.ch/R-manual/R-patched/library/base/html/Bessel.html).

For `chi=500`, `psi=600`, the old error is `sqrt(chi*psi)=547.7225575`.
At order 49.99, the old value was approximately -4.513686 instead of
-552.236244. At order 50, the asymptotic branch was already approximately
-552.236244. The induced discontinuity could dominate a tree's likelihood
ratio or its leaf mixture probability. Historical CountBCF outputs therefore
need recomputation; adding iterations to those chains is insufficient.

`tests/check_count_kernels.R` independently integrates the unnormalized density
in log coordinates, without using Bessel functions. Its 108 general-case
combinations span positive/negative orders, both sides of 50, and small/large
arguments. On the corrected build, maximum absolute log-integral error was
6.43e-11. The script also checks Gamma/inverse-Gamma boundary cases and leaf
marginal likelihoods and mixture probabilities against numerical integration.

Both count samplers now initialize the number of zero observations to zero.
The old value of -1 omitted the last zero and could cause out-of-bounds access
when no zeros were present. ZIP/ZINB regression checks cover no, one and all
zero outcomes in both count backends. Count-BART's irrelevant Gaussian working
inputs are specified explicitly for the constant-outcome fixtures.

Prediction-only row tests verify identical fitted draws with/without extra
prediction rows for Poisson/NB and every propensity placement, and exact
agreement with training-row coefficients. These tests address implementation
correctness; independent long-chain diagnostics are still required for each
reported posterior quantity.
