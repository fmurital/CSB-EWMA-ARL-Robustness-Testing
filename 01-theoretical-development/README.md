# Theoretical development

For independent Bernoulli streams with common p0, the standardized cumulative statistic W_t has mean zero, variance one, and Cov(W_s,W_t)=sqrt(min(s,t)/max(s,t)). For r_t=lambda W_t+(1-lambda)r_(t-1), the finite-time variance is lambda² times the weighted double covariance sum. It converges to one by dominated convergence using the summable geometric weights. These statements concern moments, not identical first-passage distributions for every k.

The September/October 2025 derivations and January 2026 asymptotic proof precede the dissertation. The intermediate product simplification in the October draft is not used in the final triangular-sum formula. Internal collaborative drafts are not included here; the public derivation is [available here](https://arxiv.org/pdf/2601.09968). The [package variance implementation](https://github.com/fmurital/csbewma_R_package/blob/main/R/variance.R) includes the September 2026 first-time-point fix.
