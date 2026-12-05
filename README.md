# CSB-EWMA calibration and ARL robustness

Research archive for the cumulative standardized binomial EWMA chart. The original scripts and their paths are preserved. The numbered folders document distinct research stages; a missing result is not represented as a completed experiment.

| Stage | Content |
|---|---|
| [01-theoretical-development](01-theoretical-development/) | Exact covariance and variance, derivation chronology |
| [02-historical-prototypes](02-historical-prototypes/) | Earlier experimental R scripts, not the final chart |
| [03-original-calibration](03-original-calibration/) | Calibration specification and source status |
| [04-ARL1-robustness](04-ARL1-robustness/) | Archived February 2026 implementation |
| [05-horizon-sensitivity](05-horizon-sensitivity/) | Restricted run-length interpretation and output status |

## Published simulation formulation

The February 2026 robustness script uses constant limits ±L, 10 streams, p0=0.5, 50,000 replications per cell, and a maximum of 1,000 time points. Its mean is a restricted run-length mean, E[min(T,1000)]. The 370/500 labels identify calibration targets, not independent calibration of the adaptive chart. See the stage notes for scope.

## Reproduction

Existing entry point: [CSB-EWMA ARL₁ Robustness Testing.R](CSB-EWMA%20ARL%E2%82%81%20Robustness%20Testing.R). Install its R dependencies (doParallel, foreach, dplyr, ggplot2, tidyr). Running this script runs a substantial Monte Carlo study; existing historical outputs are not overwritten as part of this reorganisation.

Related repositories: [csbewma package](https://github.com/fmurital/csbewma_R_package), [post-hoc study](https://github.com/fmurital/Sequential-Exact-Binomial-Tests-SEBT-), [water-quality application](https://github.com/fmurital/Development-of-a-Real-Time-Multi-Stream-Water-Quality-Monitoring-System).
