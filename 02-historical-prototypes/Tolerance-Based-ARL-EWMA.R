# --- EWMA Run-Length Simulation ---
simulate_run_length <- function(lambda = 0.2, L = 3, mu = 0, sigma = 1,
                                mu1 = 0, max_steps = 1e6) {
  # Returns number of observations until EWMA leaves control limits
  z <- mu     # start in control
  for (t in 1:max_steps) {
    x <- rnorm(1, mean = mu1, sd = sigma)   # sample (mu1 != mu => shift)
    z <- lambda * x + (1 - lambda) * z
    if (abs(z - mu) > L * sigma * sqrt(lambda / (2 - lambda))) { # Note, this is using stead-state limits
      return(t)
    }
  }
  return(max_steps)
}

# --- Sequential Monte Carlo Estimator ---
estimate_arl_sequential <- function(sim_fun,
                                    rel_tol = 0.01,  # 1% relative precision
                                    abs_tol = 0,
                                    batch = 1000,
                                    alpha = 0.05,
                                    max_B = 1e6,
                                    verbose = TRUE) {

  z <- qnorm(1 - alpha/2)
  B <- 0; sumN <- 0; sumN2 <- 0

  repeat {
    Ns <- replicate(batch, sim_fun())
    B <- B + batch
    sumN  <- sumN  + sum(Ns)
    sumN2 <- sumN2 + sum(Ns^2)
    meanN <- sumN / B
    varN  <- (sumN2 - B * meanN^2) / (B - 1)
    se    <- sqrt(varN / B)
    halfwidth <- z * se
    rel_half  <- halfwidth / meanN

    if (verbose)
      cat(sprintf("B=%d  mean=%.2f  halfwidth=%.2f  (%.2f%%)\n",
                  B, meanN, halfwidth, 100*rel_half))

    if (halfwidth <= abs_tol || rel_half <= rel_tol || B >= max_B)
      break
  }
  list(ARL_hat = meanN, se = se, halfwidth = halfwidth,
       rel_half = rel_half, B = B)
}

## Set Seed & Run ##

set.seed(123)

res <- estimate_arl_sequential(
  sim_fun = function() simulate_run_length(lambda = 0.2, L = 3),
  rel_tol = 0.01,   # stop when CI within 1% of mean
  batch   = 1000
)

print(res)
