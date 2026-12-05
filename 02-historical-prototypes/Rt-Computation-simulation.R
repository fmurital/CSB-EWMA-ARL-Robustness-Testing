# Function to compute exact E[r_t]
exact_E_rt <- function(t, lambda, k, p0) {
  sum_val <- 0
  for (j in 1:t) {
    term <- j * (1 - lambda)^(t - j)
    sum_val <- sum_val + term
  }
  E_rt <- lambda * k * p0 * sum_val
  return(E_rt)
}

# Function to compute exact Var(r_t) with covariance correction
exact_Var_rt <- function(t, lambda, k, p0) {
  # First sum: sum_{j=1}^{t} j (1-lambda)^{2(t-j)}
  sum1 <- 0
  for (j in 1:t) {
    exponent <- 2 * (t - j)
    term <- j * (1 - lambda)^exponent
    sum1 <- sum1 + term
  }
  
  # Second sum: 2 * sum_{i=1}^{t-1} sum_{j=i+1}^{t} i (1-lambda)^{2t - i - j}
  sum2 <- 0
  for (i in 1:(t-1)) {
    for (j in (i+1):t) {
      exponent <- 2*t - i - j
      term <- i * (1 - lambda)^exponent
      sum2 <- sum2 + term
    }
  }
  sum2 <- 2 * sum2
  
  total_sum <- sum1 + sum2
  var_rt <- (lambda^2) * k * p0 * (1 - p0) * total_sum
  return(var_rt)
}

# Simulation function for r_t
simulate_rt <- function(t, lambda, k, p0, N) {
  r_t_sim <- numeric(N)
  for (run in 1:N) {
    # Generate C_j for j=1 to t
    C_j <- rbinom(t, size = k, prob = p0)
    # Compute Q_j = cumulative sum of C_j
    Q_j <- cumsum(C_j)
    # Compute r_t using expanded form
    r_t <- 0
    for (j in 1:t) {
      r_t <- r_t + lambda * (1 - lambda)^(t - j) * Q_j[j]
    }
    r_t_sim[run] <- r_t
  }
  return(r_t_sim)
}

# Main execution
# Parameters
k <- 5
p0 <- 0.5
lambda <- 0.05
t <- 100
N <- 10000

# Compute exact values
E_exact <- exact_E_rt(t, lambda, k, p0)
Var_exact <- exact_Var_rt(t, lambda, k, p0)

# Simulate
set.seed(123)
r_t_sim <- simulate_rt(t, lambda, k, p0, N)
E_sim <- mean(r_t_sim)
Var_sim <- var(r_t_sim)

# Output results
cat("Parameters: k =", k, "p0 =", p0, "lambda =", lambda, "t =", t, "\n")
cat("Exact E[r_t]:", E_exact, "\n")
cat("Simulated E[r_t]:", E_sim, "\n")
cat("Difference (E):", abs(E_exact - E_sim), "\n\n")

cat("Exact Var(r_t):", Var_exact, "\n")
cat("Simulated Var(r_t):", Var_sim, "\n")
cat("Difference (Var):", abs(Var_exact - Var_sim), "\n")

# For additional validation, let's also compute for a small t (e.g., t=3)
t_small <- 3
cat("\n=== Validation for small t =", t_small, "===\n")
E_exact_small <- exact_E_rt(t_small, lambda, k, p0)
Var_exact_small <- exact_Var_rt(t_small, lambda, k, p0)

set.seed(123)
r_t_sim_small <- simulate_rt(t_small, lambda, k, p0, N)
E_sim_small <- mean(r_t_sim_small)
Var_sim_small <- var(r_t_sim_small)

cat("Exact E[r_t] (t=3):", E_exact_small, "\n")
cat("Simulated E[r_t] (t=3):", E_sim_small, "\n")
cat("Difference (E, t=3):", abs(E_exact_small - E_sim_small), "\n\n")

cat("Exact Var(r_t) (t=3):", Var_exact_small, "\n")
cat("Simulated Var(r_t) (t=3):", Var_sim_small, "\n")
cat("Difference (Var, t=3):", abs(Var_exact_small - Var_sim_small), "\n")


#### Need to test what happens when t is not large enough to reach steady state and see what values of t start covergiong to steady state

# Test for various t values
t_values <- c(5, 10, 20, 50, 100, 200)
results <- data.frame(t = integer(), E_exact = numeric(), E_sim = numeric(), Var_exact = numeric(), Var_sim = numeric())
for (t_val in t_values) {
  E_exact_val <- exact_E_rt(t_val, lambda, k, p0)
  Var_exact_val <- exact_Var_rt(t_val, lambda, k, p0)
  
  set.seed(123)
  r_t_sim_val <- simulate_rt(t_val, lambda, k, p0, N)
  E_sim_val <- mean(r_t_sim_val)
  Var_sim_val <- var(r_t_sim_val)
  
  results <- rbind(results, data.frame(t = t_val, E_exact = E_exact_val, E_sim = E_sim_val, Var_exact = Var_exact_val, Var_sim = Var_sim_val))
}
print(results)
# Plotting the results
library(ggplot2)
results_melted <- reshape2::melt(results, id.vars = "t")
ggplot(results_melted, aes(x = t, y = value, color = variable)) +
  geom_line() +
  geom_point() +
  labs(title = "Exact vs Simulated E[r_t] and Var(r_t)", y = "Value", x = "t") +
  theme_minimal()
# The plot will help visualize how the exact and simulated values converge as t increases.


