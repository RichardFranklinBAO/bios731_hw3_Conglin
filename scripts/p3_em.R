veteran_data <- survival::veteran 
y <- veteran_data$time
delta <- veteran_data$status
n <- length(y)

# 1. EM Algorithm Implementation
lambda_current <- 1 / mean(y) 
tol <- 1e-8
max_iter <- 500
converged <- FALSE

for (k in 1:max_iter) {
  t_expected <- y + (1 - delta) / lambda_current
  lambda_new <- n / sum(t_expected)
  
  if (abs(lambda_new - lambda_current) < tol) {
    lambda_em <- lambda_new
    iter_em <- k
    converged <- TRUE
    break
  }
  lambda_current <- lambda_new
}

# 2. Confidence Interval for EM Estimate
d <- sum(delta)
se_em <- lambda_em / sqrt(d)
ci_lower_em <- lambda_em - 1.96 * se_em
ci_upper_em <- lambda_em + 1.96 * se_em

# 3. Accelerated Failure Time (AFT) Model
aft_model <- survreg(Surv(time, status) ~ 1, data = veteran_data, dist = "weibull", scale = 1)

mu_hat <- coef(aft_model)[["(Intercept)"]]
se_mu <- sqrt(vcov(aft_model)[1, 1])
lambda_aft <- exp(-mu_hat)

se_aft <- lambda_aft * se_mu
ci_lower_aft <- lambda_aft - 1.96 * se_aft
ci_upper_aft <- lambda_aft + 1.96 * se_aft

# 4. Results Summary
results_p4 <- data.frame(
  Method = c("EM Algorithm", "AFT Model (survreg)"),
  Lambda_Hat = c(lambda_em, lambda_aft),
  SE = c(se_em, se_aft),
  CI_Lower = c(ci_lower_em, ci_lower_aft),
  CI_Upper = c(ci_upper_em, ci_upper_aft)
)