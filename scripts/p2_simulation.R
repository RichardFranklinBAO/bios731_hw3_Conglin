# 1. Simulation Setup
set.seed(42) # Setting seed for reproducibility
n <- 200
beta0_true <- 1
beta1_true <- 0.3

# Simulate X and Y
X1 <- rnorm(n, mean = 0, sd = 1)
X_mat <- cbind(1, X1)
p <- ncol(X_mat)

# Calculate probabilities and simulate Y
eta_true <- X_mat %*% c(beta0_true, beta1_true)
pi_true <- plogis(eta_true)
Y <- rbinom(n, size = 1, prob = pi_true)

# Standard Error calculation from Hessian
get_ci <- function(beta, X, y) {
  H <- hess_logit(beta, X, y)
  cov_mat <- solve(-H) 
  se <- sqrt(diag(cov_mat))
  lower <- beta - 1.96 * se
  upper <- beta + 1.96 * se
  list(se = se, lower = lower, upper = upper)
}

# Settings for manual algorithms
beta_init <- c(0, 0)
tol <- 1e-8
maxit <- 500

# 4. Running the Methods and Tracking Time
t_newton <- system.time({
  res_newton <- newton_logit(X_mat, Y, beta_init, tol, maxit)
})[3]
ci_newton <- get_ci(res_newton$beta, X_mat, Y)

t_mm <- system.time({
  res_mm <- mm_logit(X_mat, Y, beta_init, tol, maxit)
})[3]
ci_mm <- get_ci(res_mm$beta, X_mat, Y)

t_glm <- system.time({
  res_glm <- glm(Y ~ X1, family = binomial(link = "logit"))
})[3]
beta_glm <- coef(res_glm)
ci_glm_vals <- confint.default(res_glm)

neg_loglik <- function(b) -loglik_logit(b, X_mat, Y)
neg_grad <- function(b) -grad_logit(b, X_mat, Y)

t_optim <- system.time({
  res_optim <- optim(
    par = beta_init, 
    fn = neg_loglik, 
    gr = neg_grad, 
    method = "BFGS", 
    control = list(reltol = tol)
  )
})[3]
ci_optim <- get_ci(res_optim$par, X_mat, Y)

# 5. Compiling the Results Table
results_df <- data.frame(
  Method = c("Newton", "MM", "glm()", "optim(BFGS)"),
  Beta0_hat = c(res_newton$beta[1], res_mm$beta[1], beta_glm[1], res_optim$par[1]),
  Beta1_hat = c(res_newton$beta[2], res_mm$beta[2], beta_glm[2], res_optim$par[2]),
  Beta0_95CI = c(
    sprintf("[%.3f, %.3f]", ci_newton$lower[1], ci_newton$upper[1]),
    sprintf("[%.3f, %.3f]", ci_mm$lower[1], ci_mm$upper[1]),
    sprintf("[%.3f, %.3f]", ci_glm_vals[1,1], ci_glm_vals[1,2]),
    sprintf("[%.3f, %.3f]", ci_optim$lower[1], ci_optim$upper[1])
  ),
  Beta1_95CI = c(
    sprintf("[%.3f, %.3f]", ci_newton$lower[2], ci_newton$upper[2]),
    sprintf("[%.3f, %.3f]", ci_mm$lower[2], ci_mm$upper[2]),
    sprintf("[%.3f, %.3f]", ci_glm_vals[2,1], ci_glm_vals[2,2]),
    sprintf("[%.3f, %.3f]", ci_optim$lower[2], ci_optim$upper[2])
  ),
  Iterations = c(res_newton$iter, res_mm$iter, res_glm$iter, res_optim$counts["function"]),
  Time_Seconds = c(t_newton, t_mm, t_glm, t_optim)
)