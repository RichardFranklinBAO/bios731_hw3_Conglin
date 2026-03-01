loglik_logit <- function(beta, X, y) {
  eta <- as.vector(X %*% beta)
  sum(y * eta - log1p(exp(eta)))
}

grad_logit <- function(beta, X, y) {
  eta <- as.vector(X %*% beta)
  pi <- plogis(eta)
  as.vector(t(X) %*% (y - pi))
}

hess_logit <- function(beta, X, y) {
  eta <- as.vector(X %*% beta)
  pi <- plogis(eta)
  w  <- pi * (1 - pi)
  -(t(X) %*% (X * w))
}

newton_logit <- function(X, y, beta_init, tol = 1e-8, maxit = 200) {
  beta <- beta_init
  ll_old <- loglik_logit(beta, X, y)
  
  for (iter in 1:maxit) {
    g <- grad_logit(beta, X, y)
    H <- hess_logit(beta, X, y)
    step <- solve(H, g)
    beta_new <- beta - step
    ll_new <- loglik_logit(beta_new, X, y)
    
    if (abs(ll_new - ll_old) < tol) {
      return(list(beta = beta_new, iter = iter, loglik = ll_new, converged = TRUE))
    }
    
    beta <- beta_new
    ll_old <- ll_new
  }
  
  list(beta = beta, iter = maxit, loglik = ll_old, converged = FALSE)
}