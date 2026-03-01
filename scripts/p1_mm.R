mm_logit <- function(X, y, theta_init, tol = 1e-8, maxit = 200, root_interval = c(-20, 20)) {
  n <- nrow(X)
  p <- ncol(X)
  theta <- theta_init
  ll_old <- loglik_logit(theta, X, y)
  
  for (iter in 1:maxit) {
    eta_k <- as.vector(X %*% theta)
    exp_eta_k <- exp(eta_k)
    frac <- exp_eta_k / (1 + exp_eta_k)
    
    theta_new <- theta
    
    for (j in 1:p) {
      xj <- X[, j]
      rhs <- sum(y * xj)
      ai <- frac * xj * exp(-p * xj * theta[j])
      
      f_j <- function(thj) {
        -sum(ai * exp(p * xj * thj)) + rhs
      }
      
      out <- tryCatch(
        uniroot(f_j, interval = root_interval),
        error = function(e) NULL
      )
      
      if (!is.null(out)) theta_new[j] <- out$root
    }
    
    ll_new <- loglik_logit(theta_new, X, y)
    
    if (abs(ll_new - ll_old) < tol) {
      return(list(beta = theta_new, iter = iter, loglik = ll_new, converged = TRUE))
    }
    
    theta <- theta_new
    ll_old <- ll_new
  }
  
  list(beta = theta, iter = maxit, loglik = ll_old, converged = FALSE)
}