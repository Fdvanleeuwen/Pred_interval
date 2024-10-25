# Functions

# Prediction interval for a linear model
predfunc <- \(x, fit, alpha = 0.05) {
  tval <- qt(1 - alpha/2, fit$df.residual)
  summfit <- summary(fit)
  sigma <- summfit$sigma
  xmat <- model.matrix(~.,x)
  se <- sqrt(1 + rowSums((xmat %*% summfit$cov.unscaled) * xmat))
  xfit <- xmat %*% fit$coefficients
  return(cbind(fit = xfit, var = se^2 * sigma^2))
}

pool_pi <- \(imp, Xtest, model = NULL) {
  impdats <- mice::complete(imp, "all")
  fits <- lapply(impdats, \(dat) lm(Y ~ ., data = dat))
  preds <- lapply(fits, \(fit) predfunc(Xtest, fit))
  
  unlist(preds) |>
    array(dim = c(nrow(Xtest), 2, length(impdats))) |>
    apply(1, \(x) {
      pooled <- mice::pool.scalar(Q = x[1,], U = x[2,])
      if (is.na(pooled$b)) {
        pooled$t <- pooled$ubar
        pooled$df <- fits[[1]]$df.residual
      }
      pooled$qbar + c(0, -1, 1) * sqrt(pooled$t) * qt(0.975, pooled$df)
    }) |>
    t()
}



simdat <- function(Ntrain, Ntest, P, rho, R2) {
  V <- rho + (1-rho) * diag(P)
  b <- 1:P
  
  Xtrain <- matrix(rnorm(Ntrain * P), nrow = Ntrain) %*% chol(V)
  Xtest <- matrix(rnorm(Ntest * P), nrow = Ntest) %*% chol(V)
  Ytrain <- Xtrain %*% b * c(sqrt(R2 / b %*% V %*% b)) + rnorm(Ntrain, sd = sqrt(1-R2))
  Ytest <- Xtest %*% b * c(sqrt(R2 / b %*% V %*% b)) + rnorm(Ntest, sd = sqrt(1-R2))
  Xpop <- matrix(rnorm(1000000 * P), nrow = 1000000) %*% chol(V)
  Ypop <- Xpop %*% b * c(sqrt(R2 / b %*% V %*% b)) + rnorm(1000000, sd = sqrt(1-R2))
  
  list(
    train = data.frame(Y = Ytrain, X = Xtrain),
    test = data.frame(Y = Ytest, X = Xtest),
    pop = data.frame(Y = Xpop, X = Ypop)
  )
}

sim <- function(Ntrain, Ntest = 1000, P = 5, rho = 0.5, R2 = 0.5,
                propmis = 0.5, m = 10) {
  dat <- simdat(Ntrain, Ntest, P, rho, R2)
  amp <- mice::ampute(dat$train, prop = propmis)$amp
  
  imp1 <- mice::mice(amp, m = 1, method = "norm.predict", print = FALSE)
  impm <- mice::mice(amp, m = m, method = "norm", print = FALSE)
  
  list(
    true = dat$test$Y,
    single_pi = pool_pi(imp1, dat$test[,-1,drop=FALSE]),
    multiple_pi = pool_pi(impm, dat$test[,-1,drop=FALSE])
  )
}

sim2 <- function(Ntrain, Ntest = 1000, P = 5, rho = 0.5, R2 = 0.5,
                propmis = 0.5, m = 10) {
  dat <- simdat(Ntrain, Ntest, P, rho, R2)
  amp <- mice::ampute(dat$train, prop = propmis)$amp
  
  imp1 <- mice::mice(amp, m = 1, method = "norm.predict", print = FALSE)
  impm <- mice::mice(amp, m = m, method = "norm", print = FALSE)
  
  list(
    true = dat$test$Y,
    single_pi = pool_pi(imp1, dat$test[,-1,drop=FALSE]),
    multiple_pi = pool_pi(impm, dat$test[,-1,drop=FALSE])
  )
}