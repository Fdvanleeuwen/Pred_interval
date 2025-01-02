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

pool_pi <- \(imp, Xtest) {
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
  list(
    train = data.frame(Y = Ytrain, X = Xtrain),
    test = data.frame(Y = Ytest, X = Xtest)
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


library(pbapply)

funcs <- ls()
cl <- parallel::makeCluster(parallel::detectCores() - 4)
parallel::clusterExport(cl, varlist = funcs)

out <- expand.grid(
  sim = 1:100,
  Ntrain = c(20, 100, 200),
  R2 = c(0.1, 0.5),
  propmis = c(0.35, 0.70),
  m = c(5, 10, 50)
)

out <- cbind(out, pbapply(out, 1, \(x) {
  out <- sim(x["Ntrain"], R2 = x["R2"], propmis = x["propmis"], m = x["m"])
  c(single = mean(out$single_pi[,2] <= out$true & out$true <= out$single_pi[,3]),
    multiple = mean(out$multiple_pi[,2] <= out$true & out$true <= out$multiple_pi[,3])
  )
}, cl = cl, simplify = FALSE) |>
  do.call(what = rbind))

library(dplyr)
out |>
  group_by(Ntrain, R2, propmis, m) |>
  summarize(across(c(single, multiple), mean)) |>
  print(n = 40)

# Groups:   Ntrain, R2, propmis [12]
# Ntrain    R2 propmis     m single multiple
# <dbl> <dbl>   <dbl> <dbl>  <dbl>    <dbl>
#   1     20   0.1    0.35     5  0.886    0.924
# 2     20   0.1    0.35    10  0.888    0.922
# 3     20   0.1    0.35    50  0.891    0.922
# 4     20   0.1    0.7      5  0.548    0.928
# 5     20   0.1    0.7     10  0.521    0.927
# 6     20   0.1    0.7     50  0.560    0.932
# 7     20   0.5    0.35     5  0.903    0.927
# 8     20   0.5    0.35    10  0.893    0.918
# 9     20   0.5    0.35    50  0.894    0.930
# 10     20   0.5    0.7      5  0.551    0.910
# 11     20   0.5    0.7     10  0.564    0.928
# 12     20   0.5    0.7     50  0.507    0.900
# 13    100   0.1    0.35     5  0.937    0.946
# 14    100   0.1    0.35    10  0.942    0.950
# 15    100   0.1    0.35    50  0.939    0.946
# 16    100   0.1    0.7      5  0.921    0.945
# 17    100   0.1    0.7     10  0.922    0.947
# 18    100   0.1    0.7     50  0.918    0.943
# 19    100   0.5    0.35     5  0.937    0.946
# 20    100   0.5    0.35    10  0.939    0.948
# 21    100   0.5    0.35    50  0.940    0.948
# 22    100   0.5    0.7      5  0.916    0.947
# 23    100   0.5    0.7     10  0.917    0.946
# 24    100   0.5    0.7     50  0.915    0.946
# 25    200   0.1    0.35     5  0.938    0.946
# 26    200   0.1    0.35    10  0.940    0.947
# 27    200   0.1    0.35    50  0.940    0.947
# 28    200   0.1    0.7      5  0.925    0.944
# 29    200   0.1    0.7     10  0.929    0.949
# 30    200   0.1    0.7     50  0.927    0.947
# 31    200   0.5    0.35     5  0.941    0.950
# 32    200   0.5    0.35    10  0.941    0.949
# 33    200   0.5    0.35    50  0.937    0.946
# 34    200   0.5    0.7      5  0.925    0.950
# 35    200   0.5    0.7     10  0.923    0.948
# 36    200   0.5    0.7     50  0.921    0.946

cor(out[,2:5], out[,6])

# Ntrain   0.4150704528
# R2      -0.0007951781
# propmis -0.3157020904
# m       -0.0065806025

cor(out[,2:5], out[,7])

# Ntrain   0.19906317
# R2      -0.01656663
# propmis -0.01620952
# m       -0.01183437


x <- seq(-2, 2, length.out = 1000)
y <- x^2

amp <- cbind(x = x, y = y) |>
  mice::ampute(patterns = matrix(c(1, 0), 1))

plot(x, y, col = ifelse(is.na(amp$amp[,2]), "red", "black"))
