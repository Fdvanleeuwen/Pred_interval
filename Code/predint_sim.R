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
  # browser()
  dat <- simdat(Ntrain, Ntest, P, rho, R2)
  true <- dat$test$Y

  # missing data in both train and test
  amp_train <- mice::ampute(dat$train, prop = propmis)$amp
  amp_test <- mice::ampute(dat$test, prop = propmis)$amp

  # methods to compare
  imp1_train <- mice::mice(amp_train, m = 1, method = "norm.predict", print = FALSE)
  impm_train <- mice::mice(amp_train, m = m, method = "norm", print = FALSE)

  # impute test data using trained imputation models
  imp1_test <- mice::mice.mids(imp1_train, newdata = amp_test, print = FALSE)
  impm_test <- mice::mice.mids(impm_train, newdata = amp_test, print = FALSE)
  dat$imp1_test <- mice::complete(imp1_test, 1L)
  dat$impm_test <- mice::complete(impm_test, "long")[, -(7:8), drop = FALSE]

  list(
    true = true,
    single_pi = pool_pi(imp1_train, dat$imp1_test[,-1,drop=FALSE]),
    multiple_pi = pool_pi(impm_train, dat$impm_test[,-1,drop=FALSE])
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
  c(single_mse = mean((out$single_pi[,1] - out$true)^2),
    single_cov = mean(out$single_pi[,2] <= out$true & out$true <= out$single_pi[,3]),
    single_ciw = mean(out$single_pi[,3] - out$single_pi[,2]),
    multiple_mse = mean((out$multiple_pi[,1] - rep(out$true, x["m"]))^2),
    multiple_cov = mean(out$multiple_pi[,2] <= rep(out$true, x["m"]) & rep(out$true, x["m"]) <= out$multiple_pi[,3]),
    multiple_ciw = mean(out$multiple_pi[,3] - out$multiple_pi[,2])
  )
}, cl = cl, simplify = FALSE) |>
  do.call(what = rbind))

library(dplyr)
out |>
  group_by(Ntrain, R2, propmis, m) |>
  summarize(across(c(single_mse, single_cov, single_ciw,
                     multiple_mse, multiple_cov, multiple_ciw), mean)) |>
  print(n = 40)

# # A tibble: 36 × 10
# # Groups:   Ntrain, R2, propmis [12]
# Ntrain    R2 propmis        m    single_mse single_cov single_ciw   multiple_mse multiple_cov multiple_ciw
#  1     20   0.1    0.35     5      1.50       0.907       4.49        1.39         0.929         4.68
#  2     20   0.1    0.35    10      1.57       0.897       4.39        1.43         0.919         4.50
#  3     20   0.1    0.35    50      1.69       0.910       4.51        1.37         0.934         4.59
#  4     20   0.1    0.7      5      2.83       0.770       3.07        1.58         0.933         5.18
#  5     20   0.1    0.7     10      4.41       0.761       2.97        1.65         0.940         5.27
#  6     20   0.1    0.7     50      3.32       0.755       2.91        1.49         0.940         4.99
#  7     20   0.5    0.35     5      0.881      0.894       3.20        0.799        0.920         3.40
#  8     20   0.5    0.35    10      0.905      0.882       3.13        0.829        0.917         3.37
#  9     20   0.5    0.35    50      0.845      0.903       3.30        0.769        0.928         3.40
# 10     20   0.5    0.7      5      4.16       0.744       2.13        0.883        0.931         3.76
# 11     20   0.5    0.7     10      2.68       0.713       1.82        0.922        0.923         3.72
# 12     20   0.5    0.7     50      2.22       0.735       2.01        0.869        0.931         3.70
# 13    100   0.1    0.35     5      0.965      0.940       3.72        0.964        0.947         3.83
# 14    100   0.1    0.35    10      0.963      0.942       3.76        0.960        0.949         3.85
# 15    100   0.1    0.35    50      0.974      0.941       3.75        0.971        0.948         3.84
# 16    100   0.1    0.7      5      0.977      0.928       3.59        0.972        0.947         3.86
# 17    100   0.1    0.7     10      0.968      0.930       3.59        0.961        0.949         3.86
# 18    100   0.1    0.7     50      0.968      0.928       3.59        0.958        0.949         3.87
# 19    100   0.5    0.35     5      0.535      0.940       2.79        0.541        0.946         2.87
# 20    100   0.5    0.35    10      0.526      0.940       2.77        0.532        0.948         2.86
# 21    100   0.5    0.35    50      0.527      0.938       2.74        0.533        0.946         2.83
# 22    100   0.5    0.7      5      0.526      0.928       2.64        0.536        0.951         2.90
# 23    100   0.5    0.7     10      0.526      0.926       2.62        0.535        0.948         2.88
# 24    100   0.5    0.7     50      0.529      0.921       2.60        0.538        0.944         2.84
# 25    200   0.1    0.35     5      0.934      0.943       3.69        0.935        0.949         3.80
# 26    200   0.1    0.35    10      0.928      0.943       3.67        0.927        0.950         3.78
# 27    200   0.1    0.35    50      0.931      0.943       3.70        0.930        0.950         3.81
# 28    200   0.1    0.7      5      0.939      0.931       3.54        0.939        0.949         3.80
# 29    200   0.1    0.7     10      0.930      0.929       3.50        0.928        0.947         3.74
# 30    200   0.1    0.7     50      0.930      0.929       3.51        0.928        0.946         3.76
# 31    200   0.5    0.35     5      0.512      0.940       2.71        0.519        0.947         2.81
# 32    200   0.5    0.35    10      0.507      0.939       2.69        0.513        0.947         2.78
# 33    200   0.5    0.35    50      0.513      0.941       2.73        0.519        0.948         2.83
# 34    200   0.5    0.7      5      0.503      0.929       2.58        0.516        0.947         2.81
# 35    200   0.5    0.7     10      0.503      0.928       2.57        0.516        0.946         2.80
# 36    200   0.5    0.7     50      0.503      0.929       2.58        0.516        0.947         2.81

# single
cor(out[,2:5], out[,6:8])

# single_mse single_cov single_ciw
# Ntrain     -0.1193    0.43017   -0.01628
# R2         -0.0486   -0.04184   -0.49910
# propmis     0.0673   -0.28885   -0.26989
# m          -0.0106    0.00277    0.00156

# multiple
cor(out[,2:5], out[,9:11])

# multiple_mse multiple_cov multiple_ciw
# Ntrain       -0.4238       0.1749      -0.3721
# R2           -0.6024      -0.0370      -0.5579
# propmis       0.0541       0.0326       0.0775
# m            -0.0223       0.0188      -0.0126
