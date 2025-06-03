## Simulation

# Functions

# Prediction interval for a linear model
predfunc <- \(x, fit, alpha = 0.05) {
  summfit <- summary(fit)
  sigma <- summfit$sigma
  xmat <- model.matrix(~.,x)
  se <- sqrt(1 + rowSums((xmat %*% summfit$cov.unscaled) * xmat))
  xfit <- xmat %*% fit$coefficients
  return(cbind(fit = xfit, var = se^2 * sigma^2))
}

pool_pi <- \(imp, model = NULL) {
  impdats <- mice::complete(imp, "all")
  traindats <- lapply(impdats, \(dat) subset(dat, set == "train", select = -set))
  testdats <- lapply(impdats, \(dat) subset(dat, set == "test", select = -c(set, Y)))
  
  fits <- lapply(traindats, \(dat) lm(Y~., dat))
  preds <- Map(predfunc, x = testdats, fit = fits)

  unlist(preds) |>
    array(dim = c(nrow(testdats[[1]]), 2, length(impdats))) |>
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

gendat <- function(Ntrain, Ntest, P, rho, R2) {
  V <- rho + (1-rho) * diag(P)
  b <- 1:P
  
  X <- matrix(rnorm((Ntrain+Ntest) * P), nrow = Ntrain + Ntest) %*% chol(V)
  Y <- X %*% b * c(sqrt(R2 / b %*% V %*% b)) + rnorm(Ntrain + Ntest, sd = sqrt(1-R2))
  
  list(
    train = data.frame(Y = Y[1:Ntrain,], X = X[1:Ntrain,]),
    test = data.frame(Y = Y[(Ntrain+1):(Ntrain+Ntest),], X = X[(Ntrain+1):(Ntrain+Ntest),])
  )
}

sim <- function(Ntrain, Ntest = 1000, P = 5, rho = 0.5, R2 = 0.5,
                propmiss = 0.5, patmiss = c("diag", "upper.tri"), 
                miss = "train", m = 10) {
  
  obs <- gendat(Ntrain, Ntest, P, rho, R2)
  if (patmiss == "diag") {
    pattern <- 1-diag(P+1)
  } else if (patmiss == "upper.tri") {
    pattern <- (1 - upper.tri(diag(P+1)))[2:P,]
  }
  
  if (miss == "train") {
    amp <- mice::ampute(obs$train, prop = propmiss, patterns = pattern)$amp
    miss <- dplyr::bind_rows(
      train = amp,
      test = obs$test,
      .id = "set"
    )
  } else if (miss == "test") {
    amp <- mice::ampute(obs$test, prop = propmiss, patterns = pattern)$amp
    miss <- dplyr::bind_rows(
      train = obs$train,
      test = amp,
      .id = "set"
    )
  } else if (miss == "both") {
    miss <- mice::ampute(
      dplyr::bind_rows(obs$train, obs$test), 
      prop = propmiss,
      patterns = pattern
    )$amp
    miss$set <- ifelse(1:nrow(miss) <= nrow(obs$train), "train", "test")
  }
  
  predmat <- mice::make.predictorMatrix(miss)
  predmat[,"set"] <- 0
  
  imp1 <- mice::mice(
    miss, 
    m = 1, 
    maxit = 10,
    method = "norm.predict", 
    predictorMatrix = predmat,
    print = FALSE,
    ignore = ifelse(miss$set == "test", TRUE, FALSE)
  )
  
  impm <- mice::mice(
    miss, 
    m = m, 
    maxit = 10,
    method = "norm", 
    predictorMatrix = predmat,
    print = FALSE,
    ignore = ifelse(miss$set == "test", TRUE, FALSE)
  )
  
  list(
    true = obs$test$Y,
    single_pi = pool_pi(imp1),
    multiple_pi = pool_pi(impm)
  )
}


library(pbapply)

set.seed(123)


out <- expand.grid(
  sim = 1:100,
  Ntrain = c(50, 100, 200),
  propmiss = c(0.35, 0.70),
  miss = c("train", "test", "both")
)

exports <- ls()

cl <- parallel::makeCluster(parallel::detectCores() - 2)
parallel::clusterExport(cl, varlist = exports)

out <- cbind(out, pbsapply(1:nrow(out), \(i) {
  res <- sim(Ntrain = out[i, "Ntrain"], 
             Ntest = 100, 
             P = 5, 
             rho = 0.5, 
             R2 = 0.5,
             propmiss = out[i, "propmiss"], 
             patmiss = "upper.tri", 
             miss = out[i, "miss"], 
             m = 10)
  c(single = mean(res$single_pi[,2] <= res$true & res$true <= res$single_pi[,3]),
    multiple = mean(res$multiple_pi[,2] <= res$true & res$true <= res$multiple_pi[,3]),
    single_median = median(res$single_pi[,2] <= res$true & res$true <= res$single_pi[,3]),
    multiple_median = median(res$multiple_pi[,2] <= res$true & res$true <= res$multiple_pi[,3])
  )
}, cl = cl, simplify = FALSE) |>
  do.call(what = rbind))

parallel::stopCluster(cl)


out |>
  dplyr::group_by(Ntrain, R2, propmiss, m, miss) |>
  dplyr::summarize(dplyr::across(c(single, multiple), median)) |>
  print(n = 40)


out |>
  subset(R2 == 0.5 & propmiss == 0.7 & m == 20) |>
  dplyr::group_by(Ntrain, miss) |>
  dplyr::summarise(dplyr::across(c(single, multiple), median)) |>
  print(n = 40)

library(ggplot2)

out |>
  tidyr::pivot_longer(cols = c("single", "multiple"), names_to = "method", values_to = "cov") |>
  ggplot(aes(x = miss, y = cov, fill = method)) +
  geom_boxplot() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed") +
  facet_wrap(propmiss~Ntrain) +
  theme_minimal() +
  scale_fill_viridis_d() 

ggsave("Code/figures/sim.png", width = 10, height = 6, dpi = 300)