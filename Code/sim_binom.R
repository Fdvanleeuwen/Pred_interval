# sim 
source("Bionom_code.R")

library(pbapply)
library(dplyr)
library(mice)
library(tidyr)

set.seed(125)

out <- expand.grid(
  sim = 1:500,
  Ntrain = c(100, 200, 500),
  Ntest = c(1000),
  R2 = c(0.7, 0.9), #c(0.2, 0.5, 0.7),
  rho = c(0.25, 0.75), #c(0.25, 0.5, 0.75),
  propmiss = c(0.7), #c(0.35, 0.7),
  m = c(10, 50),
  miss = c("train", "test", "both"))

summarize_sim <- function(res) {
  # metrics on the subset of test cases given by the logical vector `idx`
  metrics <- function(idx) {
    cover <- function(pi) mean(pi[idx, 2] <= res$true[idx] & res$true[idx] <= pi[idx, 3])
    mse   <- function(pi) mean((pi[idx, 1] - res$true[idx])^2)
    width <- function(pi) mean(pi[idx, 3] - pi[idx, 2])
    
    data.frame(
      coverage_single          = cover(res$single_pi),
      coverage_multiple        = cover(res$multiple_pi),
      coverage_multiple_rubin  = cover(res$multiple_rubin),
      mse_single               = mse(res$single_pi),
      mse_multiple             = mse(res$multiple_pi),
      mse_multiple_rubin       = mse(res$multiple_rubin),
      piwidth_single           = width(res$single_pi),
      piwidth_multiple         = width(res$multiple_pi),
      piwidth_multiple_rubin   = width(res$multiple_rubin),
      n_test                   = sum(idx)
    )
  }
  
  all <- metrics(rep(TRUE, length(res$true)))
  
  # same metrics split by the number of missing values of the test case
  by_missing <- do.call(rbind, lapply(sort(unique(res$missing_count)), function(k) {
    cbind(n_missing = k, metrics(res$missing_count == k))
  }))
  
  list(all = all[, names(all) != "n_test"], by_missing = by_missing)
}

exports <- ls()

cl <- parallel::makeCluster(parallel::detectCores() - 50) # leave some room, pc keeps crashing
parallel::clusterExport(cl, varlist = exports)

wrapper <- function(i) {
  res <- simbimodal(Ntrain = out[i, "Ntrain"], 
                    Ntest = out[i, "Ntest"], 
                    rho = out[i, "rho"], 
                    R2 = out[i, "R2"],
                    propmiss = out[i, "propmiss"], 
                    m = out[i,"m"],
                    miss = out[i, "miss"])
  
  return(summarize_sim(res))
}

# Run parallel computation
results <- pbsapply(1:nrow(out), wrapper, cl = cl, simplify = FALSE)
parallel::stopCluster(cl)

# Combine results with original data
# out:      one row per run (all test cases)
# out_miss: one row per run x number of missing values in the test case
out_miss <- do.call(rbind, lapply(1:length(results), function(i) {
  cbind(out[rep(i, nrow(results[[i]]$by_missing)), ], results[[i]]$by_missing)
}))

out <- do.call(rbind, lapply(1:length(results), function(i) {
  cbind(out[rep(i, nrow(results[[i]]$all)), ], results[[i]]$all)
}))


# save results
# SI imputes X2 with its fitted probability (mice.impute.logreg.predict in Bionom_code.R).
# Results/run_27_10_2026_binom.Rdata was made with the most likely class instead
# (the commented ifelse() line in mice.impute.logreg.predict)
save(out, out_miss, file = "Results/run_27_10_2026_binom_prob.Rdata")