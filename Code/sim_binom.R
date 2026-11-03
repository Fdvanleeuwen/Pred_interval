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
  R2 = c(0.2, 0.5, 0.8),
  rho = c(0.25, 0.5, 0.75),
  propmiss = c(0.35, 0.7),
  m = c(10, 20, 50),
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
  
  # redraws: how often the data were generated again because only one class
  # of X2 was observed in the training data (see simbimodal)
  list(all = cbind(all[, names(all) != "n_test"], redraws = res$redraws), by_missing = by_missing)
}

exports <- ls()

cl <- parallel::makeCluster(parallel::detectCores() - 50) # leave some room, pc keeps crashing
parallel::clusterExport(cl, varlist = exports)
# set.seed() only seeds this R session, not the workers; this makes the run
# reproducible (with the same number of workers)
parallel::clusterSetRNGStream(cl, 125)

# a run that fails returns its error message instead of stopping the whole
# simulation; the failed runs are kept in `errors`
wrapper <- function(i) {
  tryCatch({
    res <- simbimodal(Ntrain = out[i, "Ntrain"],
                      Ntest = out[i, "Ntest"],
                      rho = out[i, "rho"],
                      R2 = out[i, "R2"],
                      propmiss = out[i, "propmiss"],
                      m = out[i,"m"],
                      miss = out[i, "miss"])

    summarize_sim(res)
  }, error = function(e) list(error = conditionMessage(e)))
}

# Run parallel computation
results <- pbsapply(1:nrow(out), wrapper, cl = cl, simplify = FALSE)
parallel::stopCluster(cl)

ok <- vapply(results, \(x) is.null(x$error), logical(1))
errors <- data.frame(out[!ok, ], error = vapply(results[!ok], \(x) x$error, character(1)))
if (any(!ok)) warning(sum(!ok), " runs failed, see `errors`")

# Combine results with original data
# out:      one row per run (all test cases)
# out_miss: one row per run x number of missing values in the test case
out_miss <- do.call(rbind, lapply(which(ok), function(i) {
  cbind(out[rep(i, nrow(results[[i]]$by_missing)), ], results[[i]]$by_missing)
}))

out <- do.call(rbind, lapply(which(ok), function(i) {
  cbind(out[rep(i, nrow(results[[i]]$all)), ], results[[i]]$all)
}))


# save results
save(out, out_miss, errors, file = "Results/run_27_10_2026_binom_prob.Rdata")