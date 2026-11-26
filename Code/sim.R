## Simulation
source("functions 1.R")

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
  patmiss = c("upper.tri"), 
  miss = c("train", "test", "both"),
  congenial = c(TRUE, FALSE),
  mar_type = c("X and Y",  "Only X") #c("X and Y",  "Only X")
)

exports <- ls()

cl <- parallel::makeCluster(parallel::detectCores() - 25) # leave some room, pc keeps crashing
parallel::clusterExport(cl, varlist = exports)

wrapper <- function(i) {
  res <- sim(Ntrain = out[i, "Ntrain"], 
             Ntest = out[i, "Ntest"], 
             P = 5, 
             rho = out[i, "rho"], 
             R2 = out[i, "R2"],
             propmiss = out[i, "propmiss"], 
             patmiss = out[i, "patmiss"],
             m = out[i,"m"],
             miss = out[i, "miss"], 
             congenial = out[i,"congenial"],
             mar_type = out[i,"mar_type"])
  
  # Compute total statistics across all missing_count values
  total_single <- mean(res$single_pi[,2] <= res$true & res$true <= res$single_pi[,3])
  total_multiple <- mean(res$multiple_pi[,2] <= res$true & res$true <= res$multiple_pi[,3])
  total_bias_single <- mean((res$single_pi[,1] - res$true)^2)
  total_bias_multiple <- mean((res$multiple_pi[,1] - res$true)^2)
  total_piwidth_single = mean(res$single_pi[,3] - res$single_pi[,2])
  total_piwidth_multiple = mean(res$multiple_pi[,3] - res$multiple_pi[,2])
  # MI pooled with Rubin's rules; its point prediction is the same as for the
  # mixture, so it has no separate MSE (bias_*)
  total_multiple_rubin <- mean(res$multiple_rubin[,2] <= res$true & res$true <= res$multiple_rubin[,3])
  total_piwidth_multiple_rubin = mean(res$multiple_rubin[,3] - res$multiple_rubin[,2])
  
  # Split results by missing_count
  unique_counts <- sort(unique(res$missing_count))
  
  # Create results for each missing_count value
  results <- lapply(unique_counts, function(count) {
    idx <- res$missing_count == count
    c(
      missing_count = count,
      single = mean(res$single_pi[idx,2] <= res$true[idx] & res$true[idx] <= res$single_pi[idx,3]),
      multiple = mean(res$multiple_pi[idx,2] <= res$true[idx] & res$true[idx] <= res$multiple_pi[idx,3]),
      multiple_rubin = mean(res$multiple_rubin[idx,2] <= res$true[idx] & res$true[idx] <= res$multiple_rubin[idx,3]),
      bias_single = mean((res$single_pi[idx,1] - res$true[idx])^2),
      bias_multiple = mean((res$multiple_pi[idx,1] - res$true[idx])^2),
      piwidth_single = mean(res$single_pi[idx,3] - res$single_pi[idx,2]),
      piwidth_multiple = mean(res$multiple_pi[idx,3] - res$multiple_pi[idx,2]),
      piwidth_multiple_rubin = mean(res$multiple_rubin[idx,3] - res$multiple_rubin[idx,2]),
      total_single = total_single,
      total_multiple = total_multiple,
      total_multiple_rubin = total_multiple_rubin,
      total_bias_single = total_bias_single,
      total_bias_multiple = total_bias_multiple,
      total_piwidth_single = total_piwidth_single,
      total_piwidth_multiple = total_piwidth_multiple,
      total_piwidth_multiple_rubin = total_piwidth_multiple_rubin

    )
  })
  
  # Convert to matrix
  results <- do.call(rbind, results)
  
  return(results)
}

# Run parallel computation
results <- pbsapply(1:nrow(out), wrapper, cl = cl, simplify = FALSE)
parallel::stopCluster(cl)

# Combine results with original data
out <- do.call(rbind, lapply(1:length(results), function(i) {
  cbind(out[rep(i, nrow(results[[i]])), ], results[[i]])
}))

# save results
save(out, file = "Results/run_25_11_2026.Rdata")

