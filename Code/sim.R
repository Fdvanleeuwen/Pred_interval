## Simulation

source("Code/functions_sim.R")

library(pbapply)
library(dplyr)

set.seed(123)

out <- expand.grid(
  sim = 1:500,
  Ntrain = c(50, 100, 200, 500),
  Ntest = c(1000),
  R2 = c(0.1, 0.5),
  rho = c(0.1, 0.5),
  propmiss = c(0.35, 0.7),
  m = c(5, 10),
  miss = c("train", "test", "both")
)

exports <- ls()

cl <- parallel::makeCluster(parallel::detectCores() - 3) # leave some room, pc keeps crashing
parallel::clusterExport(cl, varlist = exports)

wrapper <- function(i) {
  res <- sim(Ntrain = out[i, "Ntrain"], 
             Ntest = out[i, "Ntest"], 
             P = 5, 
             rho = out[i, "rho"], 
             R2 = out[i, "R2"],
             propmiss = out[i, "propmiss"], 
             patmiss = "upper.tri", 
             miss = out[i, "miss"], 
             m = out[i,"m"])
  
  # Compute total statistics across all missing_count values
  total_single <- mean(res$single_pi[,2] <= res$true & res$true <= res$single_pi[,3])
  total_multiple <- mean(res$multiple_pi[,2] <= res$true & res$true <= res$multiple_pi[,3])
  total_bias_single <- mean((res$single_pi[,1] - res$true)^2)
  total_bias_multiple <- mean((res$multiple_pi[,1] - res$true)^2)
  
  # Split results by missing_count
  unique_counts <- sort(unique(res$missing_count))
  
  # Create results for each missing_count value
  results <- lapply(unique_counts, function(count) {
    idx <- res$missing_count == count
    c(
      missing_count = count,
      single = mean(res$single_pi[idx,2] <= res$true[idx] & res$true[idx] <= res$single_pi[idx,3]),
      multiple = mean(res$multiple_pi[idx,2] <= res$true[idx] & res$true[idx] <= res$multiple_pi[idx,3]),
      bias_single = mean((res$single_pi[idx,1] - res$true[idx])^2),
      bias_multiple = mean((res$multiple_pi[idx,1] - res$true[idx])^2),
      total_single = total_single,
      total_multiple = total_multiple,
      total_bias_single = total_bias_single,
      total_bias_multiple = total_bias_multiple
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
save(out, file = "Code/Results/run_02_22b_2025.Rdata")
load("Code/Results/run_02_22_2025.Rdata")

out |>
  subset(R2 == 0.5 & propmiss == 0.7 & m == 10) |>
  dplyr::group_by(Ntrain, miss) |>
  dplyr::summarise(dplyr::across(c(single, multiple), median)) |>
  print(n = 40)

library(ggplot2)


out |>
  subset(R2 == 0.5 & m == 10 & rho == 0.5) |>
  group_by(sim, Ntrain, Ntest, rho, propmiss, m, miss) |>
  summarise(across(c(total_single, total_multiple), mean)) |>
  tidyr::pivot_longer(cols = c("total_single", "total_multiple"), names_to = "method", values_to = "cov") |>
  ggplot(aes(x = miss, y = cov, fill = method)) +
  geom_boxplot() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed") +
  facet_wrap(propmiss~Ntrain) +
  theme_minimal() +
  scale_fill_viridis_d() 

# or

out |>
  subset(R2 == 0.5 & m == 10 & rho == 0.5) |>
  tidyr::pivot_longer(cols = c("total_single", "total_multiple"), names_to = "method", values_to = "cov") |>
  ggplot(aes(x = miss, y = cov, color = method)) +
  stat_summary(
    fun = mean, 
    geom = "point", 
    position = position_dodge(width = 0.2), 
    size = 1
  ) +
  stat_summary(
    fun.data = function(y) {
      data.frame(y = mean(y), 
                 ymin = quantile(y, 0.025), 
                 ymax = quantile(y, 0.975))
    },
    geom = "errorbar",
    width = 0.2,
    position = position_dodge(width = 0.2)
  ) +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed") +
  facet_wrap(propmiss ~ Ntrain) +
  theme_minimal() +
  scale_fill_viridis_d() +
  ylim(0, 1)

ggsave("Code/figures/sim_new.png", width = 10, height = 6, dpi = 300)

# large test
out |>
  subset(R2 == 0.5 & m == 10 & Ntest == 1000 & rho == 0.5) |>
  tidyr::pivot_longer(cols = c("total_single", "total_multiple"), names_to = "method", values_to = "cov") |>
  ggplot(aes(x = miss, y = cov, fill = method)) +
  geom_boxplot() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed") +
  facet_wrap(propmiss~Ntrain) +
  theme_minimal() +
  scale_fill_viridis_d() +
  ylim(0.6, 1)

# low correlation
out |>
  subset(R2 == 0.5 & m == 10 & Ntest == 100 & propmiss == 0.7 & Ntrain == 200) |>
  tidyr::pivot_longer(cols = c("total_single", "total_multiple"), names_to = "method", values_to = "cov") |>
  ggplot(aes(x = miss, y = cov, fill = method)) +
  geom_boxplot() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed") +
  facet_wrap(~rho) +
  theme_minimal() +
  labs(y = "Coverage", x = "Place of missing values") +
  scale_fill_viridis_d() +
  ylim(0.6, 1)

# look at mse
out |>
  subset(R2 == 0.5 & m == 10 & Ntest == 100 & rho == 0.5) |>
  mutate(across(c(bias_single, bias_multiple), ~abs(.))) |> # just for now 
  tidyr::pivot_longer(cols = c("total_bias_single", "total_bias_multiple"), names_to = "method", values_to = "bias") |>
  ggplot(aes(x = miss, y = bias, fill = method)) +
  geom_boxplot( outlier.shape = NA) +
  facet_wrap(propmiss~Ntrain) +
  theme_minimal() +
  labs(y = "MSE", x = "Place of missing values") +
  scale_fill_viridis_d()  +
  ylim(0,2.5)

ggsave("Code/figures/sim_mse.png", width = 10, height = 6, dpi = 300)


# coverage by missing
out |>
  subset(R2 == 0.5 & m == 10 & rho == 0.5 & Ntrain == 200 & propmiss == 0.7 & miss != "train") |>
  tidyr::pivot_longer(cols = c("single", "multiple"), names_to = "method", values_to = "cov") |>
  ggplot(aes(x = miss, y = cov, fill = method)) +
  geom_boxplot(outlier.shape = NA) +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed") +
  facet_wrap(~missing_count, nrow = 1) +
  theme_minimal() +
  labs(y = "Coverage", x = "Place of missing values",
       title = "Coverage for different number of missings per row") +
  scale_fill_viridis_d() +
  ylim(0.5, 1)

ggsave("Code/figures/sim_cov_by_miss.png", width = 10, height = 6, dpi = 300)


out |>
  subset(R2 == 0.5 & m == 10 & rho == 0.5 & Ntrain == 100 & propmiss == 0.7 & miss != "train") |>
  tidyr::pivot_longer(cols = c("single", "multiple"), names_to = "method", values_to = "cov") |>
  group_by(missing_count, method, miss) %>% 
  summarise(cov = mean(cov)) %>% 
  ggplot(aes(x = missing_count, y = cov, color = method, shape = miss)) +
  geom_point(size = 2) +
  geom_line() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed") +
  theme_minimal() +
  labs(y = "Coverage", x = "Number of missing values", shape = "Place of missings", color = "Imputation method") +
  scale_fill_viridis_d() +
  ylim(0.75, 1)

ggsave("Code/figures/sim_cov_by_miss_line.png", width = 10, height = 6, dpi = 300)
