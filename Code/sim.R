## Simulation

source("Code/functions_sim.R")

library(pbapply)

set.seed(123)

out <- expand.grid(
  sim = 1:50,
  Ntrain = c(50, 100, 200),
  Ntest = c(100, 1000),
  R2 = c(0.1, 0.5),
  rho = c(0.1, 0.5),
  propmiss = c(0.35, 0.70),
  m = c(10, 20),
  miss = c("train", "test", "both")
)

exports <- ls()

cl <- parallel::makeCluster(parallel::detectCores() - 2)
parallel::clusterExport(cl, varlist = exports)

out <- cbind(out, pbsapply(1:nrow(out), \(i) {
  res <- sim(Ntrain = out[i, "Ntrain"], 
             Ntest = out[i, "Ntest"], 
             P = 5, 
             rho = out[i, "rho"], 
             R2 = out[i, "R2"],
             propmiss = out[i, "propmiss"], 
             patmiss = "upper.tri", 
             miss = out[i, "miss"], 
             m = out[i,"m"])
  c(single = mean(res$single_pi[,2] <= res$true & res$true <= res$single_pi[,3]),
    multiple = mean(res$multiple_pi[,2] <= res$true & res$true <= res$multiple_pi[,3]),
    bias_single = mean((res$single_pi[,1] - res$true)^2),
    bias_multiple = mean((res$multiple_pi[,1] - res$true)^2),
   )
}, cl = cl, simplify = FALSE) |>
  do.call(what = rbind))

parallel::stopCluster(cl)


# save results
#write.csv(out, "Results/run_01_14_2025.csv", row.names = FALSE)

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
  subset(R2 == 0.5 & m == 20 & Ntest == 100 & rho == 0.5) |>
  tidyr::pivot_longer(cols = c("single", "multiple"), names_to = "method", values_to = "cov") |>
  ggplot(aes(x = miss, y = cov, fill = method)) +
  geom_boxplot() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed") +
  facet_wrap(propmiss~Ntrain) +
  theme_minimal() +
  scale_fill_viridis_d() +
  ylim(0.6, 1)

ggsave("Code/figures/sim.png", width = 10, height = 6, dpi = 300)

# large test
out |>
  subset(R2 == 0.5 & m == 20 & Ntest == 1000 & rho == 0.5) |>
  tidyr::pivot_longer(cols = c("single", "multiple"), names_to = "method", values_to = "cov") |>
  ggplot(aes(x = miss, y = cov, fill = method)) +
  geom_boxplot() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed") +
  facet_wrap(propmiss~Ntrain) +
  theme_minimal() +
  scale_fill_viridis_d() +
  ylim(0.6, 1)

# low correlation
out |>
  subset(R2 == 0.5 & m == 20 & Ntest == 100 & rho == 0.1) |>
  tidyr::pivot_longer(cols = c("single", "multiple"), names_to = "method", values_to = "cov") |>
  ggplot(aes(x = miss, y = cov, fill = method)) +
  geom_boxplot() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed") +
  facet_wrap(propmiss~Ntrain) +
  theme_minimal() +
  scale_fill_viridis_d() +
  ylim(0.6, 1)


# look at bias
out
out |>
  subset(R2 == 0.5 & m == 20 & Ntest == 100 & rho == 0.5) |>
  mutate(across(c(bias_single, bias_multiple), ~abs(.))) |> # just for now 
  tidyr::pivot_longer(cols = c("bias_single", "bias_multiple"), names_to = "method", values_to = "bias") |>
  ggplot(aes(x = miss, y = bias, fill = method)) +
  geom_boxplot() +
  facet_wrap(propmiss~Ntrain) +
  theme_minimal() +
  scale_fill_viridis_d() 

ggsave("figures/sim_bias.png", width = 10, height = 6, dpi = 300)
