# make figures

library(ggplot2)

load("Code/Results/run_02_22_2025.Rdata")

out |>
  subset(R2 == 0.5 & m == 5 & rho == 0.5 & Ntrain != 500 & Ntest == 100) |>
  group_by(sim, Ntrain, Ntest, rho, propmiss, m, miss) |>
  summarise(across(c(total_single, total_multiple), mean)) |>
  tidyr::pivot_longer(cols = c("total_single", "total_multiple"), names_to = "method", values_to = "cov") |>
  mutate(method = ifelse(method == "total_single", "Single", "Multiple" )) |>
  group_by(method, Ntrain, propmiss, miss) |>
  summarise(cov= median(as.numeric(cov))) |>
  ggplot(aes(x = miss, y = cov, color = method)) +
  geom_point() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed", color = "grey") +
  facet_wrap(propmiss~Ntrain) +
  theme_minimal() +
  labs(fill = "Imputation method", y = "Coverage", x = "Place of missing values") +
  theme(legend.position="bottom") +
  scale_color_viridis_d() 


ggsave("Figures/cov_main.png")


# lower cor
out |>
  subset(R2 == 0.5 & m == 5 & rho == 0.1 & Ntrain != 500 & Ntest == 100) |>
  group_by(sim, Ntrain, Ntest, rho, propmiss, m, miss) |>
  summarise(across(c(total_single, total_multiple), mean)) |>
  tidyr::pivot_longer(cols = c("total_single", "total_multiple"), names_to = "method", values_to = "cov") |>
  mutate(method = ifelse(method == "total_single", "Single", "Multiple" )) |>
  group_by(method, Ntrain, propmiss, miss) |>
  summarise(cov= median(as.numeric(cov))) |>
  ggplot(aes(x = miss, y = cov, color = method)) +
  geom_point() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed", color = "grey") +
  facet_wrap(propmiss~Ntrain) +
  theme_minimal() +
  labs(fill = "Imputation method", y = "Coverage", x = "Place of missing values") +
  theme(legend.position="bottom") +
  scale_color_viridis_d() 

ggsave("Figures/cov_low_cor.png")

# lower cr2
out |>
  subset(R2 == 0.1 & m == 5 & rho == 0.1 & Ntrain != 500 & Ntest == 100) |>
  group_by(sim, Ntrain, Ntest, rho, propmiss, m, miss) |>
  summarise(across(c(total_single, total_multiple), mean)) |>
  tidyr::pivot_longer(cols = c("total_single", "total_multiple"), names_to = "method", values_to = "cov") |>
  mutate(method = ifelse(method == "total_single", "Single", "Multiple" )) |>
  group_by(method, Ntrain, propmiss, miss) |>
  summarise(cov= median(as.numeric(cov))) |>
  ggplot(aes(x = miss, y = cov, color = method)) +
  geom_point() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed", color = "grey") +
  facet_wrap(propmiss~Ntrain) +
  theme_minimal() +
  labs(fill = "Imputation method", y = "Coverage", x = "Place of missing values") +
  theme(legend.position="bottom") +
  scale_color_viridis_d() 

ggsave("Figures/cov_low_r2.png")

# larger training set
out |>
  subset(R2 == 0.5 & m == 5 & rho == 0.5 & Ntrain == 500 & Ntest == 100) |>
  group_by(sim, Ntrain, Ntest, rho, propmiss, m, miss) |>
  summarise(across(c(total_single, total_multiple), mean)) |>
  tidyr::pivot_longer(cols = c("total_single", "total_multiple"), names_to = "method", values_to = "cov") |>
  mutate(method = ifelse(method == "total_single", "Single", "Multiple" )) |>
  group_by(method, Ntrain, propmiss, miss) |>
  summarise(cov= median(as.numeric(cov))) |>
  ggplot(aes(x = miss, y = cov, color = method)) +
  geom_point() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed", color = "grey") +
  facet_wrap(propmiss~Ntrain) +
  theme_minimal() +
  labs(fill = "Imputation method", y = "Coverage", x = "Place of missing values") +
  theme(legend.position="bottom") +
  scale_color_viridis_d() 


ggsave("Figures/cov_high_ntrain.png")

# look at mse

out |>
  subset(R2 == 0.5 & m == 5 & rho == 0.5 & Ntrain != 500 & Ntest == 100) |>
  group_by(sim, Ntrain, Ntest, rho, propmiss, m, miss) |>
  summarise(across(c(total_bias_single, total_bias_multiple), mean)) |>
  tidyr::pivot_longer(cols = c("total_bias_single", "total_bias_multiple"), names_to = "method", values_to = "mse") |>
  mutate(method = ifelse(method == "total_bias_single", "Single", "Multiple" )) |>
  group_by(method, Ntrain, propmiss, miss) |>
  summarise(mse= mean(as.numeric(mse))) |>
  ggplot(aes(x = miss, y = mse, color = method)) +
  geom_point() +
  facet_wrap(propmiss~Ntrain) +
  theme_minimal() +
  labs(fill = "Imputation method", y = "MSE (test set)", x = "Place of missing values") +
  theme(legend.position="bottom") +
  scale_color_viridis_d() 

ggsave("Figures/mse_main.png")

# coverage by missing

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


out |>
  subset(R2 == 0.5 & m == 5 & rho == 0.5 & miss != "train" & Ntrain != 500) |>
  tidyr::pivot_longer(cols = c("single", "multiple"), names_to = "method", values_to = "cov") |>
  group_by(missing_count, method, miss, propmiss, Ntrain) %>% 
  summarise(cov = mean(cov)) %>% 
  mutate(method = ifelse(method == "single", "Single", "Multiple" )) |>
  ggplot(aes(x = missing_count, y = cov, color = method, shape = miss)) +
  geom_point(size = 2) +
  geom_line() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed") +
  theme_minimal() +
  facet_wrap(propmiss~Ntrain) +
  labs(y = "Coverage", x = "Number of missing values", shape = "Place of missings", color = "Imputation method") +
  scale_fill_viridis_d() +
  theme(legend.position="bottom") +
  ylim(0.65, 1)

ggsave("Figures/cov_by_miss.png")


# figures for large test set

load("Results/run_02_22b_2025.Rdata")

out |>
  subset(R2 == 0.5 & m == 5 & rho == 0.5 & Ntrain != 500 & Ntest == 1000) |>
  group_by(sim, Ntrain, Ntest, rho, propmiss, m, miss) |>
  summarise(across(c(total_single, total_multiple), mean)) |>
  tidyr::pivot_longer(cols = c("total_single", "total_multiple"), names_to = "method", values_to = "cov") |>
  mutate(method = ifelse(method == "total_single", "Single", "Multiple" )) |>
  group_by(method, Ntrain, propmiss, miss) |>
  summarise(cov= median(as.numeric(cov))) |>
  ggplot(aes(x = miss, y = cov, color = method)) +
  geom_point() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed", color = "grey") +
  facet_wrap(propmiss~Ntrain) +
  theme_minimal() +
  labs(fill = "Imputation method", y = "Coverage", x = "Place of missing values") +
  theme(legend.position="bottom") +
  scale_color_viridis_d() 

ggsave("Figures/cov_high_ntest.png")
