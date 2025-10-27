# fig clean


#patmiss = c("upper.tri", "random"), 
#miss = c("train", "test", "both"),
#congenial = c(TRUE, FALSE),
#mar_type = c("X and Y", "Only X")

library(tidyverse)
library(patchwork)
library(tidyr)
library(dplyr)

#load("Code/Results/run_23_05_2025_b.Rdata")

load("Code/Results/run_12_07_2025.Rdata")


# Congenial
out |>
  subset(R2 == 0.5 & m == 10 & rho == 0.5 & patmiss == "upper.tri" & congenial == T & mar_type == "X and Y" ) |>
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

# Non-Congenial
out |>
  subset(R2 == 0.5 & m == 10 & rho == 0.5 & patmiss == "upper.tri" & mar_type == "X and Y" & propmiss == 0.7) |>
  group_by(sim, Ntrain, Ntest, rho, propmiss, m, miss, congenial) |>
  summarise(across(c(total_single, total_multiple), mean)) |>
  tidyr::pivot_longer(cols = c("total_single", "total_multiple"), names_to = "method", values_to = "cov") |>
  mutate(method = ifelse(method == "total_single", "Single", "Multiple" ),
         congenial = ifelse(congenial, "congenial", "non-congenial" )) |>
  group_by(method, Ntrain, propmiss, miss, congenial) |>
  summarise(cov= median(as.numeric(cov))) |>
  ggplot(aes(x = miss, y = cov, color = method)) +
  geom_point() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed", color = "grey") +
  facet_wrap(congenial~Ntrain) +
  theme_minimal() +
  labs(fill = "Imputation method", y = "Coverage", x = "Place of missing values",
       title = "MAR based on X and Y") +
  theme(legend.position="bottom") +
  scale_color_viridis_d() 

#ggsave("Code/Figures/cov_marXY.png")

# MAR depending only on X
out |>
  subset(R2 == 0.5 & m == 10 & rho == 0.5 & patmiss == "upper.tri" & mar_type == "Only X" ) |>
  group_by(sim, Ntrain, Ntest, rho, propmiss, m, miss, congenial) |>
  summarise(across(c(total_single, total_multiple), mean)) |>
  tidyr::pivot_longer(cols = c("total_single", "total_multiple"), names_to = "method", values_to = "cov") |>
  mutate(method = ifelse(method == "total_single", "Single", "Multiple" ),
         congenial = ifelse(congenial, "congenial", "non-congenial" )) |>
  group_by(method, Ntrain, propmiss, miss, congenial) |>
  summarise(cov= median(as.numeric(cov))) |>
  ggplot(aes(x = miss, y = cov, color = method)) +
  geom_point() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed", color = "grey") +
  facet_wrap(congenial~Ntrain) +
  theme_minimal() +
  labs(fill = "Imputation method", y = "Coverage", x = "Place of missing values",
       title = "MAR based only on X") +
  theme(legend.position="bottom") +
  scale_color_viridis_d() 

# look at missing by value
p1 = out |>
  subset(R2 == 0.5 & m == 10 & rho == 0.5 & patmiss == "upper.tri" & 
           congenial == F & mar_type == "Only X" & miss != "train"  & 
           propmiss == 0.35) |>
  tidyr::pivot_longer(cols = c("single", "multiple"), names_to = "method", values_to = "cov") |>
  group_by(missing_count, method, miss, propmiss, Ntrain) %>% 
  summarise(cov = mean(cov)) %>% 
  mutate(method = ifelse(method == "single", "Single", "Multiple" )) |>
  ggplot(aes(x = missing_count, y = cov, color = method, shape = miss)) +
  geom_point(size = 2) +
  geom_line() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed") +
  theme_minimal() +
  facet_wrap(~Ntrain) +
  labs(y = "Coverage", x = "Number of missing values", shape = "Place of missings", color = "Imp") +
  scale_fill_viridis_d() +
  theme(
    strip.text = element_blank(),
    strip.background = element_blank(),
    legend.position = "bottom"
  )


p1

# look at PI width
p2 = out |>
  subset(R2 == 0.5 & m == 10 & rho == 0.5 & patmiss == "upper.tri" & congenial == F & mar_type == "Only X" & miss != "train" & 
         propmiss == 0.35) |>
  tidyr::pivot_longer(cols = c("piwidth_single", "piwidth_multiple"), names_to = "method", values_to = "cov") %>% 
  group_by(missing_count, method, miss, propmiss, Ntrain) %>% 
  summarise(cov = mean(cov)) %>% 
  mutate(method = ifelse(method == "piwidth_single", "Single", "Multiple" )) |>
  ggplot(aes(x = missing_count, y = cov, color = method, shape = miss)) +
  geom_point(size = 2) +
  geom_line() +
  theme_minimal() +
  facet_wrap(~Ntrain) +
  labs(y = "PI width", x = "Number of missing values", shape = "Place of missings", color = "Imp") +
  scale_fill_viridis_d() +
  theme(
    axis.title.x = element_blank(),
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

p2 + p1 + plot_layout(nrow = 2, guides = "collect") & theme(legend.position="bottom")

#ggsave("Code/Figures/Cov_PIwidth_bymis.png")

# look at missing by value
p1 = out |>
  subset(R2 == 0.5 & m == 10 & rho == 0.5 & patmiss == "upper.tri" & congenial == F & mar_type == "Only X" & miss != "train"  & 
           propmiss == 0.35) |>
  group_by(missing_count, miss, propmiss, Ntrain) %>% 
  summarise(cov = mean(single)) %>% 
  ggplot(aes(x = missing_count, y = cov, shape = miss)) +
  geom_point(size = 2) +
  geom_line() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed") +
  theme_minimal() +
  facet_wrap(~Ntrain) +
  labs(y = "Coverage", x = "Number of missing values", shape = "Place of missings", color = "Imp") +
  scale_fill_viridis_d() +
  theme(
    strip.text = element_blank(),
    strip.background = element_blank(),
    legend.position = "bottom"
  )


# look at PI width
p2 = out |>
  subset(R2 == 0.5 & m == 10 & rho == 0.5 & patmiss == "upper.tri" & congenial == F & mar_type == "Only X" & miss != "train"  & 
           propmiss == 0.35) |>
  group_by(missing_count, miss, propmiss, Ntrain) %>% 
  summarise(cov = mean(piwidth_single)) %>% 
  ggplot(aes(x = missing_count, y = cov, shape = miss)) +
  geom_point(size = 2) +
  geom_line() +
  theme_minimal() +
  facet_wrap(~Ntrain) +
  labs(y = "PI width", x = "Number of missing values", shape = "Place of missings", color = "Imp") +
  scale_fill_viridis_d() +
  theme(
    axis.title.x = element_blank(),
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

p2 + p1 + plot_layout(nrow = 2, guides = "collect") & theme(legend.position="bottom")

#ggsave("Code/Figures/Cov_PIwidth_bymis_non_cong_onlysingle.png")

p1 + p2 + plot_layout(nrow = 2, guides = "collect") & theme(legend.position="bottom")

## make one big plot

## bias in predictions

out |>
  subset(R2 == 0.5 & m == 10 & rho == 0.5 & patmiss == "upper.tri" & mar_type == "X and Y" ) |>
  group_by(sim, Ntrain, Ntest, rho, propmiss, m, miss, congenial) |>
  summarise(across(c(total_bias_single, total_bias_multiple), mean)) |>
  tidyr::pivot_longer(cols = c("total_bias_single", "total_bias_multiple"), names_to = "method", values_to = "cov") |>
  mutate(method = ifelse(method == "total_bias_single", "Single", "Multiple" ),
         congenial = ifelse(congenial, "congenial", "non-congenial" )) |>
  group_by(method, Ntrain, propmiss, miss, congenial) |>
  summarise(cov= median(as.numeric(cov))) |>
  ggplot(aes(x = miss, y = cov, color = method)) +
  geom_point() +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed", color = "grey") +
  facet_wrap(congenial~Ntrain) +
  theme_minimal() +
  labs(fill = "Imputation method", y = "MSE", x = "Place of missing values",
       title = "MAR based on X and Y") +
  theme(legend.position="bottom") +
  scale_color_viridis_d() 

# bias preds
#ggsave("Code/Figures/bias_preds.png")
