
# Setting: single binary covariate, n -> inf, m -> inf
# x ~ B(0.5)
# y ~ 1.8 * x + N(0, sqrt(1 - 1.8^2 * 0.25))
# When x is missing (and there are no predictors for imputing x)

dy <- \(x, a) 0.5 * dnorm(x, 0, sqrt(1-a^2 * 0.25)) + 0.5 * dnorm(x, a, sqrt(1-a^2 * 0.25))
dsingle <- \(x, a) dnorm(x, a/2, sqrt(1-a^2 * 0.25))
drubin <- \(x, a) dnorm(x, a/2, 1)
dmix <- \(x, a) 0.5 * dnorm(x, 0, sqrt(1 - a^2 * 0.25)) + 0.5 * dnorm(x, a, sqrt(1-a^2 * 0.25))

library(ggplot2)
library(patchwork)

a1 <- 0.5
a2 <- 1.8

col_order <- c("True PPD", "Single imputation", "Rubin's rules", "Mixture approach")

# same method colours as the other figures (Figures.Rmd): viridis, with
# single imputation yellow, Rubin's rules teal and the mixture purple; the
# true distribution in grey
viridis3 <- viridisLite::viridis(3)
method_cols <- c("True PPD" = "grey60", "Single imputation" = viridis3[3],
                 "Rubin's rules" = viridis3[2], "Mixture approach" = viridis3[1])

# layers shared by both panels (added with + to each panel, as patchwork's &
# does not work with ggplot2 >= 4.0 and patchwork < 1.3.1)
common <- list(
  theme_minimal(),
  theme(legend.position = "bottom", text = element_text(size = 18)),
  labs(color = NULL),
  ylab(expression(p(y))),
  xlab(expression(y)),
  scale_color_manual(values = method_cols, breaks = col_order)
)

p <- ggplot() +
  geom_function(mapping = aes(col = "True PPD"), fun = dy, args = list(a = a1), linetype = 1, size = 1) +
  geom_function(mapping = aes(col = "Single imputation"), fun = dsingle, args = list(a = a1), linetype = 2, size = 1) +
  geom_function(mapping = aes(col = "Rubin's rules"), fun = drubin, args = list(a = a1), linetype = 2, size = 1) +
  geom_function(mapping = aes(col = "Mixture approach"), fun = dmix, args = list(a = a1), linetype = 2, size = 1) +
  xlim(-3, a1 + 3) +
  ylim(0, 0.9) +
  ggtitle(paste0("\ta = ", a1)) +
  common +
ggplot() +
  geom_function(mapping = aes(col = "True PPD"), fun = dy, args = list(a = a2), linetype = 1, size = 1) +
  geom_function(mapping = aes(col = "Single imputation"), fun = dsingle, args = list(a = a2), linetype = 2, size = 1) +
  geom_function(mapping = aes(col = "Rubin's rules"), fun = drubin, args = list(a = a2), linetype = 2, size = 1) +
  geom_function(mapping = aes(col = "Mixture approach"), fun = dmix, args = list(a = a2), linetype = 2, size = 1) +
  xlim(-2, a2 + 2) +
  ylim(0, 0.95) +
  ggtitle(paste0("\ta = ", a2)) +
  common +
  plot_layout(guides = "collect") +
  plot_annotation(theme = theme(legend.position = "bottom"))

ggsave("Figures/pooling_illustration.png", p, scale = 2, width = 1800, height = 900, units = "px")

cov_bounds_single_a1 <- c(
  qnorm(0.025, a1/2, sqrt(1-a1^2 * 0.25)),
  qnorm(0.975, a1/2, sqrt(1-a1^2 * 0.25))
)
cov_bounds_single_a2 <- c(
  qnorm(0.025, a2/2, sqrt(1-a2^2 * 0.25)),
  qnorm(0.975, a2/2, sqrt(1-a2^2 * 0.25))
)

cov_bounds_rubin_a1 <- c(
  qnorm(0.025, a1/2, 1),
  qnorm(0.975, a1/2, 1)
)
cov_bounds_rubin_a2 <- c(
  qnorm(0.025, a2/2, 1),
  qnorm(0.975, a2/2, 1)
)

list(
  cov_bounds_single_a1, 
  cov_bounds_rubin_a1
) |>
  lapply(\(x) integrate(dy, lower = x[1], upper = x[2], a = a1))

list(
  cov_bounds_single_a2, 
  cov_bounds_rubin_a2
) |>
  lapply(\(x) integrate(dy, lower = x[1], upper = x[2], a = a2))