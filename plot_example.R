# sim some data

library(mice)
library(dplyr)
library(ggplot2)

set.seed(123)
x <- rnorm(100, mean = 0, sd = 1)
y <- 2 * x + rnorm(100, mean = 0, sd = 1)

plot(x, y)

ind_miss <- sample(1:100, 50)  # sample 50 valid indices
y_miss = y
y_miss[ind_miss] <- NA  # set those values to NA

df_miss = data.frame(x = x, y = y_miss)

imp1= mice(df_miss,
     method = "norm.predict",
     m = 1)

imp2 = mice(df_miss,
     method = "norm", m = 1)

comp1 = complete(imp1)
comp2 = complete(imp2)

df1 = data.frame(comp1)
df1$miss = ifelse(is.na(df_miss$y), "imp", "obs")
df1$method = "Regression"

df2 = data.frame(comp2)
df2$miss = ifelse(is.na(df_miss$y), "imp", "obs")
df2$method = "Regression + error"

rbind(df1, df2) %>% 
  ggplot(aes(x, y, color = miss)) +
  geom_point() +
  theme_minimal() +
  facet_wrap(~method) +
  theme(legend.position = "bottom") +
  labs(color = "Type of data")

ggsave("example.png")
