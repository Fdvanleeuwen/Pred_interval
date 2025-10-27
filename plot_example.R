# sim some data

library(mice)
library(dplyr)
library(ggplot2)

set.seed(123)
x <- rnorm(100, mean = 0, sd = 1)
y <- 2 * x + rnorm(100, mean = 0, sd = 1)
df_full = data.frame(x = x, y = y)
plot(x, y)

ind_miss <- sample(1:100, 50)  # sample 50 valid indices
y_miss = y
y_miss[ind_miss] <- NA  # set those values to NA

df_miss = data.frame(x = x, y = y_miss)


imp1= mice(df_miss,
     method = "norm.predict",
     m = 1)

imp2 = mice(df_miss,
     method = "norm", m = 5)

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

comp2_all = complete(imp2, "all")

# now fit regression model
model1 = lm(y ~ x, data = df1)
model2 = with(imp2, lm(y ~ x))

fits2 = model2 %>% 
  .$analyses

# pred interval example
x_new = data.frame(x = 0)

preds_1 = predict(model1, newdata = x_new, interval = "prediction")

pred_func = function(fit, newdata){
  predict(fit, newdata = newdata, interval = "prediction")
}

preds_2 = lapply(fits2, pred_func, newdata =x_new )

preds_2 = do.call(rbind, preds_2)r

as.data.frame(rbind(preds_1, preds_2), row.names = 1:6) %>% 
  mutate(method = c("Single", rep("Multiple", 5)),
         index = factor(c("Single", "Imp 1", "Imp 2","Imp 3","Imp 4","Imp 5"),
         levels = c("Single", "Imp 5", "Imp 4", "Imp 3", "Imp 2","Imp 1")) ) %>% 
  ggplot(aes(x = fit, y = index, color = method)) +
  geom_point() +
  geom_errorbarh(aes(xmin = lwr, xmax = upr), height = 0.2) + 
  theme_classic() +
  labs(x = "Yhat", y = "Prediciton type") +
  theme(legend.position = "top", 
        legend.direction = "horizontal") +
  geom_hline(yintercept = 1.5)

ggsave("pred_int_ex.png")

pred_int = function(model, data, level = 0.95) {
  preds <- predict(model,
                   newdata = data,
                   interval = "prediction",
                   level = level)
  return(data.frame(pred = preds[, 1], PI_width = 0.5*(preds[, 3] - preds[, 2])))
}

width = preds_2[,3] - preds_2[,2] 

# our estimand is the predicted value
# so Q bar is the mean over the predictions
Q_bar <- mean(preds_2[,1])

# The uncertainty estimate is the width of the prediction interval
U_bar <- mean(width)

# The between imputation variance is the variance of the predictions
B <- var(preds_2[,1])

# The total variance is T + U_bar + B + B/M (with m the number of imputations)
T_var <- U_bar + B + B/5

# lower bound and upper bound
lwr <- Q_bar - 0.5*T_var 
upr <- Q_bar + 0.5*T_var 

data.frame(fit = Q_bar, lwr = lwr, upr = upr)

preds_2_pool

