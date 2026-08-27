# Model Comparison
# Model 1 (simple Poisson) vs Model 2 (hierarchical Poisson)
#
# Here I take the posterior means from both models and use them to
# compute fitted/expected goals, then compare how well each model
# predicts the actual results.

library(coda)
library(ggplot2)

# same color palette I used in the other scripts, just to keep
# everything visually consistent across the report
my_blue <- "#2C7FB8"
my_red  <- "#D7263D"


# ---- 1. Posterior mean parameters - Model 1 --------------------------------

samples1_matrix <- as.matrix(samples1)

mu1_hat <- mean(samples1_matrix[, "mu"])
home_adv1_hat <- mean(samples1_matrix[, "home_adv"])

mu1_hat
home_adv1_hat


# ---- 2. Expected goals - Model 1 --------------------------------------------

# Model 1 has no team-specific effects, so every team gets the
# same expected goals when playing home, and the same when playing away
lambda_home_model1 <- exp(mu1_hat + home_adv1_hat)
lambda_away_model1 <- exp(mu1_hat)

lambda_home_model1
lambda_away_model1


# ---- 3. Posterior mean parameters - Model 2 --------------------------------

samples2_matrix <- as.matrix(samples2)

mu2_hat <- mean(samples2_matrix[, "mu"])
home_adv2_hat <- mean(samples2_matrix[, "home_adv"])

mu2_hat
home_adv2_hat


# ---- 4. Team-specific expected goals - Model 2 -------------------------------

# posterior mean attack and defence parameters, one value per team
attack2_hat <- sapply(
  1:n_teams,
  function(j) mean(samples2_matrix[, paste0("attack[", j, "]")])
)

defence2_hat <- sapply(
  1:n_teams,
  function(j) mean(samples2_matrix[, paste0("defence[", j, "]")])
)

# now I can compute a different expected goal rate for every match,
# depending on which two teams are actually playing
lambda_home_model2 <- exp(
  mu2_hat +
    home_adv2_hat +
    attack2_hat[serieA$home_id] -
    defence2_hat[serieA$away_id]
)

lambda_away_model2 <- exp(
  mu2_hat +
    attack2_hat[serieA$away_id] -
    defence2_hat[serieA$home_id]
)

# quick check on the first 10 matches
head(
  data.frame(
    Home = serieA$HomeTeam,
    Away = serieA$AwayTeam,
    Actual_Home = serieA$FTHG,
    Expected_Home = lambda_home_model2,
    Actual_Away = serieA$FTAG,
    Expected_Away = lambda_away_model2
  ),
  10
)


# ---- 5. Fitted predictive performance: MAE and RMSE ---------------------------

# Mean Absolute Error, for both models, home and away separately
mae_home_model1 <- mean(abs(serieA$FTHG - lambda_home_model1))
mae_away_model1 <- mean(abs(serieA$FTAG - lambda_away_model1))
mae_home_model2 <- mean(abs(serieA$FTHG - lambda_home_model2))
mae_away_model2 <- mean(abs(serieA$FTAG - lambda_away_model2))

# Root Mean Squared Error, same idea but penalizes big errors more
rmse_home_model1 <- sqrt(mean((serieA$FTHG - lambda_home_model1)^2))
rmse_away_model1 <- sqrt(mean((serieA$FTAG - lambda_away_model1)^2))
rmse_home_model2 <- sqrt(mean((serieA$FTHG - lambda_home_model2)^2))
rmse_away_model2 <- sqrt(mean((serieA$FTAG - lambda_away_model2)^2))

# I still keep the plain table, it's useful to have the exact numbers
model_comparison <- data.frame(
  Model = c("Model 1", "Model 2"),
  MAE_Home = c(mae_home_model1, mae_home_model2),
  MAE_Away = c(mae_away_model1, mae_away_model2),
  RMSE_Home = c(rmse_home_model1, rmse_home_model2),
  RMSE_Away = c(rmse_away_model1, rmse_away_model2)
)

model_comparison


# ---- 6. Poisson log-score - Model 1 vs Model 2 ---------------------------------

# Model 1
logscore_model1_home <- sum(dpois(serieA$FTHG, lambda = lambda_home_model1, log = TRUE))
logscore_model1_away <- sum(dpois(serieA$FTAG, lambda = lambda_away_model1, log = TRUE))
logscore_model1_total <- logscore_model1_home + logscore_model1_away

# Model 2
logscore_model2_home <- sum(dpois(serieA$FTHG, lambda = lambda_home_model2, log = TRUE))
logscore_model2_away <- sum(dpois(serieA$FTAG, lambda = lambda_away_model2, log = TRUE))
logscore_model2_total <- logscore_model2_home + logscore_model2_away

logscore_comparison <- data.frame(
  Model = c("Model 1", "Model 2"),
  Home = c(logscore_model1_home, logscore_model2_home),
  Away = c(logscore_model1_away, logscore_model2_away),
  Total = c(logscore_model1_total, logscore_model2_total)
)

logscore_comparison


# ---- 7. Visualizing the comparison -----------------------------------------------

# Instead of just staring at the two tables above, I turned them into
# bar charts - much easier to see at a glance which model is doing better.

# --- 7a. MAE and RMSE, home vs away, side by side ---

# I reshape model_comparison into long format (one row per bar),
# which is what ggplot wants for grouped bar charts
error_long <- data.frame(
  Model = rep(model_comparison$Model, times = 4),
  Side = rep(c("Home", "Away", "Home", "Away"), each = 2),
  Metric = rep(c("MAE", "MAE", "RMSE", "RMSE"), each = 2),
  Value = c(
    model_comparison$MAE_Home,
    model_comparison$MAE_Away,
    model_comparison$RMSE_Home,
    model_comparison$RMSE_Away
  )
)

ggplot(error_long, aes(x = Side, y = Value, fill = Model)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  facet_wrap(~ Metric) +
  scale_fill_manual(values = c("Model 1" = my_blue, "Model 2" = my_red)) +
  labs(
    title = "Model 1 vs Model 2 - Prediction Error",
    x = NULL,
    y = "Error (goals)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "top"
  )

# --- 7b. Poisson log-score comparison ---

# I only plot the totals here, that's the number that actually
# matters for deciding which model fits the data better
# (higher / less negative = better)
logscore_totals <- data.frame(
  Model = logscore_comparison$Model,
  Total = logscore_comparison$Total
)

ggplot(logscore_totals, aes(x = Model, y = Total, fill = Model)) +
  geom_col(width = 0.5) +
  geom_text(aes(label = round(Total, 1)), vjust = -0.4, size = 4) +
  scale_fill_manual(values = c("Model 1" = my_blue, "Model 2" = my_red)) +
  labs(
    title = "Total Poisson Log-Score",
    subtitle = "Higher (less negative) means a better fit to the observed data",
    x = NULL,
    y = "Log-score"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, color = "grey40"),
    legend.position = "none"
  )

