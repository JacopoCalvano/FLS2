# Frequentist Poisson Benchmark
#
# Before trusting the Bayesian models too much, I wanted a simple
# frequentist Poisson GLM as a benchmark to compare against.
# No extra libraries needed here, everything is base R (glm, predict, dpois).


# ---- 1. Building the long-format dataset ---------------------------------

# glm() wants one row per observation, but right now I have one row
# per match with both home and away goals together. So I reshape the
# data into "long format": one row per team performance (home or away),
# stacking the home rows on top of the away rows.
freq_data <- rbind(
  
  # home-team scoring observations
  data.frame(
    Goals = serieA$FTHG,
    Team = serieA$HomeTeam,
    Opponent = serieA$AwayTeam,
    Home = 1
  ),
  
  # away-team scoring observations
  data.frame(
    Goals = serieA$FTAG,
    Team = serieA$AwayTeam,
    Opponent = serieA$HomeTeam,
    Home = 0
  )
)

# Team and Opponent need to be factors so the GLM treats them
# as categorical variables and estimates one effect per team
freq_data$Team <- factor(freq_data$Team)
freq_data$Opponent <- factor(freq_data$Opponent)

dim(freq_data)
head(freq_data)


# ---- 2. Fitting the frequentist Poisson GLM --------------------------------

# this is basically the frequentist equivalent of my Bayesian Model 2:
# Home is like the home advantage term, Team is like attack strength,
# Opponent is like (the opposite of) defence strength
freq_model <- glm(
  Goals ~ Home + Team + Opponent,
  data = freq_data,
  family = poisson(link = "log")
)

summary(freq_model)


# ---- 3. Checking for overdispersion -----------------------------------------

# Poisson assumes mean = variance. If the data is overdispersed,
# these ratios will be well above 1, which would be a warning sign
pearson_residuals <- residuals(freq_model, type = "pearson")

dispersion_ratio <- sum(pearson_residuals^2) / df.residual(freq_model)
dispersion_ratio

deviance_ratio <- deviance(freq_model) / df.residual(freq_model)
deviance_ratio


# ---- 4. Getting predictions from the model -----------------------------------

# expected goals for every row in the long-format dataset
freq_pred <- predict(freq_model, type = "response")

# the first n_matches rows are the home observations, the rest are away,
# so I split the predictions back into home/away using that same order
n_matches <- nrow(serieA)

freq_pred_home <- freq_pred[1:n_matches]
freq_pred_away <- freq_pred[(n_matches + 1):(2 * n_matches)]

# quick check: actual vs predicted goals for the first 10 matches
head(
  data.frame(
    Actual_Home = serieA$FTHG,
    Predicted_Home = freq_pred_home,
    Actual_Away = serieA$FTAG,
    Predicted_Away = freq_pred_away
  ),
  10
)


# ---- 5. Prediction accuracy: MAE and RMSE --------------------------------------

# mean absolute error - easy to interpret, in "goals" units
freq_mae_home <- mean(abs(serieA$FTHG - freq_pred_home))
freq_mae_away <- mean(abs(serieA$FTAG - freq_pred_away))

# root mean squared error - penalizes big misses more than MAE does
freq_rmse_home <- sqrt(mean((serieA$FTHG - freq_pred_home)^2))
freq_rmse_away <- sqrt(mean((serieA$FTAG - freq_pred_away)^2))

freq_mae_home
freq_mae_away
freq_rmse_home
freq_rmse_away


# ---- 6. Poisson log-score -------------------------------------------------------

# the log-score evaluates how likely the observed goals are under the
# model's predicted Poisson distribution - higher (less negative) is better.
# I'll use this later to compare against the Bayesian models
freq_logscore_home <- sum(
  dpois(serieA$FTHG, lambda = freq_pred_home, log = TRUE)
)

freq_logscore_away <- sum(
  dpois(serieA$FTAG, lambda = freq_pred_away, log = TRUE)
)

freq_logscore_total <- freq_logscore_home + freq_logscore_away

freq_logscore_home
freq_logscore_away
freq_logscore_total