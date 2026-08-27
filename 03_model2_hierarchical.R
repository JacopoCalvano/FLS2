# Model 2 - Bayesian Hierarchical Poisson model
# Here I let each team have its own attack and defence ability,
# instead of just using one fixed effect for the whole league.

# I need these packages: ggplot2 and ggrepel for nicer plots,
# rjags/coda to fit the Bayesian model and check convergence.
install.packages("ggplot2")
install.packages("ggrepel")
library(ggplot2)
library(ggrepel)
library(rjags)
library(coda)

# A simple color palette I'll reuse across all the plots,
# so the whole report looks consistent.
my_blue   <- "#2C7FB8"
my_red    <- "#D7263D"
my_grey   <- "#4D4D4D"
my_fill   <- "#A6CEE3"


# ---- 1. Preparing the data for JAGS -----------------------------------

# JAGS wants everything as a simple list, so I put together
# the number of matches, number of teams, goals, and team ids.
jags_data_2 <- list(
  N = nrow(serieA),
  n_teams = n_teams,
  
  home_goals = serieA$FTHG,
  away_goals = serieA$FTAG,
  
  home_team = serieA$home_id,
  away_team = serieA$away_id
)

# Quick sanity check that everything looks right before fitting.
str(jags_data_2)


# ---- 2. Defining the model ---------------------------------------------

# This is the actual model: goals are Poisson, and the log of the
# expected goals depends on a global mean, home advantage, and the
# attack/defence strength of the two teams involved.
model2_string <- "
model {

  for (i in 1:N) {

    # observed goals
    home_goals[i] ~ dpois(lambda_home[i])
    away_goals[i] ~ dpois(lambda_away[i])

    # expected goal rates (log-link)
    log(lambda_home[i]) <-
      mu +
      home_adv +
      attack[home_team[i]] -
      defence[away_team[i]]

    log(lambda_away[i]) <-
      mu +
      attack[away_team[i]] -
      defence[home_team[i]]

    # replicated data, needed later for the posterior predictive checks
    home_goals_rep[i] ~ dpois(lambda_home[i])
    away_goals_rep[i] ~ dpois(lambda_away[i])
  }

  # team-level random effects: every team gets its own attack/defence,
  # drawn from a shared normal distribution (this is the 'hierarchical' part)
  for (j in 1:n_teams) {
    attack_raw[j] ~ dnorm(0, tau_attack)
    defence_raw[j] ~ dnorm(0, tau_defence)
  }

  # I center attack and defence so they sum to zero, otherwise the
  # model is not identifiable (mu could absorb any constant shift)
  mean_attack <- mean(attack_raw[])
  mean_defence <- mean(defence_raw[])

  for (j in 1:n_teams) {
    attack[j] <- attack_raw[j] - mean_attack
    defence[j] <- defence_raw[j] - mean_defence
  }

  # priors: fairly vague/weakly informative, standard choices
  mu ~ dnorm(0, 0.01)
  home_adv ~ dnorm(0, 0.01)

  sigma_attack ~ dunif(0, 2)
  sigma_defence ~ dunif(0, 2)

  tau_attack <- 1 / pow(sigma_attack, 2)
  tau_defence <- 1 / pow(sigma_defence, 2)
}
"


# ---- 3. Fitting the model ------------------------------------------------

# 4 chains, 2000 adaptation steps to let the sampler tune itself
model2 <- jags.model(
  textConnection(model2_string),
  data = jags_data_2,
  n.chains = 4,
  n.adapt = 2000
)

# burn-in: I throw away the first 10000 iterations so the chains
# have time to reach the stationary distribution
update(model2, n.iter = 10000)

# now I actually draw the samples I'll use for inference
samples2 <- coda.samples(
  model = model2,
  variable.names = c(
    "mu",
    "home_adv",
    "sigma_attack",
    "sigma_defence",
    "attack",
    "defence"
  ),
  n.iter = 20000,
  thin = 5
)

summary(samples2)


# ---- 4. Team strength table ----------------------------------------------

# turning the mcmc.list into a plain matrix makes it much easier
# to pull out individual columns
samples2_matrix <- as.matrix(samples2)

attack_means <- sapply(
  1:n_teams,
  function(j) mean(samples2_matrix[, paste0("attack[", j, "]")])
)

defence_means <- sapply(
  1:n_teams,
  function(j) mean(samples2_matrix[, paste0("defence[", j, "]")])
)

team_strength <- data.frame(
  Team = teams,
  Attack = attack_means,
  Defence = defence_means
)

# sorted by attack, just to eyeball who the model thinks is strongest
team_strength[order(-team_strength$Attack), ]


# ---- 5. MCMC diagnostics --------------------------------------------------

# Gelman-Rubin: values close to 1 mean the chains agree with each other,
# which is what I want to see for convergence
gelman_model2 <- gelman.diag(samples2, multivariate = FALSE)
gelman_model2

psrf_model2 <- gelman_model2$psrf
max(psrf_model2[, "Point est."])
max(psrf_model2[, "Upper C.I."])

# effective sample size: tells me how many "independent" draws
# I effectively have, after accounting for autocorrelation
ess_model2 <- effectiveSize(samples2)
summary(ess_model2)

# the 10 worst parameters in terms of ESS, just to keep an eye on them
sort(ess_model2)[1:10]

# checking that the sum-to-zero constraint actually worked
sum(team_strength$Attack)
sum(team_strength$Defence)


# ---- 6. Posterior uncertainty: attack -------------------------------------

attack_summary <- data.frame(
  Team = teams,
  Mean = sapply(
    1:n_teams,
    function(j) mean(samples2_matrix[, paste0("attack[", j, "]")])
  ),
  Lower = sapply(
    1:n_teams,
    function(j) quantile(samples2_matrix[, paste0("attack[", j, "]")], 0.025)
  ),
  Upper = sapply(
    1:n_teams,
    function(j) quantile(samples2_matrix[, paste0("attack[", j, "]")], 0.975)
  )
)

# from weakest to strongest attack, makes the plot easier to read
attack_summary <- attack_summary[order(attack_summary$Mean), ]
attack_summary

# I switched this from the base R dot-and-whisker plot to ggplot,
# it's much nicer to look at and easier to color/theme
attack_summary$Team <- factor(attack_summary$Team, levels = attack_summary$Team)

ggplot(attack_summary, aes(x = Mean, y = Team)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = Lower, xmax = Upper), height = 0, color = my_blue, linewidth = 0.8) +
  geom_point(size = 2.8, color = my_blue) +
  labs(
    title = "Posterior Attack Strength - Serie A 2025/26",
    x = "Latent attacking strength",
    y = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid.minor = element_blank()
  )


# ---- 7. Posterior uncertainty: defence -------------------------------------

defence_summary <- data.frame(
  Team = teams,
  Mean = sapply(
    1:n_teams,
    function(j) mean(samples2_matrix[, paste0("defence[", j, "]")])
  ),
  Lower = sapply(
    1:n_teams,
    function(j) quantile(samples2_matrix[, paste0("defence[", j, "]")], 0.025)
  ),
  Upper = sapply(
    1:n_teams,
    function(j) quantile(samples2_matrix[, paste0("defence[", j, "]")], 0.975)
  )
)

defence_summary <- defence_summary[order(defence_summary$Mean), ]
defence_summary

# same idea as the attack plot above, just with the other color from my palette
defence_summary$Team <- factor(defence_summary$Team, levels = defence_summary$Team)

ggplot(defence_summary, aes(x = Mean, y = Team)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = Lower, xmax = Upper), height = 0, color = my_red, linewidth = 0.8) +
  geom_point(size = 2.8, color = my_red) +
  labs(
    title = "Posterior Defence Strength - Serie A 2025/26",
    x = "Latent defensive strength",
    y = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid.minor = element_blank()
  )


# ---- 8. Attack vs defence map ----------------------------------------------

# merging the two summaries so I can put attack on one axis
# and defence on the other, one point per team
team_map <- merge(
  attack_summary[, c("Team", "Mean")],
  defence_summary[, c("Team", "Mean")],
  by = "Team",
  suffixes = c("_Attack", "_Defence")
)
team_map

ggplot(team_map, aes(x = Mean_Attack, y = Mean_Defence, label = Team)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(size = 3.2, color = my_blue, alpha = 0.85) +
  geom_text_repel(
    size = 3.5,
    max.overlaps = Inf,
    box.padding = 0.5,
    point.padding = 0.3,
    seed = 123
  ) +
  labs(
    title = "Serie A Team Strength Map - Bayesian Model",
    x = "Latent attacking strength",
    y = "Latent defensive strength"
  ) +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))


# ---- 9. Posterior predictive checks ----------------------------------------

# I simulate replicated data from the fitted model, then compare
# these replicated matches to what actually happened in the real data.
# If the model is reasonable, the observed value should fall
# comfortably inside the posterior predictive interval.
ppc_samples <- coda.samples(
  model = model2,
  variable.names = c("home_goals_rep", "away_goals_rep"),
  n.iter = 5000,
  thin = 5
)

ppc_matrix <- as.matrix(ppc_samples)
dim(ppc_matrix)

home_rep <- ppc_matrix[, grep("^home_goals_rep\\[", colnames(ppc_matrix))]
away_rep <- ppc_matrix[, grep("^away_goals_rep\\[", colnames(ppc_matrix))]

# --- check 1: mean goals ---
obs_mean_home <- mean(serieA$FTHG)
obs_mean_away <- mean(serieA$FTAG)

rep_mean_home <- rowMeans(home_rep)
rep_mean_away <- rowMeans(away_rep)

obs_mean_home
quantile(rep_mean_home, c(0.025, 0.50, 0.975))

obs_mean_away
quantile(rep_mean_away, c(0.025, 0.50, 0.975))

# --- check 2: goal variance ---
obs_var_home <- var(serieA$FTHG)
obs_var_away <- var(serieA$FTAG)

rep_var_home <- apply(home_rep, 1, var)
rep_var_away <- apply(away_rep, 1, var)

obs_var_home
quantile(rep_var_home, c(0.025, 0.50, 0.975))

obs_var_away
quantile(rep_var_away, c(0.025, 0.50, 0.975))

# --- check 3: proportion of 0-0 type scorelines ---
obs_zero_home <- mean(serieA$FTHG == 0)
obs_zero_away <- mean(serieA$FTAG == 0)

rep_zero_home <- rowMeans(home_rep == 0)
rep_zero_away <- rowMeans(away_rep == 0)

obs_zero_home
quantile(rep_zero_home, c(0.025, 0.50, 0.975))

obs_zero_away
quantile(rep_zero_away, c(0.025, 0.50, 0.975))

# --- check 4: high scoring games (3 or more goals) ---
obs_high_home <- mean(serieA$FTHG >= 3)
obs_high_away <- mean(serieA$FTAG >= 3)

rep_high_home <- rowMeans(home_rep >= 3)
rep_high_away <- rowMeans(away_rep >= 3)

obs_high_home
quantile(rep_high_home, c(0.025, 0.50, 0.975))

obs_high_away
quantile(rep_high_away, c(0.025, 0.50, 0.975))


# ---- 10. PPC plots: goal distributions --------------------------------------

# I want to compare, for each possible number of goals (0 to 6),
# the observed frequency against what the model predicts.
# Instead of the base R plots I originally had, I built these as
# ggplot bar/point combos, which look a lot cleaner.

goal_values <- 0:6

build_ppc_df <- function(rep_matrix, observed_goals, side_label) {
  
  obs_freq <- sapply(goal_values, function(g) mean(observed_goals == g))
  
  rep_freq <- sapply(goal_values, function(g) rowMeans(rep_matrix == g))
  
  data.frame(
    Goals = goal_values,
    Observed = obs_freq,
    Pred_Mean = colMeans(rep_freq),
    Pred_Lower = apply(rep_freq, 2, quantile, 0.025),
    Pred_Upper = apply(rep_freq, 2, quantile, 0.975),
    Side = side_label
  )
}

ppc_home_df <- build_ppc_df(home_rep, serieA$FTHG, "Home goals")
ppc_away_df <- build_ppc_df(away_rep, serieA$FTAG, "Away goals")

# a small helper so I don't repeat the same ggplot code twice
plot_ppc <- function(df, title_text, bar_color) {
  ggplot(df, aes(x = Goals)) +
    geom_col(aes(y = Observed), fill = bar_color, alpha = 0.6, width = 0.6) +
    geom_errorbar(aes(ymin = Pred_Lower, ymax = Pred_Upper), width = 0.15, color = my_grey) +
    geom_point(aes(y = Pred_Mean), color = "black", size = 2.2) +
    scale_x_continuous(breaks = goal_values) +
    labs(
      title = title_text,
      x = "Number of goals",
      y = "Proportion of matches"
    ) +
    theme_minimal(base_size = 13) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5))
}

# bars = observed data, black dots + error bars = posterior predictive mean and 95% interval
plot_ppc(ppc_home_df, "Posterior Predictive Check - Home Goals", my_blue)
plot_ppc(ppc_away_df, "Posterior Predictive Check - Away Goals", my_red)


# ---- 11. Parameter recovery study --------------------------------------------

# The idea here: I simulate fake data from known ("true") parameters,
# fit the same model to this fake data, and check whether I can
# recover the true values. This is a good sanity check that the
# model and the JAGS code are actually working correctly.

set.seed(123)

N_sim <- nrow(serieA)
n_teams_sim <- n_teams

# these are the "ground truth" values I'm going to try to recover
mu_true <- 0.10
home_adv_true <- 0.12
sigma_attack_true <- 0.30
sigma_defence_true <- 0.20

attack_true_raw <- rnorm(n_teams_sim, mean = 0, sd = sigma_attack_true)
defence_true_raw <- rnorm(n_teams_sim, mean = 0, sd = sigma_defence_true)

# same sum-to-zero trick as in the model itself
attack_true <- attack_true_raw - mean(attack_true_raw)
defence_true <- defence_true_raw - mean(defence_true_raw)

sum(attack_true)
sum(defence_true)

# I keep the real fixture list (who played who) so the simulated
# data has the same structure as the real season
home_team_sim <- serieA$home_id
away_team_sim <- serieA$away_id

lambda_home_true <- exp(
  mu_true +
    home_adv_true +
    attack_true[home_team_sim] -
    defence_true[away_team_sim]
)

lambda_away_true <- exp(
  mu_true +
    attack_true[away_team_sim] -
    defence_true[home_team_sim]
)

home_goals_sim <- rpois(N_sim, lambda_home_true)
away_goals_sim <- rpois(N_sim, lambda_away_true)

# quick check that the simulated goals look reasonable
mean(home_goals_sim)
mean(away_goals_sim)
var(home_goals_sim)
var(away_goals_sim)


# ---- 12. Fitting the model on the simulated data ------------------------------

jags_data_recovery <- list(
  N = N_sim,
  n_teams = n_teams_sim,
  
  home_goals = home_goals_sim,
  away_goals = away_goals_sim,
  
  home_team = home_team_sim,
  away_team = away_team_sim
)

# I fit exactly the same model as before, just on the fake data
model_recovery <- jags.model(
  textConnection(model2_string),
  data = jags_data_recovery,
  n.chains = 4,
  n.adapt = 2000
)

update(model_recovery, n.iter = 10000)

samples_recovery <- coda.samples(
  model = model_recovery,
  variable.names = c(
    "mu",
    "home_adv",
    "sigma_attack",
    "sigma_defence",
    "attack",
    "defence"
  ),
  n.iter = 20000,
  thin = 5
)

summary(samples_recovery)


# ---- 13. Checking global parameter recovery -----------------------------------

recovery_matrix <- as.matrix(samples_recovery)

global_recovery <- data.frame(
  Parameter = c("mu", "home_adv", "sigma_attack", "sigma_defence"),
  
  True = c(mu_true, home_adv_true, sigma_attack_true, sigma_defence_true),
  
  Posterior_Mean = c(
    mean(recovery_matrix[, "mu"]),
    mean(recovery_matrix[, "home_adv"]),
    mean(recovery_matrix[, "sigma_attack"]),
    mean(recovery_matrix[, "sigma_defence"])
  ),
  
  Lower_95 = c(
    quantile(recovery_matrix[, "mu"], 0.025),
    quantile(recovery_matrix[, "home_adv"], 0.025),
    quantile(recovery_matrix[, "sigma_attack"], 0.025),
    quantile(recovery_matrix[, "sigma_defence"], 0.025)
  ),
  
  Upper_95 = c(
    quantile(recovery_matrix[, "mu"], 0.975),
    quantile(recovery_matrix[, "home_adv"], 0.975),
    quantile(recovery_matrix[, "sigma_attack"], 0.975),
    quantile(recovery_matrix[, "sigma_defence"], 0.975)
  )
)

# if the model is working, "True" should fall inside [Lower_95, Upper_95]
global_recovery


# ---- 14. Checking team-level parameter recovery --------------------------------

attack_recovered <- sapply(
  1:n_teams_sim,
  function(j) mean(recovery_matrix[, paste0("attack[", j, "]")])
)

defence_recovered <- sapply(
  1:n_teams_sim,
  function(j) mean(recovery_matrix[, paste0("defence[", j, "]")])
)

team_recovery <- data.frame(
  Team = teams,
  Attack_True = attack_true,
  Attack_Recovered = attack_recovered,
  Defence_True = defence_true,
  Defence_Recovered = defence_recovered
)

team_recovery

# correlation between true and recovered values, close to 1 = good recovery
cor_attack <- cor(team_recovery$Attack_True, team_recovery$Attack_Recovered)
cor_defence <- cor(team_recovery$Defence_True, team_recovery$Defence_Recovered)

cor_attack
cor_defence


# ---- 15. Recovery plots ----------------------------------------------------------

# for a perfect recovery all points would sit exactly on the dashed y = x line
attack_recovery_df <- data.frame(
  Team = teams,
  True = attack_true,
  Recovered = attack_recovered
)

ggplot(attack_recovery_df, aes(x = True, y = Recovered, label = Team)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
  geom_point(size = 3, color = my_blue, alpha = 0.85) +
  geom_text_repel(
    size = 3.5,
    max.overlaps = Inf,
    box.padding = 0.5,
    point.padding = 0.3,
    seed = 123
  ) +
  labs(
    title = paste0("Attack Parameter Recovery (r = ", round(cor_attack, 2), ")"),
    x = "True attacking strength",
    y = "Recovered attacking strength"
  ) +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

defence_recovery_df <- data.frame(
  Team = teams,
  True = defence_true,
  Recovered = defence_recovered
)

ggplot(defence_recovery_df, aes(x = True, y = Recovered, label = Team)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
  geom_point(size = 3, color = my_red, alpha = 0.85) +
  geom_text_repel(
    size = 3.5,
    max.overlaps = Inf,
    box.padding = 0.5,
    point.padding = 0.3,
    seed = 123
  ) +
  labs(
    title = paste0("Defence Parameter Recovery (r = ", round(cor_defence, 2), ")"),
    x = "True defensive strength",
    y = "Recovered defensive strength"
  ) +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))


# ---- 16. Model comparison with DIC -------------------------------------------

# DIC balances model fit (deviance) against model complexity (penalty),
# lower DIC = better trade-off between the two
dic_model1 <- dic.samples(model1, n.iter = 10000, thin = 5, type = "pD")
dic_model1

dic_model2 <- dic.samples(model2, n.iter = 10000, thin = 5, type = "pD")
dic_model2

# I put the results together manually (from the dic.samples output above)
# to make the final comparison easy to read
dic_comparison <- data.frame(
  Model = c("Model 1", "Model 2"),
  Mean_Deviance = c(2183, 2076),
  Penalty = c(2.013, 30.16),
  DIC = c(2185, 2107)
)

dic_comparison

# Model 2 has more parameters (higher penalty) but still wins overall,
# so the extra complexity of team-specific attack/defence is worth it
delta_DIC <- 2185 - 2107
delta_DIC

