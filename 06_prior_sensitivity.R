# Prior Sensitivity Analysis
# Model 2 with alternative, tighter priors

library(rjags)
library(coda)

# Same structure as Model 2, only the priors change
model2_sensitivity_string <- "
model {

  for (i in 1:N) {

    home_goals[i] ~ dpois(lambda_home[i])
    away_goals[i] ~ dpois(lambda_away[i])

    log(lambda_home[i]) <-
      mu +
      home_adv +
      attack[home_team[i]] -
      defence[away_team[i]]

    log(lambda_away[i]) <-
      mu +
      attack[away_team[i]] -
      defence[home_team[i]]
  }

  for (j in 1:n_teams) {
    attack_raw[j] ~ dnorm(0, tau_attack)
    defence_raw[j] ~ dnorm(0, tau_defence)
  }

  # sum-to-zero constraint for identifiability
  mean_attack <- mean(attack_raw[])
  mean_defence <- mean(defence_raw[])

  for (j in 1:n_teams) {
    attack[j] <- attack_raw[j] - mean_attack
    defence[j] <- defence_raw[j] - mean_defence
  }

  # tighter priors than the original model, to test sensitivity
  mu ~ dnorm(0, 1)
  home_adv ~ dnorm(0, 4)

  sigma_attack ~ dnorm(0, 4) T(0, )
  sigma_defence ~ dnorm(0, 4) T(0, )

  tau_attack <- 1 / pow(sigma_attack, 2)
  tau_defence <- 1 / pow(sigma_defence, 2)
}
"

model2_sensitivity <- jags.model(
  textConnection(model2_sensitivity_string),
  data = jags_data_2,
  n.chains = 4,
  n.adapt = 2000
)

update(model2_sensitivity, n.iter = 10000)

samples2_sensitivity <- coda.samples(
  model = model2_sensitivity,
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

summary(samples2_sensitivity)

sens_matrix <- as.matrix(samples2_sensitivity)

# original vs alternative-prior posterior means, for the global parameters
prior_comparison <- data.frame(
  Parameter = c("mu", "home_adv", "sigma_attack", "sigma_defence"),
  
  Original = c(
    mean(samples2_matrix[, "mu"]),
    mean(samples2_matrix[, "home_adv"]),
    mean(samples2_matrix[, "sigma_attack"]),
    mean(samples2_matrix[, "sigma_defence"])
  ),
  
  Alternative_Priors = c(
    mean(sens_matrix[, "mu"]),
    mean(sens_matrix[, "home_adv"]),
    mean(sens_matrix[, "sigma_attack"]),
    mean(sens_matrix[, "sigma_defence"])
  )
)

prior_comparison

attack_sens <- sapply(
  1:n_teams,
  function(j) mean(sens_matrix[, paste0("attack[", j, "]")])
)

defence_sens <- sapply(
  1:n_teams,
  function(j) mean(sens_matrix[, paste0("defence[", j, "]")])
)

# attack_means / defence_means come from the original Model 2 fit
team_prior_sensitivity <- data.frame(
  Team = teams,
  Attack_Original = attack_means,
  Attack_Alternative = attack_sens,
  Defence_Original = defence_means,
  Defence_Alternative = defence_sens
)

team_prior_sensitivity

# close to 1 means the priors aren't changing the team rankings much
cor_attack_prior <- cor(
  team_prior_sensitivity$Attack_Original,
  team_prior_sensitivity$Attack_Alternative
)

cor_defence_prior <- cor(
  team_prior_sensitivity$Defence_Original,
  team_prior_sensitivity$Defence_Alternative
)

cor_attack_prior
cor_defence_prior

attack_diff <- abs(
  team_prior_sensitivity$Attack_Original - team_prior_sensitivity$Attack_Alternative
)

defence_diff <- abs(
  team_prior_sensitivity$Defence_Original - team_prior_sensitivity$Defence_Alternative
)

mean(attack_diff)
mean(defence_diff)

max(attack_diff)
max(defence_diff)