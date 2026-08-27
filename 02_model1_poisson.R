# Model 1 - Bayesian Poisson Model
# Serie A 2025/2026
#
# This is my baseline model: just one global mean and one home
# advantage term, no team-specific effects yet. I'll compare this
# against Model 2 later using DIC.

library(rjags)
library(coda)
library(ggplot2)


# ---- 1. Preparing the data for JAGS -----------------------------------

jags_data_1 <- list(
  N = nrow(serieA),
  home_goals = serieA$FTHG,
  away_goals = serieA$FTAG
)


# ---- 2. Defining the model ---------------------------------------------

# Very simple structure: every team shares the same scoring rate,
# and home teams just get a fixed boost (home_adv) on top of it.
model1_string <- "
model {

  for (i in 1:N) {

    # observed goals
    home_goals[i] ~ dpois(lambda_home[i])
    away_goals[i] ~ dpois(lambda_away[i])

    # expected goal rates (log-link)
    log(lambda_home[i]) <- mu + home_adv
    log(lambda_away[i]) <- mu
  }

  # weakly informative priors
  mu ~ dnorm(0, 0.01)
  home_adv ~ dnorm(0, 0.01)
}
"


# ---- 3. Fitting the model ------------------------------------------------

model1 <- jags.model(
  textConnection(model1_string),
  data = jags_data_1,
  n.chains = 4,
  n.adapt = 1000
)

# burn-in, so the chains have time to settle before I start sampling
update(model1, n.iter = 5000)

samples1 <- coda.samples(
  model = model1,
  variable.names = c("mu", "home_adv"),
  n.iter = 10000,
  thin = 2
)

summary(samples1)


# ---- 4. Traceplots and posterior densities -------------------------------

# I switched the default coda plot(samples1) for a ggplot version:
# traceplots on top of each other look messy in base R, this way
# I get one clean panel per chain/parameter with a shared style.
samples1_df <- as.data.frame(as.matrix(samples1))
samples1_df$chain <- rep(1:4, each = nrow(samples1_df) / 4)
samples1_df$iteration <- rep(1:(nrow(samples1_df) / 4), times = 4)

# traceplot for mu
ggplot(samples1_df, aes(x = iteration, y = mu, color = factor(chain))) +
  geom_line(alpha = 0.7) +
  labs(
    title = "Traceplot - mu",
    x = "Iteration",
    y = expression(mu),
    color = "Chain"
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

# traceplot for home_adv
ggplot(samples1_df, aes(x = iteration, y = home_adv, color = factor(chain))) +
  geom_line(alpha = 0.7) +
  labs(
    title = "Traceplot - home advantage",
    x = "Iteration",
    y = "home_adv",
    color = "Chain"
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

# posterior density for mu
ggplot(samples1_df, aes(x = mu)) +
  geom_density(fill = "#2C7FB8", alpha = 0.6) +
  labs(
    title = "Posterior Density - mu",
    x = expression(mu),
    y = "Density"
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

# posterior density for home_adv
ggplot(samples1_df, aes(x = home_adv)) +
  geom_density(fill = "#D7263D", alpha = 0.6) +
  labs(
    title = "Posterior Density - Home Advantage",
    x = "home_adv",
    y = "Density"
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))


# ---- 5. MCMC diagnostics --------------------------------------------------

# Gelman-Rubin: values close to 1 tell me the 4 chains agree with
# each other, which is what I want to see for convergence
gelman.diag(samples1)

# effective sample size: how many "independent" draws I effectively have
effectiveSize(samples1)

# autocorrelation: high autocorrelation would mean I need more
# thinning or more iterations to get reliable estimates
autocorr.diag(samples1)


# ---- 6. Posterior probability of a positive home advantage -----------------

# instead of just looking at the credible interval, I can directly
# ask: in what proportion of posterior draws is home_adv > 0?
samples_matrix <- as.matrix(samples1)
mean(samples_matrix[, "home_adv"] > 0)