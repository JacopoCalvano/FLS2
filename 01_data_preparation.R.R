library(rjags)
library(coda)


# FSL II Final Project
# Bayesian Hierarchical Modelling of Serie A Football Scores

# This first part is just about loading and cleaning the data,
# before I move on to building the actual JAGS models.


# ---- 1. Loading the data ---------------------------------------------

serieA_raw <- read.csv("SerieA_2025_2026 copy.csv")

# quick look to make sure the file loaded correctly
dim(serieA_raw)
head(serieA_raw)


# ---- 2. Selecting the variables I actually need ------------------------

# I don't need every column from the raw file (odds, referee, etc.),
# just the match info and the full-time results
serieA <- serieA_raw[, c(
  "Date",
  "HomeTeam",
  "AwayTeam",
  "FTHG",
  "FTAG",
  "FTR"
)]

head(serieA)
str(serieA)

# always worth checking for missing values before modelling
colSums(is.na(serieA))

# number of matches in the dataset
nrow(serieA)


# ---- 3. Exploring the teams -------------------------------------------

# I get the list of teams from both home and away columns combined,
# sorted alphabetically so it's easy to read
teams <- sort(unique(c(serieA$HomeTeam, serieA$AwayTeam)))
length(teams)
teams


# ---- 4. Basic exploratory stats on goals -------------------------------

# just a first look at the goal-scoring behaviour, this also helps
# me judge later whether a Poisson model is a reasonable choice
# (for Poisson data, mean and variance should be roughly similar)
mean(serieA$FTHG)
var(serieA$FTHG)

mean(serieA$FTAG)
var(serieA$FTAG)


# ---- 5. Encoding teams as numeric ids -----------------------------------

# JAGS needs numeric indices rather than team names, so I map each
# team name to an integer id from 1 to n_teams
n_teams <- length(teams)

serieA$home_id <- match(serieA$HomeTeam, teams)
serieA$away_id <- match(serieA$AwayTeam, teams)

# I build this little lookup table so I can always check which id
# corresponds to which team later on
team_index <- data.frame(
  id = 1:n_teams,
  team = teams
)

team_index