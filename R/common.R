# =============================================================================
# common.R  -  everything the numbered scripts share
#
# Data, priors, model formulas, a helper to fit and cache a model, the Weibull
# formulas and the plot style. Every numbered script starts with
#   source("R/common.R")
# This file is not meant to be run on its own.
# =============================================================================

library(survival)   # the retinopathy data and Kaplan-Meier curves
library(brms)       # Bayesian regression models (writes and runs the Stan code)
library(posterior)  # working with posterior draws
library(bayesplot)  # diagnostic and posterior predictive plots
library(ggplot2)
library(dplyr)

options(brms.backend = "cmdstanr", mc.cores = 4)
options(posterior.num_args = list(digits = 2))   # print 2 significant digits

SEED <- 2026        # one seed for every random step, so all results can be reproduced

for (folder in c("fits", "results", "figures")) dir.create(folder, showWarnings = FALSE)


# ---- data --------------------------------------------------------------------
# One row per eye. futime = months to vision loss or end of follow-up, minus 6.5
# (see README), status = 1 if vision loss was observed.
data(retinopathy, package = "survival")
data_eyes <- retinopathy |>
  mutate(
    censored = 1 - status,           # brms needs 1 = censored (vision loss not yet seen)
    risk_c   = risk - mean(risk),    # risk score centred at its mean
    type     = factor(type),         # juvenile (reference level), adult
    laser    = factor(laser)         # xenon (reference level), argon
  )

time_label <- "months after treatment, minus 6.5"   # x-axis label for every time axis


# ---- model formulas ----------------------------------------------------------
# "futime | cens(censored)" tells brms that futime is a right-censored time.
# M1 pooled, M2 + patient effect (1 | id), M3 + treatment interactions
formula_m1 <- bf(futime | cens(censored) ~ trt + type + laser + risk_c)
formula_m2 <- bf(futime | cens(censored) ~ trt + type + laser + risk_c + (1 | id))
formula_m3 <- bf(futime | cens(censored) ~ trt * type + trt * laser + risk_c + (1 | id))


# ---- priors ------------------------------------------------------------------
# brms models log(mean time to vision loss in months) = Intercept + b * predictors,
# so exp(b) is a time ratio: b > 0 means vision loss happens later.
# The Intercept prior is for an average eye (brms centres the predictors).
#   Intercept: log(60), i.e. mean ~5 years; 95% between ~8 months and ~40 years
#   b:         95% of time ratios between 1/4.4 and 4.4
#   shape:     mean 1 (constant hazard), 90% between 0.34 and 1.94
priors_pooled <- c(
  prior(normal(4.1, 1),  class = Intercept),
  prior(normal(0, 0.75), class = b),
  prior(gamma(4, 4),     class = shape)
)
priors_hierarchical <- c(
  priors_pooled,
  prior(exponential(2), class = sd)   # sd of patient effects (log-time scale), mean 0.5
)

# much wider priors, used only in the prior sensitivity analysis (05)
priors_pooled_wide <- c(
  prior(normal(4.1, 2), class = Intercept),
  prior(normal(0, 2),   class = b),
  prior(gamma(1, 0.5),  class = shape)
)
priors_hierarchical_wide <- c(
  priors_pooled_wide,
  prior(exponential(0.5), class = sd)
)


# ---- fitting -----------------------------------------------------------------
# Fit a Weibull survival model and save it as fits/<name>.rds. Next time the saved
# fit is loaded instead; it is refitted only if the data, formula or priors change.
fit_model <- function(formula, priors, name) {
  brm(formula, data = data_eyes, family = weibull(), prior = priors,
      chains = 4, iter = 2000, warmup = 1000, seed = SEED, refresh = 0,
      file = file.path("fits", name), file_refit = "on_change")
}

# the three main fits, as saved by 03_fit_models.R
load_fits <- function() {
  list(M1 = readRDS("fits/m1.rds"),
       M2 = readRDS("fits/m2.rds"),
       M3 = readRDS("fits/m3.rds"))
}


# ---- Weibull formulas --------------------------------------------------------
# brms parameterises the Weibull by its mean: scale = mean / gamma(1 + 1/shape).
weibull_scale <- function(log_mean, shape) exp(log_mean) / gamma(1 + 1 / shape)

# probability of NO vision loss by time t
weibull_survival <- function(t, log_mean, shape) {
  exp(-(t / weibull_scale(log_mean, shape))^shape)
}

# median time to vision loss
weibull_median <- function(log_mean, shape) {
  weibull_scale(log_mean, shape) * log(2)^(1 / shape)
}


# ---- plot style --------------------------------------------------------------
# one style for every figure: white background, black text
theme_project <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(text = element_text(colour = "black"),
          axis.text = element_text(colour = "black"),
          plot.title = element_text(colour = "black", face = "bold", size = base_size),
          panel.grid.minor = element_blank(),
          legend.background = element_rect(fill = "white", colour = NA),
          plot.background = element_rect(fill = "white", colour = NA),
          strip.background = element_rect(fill = "grey92", colour = "grey60"))
}

colours_treatment <- c(untreated = "#eb6834", treated = "#2a78d6")
