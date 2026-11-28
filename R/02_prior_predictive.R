# =============================================================================
# 02_prior_predictive.R  -  prior predictive check
#
# Samples from the priors of the hierarchical model M2 only (no data), and checks
# what the priors imply in months and probabilities before we look at the posterior.
#
# Outputs
#   figures/02_prior_predictive.png   simulated survival curves, prior median time,
#                                     prior time ratio of treatment
#   results/02_prior_check.csv        share of implausible prior median times, for our
#                                     priors and for the much wider priors
#   (prints a table of prior quantiles)
#
# Run from the project folder:  source("R/02_prior_predictive.R")
# =============================================================================

source("R/common.R")

# ---- sample from the priors only ---------------------------------------------
fit_m2_prior <- brm(formula_m2, data = data_eyes, family = weibull(),
                    prior = priors_hierarchical, sample_prior = "only",
                    chains = 4, iter = 1000, seed = SEED, refresh = 0)
draws_m2_prior <- as_draws_df(fit_m2_prior)


# ---- what do the priors imply? -----------------------------------------------
# For a typical eye: untreated (or treated), juvenile onset, xenon, average risk score,
# patient effect 0. b_Intercept is the log mean time of exactly this eye.
log_mean_untreated <- draws_m2_prior$b_Intercept
log_mean_treated   <- draws_m2_prior$b_Intercept + draws_m2_prior$b_trt
shape              <- draws_m2_prior$shape
median_untreated   <- weibull_median(log_mean_untreated, shape)

loss_60_untreated <- 1 - weibull_survival(60, log_mean_untreated, shape)
loss_60_treated   <- 1 - weibull_survival(60, log_mean_treated, shape)

quantiles <- function(x) round(quantile(x, c(0.05, 0.25, 0.5, 0.75, 0.95)), 2)
prior_table <- rbind(
  "median time to vision loss, untreated (months)" = quantiles(median_untreated),
  "P(vision loss by 60 months), untreated"         = quantiles(loss_60_untreated),
  "P(vision loss by 60 months), treated"           = quantiles(loss_60_treated),
  "time ratio treated / untreated"                 = quantiles(exp(draws_m2_prior$b_trt)),
  "Weibull shape"                                  = quantiles(shape),
  "sd of patient effects (log scale)"   = quantiles(draws_m2_prior$sd_id__Intercept)
)
cat("\nWhat the priors imply (5%, 25%, 50%, 75%, 95% quantiles):\n")
print(prior_table)


# ---- figure ------------------------------------------------------------------
# survival curves of data sets simulated from the prior, against the observed data;
# simulated times are capped at 200 months so that the plot stays readable
yrep <- posterior_predict(fit_m2_prior, ndraws = 100)
yrep_capped <- pmin(yrep, 200)

plot_curves <- ppc_km_overlay(data_eyes$futime, yrep_capped[1:50, ],
                              status_y = data_eyes$status) +
  coord_cartesian(xlim = c(0, 80)) +
  labs(title = "Prior predictive: survival curves vs observed data",
       x = time_label, y = "share of eyes without vision loss") +
  theme_project() + theme(legend.position = c(0.85, 0.85), legend.title = element_blank())

# median time to vision loss on a log axis (all draws shown); the breaks are in months
plot_median <- ggplot(data.frame(median = median_untreated), aes(median)) +
  geom_histogram(bins = 60, fill = "#2a78d6", alpha = 0.7) +
  scale_x_log10(breaks = c(1 / (30 * 24 * 60), 1 / (30 * 24), 1 / 30, 1, 120),
                labels = c("1 minute", "1 hour", "1 day", "1 month", "10 years")) +
  labs(title = "Prior: median time to vision loss (untreated eye)",
       x = NULL, y = "draws") +
  theme_project()

plot_time_ratio <- ggplot(data.frame(time_ratio = exp(draws_m2_prior$b_trt)),
                          aes(time_ratio)) +
  geom_histogram(bins = 50, fill = "#eb6834", colour = "white", linewidth = 0.2) +
  scale_x_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 10)) +
  geom_vline(xintercept = 1, linetype = 2) +
  labs(title = "Prior: time ratio of laser treatment",
       x = "time ratio (log scale)", y = "draws") +
  theme_project()

figure <- bayesplot_grid(plot_curves, plot_median, plot_time_ratio,
                         grid_args = list(nrow = 1))
ggsave("figures/02_prior_predictive.png", figure,
       width = 16, height = 4.8, dpi = 150, bg = "white")
cat("\nSaved figures/02_prior_predictive.png\n")


# ---- our priors compared with much wider priors ------------------------------
# Share of prior draws whose median time to vision loss is implausible: shorter than
# one day or longer than 100 years. The wider priors are those of the sensitivity
# analysis (05).
fit_m2_prior_wide <- brm(formula_m2, data = data_eyes, family = weibull(),
                         prior = priors_hierarchical_wide, sample_prior = "only",
                         chains = 4, iter = 1000, seed = SEED, refresh = 0)
draws_wide <- as_draws_df(fit_m2_prior_wide)
median_untreated_wide <- weibull_median(draws_wide$b_Intercept, draws_wide$shape)

share_implausible <- function(median_months) {
  mean(median_months < 1 / 30 | median_months > 1200)   # 1 day, 100 years (in months)
}
prior_check <- data.frame(
  priors = c("main", "wide"),
  share_implausible = round(c(share_implausible(median_untreated),
                              share_implausible(median_untreated_wide)), 3)
)
write.csv(prior_check, "results/02_prior_check.csv", row.names = FALSE)
cat("\n==== Share of prior draws with a median time < 1 day or > 100 years ====\n")
print(prior_check, row.names = FALSE)
cat("\nSaved results/02_prior_check.csv\n")
