# =============================================================================
# 05_prior_sensitivity.R  -  prior sensitivity analysis for all three models
#
# Part A  power-scaling (priorsense package): the prior, or the likelihood, is raised
#         to a power slightly below and above 1, and the change in the posterior is
#         measured. Sensitive to the prior AND the likelihood = possible prior-data
#         conflict; sensitive to the prior only = the data say little about it.
# Part B  refit every model with the much wider priors from common.R and compare
#         the key quantities with the main fits.
#
# Outputs
#   results/05_priorsense_m1.csv, _m2.csv, _m3.csv   power-scaling diagnostics
#   results/05_sensitivity_refit.csv                 key quantities, main vs wide priors
#   figures/05_powerscale_m3.png                     power-scaling plot for M3
#   figures/05_sensitivity_refit.png                 main vs wide priors
#
# Needs the fits from 03_fit_models.R. Run:  source("R/05_prior_sensitivity.R")
# =============================================================================

source("R/common.R")
library(priorsense)

fits <- load_fits()


# ---- A. power-scaling --------------------------------------------------------
variables_m1 <- c("b_trt", "b_typeadult", "b_laserargon", "b_risk_c", "shape")
variables_m2 <- c(variables_m1, "sd_id__Intercept")
variables_m3 <- c(variables_m2, "b_trt:typeadult", "b_trt:laserargon")

powerscale <- list(
  m1 = powerscale_sensitivity(fits$M1, variable = variables_m1),
  m2 = powerscale_sensitivity(fits$M2, variable = variables_m2),
  m3 = powerscale_sensitivity(fits$M3, variable = variables_m3)
)
for (model in names(powerscale)) {
  cat(sprintf("\n==== Power-scaling sensitivity: %s ====\n", toupper(model)))
  print(powerscale[[model]])
  write.csv(as.data.frame(powerscale[[model]]),
            sprintf("results/05_priorsense_%s.csv", model), row.names = FALSE)
}

plot_powerscale <- powerscale_plot_dens(
  fits$M3, variable = c("b_trt", "b_trt:typeadult", "sd_id__Intercept", "shape")
) + theme_project()
ggsave("figures/05_powerscale_m3.png", plot_powerscale,
       width = 12, height = 6, dpi = 150, bg = "white")


# ---- B. refit with wider priors ----------------------------------------------
fits_wide <- list(
  M1 = fit_model(formula_m1, priors_pooled_wide,       "m1_wide"),
  M2 = fit_model(formula_m2, priors_hierarchical_wide, "m2_wide"),
  M3 = fit_model(formula_m3, priors_hierarchical_wide, "m3_wide")
)

# convergence of the refits (reported together with the main fits)
refit_convergence <- function(fit) {
  diagnostics <- summarise_draws(as_draws_df(fit), "rhat", "ess_bulk") |>
    filter(!variable %in% c("lp__", "lprior"))
  sampler <- nuts_params(fit)
  data.frame(max_rhat     = round(max(diagnostics$rhat, na.rm = TRUE), 3),
             min_bulk_ess = round(min(diagnostics$ess_bulk, na.rm = TRUE)),
             divergences  = sum(sampler$Value[sampler$Parameter == "divergent__"]))
}
cat("\n==== Convergence of the wide-prior refits ====\n")
print(bind_rows(lapply(fits_wide, refit_convergence), .id = "model"), row.names = FALSE)

# key quantities of a model: median and 90% interval of each
key_quantities <- function(fit, model, prior_label) {
  draws <- as_draws_df(fit)
  quantities <- list("Weibull shape" = draws$shape)
  if (model == "M3") {
    quantities[["time ratio, juvenile onset"]]     <- exp(draws$b_trt)
    quantities[["time ratio, adult onset"]] <- exp(draws$b_trt + draws$`b_trt:typeadult`)
    quantities[["extra effect in adults (ratio)"]] <- exp(draws$`b_trt:typeadult`)
    quantities[["argon vs xenon (ratio)"]]         <- exp(draws$`b_trt:laserargon`)
  } else {
    quantities[["time ratio, treated / untreated"]] <- exp(draws$b_trt)
  }
  if (model != "M1") quantities[["sd of patient effects"]] <- draws$sd_id__Intercept

  bind_rows(lapply(names(quantities), function(name) {
    q <- quantile(quantities[[name]], c(0.05, 0.5, 0.95))
    data.frame(model = model, prior = prior_label, quantity = name,
               q5 = round(q[[1]], 2), median = round(q[[2]], 2), q95 = round(q[[3]], 2))
  }))
}
sensitivity <- bind_rows(lapply(names(fits), function(model) {
  bind_rows(key_quantities(fits[[model]],      model, "main priors"),
            key_quantities(fits_wide[[model]], model, "wide priors"))
}))

write.csv(sensitivity, "results/05_sensitivity_refit.csv", row.names = FALSE)
cat("\n==== Main vs wide priors (median and 90% interval) ====\n")
print(sensitivity, row.names = FALSE)

plot_refit <- sensitivity |>
  mutate(panel = paste0(model, ": ", quantity),
         panel = factor(panel, levels = unique(panel))) |>   # keep the table order
  ggplot(aes(x = median, y = prior, colour = prior)) +
  geom_pointrange(aes(xmin = q5, xmax = q95)) +
  facet_wrap(~ panel, scales = "free_x", ncol = 4) +
  scale_colour_manual(values = c("main priors" = "#2a78d6", "wide priors" = "#eb6834")) +
  labs(title = "Sensitivity of the results to the priors (median, 90% credible interval)",
       x = NULL, y = NULL) +
  theme_project() + theme(legend.position = "none")
ggsave("figures/05_sensitivity_refit.png", plot_refit,
       width = 13, height = 7, dpi = 150, bg = "white")
cat("\nSaved results/05_*.csv, figures/05_powerscale_m3.png,",
    "figures/05_sensitivity_refit.png\n")
