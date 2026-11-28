# =============================================================================
# 05_prior_sensitivity.R  -  prior sensitivity analysis for ALL models (M1, M2, M3)
#
# Part A  power-scaling sensitivity with priorsense (Kallioinen et al. 2023):
#         each prior / the likelihood is raised to a power close to 1 and the change
#         in the posterior is measured. Diagnosis per parameter:
#           prior-data conflict  = sensitive to both prior and likelihood
#           weak likelihood      = sensitive to prior, not to likelihood
# Part B  refit M1, M2 and M3 with the WIDER priors from R/common.R and compare
#         the key quantities with the main-prior fits.
#
# Outputs
#   results/05_priorsense_m1.csv, results/05_priorsense_m2.csv, results/05_priorsense_m3.csv
#   results/05_sensitivity_refit.csv
#   figures/05_powerscale_m3.png
#   figures/05_sensitivity_refit.png
#
# Needs the fits from 03_fit_models.R. Run:  source("R/05_prior_sensitivity.R")
# =============================================================================

source("R/common.R")
library(posterior)
library(priorsense)
library(dplyr)

options(brms.backend = "cmdstanr", mc.cores = 4)
m1 <- readRDS("fits/m1.rds"); m2 <- readRDS("fits/m2.rds"); m3 <- readRDS("fits/m3.rds")

# ---- A. power-scaling sensitivity ------------------------------------------------
key_vars_m1 <- c("b_trt", "b_typeadult", "b_laserargon", "b_risk_c", "shape")
key_vars_m2 <- c(key_vars_m1, "sd_id__Intercept")
key_vars_m3 <- c(key_vars_m2, "b_trt:typeadult", "b_trt:laserargon")

ps <- list(
  m1 = powerscale_sensitivity(m1, variable = key_vars_m1),
  m2 = powerscale_sensitivity(m2, variable = key_vars_m2),
  m3 = powerscale_sensitivity(m3, variable = key_vars_m3)
)
for (nm in names(ps)) {
  cat(sprintf("\n==== priorsense: %s ====\n", toupper(nm))); print(ps[[nm]])
  write.csv(as.data.frame(ps[[nm]]), sprintf("results/05_priorsense_%s.csv", nm), row.names = FALSE)
}

p7 <- powerscale_plot_dens(m3, variable = c("b_trt", "b_trt:typeadult", "sd_id__Intercept", "shape")) +
  theme_project()
ggsave("figures/05_powerscale_m3.png", p7, width = 12, height = 6, dpi = 150, bg = "white")

# ---- B. refit every model with wider priors ----------------------------------------
fit_wide <- function(formula, prior, name) {
  brm(formula, data = d, family = weibull(), prior = prior,
      chains = 4, iter = 2000, warmup = 1000, seed = 2026, refresh = 0,
      file = file.path("fits", name), file_refit = "on_change")
}
m1_wide <- fit_wide(f_m1, priors_wide, "m1_wide")
m2_wide <- fit_wide(f_m2, c(priors_wide, prior_sd_wide), "m2_wide")
m3_wide <- fit_wide(f_m3, c(priors_wide, prior_sd_wide), "m3_wide")

# convergence of the wide-prior refits (reported alongside the main fits)
conv_wide <- do.call(rbind, lapply(list(M1 = m1_wide, M2 = m2_wide, M3 = m3_wide), function(m) {
  s  <- summarise_draws(as_draws_df(m), "rhat", "ess_bulk", "ess_tail")
  s  <- s[!grepl("^(lp__|lprior)", s$variable), ]
  np <- nuts_params(m)
  data.frame(max_rhat = round(max(s$rhat, na.rm = TRUE), 3),
             min_bulk_ess = round(min(s$ess_bulk, na.rm = TRUE)),
             divergences = sum(np$Value[np$Parameter == "divergent__"]))
}))
cat("\n==== Convergence of the wide-prior refits ====\n"); print(conv_wide)

# key quantities per model (only those the model has)
summ <- function(m, model, label) {
  dr <- as_draws_df(m)
  q  <- function(x) quantile(x, c(0.05, 0.5, 0.95))
  row <- function(quantity, x) data.frame(model = model, prior = label, quantity = quantity, t(q(x)))
  out <- list(row("Weibull shape", dr$shape))
  if (model == "M3") {
    out <- c(out, list(
      row("time ratio, juvenile onset", exp(dr$b_trt)),
      row("time ratio, adult onset", exp(dr$b_trt + dr$`b_trt:typeadult`)),
      row("extra effect in adults (ratio)", exp(dr$`b_trt:typeadult`)),
      row("argon vs xenon (ratio)", exp(dr$`b_trt:laserargon`))))
  } else {
    out <- c(out, list(row("time ratio, treated / untreated", exp(dr$b_trt))))
  }
  if ("sd_id__Intercept" %in% names(dr)) out <- c(out, list(row("sd of patient effects", dr$sd_id__Intercept)))
  do.call(rbind, out)
}
sens <- rbind(summ(m1, "M1", "main priors"), summ(m1_wide, "M1", "wide priors"),
              summ(m2, "M2", "main priors"), summ(m2_wide, "M2", "wide priors"),
              summ(m3, "M3", "main priors"), summ(m3_wide, "M3", "wide priors"))
names(sens)[4:6] <- c("q5", "median", "q95")
sens[, 4:6] <- round(sens[, 4:6], 2)
write.csv(sens, "results/05_sensitivity_refit.csv", row.names = FALSE)
cat("\n==== Main vs wide priors (median and 90% interval) ====\n")
print(sens, row.names = FALSE)

sens$panel <- paste0(sens$model, ": ", sens$quantity)
sens$panel <- factor(sens$panel, levels = unique(sens$panel))   # keep the order above
p8 <- ggplot(sens, aes(x = median, y = prior, colour = prior)) +
  geom_pointrange(aes(xmin = q5, xmax = q95)) +
  facet_wrap(~ panel, scales = "free_x", ncol = 4) +
  scale_colour_manual(values = c("main priors" = "#2a78d6", "wide priors" = "#eb6834")) +
  labs(title = "Sensitivity of the results to the priors (median and 90% credible interval)",
       x = NULL, y = NULL) +
  theme_project() + theme(legend.position = "none")
ggsave("figures/05_sensitivity_refit.png", p8, width = 13, height = 7, dpi = 150, bg = "white")
cat("\nSaved results/*.csv and figures/05_powerscale_m3.png, figures/05_sensitivity_refit.png\n")
