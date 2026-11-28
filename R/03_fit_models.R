# =============================================================================
# 03_fit_models.R  -  fit the three models, check convergence and model fit
#
# Models (Weibull survival with right-censoring; formulas and priors in common.R)
#   M1 pooled:        trt + type + laser + risk_c                  (eyes independent)
#   M2 hierarchical:  M1 + (1 | id)                                (patient effect)
#   M3 interactions:  trt * type + trt * laser + risk_c + (1 | id)
#
# Outputs
#   fits/m1.rds, fits/m2.rds, fits/m3.rds   saved fits (git-ignored; used by 04-06)
#   results/03_convergence.csv              R-hat, ESS, divergences, tree-depth hits
#   results/03_posterior_summary.csv        posterior medians, 90% intervals, time ratios
#   figures/03_ppc_km.png                   posterior predictive check: survival curves
#   figures/03_ppc_km_groups.png            the same by treatment and diabetes type
#   figures/03_ppc_pairs.png                posterior predictive check: both eyes lost
#
# Run from the project folder:  source("R/03_fit_models.R")  (first run a few minutes)
# =============================================================================

source("R/common.R")
color_scheme_set("blue")

# ---- 1. fit the models -------------------------------------------------------
fits <- list(
  M1 = fit_model(formula_m1, priors_pooled,       "m1"),
  M2 = fit_model(formula_m2, priors_hierarchical, "m2"),
  M3 = fit_model(formula_m3, priors_hierarchical, "m3")
)
model_titles <- c(M1 = "M1: pooled", M2 = "M2: hierarchical (patient effect)",
                  M3 = "M3: hierarchical + interactions")


# ---- 2. convergence diagnostics ----------------------------------------------
# Worst value over ALL parameters of a model, including the 197 patient effects.
convergence_summary <- function(fit) {
  diagnostics <- summarise_draws(as_draws_df(fit), "rhat", "ess_bulk", "ess_tail") |>
    filter(!variable %in% c("lp__", "lprior"))
  sampler <- nuts_params(fit)
  data.frame(
    parameters    = nrow(diagnostics),
    max_rhat      = round(max(diagnostics$rhat, na.rm = TRUE), 3),
    min_bulk_ess  = round(min(diagnostics$ess_bulk, na.rm = TRUE)),
    min_tail_ess  = round(min(diagnostics$ess_tail, na.rm = TRUE)),
    divergences   = sum(sampler$Value[sampler$Parameter == "divergent__"]),
    max_treedepth = sum(sampler$Value[sampler$Parameter == "treedepth__"] >= 10)
  )
}
convergence <- bind_rows(lapply(fits, convergence_summary), .id = "model")

write.csv(convergence, "results/03_convergence.csv", row.names = FALSE)
cat("\n==== Convergence diagnostics (all parameters, incl. 197 patient effects) ====\n")
print(convergence, row.names = FALSE)
cat("Targets: max R-hat < 1.01, ESS > 400, 0 divergences, 0 max-treedepth hits.\n")


# ---- 3. posterior summaries --------------------------------------------------
# Median and 90% interval of the population-level parameters. Coefficients b are also
# shown as time ratios exp(b): how many times longer the time to vision loss is.
posterior_summary <- function(fit) {
  summarise_draws(as_draws_df(fit), "median", ~quantile(.x, c(0.05, 0.95))) |>
    filter(grepl("^b_|^shape$|^sd_", variable)) |>
    mutate(is_coefficient    = grepl("^b_", variable) & variable != "b_Intercept",
           time_ratio_median = ifelse(is_coefficient, exp(median), NA),
           time_ratio_q5     = ifelse(is_coefficient, exp(`5%`), NA),
           time_ratio_q95    = ifelse(is_coefficient, exp(`95%`), NA)) |>
    select(-is_coefficient)
}
summary_table <- bind_rows(lapply(fits, posterior_summary), .id = "model") |>
  relocate(model, .after = `95%`) |>
  mutate(across(where(is.numeric), \(x) round(x, 3)))

write.csv(summary_table, "results/03_posterior_summary.csv", row.names = FALSE)
cat("\n==== Posterior medians and 90% intervals (time ratio = exp(coefficient)) ====\n")
print(as.data.frame(summary_table), row.names = FALSE)


# ---- 4. posterior predictive checks: survival curves -------------------------
# Kaplan-Meier curve of the observed data (which accounts for censoring) against the
# survival curves of data sets replicated from each model.
set.seed(SEED)
yrep <- lapply(fits, posterior_predict, ndraws = 100)

plots_km <- lapply(names(fits), function(model) {
  ppc_km_overlay(data_eyes$futime, yrep[[model]][1:50, ], status_y = data_eyes$status) +
    coord_cartesian(xlim = c(0, 80)) +
    labs(title = model_titles[[model]], x = time_label,
         y = "share of eyes without vision loss") +
    theme_project() +
    theme(legend.position = c(0.85, 0.85), legend.title = element_blank())
})
figure <- bayesplot_grid(plots = plots_km, grid_args = list(nrow = 1))
ggsave("figures/03_ppc_km.png", figure, width = 15, height = 4.5, dpi = 150, bg = "white")

# the same, separately for treated / untreated eyes and juvenile / adult onset
treatment <- ifelse(data_eyes$trt == 1, "treated", "untreated")
groups <- interaction(treatment, data_eyes$type, sep = ", ")
plots_km_groups <- lapply(names(fits), function(model) {
  ppc_km_overlay_grouped(data_eyes$futime, yrep[[model]][1:50, ], group = groups,
                         status_y = data_eyes$status) +
    coord_cartesian(xlim = c(0, 80)) +
    labs(title = model_titles[[model]], x = time_label, y = "without vision loss") +
    theme_project() + theme(legend.position = "none")
})
figure <- bayesplot_grid(plots = plots_km_groups, grid_args = list(ncol = 1))
ggsave("figures/03_ppc_km_groups.png", figure,
       width = 13, height = 11, dpi = 150, bg = "white")


# ---- 5. posterior predictive check: are the two eyes of a patient dependent? ---
# Test statistic: the share of patients in whom BOTH eyes lost vision within 36 months.
# Only patients whose status at 36 months is known for both eyes are used: each eye
# either lost vision by 36 months or was still followed after 36 months.
t_check <- 36
status_known <- with(data_eyes, (status == 1 & futime <= t_check) | futime > t_check)
patients_known <- names(which(tapply(status_known, data_eyes$id, all)))
in_check <- data_eyes$id %in% patients_known

share_both_lost <- function(event_times) {
  lost <- event_times[in_check] <= t_check
  both_lost <- tapply(lost, data_eyes$id[in_check], all)   # one TRUE/FALSE per patient
  mean(both_lost)
}

# censored eyes have not lost vision: their event time is set to infinity
observed_times <- ifelse(data_eyes$status == 1, data_eyes$futime, Inf)
T_observed <- share_both_lost(observed_times)
T_replicated <- lapply(fits, function(fit) {
  apply(posterior_predict(fit, ndraws = 1000), 1, share_both_lost)  # one value per draw
})
# posterior predictive p-value: share of replicated values at least as large as observed
ppp <- sapply(T_replicated, function(T_rep) mean(T_rep >= T_observed))

cat(sprintf("\n==== Both eyes lost vision by %d months (n = %d patients) ====\n",
            t_check, length(patients_known)))
cat(sprintf("observed: %.3f\n", T_observed))
print(data.frame(model = names(T_replicated),
                 replicated_median = sapply(T_replicated, median),
                 q5 = sapply(T_replicated, quantile, 0.05),
                 q95 = sapply(T_replicated, quantile, 0.95),
                 p_value = round(ppp, 3)), row.names = FALSE, digits = 3)

replicated <- data.frame(model = rep(model_titles[names(T_replicated)], each = 1000),
                         T = unlist(T_replicated))
plot_pairs <- ggplot(replicated, aes(T)) +
  geom_histogram(bins = 30, fill = "#2a78d6", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = T_observed, colour = "#e34948", linewidth = 1) +
  facet_wrap(~ model, nrow = 1) +
  labs(title = sprintf(paste("Both eyes lost vision within %d months:",
                             "replicated (bars) vs observed (red line)"), t_check),
       x = "share of patients", y = "replicated data sets") +
  theme_project()
ggsave("figures/03_ppc_pairs.png", plot_pairs,
       width = 13, height = 3.8, dpi = 150, bg = "white")

cat("\nSaved results/03_convergence.csv, results/03_posterior_summary.csv,",
    "figures/03_ppc_km.png, figures/03_ppc_km_groups.png, figures/03_ppc_pairs.png\n")
