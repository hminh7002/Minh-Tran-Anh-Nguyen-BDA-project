# =============================================================================
# 06_clinical_results.R  -  results in clinical terms
#
# For each posterior draw:
#   P(vision loss within 3 and 5 years after treatment), for treated and untreated eyes,
#   the absolute risk reduction ARR = P(untreated) - P(treated),
#   and the number of eyes needed to treat to prevent one case, NNT = 1 / ARR,
# for all patients (M2 and M3) and by diabetes type and laser type (M3).
#
# How: every eye in the data is predicted twice, as treated and as untreated, keeping its
# diabetes type, laser type and risk score. The patient is treated as a NEW patient: the
# patient effect is unknown, so we average over its distribution normal(0, sd). Then the
# probabilities are averaged over the eyes of the group of interest.
#
# Time scale: futime is months after treatment minus 6.5, so "3 years after treatment"
# is futime = 36 - 6.5 = 29.5 and "5 years" is futime = 60 - 6.5 = 53.5.
#
# Outputs
#   results/06_clinical_risks.csv          risks, ARR and NNT by model, group and horizon
#   results/06_clinical_heterogeneity.csv  P(larger benefit in adult onset / with argon)
#   figures/06_clinical_risk.png           risks by group, treated vs untreated
#
# Needs the fits from 03_fit_models.R. Run:  source("R/06_clinical_results.R")
# =============================================================================

source("R/common.R")

fits <- load_fits()
horizons <- c("3 years" = 36, "5 years" = 60)       # months after treatment
shift <- 6.5                                        # months subtracted in the data

# Patient effects of a new patient, in units of their sd: 40 evenly spaced quantiles
# of the standard normal distribution (a simple numerical integral over the effect).
patient_effect_grid <- qnorm((1:40 - 0.5) / 40)


# ---- probability of vision loss for every draw and every eye -----------------
# Returns a matrix with one row per posterior draw and one column per eye.
prob_vision_loss <- function(fit, treated, t) {
  eyes <- data_eyes |> mutate(trt = treated)
  # log mean time of each eye for a patient effect of 0 (re_formula = NA drops it)
  log_mean <- posterior_linpred(fit, newdata = eyes, re_formula = NA)

  draws <- as_draws_df(fit)
  n_eyes <- ncol(log_mean)
  # shape and sd of the patient effects as matrices of the same size (one value per row)
  shape      <- matrix(draws$shape,            nrow = nrow(log_mean), ncol = n_eyes)
  sd_patient <- matrix(draws$sd_id__Intercept, nrow = nrow(log_mean), ncol = n_eyes)

  # average the survival probability over the patient effect of a new patient
  survival <- 0
  for (z in patient_effect_grid) {
    survival <- survival + weibull_survival(t, log_mean + sd_patient * z, shape)
  }
  1 - survival / length(patient_effect_grid)
}

# all risks we need, computed once: risk[[model]][[horizon]][[treatment]]
risk <- lapply(fits[c("M2", "M3")], function(fit) {
  lapply(horizons, function(months) list(
    untreated = prob_vision_loss(fit, treated = 0, t = months - shift),
    treated   = prob_vision_loss(fit, treated = 1, t = months - shift)
  ))
})

# risk of a group = average over its eyes (one value per draw)
group_risk <- function(model, horizon, treatment, in_group) {
  rowMeans(risk[[model]][[horizon]][[treatment]][, in_group, drop = FALSE])
}


# ---- summary table -----------------------------------------------------------
summarise_group <- function(model, group, in_group) {
  bind_rows(lapply(names(horizons), function(horizon) {
    untreated <- group_risk(model, horizon, "untreated", in_group)
    treated   <- group_risk(model, horizon, "treated",   in_group)
    arr <- untreated - treated

    q <- function(x) quantile(x, c(0.05, 0.5, 0.95), names = FALSE)
    arr_q <- q(arr)
    # NNT = 1 / ARR: its interval is the inverse of the ARR interval (if ARR > 0)
    nnt_q <- if (arr_q[1] > 0) 1 / rev(arr_q) else c(1 / arr_q[3], 1 / arr_q[2], NA)

    data.frame(model = model, group = group, horizon = horizon,
               quantity  = c("untreated", "treated", "ARR", "NNT"),
               q5        = c(q(untreated)[1], q(treated)[1], arr_q[1], nnt_q[1]),
               median    = c(q(untreated)[2], q(treated)[2], arr_q[2], nnt_q[2]),
               q95       = c(q(untreated)[3], q(treated)[3], arr_q[3], nnt_q[3]),
               p_benefit = c(NA, NA, mean(arr > 0), NA))
  }))
}

all_eyes <- rep(TRUE, nrow(data_eyes))
clinical <- bind_rows(
  summarise_group("M2", "all patients",   all_eyes),
  summarise_group("M3", "all patients",   all_eyes),
  summarise_group("M3", "juvenile onset", data_eyes$type == "juvenile"),
  summarise_group("M3", "adult onset",    data_eyes$type == "adult"),
  summarise_group("M3", "xenon laser",    data_eyes$laser == "xenon"),
  summarise_group("M3", "argon laser",    data_eyes$laser == "argon")
) |>
  mutate(across(c(q5, median, q95, p_benefit), \(x) round(x, 3)))

write.csv(clinical, "results/06_clinical_risks.csv", row.names = FALSE)
cat("\n==== P(vision loss), ARR and NNT (median, 90% credible interval) ====\n")
print(clinical, row.names = FALSE)


# ---- who benefits most? ------------------------------------------------------
draws_m3 <- as_draws_df(fits$M3)
arr_5_years <- function(in_group) {
  group_risk("M3", "5 years", "untreated", in_group) -
    group_risk("M3", "5 years", "treated", in_group)
}
heterogeneity <- data.frame(
  question = c("time ratio larger in adult onset: P(b_trt:typeadult > 0)",
               "5-year ARR larger in adult onset than juvenile onset",
               "time ratio larger with argon: P(b_trt:laserargon > 0)",
               "5-year ARR larger with argon than xenon"),
  probability = round(c(
    mean(draws_m3$`b_trt:typeadult` > 0),
    mean(arr_5_years(data_eyes$type == "adult") >
           arr_5_years(data_eyes$type == "juvenile")),
    mean(draws_m3$`b_trt:laserargon` > 0),
    mean(arr_5_years(data_eyes$laser == "argon") >
           arr_5_years(data_eyes$laser == "xenon"))
  ), 3)
)
write.csv(heterogeneity, "results/06_clinical_heterogeneity.csv", row.names = FALSE)
cat("\n==== Posterior probabilities for differences in the benefit (M3) ====\n")
print(heterogeneity, row.names = FALSE)


# ---- figure ------------------------------------------------------------------
plot_risk <- clinical |>
  filter(model == "M3", quantity %in% c("untreated", "treated")) |>
  mutate(group = factor(group, levels = rev(unique(group))),
         quantity = factor(quantity, levels = c("untreated", "treated")),
         horizon = paste("by", horizon, "after treatment")) |>
  ggplot(aes(median, group, colour = quantity)) +
  geom_pointrange(aes(xmin = q5, xmax = q95), position = position_dodge(width = 0.5)) +
  facet_wrap(~ horizon) +
  scale_colour_manual(values = colours_treatment,
                      labels = c("untreated eye", "laser-treated eye")) +
  coord_cartesian(xlim = c(0, 1)) +
  labs(title = "Probability of vision loss (M3, new patient; median, 90% interval)",
       x = "probability of vision loss", y = NULL, colour = NULL) +
  theme_project() + theme(legend.position = "bottom")
ggsave("figures/06_clinical_risk.png", plot_risk,
       width = 11, height = 4.5, dpi = 150, bg = "white")
cat("\nSaved results/06_clinical_risks.csv, results/06_clinical_heterogeneity.csv,",
    "figures/06_clinical_risk.png\n")
