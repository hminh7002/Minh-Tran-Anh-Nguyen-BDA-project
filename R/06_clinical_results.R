# =============================================================================
# 06_clinical_results.R  -  clinically interpretable quantities from the posterior draws
#
# Answers research question 1 (and 2) in absolute terms:
#   P(vision loss by 3 and 5 years after treatment), treated vs untreated eye,
#   absolute risk reduction (ARR) and number of eyes needed to treat (NNT = 1 / ARR),
#   overall (M2) and by diabetes type and laser type (M3).
#
# Time scale: futime = months after treatment minus 6.5, so "3 years after treatment"
# is futime = 36 - 6.5 = 29.5 and "5 years" is futime = 60 - 6.5 = 53.5.
#
# How the risks are computed (standardisation over the study population):
#   For every posterior draw and every patient in the data we predict the eye as if
#   treated and as if untreated, keeping the patient's diabetes type, laser type and
#   the eye's risk score. The patient effect is that of a NEW patient, i.e. integrated
#   over N(0, sd_id) with a fixed grid of quantiles. The risks are then averaged over
#   the patients of the group of interest.
#   brms Weibull: mean time mu = exp(eta), scale = mu / gamma(1 + 1/k),
#   S(t) = exp(-(t / scale)^k).
#
# Outputs
#   results/06_clinical_risks.csv
#   results/06_clinical_heterogeneity.csv
#   figures/06_clinical_risk.png
#
# Needs the fits from 03_fit_models.R. Run:  source("R/06_clinical_results.R")
# =============================================================================

source("R/common.R")
library(posterior)
library(dplyr)

m2 <- readRDS("fits/m2.rds"); m3 <- readRDS("fits/m3.rds")
shift   <- 6.5
horizon <- c("3 years" = 36, "5 years" = 60)       # months after treatment
z_grid  <- qnorm((1:40 - 0.5) / 40)                # new-patient effects, in sd units

# one row per eye; predictions are made for each eye as treated and as untreated
eyes <- d

# P(vision loss by t) for every draw (rows) and eye (columns), given treatment status
risk_draws <- function(m, trt_value, t) {
  dr <- as_draws_df(m)
  b  <- function(name) if (name %in% names(dr)) dr[[name]] else rep(0, nrow(dr))  # absent in M2
  adult <- as.numeric(eyes$type == "adult"); argon <- as.numeric(eyes$laser == "argon")
  eta <- outer(b("b_Intercept"), rep(1, nrow(eyes))) +
    outer(b("b_trt"), rep(trt_value, nrow(eyes))) +
    outer(b("b_typeadult"), adult) + outer(b("b_laserargon"), argon) +
    outer(b("b_risk_c"), eyes$risk_c) +
    outer(b("b_trt:typeadult"), trt_value * adult) +
    outer(b("b_trt:laserargon"), trt_value * argon)
  k  <- dr$shape; sd <- dr$sd_id__Intercept
  S  <- 0
  for (z in z_grid) {
    scale <- exp(eta + sd * z) / gamma(1 + 1 / k)     # recycled over columns (draw-wise)
    S <- S + exp(-(t / scale)^k)
  }
  1 - S / length(z_grid)
}

q <- function(x) quantile(x, c(0.05, 0.5, 0.95), names = FALSE)

summarise_group <- function(m, model, group_label, sel) {
  bind_rows(lapply(names(horizon), function(h) {
    t  <- horizon[[h]] - shift
    pu <- rowMeans(risk_draws(m, 0, t)[, sel, drop = FALSE])
    pt <- rowMeans(risk_draws(m, 1, t)[, sel, drop = FALSE])
    arr <- pu - pt
    rows <- list(untreated = pu, treated = pt, ARR = arr)
    out <- bind_rows(lapply(names(rows), function(nm) {
      v <- q(rows[[nm]])
      data.frame(model = model, group = group_label, horizon = h, quantity = nm,
                 q5 = v[1], median = v[2], q95 = v[3])
    }))
    # NNT = 1 / ARR; its interval is the inverse of the ARR interval when ARR > 0
    v <- q(arr)
    nnt <- if (v[1] > 0) 1 / rev(v) else c(1 / v[3], 1 / v[2], NA)
    out <- bind_rows(out, data.frame(model = model, group = group_label, horizon = h,
                                     quantity = "NNT", q5 = nnt[1], median = nnt[2], q95 = nnt[3]))
    out$p_benefit <- c(NA, NA, mean(arr > 0), NA)
    out
  }))
}

all_eyes <- rep(TRUE, nrow(eyes))
res <- bind_rows(
  summarise_group(m2, "M2", "all patients", all_eyes),
  summarise_group(m3, "M3", "all patients", all_eyes),
  summarise_group(m3, "M3", "juvenile onset", eyes$type == "juvenile"),
  summarise_group(m3, "M3", "adult onset",    eyes$type == "adult"),
  summarise_group(m3, "M3", "xenon laser",    eyes$laser == "xenon"),
  summarise_group(m3, "M3", "argon laser",    eyes$laser == "argon")
)
res[, c("q5", "median", "q95", "p_benefit")] <- round(res[, c("q5", "median", "q95", "p_benefit")], 3)
write.csv(res, "results/06_clinical_risks.csv", row.names = FALSE)
cat("\n==== P(vision loss), ARR and NNT (median, 90% credible interval) ====\n")
print(res, row.names = FALSE)

# ---- heterogeneity: is the benefit larger in adult onset / with argon? ------------
dr3 <- as_draws_df(m3)
t5  <- horizon[["5 years"]] - shift
arr_of <- function(sel) rowMeans(risk_draws(m3, 0, t5)[, sel]) - rowMeans(risk_draws(m3, 1, t5)[, sel])
arr_adult <- arr_of(eyes$type == "adult"); arr_juv <- arr_of(eyes$type == "juvenile")
arr_argon <- arr_of(eyes$laser == "argon"); arr_xenon <- arr_of(eyes$laser == "xenon")
het <- data.frame(
  question = c("time ratio larger in adult onset: P(b_trt:typeadult > 0)",
               "5-year ARR larger in adult onset than juvenile onset",
               "time ratio larger with argon: P(b_trt:laserargon > 0)",
               "5-year ARR larger with argon than xenon"),
  probability = round(c(mean(dr3$`b_trt:typeadult` > 0), mean(arr_adult > arr_juv),
                        mean(dr3$`b_trt:laserargon` > 0), mean(arr_argon > arr_xenon)), 3)
)
write.csv(het, "results/06_clinical_heterogeneity.csv", row.names = FALSE)
cat("\n==== Posterior probabilities for effect heterogeneity (M3) ====\n"); print(het, row.names = FALSE)

# ---- figure: risk of vision loss, treated vs untreated -----------------------------
fd <- res |> filter(quantity %in% c("untreated", "treated"), model == "M3") |>
  mutate(group = factor(group, levels = rev(unique(group))),
         quantity = factor(quantity, levels = c("untreated", "treated")),
         horizon = paste("by", horizon, "after treatment"))
p9 <- ggplot(fd, aes(median, group, colour = quantity)) +
  geom_pointrange(aes(xmin = q5, xmax = q95), position = position_dodge(width = 0.5)) +
  facet_wrap(~ horizon) +
  scale_colour_manual(values = c(untreated = "#eb6834", treated = "#2a78d6"),
                      labels = c("untreated eye", "laser-treated eye")) +
  coord_cartesian(xlim = c(0, 1)) +
  labs(title = "Probability of vision loss (M3, new patient; median and 90% credible interval)",
       x = "probability of vision loss", y = NULL, colour = NULL) +
  theme_project() + theme(legend.position = "bottom")
ggsave("figures/06_clinical_risk.png", p9, width = 11, height = 4.5, dpi = 150, bg = "white")
cat("\nSaved results/06_clinical_risks.csv, results/06_clinical_heterogeneity.csv, figures/06_clinical_risk.png\n")
