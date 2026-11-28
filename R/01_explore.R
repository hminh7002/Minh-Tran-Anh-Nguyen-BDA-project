# =============================================================================
# 01_explore.R  -  first look at the data: Figure 1 and Table 1
#
# Time scale: futime is months to vision loss MINUS 6.5 months, the minimum possible
# time to a recorded event (visits every 3 months, two consecutive bad visits needed).
# So futime = 0 means 6.5 months after treatment. All figures use this shifted scale.
#
# Outputs
#   figures/fig1_first_look.png    Kaplan-Meier curves + paired outcome table
#   results/table1_counts.csv      events and censoring by group
#   results/table1_pairs.csv       outcome of both eyes per patient
#
# Run from the project folder:  source("R/01_explore.R")
# =============================================================================

source("R/priors.R")          # data d, theme_project()
library(dplyr)
dir.create("results", showWarnings = FALSE); dir.create("figures", showWarnings = FALSE)

x_lab <- "months after treatment, minus 6.5"
col_trt <- c(untreated = "#eb6834", treated = "#2a78d6")
d$treatment <- factor(ifelse(d$trt == 1, "treated", "untreated"), levels = c("untreated", "treated"))

# ---- Table 1: counts -------------------------------------------------------------
count_by <- function(var) {
  d |>
    group_by(group = .data[[var]], treatment) |>
    summarise(eyes = n(), vision_loss = sum(status), censored = sum(1 - status), .groups = "drop") |>
    mutate(variable = var, group = as.character(group), share_lost = round(vision_loss / eyes, 2))
}
tab1 <- bind_rows(
  d |> group_by(treatment) |>
    summarise(eyes = n(), vision_loss = sum(status), censored = sum(1 - status)) |>
    mutate(variable = "all", group = "all", share_lost = round(vision_loss / eyes, 2)),
  count_by("type"), count_by("laser")
) |> select(variable, group, treatment, eyes, vision_loss, censored, share_lost)
write.csv(tab1, "results/table1_counts.csv", row.names = FALSE)
cat("\n==== Table 1: eyes, vision loss and censoring ====\n"); print(as.data.frame(tab1), row.names = FALSE)

# paired outcome: did the untreated / treated eye of each patient lose vision?
pairs <- d |>
  group_by(id) |>
  summarise(untreated_lost = status[trt == 0] == 1, treated_lost = status[trt == 1] == 1)
pair_tab <- with(pairs, table(untreated = ifelse(untreated_lost, "vision loss", "no vision loss"),
                              treated   = ifelse(treated_lost,   "vision loss", "no vision loss")))
write.csv(as.data.frame(pair_tab), "results/table1_pairs.csv", row.names = FALSE)
cat("\n==== Paired outcomes (197 patients) ====\n"); print(pair_tab)
cat(sprintf("Follow-up: %.1f to %.1f months (shifted scale); censored: %.0f%% of eyes\n",
            min(d$futime), max(d$futime), 100 * mean(d$status == 0)))

# ---- Figure 1 ----------------------------------------------------------------------
km_df <- function(formula, data) {
  fit <- survival::survfit(formula, data = data)
  s <- summary(fit, censored = TRUE)
  strata <- if (is.null(fit$strata)) "all" else rep(names(fit$strata), fit$strata)
  df <- data.frame(time = fit$time, surv = fit$surv, strata = strata)
  # add a starting point (time 0, survival 1) for every curve
  rbind(data.frame(time = 0, surv = 1, strata = unique(strata)), df)
}

km1 <- km_df(Surv(futime, status) ~ treatment, d)
km1$treatment <- factor(sub("treatment=", "", km1$strata), levels = c("untreated", "treated"))
p1 <- ggplot(km1, aes(time, surv, colour = treatment)) +
  geom_step(linewidth = 0.8) +
  scale_colour_manual(values = col_trt, labels = c("untreated eye", "laser-treated eye")) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(title = "Kaplan-Meier: share of eyes without vision loss",
       x = x_lab, y = "share without vision loss", colour = NULL) +
  theme_project() + theme(legend.position = c(0.7, 0.85))

km2 <- km_df(Surv(futime, status) ~ treatment + type, d)
km2$treatment <- factor(ifelse(grepl("treatment=treated", km2$strata), "treated", "untreated"),
                        levels = c("untreated", "treated"))
km2$type <- factor(ifelse(grepl("type=adult", km2$strata), "adult onset", "juvenile onset"),
                   levels = c("juvenile onset", "adult onset"))
p2 <- ggplot(km2, aes(time, surv, colour = treatment, linetype = type)) +
  geom_step(linewidth = 0.8) +
  scale_colour_manual(values = col_trt) +
  scale_linetype_manual(values = c("juvenile onset" = "solid", "adult onset" = "dashed")) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(title = "By diabetes type", x = x_lab, y = "share without vision loss",
       colour = NULL, linetype = NULL) +
  theme_project() + theme(legend.position = c(0.25, 0.22), legend.box = "horizontal")

pt <- as.data.frame(pair_tab)
p3 <- ggplot(pt, aes(treated, untreated, fill = Freq)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = Freq, colour = Freq > 50), size = 6) +
  scale_fill_gradient(low = "#deebf7", high = "#08306b", guide = "none") +
  scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "black"), guide = "none") +
  labs(title = "197 patients: outcome of both eyes",
       x = "treated eye", y = "untreated eye") +
  theme_project() + theme(panel.grid = element_blank())

fig1 <- bayesplot::bayesplot_grid(p1, p2, p3, grid_args = list(nrow = 1, widths = c(1, 1, 0.8)))
ggsave("figures/fig1_first_look.png", fig1, width = 16, height = 4.8, dpi = 150, bg = "white")
cat("\nSaved figures/fig1_first_look.png, results/table1_counts.csv, results/table1_pairs.csv\n")
