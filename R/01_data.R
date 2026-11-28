# =============================================================================
# 01_data.R  -  first look at the data
#
# Counts of eyes, vision loss and censoring by group, the outcome of both eyes
# of each patient, and Kaplan-Meier curves.
#
# Outputs
#   results/01_counts.csv        eyes, vision loss and censored eyes by group
#   results/01_pairs.csv         outcome of both eyes of each patient
#   figures/01_first_look.png    Kaplan-Meier curves and the paired outcomes
#
# Run from the project folder:  source("R/01_data.R")
# =============================================================================

source("R/common.R")

data_eyes <- data_eyes |>
  mutate(treatment = factor(ifelse(trt == 1, "treated", "untreated"),
                            levels = c("untreated", "treated")))


# ---- counts by group ---------------------------------------------------------
count_eyes <- function(data) {
  data |>
    summarise(eyes = n(), vision_loss = sum(status), censored = sum(censored),
              .groups = "drop") |>
    mutate(share_lost = round(vision_loss / eyes, 2))
}

counts <- bind_rows(
  data_eyes |> group_by(treatment) |> count_eyes() |>
    mutate(variable = "all", group = "all"),
  data_eyes |> group_by(group = type, treatment) |> count_eyes() |>
    mutate(variable = "type"),
  data_eyes |> group_by(group = laser, treatment) |> count_eyes() |>
    mutate(variable = "laser")
) |>
  mutate(group = as.character(group)) |>
  select(variable, group, treatment, eyes, vision_loss, censored, share_lost)

write.csv(counts, "results/01_counts.csv", row.names = FALSE)
cat("\n==== Eyes, vision loss and censoring ====\n")
print(as.data.frame(counts), row.names = FALSE)


# ---- outcome of both eyes of each patient ------------------------------------
lost_label <- function(status) ifelse(status == 1, "vision loss", "no vision loss")

patients <- data_eyes |>
  group_by(id) |>
  summarise(untreated = lost_label(status[trt == 0]),
            treated   = lost_label(status[trt == 1]))
pairs <- table(untreated = patients$untreated, treated = patients$treated)

write.csv(as.data.frame(pairs), "results/01_pairs.csv", row.names = FALSE)
cat("\n==== Outcome of both eyes (197 patients) ====\n")
print(pairs)
cat(sprintf("Follow-up: %.1f to %.1f months (shifted scale); censored: %.0f%% of eyes\n",
            min(data_eyes$futime), max(data_eyes$futime), 100 * mean(data_eyes$censored)))


# ---- Kaplan-Meier curves -----------------------------------------------------
# Kaplan-Meier estimates as a data frame: one row per time point and group.
km_curves <- function(formula) {
  km <- survfit(formula, data = data_eyes)
  curves <- data.frame(time = km$time, share = km$surv,
                       group = rep(names(km$strata), km$strata))
  starts <- data.frame(time = 0, share = 1, group = names(km$strata))  # curves start at 1
  bind_rows(starts, curves)
}

km_treatment <- km_curves(Surv(futime, status) ~ treatment) |>
  mutate(treatment = factor(sub("treatment=", "", group),
                            levels = c("untreated", "treated")))

plot_km_treatment <- ggplot(km_treatment, aes(time, share, colour = treatment)) +
  geom_step(linewidth = 0.8) +
  scale_colour_manual(values = colours_treatment,
                      labels = c("untreated eye", "laser-treated eye")) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(title = "Kaplan-Meier: share of eyes without vision loss",
       x = time_label, y = "share without vision loss", colour = NULL) +
  theme_project() + theme(legend.position = c(0.7, 0.85))

km_type <- km_curves(Surv(futime, status) ~ treatment + type) |>
  mutate(treatment = ifelse(grepl("treatment=treated", group), "treated", "untreated"),
         treatment = factor(treatment, levels = c("untreated", "treated")),
         type      = ifelse(grepl("type=adult", group), "adult onset", "juvenile onset"),
         type      = factor(type, levels = c("juvenile onset", "adult onset")))

plot_km_type <- ggplot(km_type, aes(time, share, colour = treatment, linetype = type)) +
  geom_step(linewidth = 0.8) +
  scale_colour_manual(values = colours_treatment) +
  scale_linetype_manual(values = c("juvenile onset" = "solid",
                                   "adult onset"    = "dashed")) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(title = "By diabetes type", x = time_label, y = "share without vision loss",
       colour = NULL, linetype = NULL) +
  theme_project() + theme(legend.position = c(0.25, 0.22), legend.box = "horizontal")

plot_pairs <- ggplot(as.data.frame(pairs), aes(treated, untreated, fill = Freq)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = Freq, colour = Freq > 50), size = 6) +
  scale_fill_gradient(low = "#deebf7", high = "#08306b", guide = "none") +
  scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "black"), guide = "none") +
  labs(title = "197 patients: outcome of both eyes",
       x = "treated eye", y = "untreated eye") +
  theme_project() + theme(panel.grid = element_blank())

figure <- bayesplot_grid(plot_km_treatment, plot_km_type, plot_pairs,
                         grid_args = list(nrow = 1, widths = c(1, 1, 0.8)))
ggsave("figures/01_first_look.png", figure,
       width = 16, height = 4.8, dpi = 150, bg = "white")
cat("\nSaved results/01_counts.csv, results/01_pairs.csv, figures/01_first_look.png\n")
