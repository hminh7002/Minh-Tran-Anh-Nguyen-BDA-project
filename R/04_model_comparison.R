# =============================================================================
# 04_model_comparison.R  -  compare the models by cross-validation
#
# Two kinds of cross-validation, because they answer different prediction questions:
#   (a) PSIS-LOO, leave one EYE out: "predict an eye of a patient whose other eye we
#       have seen". Cheap (no refitting), but with only two eyes per patient the
#       hierarchical models get many high Pareto-k values, which makes it less reliable.
#   (b) grouped 10-fold CV, leave PATIENTS out: "predict both eyes of a new patient".
#       Refits each model 10 times. This is the comparison we rely on.
#
# Outputs
#   results/04_loo_eye.csv          elpd, p_loo and Pareto-k counts per model (a)
#   results/04_compare_eye.csv      model comparison table (a)
#   results/04_compare_patient.csv  model comparison table (b)
#   figures/04_pareto_k.png         Pareto-k values per eye and model (a)
#   fits/kfold_m1.rds, ...          saved K-fold results (git-ignored)
#
# Needs the fits from 03_fit_models.R. Run:  source("R/04_model_comparison.R")
# First run about 10 minutes (30 refits); afterwards the saved results are used.
# =============================================================================

source("R/common.R")
library(loo)

fits <- load_fits()


# ---- (a) PSIS-LOO, leave one eye out -----------------------------------------
loo_eye <- lapply(fits, loo)

loo_summary <- function(loo_result, fit) {
  pareto_k <- loo_result$diagnostics$pareto_k
  data.frame(
    elpd_loo   = round(loo_result$estimates["elpd_loo", "Estimate"], 1),
    se         = round(loo_result$estimates["elpd_loo", "SE"], 1),
    p_loo      = round(loo_result$estimates["p_loo", "Estimate"], 1),
    n_params   = sum(grepl("^(b_|sd_|shape|r_id)", variables(fit))),
    k_good     = sum(pareto_k <= 0.7),
    k_bad      = sum(pareto_k > 0.7 & pareto_k <= 1),
    k_very_bad = sum(pareto_k > 1)
  )
}
loo_table <- bind_rows(Map(loo_summary, loo_eye, fits), .id = "model")

write.csv(loo_table, "results/04_loo_eye.csv", row.names = FALSE)
cat("\n==== PSIS-LOO, leave one eye out ====\n")
print(loo_table, row.names = FALSE)

compare_eye <- loo_compare(loo_eye)
write.csv(as.data.frame(compare_eye), "results/04_compare_eye.csv")
cat("\nComparison (leave one eye out):\n")
print(compare_eye, simplify = FALSE, digits = 1)

png("figures/04_pareto_k.png", width = 1500, height = 420, res = 110)
par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
for (model in names(loo_eye)) {
  plot(loo_eye[[model]], main = paste(model, "Pareto k (leave one eye out)"),
       label_points = FALSE)
}
dev.off()


# ---- (b) grouped 10-fold cross-validation, leave patients out ----------------
# Both eyes of a patient are always in the same fold, and all models use the same
# folds, so the comparison is paired.
set.seed(SEED)
folds <- kfold_split_grouped(K = 10, x = data_eyes$id)

kfold_patient <- lapply(names(fits), function(model) {
  saved <- file.path("fits", paste0("kfold_", tolower(model), ".rds"))
  if (file.exists(saved)) return(readRDS(saved))
  result <- kfold(fits[[model]], folds = folds, chains = 4, refresh = 0, seed = SEED)
  saveRDS(result, saved)
  result
})
names(kfold_patient) <- names(fits)

kfold_table <- bind_rows(lapply(kfold_patient, function(result) {
  data.frame(elpd_kfold = round(result$estimates["elpd_kfold", "Estimate"], 1),
             se         = round(result$estimates["elpd_kfold", "SE"], 1))
}), .id = "model")

compare_patient <- loo_compare(kfold_patient)
write.csv(as.data.frame(compare_patient), "results/04_compare_patient.csv")
cat("\n==== Grouped 10-fold CV, leave patients out (predicting new patients) ====\n")
print(kfold_table, row.names = FALSE)
cat("\nComparison (leave patients out):\n")
print(compare_patient, simplify = FALSE, digits = 1)
cat("\nRule of thumb: |elpd_diff| < 4 is negligible; otherwise compare it with its SE.\n")
