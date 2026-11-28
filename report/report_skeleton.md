# Report skeleton

Section-by-section plan of `report/report.qmd`: what each section must contain, which rubric question
(Q) it answers, where its numbers and figures come from, and what is still to do.
Rubric: <https://avehtari.github.io/BDA_course_Aalto/project_rubric.html>.
Build the PDF with `quarto render report/report.qmd` (see the README).

All numbers in the report are read from `results/*.csv` when the report is rendered, so after re-running
the scripts the text updates itself. A few numbers are typed in by hand; they are listed under
"hand-typed numbers" in each section and must be checked if the analysis changes.

---

## 1. Introduction — Q2

- Motivation: diabetic retinopathy, laser photocoagulation, the DRS design (one eye treated, one control).
- Three research questions: (1) treatment effect in absolute terms, (2) who benefits most (diabetes
  type, laser type), (3) dependence between the two eyes.
- Earlier analyses of this data set and how ours differs (required by the project page).
- To do: check the related-work references; add one or two more published analyses of this data set if
  possible.

## 2. Data and analysis problem — Q4

- Source, design, 197 patients / 394 eyes, variables table (Table 1).
- The 6.5-month shift: visits every 3 months, two consecutive bad visits needed, so the earliest possible
  recorded vision loss is about 6.5 months after treatment; the data subtract it. Time 0 = 6.5 months
  after treatment.
- Censoring (61% of eyes) and why it must be in the likelihood.
- Descriptive table (`results/01_counts.csv`), first-look figure (`figures/01_first_look.png`), paired outcomes
  (`results/01_pairs.csv`). Produced by `R/01_data.R`.
- Why hierarchical: two eyes share one patient.

## 3. Models — Q6, Q10

- Weibull likelihood with censoring: events contribute f(t), censored eyes S(t).
- Meaning of the shape k; coefficients as time ratios exp(b) (not hazard ratios).
- M1 pooled, M2 + patient effect (frailty), M3 + interactions trt:type and trt:laser.
- The `laser` main effect is a patient-level baseline difference, not a laser effect; only trt:laser
  compares lasers.
- brms formulas (from `R/common.R`).

## 4. Priors — Q8

- Table of priors with reasons in months / time ratios; all proper, no brms defaults left.
- Background: DRS effect size (reference `drs8`).
- Prior predictive check, Figure 2 (`R/02_prior_predictive.R`); share of implausible prior median
  times for our priors vs the wide priors (`results/02_prior_check.csv`).
- Hand-typed numbers: prior 90% interval of the median time "2 to 270 months" (printed by
  `R/02_prior_predictive.R`).
- To do: if possible add a clinical source for the untreated risk to support the intercept prior
  (this is what separates 4 from 5 points on Q8).

## 5. Implementation — Q10, Q11

- brms + cmdstanr, 4 chains x 2000 iterations (1000 warm-up), seed 2026; the fitting code.

## 6. Convergence diagnostics — Q12, Q13, Q14

- Table from `results/03_convergence.csv`: max R-hat, min bulk/tail ESS, divergences, tree-depth hits,
  over all parameters incl. the 197 patient effects.
- One bullet each for R-hat, ESS, HMC diagnostics: what it measures, the value, the conclusion.
- Hand-typed: "max R-hat <= 1.01, no divergences" for the wide-prior refits (printed by
  `R/05_prior_sensitivity.R`).

## 7. Posterior predictive checks — Q15

- Why KM overlays (censored data).
- Figure 3 overall, Figure 4 by treatment x diabetes type, Figure 5 targeted check of both eyes.
- Interpretation: late-tail misfit for all models; M1/M2 misfit adult-onset groups, M3 fits;
  M1 fails the both-eyes check, M2/M3 pass.
- Hand-typed numbers (printed by `R/03_fit_models.R`): 167 patients, observed 0.18, M1 median 0.11 and
  p = 0.01, M2/M3 median 0.16 and p about 0.3.

## 8. Model comparison — Q16

- Two cross-validations: leave-one-eye-out (PSIS-LOO) and leave-patients-out (grouped 10-fold).
- Table from `results/04_compare_eye.csv`, `04_compare_patient.csv`, `04_loo_eye.csv`.
- Interpretation: hierarchical models much better for the second eye of a known patient, all equal for
  new patients; Pareto-k problems in M2/M3 and why grouped K-fold is preferred; which model we use and why.

## 9. Prior sensitivity — Q18

- For ALL models: priorsense table (`results/05_priorsense_m1/m2/m3.csv`) and refit with wide priors
  (`results/05_sensitivity_refit.csv`, Figure 7).
- Likelihood power-scaling unreliable for hierarchical models (high Pareto-k, see
  Figure 6, `figures/05_powerscale_m3.png`).
- Conclusion: mild shrinkage, conclusions unchanged.

## 10. Results — answers the research questions

- Table of time ratios (`results/03_posterior_summary.csv`).
- Clinical table and Figure 8 (`results/06_clinical_risks.csv`, `R/06_clinical_results.R`): risks at 3 and 5
  years after treatment, ARR, NNT; heterogeneity probabilities (`results/06_clinical_heterogeneity.csv`).
- Hand-typed numbers in "Answers to the research questions": 2.6, 54% -> 32%, 4–5 eyes, 33 vs 14
  points, sd about 1.1.

## 11. Discussion — Q19

- Late tail, Pareto-k, mild prior influence, the laser variable, data limitations (subsample, 1970s
  treatment, shifted time, non-informative censoring, missing covariates), possible model extensions.

## 12. Conclusion — Q20

- Short answers to the three questions with uncertainty. Hand-typed, check against Section 10.

## 13. Self-reflection — Q22

- To do (Minh and Anh): rewrite in your own words. Draft bullets are in the report.

## Use of AI — required by the project page (not in the rubric)

- To do (Minh and Anh): describe honestly which AI tools were used and for what.

## Final checks before submitting — Q23–Q27

- [ ] Statistical terms: "credible interval", "posterior predictive p-value", "time ratio" (not hazard
      ratio), "frailty"/"patient effect".
- [ ] Digits: two significant digits in text, no long raw numbers.
- [ ] No raw R output in the main text.
- [ ] Main text (before references and appendix) at most 20 pages.
- [ ] Names on the title page; PDF opens; submitted to FeedbackFruits by 29.11 23:59.
