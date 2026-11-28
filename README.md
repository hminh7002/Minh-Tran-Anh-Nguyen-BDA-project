# Laser treatment and vision loss in diabetic retinopathy: a Bayesian survival analysis

Course project for **Bayesian Data Analysis (Aalto University, 2026)**.
Authors: **Minh Tran** and **Anh Nguyen**.

## Question

Does laser photocoagulation delay vision loss in patients with high-risk diabetic retinopathy, by how
much in absolute terms, and does the benefit differ between juvenile- and adult-onset diabetes or between
xenon and argon lasers?

We answer this with Bayesian Weibull survival models that account for right-censoring and for the fact
that both eyes of a patient are correlated (a patient-level random effect, also called a frailty).

## Data

The `retinopathy` data set from the R package `survival` (Therneau), originally from the Diabetic
Retinopathy Study as analysed by Huster, Brookmeyer & Self (1989), *Biometrics* 45:145–156.

- 197 patients with high-risk diabetic retinopathy, 394 eyes (one row per eye).
- In each patient one eye was randomised to laser treatment; the other eye is an untreated control.
- Outcome: months until visual acuity fell below 5/200 at two consecutive visits ("vision loss"),
  shifted by 6.5 months (see *Time scale* below); right-censored by death, dropout or end of study.

**Time scale (the 6.5-month shift).** From the data documentation
(<https://vincentarelbundock.github.io/Rdatasets/doc/survival/retinopathy.html>): "For each eye, the
event of interest was the time from initiation of treatment to the time when visual acuity dropped below
5/200 two visits in a row. Thus there is a built-in lag time of approximately 6 months (visits were
every 3 months). Survival times in this dataset are the actual time to vision loss in months, minus the
minimum possible time to event (6.5 months)." So time 0 in the data and in our graphs means 6.5 months
after treatment, and *t* months on our axes means *t* + 6.5 months after treatment.

| column | meaning |
|---|---|
| `id` | patient id (2 rows per patient) |
| `laser` | laser type used on the treated eye: `xenon` / `argon` |
| `eye` | which eye was treated: `left` / `right` |
| `age` | age at diagnosis of diabetes (years) |
| `type` | `juvenile` (diagnosed before 20) / `adult` |
| `trt` | 1 = treated eye, 0 = control eye |
| `futime` | follow-up time in months (time to vision loss or censoring) |
| `status` | 1 = vision loss, 0 = censored |
| `risk` | risk score of the eye (6–12) |

Get the data:

```r
library(survival)
data(retinopathy)
```

```python
import pandas as pd
url = "https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/master/csv/survival/retinopathy.csv"
d = pd.read_csv(url).drop(columns="rownames")
```

## Models (summary)

| model | description |
|---|---|
| M1 pooled | Weibull model, `trt + type + laser + risk`, eyes treated as independent |
| M2 hierarchical | M1 + patient random intercept `(1 | id)` |
| M3 hierarchical + interactions | M2 + `trt:type` and `trt:laser` |

All models are fitted with `brms` (Stan backend `cmdstanr`) using weakly informative priors, and
compared with leave-one-patient-out cross-validation. Details: [`docs/project_plan.md`](docs/project_plan.md).

## Repository structure

```
.
├── README.md
├── docs/
│   ├── project_plan.md        # questions, models, priors, workflow, roles
│   └── report_outline.md      # original outline of the report
├── R/
│   ├── 00_setup.R             # one-time environment setup
│   ├── 01_smoke_test.R        # checks the toolchain by fitting model M1
│   ├── priors.R               # data preparation, priors, model formulas, plot theme (sourced by all)
│   ├── 01_explore.R           # Figure 1, Table 1 (descriptive counts, paired outcomes)
│   ├── 02_priors.R            # prior predictive check (Figure 2)
│   ├── 03_fit_models.R        # fit M1-M3, convergence, posterior predictive checks (Figures 3-5)
│   ├── 04_model_comparison.R  # PSIS-LOO (leave-one-eye-out) and grouped 10-fold CV (leave-patients-out)
│   ├── 05_sensitivity.R       # priorsense + refit with wide priors, all models (Figures 7-8)
│   └── 06_clinical.R          # risks at 3 / 5 years, ARR, NNT, heterogeneity (Figure 9)
├── results/                   # CSV tables written by the scripts (read by the report)
├── figures/                   # PNG figures written by the scripts
├── fits/                      # cached brms fits (git-ignored; created by 03-05)
└── report/
    ├── report.qmd             # the report (Quarto); renders to report.pdf
    ├── references.bib
    └── report_skeleton.md     # section-by-section plan, rubric mapping, to-dos
```

## Setting up R

Software: R (≥ 4.3) with `brms`, `cmdstanr` (+ CmdStan), `survival`, `posterior`, `bayesplot`, `loo`,
`priorsense`, `ggplot2`, `dplyr`.

1. **Install R** from <https://cran.r-project.org> (Windows: "Download R for Windows" → "base").
2. **Windows only: install Rtools** from <https://cran.r-project.org/bin/windows/Rtools/>, choosing the
   version that matches your R version (Rtools45 is used for R 4.5 and 4.6). Stan needs its C++ compiler.
3. **Install an editor**: RStudio or Positron (<https://posit.co/download/>), or VS Code with the
   "R" extension (then also run `install.packages("languageserver")`).
4. **Open the project folder** in the editor and run, from the project root:
   ```r
   source("R/00_setup.R")      # installs packages, checks the toolchain, installs CmdStan (5-15 min)
   source("R/01_smoke_test.R") # fits the pooled Weibull model; should end with "Smoke test finished"
   ```

### Running the scripts in VS Code (Windows)

1. Install the **R** extension (publisher: REditorSupport) and, in R, `install.packages("languageserver")`.
2. If R is not found, open Settings (`Ctrl+,`), search `r.rterm.windows`, and set it to your R path, e.g.
   `C:\Program Files\R\R-4.6.2\bin\R.exe` (check the version folder in `C:\Program Files\R`).
3. *File → Open Folder…* → select the project folder (the one containing `README.md`).
4. `Ctrl+Shift+P` → **R: Create R terminal**. An R console opens in the bottom panel, already in the project
   folder (check with `getwd()`).
5. Type the `source(...)` lines above at the `>` prompt and press Enter.
   Alternatively open a script and press `Ctrl+Shift+S` (*R: Source file*).

If installing a package fails with *"lib ... is not writable"*, create your personal package library once
(in any R console), then reload VS Code (`Ctrl+Shift+P` → *Developer: Reload Window*):
```r
dir.create(Sys.getenv("R_LIBS_USER"), recursive = TRUE)
.libPaths(Sys.getenv("R_LIBS_USER")); install.packages("languageserver")
```

Without the extension, use a normal terminal (`` Ctrl+` ``) in the project folder:
`& "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" R/00_setup.R` (adjust the version).

Expected smoke-test result: 0 divergences, max R-hat < 1.01, and a time ratio (treated vs untreated)
around 2.6 with a 90% interval of roughly 1.9–3.7.

## Running the analysis

From the project root, run the scripts in order (each one prints its results and writes `results/` and
`figures/`). The first run of `03` fits the models (a few minutes) and caches them in `fits/`; `04` refits
each model 10 times for grouped cross-validation (about 10 minutes the first time).

```r
source("R/01_explore.R")
source("R/02_priors.R")
source("R/03_fit_models.R")
source("R/04_model_comparison.R")
source("R/05_sensitivity.R")
source("R/06_clinical.R")
```

## Building the report

The report is a Quarto document that reads all numbers from `results/` and all figures from `figures/`.
Install Quarto (<https://quarto.org>, includes Typst, no LaTeX needed), then from the project root:

```
quarto render report/report.qmd
```

This writes `report/report.pdf`.

## References

- Huster, W. J., Brookmeyer, R., & Self, S. G. (1989). Modelling paired survival data with covariates.
  *Biometrics*, 45, 145–156.
- Therneau, T. M. `survival`: Survival Analysis. R package.
- Bürkner, P.-C. (2017). brms: An R package for Bayesian multilevel models using Stan.
  *Journal of Statistical Software*, 80(1).
- Gelman, A., et al. (2013). *Bayesian Data Analysis*, 3rd ed. CRC Press.
