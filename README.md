# Framingham Cardiovascular Risk Assessment

Interactive 10-Year Coronary Heart Disease (CHD) risk prediction and survival approximation dashboard built as a biostatistics research project based on the **Framingham Heart Study** cohort, engineered for exact parity with **R**.

🔗 **Live Demo:** [https://amirrezaalmasi13.github.io/framingham_cardio_risk/](https://amirrezaalmasi13.github.io/framingham_cardio_risk/)

---

## Highlights & UI Architecture

- **Cobalt-Dark Academic Theme:** Slate-black surfaces with cobalt/electric-blue accents, `Fraunces` display typography, `Plus Jakarta Sans` UI copy, and `JetBrains Mono` statistical readouts.
- **14/14 R-Aligned Predictors:** Full feature parity with multivariable logistic regression (`glm`) in R, including smoking dose normalization (`cigsPerDay = 0` when `currentSmoker == 0`).
- **R Parity Inspector Modal:** Built-in inspector to upload, paste, validate, copy, or download `coefficients.json`, inspect term-by-term $\beta \cdot x$ contributions, and view model evaluation metrics (`n_complete`, `test_auc`, `brier`).
- **Automatic Sync & Persistence:** Fetches `./coefficients.json` on load (transitioning from **Fallback Baseline** to **R Synced**) and caches inputs/coefficients in `localStorage`.
- **Interactive Visualizations (Chart.js):**
  - **Risk Hero & Gauge:** 10-year CHD probability, 10-year event-free survival, linear predictor ($\eta$), and odds ratio vs. a healthy reference adult.
  - **Individualized Survival Curve:** Constant-hazard exponential approximation $S(t) = \exp(-H \cdot t/10)$ where $H = -\ln(1 - p)$, compared against the reference profile.
  - **Risk Factor Contributions:** Grouped log-odds deltas ($\Delta \beta \cdot x$) across 8 clinical categories (`Age`, `Sex`, `Smoking`, `BP & HTN`, `Chol`, `Glu & DM`, `BMI & HR`, `Stroke`).

---

## Repository Structure

| File | Description |
| :--- | :--- |
| `index.html` | Standalone cobalt-dark dashboard (Tailwind CSS, Chart.js, R Parity Inspector, `localStorage` persistence). |
| `framingham_pipeline.R` | Reproducible R pipeline (80/20 split with `set.seed(42)`, `glm` logit model, `pROC` AUC, Brier score, `coefficients.json` export, and `compute_parity_dashboard()`). |
| `coefficients.json` | *(Generated after running R)* Exact exported coefficients and test-set metrics consumed automatically by `index.html`. |
| `README.md` | Project documentation, parity notes, and execution instructions. |

---

## Variables Included

- **Demographics & Smoking:** `male`, `age`, `currentSmoker`, `cigsPerDay`
- **Medical History:** `BPMeds`, `prevalentStroke`, `prevalentHyp`, `diabetes`
- **Clinical Vitals & Labs:** `totChol`, `sysBP`, `diaBP`, `BMI`, `heartRate`, `glucose`
- **Outcome:** `TenYearCHD`

---

## Reproducing 100% R Parity

1. Place `framingham.csv` in the same directory as `framingham_pipeline.R`.
2. Install required packages if missing:
   ```r
   install.packages(c("pROC", "jsonlite"))
   ```
3. Run the pipeline:
   ```r
   source("framingham_pipeline.R")
   ```
4. Upload the generated `coefficients.json` next to `index.html` in the GitHub repository (or load it directly inside the **R Parity Inspector** modal).

---

## Methodological & Academic Note

- **Fallback vs. Synced State:** Without `coefficients.json` in the repository root, the dashboard runs on built-in fallback baseline coefficients for demonstration.
- **Survival Approximation:** The web survival curve uses a constant-hazard exponential approximation derived from the logistic probability $p$, rather than a time-to-event `coxph`/`survfit` curve.
- **Disclaimer:** Educational and academic coursework use only; not intended for clinical diagnosis or medical advice.