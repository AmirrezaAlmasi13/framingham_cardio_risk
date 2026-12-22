# Framingham Cardiovascular Risk Assessment

Interactive 10-Year Coronary Heart Disease (CHD) risk prediction and survival profile web application built as a biostatistics research project based on the **Framingham Heart Study** cohort.

🔗 **Live Demo:** [https://amirrezaalmasi13.github.io/framingham_cardio_risk/](https://amirrezaalmasi13.github.io/framingham_cardio_risk/)

---

## Project Overview

This repository bridges statistical modeling in **R** with an interactive client-side **web dashboard**. It allows users to input clinical indicators and visualize:
- **10-Year CHD Risk Probability** (Low / Moderate / High stratification)
- **Relative Hazard Score** compared to a baseline healthy profile
- **Individualized 10-Year Event-Free Survival Curve**
- **Risk Factor Contributions** (log-odds impact of each clinical variable)

---

## Repository Structure

| File | Description |
| :--- | :--- |
| `index.html` | Responsive web application frontend (HTML, Tailwind CSS, Chart.js) hosted via GitHub Pages. |
| `framingham_pipeline.R` | Statistical analysis pipeline in R for data preprocessing, Logistic Regression (`glm`), Cox Proportional Hazards (`coxph`), model evaluation (ROC-AUC, Brier Score), and JSON export of model coefficients. |
| `README.md` | Project documentation and usage instructions. |

---

## Variables Included

The models align with standard variables from `framingham.csv`:
- **Demographics:** `male`, `age`
- **Lifestyle & Medical History:** `currentSmoker`, `cigsPerDay`, `BPMeds`, `prevalentStroke`, `prevalentHyp`, `diabetes`
- **Clinical Measurements:** `totChol`, `sysBP`, `diaBP`, `BMI`, `heartRate`, `glucose`
- **Outcome:** `TenYearCHD` (10-year risk of coronary heart disease)

---

## How to Run the R Statistical Pipeline

1. Place your copy of `framingham.csv` in the same directory as `framingham_pipeline.R`.
2. Install required R packages if not already available:
   ```r
   install.packages(c("survival", "survminer", "pROC", "jsonlite"))
   ```
3. Run the script in RStudio or via terminal:
   ```r
   source("framingham_pipeline.R")
   ```
4. The script outputs model summaries, Odds Ratios (95% CI), test-set **ROC-AUC** and **Brier Score**, and exports exact regression coefficients to `coefficients.json` for seamless integration with `index.html`.

---

## Academic Note

The live web interface currently uses illustrative logistic regression coefficients for client-side demonstration. For formal academic evaluation and reproducibility, run `framingham_pipeline.R` on `framingham.csv` and replace the JavaScript `COEF` object in `index.html` with the exported values from `coefficients.json`.