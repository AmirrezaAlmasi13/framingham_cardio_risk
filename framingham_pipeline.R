# ==============================================================================
# Framingham 10-Year CHD Risk: Logistic Regression, Cox PH & JSON Export
# ==============================================================================

required_pkgs <- c("survival", "survminer", "pROC", "jsonlite")
missing_pkgs <- required_pkgs[!required_pkgs %in% rownames(installed.packages())]
if (length(missing_pkgs) > 0) {
  message("Install missing packages first: ", paste(missing_pkgs, collapse = ", "))
}

library(survival)
library(pROC)
library(jsonlite)

# 1. Load dataset --------------------------------------------------------------
data_path <- "framingham.csv"
if (!file.exists(data_path)) {
  stop("File 'framingham.csv' not found in working directory. Place it next to this script.")
}

df <- read.csv(data_path, stringsAsFactors = FALSE)

features <- c(
  "male", "age", "currentSmoker", "cigsPerDay", "BPMeds",
  "prevalentStroke", "prevalentHyp", "diabetes", "totChol",
  "sysBP", "diaBP", "BMI", "heartRate", "glucose"
)

# Normalize smoking dose for non-smokers
df$cigsPerDay <- ifelse(df$currentSmoker == 0, 0, df$cigsPerDay)

# Keep complete cases for baseline reproducibility (or swap with mice::mice)
model_df <- df[, c(features, "TenYearCHD")]
model_df <- na.omit(model_df)

# Optional survival columns if present in your Framingham extract
has_surv <- all(c("time", "event") %in% names(df)) || all(c("TIMEDTH", "CVD") %in% names(df))

# 2. Train / Test split (80/20 stratified-style) ------------------------------
set.seed(42)
train_idx <- sample(seq_len(nrow(model_df)), size = floor(0.8 * nrow(model_df)))
train_df  <- model_df[train_idx, ]
test_df   <- model_df[-train_idx, ]

# 3. Multivariable Logistic Regression (GLM) -----------------------------------
logit_formula <- as.formula(paste("TenYearCHD ~", paste(features, collapse = " + ")))
logit_fit <- glm(logit_formula, data = train_df, family = binomial(link = "logit"))

print(summary(logit_fit))

# Odds Ratios & 95% CI
or_table <- exp(cbind(OR = coef(logit_fit), confint.default(logit_fit)))
print(round(or_table, 4))

# Evaluation on test set
test_prob <- predict(logit_fit, newdata = test_df, type = "response")
roc_obj   <- roc(test_df$TenYearCHD, test_prob, quiet = TRUE)
auc_val   <- as.numeric(auc(roc_obj))
brier_val <- mean((test_prob - test_df$TenYearCHD)^2)

cat(sprintf("\nTest ROC-AUC: %.4f | Brier Score: %.4f\n", auc_val, brier_val))

# 4. Export coefficients for frontend alignment --------------------------------
coef_vec <- coef(logit_fit)
coef_export <- list(
  intercept       = unname(coef_vec["(Intercept)"]),
  male            = unname(coef_vec["male"]),
  age             = unname(coef_vec["age"]),
  currentSmoker   = unname(coef_vec["currentSmoker"]),
  cigsPerDay      = unname(coef_vec["cigsPerDay"]),
  BPMeds          = unname(coef_vec["BPMeds"]),
  prevalentStroke = unname(coef_vec["prevalentStroke"]),
  prevalentHyp    = unname(coef_vec["prevalentHyp"]),
  diabetes        = unname(coef_vec["diabetes"]),
  totChol         = unname(coef_vec["totChol"]),
  sysBP           = unname(coef_vec["sysBP"]),
  diaBP           = unname(coef_vec["diaBP"]),
  BMI             = unname(coef_vec["BMI"]),
  heartRate       = unname(coef_vec["heartRate"]),
  glucose         = unname(coef_vec["glucose"]),
  metrics = list(
    n_complete = nrow(model_df),
    test_auc   = round(auc_val, 4),
    brier      = round(brier_val, 4)
  )
)

write_json(coef_export, "coefficients.json", pretty = TRUE, auto_unbox = TRUE)
cat("Saved coefficients.json\n")

# 5. Cox Proportional Hazards & Kaplan-Meier (if time-to-event exists) --------
if (all(c("time", "TenYearCHD") %in% names(df))) {
  surv_df <- na.omit(df[, c("time", "TenYearCHD", features)])
  cox_formula <- as.formula(paste("Surv(time, TenYearCHD) ~", paste(features, collapse = " + ")))
  cox_fit <- coxph(cox_formula, data = surv_df)

  print(summary(cox_fit))
  ph_test <- cox.zph(cox_fit)
  print(ph_test)

  # Example individualized 10-year survival curve
  example_patient <- surv_df[1, features, drop = FALSE]
  sf <- survfit(cox_fit, newdata = example_patient)
  plot(sf, xlab = "Follow-up Time (days)", ylab = "Event-Free Survival",
       main = "Individualized Cox Survival Curve")
}
