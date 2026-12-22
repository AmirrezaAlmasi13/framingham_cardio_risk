# ==============================================================================
# framingham_pipeline.R
# 100% Parity Pipeline with Framingham_CHD_Risk_Dashboard_2.html
# ==============================================================================

required_pkgs <- c("pROC", "jsonlite")
missing_pkgs <- required_pkgs[!required_pkgs %in% rownames(installed.packages())]
if (length(missing_pkgs) > 0) {
  stop("Please install required packages first: ", paste(missing_pkgs, collapse = ", "))
}

library(pROC)
library(jsonlite)

predictors <- c(
  "male", "age", "currentSmoker", "cigsPerDay", "BPMeds",
  "prevalentStroke", "prevalentHyp", "diabetes", "totChol",
  "sysBP", "diaBP", "BMI", "heartRate", "glucose"
)

ref_patient <- data.frame(
  male = 0, age = 45, currentSmoker = 0, cigsPerDay = 0, BPMeds = 0,
  prevalentStroke = 0, prevalentHyp = 0, diabetes = 0, totChol = 190,
  sysBP = 120, diaBP = 78, BMI = 24, heartRate = 70, glucose = 85
)

data_path <- "framingham.csv"
if (!file.exists(data_path)) {
  stop("framingham.csv not found in working directory.")
}

df <- read.csv(data_path, stringsAsFactors = FALSE)

required_cols <- c(predictors, "TenYearCHD")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop("Missing columns in framingham.csv: ", paste(missing_cols, collapse = ", "))
}

df$currentSmoker <- ifelse(as.numeric(df$currentSmoker) != 0, 1, 0)
df$cigsPerDay <- ifelse(df$currentSmoker == 0, 0, as.numeric(df$cigsPerDay))

model_df <- na.omit(df[, required_cols])
model_df$TenYearCHD <- as.numeric(model_df$TenYearCHD)

set.seed(42)
n_total <- nrow(model_df)
train_idx <- sample(seq_len(n_total), size = floor(0.8 * n_total))
train_df <- model_df[train_idx, , drop = FALSE]
test_df  <- model_df[-train_idx, , drop = FALSE]

logit_formula <- as.formula(paste("TenYearCHD ~", paste(predictors, collapse = " + ")))
logit_fit <- glm(logit_formula, data = train_df, family = binomial(link = "logit"))

test_prob <- as.numeric(predict(logit_fit, newdata = test_df, type = "response"))
roc_obj   <- roc(response = test_df$TenYearCHD, predictor = test_prob, quiet = TRUE)
test_auc  <- round(as.numeric(auc(roc_obj)), 4)
brier_val <- round(mean((test_prob - test_df$TenYearCHD)^2), 4)

coef_vec <- coef(logit_fit)

export_obj <- list(
  intercept       = unname(as.numeric(coef_vec["(Intercept)"])),
  male            = unname(as.numeric(coef_vec["male"])),
  age             = unname(as.numeric(coef_vec["age"])),
  currentSmoker   = unname(as.numeric(coef_vec["currentSmoker"])),
  cigsPerDay      = unname(as.numeric(coef_vec["cigsPerDay"])),
  BPMeds          = unname(as.numeric(coef_vec["BPMeds"])),
  prevalentStroke = unname(as.numeric(coef_vec["prevalentStroke"])),
  prevalentHyp    = unname(as.numeric(coef_vec["prevalentHyp"])),
  diabetes        = unname(as.numeric(coef_vec["diabetes"])),
  totChol         = unname(as.numeric(coef_vec["totChol"])),
  sysBP           = unname(as.numeric(coef_vec["sysBP"])),
  diaBP           = unname(as.numeric(coef_vec["diaBP"])),
  BMI             = unname(as.numeric(coef_vec["BMI"])),
  heartRate       = unname(as.numeric(coef_vec["heartRate"])),
  glucose         = unname(as.numeric(coef_vec["glucose"])),
  metrics = list(
    n_complete = as.integer(n_total),
    test_auc   = test_auc,
    brier      = brier_val
  )
)

write_json(export_obj, "coefficients.json", pretty = TRUE, auto_unbox = TRUE, digits = 10)

compute_parity_dashboard <- function(patient_df, coef_json = export_obj) {
  beta <- c(coef_json$intercept, vapply(predictors, function(k) coef_json[[k]], numeric(1)))
  names(beta) <- c("(Intercept)", predictors)

  x_mat   <- cbind(`(Intercept)` = 1, as.matrix(patient_df[, predictors, drop = FALSE]))
  ref_mat <- cbind(`(Intercept)` = 1, as.matrix(ref_patient[, predictors, drop = FALSE]))

  eta     <- as.numeric(x_mat %*% beta)
  ref_eta <- as.numeric(ref_mat %*% beta)

  p <- pmin(pmax(1 / (1 + exp(-eta)), 1e-4), 1 - 1e-4)
  H <- -log(1 - p)
  years <- 0:10

  ref_p <- pmin(pmax(1 / (1 + exp(-ref_eta)), 1e-4), 1 - 1e-4)
  ref_H <- -log(1 - ref_p)

  d <- as.matrix(patient_df[, predictors, drop = FALSE]) -
       matrix(as.numeric(ref_patient[1, predictors]), nrow = nrow(patient_df), ncol = length(predictors), byrow = TRUE)
  colnames(d) <- predictors

  grouped_contrib <- data.frame(
    Age        = beta["age"] * d[, "age"],
    Sex        = beta["male"] * d[, "male"],
    Smoking    = beta["currentSmoker"] * d[, "currentSmoker"] + beta["cigsPerDay"] * d[, "cigsPerDay"],
    BP_HTN     = beta["sysBP"] * d[, "sysBP"] + beta["diaBP"] * d[, "diaBP"] +
                 beta["prevalentHyp"] * d[, "prevalentHyp"] + beta["BPMeds"] * d[, "BPMeds"],
    Chol       = beta["totChol"] * d[, "totChol"],
    Glu_DM     = beta["glucose"] * d[, "glucose"] + beta["diabetes"] * d[, "diabetes"],
    BMI_HR     = beta["BMI"] * d[, "BMI"] + beta["heartRate"] * d[, "heartRate"],
    Stroke     = beta["prevalentStroke"] * d[, "prevalentStroke"]
  )

  surv_matrix <- t(vapply(H, function(h_i) round(exp(-h_i * (years / 10)) * 100, 2), numeric(length(years))))
  colnames(surv_matrix) <- paste0("Yr_", years)

  ref_surv <- round(exp(-ref_H * (years / 10)) * 100, 2)

  list(
    summary = data.frame(
      eta = eta,
      risk_pct = p * 100,
      survival_10y_pct = (1 - p) * 100,
      or_vs_ref = exp(eta - ref_eta)
    ),
    grouped_contrib = round(grouped_contrib, 3),
    survival_curve = surv_matrix,
    ref_survival_curve = setNames(ref_surv, paste0("Yr_", years))
  )
}
