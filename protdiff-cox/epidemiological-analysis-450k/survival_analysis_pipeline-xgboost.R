library(data.table)
library(survival)
library(caret)
library(parallel)
library(dplyr)
library(tibble)
library(doParallel)
library(foreach)
library(xgboost)
library(glmnet)

Sys.setenv(OMP_NUM_THREADS = 1)
Sys.setenv(OPENBLAS_NUM_THREADS = 1)
Sys.setenv(MKL_NUM_THREADS = 1)
Sys.setenv(VECLIB_MAXIMUM_THREADS = 1)
Sys.setenv(NUMEXPR_NUM_THREADS = 1)

find_project_root <- function(marker = "ReadME.md") {
  current <- normalizePath(".", winslash = "/", mustWork = TRUE)
  repeat {
    candidate <- file.path(current, marker)
    if (file.exists(candidate)) return(current)
    parent <- dirname(current)
    if (parent == current) stop("Unable to locate project root.")
    current <- parent
  }
}

load_cols <- function(data_dir, txt_file) {
  lines <- readLines(file.path(data_dir, "baseline_blood_proteomic_wide", txt_file), warn = FALSE)
  lines <- trimws(lines)
  lines[nzchar(lines)]
}

compute_dr_at_fixed_fpr <- function(score_vec, status_vec, fpr_target) {
  valid <- is.finite(score_vec) & !is.na(status_vec)
  if (!any(valid)) {
    return(data.frame(FPR_Target = fpr_target, FPR_Achieved = NA_real_,
                      Detection_Rate = NA_real_, Threshold = NA_real_,
                      stringsAsFactors = FALSE))
  }

  score  <- as.numeric(score_vec[valid])
  status <- as.integer(status_vec[valid])
  n_cases    <- sum(status == 1)
  n_controls <- sum(status == 0)

  if (n_cases == 0 || n_controls == 0) {
    return(data.frame(FPR_Target = fpr_target, FPR_Achieved = NA_real_,
                      Detection_Rate = NA_real_, Threshold = NA_real_,
                      stringsAsFactors = FALSE))
  }

  ord          <- order(score, decreasing = TRUE)
  score_sorted <- score[ord]
  status_sorted <- status[ord]
  tp <- cumsum(status_sorted == 1)
  fp <- cumsum(status_sorted == 0)

  change_idx <- c(which(diff(score_sorted) != 0), length(score_sorted))
  metrics_df <- data.frame(
    Threshold      = score_sorted[change_idx],
    Detection_Rate = tp[change_idx] / n_cases,
    FPR_Achieved   = fp[change_idx] / n_controls,
    stringsAsFactors = FALSE
  )

  below_target <- metrics_df %>% filter(FPR_Achieved <= fpr_target)
  if (nrow(below_target) > 0) {
    chosen <- below_target %>% arrange(desc(Detection_Rate), desc(FPR_Achieved)) %>% slice(1)
  } else {
    chosen <- metrics_df %>%
      mutate(dist = abs(FPR_Achieved - fpr_target)) %>%
      arrange(dist, desc(Detection_Rate)) %>%
      slice(1) %>%
      select(-dist)
  }
  chosen %>% mutate(FPR_Target = fpr_target) %>%
    select(FPR_Target, FPR_Achieved, Detection_Rate, Threshold)
}

compute_standardized_hr <- function(score_vec, test_data) {
  valid <- is.finite(score_vec) & is.finite(test_data$time_to_event) & !is.na(test_data$status)
  if (!any(valid)) {
    return(data.frame(Std_HR = NA_real_, Std_HR_CI_Lower = NA_real_,
                      Std_HR_CI_Upper = NA_real_, Std_HR_P = NA_real_,
                      stringsAsFactors = FALSE))
  }
  dat <- data.frame(
    time_to_event = as.numeric(test_data$time_to_event[valid]),
    status        = as.integer(test_data$status[valid]),
    score_scaled  = as.numeric(scale(score_vec[valid]))
  )
  if (length(unique(dat$score_scaled)) <= 1 || length(unique(dat$status)) <= 1) {
    return(data.frame(Std_HR = NA_real_, Std_HR_CI_Lower = NA_real_,
                      Std_HR_CI_Upper = NA_real_, Std_HR_P = NA_real_,
                      stringsAsFactors = FALSE))
  }
  fit <- tryCatch(
    coxph(Surv(time_to_event, status) ~ score_scaled, data = dat),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(data.frame(Std_HR = NA_real_, Std_HR_CI_Lower = NA_real_,
                      Std_HR_CI_Upper = NA_real_, Std_HR_P = NA_real_,
                      stringsAsFactors = FALSE))
  }
  sm  <- summary(fit)
  idx <- which(rownames(sm$coefficients) == "score_scaled")
  ce  <- as.numeric(sm$coefficients[idx, "coef"])
  se  <- as.numeric(sm$coefficients[idx, "se(coef)"])
  pv  <- as.numeric(sm$coefficients[idx, "Pr(>|z|)"])
  data.frame(Std_HR = exp(ce), Std_HR_CI_Lower = exp(ce - 1.96 * se),
             Std_HR_CI_Upper = exp(ce + 1.96 * se), Std_HR_P = pv,
             stringsAsFactors = FALSE)
}

# XGBoost Cox survival model (generic — reused for M1 and M2)
xgboost_cox <- function(train_data, pred_vec, test_data, boot_samples, boot_times) {
  # survival:cox label: positive = event, negative = censored
  make_label <- function(d) ifelse(d$status == 1, d$time_to_event, -d$time_to_event)

  x_train <- as.matrix(train_data[, ..pred_vec])
  dtrain  <- xgb.DMatrix(data = x_train, label = make_label(train_data))

  x_test <- as.matrix(test_data[, ..pred_vec])
  dtest  <- xgb.DMatrix(data = x_test, label = make_label(test_data))

  params <- list(
    objective        = "survival:cox",
    eval_metric      = "cox-nloglik",
    eta              = 0.05,
    max_depth        = 4,
    subsample        = 0.8,
    colsample_bytree = 0.8,
    min_child_weight = 10,
    nthread          = 1
  )

  set.seed(354)
  cv_res <- xgb.cv(
    params                = params,
    data                  = dtrain,
    nrounds               = 1000,
    nfold                 = 5,
    early_stopping_rounds = 30,
    verbose               = 0
  )

  # best_iteration can be NULL / length-0 / 0 in older xgboost versions
  best_nrounds <- tryCatch({
    bi <- cv_res$best_iteration
    if (is.null(bi) || length(bi) == 0 || !is.finite(bi) || bi < 1L) {
      # fall back to the row with minimum mean test loss
      eval_log    <- cv_res$evaluation_log
      metric_col  <- grep("test.*mean$", names(eval_log), value = TRUE)[1]
      if (length(metric_col) == 1 && !is.na(metric_col)) {
        as.integer(which.min(eval_log[[metric_col]]))
      } else {
        100L
      }
    } else {
      max(1L, as.integer(bi))
    }
  }, error = function(e) 100L)

  cat(sprintf("XGBoost CV selected nrounds = %d\n", best_nrounds))

  model <- xgb.train(
    params  = params,
    data    = dtrain,
    nrounds = best_nrounds,
    verbose = 0
  )

  # Predict once on the full test set — never pass the model into parallel workers
  pred_score    <- predict(model, newdata = dtest)
  surv_test_mat <- as.matrix(Surv(test_data$time_to_event, test_data$status))

  # Bootstrap only resamples the pre-computed scores (fast, no xgboost in workers)
  boot_cindex <- foreach(
    i = seq_len(boot_times), .combine = c,
    .packages = "glmnet"
  ) %dopar% {
    idx <- boot_samples[[i]]
    glmnet::Cindex(pred_score[idx], surv_test_mat[idx, ])
  }
  importance <- xgb.importance(model = model)

  list(
    model        = model,
    best_nrounds = best_nrounds,
    Cindex.vec   = boot_cindex,
    Cindex.mean  = mean(boot_cindex, na.rm = TRUE),
    ci.low       = as.numeric(quantile(boot_cindex, 0.025, na.rm = TRUE)),
    ci.upp       = as.numeric(quantile(boot_cindex, 0.975, na.rm = TRUE)),
    pred_score   = pred_score,
    importance   = importance
  )
}

# ── Command-line arguments ────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
disease_code <- if (length(args) >= 1 && nzchar(args[1])) as.character(args[1]) else {
  warning("No disease code supplied; fallback to diabetes_t2")
  "diabetes_t2"
}
boot_times <- if (length(args) >= 2 && nzchar(args[2])) as.integer(args[2]) else 1000
if (!is.finite(boot_times) || boot_times < 50) {
  warning("Invalid boot_times; fallback to 1000")
  boot_times <- 1000
}

cat("Disease code :", disease_code, "\n")
cat("Bootstrap times:", boot_times, "\n")
start_time <- Sys.time()

# ── Paths ─────────────────────────────────────────────────────────────────────
project_root <- find_project_root()
data_dir     <- file.path(project_root, "data")
baseline_csv <- file.path(data_dir, "baseline_blood_proteomic_wide", "baseline_blood_proteomic_wide_450k.csv")
cox_dir      <- file.path(data_dir, "cox_data_450k")
results_dir  <- file.path(project_root, "result", "survival-analysis-450k-xgboost", disease_code)
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)

# ── Parallel setup ────────────────────────────────────────────────────────────
mc_cores <- max(1, parallel::detectCores() - 60)
registerDoParallel(cores = mc_cores)
cat("Using", mc_cores, "cores for parallel computation.\n")

# ── Load columns and data ─────────────────────────────────────────────────────
basic_vars <- load_cols(data_dir, "baseline_columns.txt")
blood_vars <- load_cols(data_dir, "blood_columns.txt")
vprot_vars <- load_cols(data_dir, "vprot_columns.txt")

cat(sprintf("Feature counts — clinical: %d  blood: %d  vprot: %d\n",
            length(basic_vars), length(blood_vars), length(vprot_vars)))

required_columns <- c("eid", basic_vars, blood_vars, vprot_vars)
feature_data <- fread(baseline_csv, select = required_columns, nThread = mc_cores)

cox_files <- list.files(cox_dir, pattern = paste0("^", disease_code, "\\.csv$"), full.names = TRUE)
if (length(cox_files) == 0) stop("No Cox data file found for disease code: ", disease_code)
cox_data <- fread(cox_files[1], nThread = mc_cores)
cox_data$time_to_event <- as.numeric(cox_data$time_to_event)
cox_data$status        <- as.integer(cox_data$status)

df <- merge(cox_data, feature_data, by = "eid", all = FALSE)
df <- df[complete.cases(df[, ..required_columns]), ]
df$status_factor <- factor(df$status, levels = c(0, 1))

n_cases <- sum(df$status == 1)
cat("Total cases for", disease_code, ":", n_cases, "\n")
if (n_cases < 50) stop("Too few incident cases (<50); cannot run stable model.")

# ── Train / test split ────────────────────────────────────────────────────────
set.seed(3456)
if ((n_cases / 4) > 200) {
  cat("Strategy: 3-way split (Train 50%, Opti 25%, Test 25%)\n")
  idx1   <- createDataPartition(df$status_factor, p = 0.5, list = FALSE)
  u_train <- df[idx1, ]
  rest    <- df[-idx1, ]
  idx2   <- createDataPartition(rest$status_factor, p = 0.5, list = FALSE)
  u_test  <- rest[idx2, ]
  u_opti  <- rest[-idx2, ]
  train_data <- u_opti
} else {
  cat("Strategy: 2-way split (Train 70%, Test 30%)\n")
  idx1   <- createDataPartition(df$status_factor, p = 0.7, list = FALSE)
  u_train <- df[idx1, ]
  u_test  <- df[-idx1, ]
  train_data <- u_train
}

if (nrow(u_test) == 0) stop("Test split is empty.")

set.seed(123)
boot_samples <- lapply(seq_len(boot_times), function(x) sample(nrow(u_test), nrow(u_test), replace = TRUE))

# ── Model 1: XGBoost Cox (Clinical + Blood) ───────────────────────────────────
pred_m1 <- c(basic_vars, blood_vars)
cat("Running Model 1 (XGBoost Cox, Clinical + Blood)...\n")
res_m1 <- xgboost_cox(
  train_data   = train_data,
  pred_vec     = pred_m1,
  test_data    = u_test,
  boot_samples = boot_samples,
  boot_times   = boot_times
)
cat(sprintf("M1 XGBoost C-index: %.4f [%.4f, %.4f]\n",
            res_m1$Cindex.mean, res_m1$ci.low, res_m1$ci.upp))

# ── Model 2: XGBoost Cox (Clinical + Virtual Proteins) ───────────────────────
pred_m2 <- c(basic_vars, vprot_vars)
cat(sprintf("Running Model 2 (XGBoost Cox, Clinical + All %d Virtual Proteins)...\n",
            length(vprot_vars)))
res_m2 <- xgboost_cox(
  train_data   = train_data,
  pred_vec     = pred_m2,
  test_data    = u_test,
  boot_samples = boot_samples,
  boot_times   = boot_times
)
cat(sprintf("M2 XGBoost C-index: %.4f [%.4f, %.4f]\n",
            res_m2$Cindex.mean, res_m2$ci.low, res_m2$ci.upp))

# ── Metrics helper ────────────────────────────────────────────────────────────
make_model_row <- function(model_name, feature_set, n_features, res_obj) {
  score  <- as.numeric(res_obj$pred_score)
  dr10   <- compute_dr_at_fixed_fpr(score, u_test$status, 0.10)
  dr20   <- compute_dr_at_fixed_fpr(score, u_test$status, 0.20)
  std_hr <- compute_standardized_hr(score, u_test)
  data.frame(
    Disease           = disease_code,
    Model             = model_name,
    Feature_Set       = feature_set,
    N_Features        = n_features,
    Best_Nrounds      = res_obj$best_nrounds,
    Mean_C_index      = res_obj$Cindex.mean,
    CI_Lower          = res_obj$ci.low,
    CI_Upper          = res_obj$ci.upp,
    DR_at_FPR10       = as.numeric(dr10$Detection_Rate[1]),
    DR10_FPR_Achieved = as.numeric(dr10$FPR_Achieved[1]),
    DR_at_FPR20       = as.numeric(dr20$Detection_Rate[1]),
    DR20_FPR_Achieved = as.numeric(dr20$FPR_Achieved[1]),
    Std_HR            = as.numeric(std_hr$Std_HR[1]),
    Std_HR_CI_Lower   = as.numeric(std_hr$Std_HR_CI_Lower[1]),
    Std_HR_CI_Upper   = as.numeric(std_hr$Std_HR_CI_Upper[1]),
    Std_HR_P          = as.numeric(std_hr$Std_HR_P[1]),
    stringsAsFactors  = FALSE
  )
}

summary_metrics <- bind_rows(
  make_model_row("M1_XGBoost", "Clinical + Blood",
                 length(pred_m1), res_m1),
  make_model_row("M2_XGBoost", sprintf("Clinical + All %d Virtual Proteins", length(vprot_vars)),
                 length(pred_m2), res_m2)
)

boot_vectors <- data.frame(
  Bootstrap_Iter     = seq_len(boot_times),
  M1_XGBoost_C_index = as.numeric(res_m1$Cindex.vec),
  M2_XGBoost_C_index = as.numeric(res_m2$Cindex.vec)
)

patient_predictions <- data.frame(
  Patient_ID   = u_test$eid,
  True_Time    = u_test$time_to_event,
  True_Status  = u_test$status,
  M1_XGB_Score = as.numeric(res_m1$pred_score),
  M2_XGB_Score = as.numeric(res_m2$pred_score)
)

# ── Save results ──────────────────────────────────────────────────────────────
summary_file      <- file.path(results_dir, sprintf("%s_xgboost_summary.csv",              disease_code))
boot_file         <- file.path(results_dir, sprintf("%s_xgboost_boot_vectors.csv",         disease_code))
pred_file         <- file.path(results_dir, sprintf("%s_xgboost_predictions.csv",          disease_code))
m1_imp_file       <- file.path(results_dir, sprintf("%s_m1_xgboost_feature_importance.csv",disease_code))
m2_imp_file       <- file.path(results_dir, sprintf("%s_m2_xgboost_feature_importance.csv",disease_code))

write.csv(summary_metrics,     summary_file, row.names = FALSE)
write.csv(boot_vectors,        boot_file,    row.names = FALSE)
write.csv(patient_predictions, pred_file,    row.names = FALSE)
write.csv(res_m1$importance,   m1_imp_file,  row.names = FALSE)
write.csv(res_m2$importance,   m2_imp_file,  row.names = FALSE)

cat("Results saved to:\n")
cat(" -", summary_file, "\n")
cat(" -", boot_file,    "\n")
cat(" -", pred_file,    "\n")
cat(" -", m1_imp_file,  "\n")
cat(" -", m2_imp_file,  "\n")

print(summary_metrics)

end_time <- Sys.time()
cat("\n========================================\n")
cat("Pipeline completed successfully!\n")
cat("Total time:", round(difftime(end_time, start_time, units = "mins"), 2), "minutes\n")
cat("========================================\n")
