library(jsonlite)
library(data.table)
library(survival)
library(caret)
library(glmnet)
library(parallel)
library(dplyr)
library(tibble)
library(doParallel)
library(foreach)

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

compute_risk_at_time <- function(res_obj, train_data, train_surv, pred_vec, eval_time = 10) {
  train_matrix <- as.matrix(train_data[, ..pred_vec])
  train_lp <- as.numeric(predict(res_obj$glmnet.opt, type = "link",
                                  newx = train_matrix, s = res_obj$lambda.opt))
  baseline_fit <- coxph(train_surv ~ offset(train_lp))
  s0_t <- tryCatch({
    surv_vals <- summary(survfit(baseline_fit), times = eval_time, extend = TRUE)$surv
    if (length(surv_vals) == 0 || is.na(surv_vals[1])) NA_real_ else as.numeric(surv_vals[1])
  }, error = function(e) NA_real_)

  if (is.na(s0_t)) {
    warning(sprintf("Unable to estimate baseline survival at time = %.2f; returning NA.", eval_time))
    return(rep(NA_real_, length(res_obj$linear.predictor)))
  }
  pmin(pmax(1 - s0_t ^ exp(res_obj$linear.predictor), 0), 1)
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
      arrange(dist, desc(Detection_Rate)) %>% slice(1) %>% select(-dist)
  }
  chosen %>% mutate(FPR_Target = fpr_target) %>%
    select(FPR_Target, FPR_Achieved, Detection_Rate, Threshold)
}

compute_standardized_hr <- function(score_vec, test_data, adjust_vars = NULL) {
  valid <- is.finite(score_vec) & is.finite(test_data$time_to_event) & !is.na(test_data$status)
  if (!is.null(adjust_vars) && length(adjust_vars) > 0) {
    valid <- valid & complete.cases(test_data[, ..adjust_vars])
  }
  if (!any(valid)) {
    return(data.frame(Std_HR = NA_real_, Std_HR_CI_Lower = NA_real_,
                      Std_HR_CI_Upper = NA_real_, Std_HR_P = NA_real_,
                      stringsAsFactors = FALSE))
  }
  dat <- data.frame(
    time_to_event = as.numeric(test_data$time_to_event[valid]),
    status        = as.integer(test_data$status[valid]),
    score         = as.numeric(score_vec[valid])
  )
  if (!is.null(adjust_vars) && length(adjust_vars) > 0) {
    dat <- cbind(dat, as.data.frame(test_data[valid, ..adjust_vars]))
  }
  if (length(unique(dat$score)) <= 1 || length(unique(dat$status)) <= 1) {
    return(data.frame(Std_HR = NA_real_, Std_HR_CI_Lower = NA_real_,
                      Std_HR_CI_Upper = NA_real_, Std_HR_P = NA_real_,
                      stringsAsFactors = FALSE))
  }
  dat$score_scaled <- as.numeric(scale(dat$score))
  model_formula <- if (!is.null(adjust_vars) && length(adjust_vars) > 0) {
    as.formula(paste("Surv(time_to_event, status) ~ score_scaled +",
                     paste(adjust_vars, collapse = " + ")))
  } else {
    Surv(time_to_event, status) ~ score_scaled
  }
  fit <- tryCatch(coxph(model_formula, data = dat), error = function(e) NULL)
  if (is.null(fit)) {
    return(data.frame(Std_HR = NA_real_, Std_HR_CI_Lower = NA_real_,
                      Std_HR_CI_Upper = NA_real_, Std_HR_P = NA_real_,
                      stringsAsFactors = FALSE))
  }
  sm  <- summary(fit)
  idx <- which(rownames(sm$coefficients) == "score_scaled")
  if (length(idx) == 0) {
    return(data.frame(Std_HR = NA_real_, Std_HR_CI_Lower = NA_real_,
                      Std_HR_CI_Upper = NA_real_, Std_HR_P = NA_real_,
                      stringsAsFactors = FALSE))
  }
  ce <- as.numeric(sm$coefficients[idx[1], "coef"])
  se <- as.numeric(sm$coefficients[idx[1], "se(coef)"])
  pv <- as.numeric(sm$coefficients[idx[1], "Pr(>|z|)"])
  data.frame(Std_HR = exp(ce), Std_HR_CI_Lower = exp(ce - 1.96 * se),
             Std_HR_CI_Upper = exp(ce + 1.96 * se), Std_HR_P = pv,
             stringsAsFactors = FALSE)
}

build_penalty_factor <- function(pred_vec, fixed_vars = NULL) {
  pf <- rep(1, length(pred_vec))
  names(pf) <- pred_vec
  if (!is.null(fixed_vars) && length(fixed_vars) > 0) pf[pred_vec %in% fixed_vars] <- 0
  if (all(pf == 0)) { pf <- rep(1, length(pred_vec)); names(pf) <- pred_vec }
  pf
}

compute_component_score <- function(res_obj, data_obj, component_vars) {
  if (length(component_vars) == 0) return(rep(0, nrow(data_obj)))
  coef_mat <- as.matrix(coef(res_obj$glmnet.opt, s = res_obj$lambda.opt))
  coef_vec <- as.numeric(coef_mat[, 1])
  names(coef_vec) <- rownames(coef_mat)
  kept <- intersect(component_vars, names(coef_vec))
  kept <- kept[abs(coef_vec[kept]) > 0]
  if (length(kept) == 0) return(rep(0, nrow(data_obj)))
  as.numeric(as.matrix(data_obj[, ..kept]) %*% coef_vec[kept])
}

extract_protein_coefficients <- function(res_obj, protein_vars, prefix_pattern, feature_type) {
  coef_matrix <- as.matrix(res_obj$opt.coefficients)
  data.frame(Feature_Name = rownames(coef_matrix),
             Coefficient  = as.numeric(coef_matrix[, 1]),
             stringsAsFactors = FALSE) %>%
    filter(Feature_Name %in% protein_vars,
           is.finite(Coefficient), abs(Coefficient) > 0) %>%
    mutate(Hazard_Ratio = exp(Coefficient),
           Base_Protein = sub(prefix_pattern, "", Feature_Name),
           Feature_Type = feature_type) %>%
    arrange(desc(abs(Coefficient)))
}

collect_model_metrics <- function(model_name, feature_set, n_proteins,
                                   res_obj, score_vec, test_data, eval_time,
                                   hr_score_vec = NULL, hr_adjust_vars = NULL) {
  if (is.null(hr_score_vec)) hr_score_vec <- score_vec
  dr10   <- compute_dr_at_fixed_fpr(score_vec, test_data$status, 0.10)
  dr20   <- compute_dr_at_fixed_fpr(score_vec, test_data$status, 0.20)
  std_hr <- compute_standardized_hr(hr_score_vec, test_data, hr_adjust_vars)
  data.frame(
    Model            = model_name,
    Feature_Set      = feature_set,
    N_Selected_Proteins = n_proteins,
    Mean_C_index     = as.numeric(res_obj$Cindex.mean),
    CI_Lower         = as.numeric(res_obj$ci.low),
    CI_Upper         = as.numeric(res_obj$ci.upp),
    DR_at_FPR10      = as.numeric(dr10$Detection_Rate[1]),
    DR10_Threshold   = as.numeric(dr10$Threshold[1]),
    DR10_FPR_Achieved = as.numeric(dr10$FPR_Achieved[1]),
    DR_at_FPR20      = as.numeric(dr20$Detection_Rate[1]),
    DR20_Threshold   = as.numeric(dr20$Threshold[1]),
    DR20_FPR_Achieved = as.numeric(dr20$FPR_Achieved[1]),
    Std_HR           = as.numeric(std_hr$Std_HR[1]),
    Std_HR_CI_Lower  = as.numeric(std_hr$Std_HR_CI_Lower[1]),
    Std_HR_CI_Upper  = as.numeric(std_hr$Std_HR_CI_Upper[1]),
    Std_HR_P         = as.numeric(std_hr$Std_HR_P[1]),
    stringsAsFactors = FALSE
  )
}

# Elastic-net Cox model (alpha=0.5 for M1/M2/M3, alpha=0 for M0).
# Bootstrap pre-computes full-test predictions to avoid passing the model object
# into parallel workers (serialisation bottleneck with large feature sets).
coxnet.optim.fixed.r <- function(Train.data, pred.vec, fixed.vars,
                                  Train.surv.data, times, Test.data,
                                  Test.surv.data, boot.samples,
                                  alpha = 0.5) {

  if (sum(!complete.cases(Train.data[, ..pred.vec])) != 0) stop("Missing training values for predictors")
  if (sum(!complete.cases(Test.data[, ..pred.vec]))  != 0) stop("Missing testing values for predictors")
  if (any(is.na(Train.surv.data))) stop("Missing training survival values")
  if (any(is.na(Test.surv.data)))  stop("Missing testing survival values")

  Train.matrix      <- as.matrix(Train.data[, ..pred.vec])
  Train.surv.matrix <- as.matrix(Train.surv.data)
  Test.matrix       <- as.matrix(Test.data[, ..pred.vec])
  Test.surv.matrix  <- as.matrix(Test.surv.data)
  penalty.factor    <- build_penalty_factor(pred.vec, fixed.vars)

  set.seed(354)
  las.morb <- cv.glmnet(
    Train.matrix, Train.surv.matrix,
    family         = "cox",
    alpha          = alpha,
    lambda         = 10^-seq(10, .25, -.25),
    nfolds         = 5,
    penalty.factor = penalty.factor
  )

  coxnet.opt <- las.morb$glmnet.fit
  s.opt      <- las.morb$lambda.min
  opt.coef   <- coef(coxnet.opt, s = s.opt)

  # Pre-compute predictions on full test set; workers only need numeric vectors
  pred.lp   <- as.numeric(predict(coxnet.opt, type = "link",     newx = Test.matrix, s = s.opt))
  pred.risk <- as.numeric(predict(coxnet.opt, type = "response", newx = Test.matrix, s = s.opt))

  boot.cindex <- foreach(i = seq_len(times), .combine = c, .packages = "glmnet") %dopar% {
    idx <- boot.samples[[i]]
    glmnet::Cindex(pred.risk[idx], Test.surv.matrix[idx, ])
  }

  list(
    glmnet.opt       = coxnet.opt,
    lambda.opt       = s.opt,
    opt.coefficients = opt.coef,
    Cindex.vec       = boot.cindex,
    Cindex.mean      = mean(boot.cindex, na.rm = TRUE),
    ci.low           = quantile(boot.cindex, 0.025, na.rm = TRUE),
    ci.upp           = quantile(boot.cindex, 0.975, na.rm = TRUE),
    linear.predictor = pred.lp,
    relative.risk    = pred.risk,
    penalty.factor   = penalty.factor
  )
}

# ── Command-line arguments ────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
disease_code <- if (length(args) >= 1 && nzchar(args[1])) as.character(args[1]) else {
  warning("No disease code supplied; fallback to Rh_valve")
  "Rh_valve"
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
baseline_csv <- file.path(data_dir, "baseline_blood_proteomic_wide",
                           "baseline_blood_proteomic_wide_45k.csv")
cox_dir      <- file.path(data_dir, "cox_data_45k")
results_dir  <- file.path(project_root, "result", "survival-analysis-45k-v3", disease_code)
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)

# ── Parallel setup ────────────────────────────────────────────────────────────
mc_cores <- max(1, parallel::detectCores() - 80)
registerDoParallel(cores = mc_cores)
cat("Using", mc_cores, "cores for parallel computation.\n")

# ── Load column lists and data ────────────────────────────────────────────────
basic_vars <- load_cols(data_dir, "baseline_columns.txt")
blood_vars <- load_cols(data_dir, "blood_columns.txt")
rprot_vars <- load_cols(data_dir, "rprot_columns.txt")
vprot_vars <- load_cols(data_dir, "vprot_columns.txt")

cat(sprintf("Feature counts — clinical: %d  blood: %d  rprot: %d  vprot: %d\n",
            length(basic_vars), length(blood_vars), length(rprot_vars), length(vprot_vars)))

required_columns <- c("eid", basic_vars, blood_vars, rprot_vars, vprot_vars)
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
if (n_cases < 50) stop("Too few incident cases (<50); cannot run stable model comparison.")

# ── Train / test split ────────────────────────────────────────────────────────
set.seed(3456)
if ((n_cases / 4) > 200) {
  cat("Strategy: 3-way split (Train 50%, Opti 25%, Test 25%)\n")
  idx1    <- createDataPartition(df$status_factor, p = 0.5, list = FALSE)
  u_train <- df[idx1, ]
  rest    <- df[-idx1, ]
  idx2    <- createDataPartition(rest$status_factor, p = 0.5, list = FALSE)
  u_test  <- rest[idx2, ]
  u_opti  <- rest[-idx2, ]
  optim_data <- u_opti
  optim_surv <- Surv(u_opti$time_to_event, u_opti$status)
} else {
  cat("Strategy: 2-way split (Train 70%, Test 30%)\n")
  idx1    <- createDataPartition(df$status_factor, p = 0.7, list = FALSE)
  u_train <- df[idx1, ]
  u_test  <- df[-idx1, ]
  optim_data <- u_train
  optim_surv <- Surv(u_train$time_to_event, u_train$status)
}

surv_test <- Surv(u_test$time_to_event, u_test$status)
if (nrow(u_test) == 0) stop("Test split is empty.")

set.seed(123)
boot_samples <- lapply(seq_len(boot_times), function(x) sample(nrow(u_test), nrow(u_test), replace = TRUE))

# ── Model 0: Clinical baseline (ridge, alpha=0) ───────────────────────────────
cat("Running Model 0 (Baseline Clinical, ridge)...\n")
pred_m0 <- basic_vars
res_m0 <- coxnet.optim.fixed.r(
  Train.data      = optim_data,
  pred.vec        = pred_m0,
  fixed.vars      = character(0),
  Train.surv.data = optim_surv,
  times           = boot_times,
  Test.data       = u_test,
  Test.surv.data  = surv_test,
  boot.samples    = boot_samples,
  alpha           = 0
)
cat(sprintf("M0 C-index: %.4f [%.4f, %.4f]\n",
            res_m0$Cindex.mean, res_m0$ci.low, res_m0$ci.upp))

# ── Model 1: Clinical + Blood (elastic net, alpha=0.5) ───────────────────────
cat("Running Model 1 (Clinical + Blood, elastic net alpha=0.5)...\n")
pred_m1 <- c(basic_vars, blood_vars)
res_m1 <- coxnet.optim.fixed.r(
  Train.data      = optim_data,
  pred.vec        = pred_m1,
  fixed.vars      = basic_vars,
  Train.surv.data = optim_surv,
  times           = boot_times,
  Test.data       = u_test,
  Test.surv.data  = surv_test,
  boot.samples    = boot_samples,
  alpha           = 0.5
)
cat(sprintf("M1 C-index: %.4f [%.4f, %.4f]\n",
            res_m1$Cindex.mean, res_m1$ci.low, res_m1$ci.upp))

# ── Model 2: Clinical + All Real Proteins (elastic net, alpha=0.5) ────────────
cat(sprintf("Running Model 2 (Clinical + All %d Real Proteins, elastic net alpha=0.5)...\n",
            length(rprot_vars)))
pred_m2 <- c(basic_vars, rprot_vars)
res_m2 <- coxnet.optim.fixed.r(
  Train.data      = optim_data,
  pred.vec        = pred_m2,
  fixed.vars      = basic_vars,
  Train.surv.data = optim_surv,
  times           = boot_times,
  Test.data       = u_test,
  Test.surv.data  = surv_test,
  boot.samples    = boot_samples,
  alpha           = 0.5
)
cat(sprintf("M2 C-index: %.4f [%.4f, %.4f]\n",
            res_m2$Cindex.mean, res_m2$ci.low, res_m2$ci.upp))

# ── Model 3: Clinical + All Virtual Proteins (elastic net, alpha=0.5) ─────────
cat(sprintf("Running Model 3 (Clinical + All %d Virtual Proteins, elastic net alpha=0.5)...\n",
            length(vprot_vars)))
pred_m3 <- c(basic_vars, vprot_vars)
res_m3 <- coxnet.optim.fixed.r(
  Train.data      = optim_data,
  pred.vec        = pred_m3,
  fixed.vars      = basic_vars,
  Train.surv.data = optim_surv,
  times           = boot_times,
  Test.data       = u_test,
  Test.surv.data  = surv_test,
  boot.samples    = boot_samples,
  alpha           = 0.5
)
cat(sprintf("M3 C-index: %.4f [%.4f, %.4f]\n",
            res_m3$Cindex.mean, res_m3$ci.low, res_m3$ci.upp))

# ── 10-year risk and component scores ─────────────────────────────────────────
risk_eval_time <- 3652
m0_risk_10yr   <- compute_risk_at_time(res_m0, optim_data, optim_surv, pred_m0, eval_time = risk_eval_time)
m1_risk_10yr   <- compute_risk_at_time(res_m1, optim_data, optim_surv, pred_m1, eval_time = risk_eval_time)
m2_risk_10yr   <- compute_risk_at_time(res_m2, optim_data, optim_surv, pred_m2, eval_time = risk_eval_time)
m3_risk_10yr   <- compute_risk_at_time(res_m3, optim_data, optim_surv, pred_m3, eval_time = risk_eval_time)

m1_component_score <- compute_component_score(res_m1, u_test, blood_vars)
m2_component_score <- compute_component_score(res_m2, u_test, rprot_vars)
m3_component_score <- compute_component_score(res_m3, u_test, vprot_vars)

# ── Summary metrics ───────────────────────────────────────────────────────────
summary_metrics <- bind_rows(
  collect_model_metrics("M0", "Clinical", 0,
                        res_m0, as.numeric(res_m0$linear.predictor), u_test,
                        eval_time = risk_eval_time,
                        hr_score_vec   = as.numeric(res_m0$linear.predictor),
                        hr_adjust_vars = NULL),
  collect_model_metrics("M1", "Clinical + Blood", length(blood_vars),
                        res_m1, as.numeric(res_m1$linear.predictor), u_test,
                        eval_time = risk_eval_time,
                        hr_score_vec   = m1_component_score,
                        hr_adjust_vars = basic_vars),
  collect_model_metrics("M2", sprintf("Clinical + All %d Real Proteins", length(rprot_vars)),
                        length(rprot_vars),
                        res_m2, as.numeric(res_m2$linear.predictor), u_test,
                        eval_time = risk_eval_time,
                        hr_score_vec   = m2_component_score,
                        hr_adjust_vars = basic_vars),
  collect_model_metrics("M3", sprintf("Clinical + All %d Virtual Proteins", length(vprot_vars)),
                        length(vprot_vars),
                        res_m3, as.numeric(res_m3$linear.predictor), u_test,
                        eval_time = risk_eval_time,
                        hr_score_vec   = m3_component_score,
                        hr_adjust_vars = basic_vars)
) %>%
  mutate(Disease = disease_code) %>%
  select(Disease, Model, Feature_Set, N_Selected_Proteins,
         Mean_C_index, CI_Lower, CI_Upper,
         DR_at_FPR10, DR10_FPR_Achieved, DR10_Threshold,
         DR_at_FPR20, DR20_FPR_Achieved, DR20_Threshold,
         Std_HR, Std_HR_CI_Lower, Std_HR_CI_Upper, Std_HR_P)

# ── Boot vectors ──────────────────────────────────────────────────────────────
boot_vectors <- data.frame(
  Bootstrap_Iter = seq_len(boot_times),
  M0_C_index     = as.numeric(res_m0$Cindex.vec),
  M1_C_index     = as.numeric(res_m1$Cindex.vec),
  M2_C_index     = as.numeric(res_m2$Cindex.vec),
  M3_C_index     = as.numeric(res_m3$Cindex.vec)
)

# ── Elastic-net coefficients (nonzero proteins only) ─────────────────────────
m2_coefficients <- extract_protein_coefficients(
  res_obj        = res_m2,
  protein_vars   = rprot_vars,
  feature_type   = "Real",
  prefix_pattern = "^prot_"
)
m3_coefficients <- extract_protein_coefficients(
  res_obj        = res_m3,
  protein_vars   = vprot_vars,
  feature_type   = "Virtual",
  prefix_pattern = "^vprot_"
)
cat(sprintf("M2 selected %d / %d real proteins with nonzero coefficients.\n",
            nrow(m2_coefficients), length(rprot_vars)))
cat(sprintf("M3 selected %d / %d virtual proteins with nonzero coefficients.\n",
            nrow(m3_coefficients), length(vprot_vars)))

# ── Real vs virtual protein overlap (elastic-net selected) ───────────────────
real_base    <- unique(m2_coefficients$Base_Protein)
virtual_base <- unique(m3_coefficients$Base_Protein)
shared_base  <- base::intersect(real_base, virtual_base)
all_base     <- base::union(real_base, virtual_base)

protein_overlap_summary <- data.frame(
  Disease                            = disease_code,
  Real_Nonzero_Count                 = length(real_base),
  Virtual_Nonzero_Count              = length(virtual_base),
  Shared_Base_Protein_Count          = length(shared_base),
  Shared_Base_Protein_Rate_Real      = ifelse(length(real_base) > 0,    length(shared_base) / length(real_base),    NA_real_),
  Shared_Base_Protein_Rate_Virtual   = ifelse(length(virtual_base) > 0, length(shared_base) / length(virtual_base), NA_real_),
  Jaccard_Index                      = ifelse(length(all_base) > 0,     length(shared_base) / length(all_base),     NA_real_),
  Mean_Abs_Coefficient_Real          = ifelse(nrow(m2_coefficients) > 0, mean(abs(m2_coefficients$Coefficient)), NA_real_),
  Mean_Abs_Coefficient_Virtual       = ifelse(nrow(m3_coefficients) > 0, mean(abs(m3_coefficients$Coefficient)), NA_real_),
  stringsAsFactors = FALSE
)

protein_panel_comparison <- full_join(
  m2_coefficients %>%
    select(Base_Protein, Real_Feature = Feature_Name,
           Real_Coefficient = Coefficient, Real_HR = Hazard_Ratio),
  m3_coefficients %>%
    select(Base_Protein, Virtual_Feature = Feature_Name,
           Virtual_Coefficient = Coefficient, Virtual_HR = Hazard_Ratio),
  by = "Base_Protein"
) %>%
  mutate(
    Selected_in_Real    = !is.na(Real_Feature),
    Selected_in_Virtual = !is.na(Virtual_Feature),
    Shared_Selected     = Selected_in_Real & Selected_in_Virtual,
    Coef_Diff_Real_Minus_Virtual = ifelse(
      Shared_Selected, Real_Coefficient - Virtual_Coefficient, NA_real_)
  ) %>%
  arrange(desc(Shared_Selected), Base_Protein)

# ── Performance deltas ────────────────────────────────────────────────────────
metric_delta <- function(metric_name, model_a, model_b, out_name) {
  a <- summary_metrics %>% filter(Model == model_a) %>% pull(all_of(metric_name))
  b <- summary_metrics %>% filter(Model == model_b) %>% pull(all_of(metric_name))
  data.frame(Comparison = out_name, Metric = metric_name,
             Delta = if (length(a) == 1 && length(b) == 1) a - b else NA_real_,
             stringsAsFactors = FALSE)
}

performance_differences <- bind_rows(
  metric_delta("Mean_C_index", "M1", "M0", "M1_minus_M0"),
  metric_delta("Mean_C_index", "M2", "M0", "M2_minus_M0"),
  metric_delta("Mean_C_index", "M3", "M0", "M3_minus_M0"),
  metric_delta("Mean_C_index", "M2", "M1", "M2_minus_M1"),
  metric_delta("Mean_C_index", "M3", "M1", "M3_minus_M1"),
  metric_delta("Mean_C_index", "M3", "M2", "M3_minus_M2"),
  metric_delta("DR_at_FPR10",  "M1", "M0", "M1_minus_M0"),
  metric_delta("DR_at_FPR10",  "M2", "M0", "M2_minus_M0"),
  metric_delta("DR_at_FPR10",  "M3", "M0", "M3_minus_M0"),
  metric_delta("DR_at_FPR10",  "M2", "M1", "M2_minus_M1"),
  metric_delta("DR_at_FPR10",  "M3", "M1", "M3_minus_M1"),
  metric_delta("DR_at_FPR10",  "M3", "M2", "M3_minus_M2"),
  metric_delta("DR_at_FPR20",  "M1", "M0", "M1_minus_M0"),
  metric_delta("DR_at_FPR20",  "M2", "M0", "M2_minus_M0"),
  metric_delta("DR_at_FPR20",  "M3", "M0", "M3_minus_M0"),
  metric_delta("DR_at_FPR20",  "M2", "M1", "M2_minus_M1"),
  metric_delta("DR_at_FPR20",  "M3", "M1", "M3_minus_M1"),
  metric_delta("DR_at_FPR20",  "M3", "M2", "M3_minus_M2"),
  metric_delta("Std_HR",       "M1", "M0", "M1_minus_M0"),
  metric_delta("Std_HR",       "M2", "M0", "M2_minus_M0"),
  metric_delta("Std_HR",       "M3", "M0", "M3_minus_M0"),
  metric_delta("Std_HR",       "M2", "M1", "M2_minus_M1"),
  metric_delta("Std_HR",       "M3", "M1", "M3_minus_M1"),
  metric_delta("Std_HR",       "M3", "M2", "M3_minus_M2")
) %>%
  mutate(Disease = disease_code) %>%
  select(Disease, Comparison, Metric, Delta)

# ── Patient predictions ───────────────────────────────────────────────────────
patient_predictions <- data.frame(
  Patient_ID           = u_test$eid,
  True_Time            = u_test$time_to_event,
  True_Status          = u_test$status,
  M0_Linear_Predictor  = as.numeric(res_m0$linear.predictor),
  M1_Linear_Predictor  = as.numeric(res_m1$linear.predictor),
  M2_Linear_Predictor  = as.numeric(res_m2$linear.predictor),
  M3_Linear_Predictor  = as.numeric(res_m3$linear.predictor),
  M0_Risk_10Yr         = as.numeric(m0_risk_10yr),
  M1_Risk_10Yr         = as.numeric(m1_risk_10yr),
  M2_Risk_10Yr         = as.numeric(m2_risk_10yr),
  M3_Risk_10Yr         = as.numeric(m3_risk_10yr)
)
if (nrow(patient_predictions) != nrow(u_test)) stop("Prediction row count mismatch.")

# ── Save results ──────────────────────────────────────────────────────────────
summary_file       <- file.path(results_dir, sprintf("%s_summary.csv",                          disease_code))
boot_file          <- file.path(results_dir, sprintf("%s_boot_vectors.csv",                     disease_code))
m2_coef_file       <- file.path(results_dir, sprintf("%s_m2_real_coefficients.csv",             disease_code))
m3_coef_file       <- file.path(results_dir, sprintf("%s_m3_virtual_coefficients.csv",          disease_code))
pred_file          <- file.path(results_dir, sprintf("%s_patient_predictions.csv",              disease_code))
overlap_file       <- file.path(results_dir, sprintf("%s_real_vs_virtual_overlap_summary.csv",  disease_code))
panel_diff_file    <- file.path(results_dir, sprintf("%s_real_vs_virtual_panel_comparison.csv", disease_code))
perf_diff_file     <- file.path(results_dir, sprintf("%s_model_performance_differences.csv",    disease_code))

write.csv(summary_metrics,         summary_file,    row.names = FALSE)
write.csv(boot_vectors,            boot_file,       row.names = FALSE)
write.csv(m2_coefficients,         m2_coef_file,    row.names = FALSE)
write.csv(m3_coefficients,         m3_coef_file,    row.names = FALSE)
write.csv(patient_predictions,     pred_file,       row.names = FALSE)
write.csv(protein_overlap_summary, overlap_file,    row.names = FALSE)
write.csv(protein_panel_comparison,panel_diff_file, row.names = FALSE)
write.csv(performance_differences, perf_diff_file,  row.names = FALSE)

cat("Results saved to:\n")
cat(" -", summary_file,    "\n")
cat(" -", boot_file,       "\n")
cat(" -", m2_coef_file,    "\n")
cat(" -", m3_coef_file,    "\n")
cat(" -", pred_file,       "\n")
cat(" -", overlap_file,    "\n")
cat(" -", panel_diff_file, "\n")
cat(" -", perf_diff_file,  "\n")

print(summary_metrics)

end_time <- Sys.time()
cat("\n========================================\n")
cat("Pipeline completed successfully!\n")
cat("Total processing time:", round(difftime(end_time, start_time, units = "mins"), 2), "minutes\n")
cat("========================================\n")
