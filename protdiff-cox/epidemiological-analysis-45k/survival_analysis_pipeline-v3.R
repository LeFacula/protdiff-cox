library(jsonlite)
library(data.table)
library(survival)
library(caret)
library(glmnet)
library(ROSE)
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
    if (file.exists(candidate)) {
      return(current)
    }
    parent <- dirname(current)
    if (parent == current) {
      stop("Unable to locate project root.")
    }
    current <- parent
  }
}

load_cols <- function(data_dir, txt_file) {
  lines <- readLines(
    file.path(data_dir, "baseline_blood_proteomic_wide", txt_file),
    warn = FALSE
  )
  lines <- trimws(lines)
  lines[nzchar(lines)]
}

infer_feature_prefix <- function(feature_vars, fallback_prefix) {
  if (length(feature_vars) == 0 || !nzchar(feature_vars[1])) {
    return(fallback_prefix)
  }
  m <- regexpr("^[^_]+_", feature_vars[1])
  if (m[1] == -1) {
    return(fallback_prefix)
  }
  substring(feature_vars[1], 1, attr(m, "match.length"))
}

determine_control_multiplier <- function(n_cases) {
  if (n_cases < 200) return(20)
  if (n_cases < 1000) return(10)
  if (n_cases < 5000) return(5)
  2
}

get_balanced_indices <- function(case_idx, control_idx, control_multiplier) {
  if (length(case_idx) == 0 || length(control_idx) == 0) {
    return(NULL)
  }
  target_controls <- max(1, as.integer(round(length(case_idx) * control_multiplier)))
  sampled_n <- min(length(control_idx), target_controls)
  sampled_controls <- sample(control_idx, size = sampled_n, replace = FALSE)
  c(case_idx, sampled_controls)
}

compute_risk_at_time <- function(res_obj, train_data, train_surv, pred_vec, eval_time = 10) {
  train_matrix <- as.matrix(train_data[, ..pred_vec])
  train_lp <- as.numeric(
    predict(
      res_obj$glmnet.opt,
      type = "link",
      newx = train_matrix,
      s = res_obj$lambda.opt
    )
  )

  baseline_fit <- coxph(train_surv ~ offset(train_lp))
  s0_t <- tryCatch({
    surv_vals <- summary(survfit(baseline_fit), times = eval_time, extend = TRUE)$surv
    if (length(surv_vals) == 0 || is.na(surv_vals[1])) NA_real_ else as.numeric(surv_vals[1])
  }, error = function(e) {
    NA_real_
  })

  if (is.na(s0_t)) {
    warning(sprintf("Unable to estimate baseline survival at time = %.2f; returning NA risks.", eval_time))
    return(rep(NA_real_, length(res_obj$linear.predictor)))
  }

  risk_t <- 1 - (s0_t ^ exp(res_obj$linear.predictor))
  pmin(pmax(risk_t, 0), 1)
}

compute_dr_at_fixed_fpr <- function(risk_vec, status_vec, fpr_target) {
  valid <- is.finite(risk_vec) & !is.na(status_vec)
  if (!any(valid)) {
    return(data.frame(
      FPR_Target = fpr_target,
      FPR_Achieved = NA_real_,
      Detection_Rate = NA_real_,
      Threshold = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  risk <- as.numeric(risk_vec[valid])
  status <- as.integer(status_vec[valid])
  n_cases <- sum(status == 1)
  n_controls <- sum(status == 0)

  if (n_cases == 0 || n_controls == 0) {
    return(data.frame(
      FPR_Target = fpr_target,
      FPR_Achieved = NA_real_,
      Detection_Rate = NA_real_,
      Threshold = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  thresholds <- sort(unique(risk), decreasing = TRUE)
  metrics <- lapply(thresholds, function(thr) {
    pred_pos <- risk >= thr
    tp <- sum(pred_pos & status == 1)
    fp <- sum(pred_pos & status == 0)
    dr <- tp / n_cases
    fpr <- fp / n_controls
    data.frame(Threshold = thr, Detection_Rate = dr, FPR_Achieved = fpr, stringsAsFactors = FALSE)
  })
  metrics_df <- bind_rows(metrics)

  below_target <- metrics_df %>% filter(FPR_Achieved <= fpr_target)
  if (nrow(below_target) > 0) {
    chosen <- below_target %>%
      arrange(desc(Detection_Rate), desc(FPR_Achieved)) %>%
      slice(1)
  } else {
    chosen <- metrics_df %>%
      mutate(dist_to_target = abs(FPR_Achieved - fpr_target)) %>%
      arrange(dist_to_target, desc(Detection_Rate)) %>%
      slice(1) %>%
      select(-dist_to_target)
  }

  chosen %>%
    mutate(FPR_Target = fpr_target) %>%
    select(FPR_Target, FPR_Achieved, Detection_Rate, Threshold)
}

compute_standardized_hr <- function(linear_predictor, test_data) {
  valid <- is.finite(linear_predictor) &
    is.finite(test_data$time_to_event) &
    !is.na(test_data$status)

  if (!any(valid)) {
    return(data.frame(
      Std_HR = NA_real_,
      Std_HR_CI_Lower = NA_real_,
      Std_HR_CI_Upper = NA_real_,
      Std_HR_P = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  dat <- data.frame(
    time_to_event = as.numeric(test_data$time_to_event[valid]),
    status = as.integer(test_data$status[valid]),
    lp = as.numeric(linear_predictor[valid])
  )

  if (length(unique(dat$lp)) <= 1 || length(unique(dat$status)) <= 1) {
    return(data.frame(
      Std_HR = NA_real_,
      Std_HR_CI_Lower = NA_real_,
      Std_HR_CI_Upper = NA_real_,
      Std_HR_P = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  dat$lp_scaled <- as.numeric(scale(dat$lp))
  fit <- tryCatch(
    coxph(Surv(time_to_event, status) ~ lp_scaled, data = dat),
    error = function(e) NULL
  )

  if (is.null(fit)) {
    return(data.frame(
      Std_HR = NA_real_,
      Std_HR_CI_Lower = NA_real_,
      Std_HR_CI_Upper = NA_real_,
      Std_HR_P = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  sm <- summary(fit)
  coef_est <- as.numeric(sm$coefficients[1, "coef"])
  se_est <- as.numeric(sm$coefficients[1, "se(coef)"])
  p_val <- as.numeric(sm$coefficients[1, "Pr(>|z|)"])

  data.frame(
    Std_HR = exp(coef_est),
    Std_HR_CI_Lower = exp(coef_est - 1.96 * se_est),
    Std_HR_CI_Upper = exp(coef_est + 1.96 * se_est),
    Std_HR_P = p_val,
    stringsAsFactors = FALSE
  )
}

run_stability_selection <- function(
    train_data,
    protein_vars,
    protein_prefix,
    control_multiplier,
    n_iter = 200,
    top_n = 20,
    min_keep = 5) {

  if (length(protein_vars) == 0) {
    stop(sprintf("No protein columns available for prefix: %s", protein_prefix))
  }

  set.seed(100)
  noise_mat <- matrix(
    runif(
      nrow(train_data) * 10,
      min = min(train_data[[protein_vars[1]]]),
      max = max(train_data[[protein_vars[1]]])
    ),
    ncol = 10
  )
  colnames(noise_mat) <- paste0("rand_var_", 1:10)

  train_fs <- cbind(train_data, as.data.frame(noise_mat))
  fs_features <- c(protein_vars, colnames(noise_mat))
  lambda_seq <- 10^seq(0, -4, length.out = 50)

  las_morb <- foreach(i = seq_len(n_iter), .packages = c("glmnet", "dplyr")) %dopar% {
    set.seed(i)
    idx <- sample(seq_len(nrow(train_fs)), size = floor(0.5 * nrow(train_fs)))
    subset_data <- train_fs[idx, ]

    fold_ids <- integer(nrow(subset_data))
    classes <- unique(subset_data$status)
    for (cls in classes) {
      idx_cls <- which(subset_data$status == cls)
      fold_ids[idx_cls] <- sample(rep(1:3, length.out = length(idx_cls)))
    }

    cv_errors <- matrix(NA_real_, nrow = length(lambda_seq), ncol = 3)

    for (k in 1:3) {
      train_fold <- subset_data[fold_ids != k, ]
      val_fold <- subset_data[fold_ids == k, ]
      if (nrow(train_fold) == 0 || nrow(val_fold) == 0) {
        next
      }

      idx_cases <- which(train_fold$status == 1)
      idx_controls <- which(train_fold$status == 0)
      balanced_idx <- get_balanced_indices(idx_cases, idx_controls, control_multiplier)
      if (is.null(balanced_idx)) {
        next
      }

      x_syn_train <- as.matrix(train_fold[balanced_idx, ..fs_features])
      y_syn_train <- as.numeric(train_fold$status[balanced_idx])
      x_val <- as.matrix(val_fold[, ..fs_features])
      y_val <- as.numeric(val_fold$status)

      fit_k <- glmnet(
        x = x_syn_train,
        y = y_syn_train,
        family = "binomial",
        alpha = 1,
        lambda = lambda_seq
      )

      preds <- predict(fit_k, newx = x_val, type = "response")
      for (l in seq_len(ncol(preds))) {
        p <- pmin(pmax(preds[, l], 1e-5), 1 - 1e-5)
        cv_errors[l, k] <- -mean(y_val * log(p) + (1 - y_val) * log(1 - p))
      }
    }

    mean_cv_errors <- rowMeans(cv_errors, na.rm = TRUE)
    if (all(is.na(mean_cv_errors))) {
      return(NULL)
    }
    best_lambda <- lambda_seq[which.min(mean_cv_errors)]

    idx_cases_final <- which(subset_data$status == 1)
    idx_controls_final <- which(subset_data$status == 0)
    balanced_idx_final <- get_balanced_indices(idx_cases_final, idx_controls_final, control_multiplier)
    if (is.null(balanced_idx_final)) {
      return(NULL)
    }

    x_final <- as.matrix(subset_data[balanced_idx_final, ..fs_features])
    y_final <- as.numeric(subset_data$status[balanced_idx_final])
    final_fit <- glmnet(
      x = x_final,
      y = y_final,
      family = "binomial",
      alpha = 1,
      lambda = best_lambda
    )

    as.matrix(coef(final_fit))
  }

  valid_coefs <- Filter(Negate(is.null), las_morb)
  if (length(valid_coefs) == 0) {
    stop(sprintf("Stability selection failed for prefix: %s", protein_prefix))
  }

  p_select <- do.call(cbind, lapply(valid_coefs, function(cf) cf[, 1]))
  rownames(p_select) <- rownames(valid_coefs[[1]])
  colnames(p_select) <- paste0("iter_", seq_len(ncol(p_select)))

  selection_stats <- as_tibble(p_select, rownames = "feature") %>%
    filter(feature != "(Intercept)") %>%
    mutate(select = rowSums(abs(across(where(is.numeric))), na.rm = TRUE)) %>%
    arrange(desc(select)) %>%
    mutate(select_perc = ifelse(max(select) > 0, select / max(select), 0))

  rand_idx <- grep("^rand_var_", selection_stats$feature)
  noise_threshold <- if (length(rand_idx) > 0) {
    max(selection_stats$select_perc[rand_idx], na.rm = TRUE)
  } else {
    0
  }

  selected <- selection_stats %>%
    filter(grepl(paste0("^", protein_prefix), feature)) %>%
    filter(select_perc > noise_threshold) %>%
    slice_max(order_by = select_perc, n = top_n, with_ties = FALSE) %>%
    pull(feature)

  if (length(selected) == 0) {
    selected <- selection_stats %>%
      filter(grepl(paste0("^", protein_prefix), feature)) %>%
      slice_max(order_by = select_perc, n = top_n, with_ties = FALSE) %>%
      pull(feature)
  }
  if (length(selected) < min_keep) {
    selected <- selection_stats %>%
      filter(grepl(paste0("^", protein_prefix), feature)) %>%
      slice_max(order_by = select_perc, n = min_keep, with_ties = FALSE) %>%
      pull(feature)
  }

  selected <- unique(selected)
  if (length(selected) == 0) {
    stop(sprintf("No proteins selected for prefix: %s", protein_prefix))
  }

  selection_stats$selected <- selection_stats$feature %in% selected

  list(
    selection_stats = selection_stats,
    selected_features = selected,
    noise_threshold = noise_threshold
  )
}

extract_protein_coefficients <- function(res_obj, protein_vars, feature_type, prefix_pattern) {
  coef_matrix <- as.matrix(res_obj$opt.coefficients)
  data.frame(
    Feature_Name = rownames(coef_matrix),
    Coefficient = as.numeric(coef_matrix[, 1]),
    stringsAsFactors = FALSE
  ) %>%
    filter(Feature_Name %in% protein_vars) %>%
    filter(is.finite(Coefficient), abs(Coefficient) > 0) %>%
    mutate(
      Hazard_Ratio = exp(Coefficient),
      Base_Protein = sub(prefix_pattern, "", Feature_Name),
      Feature_Type = feature_type
    ) %>%
    arrange(desc(abs(Coefficient)))
}

collect_model_metrics <- function(model_name, feature_set, n_selected_proteins, res_obj, score_vec, test_data) {
  dr10 <- compute_dr_at_fixed_fpr(score_vec, test_data$status, 0.10)
  dr20 <- compute_dr_at_fixed_fpr(score_vec, test_data$status, 0.20)
  std_hr <- compute_standardized_hr(as.numeric(res_obj$linear.predictor), test_data)

  data.frame(
    Model = model_name,
    Feature_Set = feature_set,
    N_Selected_Proteins = n_selected_proteins,
    Mean_C_index = as.numeric(res_obj$Cindex.mean),
    CI_Lower = as.numeric(res_obj$ci.low),
    CI_Upper = as.numeric(res_obj$ci.upp),
    DR_at_FPR10 = as.numeric(dr10$Detection_Rate[1]),
    DR10_Threshold = as.numeric(dr10$Threshold[1]),
    DR10_FPR_Achieved = as.numeric(dr10$FPR_Achieved[1]),
    DR_at_FPR20 = as.numeric(dr20$Detection_Rate[1]),
    DR20_Threshold = as.numeric(dr20$Threshold[1]),
    DR20_FPR_Achieved = as.numeric(dr20$FPR_Achieved[1]),
    Std_HR = as.numeric(std_hr$Std_HR[1]),
    Std_HR_CI_Lower = as.numeric(std_hr$Std_HR_CI_Lower[1]),
    Std_HR_CI_Upper = as.numeric(std_hr$Std_HR_CI_Upper[1]),
    Std_HR_P = as.numeric(std_hr$Std_HR_P[1]),
    stringsAsFactors = FALSE
  )
}

# define the disease code from command line arguments
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1 && nzchar(args[1])) {
  disease_code <- as.character(args[1])
} else {
  disease_code <- "AAA"
  warning("No disease code supplied; fallback to default disease_code = AAA")
}

selection_iter <- if (length(args) >= 2 && nzchar(args[2])) as.integer(args[2]) else 200
boot_times <- if (length(args) >= 3 && nzchar(args[3])) as.integer(args[3]) else 1000

if (!is.finite(selection_iter) || selection_iter < 10) {
  warning("Invalid selection_iter supplied; fallback to 200")
  selection_iter <- 200
}
if (!is.finite(boot_times) || boot_times < 50) {
  warning("Invalid boot_times supplied; fallback to 1000")
  boot_times <- 1000
}

cat("Disease code:", disease_code, "\n")
cat("Selection iterations:", selection_iter, "\n")
cat("Bootstrap times:", boot_times, "\n")
start_time <- Sys.time()

project_root <- find_project_root()
data_dir <- file.path(project_root, "data")
baseline_csv <- file.path(data_dir, "baseline_blood_proteomic_wide", "baseline_blood_proteomic_wide_45k.csv")
cox_dir <- file.path(data_dir, "cox_data_45k")
results_dir <- file.path(project_root, "result", "survival-analysis-45k", disease_code)
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)

# reserve 80 cores for system stability
mc_cores <- max(1, parallel::detectCores() - 80)
registerDoParallel(cores = mc_cores)
cat("Using", mc_cores, "cores for parallel computation.\n")

basic_vars <- load_cols(data_dir, "baseline_columns.txt")
blood_vars <- load_cols(data_dir, "blood_columns.txt")
rprot_vars <- load_cols(data_dir, "rprot_columns.txt")
vprot_vars <- load_cols(data_dir, "vprot_columns.txt")

required_columns <- c("eid", basic_vars, blood_vars, rprot_vars, vprot_vars)
feature_data <- fread(baseline_csv, select = required_columns, nThread = mc_cores)

cox_files <- list.files(cox_dir, pattern = paste0("^", disease_code, "\\.csv$"), full.names = TRUE)
if (length(cox_files) == 0) {
  stop(paste("No Cox data file found for disease code:", disease_code))
}
cox_data <- fread(cox_files[1], nThread = mc_cores)
cox_data$time_to_event <- as.numeric(cox_data$time_to_event)
cox_data$status <- as.integer(cox_data$status)

df <- merge(cox_data, feature_data, by = "eid", all.x = FALSE, all.y = FALSE)
required_vars <- c("time_to_event", "status", basic_vars, blood_vars, rprot_vars, vprot_vars)
df <- df[complete.cases(df[, ..required_vars]), ]
df$status_factor <- factor(df$status, levels = c(0, 1))

n_cases <- sum(df$status == 1)
cat("Total cases for", disease_code, ":", n_cases, "\n")

if (n_cases < 50) {
  stop("Too few incident cases after filtering (<50); cannot run stable model comparison.")
}

control_multiplier <- determine_control_multiplier(n_cases)
cat(sprintf("Dynamic under-sampling ratio (case:control) = 1:%d\n", control_multiplier))

set.seed(3456)
if ((n_cases / 4) > 200) {
  cat("Strategy: 3-way split (Train 50%, Opti 25%, Test 25%)\n")
  train_index <- createDataPartition(df$status_factor, p = 0.5, list = FALSE, times = 1)
  u_train <- df[train_index, ]
  u_opti <- df[-train_index, ]

  train_index2 <- createDataPartition(u_opti$status_factor, p = 0.5, list = FALSE, times = 1)
  u_test <- u_opti[train_index2, ]
  u_opti <- u_opti[-train_index2, ]

  optim_data <- u_opti
  optim_surv <- Surv(u_opti$time_to_event, u_opti$status)
} else {
  cat("Strategy: 2-way split (Train 70%, Test 30%)\n")
  train_index <- createDataPartition(df$status_factor, p = 0.7, list = FALSE, times = 1)
  u_train <- df[train_index, ]
  u_test <- df[-train_index, ]

  optim_data <- u_train
  optim_surv <- Surv(u_train$time_to_event, u_train$status)
}

surv_test <- Surv(u_test$time_to_event, u_test$status)
if (nrow(u_test) == 0) {
  stop("Test split is empty; please ensure sufficient sample size.")
}

set.seed(123)
boot_samples <- lapply(seq_len(boot_times), function(x) {
  sample(nrow(u_test), nrow(u_test), replace = TRUE)
})

function_path <- file.path(project_root, "protdiff-cox", "epidemiological-analysis-45k", "coxnet_ridge_optim_boot.R")
if (!file.exists(function_path)) {
  stop("Could not locate coxnet function script at ", function_path)
}
source(function_path)

cat("Running feature selection for Model 2 (Real Proteome)...\n")
real_prefix <- infer_feature_prefix(rprot_vars, "prot_")
real_sel <- run_stability_selection(
  train_data = u_train,
  protein_vars = rprot_vars,
  protein_prefix = real_prefix,
  control_multiplier = control_multiplier,
  n_iter = selection_iter,
  top_n = 20,
  min_keep = 5
)
rprots_opti <- real_sel$selected_features
real_selection_stats <- real_sel$selection_stats
cat("Selected", length(rprots_opti), "real proteins above noise threshold.\n")

cat("Running feature selection for Model 3 (Virtual Proteome)...\n")
virtual_prefix <- infer_feature_prefix(vprot_vars, "vprot_")
virtual_sel <- run_stability_selection(
  train_data = u_train,
  protein_vars = vprot_vars,
  protein_prefix = virtual_prefix,
  control_multiplier = control_multiplier,
  n_iter = selection_iter,
  top_n = 20,
  min_keep = 5
)
vprots_opti <- virtual_sel$selected_features
virtual_selection_stats <- virtual_sel$selection_stats
cat("Selected", length(vprots_opti), "virtual proteins above noise threshold.\n")

cat("Running Model 0 (Baseline Clinical)...\n")
pred_m0 <- basic_vars
res_m0 <- coxnet.optim.r(
  Train.data = optim_data,
  pred.vec = pred_m0,
  Train.surv.data = optim_surv,
  times = boot_times,
  Test.data = u_test,
  Test.surv.data = surv_test,
  boot.samples = boot_samples
)

cat("Running Model 1 (blood_vars)...\n")
pred_m1 <- c(basic_vars, blood_vars)
res_m1 <- coxnet.optim.r(
  Train.data = optim_data,
  pred.vec = pred_m1,
  Train.surv.data = optim_surv,
  times = boot_times,
  Test.data = u_test,
  Test.surv.data = surv_test,
  boot.samples = boot_samples
)

cat("Running Model 2 (Real Proteome)...\n")
pred_m2 <- c(basic_vars, rprots_opti)
res_m2 <- coxnet.optim.r(
  Train.data = optim_data,
  pred.vec = pred_m2,
  Train.surv.data = optim_surv,
  times = boot_times,
  Test.data = u_test,
  Test.surv.data = surv_test,
  boot.samples = boot_samples
)

cat("Running Model 3 (Virtual Proteome)...\n")
pred_m3 <- c(basic_vars, vprots_opti)
res_m3 <- coxnet.optim.r(
  Train.data = optim_data,
  pred.vec = pred_m3,
  Train.surv.data = optim_surv,
  times = boot_times,
  Test.data = u_test,
  Test.surv.data = surv_test,
  boot.samples = boot_samples
)

risk_eval_time <- 10
m0_risk_10yr <- compute_risk_at_time(res_m0, optim_data, optim_surv, pred_m0, eval_time = risk_eval_time)
m1_risk_10yr <- compute_risk_at_time(res_m1, optim_data, optim_surv, pred_m1, eval_time = risk_eval_time)
m2_risk_10yr <- compute_risk_at_time(res_m2, optim_data, optim_surv, pred_m2, eval_time = risk_eval_time)
m3_risk_10yr <- compute_risk_at_time(res_m3, optim_data, optim_surv, pred_m3, eval_time = risk_eval_time)

summary_metrics <- bind_rows(
  collect_model_metrics("M0", "Clinical", 0, res_m0, as.numeric(res_m0$linear.predictor), u_test),
  collect_model_metrics("M1", "Clinical + Blood", length(blood_vars), res_m1, as.numeric(res_m1$linear.predictor), u_test),
  collect_model_metrics("M2", "Clinical + Real Proteins", length(rprots_opti), res_m2, as.numeric(res_m2$linear.predictor), u_test),
  collect_model_metrics("M3", "Clinical + Virtual Proteins", length(vprots_opti), res_m3, as.numeric(res_m3$linear.predictor), u_test)
) %>%
  mutate(Disease = disease_code) %>%
  select(
    Disease,
    Model,
    Feature_Set,
    N_Selected_Proteins,
    Mean_C_index,
    CI_Lower,
    CI_Upper,
    DR_at_FPR10,
    DR10_FPR_Achieved,
    DR10_Threshold,
    DR_at_FPR20,
    DR20_FPR_Achieved,
    DR20_Threshold,
    Std_HR,
    Std_HR_CI_Lower,
    Std_HR_CI_Upper,
    Std_HR_P
  )

boot_vectors <- data.frame(
  Bootstrap_Iter = seq_len(length(res_m0$Cindex.vec)),
  M0_C_index = as.numeric(res_m0$Cindex.vec),
  M1_C_index = as.numeric(res_m1$Cindex.vec),
  M2_C_index = as.numeric(res_m2$Cindex.vec),
  M3_C_index = as.numeric(res_m3$Cindex.vec)
)

m2_coefficients <- extract_protein_coefficients(
  res_obj = res_m2,
  protein_vars = rprots_opti,
  feature_type = "Real",
  prefix_pattern = paste0("^", real_prefix)
)

m3_coefficients <- extract_protein_coefficients(
  res_obj = res_m3,
  protein_vars = vprots_opti,
  feature_type = "Virtual",
  prefix_pattern = paste0("^", virtual_prefix)
)

real_base <- unique(sub(paste0("^", real_prefix), "", rprots_opti))
virtual_base <- unique(sub(paste0("^", virtual_prefix), "", vprots_opti))
shared_base <- base::intersect(real_base, virtual_base)
all_base <- base::union(real_base, virtual_base)

protein_overlap_summary <- data.frame(
  Disease = disease_code,
  Real_Selected_Count = length(real_base),
  Virtual_Selected_Count = length(virtual_base),
  Shared_Base_Protein_Count = length(shared_base),
  Shared_Base_Protein_Rate_Real = ifelse(length(real_base) > 0, length(shared_base) / length(real_base), NA_real_),
  Shared_Base_Protein_Rate_Virtual = ifelse(length(virtual_base) > 0, length(shared_base) / length(virtual_base), NA_real_),
  Jaccard_Index = ifelse(length(all_base) > 0, length(shared_base) / length(all_base), NA_real_),
  Mean_Abs_Coefficient_Real = ifelse(nrow(m2_coefficients) > 0, mean(abs(m2_coefficients$Coefficient)), NA_real_),
  Mean_Abs_Coefficient_Virtual = ifelse(nrow(m3_coefficients) > 0, mean(abs(m3_coefficients$Coefficient)), NA_real_),
  stringsAsFactors = FALSE
)

protein_panel_comparison <- full_join(
  m2_coefficients %>%
    select(Base_Protein, Real_Feature = Feature_Name, Real_Coefficient = Coefficient, Real_HR = Hazard_Ratio),
  m3_coefficients %>%
    select(Base_Protein, Virtual_Feature = Feature_Name, Virtual_Coefficient = Coefficient, Virtual_HR = Hazard_Ratio),
  by = "Base_Protein"
) %>%
  mutate(
    Selected_in_Real = !is.na(Real_Feature),
    Selected_in_Virtual = !is.na(Virtual_Feature),
    Shared_Selected = Selected_in_Real & Selected_in_Virtual,
    Coef_Diff_Real_Minus_Virtual = ifelse(
      Shared_Selected,
      Real_Coefficient - Virtual_Coefficient,
      NA_real_
    )
  ) %>%
  arrange(desc(Shared_Selected), Base_Protein)

metric_delta <- function(metric_name, model_a, model_b, out_name) {
  a <- summary_metrics %>% filter(Model == model_a) %>% pull(all_of(metric_name))
  b <- summary_metrics %>% filter(Model == model_b) %>% pull(all_of(metric_name))
  val <- if (length(a) == 1 && length(b) == 1) a - b else NA_real_
  data.frame(Comparison = out_name, Metric = metric_name, Delta = val, stringsAsFactors = FALSE)
}

performance_differences <- bind_rows(
  metric_delta("Mean_C_index", "M1", "M0", "M1_minus_M0"),
  metric_delta("Mean_C_index", "M2", "M0", "M2_minus_M0"),
  metric_delta("Mean_C_index", "M3", "M0", "M3_minus_M0"),
  metric_delta("Mean_C_index", "M2", "M1", "M2_minus_M1"),
  metric_delta("Mean_C_index", "M3", "M1", "M3_minus_M1"),
  metric_delta("Mean_C_index", "M3", "M2", "M3_minus_M2"),
  metric_delta("DR_at_FPR10", "M1", "M0", "M1_minus_M0"),
  metric_delta("DR_at_FPR10", "M2", "M0", "M2_minus_M0"),
  metric_delta("DR_at_FPR10", "M3", "M0", "M3_minus_M0"),
  metric_delta("DR_at_FPR10", "M2", "M1", "M2_minus_M1"),
  metric_delta("DR_at_FPR10", "M3", "M1", "M3_minus_M1"),
  metric_delta("DR_at_FPR10", "M3", "M2", "M3_minus_M2"),
  metric_delta("DR_at_FPR20", "M1", "M0", "M1_minus_M0"),
  metric_delta("DR_at_FPR20", "M2", "M0", "M2_minus_M0"),
  metric_delta("DR_at_FPR20", "M3", "M0", "M3_minus_M0"),
  metric_delta("DR_at_FPR20", "M2", "M1", "M2_minus_M1"),
  metric_delta("DR_at_FPR20", "M3", "M1", "M3_minus_M1"),
  metric_delta("DR_at_FPR20", "M3", "M2", "M3_minus_M2"),
  metric_delta("Std_HR", "M1", "M0", "M1_minus_M0"),
  metric_delta("Std_HR", "M2", "M0", "M2_minus_M0"),
  metric_delta("Std_HR", "M3", "M0", "M3_minus_M0"),
  metric_delta("Std_HR", "M2", "M1", "M2_minus_M1"),
  metric_delta("Std_HR", "M3", "M1", "M3_minus_M1"),
  metric_delta("Std_HR", "M3", "M2", "M3_minus_M2")
) %>%
  mutate(Disease = disease_code) %>%
  select(Disease, Comparison, Metric, Delta)

patient_predictions <- data.frame(
  Patient_ID = u_test$eid,
  True_Time = u_test$time_to_event,
  True_Status = u_test$status,
  M0_Linear_Predictor = as.numeric(res_m0$linear.predictor),
  M1_Linear_Predictor = as.numeric(res_m1$linear.predictor),
  M2_Linear_Predictor = as.numeric(res_m2$linear.predictor),
  M3_Linear_Predictor = as.numeric(res_m3$linear.predictor),
  M0_Risk_10Yr = as.numeric(m0_risk_10yr),
  M1_Risk_10Yr = as.numeric(m1_risk_10yr),
  M2_Risk_10Yr = as.numeric(m2_risk_10yr),
  M3_Risk_10Yr = as.numeric(m3_risk_10yr)
)

if (nrow(patient_predictions) != nrow(u_test)) {
  stop("Patient-level prediction rows do not match test set size.")
}

if (!dir.exists(results_dir)) {
  dir.create(results_dir, recursive = TRUE)
}

summary_file <- file.path(results_dir, sprintf("%s_summary.csv", disease_code))
boot_vectors_file <- file.path(results_dir, sprintf("%s_boot_vectors.csv", disease_code))
m2_coefficients_file <- file.path(results_dir, sprintf("%s_m2_real_coefficients.csv", disease_code))
m3_coefficients_file <- file.path(results_dir, sprintf("%s_m3_virtual_coefficients.csv", disease_code))
patient_predictions_file <- file.path(results_dir, sprintf("%s_patient_predictions.csv", disease_code))

selection_real_file <- file.path(results_dir, sprintf("%s_real_protein_selection.csv", disease_code))
selection_virtual_file <- file.path(results_dir, sprintf("%s_virtual_protein_selection.csv", disease_code))
selected_real_file <- file.path(results_dir, sprintf("%s_selected_real_proteins.txt", disease_code))
selected_virtual_file <- file.path(results_dir, sprintf("%s_selected_virtual_proteins.txt", disease_code))

protein_overlap_file <- file.path(results_dir, sprintf("%s_real_vs_virtual_overlap_summary.csv", disease_code))
protein_panel_diff_file <- file.path(results_dir, sprintf("%s_real_vs_virtual_panel_comparison.csv", disease_code))
performance_diff_file <- file.path(results_dir, sprintf("%s_model_performance_differences.csv", disease_code))

write.csv(summary_metrics, summary_file, row.names = FALSE)
write.csv(boot_vectors, boot_vectors_file, row.names = FALSE)
write.csv(m2_coefficients, m2_coefficients_file, row.names = FALSE)
write.csv(m3_coefficients, m3_coefficients_file, row.names = FALSE)
write.csv(patient_predictions, patient_predictions_file, row.names = FALSE)

write.csv(real_selection_stats, selection_real_file, row.names = FALSE)
write.csv(virtual_selection_stats, selection_virtual_file, row.names = FALSE)
writeLines(rprots_opti, con = selected_real_file)
writeLines(vprots_opti, con = selected_virtual_file)

write.csv(protein_overlap_summary, protein_overlap_file, row.names = FALSE)
write.csv(protein_panel_comparison, protein_panel_diff_file, row.names = FALSE)
write.csv(performance_differences, performance_diff_file, row.names = FALSE)

cat("Results saved to:\n")
cat(" - ", summary_file, "\n", sep = "")
cat(" - ", boot_vectors_file, "\n", sep = "")
cat(" - ", m2_coefficients_file, "\n", sep = "")
cat(" - ", m3_coefficients_file, "\n", sep = "")
cat(" - ", patient_predictions_file, "\n", sep = "")
cat(" - ", selection_real_file, "\n", sep = "")
cat(" - ", selection_virtual_file, "\n", sep = "")
cat(" - ", selected_real_file, "\n", sep = "")
cat(" - ", selected_virtual_file, "\n", sep = "")
cat(" - ", protein_overlap_file, "\n", sep = "")
cat(" - ", protein_panel_diff_file, "\n", sep = "")
cat(" - ", performance_diff_file, "\n", sep = "")

print(summary_metrics)
cat("Selected real protein panel:\n")
cat(paste(rprots_opti, collapse = ", "), "\n")
cat("Selected virtual protein panel:\n")
cat(paste(vprots_opti, collapse = ", "), "\n")

end_time <- Sys.time()
elapsed_time <- difftime(end_time, start_time, units = "mins")
cat("\n========================================\n")
cat("Pipeline completed successfully!\n")
cat("Total processing time:", round(elapsed_time, 2), "minutes\n")
cat("========================================\n")
