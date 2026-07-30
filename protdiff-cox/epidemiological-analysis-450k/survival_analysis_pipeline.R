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

# define the disease code from command line arguments
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1 && nzchar(args[1])) {
  disease_code <- as.character(args[1])
} else {
  disease_code <- "AF"
  warning("No disease code supplied; fallback to default disease_code = AF")
}
cat("Disease code:", disease_code, "\n")
start_time <- Sys.time()

project_root = find_project_root()
data_dir <- file.path(project_root, "data")
baseline_csv <- file.path(data_dir, "baseline_blood_proteomic_wide", "baseline_blood_proteomic_wide_450k.csv")
cox_dir <- file.path(data_dir, "cox_data_450k")
results_dir <- file.path(project_root, "result", "survival-analysis-450k", disease_code)
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)

# 注册多核并行 (预留 2 个核心给系统以防卡死)
mc_cores <- max(1, parallel::detectCores() - 80)
registerDoParallel(cores = mc_cores)
cat("Using", mc_cores, "cores for parallel computation.\n")

# 加载特征数据
load_cols <- function(txt_file) {
  lines <- readLines(
    file.path(data_dir, "baseline_blood_proteomic_wide", txt_file),
    warn = FALSE
  )
  lines <- trimws(lines)
  lines[nzchar(lines)]
}
basic_vars <- load_cols("baseline_columns.txt")
blood_vars <- load_cols("blood_columns.txt")
vprot_vars <- load_cols("proteomic_columns.txt")
required_columns <- c("eid", basic_vars, blood_vars, vprot_vars)

feature_data <- fread(baseline_csv, select = required_columns, nThread = mc_cores)

# 加载 Cox 数据
cox_files <- list.files(cox_dir, pattern = paste0("^", disease_code, "\\.csv$"), full.names = TRUE)
if (length(cox_files) == 0) {
  stop(paste("No Cox data file found for disease code:", disease_code))
}
cox_data <- fread(cox_files[1], nThread = mc_cores)
cox_data$time_to_event <- as.numeric(cox_data$time_to_event)
cox_data$status <- as.integer(cox_data$status)

# 合并数据
df <- merge(cox_data, feature_data, by = "eid", all.x = FALSE, all.y = FALSE)
required_vars <- c("time_to_event", "status", basic_vars, blood_vars, vprot_vars)
df <- df[complete.cases(df[, ..required_vars]), ]
df$status_factor <- as.factor(df$status)

n.cases <- sum(df$status == 1)
cat("Total cases for", disease_code, ":", n.cases, "\n")

set.seed(3456)
if ((n.cases / 4) > 200) {
  cat("Strategy: 3-way split (Train 50%, Opti 25%, Test 25%)\n")
  trainIndex <- createDataPartition(df$status_factor, p = 0.5, list = FALSE, times = 1)
  u.train <- df[trainIndex, ]
  u.opti <- df[-trainIndex, ]
  trainIndex2 <- createDataPartition(u.opti$status_factor, p = 0.5, list = FALSE, times = 1)
  u.test <- u.opti[trainIndex2, ]
  u.opti <- u.opti[-trainIndex2, ]
  optim_data <- u.opti
  optim_surv <- Surv(u.opti$time_to_event, u.opti$status)
} else {
  cat("Strategy: 2-way split (Train 70%, Test 30%)\n")
  trainIndex <- createDataPartition(df$status_factor, p = 0.7, list = FALSE, times = 1)
  u.train <- df[trainIndex, ]
  u.test <- df[-trainIndex, ]
  optim_data <- u.train
  optim_surv <- Surv(u.train$time_to_event, u.train$status)
}
surv.train <- Surv(u.train$time_to_event, u.train$status)
surv.test <- Surv(u.test$time_to_event, u.test$status)
if (nrow(u.test) == 0) {
  stop("Test split is empty; please ensure sufficient sample size.")
}

set.seed(123)
boot.samples <- lapply(1:1000, function(x) sample(nrow(u.test), nrow(u.test), replace = TRUE))
results_summary <- data.frame()

function_path <- file.path(project_root, "protdiff-cox", "epidemiological-analysis-450k", "coxnet_ridge_optim_boot.R")
if (!file.exists(function_path)) {
  stop("Could not locate coxnet function script at ", function_path)
}
source(function_path)

cat("Running Model 0 (Basic)...\n")
res_m0 <- coxnet.optim.r(
  Train.data = optim_data,
  pred.vec = basic_vars,
  Train.surv.data = optim_surv,
  times = 1000,
  Test.data = u.test,
  Test.surv.data = surv.test,
  boot.samples = boot.samples
)
results_summary <- rbind(
  results_summary,
  data.frame(Model = "Model 0 (Basic)", C_Index = res_m0$Cindex.mean, CI_Low = res_m0$ci.low, CI_High = res_m0$ci.upp)
)

cat("Running Model 1 (Linear Blood)...\n")
pred_m1 <- c(basic_vars, blood_vars)
res_m1 <- coxnet.optim.r(
  Train.data = optim_data,
  pred.vec = pred_m1,
  Train.surv.data = optim_surv,
  times = 1000,
  Test.data = u.test,
  Test.surv.data = surv.test,
  boot.samples = boot.samples
)
results_summary <- rbind(
  results_summary,
  data.frame(Model = "Model 1 (Linear Blood)", C_Index = res_m1$Cindex.mean, CI_Low = res_m1$ci.low, CI_High = res_m1$ci.upp)
)

cat("Running Model 2 (Virtual Proteome - LASSO筛选)...\n")
if (length(vprot_vars) == 0) {
  stop("No virtual protein columns available for feature selection.")
}

set.seed(100)
noise_mat <- matrix(
  runif(
    nrow(u.train) * 10,
    min = min(u.train[[vprot_vars[1]]]),
    max = max(u.train[[vprot_vars[1]]])
  ),
  ncol = 10
)
colnames(noise_mat) <- paste0("rand_var_", 1:10)

# 用于 LASSO 抽样的数据（补上之前未定义的 u.train_fs）
u.train_fs <- cbind(u.train, as.data.frame(noise_mat))

fs_features <- c(vprot_vars, colnames(noise_mat))
rose_formula <- as.formula(paste("status_factor ~", paste(fs_features, collapse = " + ")))

lambda_seq <- 10^seq(0, -4, length.out = 50)

# 使用 foreach 并行 200 次抽样
las.morb <- foreach(i = 1:200, .packages = c("glmnet", "ROSE", "dplyr")) %dopar% {
  
  set.seed(i)
  idx <- sample(1:nrow(u.train_fs), size = floor(0.5 * nrow(u.train_fs)))
  subset_data <- u.train_fs[idx, ]
  
  # B. 手工 3折交叉验证 (严防数据泄露)
  # 使用取余法快速进行分层或随机分折
  fold_ids <- integer(nrow(subset_data))
  classes <- unique(subset_data$status_factor)
  for (cls in classes) {
    idx_cls <- which(subset_data$status_factor == cls)
    fold_ids[idx_cls] <- sample(rep(1:3, length.out = length(idx_cls)))
  }
  cv_errors <- matrix(NA, nrow = length(lambda_seq), ncol = 3)
  
  for (k in 1:3) {
    # 划分训练折和验证折
    train_fold <- subset_data[fold_ids != k, ]
    val_fold   <- subset_data[fold_ids == k, ]
    
    # 【核心】：只对训练折进行 ROSE 合成
    syn_train <- ROSE(rose_formula, data = train_fold, seed = k)$data
    syn_train <- as.data.frame(syn_train)
    X_syn_train <- as.matrix(syn_train[, fs_features])
    Y_syn_train <- as.numeric(as.character(syn_train$status_factor))
    
    # 验证集保持绝对纯净，转为矩阵
    val_fold <- as.data.frame(val_fold)
    X_val <- as.matrix(val_fold[, fs_features])
    Y_val <- as.numeric(as.character(val_fold$status_factor))
    
    # 在 ROSE 合成的训练折上拟合模型
    fit_k <- glmnet(x = X_syn_train, y = Y_syn_train, family = "binomial", alpha = 1, lambda = lambda_seq)
    
    # 在真实的验证折上进行预测
    preds <- predict(fit_k, newx = X_val, type = "response")
    
    # 计算偏差/Log-Loss (二元交叉熵)
    for(l in 1:ncol(preds)) {
      p <- pmin(pmax(preds[, l], 1e-5), 1 - 1e-5) # 防止 log(0) 报错
      cv_errors[l, k] <- -mean(Y_val * log(p) + (1 - Y_val) * log(1 - p))
    }
  }
  
  # C. 找到 3 折平均误差最小的 lambda
  mean_cv_errors <- rowMeans(cv_errors, na.rm = TRUE)
  best_lambda <- lambda_seq[which.min(mean_cv_errors)]
  
  # D. 用最佳 lambda，在完整的 50% 数据上做最终 ROSE 并提取系数
  syn_final <- ROSE(rose_formula, data = subset_data, seed = i)$data
  syn_final <- as.data.frame(syn_final)
  X_final <- as.matrix(syn_final[, fs_features])
  Y_final <- as.numeric(as.character(syn_final$status_factor))
  
  final_fit <- glmnet(x = X_final, y = Y_final, family = "binomial", alpha = 1, lambda = best_lambda)
  cf <- as.matrix(coef(final_fit))
  
  return(cf)
}

# 整合 LASSO 结果
p.select <- do.call(cbind, lapply(las.morb, function(cf) {
  if (is.null(cf)) rep(0, length(fs_features) + 1) else cf[, 1]
}))
rownames(p.select) <- rownames(las.morb[[1]])

selection_stats <- as_tibble(p.select, rownames = "feature") %>%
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

prots.opti <- selection_stats %>%
  filter(grepl("^vprot_", feature)) %>%
  filter(select_perc > noise_threshold) %>%
  slice_max(order_by = select_perc, n = 20, with_ties = FALSE) %>%
  pull(feature)

if (length(prots.opti) == 0) {
  prots.opti <- selection_stats %>%
    filter(grepl("^vprot_", feature)) %>%
    slice_max(order_by = select_perc, n = 20, with_ties = FALSE) %>%
    pull(feature)
}
if (length(prots.opti) < 5) {
  prots.opti <- selection_stats %>%
    filter(grepl("^vprot_", feature)) %>%
    slice_max(order_by = select_perc, n = 5, with_ties = FALSE) %>%
    pull(feature)
}
prots.opti <- unique(prots.opti)
if (length(prots.opti) == 0) {
  stop("Feature selection did not return any virtual proteins.")
}
selection_stats$selected <- selection_stats$feature %in% prots.opti

cat("Selected", length(prots.opti), "virtual proteins above noise threshold.\n")

cat("Running Model 2 (Virtual Proteome)...\n")
pred_m2 <- c(basic_vars, prots.opti)
res_m2 <- coxnet.optim.r(
  Train.data = optim_data,
  pred.vec = pred_m2,
  Train.surv.data = optim_surv,
  times = 1000,
  Test.data = u.test,
  Test.surv.data = surv.test,
  boot.samples = boot.samples
)
results_summary <- rbind(
  results_summary,
  data.frame(
    Model = "Model 2 (Virtual Proteome)",
    C_Index = res_m2$Cindex.mean,
    CI_Low = res_m2$ci.low,
    CI_High = res_m2$ci.upp
  )
)

# 不要覆盖前面已定义的 results_dir，也不要使用未定义的 input_csv
if (!dir.exists(results_dir)) {
  dir.create(results_dir, recursive = TRUE)
}
summary_file <- file.path(results_dir, sprintf("%s_results_summary.csv", disease_code))
selection_file <- file.path(results_dir, sprintf("%s_virtual_protein_selection.csv", disease_code))
selected_file <- file.path(results_dir, sprintf("%s_selected_virtual_proteins.txt", disease_code))

write.csv(results_summary, summary_file, row.names = FALSE)
write.csv(selection_stats, selection_file, row.names = FALSE)
writeLines(prots.opti, con = selected_file)

cat("Results saved to:\n")
cat(" - ", summary_file, "\n", sep = "")
cat(" - ", selection_file, "\n", sep = "")
cat(" - ", selected_file, "\n", sep = "")

print(results_summary)
cat("Virtual protein panel:\n")
cat(paste(prots.opti, collapse = ", "), "\n")

end_time <- Sys.time()
elapsed_time <- difftime(end_time, start_time, units = "mins")
cat("\n========================================\n")
cat("Pipeline completed successfully!\n")
cat("Total processing time:", round(elapsed_time, 2), "minutes\n")
cat("========================================\n")