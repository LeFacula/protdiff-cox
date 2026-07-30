#!/usr/bin/env Rscript

find_project_root <- function(start_dir = getwd()) {
  current <- normalizePath(start_dir, mustWork = TRUE)
  while (dirname(current) != current) {
    if (dir.exists(file.path(current, "protdiff-cox")) && dir.exists(file.path(current, "result"))) {
      return(current)
    }
    current <- dirname(current)
  }
  stop("Cannot find project root containing protdiff-cox/ and result/")
}

parse_args <- function(args) {
  list(
    dry_run = "--dry-run" %in% args,
    no_backup = "--no-backup" %in% args,
    roots = args[!args %in% c("--dry-run", "--no-backup")]
  )
}

default_result_roots <- function(project_root) {
  file.path(
    project_root,
    "result",
    c(
      "survival-analysis-45k",
      "survival-analysis-45k-v2",
      "survival-analysis-45k-v3",
      "survival-analysis-450k",
      "survival-analysis-450k-v2",
      "survival-analysis-450k-v2-patch",
      "survival-analysis-450k-v3",
      "survival-analysis-450k-xgboost"
    )
  )
}

model_from_boot_column <- function(column_name) {
  match <- regmatches(column_name, regexpr("^M[0-9]+", column_name))
  if (length(match) == 0 || match == "") NA_character_ else match
}

ci_column_names <- function(summary_df) {
  if (all(c("CI_Lower", "CI_Upper") %in% names(summary_df))) {
    return(c("CI_Lower", "CI_Upper"))
  }
  if (all(c("CI_Low", "CI_High") %in% names(summary_df))) {
    return(c("CI_Low", "CI_High"))
  }
  c(NA_character_, NA_character_)
}

update_summary_from_boot <- function(summary_file, boot_file, dry_run = FALSE, backup = TRUE) {
  summary_df <- read.csv(summary_file, stringsAsFactors = FALSE)
  boot_df <- read.csv(boot_file, stringsAsFactors = FALSE)

  ci_cols <- ci_column_names(summary_df)
  if (any(is.na(ci_cols))) {
    return(data.frame(summary_file = summary_file, status = "skip_no_ci_columns", stringsAsFactors = FALSE))
  }

  boot_cols <- grep("_C_index$", names(boot_df), value = TRUE)
  if (length(boot_cols) == 0) {
    return(data.frame(summary_file = summary_file, status = "skip_no_boot_columns", stringsAsFactors = FALSE))
  }

  changed <- 0
  for (idx in seq_along(boot_cols)) {
    boot_col <- boot_cols[idx]
    ci_low <- as.numeric(quantile(boot_df[[boot_col]], 0.025, na.rm = TRUE))
    ci_upp <- as.numeric(quantile(boot_df[[boot_col]], 0.975, na.rm = TRUE))

    model_id <- model_from_boot_column(boot_col)
    if (!is.na(model_id) && "Model" %in% names(summary_df) && model_id %in% summary_df$Model) {
      row_idx <- which(summary_df$Model == model_id)
    } else {
      row_idx <- idx
    }

    if (length(row_idx) == 0 || any(row_idx > nrow(summary_df))) {
      next
    }

    summary_df[row_idx, ci_cols[1]] <- ci_low
    summary_df[row_idx, ci_cols[2]] <- ci_upp
    changed <- changed + length(row_idx)
  }

  if (changed == 0) {
    return(data.frame(summary_file = summary_file, status = "skip_no_matching_rows", stringsAsFactors = FALSE))
  }

  if (!dry_run) {
    backup_file <- paste0(summary_file, ".before_95ci_update.bak")
    if (backup && !file.exists(backup_file)) {
      file.copy(summary_file, backup_file)
    }
    write.csv(summary_df, summary_file, row.names = FALSE)
  }

  status <- if (dry_run) "dry_run_would_update" else "updated"
  data.frame(summary_file = summary_file, status = status, rows_updated = changed, stringsAsFactors = FALSE)
}

find_summary_boot_pairs <- function(root_dir) {
  disease_dirs <- list.dirs(root_dir, recursive = FALSE, full.names = TRUE)
  pairs <- list()

  for (disease_dir in disease_dirs) {
    disease_code <- basename(disease_dir)
    candidates <- list(
      c(
        file.path(disease_dir, sprintf("%s_summary.csv", disease_code)),
        file.path(disease_dir, sprintf("%s_boot_vectors.csv", disease_code))
      ),
      c(
        file.path(disease_dir, sprintf("%s_xgboost_summary.csv", disease_code)),
        file.path(disease_dir, sprintf("%s_xgboost_boot_vectors.csv", disease_code))
      )
    )

    for (candidate in candidates) {
      if (file.exists(candidate[1]) && file.exists(candidate[2])) {
        pairs[[length(pairs) + 1]] <- candidate
      }
    }
  }

  pairs
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
project_root <- find_project_root()
roots <- if (length(args$roots) > 0) args$roots else default_result_roots(project_root)
roots <- normalizePath(roots, mustWork = FALSE)
roots <- roots[dir.exists(roots)]

if (length(roots) == 0) {
  stop("No result roots found. Pass result directories explicitly if needed.")
}

pairs <- unlist(lapply(roots, find_summary_boot_pairs), recursive = FALSE)
if (length(pairs) == 0) {
  stop("No summary/boot vector pairs found.")
}

results <- do.call(
  rbind,
  lapply(pairs, function(pair) {
    update_summary_from_boot(
      summary_file = pair[1],
      boot_file = pair[2],
      dry_run = args$dry_run,
      backup = !args$no_backup
    )
  })
)

print(table(results$status))
print(utils::head(results, 10))
cat("Processed", nrow(results), "summary files.\n")
