# ============================================================
# UKB 虚拟蛋白组：疾病 × 蛋白 权重矩阵整合 + ComplexHeatmap
# 说明：
# 1) 优先读取 data/cox_data_450k 下的 CSV（若包含权重列）
# 2) 若该目录文件不含权重列，则自动回退到
#    result/survival-analysis-450k/*/*_m2_coefficients.csv
# 3) 输出：双向层次聚类热图（0 居中白色，负蓝正红）
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

# -----------------------------
# 0) 路径与参数
# -----------------------------
project_root <- "."
meta_file <- file.path(project_root, "data", "diagnose_summary_v2.csv")

# 候选输入目录（按优先级）
primary_dir <- file.path(project_root, "data", "cox_data_450k")
fallback_pattern <- file.path(project_root, "result", "survival-analysis-450k")

# 聚类距离："euclidean" 或 "pearson"
cluster_dist_method <- "pearson"
cluster_linkage <- "ward.D2"

# 版式与审美参数
show_all_row_names <- TRUE
pdf_width <- 18
pdf_height <- 12
pdf_width_labeled <- 24
pdf_height_labeled <- 16
row_split_k <- 4

# Top60 简洁版配置
make_top60_plot <- TRUE
make_all279_plot <- TRUE
make_top60_labeled_plot <- TRUE
make_all279_labeled_plot <- TRUE
top60_file <- file.path(project_root, "analysis", "category_macro_performance", "selected_good_top60_with_category.csv")
min_nonzero_disease_count <- 3    # 仅保留至少在 n 个疾病中被选中的蛋白
key_protein_n <- 10               # 标注关键蛋白总数上限
color_limit_quantile <- 0.90      # 基于非零系数绝对值分位数控制色阶，提升对比度
max_key_proteins_per_split <- 3   # 每个疾病大簇最多标注的关键蛋白数

# 命名净化与高亮配置
highlight_n <- 6                  # 右侧高亮疾病数量（跨系统）
preferred_key_proteins <- c(
  "GDF15", "NTproBNP", "EGFR", "CDCP1", "BCAN", "NCAN",
  "FASLG", "REN", "TNFRSF11A", "HAVCR1"
)

# Winsorization 分位数
winsor_q <- c(0.01, 0.99)

# 仅保留蛋白特征（可按你实际命名规则扩展）
protein_regex <- "^(vprot_|prot_)"

# 感兴趣疾病（anno_mark 示例）
highlight_diseases <- c(
  "Hypertension",
  "Diabetes Type II",
  "Atrial fibrillation",
  "Coronary heart disease not otherwise specified"
)

# 蛋白命名净化：去前缀 + 标准符号修正
normalize_protein_name <- function(x) {
  x2 <- x %>%
    stringr::str_remove("^vprot_") %>%
    stringr::str_remove("^prot_") %>%
    toupper()

  # 常见符号修正（可按需继续扩展）
  alias_map <- c(
    "NTPROBNP" = "NTproBNP"
  )

  x2 <- dplyr::recode(x2, !!!alias_map)
  x2
}

# 明亮离散调色板（替代沉闷配色）
get_bright_palette <- function(n) {
  base_cols <- c(
    "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628",
    "#F781BF", "#17BECF", "#BCBD22", "#1F78B4", "#33A02C", "#FB9A99",
    "#CAB2D6", "#FDBF6F", "#6A3D9A", "#B2DF8A"
  )

  if (n <= length(base_cols)) {
    return(base_cols[seq_len(n)])
  }

  grDevices::colorRampPalette(base_cols)(n)
}

# -----------------------------
# 1) 读入疾病元信息
# -----------------------------
meta <- readr::read_csv(meta_file, show_col_types = FALSE) %>%
  transmute(
    disease_short_name,
    disease_full_name,
    category
  )

# -----------------------------
# 2) 定义单文件读取函数（列名自适应）
# -----------------------------
read_one_weight_file <- function(fp) {
  dat <- suppressWarnings(readr::read_csv(fp, show_col_types = FALSE, progress = FALSE))
  nms <- names(dat)
  nms_low <- tolower(nms)

  # 兼容不同命名：feature/protein + coefficient/weight
  feature_idx <- which(nms_low %in% c("feature_name", "feature", "protein", "protein_name", "variable", "term"))
  coef_idx <- which(nms_low %in% c("coefficient", "coef", "weight", "beta", "estimate"))

  if (length(feature_idx) == 0 || length(coef_idx) == 0) {
    return(NULL)
  }

  feature_col <- nms[feature_idx[1]]
  coef_col <- nms[coef_idx[1]]

  # 疾病短名：
  # A) *_m2_coefficients.csv -> 使用父目录名
  # B) 普通 disease.csv -> 使用文件名
  bn <- basename(fp)
  disease_short_name <- if (grepl("_m2_coefficients\\.csv$", bn, ignore.case = TRUE)) {
    basename(dirname(fp))
  } else {
    tools::file_path_sans_ext(bn)
  }

  out <- dat %>%
    transmute(
      disease_short_name = disease_short_name,
      protein = .data[[feature_col]],
      weight = as.numeric(.data[[coef_col]])
    ) %>%
    filter(!is.na(protein), !is.na(weight))

  # 优先保留蛋白特征；若该文件不匹配则保留原始特征，避免误丢
  out_prot <- out %>% filter(stringr::str_detect(protein, protein_regex))
  if (nrow(out_prot) > 0) out_prot else out
}

# -----------------------------
# 3) 批量读取并合并
# -----------------------------
primary_files <- list.files(primary_dir, pattern = "\\.csv$", full.names = TRUE)
fallback_files <- list.files(fallback_pattern, pattern = "_m2_coefficients\\.csv$", full.names = TRUE, recursive = TRUE)

# 先尝试 primary
weights_primary <- purrr::map(primary_files, read_one_weight_file) %>% purrr::compact()

if (length(weights_primary) > 0) {
  message("[INFO] 使用 primary_dir 中可识别权重列的文件。")
  df_weights <- bind_rows(weights_primary)
} else {
  message("[INFO] primary_dir 未检测到权重列，回退到 survival-analysis 结果目录。")
  weights_fallback <- purrr::map(fallback_files, read_one_weight_file) %>% purrr::compact()
  if (length(weights_fallback) == 0) {
    stop("未找到可识别的系数文件。请检查输入路径和列名。")
  }
  df_weights <- bind_rows(weights_fallback)
}

# 防止同一疾病-蛋白重复（如重复导出文件），按均值合并
# 若你希望改为 sum 或 first，可在此处替换
 df_weights <- df_weights %>%
  group_by(disease_short_name, protein) %>%
  summarise(weight = mean(weight), .groups = "drop")

# 补充疾病全称与系统分类
 df_weights <- df_weights %>%
  left_join(meta, by = "disease_short_name") %>%
  mutate(
    disease = dplyr::coalesce(disease_full_name, disease_short_name),
    category = dplyr::coalesce(category, "Unknown")
  )

# 蛋白命名净化，并在净化后再次聚合防止同名合并
df_weights <- df_weights %>%
  mutate(protein = normalize_protein_name(protein)) %>%
  group_by(disease_short_name, disease, category, protein) %>%
  summarise(weight = mean(weight), .groups = "drop")

# -----------------------------
# 3.1) Top60 元信息（用于 Top60 子集与高亮疾病）
# -----------------------------
top60_tbl <- NULL
if (file.exists(top60_file)) {
  top60_tbl <- readr::read_csv(top60_file, show_col_types = FALSE) %>%
    distinct(Disease, disease_full_name, category, score_good)
}

top60_highlight <- highlight_diseases
if (!is.null(top60_tbl)) {
  top60_highlight <- top60_tbl %>%
    arrange(desc(score_good)) %>%
    group_by(category) %>%
    slice_head(n = 1) %>%
    ungroup() %>%
    arrange(desc(score_good)) %>%
    slice_head(n = highlight_n) %>%
    pull(disease_full_name)
}

# -----------------------------
# 4) 通用绘图函数：可复用于 Top60 和全 279
# -----------------------------
build_one_heatmap <- function(
  df_in,
  pdf_name,
  matrix_name,
  highlight_vec,
  show_row_names = show_all_row_names,
  show_column_names = FALSE,
  use_key_annotations = TRUE,
  use_highlight_marks = TRUE,
  row_name_fontsize = 6.5,
  column_name_fontsize = 5.2,
  column_name_rotation = 90
) {
  # 过滤极低频蛋白，减少大面积 0
  protein_stats <- df_in %>%
    group_by(protein) %>%
    summarise(
      selected_n = n(),
      mean_abs_weight = mean(abs(weight)),
      .groups = "drop"
    )

  proteins_keep <- protein_stats %>%
    filter(selected_n >= min_nonzero_disease_count) %>%
    pull(protein)

  if (length(proteins_keep) < 20) {
    proteins_keep <- protein_stats$protein
  }

  df_plot <- df_in %>% filter(protein %in% proteins_keep)

  # 长转宽
  mat_df <- df_plot %>%
    select(disease, protein, weight) %>%
    tidyr::pivot_wider(
      names_from = protein,
      values_from = weight,
      values_fill = 0
    )

  mat <- mat_df %>%
    tibble::column_to_rownames("disease") %>%
    as.matrix()

  # 极值截断
  winsorize_matrix <- function(m, probs = c(0.01, 0.99)) {
    qs <- stats::quantile(m, probs = probs, na.rm = TRUE, type = 8)
    pmax(pmin(m, qs[[2]]), qs[[1]])
  }

  mat_cap <- winsorize_matrix(mat, probs = winsor_q)

  # 颜色范围
  nonzero_vals <- as.numeric(mat_cap[mat_cap != 0])
  if (length(nonzero_vals) == 0) {
    nonzero_vals <- as.numeric(mat_cap)
  }

  neg_lim <- min(nonzero_vals, na.rm = TRUE)
  pos_lim <- max(nonzero_vals, na.rm = TRUE)
  if (neg_lim >= 0) neg_lim <- -1e-6
  if (pos_lim <= 0) pos_lim <- 1e-6

  max_abs <- as.numeric(stats::quantile(abs(nonzero_vals), probs = color_limit_quantile, na.rm = TRUE, type = 8))
  if (!is.finite(max_abs) || max_abs <= 0) {
    max_abs <- max(abs(c(neg_lim, pos_lim)))
  }
  neg_lim_sym <- -max_abs
  pos_lim_sym <- max_abs

  mat_plot <- pmax(pmin(mat_cap, pos_lim_sym), neg_lim_sym)

  # 恢复 Category 颜色条与图例，但隐藏左侧注释名称文字
  row_meta <- df_plot %>%
    distinct(disease, category) %>%
    right_join(tibble(disease = rownames(mat_plot)), by = "disease") %>%
    mutate(category = dplyr::coalesce(category, "Unknown"))

  row_category <- row_meta$category
  names(row_category) <- row_meta$disease
  row_category <- row_category[rownames(mat_plot)]

  cat_levels <- sort(unique(row_category))
  cat_cols <- setNames(get_bright_palette(length(cat_levels)), cat_levels)

  left_anno <- rowAnnotation(
    Category = row_category,
    col = list(Category = cat_cols),
    show_annotation_name = FALSE,
    simple_anno_size = unit(2.6, "mm"),
    gp = gpar(col = NA)
  )

  col_fun <- circlize::colorRamp2(
    breaks = c(neg_lim_sym, 0, pos_lim_sym),
    colors = c("#08306B", "#f4f4f4", "#A50F15")
  )

  # 聚类
  if (cluster_dist_method == "pearson") {
    row_dist <- as.dist(1 - stats::cor(t(mat_cap), method = "pearson", use = "pairwise.complete.obs"))
    col_dist <- as.dist(1 - stats::cor(mat_cap, method = "pearson", use = "pairwise.complete.obs"))
  } else if (cluster_dist_method == "euclidean") {
    row_dist <- dist(mat_cap, method = "euclidean")
    col_dist <- dist(t(mat_cap), method = "euclidean")
  } else {
    stop("cluster_dist_method 仅支持 'pearson' 或 'euclidean'")
  }

  row_hclust <- hclust(row_dist, method = cluster_linkage)
  col_hclust <- hclust(col_dist, method = cluster_linkage)

  # 关键蛋白：白名单优先 + 各簇限额
  row_cluster <- cutree(row_hclust, k = row_split_k)
  row_cluster <- row_cluster[rownames(mat_plot)]
  cluster_levels <- sort(unique(row_cluster))

  cluster_score_df <- purrr::map_dfr(cluster_levels, function(cl) {
    rows_in_cl <- names(row_cluster)[row_cluster == cl]
    if (length(rows_in_cl) == 0) {
      return(tibble(protein = colnames(mat_plot), cluster = cl, cluster_signal = 0))
    }
    tibble(
      protein = colnames(mat_plot),
      cluster = cl,
      cluster_signal = colSums(abs(mat_plot[rows_in_cl, , drop = FALSE]))
    )
  })

  protein_global_df <- tibble(
    protein = colnames(mat_plot),
    selected_n = as.numeric(colSums(mat != 0)),
    mean_abs = as.numeric(colMeans(abs(mat_plot)))
  )

  dominant_cluster_df <- cluster_score_df %>%
    group_by(protein) %>%
    slice_max(order_by = cluster_signal, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    rename(dominant_cluster = cluster, dominant_signal = cluster_signal)

  protein_rank_df <- protein_global_df %>%
    left_join(dominant_cluster_df, by = "protein") %>%
    arrange(desc(selected_n), desc(mean_abs), desc(dominant_signal))

  preferred_present <- intersect(preferred_key_proteins, protein_rank_df$protein)

  per_cluster_pick <- cluster_score_df %>%
    group_by(cluster) %>%
    arrange(desc(cluster_signal), .by_group = TRUE) %>%
    slice_head(n = max_key_proteins_per_split) %>%
    ungroup() %>%
    pull(protein) %>%
    unique()

  ranked_global <- protein_rank_df$protein
  key_proteins <- unique(c(preferred_present, per_cluster_pick, ranked_global))
  key_proteins <- key_proteins[seq_len(min(key_protein_n, length(key_proteins)))]

  key_idx <- which(colnames(mat_plot) %in% key_proteins)

  # 恢复蛋白多效性柱状图：每个蛋白在疾病中被选中的次数（非零频次）
  protein_selected_n <- colSums(mat != 0)
  top_anno <- HeatmapAnnotation(
    Selected_Count = anno_barplot(
      protein_selected_n,
      border = FALSE,
      gp = gpar(fill = "#4C6A92"),
      axis_param = list(gp = gpar(fontsize = 9))
    ),
    annotation_name_gp = gpar(fontsize = 11, fontface = "bold"),
    annotation_height = unit(1.15, "cm")
  )

  # 关键蛋白标注移到底部
  bottom_anno <- NULL
  if (isTRUE(use_key_annotations) && length(key_idx) > 0) {
    bottom_anno <- HeatmapAnnotation(
      Key_Protein = anno_mark(
        at = key_idx,
        labels = colnames(mat_plot)[key_idx],
        side = "bottom",
        labels_rot = 35,
        padding = unit(1, "mm"),
        link_width = unit(5.5, "mm"),
        labels_gp = gpar(fontsize = 9)
      ),
      which = "column",
      show_annotation_name = FALSE,
      annotation_height = unit(2.1, "cm")
    )
  }

  # 右侧高亮明星疾病
  mark_at <- which(rownames(mat_plot) %in% highlight_vec)
  right_mark_anno <- NULL
  if (isTRUE(use_highlight_marks) && length(mark_at) > 0) {
    right_mark_anno <- rowAnnotation(
      Mark = anno_mark(
        at = mark_at,
        labels = rownames(mat_plot)[mark_at],
        side = "right",
        labels_gp = gpar(fontsize = 10)
      )
    )
  }

  ht <- Heatmap(
    mat_plot,
    name = "Coefficient",
    col = col_fun,
    cluster_rows = row_hclust,
    cluster_columns = col_hclust,
    row_split = row_split_k,
    row_title = NULL,
    row_gap = unit(2.2, "mm"),
    show_row_names = show_row_names,
    row_names_gp = gpar(fontsize = row_name_fontsize),
    show_column_names = show_column_names,
    column_names_gp = gpar(fontsize = column_name_fontsize),
    column_names_rot = column_name_rotation,
    left_annotation = left_anno,
    top_annotation = top_anno,
    bottom_annotation = bottom_anno,
    row_dend_width = unit(1.6, "cm"),
    column_dend_height = unit(1.6, "cm"),
    use_raster = TRUE,
    raster_quality = 6,
    heatmap_legend_param = list(
      title = "Coefficient\n(winsorized)",
      at = c(neg_lim_sym, 0, pos_lim_sym),
      labels = sprintf("%.3f", c(neg_lim_sym, 0, pos_lim_sym)),
      legend_direction = "vertical",
      legend_height = unit(4.8, "cm"),
      title_gp = gpar(fontsize = 11, fontface = "bold"),
      labels_gp = gpar(fontsize = 10)
    )
  )

  out_dir <- file.path(project_root, "analysis")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  pdf_width_use <- pdf_width
  pdf_height_use <- pdf_height
  if (isTRUE(show_column_names)) {
    pdf_width_use <- max(pdf_width_use, ncol(mat_plot) * 0.24 + 8)
    pdf_height_use <- max(pdf_height_use, pdf_height_labeled)
  }
  if (isTRUE(show_row_names)) {
    pdf_height_use <- max(pdf_height_use, nrow(mat_plot) * 0.13 + 5)
  }

  pdf(file.path(out_dir, pdf_name), width = pdf_width_use, height = pdf_height_use)
  if (is.null(right_mark_anno)) {
    draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right", merge_legend = FALSE)
  } else {
    draw(ht + right_mark_anno, heatmap_legend_side = "right", annotation_legend_side = "right", merge_legend = FALSE)
  }
  dev.off()

  readr::write_csv(
    as.data.frame(mat_plot) %>% tibble::rownames_to_column("Disease"),
    file.path(out_dir, matrix_name)
  )

  message("[DONE] 热图已输出到 analysis/", pdf_name)
  message("[DONE] 截断后矩阵已输出到 analysis/", matrix_name)
}

# -----------------------------
# 5) 生成 Top60 图
# -----------------------------
if (isTRUE(make_top60_plot)) {
  if (is.null(top60_tbl)) {
    warning("Top60 文件不存在，跳过 Top60 绘图。")
  } else {
    keep_short <- unique(top60_tbl$Disease)
    df_top60 <- df_weights %>%
      filter(disease_short_name %in% keep_short) %>%
      select(-disease, -category) %>%
      left_join(
        top60_tbl %>%
          transmute(
            disease_short_name = Disease,
            disease = disease_full_name,
            category = category
          ),
        by = "disease_short_name"
      ) %>%
      mutate(
        disease = dplyr::coalesce(disease, disease_short_name),
        category = dplyr::coalesce(category, "Unknown")
      )

    build_one_heatmap(
      df_in = df_top60,
      pdf_name = "disease_protein_complexheatmap_top60_concise.pdf",
      matrix_name = "disease_protein_weight_matrix_top60_winsorized.csv",
      highlight_vec = top60_highlight
    )
  }
}

# -----------------------------
# 5.1) 生成 Top60 全标注图
# -----------------------------
if (isTRUE(make_top60_labeled_plot)) {
  if (is.null(top60_tbl)) {
    warning("Top60 文件不存在，跳过 Top60 全标注绘图。")
  } else {
    keep_short <- unique(top60_tbl$Disease)
    df_top60 <- df_weights %>%
      filter(disease_short_name %in% keep_short) %>%
      select(-disease, -category) %>%
      left_join(
        top60_tbl %>%
          transmute(
            disease_short_name = Disease,
            disease = disease_full_name,
            category = category
          ),
        by = "disease_short_name"
      ) %>%
      mutate(
        disease = dplyr::coalesce(disease, disease_short_name),
        category = dplyr::coalesce(category, "Unknown")
      )

    build_one_heatmap(
      df_in = df_top60,
      pdf_name = "disease_protein_complexheatmap_top60_labeled.pdf",
      matrix_name = "disease_protein_weight_matrix_top60_labeled_winsorized.csv",
      highlight_vec = top60_highlight,
      show_row_names = TRUE,
      show_column_names = TRUE,
      use_key_annotations = FALSE,
      use_highlight_marks = FALSE,
      row_name_fontsize = 7.2,
      column_name_fontsize = 6.0,
      column_name_rotation = 90
    )
  }
}

# -----------------------------
# 6) 生成全 279 图
# -----------------------------
if (isTRUE(make_all279_plot)) {
  build_one_heatmap(
    df_in = df_weights,
    pdf_name = "disease_protein_complexheatmap_279_full.pdf",
    matrix_name = "disease_protein_weight_matrix_279_winsorized.csv",
    highlight_vec = top60_highlight
  )
}

# -----------------------------
# 6.1) 生成全 279 全标注图
# -----------------------------
if (isTRUE(make_all279_labeled_plot)) {
  build_one_heatmap(
    df_in = df_weights,
    pdf_name = "disease_protein_complexheatmap_279_full_labeled.pdf",
    matrix_name = "disease_protein_weight_matrix_279_labeled_winsorized.csv",
    highlight_vec = top60_highlight,
    show_row_names = TRUE,
    show_column_names = TRUE,
    use_key_annotations = FALSE,
    use_highlight_marks = FALSE,
    row_name_fontsize = 7.0,
    column_name_fontsize = 5.8,
    column_name_rotation = 90
  )
}
