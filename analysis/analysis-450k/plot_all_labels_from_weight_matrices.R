# ============================================================
# 基于已生成矩阵绘制“全标注”热图（用于分析，不用于论文排版）
# 输入：
#   1) analysis/disease_protein_weight_matrix_top60_winsorized.csv
#   2) analysis/disease_protein_weight_matrix_279_winsorized.csv
# 输出：
#   1) analysis/disease_protein_heatmap_top60_all_labels.pdf
#   2) analysis/disease_protein_heatmap_279_all_labels.pdf
# 说明：
#   - 疾病与蛋白全部显示
#   - 使用与论文图一致的聚类参数以还原疾病顺序/分簇/蛋白顺序
#   - 自动放大单元格与画布，尽量避免文字重叠
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

project_root <- "."

in_top60 <- file.path(project_root, "analysis", "disease_protein_weight_matrix_top60_winsorized.csv")
in_279 <- file.path(project_root, "analysis", "disease_protein_weight_matrix_279_winsorized.csv")

out_top60 <- file.path(project_root, "analysis", "disease_protein_heatmap_top60_all_labels.pdf")
out_279 <- file.path(project_root, "analysis", "disease_protein_heatmap_279_all_labels.pdf")

# 字体和单元格参数（为了避免重叠，设置得偏大）
row_fontsize <- 7
col_fontsize <- 7
cell_h_mm <- 4.0
cell_w_mm <- 4.0

# 与论文图一致的聚类参数
cluster_dist_method <- "pearson"
cluster_linkage <- "ward.D2"
row_split_k <- 4

# 将 pt 转换为 mm（1pt = 0.3528mm）
pt_to_mm <- function(pt) pt * 0.3528

read_weight_matrix <- function(path) {
  if (!file.exists(path)) {
    stop("输入文件不存在: ", path)
  }

  dat <- readr::read_csv(path, show_col_types = FALSE)
  if (!"Disease" %in% names(dat)) {
    stop("矩阵文件缺少 Disease 列: ", path)
  }

  mat <- dat %>%
    tibble::column_to_rownames("Disease") %>%
    as.matrix()

  storage.mode(mat) <- "numeric"
  mat
}

build_hclust_from_paper <- function(mat,
                                    dist_method = "pearson",
                                    linkage = "ward.D2") {
  if (dist_method == "pearson") {
    row_cor <- stats::cor(t(mat), method = "pearson", use = "pairwise.complete.obs")
    col_cor <- stats::cor(mat, method = "pearson", use = "pairwise.complete.obs")

    # 防止极端情况下产生 NA 并破坏距离矩阵
    row_cor[is.na(row_cor)] <- 0
    col_cor[is.na(col_cor)] <- 0
    diag(row_cor) <- 1
    diag(col_cor) <- 1

    row_dist <- as.dist(1 - row_cor)
    col_dist <- as.dist(1 - col_cor)
  } else if (dist_method == "euclidean") {
    row_dist <- dist(mat, method = "euclidean")
    col_dist <- dist(t(mat), method = "euclidean")
  } else {
    stop("dist_method 仅支持 'pearson' 或 'euclidean'")
  }

  list(
    row_hclust = hclust(row_dist, method = linkage),
    col_hclust = hclust(col_dist, method = linkage)
  )
}

plot_all_labels_heatmap <- function(mat, out_pdf, main_title = NULL) {
  nr <- nrow(mat)
  nc <- ncol(mat)

  # 根据名称长度估计标签占用空间，避免裁切
  max_row_chars <- max(nchar(rownames(mat)), na.rm = TRUE)
  max_col_chars <- max(nchar(colnames(mat)), na.rm = TRUE)

  # 行名在右侧横排；列名在顶部旋转 90 度
  row_names_max_width_mm <- max(80, max_row_chars * pt_to_mm(row_fontsize) * 0.62 + 10)
  col_names_max_height_mm <- max(80, max_col_chars * pt_to_mm(col_fontsize) * 0.62 + 10)

  heat_w_mm <- nc * cell_w_mm
  heat_h_mm <- nr * cell_h_mm

  # 额外留白用于图例与树状图
  total_w_mm <- heat_w_mm + row_names_max_width_mm + 90
  total_h_mm <- heat_h_mm + col_names_max_height_mm + 60

  # 转换为英寸供 pdf() 使用
  pdf_w_in <- total_w_mm / 25.4
  pdf_h_in <- total_h_mm / 25.4

  max_abs <- max(abs(mat), na.rm = TRUE)
  if (!is.finite(max_abs) || max_abs == 0) {
    max_abs <- 1e-6
  }

  col_fun <- circlize::colorRamp2(
    c(-max_abs, 0, max_abs),
    c("#08306B", "#F7F7F7", "#A50F15")
  )

  hc <- build_hclust_from_paper(
    mat,
    dist_method = cluster_dist_method,
    linkage = cluster_linkage
  )

  row_hclust <- hc$row_hclust
  col_hclust <- hc$col_hclust

  ht <- Heatmap(
    mat,
    name = "Weight",
    col = col_fun,
    cluster_rows = row_hclust,
    cluster_columns = col_hclust,
    row_split = row_split_k,
    row_title = NULL,
    row_gap = unit(2.2, "mm"),
    show_row_names = TRUE,
    show_column_names = TRUE,
    row_names_side = "right",
    row_names_gp = gpar(fontsize = row_fontsize),
    column_names_gp = gpar(fontsize = col_fontsize),
    column_names_rot = 90,
    row_names_max_width = unit(row_names_max_width_mm, "mm"),
    column_names_max_height = unit(col_names_max_height_mm, "mm"),
    width = unit(heat_w_mm, "mm"),
    height = unit(heat_h_mm, "mm"),
    row_dend_width = unit(20, "mm"),
    column_dend_height = unit(20, "mm"),
    use_raster = FALSE,
    column_title = main_title,
    column_title_gp = gpar(fontsize = 12, fontface = "bold"),
    heatmap_legend_param = list(
      title = "Weight",
      legend_direction = "vertical",
      title_gp = gpar(fontsize = 10, fontface = "bold"),
      labels_gp = gpar(fontsize = 9)
    )
  )

  pdf(out_pdf, width = pdf_w_in, height = pdf_h_in)
  draw(
    ht,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    merge_legend = TRUE
  )
  dev.off()

  message("[DONE] 输出: ", out_pdf)
  message("[INFO] 维度: ", nr, " diseases x ", nc, " proteins")
  message("[INFO] 画布(in): ", sprintf("%.1f x %.1f", pdf_w_in, pdf_h_in))
}

mat_top60 <- read_weight_matrix(in_top60)
mat_279 <- read_weight_matrix(in_279)

plot_all_labels_heatmap(
  mat_top60,
  out_pdf = out_top60,
  main_title = "Top60: Disease x Protein (All Labels)"
)

plot_all_labels_heatmap(
  mat_279,
  out_pdf = out_279,
  main_title = "All 279: Disease x Protein (All Labels)"
)
