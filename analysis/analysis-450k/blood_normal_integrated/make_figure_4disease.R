#!/usr/bin/env Rscript
# Four-organ blood-normal figure: renal/ESRD, hepatic/cirrhosis, cardiac/heart-failure,
# metabolic/T2D. Separate outputs (does NOT overwrite the 2-disease figure).
# Backend: R / ggplot2 (exclusive). Smoothed point-cloud UMAPs (rasterised layer).

suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(data.table)
  library(scales); library(grid); library(png); library(survival)
})

WD  <- "/tmp/claude-1009/-data-home-lfk-lfk-UKB-code-Protdiff-ukb-cox/1ca53cf9-c6fa-45bf-a86e-ed484d817a95/scratchpad/bn_figure"
DD  <- file.path(WD, "data"); OUT <- file.path(WD, "out")

RED <- "#C0392B"; REF <- "#6E8CA8"; INK <- "#1A1A1A"; GRID <- "#E6E6E6"
PAL_B <- c("#2C5E8A", "#7FA8C9", "#ECE6DC", "#E1976E", "#B5341F")

theme_nat <- function(base = 7) theme_classic(base_size = base, base_family = "Arial") +
  theme(axis.line = element_line(linewidth = 0.32, colour = INK),
        axis.ticks = element_line(linewidth = 0.32, colour = INK),
        axis.text = element_text(size = base - 1, colour = INK),
        axis.title = element_text(size = base, colour = INK),
        plot.title = element_text(size = base + 0.5, face = "bold", colour = INK, margin = margin(b = 2)),
        strip.background = element_blank(),
        strip.text = element_text(size = base - 0.3, face = "bold", colour = INK),
        legend.title = element_text(size = base - 0.7), legend.text = element_text(size = base - 1.2),
        plot.tag = element_text(size = base + 2.5, face = "bold"),
        plot.margin = margin(3, 4, 3, 3))
theme_set(theme_nat())

## ---------- data + disease registry ----------------------------------------
d4 <- fread(file.path(DD, "bn_panel4.csv"))
z  <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
d4[, `:=`(renal = z(renal_score), hepatic = z(hepatic_score),
          metabolic = z(metabolic_score), cardiac = z(cardiac_score))]

DIS <- list(
  list(key="cardiac",   sc="cardiac",   st="status_hf",          tt="tte_hf",
       org="Cardiac",   dz="heart failure", caveat=FALSE),
  list(key="renal",     sc="renal",     st="status_ESRD",        tt="tte_ESRD",
       org="Renal",     dz="ESRD",          caveat=FALSE),
  list(key="hepatic",   sc="hepatic",   st="status_cirrhosis",   tt="tte_cirrhosis",
       org="Hepatic",   dz="cirrhosis",     caveat=FALSE),
  list(key="metabolic", sc="metabolic", st="status_diabetes_t2", tt="tte_diabetes_t2",
       org="Metabolic", dz="T2D",           caveat=TRUE))

xr <- range(d4$umap_x); yr <- range(d4$umap_y); dx <- diff(xr); dy <- diff(yr)
lim <- as.numeric(quantile(unlist(lapply(DIS, function(d)
        { s <- d4[[d$sc]]; (s)})), c(0.02, 0.98), na.rm = TRUE))

## ---------- helpers: smoothing + rasterised point layer --------------------
smooth_field <- function(x, y, zz, n = 150, passes = 2) {
  gx <- cut(x, n, labels = FALSE); gy <- cut(y, n, labels = FALSE)
  d  <- data.table(gx, gy, zz)[, .(m = mean(zz, na.rm = TRUE)), by = .(gx, gy)]
  M <- matrix(NA_real_, n, n); M[cbind(d$gx, d$gy)] <- d$m
  for (p in seq_len(passes)) { R <- M
    for (i in 1:n) for (j in 1:n) { i0<-max(1,i-1);i1<-min(n,i+1);j0<-max(1,j-1);j1<-min(n,j+1)
      R[i,j] <- mean(M[i0:i1, j0:j1], na.rm = TRUE) }
    R[is.nan(R)] <- NA; M <- R }
  M[cbind(gx, gy)]
}
set.seed(42); ord <- sample(nrow(d4))
render_pts <- function(smvals, file, w_mm = 64) {
  h_mm <- w_mm * dy / dx
  df <- data.table(x = d4$umap_x[ord], y = d4$umap_y[ord], s = smvals[ord])
  g <- ggplot(df, aes(x, y, colour = s)) +
    geom_point(size = 0.26, alpha = 0.75, stroke = 0) +
    scale_colour_gradientn(colours = PAL_B, limits = lim, oob = squish) +
    coord_equal(xlim = xr, ylim = yr, expand = FALSE) +
    theme_void() + theme(legend.position = "none", plot.margin = margin(0,0,0,0))
  ragg::agg_png(file, width = w_mm, height = h_mm, units = "mm", res = 450, background = "transparent")
  print(g); dev.off(); png::readPNG(file)
}

ax0 <- xr[1] + 0.03*dx; ay0 <- yr[1] + 0.06*dy; alen <- 0.15
arrow_layer <- function() list(
  annotate("segment", x=ax0, xend=ax0+alen*dx, y=ay0, yend=ay0,
           arrow=arrow(length=unit(1,"mm"),type="closed"), linewidth=0.34, colour=INK),
  annotate("segment", x=ax0, xend=ax0, y=ay0, yend=ay0+alen*dy,
           arrow=arrow(length=unit(1,"mm"),type="closed"), linewidth=0.34, colour=INK),
  annotate("text", x=ax0+alen*dx*0.55, y=ay0-0.04*dy, label="UMAP-1", size=1.6, colour=INK, vjust=1),
  annotate("text", x=ax0-0.02*dx, y=ay0+alen*dy*0.55, label="UMAP-2", size=1.6, colour=INK, angle=90, vjust=0))

dummy <- d4[round(seq(1, .N, length.out = 60))]
map_panel <- function(img, scname, org, dz) {
  ggplot() +
    annotation_raster(img, xr[1], xr[2], yr[1], yr[2], interpolate = TRUE) +
    geom_point(data = dummy, aes(umap_x, umap_y, colour = .data[[scname]]), alpha = 0) +
    scale_colour_gradientn(colours = PAL_B, limits = lim, oob = squish,
                           name = "Organ-risk\nscore (z)",
                           guide = guide_colourbar(barheight = unit(13,"mm"), barwidth = unit(2.3,"mm"))) +
    arrow_layer() + coord_equal(xlim = xr, ylim = yr, expand = FALSE, clip = "off") +
    labs(title = bquote(bold(.(org)) ~ "· " * .(dz))) +
    theme_void(base_size = 7, base_family = "Arial") +
    theme(plot.title = element_text(size = 7, colour = INK, hjust = 0.5, margin = margin(b = 1)),
          legend.title = element_text(size = 6.2), legend.text = element_text(size = 5.6),
          plot.margin = margin(1, 2, 0, 2))
}

## ---------- per-disease quantitative stats ---------------------------------
auc_fn <- function(s, y) { m <- !is.na(s) & !is.na(y); s<-s[m]; y<-y[m]
  n1<-sum(y==1); n0<-sum(y==0); (sum(rank(s)[y==1]) - n1*(n1+1)/2)/(n1*n0) }
dec_dt <- list(); fdt <- list()
for (d in DIS) {
  s <- d4[[d$sc]]; y <- d4[[d$st]]; tt <- d4[[d$tt]]
  m <- !is.na(s) & !is.na(y) & !is.na(tt)
  s<-s[m]; y<-y[m]; tt<-tt[m]; ag<-d4$Age[m]; sx<-d4$Sex[m]; bm<-d4$BMI[m]
  # decile incidence per 1000
  dec <- cut(s, quantile(s, 0:10/10), include.lowest = TRUE, labels = FALSE)
  rate <- tapply(y, dec, mean) * 1000
  dec_dt[[d$key]] <- data.table(panel = sprintf("%s · %s", d$org, d$dz),
                                decile = as.integer(names(rate)), rate = as.numeric(rate))
  fold <- as.numeric(rate["10"]) / max(as.numeric(rate["1"]), 1e-9)
  # per-1-SD continuous score, Age/Sex/BMI-adjusted Cox (uses full distribution)
  zz <- as.numeric(scale(s))
  cph <- coxph(Surv(tt, y) ~ zz + ag + sx + bm)
  sm <- summary(cph)$conf.int["zz", c("exp(coef)", "lower .95", "upper .95")]
  pv <- summary(cph)$coefficients["zz", "Pr(>|z|)"]
  fdt[[d$key]] <- data.table(panel = sprintf("%s · %s", d$org, d$dz),
                             org = d$org, dz = d$dz, caveat = d$caveat,
                             HR = sm[1], lo = sm[2], hi = sm[3], p = pv,
                             auc = auc_fn(s, y), fold = fold, cases = sum(y == 1))
}
dec_dt <- rbindlist(dec_dt); fdt <- rbindlist(fdt)
lev <- sapply(DIS, function(d) sprintf("%s · %s", d$org, d$dz))
dec_dt[, panel := factor(panel, levels = lev)]; fdt[, panel := factor(panel, levels = lev)]
cat("== per-disease ==\n"); print(fdt[, .(panel, cases, auc=round(auc,3), fold=round(fold,1),
        HR=round(HR,2), lo=round(lo,2), hi=round(hi,2), p=signif(p,2))])

## ---------- render maps (a-d) ----------------------------------------------
imgs <- lapply(DIS, function(d)
  render_pts(smooth_field(d4$umap_x, d4$umap_y, d4[[d$sc]]),
             file.path(OUT, paste0("_pts4_", d$key, ".png"))))
maps <- Map(function(im, d) map_panel(im, d$sc, d$org, d$dz), imgs, DIS)

## ---------- e : decile incidence gradient (points+line, log y, 4 facets) ----
shortlab <- setNames(sapply(DIS, function(d) d$org), lev)
dec_dt[, short := factor(shortlab[as.character(panel)], levels = shortlab[lev])]
foldlab <- fdt[, .(short = factor(shortlab[as.character(panel)], levels = shortlab[lev]),
                   lab = sprintf("×%.0f", fold))]
pE <- ggplot(dec_dt, aes(decile, rate)) +
  geom_line(aes(group = short), colour = "#BFBFBF", linewidth = 0.3) +
  geom_point(aes(fill = decile), shape = 21, colour = "white", stroke = 0.18, size = 1.7) +
  scale_fill_gradientn(colours = PAL_B, guide = "none", limits = c(1, 10)) +
  scale_x_continuous(breaks = c(1, 5, 10), labels = c("D1", "D5", "D10")) +
  scale_y_log10(breaks = c(0.3, 1, 3, 10, 30), expand = expansion(mult = c(0.06, 0.16))) +
  geom_text(data = foldlab, aes(x = 0.7, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = 0, vjust = 1.5, size = 2.5, fontface = "bold", colour = RED) +
  facet_wrap(~short, nrow = 1) +
  labs(title = "Future cases concentrate in the high-score tail (blood-normal)",
       x = "Organ-risk score decile", y = "Incidence /1,000 (log)") +
  theme(panel.spacing = unit(2.5, "mm"))

## ---------- f : adjusted-HR forest across 4 diseases -----------------------
fdt[, panel := factor(panel, levels = rev(lev))]                 # top = first disease
fdt[, sig := hi < 1 | lo > 1]
fdt[, col := fifelse(caveat, REF, fifelse(lo > 1, RED, "#9AA3AC"))]
fdt[, lab := sprintf("%.2f [%.2f–%.2f]", HR, lo, hi)]
fdt[, aucl := sprintf("AUC %.2f · ×%.0f", auc, fold)]
pF <- ggplot(fdt, aes(HR, panel)) +
  geom_vline(xintercept = 1, linetype = "22", colour = "#8C8C8C", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.12, linewidth = 0.5, colour = INK) +
  geom_point(aes(colour = col), size = 2.2) + scale_colour_identity() +
  geom_text(aes(x = hi, label = lab), hjust = -0.1, vjust = -0.55, size = 2.05, colour = INK) +
  geom_text(aes(x = hi, label = aucl), hjust = -0.1, vjust = 1.5, size = 1.95, colour = "#4D4D4D") +
  scale_x_log10(breaks = c(0.9, 1, 1.1, 1.2, 1.3, 1.4), limits = c(0.85, 2.0)) +
  labs(title = "Age/Sex/BMI-adjusted HR per 1-SD organ score",
       x = "Hazard ratio per SD (95% CI)", y = NULL) +
  theme(panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3))

## ---------- compose --------------------------------------------------------
row1   <- wrap_plots(maps, nrow = 1) + plot_layout(guides = "collect")
bottom <- (pE | pF) + plot_layout(widths = c(1.55, 1))
fig  <- (row1 / bottom) + plot_layout(heights = c(0.46, 1)) +
  plot_annotation(
    title = "Virtual proteome resolves organ-specific risk axes across four organ systems when blood is normal",
    subtitle = "UK Biobank 450k · blood-normal n = 194,284 (42.6%) · residualised UMAP (no outcome in fit) · cardiac = HPA heart-muscle panel (11 vprot)",
    tag_levels = "a",
    theme = theme(plot.title = element_text(size = 9, face = "bold", family = "Arial"),
                  plot.subtitle = element_text(size = 6.4, colour = "#4D4D4D", family = "Arial",
                                               margin = margin(b = 2)),
                  plot.margin = margin(3, 3, 3, 3))) &
  theme(plot.tag = element_text(size = 9.5, face = "bold", family = "Arial"))

W <- 183; H <- 132
save_all <- function(p, stem, w_mm, h_mm, dpi = 600) {
  w <- w_mm/25.4; h <- h_mm/25.4
  svglite::svglite(file.path(OUT, paste0(stem, ".svg")), width = w, height = h); print(p); dev.off()
  grDevices::cairo_pdf(file.path(OUT, paste0(stem, ".pdf")), width = w, height = h, family = "Arial"); print(p); dev.off()
  ragg::agg_tiff(file.path(OUT, paste0(stem, ".tiff")), width = w, height = h, units = "in", res = dpi, compression = "lzw"); print(p); dev.off()
  ragg::agg_png(file.path(OUT, paste0(stem, ".png")), width = w, height = h, units = "in", res = 300); print(p); dev.off()
}
save_all(fig, "blood_normal_4organ_figure", W, H)
cat("DONE 4-organ figure ->", OUT, "\n")
