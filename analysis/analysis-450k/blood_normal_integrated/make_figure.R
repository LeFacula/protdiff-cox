#!/usr/bin/env Rscript
# Integrated Nature-style figure: virtual proteome flags organ-specific risk
# in the blood-normal subgroup (UK Biobank 450k).
# Backend: R / ggplot2 (exclusive). Re-renders UMAP + pathway-alarm evidence
# from the underlying data (no image compositing).

suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(data.table)
  library(scales); library(grid); library(viridisLite); library(png); library(survival)
})

WD   <- "/tmp/claude-1009/-data-home-lfk-lfk-UKB-code-Protdiff-ukb-cox/1ca53cf9-c6fa-45bf-a86e-ed484d817a95/scratchpad/bn_figure"
DD   <- file.path(WD, "data"); OUT <- file.path(WD, "out")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## ---------- palette / theme -------------------------------------------------
RED   <- "#C0392B"   # signal: at-risk / future case / pathway alarm
REF   <- "#6E8CA8"   # reference: non-case / no-alarm (cool blue-grey)
INK   <- "#1A1A1A"; GRID <- "#E6E6E6"

theme_nat <- function(base = 7) {
  theme_classic(base_size = base, base_family = "Arial") +
    theme(
      axis.line   = element_line(linewidth = 0.32, colour = INK),
      axis.ticks  = element_line(linewidth = 0.32, colour = INK),
      axis.text   = element_text(size = base - 1, colour = INK),
      axis.title  = element_text(size = base,     colour = INK),
      plot.title  = element_text(size = base + 0.5, face = "bold", colour = INK,
                                 margin = margin(b = 2)),
      plot.subtitle = element_text(size = base - 1.2, colour = "#4D4D4D",
                                   margin = margin(b = 2)),
      strip.background = element_blank(),
      strip.text  = element_text(size = base - 0.3, face = "bold", colour = INK),
      legend.title = element_text(size = base - 0.7),
      legend.text  = element_text(size = base - 1.2),
      legend.key.height = unit(3.2, "mm"),
      legend.key.width  = unit(3.2, "mm"),
      plot.tag    = element_text(size = base + 2.5, face = "bold"),
      plot.margin = margin(3, 4, 3, 3)
    )
}
theme_set(theme_nat())

## ---------- data ------------------------------------------------------------
bn  <- fread(file.path(DD, "bn_panel.csv"))

# local neighbourhood smoothing -> denoised point colours (reveals the gradient)
smooth_field <- function(x, y, z, n = 150, passes = 2) {
  gx <- cut(x, n, labels = FALSE); gy <- cut(y, n, labels = FALSE)
  d  <- data.table(gx, gy, z)[, .(m = mean(z, na.rm = TRUE)), by = .(gx, gy)]
  M <- matrix(NA_real_, n, n); M[cbind(d$gx, d$gy)] <- d$m
  for (p in seq_len(passes)) {
    R <- M
    for (i in 1:n) for (j in 1:n) {
      i0 <- max(1, i-1); i1 <- min(n, i+1); j0 <- max(1, j-1); j1 <- min(n, j+1)
      R[i, j] <- mean(M[i0:i1, j0:j1], na.rm = TRUE)
    }
    R[is.nan(R)] <- NA; M <- R
  }
  M[cbind(gx, gy)]
}
bn[, sm_renal   := smooth_field(umap_x, umap_y, renal_score)]
bn[, sm_hepatic := smooth_field(umap_x, umap_y, hepatic_score)]
set.seed(42); bn <- bn[sample(.N)]                       # neutral draw order
lim <- as.numeric(quantile(c(bn$sm_renal, bn$sm_hepatic), c(0.02, 0.98), na.rm = TRUE))

# Chosen palette B: cool -> warm (low = blue, high organ-risk = red)
PAL_B <- c("#2C5E8A", "#7FA8C9", "#ECE6DC", "#E1976E", "#B5341F")
score_scale <- function(aesname = "colour")
  do.call(paste0("scale_", aesname, "_gradientn"),
          list(colours = PAL_B, limits = lim, oob = squish,
               name = "Pathway\nscore (z)",
               guide = guide_colourbar(barheight = unit(13, "mm"),
                                       barwidth = unit(2.3, "mm"))))

xr <- range(bn$umap_x); yr <- range(bn$umap_y)
dx <- diff(xr); dy <- diff(yr)

# rasterise ONLY the dense point layer (ragg); vector text/arrows overlaid later
render_pts <- function(smvar, file, w_mm = 86) {
  h_mm <- w_mm * dy / dx
  g <- ggplot(bn, aes(umap_x, umap_y, colour = .data[[smvar]])) +
    geom_point(size = 0.3, alpha = 0.75, stroke = 0) +
    scale_colour_gradientn(colours = PAL_B, limits = lim, oob = squish) +
    coord_equal(xlim = xr, ylim = yr, expand = FALSE) +
    theme_void() + theme(legend.position = "none", plot.margin = margin(0,0,0,0))
  ragg::agg_png(file, width = w_mm, height = h_mm, units = "mm", res = 450,
                background = "transparent")
  print(g); dev.off()
  png::readPNG(file)
}
imgR <- render_pts("sm_renal",   file.path(OUT, "_pts_renal.png"))
imgH <- render_pts("sm_hepatic", file.path(OUT, "_pts_hepatic.png"))

# corner UMAP arrows placed inside the (empty) lower-left of the bounding box
ax0 <- xr[1] + 0.03 * dx; ay0 <- yr[1] + 0.06 * dy; alen <- 0.14
arrow_layer <- function() list(
  annotate("segment", x = ax0, xend = ax0 + alen*dx, y = ay0, yend = ay0,
           arrow = arrow(length = unit(1.1, "mm"), type = "closed"),
           linewidth = 0.38, colour = INK),
  annotate("segment", x = ax0, xend = ax0, y = ay0, yend = ay0 + alen*dy,
           arrow = arrow(length = unit(1.1, "mm"), type = "closed"),
           linewidth = 0.38, colour = INK),
  annotate("text", x = ax0 + alen*dx*0.55, y = ay0 - 0.04*dy,
           label = "UMAP-1", size = 1.75, colour = INK, vjust = 1),
  annotate("text", x = ax0 - 0.022*dx, y = ay0 + alen*dy*0.55,
           label = "UMAP-2", size = 1.75, colour = INK, angle = 90, vjust = 0)
)

dummy <- bn[round(seq(1, .N, length.out = 60))]          # legend trigger only
umap_panel <- function(img, smvar, title, rho) {
  ggplot() +
    annotation_raster(img, xmin = xr[1], xmax = xr[2],
                      ymin = yr[1], ymax = yr[2], interpolate = TRUE) +
    geom_point(data = dummy, aes(umap_x, umap_y, colour = .data[[smvar]]), alpha = 0) +
    score_scale("colour") +
    arrow_layer() +
    coord_equal(xlim = xr, ylim = yr, expand = FALSE, clip = "off") +
    labs(title = title,
         subtitle = bquote("Spearman " * rho[UMAP-2] * " = " * .(rho) *
                           "  ·  sex axis regressed out")) +
    theme_void(base_size = 7, base_family = "Arial") +
    theme(plot.title = element_text(size = 7.5, face = "bold", colour = INK,
                                    margin = margin(b = 1)),
          plot.subtitle = element_text(size = 5.6, colour = "#4D4D4D",
                                       margin = margin(b = 1)),
          legend.title = element_text(size = 6.3),
          legend.text = element_text(size = 5.6),
          plot.margin = margin(2, 2, 0, 2))
}

pA <- umap_panel(imgR, "sm_renal",   "Renal organ-risk axis",   "+0.52")
pB <- umap_panel(imgH, "sm_hepatic", "Hepatic organ-risk axis", "+0.56")

## ---------- c : decile incidence gradient -----------------------------------
dec <- rbind(
  data.table(organ = "Renal → ESRD",       decile = 1:10,
             rate = c(0.360,0.154,0.103,0.566,0.824,0.721,0.669,0.824,0.824,1.184)),
  data.table(organ = "Hepatic → cirrhosis", decile = 1:10,
             rate = c(0.463,0.566,0.463,0.926,1.184,0.875,0.926,1.596,0.978,2.007))
)
dec[, organ := factor(organ, levels = c("Renal → ESRD", "Hepatic → cirrhosis"))]
fold_lab <- data.table(
  organ = factor(c("Renal → ESRD","Hepatic → cirrhosis"),
                 levels = levels(dec$organ)),
  lab   = c("×3.3", "×4.3"))

pC <- ggplot(dec, aes(decile, rate, fill = decile)) +
  geom_col(width = 0.78, colour = NA) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = INK, linewidth = 0.35, linetype = "22") +
  scale_fill_gradientn(colours = PAL_B, guide = "none", limits = c(1, 10)) +
  scale_x_continuous(breaks = c(1, 5, 10),
                     labels = c("D1\n(low)", "D5", "D10\n(high)")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  geom_text(data = fold_lab, aes(x = 2.0, y = Inf, label = lab),
            inherit.aes = FALSE, vjust = 1.5, hjust = 0, size = 2.5,
            fontface = "bold", colour = RED) +
  facet_wrap(~organ, nrow = 1) +
  labs(title = "Future cases concentrate in the high-score tail",
       x = "Virtual organ-risk score decile",
       y = "Incidence per 1,000")

## ---------- d : score density by future-case status -------------------------
dd <- rbind(
  data.table(organ = "Renal (ESRD)",      score = bn$renal_score,
             case = bn$inc_ESRD),
  data.table(organ = "Hepatic (cirrhosis)", score = bn$hepatic_score,
             case = bn$inc_cirrhosis)
)
dd <- dd[!is.na(case) & !is.na(score)]
dd[, organ := factor(organ, levels = c("Renal (ESRD)", "Hepatic (cirrhosis)"))]
dd[, grp := factor(ifelse(case == 1, "Future case", "No event"),
                   levels = c("No event", "Future case"))]
auc_lab <- data.table(
  organ = factor(c("Renal (ESRD)","Hepatic (cirrhosis)"), levels = levels(dd$organ)),
  lab   = c("AUC 0.624", "AUC 0.615"))

pD <- ggplot(dd, aes(score, fill = grp, colour = grp)) +
  geom_density(aes(y = after_stat(density)), alpha = 0.45, linewidth = 0.4,
               adjust = 1.1) +
  scale_fill_manual(values = c("No event" = REF, "Future case" = RED), name = NULL) +
  scale_colour_manual(values = c("No event" = REF, "Future case" = RED), name = NULL) +
  geom_text(data = auc_lab, aes(x = Inf, y = Inf, label = lab),
            inherit.aes = FALSE, hjust = 1.05, vjust = 1.6, size = 2.4,
            colour = INK) +
  facet_wrap(~organ, nrow = 1, scales = "free_y") +
  scale_x_continuous(limits = c(-1.3, 1.2)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "Virtual score separates future cases (blood-normal)",
       x = "Virtual organ-risk score (z)", y = "Density") +
  theme(legend.position = c(0.16, 0.86),
        legend.key.height = unit(2.6, "mm"),
        legend.background = element_blank())

## ---------- e : KM cumulative incidence by pathway alarm ---------------------
km <- rbind(
  cbind(fread(file.path(DD, "km_data_ESRD.csv")),      dz = "ESRD (kidney)"),
  cbind(fread(file.path(DD, "km_data_cirrhosis.csv")), dz = "Cirrhosis (liver)")
)
km[, `:=`(years = time / 365.25,
          cuminc = (1 - survival) * 100,
          grp = factor(ifelse(alarm, "Pathway alarm", "No alarm"),
                       levels = c("No alarm", "Pathway alarm")))]
km[, dz := factor(dz, levels = c("ESRD (kidney)", "Cirrhosis (liver)"))]

# per-SD continuous Cox (Age/Sex/BMI-adjusted) — uses the full score distribution
# (more powerful than dichotomising into a top-decile alarm); computed from the
# 4-organ table that carries time-to-event.
p4 <- fread(file.path(DD, "bn_panel4.csv"))
persd <- function(scorecol, statuscol, ttecol) {
  dd <- data.frame(s = p4[[scorecol]], st = p4[[statuscol]], tt = p4[[ttecol]],
                   Age = p4$Age, Sex = p4$Sex, BMI = p4$BMI)
  dd <- dd[complete.cases(dd), ]; dd$z <- as.numeric(scale(dd$s))
  s <- summary(coxph(Surv(tt, st) ~ z + Age + Sex + BMI, data = dd))
  data.table(HR = s$conf.int["z", 1], lo = s$conf.int["z", 3],
             hi = s$conf.int["z", 4], p = s$coefficients["z", "Pr(>|z|)"])
}
cox <- rbind(cbind(persd("renal_score",   "status_ESRD",      "tte_ESRD"),      dz = "ESRD (kidney)"),
             cbind(persd("hepatic_score", "status_cirrhosis", "tte_cirrhosis"), dz = "Cirrhosis (liver)"))
pop <- fread(file.path(DD, "population_stats.csv"))
rr  <- pop[group == "alarm", rate_per_1000py] / pop[group == "no_alarm", rate_per_1000py]
names(rr) <- pop[group == "alarm", disease]
km_lab <- data.table(
  dz = factor(c("ESRD (kidney)", "Cirrhosis (liver)"),
              levels = levels(km$dz)),
  lab = c(sprintf("per-SD HR %.2f [%.2f–%.2f]\ncrude rate ×%.1f",
                  cox[dz=="ESRD (kidney)", HR], cox[dz=="ESRD (kidney)", lo],
                  cox[dz=="ESRD (kidney)", hi], rr[["ESRD"]]),
          sprintf("per-SD HR %.2f [%.2f–%.2f]\ncrude rate ×%.1f",
                  cox[dz=="Cirrhosis (liver)", HR], cox[dz=="Cirrhosis (liver)", lo],
                  cox[dz=="Cirrhosis (liver)", hi], rr[["cirrhosis"]])))

pE <- ggplot(km, aes(years, cuminc, colour = grp)) +
  geom_step(linewidth = 0.55, direction = "hv") +
  scale_colour_manual(values = c("No alarm" = REF, "Pathway alarm" = RED), name = NULL) +
  geom_text(data = km_lab, aes(x = 0.2, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = 0, vjust = 1.4, size = 2.1, colour = INK, lineheight = 0.95) +
  facet_wrap(~dz, nrow = 1, scales = "free_y") +
  scale_x_continuous(breaks = c(0, 5, 10), expand = expansion(mult = c(0.01, 0.03))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.22)),
                     labels = function(x) paste0(formatC(x, format = "f", digits = 2), "%")) +
  labs(title = "Pathway alarm stratifies 10-year incidence when blood is normal",
       x = "Years from baseline", y = "Cumulative incidence") +
  theme(legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"),
        legend.key.width = unit(5, "mm"),
        legend.key.height = unit(2.4, "mm"))

## ---------- f : per-SD adjusted-HR forest -----------------------------------
fdt <- cox[, .(dz, HR, lo, hi, p)]
fdt[, dz := factor(dz, levels = c("Cirrhosis (liver)", "ESRD (kidney)"))]  # top=ESRD
fdt[, lab := sprintf("%.2f [%.2f–%.2f]", HR, lo, hi)]
fdt[, plab := sprintf("p = %.2f", p)]

pF <- ggplot(fdt, aes(HR, dz)) +
  geom_vline(xintercept = 1, linetype = "22", colour = "#8C8C8C", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.14, linewidth = 0.5, colour = INK) +
  geom_point(size = 2.1, colour = RED) +
  geom_text(aes(x = hi, label = lab), hjust = -0.12, vjust = -0.5, size = 2.2, colour = INK) +
  geom_text(aes(x = hi, label = plab), hjust = -0.12, vjust = 1.5, size = 2.0, colour = "#4D4D4D") +
  scale_x_continuous(trans = "log10", breaks = c(0.9, 1, 1.2, 1.4),
                     limits = c(0.85, 1.95)) +
  labs(title = "Adjusted HR per 1-SD organ score",
       x = "Hazard ratio per SD (95% CI)", y = NULL) +
  theme(panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3))

## ---------- compose ---------------------------------------------------------
top <- (pA | pB) + plot_layout(guides = "collect")
fig <- (top / (pC | pD) / (pE | pF)) +
  plot_layout(heights = c(0.95, 0.92, 1.0)) +
  plot_annotation(
    title = "Virtual proteome flags organ-specific disease risk when standard blood is normal",
    subtitle = "UK Biobank 450k  ·  blood-normal subgroup n = 194,284 (42.6%)  ·  vprot residualised on Age/Sex/BMI; no outcome enters the embedding",
    tag_levels = "a",
    theme = theme(
      plot.title = element_text(size = 9, face = "bold", family = "Arial"),
      plot.subtitle = element_text(size = 6.6, colour = "#4D4D4D", family = "Arial",
                                   margin = margin(b = 3)))
  ) & theme(plot.tag = element_text(size = 9.5, face = "bold", family = "Arial"))

## ---------- export ----------------------------------------------------------
W <- 180; H <- 200  # mm, double-column full-page
save_all <- function(p, stem, w_mm, h_mm, dpi = 600) {
  w <- w_mm / 25.4; h <- h_mm / 25.4
  svglite::svglite(file.path(OUT, paste0(stem, ".svg")), width = w, height = h)
  print(p); dev.off()
  grDevices::cairo_pdf(file.path(OUT, paste0(stem, ".pdf")), width = w, height = h, family = "Arial")
  print(p); dev.off()
  ragg::agg_tiff(file.path(OUT, paste0(stem, ".tiff")), width = w, height = h,
                 units = "in", res = dpi, compression = "lzw")
  print(p); dev.off()
  ragg::agg_png(file.path(OUT, paste0(stem, ".png")), width = w, height = h,
                units = "in", res = 300)
  print(p); dev.off()
}
save_all(fig, "blood_normal_virtual_proteome_figure", W, H)
cat("DONE ->", OUT, "\n")
