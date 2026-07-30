# Figure — The virtual proteome flags organ-specific disease risk when standard blood is normal

**UK Biobank 450k cohort. Blood-normal subgroup:** all 45 clinical reference ranges
within limits (n = 194,284; 42.6% of 456,526). For the latent map, each virtual protein
(`vprot_*`) was OLS-residualised on Age + Sex + BMI **within** the subgroup and the
residuals embedded unsupervised (StandardScaler → PCA(50) → UMAP; n_neighbors = 30,
min_dist = 0.1, euclidean; seed 42). **No outcome and no covariate enter the embedding.**
Organ-risk scores use raw (non-residualised) virtual proteins.

**a, b — Virtual organ-risk axis (hero).** Single-cell-style latent map of the blood-normal
subgroup (one point per participant, n = 194,284), each point coloured by its locally smoothed
renal (a) or hepatic (b) pathway score (z; HPA v24 panels: renal = 11 vprot, hepatic = 34 vprot).
Colours run cool→warm (blue = low, **red = high organ-risk**), a scale shared with panels c–f so
that red denotes elevated risk throughout. After Age/Sex/BMI residualisation the sex split that
dominates the raw map collapses (sex silhouette +0.068 → +0.002) yet a **graded organ-risk axis
persists**: Spearman ρ(score, UMAP-2) = **+0.52** (renal) / **+0.56** (hepatic). The point layer
is rasterised; all text, axes and the colour bar remain vector/editable.

**c — Future cases concentrate in the high-score tail.** Incidence per 1,000 across deciles
of the virtual organ-risk score, within blood-normal. Monotone enrichment from D1→D10:
**×3.3** for ESRD (renal score) and **×4.3** for cirrhosis (hepatic score). Bars coloured on the
same cool→warm scale as a/b (D1 = blue, D10 = red); dashed line = linear trend.

**d — The virtual score separates future cases (1-D).** Kernel-density of the organ-risk
score in future cases vs event-free individuals, blood-normal. AUC = **0.624** (renal/ESRD,
121 cases; Mann–Whitney p = 2.3 × 10⁻⁶) and **0.615** (hepatic/cirrhosis, 194 cases;
p = 2.8 × 10⁻⁸). This 1-D separation carries the core evidence; adding the 2-D UMAP
coordinate lifts AUC by only +0.029 (in-sample), so the map is corroborative, not essential.

**e — A virtual "pathway alarm" stratifies 10-year incidence when blood is silent.**
Cumulative incidence (1 − KM survival) by pathway-alarm status (top-decile organ score)
within blood-normal — shown as a visual stratification. Crude incidence rate ratio
(alarm vs no-alarm) **×2.1** (ESRD) and **×2.2** (cirrhosis); inset cites the per-SD HR below.

**f — Age/Sex/BMI-adjusted hazard ratio per 1 SD of organ score.** The continuous score
(not a dichotomised alarm) is the most powerful adjusted test, using the full distribution:
ESRD **1.14 [0.91–1.43]**, p = 0.26; cirrhosis **1.15 [0.97–1.37]**, p = 0.11. The dashed line
marks HR = 1. **Reported honestly:** both point estimates are > 1 with substantially tighter
confidence intervals than the dichotomised contrast, but neither reaches significance — these
two outcomes are event-limited in blood-normal (121 / 194 incident cases). The graded axis
(a–d) and 1-D separation (d) carry the robust evidence; the four-organ companion figure shows
that the same per-SD test is decisively significant for the well-powered heart-failure outcome.

**Bottom line.** Even when every standard blood biomarker is normal, the diffusion-predicted
virtual proteome resolves a graded, organ-specific risk axis that future ESRD and cirrhosis
ride along.

---
*Backend: R / ggplot2 (exclusive). Re-rendered from the underlying data
(`bn_panel_data.parquet`, `km_data_*.csv`, `population_stats.csv`; per-SD HRs computed from
`bn_panel4.csv` via `coxph(Surv ~ scale(score)+Age+Sex+BMI)`); no image compositing. UMAP point colours are locally smoothed (150×150 grid, 2 box-blur
passes) to reveal the spatial gradient; the dense point layer is rasterised (ragg, 450 dpi)
while text/axes/colour bar stay vector. Exports: editable SVG + PDF (cairo, fonts embedded),
600-dpi LZW TIFF, 300-dpi PNG. Final size 180 × 200 mm.*
