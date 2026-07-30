# Figure B — blood-normal mechanism map (450k, organ-set=t2d)


Blood-normal subgroup (45 clinical reference ranges; rate=42.6%, n=194,284). For each vprot_i, residual of OLS `vprot_i ~ Age+Sex+BMI` fit WITHIN the subgroup; residuals embedded by StandardScaler→PCA(50)→UMAP(30,0.1,euclidean,seed=42). Organ panels: metabolic (adipose)=12 vprot. Scores use RAW vprot. No outcome in fit. NOTE: the adipose panel is HPA atlas-based (not selected on T2D) — no circularity; the AUC/decile gradient are honest in-cohort associations.

Sex silhouette collapses from raw map 0.06797569245100021 to residual +0.002 (≈0 ⇒ sex axis regressed out).

**Metabolic (adipose) / T2D.** B1: organ-score Spearman ρ vs UMAP-1=-0.55, UMAP-2=+0.12 (graded axis; sex regressed out). B2: organ-score decile incidence/1000 D1=9.93→D10=53.27 (×5.4), top-decile OR=2.56, 4848 events — per-cell rate map power-limited (cross-cell ρ=-0.02). B3: AUC(score)=0.640, AUC(score+UMAP)=0.703 (Δ+0.063) — 2-D coordinate adds measurable separation over the 1-D score. Score–BMI Spearman=+0.54: the crude gradient is largely an adiposity/BMI proxy — the age/sex/BMI-adjusted HR=0.88 (<1) shows the score adds no T2D risk beyond BMI within blood-normal.
