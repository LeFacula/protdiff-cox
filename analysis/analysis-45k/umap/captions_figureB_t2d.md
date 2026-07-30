# Figure B — blood-normal mechanism map (45k, organ-set=t2d)


Blood-normal subgroup (45 clinical reference ranges; rate=40.7%, n=18,484). For each vprot_i, residual of OLS `vprot_i ~ Age+Sex+BMI` fit WITHIN the subgroup; residuals embedded by StandardScaler→PCA(50)→UMAP(30,0.1,euclidean,seed=42). Organ panels: metabolic (adipose)=12 vprot. Scores use RAW vprot. No outcome in fit. NOTE: the adipose panel is HPA atlas-based (not selected on T2D) — no circularity; the AUC/decile gradient are honest in-cohort associations.

Sex silhouette collapses from raw map 0.06323682516813278 to residual +0.001 (≈0 ⇒ sex axis regressed out).

**Metabolic (adipose) / T2D.** B1: organ-score Spearman ρ vs UMAP-1=-0.58, UMAP-2=-0.46 (graded axis; sex regressed out). B2: organ-score decile incidence/1000 D1=9.73→D10=53.54 (×5.5), top-decile OR=2.60, 464 events — per-cell rate map power-limited (cross-cell ρ=+0.10). B3: AUC(score)=0.645, AUC(score+UMAP)=0.717 (Δ+0.073) — 2-D coordinate adds measurable separation over the 1-D score. Score–BMI Spearman=+0.52.
