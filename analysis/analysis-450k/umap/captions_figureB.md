# Figure B — blood-normal mechanism map (450k)


Blood-normal subgroup (45 clinical reference ranges; rate=42.6%, n=194,284). For each vprot_i, residual of OLS `vprot_i ~ Age+Sex+BMI` fit WITHIN the subgroup; residuals embedded by StandardScaler→PCA(50)→UMAP(30,0.1,euclidean,seed=42). Organ scores use RAW vprot. No outcome in fit.

Sex silhouette collapses from raw map 0.06797569245100021 to residual +0.002 (≈0 ⇒ sex axis regressed out).

**Renal / ESRD.** B1: organ-score Spearman ρ vs UMAP-1=-0.39, UMAP-2=+0.52 (graded axis; sex regressed out). B2: organ-score decile incidence/1000 D1=0.36→D10=1.18 (×3.3), top-decile OR=2.15, 121 events — per-cell rate map power-limited (cross-cell ρ=+0.00). B3: AUC(score)=0.624, AUC(score+UMAP)=0.653 (Δ+0.029) — 2-D coordinate adds measurable separation over the 1-D score.

**Hepatic / cirrhosis.** B1: organ-score Spearman ρ vs UMAP-1=-0.53, UMAP-2=+0.56 (graded axis; sex regressed out). B2: organ-score decile incidence/1000 D1=0.46→D10=2.01 (×4.3), top-decile OR=2.29, 194 events — per-cell rate map power-limited (cross-cell ρ=+0.05). B3: AUC(score)=0.615, AUC(score+UMAP)=0.644 (Δ+0.029) — 2-D coordinate adds measurable separation over the 1-D score.
