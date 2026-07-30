# Figure B — blood-normal mechanism map (45k)


Blood-normal subgroup (45 clinical reference ranges; rate=40.7%, n=18,484). For each vprot_i, residual of OLS `vprot_i ~ Age+Sex+BMI` fit WITHIN the subgroup; residuals embedded by StandardScaler→PCA(50)→UMAP(30,0.1,euclidean,seed=42). Organ scores use RAW vprot. No outcome in fit.

Sex silhouette collapses from raw map 0.06323682516813278 to residual +0.001 (≈0 ⇒ sex axis regressed out).

**Renal / ESRD.** B1: organ-score Spearman ρ vs UMAP-1=-0.31, UMAP-2=-0.54 (graded axis; sex regressed out). B2: organ-score decile incidence/1000 D1=0.00→D10=1.08 (bottom decile=0 events), top-decile OR=2.14, 12 events — per-cell rate map power-limited (cross-cell ρ=+0.13). B3: AUC(score)=0.732, AUC(score+UMAP)=0.766 (Δ+0.034) — 2-D coordinate adds measurable separation over the 1-D score.

**Hepatic / cirrhosis.** B1: organ-score Spearman ρ vs UMAP-1=-0.45, UMAP-2=-0.66 (graded axis; sex regressed out). B2: organ-score decile incidence/1000 D1=0.00→D10=1.62 (bottom decile=0 events), top-decile OR=3.00, 13 events — per-cell rate map power-limited (cross-cell ρ=+0.09). B3: AUC(score)=0.656, AUC(score+UMAP)=0.672 (Δ+0.016) — 2-D coordinate adds measurable separation over the 1-D score.
