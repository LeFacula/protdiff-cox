# Virtual-protein latent map — 450k cohort


Embedding: StandardScaler -> PCA(50, seed=42) -> UMAP(n_neighbors=30, min_dist=0.1, euclidean, seed=42); **fit on `vprot_*` only** (300 virtual proteins, z-scored).

Display sample N = 150,000 (seeded subsample of 456,526).

Reference ranges: clinical_reference_ranges.csv (clinical + UKB P5–P95). Organ panels: HPA v24 (renal=11 vprot, hepatic=34 vprot).


**Panel a — Age (viridis hexbin).** Smooth gradient along the map; Spearman rho(Age, UMAP-1)=-0.11, rho(Age, UMAP-2)=-0.47 (n=150,000); age tracks a principal axis (stronger on UMAP-2).

**Panel b — Sex (0=Female).** silhouette by sex=+0.07 (PCA50), same-sex kNN fraction=0.97 (0.5=mixed, 1=fully separated): a secondary sex-linked split.

**Panel d — Renal pathway score (magma).** Spearman rho vs UMAP-1=-0.57, UMAP-2=-0.45: a systemic organ-risk axis on the map.

**Panel d — Hepatic pathway score (magma).** Spearman rho vs UMAP-1=-0.48, UMAP-2=-0.59: a systemic organ-risk axis on the map.

**Panel e — Blood-normal subgroup.** rate=42.6% (n=194,284). Blood-normal individuals smear across the whole map and reach the high pathway tail: renal P90=+0.46, hepatic P90=+0.50 (z).

**Panel f — Incident disease in blood-normal.** ESRD: OR(top-decile renal_score)=2.15 [1.37–3.37], age/sex/BMI-adj HR=1.29 [0.79–2.11], p=0.307; cirrhosis: OR(top-decile hepatic_score)=2.29 [1.61–3.25], age/sex/BMI-adj HR=1.39 [0.95–2.03], p=0.0919. Future cases concentrate in the high organ-score territory despite normal blood.
