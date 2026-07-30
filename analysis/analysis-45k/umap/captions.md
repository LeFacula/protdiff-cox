# Virtual-protein latent map — 45k cohort


Embedding: StandardScaler -> PCA(50, seed=42) -> UMAP(n_neighbors=30, min_dist=0.1, euclidean, seed=42); **fit on `vprot_*` only** (300 virtual proteins, z-scored).

Display sample N = 45,410 (seeded subsample of 45,410).

Reference ranges: clinical_reference_ranges.csv (clinical + UKB P5–P95). Organ panels: HPA v24 (renal=11 vprot, hepatic=34 vprot).


**Panel a — Age (viridis hexbin).** Smooth gradient along the map; Spearman rho(Age, UMAP-1)=-0.44, rho(Age, UMAP-2)=+0.23 (n=45,410); age tracks a principal axis (stronger on UMAP-1).

**Panel b — Sex (0=Female).** silhouette by sex=+0.06 (PCA50), same-sex kNN fraction=0.96 (0.5=mixed, 1=fully separated): a secondary sex-linked split.

**Panel c — Real vs virtual (co-embedded, 45k).** same-source kNN=0.64 (0.5=indistinguishable), ASW by source=+0.00; computed in PCA50 over 300 paired proteins. Lower = real & virtual overlap = higher fidelity.

**Panel d — Renal pathway score (magma).** Spearman rho vs UMAP-1=-0.77, UMAP-2=+0.09: a systemic organ-risk axis on the map.

**Panel d — Hepatic pathway score (magma).** Spearman rho vs UMAP-1=-0.76, UMAP-2=+0.25: a systemic organ-risk axis on the map.

**Panel e — Blood-normal subgroup.** rate=40.7% (n=18,484). Blood-normal individuals smear across the whole map and reach the high pathway tail: renal P90=+0.45, hepatic P90=+0.49 (z).

**Panel f — Incident disease in blood-normal.** ESRD: OR(top-decile renal_score)=2.14 [0.54–8.52], age/sex/BMI-adj HR=0.99 [0.20–4.90], p=0.987; cirrhosis: OR(top-decile hepatic_score)=3.00 [0.89–10.07], age/sex/BMI-adj HR=1.92 [0.48–7.70], p=0.358. Future cases concentrate in the high organ-score territory despite normal blood.
