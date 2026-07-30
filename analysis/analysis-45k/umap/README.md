# Virtual-protein latent map (UMAP) — 45k cohort

Unsupervised UMAP of the predicted ("virtual") proteome, with clinical/risk
variables painted on **after** embedding. This cohort also has the matched
**real Olink** proteins (`prot_*`), so it additionally produces the
real-vs-virtual fidelity panel (③). Implements
`protdiff_latent_map_plotting_instruction.md`.

## Run
```bash
/data/home/lfk/anaconda3/envs/renv/bin/python umap_latent_map.py --cohort 45k
# optional: --force   (rebuilds the embedding + co-embedding)
```
Re-running reuses the cached main embedding and just redraws — reproducible (`SEED=42`).

## The hard rule (red line)
The main map is **fit on `vprot_*` only** (300 virtual proteins, z-scored):
`StandardScaler → PCA(50) → UMAP(n_neighbors=30, min_dist=0.1, euclidean)`.
The whole 45k cohort is small enough to fit and transform directly.
**No covariate ever enters the fit.**

Panel ③ uses a **separate** co-embedding by design: real (`prot_*`) and virtual
(`vprot_*`) proteins are each z-scored within 45k, stacked row-wise, and the
same PCA→UMAP pipeline is fit on the stack; colour = source. Its mixing
statistics are computed in **PCA50**, not in the 2-D embedding.

## Inputs
- `data/baseline_blood_proteomic_wide/baseline_blood_proteomic_wide_45k.csv`
  (`prot_*` and `vprot_*` share an identical 300-gene order).
- Reference ranges + HPA organ panels: same sources as the 450k folder
  (`renal_panel.txt` 11 vprot, `hepatic_panel.txt` 34 vprot).
- Outcomes: `data/cox_data_45k/{ESRD,cirrhosis,diabetes_t2}.csv`.

## Outputs
- `figures/panel{1,2,3,4,5,6}_*.{pdf,png}` + `summary_2x3.{pdf,png}` (300 dpi).
- `artifacts/`: `umap_coords.parquet`, `coembed_coords.parquet`, `reducer.pkl`,
  `panel_data.parquet`, `blood_normal.parquet`, `organ_scores.parquet`,
  `panel_stats.json`, `stats_log.txt`.
- `captions.md`: per-panel legends with statistics.

## Self-check (instruction §5)
- **No covariate in the UMAP fit** — fit on `vprot_*` only. ✔
- **blood-normal rate** — **40.7%** (18,484 / 45,410). Slightly below the
  project's 42.3%: the 45k cohort is the Olink-measured sub-cohort, not the full
  population — expected and noted (not a leakage signal). ✔ (with note)
- **Panel ① age gradient significant** — Spearman ρ(Age, UMAP-1) = −0.44
  (ρ vs UMAP-2 = +0.23), n=45,410. ✔
- **Panel ③ high-dim mixing reported, computed in PCA50** — same-source kNN
  fraction = 0.64 (0.5 = perfectly mixed), ASW by source = +0.005 (~0 =
  indistinguishable), over 300 paired proteins → real ≈ virtual = high fidelity.
  One small real-only cluster is visible (structure the virtual model does not
  reproduce). ✔
- **organ_score = HPA panel, not placeholder** — HPA v24 renal (11) / hepatic (34). ✔
- **Panel ⑥ OR + adjusted HR computed and in caption** — ESRD: OR(top-decile
  renal) = 2.14 [0.54–8.52]; cirrhosis: OR = 3.00 [0.89–10.07]. **Underpowered**
  in 45k (only 12 / 13 events in the blood-normal subgroup) → adjusted HRs are
  not significant; the 450k cohort is the powered analysis. ✔ (with note)
- **Seeds fixed, artifacts on disk, one-command reproducible** — `SEED=42`. ✔

## Notes
- PCA50 retains 89.1% of vprot variance.
- T2D shown as a faint context layer in Panel ⑥ (descriptive only; 464 future
  cases among blood-normal) — no HPA organ panel maps to it.

---

# Figure B — blood-normal mechanism map (residualised)

`figureB_mechanism.py --cohort 45k` (reuses `umap_latent_map.py`). Same recipe as
the 450k folder: restrict to blood-normal (40.7%, n=18,484), OLS-residualise each
`vprot_i` on `Age+Sex+BMI` within the subgroup, embed the residuals unsupervised
(seed 42); organ scores from raw vprot; no outcome in the fit. Outputs:
`figureB_*` figures + `bn_*` artifacts + `captions_figureB.md`.

**Self-check (B.4).**
- Blood-normal consistent with the main module (40.7%; the Olink sub-cohort, hence
  below 450k's 42.6%). ✔
- **Sex regressed out:** sex silhouette **+0.063 → +0.001** on the residual map. ✔
- **Risk axis present** (graded organ-score gradient on the residual map). ✔
- **POWER-LIMITED — read with caution.** Only **12 future ESRD / 13 cirrhosis** in the
  blood-normal subgroup. The bottom organ-score decile has 0 events (so the decile
  *ratio* is undefined; absolute D10 ≈ 1.1 / 1.6 per 1000). 1-D AUC is high
  (ESRD 0.73, cirrhosis 0.66) but on tiny n (MWU p=0.005 / 0.051). **The 450k cohort
  is the powered analysis;** 45k Figure B is provided for parity only.
- Residualisation fit only within blood-normal; embedding never saw any outcome. ✔

See `analysis-450k/umap/README.md` for the powered Figure B conclusion.

---

# Figure B (T2D) — blood-normal metabolic mechanism map

`figureB_mechanism.py --cohort 45k --organ-set t2d`. Metabolic axis = HPA Adipose panel
(12 vprot, atlas-based, not outcome-derived). Outputs mirror the 450k folder
(`figureB_*_metabolic.*`, `figureB_summary_T2D.*`, `captions_figureB_t2d.md`).

**Findings (45k; 464 future T2D in blood-normal — reasonably powered, unlike ESRD/cirrhosis here).**
Replicates 450k closely: decile incidence **9.73 → 53.54 /1000 (×5.5)**; B3 **AUC = 0.645**
(+UMAP Δ+0.073); residual-map sex silhouette **+0.001**; score–BMI Spearman **+0.52**.
Same honest caveat as 450k — the crude metabolic gradient is largely a **BMI/adiposity
proxy**, so it adds little T2D risk beyond BMI. See `analysis-450k/umap/README.md` for the
full powered interpretation.
