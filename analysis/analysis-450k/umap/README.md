# Virtual-protein latent map (UMAP) — 450k cohort

Unsupervised UMAP of the predicted ("virtual") proteome, with clinical/risk
variables painted on **after** embedding. Implements
`protdiff_latent_map_plotting_instruction.md`.

## Run
```bash
/data/home/lfk/anaconda3/envs/renv/bin/python umap_latent_map.py --cohort 450k
# optional: --fit-n 100000 --display-n 150000 --force   (--force rebuilds the embedding)
```
Re-running reuses the cached embedding (`artifacts/umap_coords.parquet`,
`reducer.pkl`) and just redraws — fully one-command reproducible (`SEED=42`).

## The hard rule (red line)
The map is **fit on `vprot_*` only** (300 virtual proteins, z-scored):
`StandardScaler → PCA(50) → UMAP(n_neighbors=30, min_dist=0.1, euclidean)`,
fit on a seeded 100k subsample, then `.transform()` applied to a seeded
150k display sample. **No covariate (Age / Sex / blood-normal / organ score /
outcome) ever enters the fit** — they are overlays only.

## Inputs
- `data/baseline_blood_proteomic_wide/baseline_blood_proteomic_wide_450k.csv`
- Reference ranges: `../blood_normal_pathway_alarm/output/clinical_reference_ranges.csv`
  (clinical standards + UKB P5–P95 fallback; `blood_Fasting_time` excluded).
- Organ panels (HPA v24, **not placeholders**): `renal_panel.txt` (11 vprot),
  `hepatic_panel.txt` (34 vprot), derived from `organ_top_proteins.csv`.
- Outcomes: `data/cox_data_450k/{ESRD,cirrhosis,diabetes_t2}.csv` (`eid,time_to_event,status`).

## Outputs
- `figures/panel{1,2,4,5,6}_*.{pdf,png}` + `summary_2x3.{pdf,png}` (300 dpi).
  Panel ③ (real-vs-virtual fidelity) is **45k-only** — a labelled placeholder
  is shown in the summary here.
- `artifacts/`: `umap_coords.parquet`, `reducer.pkl`, `panel_data.parquet`,
  `blood_normal.parquet`, `organ_scores.parquet`, `panel_stats.json`, `stats_log.txt`.
- `captions.md`: per-panel figure legends with all statistics.

## Self-check (instruction §5) — all pass
- **No covariate in the UMAP fit** — fit on `vprot_*` only. ✔
- **blood-normal rate ≈ 0.42** — **42.6%** (194,284 / 456,526), matches the
  project's blood_normal_pathway_alarm value. ✔
- **Panel ① age gradient significant** — Spearman ρ(Age, UMAP-2) = −0.47
  (ρ vs UMAP-1 = −0.11), n=150,000. ✔
- **organ_score = HPA panel, not placeholder** — HPA v24 renal (11) / hepatic (34). ✔
- **Panel ⑥ OR + adjusted HR computed and in caption** —
  ESRD: OR(top-decile renal) = 2.15 [1.37–3.37], age/sex/BMI-adj HR = 1.29
  [0.79–2.11] (p=0.31); cirrhosis: OR = 2.29 [1.61–3.25], adj HR = 1.39
  [0.95–2.03] (p=0.09). The HRs reproduce the project's `population_stats.csv`
  (1.29 / 1.36) — independent cross-check. ✔
- **Seeds fixed, artifacts on disk, one-command reproducible** — `SEED=42`. ✔

## Notes
- PCA50 retains 89.1% of vprot variance.
- T2D (`diabetes_t2`) has no HPA organ panel, so it is shown as a faint context
  layer in Panel ⑥ with **descriptive** counts only (4,848 future cases among
  blood-normal); no organ-score OR/HR is claimed for it (logged explicitly).
- Mixing/separation statistics (silhouette, kNN) are computed in **PCA50**
  (the space UMAP saw), not in the 2-D embedding.

---

# Figure B — blood-normal mechanism map (residualised)

`figureB_mechanism.py --cohort 450k` (reuses `umap_latent_map.py`). Artifacts:
`bn_umap_coords.parquet`, `bn_reducer.pkl`, `bn_panel_data.parquet`,
`figureB_stats.json`, `figureB_stats_log.txt`; figures `figureB_panel{1,2,3}_{renal,hepatic}.*`
+ `figureB_summary_2x3.*`; legends in `captions_figureB.md`.

**Question.** When blood biomarkers are silent (blood-normal subgroup), does the
virtual proteome still encode disease risk — as a *graded* axis rather than the
sex/age split that dominates the raw map?

**Method.** Within the blood-normal subgroup (45 clinical reference ranges;
42.6%, n=194,284 — the same definition as `blood_normal_pathway_alarm`; per the
user this is the canonical subgroup, **not** aligned to a 22.7% target), each
`vprot_i` is OLS-residualised on `Age+Sex+BMI` (removes 28.7% of vprot variance);
the residuals are embedded unsupervised (StandardScaler→PCA50→UMAP, seed 42).
Organ scores use **raw** vprot. No outcome enters the fit.

**Self-check (B.4).**
- Blood-normal aligned with the main blood-normal module (42.6%). ✔
- **Sex regressed out:** sex silhouette collapses **+0.068 → +0.002** on the residual map. ✔
- **Risk axis survives:** organ-score Spearman ρ vs UMAP-2 = **+0.52** (renal) / **+0.56** (hepatic). ✔
- **Incident overlap / power:** organ-score decile incidence /1000 — ESRD **0.36→1.18 (×3.3)**,
  cirrhosis **0.46→2.01 (×4.3)**; top-decile OR = 2.15 [1.37–3.37] (ESRD) / 2.29 [1.61–3.25]
  (cirrhosis); adj. HR 1.29 / 1.39. The **per-cell** rate map is power-limited
  (121/194 events in 194k → cross-cell ρ≈0), so B2 shows the organ-risk field +
  future-case density contours + the well-powered **decile gradient** instead. ✔ (noted)
- **B3 can stand alone (decides 2-D fate):** organ score separates future cases
  (ESRD AUC **0.624**, MWU p=2.3e-6; cirrhosis AUC **0.615**, p=2.8e-8); adding the
  2-D UMAP coordinate lifts AUC by only **+0.029** (in-sample). So the **1-D control
  (B3) + decile gradient carry the evidence; the 2-D residual map is corroborative**,
  not essential — reported honestly rather than oversold. ✔
- Residualisation fit only within blood-normal; embedding never saw any outcome. ✔

**Bottom line.** A graded organ-risk axis in the virtual proteome persists after
Age/Sex/BMI are removed and is enriched for future ESRD/cirrhosis even in
blood-normal individuals — but the signal is best shown in 1-D (decile gradient /
score distribution); the 2-D map adds little beyond it.

---

# Figure B (T2D) — blood-normal metabolic mechanism map

`figureB_mechanism.py --cohort 450k --organ-set t2d`. T2D has no single-tissue HPA
organ, so the metabolic axis = **HPA Adipose panel (12 vprot:** FABP4, CFD, LPL,
ADIPOQ, GPD1, CCN5, ADM, ANGPTL4, CPM, CLMP, INHBB, EDN1 — `adipose_panel.txt`).
Atlas-based, **not** selected on the T2D outcome → no circularity. Same residualised
blood-normal embedding as the renal/hepatic Figure B (reuses the cached
`bn_reducer.pkl`). Outputs: `figureB_panel{1,2,3}_metabolic.*`,
`figureB_summary_T2D.*`, `captions_figureB_t2d.md`, `artifacts/figureB_stats_t2d.json`,
`bn_panel_data_t2d.parquet`, `figureB_stats_log_t2d.txt`.

**Findings (450k; 4,848 future T2D in blood-normal — well-powered).**
- Sex regressed out: residual-map sex silhouette **+0.002** (same embedding as renal/hepatic). ✔
- **Strong crude metabolic-risk axis:** adipose score forms a graded gradient
  (Spearman ρ vs UMAP-1 = −0.55); decile incidence **9.93 → 53.27 /1000 (×5.4)**;
  top-decile **OR = 2.56 [2.39–2.75]**; B3 **AUC = 0.640**, and the 2-D residual map
  adds **+0.063** (AUC 0.703) — more than ESRD/cirrhosis added (+0.029). MWU p=4.6e-245.
- **HONEST CAVEAT — it's largely an adiposity/BMI proxy.** Score–BMI Spearman = **+0.54**
  (mean BMI rises 23.8 → 32.4 across deciles); within BMI strata the gradient mostly
  attenuates (e.g. flat in BMI 25–30). Accordingly the age/sex/BMI-**adjusted HR = 0.88
  [0.81–0.96]** (<1): **the adipose virtual-protein score recapitulates adiposity and
  adds no T2D risk beyond BMI within blood-normal** — unlike the renal/hepatic organ
  scores, whose adjusted HRs stayed >1. The figure shows both OR (crude) and adj. HR so
  this is visible, and the caption states it explicitly.

**Bottom line.** The virtual adipose proteome traces a strong, reproducible metabolic
axis that future T2D ride along — but for T2D that axis is essentially an adiposity
read-out (BMI-mediated), not an orthogonal proteomic risk signal. Reported as such, not
oversold.
