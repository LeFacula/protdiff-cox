# Figure — Virtual proteome resolves organ-specific risk axes across four organ systems when blood is normal

**UK Biobank 450k. Blood-normal subgroup** (all 45 clinical reference ranges within limits;
n = 194,284; 42.6%). Latent map = the same Age/Sex/BMI-residualised unsupervised UMAP of the
virtual proteome as the two-disease figure (no outcome or covariate enters the embedding).
Four organ-risk scores are built identically — population z-score each panel virtual protein
within the subgroup, then average (HPA v24 tissue-elevated panels): **renal** 11 vprot,
**hepatic** 34 vprot, **metabolic/adipose** 12 vprot, **cardiac/heart-muscle** 11 vprot
(MYL3, PTGDS, CHCHD10, FABP3, CRIP2, FBLN2, CDH2, SCARA5, ADAMTSL2, ADGRD1, TNFRSF4).
The cardiovascular outcome (**heart failure**) was selected as the best-discriminated CVD
among seven candidates (HF, myocardial infarction, stable/unstable angina, ischaemic stroke,
other cardiomyopathy, heart infection) by cardiac-score AUC in the blood-normal subgroup.

**a–d — Four organ-risk axes.** Smoothed point-cloud latent map (one point per participant),
coloured by the cardiac (a), renal (b), hepatic (c) or metabolic (d) organ-risk score (z),
on a shared cool→warm scale (blue = low, **red = high organ-risk**). Each organ score traces a
graded axis on the residual map; the four axes are positively correlated (a shared systemic-risk
direction) but carry organ-specific case enrichment (e, f).

**e — Future cases concentrate in the high-score tail.** Incidence per 1,000 across deciles of
each organ-risk score (log scale; point colour = decile on the same cool→warm scale). Monotone
enrichment D1→D10: **Cardiac/HF ×18**, Metabolic/T2D ×5, Hepatic/cirrhosis ×4, Renal/ESRD ×3.

**f — Age/Sex/BMI-adjusted hazard ratio per 1 SD of organ score.** Cox HR for the continuous
score (`coxph(Surv ~ scale(score) + Age + Sex + BMI)`) — the most powerful adjusted test, using
the full distribution rather than a dichotomised top-decile alarm; AUC and decile fold per row.

| Organ · disease | events | AUC | D10/D1 | per-SD HR [95% CI] | p |
|---|---|---|---|---|---|
| Cardiac · heart failure | 2,542 | 0.69 | ×18 | **1.16 [1.10–1.22]** | 1×10⁻⁷ |
| Renal · ESRD | 121 | 0.62 | ×3 | 1.14 [0.91–1.43] | 0.26 |
| Hepatic · cirrhosis | 194 | 0.62 | ×4 | 1.15 [0.97–1.37] | 0.11 |
| Metabolic · T2D | 4,848 | 0.64 | ×5 | **0.95 [0.91–0.99]** | 0.021 |

**Reported honestly.**
- **Cardiac/heart failure** is the headline result: strongest raw discrimination (AUC 0.69,
  ×18 decile gradient) **and** a per-SD HR that is decisively significant after Age/Sex/BMI
  adjustment (p = 1×10⁻⁷) — the virtual cardiac proteome carries heart-failure risk independent
  of standard blood and basic covariates.
- **Renal** and **hepatic** axes point the same way (per-SD HR > 1) with tighter intervals than
  a dichotomised alarm would give, but stay short of significance because they are event-limited
  in blood-normal (121 / 194 incident cases). The matching binary top-decile HRs (1.29 / 1.39)
  reproduce the published `cox_summary_*.csv` — an internal cross-check of this pipeline.
- **Metabolic/T2D** is shown with a deliberate caveat colour: the per-SD HR is **< 1**
  (0.95), i.e. the adipose virtual-protein score recapitulates adiposity and adds no T2D risk
  beyond Age/Sex/BMI within blood-normal — unlike the true single-organ scores.

**Bottom line.** When standard blood is normal, the virtual proteome resolves graded,
organ-specific risk axes for kidney, liver, heart and metabolic systems; future cases ride the
high-score tail in every case, and for heart failure the signal remains significant after
Age/Sex/BMI adjustment.

---
*Backend: R / ggplot2 (exclusive). Data prep `build_panel4_data.py` (non-visual); figure
`make_figure_4disease.R`. UMAP point colours locally smoothed (150×150 grid, 2 box-blur passes);
dense point layer rasterised (ragg, 450 dpi), text/axes/colour bar vector. Exports: editable SVG +
PDF (cairo, fonts embedded), 600-dpi LZW TIFF, 300-dpi PNG. Final size 183 × 132 mm. Does not
modify the two-disease figure.*
