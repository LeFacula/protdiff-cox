# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Purpose

This project tests whether **virtual proteins** (proteomics values predicted by a diffusion model from clinical/blood data) improve incident disease prediction over blood biomarkers alone. The core question: can a cheap-to-measure virtual proteome substitute for expensive Olink proteomics in Cox survival models across ~280 UK Biobank diseases?

Three nested models are compared per disease:
- **M0**: Clinical baseline (age, sex, BMI, smoking, alcohol)
- **M1**: M0 + standard blood biomarkers
- **M2**: M0 + stability-selected virtual proteins (`vprot_*` columns)

Performance metrics: bootstrap C-index (1000 iterations), detection rate at fixed FPR (10%/20%), standardized hazard ratio.

## Environment

Conda env: `renv` (Python at `/data/home/lfk/anaconda3/envs/renv/bin/python`)

R packages required: `jsonlite`, `data.table`, `survival`, `caret`, `glmnet`, `ROSE`, `parallel`, `dplyr`, `tibble`, `doParallel`, `foreach`

## Running the Pipeline

**Single disease (450k cohort, production script):**
```bash
Rscript protdiff-cox/epidemiological-analysis-450k/survival_analysis_pipeline-v4.R <disease_code>
# e.g.: Rscript ... survival_analysis_pipeline-v4.R AF
# Optional args: Rscript ... <disease_code> <selection_iter=200> <boot_times=1000>
```

**Batch run across all diseases:**
```bash
python protdiff-cox/epidemiological-analysis-450k/run_survival_batch.py \
  --workers 4 \
  --skip-completed \
  --only AF diabetes_t2   # optional subset
```
The batch runner reads disease codes from `data/diagnose_summary.csv` (`disease_short_name` column), skips diseases whose output files already exist, and writes per-disease logs to `result/survival-analysis-450k-v2/batch-logs/`.

**45k cohort:** Same structure under `protdiff-cox/epidemiological-analysis-45k/` using `baseline_blood_proteomic_wide_45k.csv` and `data/cox_data_45k/`.

**Interactive (single disease):** `protdiff-cox/epidemiological-analysis-450k/pipeline-v1.ipynb` — Python cell prepares merged dataset → R cell via rpy2 runs the full pipeline. Set `TARGET_DISEASE` at the top.

## Data Layout

```
data/
  clinical_data.csv                         # raw: age, sex, BMI
  real_prot.csv                             # raw Olink proteomics
  virtual_prot_simple.csv                   # generated virtual proteins (single sample)
  virtual_prot_average.csv                  # generated virtual proteins (averaged)
  diagnose_summary.csv                      # disease registry: disease_short_name, disease_full_name, ...
  baseline_blood_proteomic_wide/
    baseline_blood_proteomic_wide_450k.csv  # merged wide table: eid + all features
    baseline_columns.txt                    # clinical covariate names (M0 features)
    blood_columns.txt                       # blood biomarker column names
    vprot_columns.txt                       # virtual protein column names (vprot_*)
    proteomic_columns.txt                   # also virtual proteins
    rprot_columns.txt                       # real protein column names
  cox_data_450k/<disease>.csv              # per-disease survival data: eid, time_to_event, status
  cox_data_45k/<disease>.csv
```

## Results Layout

```
result/survival-analysis-450k-v2/<disease>/
  <disease>_summary.csv                    # M0/M1/M2 C-index, DR, HR per disease
  <disease>_boot_vectors.csv               # per-bootstrap C-index for all 3 models
  <disease>_m2_virtual_coefficients.csv    # non-zero coefficients from M2
  <disease>_patient_predictions.csv        # test-set predictions + 10yr risk
  <disease>_virtual_protein_selection.csv  # stability selection stats for all vprot_*
  <disease>_selected_virtual_proteins.txt  # final panel (one vprot per line)
  <disease>_model_performance_differences.csv
analysis/analysis-450k/                    # aggregated summaries + heatmaps
```

## Architecture of the Main R Pipeline (`survival_analysis_pipeline-v4.R`)

The script is self-contained (no `source()` calls in v4). Key flow:

1. **Data loading**: reads column lists from txt files, merges `baseline_blood_proteomic_wide_450k.csv` with the disease's Cox CSV on `eid`, drops incomplete cases.
2. **Adaptive splitting**: 3-way (50/25/25) if `n_cases/4 > 200`, else 2-way (70/30). The "opti" split is used for model fitting; "test" is held out for all evaluation.
3. **Stability selection** (`run_stability_selection`): 200 half-sample LASSO iterations with 10 random noise variables as threshold; selects up to 20 virtual proteins beating the noise threshold.
4. **Model fitting** (`coxnet.optim.fixed.r`): ridge Cox (`alpha=0`) via `cv.glmnet`; clinical vars have `penalty.factor=0` (always kept).
5. **Bootstrap evaluation**: 1000 bootstrap samples of the test set; C-index computed per sample.
6. **Output**: 7 CSVs per disease written to `result/survival-analysis-450k-v2/<disease>/`.

Parallelism: `doParallel`/`foreach` for bootstrap and stability selection loops. Cores = `detectCores() - 60` (reserves 60 for system stability on a shared HPC node).

## Project Root Detection

Both R and Python scripts locate the project root by walking up from `cwd` until `ReadME.md` is found. All data/result paths are constructed relative to that root — always run scripts from within the repo tree.

## Legacy Scripts (`02_inc_dz_prediction/`)

These are earlier ML pipeline scripts (logistic LASSO, not Cox) from a different UKB proteomics consortium analysis. They use hardcoded paths to `/home/uk_biobank/` and are not runnable in the current environment. Ignore for new work.
