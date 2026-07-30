# 450k XGBoost Result Summary

This folder summarizes outputs from:

`/data/home/lfk/lfk/UKB-code/Protdiff-ukb-cox/result/survival-analysis-450k-xgboost`

Run:

```bash
python analysis/analysis-450k/summay_xgboost/summarize_xgboost_results.py
```

Main outputs:

- `all_xgboost_model_rows_450k.csv`: concatenated long-format model rows from each disease summary.
- `per_disease_xgboost_summary_450k.csv`: one row per disease with M1/M2 metrics, deltas, bootstrap Wilcoxon p-values, and BH-FDR q-values.
- `overall_xgboost_significance_450k.csv`: cross-disease summary for C-index, DR@10, DR@20, and standardized HR.
- `category_xgboost_summary_450k.csv`: category-level aggregation using `data/diagnose_summary_v2.csv`.
- `feature_importance_all_450k.csv`: all XGBoost feature-importance rows with disease, category, model, rank, and feature type.
- `feature_importance_top_features_450k.csv`: feature-importance aggregation across diseases by model.
- `skipped_xgboost_outputs_450k.csv`: missing or malformed disease outputs, if any.

Model comparison:

- `M1_XGBoost`: Clinical + Blood.
- `M2_XGBoost`: Clinical + All 300 Virtual Proteins.
- Positive deltas mean `M2_XGBoost - M1_XGBoost`.
