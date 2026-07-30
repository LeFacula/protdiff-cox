#!/usr/bin/env python3
"""
Summarize 450k XGBoost survival-analysis results.

Inputs are expected under:
  result/survival-analysis-450k-xgboost/<disease>/

Main outputs are written to this script's directory by default.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


PROJECT_ROOT = Path("/data/home/lfk/lfk/UKB-code/Protdiff-ukb-cox")
DEFAULT_RESULT_DIR = PROJECT_ROOT / "result" / "survival-analysis-450k-xgboost"
DEFAULT_DIAGNOSE_FILE = PROJECT_ROOT / "data" / "diagnose_summary_v2.csv"
DEFAULT_OUT_DIR = PROJECT_ROOT / "analysis" / "analysis-450k" / "summay_xgboost"

MODEL_ORDER = ["M1_XGBoost", "M2_XGBoost"]
MODEL_LABELS = {
    "M1_XGBoost": "Clinical + Blood",
    "M2_XGBoost": "Clinical + All 300 Virtual Proteins",
}

SUMMARY_COLUMNS = [
    "N_Features",
    "Best_Nrounds",
    "Mean_C_index",
    "CI_Lower",
    "CI_Upper",
    "DR_at_FPR10",
    "DR10_FPR_Achieved",
    "DR_at_FPR20",
    "DR20_FPR_Achieved",
    "Std_HR",
    "Std_HR_CI_Lower",
    "Std_HR_CI_Upper",
    "Std_HR_P",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Aggregate 450k XGBoost disease-prediction experiment outputs."
    )
    parser.add_argument("--result-dir", type=Path, default=DEFAULT_RESULT_DIR)
    parser.add_argument("--diagnose-file", type=Path, default=DEFAULT_DIAGNOSE_FILE)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument(
        "--include-prediction-counts",
        action="store_true",
        help="Read each large prediction CSV to add N_prediction_rows and N_events.",
    )
    return parser.parse_args()


def feature_type(feature: str) -> str:
    if feature.startswith("vprot_"):
        return "virtual_protein"
    if feature.startswith("blood_"):
        return "blood"
    if feature.startswith("prot_"):
        return "real_protein"
    return "clinical_or_other"


def load_registry(diagnose_file: Path) -> tuple[dict[str, str], dict[str, str]]:
    diag = pd.read_csv(diagnose_file)
    category_map = dict(zip(diag["disease_short_name"], diag["category"]))
    full_name_map = dict(zip(diag["disease_short_name"], diag["disease_full_name"]))
    return category_map, full_name_map


def paired_wilcoxon_greater(
    left: np.ndarray, right: np.ndarray
) -> tuple[float, float, int]:
    left = np.asarray(left, dtype=float)
    right = np.asarray(right, dtype=float)
    valid = np.isfinite(left) & np.isfinite(right)
    left = left[valid]
    right = right[valid]
    n = min(len(left), len(right))
    if n < 10:
        return np.nan, np.nan, n
    left = left[:n]
    right = right[:n]
    try:
        p_greater = stats.wilcoxon(left, right, alternative="greater").pvalue
        p_twosided = stats.wilcoxon(left, right, alternative="two-sided").pvalue
    except Exception:
        p_greater = np.nan
        p_twosided = np.nan
    return p_greater, p_twosided, n


def read_prediction_counts(prediction_file: Path) -> dict[str, float]:
    if not prediction_file.exists():
        return {"N_prediction_rows": np.nan, "N_events": np.nan}
    pred = pd.read_csv(prediction_file, usecols=["True_Status"])
    return {
        "N_prediction_rows": len(pred),
        "N_events": int(pred["True_Status"].sum()),
    }


def collect_results(
    result_dir: Path,
    category_map: dict[str, str],
    full_name_map: dict[str, str],
    include_prediction_counts: bool,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    long_rows: list[pd.DataFrame] = []
    per_disease_rows: list[dict[str, object]] = []
    feature_rows: list[pd.DataFrame] = []
    skipped_rows: list[dict[str, str]] = []

    for disease_dir in sorted(result_dir.iterdir()):
        if not disease_dir.is_dir() or disease_dir.name == "batch-logs":
            continue

        disease = disease_dir.name
        summary_file = disease_dir / f"{disease}_xgboost_summary.csv"
        boot_file = disease_dir / f"{disease}_xgboost_boot_vectors.csv"
        prediction_file = disease_dir / f"{disease}_xgboost_predictions.csv"

        if not summary_file.exists():
            skipped_rows.append({"Disease": disease, "Reason": "missing summary"})
            continue
        if not boot_file.exists():
            skipped_rows.append({"Disease": disease, "Reason": "missing boot vectors"})
            continue

        try:
            summary = pd.read_csv(summary_file)
            boot = pd.read_csv(boot_file)
        except Exception as exc:
            skipped_rows.append({"Disease": disease, "Reason": f"read error: {exc}"})
            continue

        if not set(MODEL_ORDER).issubset(set(summary["Model"])):
            skipped_rows.append({"Disease": disease, "Reason": "missing required models"})
            continue

        required_boot = {"M1_XGBoost_C_index", "M2_XGBoost_C_index"}
        if not required_boot.issubset(set(boot.columns)):
            skipped_rows.append({"Disease": disease, "Reason": "missing boot C-index columns"})
            continue

        summary = summary.copy()
        summary["Disease_Full"] = summary["Disease"].map(full_name_map)
        summary["Category"] = summary["Disease"].map(category_map).fillna("Other")
        long_rows.append(summary)

        wide = summary.set_index("Model")
        row: dict[str, object] = {
            "Disease": disease,
            "Disease_Full": full_name_map.get(disease),
            "Category": category_map.get(disease, "Other"),
        }
        for model in MODEL_ORDER:
            for column in SUMMARY_COLUMNS:
                if column in wide.columns:
                    row[f"{model}_{column}"] = wide.loc[model, column]

        m1_boot = boot["M1_XGBoost_C_index"].to_numpy()
        m2_boot = boot["M2_XGBoost_C_index"].to_numpy()
        p_cindex_greater, p_cindex_twosided, n_boot = paired_wilcoxon_greater(
            m2_boot, m1_boot
        )
        row.update(
            {
                "Delta_Cindex_M2_minus_M1": np.nanmean(m2_boot) - np.nanmean(m1_boot),
                "P_Cindex_M2_greater_M1": p_cindex_greater,
                "P_Cindex_M2_vs_M1_2sided": p_cindex_twosided,
                "N_boot": n_boot,
            }
        )

        for metric in ["Mean_C_index", "DR_at_FPR10", "DR_at_FPR20", "Std_HR"]:
            row[f"Delta_{metric}_M2_minus_M1"] = (
                wide.loc["M2_XGBoost", metric] - wide.loc["M1_XGBoost", metric]
            )

        if include_prediction_counts:
            row.update(read_prediction_counts(prediction_file))

        per_disease_rows.append(row)

        for model_tag in ["m1", "m2"]:
            importance_file = disease_dir / f"{disease}_{model_tag}_xgboost_feature_importance.csv"
            if not importance_file.exists():
                continue
            try:
                importance = pd.read_csv(importance_file)
            except Exception as exc:
                skipped_rows.append(
                    {
                        "Disease": disease,
                        "Reason": f"feature importance read error ({model_tag}): {exc}",
                    }
                )
                continue
            model_name = "M1_XGBoost" if model_tag == "m1" else "M2_XGBoost"
            importance = importance.copy()
            importance.insert(0, "Disease", disease)
            importance.insert(1, "Disease_Full", full_name_map.get(disease))
            importance.insert(2, "Category", category_map.get(disease, "Other"))
            importance.insert(3, "Model", model_name)
            importance["Rank_By_Gain"] = (
                importance["Gain"].rank(method="first", ascending=False).astype(int)
            )
            importance["Feature_Type"] = importance["Feature"].map(feature_type)
            feature_rows.append(importance)

    all_model_rows = (
        pd.concat(long_rows, ignore_index=True) if long_rows else pd.DataFrame()
    )
    per_disease = pd.DataFrame(per_disease_rows)
    feature_importance = (
        pd.concat(feature_rows, ignore_index=True) if feature_rows else pd.DataFrame()
    )
    skipped = pd.DataFrame(skipped_rows, columns=["Disease", "Reason"])

    return all_model_rows, per_disease, feature_importance, skipped


def add_multiple_testing(per_disease: pd.DataFrame) -> pd.DataFrame:
    per_disease = per_disease.copy()
    valid = per_disease["P_Cindex_M2_greater_M1"].notna()
    per_disease["Q_Cindex_M2_greater_M1_BH"] = np.nan
    per_disease["Q_Cindex_M2_vs_M1_2sided_BH"] = np.nan
    if valid.any():
        per_disease.loc[valid, "Q_Cindex_M2_greater_M1_BH"] = multipletests(
            per_disease.loc[valid, "P_Cindex_M2_greater_M1"], method="fdr_bh"
        )[1]
        per_disease.loc[valid, "Q_Cindex_M2_vs_M1_2sided_BH"] = multipletests(
            per_disease.loc[valid, "P_Cindex_M2_vs_M1_2sided"], method="fdr_bh"
        )[1]

    per_disease["Sig_Cindex_M2_greater_M1_q05"] = (
        per_disease["Q_Cindex_M2_greater_M1_BH"] < 0.05
    )
    per_disease["Sig_Cindex_M2_greater_M1_q10"] = (
        per_disease["Q_Cindex_M2_greater_M1_BH"] < 0.10
    )
    return per_disease


def summarize_overall(per_disease: pd.DataFrame) -> pd.DataFrame:
    rows = []
    metrics = [
        ("C-index", "Delta_Mean_C_index_M2_minus_M1", "M2 higher is better"),
        ("DR@FPR10", "Delta_DR_at_FPR10_M2_minus_M1", "M2 higher is better"),
        ("DR@FPR20", "Delta_DR_at_FPR20_M2_minus_M1", "M2 higher is better"),
        ("Std HR", "Delta_Std_HR_M2_minus_M1", "M2 higher is better"),
    ]
    for label, delta_col, direction in metrics:
        delta = per_disease[delta_col].dropna()
        if len(delta) >= 5:
            try:
                p_greater = stats.wilcoxon(delta, alternative="greater").pvalue
                p_twosided = stats.wilcoxon(delta, alternative="two-sided").pvalue
            except Exception:
                p_greater = np.nan
                p_twosided = np.nan
            try:
                binom_p = stats.binomtest(
                    int((delta > 0).sum()), n=len(delta), p=0.5, alternative="greater"
                ).pvalue
            except Exception:
                binom_p = np.nan
        else:
            p_greater = np.nan
            p_twosided = np.nan
            binom_p = np.nan
        rows.append(
            {
                "Metric": label,
                "Direction": direction,
                "N_diseases": len(delta),
                "N_M2_better": int((delta > 0).sum()),
                "Pct_M2_better": 100 * (delta > 0).mean() if len(delta) else np.nan,
                "Median_Delta_M2_minus_M1": delta.median() if len(delta) else np.nan,
                "Mean_Delta_M2_minus_M1": delta.mean() if len(delta) else np.nan,
                "Wilcoxon_P_greater": p_greater,
                "Wilcoxon_P_twosided": p_twosided,
                "Binomial_P_greater": binom_p,
            }
        )
    return pd.DataFrame(rows)


def summarize_categories(per_disease: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for category, group in per_disease.groupby("Category", dropna=False):
        delta_cindex = group["Delta_Mean_C_index_M2_minus_M1"].dropna()
        delta_dr10 = group["Delta_DR_at_FPR10_M2_minus_M1"].dropna()
        delta_dr20 = group["Delta_DR_at_FPR20_M2_minus_M1"].dropna()
        delta_hr = group["Delta_Std_HR_M2_minus_M1"].dropna()
        rows.append(
            {
                "Category": category,
                "N_diseases": len(group),
                "N_M2_better_Cindex": int((delta_cindex > 0).sum()),
                "Pct_M2_better_Cindex": 100 * (delta_cindex > 0).mean()
                if len(delta_cindex)
                else np.nan,
                "Median_Delta_Cindex_M2_minus_M1": delta_cindex.median()
                if len(delta_cindex)
                else np.nan,
                "N_sig_Cindex_q05": int(group["Sig_Cindex_M2_greater_M1_q05"].sum()),
                "N_M2_better_DR10": int((delta_dr10 > 0).sum()),
                "Median_Delta_DR10_M2_minus_M1": delta_dr10.median()
                if len(delta_dr10)
                else np.nan,
                "N_M2_better_DR20": int((delta_dr20 > 0).sum()),
                "Median_Delta_DR20_M2_minus_M1": delta_dr20.median()
                if len(delta_dr20)
                else np.nan,
                "N_M2_better_HR": int((delta_hr > 0).sum()),
                "Median_Delta_HR_M2_minus_M1": delta_hr.median()
                if len(delta_hr)
                else np.nan,
            }
        )
    return pd.DataFrame(rows).sort_values(
        ["Pct_M2_better_Cindex", "N_diseases"], ascending=[False, False]
    )


def summarize_feature_importance(feature_importance: pd.DataFrame) -> pd.DataFrame:
    if feature_importance.empty:
        return pd.DataFrame()

    grouped = (
        feature_importance.groupby(["Model", "Feature", "Feature_Type"], as_index=False)
        .agg(
            N_diseases=("Disease", "nunique"),
            Mean_Gain=("Gain", "mean"),
            Median_Gain=("Gain", "median"),
            Sum_Gain=("Gain", "sum"),
            Mean_Cover=("Cover", "mean"),
            Mean_Frequency=("Frequency", "mean"),
            Median_Rank_By_Gain=("Rank_By_Gain", "median"),
        )
        .sort_values(["Model", "Sum_Gain"], ascending=[True, False])
    )
    grouped["Overall_Rank_By_Sum_Gain"] = (
        grouped.groupby("Model")["Sum_Gain"]
        .rank(method="first", ascending=False)
        .astype(int)
    )
    return grouped


def main() -> None:
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    category_map, full_name_map = load_registry(args.diagnose_file)
    all_model_rows, per_disease, feature_importance, skipped = collect_results(
        args.result_dir,
        category_map,
        full_name_map,
        args.include_prediction_counts,
    )

    per_disease = add_multiple_testing(per_disease)
    overall = summarize_overall(per_disease)
    category_summary = summarize_categories(per_disease)
    top_features = summarize_feature_importance(feature_importance)

    outputs = {
        "all_xgboost_model_rows_450k.csv": all_model_rows,
        "per_disease_xgboost_summary_450k.csv": per_disease,
        "overall_xgboost_significance_450k.csv": overall,
        "category_xgboost_summary_450k.csv": category_summary,
        "feature_importance_all_450k.csv": feature_importance,
        "feature_importance_top_features_450k.csv": top_features,
        "skipped_xgboost_outputs_450k.csv": skipped,
    }
    for filename, dataframe in outputs.items():
        dataframe.to_csv(args.out_dir / filename, index=False)

    n_diseases = len(per_disease)
    n_m2_better = int((per_disease["Delta_Mean_C_index_M2_minus_M1"] > 0).sum())
    n_sig_q05 = int(per_disease["Sig_Cindex_M2_greater_M1_q05"].sum())
    median_delta = per_disease["Delta_Mean_C_index_M2_minus_M1"].median()

    print(f"Result dir: {args.result_dir}")
    print(f"Output dir: {args.out_dir}")
    print(f"Diseases summarized: {n_diseases}")
    print(f"Skipped disease outputs: {len(skipped)}")
    print(
        "C-index M2_XGBoost > M1_XGBoost: "
        f"{n_m2_better}/{n_diseases} ({100 * n_m2_better / n_diseases:.1f}%)"
    )
    print(f"C-index q<0.05 for M2>M1: {n_sig_q05}")
    print(f"Median delta C-index M2-M1: {median_delta:.6f}")
    print("Saved files:")
    for filename in outputs:
        print(f"  - {args.out_dir / filename}")


if __name__ == "__main__":
    main()
