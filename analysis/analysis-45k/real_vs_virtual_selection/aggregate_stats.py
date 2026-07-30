"""
Aggregate real vs virtual protein selection statistics across all 45k-v3 diseases.
Produces multiple CSV outputs for downstream visualization.
"""

import os
import pandas as pd
import numpy as np

RESULT_DIR = "/data/home/lfk/lfk/UKB-code/Protdiff-ukb-cox/result/survival-analysis-45k-v3"
OUT_DIR = "/data/home/lfk/lfk/UKB-code/Protdiff-ukb-cox/analysis/analysis-45k/real_vs_virtual_selection"

# ── 1. Collect all overlap summary files ────────────────────────────────────
overlap_rows = []
for disease in sorted(os.listdir(RESULT_DIR)):
    d = os.path.join(RESULT_DIR, disease)
    if not os.path.isdir(d) or disease == "batch-logs":
        continue
    fp = os.path.join(d, f"{disease}_real_vs_virtual_overlap_summary.csv")
    if os.path.exists(fp):
        try:
            df = pd.read_csv(fp)
            overlap_rows.append(df)
        except Exception as e:
            print(f"[WARN] {disease} overlap: {e}")

overlap_df = pd.concat(overlap_rows, ignore_index=True)
print(f"Overlap summary: {len(overlap_df)} diseases")

# ── 2. Collect all model performance (M2 real vs M3 virtual C-index) ────────
perf_rows = []
for disease in sorted(os.listdir(RESULT_DIR)):
    d = os.path.join(RESULT_DIR, disease)
    if not os.path.isdir(d) or disease == "batch-logs":
        continue
    fp = os.path.join(d, f"{disease}_summary.csv")
    if os.path.exists(fp):
        try:
            df = pd.read_csv(fp)
            perf_rows.append(df)
        except Exception as e:
            print(f"[WARN] {disease} summary: {e}")

perf_df = pd.concat(perf_rows, ignore_index=True)
print(f"Performance summary: {len(perf_df)} rows, {perf_df['Disease'].nunique()} diseases")

# Pivot to wide: one row per disease with M0/M1/M2/M3 side-by-side
perf_wide = perf_df.pivot_table(
    index="Disease", columns="Model",
    values=["Mean_C_index", "CI_Lower", "CI_Upper",
            "DR_at_FPR10", "DR_at_FPR20",
            "Std_HR", "Std_HR_CI_Lower", "Std_HR_CI_Upper", "Std_HR_P"]
)
perf_wide.columns = ["_".join(c) for c in perf_wide.columns]
perf_wide = perf_wide.reset_index()

# Derived: delta C-index (M2-M0, M3-M0, M2-M1, M3-M1, M3-M2)
for col in ["M0", "M1", "M2", "M3"]:
    if f"Mean_C_index_{col}" in perf_wide.columns:
        pass
perf_wide["delta_cindex_M2_vs_M0"] = perf_wide["Mean_C_index_M2"] - perf_wide["Mean_C_index_M0"]
perf_wide["delta_cindex_M3_vs_M0"] = perf_wide["Mean_C_index_M3"] - perf_wide["Mean_C_index_M0"]
perf_wide["delta_cindex_M2_vs_M1"] = perf_wide["Mean_C_index_M2"] - perf_wide["Mean_C_index_M1"]
perf_wide["delta_cindex_M3_vs_M1"] = perf_wide["Mean_C_index_M3"] - perf_wide["Mean_C_index_M1"]
perf_wide["delta_cindex_M3_vs_M2"] = perf_wide["Mean_C_index_M3"] - perf_wide["Mean_C_index_M2"]
perf_wide["delta_dr10_M2_vs_M1"]  = perf_wide["DR_at_FPR10_M2"] - perf_wide["DR_at_FPR10_M1"]
perf_wide["delta_dr10_M3_vs_M1"]  = perf_wide["DR_at_FPR10_M3"] - perf_wide["DR_at_FPR10_M1"]

# ── 3. Collect all panel comparison files (per-protein coefficients) ─────────
panel_rows = []
for disease in sorted(os.listdir(RESULT_DIR)):
    d = os.path.join(RESULT_DIR, disease)
    if not os.path.isdir(d) or disease == "batch-logs":
        continue
    fp = os.path.join(d, f"{disease}_real_vs_virtual_panel_comparison.csv")
    if os.path.exists(fp):
        try:
            df = pd.read_csv(fp)
            df["Disease"] = disease
            panel_rows.append(df)
        except Exception as e:
            print(f"[WARN] {disease} panel: {e}")

panel_df = pd.concat(panel_rows, ignore_index=True)
print(f"Panel comparison: {len(panel_df)} protein-disease rows across {panel_df['Disease'].nunique()} diseases")

# Shared proteins only
shared_df = panel_df[panel_df["Shared_Selected"] == True].copy()
print(f"Shared proteins: {len(shared_df)} protein-disease pairs")

# Sign agreement for shared proteins
shared_df["sign_real"]    = np.sign(shared_df["Real_Coefficient"])
shared_df["sign_virtual"] = np.sign(shared_df["Virtual_Coefficient"])
shared_df["sign_agree"]   = shared_df["sign_real"] == shared_df["sign_virtual"]

# ── 4. Aggregate statistics ───────────────────────────────────────────────────
stats = {}

# Panel size
stats["mean_real_selected"]    = overlap_df["Real_Nonzero_Count"].mean()
stats["median_real_selected"]  = overlap_df["Real_Nonzero_Count"].median()
stats["mean_virtual_selected"] = overlap_df["Virtual_Nonzero_Count"].mean()
stats["median_virtual_selected"] = overlap_df["Virtual_Nonzero_Count"].median()
stats["mean_shared"]           = overlap_df["Shared_Base_Protein_Count"].mean()
stats["median_shared"]         = overlap_df["Shared_Base_Protein_Count"].median()

# Overlap
stats["mean_jaccard"]          = overlap_df["Jaccard_Index"].mean()
stats["median_jaccard"]        = overlap_df["Jaccard_Index"].median()
stats["mean_overlap_rate_real"]    = overlap_df["Shared_Base_Protein_Rate_Real"].mean()
stats["mean_overlap_rate_virtual"] = overlap_df["Shared_Base_Protein_Rate_Virtual"].mean()

# Coefficient magnitude
stats["mean_abs_coef_real"]    = overlap_df["Mean_Abs_Coefficient_Real"].mean()
stats["mean_abs_coef_virtual"] = overlap_df["Mean_Abs_Coefficient_Virtual"].mean()

# Sign agreement
stats["sign_agree_rate_overall"] = shared_df["sign_agree"].mean()
stats["n_shared_pairs"]          = len(shared_df)

# C-index (real vs virtual)
stats["mean_cindex_M2"] = perf_wide["Mean_C_index_M2"].mean()
stats["mean_cindex_M3"] = perf_wide["Mean_C_index_M3"].mean()
stats["pct_M2_gt_M3"]  = (perf_wide["Mean_C_index_M2"] > perf_wide["Mean_C_index_M3"]).mean()
stats["pct_M3_gt_M2"]  = (perf_wide["Mean_C_index_M3"] > perf_wide["Mean_C_index_M2"]).mean()

for k, v in stats.items():
    print(f"  {k}: {v:.4f}")

# ── 5. Save outputs ───────────────────────────────────────────────────────────
overlap_df.to_csv(os.path.join(OUT_DIR, "all_diseases_overlap_summary.csv"), index=False)
perf_wide.to_csv(os.path.join(OUT_DIR, "all_diseases_performance_wide.csv"), index=False)
shared_df.to_csv(os.path.join(OUT_DIR, "shared_proteins_coefficient_comparison.csv"), index=False)
panel_df.to_csv(os.path.join(OUT_DIR, "all_proteins_panel_comparison.csv"), index=False)

# Per-disease sign agreement rate
sign_per_disease = (
    shared_df.groupby("Disease")["sign_agree"]
    .agg(["sum", "count", "mean"])
    .rename(columns={"sum": "n_agree", "count": "n_shared", "mean": "sign_agree_rate"})
    .reset_index()
)
sign_per_disease.to_csv(os.path.join(OUT_DIR, "per_disease_sign_agreement.csv"), index=False)

# Summary stats table
stats_df = pd.DataFrame([stats]).T.rename(columns={0: "value"})
stats_df.to_csv(os.path.join(OUT_DIR, "aggregate_statistics.csv"))

print("\nAll outputs saved to", OUT_DIR)
print("\nKey findings:")
print(f"  Real proteins selected/disease:    mean={stats['mean_real_selected']:.1f}, median={stats['median_real_selected']:.0f}")
print(f"  Virtual proteins selected/disease: mean={stats['mean_virtual_selected']:.1f}, median={stats['median_virtual_selected']:.0f}")
print(f"  Shared proteins/disease:           mean={stats['mean_shared']:.1f}, median={stats['median_shared']:.0f}")
print(f"  Jaccard index:                     mean={stats['mean_jaccard']:.3f}, median={stats['median_jaccard']:.3f}")
print(f"  Sign agreement (shared proteins):  {stats['sign_agree_rate_overall']:.1%}")
print(f"  Mean C-index M2 (real):            {stats['mean_cindex_M2']:.4f}")
print(f"  Mean C-index M3 (virtual):         {stats['mean_cindex_M3']:.4f}")
print(f"  Diseases where real > virtual:     {stats['pct_M2_gt_M3']:.1%}")
