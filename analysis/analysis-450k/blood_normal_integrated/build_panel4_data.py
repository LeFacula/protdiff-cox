#!/usr/bin/env python
"""Build the 4-organ blood-normal table (non-visual data prep for the R figure).

Reuses the residualised blood-normal UMAP coords + renal/hepatic/metabolic organ
scores already on disk, and adds a cardiac organ score (HPA heart-muscle panel,
11 vprot) plus time-to-event/status for the four outcomes. Cardiac score is built
exactly like the existing organ scores: population z-score each panel vprot within
the blood-normal subgroup, then average (see umap_latent_map.py:compute_organ_score).

Run from the repo root:
  python build_panel4_data.py <output_dir>
"""
import sys, pandas as pd
A   = "analysis/analysis-450k"
OUT = sys.argv[1] if len(sys.argv) > 1 else "."

# blood-normal residual panel (renal/hepatic) + metabolic score (T2D embedding)
bn  = pd.read_parquet(f"{A}/umap/artifacts/bn_panel_data.parquet")
t2d = pd.read_parquet(f"{A}/umap/artifacts/bn_panel_data_t2d.parquet",
                      columns=["eid", "metabolic_score"])
bn  = bn.merge(t2d, on="eid", how="left")

# cardiac score: 11 HPA heart-muscle tissue-elevated vprot (organ_top_proteins.csv)
heart = ["vprot_MYL3","vprot_PTGDS","vprot_CHCHD10","vprot_FABP3","vprot_CRIP2",
         "vprot_FBLN2","vprot_CDH2","vprot_SCARA5","vprot_ADAMTSL2","vprot_ADGRD1",
         "vprot_TNFRSF4"]
wide = pd.read_csv("data/baseline_blood_proteomic_wide/baseline_blood_proteomic_wide_450k.csv",
                   usecols=["eid"] + heart)
wide = wide[wide.eid.isin(bn.eid)].set_index("eid")
z    = (wide - wide.mean()) / wide.std()
bn   = bn.merge(z.mean(axis=1).rename("cardiac_score"), on="eid", how="left")

# time-to-event + status for the four outcomes
for d in ["ESRD", "cirrhosis", "diabetes_t2", "hf"]:
    cx = pd.read_csv(f"data/cox_data_450k/{d}.csv")[["eid", "time_to_event", "status"]]
    cx = cx.rename(columns={"time_to_event": f"tte_{d}", "status": f"status_{d}"})
    bn = bn.merge(cx, on="eid", how="left")

cols = (["eid","umap_x","umap_y","Age","Sex","BMI",
         "renal_score","hepatic_score","metabolic_score","cardiac_score"] +
        [f"{p}_{d}" for d in ["ESRD","cirrhosis","diabetes_t2","hf"] for p in ("status","tte")])
bn[cols].to_csv(f"{OUT}/bn_panel4.csv", index=False)
print("wrote bn_panel4.csv", bn[cols].shape,
      "| incident(blood-normal):",
      {d: int(bn[f"status_{d}"].fillna(0).sum()) for d in ["ESRD","cirrhosis","diabetes_t2","hf"]})
