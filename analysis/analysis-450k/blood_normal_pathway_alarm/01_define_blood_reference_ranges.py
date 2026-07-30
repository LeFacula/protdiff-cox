"""
Script 1: Define clinical reference ranges for 45 blood biomarkers.
Excludes blood_Fasting_time (not a biomarker).
Uses clinical standards where available; falls back to UKB P5-P95.
"""
from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve()
while not (ROOT / 'ReadME.md').exists():
    ROOT = ROOT.parent

WIDE_CSV = ROOT / 'data/baseline_blood_proteomic_wide/baseline_blood_proteomic_wide_450k.csv'
BLOOD_COL_FILE = ROOT / 'data/baseline_blood_proteomic_wide/blood_columns.txt'
OUT_DIR = Path(__file__).parent / 'output'
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Clinical reference ranges: (low, high) per sex group
# sex: 'M', 'F', or 'both'
# source: 'clinical' = published NHS/WHO reference; 'ukb_p5p95' = computed from UKB data
CLINICAL = {
    # --- Renal ---
    'blood_Creatinine':           [('M', 59,  104,  'clinical'),   # μmol/L, NHS reference
                                   ('F', 45,  84,   'clinical')],
    'blood_Cystatin_C':           [('both', 0.50, 1.20, 'clinical')],  # mg/L; UKB P95≈1.17
    'blood_Urea':                 [('both', 2.5, 8.5, 'clinical')],    # mmol/L; UKB P95≈7.65
    'blood_Urate':                [('M', 200, 480, 'clinical'),         # μmol/L
                                   ('F', 140, 400, 'clinical')],
    'blood_Phosphate':            [('both', 0.75, 1.50, 'clinical')],   # mmol/L
    # --- Liver ---
    # Note: ALT/AST upper limits use UK Lab reference (not gender-specific here for simplicity)
    'blood_Alanine_aminotransferase':   [('both', 5,   55,  'clinical')],  # U/L (UKB P95≈46)
    'blood_Aspartate_aminotransferase': [('both', 5,   50,  'clinical')],  # U/L
    'blood_Alkaline_phosphatase':       [('both', 30, 130,  'clinical')],  # U/L
    'blood_Gamma_glutamyltransferase':  [('M', 5,  80,  'clinical'),       # U/L
                                         ('F', 5,  55,  'clinical')],
    'blood_Albumin':                    [('both', 35, 52,  'clinical')],   # g/L
    'blood_Total_bilirubin':            [('both', 3,  21,  'clinical')],   # μmol/L; UKB P95≈17
    'blood_Total_protein':              [('both', 60, 83,  'clinical')],   # g/L; UKB P95≈79
    # --- Lipids (using clinical upper reference, NOT optimal targets) ---
    # Clinically "high" cholesterol is >6.5 mmol/L (raised risk threshold, not desirable target)
    'blood_Cholesterol':          [('both', 2.0, 8.0,  'clinical')],   # mmol/L; P99≈8.5
    'blood_LDL_direct':           [('both', 0.5, 5.5,  'clinical')],   # mmol/L; P99≈5.7
    'blood_HDL_cholesterol':      [('M', 0.7, 9.0, 'clinical'),
                                   ('F', 0.9, 9.0, 'clinical')],
    'blood_Triglycerides':        [('both', 0.3, 6.0,  'clinical')],   # mmol/L; P99≈5.5
    'blood_Apolipoprotein_A':     [('both', 0.90, 2.40, 'clinical')],  # g/L
    'blood_Apolipoprotein_B':     [('both', 0.35, 1.70, 'clinical')],  # g/L; UKB P99≈1.65
    # --- Glucose / HbA1c ---
    'blood_Glucose':              [('both', 3.0, 11.1, 'clinical')],   # mmol/L (non-fasting)
    'blood_Glycated_haemoglobin_HbA1c': [('both', 20, 53, 'clinical')],  # mmol/mol; <48=non-diabetic; 48-53=prediabetic
    # --- Inflammation / hormones ---
    'blood_C_reactive_protein':   [('both', 0, 20,   'clinical')],    # mg/L; UKB P99≈20
    'blood_IGF_1':                [('both', 8, 38,   'clinical')],    # nmol/L; UKB P5≈12.9, P95≈30.7
    'blood_SHBG':                 [('M', 12, 100, 'clinical'),        # nmol/L
                                   ('F', 15, 150, 'clinical')],
    'blood_Testosterone':         [('M', 7.0, 32.0, 'clinical'),     # nmol/L
                                   ('F', 0.15, 4.0, 'clinical')],
    'blood_Vitamin_D':            [('both', 12, 250, 'clinical')],   # nmol/L; <12 is severely deficient
    'blood_Calcium':              [('both', 2.15, 2.65, 'clinical')], # mmol/L
    # --- Full blood count (UKB values are in g/dL, %, and standard SI units) ---
    # Haemoglobin: UKB data in g/dL (P5≈12.3, P95≈16.2)
    'blood_Haemoglobin_concentration':         [('M', 12.5, 17.5, 'clinical'),  # g/dL
                                                ('F', 11.5, 16.0, 'clinical')],
    # Haematocrit: UKB data in % (P5≈35.6, P95≈46.9)
    'blood_Haematocrit_percentage':            [('M', 38, 52, 'clinical'),   # %
                                                ('F', 35, 47, 'clinical')],
    'blood_Red_blood_cell_erythrocyte_count':  [('M', 4.0, 6.0, 'clinical'),  # ×10¹²/L
                                                ('F', 3.5, 5.5, 'clinical')],
    'blood_White_blood_cell_leukocyte_count':  [('both', 3.5, 12.0, 'clinical')],  # ×10⁹/L
    'blood_Platelet_count':                    [('both', 120, 450,  'clinical')],   # ×10⁹/L
    'blood_Neutrophill_count':                 [('both', 1.5, 8.0,  'clinical')],
    'blood_Lymphocyte_count':                  [('both', 0.8, 4.5,  'clinical')],
    'blood_Monocyte_count':                    [('both', 0.1, 1.2,  'clinical')],
    'blood_Eosinophill_count':                 [('both', 0.02, 0.6, 'clinical')],
    'blood_Basophill_count':                   [('both', 0.0,  0.2, 'clinical')],
    'blood_Mean_corpuscular_volume':            [('both', 76, 102,  'clinical')],  # fL
    'blood_Mean_corpuscular_haemoglobin':       [('both', 25, 36,   'clinical')],  # pg; UKB P95≈34
    # MCHC: UKB data in g/dL (P5≈33.1, P95≈36.0)
    'blood_Mean_corpuscular_haemoglobin_concentration': [('both', 30, 38, 'clinical')],  # g/dL
    'blood_Mean_platelet_thrombocyte_volume':   [('both', 7.0, 14.0, 'clinical')],  # fL
}

# Indicators without standard clinical ranges → use UKB P5–P95
UKB_PERCENTILE_COLS = [
    'blood_Reticulocyte_count',
    'blood_High_light_scatter_reticulocyte_count',
    'blood_Immature_reticulocyte_fraction',
    'blood_Mean_reticulocyte_volume',
    'blood_Mean_sphered_cell_volume',
]


def main():
    blood_cols_all = [c.strip() for c in open(BLOOD_COL_FILE).readlines()]
    blood_cols = [c for c in blood_cols_all if c and c != 'blood_Fasting_time']

    # Validate coverage
    covered = set(CLINICAL.keys()) | set(UKB_PERCENTILE_COLS)
    missing = set(blood_cols) - covered
    extra = covered - set(blood_cols)
    if missing:
        print(f"[WARN] Uncovered blood columns (will use UKB P5-P95): {missing}")
    if extra:
        print(f"[WARN] Defined columns not in blood_columns.txt: {extra}")

    # Build records from clinical ranges
    records = []
    for col, rules in CLINICAL.items():
        for sex, lo, hi, src in rules:
            records.append({'column': col, 'sex': sex, 'low': lo, 'high': hi, 'source': src})

    # Compute UKB P5-P95 for remaining columns
    ukb_cols = list(UKB_PERCENTILE_COLS) + list(missing)
    if ukb_cols:
        print(f"Loading wide table to compute P5-P95 for {len(ukb_cols)} columns ...")
        df = pd.read_csv(WIDE_CSV, usecols=['Sex'] + ukb_cols, dtype={'Sex': int})
        for col in ukb_cols:
            if col not in df.columns:
                print(f"  [SKIP] {col} not in wide table")
                continue
            for sex_code, sex_label in [(1, 'M'), (0, 'F')]:
                vals = df.loc[df['Sex'] == sex_code, col].dropna()
                p5, p95 = vals.quantile(0.05), vals.quantile(0.95)
                records.append({'column': col, 'sex': sex_label, 'low': p5, 'high': p95,
                                 'source': 'ukb_p5p95'})

    ref_df = pd.DataFrame(records)
    out_path = OUT_DIR / 'clinical_reference_ranges.csv'
    ref_df.to_csv(out_path, index=False)
    print(f"Saved {len(ref_df)} reference range records to {out_path}")

    # Summary
    n_clinical = (ref_df['source'] == 'clinical').sum()
    n_ukb = (ref_df['source'] == 'ukb_p5p95').sum()
    print(f"  Clinical ranges: {n_clinical} rows ({ref_df[ref_df['source']=='clinical']['column'].nunique()} indicators)")
    print(f"  UKB P5-P95:     {n_ukb} rows ({ref_df[ref_df['source']=='ukb_p5p95']['column'].nunique()} indicators)")


if __name__ == '__main__':
    main()
