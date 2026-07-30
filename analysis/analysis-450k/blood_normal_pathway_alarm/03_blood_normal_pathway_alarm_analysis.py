"""
Script 3: Blood-normal pathway alarm analysis.
1. Flag patients with all 45 blood biomarkers within clinical reference ranges.
2. Compute organ-specific pathway scores from virtual proteins.
3. Population statistics: Cox regression alarm vs no-alarm in blood-normal subgroup.
4. Select representative case studies.
"""
from pathlib import Path
import pandas as pd
import numpy as np
import warnings
warnings.filterwarnings('ignore')

ROOT = Path(__file__).resolve()
while not (ROOT / 'ReadME.md').exists():
    ROOT = ROOT.parent

WIDE_CSV    = ROOT / 'data/baseline_blood_proteomic_wide/baseline_blood_proteomic_wide_450k.csv'
BLOOD_FILE  = ROOT / 'data/baseline_blood_proteomic_wide/blood_columns.txt'
VPROT_FILE  = ROOT / 'data/baseline_blood_proteomic_wide/vprot_columns.txt'
COX_DIR     = ROOT / 'data/cox_data_450k'
SCRIPT_DIR  = Path(__file__).parent
OUT_DIR     = SCRIPT_DIR / 'output'
OUT_DIR.mkdir(parents=True, exist_ok=True)

DISEASES = {
    'ESRD':      'Kidney',
    'cirrhosis': 'Liver',
}
ALARM_PERCENTILE = 0.90   # top 10% = alarm
CASE_PERCENTILE  = 0.95   # top 5% for case study selection


# ── helpers ──────────────────────────────────────────────────────────────────

def load_column_list(path: Path) -> list[str]:
    return [l.strip() for l in path.read_text().splitlines() if l.strip()]


def flag_blood_normal(wide: pd.DataFrame, ref: pd.DataFrame) -> pd.Series:
    """
    Returns bool Series: True if all 45 blood indicators are within reference range.
    Sex-specific rules are applied per-patient.
    Missing values → not normal (conservative).
    """
    normal = pd.Series(True, index=wide.index)
    for col in ref['column'].unique():
        col_rules = ref[ref['column'] == col]
        col_normal = pd.Series(False, index=wide.index)

        for _, rule in col_rules.iterrows():
            sex_filter = rule['sex']
            lo, hi = rule['low'], rule['high']
            if sex_filter == 'both':
                mask = pd.Series(True, index=wide.index)
            elif sex_filter == 'M':
                mask = wide['Sex'] == 1
            else:  # 'F'
                mask = wide['Sex'] == 0

            vals = wide.loc[mask, col] if col in wide.columns else pd.Series(dtype=float)
            in_range = vals.notna() & (vals >= lo) & (vals <= hi)
            col_normal = col_normal | (mask & in_range)

        # If column is missing from wide table, leave normal unchanged
        if col not in wide.columns:
            print(f"  [WARN] {col} not found in wide table, skipping")
            continue
        normal = normal & col_normal

    return normal


def compute_pathway_score(wide: pd.DataFrame, protein_map: pd.DataFrame,
                           organ: str, pop_ref: pd.DataFrame) -> pd.Series:
    """
    Z-score each protein relative to pop_ref (full population), then average
    across proteins in the target organ.
    Excludes 'General' proteins from organ-specific panels.
    """
    organ_proteins = protein_map[
        (protein_map['primary_organ'] == organ)
    ]['protein'].tolist()
    organ_proteins = [p for p in organ_proteins if p in wide.columns]

    if not organ_proteins:
        raise ValueError(f"No proteins found for organ '{organ}'")

    z_df = pd.DataFrame(index=wide.index)
    for p in organ_proteins:
        mu = pop_ref[p].mean()
        sd = pop_ref[p].std()
        if sd > 0:
            z_df[p] = (wide[p] - mu) / sd

    return z_df.mean(axis=1)


def compute_blood_cleanliness(wide: pd.DataFrame, ref: pd.DataFrame,
                               blood_cols: list[str]) -> pd.Series:
    """
    How "centrally normal" each patient's blood looks.
    Returns mean |z| across all 45 indicators (lower = more central = cleaner).
    """
    z_scores = []
    for col in blood_cols:
        if col not in wide.columns:
            continue
        mu = wide[col].mean()
        sd = wide[col].std()
        if sd > 0:
            z_scores.append(((wide[col] - mu) / sd).abs())

    return pd.concat(z_scores, axis=1).mean(axis=1)


def run_cox(df: pd.DataFrame, alarm_col: str) -> pd.DataFrame:
    """Run Cox PH regression with alarm as exposure, adjusting for Age/Sex/BMI."""
    try:
        from lifelines import CoxPHFitter
    except ImportError:
        print("  [WARN] lifelines not available; skipping Cox regression")
        return pd.DataFrame()

    covars = [alarm_col, 'Age', 'Sex', 'BMI']
    fit_df = df[['time_to_event', 'status'] + covars].dropna()
    cph = CoxPHFitter()
    cph.fit(fit_df, duration_col='time_to_event', event_col='status',
            show_progress=False)
    summary = cph.summary[['exp(coef)', 'exp(coef) lower 95%', 'exp(coef) upper 95%', 'p']].copy()
    summary.columns = ['HR', 'HR_lower95', 'HR_upper95', 'p_value']
    return summary


def run_km(df: pd.DataFrame, alarm_col: str) -> pd.DataFrame:
    """Return KM event table for alarm=True and alarm=False groups."""
    try:
        from lifelines import KaplanMeierFitter
    except ImportError:
        return pd.DataFrame()

    rows = []
    for alarm_val in [True, False]:
        sub = df[df[alarm_col] == alarm_val]
        kmf = KaplanMeierFitter()
        kmf.fit(sub['time_to_event'], sub['status'],
                label=f"alarm={'yes' if alarm_val else 'no'}")
        kdf = kmf.survival_function_.reset_index()
        kdf.columns = ['time', 'survival']
        kdf['alarm'] = alarm_val
        kdf['n_at_risk'] = len(sub)
        kdf['n_events'] = sub['status'].sum()
        rows.append(kdf)
    return pd.concat(rows, ignore_index=True)


# ── main ─────────────────────────────────────────────────────────────────────

def main():
    # Load column lists
    blood_cols_all = load_column_list(BLOOD_FILE)
    blood_cols = [c for c in blood_cols_all if c and c != 'blood_Fasting_time']
    vprot_cols = load_column_list(VPROT_FILE)
    vprot_cols = [c for c in vprot_cols if c.startswith('vprot_')]

    # Load reference ranges
    ref_path = OUT_DIR / 'clinical_reference_ranges.csv'
    if not ref_path.exists():
        raise FileNotFoundError("Run 01_define_blood_reference_ranges.py first")
    ref_df = pd.read_csv(ref_path)

    # Load protein-organ map
    map_path = OUT_DIR / 'protein_organ_map.csv'
    if not map_path.exists():
        raise FileNotFoundError("Run 02_build_protein_organ_map.py first")
    protein_map = pd.read_csv(map_path)

    # Load wide table (memory-efficient: only needed columns)
    print(f"Loading wide table ({WIDE_CSV.name}) ...")
    needed_cols = ['eid', 'Age', 'Sex', 'BMI'] + blood_cols + vprot_cols
    # Only keep columns that exist in file
    header = pd.read_csv(WIDE_CSV, nrows=0).columns.tolist()
    needed_cols = [c for c in needed_cols if c in header]
    wide = pd.read_csv(WIDE_CSV, usecols=needed_cols, dtype={'eid': int, 'Sex': int})
    print(f"  Loaded {len(wide):,} patients, {len(needed_cols)} columns")

    # Flag blood-normal patients
    print("Flagging blood-normal patients ...")
    wide['blood_normal'] = flag_blood_normal(wide, ref_df)
    bn_rate = wide['blood_normal'].mean()
    print(f"  Blood-normal rate: {bn_rate:.1%} ({wide['blood_normal'].sum():,} patients)")

    # Compute pathway scores for each organ
    print("Computing pathway scores ...")
    for disease, organ in DISEASES.items():
        score_col = f'{organ.lower()}_score'
        wide[score_col] = compute_pathway_score(wide, protein_map, organ, wide)
        n_proteins = (protein_map['primary_organ'] == organ).sum()
        print(f"  {organ}: {n_proteins} proteins → score range "
              f"[{wide[score_col].min():.2f}, {wide[score_col].max():.2f}]")

    # Compute blood cleanliness score for case selection
    wide['blood_cleanliness'] = compute_blood_cleanliness(wide, ref_df, blood_cols)

    # Save wide table with derived columns (useful for downstream scripts)
    derived_cols = ['eid', 'Age', 'Sex', 'BMI', 'blood_normal', 'blood_cleanliness'] + \
                   [f'{DISEASES[d].lower()}_score' for d in DISEASES]
    wide[derived_cols].to_csv(OUT_DIR / 'patient_derived_scores.csv', index=False)
    print(f"Saved derived scores to {OUT_DIR / 'patient_derived_scores.csv'}")

    # Use organ_top_proteins.csv for pathway panel (data-driven, LOO)
    organ_top = pd.read_csv(OUT_DIR / 'organ_top_proteins.csv')

    # Per-disease analysis
    all_stats = []
    for disease, organ in DISEASES.items():
        print(f"\n{'='*60}")
        print(f"Disease: {disease}  |  Organ: {organ}")

        cox_path = COX_DIR / f'{disease}.csv'
        if not cox_path.exists():
            print(f"  [SKIP] Cox data not found: {cox_path}")
            continue

        cox_df = pd.read_csv(cox_path, dtype={'eid': int})
        df = wide.merge(cox_df[['eid', 'time_to_event', 'status']], on='eid')
        print(f"  Total merged: {len(df):,} | Events: {df['status'].sum()}")

        # Blood-normal subgroup
        bn = df[df['blood_normal']].copy()
        score_col = f'{organ.lower()}_score'
        alarm_col = f'{organ.lower()}_alarm'

        # Define alarm threshold within blood-normal subgroup
        alarm_thresh = bn[score_col].quantile(ALARM_PERCENTILE)
        bn[alarm_col] = bn[score_col] > alarm_thresh
        print(f"  Blood-normal: N={len(bn):,} | Events={bn['status'].sum()} | "
              f"Alarm threshold (P90)={alarm_thresh:.3f}")

        # Incidence rates per 1000 person-years
        stats_rows = []
        for alarm_val, label in [(True, 'alarm'), (False, 'no_alarm')]:
            sub = bn[bn[alarm_col] == alarm_val]
            total_py = sub['time_to_event'].sum() / 365.25
            events = sub['status'].sum()
            rate = events / total_py * 1000 if total_py > 0 else 0
            stats_rows.append({
                'disease': disease, 'organ': organ, 'group': label,
                'n': len(sub), 'events': int(events),
                'person_years': round(total_py, 1), 'rate_per_1000py': round(rate, 3),
            })
            print(f"  {label}: N={len(sub)}, events={int(events)}, rate={rate:.2f}/1000py")

        all_stats.extend(stats_rows)

        # Cox regression (only if enough events in each group)
        print("  Running Cox PH regression ...")
        alarm_events = int(bn[bn[alarm_col]]['status'].sum())
        noalarm_events = int(bn[~bn[alarm_col]]['status'].sum())
        if alarm_events < 5 or noalarm_events < 5:
            print(f"  [SKIP] Cox: too few events (alarm={alarm_events}, no-alarm={noalarm_events})")
            cox_summary = pd.DataFrame()
        else:
            cox_summary = run_cox(bn, alarm_col)
        if not cox_summary.empty:
            alarm_row = cox_summary.loc[alarm_col] if alarm_col in cox_summary.index else None
            if alarm_row is not None:
                print(f"  HR={alarm_row['HR']:.2f} "
                      f"[{alarm_row['HR_lower95']:.2f}–{alarm_row['HR_upper95']:.2f}] "
                      f"p={alarm_row['p_value']:.3g}")
                # Append to stats
                for row in stats_rows:
                    row['HR'] = alarm_row['HR']
                    row['HR_lower95'] = alarm_row['HR_lower95']
                    row['HR_upper95'] = alarm_row['HR_upper95']
                    row['cox_p'] = alarm_row['p_value']
                cox_summary.to_csv(OUT_DIR / f'cox_summary_{disease}.csv')

        # KM curves
        km_df = run_km(bn, alarm_col)
        if not km_df.empty:
            km_df.to_csv(OUT_DIR / f'km_data_{disease}.csv', index=False)

        # ── Case study selection ──────────────────────────────────────────────
        # Triple-condition: confirmed case + blood normal + pathway score > P95
        case_thresh_95 = df[score_col].quantile(CASE_PERCENTILE)
        # Use full df (not just bn) for merging disease status, then filter
        df['blood_normal'] = df['eid'].isin(bn['eid'])
        df[score_col] = wide.set_index('eid').loc[df['eid'], score_col].values
        df['blood_cleanliness'] = wide.set_index('eid').loc[df['eid'], 'blood_cleanliness'].values

        cases = df[
            (df['status'] == 1) &
            (df['blood_normal'] == True) &
            (df[score_col] > case_thresh_95)
        ].copy()

        print(f"  Cases with triple condition (status=1, blood_normal, score>P95): {len(cases)}")

        if len(cases) > 0:
            # Select top-4 by blood cleanliness (lowest = most centrally normal)
            top_cases = cases.nsmallest(min(6, len(cases)), 'blood_cleanliness')
            # Attach blood values for visualization
            case_eids = top_cases['eid'].tolist()
            case_blood = wide[wide['eid'].isin(case_eids)][['eid'] + blood_cols + [score_col]]
            case_merged = top_cases.merge(case_blood, on='eid', suffixes=('', '_blood'))
            case_merged.to_csv(OUT_DIR / f'case_studies_{disease}.csv', index=False)
            print(f"  Saved {len(case_merged)} case studies → case_studies_{disease}.csv")
            print(f"  EIDs: {case_eids[:4]}")
        else:
            print(f"  [WARN] No cases met triple condition for {disease}")

    # Save overall stats
    stats_df = pd.DataFrame(all_stats)
    stats_df.to_csv(OUT_DIR / 'population_stats.csv', index=False)
    print(f"\nPopulation statistics saved to {OUT_DIR / 'population_stats.csv'}")
    print(stats_df.to_string(index=False))


if __name__ == '__main__':
    main()
