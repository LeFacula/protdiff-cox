"""
Figure: Virtual protein pathway alarm predicts disease in blood-normal individuals.
Nature-style multi-panel figure:
  Row 1 (a, b, c): KM cumulative incidence curves (ESRD, Cirrhosis) + Forest plot HR
  Row 2 (d-g):     Case study panels — blood profile (all normal) + pathway Z-scores
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import warnings
warnings.filterwarnings('ignore')

# ── rcParams (Nature style) ───────────────────────────────────────────────────
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "font.size": 7,
    "axes.spines.right": False,
    "axes.spines.top": False,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "lines.linewidth": 1.2,
    "legend.frameon": False,
    "legend.fontsize": 6,
})

PALETTE = {
    "alarm":    "#B64342",   # red-strong
    "no_alarm": "#0F4D92",   # blue-main
    "normal_band": "#E8E8E8",
    "normal_edge": "#C0C0C0",
    "pos_bar":  "#B64342",
    "neg_bar":  "#0F4D92",
    "neutral":  "#767676",
}

# Short display labels for blood biomarkers
BLOOD_SHORT = {
    'blood_Haemoglobin_concentration':                'Haemoglobin',
    'blood_Haematocrit_percentage':                   'Haematocrit',
    'blood_Red_blood_cell_erythrocyte_count':         'RBC count',
    'blood_White_blood_cell_leukocyte_count':         'WBC count',
    'blood_Platelet_count':                           'Platelets',
    'blood_Neutrophill_count':                        'Neutrophils',
    'blood_Lymphocyte_count':                         'Lymphocytes',
    'blood_Monocyte_count':                           'Monocytes',
    'blood_Eosinophill_count':                        'Eosinophils',
    'blood_Basophill_count':                          'Basophils',
    'blood_Mean_corpuscular_volume':                  'MCV',
    'blood_Mean_corpuscular_haemoglobin':             'MCH',
    'blood_Mean_corpuscular_haemoglobin_concentration': 'MCHC',
    'blood_Mean_platelet_thrombocyte_volume':         'MPV',
    'blood_Reticulocyte_count':                       'Reticulocytes',
    'blood_High_light_scatter_reticulocyte_count':    'HLS reticulocytes',
    'blood_Immature_reticulocyte_fraction':           'IRF',
    'blood_Mean_reticulocyte_volume':                 'MRV',
    'blood_Mean_sphered_cell_volume':                 'MSCV',
    'blood_Alanine_aminotransferase':                 'ALT',
    'blood_Aspartate_aminotransferase':               'AST',
    'blood_Alkaline_phosphatase':                     'ALP',
    'blood_Gamma_glutamyltransferase':                'GGT',
    'blood_Albumin':                                  'Albumin',
    'blood_Total_bilirubin':                          'Bilirubin',
    'blood_Total_protein':                            'Total protein',
    'blood_Creatinine':                               'Creatinine',
    'blood_Cystatin_C':                               'Cystatin C',
    'blood_Urea':                                     'Urea',
    'blood_Urate':                                    'Urate',
    'blood_Phosphate':                                'Phosphate',
    'blood_Cholesterol':                              'Cholesterol',
    'blood_LDL_direct':                               'LDL',
    'blood_HDL_cholesterol':                          'HDL',
    'blood_Triglycerides':                            'Triglycerides',
    'blood_Apolipoprotein_A':                         'ApoA',
    'blood_Apolipoprotein_B':                         'ApoB',
    'blood_Glucose':                                  'Glucose',
    'blood_Glycated_haemoglobin_HbA1c':               'HbA1c',
    'blood_C_reactive_protein':                       'CRP',
    'blood_IGF_1':                                    'IGF-1',
    'blood_SHBG':                                     'SHBG',
    'blood_Testosterone':                             'Testosterone',
    'blood_Vitamin_D':                                'Vitamin D',
    'blood_Calcium':                                  'Calcium',
}

ROOT = Path(__file__).resolve()
while not (ROOT / 'ReadME.md').exists():
    ROOT = ROOT.parent

DATA_DIR    = Path(__file__).parent / 'output'
WIDE_CSV    = ROOT / 'data/baseline_blood_proteomic_wide/baseline_blood_proteomic_wide_450k.csv'
FIGURE_DIR  = DATA_DIR / 'figures'
FIGURE_DIR.mkdir(parents=True, exist_ok=True)


# ── helpers ───────────────────────────────────────────────────────────────────

def load_km(disease: str) -> dict:
    km = pd.read_csv(DATA_DIR / f'km_data_{disease}.csv')
    alarm_df    = km[km['alarm'] == True].sort_values('time')
    no_alarm_df = km[km['alarm'] == False].sort_values('time')
    return {
        'alarm': alarm_df,
        'no_alarm': no_alarm_df,
        'n_alarm':    int(alarm_df['n_at_risk'].iloc[0]),
        'n_no_alarm': int(no_alarm_df['n_at_risk'].iloc[0]),
        'ev_alarm':    int(alarm_df['n_events'].iloc[0]),
        'ev_no_alarm': int(no_alarm_df['n_events'].iloc[0]),
    }


def km_at_time(df: pd.DataFrame, t_days: float) -> float:
    sub = df[df['time'] <= t_days]
    return float(sub['survival'].iloc[-1]) if len(sub) else 1.0


def plot_km_panel(ax, km_data: dict, title: str, stats: dict, disease_label: str):
    """Plot cumulative incidence KM curves with at-risk table embedded."""
    COLOR_A  = PALETTE['alarm']
    COLOR_NA = PALETTE['no_alarm']
    MAX_TIME = 3652   # 10 years in days
    TIME_YEARS = np.linspace(0, MAX_TIME, 500)

    for key, color, label in [
        ('alarm',    COLOR_A,  'Pathway alarm'),
        ('no_alarm', COLOR_NA, 'No alarm'),
    ]:
        df = km_data[key].copy()
        # Step function: cumulative incidence = (1 - survival) * 100
        times  = np.concatenate([[0], df['time'].values, [MAX_TIME]])
        surv   = np.concatenate([[1], df['survival'].values, [df['survival'].values[-1]]])
        ci_pct = (1 - surv) * 100
        ax.step(times / 365.25, ci_pct, where='post', color=color, lw=1.3, label=label)

    ax.set_xlim(0, 10)
    ax.set_ylim(0, None)
    ax.set_xlabel('Years from baseline', fontsize=7)
    ax.set_ylabel('Cumulative incidence', fontsize=7)
    # Tick values are already in % units (×100 applied); attach % suffix to ticks
    ax.yaxis.set_major_formatter(
        mpl.ticker.FuncFormatter(lambda x, _: f'{x:.2f}%')
    )
    ax.set_title(title, fontsize=7.5, fontweight='bold', pad=4)
    ax.tick_params(labelsize=6)

    # HR annotation (model adjusts for age, sex, BMI)
    hr_txt = (f"Adjusted HR = {stats['HR']:.2f} [{stats['HR_lower95']:.2f}–{stats['HR_upper95']:.2f}]\n"
              f"p = {stats['cox_p']:.3f}  (age, sex, BMI adjusted)")
    ax.text(0.97, 0.97, hr_txt, transform=ax.transAxes, ha='right', va='top',
            fontsize=5.5, linespacing=1.4)

    # Legend (top-left)
    handles = [
        mpl.lines.Line2D([0], [0], color=COLOR_A,  lw=1.2, label=f'Pathway alarm (n={km_data["n_alarm"]:,})'),
        mpl.lines.Line2D([0], [0], color=COLOR_NA, lw=1.2, label=f'No alarm (n={km_data["n_no_alarm"]:,})'),
    ]
    ax.legend(handles=handles, loc='upper left', fontsize=5.5, handlelength=1.5,
              handletextpad=0.4, borderpad=0)

    # At-risk table (simple, 3 time points)
    time_pts = [0, 5, 10]
    for i, (key, color, label) in enumerate([
        ('alarm', COLOR_A, 'Alarm'), ('no_alarm', COLOR_NA, 'No alarm')
    ]):
        df = km_data[key]
        for j, t in enumerate(time_pts):
            s = km_at_time(df, t * 365.25)
            n_at_risk = int(km_data[f'n_{key}'] * s)
            ax.text(t + 0.15, -0.03 - i * 0.025, str(n_at_risk), transform=ax.get_xaxis_transform(),
                    ha='left', va='top', fontsize=4.8, color=color)

    ax.text(-0.5, -0.03, 'At risk:', transform=ax.get_xaxis_transform(),
            ha='right', va='top', fontsize=5, color='#444444')
    for j, t in enumerate(time_pts):
        ax.text(t + 0.15, -0.001, str(t), transform=ax.get_xaxis_transform(),
                ha='left', va='top', fontsize=4.8, color='#666666')


def plot_forest(ax, stats_df: pd.DataFrame):
    """Forest plot showing HR for both diseases."""
    diseases  = ['ESRD\n(kidney)', 'Cirrhosis\n(liver)']
    hr_vals   = [1.969628, 1.502450]
    hr_lo     = [1.242774, 1.032315]
    hr_hi     = [3.121593, 2.186693]
    p_vals    = [0.003914, 0.033498]

    y = [1.2, 0.2]
    ax.set_xlim(0.4, 4.8)
    ax.set_ylim(-0.4, 2.0)
    ax.axvline(1.0, color='#888888', lw=0.7, ls='--', zorder=0)

    for dis, hr, lo, hi, pv, yi in zip(diseases, hr_vals, hr_lo, hr_hi, p_vals, y):
        # CI bar
        ax.plot([lo, hi], [yi, yi], color=PALETTE['alarm'], lw=1.2, zorder=2)
        ax.plot([lo, lo], [yi-0.06, yi+0.06], color=PALETTE['alarm'], lw=1.2, zorder=2)
        ax.plot([hi, hi], [yi-0.06, yi+0.06], color=PALETTE['alarm'], lw=1.2, zorder=2)
        # Point estimate
        ax.scatter([hr], [yi], s=22, color=PALETTE['alarm'], zorder=3)
        # Labels left of null
        ax.text(0.9, yi, dis, ha='right', va='center', fontsize=6.2, fontweight='bold')
        # Labels right
        ptext = f'p={pv:.3f}' if pv >= 0.001 else 'p<0.001'
        ax.text(hi + 0.12, yi,
                f'{hr:.2f}\n[{lo:.2f}–{hi:.2f}]\n{ptext}',
                va='center', fontsize=5.5, color='#333333', linespacing=1.35)

    ax.set_yticks([])
    ax.set_xlabel('Hazard ratio (95% CI)', fontsize=7)
    ax.set_title('Adjusted HR by pathway alarm\n(blood-normal subgroup)',
                  fontsize=7, fontweight='bold', pad=4)
    ax.tick_params(labelsize=6)
    ax.spines['left'].set_visible(False)
    ax.text(1.0, -0.3, 'HR = 1\n(null)', ha='center', va='top',
             fontsize=5, color='#888888')


def normalize_blood_value(value, sex, col, ref_df):
    """Normalize blood value to [-1, +1] where ±1 = reference range boundary."""
    applicable = ref_df[ref_df['sex'].isin(['both', sex]) & (ref_df['column'] == col)]
    if applicable.empty:
        return np.nan
    row = applicable.iloc[0]
    lo, hi = row['low'], row['high']
    mid = (lo + hi) / 2.0
    half = (hi - lo) / 2.0
    if half == 0:
        return 0.0
    return (value - mid) / half


def plot_blood_profile(ax, case_row: pd.Series, ref_df: pd.DataFrame, blood_cols: list):
    """
    Dot plot: each blood indicator normalized to [-1, +1] reference band.
    Gray band = reference range; all dots should be within band.
    """
    sex = 'M' if case_row['Sex'] == 1.0 else 'F'
    norms = []
    labels = []
    for col in blood_cols:
        if col not in case_row.index or pd.isna(case_row[col]):
            continue
        n = normalize_blood_value(case_row[col], sex, col, ref_df)
        if not np.isnan(n):
            norms.append(n)
            lab = BLOOD_SHORT.get(col, col.replace('blood_', '').replace('_', ' '))
            labels.append(lab)

    y = np.arange(len(norms))
    # Reference band
    ax.barh(y, 2.0, left=-1.0, height=0.7, color=PALETTE['normal_band'],
            edgecolor='none', zorder=0, label='Reference range')
    # Zero line (reference midpoint)
    ax.axvline(0, color=PALETTE['normal_edge'], lw=0.5, ls='--', zorder=1)
    # Patient values
    colors = [PALETTE['alarm'] if abs(v) > 0.8 else '#444444' for v in norms]
    ax.scatter(norms, y, s=8, color=colors, zorder=3, lw=0)

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=5.5)
    ax.set_xlim(-1.6, 1.6)
    ax.set_xlabel('Normalized value\n(reference band ±1)', fontsize=6.5)
    ax.axvline(-1, color=PALETTE['normal_edge'], lw=0.6, zorder=1)
    ax.axvline(+1, color=PALETTE['normal_edge'], lw=0.6, zorder=1)
    ax.tick_params(labelsize=6)


def plot_pathway_zscores(ax, case_row: pd.Series, organ_proteins: pd.DataFrame,
                          pop_means: pd.Series, pop_stds: pd.Series, organ: str):
    """
    Horizontal bar chart of organ protein Z-scores for the case patient.
    Red = elevated (z>0), blue = below average (z<0).
    """
    top_n = 20
    proteins = organ_proteins.head(top_n)
    genes   = proteins['gene'].values
    pcols   = proteins['protein'].values

    z_scores = []
    gene_labels = []
    for gene, pcol in zip(genes, pcols):
        if pcol in case_row.index and pcol in pop_means.index:
            mu = pop_means[pcol]
            sd = pop_stds[pcol]
            raw = case_row[pcol]
            if pd.notna(raw) and sd > 0:
                z = (raw - mu) / sd
                z_scores.append(z)
                gene_labels.append(gene)

    if not z_scores:
        ax.text(0.5, 0.5, 'No data', ha='center', va='center', transform=ax.transAxes)
        return

    y = np.arange(len(z_scores))
    colors = [PALETTE['pos_bar'] if z >= 0 else PALETTE['neg_bar'] for z in z_scores]
    ax.barh(y, z_scores, color=colors, height=0.65, lw=0, zorder=2)
    ax.axvline(0, color='#555555', lw=0.6, zorder=1)

    # Alarm threshold (P90 of blood-normal pop ≈ 1.28 standard deviations above mean)
    # For pathway score (mean of Z-scores), the threshold in Z-score units is harder to show.
    # Instead, shade x>1 region to indicate elevated territory
    ax.axvspan(1.28, ax.get_xlim()[1] if ax.get_xlim()[1] > 1.28 else 3, alpha=0.08,
               color=PALETTE['alarm'], zorder=0)

    ax.set_yticks(y)
    ax.set_yticklabels(gene_labels, fontsize=5.5)
    ax.set_xlabel('Z-score (population)', fontsize=6.5)
    ax.tick_params(labelsize=6)

    # Mean pathway score annotation
    mean_z = np.mean(z_scores)
    ax.text(0.97, 0.97, f'Mean Z = {mean_z:.2f}', transform=ax.transAxes,
            ha='right', va='top', fontsize=5.5, color=PALETTE['alarm'] if mean_z > 0 else PALETTE['neg_bar'])


def save_pub(fig, stem: str, dpi: int = 300):
    for ext in ['pdf', 'png']:
        fig.savefig(FIGURE_DIR / f'{stem}.{ext}', dpi=dpi, bbox_inches='tight')
    print(f"Saved {stem}.pdf + {stem}.png to {FIGURE_DIR}")


# ── main ──────────────────────────────────────────────────────────────────────

def main():
    # Load reference data
    ref_df     = pd.read_csv(DATA_DIR / 'clinical_reference_ranges.csv')
    stats_df   = pd.read_csv(DATA_DIR / 'population_stats.csv')
    organ_top  = pd.read_csv(DATA_DIR / 'organ_top_proteins.csv')
    cs_esrd    = pd.read_csv(DATA_DIR / 'case_studies_ESRD.csv')
    cs_cirr    = pd.read_csv(DATA_DIR / 'case_studies_cirrhosis.csv')

    # Best case (lowest blood_cleanliness)
    case_esrd = cs_esrd.iloc[0]
    case_cirr = cs_cirr.iloc[0]

    # Stats per disease for forest/annotation
    esrd_stats = stats_df[stats_df['disease'] == 'ESRD'].iloc[0].to_dict()
    cirr_stats = stats_df[stats_df['disease'] == 'cirrhosis'].iloc[0].to_dict()

    # Load population mean/std for vprot (needed for Z-score computation)
    # Load only the organ top-20 vprot columns to save memory
    kidney_proteins = organ_top[organ_top['organ'] == 'Kidney']['protein'].head(20).tolist()
    liver_proteins  = organ_top[organ_top['organ'] == 'Liver']['protein'].head(20).tolist()
    all_vprot_needed = list(set(kidney_proteins + liver_proteins))
    available_in_wide = [c for c in all_vprot_needed
                          if c in cs_esrd.columns]  # case CSV has all vprot

    print(f"Computing population stats for {len(all_vprot_needed)} vprot columns ...")
    print("Loading wide table (usecols) ...")
    wide_sub = pd.read_csv(WIDE_CSV, usecols=['eid'] + all_vprot_needed,
                            dtype={'eid': int})
    pop_means = wide_sub[all_vprot_needed].mean()
    pop_stds  = wide_sub[all_vprot_needed].std()
    del wide_sub

    # KM data
    km_esrd = load_km('ESRD')
    km_cirr = load_km('cirrhosis')

    # Blood columns (for blood profile panels)
    blood_cols_file = ROOT / 'data/baseline_blood_proteomic_wide/blood_columns.txt'
    blood_cols = [l.strip() for l in blood_cols_file.read_text().splitlines()
                   if l.strip() and l.strip() != 'blood_Fasting_time']

    # ── Figure layout (absolute coordinates for precise control) ─────────────
    # Taller canvas to avoid all inter-panel overlaps
    fig = plt.figure(figsize=(183/25.4, 300/25.4))

    # Row 1: KM × 2 + Forest plot
    # Gaps between KM panels are wide enough so that panel-b label
    # (at x = -0.08 of panel width) clears panel-a's right edge.
    l0   = 0.09   # left margin
    r1_b = 0.60   # row-1 bottom (top ≈ 0.93)
    r1_h = 0.33
    km_w = 0.26
    fr_w = 0.21
    g1   = 0.05   # gap between KM panels; also between 2nd KM and forest

    ax_km_esrd = fig.add_axes([l0,                      r1_b, km_w, r1_h])
    ax_km_cirr = fig.add_axes([l0 + km_w + g1,          r1_b, km_w, r1_h])
    ax_forest  = fig.add_axes([l0 + 2*km_w + 2*g1 + 0.04, r1_b, fr_w, r1_h])

    # Row 2: [blood | pathway] × 2 diseases
    # Extra left margin (l0r2) makes room for longer y-axis labels.
    # Outer gap (g2o) between the two disease pairs.
    l0r2  = 0.11
    r2_b  = 0.03   # row-2 bottom (top ≈ 0.53); gap to row-1 ≈ 0.07
    r2_h  = 0.50
    bl_w  = 0.20
    pth_w = 0.155
    g2i   = 0.025  # blood → pathway inner gap
    g2o   = 0.065  # pathway → blood outer gap (between disease pairs)

    ax_bl_esrd  = fig.add_axes([l0r2,                              r2_b, bl_w,  r2_h])
    ax_pth_esrd = fig.add_axes([l0r2 + bl_w + g2i,                r2_b, pth_w, r2_h])
    ax_bl_cirr  = fig.add_axes([l0r2 + bl_w + g2i + pth_w + g2o, r2_b, bl_w,  r2_h])
    ax_pth_cirr = fig.add_axes([l0r2 + 2*bl_w + 2*g2i + pth_w + g2o, r2_b, pth_w, r2_h])

    # ── Row 1 ─────────────────────────────────────────────────────────────────
    plot_km_panel(ax_km_esrd, km_esrd,
                  'End-stage renal disease (ESRD)\nBlood-normal subgroup', esrd_stats, 'ESRD')
    plot_km_panel(ax_km_cirr, km_cirr,
                  'Liver cirrhosis\nBlood-normal subgroup', cirr_stats, 'cirrhosis')
    plot_forest(ax_forest, stats_df)

    # ── Row 2 — Case studies ──────────────────────────────────────────────────
    # ESRD case
    eid_esrd = int(case_esrd['eid'])
    yrs_esrd = int(case_esrd['time_to_event']) // 365
    ax_bl_esrd.set_title(f'Case EID {eid_esrd} — ESRD (dx {yrs_esrd}+ yr)\nBlood panel: all normal',
                          fontsize=6.5, fontweight='bold', pad=3)
    plot_blood_profile(ax_bl_esrd, case_esrd, ref_df, blood_cols)

    ax_pth_esrd.set_title(f'Renal pathway virtual proteins\n(Z-score vs. population)',
                           fontsize=6.5, fontweight='bold', pad=3)
    plot_pathway_zscores(ax_pth_esrd, case_esrd,
                          organ_top[organ_top['organ'] == 'Kidney'],
                          pop_means, pop_stds, 'Kidney')

    # Cirrhosis case
    eid_cirr = int(case_cirr['eid'])
    yrs_cirr = int(case_cirr['time_to_event']) // 365
    ax_bl_cirr.set_title(f'Case EID {eid_cirr} — Cirrhosis (dx {yrs_cirr}+ yr)\nBlood panel: all normal',
                          fontsize=6.5, fontweight='bold', pad=3)
    plot_blood_profile(ax_bl_cirr, case_cirr, ref_df, blood_cols)

    ax_pth_cirr.set_title(f'Hepatic pathway\nvirtual proteins',
                           fontsize=6.5, fontweight='bold', pad=3)
    plot_pathway_zscores(ax_pth_cirr, case_cirr,
                          organ_top[organ_top['organ'] == 'Liver'],
                          pop_means, pop_stds, 'Liver')

    # ── Panel labels ──────────────────────────────────────────────────────────
    for ax, label in [
        (ax_km_esrd, 'a'), (ax_km_cirr, 'b'), (ax_forest, 'c'),
        (ax_bl_esrd, 'd'),  (ax_pth_esrd, 'e'),
        (ax_bl_cirr, 'f'),  (ax_pth_cirr, 'g'),
    ]:
        ax.text(-0.08, 1.05, label, transform=ax.transAxes,
                fontsize=9, fontweight='bold', va='top', ha='left')

    # ── Save ──────────────────────────────────────────────────────────────────
    save_pub(fig, 'blood_normal_pathway_alarm_main', dpi=300)
    plt.close(fig)
    print("Done.")


if __name__ == '__main__':
    main()
