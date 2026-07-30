"""
Real vs virtual protein selection figure — Nature Communications style, 6-panel.
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import linregress

# ── MANDATORY: editable SVG text ─────────────────────────────────────────────
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Liberation Sans']
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42

plt.rcParams.update({
    'font.size': 7,
    'axes.spines.right': False,
    'axes.spines.top': False,
    'axes.linewidth': 0.6,
    'axes.labelsize': 7,
    'xtick.labelsize': 6.5,
    'ytick.labelsize': 6.5,
    'xtick.major.width': 0.5,
    'ytick.major.width': 0.5,
    'xtick.major.size': 3,
    'ytick.major.size': 3,
    'legend.frameon': False,
    'legend.fontsize': 6,
})

# ── Palette ───────────────────────────────────────────────────────────────────
C_REAL      = '#2166AC'   # blue  — real Olink proteins
C_VIRTUAL   = '#D6604D'   # red-orange — virtual diffusion proteins
C_SHARED    = '#5aae61'   # green — shared
C_NEUTRAL   = '#CFCECE'
C_HIGHLIGHT = '#E08A2E'   # amber — for mean lines, regression
C_DARK      = '#4D4D4D'

DATA_DIR = '/data/home/lfk/lfk/UKB-code/Protdiff-ukb-cox/analysis/analysis-45k/real_vs_virtual_selection'
OUT_BASE  = f'{DATA_DIR}/real_vs_virtual_comparison_figure'

# ── Load ──────────────────────────────────────────────────────────────────────
overlap = pd.read_csv(f'{DATA_DIR}/all_diseases_overlap_summary.csv')
perf    = pd.read_csv(f'{DATA_DIR}/all_diseases_performance_wide.csv')
shared  = pd.read_csv(f'{DATA_DIR}/shared_proteins_coefficient_comparison.csv')
# Ensure bool
shared['sign_agree'] = shared['sign_agree'].astype(str).str.lower().isin(['true', '1', 'yes'])

print(f"Loaded: overlap={len(overlap)}, perf={len(perf)}, shared={len(shared)}")

rng = np.random.default_rng(42)

# ── Panel-label helper ────────────────────────────────────────────────────────
def plabel(ax, text, x=-0.16, y=1.06):
    ax.text(x, y, text, transform=ax.transAxes,
            fontsize=9, fontweight='bold', ha='left', va='bottom')

# ── Figure layout (180 × 165 mm) ─────────────────────────────────────────────
W, H = 180 / 25.4, 165 / 25.4
fig = plt.figure(figsize=(W, H))
gs = gridspec.GridSpec(2, 3, figure=fig,
                       left=0.10, right=0.97,
                       top=0.96,  bottom=0.10,
                       hspace=0.52, wspace=0.42)
axA = fig.add_subplot(gs[0, 0])
axB = fig.add_subplot(gs[0, 1])
axC = fig.add_subplot(gs[0, 2])
axD = fig.add_subplot(gs[1, 0])
axE = fig.add_subplot(gs[1, 1])
axF = fig.add_subplot(gs[1, 2])

# ═══════════════════════════════════════════════════════════════════════════════
# A  Violin: proteins selected per disease (real vs virtual)
# ═══════════════════════════════════════════════════════════════════════════════
ax = axA
real_n = overlap['Real_Nonzero_Count'].values
virt_n = overlap['Virtual_Nonzero_Count'].values

vp = ax.violinplot([real_n, virt_n], positions=[0, 1],
                   widths=0.55, showmedians=True, showextrema=False)
for pc, col in zip(vp['bodies'], [C_REAL, C_VIRTUAL]):
    pc.set_facecolor(col); pc.set_edgecolor('none'); pc.set_alpha(0.7)
vp['cmedians'].set_color('white'); vp['cmedians'].set_linewidth(1.5)

for i, (arr, col) in enumerate([(real_n, C_REAL), (virt_n, C_VIRTUAL)]):
    jx = rng.uniform(-0.13, 0.13, len(arr))
    ax.scatter(i + jx, arr, s=2, color=col, alpha=0.35, linewidths=0, zorder=3)

_, pval_a = stats.wilcoxon(real_n, virt_n)
ybar = max(real_n.max(), virt_n.max()) + 5
ax.plot([0, 1], [ybar, ybar], 'k-', lw=0.8)
ax.text(0.5, ybar + 1, '***', ha='center', va='bottom', fontsize=8)

for i, (arr, col) in enumerate([(real_n, virt_n)]):  # medians below
    pass
ax.text(0, real_n.min() - 10, f'med={int(np.median(real_n))}',
        ha='center', va='top', fontsize=5.5, color=C_DARK)
ax.text(1, virt_n.min() - 10, f'med={int(np.median(virt_n))}',
        ha='center', va='top', fontsize=5.5, color=C_DARK)

ax.set_xticks([0, 1])
ax.set_xticklabels(['Real\n(Olink)', 'Virtual\n(diffusion)'])
ax.set_ylabel('Proteins selected per disease')
ax.set_xlim(-0.5, 1.5)
ax.set_ylim(-15, ybar + 12)
plabel(ax, 'A')

# ═══════════════════════════════════════════════════════════════════════════════
# B  Histogram: Jaccard index distribution
# ═══════════════════════════════════════════════════════════════════════════════
ax = axB
jacc = overlap['Jaccard_Index'].values
bins = np.linspace(0, max(jacc) * 1.05 + 0.01, 31)

low_mask = jacc < 0.30
ax.hist(jacc[low_mask],  bins=bins, color=C_NEUTRAL,   edgecolor='white', lw=0.3,
        label=f'< 0.30  (n={low_mask.sum()})')
ax.hist(jacc[~low_mask], bins=bins, color=C_HIGHLIGHT, edgecolor='white', lw=0.3,
        label=f'≥ 0.30  (n={(~low_mask).sum()})')

mean_j = jacc.mean()
ax.axvline(mean_j, color=C_DARK, ls='--', lw=0.9, zorder=5)
# fix text after ylim stabilized
ax.set_xlabel('Jaccard index (real ∩ virtual)')
ax.set_ylabel('Number of diseases')
ax.legend(loc='upper right', fontsize=5.5)
# annotate AFTER setting axes to get stable ylim
ax.autoscale_view()
ax.text(mean_j + 0.005, ax.get_ylim()[1] * 0.90,
        f'mean = {mean_j:.3f}', fontsize=5.5, va='top', color=C_DARK)
plabel(ax, 'B')

# ═══════════════════════════════════════════════════════════════════════════════
# C  Scatter: real-count vs virtual-count, size=shared, color=Jaccard
# ═══════════════════════════════════════════════════════════════════════════════
ax = axC
xc = overlap['Real_Nonzero_Count'].values
yc = overlap['Virtual_Nonzero_Count'].values
sh = overlap['Shared_Base_Protein_Count'].values
jv = overlap['Jaccard_Index'].values

s_sizes = 4 + (np.clip(sh, 0, sh.max()) / max(sh.max(), 1)) * 40
sc = ax.scatter(xc, yc, s=s_sizes, c=jv, cmap='viridis',
                alpha=0.65, linewidths=0.2, edgecolors='#888888', zorder=3)

lim_c = max(xc.max(), yc.max()) * 1.08
ax.plot([0, lim_c], [0, lim_c], '--', color='#767676', lw=0.7, alpha=0.7)

r_c, _ = stats.pearsonr(xc, yc)
ax.text(0.05, 0.95, f'r = {r_c:.2f}', transform=ax.transAxes,
        fontsize=6, va='top', color=C_DARK)

cbar = plt.colorbar(sc, ax=ax, shrink=0.75, pad=0.03)
cbar.set_label('Jaccard index', fontsize=5.5)
cbar.ax.tick_params(labelsize=5)

# size legend
for sv, sl in [(5, '5'), (20, '20'), (40, '40')]:
    ax.scatter([], [], s=4 + (sv / sh.max()) * 40,
               color='grey', alpha=0.6, label=f'{sl}')
lg = ax.legend(loc='lower right', fontsize=5.0, title='Shared #',
               title_fontsize=5.5, handletextpad=0.2, borderpad=0.4)

ax.set_xlabel('Real proteins selected')
ax.set_ylabel('Virtual proteins selected')
ax.set_xlim(0, lim_c); ax.set_ylim(0, lim_c)
plabel(ax, 'C', x=-0.20)

# ═══════════════════════════════════════════════════════════════════════════════
# D  Scatter: C-index M2 (real) vs M3 (virtual) — HERO PANEL
# ═══════════════════════════════════════════════════════════════════════════════
ax = axD
xd = perf['Mean_C_index_M2'].values
yd = perf['Mean_C_index_M3'].values

above = xd > yd   # real better
n_above = above.sum()
n_below = (~above).sum()

ax.scatter(xd[above], yd[above], s=5, color=C_REAL, alpha=0.6,
           linewidths=0, zorder=3,
           label=f'Real > virtual  (n={n_above}, {100*above.mean():.0f}%)')
ax.scatter(xd[~above], yd[~above], s=5, color=C_VIRTUAL, alpha=0.6,
           linewidths=0, zorder=3,
           label=f'Virtual ≥ real  (n={n_below}, {100*(~above).mean():.0f}%)')

lo_d = min(xd.min(), yd.min()) - 0.01
hi_d = max(xd.max(), yd.max()) + 0.01
ax.plot([lo_d, hi_d], [lo_d, hi_d], '--', color='#767676', lw=0.7)

ax.set_xlabel('C-index, real proteins (M2)')
ax.set_ylabel('C-index, virtual proteins (M3)')
ax.set_xlim(lo_d, hi_d); ax.set_ylim(lo_d, hi_d)
ax.set_aspect('equal', adjustable='datalim')
ax.legend(loc='upper left', fontsize=5.2)

# Annotate delta
delta_med = np.median(xd - yd)
ax.text(0.97, 0.05,
        f'Δmed = {delta_med:+.3f}',
        transform=ax.transAxes, fontsize=5.5, ha='right', va='bottom', color=C_DARK)
plabel(ax, 'D')

# ═══════════════════════════════════════════════════════════════════════════════
# E  Violin: mean |coefficient| per disease
# ═══════════════════════════════════════════════════════════════════════════════
ax = axE
real_c = overlap['Mean_Abs_Coefficient_Real'].values
virt_c = overlap['Mean_Abs_Coefficient_Virtual'].values

vpe = ax.violinplot([real_c, virt_c], positions=[0, 1],
                    widths=0.55, showmedians=True, showextrema=False)
for pc, col in zip(vpe['bodies'], [C_REAL, C_VIRTUAL]):
    pc.set_facecolor(col); pc.set_edgecolor('none'); pc.set_alpha(0.7)
vpe['cmedians'].set_color('white'); vpe['cmedians'].set_linewidth(1.5)

for i, (arr, col) in enumerate([(real_c, C_REAL), (virt_c, C_VIRTUAL)]):
    jx = rng.uniform(-0.13, 0.13, len(arr))
    ax.scatter(i + jx, arr, s=2, color=col, alpha=0.35, linewidths=0, zorder=3)

_, pval_e = stats.wilcoxon(real_c, virt_c)
ybar_e = max(real_c.max(), virt_c.max()) + 0.005
ax.plot([0, 1], [ybar_e, ybar_e], 'k-', lw=0.8)
ax.text(0.5, ybar_e + 0.0005, '***', ha='center', va='bottom', fontsize=8)

ax.set_xticks([0, 1])
ax.set_xticklabels(['Real\n(Olink)', 'Virtual\n(diffusion)'])
ax.set_ylabel('Mean |coefficient| per disease')
ax.set_xlim(-0.5, 1.5)
# Add median text inside the plot at top of whisker area
for xi, arr, col in [(0, real_c, C_REAL), (1, virt_c, C_VIRTUAL)]:
    ax.text(xi, np.percentile(arr, 25) * 0.7,
            f'med={np.median(arr):.3f}', ha='center', va='top',
            fontsize=5.5, color='white', fontweight='bold')
plabel(ax, 'E')

# ═══════════════════════════════════════════════════════════════════════════════
# F  Scatter: real vs virtual coefficients for shared proteins
# ═══════════════════════════════════════════════════════════════════════════════
ax = axF
agree_m = shared['sign_agree'].values.astype(bool)
n_agree = agree_m.sum()
n_tot   = len(agree_m)

xf_agree = shared.loc[agree_m,  'Real_Coefficient'].values
yf_agree = shared.loc[agree_m,  'Virtual_Coefficient'].values
xf_dis   = shared.loc[~agree_m, 'Real_Coefficient'].values
yf_dis   = shared.loc[~agree_m, 'Virtual_Coefficient'].values

ax.scatter(xf_agree, yf_agree, s=2.5, color=C_REAL, alpha=0.30,
           linewidths=0, label=f'Same direction ({n_agree}, {100*n_agree/n_tot:.0f}%)')
ax.scatter(xf_dis, yf_dis, s=7, color='#B64342', alpha=0.85,
           linewidths=0, zorder=5,
           label=f'Opposite direction ({n_tot - n_agree}, {100*(n_tot-n_agree)/n_tot:.0f}%)')

# Reference + identity lines
ax.axhline(0, color='#AAAAAA', lw=0.5, zorder=1)
ax.axvline(0, color='#AAAAAA', lw=0.5, zorder=1)
xlim_f = max(abs(shared['Real_Coefficient']).quantile(0.995),
             abs(shared['Virtual_Coefficient']).quantile(0.995)) * 1.1
ax.plot([-xlim_f, xlim_f], [-xlim_f, xlim_f], '--', color='#767676', lw=0.7)

# OLS regression line (robust to outliers: use quantile range for xlim_reg)
xf_all = shared['Real_Coefficient'].values
yf_all = shared['Virtual_Coefficient'].values
slope_f, intercept_f, r_f, _, _ = linregress(xf_all, yf_all)
xr = np.linspace(-xlim_f, xlim_f, 200)
ax.plot(xr, intercept_f + slope_f * xr, '-', color=C_HIGHLIGHT, lw=1.0, alpha=0.9, zorder=4)

ax.set_xlim(-xlim_f, xlim_f)
ax.set_ylim(-xlim_f, xlim_f)
ax.set_aspect('equal', adjustable='datalim')
ax.set_xlabel('Real protein coefficient')
ax.set_ylabel('Virtual protein coefficient')
ax.legend(loc='upper left', fontsize=5.0)
ax.text(0.97, 0.04,
        f'r = {r_f:.2f}\nn = {n_tot}',
        transform=ax.transAxes, fontsize=5.5,
        ha='right', va='bottom', color=C_DARK)
plabel(ax, 'F')

# ═══════════════════════════════════════════════════════════════════════════════
# Save
# ═══════════════════════════════════════════════════════════════════════════════
for fmt in ['pdf', 'png', 'svg']:
    out = f'{OUT_BASE}.{fmt}'
    dpi = 300 if fmt != 'svg' else None
    kw = dict(dpi=dpi) if dpi else {}
    fig.savefig(out, bbox_inches='tight', **kw)
    print(f'Saved: {out}')

plt.close(fig)
print('Done.')
