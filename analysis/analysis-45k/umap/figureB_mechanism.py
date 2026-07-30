"""
Figure B — blood-normal mechanism map (residualized).

Question (different from Figure A): when blood biomarkers are silent, does the
virtual proteome STILL encode disease-risk structure — as a *graded* axis rather
than the sex/age split that dominates the raw map?

Recipe (appendix B of protdiff_latent_map_plotting_instruction.md):
  1. Restrict to the blood-normal subgroup (same definition as the main analysis;
     ~42.6% / 40.7% — consistent with analysis-450k/blood_normal_pathway_alarm).
  2. Residualize: for each vprot_i, fit OLS  vprot_i ~ Age + Sex + BMI  WITHIN the
     subgroup, keep the residual r_vprot_i. This removes the known age/sex main
     axes so the leftover risk-correlated structure can surface.
  3. Embed the residuals (still unsupervised): StandardScaler -> PCA(50) ->
     UMAP(n_neighbors=30, min_dist=0.1, euclidean), seed=42. No outcome ever
     enters the fit.
  4. Organ scores use RAW vprot (not residuals) so "organ pathway burden" stays
     interpretable; only the embedding uses residuals.

Three panels (each standalone PDF+PNG, plus a 2x3 combined figure):
  B1  residualized map coloured by organ score (magma) + Spearman + sex silhouette
  B2  per-cell incident RATE (n>=MIN_CELL only) + cross-cell rate~score corr + OR/HR
  B3  1-D control: organ-score distribution, future-case vs non-case + AUC, and the
      honest 2-D-vs-1-D test (does the UMAP coordinate add anything over the score?)

Reuses umap_latent_map.py for data loading, blood-normal flagging, organ scores,
outcomes, OR/HR, plotting primitives and statistics.

Usage:
  python figureB_mechanism.py --cohort 450k
  python figureB_mechanism.py --cohort 45k
  optional: --fit-n 100000 --force
"""
from __future__ import annotations
import argparse
import json
import pickle
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D

from scipy import stats as sstats
from scipy.stats import binned_statistic_2d
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.pipeline import Pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
import umap

import umap_latent_map as ulm   # sibling module (same umap/ folder)

SEED = ulm.SEED
MIN_CELL = 20          # minimum blood-normal individuals per cell to colour a rate
GRID = 26              # square-bin grid for the incident-rate map / cross-cell stats

# organ -> (disease, raw-vprot score column, panel file)
ORGAN_SETS = {
    "default": {
        "renal":   ("ESRD",      "renal_score",   "renal_panel.txt"),
        "hepatic": ("cirrhosis", "hepatic_score", "hepatic_panel.txt"),
    },
    # T2D has no single-tissue HPA organ; the adipose panel (HPA, atlas-based,
    # NOT outcome-derived -> no circularity) is the canonical metabolic axis.
    "t2d": {
        "metabolic": ("diabetes_t2", "metabolic_score", "adipose_panel.txt"),
    },
}
ORGANS = ORGAN_SETS["default"]   # selected in main() by --organ-set
DZ_LABEL = {"ESRD": "ESRD", "cirrhosis": "cirrhosis", "diabetes_t2": "T2D"}
ORGAN_LABEL = {"renal": "renal", "hepatic": "hepatic", "metabolic": "metabolic (adipose)"}
SUMMARY_STEM = {"default": "figureB_summary_2x3", "t2d": "figureB_summary_T2D"}


# ── residualisation ───────────────────────────────────────────────────────────
def residualize(bn: pd.DataFrame, vprot: list[str], log) -> tuple[np.ndarray, np.ndarray]:
    """OLS-residualise every vprot on [1, Age, Sex, BMI] WITHIN the subgroup.
    Returns (R float32 [m, P], keep_mask over bn rows)."""
    cov = bn[["Age", "Sex", "BMI"]].to_numpy(np.float64)
    keep = np.isfinite(cov).all(axis=1)
    n_drop = int((~keep).sum())
    if n_drop:
        log(f"  [resid] dropped {n_drop} rows with missing Age/Sex/BMI")
    Z = np.column_stack([np.ones(keep.sum()), cov[keep]])          # [m, 4]
    V = bn.loc[keep, vprot].to_numpy(np.float64)                   # [m, P]
    beta, *_ = np.linalg.lstsq(Z, V, rcond=None)                   # [4, P]
    R = V - Z @ beta
    # how much variance the covariates removed (sanity)
    var_removed = 1.0 - (R.var(axis=0).sum() / V.var(axis=0).sum())
    log(f"  [resid] residualised {len(vprot)} vprot on Age+Sex+BMI within blood-normal "
        f"(m={keep.sum():,}); covariates removed {var_removed:.1%} of total vprot variance")
    return R.astype(np.float32), keep


# ── residual embedding (fit on residuals only; no outcome enters) ─────────────
def build_resid_embedding(R, eids, fit_n, art_dir, log, force=False):
    coords_p = art_dir / "bn_umap_coords.parquet"
    reducer_p = art_dir / "bn_reducer.pkl"
    if coords_p.exists() and reducer_p.exists() and not force:
        log(f"  [resid-embed] cache hit -> {coords_p.name}")
        coords = pd.read_parquet(coords_p)
        with open(reducer_p, "rb") as f:
            reducer = pickle.load(f)
        # rebuild row order: coords is in eid order of R
        return coords, reducer
    n = len(R)
    rng = np.random.RandomState(SEED)
    fit_idx = np.arange(n) if n <= fit_n else rng.choice(n, fit_n, replace=False)
    log(f"  [resid-embed] FIT on residual vprot ONLY | n_fit={len(fit_idx):,} | "
        f"StandardScaler -> PCA(50) -> UMAP(30,0.1,euclidean)")
    reducer = Pipeline([
        ("scaler", StandardScaler()),
        ("pca", PCA(n_components=50, random_state=SEED)),
        ("umap", umap.UMAP(n_neighbors=30, min_dist=0.1, metric="euclidean",
                           random_state=SEED, n_jobs=1)),
    ])
    reducer.fit(R[fit_idx])
    log(f"  [resid-embed] transform all blood-normal n={n:,}")
    emb = reducer.transform(R)
    coords = pd.DataFrame({"eid": eids,
                           "umap_x": emb[:, 0].astype("float32"),
                           "umap_y": emb[:, 1].astype("float32")})
    coords.to_parquet(coords_p, index=False)
    with open(reducer_p, "wb") as f:
        pickle.dump(reducer, f)
    log(f"  [resid-embed] saved {coords_p.name} + {reducer_p.name}")
    return coords, reducer


# ── B-panel 1: residual map coloured by organ score ───────────────────────────
def panel_b1(coords, score, organ, sex_sil_main, sex_sil_resid, xlim, ylim,
             panel, fig_dir, log, stats):
    s = ulm.spearman_xy(score, coords["umap_x"].values, coords["umap_y"].values,
                        log, f"B1 {organ} score (residual map)")
    stats[f"b1_{organ}"] = dict(spearman=s, sex_sil_main=sex_sil_main,
                                sex_sil_resid=sex_sil_resid)
    ol = ORGAN_LABEL.get(organ, organ)
    fig, ax = plt.subplots(figsize=(92/25.4, 84/25.4))
    vmin, vmax = np.nanpercentile(score, [2, 98])
    ulm.hexbin_continuous(ax, coords["umap_x"], coords["umap_y"], score, "magma",
                          label=f"{ol} score (z, raw vprot)", vmin=vmin, vmax=vmax)
    ulm.style_umap_ax(ax, xlim, ylim,
                      f"Blood-normal, Age/Sex/BMI-residualised\n{ol.capitalize()} pathway score",
                      panel)
    ax.text(0.02, 0.02,
            f"Spearman $\\rho$ vs UMAP-1={s['rho_x']:+.2f}, UMAP-2={s['rho_y']:+.2f}\n"
            f"sex silhouette: raw map {sex_sil_main:+.2f} -> residual {sex_sil_resid:+.2f} "
            f"(~0 = sex regressed out)",
            transform=ax.transAxes, fontsize=5.0, va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85))
    ulm.save_panel(fig, fig_dir, f"figureB_panel1_{organ}", log)


# ── B-panel 2: where do future cases fall on the organ-risk axis ──────────────
def decile_gradient(score, inc):
    """Incidence per 1000 across organ-score deciles (robust to event rarity)."""
    dec = pd.qcut(score, 10, labels=False, duplicates="drop")
    rates = np.array([inc[dec == d].mean() * 1000 for d in range(int(np.nanmax(dec)) + 1)])
    d1, d10 = rates[0], rates[-1]
    ratio = (d10 / d1) if d1 > 0 else np.inf
    return rates, float(d1), float(d10), float(ratio)


def panel_b2(coords, score, incident, organ, dz, or_hr, xlim, ylim, panel,
             fig_dir, log, stats):
    """Per-cell raw incidence is power-limited for these rare diseases (logged as a
    documented null). The panel instead shows the organ-risk field (the axis from B1)
    with future-case KDE contours + case points, and reports the well-powered
    organ-score DECILE incidence gradient + top-decile OR / adjusted HR."""
    x = coords["umap_x"].values
    y = coords["umap_y"].values
    inc = np.asarray(incident, float)
    score = np.asarray(score, float)
    fin = np.isfinite(inc) & np.isfinite(score)
    x, y, inc, score = x[fin], y[fin], inc[fin], score[fin]
    case = inc == 1
    n_events = int(case.sum())
    dzl, ol = DZ_LABEL.get(dz, dz), ORGAN_LABEL.get(organ, organ)

    # well-powered backbone: decile incidence gradient
    rates, d1, d10, ratio = decile_gradient(score, inc)

    # documented power-limited per-cell stat
    rng = [[xlim[0], xlim[1]], [ylim[0], ylim[1]]]
    rate, *_ = binned_statistic_2d(x, y, inc, "mean", bins=GRID, range=rng)
    cnt, *_ = binned_statistic_2d(x, y, inc, "count", bins=GRID, range=rng)
    smean, *_ = binned_statistic_2d(x, y, score, "mean", bins=GRID, range=rng)
    valid = cnt >= MIN_CELL
    rho_cell = sstats.spearmanr(rate[valid], smean[valid]).correlation if valid.sum() > 5 else np.nan

    rat_str = f"×{ratio:.1f}" if np.isfinite(ratio) else "(bottom decile = 0 events)"
    log(f"  [stat] B2 {dz}: organ-score decile incidence/1000 D1={d1:.2f} -> D10={d10:.2f} "
        f"{rat_str}; per-cell rate map power-limited (cross-cell rho={rho_cell:+.2f}, "
        f"{n_events} events / {int(fin.sum()):,}).")
    stats[f"b2_{organ}"] = dict(disease=dz, decile_rate_per1000=[float(r) for r in rates],
                                d1=d1, d10=d10,
                                decile_ratio=(float(ratio) if np.isfinite(ratio) else None),
                                cross_cell_spearman=float(rho_cell), n_events=n_events,
                                or_hr=or_hr)

    fig, ax = plt.subplots(figsize=(96/25.4, 84/25.4))
    vmin, vmax = np.nanpercentile(score, [2, 98])
    hb = ax.hexbin(x, y, C=score, reduce_C_function=np.mean, gridsize=46, cmap="magma",
                   mincnt=6, vmin=vmin, vmax=vmax, linewidths=0)
    cb = plt.colorbar(hb, ax=ax, fraction=0.045, pad=0.02)
    cb.set_label(f"{ol} score (z)", fontsize=6)
    cb.ax.tick_params(labelsize=5.5)
    # future-case density contour (robust to rarity) + case points
    if n_events >= 20:
        kde = sstats.gaussian_kde(np.vstack([x[case], y[case]]))
        xx, yy = np.mgrid[xlim[0]:xlim[1]:90j, ylim[0]:ylim[1]:90j]
        zz = kde(np.vstack([xx.ravel(), yy.ravel()])).reshape(xx.shape)
        ax.contour(xx, yy, zz, levels=4, colors="#00E5FF", linewidths=0.8, alpha=0.95)
    _ps, _pa = (3, 0.22) if n_events > 1500 else (9, 0.9)   # thin out dense case clouds
    ax.scatter(x[case], y[case], s=_ps, c=ulm.DISEASE_COLORS.get(dz, "#CC3311"),
               linewidths=0.2 if n_events <= 1500 else 0, edgecolors="white",
               alpha=_pa, zorder=5)
    ulm.style_umap_ax(ax, xlim, ylim,
                      f"Future {dzl} vs {ol}-risk axis\n(cyan = case density)", panel)
    seg = ""
    if or_hr and "OR_topdecile" in or_hr:
        seg = f"top-decile OR={or_hr['OR_topdecile']:.2f} [{or_hr['OR_lo']:.2f}-{or_hr['OR_hi']:.2f}]"
        if "HR" in or_hr:
            seg += f"; adj.HR={or_hr['HR']:.2f}"
    ax.text(0.02, 0.02,
            f"{ol} score decile incidence/1000: D1={d1:.2f} → D10={d10:.2f} {rat_str}\n"
            f"{seg}\n{n_events} events / {int(fin.sum()):,} (per-cell rate power-limited, "
            f"ρ_cell={rho_cell:+.2f})",
            transform=ax.transAxes, fontsize=4.4, va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.9))
    ulm.save_panel(fig, fig_dir, f"figureB_panel2_{organ}", log)


# ── B-panel 3: 1-D control + 2-D-vs-1-D honesty test ──────────────────────────
def panel_b3(score_full, incident_full, coords_full, organ, dz, panel,
             fig_dir, log, stats):
    """score_full/incident_full over ALL blood-normal (max power). coords_full has
    matching umap_x/umap_y for the 2-D-vs-1-D test."""
    s = np.asarray(score_full, float)
    y = np.asarray(incident_full, float)
    m = np.isfinite(s) & np.isfinite(y)
    s, y = s[m], y[m]
    cases, noncases = s[y == 1], s[y == 0]
    auc1 = roc_auc_score(y, s)                         # univariate == AUC of score
    mwu_p = sstats.mannwhitneyu(cases, noncases, alternative="two-sided").pvalue \
        if len(cases) > 0 else np.nan

    # 2-D-vs-1-D: does adding the residual UMAP coordinate beat the score alone?
    ux = coords_full["umap_x"].values[m]
    uy = coords_full["umap_y"].values[m]
    X2 = np.column_stack([s, ux, uy])
    X2 = (X2 - X2.mean(0)) / (X2.std(0) + 1e-9)
    auc2 = np.nan
    try:
        lr = LogisticRegression(max_iter=500).fit(X2, y)
        auc2 = roc_auc_score(y, lr.predict_proba(X2)[:, 1])
    except Exception as e:
        log(f"  [stat] B3 {dz}: 2D logit failed ({e})")
    verdict = ("2-D adds negligibly over the 1-D score -> the 1-D panel suffices"
               if np.isfinite(auc2) and (auc2 - auc1) < 0.005
               else "2-D coordinate adds measurable separation over the 1-D score")
    log(f"  [stat] B3 {dz}: AUC(score)={auc1:.3f}, AUC(score+UMAP)={auc2:.3f} "
        f"(delta={auc2-auc1:+.3f}); cases={len(cases)}, MWU p={mwu_p:.2g}; {verdict}")
    med_c = float(np.median(cases)) if len(cases) else np.nan
    med_n = float(np.median(noncases))
    stats[f"b3_{organ}"] = dict(disease=dz, auc_score=float(auc1), auc_2d=float(auc2),
                                delta_auc=float(auc2 - auc1), mwu_p=float(mwu_p),
                                median_case=med_c, median_noncase=med_n,
                                n_cases=int(len(cases)), verdict=verdict)

    dzl, ol = DZ_LABEL.get(dz, dz), ORGAN_LABEL.get(organ, organ)
    fig, ax = plt.subplots(figsize=(92/25.4, 84/25.4))
    lo, hi = np.percentile(s, [0.5, 99.5])
    grid = np.linspace(lo, hi, 200)
    # non-cases (light fill) vs cases (line); KDE if enough cases else histogram
    knc = sstats.gaussian_kde(noncases)
    ax.fill_between(grid, knc(grid), color="#9ecae1", alpha=0.7, lw=0,
                    label=f"No {dzl} (n={len(noncases):,})")
    if len(cases) >= 10:
        kc = sstats.gaussian_kde(cases)
        ax.plot(grid, kc(grid), color=ulm.DISEASE_COLORS.get(dz, "#CC3311"), lw=1.6,
                label=f"Future {dzl} (n={len(cases)})")
    else:
        ax.hist(cases, bins=15, density=True, color=ulm.DISEASE_COLORS.get(dz, "#CC3311"),
                alpha=0.6, label=f"Future {dzl} (n={len(cases)})")
    ax.axvline(med_n, color="#3182bd", lw=0.8, ls="--")
    if np.isfinite(med_c):
        ax.axvline(med_c, color=ulm.DISEASE_COLORS.get(dz, "#CC3311"), lw=0.8, ls="--")
    ax.set_xlabel(f"{ol.capitalize()} pathway score (z)", fontsize=7)
    ax.set_ylabel("Density", fontsize=7)
    ax.set_title(f"1-D control: {ol} score by future {dzl}\n(blood-normal subgroup)",
                 fontsize=7.5, fontweight="bold", pad=3)
    ax.tick_params(labelsize=6)
    ax.legend(fontsize=5, loc="upper right")
    ax.text(-0.02, 1.04, panel, transform=ax.transAxes, fontsize=10,
            fontweight="bold", va="bottom", ha="right")
    ax.text(0.02, 0.97,
            f"AUC(score)={auc1:.3f}\nAUC(score+UMAP)={auc2:.3f} (Δ{auc2-auc1:+.3f})\n"
            f"MWU p={mwu_p:.2g}",
            transform=ax.transAxes, fontsize=4.8, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85))
    ulm.save_panel(fig, fig_dir, f"figureB_panel3_{organ}", log)


# ── combined grid (rows = organs, cols = B1/B2/B3) ────────────────────────────
def make_combined(bn, organs, xlim, ylim, fig_dir, stats, log, stem):
    nrow = len(organs)
    fig, axes = plt.subplots(nrow, 3, figsize=(210/25.4, 75/25.4 * nrow), squeeze=False)
    abc = "abcdefghij"
    for ri, organ in enumerate(organs):
        dz, score_col, _ = ORGANS[organ]
        dzl, ol = DZ_LABEL.get(dz, dz), ORGAN_LABEL.get(organ, organ)
        x, y = bn["umap_x"].values, bn["umap_y"].values
        score = bn[score_col].values
        inc = (bn[f"inc_{dz}"].values == 1).astype(float)
        case = inc == 1
        vmin, vmax = np.nanpercentile(score, [2, 98])

        # col 0: organ score hexbin
        ax = axes[ri, 0]
        hb = ax.hexbin(x, y, C=score, reduce_C_function=np.mean, gridsize=46,
                       cmap="magma", mincnt=6, vmin=vmin, vmax=vmax, linewidths=0)
        plt.colorbar(hb, ax=ax, fraction=0.045, pad=0.02).set_label(f"{ol} z", fontsize=5.5)
        ulm.style_umap_ax(ax, xlim, ylim, f"{ol.capitalize()} score (residual map)",
                          abc[ri * 3 + 0])

        # col 1: organ-risk field + future-case density contour (robust to rarity)
        ax = axes[ri, 1]
        hb = ax.hexbin(x, y, C=score, reduce_C_function=np.mean, gridsize=46, cmap="magma",
                       mincnt=6, vmin=vmin, vmax=vmax, linewidths=0)
        plt.colorbar(hb, ax=ax, fraction=0.045, pad=0.02).set_label(f"{ol} z", fontsize=5.5)
        if case.sum() >= 20:
            kde = sstats.gaussian_kde(np.vstack([x[case], y[case]]))
            xx, yy = np.mgrid[xlim[0]:xlim[1]:80j, ylim[0]:ylim[1]:80j]
            zz = kde(np.vstack([xx.ravel(), yy.ravel()])).reshape(xx.shape)
            ax.contour(xx, yy, zz, levels=4, colors="#00E5FF", linewidths=0.7, alpha=0.95)
        _ps, _pa = (2.5, 0.22) if case.sum() > 1500 else (6, 0.9)
        ax.scatter(x[case], y[case], s=_ps, c=ulm.DISEASE_COLORS.get(dz, "#CC3311"),
                   linewidths=0, edgecolors="white", alpha=_pa, zorder=5)
        b2 = stats.get(f"b2_{organ}", {})
        _r = b2.get("decile_ratio")
        _rs = f"×{_r:.1f}" if _r else f"D10={b2.get('d10', float('nan')):.1f}/1k"
        ulm.style_umap_ax(ax, xlim, ylim,
                          f"Future {dzl} (cyan=density)\ndecile incid. {_rs}",
                          abc[ri * 3 + 1])

        # col 2: 1-D control
        ax = axes[ri, 2]
        s = score[np.isfinite(score)]
        cases = score[(inc == 1) & np.isfinite(score)]
        noncases = score[(inc == 0) & np.isfinite(score)]
        lo, hi = np.percentile(s, [0.5, 99.5]); grid = np.linspace(lo, hi, 200)
        ax.fill_between(grid, sstats.gaussian_kde(noncases)(grid), color="#9ecae1",
                        alpha=0.7, lw=0, label=f"no {dzl}")
        if len(cases) >= 10:
            ax.plot(grid, sstats.gaussian_kde(cases)(grid),
                    color=ulm.DISEASE_COLORS.get(dz, "#CC3311"), lw=1.4, label=f"future {dzl}")
        else:
            ax.hist(cases, bins=12, density=True, color=ulm.DISEASE_COLORS.get(dz, "#CC3311"),
                    alpha=0.6, label=f"future {dzl} (n={len(cases)})")
        b3 = stats.get(f"b3_{organ}", {})
        ax.set_xlabel(f"{ol} score (z)", fontsize=6.5); ax.set_ylabel("Density", fontsize=6.5)
        ax.set_title(f"{ol} score by future {dzl}\nAUC={b3.get('auc_score',float('nan')):.3f} "
                     f"(+UMAP Δ{b3.get('delta_auc',float('nan')):+.3f})",
                     fontsize=6.8, fontweight="bold", pad=3)
        ax.tick_params(labelsize=6); ax.legend(fontsize=5, loc="upper right")
        ax.text(-0.02, 1.04, abc[ri * 3 + 2], transform=ax.transAxes, fontsize=10,
                fontweight="bold", va="bottom", ha="right")

    fig.suptitle("Figure B — blood-normal mechanism map: virtual proteome encodes a graded "
                 "organ-risk axis after Age/Sex/BMI residualisation\n"
                 "(unsupervised UMAP of residual vprot_* within blood-normal; no outcome in fit)",
                 fontsize=8, fontweight="bold", y=1.005)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    ulm.save_panel(fig, fig_dir, stem, log)


# ── main ──────────────────────────────────────────────────────────────────────
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["450k", "45k"])
    ap.add_argument("--organ-set", default="default", choices=list(ORGAN_SETS.keys()),
                    help="default = renal+hepatic (ESRD/cirrhosis); t2d = metabolic adipose (diabetes_t2)")
    ap.add_argument("--fit-n", type=int, default=100000)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    global ORGANS
    ORGANS = ORGAN_SETS[args.organ_set]
    suffix = "" if args.organ_set == "default" else f"_{args.organ_set}"

    root = ulm.find_root()
    out_dir = root / f"analysis/analysis-{args.cohort}/umap"
    art_dir = out_dir / "artifacts"
    fig_dir = out_dir / "figures"
    art_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)
    log = ulm.Logger(art_dir / f"figureB_stats_log{suffix}.txt")
    log(f"==== Figure B (residualised blood-normal mechanism) | cohort={args.cohort} | "
        f"organ-set={args.organ_set} | seed={SEED} ====")

    ref_csv = root / ("analysis/analysis-450k/blood_normal_pathway_alarm/output/"
                      "clinical_reference_ranges.csv")
    ref_df = pd.read_csv(ref_csv)

    df, cols = ulm.load_cohort(root, args.cohort, log)
    vprot = cols["vprot"]
    df["blood_normal"] = ulm.flag_blood_normal(df, ref_df, log)
    # raw-vprot organ/metabolic scores (B.2) for the selected organ set
    for organ, (dz, score_col, panel_file) in ORGANS.items():
        panel = ulm.load_list(out_dir / panel_file)
        df[score_col] = ulm.compute_organ_score(df, panel)
        log(f"[panel] {organ}: {len(panel)} vprot from {panel_file} -> {score_col}")
    out = ulm.load_outcomes(ulm.cohort_paths(root, args.cohort)[1], df["eid"].to_numpy(), log)
    df = df.merge(out, on="eid", how="left")

    rate = df["blood_normal"].mean()
    log(f"[B.0] blood-normal definition = 45 clinical reference ranges "
        f"(consistent with analysis-450k/blood_normal_pathway_alarm); "
        f"rate={rate:.1%} (n={int(df['blood_normal'].sum()):,}). "
        f"NOTE: not aligned to a 22.7% target — per user decision this is the canonical subgroup.")

    bn = df[df["blood_normal"]].reset_index(drop=True)

    # residualise + embed (residuals only; no outcome in fit)
    R, keep = residualize(bn, vprot, log)
    bn = bn.loc[keep].reset_index(drop=True)
    coords, reducer = build_resid_embedding(R, bn["eid"].to_numpy(), args.fit_n,
                                            art_dir, log, force=args.force)
    # align coords to bn row order by eid (robust)
    cidx = coords.set_index("eid")
    bn["umap_x"] = cidx["umap_x"].reindex(bn["eid"].values).to_numpy()
    bn["umap_y"] = cidx["umap_y"].reindex(bn["eid"].values).to_numpy()

    # sex silhouette: raw map (from Figure A stats) vs residual map
    emb50 = Pipeline(reducer.steps[:-1]).transform(R)
    sex_sil_resid = ulm.silhouette_by_label(emb50, bn["Sex"].to_numpy(), log,
                                            "B residual-map Sex")
    sex_sil_main = None
    fa = art_dir / "panel_stats.json"
    if fa.exists():
        try:
            sex_sil_main = json.loads(fa.read_text())["panel2_sex"]["silhouette"]
        except Exception:
            pass
    log(f"  [stat] sex silhouette raw map={sex_sil_main} -> residual map={sex_sil_resid:+.3f}")

    xlim, ylim = ulm._lims(bn.rename(columns={"umap_x": "umap_x", "umap_y": "umap_y"}))
    stats = {"blood_normal_rate": float(rate), "n_blood_normal": int(len(bn)),
             "sex_sil_main": sex_sil_main, "sex_sil_resid": float(sex_sil_resid)}

    for organ in ORGANS:
        dz, score_col, _ = ORGANS[organ]
        or_hr = ulm.compute_or_hr(df, dz, score_col, log)
        panel_b1(bn, bn[score_col].to_numpy(), organ, sex_sil_main, sex_sil_resid,
                 xlim, ylim, "a", fig_dir, log, stats)
        panel_b2(bn, bn[score_col].to_numpy(), (bn[f"inc_{dz}"].to_numpy() == 1),
                 organ, dz, or_hr, xlim, ylim, "b", fig_dir, log, stats)
        # confounding check: how much is the score just an adiposity/BMI proxy?
        bcol = bn[["BMI", score_col]].dropna()
        rho_bmi = float(sstats.spearmanr(bcol[score_col], bcol["BMI"]).correlation)
        stats[f"b2_{organ}"]["spearman_bmi"] = rho_bmi
        log(f"  [stat] B2 {organ}: score vs BMI Spearman={rho_bmi:+.3f} "
            f"(if crude OR>1 but adj.HR<1, the gradient is BMI-mediated)")
        panel_b3(bn[score_col].to_numpy(), (bn[f"inc_{dz}"].to_numpy() == 1), bn,
                 organ, dz, "c", fig_dir, log, stats)

    make_combined(bn, list(ORGANS.keys()), xlim, ylim, fig_dir, stats, log,
                  SUMMARY_STEM[args.organ_set])

    # artifacts
    score_cols = [sc for (_, sc, _) in ORGANS.values()]
    keepcols = ["eid", "umap_x", "umap_y", "Age", "Sex", "BMI"] + score_cols + \
               [c for c in bn.columns if c.startswith("inc_")]
    bn[keepcols].to_parquet(art_dir / f"bn_panel_data{suffix}.parquet", index=False)
    (art_dir / f"figureB_stats{suffix}.json").write_text(json.dumps(stats, indent=2, default=float))

    # captions
    panels_note = ("Organ panels: " + ", ".join(
        f"{ORGAN_LABEL.get(o, o)}={len(ulm.load_list(out_dir / ORGANS[o][2]))} vprot"
        for o in ORGANS) + ".")
    circ = ("" if args.organ_set != "t2d" else
            " NOTE: the adipose panel is HPA atlas-based (not selected on T2D) — no "
            "circularity; the AUC/decile gradient are honest in-cohort associations.")
    cap = [f"# Figure B — blood-normal mechanism map ({args.cohort}, organ-set={args.organ_set})\n",
           f"Blood-normal subgroup (45 clinical reference ranges; rate={rate:.1%}, "
           f"n={len(bn):,}). For each vprot_i, residual of OLS `vprot_i ~ Age+Sex+BMI` "
           f"fit WITHIN the subgroup; residuals embedded by StandardScaler→PCA(50)→"
           f"UMAP(30,0.1,euclidean,seed={SEED}). {panels_note} Scores use RAW vprot. "
           f"No outcome in fit.{circ}",
           f"Sex silhouette collapses from raw map {sex_sil_main} to residual "
           f"{sex_sil_resid:+.3f} (≈0 ⇒ sex axis regressed out)."]
    for organ in ORGANS:
        dz, score_col, _ = ORGANS[organ]
        b1, b2, b3 = stats.get(f"b1_{organ}", {}), stats.get(f"b2_{organ}", {}), stats.get(f"b3_{organ}", {})
        sp = b1.get("spearman", {})
        orh = b2.get("or_hr") or {}
        _r = b2.get("decile_ratio")
        _rs = f"(×{_r:.1f})" if _r else "(bottom decile=0 events)"
        cap.append(
            f"**{ORGAN_LABEL.get(organ, organ).capitalize()} / {DZ_LABEL.get(dz, dz)}.** "
            f"B1: organ-score Spearman ρ vs UMAP-1="
            f"{sp.get('rho_x', float('nan')):+.2f}, UMAP-2={sp.get('rho_y', float('nan')):+.2f} "
            f"(graded axis; sex regressed out). "
            f"B2: organ-score decile incidence/1000 D1={b2.get('d1', float('nan')):.2f}→"
            f"D10={b2.get('d10', float('nan')):.2f} {_rs}, "
            f"top-decile OR={orh.get('OR_topdecile', float('nan')):.2f}, "
            f"{b2.get('n_events', 0)} events — per-cell rate map power-limited "
            f"(cross-cell ρ={b2.get('cross_cell_spearman', float('nan')):+.2f}). "
            f"B3: AUC(score)={b3.get('auc_score', float('nan')):.3f}, "
            f"AUC(score+UMAP)={b3.get('auc_2d', float('nan')):.3f} "
            f"(Δ{b3.get('delta_auc', float('nan')):+.3f}) — {b3.get('verdict', '')}.")
        rb = b2.get("spearman_bmi")
        hr = orh.get("HR")
        if rb is not None and abs(rb) >= 0.3:
            note = f" Score–BMI Spearman={rb:+.2f}."
            if hr is not None and orh.get("OR_topdecile", 1) > 1 and hr < 1:
                note = (f" Score–BMI Spearman={rb:+.2f}: the crude gradient is largely an "
                        f"adiposity/BMI proxy — the age/sex/BMI-adjusted HR={hr:.2f} (<1) shows "
                        f"the score adds no T2D risk beyond BMI within blood-normal.")
            cap[-1] += note
    cap_name = "captions_figureB.md" if args.organ_set == "default" else f"captions_figureB{suffix}.md"
    (out_dir / cap_name).write_text("\n\n".join(cap) + "\n")
    log(f"[done] wrote {cap_name}")
    log("==== DONE ====")
    log.flush_to_disk()


if __name__ == "__main__":
    main()
