"""
ProtDiff virtual-protein latent map (UMAP) — multi-panel figure engine.

Hard rules (see protdiff_latent_map_plotting_instruction.md):
  * The MAIN map is fit ONLY on vprot_* (300 virtual proteins, z-scored).
    NO colored covariate (Age/Sex/blood-normal/organ score/outcome) ever
    enters the UMAP fit. Covariates are overlays computed AFTER embedding.
  * Every "gradient / separation" claim is backed by a computed statistic
    (Spearman rho, silhouette, kNN mixing, OR, adjusted HR) printed to the
    log and written into the figure caption.
  * Reproducible: SEED=42 across numpy / random / PCA / UMAP. Intermediate
    artifacts cached so the whole thing is one-command reproducible.

Cohorts:
  450k  -> baseline_blood_proteomic_wide_450k.csv  (no real proteins)
           panels: (1)Age (2)Sex (4)organ (5)blood-normal (6)incident
  45k   -> baseline_blood_proteomic_wide_45k.csv   (has prot_* real Olink)
           adds panel (3) real-vs-virtual fidelity co-embedding.

Usage:
  python umap_latent_map.py --cohort 450k
  python umap_latent_map.py --cohort 45k
  optional: --fit-n 100000 --display-n 150000 --force
"""
from __future__ import annotations
import argparse
import json
import pickle
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.colors import LogNorm

from scipy import stats as sstats
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.pipeline import Pipeline
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import silhouette_score
import umap

SEED = 42

# ── Nature-ish rcParams ───────────────────────────────────────────────────────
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
    "lines.linewidth": 1.0,
    "legend.frameon": False,
})

# Colorblind-safe categorical (Okabe-Ito) + highlight
SEX_COLORS = {0: "#0072B2", 1: "#D55E00"}   # 0=Female (blue), 1=Male (orange)
SOURCE_COLORS = {"real": "#117733", "virtual": "#882255"}
HIGHLIGHT = "#D85A30"
GRAY_BG = "#BFBFBF"
DISEASE_COLORS = {"ESRD": "#CC3311", "cirrhosis": "#EE7733", "diabetes_t2": "#009988"}


# ── infra ─────────────────────────────────────────────────────────────────────
def find_root() -> Path:
    p = Path(__file__).resolve()
    while not (p / "ReadME.md").exists():
        if p.parent == p:
            raise RuntimeError("project root (ReadME.md) not found")
        p = p.parent
    return p


class Logger:
    """Tee stdout to a stats log file so every reported statistic is persisted."""
    def __init__(self, path: Path):
        self.path = path
        self.lines: list[str] = []

    def __call__(self, *args):
        msg = " ".join(str(a) for a in args)
        print(msg, flush=True)
        self.lines.append(msg)

    def flush_to_disk(self):
        self.path.write_text("\n".join(self.lines) + "\n")


def load_list(path: Path) -> list[str]:
    return [l.strip() for l in path.read_text().splitlines() if l.strip()]


# ── data loading ──────────────────────────────────────────────────────────────
def cohort_paths(root: Path, cohort: str):
    bbpw = root / "data/baseline_blood_proteomic_wide"
    if cohort == "450k":
        wide = bbpw / "baseline_blood_proteomic_wide_450k.csv"
        cox = root / "data/cox_data_450k"
    elif cohort == "45k":
        wide = bbpw / "baseline_blood_proteomic_wide_45k.csv"
        cox = root / "data/cox_data_45k"
    else:
        raise ValueError(cohort)
    return wide, cox, bbpw


def load_cohort(root: Path, cohort: str, log: Logger):
    wide_csv, cox_dir, bbpw = cohort_paths(root, cohort)
    header = pd.read_csv(wide_csv, nrows=0).columns.tolist()
    vprot = [c for c in header if c.startswith("vprot_")]
    blood = [c for c in header if c.startswith("blood_") and c != "blood_Fasting_time"]
    prot = [c for c in header if c.startswith("prot_")]   # real Olink (45k only)
    base = [c for c in ["Age", "Sex", "BMI"] if c in header]

    usecols = ["eid"] + base + blood + vprot + prot
    dtype = {c: "float32" for c in usecols}
    dtype["eid"] = "int64"
    log(f"[load] reading {wide_csv.name} ({len(usecols)} cols) ...")
    df = pd.read_csv(wide_csv, usecols=usecols, dtype=dtype, engine="c")
    log(f"[load] {len(df):,} rows x {df.shape[1]} cols | "
        f"vprot={len(vprot)} blood={len(blood)} prot={len(prot)} base={base}")
    return df, dict(vprot=vprot, blood=blood, prot=prot, base=base)


# ── blood-normal flag (mirrors blood_normal_pathway_alarm/03) ─────────────────
def flag_blood_normal(df: pd.DataFrame, ref: pd.DataFrame, log: Logger) -> pd.Series:
    """True if ALL applicable blood markers fall within reference range.
    Missing -> not normal (conservative). Sex 0=F, 1=M."""
    normal = pd.Series(True, index=df.index)
    used = 0
    for col in ref["column"].unique():
        if col not in df.columns:
            log(f"  [blood-normal][WARN] {col} not in table, skipped")
            continue
        used += 1
        col_rules = ref[ref["column"] == col]
        col_ok = pd.Series(False, index=df.index)
        for _, r in col_rules.iterrows():
            if r["sex"] == "both":
                mask = pd.Series(True, index=df.index)
            elif r["sex"] == "M":
                mask = df["Sex"] == 1
            else:
                mask = df["Sex"] == 0
            vals = df[col]
            in_rng = vals.notna() & (vals >= r["low"]) & (vals <= r["high"])
            col_ok = col_ok | (mask & in_rng)
        normal &= col_ok
    log(f"  [blood-normal] applied {used} markers; "
        f"reference source = clinical_reference_ranges.csv (clinical + UKB P5-P95)")
    return normal


def compute_organ_score(df: pd.DataFrame, panel_cols: list[str]) -> pd.Series:
    """Population z-score each panel vprot within this cohort, then mean across panel."""
    cols = [c for c in panel_cols if c in df.columns]
    z = pd.DataFrame(index=df.index)
    for c in cols:
        mu, sd = df[c].mean(), df[c].std()
        if sd > 0:
            z[c] = (df[c] - mu) / sd
    return z.mean(axis=1)


# ── embedding (THE red line: fit on vprot_* only) ─────────────────────────────
def build_main_embedding(df, vprot, fit_n, display_n, art_dir, log, force=False):
    coords_p = art_dir / "umap_coords.parquet"
    reducer_p = art_dir / "reducer.pkl"
    rng = np.random.RandomState(SEED)
    n = len(df)

    # display subsample (seeded) — what we actually plot
    disp_idx = (np.arange(n) if n <= display_n
                else rng.choice(n, size=display_n, replace=False))
    disp_idx = np.sort(disp_idx)

    if coords_p.exists() and reducer_p.exists() and not force:
        log(f"[embed] cache hit -> {coords_p.name}")
        coords = pd.read_parquet(coords_p)
        with open(reducer_p, "rb") as f:
            reducer = pickle.load(f)
        return coords, reducer, disp_idx

    X = df[vprot].to_numpy(dtype=np.float32)
    nan_frac = float(np.isnan(X).mean())
    if nan_frac > 0:
        log(f"[embed] imputing vprot NaN (frac={nan_frac:.4g}) with column medians")
        med = np.nanmedian(X, axis=0)
        inds = np.where(np.isnan(X))
        X[inds] = np.take(med, inds[1])

    fit_idx = (np.arange(n) if n <= fit_n
               else rng.choice(n, size=fit_n, replace=False))
    log(f"[embed] FIT on vprot_* ONLY | n_fit={len(fit_idx):,} | "
        f"StandardScaler -> PCA(50) -> UMAP(n_neighbors=30,min_dist=0.1,euclidean)")
    reducer = Pipeline([
        ("scaler", StandardScaler()),
        ("pca", PCA(n_components=50, random_state=SEED)),
        ("umap", umap.UMAP(n_neighbors=30, min_dist=0.1, metric="euclidean",
                           random_state=SEED, n_jobs=1, verbose=False)),
    ])
    reducer.fit(X[fit_idx])
    evr = reducer.named_steps["pca"].explained_variance_ratio_[:50].sum()
    log(f"[embed] PCA50 explains {evr:.1%} of vprot variance")

    log(f"[embed] transform display sample n={len(disp_idx):,}")
    emb = reducer.transform(X[disp_idx])
    coords = pd.DataFrame({
        "eid": df["eid"].to_numpy()[disp_idx],
        "umap_x": emb[:, 0].astype("float32"),
        "umap_y": emb[:, 1].astype("float32"),
    })
    coords.to_parquet(coords_p, index=False)
    with open(reducer_p, "wb") as f:
        pickle.dump(reducer, f)
    log(f"[embed] saved {coords_p.name} + {reducer_p.name}")
    return coords, reducer, disp_idx


def pca50_space(reducer, X):
    """Project X through scaler+PCA only (the 50-D space UMAP saw)."""
    return Pipeline(reducer.steps[:-1]).transform(X)


# ── outcomes ──────────────────────────────────────────────────────────────────
OUTCOME_DISEASES = {
    "ESRD": "renal",
    "cirrhosis": "hepatic",
    "diabetes_t2": "metabolic",
}


def load_outcomes(cox_dir: Path, eids: np.ndarray, log: Logger) -> pd.DataFrame:
    base = pd.DataFrame({"eid": eids})
    for dz in OUTCOME_DISEASES:
        f = cox_dir / f"{dz}.csv"
        if not f.exists():
            log(f"  [outcome][WARN] {f.name} missing -> {dz} skipped")
            continue
        c = pd.read_csv(f, dtype={"eid": "int64"})
        c = c.rename(columns={"status": f"inc_{dz}", "time_to_event": f"t_{dz}"})
        n_ev = int(c[f"inc_{dz}"].sum())
        base = base.merge(c[["eid", f"inc_{dz}", f"t_{dz}"]], on="eid", how="left")
        log(f"  [outcome] {dz}: merged {c['eid'].nunique():,} eids, {n_ev:,} events")
    return base


# ── statistics helpers ────────────────────────────────────────────────────────
def spearman_xy(values, x, y, log, label):
    m = np.isfinite(values) & np.isfinite(x) & np.isfinite(y)
    rx = sstats.spearmanr(values[m], x[m]).correlation
    ry = sstats.spearmanr(values[m], y[m]).correlation
    dom = "UMAP-1" if abs(rx) >= abs(ry) else "UMAP-2"
    log(f"  [stat] {label}: Spearman rho vs UMAP-1={rx:+.3f}, vs UMAP-2={ry:+.3f} "
        f"(n={int(m.sum()):,}) -> stronger on {dom}")
    return dict(rho_x=float(rx), rho_y=float(ry), n=int(m.sum()), dominant=dom)


def silhouette_by_label(emb50, labels, log, label, max_n=5000):
    labels = np.asarray(labels)
    m = np.isfinite(labels)
    emb50, labels = emb50[m], labels[m]
    rng = np.random.RandomState(SEED)
    if len(labels) > max_n:
        idx = rng.choice(len(labels), max_n, replace=False)
        emb50, labels = emb50[idx], labels[idx]
    if len(np.unique(labels)) < 2:
        log(f"  [stat] {label}: silhouette n/a (single class)")
        return None
    s = float(silhouette_score(emb50, labels))
    log(f"  [stat] {label}: silhouette={s:+.3f} in PCA50 (n={len(labels):,}); "
        f"~0 = no global separation, higher = more separated")
    return s


def knn_mixing(emb50, labels, log, label, k=30, max_n=20000):
    """Mean fraction of k-NN sharing the same label (in PCA50).
    For 2 balanced classes: ~0.5 = perfectly mixed, ~1.0 = fully segregated."""
    labels = np.asarray(labels)
    rng = np.random.RandomState(SEED)
    if len(labels) > max_n:
        idx = rng.choice(len(labels), max_n, replace=False)
        emb50, labels = emb50[idx], labels[idx]
    nn = NearestNeighbors(n_neighbors=k + 1).fit(emb50)
    _, ind = nn.kneighbors(emb50)
    same = (labels[ind[:, 1:]] == labels[:, None]).mean()
    log(f"  [stat] {label}: same-source kNN fraction={same:.3f} (k={k}, PCA50, n={len(labels):,}); "
        f"0.5=perfectly mixed, 1.0=segregated")
    return float(same)


# ── plotting primitives ───────────────────────────────────────────────────────
def _lims(coords, pad=0.05):
    x, y = coords["umap_x"].values, coords["umap_y"].values
    xr, yr = x.max() - x.min(), y.max() - y.min()
    return ((x.min() - pad * xr, x.max() + pad * xr),
            (y.min() - pad * yr, y.max() + pad * yr))


def hexbin_continuous(ax, x, y, c, cmap, gridsize=60, mincnt=8, vmin=None, vmax=None,
                      label="", extent=None):
    hb = ax.hexbin(x, y, C=c, reduce_C_function=np.mean, gridsize=gridsize,
                   cmap=cmap, mincnt=mincnt, vmin=vmin, vmax=vmax,
                   linewidths=0, extent=extent)
    cb = plt.colorbar(hb, ax=ax, fraction=0.045, pad=0.02)
    cb.set_label(label, fontsize=6)
    cb.ax.tick_params(labelsize=5.5)
    return hb


def density_background(ax, x, y, gridsize=60, cmap="Greys", extent=None, alpha=1.0):
    ax.hexbin(x, y, gridsize=gridsize, cmap=cmap, mincnt=1, bins="log",
              linewidths=0, extent=extent, alpha=alpha)


def style_umap_ax(ax, xlim, ylim, title="", panel=None):
    ax.set_xlim(xlim); ax.set_ylim(ylim)
    ax.set_xlabel("UMAP-1", fontsize=6.5); ax.set_ylabel("UMAP-2", fontsize=6.5)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_aspect("equal", adjustable="box")
    if title:
        ax.set_title(title, fontsize=7.5, fontweight="bold", pad=3)
    if panel:
        ax.text(-0.02, 1.04, panel, transform=ax.transAxes, fontsize=10,
                fontweight="bold", va="bottom", ha="right")


def save_panel(fig, fig_dir: Path, stem: str, log: Logger):
    for ext in ("pdf", "png"):
        fig.savefig(fig_dir / f"{stem}.{ext}", dpi=300, bbox_inches="tight")
    log(f"  [fig] saved {stem}.pdf + {stem}.png")
    plt.close(fig)


from matplotlib.colors import LinearSegmentedColormap
SEX_CMAP = LinearSegmentedColormap.from_list("sex", ["#0072B2", "#F0F0F0", "#D55E00"])
SOURCE_CMAP = LinearSegmentedColormap.from_list("src", ["#117733", "#F0F0F0", "#882255"])


# ── co-embedding for the fidelity panel (45k only) ────────────────────────────
def build_coembed(df, vprot, prot, art_dir, log, fit_eids=60000, disp_eids=20000, force=False):
    """Method A: z-score real (prot_*) and virtual (vprot_*) within 45k, stack rows,
    co-embed with the same StandardScaler->PCA50->UMAP pipeline, colour by source.
    Mixing statistics are computed in PCA50 (high-D), not in the 2-D UMAP."""
    coords_p = art_dir / "coembed_coords.parquet"
    genes = [c[len("prot_"):] for c in prot]
    vmap = {c[len("vprot_"):]: c for c in vprot}
    paired = [(f"prot_{g}", vmap[g]) for g in genes if g in vmap]
    pcols = [a for a, _ in paired]
    vcols = [b for _, b in paired]
    log(f"[coembed] paired real/virtual genes: {len(paired)}")

    def zmat(cols):
        m = df[cols].to_numpy(dtype=np.float32)
        mu = np.nanmean(m, axis=0); sd = np.nanstd(m, axis=0); sd[sd == 0] = 1.0
        z = (m - mu) / sd
        z[np.isnan(z)] = 0.0
        return z

    R = zmat(pcols)   # real-z, (n, G)
    V = zmat(vcols)   # virtual-z, (n, G)  (same gene order)
    n = len(df)
    rng = np.random.RandomState(SEED)

    fit_sel = np.arange(n) if n <= fit_eids else rng.choice(n, fit_eids, replace=False)
    disp_sel = np.arange(n) if n <= disp_eids else rng.choice(n, disp_eids, replace=False)
    disp_sel = np.sort(disp_sel)

    Xfit = np.vstack([R[fit_sel], V[fit_sel]])
    reducer = Pipeline([
        ("scaler", StandardScaler()),
        ("pca", PCA(n_components=50, random_state=SEED)),
        ("umap", umap.UMAP(n_neighbors=30, min_dist=0.1, metric="euclidean",
                           random_state=SEED, n_jobs=1)),
    ])
    log(f"[coembed] fit on stacked rows n={Xfit.shape[0]:,} (real+virtual)")
    reducer.fit(Xfit)

    Xdisp = np.vstack([R[disp_sel], V[disp_sel]])
    emb = reducer.transform(Xdisp)
    m = len(disp_sel)
    coords = pd.DataFrame({
        "eid": np.concatenate([df["eid"].to_numpy()[disp_sel]] * 2),
        "umap_x": emb[:, 0].astype("float32"),
        "umap_y": emb[:, 1].astype("float32"),
        "source": ["real"] * m + ["virtual"] * m,
    })
    coords.to_parquet(coords_p, index=False)

    # mixing in PCA50 of the FIT stack (high-D, balanced)
    emb50 = Pipeline(reducer.steps[:-1]).transform(Xfit)
    src = np.array([0] * len(fit_sel) + [1] * len(fit_sel))
    mixing = knn_mixing(emb50, src, log, "Panel3 real-vs-virtual (PCA50)", k=30, max_n=20000)
    asw = silhouette_by_label(emb50, src, log, "Panel3 real-vs-virtual (PCA50)", max_n=5000)
    return coords, dict(mixing_same_source=mixing, asw_source=asw,
                        n_genes=len(paired), n_fit_pairs=int(len(fit_sel)))


# ── PANELS ────────────────────────────────────────────────────────────────────
def panel_age(coords, age, xlim, ylim, fig_dir, log, stats):
    s = spearman_xy(age, coords["umap_x"].values, coords["umap_y"].values, log, "Panel1 Age")
    stats["panel1_age"] = s
    fig, ax = plt.subplots(figsize=(90/25.4, 82/25.4))
    hexbin_continuous(ax, coords["umap_x"], coords["umap_y"], age, "viridis",
                      label="Mean age (years)")
    style_umap_ax(ax, xlim, ylim, "Age", "a")
    ax.text(0.02, 0.02, f"Spearman $\\rho$ vs UMAP-1 = {s['rho_x']:+.2f}, "
            f"UMAP-2 = {s['rho_y']:+.2f}\n(n={s['n']:,}; unsupervised on vprot_* only)",
            transform=ax.transAxes, fontsize=5.2, va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.8))
    save_panel(fig, fig_dir, "panel1_age", log)


def panel_sex(coords, sex, emb50_disp, xlim, ylim, fig_dir, log, stats):
    sil = silhouette_by_label(emb50_disp, sex, log, "Panel2 Sex")
    mix = knn_mixing(emb50_disp, sex, log, "Panel2 Sex")
    stats["panel2_sex"] = dict(silhouette=sil, same_sex_knn=mix)
    fig, ax = plt.subplots(figsize=(90/25.4, 82/25.4))
    hb = ax.hexbin(coords["umap_x"], coords["umap_y"], C=sex, reduce_C_function=np.mean,
                   gridsize=60, cmap=SEX_CMAP, mincnt=8, vmin=0, vmax=1, linewidths=0)
    cb = plt.colorbar(hb, ax=ax, fraction=0.045, pad=0.02,
                      ticks=[0, 0.5, 1])
    cb.ax.set_yticklabels(["Female", "0.5", "Male"], fontsize=5.5)
    cb.set_label("Bin sex composition", fontsize=6)
    style_umap_ax(ax, xlim, ylim, "Sex (0 = Female, 1 = Male)", "b")
    ax.text(0.02, 0.02, f"silhouette by sex = {sil:+.2f} (PCA50)\n"
            f"same-sex kNN = {mix:.2f} (0.5 mixed, 1 split)",
            transform=ax.transAxes, fontsize=5.2, va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.8))
    save_panel(fig, fig_dir, "panel2_sex", log)


def panel_realvirtual(coords, fid, fig_dir, log, stats):
    stats["panel3_fidelity"] = fid
    xlim, ylim = _lims(coords)
    is_v = (coords["source"] == "virtual").astype(float).values
    fig, ax = plt.subplots(figsize=(90/25.4, 82/25.4))
    hb = ax.hexbin(coords["umap_x"], coords["umap_y"], C=is_v, reduce_C_function=np.mean,
                   gridsize=55, cmap=SOURCE_CMAP, mincnt=4, vmin=0, vmax=1, linewidths=0)
    cb = plt.colorbar(hb, ax=ax, fraction=0.045, pad=0.02, ticks=[0, 0.5, 1])
    cb.ax.set_yticklabels(["Real", "mixed", "Virtual"], fontsize=5.5)
    cb.set_label("Bin source composition", fontsize=6)
    style_umap_ax(ax, xlim, ylim, "Real vs virtual (co-embedded)", "c")
    asw = fid["asw_source"]
    ax.text(0.02, 0.02,
            f"same-source kNN = {fid['mixing_same_source']:.2f} (0.5 = fully mixed)\n"
            f"ASW by source = {asw:+.2f} (~0 = indistinguishable)\n"
            f"computed in PCA50, n_genes={fid['n_genes']}",
            transform=ax.transAxes, fontsize=5.2, va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85))
    save_panel(fig, fig_dir, "panel3_real_vs_virtual", log)


def panel_organ(coords, score, organ_name, panel_letter, xlim, ylim, fig_dir, log, stats):
    s = spearman_xy(score, coords["umap_x"].values, coords["umap_y"].values,
                    log, f"Panel4 {organ_name} score")
    stats[f"panel4_{organ_name}"] = s
    fig, ax = plt.subplots(figsize=(90/25.4, 82/25.4))
    vmin, vmax = np.nanpercentile(score, [2, 98])
    hexbin_continuous(ax, coords["umap_x"], coords["umap_y"], score, "magma",
                      label=f"Mean {organ_name} score (z)", vmin=vmin, vmax=vmax)
    style_umap_ax(ax, xlim, ylim, f"{organ_name.capitalize()} pathway score", panel_letter)
    ax.text(0.02, 0.02, f"Spearman $\\rho$ vs UMAP-1 = {s['rho_x']:+.2f}, "
            f"UMAP-2 = {s['rho_y']:+.2f}", transform=ax.transAxes, fontsize=5.2,
            va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.8))
    save_panel(fig, fig_dir, f"panel4_organ_{organ_name}", log)


def panel_blood_normal(coords, bn, renal, hepatic, xlim, ylim, fig_dir, log, stats,
                       full_bn=None, full_renal=None, full_hepatic=None):
    bn = np.asarray(bn).astype(bool)
    # headline rate on full cohort if provided
    rate = float(np.mean(full_bn if full_bn is not None else bn))
    rr = full_renal if full_renal is not None else renal
    hh = full_hepatic if full_hepatic is not None else hepatic
    fb = np.asarray(full_bn if full_bn is not None else bn).astype(bool)
    p = dict(blood_normal_rate=rate,
             renal_P50_bn=float(np.nanpercentile(rr[fb], 50)),
             renal_P90_bn=float(np.nanpercentile(rr[fb], 90)),
             hepatic_P50_bn=float(np.nanpercentile(hh[fb], 50)),
             hepatic_P90_bn=float(np.nanpercentile(hh[fb], 90)),
             n_blood_normal=int(fb.sum()))
    stats["panel5_blood_normal"] = p
    log(f"  [stat] Panel5 blood-normal rate={rate:.1%} (n={int(fb.sum()):,}); "
        f"renal score within BN P50={p['renal_P50_bn']:+.2f} P90={p['renal_P90_bn']:+.2f}; "
        f"hepatic P50={p['hepatic_P50_bn']:+.2f} P90={p['hepatic_P90_bn']:+.2f}")

    fig, ax = plt.subplots(figsize=(90/25.4, 82/25.4))
    density_background(ax, coords["umap_x"][~bn], coords["umap_y"][~bn],
                       cmap="Greys", alpha=0.9)
    # blood-normal as orange density on top
    ax.hexbin(coords["umap_x"][bn], coords["umap_y"][bn], gridsize=60, mincnt=1,
              bins="log", cmap="Oranges", linewidths=0, alpha=0.75)
    style_umap_ax(ax, xlim, ylim, "Blood-normal subgroup", "e")
    handles = [mpatches.Patch(color=GRAY_BG, label="Not blood-normal (density)"),
               mpatches.Patch(color=HIGHLIGHT, label=f"Blood-normal ({rate:.0%})")]
    ax.legend(handles=handles, loc="upper right", fontsize=5)
    ax.text(0.02, 0.02, f"Blood-normal still occupy high pathway tail:\n"
            f"renal P90={p['renal_P90_bn']:+.2f}, hepatic P90={p['hepatic_P90_bn']:+.2f} (z)",
            transform=ax.transAxes, fontsize=5.0, va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85))
    save_panel(fig, fig_dir, "panel5_blood_normal", log)


def compute_or_hr(full, dz, score_col, log):
    """Within blood-normal subgroup: OR (top-decile organ score vs rest) for incident dz,
    plus age/sex/BMI-adjusted Cox HR. Returns dict or None."""
    inc, tcol = f"inc_{dz}", f"t_{dz}"
    if inc not in full.columns or score_col not in full.columns:
        return None
    bn = full[full["blood_normal"]].copy()
    bn = bn.dropna(subset=[inc, score_col])
    if len(bn) < 100 or bn[inc].sum() < 5:
        log(f"  [stat] Panel6 {dz}: too few events for OR/HR")
        return dict(disease=dz, note="insufficient events")
    thr = bn[score_col].quantile(0.90)
    bn["high"] = (bn[score_col] >= thr).astype(int)
    a = int(((bn["high"] == 1) & (bn[inc] == 1)).sum())
    b = int(((bn["high"] == 1) & (bn[inc] == 0)).sum())
    c = int(((bn["high"] == 0) & (bn[inc] == 1)).sum())
    d = int(((bn["high"] == 0) & (bn[inc] == 0)).sum())
    # Haldane-corrected OR
    a_, b_, c_, d_ = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    orr = (a_ * d_) / (b_ * c_)
    se = np.sqrt(1/a_ + 1/b_ + 1/c_ + 1/d_)
    lo, hi = np.exp(np.log(orr) - 1.96 * se), np.exp(np.log(orr) + 1.96 * se)
    res = dict(disease=dz, score=score_col, n_bn=int(len(bn)),
               events_bn=int(bn[inc].sum()),
               OR_topdecile=float(orr), OR_lo=float(lo), OR_hi=float(hi),
               high_events=a, high_n=a + b, low_events=c, low_n=c + d)
    # adjusted HR
    try:
        from lifelines import CoxPHFitter
        cov = ["high", "Age", "Sex", "BMI"]
        fitdf = bn[[tcol, inc] + cov].dropna()
        cph = CoxPHFitter()
        cph.fit(fitdf, duration_col=tcol, event_col=inc, show_progress=False)
        row = cph.summary.loc["high"]
        res.update(HR=float(row["exp(coef)"]), HR_lo=float(row["exp(coef) lower 95%"]),
                   HR_hi=float(row["exp(coef) upper 95%"]), HR_p=float(row["p"]))
    except Exception as e:
        log(f"  [stat] Panel6 {dz}: Cox failed ({e})")
    log(f"  [stat] Panel6 {dz} (BN n={res['n_bn']:,}, events={res['events_bn']}): "
        f"OR(top-decile {score_col})={orr:.2f} [{lo:.2f}-{hi:.2f}]"
        + (f"; adj.HR={res['HR']:.2f} [{res['HR_lo']:.2f}-{res['HR_hi']:.2f}] p={res['HR_p']:.3g}"
           if "HR" in res else ""))
    return res


def panel_incident(coords, bn, inc_map, score_map, xlim, ylim, fig_dir, log, stats, or_hr):
    """Grey = blood-normal density; highlight = blood-normal future cases per disease.
    KDE contours compare blood-normal-healthy vs blood-normal-will-be-ESRD."""
    stats["panel6_incident"] = or_hr
    bn = np.asarray(bn).astype(bool)
    fig, ax = plt.subplots(figsize=(96/25.4, 82/25.4))
    density_background(ax, coords["umap_x"][bn], coords["umap_y"][bn], cmap="Greys")
    handles = [mpatches.Patch(color=GRAY_BG, label="Blood-normal (density)")]
    lbls = {"ESRD": "Future ESRD", "cirrhosis": "Future cirrhosis", "diabetes_t2": "Future T2D"}
    # draw rarest disease last (on top) so organ-matched payoff cases stay visible
    present = [(dz, bn & np.asarray(inc_map[dz]).astype(bool)) for dz in DISEASE_COLORS
               if dz in inc_map]
    present = [(dz, m) for dz, m in present if m.sum() > 0]
    present.sort(key=lambda t: t[1].sum(), reverse=True)
    for dz, mask in present:
        col = DISEASE_COLORS[dz]
        if dz == "diabetes_t2":   # abundant + no organ panel -> faint context layer
            ax.scatter(coords["umap_x"][mask], coords["umap_y"][mask], s=4, c=col,
                       linewidths=0, alpha=0.30, zorder=3)
        else:
            ax.scatter(coords["umap_x"][mask], coords["umap_y"][mask], s=16, c=col,
                       linewidths=0.25, edgecolors="white", alpha=0.95, zorder=6)
        handles.append(Line2D([0], [0], marker="o", color="none", markerfacecolor=col,
                              markersize=4, label=f"{lbls[dz]} (n={int(mask.sum())})"))
    # KDE contour: BN-healthy vs BN-future-ESRD
    try:
        from scipy.stats import gaussian_kde
        healthy = bn & ~np.asarray(inc_map.get("ESRD", np.zeros(len(bn))), bool)
        sick = bn & np.asarray(inc_map.get("ESRD", np.zeros(len(bn))), bool)
        if sick.sum() > 20:
            for msk, color in [(sick, DISEASE_COLORS["ESRD"])]:
                xy = np.vstack([coords["umap_x"][msk], coords["umap_y"][msk]])
                kde = gaussian_kde(xy)
                xx, yy = np.mgrid[xlim[0]:xlim[1]:80j, ylim[0]:ylim[1]:80j]
                zz = kde(np.vstack([xx.ravel(), yy.ravel()])).reshape(xx.shape)
                ax.contour(xx, yy, zz, levels=4, colors=color, linewidths=0.6, alpha=0.9)
    except Exception as e:
        log(f"  [fig] Panel6 KDE skipped ({e})")
    style_umap_ax(ax, xlim, ylim, "Incident disease in blood-normal", "f")
    ax.legend(handles=handles, loc="upper right", fontsize=4.6)
    # stats box
    lines = []
    for r in or_hr:
        if r is None or "OR_topdecile" not in r:
            continue
        seg = f"{r['disease']}: OR={r['OR_topdecile']:.2f}[{r['OR_lo']:.2f}-{r['OR_hi']:.2f}]"
        if "HR" in r:
            seg += f", adjHR={r['HR']:.2f}"
        lines.append(seg)
    if lines:
        ax.text(0.02, 0.02, "Top-decile organ score (blood-normal):\n" + "\n".join(lines),
                transform=ax.transAxes, fontsize=4.6, va="bottom", ha="left",
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85))
    save_panel(fig, fig_dir, "panel6_incident", log)


# ── 2x3 summary grid ──────────────────────────────────────────────────────────
def make_summary(coords, disp_df, emb50_disp, coembed, cohort, xlim, ylim,
                 fig_dir, stats, log):
    fig, axes = plt.subplots(2, 3, figsize=(200/25.4, 150/25.4))
    x, y = coords["umap_x"], coords["umap_y"]
    N = len(coords)

    # a Age
    ax = axes[0, 0]
    hb = ax.hexbin(x, y, C=disp_df["Age"], reduce_C_function=np.mean, gridsize=50,
                   cmap="viridis", mincnt=8, linewidths=0)
    plt.colorbar(hb, ax=ax, fraction=0.045, pad=0.02).set_label("Age", fontsize=5.5)
    style_umap_ax(ax, xlim, ylim, "Age", "a")

    # b Sex
    ax = axes[0, 1]
    hb = ax.hexbin(x, y, C=disp_df["Sex"], reduce_C_function=np.mean, gridsize=50,
                   cmap=SEX_CMAP, mincnt=8, vmin=0, vmax=1, linewidths=0)
    cb = plt.colorbar(hb, ax=ax, fraction=0.045, pad=0.02, ticks=[0, 1])
    cb.ax.set_yticklabels(["F", "M"], fontsize=5)
    style_umap_ax(ax, xlim, ylim, "Sex (0=F,1=M)", "b")

    # c real-vs-virtual (45k) OR placeholder (450k)
    ax = axes[0, 2]
    if coembed is not None:
        cc = coembed
        isv = (cc["source"] == "virtual").astype(float).values
        hb = ax.hexbin(cc["umap_x"], cc["umap_y"], C=isv, reduce_C_function=np.mean,
                       gridsize=45, cmap=SOURCE_CMAP, mincnt=4, vmin=0, vmax=1, linewidths=0)
        cb = plt.colorbar(hb, ax=ax, fraction=0.045, pad=0.02, ticks=[0, 1])
        cb.ax.set_yticklabels(["Real", "Virt"], fontsize=5)
        style_umap_ax(ax, _lims(cc)[0], _lims(cc)[1], "Real vs virtual", "c")
    else:
        ax.axis("off")
        ax.text(0.5, 0.5, "Real vs virtual fidelity\n(45k cohort only —\nsee analysis-45k/umap)",
                ha="center", va="center", fontsize=7, transform=ax.transAxes, color="#555555")
        ax.text(-0.02, 1.04, "c", transform=ax.transAxes, fontsize=10, fontweight="bold",
                va="bottom", ha="right")

    # d organ (renal)
    ax = axes[1, 0]
    vmin, vmax = np.nanpercentile(disp_df["renal_score"], [2, 98])
    hb = ax.hexbin(x, y, C=disp_df["renal_score"], reduce_C_function=np.mean, gridsize=50,
                   cmap="magma", mincnt=8, vmin=vmin, vmax=vmax, linewidths=0)
    plt.colorbar(hb, ax=ax, fraction=0.045, pad=0.02).set_label("Renal z", fontsize=5.5)
    style_umap_ax(ax, xlim, ylim, "Renal pathway score", "d")

    # e blood-normal
    ax = axes[1, 1]
    bn = disp_df["blood_normal"].values.astype(bool)
    ax.hexbin(x[~bn], y[~bn], gridsize=50, cmap="Greys", mincnt=1, bins="log", linewidths=0)
    ax.hexbin(x[bn], y[bn], gridsize=50, cmap="Oranges", mincnt=1, bins="log",
              linewidths=0, alpha=0.7)
    style_umap_ax(ax, xlim, ylim, "Blood-normal", "e")

    # f incident
    ax = axes[1, 2]
    ax.hexbin(x[bn], y[bn], gridsize=50, cmap="Greys", mincnt=1, bins="log", linewidths=0)
    inc_pres = [(dz, bn & (disp_df[f"inc_{dz}"].values == 1)) for dz in DISEASE_COLORS
                if f"inc_{dz}" in disp_df.columns]
    inc_pres = [(dz, m) for dz, m in inc_pres if m.sum() > 0]
    inc_pres.sort(key=lambda t: t[1].sum(), reverse=True)
    for dz, m in inc_pres:
        col = DISEASE_COLORS[dz]
        if dz == "diabetes_t2":
            ax.scatter(x[m], y[m], s=3, c=col, linewidths=0, alpha=0.28, zorder=3)
        else:
            ax.scatter(x[m], y[m], s=11, c=col, linewidths=0.2, edgecolors="white",
                       alpha=0.95, zorder=6)
    style_umap_ax(ax, xlim, ylim, "Incident (blood-normal)", "f")

    fig.suptitle(f"ProtDiff virtual-protein latent map — {cohort} cohort "
                 f"(N={N:,} display; UMAP unsupervised on vprot_* only, seed={SEED})",
                 fontsize=8, fontweight="bold", y=1.00)
    fig.tight_layout(rect=[0, 0, 1, 0.98])
    save_panel(fig, fig_dir, "summary_2x3", log)


def write_captions(stats, cohort, out_dir, panel_meta, log):
    lines = [f"# Virtual-protein latent map — {cohort} cohort\n",
             f"Embedding: StandardScaler -> PCA(50, seed={SEED}) -> "
             f"UMAP(n_neighbors=30, min_dist=0.1, euclidean, seed={SEED}); "
             f"**fit on `vprot_*` only** ({panel_meta['n_vprot']} virtual proteins, z-scored).",
             f"Display sample N = {panel_meta['display_n']:,} "
             f"(seeded subsample of {panel_meta['total_n']:,}).",
             f"Reference ranges: clinical_reference_ranges.csv (clinical + UKB P5–P95). "
             f"Organ panels: HPA v24 (renal={panel_meta['n_renal']} vprot, "
             f"hepatic={panel_meta['n_hepatic']} vprot).\n"]
    s = stats
    if "panel1_age" in s:
        p = s["panel1_age"]
        lines.append(f"**Panel a — Age (viridis hexbin).** Smooth gradient along the map; "
                     f"Spearman rho(Age, UMAP-1)={p['rho_x']:+.2f}, rho(Age, UMAP-2)={p['rho_y']:+.2f} "
                     f"(n={p['n']:,}); age tracks a principal axis (stronger on {p['dominant']}).")
    if "panel2_sex" in s:
        p = s["panel2_sex"]
        lines.append(f"**Panel b — Sex (0=Female).** silhouette by sex={p['silhouette']:+.2f} (PCA50), "
                     f"same-sex kNN fraction={p['same_sex_knn']:.2f} "
                     f"(0.5=mixed, 1=fully separated): a secondary sex-linked split.")
    if "panel3_fidelity" in s:
        p = s["panel3_fidelity"]
        lines.append(f"**Panel c — Real vs virtual (co-embedded, 45k).** "
                     f"same-source kNN={p['mixing_same_source']:.2f} (0.5=indistinguishable), "
                     f"ASW by source={p['asw_source']:+.2f}; computed in PCA50 over "
                     f"{p['n_genes']} paired proteins. Lower = real & virtual overlap = higher fidelity.")
    for organ in ("renal", "hepatic"):
        k = f"panel4_{organ}"
        if k in s:
            p = s[k]
            lines.append(f"**Panel d — {organ.capitalize()} pathway score (magma).** "
                         f"Spearman rho vs UMAP-1={p['rho_x']:+.2f}, UMAP-2={p['rho_y']:+.2f}: "
                         f"a systemic organ-risk axis on the map.")
    if "panel5_blood_normal" in s:
        p = s["panel5_blood_normal"]
        lines.append(f"**Panel e — Blood-normal subgroup.** rate={p['blood_normal_rate']:.1%} "
                     f"(n={p['n_blood_normal']:,}). Blood-normal individuals smear across the whole "
                     f"map and reach the high pathway tail: renal P90={p['renal_P90_bn']:+.2f}, "
                     f"hepatic P90={p['hepatic_P90_bn']:+.2f} (z).")
    if "panel6_incident" in s and s["panel6_incident"]:
        segs = []
        for r in s["panel6_incident"]:
            if r and "OR_topdecile" in r:
                seg = (f"{r['disease']}: OR(top-decile {r['score']})="
                       f"{r['OR_topdecile']:.2f} [{r['OR_lo']:.2f}–{r['OR_hi']:.2f}]")
                if "HR" in r:
                    seg += (f", age/sex/BMI-adj HR={r['HR']:.2f} "
                            f"[{r['HR_lo']:.2f}–{r['HR_hi']:.2f}], p={r['HR_p']:.3g}")
                segs.append(seg)
        lines.append("**Panel f — Incident disease in blood-normal.** " + "; ".join(segs) +
                     ". Future cases concentrate in the high organ-score territory despite normal blood.")
    (out_dir / "captions.md").write_text("\n\n".join(lines) + "\n")
    log(f"[done] wrote captions.md")


# ── main ──────────────────────────────────────────────────────────────────────
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["450k", "45k"])
    ap.add_argument("--fit-n", type=int, default=100000)
    ap.add_argument("--display-n", type=int, default=150000)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    root = find_root()
    out_dir = root / f"analysis/analysis-{args.cohort}/umap"
    art_dir = out_dir / "artifacts"
    fig_dir = out_dir / "figures"
    art_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)
    log = Logger(art_dir / "stats_log.txt")
    log(f"==== ProtDiff latent map | cohort={args.cohort} | seed={SEED} ====")

    # reference ranges + organ panels (shared, HPA-derived)
    ref_csv = root / ("analysis/analysis-450k/blood_normal_pathway_alarm/output/"
                      "clinical_reference_ranges.csv")
    ref_df = pd.read_csv(ref_csv)
    renal_panel = load_list(out_dir / "renal_panel.txt")
    hepatic_panel = load_list(out_dir / "hepatic_panel.txt")
    log(f"[panels] renal={len(renal_panel)} hepatic={len(hepatic_panel)} vprot (HPA v24)")

    # load + derive on FULL cohort
    df, cols = load_cohort(root, args.cohort, log)
    vprot = cols["vprot"]
    df["blood_normal"] = flag_blood_normal(df, ref_df, log)
    df["renal_score"] = compute_organ_score(df, renal_panel)
    df["hepatic_score"] = compute_organ_score(df, hepatic_panel)
    bn_rate = df["blood_normal"].mean()
    log(f"[derive] blood-normal rate (full cohort) = {bn_rate:.1%} "
        f"({int(df['blood_normal'].sum()):,}/{len(df):,})")

    out = load_outcomes(cohort_paths(root, args.cohort)[1], df["eid"].to_numpy(), log)
    df = df.merge(out, on="eid", how="left")

    # ── main embedding (vprot only) ──
    coords, reducer, disp_idx = build_main_embedding(
        df, vprot, args.fit_n, args.display_n, art_dir, log, force=args.force)
    disp_df = df.iloc[disp_idx].reset_index(drop=True)
    if not np.array_equal(coords["eid"].to_numpy(), disp_df["eid"].to_numpy()):
        log("[align] reordering coords to display rows by eid")
        coords = disp_df[["eid"]].merge(coords, on="eid", how="left")

    X_disp = disp_df[vprot].to_numpy(np.float32)
    if np.isnan(X_disp).any():
        med = np.nanmedian(df[vprot].to_numpy(np.float32), axis=0)
        ii = np.where(np.isnan(X_disp)); X_disp[ii] = np.take(med, ii[1])
    emb50_disp = Pipeline(reducer.steps[:-1]).transform(X_disp)

    xlim, ylim = _lims(coords)
    stats = {}

    # ── panels ──
    panel_age(coords, disp_df["Age"].to_numpy(), xlim, ylim, fig_dir, log, stats)
    panel_sex(coords, disp_df["Sex"].to_numpy(), emb50_disp, xlim, ylim, fig_dir, log, stats)

    coembed = None
    if args.cohort == "45k" and cols["prot"]:
        coembed, fid = build_coembed(df, vprot, cols["prot"], art_dir, log, force=args.force)
        panel_realvirtual(coembed, fid, fig_dir, log, stats)
    else:
        log("[panel3] real proteins unavailable for this cohort -> skipping fidelity panel")

    panel_organ(coords, disp_df["renal_score"].to_numpy(), "renal", "d",
                xlim, ylim, fig_dir, log, stats)
    panel_organ(coords, disp_df["hepatic_score"].to_numpy(), "hepatic", "d",
                xlim, ylim, fig_dir, log, stats)

    panel_blood_normal(coords, disp_df["blood_normal"].to_numpy(),
                       disp_df["renal_score"].to_numpy(), disp_df["hepatic_score"].to_numpy(),
                       xlim, ylim, fig_dir, log, stats,
                       full_bn=df["blood_normal"].to_numpy(),
                       full_renal=df["renal_score"].to_numpy(),
                       full_hepatic=df["hepatic_score"].to_numpy())

    or_hr = []
    for dz, score_col in [("ESRD", "renal_score"), ("cirrhosis", "hepatic_score")]:
        r = compute_or_hr(df, dz, score_col, log)
        if r:
            or_hr.append(r)
    # T2D: no HPA organ panel -> descriptive only
    if "inc_diabetes_t2" in df.columns:
        bn_t2d = int(df.loc[df["blood_normal"], "inc_diabetes_t2"].sum())
        log(f"  [stat] Panel6 diabetes_t2: no HPA organ panel -> descriptive only; "
            f"{bn_t2d:,} future T2D among blood-normal")
    inc_map = {dz: (disp_df[f"inc_{dz}"].to_numpy() == 1)
               for dz in OUTCOME_DISEASES if f"inc_{dz}" in disp_df.columns}
    panel_incident(coords, disp_df["blood_normal"].to_numpy(), inc_map, {},
                   xlim, ylim, fig_dir, log, stats, or_hr)

    make_summary(coords, disp_df, emb50_disp, coembed, args.cohort, xlim, ylim,
                 fig_dir, stats, log)

    # ── artifacts ──
    keep = ["eid", "Age", "Sex", "BMI", "blood_normal", "renal_score", "hepatic_score"]
    keep += [c for c in disp_df.columns if c.startswith("inc_")]
    panel_data = coords.merge(disp_df[keep], on="eid", how="left")
    panel_data.to_parquet(art_dir / "panel_data.parquet", index=False)
    df[["eid", "blood_normal"]].to_parquet(art_dir / "blood_normal.parquet", index=False)
    df[["eid", "renal_score", "hepatic_score"]].to_parquet(
        art_dir / "organ_scores.parquet", index=False)
    (art_dir / "panel_stats.json").write_text(json.dumps(stats, indent=2, default=float))

    write_captions(stats, args.cohort, out_dir, dict(
        n_vprot=len(vprot), display_n=len(coords), total_n=len(df),
        n_renal=len(renal_panel), n_hepatic=len(hepatic_panel)), log)

    log("==== DONE ====")
    log.flush_to_disk()


if __name__ == "__main__":
    main()
