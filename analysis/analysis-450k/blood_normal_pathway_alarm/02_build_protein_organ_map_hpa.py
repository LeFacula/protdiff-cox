"""
Script 2 (v2): Build protein-to-organ-pathway map using Human Protein Atlas (HPA)
tissue-specificity RNA data (proteinatlas.tsv, v24).

Each vprot protein is assigned to its primary organ by:
  1. Looking up its 'RNA tissue specificity' category in HPA
  2. Parsing the 'RNA tissue specific nTPM' field to find the tissue with highest nTPM
  3. Mapping that tissue to a standardised organ label (TISSUE_TO_ORGAN dict)
  4. Proteins with 'Low tissue specificity' or no matched tissue → 'General'

This gives biologically grounded, organ-specific panels that do not rely on
disease-protein weight matrices and are fully defensible to reviewers.
"""
from pathlib import Path
import urllib.request
import zipfile
import io
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve()
while not (ROOT / 'ReadME.md').exists():
    ROOT = ROOT.parent

VPROT_FILE    = ROOT / 'data/baseline_blood_proteomic_wide/vprot_columns.txt'
OUT_DIR       = Path(__file__).parent / 'output'
OUT_DIR.mkdir(parents=True, exist_ok=True)

HPA_CACHE_TSV = OUT_DIR / 'hpa_proteinatlas_cache.tsv'
HPA_DOWNLOAD  = 'https://www.proteinatlas.org/download/proteinatlas.tsv.zip'

# ── Tissue → Organ mapping ────────────────────────────────────────────────────
TISSUE_TO_ORGAN = {
    # Kidney
    'kidney':              'Kidney',
    'renal cortex':        'Kidney',
    'renal medulla':       'Kidney',
    # Liver
    'liver':               'Liver',
    # Heart
    'heart muscle':        'Heart',
    'cardiac muscle':      'Heart',
    # Brain / CNS
    'brain':               'Brain',
    'cerebral cortex':     'Brain',
    'hippocampus':         'Brain',
    'caudate':             'Brain',
    'cerebellum':          'Brain',
    'choroid plexus':      'Brain',
    'olfactory region':    'Brain',
    'retina':              'Brain',
    'midbrain':            'Brain',
    'pons and medulla':    'Brain',
    'white matter':        'Brain',
    'thalamus':            'Brain',
    'basal ganglia':       'Brain',
    'amygdala':            'Brain',
    'hypothalamus':        'Brain',
    # Skeletal muscle
    'skeletal muscle':     'Muscle',
    'tongue':              'Muscle',
    # Smooth muscle / vascular
    'smooth muscle':       'Vascular',
    # Lung
    'lung':                'Lung',
    'bronchus':            'Lung',
    'nasopharynx':         'Lung',
    # GI tract
    'colon':               'GI',
    'small intestine':     'GI',
    'intestine':           'GI',
    'duodenum':            'GI',
    'stomach':             'GI',
    'rectum':              'GI',
    'appendix':            'GI',
    'esophagus':           'GI',
    'gallbladder':         'GI',
    # Pancreas
    'pancreas':            'Pancreas',
    # Endocrine
    'thyroid gland':       'Endocrine',
    'adrenal gland':       'Endocrine',
    'parathyroid gland':   'Endocrine',
    'pituitary gland':     'Endocrine',
    # Immune / lymphoid
    'lymph node':          'Immune',
    'spleen':              'Immune',
    'bone marrow':         'Immune',
    'tonsil':              'Immune',
    'thymus':              'Immune',
    # Skin
    'skin':                'Skin',
    # Adipose
    'adipose tissue':      'Adipose',
    # Reproductive
    'testis':              'Reproductive',
    'ovary':               'Reproductive',
    'endometrium':         'Reproductive',
    'prostate':            'Reproductive',
    'seminal vesicle':     'Reproductive',
    'epididymis':          'Reproductive',
    'fallopian tube':      'Reproductive',
    'cervix':              'Reproductive',
    'placenta':            'Reproductive',
    # Urogenital
    'urinary bladder':     'Urogenital',
    'ureter':              'Urogenital',
    # Breast
    'breast':              'Breast',
    # Salivary / exocrine
    'salivary gland':      'Exocrine',
    'parotid gland':       'Exocrine',
}

# Only proteins with these HPA specificity categories are organ-assigned.
# "Low tissue specificity" and "Not detected" go to General.
VALID_SPECIFICITIES = {
    'Tissue enriched',
    'Tissue enhanced',
    'Group enriched',
    'Tissue specific',
}


# ── helpers ───────────────────────────────────────────────────────────────────

def load_column_list(path: Path) -> list[str]:
    return [l.strip() for l in path.read_text().splitlines() if l.strip()]


def ensure_hpa(cache: Path, url: str) -> pd.DataFrame:
    """Return HPA dataframe from cache or download."""
    cols_needed = ['Gene', 'RNA tissue specificity', 'RNA tissue specific nTPM']
    if cache.exists():
        print(f"  Using cached HPA data: {cache.name}")
        df = pd.read_csv(cache, sep='\t',
                         usecols=['Gene', 'RNA tissue specificity', 'RNA tissue specific nTPM'])
        df.columns = ['gene', 'specificity', 'top_tissues']
        return df

    print(f"  Downloading HPA proteinatlas.tsv.zip ...")
    with urllib.request.urlopen(url, timeout=180) as resp:
        zdata = resp.read()
    with zipfile.ZipFile(io.BytesIO(zdata)) as zf:
        tsv_name = [n for n in zf.namelist() if n.endswith('.tsv')][0]
        with zf.open(tsv_name) as f:
            hpa = pd.read_csv(f, sep='\t', usecols=cols_needed)
    hpa.columns = ['gene', 'specificity', 'top_tissues']
    hpa.to_csv(cache, sep='\t', index=False)
    print(f"  Cached to {cache.name}")
    return hpa


def parse_top_tissues(top_str) -> dict[str, float]:
    """Parse 'tissue1: nTPM1;tissue2: nTPM2' → {tissue_lower: nTPM}."""
    if pd.isna(top_str) or not str(top_str).strip():
        return {}
    result = {}
    for part in str(top_str).split(';'):
        part = part.strip()
        if ':' in part:
            tissue, val = part.rsplit(':', 1)
            try:
                result[tissue.strip().lower()] = float(val.strip())
            except ValueError:
                pass
    return result


def assign_organ(tissues_ntpm: dict, specificity: str) -> tuple[str, str, float]:
    """
    Returns (primary_organ, primary_tissue, primary_nTPM).
    Picks the tissue with the highest nTPM that has a TISSUE_TO_ORGAN entry.
    Falls back to 'General' if specificity is low or no tissue matched.
    """
    if specificity not in VALID_SPECIFICITIES or not tissues_ntpm:
        return 'General', '', 0.0

    for tissue, ntpm in sorted(tissues_ntpm.items(), key=lambda x: -x[1]):
        organ = TISSUE_TO_ORGAN.get(tissue)
        if organ:
            return organ, tissue, ntpm

    return 'General', '', 0.0


# ── main ─────────────────────────────────────────────────────────────────────

def main():
    vprot_cols = [c for c in load_column_list(VPROT_FILE) if c.startswith('vprot_')]
    vprot_genes = {c.replace('vprot_', ''): c for c in vprot_cols}
    print(f"vprot proteins to annotate: {len(vprot_genes)}")

    print("Loading HPA tissue-specificity data ...")
    hpa_raw = ensure_hpa(HPA_CACHE_TSV, HPA_DOWNLOAD)
    hpa = hpa_raw.set_index('gene')
    print(f"  HPA entries loaded: {len(hpa):,}")

    # Build protein → organ mapping
    records = []
    n_assigned, n_general, n_missing = 0, 0, 0

    for gene, vprot_col in vprot_genes.items():
        if gene not in hpa.index:
            n_missing += 1
            records.append({
                'protein': vprot_col, 'gene': gene,
                'primary_organ': 'General', 'primary_tissue': '',
                'primary_nTPM': 0.0, 'hpa_specificity': 'not_in_HPA',
                'annotation_source': 'HPA_v24',
            })
            continue

        row = hpa.loc[gene]
        specificity    = str(row['specificity'])
        tissues_ntpm   = parse_top_tissues(row['top_tissues'])
        organ, tissue, ntpm = assign_organ(tissues_ntpm, specificity)

        if organ == 'General':
            n_general += 1
        else:
            n_assigned += 1

        records.append({
            'protein':           vprot_col,
            'gene':              gene,
            'primary_organ':     organ,
            'primary_tissue':    tissue,
            'primary_nTPM':      round(ntpm, 1),
            'hpa_specificity':   specificity,
            'annotation_source': 'HPA_v24',
        })

    df = pd.DataFrame(records)
    df.to_csv(OUT_DIR / 'protein_organ_map.csv', index=False)

    print(f"\nAnnotation summary:")
    print(f"  Organ-assigned:             {n_assigned}")
    print(f"  Low specificity / General:  {n_general}")
    print(f"  Not in HPA:                 {n_missing}")
    print(f"\nOrgan distribution (primary_organ):")
    print(df['primary_organ'].value_counts().to_string())

    # Per-organ table ranked by HPA nTPM (used by scripts 03 & 04)
    top_records = []
    for organ in sorted(df['primary_organ'].unique()):
        if organ == 'General':
            continue
        sub = (df[df['primary_organ'] == organ]
               .sort_values('primary_nTPM', ascending=False)
               .reset_index(drop=True))
        for rank, row in sub.iterrows():
            top_records.append({
                'organ':           organ,
                'rank':            rank + 1,
                'gene':            row['gene'],
                'protein':         row['protein'],
                'hpa_specificity': row['hpa_specificity'],
                'primary_tissue':  row['primary_tissue'],
                'primary_nTPM':    row['primary_nTPM'],
                'avg_abs_weight':  row['primary_nTPM'],  # kept for script-04 compatibility
            })

    top_df = pd.DataFrame(top_records)
    top_df.to_csv(OUT_DIR / 'organ_top_proteins.csv', index=False)
    print(f"\nSaved protein_organ_map.csv ({len(df)}) and organ_top_proteins.csv ({len(top_df)})")

    # Preview panels
    for organ in ['Kidney', 'Liver', 'Heart', 'Brain']:
        sub = top_df[top_df['organ'] == organ]
        if sub.empty:
            print(f"\n{organ}: no proteins assigned")
            continue
        print(f"\n{organ} proteins (HPA, n={len(sub)}):")
        print(sub.head(10)[['rank', 'gene', 'hpa_specificity',
                             'primary_tissue', 'primary_nTPM']].to_string(index=False))

    # Sanity checks on key proteins
    print("\nSanity checks:")
    checks = {
        'HAVCR1':   'Kidney',  # KIM-1, kidney injury molecule
        'FABP1':    'Liver',   # liver-type FABP
        'FABP3':    'Heart',   # heart-type FABP
        'NEFL':     'Brain',   # neurofilament light — must NOT be Kidney or Liver
        'VWC2':     'Brain',   # was wrongly in kidney panel previously
        'NCR3LG1':  'Brain',   # was wrongly in kidney panel previously
        'GDF15':    None,      # pan-stress, accept any
    }
    for gene, expected in checks.items():
        row = df[df['gene'] == gene]
        if row.empty:
            print(f"  {gene:12s} → NOT IN VPROT PANEL")
            continue
        got    = row.iloc[0]['primary_organ']
        tissue = row.iloc[0]['primary_tissue']
        if expected is None:
            print(f"  {gene:12s} → {got:15s} (tissue: {tissue})")
        else:
            ok = '✓' if got == expected else f'✗  expected {expected}'
            print(f"  {gene:12s} → {got:15s} (tissue: {tissue}) {ok}")


if __name__ == '__main__':
    main()
