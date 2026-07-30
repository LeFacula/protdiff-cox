"""
Script 2: Build protein-to-organ-pathway map using disease-protein weight matrix.
Data-driven approach: for each organ system, average absolute protein weights across
diseases in that system (leave-one-out: exclude the target disease to avoid circularity).
"""
from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve()
while not (ROOT / 'ReadME.md').exists():
    ROOT = ROOT.parent

WMAT_CSV   = ROOT / 'analysis/analysis-450k/disease_protein_weight_matrix_279_labeled_winsorized.csv'
SYSMAP_CSV = ROOT / 'analysis/analysis-450k/disease_system_mapping_from_diag_v2.csv'
DIAG_CSV   = ROOT / 'data/diagnose_summary.csv'
VPROT_FILE = ROOT / 'data/baseline_blood_proteomic_wide/vprot_columns.txt'
OUT_DIR    = Path(__file__).parent / 'output'
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Organ system mapping: disease system label → organ name used in this analysis
SYSTEM_TO_ORGAN = {
    'Genitourinary':    'Kidney',
    'Gastrointestinal': 'Liver',
    'Cardiovascular':   'Heart',
    'Neurological':     'Brain',
    'Blood/Immune':     'Immune',
    'Respiratory':      'Lung',
    'Endocrine/Metab':  'Endocrine',
    'Muscloskeletal':   'Musculoskeletal',
}

# Leave-one-out: exclude these diseases when defining their own organ signature
LEAVE_ONE_OUT = {
    'ESRD':      'Kidney',
    'cirrhosis': 'Liver',
}

# Top-N proteins per organ system (use more for richer signal)
TOP_N = 40


def load_column_list(path: Path) -> list[str]:
    return [l.strip() for l in path.read_text().splitlines() if l.strip()]


def main():
    # Load data
    wmat = pd.read_csv(WMAT_CSV, index_col=0)  # disease (full name) × protein (gene)
    sys_map = pd.read_csv(SYSMAP_CSV)           # disease_short → System
    diag = pd.read_csv(DIAG_CSV)                # disease_short → disease_full
    vprot_cols = [c for c in load_column_list(VPROT_FILE) if c.startswith('vprot_')]
    vprot_genes = {c.replace('vprot_', ''): c for c in vprot_cols}

    # Build: full_name → short_code mapping
    full_to_short = dict(zip(diag['disease_full_name'], diag['disease_short_name']))
    # Map weight matrix disease rows to short codes
    wmat.index = [full_to_short.get(name, name) for name in wmat.index]

    # Build: short_code → System
    code_to_system = dict(zip(sys_map['Disease'], sys_map['System']))

    # Only keep diseases present in both wmat and sys_map
    valid_diseases = [d for d in wmat.index if d in code_to_system]
    wmat_sub = wmat.loc[valid_diseases].copy()

    # Absolute weights (magnitude of selection, ignoring direction)
    wmat_abs = wmat_sub.abs()

    print(f"Weight matrix: {len(valid_diseases)} diseases × {wmat_sub.shape[1]} proteins")

    # Compute organ-specific protein signatures
    organ_protein_scores: dict[str, pd.Series] = {}
    for system, organ in SYSTEM_TO_ORGAN.items():
        system_diseases = [d for d in valid_diseases if code_to_system.get(d) == system]
        if not system_diseases:
            continue

        # Leave-one-out: remove target diseases from their own organ definition
        exclude = {d for d, org in LEAVE_ONE_OUT.items() if org == organ}
        training_diseases = [d for d in system_diseases if d not in exclude]

        if not training_diseases:
            print(f"  [SKIP] {organ}: no training diseases after leave-one-out")
            continue

        avg_weight = wmat_abs.loc[training_diseases].mean(axis=0)
        organ_protein_scores[organ] = avg_weight.sort_values(ascending=False)
        print(f"  {organ}: {len(training_diseases)} diseases | "
              f"top proteins: {avg_weight.nlargest(5).index.tolist()}")

    # Build protein-level output table
    records = []
    for vprot_gene, vprot_col in vprot_genes.items():
        # Find which organ this protein most strongly belongs to
        organ_ranks: dict[str, float] = {}
        for organ, scores in organ_protein_scores.items():
            if vprot_gene in scores.index:
                organ_ranks[organ] = float(scores[vprot_gene])

        if organ_ranks:
            ranked = sorted(organ_ranks.items(), key=lambda x: x[1], reverse=True)
            primary = ranked[0][0]
            primary_score = ranked[0][1]
            secondary = ranked[1][0] if len(ranked) > 1 else None
        else:
            primary = 'General'
            primary_score = 0.0
            secondary = None

        records.append({
            'protein': vprot_col,
            'gene': vprot_gene,
            'primary_organ': primary,
            'secondary_organ': secondary,
            'primary_organ_weight': round(primary_score, 5),
            'annotation_source': 'weight_matrix_LOO',
        })

    df_all = pd.DataFrame(records)
    df_all.to_csv(OUT_DIR / 'protein_organ_map.csv', index=False)
    print(f"\nSaved {len(df_all)} records to protein_organ_map.csv")

    print("\nOrgan distribution (primary):")
    print(df_all['primary_organ'].value_counts().to_string())

    # Per-organ: save top-N protein lists (only these are used for pathway score)
    top_protein_records = []
    for organ, scores in organ_protein_scores.items():
        # Restrict to proteins present in vprot panel
        organ_proteins_in_vprot = [g for g in scores.index if g in vprot_genes]
        top_genes = organ_proteins_in_vprot[:TOP_N]
        top_cols = [vprot_genes[g] for g in top_genes]
        top_scores = [float(scores[g]) for g in top_genes]
        for rank, (gene, col, score) in enumerate(zip(top_genes, top_cols, top_scores), 1):
            top_protein_records.append({
                'organ': organ, 'rank': rank, 'gene': gene,
                'protein': col, 'avg_abs_weight': round(score, 5),
            })

    top_df = pd.DataFrame(top_protein_records)
    top_df.to_csv(OUT_DIR / 'organ_top_proteins.csv', index=False)
    print(f"\nTop-{TOP_N} proteins per organ saved to organ_top_proteins.csv")

    # Preview top-10 for kidney and liver
    for organ in ['Kidney', 'Liver']:
        sub = top_df[top_df['organ'] == organ].head(10)
        print(f"\n{organ} top-10 proteins:")
        print(sub[['rank', 'gene', 'avg_abs_weight']].to_string(index=False))


if __name__ == '__main__':
    main()
