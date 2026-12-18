import os
import sqlite3
import numpy as np
import pandas as pd

from research.paths import DB_PATH, RESULTS_DIR


def load_canonical_constraints(conn):
    """Return strictly one preferred constraint row per gene_id (v4.1 MANE/canonical > v2.1.1)."""
    cols = {r[1] for r in conn.execute("PRAGMA table_info(gene_constraints)").fetchall()}
    mane_col = "is_mane_select" if "is_mane_select" in cols else "0"
    canon_col = "is_canonical" if "is_canonical" in cols else "0"
    query = f"""
    SELECT gene_id, gene_symbol, transcript, pli, loeuf, oe_lof, gnomad_version,
           {mane_col} AS is_mane_select, {canon_col} AS is_canonical
    FROM gene_constraints
    WHERE gene_id IS NOT NULL
    """
    df = pd.read_sql_query(query, conn)
    if df.empty:
        return df

    df['ver_rank'] = df['gnomad_version'].map({'v4.1': 2, 'v2.1.1': 1}).fillna(0)
    df['has_pli'] = df['pli'].notna().astype(int)
    df['is_refseq'] = df['transcript'].fillna('').str.startswith('NM_').astype(int)
    df = df.sort_values(
        by=['gene_id', 'ver_rank', 'is_mane_select', 'is_canonical', 'has_pli', 'is_refseq'],
        ascending=[True, False, False, False, False, False],
    )
    deduped = df.drop_duplicates(subset=['gene_id'], keep='first').copy()
    deduped = deduped.drop(columns=['ver_rank', 'has_pli', 'is_refseq'])
    assert deduped['gene_id'].is_unique, "Canonical constraints must have 1 row per gene_id"
    return deduped


def build_pleiotropy_index():
    print("Building Normalized Pleiotropy Index (NPI)...")

    semantic_csv = os.path.join(RESULTS_DIR, 'semantic_pleiotropy_hubs.csv')
    if not os.path.exists(semantic_csv):
        print(f"Error: {semantic_csv} not found. Run semantic_clustering first.")
        return

    df_hubs = pd.read_csv(semantic_csv)
    conn = sqlite3.connect(DB_PATH)
    df_constraints = load_canonical_constraints(conn)
    conn.close()

    if 'gene_id' in df_hubs.columns:
        df = pd.merge(
            df_hubs,
            df_constraints[['gene_id', 'pli', 'loeuf', 'oe_lof', 'gnomad_version', 'transcript']],
            on='gene_id',
            how='left',
        )
        assert df['gene_id'].is_unique, "NPI merge must preserve 1 row per gene_id"
    else:
        # Backward compatibility if reading legacy CSV without gene_id
        df_c_sym = df_constraints.drop_duplicates(subset=['gene_symbol'], keep='first')
        df = pd.merge(
            df_hubs,
            df_c_sym[['gene_symbol', 'pli', 'loeuf', 'oe_lof', 'gnomad_version', 'transcript']],
            left_on='symbol',
            right_on='gene_symbol',
            how='left',
        )
        df = df.drop(columns=['gene_symbol'])
        assert df['symbol'].is_unique, "NPI merge must preserve 1 row per symbol"

    # Track whether constraint metric was missing and imputed
    df['constraint_missing'] = df['pli'].isna()
    median_pli = df['pli'].median()
    df['pli_imputed'] = df['pli'].fillna(median_pli)

    # Normalized LOEUF constraint (lower LOEUF = more constrained; map [0, 2] -> [1, 0])
    df['loeuf_constraint'] = (1.0 - np.clip(df['loeuf'], 0.0, 2.0) / 2.0)

    # Prefer EFO-standardized traits when available for reduced trait inflation
    trait_col = 'total_efo_traits' if 'total_efo_traits' in df.columns else 'total_raw_traits'
    df['log_traits'] = np.log1p(df[trait_col])

    max_domains = 8.0
    max_log_traits = df['log_traits'].max()

    # Score Formula: 50% Domain Diversity + 25% Log Trait Volume + 25% Evolutionary Constraint (pLI)
    df['domain_score'] = (df['unique_domain_count'] / max_domains) * 50.0
    df['trait_score'] = (df['log_traits'] / max_log_traits) * 25.0 if max_log_traits > 0 else 0.0
    df['constraint_score'] = df['pli_imputed'] * 25.0
    df['Pleiotropy_Index'] = df['domain_score'] + df['trait_score'] + df['constraint_score']

    # Also compute an alternative LOEUF-weighted NPI (no median pLI imputation bias when LOEUF exists)
    loeuf_filled = df['loeuf_constraint'].fillna(df['loeuf_constraint'].median())
    df['Pleiotropy_Index_LOEUF'] = df['domain_score'] + df['trait_score'] + loeuf_filled * 25.0

    df = df.sort_values(['Pleiotropy_Index', 'symbol'], ascending=[False, True])

    mega_hubs = {'APOE', 'ABO'}
    df['Is_Novel'] = ~df['symbol'].isin(mega_hubs) & ~df['symbol'].str.startswith('HLA-')

    out_path = os.path.join(RESULTS_DIR, 'normalized_pleiotropy_index.csv')
    df.to_csv(out_path, index=False)

    print(f"Computed NPI for {len(df):,} unique genes (imputed pLI: {df['constraint_missing'].sum():,}; "
          f"median pLI used: {median_pli:.4f}; trait metric: {trait_col})")
    cols = ['symbol', 'Pleiotropy_Index', 'Pleiotropy_Index_LOEUF', 'unique_domain_count', trait_col, 'pli', 'loeuf', 'Is_Novel']
    print("\n--- TOP 10 OVERALL GENES BY PLEIOTROPY INDEX ---")
    print(df.head(10)[cols].to_string(index=False))

    print("\n--- TOP 10 NOVEL GENES BY PLEIOTROPY INDEX ---")
    print(df[df['Is_Novel']].head(10)[cols].to_string(index=False))
    print(f"\nSaved unique-gene index to {out_path}")


if __name__ == "__main__":
    build_pleiotropy_index()
