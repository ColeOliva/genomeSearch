import os
import sqlite3
import pandas as pd

from research.paths import DB_PATH, RESULTS_DIR


def run_mechanism_analysis():
    print("Connecting to database...")
    if not os.path.exists(DB_PATH):
        print(f"Error: Database not found at {DB_PATH}")
        return

    conn = sqlite3.connect(DB_PATH)
    target_genes = ['FADS2', 'CFH', 'GCKR', 'ARHGEF3', 'SARM1']

    query = """
    SELECT DISTINCT
        g.gene_id,
        g.symbol,
        go.go_id,
        go.go_term,
        go.category
    FROM genes g
    JOIN gene_go_terms go ON g.gene_id = go.gene_id
    WHERE g.tax_id = 9606 AND g.symbol IN ({})
    """.format(','.join(['?'] * len(target_genes)))

    df = pd.read_sql_query(query, conn, params=target_genes)
    conn.close()

    if df.empty:
        print("No human GO terms found for the target genes.")
        return

    print(f"Found {len(df)} unique human GO annotations for the target genes.")
    df_mech = df[df['category'].isin(['Process', 'Function'])]

    term_counts = df_mech.groupby(['go_id', 'go_term'])['gene_id'].nunique().reset_index()
    term_counts.columns = ['go_id', 'go_term', 'gene_count']

    term_genes = df_mech.groupby(['go_id', 'go_term'])['symbol'].unique().reset_index()
    term_genes['shared_by'] = term_genes['symbol'].apply(lambda x: ', '.join(sorted(x)))

    merged = (
        pd.merge(term_counts, term_genes[['go_id', 'go_term', 'shared_by']], on=['go_id', 'go_term'])
        .sort_values(by=['gene_count', 'go_term'], ascending=[False, True])
    )

    print("\n--- SHARED HUMAN BIOLOGICAL MECHANISMS AMONG NOVEL HUBS ---")
    shared_terms = merged[merged['gene_count'] >= 2]
    if shared_terms.empty:
        print("No shared GO Process/Function terms among these 5 human genes.")
    else:
        for _, row in shared_terms.head(15).iterrows():
            print(f"- [{row['go_id']}] {row['go_term']} (Shared by {row['gene_count']}/5: {row['shared_by']})")

    out_path = os.path.join(RESULTS_DIR, 'mechanism_go_analysis.csv')
    merged.to_csv(out_path, index=False)
    print(f"\nExported mechanism overlap data to {out_path}")


if __name__ == '__main__':
    run_mechanism_analysis()
