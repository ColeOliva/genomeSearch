import os
import sqlite3
import pandas as pd
from scipy.stats import hypergeom

from research.go_enrichment import benjamini_hochberg
from research.paths import DB_PATH, RESULTS_DIR


def get_bridge_enrichment():
    print("Running Human-Only Bridge-Specific GO Enrichment (with BH FDR)...")
    npi_csv = os.path.join(RESULTS_DIR, 'normalized_pleiotropy_index.csv')
    if not os.path.exists(npi_csv):
        print(f"Error: {npi_csv} not found.")
        return

    df = pd.read_csv(npi_csv)
    id_col = 'gene_id' if 'gene_id' in df.columns else 'symbol'
    df = df.drop_duplicates(subset=[id_col], keep='first')
    df = df[df['Is_Novel'] == True]

    def has_bridge(domain_list_str, required_domains):
        if pd.isna(domain_list_str):
            return False
        domains = {d.strip() for d in str(domain_list_str).split(',')}
        return all(d in domains for d in required_domains)

    # Restrict to genes spanning EXACTLY 3 domains so global hubs don't dominate both bridges
    df_specific = df[df['unique_domain_count'] == 3]

    bridge_a = ['Neurological_and_Psychiatric', 'Cardiovascular', 'Immune_and_Autoimmune']
    bridge_b = ['Metabolic_and_Lipid', 'Cancer_and_Neoplasm', 'Neurological_and_Psychiatric']

    top_a = set(df_specific[df_specific['domain_list'].apply(lambda x: has_bridge(x, bridge_a))].head(150)[id_col].tolist())
    top_b = set(df_specific[df_specific['domain_list'].apply(lambda x: has_bridge(x, bridge_b))].head(150)[id_col].tolist())

    conn = sqlite3.connect(DB_PATH)
    query = '''
    SELECT g.gene_id, g.symbol, go.go_id, go.go_term
    FROM gene_go_terms go
    JOIN genes g ON go.gene_id = g.gene_id
    WHERE g.tax_id = 9606 AND go.category = 'Process'
    '''
    go_df = pd.read_sql_query(query, conn)
    conn.close()

    bg_genes = set(go_df[id_col].unique())
    M = len(bg_genes)
    go_names = go_df.drop_duplicates('go_id').set_index('go_id')['go_term'].to_dict()
    term_to_genes = go_df.groupby('go_id')[id_col].apply(set).to_dict()

    def calculate_enrichment(target_ids):
        target_ids = target_ids.intersection(bg_genes)
        N = len(target_ids)
        if N == 0:
            return pd.DataFrame(columns=['go_id', 'go_term', 'bg_count', 'top_count', 'fold_enrichment', 'p_value', 'q_value'])

        records = []
        for go_id, geneset in term_to_genes.items():
            n = len(geneset)
            if n > 2000 or n < 5:
                continue
            k = len(geneset.intersection(target_ids))
            if k < 3:
                continue
            pval = float(hypergeom.sf(k - 1, M, n, N))
            fold_enrichment = (k / N) / (n / M) if (n / M) > 0 else 0.0
            records.append((go_id, go_names.get(go_id, go_id), n, k, fold_enrichment, pval))

        if not records:
            return pd.DataFrame(columns=['go_id', 'go_term', 'bg_count', 'top_count', 'fold_enrichment', 'p_value', 'q_value'])

        res_df = pd.DataFrame(records, columns=['go_id', 'go_term', 'bg_count', 'top_count', 'fold_enrichment', 'p_value'])
        res_df['q_value'] = benjamini_hochberg(res_df['p_value'].values)
        return res_df.sort_values(by=['q_value', 'p_value', 'fold_enrichment'], ascending=[True, True, False])

    print(f"Human GO Process background: M={M:,}")
    for label, target in [
        ("BRIDGE A (Brain-Heart-Immune)", top_a),
        ("BRIDGE B (Metabolism-Cancer-Brain)", top_b),
    ]:
        print(f"\n--- ENRICHMENT FOR {label} (n_genes={len(target)}) ---")
        res = calculate_enrichment(target)
        if res.empty:
            print("  No terms met minimum overlap criteria (k>=3, 5<=bg<=2000).")
            continue
        for _, row in res.head(8).iterrows():
            print(
                f"  [{row['fold_enrichment']:.1f}x] {row['go_term']} "
                f"(k={row['top_count']}/{len(target)}, p={row['p_value']:.2e}, q={row['q_value']:.2e})"
            )


if __name__ == '__main__':
    get_bridge_enrichment()
