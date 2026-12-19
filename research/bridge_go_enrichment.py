import os
import sqlite3
import pandas as pd
from scipy.stats import hypergeom

from research.go_enrichment import benjamini_hochberg
from research.paths import DB_PATH, RESULTS_DIR


def _calculate_bridge_enrichment(target_ids, gene_to_locus, bg_genes, term_to_genes, go_names, M):
    target_ids = target_ids.intersection(bg_genes)
    N = len(target_ids)
    if N == 0:
        return pd.DataFrame(
            columns=['go_id', 'go_term', 'bg_count', 'top_count', 'unique_loci',
                     'fold_enrichment', 'p_value', 'q_value']
        )

    records = []
    for go_id, geneset in term_to_genes.items():
        n = len(geneset)
        if n > 2000 or n < 5:
            continue
        overlap = geneset.intersection(target_ids)
        k = len(overlap)
        if k < 3:
            continue
        unique_loci = len({gene_to_locus.get(g, f'gene:{g}') for g in overlap})
        pval = float(hypergeom.sf(k - 1, M, n, N))
        fold_enrichment = (k / N) / (n / M) if (n / M) > 0 else 0.0
        records.append((go_id, go_names.get(go_id, go_id), n, k, unique_loci, fold_enrichment, pval))

    if not records:
        return pd.DataFrame(
            columns=['go_id', 'go_term', 'bg_count', 'top_count', 'unique_loci',
                     'fold_enrichment', 'p_value', 'q_value']
        )

    res_df = pd.DataFrame(
        records,
        columns=['go_id', 'go_term', 'bg_count', 'top_count', 'unique_loci', 'fold_enrichment', 'p_value'],
    )
    res_df['q_value'] = benjamini_hochberg(res_df['p_value'].values)
    return res_df.sort_values(by=['q_value', 'p_value', 'fold_enrichment'], ascending=[True, True, False])


def get_bridge_enrichment():
    print("Running Human-Only Bridge GO Enrichment (GWAS-Matched BG + Locus Check)...")
    loci_csv = os.path.join(RESULTS_DIR, 'npi_with_loci.csv')
    npi_csv = os.path.join(RESULTS_DIR, 'normalized_pleiotropy_index.csv')
    source_csv = loci_csv if os.path.exists(loci_csv) else npi_csv
    if not os.path.exists(source_csv):
        print(f"Error: {npi_csv} not found. Run scoring_metric first.")
        return

    df = pd.read_csv(source_csv).drop_duplicates(subset=['gene_id'], keep='first')
    df = df[df['Is_Novel'] == True]
    has_loci = 'locus_id' in df.columns
    gene_to_locus = dict(zip(df['gene_id'], df['locus_id'])) if has_loci else {}

    def has_bridge(domain_list_str, required_domains):
        if pd.isna(domain_list_str):
            return False
        domains = {d.strip() for d in str(domain_list_str).split(',')}
        return all(d in domains for d in required_domains)

    # Strictly 3-domain genes so global 8-domain hubs do not dominate both bridges
    df_specific = df[df['unique_domain_count'] == 3]

    bridges = [
        ("BRIDGE A (Brain-Heart-Immune)", ['Neurological_and_Psychiatric', 'Cardiovascular', 'Immune_and_Autoimmune']),
        ("BRIDGE B (Metabolism-Cancer-Brain)", ['Metabolic_and_Lipid', 'Cancer_and_Neoplasm', 'Neurological_and_Psychiatric']),
    ]

    conn = sqlite3.connect(DB_PATH)
    gwas_ids = {
        int(r[0]) for r in conn.execute(
            "SELECT DISTINCT gt.gene_id FROM gene_traits gt "
            "JOIN genes g ON gt.gene_id = g.gene_id "
            "WHERE g.tax_id = 9606 AND gt.is_gws = 1"
        ).fetchall()
    }
    go_df = pd.read_sql_query(
        '''
        SELECT g.gene_id, go.go_id, go.go_term
        FROM gene_go_terms go
        JOIN genes g ON go.gene_id = g.gene_id
        WHERE g.tax_id = 9606 AND go.category = 'Process'
        ''',
        conn,
    )
    conn.close()
    go_df = go_df[go_df['gene_id'].isin(gwas_ids)]

    bg_genes = set(go_df['gene_id'].unique())
    M = len(bg_genes)
    go_names = go_df.drop_duplicates('go_id').set_index('go_id')['go_term'].to_dict()
    term_to_genes = go_df.groupby('go_id')['gene_id'].apply(set).to_dict()
    print(f"GWAS-matched human GO Process background: M={M:,} (loci available: {has_loci})")

    for label, required in bridges:
        subset = df_specific[df_specific['domain_list'].apply(lambda x: has_bridge(x, required))]
        top_genes = set(subset.head(150)['gene_id'].tolist())
        print(f"\n--- {label} | GENE-LEVEL (n={len(top_genes)}) ---")
        res = _calculate_bridge_enrichment(top_genes, gene_to_locus, bg_genes, term_to_genes, go_names, M)
        if res.empty:
            print("  No terms met overlap criteria (k>=3, 5<=bg<=2000).")
        else:
            for _, row in res.head(6).iterrows():
                cluster_flag = " [CLUSTER ARTIFACT]" if row['unique_loci'] == 1 and row['top_count'] > 2 else ""
                print(
                    f"  [{row['fold_enrichment']:.1f}x] {row['go_term']} "
                    f"(k={row['top_count']}, loci={row['unique_loci']}, q={row['q_value']:.2e}){cluster_flag}"
                )

        if has_loci:
            lead_subset = subset[subset['is_locus_lead'] == True]
            top_leads = set(lead_subset.head(150)['gene_id'].tolist())
            print(f"--- {label} | LOCUS-COLLAPSED (n={len(top_leads)} independent loci) ---")
            res_l = _calculate_bridge_enrichment(top_leads, gene_to_locus, bg_genes, term_to_genes, go_names, M)
            if res_l.empty:
                print("  No terms met overlap criteria (k>=3, 5<=bg<=2000) after locus collapsing.")
            else:
                for _, row in res_l.head(6).iterrows():
                    print(
                        f"  [{row['fold_enrichment']:.1f}x] {row['go_term']} "
                        f"(k={row['top_count']}, loci={row['unique_loci']}, q={row['q_value']:.2e})"
                    )


if __name__ == '__main__':
    get_bridge_enrichment()
