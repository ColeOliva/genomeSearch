import os
import sqlite3
import numpy as np
import pandas as pd
from math import comb

from research.paths import DB_PATH, RESULTS_DIR

TOP_N = 1000


def benjamini_hochberg(pvals):
    """Return BH FDR q-values in the same order as input pvals."""
    pvals = np.asarray(pvals, dtype=float)
    n = len(pvals)
    if n == 0:
        return pvals
    order = np.argsort(pvals)
    ranks = np.empty(n, int)
    ranks[order] = np.arange(1, n + 1)
    qvals = pvals * n / ranks
    qvals_corrected = np.minimum.accumulate(qvals[order[::-1]])[::-1]
    qvals_final = np.empty(n)
    qvals_final[order] = qvals_corrected
    return np.minimum(qvals_final, 1.0)


def run_enrichment(top_n=TOP_N):
    print(f"Running human-only GO enrichment for top {top_n} unique NPI genes...")
    os.makedirs(RESULTS_DIR, exist_ok=True)

    npi_csv = os.path.join(RESULTS_DIR, 'normalized_pleiotropy_index.csv')
    if not os.path.exists(npi_csv):
        print(f"Error: {npi_csv} not found. Run scoring_metric first.")
        return

    df = pd.read_csv(npi_csv)
    if 'gene_id' in df.columns:
        df = df.drop_duplicates(subset=['gene_id'], keep='first')
        top_ids = set(df.head(top_n)['gene_id'].astype(int).tolist())
        id_col = 'gene_id'
    else:
        df = df.drop_duplicates(subset=['symbol'], keep='first')
        top_ids = set(df.head(top_n)['symbol'].tolist())
        id_col = 'symbol'

    if not os.path.exists(DB_PATH):
        print(f"Error: database not found at {DB_PATH}")
        return

    conn = sqlite3.connect(DB_PATH)
    query = '''
    SELECT g.gene_id, g.symbol, go.go_id, go.go_term, go.category
    FROM gene_go_terms go
    JOIN genes g ON go.gene_id = g.gene_id
    WHERE g.tax_id = 9606
    '''
    go_df = pd.read_sql_query(query, conn)
    conn.close()

    bg_ids = set(go_df[id_col].unique())
    M = len(bg_ids)
    target_ids = top_ids.intersection(bg_ids)
    N = len(target_ids)
    print(f"Human background genes with GO annotations: M={M:,}")
    print(f"Top {top_n} unique genes present in background: N={N:,}")

    go_meta = go_df.drop_duplicates('go_id').set_index('go_id')[['go_term', 'category']].to_dict('index')
    term_to_genes = go_df.groupby('go_id')[id_col].apply(set).to_dict()

    try:
        from scipy.stats import hypergeom
        use_scipy = True
    except ImportError:
        use_scipy = False

    records = []
    for go_id, geneset in term_to_genes.items():
        n = len(geneset)
        k = len(geneset.intersection(target_ids))
        if k == 0:
            continue
        if use_scipy:
            pval = float(hypergeom.sf(k - 1, M, n, N))
        else:
            denom = comb(M, N)
            pval = sum(comb(n, i) * comb(M - n, N - i) for i in range(k, min(n, N) + 1)) / denom if denom > 0 else 1.0
        fold = (k / N) / (n / M) if N > 0 and n > 0 else 0.0
        meta = go_meta.get(go_id, {'go_term': go_id, 'category': ''})
        records.append((go_id, meta['go_term'], meta['category'], n, k, fold, pval))

    if not records:
        print("No GO terms enriched in top gene set.")
        return

    res_df = pd.DataFrame(
        records,
        columns=['go_id', 'go_term', 'category', 'bg_count', 'top_count', 'fold_enrichment', 'p_value'],
    )
    res_df['q_value'] = benjamini_hochberg(res_df['p_value'].values)
    res_df = res_df.sort_values('p_value')

    out_csv = os.path.join(RESULTS_DIR, f'go_enrichment_top{top_n}.csv')
    res_df.to_csv(out_csv, index=False)
    print(f"Saved enrichment results to {out_csv} ({len(res_df):,} tested terms)")

    print('\nTop 10 enriched human GO terms:')
    for _, row in res_df.head(10).iterrows():
        print(
            f"- [{row['go_id']}] {row['go_term']} "
            f"(bg={row['bg_count']}, top={row['top_count']}, fold={row['fold_enrichment']:.2f}x, "
            f"p={row['p_value']:.2e}, q={row['q_value']:.2e})"
        )

    try:
        import matplotlib.pyplot as plt
        top_plot = res_df.head(10).iloc[::-1]
        safe_p = np.clip(top_plot['p_value'].values, 1e-300, 1.0)
        plt.figure(figsize=(9, 6))
        plt.barh(range(len(top_plot)), -np.log10(safe_p), color='C0')
        plt.yticks(range(len(top_plot)), top_plot['go_term'])
        plt.xlabel('-log10(p-value)')
        plt.title(f'Human GO Enrichment: Top {top_n} Unique NPI Genes (M={M:,})')
        plt.tight_layout()
        fig_path = os.path.join(RESULTS_DIR, f'go_enrichment_top{top_n}.png')
        plt.savefig(fig_path, dpi=300)
        plt.close()
        print(f"Saved barplot to {fig_path}")
    except Exception:
        print("matplotlib not available or plotting failed; skipping figure generation.")


if __name__ == '__main__':
    run_enrichment()
