import os
import sqlite3
import numpy as np
import pandas as pd
from math import comb

from research.paths import DB_PATH, RESULTS_DIR

TOP_N = 1000
CATEGORIES = ['Process', 'Function', 'Component']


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


def _get_background_ids(conn, background, id_col='gene_id'):
    """Return set of allowed human gene IDs for the requested enrichment background."""
    if background == 'all':
        q = "SELECT DISTINCT gene_id FROM genes WHERE tax_id = 9606"
    elif background == 'gwas':
        q = (
            "SELECT DISTINCT gt.gene_id FROM gene_traits gt "
            "JOIN genes g ON gt.gene_id = g.gene_id "
            "WHERE g.tax_id = 9606 AND gt.is_gws = 1"
        )
    elif background == 'matched':
        q = (
            "SELECT DISTINCT gt.gene_id FROM gene_traits gt "
            "JOIN gene_constraints gc ON gt.gene_id = gc.gene_id "
            "JOIN genes g ON gt.gene_id = g.gene_id "
            "WHERE g.tax_id = 9606 AND gt.is_gws = 1"
        )
    else:
        raise ValueError(f"Unknown background mode: {background}")
    return {int(r[0]) for r in conn.execute(q).fetchall()}


def _run_hypergeom_by_category(go_df, target_ids, allowed_bg_ids, id_col='gene_id'):
    """Compute GO enrichment split by category with within-category BH FDR."""
    from scipy.stats import hypergeom

    scoped_go = go_df[go_df[id_col].isin(allowed_bg_ids)]
    bg_ids = set(scoped_go[id_col].unique())
    M = len(bg_ids)
    targets = target_ids.intersection(bg_ids)
    N = len(targets)

    all_dfs = []
    for cat in CATEGORIES:
        cat_df = scoped_go[scoped_go['category'] == cat]
        if cat_df.empty or N == 0:
            continue
        go_meta = cat_df.drop_duplicates('go_id').set_index('go_id')['go_term'].to_dict()
        term_to_genes = cat_df.groupby('go_id')[id_col].apply(set).to_dict()

        records = []
        for go_id, geneset in term_to_genes.items():
            n = len(geneset)
            k = len(geneset.intersection(targets))
            if k == 0:
                continue
            pval = float(hypergeom.sf(k - 1, M, n, N))
            fold = (k / N) / (n / M) if n > 0 else 0.0
            records.append((go_id, go_meta.get(go_id, go_id), cat, n, k, fold, pval))

        if not records:
            continue
        cat_res = pd.DataFrame(
            records,
            columns=['go_id', 'go_term', 'category', 'bg_count', 'top_count', 'fold_enrichment', 'p_value'],
        )
        cat_res['q_value'] = benjamini_hochberg(cat_res['p_value'].values)
        cat_res = cat_res.sort_values(['q_value', 'p_value'])
        all_dfs.append(cat_res)

    combined = pd.concat(all_dfs, ignore_index=True) if all_dfs else pd.DataFrame(
        columns=['go_id', 'go_term', 'category', 'bg_count', 'top_count', 'fold_enrichment', 'p_value', 'q_value']
    )
    return combined, M, N


def run_enrichment(top_n=TOP_N, background='matched', locus_collapsed=True):
    """Run human-only GO enrichment split by category with selectable background."""
    # Prefer locus-collapsed leads when available
    leads_csv = os.path.join(RESULTS_DIR, 'npi_locus_collapsed.csv')
    npi_csv = os.path.join(RESULTS_DIR, 'normalized_pleiotropy_index.csv')
    if locus_collapsed and os.path.exists(leads_csv):
        source_csv = leads_csv
        mode_label = 'locus-collapsed leads'
    elif os.path.exists(npi_csv):
        source_csv = npi_csv
        mode_label = 'unique genes'
        locus_collapsed = False
    else:
        print(f"Error: {npi_csv} not found. Run scoring_metric first.")
        return

    print(f"Running human-only GO enrichment: top {top_n} {mode_label}, background={background}...")
    os.makedirs(RESULTS_DIR, exist_ok=True)

    df = pd.read_csv(source_csv).drop_duplicates(subset=['gene_id'], keep='first')
    top_ids = set(df.head(top_n)['gene_id'].astype(int).tolist())

    conn = sqlite3.connect(DB_PATH)
    go_df = pd.read_sql_query(
        '''
        SELECT g.gene_id, go.go_id, go.go_term, go.category
        FROM gene_go_terms go
        JOIN genes g ON go.gene_id = g.gene_id
        WHERE g.tax_id = 9606
        ''',
        conn,
    )
    allowed_all = _get_background_ids(conn, 'all')
    allowed_selected = _get_background_ids(conn, background)
    conn.close()

    # Primary split enrichment on selected matched background
    res_df, M, N = _run_hypergeom_by_category(go_df, top_ids, allowed_selected, 'gene_id')
    res_df['background'] = background
    res_df['bg_genes'] = M
    res_df['target_genes'] = N
    res_df = res_df.sort_values(['category', 'q_value', 'p_value'])

    split_csv = os.path.join(RESULTS_DIR, f'go_enrichment_top{top_n}_matched_split.csv')
    res_df.to_csv(split_csv, index=False)

    # Also write the overall top terms (all categories) against the `all` human background
    # for direct before/after comparison when desired.
    res_all_df, M_all, N_all = _run_hypergeom_by_category(go_df, top_ids, allowed_all, 'gene_id')
    out_csv = os.path.join(RESULTS_DIR, f'go_enrichment_top{top_n}.csv')
    res_df.sort_values('p_value').to_csv(out_csv, index=False)

    print(f"  Matched background ({background}): M={M:,}, N={N:,}, terms={len(res_df):,}")
    print(f"  All-human comparison:              M={M_all:,}, N={N_all:,}, terms={len(res_all_df):,}")

    for cat in CATEGORIES:
        sub = res_df[res_df['category'] == cat].head(6)
        print(f"\nTop {cat} terms (background={background}, M={M:,}):")
        if sub.empty:
            print("  (none)")
            continue
        for _, row in sub.iterrows():
            print(
                f"  - [{row['go_id']}] {row['go_term']} "
                f"(bg={row['bg_count']}, k={row['top_count']}, fold={row['fold_enrichment']:.2f}x, "
                f"q={row['q_value']:.2e})"
            )

    # 3-panel plot by category using the strict matched background
    try:
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 3, figsize=(17, 6.5))
        colors = {'Process': '#2563eb', 'Function': '#059669', 'Component': '#d97706'}
        for ax, cat in zip(axes, CATEGORIES):
            top_plot = res_df[res_df['category'] == cat].head(8).iloc[::-1]
            if top_plot.empty:
                ax.set_title(f"{cat} (no hits)")
                continue
            labels = [t if len(t) <= 38 else t[:35] + '...' for t in top_plot['go_term']]
            safe_q = np.clip(top_plot['q_value'].values, 1e-300, 1.0)
            ax.barh(range(len(top_plot)), -np.log10(safe_q), color=colors[cat])
            ax.set_yticks(range(len(top_plot)))
            ax.set_yticklabels(labels, fontsize=8.5)
            ax.set_xlabel('-log10(BH q-value)')
            ax.set_title(f'GO {cat}', fontweight='bold')
            ax.grid(axis='x', alpha=0.25)

        fig.suptitle(
            f'Human GO Enrichment by Category — Top {top_n} {mode_label.title()} '
            f'(Matched Background: {background}, M={M:,}, N={N:,})',
            fontsize=12,
            fontweight='bold',
        )
        plt.tight_layout(rect=[0, 0, 1, 0.94])
        fig_path = os.path.join(RESULTS_DIR, f'go_enrichment_top{top_n}.png')
        plt.savefig(fig_path, dpi=220)
        plt.close()
        print(f"\nSaved 3-panel barplot to {fig_path}")
    except Exception as exc:
        print(f"Plotting skipped ({exc}).")

    print(f"Saved split results to {split_csv}")
    print(f"Saved summary results to {out_csv}")


if __name__ == '__main__':
    run_enrichment()
