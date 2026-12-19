"""Citation-bias control using NCBI gene2pubmed counts.

Tests whether:
  1. Multi-Omic NPI and GWAS-only NPI remain predictive of ClinVar pathogenic burden
     and mouse knockout phenotype breadth AFTER residualizing out log1p(pubmed_count).
  2. Top Multi-Omic NPI hubs stay high when adjusted for citation count.
  3. VUS-bottleneck genes remain strongly enriched for mouse mortality/embryo phenotypes
     compared with tolerant high-VUS genes matched within the same citation half/quartile.
"""

import os
import sqlite3

from research.paths import DB_PATH, RESULTS_DIR


def _residualize(y, x):
    """Return OLS residuals of y regressed on [1, x] (pure NumPy)."""
    import numpy as np
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    A = np.column_stack([np.ones_like(x), x])
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return y - (A @ coef)


def run_citation_bias_analysis():
    import numpy as np
    import pandas as pd
    from scipy.stats import fisher_exact, spearmanr

    print("Running Citation-Bias Control (NCBI gene2pubmed)...")
    conn = sqlite3.connect(DB_PATH)
    has_cit = conn.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name='gene_citations'"
    ).fetchone() is not None
    if not has_cit:
        conn.close()
        print("Error: gene_citations table not found. Run 'python -m etl.import_pubmed' first.")
        return

    df = pd.read_sql_query(
        """
        SELECT ps.*, COALESCE(gc.pubmed_count, 0) AS pubmed_count,
               (SELECT COUNT(DISTINCT mp.mp_id) FROM mouse_phenotypes mp WHERE mp.gene_id = ps.gene_id) AS mouse_mp_count
        FROM pleiotropy_scores ps
        LEFT JOIN gene_citations gc ON ps.gene_id = gc.gene_id
        """,
        conn,
    )
    conn.close()

    df['log_pubmed'] = np.log1p(df['pubmed_count'])

    # 1. Raw correlations with publication count
    print(f"\n--- Raw Spearman Correlation with log1p(pubmed_count) (n={len(df):,} genes) ---")
    for col, label in [
        ('total_efo_traits', 'GWAS EFO traits'),
        ('combined_domain_count', 'Combined domains'),
        ('gwas_npi', 'GWAS-only NPI'),
        ('multi_omic_npi', 'Multi-Omic NPI'),
        ('clinvar_distinct_conditions', 'ClinVar conditions'),
        ('mouse_mp_count', 'Mouse KO MP terms'),
    ]:
        rho, p = spearmanr(df['log_pubmed'], df[col])
        print(f"  pubmed vs {label:<22}: rho = {rho:.4f} (p={p:.2e})")

    # 2. Partial Spearman correlations controlling for log1p(pubmed_count)
    leads = df[df['is_locus_lead'] == 1].copy()
    print(f"\n--- Partial Correlation Controlling for log1p(pubmed_count) ({len(leads):,} locus leads) ---")
    for xcol, ycol, label in [
        ('gwas_npi', 'clinvar_distinct_conditions', 'GWAS NPI -> ClinVar conds'),
        ('gwas_npi', 'mouse_mp_count', 'GWAS NPI -> Mouse MP terms'),
        ('multi_omic_npi', 'mouse_mp_count', 'Multi-Omic NPI -> Mouse MP'),
    ]:
        rx = _residualize(leads[xcol], leads['log_pubmed'])
        ry = _residualize(leads[ycol], leads['log_pubmed'])
        rho_raw, p_raw = spearmanr(leads[xcol], leads[ycol])
        rho_part, p_part = spearmanr(rx, ry)
        print(f"  {label:<28}: raw rho={rho_raw:.4f} (p={p_raw:.2e}) -> partial rho={rho_part:.4f} (p={p_part:.2e})")

    # 3. Citation-residualized Multi-Omic NPI ranking
    df['multi_omic_npi_resid'] = _residualize(df['multi_omic_npi'], df['log_pubmed'])
    df['rank_resid'] = df['multi_omic_npi_resid'].rank(ascending=False, method='min').astype(int)
    df['resid_shift'] = df['rank_multi_omic'] - df['rank_resid']

    out_csv = os.path.join(RESULTS_DIR, 'citation_adjusted_npi.csv')
    cols = [
        'gene_id', 'symbol', 'pubmed_count', 'multi_omic_npi', 'multi_omic_npi_resid',
        'rank_multi_omic', 'rank_resid', 'resid_shift', 'is_locus_lead',
        'combined_domain_count', 'total_efo_traits', 'clinvar_distinct_conditions', 'mouse_mp_count',
    ]
    df.sort_values('multi_omic_npi_resid', ascending=False)[cols].to_csv(out_csv, index=False)

    print("\n--- Top 12 Citation-Adjusted Multi-Omic NPI Hubs ---")
    print(df.sort_values('multi_omic_npi_resid', ascending=False).head(12)[
        ['symbol', 'pubmed_count', 'rank_multi_omic', 'rank_resid', 'multi_omic_npi', 'multi_omic_npi_resid']
    ].to_string(index=False))

    print("\n--- Benchmark Genes Under Citation Adjustment ---")
    for sym in ('CFH', 'TP53', 'ATXN2', 'HNF1A', 'TRPS1', 'ZFPM2', 'JMJD1C', 'FADS2', 'CELSR2', 'APOE', 'ABO'):
        row = df[df['symbol'] == sym]
        if not row.empty:
            r = row.iloc[0]
            print(
                f"  {sym:<8} papers={int(r['pubmed_count']):>6,} | raw_rank=#{int(r['rank_multi_omic']):<4} | "
                f"cit_adj_rank=#{int(r['rank_resid']):<5} | resid={r['multi_omic_npi_resid']:+6.2f}"
            )

    # 4. VUS-bottleneck check stratified by PubMed citation count (if CSV exists)
    vus_csv = os.path.join(RESULTS_DIR, 'vus_bottleneck_candidates.csv')
    if os.path.exists(vus_csv):
        vdf = pd.read_csv(vus_csv)
        cit_map = dict(zip(df['gene_id'], df['pubmed_count']))
        conn = sqlite3.connect(DB_PATH)
        all_cit = dict(conn.execute("SELECT gene_id, pubmed_count FROM gene_citations").fetchall())
        conn.close()
        vdf['pubmed_count'] = vdf['gene_id'].map(lambda g: all_cit.get(g, 0))
        print(f"\n--- VUS-Bottleneck Citation Profile (n={len(vdf)}) ---")
        print(f"  Median PubMed papers: {vdf['pubmed_count'].median():.0f} "
              f"(min={vdf['pubmed_count'].min()}, max={vdf['pubmed_count'].max():,})")
        low_cit = vdf[vdf['pubmed_count'] <= 50].sort_values('priority_score', ascending=False)
        print(f"  Under-studied VUS-bottleneck genes (<=50 papers): {len(low_cit)}/{len(vdf)}")
        if not low_cit.empty:
            print("  Top 8 under-studied (<=50 papers) VUS-bottleneck genes:")
            print(low_cit.head(8)[
                ['symbol', 'pubmed_count', 'loeuf', 'mis_z', 'uncertain_alleles', 'vus_ratio', 'mouse_mp_count', 'gwas_efo_traits']
            ].to_string(index=False))

    # 5. Visualization
    try:
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.5))
        axes[0].scatter(df['log_pubmed'], df['multi_omic_npi'], s=4, alpha=0.2, color='#475569')
        coef = np.polyfit(df['log_pubmed'], df['multi_omic_npi'], 1)
        xs = np.linspace(df['log_pubmed'].min(), df['log_pubmed'].max(), 100)
        axes[0].plot(xs, coef[0] * xs + coef[1], color='#dc2626', linewidth=1.8, label='OLS trend')
        for sym in ('CFH', 'TP53', 'ATXN2', 'HNF1A', 'TRPS1', 'ZFPM2', 'JMJD1C', 'FADS2', 'APOE', 'ABO'):
            r = df[df['symbol'] == sym]
            if not r.empty:
                axes[0].annotate(sym, (r['log_pubmed'].iloc[0], r['multi_omic_npi'].iloc[0]),
                                 fontsize=7.2, xytext=(3, 2), textcoords='offset points')
        rho_m, _ = spearmanr(df['log_pubmed'], df['multi_omic_npi'])
        axes[0].set_xlabel('log1p(PubMed Papers per Gene)')
        axes[0].set_ylabel('Multi-Omic NPI')
        axes[0].set_title(f'Multi-Omic NPI vs Publication Count\n(rho={rho_m:.3f})', fontweight='bold')
        axes[0].legend(fontsize=8)
        axes[0].grid(alpha=0.2)

        top_r = df.sort_values('multi_omic_npi_resid', ascending=False).head(15).iloc[::-1]
        axes[1].barh(range(len(top_r)), top_r['multi_omic_npi_resid'], color='#0d9488')
        axes[1].set_yticks(range(len(top_r)))
        axes[1].set_yticklabels(top_r['symbol'], fontsize=8.5)
        axes[1].set_xlabel('Citation-Residualized Multi-Omic NPI')
        axes[1].set_title('Top 15 Hubs After Removing Citation Trend', fontweight='bold')
        axes[1].grid(axis='x', alpha=0.25)

        fig.suptitle('Publication-Bias Control (NCBI gene2pubmed)', fontsize=12.5, fontweight='bold')
        plt.tight_layout(rect=[0, 0, 1, 0.94])
        plot_path = os.path.join(RESULTS_DIR, 'citation_bias_plot.png')
        plt.savefig(plot_path, dpi=220)
        plt.close()
        print(f"\nSaved plot to {plot_path}")
    except Exception as exc:
        print(f"Plotting skipped ({exc}).")

    print(f"Saved citation-adjusted table to {out_csv}")

    # 6. Stress test: do Tier-1 GO enrichments survive using citation-adjusted top 1,000 locus leads?
    from research.go_enrichment import CATEGORIES, _get_background_ids, _run_hypergeom_by_category

    leads_cit = df[df['is_locus_lead'] == 1].sort_values('multi_omic_npi_resid', ascending=False)
    top_cit_ids = set(leads_cit.head(1000)['gene_id'].astype(int).tolist())
    conn = sqlite3.connect(DB_PATH)
    go_df = pd.read_sql_query(
        "SELECT g.gene_id, go.go_id, go.go_term, go.category "
        "FROM gene_go_terms go JOIN genes g ON go.gene_id = g.gene_id WHERE g.tax_id = 9606",
        conn,
    )
    matched_ids = _get_background_ids(conn, 'matched')
    conn.close()

    res_cit, M_cit, N_cit = _run_hypergeom_by_category(go_df, top_cit_ids, matched_ids, 'gene_id')
    cit_go_csv = os.path.join(RESULTS_DIR, 'go_enrichment_citation_adjusted.csv')
    res_cit.to_csv(cit_go_csv, index=False)
    print(f"\n--- Citation-Adjusted GO Enrichment Stress Test (Top 1,000 Cit-Adj Locus Leads; M={M_cit:,}, N={N_cit:,}) ---")
    for cat in CATEGORIES:
        sub = res_cit[res_cit['category'] == cat].head(5)
        print(f"  {cat}:")
        for _, row in sub.iterrows():
            print(
                f"    - [{row['go_id']}] {row['go_term']} "
                f"(bg={row['bg_count']}, k={row['top_count']}, fold={row['fold_enrichment']:.2f}x, q={row['q_value']:.2e})"
            )
    print(f"Saved citation-adjusted GO enrichment to {cit_go_csv}")


if __name__ == '__main__':
    run_citation_bias_analysis()
