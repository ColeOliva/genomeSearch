"""Integrate GRCh38 ClinVar Mendelian disease breadth with GWAS+gnomAD NPI.

Provides:
- Pure-Python `parse_clinvar_phenotypes()` splitter (splits on '|' and ';', strips boilerplate)
- Multi-Omic NPI combining:
    45% Union domain breadth (GWAS + ClinVar mapped via word-boundary regex, capped at 8)
    20% Log-scaled GWAS EFO trait breadth
    10% Log-scaled ClinVar distinct Mendelian conditions
    25% Canonical gnomAD evolutionary constraint (pLI, plus LOEUF sensitivity variant)
- Ablation & independent validation tests comparing GWAS-only NPI vs Multi-Omic NPI:
    * Whether top GWAS+gnomAD locus leads carry significantly more Mendelian variants/conditions
      (Fisher's exact test + Mann-Whitney U test)
    * Spearman rank correlations across scoring variants
    * Top genes boosted by adding Mendelian ClinVar burden
"""

import os
import re
import sqlite3
from collections import defaultdict

from research.paths import DB_PATH, RESULTS_DIR
from research.semantic_clustering import categorize_trait

PHENO_SPLIT_RE = re.compile(r'[|;]+')
BOILERPLATE_PHENOTYPES = {
    '', '-', 'none', 'unknown', 'not provided', 'not specified',
    'see cases', 'incidental discovery', 'inborn genetic diseases',
    'all highly penetrant', 'genetic disease',
}


def parse_clinvar_phenotypes(phenotype_list):
    """Return set of cleaned, lowercase Mendelian condition labels from a ClinVar phenotype_list."""
    if not phenotype_list or not isinstance(phenotype_list, str):
        return set()
    cleaned = set()
    for part in PHENO_SPLIT_RE.split(phenotype_list):
        label = ' '.join(part.strip().lower().split())
        if label and label not in BOILERPLATE_PHENOTYPES:
            cleaned.add(label)
    return cleaned


def load_clinvar_gene_metrics(conn):
    """Aggregate GRCh38 ClinVar pathogenic variant & Mendelian condition metrics per human gene_id."""
    variants_by_gene = defaultdict(set)
    conds_by_gene = defaultdict(set)

    for gid, var_id, allele_id, pheno_list in conn.execute(
        """
        SELECT cv.gene_id, cv.variation_id, cv.allele_id, cv.phenotype_list
        FROM clinvar_variants cv
        JOIN genes g ON cv.gene_id = g.gene_id
        WHERE g.tax_id = 9606 AND cv.assembly = 'GRCh38'
        """
    ):
        uid = var_id if var_id is not None else f'a:{allele_id}'
        variants_by_gene[gid].add(uid)
        if pheno_list:
            conds_by_gene[gid].update(parse_clinvar_phenotypes(pheno_list))

    summary_alleles = {}
    for gid, path_alleles in conn.execute(
        """
        SELECT s.gene_id, MAX(s.pathogenic_alleles)
        FROM clinvar_gene_summary s
        JOIN genes g ON s.gene_id = g.gene_id
        WHERE g.tax_id = 9606
        GROUP BY s.gene_id
        """
    ):
        summary_alleles[gid] = int(path_alleles or 0)

    metrics = {}
    all_gids = set(variants_by_gene) | set(conds_by_gene) | set(summary_alleles)
    for gid in all_gids:
        conds = conds_by_gene.get(gid, set())
        doms = set()
        for cond in conds:
            d_str = categorize_trait(cond)
            if d_str not in ('Other', 'Uncategorized'):
                doms.update(d_str.split(','))
        metrics[gid] = {
            'clinvar_path_variants': len(variants_by_gene.get(gid, set())),
            'clinvar_distinct_conditions': len(conds),
            'clinvar_domain_count': len(doms),
            'clinvar_domains': ', '.join(sorted(doms)),
            'clinvar_summary_path_alleles': summary_alleles.get(gid, 0),
        }
    return metrics


def _union_domains(gwas_str, cv_str):
    doms = set()
    for s in (gwas_str, cv_str):
        if isinstance(s, str) and s.strip():
            doms.update(d.strip() for d in s.split(',') if d.strip())
    return ', '.join(sorted(doms)), len(doms)


def run_clinvar_integration():
    import numpy as np
    import pandas as pd
    from scipy.stats import fisher_exact, mannwhitneyu

    print("Running ClinVar GRCh38 Mendelian Integration & Ablation...")
    loci_csv = os.path.join(RESULTS_DIR, 'npi_with_loci.csv')
    npi_csv = os.path.join(RESULTS_DIR, 'normalized_pleiotropy_index.csv')
    source_csv = loci_csv if os.path.exists(loci_csv) else npi_csv
    if not os.path.exists(source_csv):
        print(f"Error: {npi_csv} not found. Run scoring_metric first.")
        return

    df = pd.read_csv(source_csv).drop_duplicates(subset=['gene_id'], keep='first').copy()
    conn = sqlite3.connect(DB_PATH)
    cv_metrics = load_clinvar_gene_metrics(conn)
    conn.close()

    cv_df = pd.DataFrame.from_dict(cv_metrics, orient='index').reset_index().rename(columns={'index': 'gene_id'})
    df = pd.merge(df, cv_df, on='gene_id', how='left')
    for col in ('clinvar_path_variants', 'clinvar_distinct_conditions', 'clinvar_domain_count', 'clinvar_summary_path_alleles'):
        df[col] = df[col].fillna(0).astype(int)
    df['clinvar_domains'] = df['clinvar_domains'].fillna('')
    df['has_clinvar_path'] = df['clinvar_path_variants'] > 0

    # Union GWAS + ClinVar medical domains (still capped at 8)
    unions = [_union_domains(g, c) for g, c in zip(df['domain_list'], df['clinvar_domains'])]
    df['combined_domains'] = [u[0] for u in unions]
    df['combined_domain_count'] = [u[1] for u in unions]
    df['clinvar_added_domains'] = df['combined_domain_count'] - df['unique_domain_count']

    # Multi-Omic NPI: 45% Combined Domains + 20% Log GWAS EFO + 10% Log ClinVar Conditions + 25% Constraint
    trait_col = 'total_efo_traits' if 'total_efo_traits' in df.columns else 'total_raw_traits'
    log_gwas = np.log1p(df[trait_col])
    log_cv = np.log1p(df['clinvar_distinct_conditions'])
    max_gwas = log_gwas.max()
    max_cv = log_cv.max()

    med_pli = df['pli'].median()
    pli_imp = df['pli'].fillna(med_pli)
    lc = 1.0 - np.clip(df['loeuf'], 0.0, 2.0) / 2.0
    lc_imp = lc.fillna(lc.median())

    df['multi_domain_score'] = (df['combined_domain_count'] / 8.0) * 45.0
    df['multi_gwas_score'] = (log_gwas / max_gwas) * 20.0 if max_gwas > 0 else 0.0
    df['multi_clinvar_score'] = (log_cv / max_cv) * 10.0 if max_cv > 0 else 0.0
    df['multi_constraint_score'] = pli_imp * 25.0
    df['MultiOmic_NPI'] = (
        df['multi_domain_score'] + df['multi_gwas_score'] + df['multi_clinvar_score'] + df['multi_constraint_score']
    )
    df['MultiOmic_NPI_LOEUF'] = (
        df['multi_domain_score'] + df['multi_gwas_score'] + df['multi_clinvar_score'] + lc_imp * 25.0
    )

    df['rank_gwas_npi'] = df['Pleiotropy_Index'].rank(ascending=False, method='min').astype(int)
    df['rank_multi_omic'] = df['MultiOmic_NPI'].rank(ascending=False, method='min').astype(int)
    df['rank_shift'] = df['rank_gwas_npi'] - df['rank_multi_omic']  # positive = rose after adding ClinVar

    df = df.sort_values(['MultiOmic_NPI', 'symbol'], ascending=[False, True])
    assert df['gene_id'].is_unique

    os.makedirs(RESULTS_DIR, exist_ok=True)
    out_all = os.path.join(RESULTS_DIR, 'multi_omic_npi.csv')
    df.to_csv(out_all, index=False)

    has_loci = 'is_locus_lead' in df.columns
    if has_loci:
        leads_df = df[df['is_locus_lead'] == True].copy()
        out_loci = os.path.join(RESULTS_DIR, 'multi_omic_npi_loci.csv')
        leads_df.to_csv(out_loci, index=False)
        eval_df = leads_df
        eval_label = f"{len(leads_df):,} independent locus leads"
    else:
        eval_df = df
        eval_label = f"{len(df):,} unique genes"

    print(f"  Merged ClinVar GRCh38 into {len(df):,} GWAS genes "
          f"({df['has_clinvar_path'].sum():,} genes carry >=1 GRCh38 pathogenic variant; "
          f"{(df['clinvar_added_domains'] > 0).sum():,} gained >=1 new medical domain)")

    # Independent cross-validation: do top GWAS-only NPI locus leads carry more Mendelian burden?
    print(f"\n--- Independent ClinVar Cross-Validation ({eval_label}) ---")
    sorted_eval = eval_df.sort_values('Pleiotropy_Index', ascending=False)
    for k in (100, 500, 1000):
        if len(sorted_eval) <= k:
            continue
        top = sorted_eval.head(k)
        rest = sorted_eval.iloc[k:]
        t_pos = int(top['has_clinvar_path'].sum())
        r_pos = int(rest['has_clinvar_path'].sum())
        odds, p_fisher = fisher_exact([[t_pos, len(top) - t_pos], [r_pos, len(rest) - r_pos]], alternative='greater')
        _, p_mwu = mannwhitneyu(top['clinvar_distinct_conditions'], rest['clinvar_distinct_conditions'], alternative='greater')
        print(
            f"  Top {k:>4} GWAS NPI vs rest: "
            f"{t_pos}/{len(top)} ({100*t_pos/len(top):.1f}%) vs {r_pos}/{len(rest)} ({100*r_pos/len(rest):.1f}%) "
            f"ClinVar+ | OR={odds:.2f}x (Fisher p={p_fisher:.2e}) | MWU cond p={p_mwu:.2e}"
        )

    # Ablation Spearman correlations
    rho_npi = df['Pleiotropy_Index'].corr(df['MultiOmic_NPI'], method='spearman')
    rho_loeuf = df['Pleiotropy_Index'].corr(df['MultiOmic_NPI_LOEUF'], method='spearman')
    rho_cv_only = df['Pleiotropy_Index'].corr(df['clinvar_distinct_conditions'], method='spearman')
    print("\n--- Ablation: Spearman Correlation vs GWAS-Only NPI ---")
    print(f"  GWAS-only NPI vs Multi-Omic NPI (pLI):   rho = {rho_npi:.4f}")
    print(f"  GWAS-only NPI vs Multi-Omic NPI (LOEUF): rho = {rho_loeuf:.4f}")
    print(f"  GWAS-only NPI vs ClinVar conditions:     rho = {rho_cv_only:.4f}")

    cols = ['symbol', 'MultiOmic_NPI', 'Pleiotropy_Index', 'rank_gwas_npi', 'rank_multi_omic',
            'unique_domain_count', 'combined_domain_count', trait_col, 'clinvar_distinct_conditions', 'clinvar_path_variants', 'pli']
    print("\n--- TOP 15 MULTI-OMIC NPI GENES (GWAS + ClinVar GRCh38 + gnomAD) ---")
    print(df.head(15)[cols].to_string(index=False))

    # Top genes among the new top 200 that gained the most from adding ClinVar
    risers = df[df['rank_multi_omic'] <= 200].sort_values('rank_shift', ascending=False).head(10)
    print("\n--- BIGGEST RISERS INTO TOP 200 WHEN ADDING CLINVAR ---")
    print(risers[['symbol', 'rank_gwas_npi', 'rank_multi_omic', 'rank_shift',
                  'unique_domain_count', 'combined_domain_count', 'clinvar_distinct_conditions', 'clinvar_path_variants']].to_string(index=False))

    # 2-panel ablation plot
    try:
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.5))

        # Panel 1: % ClinVar-positive across GWAS-only NPI deciles (locus leads)
        tmp = eval_df.copy()
        tmp['decile'] = pd.qcut(tmp['Pleiotropy_Index'].rank(method='first'), 10, labels=[f'D{i}' for i in range(1, 11)])
        dec_rate = tmp.groupby('decile', observed=True)['has_clinvar_path'].mean() * 100.0
        axes[0].bar(range(len(dec_rate)), dec_rate.values, color='#0f766e')
        axes[0].set_xticks(range(len(dec_rate)))
        axes[0].set_xticklabels(dec_rate.index)
        axes[0].set_xlabel('GWAS-Only NPI Decile (D10 = highest)')
        axes[0].set_ylabel('% Carrying >=1 ClinVar GRCh38 Pathogenic Variant')
        axes[0].set_title(f'Mendelian Burden by GWAS NPI Decile\n({eval_label})', fontweight='bold')
        axes[0].grid(axis='y', alpha=0.25)

        # Panel 2: GWAS-Only NPI vs Multi-Omic NPI scatter (colored by ClinVar conditions)
        has_cv = df[df['has_clinvar_path']]
        no_cv = df[~df['has_clinvar_path']]
        axes[1].scatter(no_cv['Pleiotropy_Index'], no_cv['MultiOmic_NPI'], s=4, alpha=0.18, color='#94a3b8', label='No ClinVar P/LP')
        sc = axes[1].scatter(
            has_cv['Pleiotropy_Index'], has_cv['MultiOmic_NPI'],
            c=np.log1p(has_cv['clinvar_distinct_conditions']), cmap='viridis', s=8, alpha=0.65, label='ClinVar P/LP'
        )
        fig.colorbar(sc, ax=axes[1], label='log1p(ClinVar distinct conditions)')
        for sym in ('CFH', 'FADS2', 'JMJD1C', 'ATXN2', 'HNF1A', 'TRPS1', 'APOE', 'ABO', 'BRCA1', 'LDLR'):
            row = df[df['symbol'] == sym]
            if not row.empty:
                x, y = float(row['Pleiotropy_Index'].iloc[0]), float(row['MultiOmic_NPI'].iloc[0])
                axes[1].annotate(sym, (x, y), fontsize=7.5, xytext=(3, 3), textcoords='offset points')
        axes[1].plot([0, 100], [0, 100], '--', color='#dc2626', linewidth=0.9, alpha=0.6)
        axes[1].set_xlabel('GWAS-Only NPI')
        axes[1].set_ylabel('Multi-Omic NPI (GWAS + ClinVar)')
        axes[1].set_title(f'GWAS-Only vs Multi-Omic NPI (rho={rho_npi:.3f})', fontweight='bold')
        axes[1].legend(loc='upper left', fontsize=8)
        axes[1].grid(alpha=0.2)

        fig.suptitle('ClinVar GRCh38 Mendelian Integration & Ablation', fontsize=12.5, fontweight='bold')
        plt.tight_layout(rect=[0, 0, 1, 0.94])
        plot_path = os.path.join(RESULTS_DIR, 'clinvar_ablation_plot.png')
        plt.savefig(plot_path, dpi=220)
        plt.close()
        print(f"\nSaved ablation plot to {plot_path}")
    except Exception as exc:
        print(f"Plotting skipped ({exc}).")

    print(f"Saved multi-omic gene table to {out_all}")
    if has_loci:
        print(f"Saved multi-omic locus leads to {out_loci}")


if __name__ == '__main__':
    run_clinvar_integration()
