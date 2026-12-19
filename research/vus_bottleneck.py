"""Normalized VUS Bottleneck / Reclassification-Priority Analysis.

Identifies severely LoF-intolerant human genes (gnomAD v4.1 LOEUF < 0.35 & pLI > 0.9)
that carry a disproportionately high burden of ClinVar Variants of Uncertain Significance
(VUS) relative to total ClinVar alleles tested (controlling for gene length / submission
volume), yet have very few GRCh38 Pathogenic / Likely pathogenic variants (<= 2).

Cross-checks candidate genes against independent biological evidence already in
`data/genome.db`:
  - gnomAD v4.1 missense constraint (`mis_z`)
  - Human GWS GWAS associations (`is_gws = 1`)
  - MGI mouse knockout phenotypes (total MP terms, mortality/embryo terms)
"""

import math
import os
import sqlite3
from collections import defaultdict

from research.paths import DB_PATH, RESULTS_DIR


def classify_vus_cohort(pli, loeuf, grch38_path, uncertain_alleles, total_alleles, min_vus=50, min_vus_ratio=0.50):
    """Pure-Python cohort classifier (testable without pandas/scipy)."""
    if pli is None or loeuf is None or total_alleles is None or total_alleles <= 0:
        return 'unclassified'
    vus = uncertain_alleles or 0
    vus_ratio = vus / total_alleles
    is_constrained = (pli > 0.9 and loeuf < 0.35)
    is_tolerant = (pli < 0.1 and loeuf > 0.8)

    if is_constrained and vus >= min_vus and vus_ratio >= min_vus_ratio and (grch38_path or 0) <= 2:
        return 'vus_bottleneck'
    if is_constrained and (grch38_path or 0) >= 10:
        return 'constrained_established'
    if is_tolerant and vus >= min_vus and vus_ratio >= min_vus_ratio and (grch38_path or 0) <= 2:
        return 'tolerant_high_vus'
    return 'other'


def compute_vus_priority(loeuf, vus_ratio, uncertain_alleles, has_mouse_ko, has_gwas):
    """Transparent 0-100 prioritization score combining constraint, VUS share/volume, and evidence."""
    if loeuf is None:
        return 0.0
    c_score = (1.0 - min(max(loeuf, 0.0), 1.0)) * 40.0
    r_score = min(max(vus_ratio or 0.0, 0.0), 1.0) * 25.0
    v_score = min(math.log1p(max(uncertain_alleles or 0, 0)) / math.log1p(3000), 1.0) * 20.0
    e_score = (7.5 if has_mouse_ko else 0.0) + (7.5 if has_gwas else 0.0)
    return round(c_score + r_score + v_score + e_score, 4)


def run_vus_bottleneck_analysis():
    import numpy as np
    import pandas as pd
    from scipy.stats import fisher_exact, mannwhitneyu

    print("Running Normalized VUS Bottleneck Analysis...")
    conn = sqlite3.connect(DB_PATH)

    # Canonical gnomAD v4.1 constraints (1 row per human gene)
    v4_df = pd.read_sql_query(
        """
        SELECT g.gene_id, g.symbol, g.name, g.chromosome, g.map_location,
               gc.transcript, gc.is_mane_select, gc.pli, gc.loeuf, gc.oe_lof, gc.mis_z, gc.oe_mis
        FROM gene_constraints gc
        JOIN genes g ON gc.gene_id = g.gene_id
        WHERE g.tax_id = 9606 AND gc.gnomad_version = 'v4.1'
        """,
        conn,
    )

    # ClinVar gene summary (submission/allele volume normalizer)
    cv_sum_df = pd.read_sql_query(
        """
        SELECT gene_id,
               MAX(total_submissions) AS total_submissions,
               MAX(total_alleles) AS total_alleles,
               MAX(pathogenic_alleles) AS summary_path_alleles,
               MAX(uncertain_alleles) AS uncertain_alleles,
               MAX(conflicting_alleles) AS conflicting_alleles
        FROM clinvar_gene_summary
        GROUP BY gene_id
        """,
        conn,
    )

    # Exact GRCh38 pathogenic/likely pathogenic variant count
    cv_var_df = pd.read_sql_query(
        """
        SELECT gene_id, COUNT(DISTINCT variation_id) AS grch38_path_variants
        FROM clinvar_variants
        WHERE assembly = 'GRCh38'
        GROUP BY gene_id
        """,
        conn,
    )

    # GWS GWAS counts
    gwas_df = pd.read_sql_query(
        """
        SELECT gene_id, COUNT(DISTINCT efo_trait) AS gwas_efo_traits
        FROM gene_traits
        WHERE is_gws = 1
        GROUP BY gene_id
        """,
        conn,
    )

    # Mouse knockout phenotypes (total terms + developmental lethality indicator)
    mouse_mp = defaultdict(set)
    lethality_genes = set()
    for gid, term_name in conn.execute(
        """
        SELECT mp.gene_id, mpt.term_name
        FROM mouse_phenotypes mp
        JOIN mouse_phenotype_terms mpt ON mp.mp_id = mpt.mp_id
        """
    ):
        mouse_mp[gid].add(term_name)
        t_low = (term_name or '').lower()
        if any(k in t_low for k in ('mortality', 'lethality', 'embryo')):
            lethality_genes.add(gid)

    # Multi-Omic NPI rank if available
    has_pl = conn.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name='pleiotropy_scores'"
    ).fetchone() is not None
    if has_pl:
        pl_df = pd.read_sql_query(
            "SELECT gene_id, multi_omic_npi, rank_multi_omic, combined_domain_count, is_locus_lead FROM pleiotropy_scores",
            conn,
        )
    else:
        pl_df = pd.DataFrame(columns=['gene_id', 'multi_omic_npi', 'rank_multi_omic', 'combined_domain_count', 'is_locus_lead'])
    conn.close()

    df = (
        v4_df
        .merge(cv_sum_df, on='gene_id', how='left')
        .merge(cv_var_df, on='gene_id', how='left')
        .merge(gwas_df, on='gene_id', how='left')
        .merge(pl_df, on='gene_id', how='left')
    )
    for col in ('total_submissions', 'total_alleles', 'summary_path_alleles',
                'uncertain_alleles', 'conflicting_alleles', 'grch38_path_variants', 'gwas_efo_traits'):
        df[col] = df[col].fillna(0).astype(int)

    df['mouse_mp_count'] = df['gene_id'].map(lambda g: len(mouse_mp.get(g, set())))
    df['has_mouse_ko'] = df['mouse_mp_count'] > 0
    df['has_mouse_mortality_embryo'] = df['gene_id'].isin(lethality_genes)
    df['has_gwas'] = df['gwas_efo_traits'] > 0

    df['vus_ratio'] = np.where(df['total_alleles'] > 0, df['uncertain_alleles'] / df['total_alleles'], np.nan)
    df['conflict_ratio'] = np.where(df['total_alleles'] > 0, df['conflicting_alleles'] / df['total_alleles'], np.nan)
    df['path_ratio'] = np.where(df['total_alleles'] > 0, df['grch38_path_variants'] / df['total_alleles'], np.nan)

    df['cohort'] = [
        classify_vus_cohort(p, l, gp, u, ta)
        for p, l, gp, u, ta in zip(
            df['pli'], df['loeuf'], df['grch38_path_variants'], df['uncertain_alleles'], df['total_alleles']
        )
    ]
    df['priority_score'] = [
        compute_vus_priority(l, vr, u, mko, hgw)
        for l, vr, u, mko, hgw in zip(
            df['loeuf'], df['vus_ratio'], df['uncertain_alleles'], df['has_mouse_ko'], df['has_gwas']
        )
    ]

    assert df['gene_id'].is_unique

    # Cohort summary & statistical tests
    print("\n--- Cohort Summary (normalized by total ClinVar alleles) ---")
    cohorts = {}
    for name in ('vus_bottleneck', 'constrained_established', 'tolerant_high_vus'):
        sub = df[df['cohort'] == name]
        cohorts[name] = sub
        if sub.empty:
            print(f"  {name}: 0 genes")
            continue
        print(
            f"  {name:<24} n={len(sub):>4} | med_LOEUF={sub['loeuf'].median():.3f} | "
            f"med_VUS_ratio={sub['vus_ratio'].median():.3f} | med_VUS={sub['uncertain_alleles'].median():.0f} | "
            f"med_mis_z={sub['mis_z'].median():.2f} | mouse_KO={100*sub['has_mouse_ko'].mean():.1f}% "
            f"(mort/emb={100*sub['has_mouse_mortality_embryo'].mean():.1f}%) | GWAS+={100*sub['has_gwas'].mean():.1f}% "
            f"(med_EFO={sub['gwas_efo_traits'].median():.0f})"
        )

    vb = cohorts['vus_bottleneck']
    th = cohorts['tolerant_high_vus']
    ce = cohorts['constrained_established']
    if not vb.empty and not th.empty:
        print("\n--- VUS-Bottleneck vs Tolerant High-VUS Control (same allele/VUS filter!) ---")
        for col, label in [
            ('mis_z', 'Missense constraint (mis_z)'),
            ('mouse_mp_count', 'Mouse KO MP terms'),
            ('gwas_efo_traits', 'GWS GWAS EFO traits'),
        ]:
            a = vb[col].dropna()
            b = th[col].dropna()
            _, p_mwu = mannwhitneyu(a, b, alternative='greater')
            print(f"  {label:<30}: med {a.median():.2f} vs {b.median():.2f} (MWU p={p_mwu:.2e})")
        for col, label in [
            ('has_mouse_ko', 'Has mouse KO data'),
            ('has_mouse_mortality_embryo', 'Mouse mortality/embryo term'),
            ('has_gwas', 'Has GWS GWAS hit'),
        ]:
            a_pos, b_pos = int(vb[col].sum()), int(th[col].sum())
            odds, p_f = fisher_exact(
                [[a_pos, len(vb) - a_pos], [b_pos, len(th) - b_pos]], alternative='greater'
            )
            print(
                f"  {label:<30}: {100*a_pos/len(vb):.1f}% vs {100*b_pos/len(th):.1f}% "
                f"(OR={odds:.2f}x, Fisher p={p_f:.2e})"
            )

    if not vb.empty and not ce.empty:
        _, p_len = mannwhitneyu(vb['total_alleles'], ce['total_alleles'], alternative='two-sided')
        print(
            f"\n  Testing-volume check (total_alleles): bottleneck med={vb['total_alleles'].median():.0f} "
            f"vs established med={ce['total_alleles'].median():.0f} (MWU p={p_len:.2e})"
        )

    # Export prioritized candidates + full constrained ClinVar comparison table
    os.makedirs(RESULTS_DIR, exist_ok=True)
    candidates = vb.sort_values(['priority_score', 'uncertain_alleles'], ascending=[False, False])
    out_csv = os.path.join(RESULTS_DIR, 'vus_bottleneck_candidates.csv')
    out_cols = [
        'gene_id', 'symbol', 'name', 'chromosome', 'map_location', 'transcript', 'is_mane_select',
        'pli', 'loeuf', 'mis_z', 'total_alleles', 'total_submissions', 'uncertain_alleles',
        'conflicting_alleles', 'grch38_path_variants', 'vus_ratio', 'conflict_ratio', 'path_ratio',
        'mouse_mp_count', 'has_mouse_ko', 'has_mouse_mortality_embryo', 'gwas_efo_traits',
        'multi_omic_npi', 'rank_multi_omic', 'combined_domain_count', 'is_locus_lead',
        'cohort', 'priority_score',
    ]
    candidates[out_cols].to_csv(out_csv, index=False)

    print(f"\n--- TOP 15 NORMALIZED VUS-BOTTLENECK CANDIDATES (n={len(candidates)}) ---")
    show_cols = ['symbol', 'priority_score', 'loeuf', 'mis_z', 'uncertain_alleles',
                 'total_alleles', 'vus_ratio', 'grch38_path_variants', 'mouse_mp_count', 'gwas_efo_traits']
    print(candidates.head(15)[show_cols].to_string(index=False))

    # 2-panel visualization
    try:
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.5))

        # Panel 1: vus_ratio vs LOEUF for genes with >=50 ClinVar alleles
        tested = df[df['total_alleles'] >= 50]
        other = tested[tested['cohort'] == 'other']
        axes[0].scatter(other['loeuf'], other['vus_ratio'], s=6, alpha=0.18, color='#94a3b8', label='Other (>=50 alleles)')
        if not th.empty:
            axes[0].scatter(th['loeuf'], th['vus_ratio'], s=14, alpha=0.45, color='#38bdf8', label=f'Tolerant high-VUS (n={len(th)})')
        if not ce.empty:
            axes[0].scatter(ce['loeuf'], ce['vus_ratio'], s=14, alpha=0.45, color='#22c55e', label=f'Constrained established (n={len(ce)})')
        if not vb.empty:
            axes[0].scatter(vb['loeuf'], vb['vus_ratio'], s=24, alpha=0.85, color='#dc2626', edgecolor='white', linewidth=0.3,
                            label=f'VUS bottleneck (n={len(vb)})')
            for _, row in candidates.head(8).iterrows():
                axes[0].annotate(row['symbol'], (row['loeuf'], row['vus_ratio']), fontsize=7, xytext=(3, 2), textcoords='offset points')
        axes[0].axvline(0.35, linestyle='--', color='#475569', linewidth=0.9, alpha=0.7)
        axes[0].axhline(0.50, linestyle='--', color='#475569', linewidth=0.9, alpha=0.7)
        axes[0].set_xlabel('gnomAD v4.1 LOEUF (lower = more constrained)')
        axes[0].set_ylabel('VUS / Total ClinVar Alleles')
        axes[0].set_title('Normalized VUS Share vs LoF Constraint', fontweight='bold')
        axes[0].legend(fontsize=7.5, loc='lower right')
        axes[0].grid(alpha=0.2)

        # Panel 2: Independent evidence comparison across cohorts
        labels = ['VUS Bottleneck\n(n=' + str(len(vb)) + ')', 'Tolerant High-VUS\n(n=' + str(len(th)) + ')',
                  'Constrained Est.\n(n=' + str(len(ce)) + ')']
        x = np.arange(len(labels))
        width = 0.25
        ko_rates = [100 * d['has_mouse_ko'].mean() if not d.empty else 0 for d in (vb, th, ce)]
        mort_rates = [100 * d['has_mouse_mortality_embryo'].mean() if not d.empty else 0 for d in (vb, th, ce)]
        gwas_rates = [100 * d['has_gwas'].mean() if not d.empty else 0 for d in (vb, th, ce)]
        axes[1].bar(x - width, ko_rates, width, label='Mouse KO data (%)', color='#6366f1')
        axes[1].bar(x, mort_rates, width, label='Mouse mort./embryo (%)', color='#dc2626')
        axes[1].bar(x + width, gwas_rates, width, label='GWS GWAS hit (%)', color='#0d9488')
        axes[1].set_xticks(x)
        axes[1].set_xticklabels(labels, fontsize=8.5)
        axes[1].set_ylabel('% of Genes')
        axes[1].set_ylim(0, 108)
        axes[1].set_title('Independent Biological Evidence by Cohort', fontweight='bold')
        axes[1].legend(fontsize=8)
        axes[1].grid(axis='y', alpha=0.25)

        fig.suptitle('ClinVar VUS Bottleneck in Evolutionarily Constrained Human Genes', fontsize=12.5, fontweight='bold')
        plt.tight_layout(rect=[0, 0, 1, 0.94])
        plot_path = os.path.join(RESULTS_DIR, 'vus_bottleneck_plot.png')
        plt.savefig(plot_path, dpi=220)
        plt.close()
        print(f"\nSaved plot to {plot_path}")
    except Exception as exc:
        print(f"Plotting skipped ({exc}).")

    print(f"Saved candidates CSV to {out_csv}")


if __name__ == '__main__':
    run_vus_bottleneck_analysis()
