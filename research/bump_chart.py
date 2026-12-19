"""Generate a publication-quality bump chart tracing gene ranks across 5 audit stages:
  1. Raw GWAS Traits (EFO-standardized count)
  2. GWAS-Only NPI (domain + log EFO + v4.1 pLI)
  3. Multi-Omic NPI (+ GRCh38 ClinVar Mendelian breadth)
  4. Citation-Adjusted NPI (OLS-residualized on log1p(gene2pubmed))

Note: Stage 2b (Locus-Collapsed) is also printed to console alongside exact ranks.
"""

import os
import sqlite3

from research.paths import DB_PATH, RESULTS_DIR

TRACKED_GENES = {
    # Under-studied rising hubs
    'MYRF': 'rising',
    'ZFPM2': 'rising',
    'CELSR2': 'rising',
    'KANSL1': 'rising',
    'CUX2': 'rising',
    'AUTS2': 'rising',
    # Stable constrained anchors
    'CFH': 'stable',
    'ATXN2': 'stable',
    'TRPS1': 'stable',
    'JMJD1C': 'stable',
    'FADS2': 'stable',
    # Famous / heavily studied or LoF-tolerant hubs
    'TP53': 'attenuated',
    'APOE': 'attenuated',
    'ABO': 'attenuated',
}

COLORS = {
    'rising': '#0d9488',
    'stable': '#4f46e5',
    'attenuated': '#dc2626',
}


def run_bump_chart():
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd

    mo_csv = os.path.join(RESULTS_DIR, 'multi_omic_npi.csv')
    cit_csv = os.path.join(RESULTS_DIR, 'citation_adjusted_npi.csv')
    if not os.path.exists(mo_csv) or not os.path.exists(cit_csv):
        print("Error: multi_omic_npi.csv and citation_adjusted_npi.csv are required.")
        return

    mo = pd.read_csv(mo_csv).drop_duplicates('gene_id', keep='first')
    cit = pd.read_csv(cit_csv).drop_duplicates('gene_id', keep='first')
    df = pd.merge(
        mo[['gene_id', 'symbol', 'total_raw_traits', 'total_efo_traits', 'Pleiotropy_Index',
            'MultiOmic_NPI', 'rank_gwas_npi', 'rank_multi_omic', 'is_locus_lead']],
        cit[['gene_id', 'pubmed_count', 'multi_omic_npi_resid', 'rank_resid']],
        on='gene_id',
        how='inner',
    )

    df['rank_raw'] = df['total_raw_traits'].rank(ascending=False, method='min').astype(int)
    stages = ['rank_raw', 'rank_gwas_npi', 'rank_multi_omic', 'rank_resid']
    stage_labels = [
        '1. Raw GWAS\nTraits',
        '2. GWAS-Only\nNPI (+pLI)',
        '3. Multi-Omic\nNPI (+ClinVar)',
        '4. Citation-Adjusted\nNPI (gene2pubmed)',
    ]

    sub = df[df['symbol'].isin(TRACKED_GENES)].copy()
    print("--- Rank Trajectory Across 4 Audit Stages (n=25,515 unique human genes) ---")
    print(f"{'Gene':<8} {'Group':<11} {'Papers':>7} {'Raw':>6} {'GWAS_NPI':>9} {'MultiOmic':>10} {'CitAdj':>7}")
    for sym in TRACKED_GENES:
        row = sub[sub['symbol'] == sym]
        if row.empty:
            continue
        r = row.iloc[0]
        print(
            f"{sym:<8} {TRACKED_GENES[sym]:<11} {int(r['pubmed_count']):>7,} "
            f"#{int(r['rank_raw']):<5} #{int(r['rank_gwas_npi']):<8} "
            f"#{int(r['rank_multi_omic']):<9} #{int(r['rank_resid']):<6}"
        )

    fig, ax = plt.subplots(figsize=(12.5, 7.6))
    xs = np.arange(len(stages))

    # Plot curves (log10 rank axis so #1-#20 and #500-#3000 are both crystal clear)
    label_positions_left = []
    label_positions_right = []
    for sym, grp in TRACKED_GENES.items():
        row = sub[sub['symbol'] == sym]
        if row.empty:
            continue
        r = row.iloc[0]
        ys = np.array([float(r[s]) for s in stages])
        color = COLORS[grp]
        lw = 2.4 if sym in ('MYRF', 'TP53', 'APOE', 'ZFPM2', 'CELSR2', 'CFH', 'CUX2') else 1.7
        alpha = 0.92 if grp != 'stable' else 0.72
        ax.plot(xs, ys, marker='o', markersize=5.5, linewidth=lw, color=color, alpha=alpha, zorder=3)
        label_positions_left.append((ys[0], sym, color, int(r['rank_raw'])))
        label_positions_right.append((ys[-1], sym, color, int(r['rank_resid']), int(r['pubmed_count'])))

    # De-overlap left and right labels in log space
    def spread_labels(items, min_gap=0.14):
        items_sorted = sorted(items, key=lambda t: np.log10(max(t[0], 1)))
        log_ys = [np.log10(max(t[0], 1)) for t in items_sorted]
        for i in range(1, len(log_ys)):
            if log_ys[i] - log_ys[i - 1] < min_gap:
                log_ys[i] = log_ys[i - 1] + min_gap
        return [(10 ** ly, *rest) for ly, (_, *rest) in zip(log_ys, items_sorted)]

    for y_pos, sym, color, rank_val in spread_labels(label_positions_left, min_gap=0.115):
        ax.text(xs[0] - 0.08, y_pos, f"{sym} (#{rank_val})", ha='right', va='center',
                fontsize=8, fontweight='bold', color=color)

    for y_pos, sym, color, rank_val, papers in spread_labels(label_positions_right, min_gap=0.115):
        ax.text(xs[-1] + 0.08, y_pos, f"#{rank_val} {sym} ({papers:,}p)", ha='left', va='center',
                fontsize=8, fontweight='bold', color=color)

    ax.set_yscale('log')
    ax.set_ylim(5500, 0.7)  # Inverted log axis: #1 at top
    ax.set_yticks([1, 2, 5, 10, 25, 50, 100, 250, 500, 1000, 2500, 5000])
    ax.set_yticklabels([f"#{y}" for y in [1, 2, 5, 10, 25, 50, 100, 250, 500, 1000, 2500, 5000]], fontsize=8.5)
    ax.set_xticks(xs)
    ax.set_xticklabels(stage_labels, fontsize=9.5, fontweight='bold')
    ax.set_xlim(-0.62, len(stages) - 1 + 0.85)
    ax.grid(axis='y', linestyle=':', alpha=0.35)
    ax.grid(axis='x', linestyle='-', alpha=0.18)

    # Legend
    from matplotlib.lines import Line2D
    legend_handles = [
        Line2D([0], [0], color=COLORS['rising'], lw=2.5, marker='o', label='Under-studied rising hubs (low PubMed)'),
        Line2D([0], [0], color=COLORS['stable'], lw=2.2, marker='o', label='Stable constrained anchors'),
        Line2D([0], [0], color=COLORS['attenuated'], lw=2.5, marker='o', label='Mega-studied or LoF-tolerant hubs'),
    ]
    ax.legend(handles=legend_handles, loc='lower left', frameon=True, fontsize=8.5)
    ax.set_title(
        'How Progressive Statistical Controls Reshape Pleiotropy Rankings\n'
        '(25,515 Unique Human Genes · Inverted Log Rank Scale, #1 = Top)',
        fontsize=12.5,
        fontweight='bold',
        pad=14,
    )
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    out_path = os.path.join(RESULTS_DIR, 'rank_bump_chart.png')
    plt.tight_layout()
    plt.savefig(out_path, dpi=220)
    plt.close()
    print(f"\nSaved bump chart to {out_path}")


if __name__ == '__main__':
    run_bump_chart()
