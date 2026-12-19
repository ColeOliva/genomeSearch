"""Locus / LD collapsing (greedy ±500 kb clumping) and reported-vs-mapped sensitivity checks.

Assigns each human gene a representative genomic coordinate (median position across
standard-chromosome GWS GWAS associations, falling back to NCBI cytogenetic band
`genes.chromosome` + `genes.map_location`). Uses PLINK-style greedy score-ordered
clumping: iteratively selects the highest-scoring unassigned gene as a locus lead and
assigns unassigned genes within ±`window_bp` (default 500 kb) of that lead to its
locus, avoiding chromosome-scale single-linkage chaining.
"""

import os
import sqlite3
from collections import defaultdict

from research.paths import DB_PATH, RESULTS_DIR

DEFAULT_WINDOW_BP = 500_000
STANDARD_CHROMS = {str(i) for i in range(1, 23)} | {'X', 'Y'}


def _median_int(values):
    s = sorted(values)
    n = len(s)
    mid = n // 2
    return int(s[mid]) if n % 2 == 1 else int((s[mid - 1] + s[mid]) // 2)


def load_gene_coordinates(conn):
    """Return dict gene_id -> {'chrom': str|None, 'pos': int|None, 'map_location': str|None}."""
    coords = {}
    for gid, chrom, map_loc in conn.execute(
        "SELECT gene_id, chromosome, map_location FROM genes WHERE tax_id = 9606"
    ):
        clean_chrom = chrom if chrom in STANDARD_CHROMS else None
        coords[gid] = {'chrom': clean_chrom, 'pos': None, 'map_location': map_loc or None}

    pos_by_gene = defaultdict(lambda: defaultdict(list))
    for gid, chrom, pos in conn.execute(
        "SELECT gene_id, chromosome, position FROM gene_traits "
        "WHERE is_gws = 1 AND position IS NOT NULL"
    ):
        if chrom in STANDARD_CHROMS and gid in coords:
            pos_by_gene[gid][chrom].append(int(pos))

    for gid, chrom_map in pos_by_gene.items():
        # Pick the chromosome with the most GWS hits for this gene
        best_chrom = max(chrom_map.items(), key=lambda kv: len(kv[1]))[0]
        coords[gid]['chrom'] = best_chrom
        coords[gid]['pos'] = _median_int(chrom_map[best_chrom])

    return coords


def assign_loci_records(records, window_bp=DEFAULT_WINDOW_BP, score_key='Pleiotropy_Index'):
    """Pure-Python locus clustering helper (no pandas dependency for fast unit testing).

    Each record must contain: 'gene_id', 'chrom', 'pos', 'map_location', and `score_key`.
    Returns a new list of dicts augmented with 'locus_id', 'locus_size', and 'is_locus_lead'.
    """
    positioned = []
    unpositioned = []
    for rec in records:
        item = dict(rec)
        if item.get('chrom') and item.get('pos') is not None:
            positioned.append(item)
        else:
            unpositioned.append(item)

    by_chrom = defaultdict(list)
    for item in positioned:
        by_chrom[str(item['chrom'])].append(item)

    clusters = {}  # locus_id -> list of items
    for chrom, items in by_chrom.items():
        # Greedy score-ordered clumping (PLINK-style) around each lead ± window_bp.
        # Unlike single-linkage chaining, this prevents dense chromosomes from collapsing
        # into tens-of-megabases super-clusters.
        items.sort(key=lambda r: (-float(r.get(score_key, 0.0)), int(r['gene_id'])))
        assigned = set()

        for lead in items:
            if lead['gene_id'] in assigned:
                continue
            lead_pos = int(lead['pos'])
            grp = [lead]
            assigned.add(lead['gene_id'])
            for other in items:
                oid = other['gene_id']
                if oid in assigned:
                    continue
                if abs(int(other['pos']) - lead_pos) <= window_bp:
                    grp.append(other)
                    assigned.add(oid)

            lead_mb = lead_pos / 1_000_000.0
            lid = f"chr{chrom}:{lead_mb:.2f}Mb"
            while lid in clusters:
                lid = f"{lid}_{lead['gene_id']}"
            clusters[lid] = grp

    # Group genes lacking numeric coordinates by cytogenetic band (e.g. 5q31.3) or singleton
    for item in unpositioned:
        chrom = item.get('chrom')
        band = item.get('map_location')
        if chrom and band:
            lid = f"band:{band}"
        else:
            lid = f"gene:{item['gene_id']}"
        clusters.setdefault(lid, []).append(item)

    out = []
    for lid, grp in clusters.items():
        lead = max(grp, key=lambda r: (float(r.get(score_key, 0.0)), -int(r['gene_id'])))
        lead_gid = lead['gene_id']
        size = len(grp)
        for item in grp:
            item['locus_id'] = lid
            item['locus_size'] = size
            item['is_locus_lead'] = (item['gene_id'] == lead_gid)
            out.append(item)

    out.sort(key=lambda r: (-float(r.get(score_key, 0.0)), r.get('symbol', '')))
    return out


def run_gene_source_sensitivity(conn):
    """Compare GWS domain breadth and top genes between `reported` and `mapped` gene_source."""
    import pandas as pd
    from research.semantic_clustering import categorize_trait

    print("\n--- Gene Source Sensitivity: reported vs mapped (GWS only) ---")
    query = """
    SELECT g.gene_id, g.symbol, gt.gene_source, gt.reported_trait, gt.efo_trait
    FROM genes g
    JOIN gene_traits gt ON g.gene_id = gt.gene_id
    WHERE g.tax_id = 9606 AND gt.is_gws = 1
    """
    df = pd.read_sql_query(query, conn)
    if df.empty:
        print("  No GWS rows found.")
        return

    df['combined'] = df['reported_trait'].fillna('').astype(str) + ' ' + df['efo_trait'].fillna('').astype(str)
    # Cache categorization by unique combined string for speed
    unique_texts = df['combined'].unique()
    cat_map = {t: categorize_trait(t) for t in unique_texts}
    df['domains'] = df['combined'].map(cat_map)

    summary = {}
    for src in ('mapped', 'reported'):
        sub = df[df['gene_source'] == src]
        efo_counts = sub.groupby(['gene_id', 'symbol'])['efo_trait'].nunique().rename('efo_count')
        dom_sub = sub.assign(domain=sub['domains'].str.split(',')).explode('domain')
        dom_sub = dom_sub[~dom_sub['domain'].isin(['Other', 'Uncategorized'])]
        dom_counts = dom_sub.groupby('gene_id')['domain'].nunique().rename('domain_count')
        merged = efo_counts.to_frame().join(dom_counts, how='left').fillna({'domain_count': 0}).reset_index()
        merged = merged.sort_values(['domain_count', 'efo_count', 'symbol'], ascending=[False, False, True])
        summary[src] = merged
        top10 = ', '.join(merged.head(10)['symbol'].tolist())
        print(f"  {src:<8}: {len(sub):>7,} assoc | {len(merged):>6,} genes | top 10 (domains, EFO): {top10}")

    # Overlap and Spearman correlation among shared genes
    shared = pd.merge(
        summary['mapped'][['gene_id', 'symbol', 'efo_count', 'domain_count']],
        summary['reported'][['gene_id', 'efo_count', 'domain_count']],
        on='gene_id',
        suffixes=('_mapped', '_reported'),
    )
    if not shared.empty:
        rho_efo = shared['efo_count_mapped'].corr(shared['efo_count_reported'], method='spearman')
        rho_dom = shared['domain_count_mapped'].corr(shared['domain_count_reported'], method='spearman')
        print(
            f"  Shared genes: {len(shared):,} | Spearman(mapped vs reported): "
            f"EFO traits rho={rho_efo:.4f}, domains rho={rho_dom:.4f}"
        )


def run_locus_collapsing(window_bp=DEFAULT_WINDOW_BP):
    import pandas as pd

    print(f"Running locus collapsing (window={window_bp // 1000} kb)...")
    npi_csv = os.path.join(RESULTS_DIR, 'normalized_pleiotropy_index.csv')
    if not os.path.exists(npi_csv):
        print(f"Error: {npi_csv} not found. Run scoring_metric first.")
        return

    df = pd.read_csv(npi_csv)
    conn = sqlite3.connect(DB_PATH)
    coords = load_gene_coordinates(conn)

    records = []
    for rec in df.to_dict(orient='records'):
        c = coords.get(int(rec['gene_id']), {'chrom': None, 'pos': None, 'map_location': None})
        rec['chrom'] = c['chrom']
        rec['pos'] = c['pos']
        rec['map_location'] = c['map_location']
        records.append(rec)

    annotated = assign_loci_records(records, window_bp=window_bp, score_key='Pleiotropy_Index')
    ann_df = pd.DataFrame(annotated)
    leads_df = ann_df[ann_df['is_locus_lead']].copy()

    os.makedirs(RESULTS_DIR, exist_ok=True)
    ann_path = os.path.join(RESULTS_DIR, 'npi_with_loci.csv')
    leads_path = os.path.join(RESULTS_DIR, 'npi_locus_collapsed.csv')
    ann_df.to_csv(ann_path, index=False)
    leads_df.to_csv(leads_path, index=False)

    multi_loci = leads_df[leads_df['locus_size'] > 1].sort_values('locus_size', ascending=False)
    print(f"  {len(ann_df):,} unique genes -> {len(leads_df):,} independent loci "
          f"({len(ann_df) - len(leads_df):,} co-localized genes collapsed)")
    print(f"  Multi-gene loci: {len(multi_loci):,} (largest: {multi_loci.iloc[0]['locus_id']} "
          f"with {multi_loci.iloc[0]['locus_size']} genes, lead={multi_loci.iloc[0]['symbol']})"
          if not multi_loci.empty else "  No multi-gene loci found.")

    print("\n--- TOP 15 INDEPENDENT LOCUS-LEAD GENES BY NPI ---")
    cols = ['symbol', 'locus_id', 'locus_size', 'Pleiotropy_Index', 'Pleiotropy_Index_LOEUF',
            'unique_domain_count', 'total_efo_traits', 'pli', 'loeuf']
    print(leads_df.head(15)[cols].to_string(index=False))

    # Spot-check known clustered loci
    print("\n--- Known Cluster Check ---")
    for sym_list in [('FADS1', 'FADS2', 'FADS3'), ('CELSR2', 'PSRC1', 'SORT1')]:
        sub = ann_df[ann_df['symbol'].isin(sym_list)][
            ['symbol', 'locus_id', 'locus_size', 'is_locus_lead', 'Pleiotropy_Index']
        ]
        if not sub.empty:
            print(sub.to_string(index=False))
            print()
    pcdha = ann_df[ann_df['symbol'].str.startswith('PCDHA')]['locus_id'].value_counts()
    if not pcdha.empty:
        print(f"PCDHA* genes mapped to {len(pcdha)} locus/loci: {pcdha.to_dict()}")

    run_gene_source_sensitivity(conn)
    conn.close()

    print(f"\nSaved annotated genes to {ann_path}")
    print(f"Saved locus-collapsed leads to {leads_path}")


if __name__ == '__main__':
    run_locus_collapsing()
