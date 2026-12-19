"""Official EFO/MONDO ontology-hierarchy domain mapping vs word-boundary regex comparison.

Parses `data/efo.obo` (`is_a:` DAG), maps every GWAS `efo_trait` label (and exact
synonyms) up its ontology ancestors to verified root IDs for our 8 medical domains,
and quantifies agreement with the regex mapper in `research/semantic_clustering.py`.
"""

import os
import sqlite3
from collections import defaultdict, deque

from research.paths import DATA_DIR, DB_PATH, RESULTS_DIR
from research.semantic_clustering import categorize_trait

EFO_OBO_PATH = os.path.join(DATA_DIR, 'efo.obo')

# Verified root IDs inspected directly from data/efo.obo
DOMAIN_ROOTS = {
    'Cardiovascular': {'MONDO:0004995', 'efo:EFO_0004298'},
    'Metabolic_and_Lipid': {'MONDO:0005066', 'MONDO:0005151', 'efo:EFO_0005105', 'efo:EFO_0004529'},
    'Neurological_and_Psychiatric': {'MONDO:0005071', 'MONDO:0002025', 'efo:EFO_0006848', 'GO:0007610'},
    'Immune_and_Autoimmune': {'MONDO:0005046', 'MONDO:0007179', 'OBA:0005333', 'OBA:0005899'},
    'Cancer_and_Neoplasm': {'MONDO:0005070', 'MONDO:0004992'},
    'Hematological': {'MONDO:0005570', 'efo:EFO_0004503', 'efo:EFO_0010283', 'OBA:2045276', 'OBA:VT0010457'},
    'Anthropometric_and_Skeletal': {'efo:EFO_0004302', 'efo:EFO_0004512', 'MONDO:0005172', 'MONDO:0005381', 'OBA:VT0100005'},
    'Hepatic_and_Renal': {'MONDO:0005240', 'MONDO:0005154', 'OBA:0004158'},
}

ROOT_TO_DOMAINS = defaultdict(set)
for _dom, _ids in DOMAIN_ROOTS.items():
    for _tid in _ids:
        ROOT_TO_DOMAINS[_tid].add(_dom)


def parse_efo_obo(obo_path=EFO_OBO_PATH):
    """Parse OBO [Term] records into (name_to_ids, parents_by_id)."""
    name_to_ids = defaultdict(set)
    parents = defaultdict(set)

    cur_id = None
    cur_name = None
    cur_syns = []
    cur_parents = []
    obsolete = False

    def flush():
        if cur_id and not obsolete:
            if cur_name:
                name_to_ids[cur_name.lower()].add(cur_id)
            for syn in cur_syns:
                name_to_ids[syn.lower()].add(cur_id)
            if cur_parents:
                parents[cur_id].update(cur_parents)

    with open(obo_path, 'r', encoding='utf-8', errors='replace') as f:
        for raw in f:
            line = raw.rstrip('\n')
            if line == '[Term]':
                flush()
                cur_id, cur_name, cur_syns, cur_parents, obsolete = None, None, [], [], False
            elif line == '[Typedef]':
                flush()
                cur_id = None
            elif line.startswith('id: '):
                cur_id = line[4:].strip()
            elif line.startswith('name: '):
                cur_name = line[6:].strip()
            elif line.startswith('is_a: '):
                # Strip both inline '! name' comments and OBO '{source=...}' qualifier blocks
                parent_id = line[6:].split('!')[0].split('{')[0].strip()
                if parent_id:
                    cur_parents.append(parent_id)
            elif line.startswith('synonym: "'):
                end_q = line.find('"', 10)
                if end_q > 10:
                    cur_syns.append(line[10:end_q])
            elif line == 'is_obsolete: true':
                obsolete = True
    flush()
    return name_to_ids, parents


def build_domains_for_term(term_id, parents, memo):
    """BFS up is_a ancestors to find all mapped medical domains for an EFO/MONDO term ID."""
    if term_id in memo:
        return memo[term_id]
    visited = set()
    queue = deque([term_id])
    matched = set()
    while queue:
        tid = queue.popleft()
        if tid in visited:
            continue
        visited.add(tid)
        if tid in ROOT_TO_DOMAINS:
            matched.update(ROOT_TO_DOMAINS[tid])
        for p in parents.get(tid, ()):
            if p not in visited:
                queue.append(p)
    res = frozenset(matched)
    memo[term_id] = res
    return res


def map_trait_string_efo(efo_trait, name_to_ids, parents, memo):
    """Map a GWAS Catalog efo_trait string (possibly comma-separated) to (matched_ids, domains)."""
    if not efo_trait:
        return False, set()
    parts = [p.strip().lower() for p in str(efo_trait).split(',') if p.strip()]
    found_any = False
    domains = set()
    for p in parts:
        ids = name_to_ids.get(p)
        if ids:
            found_any = True
            for tid in ids:
                domains.update(build_domains_for_term(tid, parents, memo))
    return found_any, domains


def run_efo_comparison():
    import numpy as np
    import pandas as pd
    from scipy.stats import spearmanr

    print(f"Parsing ontology DAG from {EFO_OBO_PATH}...")
    if not os.path.exists(EFO_OBO_PATH):
        print(f"Error: {EFO_OBO_PATH} not found.")
        return

    name_to_ids, parents = parse_efo_obo(EFO_OBO_PATH)
    memo = {}
    print(f"  Indexed {len(name_to_ids):,} term names/synonyms and {len(parents):,} parent links.")

    conn = sqlite3.connect(DB_PATH)
    df = pd.read_sql_query(
        """
        SELECT g.gene_id, g.symbol, gt.reported_trait, gt.efo_trait
        FROM genes g
        JOIN gene_traits gt ON g.gene_id = gt.gene_id
        WHERE g.tax_id = 9606 AND gt.is_gws = 1
        """,
        conn,
    )
    conn.close()

    unique_efo = df['efo_trait'].dropna().unique()
    efo_cache = {}
    matched_terms = 0
    categorized_terms = 0
    for t in unique_efo:
        found, doms = map_trait_string_efo(t, name_to_ids, parents, memo)
        efo_cache[t] = doms
        if found:
            matched_terms += 1
        if doms:
            categorized_terms += 1

    print(f"  Unique EFO trait strings: {len(unique_efo):,} | "
          f"Matched in OBO: {matched_terms:,} ({100*matched_terms/len(unique_efo):.1f}%) | "
          f"Mapped to >=1 domain: {categorized_terms:,} ({100*categorized_terms/len(unique_efo):.1f}%)")

    # Compare trait-level regex vs EFO
    unique_pairs = df[['reported_trait', 'efo_trait']].drop_duplicates()
    both_dom = 0
    jaccard_sum = 0.0
    for rep, efo in unique_pairs.itertuples(index=False):
        r_str = categorize_trait(f"{rep or ''} {efo or ''}")
        r_doms = set() if r_str in ('Other', 'Uncategorized') else set(r_str.split(','))
        e_doms = efo_cache.get(efo, set()) if isinstance(efo, str) else set()
        if r_doms and e_doms:
            both_dom += 1
            jaccard_sum += len(r_doms & e_doms) / len(r_doms | e_doms)
    mean_j = jaccard_sum / both_dom if both_dom else 0.0
    print(f"  Trait-level overlap (both categorized, n={both_dom:,}): mean Jaccard = {mean_j:.3f}")

    # Compare gene-level domain breadth
    gene_efo_doms = defaultdict(set)
    gene_reg_doms = defaultdict(set)
    gene_sym = {}
    reg_cache = {}
    for gid, sym, rep, efo in df.itertuples(index=False):
        gene_sym[gid] = sym
        if isinstance(efo, str):
            gene_efo_doms[gid].update(efo_cache.get(efo, set()))
        key = (rep or '', efo or '')
        if key not in reg_cache:
            rs = categorize_trait(f"{key[0]} {key[1]}")
            reg_cache[key] = set() if rs in ('Other', 'Uncategorized') else set(rs.split(','))
        gene_reg_doms[gid].update(reg_cache[key])

    rows = []
    for gid, sym in gene_sym.items():
        ed = gene_efo_doms.get(gid, set())
        rd = gene_reg_doms.get(gid, set())
        rows.append({
            'gene_id': gid,
            'symbol': sym,
            'efo_domain_count': len(ed),
            'regex_domain_count': len(rd),
            'efo_domains': ', '.join(sorted(ed)),
            'regex_domains': ', '.join(sorted(rd)),
            'jaccard': round(len(ed & rd) / len(ed | rd), 4) if (ed | rd) else 1.0,
        })
    comp_df = pd.DataFrame(rows).sort_values(['efo_domain_count', 'regex_domain_count', 'symbol'], ascending=[False, False, True])
    os.makedirs(RESULTS_DIR, exist_ok=True)
    out_csv = os.path.join(RESULTS_DIR, 'efo_vs_regex_comparison.csv')
    comp_df.to_csv(out_csv, index=False)

    rho, p = spearmanr(comp_df['efo_domain_count'], comp_df['regex_domain_count'])
    print(f"  Gene-level domain breadth ({len(comp_df):,} genes): "
          f"Spearman rho = {rho:.4f} (p={p:.2e}) | mean Jaccard = {comp_df['jaccard'].mean():.3f}")
    print(f"  Genes with 8/8 domains -> EFO: {(comp_df['efo_domain_count']==8).sum():,}, "
          f"Regex: {(comp_df['regex_domain_count']==8).sum():,}")

    # Check our benchmark hubs
    print("\n--- Benchmark Domain Breadth: Official EFO vs Regex ---")
    for sym in ('CFH', 'FADS2', 'JMJD1C', 'ATXN2', 'ZFPM2', 'CELSR2', 'TRPS1', 'HNF1A', 'TP53', 'APOE', 'ABO'):
        r = comp_df[comp_df['symbol'] == sym]
        if not r.empty:
            row = r.iloc[0]
            print(f"  {sym:<8} EFO={int(row['efo_domain_count'])}/8  Regex={int(row['regex_domain_count'])}/8  Jaccard={row['jaccard']:.2f}")

    print(f"\nSaved comparison to {out_csv}")


if __name__ == '__main__':
    run_efo_comparison()
