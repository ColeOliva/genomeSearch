"""Rebuild the FTS5 full-text search index from all existing database tables.

Idempotent: safely drops and rebuilds gene_fts with symbol (double-weighted),
name, description, chromosome, synonyms, GO terms, RefSeq summaries, and
distinct GWAS traits.
"""

import os
import sqlite3

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
DATABASE = os.environ.get('GENOME_DB', os.path.join(DATA_DIR, 'genome.db'))


def _table_exists(cursor, table_name):
    return cursor.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (table_name,)
    ).fetchone() is not None


def rebuild_fts():
    conn = sqlite3.connect(DATABASE)
    c = conn.cursor()

    print('Dropping old FTS table...')
    c.execute('DROP TABLE IF EXISTS gene_fts')

    print('Creating new FTS table...')
    c.execute('''
        CREATE VIRTUAL TABLE gene_fts USING fts5(
            gene_id UNINDEXED,
            searchable_text,
            tokenize="porter unicode61"
        )
    ''')

    syn_expr = (
        "COALESCE((SELECT GROUP_CONCAT(synonym, ' ') FROM gene_synonyms WHERE gene_id = g.gene_id), '')"
        if _table_exists(c, 'gene_synonyms') else "''"
    )
    go_expr = (
        "COALESCE((SELECT GROUP_CONCAT(go_term, ' ') FROM "
        "(SELECT DISTINCT go_term FROM gene_go_terms WHERE gene_id = g.gene_id)), '')"
        if _table_exists(c, 'gene_go_terms') else "''"
    )
    sum_expr = (
        "COALESCE((SELECT summary FROM gene_summaries WHERE gene_id = g.gene_id), '')"
        if _table_exists(c, 'gene_summaries') else "''"
    )
    trait_expr = (
        "COALESCE((SELECT GROUP_CONCAT(reported_trait, ' ') FROM "
        "(SELECT DISTINCT reported_trait FROM gene_traits WHERE gene_id = g.gene_id)), '')"
        if _table_exists(c, 'gene_traits') else "''"
    )

    print('Building FTS index from genes, synonyms, GO terms, summaries, and distinct GWAS traits...')
    c.execute(f'''
        INSERT INTO gene_fts (gene_id, searchable_text)
        SELECT
            g.gene_id,
            g.symbol || ' ' || g.symbol || ' ' ||
            COALESCE(g.name, '') || ' ' ||
            COALESCE(g.description, '') || ' ' ||
            CASE WHEN g.chromosome IS NOT NULL AND g.chromosome != ''
                 THEN 'chromosome ' || g.chromosome ELSE '' END || ' ' ||
            {syn_expr} || ' ' ||
            {go_expr} || ' ' ||
            {sum_expr} || ' ' ||
            {trait_expr}
        FROM genes g
    ''')

    conn.commit()

    count = c.execute('SELECT COUNT(*) FROM gene_fts').fetchone()[0]
    print(f'FTS index rebuilt with {count:,} entries')

    c.execute("SELECT gene_id, substr(searchable_text, 1, 100) FROM gene_fts WHERE gene_fts MATCH 'BRCA1' LIMIT 3")
    results = c.fetchall()
    print(f'Test search for "BRCA1" found {len(results)} results.')

    conn.close()
    try:
        os.utime(DATABASE, None)
    except Exception:
        pass
    print('Done!')


if __name__ == '__main__':
    rebuild_fts()
