"""
Import GWAS Catalog data into the genome database.

Fixes vs legacy importer:
- Splits multi-gene fields with regex instead of breaking on the first delimiter
- Separates odds_ratio vs beta_coefficient using 95% CI (TEXT) cues
- Flags genome-wide significant associations (is_gws = 1 when p_value <= 5e-8)
- Tracks gene_source ('reported' vs 'mapped')
- Deduplicates exact (gene_id, snp_id, reported_trait, study_id) rows
- Uses deterministic primary-symbol-first and unambiguous-synonym gene mapping
- Enables PRAGMA foreign_keys = ON and records dataset provenance
- Calls rebuild_fts() only if requested via --rebuild-fts (idempotent, no duplicates)
"""

import csv
import datetime
import hashlib
import os
import re
import sqlite3
import sys

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
DATABASE = os.environ.get('GENOME_DB', os.path.join(DATA_DIR, 'genome.db'))
GWAS_FILE = os.path.join(DATA_DIR, 'gwas_catalog.tsv')
GWS_THRESHOLD = 5e-8
GENE_SPLIT_RE = re.compile(r'\s*(?:,|;| - | x )\s*')
BETA_HINT_RE = re.compile(r'\b(?:unit|increase|decrease|sd|z-score|standard deviation)\b', re.IGNORECASE)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def ensure_metadata_table(conn):
    conn.execute('''
        CREATE TABLE IF NOT EXISTS data_metadata (
            dataset TEXT PRIMARY KEY,
            source_file TEXT,
            source_version TEXT,
            row_count INTEGER,
            sha256 TEXT,
            imported_at TEXT,
            notes TEXT
        )
    ''')


def record_metadata(conn, dataset, source_file, version, row_count, notes=''):
    ensure_metadata_table(conn)
    digest = sha256_file(source_file) if os.path.exists(source_file) else None
    now = datetime.datetime.now(datetime.timezone.utc).isoformat()
    conn.execute('''
        INSERT OR REPLACE INTO data_metadata
            (dataset, source_file, source_version, row_count, sha256, imported_at, notes)
        VALUES (?, ?, ?, ?, ?, ?, ?)
    ''', (dataset, os.path.basename(source_file), version, row_count, digest, now, notes))
    conn.commit()


def create_gwas_tables(conn):
    """Recreate GWAS tables with clean schema."""
    cursor = conn.cursor()
    cursor.execute('DROP TABLE IF EXISTS gene_traits')
    cursor.execute('DROP TABLE IF EXISTS traits')
    cursor.execute('DROP TABLE IF EXISTS gwas_studies')

    cursor.execute('''
        CREATE TABLE gwas_studies (
            study_id TEXT PRIMARY KEY,
            pubmed_id TEXT,
            first_author TEXT,
            publication_date TEXT,
            journal TEXT,
            title TEXT,
            initial_sample_size TEXT,
            replication_sample_size TEXT
        )
    ''')

    cursor.execute('''
        CREATE TABLE traits (
            trait_id INTEGER PRIMARY KEY AUTOINCREMENT,
            efo_trait TEXT,
            reported_trait TEXT UNIQUE,
            trait_category TEXT
        )
    ''')

    cursor.execute('''
        CREATE TABLE gene_traits (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            gene_id INTEGER NOT NULL,
            gene_symbol TEXT NOT NULL,
            trait_id INTEGER,
            reported_trait TEXT,
            efo_trait TEXT,
            p_value REAL,
            p_value_text TEXT,
            risk_allele TEXT,
            risk_allele_freq REAL,
            odds_ratio REAL,
            beta_coefficient REAL,
            ci_text TEXT,
            chromosome TEXT,
            position INTEGER,
            snp_id TEXT,
            study_id TEXT,
            pubmed_id TEXT,
            sample_description TEXT,
            is_gws INTEGER DEFAULT 0,
            gene_source TEXT,
            FOREIGN KEY (gene_id) REFERENCES genes(gene_id),
            FOREIGN KEY (trait_id) REFERENCES traits(trait_id)
        )
    ''')

    cursor.execute('CREATE INDEX IF NOT EXISTS idx_gene_traits_gene_id ON gene_traits(gene_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_gene_traits_symbol ON gene_traits(gene_symbol)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_gene_traits_trait ON gene_traits(reported_trait)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_gene_traits_efo ON gene_traits(efo_trait)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_gene_traits_gws ON gene_traits(is_gws)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_traits_efo ON traits(efo_trait)')
    conn.commit()
    print("GWAS tables created.")


def get_gene_id_map(conn):
    """Build deterministic primary-symbol and unambiguous-synonym maps for human genes."""
    cursor = conn.cursor()
    cursor.execute('SELECT symbol, gene_id FROM genes WHERE tax_id = 9606 ORDER BY gene_id')
    primary_map = {}
    for symbol, gene_id in cursor.fetchall():
        sym = symbol.upper()
        if sym not in primary_map:
            primary_map[sym] = gene_id

    synonym_candidates = {}
    cursor.execute('''
        SELECT s.synonym, s.gene_id
        FROM gene_synonyms s
        JOIN genes g ON s.gene_id = g.gene_id
        WHERE g.tax_id = 9606
        ORDER BY s.gene_id
    ''')
    for synonym, gene_id in cursor.fetchall():
        syn = synonym.upper()
        if syn in primary_map:
            continue
        synonym_candidates.setdefault(syn, set()).add(gene_id)

    synonym_map = {syn: next(iter(ids)) for syn, ids in synonym_candidates.items() if len(ids) == 1}
    return primary_map, synonym_map


def parse_float(val):
    if not val or val in ('', 'NR', 'NA', '-'):
        return None
    try:
        return float(val)
    except (ValueError, TypeError):
        return None


def parse_effect_size(raw_val, ci_text):
    """Split GWAS 'OR or BETA' into (odds_ratio, beta_coefficient) using 95% CI text."""
    num = parse_float(raw_val)
    if num is None:
        return None, None
    ci = ci_text or ''
    if BETA_HINT_RE.search(ci):
        # GWAS Catalog reports beta magnitude with "unit decrease" indicating negative direction
        if 'decrease' in ci.lower():
            return None, -abs(num)
        return None, num
    return num, None


def split_gene_symbols(gene_field):
    if not gene_field or gene_field == 'NR':
        return []
    return [g.strip().upper() for g in GENE_SPLIT_RE.split(gene_field) if g.strip()]


def import_gwas_data(conn):
    """Import GWAS Catalog data cleanly with deduplication and effect-size separation."""
    cursor = conn.cursor()
    print("Loading deterministic human gene ID mappings...")
    primary_map, synonym_map = get_gene_id_map(conn)
    print(f"  Primary symbols: {len(primary_map):,}, unambiguous synonyms: {len(synonym_map):,}")

    traits = {}
    trait_id_counter = 0
    studies_seen = set()
    seen_assoc = set()

    stats = {
        'total_rows': 0,
        'associations': 0,
        'duplicates_skipped': 0,
        'gws_associations': 0,
        'or_count': 0,
        'beta_count': 0,
        'unmatched_genes': set(),
    }

    batch_size = 10000
    associations_batch = []
    studies_batch = []
    traits_batch = []

    def flush_traits_and_studies():
        if traits_batch:
            cursor.executemany('''
                INSERT OR IGNORE INTO traits (trait_id, efo_trait, reported_trait)
                VALUES (:trait_id, :efo_trait, :reported_trait)
            ''', traits_batch)
            traits_batch.clear()
        if studies_batch:
            cursor.executemany('''
                INSERT OR IGNORE INTO gwas_studies
                (study_id, pubmed_id, first_author, publication_date, journal, title,
                 initial_sample_size, replication_sample_size)
                VALUES (:study_id, :pubmed_id, :first_author, :publication_date, :journal,
                        :title, :initial_sample_size, :replication_sample_size)
            ''', studies_batch)
            studies_batch.clear()

    def flush_associations():
        flush_traits_and_studies()
        if associations_batch:
            cursor.executemany('''
                INSERT INTO gene_traits
                (gene_id, gene_symbol, trait_id, reported_trait, efo_trait, p_value, p_value_text,
                 risk_allele, risk_allele_freq, odds_ratio, beta_coefficient, ci_text,
                 chromosome, position, snp_id, study_id, pubmed_id, sample_description,
                 is_gws, gene_source)
                VALUES (:gene_id, :gene_symbol, :trait_id, :reported_trait, :efo_trait, :p_value,
                        :p_value_text, :risk_allele, :risk_allele_freq, :odds_ratio, :beta_coefficient,
                        :ci_text, :chromosome, :position, :snp_id, :study_id, :pubmed_id,
                        :sample_description, :is_gws, :gene_source)
            ''', associations_batch)
            associations_batch.clear()

    print(f"Reading GWAS catalog: {GWAS_FILE}")
    with open(GWAS_FILE, 'r', encoding='utf-8', errors='replace') as f:
        reader = csv.DictReader(f, delimiter='\t')

        for row in reader:
            stats['total_rows'] += 1
            if stats['total_rows'] % 50000 == 0:
                print(f"  Processed {stats['total_rows']:,} rows ({stats['associations']:,} assoc, {stats['duplicates_skipped']:,} dupes skipped)...")

            reported_genes = row.get('REPORTED GENE(S)', '')
            mapped_genes = row.get('MAPPED_GENE', '')
            if reported_genes and reported_genes != 'NR':
                gene_field = reported_genes
                gene_source = 'reported'
            elif mapped_genes and mapped_genes != 'NR':
                gene_field = mapped_genes
                gene_source = 'mapped'
            else:
                continue

            gene_symbols = split_gene_symbols(gene_field)
            if not gene_symbols:
                continue

            reported_trait = (row.get('DISEASE/TRAIT') or '').strip()
            efo_trait = (row.get('MAPPED_TRAIT') or '').strip() or reported_trait
            if not reported_trait:
                continue

            if reported_trait not in traits:
                trait_id_counter += 1
                trait_rec = {
                    'trait_id': trait_id_counter,
                    'efo_trait': efo_trait,
                    'reported_trait': reported_trait,
                }
                traits[reported_trait] = trait_rec
                traits_batch.append(trait_rec)
            trait_id = traits[reported_trait]['trait_id']

            study_id = (row.get('STUDY ACCESSION') or '').strip()
            pubmed_id = (row.get('PUBMEDID') or '').strip()
            if study_id and study_id not in studies_seen:
                studies_seen.add(study_id)
                studies_batch.append({
                    'study_id': study_id,
                    'pubmed_id': pubmed_id,
                    'first_author': row.get('FIRST AUTHOR', ''),
                    'publication_date': row.get('DATE', ''),
                    'journal': row.get('JOURNAL', ''),
                    'title': row.get('STUDY', ''),
                    'initial_sample_size': row.get('INITIAL SAMPLE SIZE', ''),
                    'replication_sample_size': row.get('REPLICATION SAMPLE SIZE', ''),
                })

            p_value_text = row.get('P-VALUE', '')
            p_value = parse_float(p_value_text)
            is_gws = 1 if (p_value is not None and p_value <= GWS_THRESHOLD) else 0
            risk_allele = row.get('STRONGEST SNP-RISK ALLELE', '')
            risk_allele_freq = parse_float(row.get('RISK ALLELE FREQUENCY', ''))
            ci_text = row.get('95% CI (TEXT)', '')
            odds_ratio, beta_coeff = parse_effect_size(row.get('OR or BETA', ''), ci_text)
            chromosome = row.get('CHR_ID', '')
            position = parse_float(row.get('CHR_POS', ''))
            snp_id = (row.get('SNPS') or '').strip()
            sample_desc = row.get('INITIAL SAMPLE SIZE', '')

            for symbol in gene_symbols:
                if not symbol or symbol in ('NR', 'INTERGENIC'):
                    continue
                gene_id = primary_map.get(symbol) or synonym_map.get(symbol)
                if not gene_id:
                    stats['unmatched_genes'].add(symbol)
                    continue

                dedup_key = (gene_id, snp_id, reported_trait, study_id)
                if dedup_key in seen_assoc:
                    stats['duplicates_skipped'] += 1
                    continue
                seen_assoc.add(dedup_key)

                if odds_ratio is not None:
                    stats['or_count'] += 1
                if beta_coeff is not None:
                    stats['beta_count'] += 1
                if is_gws:
                    stats['gws_associations'] += 1

                associations_batch.append({
                    'gene_id': gene_id,
                    'gene_symbol': symbol,
                    'trait_id': trait_id,
                    'reported_trait': reported_trait,
                    'efo_trait': efo_trait,
                    'p_value': p_value,
                    'p_value_text': p_value_text,
                    'risk_allele': risk_allele,
                    'risk_allele_freq': risk_allele_freq,
                    'odds_ratio': odds_ratio,
                    'beta_coefficient': beta_coeff,
                    'ci_text': ci_text,
                    'chromosome': chromosome,
                    'position': int(position) if position is not None else None,
                    'snp_id': snp_id,
                    'study_id': study_id,
                    'pubmed_id': pubmed_id,
                    'sample_description': sample_desc,
                    'is_gws': is_gws,
                    'gene_source': gene_source,
                })
                stats['associations'] += 1

                if len(associations_batch) >= batch_size:
                    flush_associations()

    flush_associations()
    conn.commit()

    print(f"  Total rows scanned: {stats['total_rows']:,}")
    print(f"  Unique associations inserted: {stats['associations']:,}")
    print(f"  Duplicates skipped: {stats['duplicates_skipped']:,}")
    print(f"  Genome-wide significant (p <= 5e-8): {stats['gws_associations']:,}")
    print(f"  Effect sizes separated -> OR: {stats['or_count']:,}, BETA: {stats['beta_count']:,}")
    print(f"  Unmatched symbols: {len(stats['unmatched_genes']):,}")
    print(f"  Studies: {len(studies_seen):,}, Traits: {len(traits):,}")

    record_metadata(
        conn, 'gwas_catalog', GWAS_FILE, 'latest', stats['associations'],
        f"dupes_skipped={stats['duplicates_skipped']}, gws={stats['gws_associations']}, "
        f"or={stats['or_count']}, beta={stats['beta_count']}"
    )
    return stats


def main():
    print("=" * 60)
    print("GWAS Catalog Importer (Deduplicated, OR/BETA Separated)")
    print("=" * 60)
    print()

    if not os.path.exists(GWAS_FILE):
        print(f"ERROR: GWAS catalog not found: {GWAS_FILE}")
        return
    if not os.path.exists(DATABASE):
        print(f"ERROR: Database not found: {DATABASE}")
        return

    file_size = os.path.getsize(GWAS_FILE) / (1024 * 1024)
    print(f"GWAS file: {GWAS_FILE} ({file_size:.1f} MB)")
    print(f"Database: {DATABASE}")
    print()

    conn = sqlite3.connect(DATABASE)
    conn.execute('PRAGMA foreign_keys = ON')
    try:
        create_gwas_tables(conn)
        print()
        import_gwas_data(conn)
    finally:
        conn.close()

    if '--rebuild-fts' in sys.argv:
        from rebuild_fts import rebuild_fts
        rebuild_fts()

    try:
        os.utime(DATABASE, None)
    except Exception:
        pass

    print("\nImport complete! Run 'python rebuild_fts.py' if FTS index needs refreshing.")


if __name__ == '__main__':
    main()
