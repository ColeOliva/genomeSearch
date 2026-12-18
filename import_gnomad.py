#!/usr/bin/env python3
"""
Import gnomAD gene constraint metrics into the genome database.

Stores ONE canonical/MANE Select record per human gene per gnomAD version
(v4.1 prefers MANE Select > canonical, NM_ > ENST_; v2.1.1 prefers primary
symbol match). Properly reads v4.1 `lof.pLI` and v2.1.1 `oe_lof_lower`.

Data source: gnomAD (Genome Aggregation Database)
https://gnomad.broadinstitute.org/
"""

import csv
import datetime
import hashlib
import os
import sqlite3

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
DATABASE = os.environ.get('GENOME_DB', os.path.join(DATA_DIR, 'genome.db'))

# Input files
V4_CONSTRAINT_FILE = os.path.join(DATA_DIR, 'gnomad_v4_constraint.tsv')
V2_LOF_FILE = os.path.join(DATA_DIR, 'gnomad_v2_lof_metrics.txt')


def sha256_file(path):
    """Compute SHA-256 hex digest of a file."""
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


def create_table_if_not_exists(conn):
    """Create/upgrade the gene_constraints table with canonical flags."""
    cursor = conn.cursor()
    cursor.execute('''
        CREATE TABLE IF NOT EXISTS gene_constraints (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            gene_id INTEGER NOT NULL,
            gene_symbol TEXT NOT NULL,
            transcript TEXT,

            -- Loss-of-function constraint metrics
            pli REAL,
            loeuf REAL,
            loeuf_lower REAL,
            loeuf_upper REAL,
            oe_lof REAL,

            -- Missense constraint metrics
            oe_mis REAL,
            oe_mis_lower REAL,
            oe_mis_upper REAL,
            mis_z REAL,

            -- Synonymous metrics
            oe_syn REAL,
            syn_z REAL,

            -- Metadata
            gnomad_version TEXT,
            is_canonical INTEGER DEFAULT 0,
            is_mane_select INTEGER DEFAULT 0,

            FOREIGN KEY (gene_id) REFERENCES genes(gene_id)
        )
    ''')
    existing_cols = {row[1] for row in cursor.execute('PRAGMA table_info(gene_constraints)').fetchall()}
    if 'is_canonical' not in existing_cols:
        cursor.execute('ALTER TABLE gene_constraints ADD COLUMN is_canonical INTEGER DEFAULT 0')
    if 'is_mane_select' not in existing_cols:
        cursor.execute('ALTER TABLE gene_constraints ADD COLUMN is_mane_select INTEGER DEFAULT 0')

    cursor.execute('CREATE INDEX IF NOT EXISTS idx_constraints_gene ON gene_constraints(gene_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_constraints_symbol ON gene_constraints(gene_symbol)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_constraints_pli ON gene_constraints(pli)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_constraints_loeuf ON gene_constraints(loeuf)')
    conn.commit()


def get_gene_id_map(conn):
    """Build deterministic primary-symbol and unambiguous-synonym maps for human genes."""
    cursor = conn.cursor()
    cursor.execute('SELECT gene_id, symbol FROM genes WHERE tax_id = 9606 ORDER BY gene_id')
    primary_map = {}
    for gene_id, symbol in cursor.fetchall():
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

    # Only include unambiguous synonyms (mapped to a single human gene_id)
    synonym_map = {syn: next(iter(ids)) for syn, ids in synonym_candidates.items() if len(ids) == 1}
    return primary_map, synonym_map


def resolve_gene(symbol_upper, primary_map, synonym_map):
    """Return (gene_id, is_primary_match)."""
    if symbol_upper in primary_map:
        return primary_map[symbol_upper], True
    if symbol_upper in synonym_map:
        return synonym_map[symbol_upper], False
    return None, False


def parse_float(value):
    """Parse a float value, returning None for empty/NA values."""
    if value is None or value == '' or value == 'NA' or value == 'NaN':
        return None
    try:
        return float(value)
    except (ValueError, TypeError):
        return None


def parse_bool(value):
    return 1 if str(value or '').strip().lower() in ('true', '1', 'yes') else 0


def _first_present(row, keys):
    for key in keys:
        val = row.get(key)
        if val is not None and val != '':
            return val
    return None


def import_v4_constraints(conn, primary_map, synonym_map):
    """Import one preferred canonical/MANE Select constraint record per human gene from gnomAD v4.1."""
    if not os.path.exists(V4_CONSTRAINT_FILE):
        print(f"  File not found: {V4_CONSTRAINT_FILE}")
        print("  Run 'python download_gnomad.py' first")
        return 0

    print(f"  Importing from {V4_CONSTRAINT_FILE}")
    cursor = conn.cursor()
    cursor.execute("DELETE FROM gene_constraints WHERE gnomad_version = 'v4.1'")

    # Keep the best transcript per gene_id.
    # Rank tuple (higher is better): (is_primary, is_mane_select, is_canonical, has_pli, is_refseq)
    best_by_gene = {}
    scanned = 0

    with open(V4_CONSTRAINT_FILE, 'r', encoding='utf-8') as f:
        reader = csv.DictReader(f, delimiter='\t')
        if reader.fieldnames:
            print(f"    Found columns: {len(reader.fieldnames)}")

        for row in reader:
            scanned += 1
            gene_symbol = row.get('gene') or row.get('symbol') or row.get('gene_symbol') or ''
            if not gene_symbol:
                continue

            gene_id, is_primary = resolve_gene(gene_symbol.upper(), primary_map, synonym_map)
            if not gene_id:
                continue

            transcript = row.get('transcript') or row.get('canonical_transcript') or ''
            is_mane = parse_bool(row.get('mane_select'))
            is_canon = parse_bool(row.get('canonical'))
            pli = parse_float(_first_present(row, ['lof.pLI', 'pLI', 'pli']))
            loeuf = parse_float(_first_present(row, ['lof.oe_ci.upper', 'oe_lof_upper', 'loeuf']))
            loeuf_lower = parse_float(_first_present(row, ['lof.oe_ci.lower', 'oe_lof_lower']))
            loeuf_upper = parse_float(_first_present(row, ['lof.oe_ci.upper', 'oe_lof_upper']))
            oe_lof = parse_float(_first_present(row, ['lof.oe', 'oe_lof']))
            oe_mis = parse_float(_first_present(row, ['mis.oe', 'oe_mis']))
            oe_mis_lower = parse_float(_first_present(row, ['mis.oe_ci.lower', 'oe_mis_lower']))
            oe_mis_upper = parse_float(_first_present(row, ['mis.oe_ci.upper', 'oe_mis_upper']))
            mis_z = parse_float(_first_present(row, ['mis.z_score', 'mis_z']))
            oe_syn = parse_float(_first_present(row, ['syn.oe', 'oe_syn']))
            syn_z = parse_float(_first_present(row, ['syn.z_score', 'syn_z']))

            is_refseq = 1 if transcript.startswith('NM_') else 0
            rank = (1 if is_primary else 0, is_mane, is_canon, 1 if pli is not None else 0, is_refseq)

            prev = best_by_gene.get(gene_id)
            if prev is None or rank > prev[0]:
                record = (
                    gene_id,
                    gene_symbol,
                    transcript,
                    pli,
                    loeuf,
                    loeuf_lower,
                    loeuf_upper,
                    oe_lof,
                    oe_mis,
                    oe_mis_lower,
                    oe_mis_upper,
                    mis_z,
                    oe_syn,
                    syn_z,
                    'v4.1',
                    is_canon,
                    is_mane,
                )
                best_by_gene[gene_id] = (rank, record)

    rows = [entry[1] for entry in best_by_gene.values()]
    cursor.executemany('''
        INSERT INTO gene_constraints
        (gene_id, gene_symbol, transcript, pli, loeuf, loeuf_lower, loeuf_upper,
         oe_lof, oe_mis, oe_mis_lower, oe_mis_upper, mis_z, oe_syn, syn_z,
         gnomad_version, is_canonical, is_mane_select)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    ''', rows)
    conn.commit()

    pli_count = sum(1 for r in rows if r[3] is not None)
    mane_count = sum(1 for r in rows if r[16] == 1)
    canon_count = sum(1 for r in rows if r[15] == 1)
    print(f"    Scanned {scanned:,} transcripts -> kept {len(rows):,} unique gene records "
          f"(MANE Select: {mane_count:,}, canonical: {canon_count:,}, non-null pLI: {pli_count:,})")
    record_metadata(
        conn, 'gnomad_v4', V4_CONSTRAINT_FILE, 'v4.1', len(rows),
        f'Deduplicated to 1 preferred transcript/gene; MANE={mane_count}, canonical={canon_count}, non_null_pLI={pli_count}'
    )
    return len(rows)


def import_v2_lof_metrics(conn, primary_map, synonym_map):
    """Import one gene-level constraint record per human gene from gnomAD v2.1.1."""
    if not os.path.exists(V2_LOF_FILE):
        print(f"  File not found: {V2_LOF_FILE}")
        print("  Run 'python download_gnomad.py' first")
        return 0

    print(f"  Importing from {V2_LOF_FILE}")
    cursor = conn.cursor()
    cursor.execute("DELETE FROM gene_constraints WHERE gnomad_version = 'v2.1.1'")

    best_by_gene = {}
    scanned = 0

    with open(V2_LOF_FILE, 'r', encoding='utf-8') as f:
        reader = csv.DictReader(f, delimiter='\t')

        for row in reader:
            scanned += 1
            gene_symbol = row.get('gene') or ''
            if not gene_symbol:
                continue

            gene_id, is_primary = resolve_gene(gene_symbol.upper(), primary_map, synonym_map)
            if not gene_id:
                continue

            pli = parse_float(row.get('pLI'))
            is_canon = parse_bool(row.get('canonical', 'true'))
            rank = (1 if is_primary else 0, 1 if pli is not None else 0)

            prev = best_by_gene.get(gene_id)
            if prev is None or rank > prev[0]:
                record = (
                    gene_id,
                    gene_symbol,
                    row.get('transcript', ''),
                    pli,
                    parse_float(row.get('oe_lof_upper')),
                    parse_float(row.get('oe_lof_lower')),
                    parse_float(row.get('oe_lof_upper')),
                    parse_float(row.get('oe_lof')),
                    parse_float(row.get('oe_mis')),
                    parse_float(row.get('oe_mis_lower')),
                    parse_float(row.get('oe_mis_upper')),
                    parse_float(row.get('mis_z')),
                    parse_float(row.get('oe_syn')),
                    parse_float(row.get('syn_z')),
                    'v2.1.1',
                    is_canon,
                    0,
                )
                best_by_gene[gene_id] = (rank, record)

    rows = [entry[1] for entry in best_by_gene.values()]
    cursor.executemany('''
        INSERT INTO gene_constraints
        (gene_id, gene_symbol, transcript, pli, loeuf, loeuf_lower, loeuf_upper,
         oe_lof, oe_mis, oe_mis_lower, oe_mis_upper, mis_z, oe_syn, syn_z,
         gnomad_version, is_canonical, is_mane_select)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    ''', rows)
    conn.commit()

    pli_count = sum(1 for r in rows if r[3] is not None)
    low_count = sum(1 for r in rows if r[5] is not None)
    print(f"    Scanned {scanned:,} rows -> kept {len(rows):,} unique gene records "
          f"(non-null pLI: {pli_count:,}, non-null loeuf_lower: {low_count:,})")
    record_metadata(
        conn, 'gnomad_v2', V2_LOF_FILE, 'v2.1.1', len(rows),
        f'Deduplicated to 1 record/gene; non_null_pLI={pli_count}, non_null_loeuf_lower={low_count}'
    )
    return len(rows)


def main():
    print("=" * 60)
    print("Importing gnomAD Gene Constraint Metrics (Canonical/Gene-Level)")
    print("=" * 60)
    print()

    if not os.path.exists(DATABASE):
        print(f"Error: Database not found at {DATABASE}")
        print("Run 'python build_database.py' first")
        return

    conn = sqlite3.connect(DATABASE)
    conn.execute('PRAGMA foreign_keys = ON')

    print("Creating/updating schema...")
    create_table_if_not_exists(conn)

    print("Building deterministic gene ID mapping...")
    primary_map, synonym_map = get_gene_id_map(conn)
    print(f"  Primary symbols: {len(primary_map):,}, unambiguous synonyms: {len(synonym_map):,}")
    print()

    print("Importing gnomAD v4.1 constraint metrics...")
    import_v4_constraints(conn, primary_map, synonym_map)
    print()

    print("Importing gnomAD v2.1.1 pLoF metrics...")
    import_v2_lof_metrics(conn, primary_map, synonym_map)
    print()

    cursor = conn.cursor()
    total_rows = cursor.execute("SELECT COUNT(*) FROM gene_constraints").fetchone()[0]
    by_ver = cursor.execute(
        "SELECT gnomad_version, COUNT(*), COUNT(pli), COUNT(loeuf), COUNT(loeuf_lower) "
        "FROM gene_constraints GROUP BY gnomad_version"
    ).fetchall()
    conn.close()

    try:
        os.utime(DATABASE, None)
    except Exception:
        pass

    print("=" * 60)
    print(f"Import complete! Total constraint records: {total_rows:,}")
    for ver, n, n_pli, n_loeuf, n_low in by_ver:
        print(f"  {ver}: {n:,} genes (pLI: {n_pli:,}, LOEUF: {n_loeuf:,}, loeuf_lower: {n_low:,})")


if __name__ == '__main__':
    main()
