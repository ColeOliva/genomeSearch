#!/usr/bin/env python3
"""Import Multi-Omic NPI scores (results/multi_omic_npi.csv) into data/genome.db."""

import csv
import datetime
import hashlib
import os
import sqlite3

ROOT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT_DIR, 'data')
DATABASE = os.environ.get('GENOME_DB', os.path.join(DATA_DIR, 'genome.db'))
INPUT_CSV = os.path.join(ROOT_DIR, 'results', 'multi_omic_npi.csv')


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def create_table(conn):
    conn.execute('''
        CREATE TABLE IF NOT EXISTS pleiotropy_scores (
            gene_id INTEGER PRIMARY KEY,
            symbol TEXT NOT NULL,
            unique_domain_count INTEGER,
            combined_domain_count INTEGER,
            combined_domains TEXT,
            total_efo_traits INTEGER,
            total_raw_traits INTEGER,
            clinvar_path_variants INTEGER DEFAULT 0,
            clinvar_distinct_conditions INTEGER DEFAULT 0,
            locus_id TEXT,
            locus_size INTEGER,
            is_locus_lead INTEGER DEFAULT 0,
            gwas_npi REAL,
            gwas_npi_loeuf REAL,
            multi_omic_npi REAL,
            multi_omic_npi_loeuf REAL,
            multi_domain_score REAL,
            multi_gwas_score REAL,
            multi_clinvar_score REAL,
            multi_constraint_score REAL,
            rank_gwas_npi INTEGER,
            rank_multi_omic INTEGER,
            rank_shift INTEGER,
            is_novel INTEGER DEFAULT 1,
            FOREIGN KEY (gene_id) REFERENCES genes(gene_id)
        )
    ''')
    conn.execute('CREATE INDEX IF NOT EXISTS idx_pleiotropy_multi ON pleiotropy_scores(multi_omic_npi)')
    conn.execute('CREATE INDEX IF NOT EXISTS idx_pleiotropy_rank ON pleiotropy_scores(rank_multi_omic)')
    conn.execute('CREATE INDEX IF NOT EXISTS idx_pleiotropy_lead ON pleiotropy_scores(is_locus_lead)')
    conn.execute('CREATE INDEX IF NOT EXISTS idx_pleiotropy_domains ON pleiotropy_scores(combined_domain_count)')
    conn.commit()


def _to_int(val, default=0):
    try:
        return int(float(val)) if val not in (None, '') else default
    except (ValueError, TypeError):
        return default


def _to_float(val, default=None):
    try:
        return float(val) if val not in (None, '') else default
    except (ValueError, TypeError):
        return default


def _to_bool_int(val):
    return 1 if str(val or '').strip().lower() in ('true', '1', 'yes') else 0


def import_pleiotropy(csv_path=INPUT_CSV, db_path=DATABASE):
    if not os.path.exists(csv_path):
        raise FileNotFoundError(f"{csv_path} not found. Run 'python -m research.clinvar_integration' first.")
    if not os.path.exists(db_path):
        raise FileNotFoundError(f"Database not found: {db_path}")

    conn = sqlite3.connect(db_path)
    conn.execute('PRAGMA foreign_keys = ON')
    try:
        create_table(conn)
        valid_ids = {r[0] for r in conn.execute('SELECT gene_id FROM genes').fetchall()}
        conn.execute('DELETE FROM pleiotropy_scores')

        rows = []
        skipped = 0
        with open(csv_path, 'r', encoding='utf-8') as f:
            reader = csv.DictReader(f)
            for r in reader:
                gid = _to_int(r.get('gene_id'), default=-1)
                if gid not in valid_ids:
                    skipped += 1
                    continue
                rows.append((
                    gid,
                    r.get('symbol', ''),
                    _to_int(r.get('unique_domain_count')),
                    _to_int(r.get('combined_domain_count')),
                    r.get('combined_domains', '') or '',
                    _to_int(r.get('total_efo_traits')),
                    _to_int(r.get('total_raw_traits')),
                    _to_int(r.get('clinvar_path_variants')),
                    _to_int(r.get('clinvar_distinct_conditions')),
                    r.get('locus_id') or None,
                    _to_int(r.get('locus_size'), default=1),
                    _to_bool_int(r.get('is_locus_lead')),
                    _to_float(r.get('Pleiotropy_Index')),
                    _to_float(r.get('Pleiotropy_Index_LOEUF')),
                    _to_float(r.get('MultiOmic_NPI')),
                    _to_float(r.get('MultiOmic_NPI_LOEUF')),
                    _to_float(r.get('multi_domain_score')),
                    _to_float(r.get('multi_gwas_score')),
                    _to_float(r.get('multi_clinvar_score')),
                    _to_float(r.get('multi_constraint_score')),
                    _to_int(r.get('rank_gwas_npi')),
                    _to_int(r.get('rank_multi_omic')),
                    _to_int(r.get('rank_shift')),
                    _to_bool_int(r.get('Is_Novel', 'True')),
                ))

        conn.executemany('''
            INSERT OR REPLACE INTO pleiotropy_scores (
                gene_id, symbol, unique_domain_count, combined_domain_count, combined_domains,
                total_efo_traits, total_raw_traits, clinvar_path_variants, clinvar_distinct_conditions,
                locus_id, locus_size, is_locus_lead, gwas_npi, gwas_npi_loeuf,
                multi_omic_npi, multi_omic_npi_loeuf, multi_domain_score, multi_gwas_score,
                multi_clinvar_score, multi_constraint_score, rank_gwas_npi, rank_multi_omic,
                rank_shift, is_novel
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        ''', rows)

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
        now = datetime.datetime.now(datetime.timezone.utc).isoformat()
        leads = sum(1 for r in rows if r[11] == 1)
        conn.execute('''
            INSERT OR REPLACE INTO data_metadata
                (dataset, source_file, source_version, row_count, sha256, imported_at, notes)
            VALUES (?, ?, ?, ?, ?, ?, ?)
        ''', (
            'pleiotropy_scores',
            os.path.basename(csv_path),
            'MultiOmic_NPI',
            len(rows),
            sha256_file(csv_path),
            now,
            f'locus_leads={leads}, skipped={skipped}',
        ))
        conn.commit()
        print(f"Imported {len(rows):,} pleiotropy scores ({leads:,} locus leads, {skipped:,} skipped)")
    finally:
        conn.close()
        try:
            os.utime(db_path, None)
        except Exception:
            pass


if __name__ == '__main__':
    import_pleiotropy()
