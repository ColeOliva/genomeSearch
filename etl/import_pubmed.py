#!/usr/bin/env python3
"""Import human NCBI gene2pubmed citation counts into data/genome.db (kept compressed as .gz)."""

import datetime
import gzip
import hashlib
import os
import sqlite3
from collections import Counter

from etl.paths import DATA_DIR, DATABASE

PUBMED_FILE = os.path.join(DATA_DIR, 'gene2pubmed.gz')


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def import_pubmed(gz_path=PUBMED_FILE, db_path=DATABASE):
    if not os.path.exists(gz_path):
        raise FileNotFoundError(f"{gz_path} not found.")
    if not os.path.exists(db_path):
        raise FileNotFoundError(f"Database not found: {db_path}")

    conn = sqlite3.connect(db_path)
    conn.execute('PRAGMA foreign_keys = ON')
    try:
        conn.execute('''
            CREATE TABLE IF NOT EXISTS gene_citations (
                gene_id INTEGER PRIMARY KEY,
                pubmed_count INTEGER NOT NULL DEFAULT 0,
                FOREIGN KEY (gene_id) REFERENCES genes(gene_id)
            )
        ''')
        conn.execute('CREATE INDEX IF NOT EXISTS idx_gene_citations_count ON gene_citations(pubmed_count)')

        valid_human = {r[0] for r in conn.execute('SELECT gene_id FROM genes WHERE tax_id = 9606').fetchall()}
        counts = Counter()
        scanned = 0

        print(f"Streaming {gz_path} for human (tax_id=9606) citations...")
        with gzip.open(gz_path, 'rt', encoding='utf-8', errors='replace') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                scanned += 1
                if not line.startswith('9606\t'):
                    continue
                parts = line.split('\t')
                if len(parts) < 3:
                    continue
                try:
                    gid = int(parts[1])
                except ValueError:
                    continue
                if gid in valid_human:
                    counts[gid] += 1

        conn.execute('DELETE FROM gene_citations')
        rows = list(counts.items())
        conn.executemany('INSERT INTO gene_citations (gene_id, pubmed_count) VALUES (?, ?)', rows)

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
        conn.execute('''
            INSERT OR REPLACE INTO data_metadata
                (dataset, source_file, source_version, row_count, sha256, imported_at, notes)
            VALUES (?, ?, ?, ?, ?, ?, ?)
        ''', (
            'gene2pubmed',
            os.path.basename(gz_path),
            'latest',
            len(rows),
            sha256_file(gz_path),
            now,
            f'tax_id=9606; scanned={scanned:,}; total_citations={sum(counts.values()):,}',
        ))
        conn.commit()
        top5 = sorted(rows, key=lambda kv: -kv[1])[:5]
        print(f"Scanned {scanned:,} rows -> imported {len(rows):,} human genes "
              f"({sum(counts.values()):,} citations; top gene_id counts={top5})")
    finally:
        conn.close()
        try:
            os.utime(db_path, None)
        except Exception:
            pass


if __name__ == '__main__':
    import_pubmed()
