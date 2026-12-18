#!/usr/bin/env python3
"""
Import ClinVar data into the genome search database.

Fixes vs legacy importer:
- Streams directly from variant_summary.txt.gz (falls back to .txt if missing)
- Filters variants to a single assembly (GRCh38 by default) to prevent 2x double-counting
- Properly parses '#'-prefixed NCBI header lines (skipping metadata banner lines)
- Uses exact key membership checks (safe when a column is at index 0)
- Uses Number_uncertain (correct casing)
- Does not truncate phenotype_list
- Validates every gene_id exists in genes (PRAGMA foreign_keys = ON)
"""

import csv
import datetime
import gzip
import hashlib
import os
import sqlite3

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
DATABASE = os.environ.get("GENOME_DB", os.path.join(DATA_DIR, "genome.db"))
TARGET_ASSEMBLY = os.environ.get("CLINVAR_ASSEMBLY", "GRCh38")

# Only import pathogenic/likely pathogenic variants
PATHOGENIC_TERMS = {
    'Pathogenic',
    'Likely pathogenic',
    'Pathogenic/Likely pathogenic',
    'Pathogenic, low penetrance',
    'Likely pathogenic, low penetrance',
}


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


def create_tables_if_not_exists(conn):
    """Create ClinVar tables if they don't exist."""
    cursor = conn.cursor()

    cursor.execute('''
        CREATE TABLE IF NOT EXISTS clinvar_gene_summary (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            gene_id INTEGER NOT NULL,
            gene_symbol TEXT NOT NULL,
            total_submissions INTEGER DEFAULT 0,
            total_alleles INTEGER DEFAULT 0,
            pathogenic_alleles INTEGER DEFAULT 0,
            uncertain_alleles INTEGER DEFAULT 0,
            conflicting_alleles INTEGER DEFAULT 0,
            gene_mim_number TEXT,
            FOREIGN KEY (gene_id) REFERENCES genes(gene_id)
        )
    ''')

    cursor.execute('''
        CREATE TABLE IF NOT EXISTS clinvar_variants (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            allele_id INTEGER NOT NULL,
            variation_id INTEGER,
            gene_id INTEGER NOT NULL,
            gene_symbol TEXT,
            variant_name TEXT,
            variant_type TEXT,
            clinical_significance TEXT,
            review_status TEXT,
            phenotype_list TEXT,
            chromosome TEXT,
            start_pos INTEGER,
            stop_pos INTEGER,
            reference_allele TEXT,
            alternate_allele TEXT,
            rs_id INTEGER,
            last_evaluated TEXT,
            origin TEXT,
            assembly TEXT,
            FOREIGN KEY (gene_id) REFERENCES genes(gene_id)
        )
    ''')

    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_summary_gene ON clinvar_gene_summary(gene_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_summary_symbol ON clinvar_gene_summary(gene_symbol)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_summary_pathogenic ON clinvar_gene_summary(pathogenic_alleles)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_variants_gene ON clinvar_variants(gene_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_variants_symbol ON clinvar_variants(gene_symbol)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_variants_allele ON clinvar_variants(allele_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_variants_chr ON clinvar_variants(chromosome)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_variants_significance ON clinvar_variants(clinical_significance)')
    conn.commit()


def get_gene_maps(conn):
    """Build valid human gene_id set and deterministic symbol/synonym maps."""
    cursor = conn.cursor()
    cursor.execute("SELECT gene_id, symbol FROM genes WHERE tax_id = 9606 ORDER BY gene_id")
    primary_map = {}
    valid_gene_ids = set()
    for gene_id, symbol in cursor.fetchall():
        valid_gene_ids.add(gene_id)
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
    return primary_map, synonym_map, valid_gene_ids


def resolve_gene_id(symbol, gene_ncbi_id, primary_map, synonym_map, valid_gene_ids):
    """Resolve gene_id preferring valid NCBI GeneID, then exact symbol, then unambiguous synonym."""
    if gene_ncbi_id and gene_ncbi_id != '-1':
        try:
            gid = int(gene_ncbi_id)
            if gid in valid_gene_ids:
                return gid
        except ValueError:
            pass
    if symbol:
        sym = symbol.upper()
        if sym in primary_map:
            return primary_map[sym]
        if sym in synonym_map:
            return synonym_map[sym]
    return None


def clear_existing_data(conn):
    cursor = conn.cursor()
    cursor.execute("DELETE FROM clinvar_gene_summary")
    cursor.execute("DELETE FROM clinvar_variants")
    conn.commit()
    print("Cleared existing ClinVar data.")


def _get_col(row, col_map, key, default=''):
    idx = col_map.get(key)
    if idx is None or idx >= len(row):
        return default
    return row[idx]


def import_gene_summary(conn, primary_map, synonym_map, valid_gene_ids):
    """Import gene-specific summary with pathogenic variant counts."""
    filepath = os.path.join(DATA_DIR, "gene_specific_summary.txt")
    if not os.path.exists(filepath):
        print(f"  {filepath} not found. Run download_clinvar.py first.")
        return 0

    print("Importing gene-specific summary...")
    cursor = conn.cursor()
    batch = []
    batch_size = 5000
    count = 0
    skipped = 0
    banner_date = ''

    with open(filepath, 'r', encoding='utf-8', errors='replace') as f:
        reader = csv.reader(f, delimiter='\t')
        header = None
        for row in reader:
            if not row:
                continue
            if row[0].startswith('#'):
                if row[0].startswith('#Symbol'):
                    header = [col.lstrip('#').strip() for col in row]
                    break
                else:
                    banner_date = row[0].lstrip('#').strip()
        if not header:
            raise ValueError(f"Could not locate '#Symbol' header in {filepath}")

        col_map = {col: idx for idx, col in enumerate(header)}
        if banner_date:
            print(f"  Header info: {banner_date}")

        for row in reader:
            if len(row) < 6:
                continue

            symbol = _get_col(row, col_map, 'Symbol')
            gene_ncbi_id = _get_col(row, col_map, 'GeneID')
            gene_id = resolve_gene_id(symbol, gene_ncbi_id, primary_map, synonym_map, valid_gene_ids)
            if not gene_id:
                skipped += 1
                continue

            total_subs = _get_col(row, col_map, 'Total_submissions', '0')
            total_alleles = _get_col(row, col_map, 'Total_alleles', '0')
            pathogenic = _get_col(row, col_map, 'Alleles_reported_Pathogenic_Likely_pathogenic', '0')
            uncertain = _get_col(row, col_map, 'Number_uncertain', '') or _get_col(row, col_map, 'Number_Uncertain', '0')
            conflicts = _get_col(row, col_map, 'Number_with_conflicts', '0')
            mim_num = _get_col(row, col_map, 'Gene_MIM_number', '') or _get_col(row, col_map, 'Gene_MIM_Number', '')

            batch.append((
                gene_id,
                symbol,
                int(total_subs) if total_subs.isdigit() else 0,
                int(total_alleles) if total_alleles.isdigit() else 0,
                int(pathogenic) if pathogenic.isdigit() else 0,
                int(uncertain) if uncertain.isdigit() else 0,
                int(conflicts) if conflicts.isdigit() else 0,
                mim_num if mim_num and mim_num != '-' else None,
            ))

            if len(batch) >= batch_size:
                cursor.executemany('''
                    INSERT INTO clinvar_gene_summary
                    (gene_id, gene_symbol, total_submissions, total_alleles,
                     pathogenic_alleles, uncertain_alleles, conflicting_alleles, gene_mim_number)
                    VALUES (?, ?, ?, ?, ?, ?, ?, ?)
                ''', batch)
                count += len(batch)
                batch = []

    if batch:
        cursor.executemany('''
            INSERT INTO clinvar_gene_summary
            (gene_id, gene_symbol, total_submissions, total_alleles,
             pathogenic_alleles, uncertain_alleles, conflicting_alleles, gene_mim_number)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?)
        ''', batch)
        count += len(batch)

    conn.commit()
    print(f"  Imported {count:,} gene summaries (skipped {skipped:,} unmapped/non-human)")
    record_metadata(
        conn, 'clinvar_gene_summary', filepath, banner_date or 'latest', count,
        f'Validated against human genes table; skipped={skipped}'
    )
    return count


def _open_variant_file():
    gz_path = os.path.join(DATA_DIR, "variant_summary.txt.gz")
    txt_path = os.path.join(DATA_DIR, "variant_summary.txt")
    if os.path.exists(gz_path):
        return gzip.open(gz_path, 'rt', encoding='utf-8', errors='replace'), gz_path
    if os.path.exists(txt_path):
        return open(txt_path, 'r', encoding='utf-8', errors='replace'), txt_path
    return None, None


def import_variants(conn, primary_map, synonym_map, valid_gene_ids, assembly=TARGET_ASSEMBLY):
    """Import pathogenic/likely pathogenic variants for a single genome assembly."""
    fh, filepath = _open_variant_file()
    if fh is None:
        print("  variant_summary.txt.gz / variant_summary.txt not found. Run download_clinvar.py first.")
        return 0

    print(f"Importing pathogenic variants from {os.path.basename(filepath)} (assembly={assembly})...")
    cursor = conn.cursor()
    batch = []
    batch_size = 10000
    count = 0
    total_rows = 0
    skipped_assembly = 0

    with fh as f:
        reader = csv.reader(f, delimiter='\t')
        raw_header = next(reader)
        header = [col.lstrip('#').strip() for col in raw_header]
        col_map = {col: idx for idx, col in enumerate(header)}

        for row in reader:
            total_rows += 1
            if total_rows % 500000 == 0:
                print(f"  Scanned {total_rows:,} rows, imported {count:,} ({assembly})...", end='\r', flush=True)

            if len(row) < 20:
                continue

            row_assembly = _get_col(row, col_map, 'Assembly')
            if assembly and row_assembly != assembly:
                skipped_assembly += 1
                continue

            clin_sig = _get_col(row, col_map, 'ClinicalSignificance')
            if not any(term in clin_sig for term in PATHOGENIC_TERMS):
                continue

            gene_ncbi = _get_col(row, col_map, 'GeneID')
            symbol = _get_col(row, col_map, 'GeneSymbol')
            gene_id = resolve_gene_id(symbol, gene_ncbi, primary_map, synonym_map, valid_gene_ids)
            if not gene_id:
                continue

            allele_id = _get_col(row, col_map, 'AlleleID')
            var_id = _get_col(row, col_map, 'VariationID')
            var_type = _get_col(row, col_map, 'Type')
            name = _get_col(row, col_map, 'Name')
            review_status = _get_col(row, col_map, 'ReviewStatus')
            phenotypes = _get_col(row, col_map, 'PhenotypeList')
            chromosome = _get_col(row, col_map, 'Chromosome')
            start = _get_col(row, col_map, 'Start')
            stop = _get_col(row, col_map, 'Stop')
            ref_allele = _get_col(row, col_map, 'ReferenceAllele')
            alt_allele = _get_col(row, col_map, 'AlternateAllele')
            rs_num = _get_col(row, col_map, 'RS# (dbSNP)')
            last_eval = _get_col(row, col_map, 'LastEvaluated')
            origin = _get_col(row, col_map, 'Origin')

            batch.append((
                int(allele_id) if allele_id.isdigit() else 0,
                int(var_id) if var_id.isdigit() else None,
                gene_id,
                symbol if symbol and symbol != '-' else None,
                name if name else None,
                var_type if var_type else None,
                clin_sig if clin_sig else None,
                review_status if review_status else None,
                phenotypes if phenotypes and phenotypes not in ('-', 'not provided') else None,
                chromosome if chromosome and chromosome != '-1' else None,
                int(start) if start.isdigit() else None,
                int(stop) if stop.isdigit() else None,
                ref_allele[:250] if ref_allele and ref_allele != 'na' else None,
                alt_allele[:250] if alt_allele and alt_allele != 'na' else None,
                int(rs_num) if rs_num.isdigit() else None,
                last_eval if last_eval and last_eval != '-' else None,
                origin if origin else None,
                row_assembly if row_assembly else None,
            ))

            if len(batch) >= batch_size:
                cursor.executemany('''
                    INSERT INTO clinvar_variants
                    (allele_id, variation_id, gene_id, gene_symbol, variant_name,
                     variant_type, clinical_significance, review_status, phenotype_list,
                     chromosome, start_pos, stop_pos, reference_allele, alternate_allele,
                     rs_id, last_evaluated, origin, assembly)
                    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                ''', batch)
                count += len(batch)
                batch = []

    if batch:
        cursor.executemany('''
            INSERT INTO clinvar_variants
            (allele_id, variation_id, gene_id, gene_symbol, variant_name,
             variant_type, clinical_significance, review_status, phenotype_list,
             chromosome, start_pos, stop_pos, reference_allele, alternate_allele,
             rs_id, last_evaluated, origin, assembly)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        ''', batch)
        count += len(batch)

    conn.commit()
    print(f"\n  Scanned {total_rows:,} total rows (skipped {skipped_assembly:,} non-{assembly} rows)")
    print(f"  Imported {count:,} pathogenic/likely pathogenic variants ({assembly})")
    record_metadata(
        conn, 'clinvar_variants', filepath, assembly, count,
        f'Filtered to assembly={assembly}; non-truncated phenotype_list'
    )
    return count


def print_stats(conn):
    cursor = conn.cursor()
    print("\n" + "=" * 50)
    print("ClinVar Import Statistics")
    print("=" * 50)
    total_genes = cursor.execute("SELECT COUNT(*) FROM clinvar_gene_summary").fetchone()[0]
    genes_with_path = cursor.execute("SELECT COUNT(*) FROM clinvar_gene_summary WHERE pathogenic_alleles > 0").fetchone()[0]
    total_variants = cursor.execute("SELECT COUNT(*) FROM clinvar_variants").fetchone()[0]
    assemblies = cursor.execute("SELECT assembly, COUNT(*) FROM clinvar_variants GROUP BY assembly").fetchall()
    print(f"  Gene summaries: {total_genes:,} (with pathogenic alleles: {genes_with_path:,})")
    print(f"  Pathogenic variants: {total_variants:,}")
    print(f"  Assemblies: {assemblies}")


def main():
    if not os.path.exists(DATABASE):
        print(f"Database not found: {DATABASE}")
        print("Please run build_database.py first.")
        return

    conn = sqlite3.connect(DATABASE)
    conn.execute("PRAGMA foreign_keys = ON")

    try:
        print("ClinVar Data Import")
        print("=" * 50)
        create_tables_if_not_exists(conn)
        clear_existing_data(conn)

        print("\nBuilding deterministic gene maps...")
        primary_map, synonym_map, valid_gene_ids = get_gene_maps(conn)
        print(f"  Human genes: {len(valid_gene_ids):,}, primary symbols: {len(primary_map):,}, unambiguous synonyms: {len(synonym_map):,}")

        print()
        import_gene_summary(conn, primary_map, synonym_map, valid_gene_ids)

        print()
        import_variants(conn, primary_map, synonym_map, valid_gene_ids, assembly=TARGET_ASSEMBLY)

        print_stats(conn)
    finally:
        conn.close()
        try:
            os.utime(DATABASE, None)
        except Exception:
            pass

    print("\n" + "=" * 50)
    print("ClinVar import complete!")


if __name__ == "__main__":
    main()
