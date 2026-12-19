"""
Database schema for Genome Search application.
Uses SQLite with FTS5 (Full-Text Search) for efficient keyword searching.
"""

import os
import sqlite3

DATA_DIR = os.path.join(os.path.dirname(__file__), 'data')
DATABASE = os.path.join(DATA_DIR, 'genome.db')


def create_schema(conn):
    """Create all database tables."""
    cursor = conn.cursor()
    
    # Species/organisms table
    cursor.execute('''
        CREATE TABLE IF NOT EXISTS species (
            tax_id INTEGER PRIMARY KEY,
            name TEXT NOT NULL,
            common_name TEXT,
            gene_count INTEGER DEFAULT 0
        )
    ''')
    
    # Main genes table
    cursor.execute('''
        CREATE TABLE IF NOT EXISTS genes (
            gene_id INTEGER PRIMARY KEY,
            tax_id INTEGER NOT NULL,
            symbol TEXT NOT NULL,
            name TEXT,
            chromosome TEXT,
            map_location TEXT,
            description TEXT,
            gene_type TEXT,
            FOREIGN KEY (tax_id) REFERENCES species(tax_id),
            UNIQUE(gene_id)
        )
    ''')
    
    # Gene synonyms/aliases table
    cursor.execute('''
        CREATE TABLE IF NOT EXISTS gene_synonyms (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            gene_id INTEGER NOT NULL,
            synonym TEXT NOT NULL,
            FOREIGN KEY (gene_id) REFERENCES genes(gene_id)
        )
    ''')
    
    # Gene Ontology terms (for richer keyword searching)
    cursor.execute('''
        CREATE TABLE IF NOT EXISTS gene_go_terms (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            gene_id INTEGER NOT NULL,
            go_id TEXT NOT NULL,
            go_term TEXT NOT NULL,
            category TEXT,  -- 'Function', 'Process', 'Component'
            FOREIGN KEY (gene_id) REFERENCES genes(gene_id)
        )
    ''')
    
    # Gene functional summaries from NCBI RefSeq
    # Detailed descriptions of gene function, protein products, and biological roles
    cursor.execute('''
        CREATE TABLE IF NOT EXISTS gene_summaries (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            gene_id INTEGER NOT NULL UNIQUE,
            summary TEXT NOT NULL,
            source TEXT,  -- 'RefSeq', 'Alliance of Genome Resources', etc.
            FOREIGN KEY (gene_id) REFERENCES genes(gene_id)
        )
    ''')
    
    # FTS5 virtual table for full-text search
    # This indexes symbol, name, description, and synonyms together
    cursor.execute('''
        CREATE VIRTUAL TABLE IF NOT EXISTS gene_fts USING fts5(
            gene_id UNINDEXED,
            searchable_text,
            tokenize='porter unicode61'
        )
    ''')
    
    # gnomAD gene constraint metrics
    # Tells us how tolerant/intolerant genes are to loss-of-function mutations
    cursor.execute('''
        CREATE TABLE IF NOT EXISTS gene_constraints (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            gene_id INTEGER NOT NULL,
            gene_symbol TEXT NOT NULL,
            transcript TEXT,
            
            -- Loss-of-function constraint metrics
            pli REAL,           -- Probability of LoF intolerance (>0.9 = essential)
            loeuf REAL,         -- LoF Observed/Expected Upper Fraction (lower = more constrained)
            loeuf_lower REAL,   -- 90% CI lower bound
            loeuf_upper REAL,   -- 90% CI upper bound
            oe_lof REAL,        -- Observed/Expected ratio for LoF variants
            
            -- Missense constraint metrics
            oe_mis REAL,        -- Observed/Expected ratio for missense variants
            oe_mis_lower REAL,
            oe_mis_upper REAL,
            mis_z REAL,         -- Z-score for missense constraint
            
            -- Synonymous (neutral) metrics for comparison
            oe_syn REAL,        -- Observed/Expected ratio for synonymous variants
            syn_z REAL,         -- Z-score for synonymous
            
            -- Metadata
            gnomad_version TEXT,
            is_canonical INTEGER DEFAULT 0,
            is_mane_select INTEGER DEFAULT 0,
            
            FOREIGN KEY (gene_id) REFERENCES genes(gene_id)
        )
    ''')

    # GWAS studies table
    cursor.execute('''
        CREATE TABLE IF NOT EXISTS gwas_studies (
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

    # GWAS traits table (EFO-based)
    cursor.execute('''
        CREATE TABLE IF NOT EXISTS traits (
            trait_id INTEGER PRIMARY KEY AUTOINCREMENT,
            efo_trait TEXT,
            reported_trait TEXT UNIQUE,
            trait_category TEXT
        )
    ''')

    # GWAS gene-trait associations
    cursor.execute('''
        CREATE TABLE IF NOT EXISTS gene_traits (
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

    # Provenance metadata for imported datasets
    cursor.execute('''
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

    # Multi-Omic Normalized Pleiotropy Index (GWAS + ClinVar GRCh38 + gnomAD)
    cursor.execute('''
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
    
    # ClinVar gene-level summary (pathogenic variant counts per gene)
    cursor.execute('''
        CREATE TABLE IF NOT EXISTS clinvar_gene_summary (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            gene_id INTEGER NOT NULL,
            gene_symbol TEXT NOT NULL,
            total_submissions INTEGER DEFAULT 0,
            total_alleles INTEGER DEFAULT 0,
            pathogenic_alleles INTEGER DEFAULT 0,  -- Pathogenic + Likely pathogenic
            uncertain_alleles INTEGER DEFAULT 0,   -- VUS
            conflicting_alleles INTEGER DEFAULT 0,
            gene_mim_number TEXT,
            
            FOREIGN KEY (gene_id) REFERENCES genes(gene_id)
        )
    ''')
    
    # ClinVar variant details (pathogenic/likely pathogenic only for space efficiency)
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
            rs_id INTEGER,          -- dbSNP rs number
            last_evaluated TEXT,
            origin TEXT,            -- germline, somatic, etc.
            assembly TEXT,          -- GRCh37 or GRCh38
            
            FOREIGN KEY (gene_id) REFERENCES genes(gene_id)
        )
    ''')
    
    # Indexes for performance
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_genes_symbol ON genes(symbol)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_genes_chromosome ON genes(chromosome)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_genes_tax_id ON genes(tax_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_synonyms_gene ON gene_synonyms(gene_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_go_gene ON gene_go_terms(gene_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_summaries_gene ON gene_summaries(gene_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_constraints_gene ON gene_constraints(gene_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_constraints_symbol ON gene_constraints(gene_symbol)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_constraints_pli ON gene_constraints(pli)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_constraints_loeuf ON gene_constraints(loeuf)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_gene_traits_gene_id ON gene_traits(gene_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_gene_traits_symbol ON gene_traits(gene_symbol)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_gene_traits_trait ON gene_traits(reported_trait)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_gene_traits_efo ON gene_traits(efo_trait)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_gene_traits_gws ON gene_traits(is_gws)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_traits_efo ON traits(efo_trait)')
    
    # ClinVar indexes
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_summary_gene ON clinvar_gene_summary(gene_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_summary_symbol ON clinvar_gene_summary(gene_symbol)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_summary_pathogenic ON clinvar_gene_summary(pathogenic_alleles)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_variants_gene ON clinvar_variants(gene_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_variants_symbol ON clinvar_variants(gene_symbol)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_variants_allele ON clinvar_variants(allele_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_variants_chr ON clinvar_variants(chromosome)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_clinvar_variants_significance ON clinvar_variants(clinical_significance)')
    
    # Mouse Phenotype Dictionary
    cursor.execute('''
        CREATE TABLE IF NOT EXISTS mouse_phenotype_terms (
            mp_id TEXT PRIMARY KEY,
            term_name TEXT NOT NULL,
            description TEXT
        )
    ''')
    
    # Mouse Phenotypes Mapping
    cursor.execute('''
        CREATE TABLE IF NOT EXISTS mouse_phenotypes (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            gene_id INTEGER NOT NULL,
            mouse_symbol TEXT,
            mp_id TEXT NOT NULL,
            FOREIGN KEY (gene_id) REFERENCES genes(gene_id),
            FOREIGN KEY (mp_id) REFERENCES mouse_phenotype_terms(mp_id)
        )
    ''')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_mouse_phenotypes_gene ON mouse_phenotypes(gene_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_mouse_phenotypes_mp ON mouse_phenotypes(mp_id)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_pleiotropy_multi ON pleiotropy_scores(multi_omic_npi)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_pleiotropy_rank ON pleiotropy_scores(rank_multi_omic)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_pleiotropy_lead ON pleiotropy_scores(is_locus_lead)')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_pleiotropy_domains ON pleiotropy_scores(combined_domain_count)')

    # NCBI gene2pubmed citation counts (publication-bias control)
    cursor.execute('''
        CREATE TABLE IF NOT EXISTS gene_citations (
            gene_id INTEGER PRIMARY KEY,
            pubmed_count INTEGER NOT NULL DEFAULT 0,
            FOREIGN KEY (gene_id) REFERENCES genes(gene_id)
        )
    ''')
    cursor.execute('CREATE INDEX IF NOT EXISTS idx_gene_citations_count ON gene_citations(pubmed_count)')
    
    conn.commit()
    print("Database schema created successfully.")


def reset_database():
    """Delete and recreate the database."""
    if os.path.exists(DATABASE):
        os.remove(DATABASE)
        print(f"Removed existing database: {DATABASE}")
    
    os.makedirs(DATA_DIR, exist_ok=True)
    conn = sqlite3.connect(DATABASE)
    create_schema(conn)
    conn.close()
    print(f"Created new database: {DATABASE}")


if __name__ == '__main__':
    reset_database()
