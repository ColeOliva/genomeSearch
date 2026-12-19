"""
Genome Search Application
A searchable database of human genes with keyword search and chromosome visualization.
"""

import os
import sqlite3
import threading
import time

from flask import Flask, jsonify, render_template, request, send_from_directory

app = Flask(__name__)
# Allow overriding the database path via environment for testing/CI
DATABASE = os.environ.get('GENOME_DB', os.path.join(os.path.dirname(__file__), 'data', 'genome.db'))

# Simple in-process expiring cache (keeps behavior similar to Flask-Caching SimpleCache)
class SimpleExpiringCache:
    def __init__(self, default_timeout=300):
        self._store = {}
        self._lock = threading.Lock()
        self.default_timeout = default_timeout

    def set(self, key, value, timeout=None):
        expire = time.time() + (timeout if timeout is not None else self.default_timeout)
        with self._lock:
            self._store[key] = (value, expire)

    def get(self, key):
        with self._lock:
            item = self._store.get(key)
            if not item:
                return None
            value, expire = item
            if time.time() > expire:
                del self._store[key]
                return None
            return value

    def delete(self, key):
        with self._lock:
            if key in self._store:
                del self._store[key]

    def clear(self):
        with self._lock:
            self._store.clear()

# Optional Redis-backed cache adapter (used when CACHE_BACKEND=redis and redis is available)
class RedisCacheAdapter:
    def __init__(self, url=None, prefix='gs:'):
        self.prefix = prefix
        try:
            import redis
            self._redis = redis.from_url(url) if url else redis.Redis()
        except Exception:
            self._redis = None

    def _key(self, key):
        return f"{self.prefix}{key}"

    def set(self, key, value, timeout=None):
        if not self._redis:
            return
        import json
        data = json.dumps(value)
        if timeout:
            self._redis.setex(self._key(key), int(timeout), data)
        else:
            self._redis.set(self._key(key), data)

    def get(self, key):
        if not self._redis:
            return None
        import json
        val = self._redis.get(self._key(key))
        if not val:
            return None
        try:
            return json.loads(val)
        except Exception:
            return None

    def delete(self, key):
        if not self._redis:
            return
        self._redis.delete(self._key(key))

    def clear(self):
        if not self._redis:
            return
        # Scan and delete keys with prefix
        cursor = 0
        while True:
            cursor, keys = self._redis.scan(cursor=cursor, match=f"{self.prefix}*", count=1000)
            if keys:
                self._redis.delete(*keys)
            if cursor == 0:
                break

DEFAULT_CACHE_TTL = 300  # seconds

# Pick cache backend (optional Redis via env)
if os.environ.get('CACHE_BACKEND', '').lower() == 'redis':
    REDIS_URL = os.environ.get('REDIS_URL')
    redis_adapter = RedisCacheAdapter(REDIS_URL)
    if redis_adapter._redis:
        cache = redis_adapter
    else:
        # Fall back to in-process cache if redis not available
        cache = SimpleExpiringCache(DEFAULT_CACHE_TTL)
else:
    # Default: in-process cache
    cache = SimpleExpiringCache(DEFAULT_CACHE_TTL)

def db_mtime():
    try:
        return int(os.path.getmtime(DATABASE))
    except Exception:
        return 0


@app.route('/favicon.ico')
def favicon():
    """Return empty favicon to avoid 404."""
    return '', 204


def get_db():
    """Get database connection."""
    conn = sqlite3.connect(DATABASE)
    conn.row_factory = sqlite3.Row
    return conn


@app.route('/')
def index():
    """Main search page."""
    return render_template('index.html')


@app.route('/search')
def search():
    """Search genes by keyword, optionally filtered by species and other criteria."""
    query = request.args.get('q', '').strip()
    species = request.args.get('species', '').strip()
    chromosome = request.args.get('chromosome', '').strip()
    constraint = request.args.get('constraint', '').strip()
    clinical = request.args.get('clinical', '').strip()
    gene_type = request.args.get('gene_type', '').strip()
    go_category = request.args.get('go_category', '').strip()
    gws_only = request.args.get('gws_only', '').strip().lower() in ('1', 'true', 'yes')
    pleiotropy_filter = request.args.get('pleiotropy', '').strip().lower()
    sort_by = request.args.get('sort', 'relevance').strip().lower()
    
    if not query:
        return jsonify({'results': [], 'query': query})
    
    # Parse & validate pagination and species parameters early
    try:
        page = max(int(request.args.get('page', 1)), 1)
        per_page = int(request.args.get('per_page', 50))
        species_id = int(species) if species else None
    except ValueError:
        return jsonify({'error': 'Invalid numeric query parameter'}), 400

    if per_page <= 0:
        per_page = 50
    per_page = min(per_page, 100)
    offset = (page - 1) * per_page

    # Tokenize multi-word queries safely so non-adjacent terms both match
    tokens = [tok.replace('"', '""') for tok in query.split() if tok.strip()]
    fts_query = ' '.join(f'"{tok}"*' for tok in tokens)

    # Build dynamic WHERE clause for filters
    filters = []
    params = [fts_query]

    if species_id is not None:
        filters.append("g.tax_id = ?")
        params.append(species_id)

    if chromosome:
        filters.append("g.chromosome = ?")
        params.append(chromosome)

    preferred_pli = (
        "(SELECT gc.pli FROM gene_constraints gc WHERE gc.gene_id = g.gene_id "
        "ORDER BY CASE gc.gnomad_version WHEN 'v4.1' THEN 1 WHEN 'v2.1.1' THEN 2 ELSE 3 END LIMIT 1)"
    )
    preferred_loeuf = (
        "(SELECT gc.loeuf FROM gene_constraints gc WHERE gc.gene_id = g.gene_id "
        "ORDER BY CASE gc.gnomad_version WHEN 'v4.1' THEN 1 WHEN 'v2.1.1' THEN 2 ELSE 3 END LIMIT 1)"
    )
    if constraint == 'essential':
        filters.append(f"{preferred_pli} > 0.9")
    elif constraint == 'constrained':
        filters.append(f"{preferred_loeuf} < 0.35")
    elif constraint == 'tolerant':
        # Require actual constraint data so unannotated / non-human genes are not labeled tolerant
        filters.append(f"{preferred_pli} IS NOT NULL AND {preferred_pli} < 0.5")

    if clinical == 'pathogenic':
        filters.append("EXISTS (SELECT 1 FROM clinvar_gene_summary cv WHERE cv.gene_id = g.gene_id AND cv.pathogenic_alleles > 0)")
    elif clinical == 'gwas':
        filters.append("EXISTS (SELECT 1 FROM gene_traits gt WHERE gt.gene_id = g.gene_id)")
    elif clinical == 'disease':
        filters.append("(EXISTS (SELECT 1 FROM clinvar_gene_summary cv WHERE cv.gene_id = g.gene_id AND cv.pathogenic_alleles > 0) OR EXISTS (SELECT 1 FROM gene_traits gt WHERE gt.gene_id = g.gene_id))")

    if gws_only:
        filters.append("EXISTS (SELECT 1 FROM gene_traits gt WHERE gt.gene_id = g.gene_id AND gt.p_value IS NOT NULL AND gt.p_value <= 5e-8)")

    if gene_type == 'protein-coding':
        filters.append("g.gene_type = 'protein-coding'")
    elif gene_type == 'pseudo':
        filters.append("g.gene_type LIKE '%pseudo%'")
    elif gene_type == 'ncRNA':
        filters.append("(g.gene_type LIKE '%RNA%' OR g.gene_type LIKE '%ncRNA%')")
    elif gene_type == 'other':
        filters.append("g.gene_type NOT IN ('protein-coding') AND g.gene_type NOT LIKE '%pseudo%' AND g.gene_type NOT LIKE '%RNA%'")

    if go_category == 'function':
        filters.append("EXISTS (SELECT 1 FROM gene_go_terms ggo WHERE ggo.gene_id = g.gene_id AND ggo.category = 'Function')")
    elif go_category == 'process':
        filters.append("EXISTS (SELECT 1 FROM gene_go_terms ggo WHERE ggo.gene_id = g.gene_id AND ggo.category = 'Process')")
    elif go_category == 'component':
        filters.append("EXISTS (SELECT 1 FROM gene_go_terms ggo WHERE ggo.gene_id = g.gene_id AND ggo.category = 'Component')")
    elif go_category == 'any':
        filters.append("EXISTS (SELECT 1 FROM gene_go_terms ggo WHERE ggo.gene_id = g.gene_id)")

    where_clause = "gene_fts MATCH ?"
    if filters:
        where_clause += " AND " + " AND ".join(filters)

    # Build cache key including DB mtime and all filter params to avoid stale/incorrect hits
    cache_key = f"search:{db_mtime()}:{query}:{species}:{chromosome}:{constraint}:{clinical}:{gene_type}:{go_category}:{page}:{per_page}"
    if gws_only:
        cache_key += ":gws"
    if pleiotropy_filter:
        cache_key += f":pl={pleiotropy_filter}"
    if sort_by and sort_by != 'relevance':
        cache_key += f":sort={sort_by}"
    cached = cache.get(cache_key)
    if cached is not None:
        return jsonify(cached)

    conn = get_db()
    cursor = conn.cursor()
    has_pleiotropy = cursor.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name='pleiotropy_scores'"
    ).fetchone() is not None
    if has_pleiotropy and pleiotropy_filter:
        if pleiotropy_filter == 'top100':
            filters.append("EXISTS (SELECT 1 FROM pleiotropy_scores ps WHERE ps.gene_id = g.gene_id AND ps.rank_multi_omic <= 100)")
        elif pleiotropy_filter == 'top1000':
            filters.append("EXISTS (SELECT 1 FROM pleiotropy_scores ps WHERE ps.gene_id = g.gene_id AND ps.rank_multi_omic <= 1000)")
        elif pleiotropy_filter == 'leads':
            filters.append("EXISTS (SELECT 1 FROM pleiotropy_scores ps WHERE ps.gene_id = g.gene_id AND ps.is_locus_lead = 1)")
        elif pleiotropy_filter == 'multidomain':
            filters.append("EXISTS (SELECT 1 FROM pleiotropy_scores ps WHERE ps.gene_id = g.gene_id AND ps.combined_domain_count >= 5)")
        where_clause = "gene_fts MATCH ? AND " + " AND ".join(filters)

    pleiotropy_join = "LEFT JOIN pleiotropy_scores ps ON ps.gene_id = g.gene_id" if has_pleiotropy else ""
    pleiotropy_cols = (
        "ps.multi_omic_npi, ps.rank_multi_omic, ps.combined_domain_count, ps.is_locus_lead, ps.locus_size"
        if has_pleiotropy
        else "NULL as multi_omic_npi, NULL as rank_multi_omic, NULL as combined_domain_count, NULL as is_locus_lead, NULL as locus_size"
    )
    order_sql = (
        "COALESCE(ps.multi_omic_npi, -1) DESC, rank"
        if (has_pleiotropy and sort_by == 'npi')
        else "rank"
    )

    total = 0
    try:
        # Count total matching rows
        count_sql = f'''SELECT COUNT(*) as total FROM gene_fts JOIN genes g ON gene_fts.gene_id = g.gene_id WHERE {where_clause}'''
        cursor.execute(count_sql, list(params))
        row = cursor.fetchone()
        total = row[0] if row else 0

        # Prefer gnomAD v4.1 canonical record, falling back to v2.1.1
        params_main = list(params) + [per_page, offset]
        cursor.execute(f'''
            SELECT g.gene_id, g.tax_id, g.symbol, g.name, g.chromosome,
                   g.map_location, g.description, g.gene_type,
                   s.common_name as species_name,
                   snippet(gene_fts, 1, '<mark>', '</mark>', '...', 32) as matched_text,
                   (SELECT COUNT(*) FROM gene_traits gt WHERE gt.gene_id = g.gene_id) as trait_count,
                   (SELECT gc.pli FROM gene_constraints gc WHERE gc.gene_id = g.gene_id
                    ORDER BY CASE gc.gnomad_version WHEN 'v4.1' THEN 1 WHEN 'v2.1.1' THEN 2 ELSE 3 END LIMIT 1) as pli,
                   (SELECT gc.loeuf FROM gene_constraints gc WHERE gc.gene_id = g.gene_id
                    ORDER BY CASE gc.gnomad_version WHEN 'v4.1' THEN 1 WHEN 'v2.1.1' THEN 2 ELSE 3 END LIMIT 1) as loeuf,
                   (EXISTS (SELECT 1 FROM gene_summaries gs WHERE gs.gene_id = g.gene_id)) as has_summary,
                   (EXISTS (SELECT 1 FROM gene_traits gt WHERE gt.gene_id = g.gene_id)) as has_gwas,
                   (SELECT MAX(pathogenic_alleles) FROM clinvar_gene_summary cv WHERE cv.gene_id = g.gene_id) as clinvar_pathogenic,
                   {pleiotropy_cols}
            FROM gene_fts
            JOIN genes g ON gene_fts.gene_id = g.gene_id
            JOIN species s ON g.tax_id = s.tax_id
            {pleiotropy_join}
            WHERE {where_clause}
            ORDER BY {order_sql}
            LIMIT ? OFFSET ?
        ''', params_main)

        results = [dict(row) for row in cursor.fetchall()]
    except sqlite3.OperationalError:
        # Fallback to LIKE search honoring active filters and computing total
        fb_filters = ['(g.symbol LIKE ? OR g.name LIKE ? OR g.description LIKE ?)'] + filters
        fb_params = [f'%{query}%', f'%{query}%', f'%{query}%'] + params[1:]
        fb_where = ' AND '.join(fb_filters)
        total = cursor.execute(f'SELECT COUNT(*) FROM genes g WHERE {fb_where}', fb_params).fetchone()[0]
        cursor.execute(f'''
            SELECT g.gene_id, g.tax_id, g.symbol, g.name, g.chromosome,
                   g.map_location, g.description, g.gene_type,
                   s.common_name as species_name,
                   NULL as matched_text,
                   (SELECT COUNT(*) FROM gene_traits gt WHERE gt.gene_id = g.gene_id) as trait_count,
                   (SELECT gc.pli FROM gene_constraints gc WHERE gc.gene_id = g.gene_id
                    ORDER BY CASE gc.gnomad_version WHEN 'v4.1' THEN 1 WHEN 'v2.1.1' THEN 2 ELSE 3 END LIMIT 1) as pli,
                   (SELECT gc.loeuf FROM gene_constraints gc WHERE gc.gene_id = g.gene_id
                    ORDER BY CASE gc.gnomad_version WHEN 'v4.1' THEN 1 WHEN 'v2.1.1' THEN 2 ELSE 3 END LIMIT 1) as loeuf,
                   (EXISTS (SELECT 1 FROM gene_summaries gs WHERE gs.gene_id = g.gene_id)) as has_summary,
                   (EXISTS (SELECT 1 FROM gene_traits gt WHERE gt.gene_id = g.gene_id)) as has_gwas,
                   (SELECT MAX(pathogenic_alleles) FROM clinvar_gene_summary cv WHERE cv.gene_id = g.gene_id) as clinvar_pathogenic,
                   {pleiotropy_cols}
            FROM genes g
            JOIN species s ON g.tax_id = s.tax_id
            {pleiotropy_join}
            WHERE {fb_where}
            LIMIT ? OFFSET ?
        ''', fb_params + [per_page, offset])
        results = [dict(row) for row in cursor.fetchall()]
    finally:
        conn.close()

    payload = {'results': results, 'query': query, 'page': page, 'per_page': per_page, 'total': total}
    try:
        cache.set(cache_key, payload, timeout=app.config.get('CACHE_DEFAULT_TIMEOUT', 300))
    except Exception:
        # If cache fails for any reason, continue silently
        pass

    return jsonify(payload)


@app.route('/gene/<int:gene_id>')
def gene_detail(gene_id):
    """Get detailed info for a specific gene."""
    conn = get_db()
    try:
        cursor = conn.cursor()

        cursor.execute('''
            SELECT g.*, s.common_name as species_name, s.name as species_scientific
            FROM genes g
            JOIN species s ON g.tax_id = s.tax_id
            WHERE g.gene_id = ?
        ''', (gene_id,))
        gene = cursor.fetchone()

        if not gene:
            return jsonify({'error': 'Gene not found'}), 404

        cursor.execute('SELECT synonym FROM gene_synonyms WHERE gene_id = ?', (gene_id,))
        synonyms = [row['synonym'] for row in cursor.fetchall()]

        cursor.execute('SELECT summary, source FROM gene_summaries WHERE gene_id = ?', (gene_id,))
        summary_row = cursor.fetchone()
        functional_summary = {
            'text': summary_row['summary'],
            'source': summary_row['source']
        } if summary_row else None

        trait_cols = {r[1] for r in cursor.execute('PRAGMA table_info(gene_traits)').fetchall()}
        beta_expr = 'beta_coefficient' if 'beta_coefficient' in trait_cols else 'NULL AS beta_coefficient'
        gws_expr = 'is_gws' if 'is_gws' in trait_cols else 'CASE WHEN p_value <= 5e-8 THEN 1 ELSE 0 END AS is_gws'
        cursor.execute(f'''
            SELECT reported_trait, p_value, snp_id, risk_allele, odds_ratio, {beta_expr}, {gws_expr}, pubmed_id
            FROM gene_traits
            WHERE gene_id = ?
            ORDER BY p_value ASC
            LIMIT 20
        ''', (gene_id,))
        traits = [dict(row) for row in cursor.fetchall()]

        cursor.execute('SELECT COUNT(*) as cnt FROM gene_traits WHERE gene_id = ?', (gene_id,))
        trait_count = cursor.fetchone()['cnt']

        gc_cols = {r[1] for r in cursor.execute('PRAGMA table_info(gene_constraints)').fetchall()}
        mane_expr = 'is_mane_select' if 'is_mane_select' in gc_cols else '0 AS is_mane_select'
        canon_expr = 'is_canonical' if 'is_canonical' in gc_cols else '0 AS is_canonical'
        cursor.execute(f'''
            SELECT pli, loeuf, oe_lof, oe_mis, mis_z, gnomad_version, transcript,
                   {mane_expr}, {canon_expr}
            FROM gene_constraints
            WHERE gene_id = ?
            ORDER BY
                CASE gnomad_version
                    WHEN 'v4.1' THEN 1
                    WHEN 'v2.1.1' THEN 2
                    ELSE 3
                END
            LIMIT 1
        ''', (gene_id,))
        constraint_row = cursor.fetchone()
        constraint = dict(constraint_row) if constraint_row else None

        cursor.execute('''
            SELECT pathogenic_alleles, uncertain_alleles, conflicting_alleles,
                   total_alleles, gene_mim_number
            FROM clinvar_gene_summary
            WHERE gene_id = ?
        ''', (gene_id,))
        clinvar_summary_row = cursor.fetchone()
        clinvar_summary = dict(clinvar_summary_row) if clinvar_summary_row else None

        cv_cols = {r[1] for r in cursor.execute('PRAGMA table_info(clinvar_variants)').fetchall()}
        asm_filter = "AND (assembly = 'GRCh38' OR assembly IS NULL)" if 'assembly' in cv_cols else ''
        cursor.execute(f'''
            SELECT allele_id, variant_name, variant_type, clinical_significance,
                   review_status, phenotype_list, chromosome, start_pos, rs_id
            FROM clinvar_variants
            WHERE gene_id = ? {asm_filter}
            ORDER BY
                CASE review_status
                    WHEN 'practice guideline' THEN 1
                    WHEN 'reviewed by expert panel' THEN 2
                    WHEN 'criteria provided, multiple submitters, no conflicts' THEN 3
                    WHEN 'criteria provided, single submitter' THEN 4
                    ELSE 5
                END,
                clinical_significance
            LIMIT 20
        ''', (gene_id,))
        clinvar_variants = [dict(row) for row in cursor.fetchall()]

        go_by_category = {'Function': [], 'Process': [], 'Component': []}
        has_go = cursor.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='gene_go_terms'"
        ).fetchone()
        if has_go:
            cursor.execute('''
                SELECT go_id, go_term, category
                FROM gene_go_terms
                WHERE gene_id = ?
                ORDER BY category, go_term
            ''', (gene_id,))
            for term in cursor.fetchall():
                cat = term['category']
                if cat in go_by_category:
                    go_by_category[cat].append({
                        'go_id': term['go_id'],
                        'go_term': term['go_term']
                    })

        pleiotropy = None
        has_pl = cursor.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='pleiotropy_scores'"
        ).fetchone()
        if has_pl:
            pl_row = cursor.execute('SELECT * FROM pleiotropy_scores WHERE gene_id = ?', (gene_id,)).fetchone()
            if pl_row:
                pleiotropy = dict(pl_row)
                if pleiotropy.get('locus_id'):
                    nbr_rows = cursor.execute('''
                        SELECT gene_id, symbol, multi_omic_npi, rank_multi_omic, is_locus_lead
                        FROM pleiotropy_scores
                        WHERE locus_id = ? AND gene_id != ?
                        ORDER BY multi_omic_npi DESC
                        LIMIT 12
                    ''', (pleiotropy['locus_id'], gene_id)).fetchall()
                    pleiotropy['locus_neighbors'] = [dict(r) for r in nbr_rows]
                else:
                    pleiotropy['locus_neighbors'] = []
    finally:
        conn.close()

    result = dict(gene)
    result['synonyms'] = synonyms
    result['functional_summary'] = functional_summary
    result['traits'] = traits
    result['trait_count'] = trait_count
    result['constraint'] = constraint
    result['clinvar_summary'] = clinvar_summary
    result['clinvar_variants'] = clinvar_variants
    result['go_terms'] = go_by_category
    result['pleiotropy'] = pleiotropy
    return jsonify(result)


@app.route('/species')
def list_species():
    """Get list of all species in the database."""
    conn = get_db()
    cursor = conn.cursor()
    
    cursor.execute('''
        SELECT tax_id, name, common_name, gene_count
        FROM species
        WHERE gene_count > 0
        ORDER BY gene_count DESC
    ''')
    
    species = [dict(row) for row in cursor.fetchall()]
    conn.close()
    
    return jsonify({'species': species})


@app.route('/chromosome/<chrom>')
def chromosome_genes(chrom):
    """Get all genes on a specific chromosome for a species."""
    tax_id = request.args.get('species', 9606, type=int)  # Default to human
    
    conn = get_db()
    cursor = conn.cursor()
    
    cursor.execute('''
        SELECT gene_id, symbol, name, map_location, description, gene_type
        FROM genes
        WHERE chromosome = ? AND tax_id = ?
        ORDER BY map_location
    ''', (chrom, tax_id))
    
    genes = [dict(row) for row in cursor.fetchall()]
    conn.close()
    
    return jsonify({'chromosome': chrom, 'genes': genes, 'tax_id': tax_id})


@app.route('/chromosomes')
def list_chromosomes():
    """Get list of all chromosomes for a species with gene counts."""
    tax_id = request.args.get('species', 9606, type=int)  # Default to human
    
    conn = get_db()
    cursor = conn.cursor()
    
    cursor.execute('''
        SELECT chromosome, COUNT(*) as gene_count
        FROM genes
        WHERE tax_id = ? AND chromosome IS NOT NULL AND chromosome != ''
        GROUP BY chromosome
        ORDER BY 
            CASE 
                WHEN chromosome GLOB '[0-9]*' THEN CAST(chromosome AS INTEGER)
                WHEN chromosome = 'X' THEN 23
                WHEN chromosome = 'Y' THEN 24
                WHEN chromosome = 'MT' THEN 25
                ELSE 26
            END
    ''', (tax_id,))
    
    chromosomes = [dict(row) for row in cursor.fetchall()]
    conn.close()
    
    return jsonify({'chromosomes': chromosomes, 'tax_id': tax_id})


@app.route('/chromosome/<chrom>/region')
def chromosome_region(chrom):
    """Get genes in a specific cytogenetic region (e.g., p22 or 1p22)."""
    tax_id = request.args.get('species', 9606, type=int)
    region = request.args.get('region', '').strip()

    conn = get_db()
    try:
        cursor = conn.cursor()
        if region:
            prefix = region if region.startswith(chrom) else f'{chrom}{region}'
            cursor.execute('''
                SELECT gene_id, symbol, name, map_location, description, gene_type
                FROM genes
                WHERE chromosome = ? AND tax_id = ? AND map_location LIKE ?
                ORDER BY map_location
                LIMIT 500
            ''', (chrom, tax_id, f'{prefix}%'))
        else:
            cursor.execute('''
                SELECT gene_id, symbol, name, map_location, description, gene_type
                FROM genes
                WHERE chromosome = ? AND tax_id = ?
                ORDER BY map_location
                LIMIT 500
            ''', (chrom, tax_id))

        genes = [dict(row) for row in cursor.fetchall()]
    finally:
        conn.close()

    return jsonify({'chromosome': chrom, 'region': region, 'genes': genes, 'tax_id': tax_id})


@app.route('/pleiotropy/top')
def top_pleiotropy_hubs():
    """Return top Multi-Omic NPI genes (optionally restricted to independent locus leads)."""
    try:
        limit = min(max(int(request.args.get('limit', 25)), 1), 100)
    except ValueError:
        return jsonify({'error': 'Invalid limit parameter'}), 400
    leads_only = request.args.get('leads_only', '1').strip().lower() not in ('0', 'false', 'no')

    conn = get_db()
    try:
        cursor = conn.cursor()
        has_pl = cursor.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='pleiotropy_scores'"
        ).fetchone()
        if not has_pl:
            return jsonify({'results': [], 'total': 0})

        lead_where = "WHERE ps.is_locus_lead = 1" if leads_only else ""
        rows = cursor.execute(f'''
            SELECT g.gene_id, g.tax_id, g.symbol, g.name, g.chromosome,
                   g.map_location, g.description, g.gene_type,
                   s.common_name as species_name,
                   ps.total_efo_traits as trait_count,
                   (SELECT gc.pli FROM gene_constraints gc WHERE gc.gene_id = g.gene_id
                    ORDER BY CASE gc.gnomad_version WHEN 'v4.1' THEN 1 WHEN 'v2.1.1' THEN 2 ELSE 3 END LIMIT 1) as pli,
                   (SELECT gc.loeuf FROM gene_constraints gc WHERE gc.gene_id = g.gene_id
                    ORDER BY CASE gc.gnomad_version WHEN 'v4.1' THEN 1 WHEN 'v2.1.1' THEN 2 ELSE 3 END LIMIT 1) as loeuf,
                   (EXISTS (SELECT 1 FROM gene_summaries gs WHERE gs.gene_id = g.gene_id)) as has_summary,
                   1 as has_gwas,
                   (SELECT MAX(pathogenic_alleles) FROM clinvar_gene_summary cv WHERE cv.gene_id = g.gene_id) as clinvar_pathogenic,
                   ps.multi_omic_npi, ps.rank_multi_omic, ps.combined_domain_count,
                   ps.is_locus_lead, ps.locus_size, ps.clinvar_distinct_conditions
            FROM pleiotropy_scores ps
            JOIN genes g ON ps.gene_id = g.gene_id
            JOIN species s ON g.tax_id = s.tax_id
            {lead_where}
            ORDER BY ps.multi_omic_npi DESC
            LIMIT ?
        ''', (limit,)).fetchall()
        results = [dict(r) for r in rows]
    finally:
        conn.close()

    return jsonify({'results': results, 'total': len(results), 'leads_only': leads_only})


@app.route('/metadata')
def dataset_metadata():
    """Return provenance metadata for imported datasets when available."""
    conn = get_db()
    try:
        cursor = conn.cursor()
        has_table = cursor.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='data_metadata'"
        ).fetchone()
        if not has_table:
            return jsonify({'datasets': []})
        rows = cursor.execute(
            'SELECT dataset, source_file, source_version, row_count, sha256, imported_at, notes '
            'FROM data_metadata ORDER BY dataset'
        ).fetchall()
        datasets = [dict(row) for row in rows]
    finally:
        conn.close()
    return jsonify({'datasets': datasets})


@app.route('/_admin/clear_cache', methods=['POST'])
def admin_clear_cache():
    """Clear the application cache. If ADMIN_CLEAR_TOKEN is set, require the same token in the header 'X-Admin-Token' or form field 'token'."""
    token = os.environ.get('ADMIN_CLEAR_TOKEN')
    if token:
        provided = request.headers.get('X-Admin-Token') or request.form.get('token')
        if provided != token:
            return jsonify({'error': 'Unauthorized'}), 401
    try:
        cache.clear()
    except Exception:
        pass
    return jsonify({'status': 'ok'})


if __name__ == '__main__':
    debug = os.environ.get('FLASK_DEBUG', '').lower() in ('1', 'true', 'yes')
    port = int(os.environ.get('PORT', '5000'))
    app.run(debug=debug, port=port)
