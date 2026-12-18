import math
import os
import re
import sqlite3

from research.paths import DB_PATH, RESULTS_DIR

# Medical domain keyword rules (compiled with word boundaries to avoid substring collisions
# such as 'hip' matching 'relationship' / 'hippocampus', or 'hair' matching 'wheelchair').
DOMAIN_KEYWORDS = {
    'Cardiovascular': [
        'blood pressure', 'heart', 'cardiac', 'stroke', 'artery', 'arterial',
        'myocardial', 'atherosclerosis', 'qt interval', 'ventricular', 'atrial',
        'coronary', 'hypertension', 'arrhythmia',
    ],
    'Metabolic_and_Lipid': [
        'cholesterol', 'triglyceride', 'lipid', 'obesity', 'bmi', 'body mass index',
        'diabetes', 'insulin', 'glucose', 'metabolic', 'adipose', 'hdl', 'ldl', 'hba1c',
        'glycemic', 'lipoprotein',
    ],
    'Neurological_and_Psychiatric': [
        'schizophrenia', 'alzheimer', 'depression', 'depressive', 'cognitive',
        'intelligence', 'brain', 'neurological', 'neurodegenerative', 'neuroticism',
        'parkinson', 'bipolar', 'autism', 'sleep', 'insomnia', 'epilepsy', 'anxiety',
        'migraine', 'dementia',
    ],
    'Immune_and_Autoimmune': [
        'asthma', 'arthritis', 'lupus', 'crohn', 'celiac', 'immune', 'allergy',
        'allergic', 'multiple sclerosis', 'psoriasis', 'ibd', 'inflammatory bowel',
        'colitis', 'eosinophil', 'neutrophil', 'lymphocyte', 'white blood cell',
        'leukocyte', 'autoimmune', 'immunoglobulin',
    ],
    'Cancer_and_Neoplasm': [
        'cancer', 'carcinoma', 'melanoma', 'leukemia', 'lymphoma', 'neoplasm',
        'tumor', 'tumour', 'sarcoma', 'adenoma', 'glioma', 'myeloma', 'malignancy',
    ],
    'Hematological': [
        'erythrocyte', 'hemoglobin', 'haemoglobin', 'platelet', 'blood count',
        'corpuscular', 'hematocrit', 'red blood cell', 'mchc', 'reticulocyte',
        'anemia', 'thrombocyte',
    ],
    'Anthropometric_and_Skeletal': [
        'height', 'birth weight', 'body weight', 'waist', 'hip circumference',
        'waist-hip', 'waist-to-hip', 'bone mineral', 'osteoporosis', 'fracture',
        'balding', 'freckles', 'hair color', 'hair colour', 'pigmentation',
        'heel bone', 'skeletal',
    ],
    'Hepatic_and_Renal': [
        'glomerular', 'creatinine', 'kidney', 'liver', 'bilirubin', 'urinary',
        'egfr', 'cirrhosis', 'hepatic', 'renal', 'alanine aminotransferase',
        'aspartate aminotransferase', 'albuminuria',
    ],
}

DOMAIN_PATTERNS = {
    domain: re.compile(
        r'\b(?:' + '|'.join(re.escape(kw) for kw in keywords) + r')\b',
        re.IGNORECASE,
    )
    for domain, keywords in DOMAIN_KEYWORDS.items()
}


def categorize_trait(trait_name):
    """Assign a trait to one or more medical domains using word-boundary regex."""
    if trait_name is None or (isinstance(trait_name, float) and math.isnan(trait_name)):
        return 'Uncategorized'
    text = str(trait_name).strip()
    if not text:
        return 'Uncategorized'

    matched = sorted(domain for domain, pat in DOMAIN_PATTERNS.items() if pat.search(text))
    return ','.join(matched) if matched else 'Other'


def run_semantic_clustering(gws_only=True):
    import pandas as pd

    print("Connecting to database...")
    if not os.path.exists(DB_PATH):
        print(f"Error: Database not found at {DB_PATH}")
        return

    conn = sqlite3.connect(DB_PATH)
    cols = {r[1] for r in conn.execute("PRAGMA table_info(gene_traits)").fetchall()}
    where_clause = "WHERE g.tax_id = 9606"
    if gws_only:
        if 'is_gws' in cols:
            where_clause += " AND gt.is_gws = 1"
        else:
            where_clause += " AND gt.p_value IS NOT NULL AND gt.p_value <= 5e-8"

    query = f"""
    SELECT
        g.gene_id,
        g.symbol,
        gt.reported_trait,
        gt.efo_trait
    FROM genes g
    JOIN gene_traits gt ON g.gene_id = gt.gene_id
    {where_clause}
    """
    print(f"Extracting human GWAS associations (gws_only={gws_only})...")
    df = pd.read_sql_query(query, conn)
    conn.close()

    if df.empty:
        print("No genes found with qualifying associations.")
        return

    print(f"Loaded {len(df):,} associations across {df['gene_id'].nunique():,} unique human genes.")
    df['combined_trait'] = (
        df['reported_trait'].fillna('').astype(str) + ' ' + df['efo_trait'].fillna('').astype(str)
    )
    df['domains'] = df['combined_trait'].apply(categorize_trait)

    # Explode multi-domain traits; exclude Other/Uncategorized from domain breadth
    df_domains = df.assign(domain=df['domains'].str.split(',')).explode('domain')
    df_domains = df_domains[~df_domains['domain'].isin(['Other', 'Uncategorized'])]

    if df_domains.empty:
        print("No traits matched the categorization keywords.")
        return

    domain_counts = df_domains.groupby(['gene_id', 'symbol'])['domain'].nunique().reset_index()
    domain_counts.columns = ['gene_id', 'symbol', 'unique_domain_count']

    domain_lists = df_domains.groupby(['gene_id', 'symbol'])['domain'].unique().reset_index()
    domain_lists['domain_list'] = domain_lists['domain'].apply(lambda x: ', '.join(sorted(x)))

    raw_trait_counts = df.groupby(['gene_id', 'symbol'])['reported_trait'].nunique().reset_index()
    raw_trait_counts.columns = ['gene_id', 'symbol', 'total_raw_traits']

    efo_trait_counts = df.groupby(['gene_id', 'symbol'])['efo_trait'].nunique().reset_index()
    efo_trait_counts.columns = ['gene_id', 'symbol', 'total_efo_traits']

    final_df = (
        domain_counts
        .merge(domain_lists[['gene_id', 'symbol', 'domain_list']], on=['gene_id', 'symbol'])
        .merge(raw_trait_counts, on=['gene_id', 'symbol'])
        .merge(efo_trait_counts, on=['gene_id', 'symbol'])
    )
    assert final_df['gene_id'].is_unique, "Expected exactly one row per gene_id"

    final_df = final_df.sort_values(
        by=['unique_domain_count', 'total_efo_traits', 'total_raw_traits'],
        ascending=[False, False, False],
    )

    os.makedirs(RESULTS_DIR, exist_ok=True)
    csv_path = os.path.join(RESULTS_DIR, 'semantic_pleiotropy_hubs.csv')
    final_df.to_csv(csv_path, index=False)

    print(f"\nExported {len(final_df):,} unique human genes to {csv_path}\n")
    print("--- Top 15 Cross-Domain Pleiotropic Hubs ---")
    for _, row in final_df.head(15).iterrows():
        print(
            f"  {row['symbol']:<12} Domains: {row['unique_domain_count']}/8 | "
            f"EFO: {row['total_efo_traits']:>4} | Raw: {row['total_raw_traits']:>4} | {row['domain_list']}"
        )


if __name__ == '__main__':
    run_semantic_clustering()
