import os
import sqlite3
import numpy as np
import pandas as pd

from research.paths import DB_PATH, RESULTS_DIR
from research.scoring_metric import load_canonical_constraints


def calculate_npi(df, domain_w, trait_w, constraint_w, trait_col='total_raw_traits',
                  transform='log1p', constraint_col='pli_imputed'):
    if transform == 'log1p':
        trait_val = np.log1p(df[trait_col])
    elif transform == 'sqrt':
        trait_val = np.sqrt(df[trait_col])
    else:
        trait_val = df[trait_col]

    max_domains = 8.0
    max_trait_val = trait_val.max()
    domain_score = (df['unique_domain_count'] / max_domains) * domain_w
    trait_score = (trait_val / max_trait_val) * trait_w if max_trait_val > 0 else 0.0
    constraint_score = df[constraint_col] * constraint_w
    return domain_score + trait_score + constraint_score


def run_sensitivity_analysis():
    print("Running Sensitivity & Baseline Analysis on NPI...")

    semantic_csv = os.path.join(RESULTS_DIR, 'semantic_pleiotropy_hubs.csv')
    if not os.path.exists(semantic_csv):
        print(f"Error: {semantic_csv} not found.")
        return

    df_hubs = pd.read_csv(semantic_csv)
    conn = sqlite3.connect(DB_PATH)
    df_constraints = load_canonical_constraints(conn)
    conn.close()

    if 'gene_id' in df_hubs.columns:
        df = pd.merge(df_hubs, df_constraints[['gene_id', 'pli', 'loeuf']], on='gene_id', how='left')
        assert df['gene_id'].is_unique, "Sensitivity merge must keep 1 row per gene_id"
    else:
        df_c_sym = df_constraints.drop_duplicates(subset=['gene_symbol'], keep='first')
        df = pd.merge(df_hubs, df_c_sym[['gene_symbol', 'pli', 'loeuf']],
                      left_on='symbol', right_on='gene_symbol', how='left')

    df['pli_imputed'] = df['pli'].fillna(df['pli'].median())
    df['loeuf_constraint'] = (1.0 - np.clip(df['loeuf'], 0.0, 2.0) / 2.0)
    df['loeuf_imputed'] = df['loeuf_constraint'].fillna(df['loeuf_constraint'].median())
    trait_col = 'total_efo_traits' if 'total_efo_traits' in df.columns else 'total_raw_traits'

    scenarios = {
        'Base': calculate_npi(df, 50, 25, 25, trait_col, 'log1p', 'pli_imputed'),
        'D70': calculate_npi(df, 70, 15, 15, trait_col, 'log1p', 'pli_imputed'),
        'D30': calculate_npi(df, 30, 35, 35, trait_col, 'log1p', 'pli_imputed'),
        'Sqrt': calculate_npi(df, 50, 25, 25, trait_col, 'sqrt', 'pli_imputed'),
        'NoScale': calculate_npi(df, 50, 25, 25, trait_col, 'none', 'pli_imputed'),
        'LOEUF': calculate_npi(df, 50, 25, 25, trait_col, 'log1p', 'loeuf_imputed'),
        'RawOnly': df['total_raw_traits'],
        'Domains': df['unique_domain_count'],
    }

    for name, series in scenarios.items():
        df[f'rank_{name}'] = series.rank(ascending=False, method='min')

    novel_targets = ['FADS2', 'JMJD1C', 'CELSR2']
    benchmarks = ['APOE', 'ABO', 'TCF7L2', 'SH2B3']
    all_targets = novel_targets + benchmarks

    def fmt_rank(val):
        return 'N/A' if val is None or pd.isna(val) else str(int(val))

    col_names = list(scenarios.keys())
    header = f"{'Role':<12} | {'Gene':<8} | " + ' | '.join(f"{c:>7}" for c in col_names)
    print(f"\nUnique genes evaluated: {len(df):,} (trait metric: {trait_col})")
    print(header)
    print('-' * len(header))
    for role, group in [('Novel', novel_targets), ('Benchmark', benchmarks)]:
        for target in group:
            row = df[df['symbol'] == target]
            vals = [fmt_rank(row[f'rank_{c}'].iloc[0]) if not row.empty else 'N/A' for c in col_names]
            print(f"{role:<12} | {target:<8} | " + ' | '.join(f"{v:>7}" for v in vals))
        print('-' * len(header))

    # Spearman rank correlation matrix across weighting schemes
    rank_cols = [f'rank_{c}' for c in col_names]
    corr = df[rank_cols].corr(method='spearman')
    print("\n--- Spearman Rank Correlation vs Base NPI ---")
    for c in col_names[1:]:
        print(f"  Base vs {c:<8}: rho = {corr.loc['rank_Base', f'rank_{c}']:.4f}")


if __name__ == "__main__":
    run_sensitivity_analysis()
