from pathlib import Path

import pytest

from etl.paths import DATABASE as ETL_DATABASE, ROOT_DIR as ETL_ROOT
from research.paths import DB_PATH, RESULTS_DIR

ROOT_DIR = Path(__file__).resolve().parents[1]


def test_research_and_etl_paths_resolve_from_repository_root():
    assert Path(DB_PATH) == ROOT_DIR / 'data' / 'genome.db'
    assert Path(RESULTS_DIR) == ROOT_DIR / 'results'
    assert Path(ETL_ROOT) == ROOT_DIR
    assert Path(ETL_DATABASE).name in ('genome.db', 'sample.db')


def test_semantic_clustering_word_boundaries():
    from research.semantic_clustering import categorize_trait

    assert categorize_trait('hippocampus volume') == 'Other'
    assert categorize_trait('relationship satisfaction') == 'Other'
    assert categorize_trait('wheelchair use') == 'Other'
    assert categorize_trait('coronary artery disease') == 'Cardiovascular'
    assert 'Metabolic_and_Lipid' in categorize_trait('LDL cholesterol measurement')
    assert 'Anthropometric_and_Skeletal' in categorize_trait('waist-to-hip ratio')
    assert categorize_trait(None) == 'Uncategorized'
    assert categorize_trait(float('nan')) == 'Uncategorized'


def test_gwas_effect_size_separation_and_gene_splitting():
    from etl.import_gwas import parse_effect_size, split_gene_symbols

    or_val, beta_val = parse_effect_size('1.33', '[1.22-1.45]')
    assert or_val == pytest.approx(1.33) and beta_val is None

    or_val, beta_val = parse_effect_size('0.92', '[0.54-1.31] unit decrease')
    assert or_val is None and beta_val == pytest.approx(-0.92)

    or_val, beta_val = parse_effect_size('1.15', '[0.67-1.65] unit increase')
    assert or_val is None and beta_val == pytest.approx(1.15)

    assert split_gene_symbols('GENE1, GENE2 - GENE3; GENE4 x GENE5') == [
        'GENE1', 'GENE2', 'GENE3', 'GENE4', 'GENE5'
    ]


def test_locus_collapsing_groups_nearby_and_band_genes():
    from research.locus_collapsing import assign_loci_records

    records = [
        {'gene_id': 1, 'symbol': 'FADS1', 'chrom': '11', 'pos': 61_800_000, 'map_location': '11q12.2', 'Pleiotropy_Index': 98.0},
        {'gene_id': 2, 'symbol': 'FADS2', 'chrom': '11', 'pos': 61_850_000, 'map_location': '11q12.2', 'Pleiotropy_Index': 99.0},
        {'gene_id': 3, 'symbol': 'MID', 'chrom': '11', 'pos': 62_300_000, 'map_location': '11q12.3', 'Pleiotropy_Index': 85.0},
        {'gene_id': 4, 'symbol': 'CHAINED', 'chrom': '11', 'pos': 62_700_000, 'map_location': '11q13.1', 'Pleiotropy_Index': 80.0},
        {'gene_id': 5, 'symbol': 'PCDHA2', 'chrom': '5', 'pos': None, 'map_location': '5q31.3', 'Pleiotropy_Index': 50.0},
        {'gene_id': 6, 'symbol': 'PCDHA3', 'chrom': '5', 'pos': None, 'map_location': '5q31.3', 'Pleiotropy_Index': 55.0},
    ]
    out = assign_loci_records(records, window_bp=500_000)
    by_sym = {r['symbol']: r for r in out}

    assert by_sym['FADS1']['locus_id'] == by_sym['FADS2']['locus_id']
    assert by_sym['MID']['locus_id'] == by_sym['FADS2']['locus_id']
    assert by_sym['FADS2']['is_locus_lead'] is True
    assert by_sym['FADS1']['is_locus_lead'] is False
    assert by_sym['FADS2']['locus_size'] == 3
    assert by_sym['CHAINED']['locus_id'] != by_sym['FADS2']['locus_id']
    assert by_sym['CHAINED']['is_locus_lead'] is True

    assert by_sym['PCDHA2']['locus_id'] == by_sym['PCDHA3']['locus_id'] == 'band:5q31.3'
    assert by_sym['PCDHA3']['is_locus_lead'] is True
    assert by_sym['PCDHA2']['is_locus_lead'] is False


def test_parse_clinvar_phenotypes_strips_boilerplate_and_splits():
    from research.clinvar_integration import parse_clinvar_phenotypes

    raw = 'Cranioectodermal dysplasia 2|Short-rib thoracic dysplasia 7;Cranioectodermal dysplasia 2|not provided|Incidental Discovery|Inborn genetic diseases'
    parsed = parse_clinvar_phenotypes(raw)
    assert parsed == {'cranioectodermal dysplasia 2', 'short-rib thoracic dysplasia 7'}
    assert parse_clinvar_phenotypes(None) == set()
    assert parse_clinvar_phenotypes('not provided|not specified|-') == set()


def test_vus_cohort_classifier_and_priority():
    from research.vus_bottleneck import classify_vus_cohort, compute_vus_priority

    assert classify_vus_cohort(1.0, 0.18, 1, 200, 300) == 'vus_bottleneck'
    assert classify_vus_cohort(1.0, 0.18, 1, 200, 1000) == 'other'  # low vus_ratio (0.20)
    assert classify_vus_cohort(1.0, 0.18, 25, 200, 300) == 'constrained_established'
    assert classify_vus_cohort(0.01, 1.1, 0, 200, 300) == 'tolerant_high_vus'
    assert classify_vus_cohort(None, 0.2, 0, 200, 300) == 'unclassified'

    high = compute_vus_priority(0.15, 0.85, 1000, True, True)
    low = compute_vus_priority(0.85, 0.15, 10, False, False)
    assert high > low


def test_efo_dag_traversal_maps_ancestors():
    from research.efo_mapping import build_domains_for_term

    parents = {
        'MONDO:T2D': {'MONDO:DIABETES'},
        'MONDO:DIABETES': {'MONDO:0005066'},  # metabolic disease root
        'MONDO:0005066': set(),
        'UNMAPPED:1': {'UNMAPPED:2'},
    }
    memo = {}
    assert 'Metabolic_and_Lipid' in build_domains_for_term('MONDO:T2D', parents, memo)
    assert build_domains_for_term('UNMAPPED:1', parents, memo) == frozenset()
