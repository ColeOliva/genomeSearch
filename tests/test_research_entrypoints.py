import runpy
import sys
from pathlib import Path
from types import ModuleType

import pytest

from research.paths import DB_PATH, RESULTS_DIR

ROOT_DIR = Path(__file__).resolve().parents[1]

ENTRYPOINTS = [
    ('bridge_go_enrichment.py', 'bridge_go_enrichment', 'get_bridge_enrichment'),
    ('domain_bridge_analysis.py', 'domain_bridge_analysis', 'analyze_domain_bridges'),
    ('find_pleiotropic_hubs.py', 'find_pleiotropic_hubs', 'find_pleiotropic_genes'),
    ('go_enrichment.py', 'go_enrichment', 'run_enrichment'),
    ('mechanism_analysis.py', 'mechanism_analysis', 'run_mechanism_analysis'),
    ('scoring_metric.py', 'scoring_metric', 'build_pleiotropy_index'),
    ('semantic_clustering.py', 'semantic_clustering', 'run_semantic_clustering'),
    ('sensitivity_analysis.py', 'sensitivity_analysis', 'run_sensitivity_analysis'),
]


@pytest.mark.parametrize('script, module_name, function_name', ENTRYPOINTS)
def test_legacy_entrypoint_calls_research_module(monkeypatch, script, module_name, function_name):
    calls = []
    implementation = ModuleType(f'research.{module_name}')
    setattr(implementation, function_name, lambda: calls.append(function_name))
    monkeypatch.setitem(sys.modules, f'research.{module_name}', implementation)

    runpy.run_path(str(ROOT_DIR / script), run_name='__main__')

    assert calls == [function_name]


def test_research_paths_resolve_from_repository_root():
    assert Path(DB_PATH) == ROOT_DIR / 'data' / 'genome.db'
    assert Path(RESULTS_DIR) == ROOT_DIR / 'results'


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
    from import_gwas import parse_effect_size, split_gene_symbols

    or_val, beta_val = parse_effect_size('1.33', '[1.22-1.45]')
    assert or_val == pytest.approx(1.33) and beta_val is None

    or_val, beta_val = parse_effect_size('0.92', '[0.54-1.31] unit decrease')
    assert or_val is None and beta_val == pytest.approx(-0.92)

    or_val, beta_val = parse_effect_size('1.15', '[0.67-1.65] unit increase')
    assert or_val is None and beta_val == pytest.approx(1.15)

    assert split_gene_symbols('GENE1, GENE2 - GENE3; GENE4 x GENE5') == [
        'GENE1', 'GENE2', 'GENE3', 'GENE4', 'GENE5'
    ]
