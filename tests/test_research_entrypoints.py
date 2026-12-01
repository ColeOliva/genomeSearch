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
