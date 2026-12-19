"""Shared repository-root paths for ETL scripts under etl/."""

import os

ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(ROOT_DIR, 'data')
RESULTS_DIR = os.path.join(ROOT_DIR, 'results')
DATABASE = os.environ.get('GENOME_DB', os.path.join(DATA_DIR, 'genome.db'))
