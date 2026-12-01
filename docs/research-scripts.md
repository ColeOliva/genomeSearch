# Research Script Guide

The research scripts are standalone commands, separate from the Flask app.
Run them from the repository root with `python -m research.<script>`. They use
`data/genome.db` and `results/` unless noted below. The previous root-level
commands, such as `python semantic_clustering.py`, remain available as
compatibility launchers.

## Typical workflow

The database must already contain the relevant imported GWAS traits, gene
constraints, and GO annotations for each analysis.

1. `python -m research.semantic_clustering` reads GWAS traits and writes
   `results/semantic_pleiotropy_hubs.csv`.
2. `python -m research.scoring_metric` reads that CSV and gene constraints from the
   database, then writes `results/normalized_pleiotropy_index.csv`.
3. Run any downstream analyses below that match your question.

## Script reference

| Command | Reads | Writes or reports |
|---------|-------|-------------------|
| `python -m research.find_pleiotropic_hubs` | GWAS gene-trait associations in the database | `results/pleiotropic_hubs.csv` |
| `python -m research.semantic_clustering` | GWAS gene-trait associations in the database | `results/semantic_pleiotropy_hubs.csv` |
| `python -m research.scoring_metric` | `results/semantic_pleiotropy_hubs.csv`; gene constraints in the database | `results/normalized_pleiotropy_index.csv` |
| `python -m research.domain_bridge_analysis` | `results/semantic_pleiotropy_hubs.csv` | `results/underrated_bridge_genes.csv`; summary to the console |
| `python -m research.go_enrichment` | `results/normalized_pleiotropy_index.csv`; GO annotations in the database | `results/go_enrichment_top1000.csv` and, when plotting is available, `results/go_enrichment_top1000.png` |
| `python -m research.bridge_go_enrichment` | `results/normalized_pleiotropy_index.csv`; GO process annotations in the database | Enrichment summaries to the console |
| `python -m research.sensitivity_analysis` | `results/semantic_pleiotropy_hubs.csv`; gene constraints in the database | Sensitivity results to the console |
| `python -m research.mechanism_analysis` | GO annotations in the database for a fixed set of five genes | `results/mechanism_go_analysis.csv` and a console summary |

`find_pleiotropic_hubs` can run independently. The other scripts have the
input dependencies shown above; in particular, run semantic clustering before
scoring, and scoring before either GO enrichment script.

The analysis scripts use pandas and NumPy. `bridge_go_enrichment` also uses
SciPy; `go_enrichment` can create its plot when Matplotlib is available.
These analysis libraries are not listed in the app's `requirements.txt`.
