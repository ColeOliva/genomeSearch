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
| `python -m research.find_pleiotropic_hubs` | Human GWS GWAS associations (`tax_id = 9606`, `is_gws = 1`) in the database | `results/pleiotropic_hubs.csv` (includes `distinct_efo_count`) |
| `python -m research.semantic_clustering` | Human GWS GWAS associations in the database | `results/semantic_pleiotropy_hubs.csv` (word-boundary domain clustering, 1 row per `gene_id`) |
| `python -m research.scoring_metric` | `results/semantic_pleiotropy_hubs.csv`; canonical gene constraints in the database | `results/normalized_pleiotropy_index.csv` (strictly 1 row per `gene_id`; includes `pLI` and `LOEUF` NPI variants) |
| `python -m research.domain_bridge_analysis` | `results/semantic_pleiotropy_hubs.csv` | `results/underrated_bridge_genes.csv`; summary to the console |
| `python -m research.go_enrichment` | `results/normalized_pleiotropy_index.csv`; human GO annotations (`tax_id = 9606`) | `results/go_enrichment_top1000.csv` (with `go_id`, fold enrichment, BH `q_value`) and `results/go_enrichment_top1000.png` |
| `python -m research.bridge_go_enrichment` | `results/normalized_pleiotropy_index.csv`; human GO Process annotations (`exact 3 domains`) | BH FDR-corrected enrichment summaries to the console |
| `python -m research.sensitivity_analysis` | `results/semantic_pleiotropy_hubs.csv`; canonical gene constraints in the database | Rank stability, LOEUF/baseline comparisons, and Spearman correlations to the console |
| `python -m research.mechanism_analysis` | Human GO annotations (`tax_id = 9606`) for a fixed set of five genes | `results/mechanism_go_analysis.csv` and a console summary |

`find_pleiotropic_hubs` can run independently. The other scripts have the
input dependencies shown above; in particular, run semantic clustering before
scoring, and scoring before either GO enrichment script.

Install the analysis dependencies with:

```bash
pip install -r requirements-research.txt
```

These packages (`pandas`, `numpy`, `scipy`, `matplotlib`) are kept separate
from the Flask app's `requirements.txt` so web/CI installs stay lightweight.
