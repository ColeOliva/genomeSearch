# Research Script Guide

The research scripts are standalone commands, separate from the Flask app.
Run them from the repository root with `python -m research.<script>`. They use
`data/genome.db` and `results/` unless noted below. Data download and import
scripts live separately under `etl/` and run as `python -m etl.<script>`.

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
| `python -m research.locus_collapsing` | `results/normalized_pleiotropy_index.csv`; human GWS coordinates in the database | `results/npi_with_loci.csv`, `results/npi_locus_collapsed.csv` (greedy ±500 kb clumping), and `reported` vs `mapped` sensitivity summary |
| `python -m research.clinvar_integration` | `results/npi_with_loci.csv` (or `normalized_pleiotropy_index.csv`); GRCh38 ClinVar variants in the database | `results/multi_omic_npi.csv`, `results/multi_omic_npi_loci.csv`, `results/clinvar_ablation_plot.png`, Fisher/MWU validation & ablation summary |
| `python -m research.vus_bottleneck` | Canonical gnomAD v4.1, ClinVar gene summaries & GRCh38 variants, GWS GWAS, MGI mouse KOs, and optional `pleiotropy_scores` | `results/vus_bottleneck_candidates.csv`, `results/vus_bottleneck_plot.png`, allele-normalized cohort stats & tests |
| `python -m research.domain_bridge_analysis` | `results/semantic_pleiotropy_hubs.csv` | `results/underrated_bridge_genes.csv`; summary to the console |
| `python -m research.go_enrichment` | `results/npi_locus_collapsed.csv` (or `normalized_pleiotropy_index.csv`); human GO annotations | `results/go_enrichment_top1000_matched_split.csv`, `results/go_enrichment_top1000.csv`, and 3-panel `results/go_enrichment_top1000.png` (matched `GWS + gnomAD + GO` background, split by category with within-category BH FDR) |
| `python -m research.bridge_go_enrichment` | `results/npi_with_loci.csv` (or `normalized_pleiotropy_index.csv`); GWAS-matched human GO Process annotations | Gene-level and locus-collapsed BH FDR enrichment with `[CLUSTER ARTIFACT]` flagging |
| `python -m research.sensitivity_analysis` | `results/semantic_pleiotropy_hubs.csv`; canonical gene constraints in the database | Rank stability, `LOEUF`, `LoF+Mis` (`mis_z`), baseline comparisons, and Spearman correlations to the console |
| `python -m research.citation_bias` | `pleiotropy_scores`, `gene_citations` (via `python -m etl.import_pubmed`), `mouse_phenotypes`, optional `vus_bottleneck_candidates.csv` | `results/citation_adjusted_npi.csv`, `results/go_enrichment_citation_adjusted.csv`, `results/citation_bias_plot.png`, raw/partial Spearman correlations & citation-adjusted GO stress test |
| `python -m research.bump_chart` | `results/multi_omic_npi.csv`, `results/citation_adjusted_npi.csv` | `results/rank_bump_chart.png` (inverted log-scale rank trajectories across 4 audit stages) |
| `python -m research.efo_mapping` | `data/efo.obo`; human GWS traits in the database | `results/efo_vs_regex_comparison.csv`, official EFO/MONDO/OBA DAG vs regex Jaccard & Spearman comparison |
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
