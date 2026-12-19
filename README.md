# Computational Genomics Platform for Multi-Omic Data Integration and Pleiotropy Analysis

The platform integrates genomic annotations, disease associations, clinical variants, and functional annotations to explore relationships between genes, traits, and biological mechanisms.

![Python](https://img.shields.io/badge/Python-3.8+-blue.svg)
![Flask](https://img.shields.io/badge/Flask-3.0-green.svg)
![SQLite](https://img.shields.io/badge/SQLite-FTS5-orange.svg)
![License](https://img.shields.io/badge/License-MIT-yellow.svg)

## Features

- **Full-Text Search**: Search across 837,000+ genes using keywords, gene symbols, or biological terms
- **GWAS Trait Associations**: Search by disease/trait names (e.g., "diabetes", "heart disease") with 1.19M+ deduplicated gene-trait associations (1.01M+ genome-wide significant at `p <= 5e-8`) from the NHGRI-EBI GWAS Catalog, with separated OR and beta coefficients
- **ClinVar Pathogenic Variants**: Known disease-causing mutations with 324K+ single-assembly (GRCh38) pathogenic/likely pathogenic variants linked to conditions
- **gnomAD Constraint Scores**: Canonical/MANE Select population genetics metrics (37K+ unique gene-level records across v4.1 and v2.1.1, including `lof.pLI` and `LOEUF`)
- **Gene Ontology (GO) Annotations**: 2.69M+ GO term associations (427K+ human) with filtering by Molecular Function, Biological Process, or Cellular Component
- **Functional Summaries**: 326K+ detailed gene function descriptions from NCBI RefSeq (e.g., "encodes a tumor suppressor protein")
- **Multi-Species Support**: 15 model organisms including Human, Mouse, Zebrafish, Fruit fly, and more
- **Multi-Omic NPI Explorer**: Integrated `MultiOmic_NPI` badges, `🏆 Top Multi-Omic Hubs` view, `sort=npi`, 4-component breakdown bar, and clickable same-±500 kb locus neighbor chips
- **Advanced Filters**: Filter by species, chromosome, gene type, constraint status, clinical significance, `GWS only (p <= 5e-8)`, pleiotropy tier, and GO categories
- **Chromosome Viewer**: Interactive karyotype view with zoomable chromosome ideograms
- **Gene Localization**: Visualize gene positions on chromosomes with cytogenetic band locations
- **External Links**: Direct links to NCBI, GeneCards, UniProt, OMIM, GWAS Catalog, gnomAD, and ClinVar
- **Fast Performance**: SQLite with FTS5 full-text search for instant results

## Key Figures

Generated from the audited `data/genome.db` and stored in `docs/figures/` so they render cleanly on GitHub (see full write-up in [docs/research_report.md](docs/research_report.md)):

### How Progressive Statistical Controls Reshape Pleiotropy Rankings
![Bump chart showing gene rank trajectories from raw GWAS traits to citation-adjusted NPI](docs/figures/rank_bump_chart.png)

### Matched-Background Human GO Enrichment (Top 1,000 Independent Locus Leads)
![3-panel human GO enrichment split by Process, Function, and Component](docs/figures/go_enrichment_top1000.png)

### ClinVar VUS Bottleneck in Constrained Human Genes
![ClinVar VUS bottleneck scatter and independent mouse/GWAS evidence chart](docs/figures/vus_bottleneck_plot.png)

### Publication-Bias Control & Multi-Omic Integration
![Multi-Omic NPI vs PubMed citation count and residualized top hubs](docs/figures/citation_bias_plot.png)

![ClinVar GRCh38 Mendelian integration and ablation](docs/figures/clinvar_ablation_plot.png)

## Supported Species

| Species | Common Name | Genes |
|---------|-------------|-------|
| *Homo sapiens* | Human | 193,789 |
| *Mus musculus* | Mouse | 112,257 |
| *Bos taurus* | Cattle | 57,271 |
| *Danio rerio* | Zebrafish | 54,582 |
| *Canis lupus familiaris* | Dog | 50,757 |
| *Rattus norvegicus* | Rat | 47,812 |
| *Caenorhabditis elegans* | Roundworm | 46,927 |
| *Sus scrofa* | Pig | 45,366 |
| *Macaca mulatta* | Rhesus macaque | 44,895 |
| *Pan troglodytes* | Chimpanzee | 41,952 |
| *Felis catus* | Cat | 39,394 |
| *Arabidopsis thaliana* | Thale cress | 38,313 |
| *Gallus gallus* | Chicken | 32,180 |
| *Drosophila melanogaster* | Fruit fly | 25,079 |
| *Saccharomyces cerevisiae S288C* | Yeast | 6,478 |

## Installation

### Prerequisites

- Python 3.8 or higher
- pip (Python package manager)

### Setup

1. **Clone the repository**
   ```bash
   git clone https://github.com/ColeOliva/genomeSearch.git
   cd genomeSearch
   ```

2. **Create and activate a virtual environment**
   ```bash
   python -m venv venv
   
   # On Windows
   venv\Scripts\activate
   
   # On macOS/Linux
   source venv/bin/activate
   ```

3. **Install dependencies**
   ```bash
   pip install -r requirements.txt
   ```

4. **Download gene data from NCBI** (first time only)
   ```bash
   python -m etl.download_data
   ```
   This downloads compressed gene annotation files from NCBI FTP.

5. **Download GWAS Catalog** (optional, for trait associations)
   ```bash
   python -m etl.download_gwas
   ```
   This downloads gene-trait association data from EBI.

6. **Download gnomAD Constraint Data** (optional, for mutation tolerance)
   ```bash
   python -m etl.download_gnomad
   ```
   This downloads ~100MB of gene constraint metrics from gnomAD.

7. **Download ClinVar Data** (optional, for pathogenic variants)
   ```bash
   python -m etl.download_clinvar
   ```
   This downloads ~400MB of compressed clinical variant data from NCBI ClinVar.

8. **Build the database** (first time only)
   ```bash
   python -m etl.build_database
   ```
   This processes the NCBI data and creates the SQLite database. Takes 10-20 minutes.

9. **Import GWAS data** (optional, if downloaded)
   ```bash
   python -m etl.import_gwas
   ```
   This adds 1.19M+ deduplicated gene-trait associations (1.01M+ GWS at `p <= 5e-8`).

10. **Import gnomAD data** (optional, if downloaded)
    ```bash
    python -m etl.import_gnomad
    ```
    This adds 37K+ canonical/gene-level constraint records across v4.1 and v2.1.1.

11. **Import ClinVar data** (optional, if downloaded)
    ```bash
    python -m etl.import_clinvar
    ```
    This adds 324K+ GRCh38 pathogenic/likely pathogenic variant records with clinical significance.

12. **Import gene summaries, PubMed citations, and Multi-Omic NPI scores** (optional)
    ```bash
    python -m etl.import_gene_summaries
    python -m etl.import_pubmed
    python -m etl.import_pleiotropy
    python -m etl.rebuild_fts
    ```

12. **Start the application**
    ```bash
    python app.py
    ```

13. **Open in browser**
    Navigate to http://localhost:5000

## Usage

### Searching Genes

1. Enter keywords in the search box (e.g., "cancer", "BRCA", "insulin", "eye color")
2. Optionally filter by species using the dropdown
3. Click a result to see detailed gene information

### Chromosome Viewer

1. Search for genes first
2. Click "🧬 View on Chromosomes" button
3. See the karyotype with highlighted chromosomes containing your search results
4. Click any chromosome to zoom in
5. Hover over gene markers to see tooltips
6. Click markers or gene list items for full details

### Gene Details

Each gene shows:
- Symbol and full name
- Species information
- Chromosome location and cytogenetic band
- **Functional summary** describing the gene's biological role (where available)
- Description and gene type
- **Gene Ontology terms** grouped by Function, Process, and Component
- **gnomAD constraint metrics** (pLI, LOEUF) showing mutation tolerance (human genes)
- **ClinVar pathogenic variants** with clinical significance, conditions, and review status (human genes)
- **GWAS trait/disease associations** with p-values, SNPs, and PubMed links (human genes)
- Synonyms/aliases
- Links to external databases (NCBI, GeneCards, UniProt, OMIM, GWAS Catalog, gnomAD, ClinVar)

## Project Structure

| Area | Contents |
|------|----------|
| Flask app | `app.py`, `schema.py`, `static/`, and `templates/` |
| ETL pipeline | `etl/` (`download_*.py`, `import_*.py`, `build_database.py`, `rebuild_fts.py`, `paths.py`) |
| Research analyses | `research/` (see [research script guide](docs/research-scripts.md) and [research report](docs/research_report.md)); curated charts live in `docs/figures/`, reproducible outputs go to gitignored `results/` |
| Archived analysis | Earlier paradox-gene scripts and their outputs in `archive_paradox/` |
| Local data | Downloaded source files and the active SQLite database in `data/` |
| Tests | `tests/`, with the sample database builder in `tests/fixtures/` |
| .NET port | API, importer, tests, and specification in `dotnet/`; deployment notes are in `docs/` |

The Flask app uses `data/genome.db` by default; set `GENOME_DB` to use another
database. The empty legacy database file previously at the repository root was
removed; the app and data scripts use `data/genome.db`.
Generated research outputs in `results/` are gitignored and reproduced via `python -m research.<script>` (see [research-scripts.md](docs/research-scripts.md)).

## Research Pipeline Highlights

The standalone analysis suite under `research/` computes the **Normalized Pleiotropy Index (NPI)** across `25,515` human genes (`3,690` independent loci after greedy ±500 kb clumping), integrates GRCh38 ClinVar Mendelian breadth, validates domains against the official `EFO/MONDO/OBA` ontology DAG, and evaluates human-only GO enrichment against a matched `GWS + gnomAD + GO` background (`M = 17,185`). See the full write-up in [docs/research_report.md](docs/research_report.md) (and working outline in [research_paper_outline.md](research_paper_outline.md)):

- **Controls that held:** Chromatin, nucleoplasm, transcription-factor, and synaptic GO terms survive strict locus collapsing, matched-background BH FDR, **and** a citation-adjusted top-1,000 stress test (`TF activity 3.29×`, `chromatin 3.09×`, `RNA pol II 2.66×`, `glutamatergic synapse 3.15×`, `postsynaptic density 3.59×`). **NPI still predicts non-human mouse KO pleiotropy after controlling for PubMed citations** (`Multi-Omic NPI → Mouse MP`: raw `rho = 0.569`, **partial `rho = 0.165`, `p = 8.48e-24`**); official `EFO/MONDO/OBA` validates regex domain breadth (`rho = 0.841`, benchmark Jaccard `0.88–1.00`).
- **Controls that attenuated or failed (reported honestly):** Raw `GWAS NPI → ClinVar` overlap (`OR = 2.85–3.16×`) **vanishes after controlling for `log1p(pubmed_count)`** (`raw rho = 0.305` → `partial rho = -0.029`, `p = 0.075`), so ClinVar is used as a complementary feature inside `MultiOmic_NPI` rather than citation-independent validation. Bridge A's `homophilic cell-cell adhesion` hit is flagged as a single-locus `PCDHA*` cluster artifact (`loci = 1`), and Bridge B has no significant terms.
- **VUS Bottleneck (`413` genes):** Severely LoF-intolerant genes with `≥50` VUS, `VUS / total_alleles ≥ 0.50`, and `≤2` GRCh38 P/LP variants show **`8.85×`** higher odds of mouse mortality/embryonic lethality than tolerant high-VUS controls (`64.2%` vs `16.8%`, `p = 6.91e-89`), with `63/413` having `≤50` PubMed papers (`BICRAL`, `TENM2`, `TULP4`, `RFX4`, `BRPF3`).

## API Endpoints

| Endpoint | Method | Description |
|----------|--------|-------------|
| `/` | GET | Main search page |
| `/search?q=<query>&species=<tax_id>&go_category=<category>` | GET | Search genes with filters |
| `/species` | GET | List all species |
| `/gene/<gene_id>` | GET | Get gene details |
| `/chromosomes?species=<tax_id>` | GET | List chromosomes for a species |
| `/chromosome/<chrom>?species=<tax_id>` | GET | Get genes on a chromosome |
| `/chromosome/<chrom>/region?species=<tax_id>&region=<band>` | GET | Get genes in a cytogenetic band region |
| `/pleiotropy/top?limit=<n>&leads_only=<0\|1>` | GET | List top Multi-Omic NPI hubs |
| `/metadata` | GET | List provenance metadata for imported datasets |

## Running Tests
```bash
# Install pytest if needed
pip install pytest

# Run all tests
pytest tests/ -v

# Run specific test file
pytest tests/test_app.py -v

# Run with coverage
pip install pytest-cov
pytest tests/ --cov=. --cov-report=html
```

### CI and Sample Database

**Continuous Integration (CI) uses a minimal sample database (`tests/fixtures/sample.db`) for fast, portable testing.**

- The sample DB is created by `tests/fixtures/create_sample_db.py` and contains only the minimal schema and data needed for basic endpoint and integrity tests.
- Some feature tests (e.g., those requiring full production schema or large data) are automatically skipped in CI/sample DB mode.
- This ensures CI is fast and reliable, but not all features are covered in CI. Full test coverage is only possible with the full production database.

#### Running Full Test Suite Locally

To run all tests (including those skipped in CI), set up the full production database as described in the Installation section, then run:

```bash
pytest tests/ -v
```

If you want to regenerate the sample DB (e.g., after a schema change):

```bash
rm tests/fixtures/sample.db  # or del tests\fixtures\sample.db on Windows
python tests/fixtures/create_sample_db.py
```

## Caching & Invalidation ✅

- The server uses a small in-process expiring cache by default to speed up `/search` responses for identical queries.
- For multi-process or production deployments you can enable Redis as a cache backend:

```bash
# Example (optional): use Redis for caching
export CACHE_BACKEND=redis
export REDIS_URL=redis://localhost:6379/0
pip install redis
```

- Cache invalidation:
  - Import scripts (e.g., `etl/import_gwas.py`, `etl/import_gnomad.py`, `etl/import_clinvar.py`, `etl/import_gene_summaries.py`, `etl/import_pleiotropy.py`) automatically bump the database file's modification time when they finish, which ensures cached search results are invalidated shortly after imports.
  - You can also clear the cache manually via an admin endpoint:

```bash
# If ADMIN_CLEAR_TOKEN is NOT set (dev):
curl -X POST http://localhost:5000/_admin/clear_cache

# If ADMIN_CLEAR_TOKEN is set (recommended for production):
export ADMIN_CLEAR_TOKEN=verysecret
curl -X POST -H "X-Admin-Token: $ADMIN_CLEAR_TOKEN" http://localhost:5000/_admin/clear_cache
```

- Notes:
  - The in-process cache is fine for local development. For production with multiple worker processes, enable Redis to share cached data across processes and machines.
  - Tests include cache behavior checks (`tests/test_cache_behavior.py`). The CI workflow runs the test suite on push/PRs.

## Data Source

Gene data is sourced from the [NCBI Gene Database](https://www.ncbi.nlm.nih.gov/gene):
- `gene_info.gz`: Gene symbols, names, descriptions, chromosomes, and types
- `gene2go.gz`: Gene Ontology term associations

Trait associations are from the [NHGRI-EBI GWAS Catalog](https://www.ebi.ac.uk/gwas/):
- `gwas_catalog.tsv`: 1M+ SNP-trait associations from genome-wide association studies

Gene constraint data is from [gnomAD](https://gnomad.broadinstitute.org/) (Genome Aggregation Database):
- `gnomad_v4_constraint.tsv`: Gene-level constraint metrics (pLI, LOEUF) from v4.1
- `gnomad_v2_lof_metrics.txt`: Loss-of-function metrics from v2.1.1

Gene functional summaries are from [NCBI RefSeq](https://www.ncbi.nlm.nih.gov/refseq/):
- `gene_summary.gz`: Detailed functional descriptions for 326K+ genes across all species

Clinical variant data is from [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) (NCBI):
- `variant_summary.txt.gz`: GRCh38 pathogenic/likely pathogenic variants (streamed directly during import)
- `gene_specific_summary.txt`: Gene-level summary of variant counts

Publication-bias and ontology reference files:
- `gene2pubmed.gz` ([NCBI Gene](https://ftp.ncbi.nlm.nih.gov/gene/DATA/)): human citation counts (`163,285` genes, `3.38M` citations)
- `efo.obo` ([EBI EFO](https://github.com/EBISPOT/efo)): ontology hierarchy (`305K` term names/synonyms, `84.7K` parent links)

Data is processed for 15 model organisms based on NCBI taxonomy IDs.

## Technology Stack

- **Backend**: Python 3, Flask 3.0 (plus optional incremental ASP.NET Core 10 / EF Core port in `dotnet/`)
- **Database**: SQLite with FTS5 full-text search
- **Research & Stats**: pandas, NumPy, SciPy, Matplotlib (`requirements-research.txt`)
- **Frontend**: Vanilla JavaScript, CSS3

## ASP.NET Core Port

The repository also contains an incremental ASP.NET Core port in [`dotnet/`](dotnet/).
It is a learning and portfolio implementation targeting .NET 10, ASP.NET Core
Web API, EF Core, and Azure SQL.

The port currently includes:

- SQL Server EF Core models and migrations, including full-text index setup
- SQLite-to-SQL Server importer with batched `SqlBulkCopy` writes and `--sample`
  support
- Gene search with full-text queries, filters, validation, paging, caching, and
  per-IP rate limiting
- Normalized Pleiotropy Index calculation with APOE/ABO benchmark tests
- xUnit unit and `WebApplicationFactory` integration tests
- GitHub Actions build/test workflow

### Run and test the .NET port

```powershell
cd dotnet
dotnet restore GenomeSearch.sln
dotnet build GenomeSearch.sln
dotnet test GenomeSearch.Api.Tests/GenomeSearch.Api.Tests.csproj
dotnet run --project GenomeSearch.Api/GenomeSearch.Api.csproj
```

The API uses a SQL Server connection string named
`ConnectionStrings:GenomeSearch`. Configure it through environment variables
or deployment settings; do not commit credentials.

See the [port specification](dotnet/spec.md) and
[Azure deployment guide](docs/azure-deploy.md) for schema, behavior,
migration, importer, and App Service instructions.

## Performance

- Database size: ~1.69 GB
- 837,052 genes indexed across 15 species
- 1.15M+ gene synonyms
- 2.69M+ GO term associations (427K+ human)
- 326,396 gene functional summaries
- 1.19M+ deduplicated GWAS trait associations (1.01M+ GWS at `p <= 5e-8`; 41,855 reported traits / 16,099 EFO terms; 59,351 studies)
- 37,106 canonical/gene-level gnomAD constraint records (18,169 v4.1 + 18,937 v2.1.1)
- 324,472 ClinVar pathogenic/likely pathogenic variants (GRCh38 single-assembly)
- 92,603 human genes with ClinVar summaries (11,016 with pathogenic alleles)
- 3,138 genes identified as essential (`v4.1 pLI > 0.9`); 1,386 strongly constrained (`v4.1 LOEUF < 0.35`)
- 31,579 human genes linked to GWAS traits
- 25,515 Multi-Omic NPI scores imported (`3,690` independent ±500 kb locus leads)
- 163,285 human genes with `gene2pubmed` citation counts (`3.38M` citations)
- Search response: <100ms typical

## Contributing

Contributions are welcome! Please:

1. Fork the repository
2. Create a feature branch (`git checkout -b feature/amazing-feature`)
3. Commit your changes (`git commit -m 'Add amazing feature'`)
4. Push to the branch (`git push origin feature/amazing-feature`)
5. Open a Pull Request

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Acknowledgments

- [NCBI Gene Database](https://www.ncbi.nlm.nih.gov/gene) for comprehensive gene annotation data
- [NHGRI-EBI GWAS Catalog](https://www.ebi.ac.uk/gwas/) for gene-trait association data
- [gnomAD](https://gnomad.broadinstitute.org/) (Genome Aggregation Database) for population genetics and constraint data
- [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) for clinical variant interpretations and pathogenicity data
- [Gene Ontology Consortium](http://geneontology.org/) for functional annotations
- Flask team for the excellent web framework

## Contact

Cole Oliva - [@ColeOliva](https://github.com/ColeOliva)

Project Link: [https://github.com/ColeOliva/genomeSearch](https://github.com/ColeOliva/genomeSearch)
