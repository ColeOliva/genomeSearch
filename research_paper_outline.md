# Research Paper Outline: Hidden Pleiotropy Discovery

## Title Ideas
1. "A Systems Biology Approach to Genetic Pleiotropy: Mitigating Trait Inflation to Uncover Constrained Cross-Domain Hubs"
2. "The Normalized Pleiotropy Index (NPI): Separating LoF-Intolerant Regulators from Common-Variant Mega-Hubs"
3. "Beyond Raw Trait Counts: Auditing Bias, Locus Clustering, and Constraint in GWAS Pleiotropy Discovery"

## 1. Abstract
* **Background:** Genome-wide association studies (GWAS) suffer from "trait inflation," where heavily studied loci accrue hundreds of redundant phenotypic labels, obscuring which genes act as evolutionarily constrained multi-system regulators.
* **Methods:** We introduce the Normalized Pleiotropy Index (NPI), integrating `1,014,784` deduplicated, genome-wide significant (`p <= 5e-8`) human GWAS Catalog associations (`16,099` EFO-mapped traits across `25,515` categorized genes) with canonical gene-level gnomAD v4.1/v2.1.1 evolutionary constraint metrics (`pLI`, with `LOEUF` sensitivity variant). Traits are grouped into 8 medical domains using word-boundary rules, log-scaled to compress volume bias, and combined with evolutionary constraint (`50%` domain breadth, `25%` log-EFO trait count, `25%` constraint). Enrichment analyses use a strict human-only GO background (`tax_id = 9606`, `M = 20,360` genes) with Benjamini-Hochberg FDR correction.
* **Findings:**
  * **Constraint separates two classes of pleiotropic hubs:** Adding real gnomAD v4.1 `pLI` sharply separates **LoF-intolerant pleiotropic regulators**—such as `CFH` (`#1`, `pLI = 1.00`), `FADS2` (`#2`, `pLI = 1.00`), `JMJD1C` (`#3`, `pLI = 1.00`, `LOEUF = 0.157`; `#1` under LOEUF variant), `ATXN2` (`#4`), `FADS1` (`#5`), and `CELSR2` (`#7`)—from **LoF-tolerant common-variant mega-hubs** such as `APOE` (`#1` raw traits → `#752` NPI, `pLI = 0.00026`), `ABO` (`#2` → `#666`, `pLI = 2.3e-6`), and `SH2B3` (`#46` → `#896`, `pLI = 5.0e-15`).
  * **Tier-1 transcriptional/chromatin enrichment holds:** The top 1,000 unique NPI genes are strongly enriched for `nucleoplasm` (`2.33×`, `q = 2.19e-68`), `nucleus` (`1.74×`, `q = 2.87e-53`), `positive regulation of transcription by RNA polymerase II` (`3.54×`, `q = 2.22e-52`), and `chromatin` (`3.45×`, `q = 3.25e-52`).
  * **Tier-2 domain-specific bridges require locus controls:** After removing multi-species GO pollution, restricting strictly to 3-domain genes, and applying BH FDR, **Bridge B** (`Metabolism-Cancer-Brain`, `n = 65`) showed **no significant enrichment** (lowest `q = 0.229`). **Bridge A** (`Brain-Heart-Immune`, `n = 39`) appeared strongly enriched for `homophilic cell-cell adhesion` (`44.3×`, `k = 12/39`, `q = 3.66e-17`), but **all 12 hits are clustered protocadherin-alpha paralogs (`PCDHA2–PCDHA13`) at a single locus (`5q31.3`)**, demonstrating why locus/LD collapsing is essential before claiming pathway-level convergence.

## 2. Introduction
* **The GWAS Bottleneck:** Trait inflation, redundant reporting nomenclature (`41,855` reported strings vs `16,099` EFO terms), non-genome-wide-significant hits, and physical gene clustering confound naïve pleiotropy counts.
* **The Need for Normalization & Auditing:** Data-quality audits matter as much as scoring formulas. Earlier iterations of this pipeline suffered from transcript-level join inflation (`8.05×`), missing v4.1 `pLI` column mapping (`lof.pLI`), and cross-species GO background pollution (`150,650` symbols instead of `20,360` human genes)—all corrected here.
* **Objective:** Build an auditable, human-only pleiotropy ranking and explicitly test how robust candidate hubs and pathway enrichments are to constraint weighting, multiple-testing correction, and physical locus clustering.

## 3. Methods
* **Data Integration & Quality Controls:**
  * **GWAS Catalog:** `1,195,563` deduplicated human associations (`47,762` exact duplicates removed; `94,888` OR and `894,401` beta coefficients separated using 95% CI text). Filtered to `1,014,784` genome-wide significant rows (`p <= 5e-8`).
  * **gnomAD Constraint:** Exactly 1 canonical/MANE Select record per gene per version (`v4.1`: `18,169` genes, `17,926` non-null `lof.pLI`; `v2.1.1`: `18,937` genes, `18,576` non-null `oe_lof_lower`).
  * **ClinVar (platform context, not yet integrated into NPI):** `324,472` GRCh38-only pathogenic/likely pathogenic variants and `92,603` validated human gene summaries (`11,016` genes with pathogenic alleles).
* **Semantic Domain Clustering (`research/semantic_clustering.py`):**
  * Word-boundary regex mapping of combined `reported_trait` + `efo_trait` into 8 medical domains across `25,515` unique human genes.
  * Tracks both `total_raw_traits` and EFO-standardized `total_efo_traits`.
* **Normalized Pleiotropy Index (`research/scoring_metric.py`):**
  * Enforces strict 1:1 `gene_id` uniqueness (`25,515` rows).
  * `NPI = 50 * (unique_domain_count / 8) + 25 * (log1p(total_efo_traits) / max_log_efo) + 25 * pLI_imputed` (median imputed `pLI = 0.0003` when missing; `constraint_missing` flag retained).
  * Alternative `Pleiotropy_Index_LOEUF` replaces `pLI` with normalized `1 - clip(LOEUF, 0, 2) / 2`.
* **Enrichment & Sensitivity (`research/go_enrichment.py`, `bridge_go_enrichment.py`, `sensitivity_analysis.py`):**
  * Human-only GO background (`tax_id = 9606`), keyed by `gene_id` and `go_id`, hypergeometric survival function, BH FDR correction.
  * Sensitivity sweep across weights (`D50/T25/C25`, `D70/T15/C15`, `D30/T35/C35`), transforms (`log1p`, `sqrt`, `none`), `LOEUF`, `RawOnly`, and `Domains`.

## 4. Results
* **Top Unique NPI Hubs (gnomAD v4.1 preferred):**
  | Rank | Gene | NPI | NPI (LOEUF) | Domains | EFO Traits | v4.1 pLI | v4.1 LOEUF |
  |---:|---|---:|---:|---:|---:|---:|---:|
  | 1 | `CFH` | 99.79 | 94.41 | 8 | 1,119 | 0.99998 | 0.430 |
  | 2 | `FADS2` | 98.93 | 93.74 | 8 | 877 | 0.99989 | 0.415 |
  | 3 | `JMJD1C` | 98.83 | 96.87 | 8 | 853 | 1.00000 | 0.157 |
  | 4 | `ATXN2` | 98.34 | 94.35 | 8 | 741 | 1.00000 | 0.319 |
  | 5 | `FADS1` | 98.03 | 92.69 | 8 | 681 | 0.99967 | 0.428 |
  | 6 | `ZFPM2` | 97.93 | 94.50 | 8 | 660 | 1.00000 | 0.274 |
  | 7 | `CELSR2` | 96.38 | 91.43 | 8 | 425 | 1.00000 | 0.396 |
  | 8 | `TRPS1` | 95.38 | 93.95 | 8 | 320 | 1.00000 | 0.114 |
  | 9 | `HNF1A` | 95.27 | 89.45 | 8 | 323 | 0.99433 | 0.477 |
  | 10 | `MYRF` | 95.02 | 92.33 | 8 | 289 | 1.00000 | 0.215 |
* **Sensitivity & Constraint Separation (`n = 25,515` genes):**
  * Spearman correlation vs Base NPI: `Sqrt` (`rho = 0.9984`), `NoScale` (`0.9965`), `D30` (`0.9857`), `D70` (`0.9837`), `LOEUF` (`0.9374`), `Domains` (`0.8959`), `RawOnly` (`0.8232`).
  * Novel constrained candidates are highly stable: `FADS2` (`#2` base / `#6` LOEUF / `#3` raw), `JMJD1C` (`#3` / `#1` LOEUF / `#15` raw), `CELSR2` (`#7` / `#13` LOEUF / `#22` raw), `TCF7L2` (`#14` / `#59` LOEUF / `#115` raw).
  * Famous LoF-tolerant hubs drop dramatically under NPI: `APOE` (`#1` raw → `#752` base, `#264` LOEUF), `ABO` (`#2` raw → `#666` base, `#285` LOEUF), `SH2B3` (`#46` raw → `#896` base, `#414` LOEUF).
* **Global Functional Enrichment (Top 1,000 Unique NPI Genes; `M = 20,360`, `N = 985`, `6,069` terms):**
  * `GO:0005654` nucleoplasm (`bg = 3,641`, `k = 411`, `2.33×`, `q = 2.19e-68`)
  * `GO:0005634` nucleus (`bg = 6,557`, `k = 553`, `1.74×`, `q = 2.87e-53`)
  * `GO:0045944` positive regulation of transcription by RNA pol II (`bg = 1,103`, `k = 189`, `3.54×`, `q = 2.22e-52`)
  * `GO:0000785` chromatin (`bg = 1,162`, `k = 194`, `3.45×`, `q = 3.25e-52`)
  * `GO:0005515` protein binding (`bg = 13,951`, `k = 863`, `1.28×`, `q = 1.99e-43`)
* **Domain-Specific Bridge Enrichment (`exact 3 domains`, human `GO Process` `M = 18,198`):**
  * **Bridge A (`Brain-Heart-Immune`, `n = 39`):** `GO:0007156` homophilic cell-cell adhesion (`44.3×`, `k = 12/39`, `q = 3.66e-17`) — **caveat: all 12/12 genes are `PCDHA2–PCDHA13` at `5q31.3` (single locus/paralog cluster).**
  * **Bridge B (`Metabolism-Cancer-Brain`, `n = 65`):** No significant terms after BH FDR (`nervous system development`: `q = 0.229`).
* **Direct GO Overlap Among 5 Highlighted Hubs (`ARHGEF3`, `CFH`, `FADS2`, `GCKR`, `SARM1`):**
  * Only `protein binding` (`GO:0005515`, 5/5) and `identical protein binding` (`GO:0042802`, 2/5: `CFH`, `SARM1`) are shared.

## 5. Discussion & Limitations
* **Key Lesson:** Adding evolutionary constraint does *not* simply reproduce raw GWAS hub lists—it intentionally deprioritizes LoF-tolerant common-variant loci (`APOE`, `ABO`, `SH2B3`) in favor of LoF-intolerant regulators (`JMJD1C`, `FADS2`, `ATXN2`, `ZFPM2`, `CELSR2`, `TRPS1`).
* **Locus & LD Confounding:** Neighboring co-mapped genes inflate both enrichment (`PCDHA2–PCDHA13` at `5q31.3` driving Bridge A) and top-10 gene lists (`FADS1`/`FADS2` at `11q12.2`; `CELSR2`/`PSRC1`/`SORT1` locus).
* **Publication & Annotation Bias:** Testing enrichment of top GWAS/pLI genes against all GO-annotated human genes can still partially reflect well-studied-gene annotation density.
* **Next Methodological Steps:** Collapse signals by LD locus (e.g., ±500 kb window), replace regex domain mapping with the official EFO hierarchy, optionally integrate ClinVar GRCh38 disease breadth as an independent Mendelian axis, control for citation count (`gene2pubmed`) and CDS length, and validate externally against Open Targets / OMIM / UK Biobank PheWAS.

## Run Log
1. [x] **Data Quality Audit & Rebuild:** Single-assembly ClinVar (GRCh38), canonical gnomAD v4.1 (`lof.pLI`) + v2.1.1 (`oe_lof_lower`), deduplicated GWAS with OR/BETA separation and `is_gws` flag, `326,396` RefSeq summaries restored.
2. [x] **Pleiotropy Query & Word-Boundary Clustering:** `1,014,784` human GWS rows → `25,515` unique genes across 8 domains (EFO + raw counts).
3. [x] **Deduplicated NPI & Sensitivity Analysis:** Strict 1:1 `gene_id` merge, `LOEUF` variant, baseline comparisons, Spearman correlations.
4. [x] **Human-Only GO & Bridge Enrichment:** Fixed `tax_id = 9606` background, added BH FDR, identified `PCDHA` cluster artifact in Bridge A and null result in Bridge B.
5. [ ] **LD/Locus Collapsing & EFO Hierarchy Mapping:** Group co-localized genes (`PCDHA`, `FADS1/2`, `CELSR2`) and replace keyword rules with ontology parents.
6. [ ] **ClinVar Axis & External Validation:** Benchmark top NPI genes against OMIM, PheWAS, or Open Targets, and control for `gene2pubmed` citation count and gene length.
7. [ ] **Biological Case Studies:** Literature validation for `CFH`, `JMJD1C`, `FADS2`, `ATXN2`, `ZFPM2`, and `CELSR2`.
