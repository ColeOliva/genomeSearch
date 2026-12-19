# Multi-Omic Pleiotropy Discovery and Clinical Variant Auditing in the Human Genome

**Cole Oliva** · *GenomeSearch Computational Genomics Platform* · Draft Technical Report & Preprint Manuscript

---

## Executive Summary: What Held Up vs. What Failed Controls

This report integrates five large public bioinformatics resources—NCBI Gene/GO/RefSeq, NHGRI-EBI GWAS Catalog, gnomAD v4.1/v2.1.1, ClinVar (GRCh38), and NCBI `gene2pubmed`—alongside MGI mouse knockout phenotypes in a single auditable SQLite platform (`data/genome.db`, `~1.69 GB`). Every claim below was re-tested after fixing major upstream ETL bugs and applying strict statistical controls.

| Claim / Hypothesis | Result After Controls | Verdict |
|---|---|---|
| **Tier-1 enrichment:** Top pleiotropic genes enrich for chromatin, nucleoplasm, TF activity, and synaptic components | Survives **locus collapsing** + **matched background (`M = 17,185`)** + **citation-adjusted top 1,000 leads (`N = 913`)**: TF activity **`3.29×`** (`q = 8.20e-29`), chromatin **`3.09×`** (`q = 1.20e-41`), RNA pol II transcription **`2.66×`** (`q = 4.87e-35`), glutamatergic synapse **`3.15×`** (`q = 1.36e-20`), postsynaptic density **`3.59×`** (`q = 1.01e-12`) | **Held** *(citation-proof)* |
| **Non-human biological validation:** NPI predicts mouse knockout phenotype breadth | Raw `Multi-Omic NPI → Mouse MP` `rho = 0.5688` → **partial `rho = 0.1645` (`p = 8.48e-24`)** after residualizing `log1p(pubmed_count)` (`GWAS NPI`: `0.5162` → **`0.1187`, `p = 4.75e-13`**) | **Held** *(attenuated by ~70%)* |
| **VUS Bottleneck:** Constrained genes with high VUS ratios and ≤2 P/LP calls reflect classification lag | `413` genes (`LOEUF < 0.35`, `pLI > 0.9`, `≥50` VUS, `VUS / total_alleles ≥ 0.50`, `≤2` P/LP) vs `3,840` tolerant high-VUS controls: mouse mortality/embryo **`64.2%` vs `16.8%` (`OR = 8.85×`, `p = 6.91e-89`)**; `4.8×` fewer total alleles than established constrained genes (`med 151` vs `720`); `63/413` have `≤50` PubMed papers | **Held** |
| **Domain ontology validity:** Word-boundary regex approximates official medical branches | Official `EFO/MONDO/OBA` DAG (`305,318` names, `84,689` edges): gene-level **`rho = 0.8408`** (`29,339` genes), trait-level mean Jaccard **`0.788`**, benchmark hub Jaccard **`0.88–1.00`** | **Held** |
| **ClinVar as *citation-independent* validation of GWAS-only NPI** | Raw `OR = 2.85–3.16×` (`rho = 0.3052`, `p = 2.02e-80`) collapses to **partial `rho = -0.0293` (`p = 0.075`)** after controlling for `log1p(pubmed_count)` | **Knocked out** |
| **Tier-2 Bridge A (`Brain-Heart-Immune`) enrichment** | All 3 gene-level hits (`homophilic cell-cell adhesion`, `nervous system development`, `cell adhesion`) trace to **`loci = 1`** (`PCDHA2–PCDHA13` cluster at `chr5:140.71Mb`). **`0` terms survive** after ±500 kb clumping (`n = 3` loci) | **Knocked out** *(cluster artifact)* |
| **Tier-2 Bridge B (`Metabolism-Cancer-Brain`) enrichment** | `n = 65` genes (`9` independent loci): **`0` significant terms** before (`lowest q = 0.271`) or after locus collapsing | **Knocked out** |
| **"`APOE`/`ABO` stay near the top under NPI"** | With real canonical gnomAD v4.1 `lof.pLI`, LoF-tolerant hubs drop to `#752` (`APOE`, `pLI = 0.00026`), `#666` (`ABO`, `2.3e-6`), and `#896` (`SH2B3`, `5.0e-15`)—and `#3,238` / `#1,966` citation-adjusted | **Reframed** *(constraint separation)* |
| **`pLI`/`LOEUF`-only constraint captures all constrained hubs** | Misses **`96` missense-only constrained hubs** (`pLI < 0.5`, `mis_z > 3.0`, `≥20` EFO traits); adding `LoF+Mis` shifts them a **median `+2,320` ranks** (`ITPR3 #1,562→#183`, `INSR #3,132→#568`, `TTN #3,644→#622`) | **Gap quantified** |

---

## Abstract

Genome-wide association studies (GWAS) and clinical variant databases are powerful sources for mapping human genetic pleiotropy, yet naïve aggregation is severely confounded by trait-label inflation, redundant genome-assembly entries, non-canonical transcript duplication, physical gene clustering, and publication bias. We construct an audited multi-omic SQLite platform integrating `837,052` genes across 15 species, `1,195,563` deduplicated human GWAS Catalog associations (`1,014,784` genome-wide significant at `p ≤ 5e-8`), `37,106` canonical/gene-level gnomAD constraint records (`v4.1` and `v2.1.1`), `324,472` single-assembly GRCh38 ClinVar pathogenic/likely pathogenic variants, `326,396` NCBI RefSeq summaries, `86,956` MGI mouse knockout phenotypes, and `3,378,219` human NCBI `gene2pubmed` citations.

We define the Normalized Pleiotropy Index (NPI) across `25,515` unique human genes and collapse co-localized signals into `3,690` independent genomic loci via greedy ±500 kb clumping. Evolutionary constraint (`v4.1 lof.pLI`, with `LOEUF` and `LoF+Mis` sensitivity variants) sharply separates LoF-intolerant regulators (`CFH`, `FADS2`, `JMJD1C`, `ATXN2`, `ZFPM2`, `CELSR2`, `TRPS1`) from LoF-tolerant common-variant hubs (`APOE`, `ABO`, `SH2B3`). Removing publication-bias trends highlights genuinely under-studied master loci (`MYRF` `60` papers, `ZFPM2` `122`, `CELSR2` `93`, `KANSL1` `91`, `CUX2` `40`, `AUTS2` `94`). Against a strict matched human GO background (`GWS + gnomAD + GO`, `M = 17,185`), top 1,000 independent locus leads remain strongly enriched for RNA polymerase II transcriptional regulation, chromatin, nucleoplasm, and synaptic components, whereas earlier domain-specific bridge signals vanish once locus clustering and FDR are enforced. Crucially, citation-bias residualization reveals that raw GWAS–ClinVar correlation (`rho = 0.305`) is explained by study intensity (`partial rho = -0.029`, `p = 0.075`), while NPI retains significant predictive power for non-human mouse knockout phenotype breadth (`Multi-Omic partial rho = 0.165`, `p = 8.48e-24`). Finally, normalizing ClinVar Variants of Uncertain Significance (VUS) by total alleles submitted uncovers `413` severely constrained VUS-bottleneck genes (`63` with `≤50` PubMed papers) exhibiting `8.85×` higher odds of mouse mortality/embryonic lethality than tolerant high-VUS controls (`p = 6.91e-89`).

---

## 1. Introduction

Genetic pleiotropy—the influence of a single gene or locus on multiple phenotypic traits—is central to systems biology, drug repurposing, and clinical interpretation. However, large public resources were not designed as harmonized discovery tables:

1. **Trait inflation and nomenclature redundancy:** In the NHGRI-EBI GWAS Catalog, `41,855` distinct reported trait strings map onto `16,099` standardized Experimental Factor Ontology (EFO) terms, inflating raw trait counts for well-studied loci.
2. **ETL and schema hazards:** Unfiltered ClinVar imports mix GRCh37 and GRCh38 coordinates (more than doubling variant counts); gnomAD v4.1 uses `lof.pLI` rather than v2.1.1's `pLI` and contains ~11 transcripts per gene; GWAS Catalog combines odds ratios and beta coefficients in a single column; and multi-species GO tables silently inflate human enrichment backgrounds by >7× if `tax_id = 9606` is omitted.
3. **Biological and sociological confounders:** Neighboring genes in linkage disequilibrium or tandem paralog clusters (e.g., `PCDHA2–PCDHA13`, `FADS1/2/3`, `CELSR2/PSRC1/SORT1`) mimic independent pathway convergence, while citation intensity drives apparent overlap between human and model-organism annotation databases.

This work contributes both (a) an audited, reproducible integration pipeline and web explorer (`GenomeSearch`) and (b) an empirical evaluation of which pleiotropy and clinical-variant signals survive stringent statistical, locus, ontology, and publication-bias controls.

---

## 2. Methods

### 2.1 Data Sources and Quality-Control Audit

All datasets are stored with SHA-256 checksums, release tags, and row counts in the `data_metadata` table of `data/genome.db`. Prior to analysis, an end-to-end database audit resolved five high-impact issues:

| Dataset | Before Audit | After Audit & Fix |
|---|---|---|
| **NCBI RefSeq summaries** | `0` rows (missing from live DB) | `326,396` summaries imported (`etl/import_gene_summaries.py`) |
| **gnomAD constraints** | `230,541` un-deduplicated rows; **100% NULL v4.1 `pLI`**; `0` non-null v2.1.1 `loeuf_lower` | `37,106` unique gene-level rows (`v4.1`: `18,169` genes, `17,926` non-null `lof.pLI`, `17,469` MANE Select; `v2.1.1`: `18,937` genes, `18,576` non-null `oe_lof_lower`) |
| **ClinVar variants** | `666,520` mixed GRCh37+GRCh38+NCBI36+`na` rows; `16` summary orphans; `500`-char truncation | `324,472` GRCh38-only P/LP variants streamed from `.gz`; `92,603` validated human summaries (`0` orphans); non-truncated `phenotype_list` |
| **GWAS Catalog** | `156,727` non-GWS rows unflagged; `0` `beta_coefficient` rows; `22,832` exact dupes | `1,195,563` unique associations (`47,762` dupes skipped); `1,014,784` flagged `is_gws = 1` (`p ≤ 5e-8`); `94,888` OR and `894,401` beta coefficients separated via 95% CI text |
| **GO enrichment & joins** | `8.05×` transcript explosion (`218,768` rows); 15-species background (`150,650` symbols) | Strict 1:1 `gene_id` merges (`25,515` rows); human-only `tax_id = 9606` background keyed by `go_id` |

Additional reference datasets:
- **NCBI `gene2pubmed.gz` (`etl/import_pubmed.py`):** `85,386,716` rows streamed to `163,285` human genes (`3,378,219` total citations).
- **Experimental Factor Ontology (`data/efo.obo`):** `305,318` term names/synonyms and `84,689` `is_a:` parent edges (properly stripping inline `{source=...}` qualifiers on `MONDO:` edges).
- **MGI Mouse Phenotypes (`mouse_phenotypes`):** `86,956` human-ortholog associations across `15,175` Mammalian Phenotype (MP) terms.

### 2.2 Domain Clustering and Ontology Validation

Traits are mapped into 8 broad medical domains (`Cardiovascular`, `Metabolic_and_Lipid`, `Neurological_and_Psychiatric`, `Immune_and_Autoimmune`, `Cancer_and_Neoplasm`, `Hematological`, `Anthropometric_and_Skeletal`, `Hepatic_and_Renal`) using compiled word-boundary regular expressions (`research/semantic_clustering.py`), fixing earlier substring collisions (`hip` matching *relationship*/*hippocampus*, `hair` matching *wheelchair*, and typo `asmat`). To validate domain definitions without manual bias, `research/efo_mapping.py` maps GWAS `efo_trait` labels up the official `EFO/MONDO/OBA` `is_a:` DAG to verified domain roots (`MONDO:0004995`, `MONDO:0005066`, `MONDO:0005071`, `MONDO:0002025`, `MONDO:0005046`, `MONDO:0007179`, `MONDO:0005070`, `MONDO:0005570`, `MONDO:0005240`, `MONDO:0005154`, plus key `efo:` and `OBA:` measurement roots).

### 2.3 Normalized Pleiotropy Index (GWAS-Only and Multi-Omic)

For each unique human gene (`gene_id`) with at least one GWS categorized domain (`n = 25,515`):

$$\mathrm{NPI}_{\mathrm{GWAS}} = 50 \cdot \frac{D_{\mathrm{GWAS}}}{8} + 25 \cdot \frac{\ln(1 + E_{\mathrm{GWAS}})}{\max \ln(1 + E_{\mathrm{GWAS}})} + 25 \cdot C_{\mathrm{pLI}}$$

where $D_{\mathrm{GWAS}}$ is unique GWAS medical domains, $E_{\mathrm{GWAS}}$ is unique EFO-standardized traits, and $C_{\mathrm{pLI}}$ is canonical gnomAD v4.1 `lof.pLI` (fallback v2.1.1; missing values median-imputed at `0.0003` and flagged via `constraint_missing`). Alternative specifications substitute continuous normalized `LOEUF` (`1 - clip(LOEUF, 0, 2)/2`) or `LoF+Mis` (`max(pLI, clip((mis_z + 2)/8, 0, 1))`).

Integrating GRCh38 ClinVar Mendelian phenotypes (`research/clinvar_integration.py`, splitting on `|` and `;` and removing boilerplate labels such as `not provided` and `inborn genetic diseases`) yields the Multi-Omic NPI:

$$\mathrm{NPI}_{\mathrm{Multi}} = 45 \cdot \frac{D_{\mathrm{union}}}{8} + 20 \cdot \frac{\ln(1 + E_{\mathrm{GWAS}})}{\max \ln(1 + E_{\mathrm{GWAS}})} + 10 \cdot \frac{\ln(1 + M_{\mathrm{CV}})}{\max \ln(1 + M_{\mathrm{CV}})} + 25 \cdot C_{\mathrm{pLI}}$$

where $D_{\mathrm{union}}$ is the union of GWAS and ClinVar domains and $M_{\mathrm{CV}}$ is distinct normalized Mendelian conditions.

### 2.4 Locus Clumping, GO Enrichment, and Statistical Controls

- **Greedy ±500 kb Locus Clumping (`research/locus_collapsing.py`):** Iteratively selects the highest-scoring unassigned gene as a locus lead and assigns unassigned genes on the same chromosome within ±500 kb of that lead (PLINK-style clumping, preventing single-linkage chromosome chaining). Genes lacking numeric GWAS positions fall back to cytogenetic band (`map_location`).
- **GO Enrichment (`research/go_enrichment.py`, `bridge_go_enrichment.py`):** Hypergeometric survival test (`scipy.stats.hypergeom.sf`) keyed by `gene_id` and `go_id`, restricted to `tax_id = 9606`. Primary Tier-1 testing evaluates top `1,000` **independent locus leads** against the matched human universe (`GWS + gnomAD + GO`, `M = 17,185`, `N = 991`), split by ontology (`Process`, `Function`, `Component`) with **within-category Benjamini-Hochberg (BH) FDR**. Bridge enrichment uses the GWAS-matched `GO Process` background (`M = 16,175`), restricts to exactly 3-domain novel genes, tracks `unique_loci`, and flags `[CLUSTER ARTIFACT]` hits (`unique_loci == 1` and `k > 2`).
- **Citation-Bias Control (`research/citation_bias.py`):** Computes raw and OLS-residualized partial Spearman correlations controlling for `log1p(pubmed_count)` across the `3,690` independent locus leads.
- **VUS Bottleneck (`research/vus_bottleneck.py`):** Normalizes ClinVar VUS by `total_alleles` submitted (`vus_ratio = uncertain_alleles / total_alleles`). Compares `vus_bottleneck` (`pLI > 0.9`, `LOEUF < 0.35`, `VUS ≥ 50`, `vus_ratio ≥ 0.50`, GRCh38 P/LP `≤ 2`) against `tolerant_high_vus` (`pLI < 0.1`, `LOEUF > 0.8`, same VUS filters) and `constrained_established` (P/LP `≥ 10`) using Fisher's exact and Mann-Whitney U tests.

---

## 3. Results

### 3.1 Locus Clumping, Gene-Source Sensitivity, and Ontology Validation

Greedy ±500 kb clumping compresses `25,515` human GWS genes into **`3,690` independent genomic loci** (`21,825` co-localized genes collapsed; `3,146` multi-gene loci; largest: MHC/HLA `chr6:31.63Mb`, `101` genes). Known co-mapped clusters collapse cleanly into single loci:
- `FADS2` (`chr11:61.83Mb`, lead, `31` genes) absorbs `FADS1` and `FADS3`.
- `CELSR2` (`chr1:109.27Mb`, lead, `25` genes) absorbs `PSRC1` and `SORT1`.
- All `16` `PCDHA*` genes map to **`1` locus** (`chr5:140.71Mb`).

Comparing GWAS gene attribution sources shows only moderate agreement across `14,120` shared genes: `mapped` (`889,743` GWS assoc, `27,737` genes) vs `reported` (`125,041` assoc, `15,722` genes) correlate at `rho = 0.5951` (EFO traits) and `rho = 0.4939` (domains).

Against the official `EFO/MONDO/OBA` DAG, `13,507/14,688` (`92.0%`) unique EFO strings match in OBO and `2,297` (`15.6%`) map directly to the 8 domain roots (stricter than regex: `187` vs `595` genes at `8/8`). Trait-level overlap averages **Jaccard `0.788`** (`n = 3,634`), and gene-level domain breadth correlates strongly (**`rho = 0.8408`**, `29,339` genes; mean Jaccard `0.601`). Benchmark hubs agree at **Jaccard `0.88–1.00`** (`FADS2`, `ATXN2`, `ABO` = `1.00`; `CFH`, `JMJD1C`, `ZFPM2`, `CELSR2`, `TRPS1`, `HNF1A`, `TP53`, `APOE` = `0.88`).

### 3.2 Constraint Splits Pleiotropic Hubs; `mis_z` Quantifies a Blind Spot

| Rank | Gene | Locus Lead? | Locus ID | Multi-Omic NPI | GWAS NPI | Domains (GWAS→Union) | EFO Traits | ClinVar Conds | P/LP Vars | v4.1 pLI | PubMed | Cit-Adj Rank |
|---:|---|:---:|---|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| 1 | `CFH` | Yes | `chr1:196.70Mb` | 94.36 | 99.79 | 8→8 | 1,119 | 8 | 216 | 1.000 | 1,779 | #80 |
| 2 | `TP53` | — | — | 93.32 | 91.94 | 8→8 | 122 | 114 | 1,100 | 0.998 | 20,413 | #495 |
| 3 | `ATXN2` | Yes | `chr12:111.47Mb` | 91.99 | 98.34 | 8→8 | 741 | 4 | 6 | 1.000 | 407 | #30 |
| 4 | `HNF1A` | Yes | `chr12:120.98Mb` | 91.90 | 95.27 | 8→8 | 323 | 15 | 371 | 0.994 | 1,289 | #114 |
| 5 | `TRPS1` | Yes | `chr8:115.63Mb` | 91.74 | 95.38 | 8→8 | 320 | 13 | 170 | 1.000 | 332 | #20 |
| 6 | `ZFPM2` | Yes | `chr8:105.57Mb` | 91.66 | 97.93 | 8→8 | 660 | 4 | 21 | 1.000 | 122 | **#2** |
| 7 | `MYRF` | — | — | 91.30 | 95.02 | 8→8 | 289 | 12 | 65 | 1.000 | 60 | **#1** |
| 8 | `PTPN11` | — | — | 91.03 | 90.96 | 8→8 | 91 | 54 | 192 | — | — | — |
| 9 | `FOXP1` | — | — | 90.88 | 93.13 | 8→8 | 169 | 21 | 188 | — | — | — |
| 10 | `SUFU` | Yes | `chr10:102.60Mb` | 90.75 | 94.34 | 8→8 | 238 | 12 | 119 | 1.000 | — | — |

GWAS-only NPI is highly stable across weighting and transform variations (`n = 25,515`): `Sqrt` (`rho = 0.9984`), `NoScale` (`0.9965`), `D30` (`0.9857`), `D70` (`0.9837`), `LoF+Mis` (`0.9755`), `LOEUF` (`0.9374`), `Domains` (`0.8959`), `RawOnly` (`0.8232`). Adding ClinVar (`4,805` overlapping genes; `1,047` gain ≥1 domain) retains high global correlation (`rho = 0.9885`; ClinVar alone `rho = 0.2234`) while lifting Mendelian hubs including `TP53` (`#52→#2`), `PTPN11` (`#77→#8`), `CHD7` (`#234→#15`), `TSC2` (`#1422→#101`, `+1,321`), `FBN1` (`#986→#109`, `+877`), and `LMNA` (`#420→#36`, `+384`).

![ClinVar GRCh38 Mendelian Integration & Ablation](figures/clinvar_ablation_plot.png)

In contrast, canonical gnomAD v4.1 `pLI` sharply deprioritizes LoF-tolerant common-variant mega-hubs: `APOE` (`#1` raw → `#752` GWAS NPI, `pLI = 0.00026`), `ABO` (`#2` → `#666`, `2.3e-6`), and `SH2B3` (`#46` → `#896`, `5.0e-15`). Sensitivity testing with `mis_z` (`LoF+Mis`) also exposes a real blind spot of LoF-only scoring: **`96` missense-constrained, LoF-tolerant hubs** (`pLI < 0.5`, `mis_z > 3.0`, `≥20` EFO traits) jump a **median `+2,320` ranks** (`ITPR3 #1,562→#183`, `INSR #3,132→#568`, `TTN #3,644→#622`, `PI4KA #4,560→#1,430`, `LRP4 #5,429→#1,786`).

### 3.3 Citation-Bias Control: ClinVar Collapses, Mouse KO Survives

Across `25,515` genes, `log1p(pubmed_count)` correlates strongly with `mouse_mp_count` (`rho = 0.7467`), `clinvar_distinct_conditions` (`0.4737`), and `multi_omic_npi` (`0.4430`), and more weakly with `total_efo_traits` (`0.2814`).

| Validation Relationship (`3,690` independent locus leads) | Raw Spearman `rho` (`p`) | Partial `rho` Controlling for `log1p(pubmed)` (`p`) | Status |
|---|---|---|---|
| `GWAS NPI → ClinVar conditions` | `0.3052` (`2.02e-80`) | **`-0.0293` (`7.50e-02`)** | **Attenuated to null** |
| `GWAS NPI → Mouse KO MP terms` | `0.5162` (`1.98e-250`) | **`0.1187` (`4.75e-13`)** | **Significant residual** |
| `Multi-Omic NPI → Mouse KO MP terms` | `0.5688` (`<1e-300`) | **`0.1645` (`8.48e-24`)** | **Significant residual** |

Before citation adjustment, top GWAS-only NPI locus leads appear strongly enriched for GRCh38 ClinVar pathogenic variants (`Top 100`: `57.0%` vs `29.6%`, `OR = 3.16×`, `p = 1.75e-08`; `Top 1,000`: `47.3%` vs `24.0%`, `OR = 2.85×`, `p = 4.30e-41`). Partial-correlation analysis proves this human-to-human correlation is largely mediated by shared study intensity—whereas **non-human MGI mouse knockout pleiotropy remains significantly predicted by both GWAS-only and Multi-Omic NPI**.

Residualizing `MultiOmic_NPI` on `log1p(pubmed_count)` elevates genuinely under-studied constrained loci to the top: **`MYRF`** (`60` papers, `#1`), **`ZFPM2`** (`122`, `#2`), **`CELSR2`** (`93`, `#3`), **`KANSL1`** (`91`, `#4`), **`CUX2`** (`40`, `#5`), **`AUTS2`** (`94`, `#6`), **`SCUBE3`** (`48`, `#7`), **`SLC24A3`** (`24`, `#8`), and **`NALF1`** (`27`, `#9`). Conversely, mega-studied genes drop (`TP53`: `20,413` papers, `#2→#495`; `APOE`: `5,646`, `#708→#3,238`).

![Publication-Bias Control (NCBI gene2pubmed)](figures/citation_bias_plot.png)

![How Progressive Statistical Controls Reshape Pleiotropy Rankings](figures/rank_bump_chart.png)

### 3.4 Tier-1 Functional Enrichment Holds Even After Citation Adjustment; Tier-2 Bridges Collapse

Evaluating the top `1,000` **independent locus leads** against the strict matched universe (`GWS + gnomAD + GO`, `M = 17,185`, `N = 991`, `6,145` tested terms) with within-category BH FDR confirms robust Tier-1 biological structure:

- **Biological Process:** `positive regulation of transcription by RNA polymerase II` (`GO:0045944`, `3.09×`, `q = 5.84e-43`), `regulation of transcription by RNA polymerase II` (`GO:0006357`, `2.59×`, `q = 1.06e-35`), `positive regulation of DNA-templated transcription` (`GO:0045893`, `3.21×`, `q = 1.51e-31`), `negative regulation of transcription by RNA polymerase II` (`GO:0000122`, `2.80×`, `q = 8.27e-27`).
- **Molecular Function:** `DNA-binding transcription factor activity` (`GO:0003700`, `3.18×`, `q = 5.52e-29`), `RNA pol II cis-regulatory region sequence-specific DNA binding` (`GO:0000978`, `2.55×`, `q = 2.30e-24`), `DNA-binding transcription activator activity` (`GO:0001228`, `3.34×`, `q = 5.57e-20`). Generic `protein binding` attenuates to `1.16×` (`q = 7.38e-19`).
- **Cellular Component:** `chromatin` (`GO:0000785`, `3.00×`, `q = 1.16e-42`), `nucleoplasm` (`GO:0005654`, `1.95×`, `q = 1.16e-42`), `nucleus` (`GO:0005634`, `1.59×`, `q = 9.17e-39`), alongside prominent neural/synaptic components: **`glutamatergic synapse`** (`GO:0098978`, `3.26×`, `q = 1.53e-24`) and **`postsynaptic density`** (`GO:0014069`, `3.65×`, `q = 1.58e-14`).

**Citation-adjusted stress test (`Top 1,000` *citation-adjusted* locus leads; `M = 17,185`, `N = 913`):** Every major Tier-1 enrichment persists at virtually identical fold enrichment (`results/go_enrichment_citation_adjusted.csv`), ruling out publication-volume bias as the primary driver:
- `GO:0003700` DNA-binding TF activity: `3.18×` → **`3.29×`** (`q = 8.20e-29`)
- `GO:0000785` chromatin: `3.00×` → **`3.09×`** (`q = 1.20e-41`)
- `GO:0006357` regulation of transcription by RNA pol II: `2.59×` → **`2.66×`** (`q = 4.87e-35`)
- `GO:0098978` glutamatergic synapse: `3.26×` → **`3.15×`** (`q = 1.36e-20`)
- `GO:0014069` postsynaptic density: `3.65×` → **`3.59×`** (`q = 1.01e-12`)

![Human GO Enrichment by Category — Top 1,000 Locus-Collapsed Leads](figures/go_enrichment_top1000.png)

In contrast, domain-specific 3-domain bridge hypotheses fail under rigorous control (`M = 16,175` GWAS-matched `GO Process`):
- **Bridge A (`Brain-Heart-Immune`, `n = 39` genes → `3` independent loci):** All three gene-level hits (`homophilic cell-cell adhesion` `40.1×`, `nervous system development` `19.1×`, `cell adhesion` `16.8×`) are flagged `[CLUSTER ARTIFACT]` because all `12/12` genes belong to the single `PCDHA*` tandem cluster at `chr5:140.71Mb`. **`0` terms survive** locus collapsing.
- **Bridge B (`Metabolism-Cancer-Brain`, `n = 65` genes → `9` independent loci):** **`0` significant terms** before (`lowest q = 0.271`) or after locus collapsing.

### 3.5 The Normalized ClinVar VUS Bottleneck

Controlling for variant-submission volume (`VUS / total_alleles ≥ 0.50`) isolates **`413` severely constrained VUS-bottleneck genes** (`LOEUF < 0.35`, `pLI > 0.9`, `≥50` VUS, `≤2` GRCh38 P/LP calls), compared against `409` constrained-established genes (`≥10` P/LP) and `3,840` tolerant high-VUS controls (`LOEUF > 0.8`, `pLI < 0.1`, same VUS filter):

| Metric | VUS Bottleneck (`n = 413`) | Tolerant High-VUS (`n = 3,840`) | Constrained Est. (`n = 409`) | Bottleneck vs Tolerant Test |
|---|---:|---:|---:|---|
| Median `LOEUF` | `0.271` | `1.121` | `0.226` | — |
| Median `VUS / total_alleles` | `0.659` | `0.686` | `0.421` | — |
| Median `total_alleles` | `151` | — | `720` | `4.8×` fewer than Est. (`p = 1.03e-94`) |
| Median `mis_z` | **`2.78`** | `0.28` | `3.96` | MWU `p = 1.64e-188` |
| Mouse KO data | **`86.7%`** | `64.2%` | `97.1%` | `OR = 3.63×` (`p = 6.56e-23`) |
| **Mouse mortality / embryo term** | **`64.2%`** | `16.8%` | `89.2%` | **`OR = 8.85×` (`p = 6.91e-89`)** |
| Median mouse MP terms | **`5.0`** | `2.0` | — | MWU `p = 1.91e-43` |
| GWS GWAS EFO traits (med) | **`15.0`** | `7.0` | `21.0` | MWU `p = 2.41e-28` |

Among the `413` candidates, **`63` have `≤50` PubMed papers** (overall median `113` papers). Prominent under-studied priority genes include `BICRAL` (`28` papers, `LOEUF = 0.127`, `mis_z = 3.14`, `83.3%` VUS, `12` mouse MP terms), `TENM2` (`36`, `0.258`, `mis_z = 4.35`, `358` VUS / `85.9%`, `63` EFO traits), `TULP4` (`36`, `0.195`, `78.3%` VUS, `17` MP), `RFX4` (`29`, `0.178`, `mis_z = 3.80`, `84.2%` VUS, `54` EFO), and `BRPF3` (`36`, `0.256`, `mis_z = 4.32`, `86.4%` VUS), alongside higher-citation candidates `RLF` (`LOEUF = 0.087`, `86.4%` VUS), `SUPT6H` (`0.080`, `mis_z = 6.82`), `MED1` (`0.172`, `17` MP, `22` EFO), `USP34` (`0.152`, `71` EFO), and `PRKDC` (`0.183`, `2,651` VUS).

![ClinVar VUS Bottleneck in Evolutionarily Constrained Human Genes](figures/vus_bottleneck_plot.png)

---

## 4. Discussion & Limitations

1. **Auditing changes conclusions.** Fixing silent ETL defects and running strict negative controls altered *both* the top-ranked gene list (`CFH`/`ATXN2`/`ZFPM2`/`MYRF` vs old transcript-inflated artifacts) and the headline claims (dropping Bridge A/B and reframing ClinVar as an orthogonal feature rather than citation-independent validation).
2. **Study-bias attenuation is real—not fatal.** Roughly 70% of the raw correlation between NPI and mouse knockout phenotypes reflects shared publication volume, yet a statistically strong residual (`partial rho = 0.165`, `p = 8.48e-24`) persists—and **Tier-1 chromatin, transcription-factor, and synaptic GO enrichments survive essentially unchanged when re-run on citation-adjusted locus leads** (`3.09–3.59×`).
3. **Remaining methodological limits:**
   - **Locus assignment:** Greedy ±500 kb clumping captures physical proximity well without chaining chromosomes, but true LD structure varies across populations and chromosomal regions (and `mapped` vs `reported` gene labels agree only moderately, `rho = 0.595`).
   - **Upstream extreme values:** `75` raw GWAS Catalog `odds_ratio` entries exceed `100` (including literal `inf` and `1.4e14`); downstream modeling should restrict to finite values and robust medians.
   - **Missense constraint:** Incorporating `mis_z` (`LoF+Mis`) into the primary production NPI would recover `96` missense-constrained pleiotropic hubs (`INSR`, `ITPR3`, `LRP4`, `PI4KA`, `TTN`) currently penalized by LoF-only scoring.
   - **VUS target size:** Normalizing by `total_alleles` controls for ClinVar testing volume, but CDS length normalization and variant-level functional predictors (e.g., AlphaMissense, SpliceAI, REVEL) would further sharpen reclassification priority.

---

## 5. Reproducibility

```powershell
# 1. Install core + analysis dependencies
pip install -r requirements-research.txt

# 2. Rebuild / import clean database (streaming compressed sources)
python -m etl.download_data
python -m etl.download_gwas
python -m etl.download_gnomad
python -m etl.download_clinvar
python -m etl.build_database
python -m etl.import_gwas
python -m etl.import_gnomad
python -m etl.import_clinvar
python -m etl.import_gene_summaries
python -m etl.import_pubmed
python -m etl.rebuild_fts

# 3. Reproduce full research pipeline
python -m research.semantic_clustering
python -m research.scoring_metric
python -m research.locus_collapsing
python -m research.clinvar_integration
python -m etl.import_pleiotropy
python -m research.go_enrichment
python -m research.bridge_go_enrichment
python -m research.sensitivity_analysis
python -m research.vus_bottleneck
python -m research.citation_bias
python -m research.bump_chart
python -m research.efo_mapping

# 4. Run integrity, API, and unit tests
pytest tests/ -v
```
