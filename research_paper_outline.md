# Research Paper Outline: Hidden Pleiotropy Discovery

## Title Ideas
1. "A Systems Biology Approach to Genetic Pleiotropy: Mitigating Trait Inflation to Uncover Constrained Cross-Domain Hubs"
2. "The Normalized Pleiotropy Index (NPI): Separating LoF-Intolerant Regulators from Common-Variant Mega-Hubs"
3. "Beyond Raw Trait Counts: Auditing Bias, Locus Clustering, and Constraint in GWAS Pleiotropy Discovery"

## 1. Abstract
* **Background:** Genome-wide association studies (GWAS) suffer from "trait inflation," where heavily studied loci accrue hundreds of redundant phenotypic labels, obscuring which genes act as evolutionarily constrained multi-system regulators.
* **Methods:** We introduce the Normalized Pleiotropy Index (NPI), integrating `1,014,784` deduplicated, genome-wide significant (`p <= 5e-8`) human GWAS Catalog associations (`16,099` EFO-mapped traits across `25,515` categorized genes) with canonical gene-level gnomAD v4.1/v2.1.1 evolutionary constraint metrics (`pLI`, with `LOEUF` sensitivity variant). Traits are grouped into 8 medical domains using word-boundary rules, log-scaled, and combined with constraint (`50%` domain breadth, `25%` log-EFO trait count, `25%` constraint). To prevent locus/LD and ascertainment confounding, genes are clumped into **`3,690` independent loci** (greedy ±500 kb), GO enrichment is evaluated against a strict **matched human background (`GWS + gnomAD + GO`, `M = 17,185`)** split by category with BH FDR, and results are cross-validated and extended using **`324,472` GRCh38 ClinVar pathogenic/likely pathogenic variants** (`MultiOmic_NPI`: `45/20/10/25`).
* **Findings:**
  * **Constraint separates two classes of pleiotropic hubs:** Adding real gnomAD v4.1 `pLI` sharply separates **LoF-intolerant pleiotropic regulators**—such as `CFH` (`#1`, `pLI = 1.00`), `FADS2` (`#2`, `pLI = 1.00`), `JMJD1C` (`#3`, `pLI = 1.00`, `LOEUF = 0.157`; `#1` under LOEUF variant), `ATXN2` (`#4`), `ZFPM2` (`#5` locus-collapsed), and `CELSR2` (`#6` locus-collapsed)—from **LoF-tolerant common-variant mega-hubs** such as `APOE` (`#1` raw traits → `#752` NPI, `pLI = 0.00026`), `ABO` (`#2` → `#666`, `pLI = 2.3e-6`), and `SH2B3` (`#46` → `#896`, `pLI = 5.0e-15`).
  * **Citation-controlled validation:** Raw ClinVar enrichment (`Top 100`: `57.0%` vs `29.6%`, `OR = 3.16×`, `p = 1.75e-08`; `Top 1,000`: `OR = 2.85×`, `p = 4.30e-41`) **collapses after controlling for `log1p(pubmed_count)`** (`raw rho = 0.305` → `partial rho = -0.029`, `p = 0.075`), so ClinVar is treated as an orthogonal feature inside `MultiOmic_NPI` (`rho = 0.9885` vs GWAS-only; ClinVar alone `rho = 0.2234`) rather than citation-independent validation. By contrast, **NPI still predicts mouse KO phenotype breadth after citation control** (`Multi-Omic NPI → Mouse MP`: `raw rho = 0.569` → `partial rho = 0.165`, `p = 8.48e-24`).
  * **Tier-1 transcriptional/chromatin enrichment survives strict controls:** Even after **PLINK-style greedy ±500 kb locus clumping** (`25,515` genes → `3,690` independent loci), matching the GO background strictly to `GWS + gnomAD + GO` (`M = 17,185`, `N = 991`), **and** re-running on **top 1,000 citation-adjusted locus leads (`N = 913`)**, enrichment holds nearly unchanged: `TF activity` **`3.29×`** (`q = 8.20e-29`), `chromatin` **`3.09×`** (`q = 1.20e-41`), `RNA pol II transcription` **`2.66×`** (`q = 4.87e-35`), `glutamatergic synapse` **`3.15×`** (`q = 1.36e-20`), and `postsynaptic density` **`3.59×`** (`q = 1.01e-12`).
  * **Tier-2 domain-specific bridges do not survive locus collapsing:** Under GWAS-matched `GO Process` background (`M = 16,175`) and automatic locus-artifact flagging, **all 3** Bridge A (`Brain-Heart-Immune`, `n = 39` genes → **`3` independent loci**) enrichments (`homophilic cell-cell adhesion`, `nervous system development`, `cell adhesion`) trace to **`loci = 1`** (`PCDHA*` cluster at `chr5:140.71Mb`). **Bridge B** (`Metabolism-Cancer-Brain`, `n = 65` genes → **`9` independent loci**) has **no significant terms** before or after locus collapsing (`lowest q = 0.271`).

## 2. Introduction
* **The GWAS Bottleneck:** Trait inflation, redundant reporting nomenclature (`41,855` reported strings vs `16,099` EFO terms), non-genome-wide-significant hits, and physical gene clustering confound naïve pleiotropy counts.
* **The Need for Normalization & Auditing:** Data-quality audits matter as much as scoring formulas. Earlier iterations of this pipeline suffered from transcript-level join inflation (`8.05×`), missing v4.1 `pLI` column mapping (`lof.pLI`), and cross-species GO background pollution (`150,650` symbols instead of `20,360` human genes)—all corrected here.
* **Objective:** Build an auditable, human-only pleiotropy ranking and explicitly test how robust candidate hubs and pathway enrichments are to constraint weighting, multiple-testing correction, and physical locus clustering.

## 3. Methods
* **Data Integration & Quality Controls:**
  * **GWAS Catalog:** `1,195,563` deduplicated human associations (`47,762` exact duplicates removed; `94,888` OR and `894,401` beta coefficients separated using 95% CI text). Filtered to `1,014,784` genome-wide significant rows (`p <= 5e-8`).
  * **gnomAD Constraint:** Exactly 1 canonical/MANE Select record per gene per version (`v4.1`: `18,169` genes, `17,926` non-null `lof.pLI`; `v2.1.1`: `18,937` genes, `18,576` non-null `oe_lof_lower`).
  * **ClinVar Integration & Out-of-Sample Validation (`research/clinvar_integration.py`):** `324,472` GRCh38-only pathogenic/likely pathogenic variants (`4,805` overlapping GWAS genes; `1,047` gain ≥1 new medical domain). Top GWAS-only NPI locus leads are strongly enriched for carrying Mendelian ClinVar variants (`Top 100`: `57.0%` vs `29.6%`, `OR = 3.16×`, `p = 1.75e-08`; `Top 1,000`: `47.3%` vs `24.0%`, `OR = 2.85×`, `p = 4.30e-41`, MWU `p = 1.68e-42`). Adding ClinVar (`45%` union domains + `20%` log-GWAS EFO + `10%` log-ClinVar conditions + `25%` constraint) maintains global stability (`rho = 0.9885`) while surfacing classic Mendelian pleiotropic hubs (`TP53 #52→#2`, `PTPN11 #77→#8`, `CHD7 #234→#15`, `TSC2 #1422→#101`, `FBN1 #986→#109`, `LMNA #420→#36`).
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
* **Sensitivity, Missense (`mis_z`) & Constraint Separation (`n = 25,515` genes):**
  * Spearman correlation vs Base NPI: `Sqrt` (`rho = 0.9984`), `NoScale` (`0.9965`), `D30` (`0.9857`), `D70` (`0.9837`), `LoF+Mis` (`0.9755`), `LOEUF` (`0.9374`), `Domains` (`0.8959`), `RawOnly` (`0.8232`).
  * Novel constrained candidates are highly stable: `FADS2` (`#2` base / `#2` LoF+Mis / `#6` LOEUF / `#3` raw), `JMJD1C` (`#3` / `#3` / `#1` LOEUF / `#15` raw), `CELSR2` (`#7` / `#7` / `#13` LOEUF / `#22` raw), `TCF7L2` (`#14` / `#14` / `#59` LOEUF / `#115` raw).
  * **Missense-only blind spot quantified:** `96` missense-constrained, LoF-tolerant hubs (`pLI < 0.5`, `mis_z > 3.0`, `≥20` EFO traits) jump a **median `+2,320` ranks** under `LoF+Mis` (`ITPR3 #1,562→#183`, `INSR #3,132→#568`, `TTN #3,644→#622`, `PI4KA #4,560→#1,430`, `LRP4 #5,429→#1,786`).
  * Famous LoF-tolerant hubs drop dramatically under NPI: `APOE` (`#1` raw → `#752` base, `#264` LOEUF), `ABO` (`#2` raw → `#666` base, `#285` LOEUF), `SH2B3` (`#46` raw → `#896` base, `#414` LOEUF).
* **Citation-Bias Control (`research/citation_bias.py`, `gene2pubmed.gz`: `163,285` human genes / `3.38M` citations):**
  * Publication count correlates strongly with `mouse_mp_count` (`rho = 0.7467`), `clinvar_distinct_conditions` (`0.4737`), and `multi_omic_npi` (`0.4430`), and more weakly with `total_efo_traits` (`0.2814`).
  * **Partial correlations controlling for `log1p(pubmed_count)` (`3,690` locus leads):**
    * `GWAS NPI → ClinVar conditions`: raw `rho = 0.3052` → **partial `rho = -0.0293` (`p = 0.075`, NOT significant)** — honest finding showing ClinVar overlap is largely driven by study intensity.
    * **`GWAS NPI → Mouse KO MP terms`:** raw `rho = 0.5162` → **partial `rho = 0.1187` (`p = 4.75e-13`)** (survives!).
    * **`Multi-Omic NPI → Mouse KO MP terms`:** raw `rho = 0.5688` → **partial `rho = 0.1645` (`p = 8.48e-24`)** (survives!).
  * **Top citation-adjusted hubs:** `MYRF` (`60` papers, `#7→#1`), `ZFPM2` (`122`, `#6→#2`), `CELSR2` (`93`, `#13→#3`), `KANSL1` (`91`, `#19→#4`), `CUX2` (`40`, `#75→#5`), `AUTS2` (`94`, `#28→#6`), `SLC24A3` (`24`, `#144→#8`), `NALF1` (`27`, `#134→#9`). Famous mega-studied genes drop (`TP53`: `20,413` papers, `#2→#495`; `APOE`: `5,646` papers, `#708→#3,238`).
  * **`63/413` VUS-bottleneck genes have `≤50` PubMed papers** (led by `BICRAL` `28`, `TENM2` `36`, `TULP4` `36`, `RFX4` `29`, `BRPF3` `36`).
* **Official EFO/MONDO Ontology Validation (`research/efo_mapping.py`, `data/efo.obo`: `305,318` names/synonyms, `84,689` parent links):**
  * `13,507/14,688` (`92.0%`) unique EFO strings match in OBO; `2,297` (`15.6%`) map directly to the 8 domain roots (stricter than regex: `187` vs `595` genes at `8/8`).
  * **Strong agreement:** Trait-level mean Jaccard = **`0.788`** (`n = 3,634`); gene-level domain breadth Spearman **`rho = 0.8408`** (`29,339` genes, mean Jaccard = **`0.601`**). Benchmark hubs agree at **Jaccard `0.88–1.00`** (`FADS2`, `ATXN2`, `ABO` = `1.00`; `CFH`, `JMJD1C`, `ZFPM2`, `CELSR2`, `TRPS1`, `HNF1A`, `TP53`, `APOE` = `0.88`).
* **Global Functional Enrichment (Top 1,000 Independent Locus Leads; Matched `GWS + gnomAD + GO` Background `M = 17,185`, `N = 991`, `6,145` terms):**
  * **Process:** `GO:0045944` positive regulation of transcription by RNA pol II (`3.09×`, `q = 5.84e-43`), `GO:0006357` regulation of transcription by RNA pol II (`2.59×`, `q = 1.06e-35`), `GO:0045893` positive regulation of DNA-templated transcription (`3.21×`, `q = 1.51e-31`)
  * **Function:** `GO:0003700` DNA-binding transcription factor activity (`3.18×`, `q = 5.52e-29`), `GO:0000978` RNA pol II cis-regulatory region sequence-specific DNA binding (`2.55×`, `q = 2.30e-24`); generic `protein binding` falls to `1.16×` (`q = 7.38e-19`)
  * **Component:** `GO:0000785` chromatin (`3.00×`, `q = 1.16e-42`), `GO:0005654` nucleoplasm (`1.95×`, `q = 1.16e-42`), `GO:0005634` nucleus (`1.59×`, `q = 9.17e-39`), `GO:0098978` glutamatergic synapse (`3.26×`, `q = 1.53e-24`), `GO:0014069` postsynaptic density (`3.65×`, `q = 1.58e-14`)
* **Locus Clumping & Gene-Source Sensitivity (`research/locus_collapsing.py`):**
  * Greedy ±500 kb clumping collapses `25,515` genes → **`3,690` independent loci** (largest: MHC/HLA `chr6:31.63Mb`, `101` genes). Known clusters collapse cleanly: `FADS2` (`chr11:61.83Mb`, lead, absorbs `FADS1`/`FADS3`), `CELSR2` (`chr1:109.27Mb`, lead, absorbs `PSRC1`/`SORT1`), and all `16` `PCDHA*` genes (`chr5:140.71Mb`).
  * Top 10 independent locus leads: `CFH`, `FADS2`, `JMJD1C`, `ATXN2`, `ZFPM2`, `CELSR2`, `TRPS1`, `HNF1A`, `SUFU`, `SIK3`.
  * `mapped` (`889,743` GWS assoc, `27,737` genes) vs `reported` (`125,041` assoc, `15,722` genes) correlate only moderately across `14,120` shared genes (`EFO traits rho = 0.5951`, `domains rho = 0.4939`).
* **Multi-Omic ClinVar GRCh38 Validation & Ablation (`research/clinvar_integration.py`):**
  * **Independent Cross-Validation (`3,690` independent locus leads):**
    * Top `100` GWAS-only NPI vs rest: **`57.0%`** vs `29.6%` ClinVar+ (`OR = 3.16×`, Fisher `p = 1.75e-08`, MWU `p = 3.44e-11`)
    * Top `500` vs rest: **`50.4%`** vs `27.1%` (`OR = 2.73×`, Fisher `p = 2.62e-24`, MWU `p = 6.48e-28`)
    * Top `1,000` vs rest: **`47.3%`** vs `24.0%` (`OR = 2.85×`, Fisher `p = 4.30e-41`, MWU `p = 1.68e-42`)
  * **Ablation vs GWAS-only NPI:** Multi-Omic NPI (`pLI`) `rho = 0.9885`, Multi-Omic (`LOEUF`) `rho = 0.9281`, ClinVar conditions alone `rho = 0.2234` (orthogonal Mendelian signal).
  * **Top Multi-Omic NPI Hubs:** `CFH` (`#1`), `TP53` (`#52→#2`, `114` conditions), `ATXN2` (`#3`), `HNF1A` (`#4`, `15` conditions), `TRPS1` (`#5`, `13`), `ZFPM2` (`#6`), `MYRF` (`#7`), `PTPN11` (`#77→#8`, `54`), `FOXP1` (`#9`), `SUFU` (`#10`), `PIK3R1` (`#11`), `ARID1A` (`#12`), `CELSR2` (`#13`), `TCF4` (`#14`), `CHD7` (`#234→#15`, `26`).
  * **Biggest Risers into Top 200:** `TSC2` (`+1,321`, `5→8` domains, `1,379` P/LP), `FBN1` (`+877`, `70` conditions, `3,474` P/LP), `LMNA` (`+384`, `56` conditions), `KIT` (`+363`), `BMPR2` (`+344`), `SETD2` (`+325`), `PKD1` (`+284`, `2,097` P/LP).
* **ClinVar VUS-Bottleneck Discovery (`research/vus_bottleneck.py`):**
  * Normalizing by `total_alleles` identifies **`413` severely constrained genes** (`v4.1 LOEUF < 0.35`, `pLI > 0.9`, `≥50` VUS, `VUS/total_alleles ≥ 0.50`, `≤2` GRCh38 P/LP) vs `409` constrained-established (`≥10` P/LP) and `3,840` tolerant high-VUS controls.
  * Compared against tolerant high-VUS genes under the *same* allele/VUS filter, VUS-bottleneck genes show dramatically stronger biological impact: **mouse mortality/embryo terms `64.2%` vs `16.8%` (`OR = 8.85×`, `p = 6.91e-89`)**, **any mouse KO `86.7%` vs `64.2%` (`OR = 3.63×`, `p = 6.56e-23`)**, **`mis_z` `2.78` vs `0.28` (`p = 1.64e-188`)**, and **GWS EFO traits `15` vs `7` (`p = 2.41e-28`)**—while having `4.8×` fewer total ClinVar alleles submitted (`med 151 vs 720`, `p = 1.03e-94`).
  * Top candidates include `RLF` (`LOEUF = 0.087`, `86.4%` VUS, `0` P/LP), `BICRAL` (`0.127`, `83.3%`, `12` mouse MP), `SUPT6H` (`0.080`, `mis_z = 6.82`), `MED1` (`0.172`, `81.5%`, `17` MP, `22` EFO), `USP34` (`0.152`, `71` EFO), `RPRD2` (`0.145`, `45` EFO), `TENM2` (`0.258`, `85.9%`, `63` EFO), and `MAP1A` (`0.277`, `88.5%`, `43` EFO).
* **Domain-Specific Bridge Enrichment (`exact 3 domains`, GWAS-matched `GO Process` `M = 16,175`):**
  * **Bridge A (`Brain-Heart-Immune`, `n = 39` genes → `3` independent loci):** All 3 gene-level hits flagged `[CLUSTER ARTIFACT]` (`k = 12`, `loci = 1`); **0 terms survive** after locus collapsing.
  * **Bridge B (`Metabolism-Cancer-Brain`, `n = 65` genes → `9` independent loci):** **0 significant terms** before (`lowest q = 0.271`) or after locus collapsing.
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
5. [x] **LD/Locus Collapsing & Matched GO Enrichment:** Greedy ±500 kb clumping (`25,515` genes → `3,690` loci), `reported` vs `mapped` sensitivity check, matched `GWS + gnomAD + GO` background split across `Process`/`Function`/`Component`, and automatic cluster-artifact detection in Bridge A/B.
6. [x] **ClinVar GRCh38 Integration & Cross-Validation:** Multi-Omic NPI (`45/20/10/25`), Fisher/MWU validation across `3,690` independent locus leads (`OR = 2.73–3.16×`), ablation plot (`results/clinvar_ablation_plot.png`).
7. [x] **Normalized VUS-Bottleneck Analysis:** `413` constrained high-VUS / low-P/LP genes validated against tolerant high-VUS controls (`mouse mortality/embryo OR = 8.85×`, `results/vus_bottleneck_candidates.csv` & `results/vus_bottleneck_plot.png`).
8. [x] **Missense (`mis_z`), Citation-Bias (`gene2pubmed`), Bump Chart, Citation-Adjusted GO Test, and EFO Ontology Validation:** `LoF+Mis` rescues `96` missense-only hubs (`+2,320` median rank); citation-bias control shows `NPI → Mouse KO` survives (`partial rho = 0.165`, `p = 8.48e-24`) while `GWAS NPI → ClinVar` does not (`partial rho = -0.029`, `p = 0.075`); Tier-1 GO enrichments survive citation-adjusted top 1,000 locus leads (`3.09–3.59×`); official EFO/MONDO hierarchy validates regex domain breadth (`rho = 0.8408`, benchmark Jaccard `0.88–1.00`).
9. [ ] **Biological Case Studies:** Literature validation for top under-studied hubs (`MYRF`, `ZFPM2`, `CELSR2`, `KANSL1`, `CUX2`, `AUTS2`) and VUS-bottleneck genes (`BICRAL`, `TENM2`, `TULP4`, `RFX4`, `RLF`, `SUPT6H`). *(Full narrative draft now lives in [docs/research_report.md](docs/research_report.md).)*
