# Treg translation reserve: analysis code

Code and derived data for:

> Ladino G, *et al.* CD4+ regulatory T cells maintain a translational reserve that is remodeled during LPS-driven inflammation.

This repository holds the public-data analyses in the paper: the 100-gene translational-control module, its STRING interaction network, the over-representation analysis (ORA), the DICE T cell heatmap and the reanalysis of the Lawlor *et al.* 2021 CITE-seq data. The flow cytometry (FCS) files are deposited separately on Zenodo.

---

## Repository layout

```
├── README.md
├── LICENSE
├── .gitignore
├── gene_module/
│   ├── module_genes_100.csv
│   └── module_genes_90.csv
├── STRING/
│   ├── string_functional_annotations_100_nodes.tsv
│   └── string_protein_annotations_100_nodes.tsv
├── ORA/
│   ├── FigS_ORA_msigdbr.R
│   └── outputs/
├── DICE/
│   ├── Fig4B_DICE_Tcell_heatmap.R
│   └── outputs/
├── CITEseq_reanalysis/
│   ├── Lawlor2021_translation_module.R
│   ├── Lawlor2021_figure_panels.R
│   └── lawlor_module_out/
│       └── figures/
```

---

## 1. Gene module (`gene_module/`)

Two gene lists:

| File | Genes | Used in |
|---|---|---|
| `module_genes_100.csv` | Full curated module (also Supplementary File 1, where column H marks the 90 genes used for CITE-seq) | STRING, ORA, DICE (sections 2–4) |
| `module_genes_90.csv` | The 100 minus the 10 Treg identity genes (the "translation module") | CITE-seq reanalysis (section 5) |

The Treg identity genes are left out of the CITE-seq module because they mark lineage and activation state rather than translational machinery; they are tested there as a separate sub-module. `module_genes_90.csv` has an extra column, `in_Lawlor2021_dataset`: BOP1 is absent from that dataset, so 89 of the 90 genes were available.

Columns of both files:

| Column | Content |
|---|---|
| `gene_symbol` | HGNC symbol |
| `ensembl_id` | Ensembl gene ID (used to match genes in DICE) |
| `functional_group` | Group used to order and annotate the heatmaps |

Genes per group:

| Group | n |
|---|---|
| Treg identity | 10 |
| Treg translation (Treg-associated transcription factors) | 10 |
| mTOR pathway | 12 |
| mTORC1 effectors | 8 |
| MYC axis | 8 |
| 60S large subunit (RPs) | 20 |
| 40S small subunit (RPs) | 15 |
| Translation factors | 10 |
| Ribosome biogenesis | 7 |
| **Total** | **100** |

The "Treg translation" group is a set of genes, not a cell type: it holds transcription factors linked to Treg quiescence and differentiation (BACH2, FOXO1, FOXO3, TCF7, LEF1, KLF2, ID2, ID3, PRDM1, BATF).

---

## 2. STRING network (`STRING/`)

The 100 module genes were entered into the STRING web tool (https://string-db.org) as a multiple-protein search for *Homo sapiens*. All 100 genes mapped to STRING proteins (100 nodes). These are STRING's own exports, unchanged; no script was used.

| Setting | Value |
|---|---|
| STRING version | 12.5 |
| Organism | *Homo sapiens* (taxon 9606) |
| Minimum required interaction score | 0.4 (medium confidence) |
| Functional enrichment FDR stringency | 5% |

Neither export records the STRING version or settings, which is why they are listed in the table above.

**`string_functional_annotations_100_nodes.tsv`**: per-protein annotations for the 100 nodes (39,173 rows). This is not an enrichment test: each row is one term that annotates one protein, with no p-values or FDR.

| Column | Content |
|---|---|
| `#node` | Gene symbol |
| `identifier` | STRING protein ID (`9606.ENSP…`) |
| `category` | Annotation source |
| `term ID` | Term accession (e.g. GO:0000271, M5890) |
| `term description` | Term name |

Rows per annotation source:

| Source | Rows | Source | Rows |
|---|---|---|---|
| GO Process | 11,002 | STRING clusters | 1,017 |
| Monarch | 5,239 | DISEASES | 763 |
| GWAS | 4,693 | KEGG | 651 |
| TISSUES | 3,538 | UniProt Keywords | 573 |
| GO Component | 3,059 | InterPro | 511 |
| Reactome | 2,674 | Hallmark | 96 |
| COMPARTMENTS | 2,076 | SMART | 86 |
| GO Function | 1,918 | Pfam | 74 |
| WikiPathways | 1,203 | | |

**`string_protein_annotations_100_nodes.tsv`**: one row per node (100 rows).

| Column (in data order) | Content |
|---|---|
| 1 | Gene symbol |
| 2 | STRING protein ID (`9606.ENSP…`) |
| 3 | Protein description (UniProt-derived summary) |
| 4 | SMART domain-summary URL |
| 5 | Other names and aliases (PDB IDs, EC numbers, alternative symbols) |

Note: in this file STRING's header row lists `domain_summary_url` before `annotation`, but the data hold the protein description in column 3 and the URL in column 4. The file is deposited as exported; read it by column position.

Every one of the 100 module genes appears in both files, so all 100 mapped to a STRING protein.

Cite STRING as: Szklarczyk D, *et al.* The STRING database in 2025: protein networks with directionality of regulation. *Nucleic Acids Res* 53:D730–D737 (2025). doi: 10.1093/nar/gkae1113

---

## 3. Over-representation analysis (`ORA/`)

**Script:** `FigS_ORA_msigdbr.R`

**What it does:** tests the 100-gene module against MSigDB gene sets with a one-sided hypergeometric test and Benjamini–Hochberg correction, then plots a selected panel of pathways.

| Setting | Value |
|---|---|
| Gene sets | MSigDB 2026.1.Hs via `msigdbr` 26.1.1: Hallmark (50), Reactome (1,839), GO:BP (7,538); 9,427 sets in total |
| Set size filter | 10–2,000 genes |
| Background | 18,771 genes (union of genes in the three collections) |
| Module genes found | 100 of 100 |

**Run:** open the script in RStudio, set the working directory to the script's folder, then Source.

**Outputs (`outputs/`):** `ORA_all_significant.csv` (all sets with FDR < 0.05), `ORA_panel24_results.csv` (the plotted pathways), `ORA_panel24_dotplot.pdf/.png/.svg`, `ORA_run_info.txt` (R, msigdbr and MSigDB versions, set counts, background size).

---

## 4. DICE T cell heatmap (`DICE/`)

**Script:** `Fig4B_DICE_Tcell_heatmap.R`

**Data source:** DICE (Database of Immune Cell Expression, eQTLs and Epigenomics; Schmiedel *et al.*, *Cell* 2018; https://dice-database.org). Bulk RNA-seq of sorted human immune cell populations.

**Input:** `mean_tpm_merged.csv`: mean TPM per cell type, one row per Ensembl gene ID, one column per DICE population.
- DICE data downloaded: February 23, 2022
- DICE release: DICE-DB 1
- Genome build: GRCh37.p19
- [Either: included here under DICE's terms of use / or: not redistributed; download it from the DICE website]

**What it does:**
1. Selects the 100 module genes by Ensembl ID.
2. Keeps 11 T cell populations: naive Treg, memory Treg, naive CD4, activated naive CD4, Th1, Th2, Th17, Th1/17, Tfh, naive CD8, activated naive CD8.
3. Transforms to log2(TPM + 1).
4. Converts each gene to a z-score across the 11 populations (R `scale()`, sample SD with n − 1).
5. Draws the heatmap, with genes grouped as in `module_genes_100.csv`.

**Note on WDR12:** the original panel lacked WDR12 (ENSG00000138442) because of a gene-ID mapping gap. It is present in the DICE input, and the script includes it by default (`INCLUDE_WDR12 <- TRUE`). For the other 99 genes, the TPM values the script uses match the original panel's values exactly.

**Run:** put the script in the same folder as `mean_tpm_merged.csv`, set the working directory to that folder, then Source. If the input isn't found, the script opens a file picker.

**Outputs (`outputs/`):**
- `DICE_Tcell_heatmap.pdf/.png/.svg`
- `DICE_Tcell_zscores.csv` (the matrix behind the figure)
- `DICE_sessionInfo.txt`

---

## 5. CITE-seq reanalysis (`CITEseq_reanalysis/`)

**Script:** `Lawlor2021_translation_module.R`

**Data source:** Lawlor N, *et al.* Single cell analysis of blood mononuclear cells stimulated through either LPS or anti-CD3 and anti-CD28. *Front Immunol* 12:636720 (2021). Human Cell Atlas project efea6426-510a-4b60-9a19-277e52bfa815 (CC BY 4.0). These data are not redistributed here; download them from the HCA Data Portal.

Files used: `CZI.PBMC.RNA.matrix.Rds`, `CZI.PBMC.ADT.matrix.Rds`, `CZI.PBMC.HTO.matrix.Rds`, `CZI.PBMC.cell.annotations.csv`. Only two of the dataset's conditions are analysed: medium alone ("Baseline": complete RPMI, 10% FBS) and LPS alone (10 ng/ml), both for 24 h with no IL-2.

**What it does:**
1. Keeps singlets in the two conditions: cells with an HTO call of exactly "Baseline" or "LPS" (not Multiplet, Negative or Empty), a demuxlet singlet (SNG) call and a cell-type label. This leaves 10,639 of 88,192 medium/LPS cells, from 10 donors.
2. Maps Ensembl IDs to gene symbols with `org.Hs.eg.db` (22,935 of 32,738 IDs mapped; 48 duplicate symbols merged).
3. Groups the authors' cell-type labels: CD4 T (naive + memory), CD8 T (naive + memory), monocytes (CD14), B cells and NK cells. Within CD4 T, cells called as Tregs (FOXP3 RNA+, or CD25 protein in the top 10% of CD4 T cells and CD127 protein below the CD4 median; 327 cells) are separated out, so the CD4 group is "CD4 conventional".
4. Builds pseudobulk counts (sum of raw counts) per donor × condition × cell group, keeping samples with at least 20 cells (99 samples). Normalises to log2(CPM + 1).
5. For each module and cell group, calculates the LPS − medium log2 fold change of each gene within each donor, then averages across the module's genes to give one value per donor. Only genes with mean CPM ≥ 1 in that cell group are used.
6. Tests the per-donor values against 0 (paired t-test, one value per donor), with Benjamini–Hochberg correction across all module × cell group tests.
7. Compares each module with 1,000 random sets of the same size, drawn from the expressed genes in the same cell group (`set.seed(1)`), and reports the module's percentile.

Tregs could not be analysed: fewer than 3 donors had at least 20 Tregs in both conditions.

**Module definition in this analysis.** The "translation module" (`Translation_module_all`) is the 100-gene module minus the 10 Treg identity genes, i.e. 90 genes. BOP1 is absent from the dataset, so 89 genes were available; after the expression filter, 89 were used in monocytes and NK cells and 88 in B cells, CD4 conventional and CD8 T cells. The nine sub-modules are also tested individually.

**Key result (from `05_module_stats.csv`):**

| Cell group | Donors | Fold change (LPS / medium) | Mean log2 FC | BH p | Random-set percentile |
|---|---|---|---|---|---|
| Monocytes | 10 | 0.54 | −0.89 | 1.2 × 10⁻⁷ | 0 |
| CD4 conventional | 10 | 0.99 | −0.02 | 0.59 | 1.7 |
| CD8 T | 10 | 0.98 | −0.04 | 0.34 | 7.3 |
| NK cells | 8 | 1.06 | 0.08 | 0.37 | 33.5 |
| B cells | 6 | 1.07 | 0.10 | 0.58 | 4.0 |

The random-set percentile compares the module with size-matched random sets of expressed genes. The random sets are not matched for expression level, and the module is dominated by very highly expressed ribosomal protein genes, so this comparison is a rough check only.

**Settings at the top of the script (used for the published run):**
```r
COL_CONDITION <- "HTO_Barcodes"
COL_DONOR     <- "Donor_of_Origin"
COL_CELLTYPE  <- "Celltype_Annotation"
LEVEL_MEDIUM  <- "Baseline"
LEVEL_LPS     <- "LPS"
MIN_CELLS     <- 20
WORK_DIR      <- "."   # edit to the folder with the downloaded HCA files
```

**Run:** set `WORK_DIR` (or leave it as `"."`), then Source. If no `.Rds` files are found there, the script opens a folder picker in RStudio. The full RNA matrix (32,690 genes × 282,528 cells) is loaded into memory, so use a machine with ample RAM.

**Outputs (`lawlor_module_out/`, written next to the HCA data; copied here without the data):**

| File | Content |
|---|---|
| `00_setup_log.txt` | Files, columns and labels detected; filter counts |
| `00_celltype_to_group_map.csv` | Authors' cell-type labels → analysis groups |
| `01_cell_counts.csv` | Cells per donor × condition × group |
| `02_module_gene_coverage.csv` | Genes per module and how many are in the dataset |
| `03_pseudobulk_log2CPM_module_genes.csv` | log2 CPM of module genes per pseudobulk sample |
| `04_module_log2FC_per_donor.csv` | Per-donor module log2 FC (input to the stats) |
| `05_module_stats.csv` | Fold change, paired t-test, BH p and random-set comparison per module × group |
| `06_translation_module_by_celltype.pdf` | Quick-look plot of the translation module per group |
| `07_submodule_heatmap.pdf` | Quick-look heatmap of sub-module log2 FC |
| `08_sessionInfo.txt` | R and package versions |

**Figure panels:** `Lawlor2021_figure_panels.R` redraws the published panels (translation module by cell group; sub-module heatmap) from `04` and `05` into `lawlor_module_out/figures/`. Stars are BH-adjusted p (* < 0.05, ** < 0.01, *** < 0.001). The heatmap shows the eight translation sub-modules; the Treg identity sub-module is in `05` but not plotted.

---

## Software

- R 4.5.2. Exact versions are recorded in each analysis's outputs: `ORA_run_info.txt`, `DICE_sessionInfo.txt`, `08_sessionInfo.txt` and `figures/figure_sessionInfo.txt`.
- Main packages: ggplot2, dplyr, tidyr, svglite, msigdbr, Matrix, org.Hs.eg.db, AnnotationDbi.

Install the CRAN packages with:
```r
install.packages(c("ggplot2", "dplyr", "tidyr", "svglite", "msigdbr", "Matrix"))
```
And the Bioconductor packages with:
```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("org.Hs.eg.db", "AnnotationDbi"))
```

---

## Use of AI tools

The R scripts in this repository were written with the help of Claude (Anthropic). The authors checked the outputs and take responsibility for the analyses.

---

## License

Code: MIT License (see `LICENSE`). Derived data tables: CC BY 4.0. Third-party data (DICE, the Lawlor *et al.* dataset, MSigDB, STRING exports; STRING is CC BY 4.0) remain under their original terms.

## Citation

If you use this code, please cite the paper above and the archived release on Zenodo.

## Contact

Arit Ghosh, Ph.D. (corresponding author), aghos@udel.edu
