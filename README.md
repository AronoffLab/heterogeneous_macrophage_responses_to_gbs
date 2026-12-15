# Single-Cell Transcriptomics Reveals That Bulk Inflammatory Responses of Model Macrophages to Group B Streptococcus Arise From a Minority of Activated Cells
#### Kyle Firestone, Lisa M. Rogers, David M. Aronoff


## Abstract
Macrophages of the placenta and extraplacental membranes are frontline defenders against perinatal pathogens such as Streptococcus agalactiae (Group B Streptococcus, GBS). Because primary intrauterine macrophages are difficult to obtain, reproductive immunologists frequently model them with the clonal, 
human macrophage-like THP-1 cell line, measuring responses at the population level by supernatant assay or bulk RNA sequencing. Whether such a clonal population responds uniformly to bacteria, an assumption implicit in these approaches, remains poorly defined. Here cells were interrogated at the single 
cell level via scRNA-seq. GBS elicited a canonical population-level inflammatory response, with significantly increased IL-8, IL-1β, and TNF and 163 upregulated genes by pseudobulk analysis, enriched for immune response pathways. At single-cell resolution, however, only 15.3% of exposed cells met a defined 
inflammatory gene signature threshold. Activated cells partitioned into 5 subclusters spanning distinct phases of the response, from acute interferon and cytokine signaling to post-peak, cell cycle-associated states, with significant predicted intercellular signaling.

## Code
This repository contains all R code used to process, clean, analyze and plot data for this manuscript. Raw and processed data necessary to run scripts can be found at:

* [GEO Accession# GSE350619](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE350619)

### Usage
Scripts are intended to be run in order as designated by script prefix as some scripts rely on outputs of previous scripts. The main.R script can be used to sequentially run all scripts in a single job if desired. To run scripts, extract data from GEO to the 'data' subfolder.

### Package Versions
| Package | Version |
| ------- | ------- |
| CellChat | 2.2.0 |
| circlize | 0.4.16 |
| cowplot | 1.1.3 |
| DoubletFinder | 2.0.6 |
| edgeR | 4.4.2 |
| fgsea | 1.32.4 |
| ggalluvial | 0.12.6 |
| ggplotify | 0.1.3 |
| ggrepel  | 0.9.6 |
| grid | 4.4.2 |
| gridGraphics | 0.5.1 |
| latex2exp | 0.9.6 |
| Matrix | 1.7.1 |
| NMF | 0.28 |
| patchwork | 1.2.3 |
| pheatmap | 1.0.13 |
| RColorBrewer | 1.1.3 |
| reshape | 0.8.10 |
| scales | 1.4.0 |
| Seurat | 5.1.0 |
| tidyverse | 2.0.0 |
