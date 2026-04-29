# Differential Gene Expression Analysis (DEA) in R 🧬📊

A comprehensive transcriptomics pipeline for the identification and visualization of differentially expressed genes (DEGs) using Bioconductor and the `limma` framework.

## Project Overview
This repository focuses on the analysis of gene expression datasets (e.g., GSE83148) to identify molecular signatures associated with chronic diseases (Chronic Hepatitis B vs. Healthy Controls). It covers the entire bioinformatics workflow from raw data retrieval to high-impact visualization of transcriptomic shifts.

## Key Features
- **Data Integration:** Seamless retrieval of expression matrices and metadata from NCBI GEO via `GEOquery`.
- **Quality Control (QC):**
    - Distribution analysis (Boxplots & Density plots).
    - Sample clustering and dimensionality reduction using **Principal Component Analysis (PCA)**.
- **Differential Expression Pipeline:**
    - Linear modeling and empirical Bayes moderation using `limma`.
    - Statistical filtering (FDR < 0.05, |log2FC| > 1).
- **High-Impact Visualization:**
    - **Volcano Plots:** Highlighting top up- and down-regulated genes.
    - **MA Plots:** Assessing the relationship between expression intensity and fold change.
    - **Refined Heatmaps:** Hierarchical clustering and z-score normalization for DEG patterns.
- **Reproducibility:** Clean, modular code structure for standardized transcriptomic reporting.

## Directory Structure
- `Expresion_Genes.R`: Full analytical pipeline from data loading to multi-panel figure generation.
- `DEA_GSE83148_CHB_vs_Control.csv`: Final list of significant DEGs with fold changes and adjusted p-values.
- `QC_Panel_GSE83148.png`: Integrated QC dashboard (PCA, Boxplots, Density).

## Requirements
- **R** (Version 4.0+)
- **Bioconductor** packages: `GEOquery`, `limma`, `Biobase`.
- CRAN packages: `tidyverse`, `pheatmap`, `ggrepel`, `ggpubr`.

## Usage
1. Execute the `Expresion_Genes.R` script to download the GSE83148 dataset.
2. Run the QC section to validate sample integrity.
3. Perform the DEA to identify genes of interest and generate publication-ready plots.

## Author
- **Leal-Mercado L.**
- *Bioinformatics and Transcriptomics Analyst*

---
*Note: This project demonstrates advanced skills in Bioconductor and high-dimensional data visualization.*
