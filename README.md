# Sheep_Rumen
# Microbial single-cell RNA-seq analysis pipeline

This repository contains the code used in the manuscript **Single-cell transcriptomics reveals metabolic cooling and intra-species trade-offs as drivers of rumen thermotolerance** for processing and analyzing microbial single-cell RNA-seq data.

## Overview

Raw paired-end FASTQ files were processed using a custom pipeline based on the **smRandom-seq workflow** to extract 20-bp cell barcodes, 8-bp UMIs, and cDNA sequences. Taxonomic classification was performed with **Kraken2 (v2.1.3)** against a curated reference derived from the **Sheep Rumen Genome Catalogue v1.0**, excluding genomes assigned to *Nanosyncoccus*, *RF16*, and *UBA2834*. Species supported by ≥5 reads per sample were retained to build sample-specific reference genomes.

Reads were aligned and quantified using **STAR (v2.7.10b)** and **STARsolo** in `CB_UMI_Simple` mode. Gene-level counts were generated in `GeneFull` mode with reverse-strand specificity. Cells were ranked by total UMI counts, and the top 5,000 cells per sample were retained.

Count matrices were analyzed in **R (v4.2.2)** using **Seurat (v4.3.0)**. Cells were filtered based on UMI thresholds and integrated across samples. Species- and genus-level compositions were summarized, and between-group (HR vs HS) comparisons were performed using Bray–Curtis dissimilarity, PCoA, PERMANOVA, and Wilcoxon tests.

Dimensionality reduction was performed using PCA, Louvain clustering, and UMAP. Differential gene expression was analyzed using the Wilcoxon rank-sum test. Species-specific subclustering and pseudotime analyses were conducted using **Monocle2**.

## Reference

- smRandom-seq protocol: https://github.com/WangycLab/smRandom-seq-protocol
