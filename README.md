# HEK293 Multiomics Pipeline

## Integrating UTRdb, TTDB and PaxDB to investigate relationships between 3′UTR length, mRNA stability and protein abundance in human cells

**Author:** Maria Victorova, with guidance from ChatGPT 5.5
#This is my first R coding experience, I have not done it before and heavily relied on ChatGPT for coding help. If you find any errors, please let me know by email: m.victorova@uq.edu.au
---

## Overview

This repository contains a fully reproducible bioinformatics workflow for integrating three publicly available databases:

- **UTRdb** – human 3′ untranslated region (3′UTR) annotations
- **TTDB (Transcriptome Turnover Database)** – mRNA half-life measurements
- **PaxDB** – protein abundance measurements

The pipeline produces an integrated multiomics dataset linking:

- Gene names
- 3′UTR lengths
- mRNA half-lives
- Protein abundances
- Translation metrics
- Gene Ontology (GO) functional annotations

It also generates publication-quality figures, statistical analyses, and supplementary tables.

---

# Project structure

```
HEK293_UTR_Multiomics_Pipeline/

├── data/
├── scripts/
├── figures/
├── results/
│   ├── tables/
│   ├── statistics/
│   └── exported_data/
├── docs/
├── run_pipeline.R
└── README.md
```

---

# Data sources

## UTRdb (https://utrdb.cloud.ba.infn.it/utrdb/index_107.html)

Human GRCh38 UTR annotations

Input file:

```
Homo_sapiens.GRCh38.107.utrs.gz
```

---

## TTDB

Transcriptome Turnover Database (https://sysbio.gzzoc.com/ttdb/index.html)

HEK293 wild-type datasets:

- Study 24417896
- Study 29438994
- Study 34615539

---

## PaxDB (https://pax-db.org/species/9606)

Integrated protein abundance dataset

Input file:

```
9606-iBAQ_HEK293_Geiger_2012_uniprot.txt
```

---

# Pipeline workflow

The analysis consists of eleven scripts:

| Script | Description |
|---------|-------------|
|01_packages.R|Load packages and create folders|
|02_read_UTRdb.R|Import and process UTRdb|
|03_read_TTDB.R|Import TTDB|
|04_read_PaxDB.R|Import PaxDB|
|05_merge_data.R|Merge all datasets|
|06_GO_annotation.R|Gene Ontology annotation|
|07_statistics.R|Statistical analyses|
|08_plot_functions.R|Reusable plotting functions|
|09_make_figures.R|Generate publication figures|
|10_export_results.R|Export supplementary results|
|11_export_data.R|Export curated Excel datasets|

---

# Running the pipeline

After downloading the required datasets into the **data/** folder, execute:

```r
source("run_pipeline.R")
```

The pipeline automatically:

- imports all datasets
- merges data
- annotates genes
- performs statistical analyses
- generates publication-quality figures
- exports supplementary tables

---

# Output

## Figures

Interactive HTML figures

- 3′UTR length vs mRNA half-life
- mRNA half-life vs protein abundance
- Translation metric vs protein abundance
- PCA
- UMAP

Publication figures

- Violin plot of 3′UTR lengths across protein classes

---

## Statistics

- Spearman correlations
- Linear regression
- Wilcoxon tests
- Kruskal–Wallis test
- Pairwise comparisons

---

## Exported datasets

The pipeline exports:

- Gene_Multiomics_Table.xlsx
- Supplementary_Table_S1.xlsx
- Supplementary_Table_S2.xlsx
- Representative_UTRs.xlsx
- Short_UTR_Genes_64nt.xlsx
- Top_100_Shortest_UTRs.xlsx
- Top_100_Longest_Half_Lives.xlsx

---

# Software

Developed in:

- R 4.5.1

Main packages:

- Biostrings
- data.table
- dplyr
- ggplot2
- plotly
- uwot
- AnnotationDbi
- org.Hs.eg.db
- GO.db
- openxlsx

---

# Citation

If you use this workflow, please cite:

- UTRdb
- TTDB
- PaxDB

and cite this GitHub repository.

---

# License

MIT License

---

# Acknowledgements

Pipeline developed by **Maria Victorova with guidance from ChatGPT 5.5**.

The computational workflow and software engineering were developed with assistance from **OpenAI ChatGPT (GPT-5.5)**.
