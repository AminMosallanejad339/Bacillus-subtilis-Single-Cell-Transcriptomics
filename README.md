# Single-Cell Transcriptomic Analysis of *Bacillus subtilis*

[![DOI](https://zenodo.org/badge/github/1492557451.svg)](https://doi.org/10.5281/zenodo.25483629)


### Identification of a Myo-Inositol Catabolism-Associated Subpopulation

<p align="center">   <img src="figures/M14_UMAP_leiden.png" width="850" alt="UMAP visualization of Leiden clusters in Bacillus subtilis M14"> </p>

<p align="center">   <b>Single-Cell RNA-seq</b> &nbsp;•&nbsp;   <b>Bacterial Bioinformatics</b> &nbsp;•&nbsp;   <b>Scanpy</b> &nbsp;•&nbsp;   <b>Functional Pathway Analysis</b> </p>

<p align="center">   <img src="https://img.shields.io/badge/Organism-Bacillus%20subtilis-blue" alt="Organism">   <img src="https://img.shields.io/badge/Analysis-Single--Cell%20RNA--seq-purple" alt="Analysis">   <img src="https://img.shields.io/badge/Python-3.11-yellow" alt="Python">   <img src="https://img.shields.io/badge/Status-Completed-success" alt="Status"> </p>

## Project Overview

Bacterial populations are often treated as homogeneous groups. However, individual bacterial cells can exhibit different transcriptional states, even when they belong to the same population.

This project investigates transcriptional heterogeneity in *Bacillus subtilis* using bacterial single-cell RNA sequencing data.

The main objective was to identify distinct transcriptional subpopulations and investigate whether any of them showed gene-expression patterns associated with myo-inositol catabolism.

Using single-cell quality control, normalization, dimensionality reduction, clustering, marker-gene analysis, genome-based annotation, and KEGG pathway enrichment, we identified a distinct **Iol-high subpopulation** in the M14 sample.

The selected population contained **763 cells** and showed elevated expression of multiple genes associated with the myo-inositol catabolic pathway.

We further evaluated the stability of this population across different Leiden clustering resolutions. Its cell membership remained highly consistent, with pairwise Jaccard similarity values above 0.99.

### Key findings

| Metric                              | Result    |
| ----------------------------------- | --------- |
| Initial cells                       | 25,446    |
| Cells after quality control         | 24,702    |
| Measured genes                      | 3,769     |
| Highly variable genes               | 500       |
| Leiden clusters at resolution 0.5   | 87        |
| Iol-high population                 | 763 cells |
| Significant KEGG pathways           | 3         |
| Minimum pairwise Jaccard similarity | 0.9922    |

## Research Question

Do individual bacterial cells within the same population exhibit different transcriptional states, and can single-cell transcriptomic analysis identify a subpopulation enriched in genes associated with a specific metabolic pathway?

This project focuses on the myo-inositol catabolism-associated gene system (*iol* genes).

## Dataset

The primary dataset was obtained from the Gene Expression Omnibus (GEO).

| Property       | Description         |
| -------------- | ------------------- |
| Organism       | *Bacillus subtilis* |
| Strain         | PY79                |
| GEO accession  | GSE151940           |
| Primary sample | GSM4594095 (M14)    |
| Initial cells  | 25,446              |
| Measured genes | 3,769               |
| Cells after QC | 24,702              |

**Data source:** [NCBI GEO – GSE151940](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151940)

The main analysis was performed on sample M14. Sample M15 was kept separate and was not merged into the primary analysis.

Raw GEO files and large intermediate AnnData objects are not included in this repository.

## Analysis Workflow

The project followed a multi-step single-cell transcriptomic analysis workflow.

```
flowchart TD
    A["GEO single-cell RNA-seq data"] --> B["Data inspection and quality control"]
    B --> C["AnnData construction"]
    C --> D["Normalization and log transformation"]
    D --> E["Highly variable gene selection"]
    E --> F["Principal Component Analysis"]
    F --> G["Neighbor graph construction"]
    G --> H["UMAP visualization"]
    G --> I["Leiden clustering"]
    I --> J["Cluster marker analysis"]
    J --> K["Identification of Iol-high population"]
    K --> L["PY79 genome-based annotation"]
    L --> M["KEGG pathway enrichment"]
    M --> N["Clustering resolution robustness analysis"]
```

### 1. Quality Control

The initial expression matrix contained 25,446 cells and 3,769 genes.

A total of 744 cells (2.93%) had zero detected genes and zero total expression. These completely empty profiles were removed.

The resulting dataset contained:

- 24,702 cells
- 3,769 genes

No additional gene filtering or uniform minimum-gene threshold was applied.

#### Quality-control visualizations

<p align="center">   <img src="figures/M14_genes_per_cell.png" width="750" alt="Number of detected genes per cell"> </p>

<p align="center">   <img src="figures/M14_total_expression_per_cell.png" width="750" alt="Total expression per cell"> </p>

<p align="center">   <img src="figures/M14_QC_scatter.png" width="750" alt="Quality control scatter plot"> </p>

### 2. Normalization and Highly Variable Genes

Expression values were normalized using total-count normalization with a target sum of 10,000, followed by log1p transformation.

The analysis identified **500 highly variable genes** from the 3,769 measured genes.

<p align="center">   <img src="figures/M14_highly_variable_genes.png" width="750" alt="Highly variable genes"> </p>

<p align="center">   <img src="figures/M14_top20_HVG_heatmap.png" width="750" alt="Top 20 highly variable genes heatmap"> </p>

### 3. Principal Component Analysis (PCA)

PCA was performed using the selected highly variable genes.

The first two principal components explained approximately 5.76% of the total variance.

| Component | Explained variance |
| --------- | ------------------ |
| PC1       | 4.83%              |
| PC2       | 0.93%              |
| PC1 + PC2 | 5.76%              |

<p align="center">   <img src="figures/M14_PCA_by_OD.png" width="850" alt="PCA visualization colored by OD group"> </p>

The relatively low variance explained by the first two components indicates that transcriptional variation is distributed across multiple dimensions.

### 4. UMAP and Leiden Clustering

A neighborhood graph was constructed using the PCA representation, followed by UMAP visualization and Leiden community detection.

Main clustering parameters:

| Parameter                   | Value |
| --------------------------- | ----- |
| Number of neighbors         | 15    |
| Number of PCs used          | 20    |
| Leiden resolution           | 0.5   |
| Random state                | 42    |
| Number of detected clusters | 87    |

#### UMAP by Leiden cluster

<p align="center">   <img src="figures/M14_UMAP_leiden.png" width="850" alt="UMAP visualization of Leiden clusters"> </p>

#### UMAP by OD group

<p align="center">   <img src="figures/M14_UMAP_by_OD.png" width="850" alt="UMAP visualization colored by OD group"> </p>

The clustering revealed substantial transcriptional heterogeneity across the bacterial population.

## Main Discovery: An Iol-High Subpopulation

Marker-gene analysis identified a population with elevated expression of genes associated with myo-inositol catabolism.

At Leiden resolution 0.5, this population corresponded to **cluster 6**, containing 763 cells.

Several genes from the *iol* system were strongly enriched in this population.

### Key Iol-associated genes

| Gene | Mean log1p expression in cluster 6 | Cells expressing (%) |
| ---- | ---------------------------------- | -------------------- |
| iolF | 3.943                              | 68.68                |
| iolB | 3.123                              | 54.91                |
| iolD | 2.746                              | 46.40                |
| iolG | 2.129                              | 36.96                |
| iolE | 1.868                              | 33.16                |
| iolH | 1.694                              | 30.54                |
| iolC | 1.564                              | 28.18                |
| iolI | 1.312                              | 23.85                |
| iolJ | 0.820                              | 15.47                |

Values were calculated from the normalized, log-transformed expression matrix.

The expression percentages represent the proportion of cells with detected expression for each gene.

The results show that the Iol-high population is characterized by elevated expression of multiple pathway-associated genes rather than a single marker.

### Iol expression patterns across OD groups

<p align="center">   <img src="figures/M14_Iol_mean_expression_by_OD.png" width="850" alt="Mean Iol gene expression across OD groups"> </p>

<p align="center">   <img src="figures/M14_Iol_pct_expressing_by_OD.png" width="850" alt="Percentage of cells expressing Iol genes across OD groups"> </p>

<p align="center">   <img src="figures/M14_iol_expression_by_OD_heatmap.png" width="850" alt="Iol gene expression heatmap across OD groups"> </p>

Several core *iol* genes showed higher expression in later OD groups, particularly around OD2.7.

These observations are descriptive. OD groups are treated as supplied dataset annotations and are not automatically interpreted as experimentally verified growth phases.

## Functional Pathway Analysis

To investigate the biological relevance of the marker genes, gene identifiers were mapped using the *B. subtilis* PY79 genome annotation and KEGG pathway information.

The enrichment analysis used:

- 175 positive marker genes for cluster 6
- 63 marker genes mapped to KEGG
- 1,808 genes in the mapped background
- 100 testable pathways for multiple-testing correction

Three pathways remained significant after Benjamini–Hochberg correction.

| KEGG pathway                                 | Marker overlap | Adjusted p-value |
| -------------------------------------------- | -------------- | ---------------- |
| Inositol phosphate metabolism                | 8 / 11         | 2.11 × 10⁻⁸      |
| Microbial metabolism in diverse environments | 11 / 32        | 1.38 × 10⁻⁷      |
| Metabolic pathways                           | 13 / 87        | 1.47 × 10⁻⁴      |

The strongest result was **inositol phosphate metabolism**, supporting the association between the selected population and the myo-inositol-related transcriptional program.

KEGG enrichment provides functional context for the expression profile; it does not demonstrate that the pathway is biochemically active.

## Robustness Analysis: Is the Iol-High Population Stable?

An important question was whether the Iol-high population was an artifact of a particular Leiden resolution.

To investigate this, clustering was repeated at four resolutions.

| Leiden resolution | Number of clusters | Selected population |
| ----------------- | ------------------ | ------------------- |
| 0.2               | 63                 | 761 cells           |
| 0.3               | 74                 | 765 cells           |
| 0.5               | 87                 | 763 cells           |
| 0.7               | 96                 | 764 cells           |

Pairwise Jaccard similarity was calculated between the selected Iol-high cell populations.

**All pairwise Jaccard similarity values exceeded 0.99.**

### Jaccard similarity heatmap

<p align="center">   <img src="figures/M14_Iol_cluster_Jaccard_heatmap.png" width="700" alt="Jaccard similarity heatmap across Leiden resolutions"> </p>

### Comparison with the resolution 0.5 baseline

| Resolution | Shared cells | Jaccard similarity |
| ---------- | ------------ | ------------------ |
| 0.2        | 760          | 0.9948             |
| 0.3        | 762          | 0.9948             |
| 0.5        | 763          | 1.0000             |
| 0.7        | 763          | 0.9987             |

This indicates that the selected Iol-high population retained almost identical cell membership across the tested clustering resolutions.

The adjusted Rand index (ARI) for the complete clustering partitions was lower than the Jaccard values. This is expected because ARI evaluates the entire partition, whereas Jaccard here evaluates only the selected Iol-high cell set.

The robustness result supports the computational stability of the selected population within this dataset. It does not independently establish a distinct physiological cell type.

### Leiden resolution sensitivity

<p align="center">   <img src="figures/M14_Leiden_resolution_sensitivity.png" width="850" alt="Leiden clustering resolution sensitivity"> </p>

## Main Results at a Glance

| Analysis                          | Main result            |
| --------------------------------- | ---------------------- |
| Initial dataset                   | 25,446 cells           |
| Cells after QC                    | 24,702                 |
| Genes                             | 3,769                  |
| Highly variable genes             | 500                    |
| PCA                               | 30 computed components |
| Leiden clusters at resolution 0.5 | 87                     |
| Iol-high population               | 763 cells              |
| Significant KEGG pathways         | 3                      |
| Pairwise Jaccard similarity       | All above 0.99         |

## Repository Structure

```
Karimoon_GitHub/
│
├── README.md
├── Scientific_Report.md
├── environment.yml
├── .gitignore
├── MANIFEST.txt
│
├── scripts/
│   ├── create_qc_anndata.py
│   ├── normalize_M14.py
│   ├── find_hvg_M14.py
│   ├── run_pca_M14.py
│   ├── run_umap_leiden_M14.py
│   ├── rerun_markers_verified_M14.py
│   ├── run_cluster6_kegg_enrichment_final.py
│   ├── final_validation_analysis.py
│   └── compare_iol_cluster_jaccard.py
│
├── figures/
│   ├── M14_genes_per_cell.png
│   ├── M14_PCA_by_OD.png
│   ├── M14_UMAP_leiden.png
│   ├── M14_UMAP_by_OD.png
│   ├── M14_Iol_mean_expression_by_OD.png
│   ├── M14_Iol_pct_expressing_by_OD.png
│   ├── M14_Iol_cluster_Jaccard_heatmap.png
│   └── ...
│
└── results/
    ├── M14_QC_summary.csv
    ├── M14_cluster6_significant_markers.csv
    ├── M14_cluster6_KEGG_enrichment_final_named.csv
    ├── M14_Iol_cluster_pairwise_Jaccard.csv
    └── ...
```

### Repository contents

- **scripts/** – selected Python scripts for processing, analysis, annotation, and validation.
- **figures/** – figures generated during the analysis.
- **results/** – selected final tables, marker lists, pathway results, and robustness summaries.
- **Scientific_Report.md** – detailed scientific report.
- **environment.yml** – Conda environment specification.
- **MANIFEST.txt** – SHA-256 checksums for repository files.

Raw GEO data and large intermediate AnnData objects are not included. Several scripts expect intermediate AnnData files under `data/processed/` (for example, `data/processed/M14_initial.h5ad`). That directory and the required H5AD inputs are not present in this repository snapshot. Consequently, the scripts are not currently runnable end-to-end from a fresh clone using only the tracked files. Obtain the source data from GEO GSE151940, document the exact download and preprocessing steps that produce each required input file, and verify those steps before claiming full end-to-end reproducibility.

## Installation

The project uses Python 3.11 and the Scanpy ecosystem.

Create the environment:

```
conda env create -f environment.yml
conda activate karimoon
```

The repository currently provides a Conda environment specification rather than a verified, platform-specific lock file. The previously committed `environment-lock-linux-64.yml` was exported from a `base` environment using Python 3.13, which conflicts with this project's documented Python 3.11 requirement; it has therefore been removed from this proposed release-preparation branch. Do not treat it as a reproducible project lock file.

The environment specification contains unpinned package names. For strict reproducibility, regenerate a clean lock file from `environment.yml` in a dedicated Python 3.11 environment and test it on the target operating system before publishing a release.

## Technologies Used

- Python 3.11
- Scanpy
- AnnData
- NumPy
- Pandas
- SciPy
- Matplotlib
- Seaborn
- scikit-learn
- Leidenalg
- python-igraph
- GSEApy
- Biopython

## Limitations and Interpretation

This project is an exploratory computational analysis. Its findings should be interpreted with the following limitations:

1. **Single primary sample:** The main analysis was performed on one primary sample (M14). Independent biological replication is needed to establish generality.
2. **Statistical inference:** Cell-level marker tests may be affected by pseudoreplication because cells from the same sample are not independent biological replicates.
3. **Pathway mapping coverage:** Only 63 of the 175 positive marker genes were mapped to KEGG.
4. **No direct metabolic measurement:** Transcript abundance does not directly demonstrate enzyme activity, substrate utilization, or metabolic flux.
5. **OD interpretation:** OD groups are retained as dataset annotations and are not automatically treated as experimentally verified growth phases.
6. **Clustering interpretation:** The Iol-high population is a transcriptionally defined subpopulation, not a confirmed physiological cell type.
7. **No external validation:** The selected population has not yet been validated in an independent dataset or through experimental assays.

## Conclusion

This project demonstrates how bacterial single-cell transcriptomic analysis can reveal transcriptional heterogeneity within a *Bacillus subtilis* population.

The analysis identified a 763-cell Iol-high subpopulation characterized by elevated expression of multiple myo-inositol catabolism-associated genes.

Genome-informed annotation and KEGG enrichment provided functional support for this expression pattern, while clustering-resolution comparisons showed that the selected cell population was highly stable across the tested resolutions.

Together, these results support the presence of a computationally robust transcriptional subpopulation associated with myo-inositol catabolism in the M14 dataset.

Further biological replication and experimental validation are required to determine its physiological and metabolic significance.

## References and Data Resources

- GEO dataset: [GSE151940](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151940)
- PY79 genome: [NCBI Assembly GCA_000497485.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000497485.1/)
- Scanpy: [Wolf et al., 2018](https://doi.org/10.1186/s13059-017-1382-0)
- UMAP: [McInnes et al.](https://doi.org/10.21105/joss.00861)
- Leiden algorithm: [Traag et al., 2019](https://doi.org/10.1038/s41598-019-41695-z)
- KEGG: [Kanehisa et al.](https://www.genome.jp/kegg/)
- Myo-inositol operon in *B. subtilis*: [Yoshida et al., 1997](https://doi.org/10.1128/jb.179.14.4591-4598.1997)
- Myo-inositol catabolism in *B. subtilis*: [Yoshida et al., 2008](https://doi.org/10.1074/jbc.M708043200)

## Project Status

**Completed:** Primary M14 processing, quality control, normalization, PCA, UMAP, Leiden clustering, marker analysis, PY79 annotation, KEGG enrichment, and clustering-resolution robustness analysis.

**Future directions:** Independent dataset validation, biological replication, and experimental investigation of the Iol-associated transcriptional state.

<p align="center">   <i>Developed as a computational bioinformatics research project.</i> </p>
