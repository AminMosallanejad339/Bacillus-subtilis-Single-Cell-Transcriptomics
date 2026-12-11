# Single-Cell Transcriptomic Analysis of *Bacillus subtilis*: Identification of a Myo-Inositol Catabolism-Associated Subpopulation

**Project Type:** Computational Bioinformatics Research Project
**Organism:** *Bacillus subtilis* PY79
**Primary Dataset:** GEO GSE151940
**Primary Sample:** GSM4594095 (M14)
**Main Analytical Framework:** Python, Scanpy, AnnData, PCA, UMAP, Leiden Clustering, KEGG Pathway Enrichment, and Genome Annotation

# Abstract

Single-cell RNA sequencing provides an opportunity to investigate transcriptional heterogeneity within bacterial populations and identify cellular subpopulations that may exhibit distinct functional characteristics. In this project, a single-cell transcriptomic dataset from *Bacillus subtilis* PY79 was analyzed to investigate population heterogeneity and identify transcriptional patterns associated with metabolic functions.

The primary analysis focused on sample M14 (GSM4594095) from GEO accession GSE151940. Following data inspection and quality control, 24,702 non-zero cells and 3,769 genes were retained. Expression values were normalized using total-count normalization followed by log1p transformation. Highly variable genes were identified, and principal component analysis (PCA), Uniform Manifold Approximation and Projection (UMAP), and Leiden clustering were applied to characterize transcriptional structure.

The analysis identified a subpopulation of 763 cells, designated cluster 6 at Leiden resolution 0.5, characterized by elevated expression of genes associated with myo-inositol catabolism. Core genes including *iolB*, *iolC*, *iolD*, *iolE*, *iolF*, *iolG*, *iolH*, *iolI*, and *iolJ* showed substantially higher expression in this cluster than in the remaining population.

KEGG pathway enrichment analysis identified Inositol phosphate metabolism as the most directly relevant enriched pathway (Benjamini–Hochberg adjusted p-value = 2.11 × 10⁻⁸). Genome annotation using the *B. subtilis* PY79 GenBank record supported the correspondence of core *iol* genes with their genomic locus tags and annotated products.

The Iol-high population was also evaluated across four Leiden resolutions (0.2, 0.3, 0.5, and 0.7). Pairwise Jaccard similarities ranged from 0.9922 to 0.9987, indicating highly stable cell membership across the tested clustering resolutions.

These findings support the presence of a transcriptionally distinct, myo-inositol catabolism-associated subpopulation within the analyzed M14 dataset. However, the study is exploratory and is limited by the use of one primary biological sample, incomplete KEGG mapping, and the absence of independent experimental validation.

**Keywords:** Bacterial single-cell RNA-seq; *Bacillus subtilis*; transcriptional heterogeneity; myo-inositol catabolism; Scanpy; UMAP; Leiden clustering; pathway enrichment.

# 1. Introduction

## 1.1 Background

Bacterial populations are often considered relatively homogeneous when analyzed using bulk transcriptomic approaches. However, individual bacterial cells can exhibit different transcriptional profiles even when they originate from the same population and experience similar environmental conditions.

Such heterogeneity may arise from differences in metabolic activity, regulatory states, environmental responses, and stochastic gene expression.

Bulk RNA sequencing measures average gene expression across a population. Consequently, transcriptional differences between individual cells may be obscured.

Single-cell RNA sequencing provides an alternative approach by measuring gene expression at the individual-cell level. This allows researchers to investigate population heterogeneity, identify transcriptionally distinct groups, and explore functional programs associated with different cellular subpopulations.

The application of single-cell transcriptomics to bacteria is technically challenging because bacterial cells have relatively small amounts of RNA, lack polyadenylated transcripts typical of many eukaryotic mRNA workflows, and often exhibit substantial differences in RNA abundance between cells.

Nevertheless, specialized approaches such as microSPLiT have enabled transcriptomic profiling of bacterial populations at single-cell resolution.

## 1.2 Biological Background: *Bacillus subtilis*

*Bacillus subtilis* is a Gram-positive, rod-shaped bacterium commonly used as a model organism in microbiology, molecular biology, and systems biology.

Its well-characterized genome and diverse metabolic capabilities make it suitable for studying bacterial transcriptional regulation and metabolic adaptation.

The organism can utilize different carbon sources and regulate metabolic pathways according to environmental conditions.

One such metabolic process is myo-inositol catabolism.

## 1.3 Myo-Inositol Catabolism

Myo-inositol is a cyclic sugar alcohol that can serve as a carbon and energy source in certain microorganisms.

In *Bacillus subtilis*, myo-inositol utilization involves a coordinated group of genes commonly referred to as the *iol* gene system.

The pathway includes genes associated with:

- Myo-inositol transport.
- Initial oxidation of myo-inositol.
- Conversion of inositol-derived intermediates.
- Dehydration and hydrolysis reactions.
- Further processing of metabolic intermediates.
- Transcriptional regulation.

Several important genes include:

| Gene   | Annotated or reported function                     |
| ------ | -------------------------------------------------- |
| *iolB* | 5-deoxy-glucuronate isomerase                      |
| *iolC* | 5-dehydro-2-deoxygluconokinase                     |
| *iolD* | Inositol-pathway intermediate hydrolase            |
| *iolE* | Inosose dehydratase                                |
| *iolF* | Myo-inositol transporter                           |
| *iolG* | Myo-inositol 2-dehydrogenase                       |
| *iolH* | Putative sugar-phosphate epimerase-related protein |
| *iolI* | Inosose isomerase                                  |
| *iolJ* | 6-phospho-5-dehydro-2-deoxy-D-gluconate aldolase   |
| *iolR* | Transcriptional regulator                          |
| *iolS* | Oxidoreductase-associated protein                  |
| *iolT* | Myo-inositol transporter                           |

The functions shown above are based on available literature and genome annotations. Individual functional assignments should be interpreted in the context of the annotated PY79 genome and the relevant biochemical literature.

## 1.4 Research Motivation

Although the *iol* system has been studied in *Bacillus subtilis*, bulk transcriptomic measurements may not reveal whether all cells activate this metabolic program equally.

A single-cell analysis can help investigate whether a subset of cells exhibits a coordinated transcriptional signature associated with myo-inositol utilization.

This project therefore uses single-cell transcriptomic data to investigate bacterial population heterogeneity and identify potential metabolic subpopulations.

# 2. Research Aims

The primary aim was to characterize transcriptional heterogeneity in a *Bacillus subtilis* single-cell dataset and investigate whether distinct cellular subpopulations could be associated with specific metabolic functions.

The specific objectives were:

1. Inspect and validate the structure and quality of the single-cell expression dataset.
2. Perform quality control and remove cells with no detected expression.
3. Normalize gene expression values.
4. Identify highly variable genes.
5. Explore transcriptional variation using PCA.
6. Visualize cellular relationships using UMAP.
7. Identify transcriptional communities using Leiden clustering.
8. Identify cluster-associated marker genes.
9. Investigate functional pathway enrichment using KEGG.
10. Validate selected gene annotations using the PY79 genome.
11. Investigate the relationship between the identified subpopulation and OD groups.
12. Evaluate the robustness of the Iol-high subpopulation across different Leiden resolutions.

# 3. Materials and Data

## 3.1 Dataset Source

The primary dataset was obtained from the Gene Expression Omnibus (GEO).

**GEO accession:** GSE151940

**Primary sample:** GSM4594095 (M14)

**Organism:** *Bacillus subtilis* PY79

The dataset was generated using a bacterial single-cell transcriptomic approach based on microSPLiT.

The analysis focused on sample M14.

A second sample, M15 (GSM4594096), was available but was not incorporated into the primary analysis. GEO documentation indicates that M15 involves a mixed *B. subtilis*/*E. coli* sample. It was therefore kept separate to avoid introducing potential organism-composition and annotation confounding into the primary PY79 analysis.

## 3.2 Input Files

The primary M14 dataset consisted of three files:

- `GSM4594095_mRNA_M14_200.csv.gz`
- `GSM4594095_mRNA_M14_gene_names.csv.gz`
- `GSM4594095_mRNA_M14_ODannotation.csv.gz`

These files contained the expression matrix, gene identifiers, and OD-group annotations, respectively.

The original expression matrix contained:

- 25,446 cells.
- 3,769 genes.
- 95,905,974 expression values.

The matrix was organized with cells as rows and genes as columns.

## 3.3 Expression Value Inspection

The expression matrix was examined before downstream processing.

| Metric                           | M14        |
| -------------------------------- | ---------- |
| Number of cells                  | 25,446     |
| Number of genes                  | 3,769      |
| Total expression values          | 95,905,974 |
| Zero values                      | 94,461,177 |
| Percentage of zero values        | 98.49%     |
| Non-integer values               | 42,327     |
| Percentage of non-integer values | 0.04413%   |
| Minimum value                    | 0          |
| Maximum value                    | 103.71     |

The presence of fractional values was preserved throughout the analysis. Expression values were not rounded to integers because their precise original measurement interpretation was not independently established.

## 3.4 OD Group Annotation

Cells were assigned to six OD groups.

| OD group  | Initial number of cells |
| --------- | ----------------------- |
| OD0.4     | 5,202                   |
| OD1.0     | 5,180                   |
| OD1.7     | 4,688                   |
| OD2.0     | 4,241                   |
| OD2.7     | 3,437                   |
| OD3.2     | 2,698                   |
| **Total** | **25,446**              |

OD was treated as a grouping annotation. The analysis did not assume that these categories necessarily represented specific growth phases or time points without further experimental metadata verification.

## 3.5 Genome Annotation Reference

For gene annotation, the *B. subtilis* PY79 genomic record was obtained from NCBI.

- Assembly accession: GCA_000497485.1
- Chromosome accession: CP006881.1

The GenBank annotation was used to investigate locus tags and annotated gene products associated with the *iol* system.

# 4. Methods

## 4.1 Computational Environment

The analysis was conducted using:

- Operating system: Ubuntu under WSL2 on Windows 11.
- Python: 3.11.18.
- Scanpy: 1.11.5.
- AnnData: 0.12.19.
- NumPy: 2.4.6.
- SciPy: 1.16.3.
- Numba: 0.68.1.
- UMAP: 0.6.0.
- Scikit-learn: 1.9.1.
- Biopython: 1.88.

The computational environment was managed using a Conda environment named `karimoon`.

## 4.2 Data Import and AnnData Construction

The expression matrix, gene names, and OD annotations were imported and checked for dimensional consistency.

An AnnData object was created using:

- Cells as observations (`obs`).
- Genes as variables (`var`).
- Expression values as the main matrix (`X`).
- OD group labels as cell-level metadata.

Synthetic cell identifiers were assigned because original cell barcodes were not established from the available files.

The expression matrix was stored in compressed sparse row (CSR) format to reduce memory usage.

The initial object contained:

- 25,446 cells.
- 3,769 genes.

The initial AnnData object was saved as:

```
data/processed/M14_initial.h5ad
```

## 4.3 Quality Control

Quality control was performed using Scanpy.

The following metrics were calculated:

- Number of detected genes per cell.
- Total expression per cell.
- Distribution of detected genes across OD groups.
- Distribution of total expression across OD groups.
- Number of cells with zero detected genes.

The initial dataset contained 744 cells with both zero detected genes and zero total expression.

These cells represented approximately 2.93% of the original dataset.

Only these completely zero-expression cells were removed.

No uniform minimum-gene threshold was applied because such a threshold would have disproportionately removed cells from higher OD groups.

For example, applying a threshold of more than 20 detected genes would have removed approximately 16.17% of OD0.4 cells but 54.96% of OD2.7 cells.

This difference indicated that a uniform threshold could introduce substantial group-dependent selection bias.

After removal of the 744 completely zero-expression cells, the filtered dataset contained:

- 24,702 cells.
- 3,769 genes.

The filtered AnnData object was saved as:

```
data/processed/M14_nonzero_cells.h5ad
```

## 4.4 Normalization and Log Transformation

The filtered expression matrix was normalized using total-count normalization.

Each cell was scaled to a target total of 10,000.

The normalized values were then transformed using the natural logarithm-based `log1p` transformation.

Conceptually:

[
X_{\mathrm{norm}} =
\log(1 + X_{\mathrm{scaled}})
]

The pre-normalized expression matrix was preserved in:

```
adata.layers["counts"]
```

The layer name is used as a storage label. The original matrix contained fractional values, so it should not automatically be interpreted as integer raw UMI counts.

The normalized dataset was saved as:

```
data/processed/M14_normalized.h5ad
```

## 4.5 Highly Variable Gene Identification

Highly variable genes (HVGs) were identified using Scanpy.

A total of 500 genes were selected as highly variable candidates from the 3,769 measured genes.

The HVG annotation was retained in the AnnData object without removing the remaining genes.

The top variable genes included:

- `yuzK_BSUBT`
- `ywhB_BSUBT`
- `yczH_BSUBT`
- `cotE_BSUBT`
- `thiW_BSUBT`
- `opuBC_BSUBT`
- `yjbA_BSUBT`
- `folN_BSUBT`
- `ssuC_BSUBT`

The resulting object was saved as:

```
data/processed/M14_HVG_annotated.h5ad
```

## 4.6 Mean Expression Analysis Across OD Groups

Mean normalized expression was calculated for the selected highly variable genes across the six OD groups.

Genes were ranked according to the range of their mean expression across OD groups.

This analysis identified several genes with group-dependent expression patterns.

For example:

- `rpsL_BSUBT`, `rpsB_BSUBT`, and `tufA_BSUBT` showed relatively high expression in OD0.4 and OD1.0.
- `licH_BSUBT` and `licB_BSUBT` showed elevated mean expression around OD1.7.
- `pdhA_BSUBT` and `pdhD_BSUBT` showed relatively higher expression in the lower OD groups.

These observations were treated as exploratory descriptive patterns rather than statistically validated differential expression results.

A heatmap was generated using the top 20 genes selected by their range of mean expression across OD groups. Expression values were standardized by gene using row-wise z-scores.

## 4.7 Principal Component Analysis

PCA was performed on the 500 highly variable genes.

The expression matrix was scaled using zero-centering and a maximum value of 10 for scaled observations.

Thirty principal components were calculated.

The proportion of variance explained by the first components was:

| Component | Explained variance |
| --------- | ------------------ |
| PC1       | 4.831%             |
| PC2       | 0.932%             |
| PC3       | 0.610%             |
| PC4       | 0.540%             |
| PC5       | 0.520%             |
| PC6       | 0.470%             |
| PC7       | 0.460%             |
| PC8       | 0.460%             |
| PC9       | 0.460%             |
| PC10      | 0.460%             |

The first two components together explained approximately 5.76% of the variance.

PCA coordinates were examined according to OD group.

The analysis showed differences in group-average PC1 and PC2 positions, particularly for OD0.4, OD1.0, and OD1.7.

PCA loadings were also examined to identify genes contributing strongly to the observed components.

The analysis was descriptive and was not interpreted as evidence of causal relationships.

## 4.8 UMAP Dimensionality Reduction

UMAP was performed using the PCA representation.

A neighborhood graph was constructed using:

- Number of neighbors: 15.
- Number of principal components: 20.
- Random state: 42.

UMAP was then calculated using the resulting neighborhood graph.

UMAP visualizations were generated according to Leiden cluster labels and OD groups.

The resulting coordinates were saved in the processed AnnData object.

## 4.9 Leiden Clustering

Leiden community detection was applied to the neighborhood graph.

The main clustering analysis used:

- Resolution: 0.5.
- Random state: 42.

The resulting partition contained 87 clusters.

Cluster sizes varied substantially, from a small number of cells in the smallest clusters to 6,843 cells in the largest cluster.

The presence of many small clusters motivated additional investigation of clustering sensitivity.

## 4.10 Marker Gene Identification

Cluster-associated marker genes were identified using the Wilcoxon rank-sum test implemented in Scanpy.

The marker analysis was rerun with an explicitly defined cluster grouping variable to ensure that cluster labels were correctly associated with the expression matrix.

The verified marker results were stored in:

- `M14_all_cluster_markers_verified.csv`
- `M14_significant_markers_verified.csv`

Positive marker candidates were selected using the following criteria:

- Adjusted p-value < 0.05.
- Positive test score.
- Log fold change > 0.25.

The resulting marker set contained 175 positive marker genes for cluster 6.

These results were considered exploratory because the analysis was performed at the individual-cell level within one primary biological sample.

## 4.11 Cluster 6 Functional Characterization

Cluster 6 contained 763 cells at Leiden resolution 0.5.

Its top marker genes included:

| Gene   | Approximate log fold change |
| ------ | --------------------------- |
| *iolF* | 11.49                       |
| *iolB* | 11.30                       |
| *iolD* | 7.14                        |
| *iolE* | 6.38                        |
| *iolG* | 6.32                        |
| *mmsA* | 6.29                        |
| *iolC* | 6.26                        |
| *iolH* | 6.09                        |
| *iolI* | 6.07                        |
| *iolJ* | 5.51                        |
| *iolT* | 5.51                        |

The coordinated expression of multiple *iol*-associated genes suggested a functional transcriptional signature related to myo-inositol metabolism.

Additional markers included genes associated with central carbon metabolism and other metabolic functions.

The presence of multiple pathway-associated genes provided a basis for subsequent pathway enrichment analysis.

## 4.12 KEGG Pathway Enrichment

Functional enrichment analysis was performed using KEGG pathway-gene relationships for *B. subtilis*.

The marker genes were mapped to KEGG identifiers using direct gene-name matching and curated mappings supported by PY79 genome annotation.

The measured background consisted of the genes present in the normalized M14 dataset.

The final mapping statistics were:

| Mapping category                          | Number of genes |
| ----------------------------------------- | --------------- |
| Total positive marker genes               | 175             |
| Mapped marker genes                       | 63              |
| Measured background genes                 | 3,769           |
| Mapped background genes                   | 1,808           |
| Mapped marker genes present in background | 63              |

Thus, approximately 36% of the positive marker genes were mapped to KEGG.

Over-representation analysis was performed using a hypergeometric test.

Benjamini–Hochberg correction was applied across all 100 testable pathways, including pathways with no marker overlap.

This ensured that the multiple-testing correction was not restricted only to pathways with observed overlaps.

The final enrichment results were saved as:

```
M14_cluster6_KEGG_enrichment_final_named.csv
```

## 4.13 PY79 Genome Annotation

The PY79 GenBank annotation was used to validate the genomic identities of selected *iol* genes.

The following gene-to-locus-tag correspondences were supported by the genomic record and associated product annotations:

| Gene   | PY79 locus tag | GenBank product annotation                       |
| ------ | -------------- | ------------------------------------------------ |
| *iolB* | U712_20105     | 5-deoxy-glucuronate isomerase                    |
| *iolC* | U712_20100     | 5-dehydro-2-deoxygluconokinase                   |
| *iolD* | U712_20095     | Trihydroxycyclohexane-dione hydrolase            |
| *iolE* | U712_20090     | Inosose dehydratase                              |
| *iolF* | U712_20085     | Minor myo-inositol transporter                   |
| *iolG* | U712_20080     | Inositol 2-dehydrogenase                         |
| *iolH* | U712_20075     | Protein IolH                                     |
| *iolI* | U712_20070     | Inosose isomerase                                |
| *iolJ* | U712_20065     | 6-phospho-5-dehydro-2-deoxy-D-gluconate aldolase |
| *iolR* | U712_20115     | HTH-type transcriptional regulator IolR          |
| *iolS* | U712_20120     | Protein IolS                                     |
| *iolT* | U712_03130     | Major myo-inositol transporter                   |

The genomic neighborhood of the core *iol* genes was also examined.

The order and product annotations of the genes in the U712_20065–U712_20120 region supported their association with the myo-inositol catabolic system.

## 4.14 Iol Gene Expression in Cluster 6

Normalized log1p expression values were compared between cluster 6 and all remaining cells.

For each gene, the following metrics were calculated:

- Mean normalized log1p expression in cluster 6.
- Mean normalized log1p expression in other cells.
- Percentage of cells expressing the gene in cluster 6.
- Percentage of cells expressing the gene in other cells.

Expression was considered detected when the corresponding expression value was greater than zero.

The analysis included nine core catabolism genes and additional related genes.

## 4.15 Iol Expression Across OD Groups

Expression of selected *iol* genes was examined across all OD groups.

Both mean normalized expression and the percentage of cells expressing each gene were calculated.

A separate analysis was performed within cluster 6 to investigate whether the Iol-associated transcriptional signature varied across OD groups.

These comparisons were descriptive and were not treated as formal differential expression tests.

## 4.16 Leiden Resolution Sensitivity

To evaluate the dependence of the clustering results on the Leiden resolution parameter, clustering was repeated at:

- 0.2
- 0.3
- 0.5
- 0.7

The number and size of clusters were recorded.

The highest-Iol cluster at each resolution was selected using the mean expression of nine core *iol* genes, with a minimum cluster size of 30 cells.

This selection rule was applied consistently across all four resolutions.

## 4.17 Jaccard Similarity Analysis

To determine whether the selected Iol-high clusters contained the same cells across resolutions, cell membership was compared using the Jaccard similarity coefficient.

For two cell sets A and B:

[
J(A,B)=\frac{|A\cap B|}{|A\cup B|}
]

A Jaccard similarity of 1 indicates identical membership.

Pairwise comparisons were performed between all four resolutions.

The selected population at resolution 0.5 was also used as the baseline for direct overlap comparisons.

Adjusted Rand Index (ARI) was calculated separately to evaluate similarity between the complete clustering partitions.

Jaccard similarity and ARI were interpreted as complementary measures:

- Jaccard evaluates the membership stability of the selected Iol-high population.
- ARI evaluates the similarity of the entire clustering solution.

# 5. Results

## 5.1 Quality Control and Dataset Retention

The initial dataset contained 25,446 cells and 3,769 genes.

A total of 744 cells showed no detected genes and zero total expression.

These cells were removed, resulting in a final quality-controlled dataset containing 24,702 cells and 3,769 genes.

The percentage of removed cells was approximately 2.93%.

The number of retained cells in each OD group was:

| OD group  | Retained cells |
| --------- | -------------- |
| OD0.4     | 5,146          |
| OD1.0     | 5,116          |
| OD1.7     | 4,571          |
| OD2.0     | 4,116          |
| OD2.7     | 3,225          |
| OD3.2     | 2,528          |
| **Total** | **24,702**     |

A uniform gene-count filtering threshold was avoided because it would have removed substantially different proportions of cells from different OD groups.

The final QC-filtered dataset retained all 3,769 genes.

## 5.2 Normalization and Highly Variable Genes

Following total-count normalization and log1p transformation, the expression matrix was retained in sparse format.

A total of 500 highly variable genes were identified.

These genes were used for dimensionality reduction and clustering, while the complete 3,769-gene expression matrix was preserved for downstream expression analysis.

## 5.3 Expression Differences Across OD Groups

Mean expression analysis revealed variation in several genes across OD groups.

The most notable observations included:

- Elevated expression of several ribosomal and translation-associated genes in OD0.4 and OD1.0.
- Increased expression of *licH* and *licB* around OD1.7.
- Relatively high expression of several pyruvate dehydrogenase-associated genes in lower OD groups.
- Different expression patterns across metabolic and regulatory genes.

These patterns suggested transcriptional heterogeneity across the annotated OD groups.

However, because the analysis was descriptive and based on one primary sample, these patterns were not interpreted as statistically validated changes between biological conditions.

## 5.4 PCA Reveals Transcriptional Structure

PCA showed that the first component explained approximately 4.83% of the variance, while the second explained approximately 0.93%.

The first two components together explained approximately 5.76% of the total variance.

Group-average PCA coordinates differed across OD groups.

OD0.4 and OD1.0 showed positive average PC1 values, whereas the higher OD groups showed negative average PC1 values.

OD1.7 showed a relatively high average PC2 coordinate.

Genes associated with translation and central metabolism contributed strongly to PC1, while *licH*, *licB*, and other metabolic genes contributed strongly to PC2.

These findings suggested that variation in transcriptional profiles was associated with differences across OD groups, although substantial cell-to-cell variation remained.

## 5.5 UMAP and Leiden Clustering

UMAP was used to visualize the neighborhood structure of the cells.

Leiden clustering at resolution 0.5 identified 87 clusters.

The largest clusters included:

| Cluster | Number of cells |
| ------- | --------------- |
| 0       | 6,843           |
| 1       | 3,510           |
| 2       | 1,505           |
| 3       | 1,313           |
| 4       | 892             |
| 5       | 812             |
| 6       | 763             |
| 7       | 758             |
| 8       | 737             |
| 9       | 599             |

Cluster sizes varied substantially, suggesting that the population contained a mixture of large and small transcriptional communities.

The relationship between cluster membership and OD annotation was not uniform.

For example, cluster 0 was strongly represented by OD0.4 and OD1.0 cells, while cluster 6 was mainly represented by OD2.0 and OD2.7 cells.

These observations motivated further functional characterization of individual clusters.

## 5.6 Identification of an Iol-Associated Subpopulation

Cluster 6 contained 763 cells and showed a strong transcriptional signature associated with myo-inositol catabolism.

The most prominent markers included:

- *iolF*
- *iolB*
- *iolD*
- *iolE*
- *iolG*
- *iolC*
- *iolH*
- *iolI*
- *iolJ*

The expression of these genes was substantially higher in cluster 6 than in the remaining cells.

Selected expression results are shown below.

| Gene   | Mean expression in cluster 6 | Mean expression in other cells | Cluster 6 expressing cells |
| ------ | ---------------------------- | ------------------------------ | -------------------------- |
| *iolB* | 3.123                        | 0.009                          | 54.91%                     |
| *iolC* | 1.564                        | 0.048                          | 28.18%                     |
| *iolD* | 2.746                        | 0.098                          | 46.40%                     |
| *iolE* | 1.868                        | 0.064                          | 33.16%                     |
| *iolF* | 3.943                        | 0.017                          | 68.68%                     |
| *iolG* | 2.129                        | 0.089                          | 36.96%                     |
| *iolH* | 1.694                        | 0.063                          | 30.54%                     |
| *iolI* | 1.312                        | 0.040                          | 23.85%                     |
| *iolJ* | 0.820                        | 0.028                          | 15.47%                     |

Expression values represent mean normalized log1p expression.

The percentage column represents the fraction of cells with non-zero expression of the corresponding gene.

The results demonstrate a coordinated increase in the expression of multiple genes associated with the myo-inositol catabolic system.

Importantly, not every cell in cluster 6 expressed every pathway gene. The observed signature therefore represents a population-level transcriptional pattern rather than uniform expression across all cells.

## 5.7 KEGG Pathway Enrichment

KEGG enrichment analysis identified three pathways with adjusted p-values below 0.05.

| Pathway                                      | Marker overlap | Raw p-value  | Adjusted p-value |
| -------------------------------------------- | -------------- | ------------ | ---------------- |
| Inositol phosphate metabolism                | 8              | 2.11 × 10⁻¹⁰ | 2.11 × 10⁻⁸      |
| Microbial metabolism in diverse environments | 11             | 2.75 × 10⁻⁹  | 1.38 × 10⁻⁷      |
| Metabolic pathways                           | 13             | 4.42 × 10⁻⁶  | 1.47 × 10⁻⁴      |

The most directly relevant result was Inositol phosphate metabolism.

The eight overlapping marker genes were:

- *iolB*
- *iolC*
- *iolD*
- *iolE*
- *iolG*
- *iolI*
- *iolJ*
- *yisS*

The presence of multiple genes associated with inositol metabolism supported the functional interpretation of cluster 6.

The *yisS* gene is associated in the literature with IolX, a scyllo-inositol dehydrogenase, and should not be confused with *iolI*.

The Microbial metabolism in diverse environments and Metabolic pathways results provide broader functional context.

The enrichment analysis was based on the subset of marker genes successfully mapped to KEGG. Because only 63 of the 175 marker genes were mapped, the enrichment results should be interpreted as conditional on the mapped gene subset.

## 5.8 PY79 Genome Annotation Supports the Iol Gene Assignments

The PY79 GenBank record supported the genomic annotation of 12 core *iol*-associated genes.

The genes *iolB*, *iolC*, *iolD*, *iolE*, *iolF*, *iolG*, *iolH*, *iolI*, *iolJ*, *iolR*, *iolS*, and *iolT* were associated with specific genomic locus tags.

The locus-tag organization of the genes around U712_20065–U712_20120 was consistent with a myo-inositol-related genomic region.

The genomic annotation provided an independent layer of support for the functional interpretation of the expression results.

Some additional marker genes, including *mmsA* and *aco*-associated candidates, require more careful symbol-to-locus verification and were not assigned to specific PY79 locus tags without sufficient evidence.

## 5.9 Distribution of the Iol-High Population Across OD Groups

The 763 cells in cluster 6 were distributed across the OD groups as follows:

| OD group | Cluster 6 cells | Percentage of OD group assigned to cluster 6 |
| -------- | --------------- | -------------------------------------------- |
| OD0.4    | 7               | 0.14%                                        |
| OD1.0    | 11              | 0.22%                                        |
| OD1.7    | 132             | 2.89%                                        |
| OD2.0    | 288             | 7.00%                                        |
| OD2.7    | 275             | 8.53%                                        |
| OD3.2    | 50              | 1.98%                                        |

The highest fraction of cells assigned to cluster 6 occurred in OD2.7, followed by OD2.0.

The number and proportion of Iol-high cells decreased in OD3.2.

These findings suggest that the Iol-associated transcriptional subpopulation was more prevalent in the intermediate-to-higher OD groups examined.

However, OD group labels alone do not establish the underlying physiological mechanism or prove a specific growth phase.

## 5.10 Iol Expression Across OD Groups

Analysis of the entire cell population showed that several core *iol* genes had their highest expression or highest percentage of expressing cells around OD2.0 and OD2.7.

For example, the percentage of cells expressing *iolF* increased from approximately 1.13% in OD0.4 to 6.51% in OD2.7.

Similarly, the percentage expressing *iolD* increased from approximately 1.13% in OD0.4 to 7.81% in OD2.7.

Within cluster 6, several genes also showed increased expression between OD1.7 and OD2.7.

For example:

- *iolF* showed a mean expression of approximately 3.69 at OD1.7 and 4.43 at OD2.7.
- *iolD* increased from approximately 1.18 at OD1.7 to 3.35 at OD2.7.
- *iolG* increased from approximately 0.56 at OD1.7 to 2.92 at OD2.7.
- *iolI* increased from approximately 0.34 at OD1.7 to 1.94 at OD2.7.

Some genes exhibited different patterns, indicating that the pathway-associated transcriptional response was not perfectly uniform.

The number of cluster 6 cells in OD0.4 and OD1.0 was very small, so expression estimates for these two groups within cluster 6 should not be interpreted reliably.

## 5.11 Robustness of the Iol-High Population Across Leiden Resolutions

A major validation step was performed to determine whether the Iol-high population was dependent on the choice of Leiden resolution.

The analysis was repeated at resolutions 0.2, 0.3, 0.5, and 0.7.

The highest-Iol cluster was selected independently at each resolution.

| Resolution | Total clusters | Selected cluster | Selected cluster cells | Mean core Iol score |
| ---------- | -------------- | ---------------- | ---------------------- | ------------------- |
| 0.2        | 63             | 4                | 761                    | 2.1375              |
| 0.3        | 74             | 6                | 765                    | 2.1289              |
| 0.5        | 87             | 6                | 763                    | 2.1331              |
| 0.7        | 96             | 6                | 764                    | 2.1336              |

Although the total number of Leiden clusters varied from 63 to 96, the selected Iol-high population remained similar in size and mean Iol expression.

Pairwise Jaccard similarity results were:

| Resolution comparison | Jaccard similarity |
| --------------------- | ------------------ |
| 0.2 vs 0.3            | 0.9922             |
| 0.2 vs 0.5            | 0.9948             |
| 0.2 vs 0.7            | 0.9935             |
| 0.3 vs 0.5            | 0.9948             |
| 0.3 vs 0.7            | 0.9935             |
| 0.5 vs 0.7            | 0.9987             |

All pairwise similarities exceeded 0.99.

Using resolution 0.5 as the baseline, the selected populations shared:

- 760 cells with resolution 0.2.
- 762 cells with resolution 0.3.
- 763 cells with resolution 0.7.

The corresponding Jaccard similarities were 0.9948, 0.9948, and 0.9987, respectively.

The complete Leiden partitions showed lower ARI values:

| Resolution | ARI relative to resolution 0.5 |
| ---------- | ------------------------------ |
| 0.2        | 0.4744                         |
| 0.3        | 0.7190                         |
| 0.5        | 1.0000                         |
| 0.7        | 0.7846                         |

This difference is important.

The high Jaccard similarities demonstrate that the selected Iol-high population retained almost identical cell membership across the tested resolutions.

The lower ARI values indicate that the overall partitioning of the remaining cells changed more substantially.

Therefore, the Iol-high population appears substantially more stable than the complete clustering structure.

This provides strong computational evidence that the identified population is not simply an artifact of selecting one particular Leiden resolution.

# 6. Discussion

## 6.1 Main Finding

The central finding of this study is the identification of a transcriptionally distinct subpopulation of *Bacillus subtilis* cells associated with elevated expression of myo-inositol catabolism genes.

Cluster 6, containing 763 cells at Leiden resolution 0.5, showed coordinated expression of multiple core *iol* genes.

The observed expression pattern was supported by three complementary analytical approaches:

1. Cluster-associated marker gene identification.
2. KEGG pathway enrichment.
3. PY79 genome annotation.

The convergence of these results strengthens the interpretation that the identified subpopulation has a myo-inositol catabolism-associated transcriptional signature.

## 6.2 Biological Interpretation

The coordinated expression of genes involved in myo-inositol transport and metabolism suggests that a subset of cells may be transcriptionally prepared to utilize inositol-related substrates.

The presence of multiple pathway-associated genes is more informative than the expression of a single gene because it suggests a coordinated metabolic program.

However, transcript abundance alone does not demonstrate metabolic flux, substrate utilization, or actual metabolic activity.

Therefore, the population is described as myo-inositol catabolism-associated rather than definitively metabolically active.

## 6.3 Relationship Between the Iol-High Population and OD Groups

The Iol-high population was most frequently observed in OD2.0 and OD2.7.

The proportion of cells assigned to cluster 6 reached approximately 8.53% in OD2.7.

Several core *iol* genes also showed elevated expression around these OD groups.

These observations suggest an association between OD grouping and the prevalence of the Iol-associated transcriptional signature.

Nevertheless, the available analysis cannot establish whether the observed pattern is driven by nutrient availability, growth conditions, metabolic regulation, environmental stress, or another factor.

Further experimental information would be required to determine the biological explanation.

## 6.4 Robustness of the Identified Population

The Jaccard analysis provided an important additional level of validation.

The selected Iol-high population showed pairwise Jaccard similarities above 0.99 across four Leiden resolutions.

This indicates that almost the same individual cells were selected as belonging to the Iol-high population under different clustering resolutions.

This result is particularly important because the total number of Leiden clusters changed substantially across the tested settings.

The distinction between Jaccard and ARI also shows that the stability of the Iol-high population does not imply that every other cluster remains unchanged.

Overall, the results support the robustness of the selected Iol-high population within the analyzed dataset.

## 6.5 Relevance to Bacterial Population Heterogeneity

The results demonstrate how single-cell transcriptomics can reveal functional heterogeneity that may be obscured by population-average expression measurements.

Instead of assuming that all bacterial cells share the same transcriptional state, the analysis identified a subset with a distinctive metabolic gene-expression pattern.

This illustrates the potential of single-cell transcriptomic approaches for investigating bacterial metabolic specialization and population heterogeneity.

## 6.6 Methodological Significance

The project combined several analytical layers:

- Data quality control.
- Normalization.
- Dimensionality reduction.
- Graph-based clustering.
- Marker identification.
- Pathway enrichment.
- Genome annotation.
- Clustering robustness assessment.

The integration of these approaches allowed the identification and characterization of a candidate functional subpopulation.

The resolution-sensitivity and Jaccard analyses were especially useful for distinguishing a stable selected population from changes in the overall clustering partition.

# 7. Limitations

Several limitations should be considered when interpreting the findings.

## 7.1 Single Primary Biological Sample

The primary analysis was conducted using M14.

Although the dataset contained thousands of cells, these cells do not represent thousands of independent biological replicates.

The results therefore cannot establish reproducibility across independent cultures or biological samples.

## 7.2 Statistical Pseudoreplication

Marker identification used cell-level Wilcoxon testing.

Cells from the same biological sample are not independent biological replicates.

Consequently, very small adjusted p-values may overstate the strength of evidence when interpreted as population-level biological significance.

The marker results are therefore considered exploratory.

## 7.3 Incomplete KEGG Mapping

Only 63 of the 175 positive marker genes were mapped to KEGG.

This incomplete coverage may influence the enrichment results.

The pathway enrichment findings are conditional on the successfully mapped subset and should not be interpreted as a complete functional characterization of all marker genes.

## 7.4 No Direct Metabolic Validation

Gene expression does not directly measure enzyme activity or metabolic flux.

The current analysis cannot prove that the identified cells actively consume myo-inositol.

Metabolomics, isotope tracing, or targeted experimental measurements would be required to establish actual metabolic activity.

## 7.5 Interpretation of OD Groups

OD annotations were used as supplied.

Without additional experimental metadata, the OD groups cannot automatically be interpreted as specific growth phases or time points.

## 7.6 Gene Annotation Limitations

Although core *iol* gene assignments were supported by the PY79 GenBank record, some additional marker genes require further validation.

In particular, gene symbols such as *mmsA* and *acoA/acoB/acoC/acoL* should not be assigned to specific genomic loci without a verified mapping.

## 7.7 Clustering Limitations

UMAP and Leiden clustering depend on analytical parameters, including neighborhood construction and clustering resolution.

The high Jaccard similarities provide evidence of robustness for the selected Iol-high population across the tested resolutions, but do not prove that the population represents a distinct physiological cell type.

## 7.8 No Independent Dataset Validation

The identified Iol-associated transcriptional signature has not yet been validated using an independent single-cell or bulk transcriptomic dataset.

Such validation would strengthen the generalizability of the findings.

## 7.9 Dataset-Specific Cell Identifiers

Synthetic cell identifiers were used during AnnData construction because original barcodes were not established from the available files.

These identifiers are suitable for tracking cells within this analysis but should not be interpreted as original experimental barcodes.

# 8. Conclusion

This project used single-cell transcriptomic analysis to investigate transcriptional heterogeneity in *Bacillus subtilis* PY79.

Following quality control, normalization, dimensionality reduction, and Leiden clustering, a subpopulation of 763 cells was identified with elevated expression of multiple genes associated with myo-inositol catabolism.

The transcriptional signature was supported by marker gene analysis, KEGG pathway enrichment, and PY79 genome annotation.

The most directly relevant enriched pathway was Inositol phosphate metabolism, with a Benjamini–Hochberg adjusted p-value of 2.11 × 10⁻⁸.

The identified Iol-high population was predominantly represented in OD2.0 and OD2.7.

Importantly, the population showed exceptionally high membership stability across four Leiden resolutions, with pairwise Jaccard similarities ranging from 0.9922 to 0.9987.

These results support the existence of a robust, myo-inositol catabolism-associated transcriptional subpopulation within the analyzed M14 dataset.

The findings demonstrate the usefulness of single-cell transcriptomic approaches for investigating bacterial population heterogeneity and identifying candidate functional subpopulations.

However, the results remain exploratory and require independent biological validation before broader conclusions can be drawn.

# 9. Reproducibility and Data Availability

## 9.1 Public Data Sources

The primary transcriptomic dataset is publicly available through NCBI Gene Expression Omnibus.

- GEO series: GSE151940
- Primary sample: GSM4594095
- Organism: *Bacillus subtilis* PY79

The PY79 genome annotation was obtained from NCBI:

- Assembly: GCA_000497485.1
- Chromosome: CP006881.1

## 9.2 Processed Data

The following processed files were generated:

| File                                           | Description                          |
| ---------------------------------------------- | ------------------------------------ |
| `M14_initial.h5ad`                             | Initial AnnData object               |
| `M14_nonzero_cells.h5ad`                       | QC-filtered dataset                  |
| `M14_normalized.h5ad`                          | Normalized expression data           |
| `M14_HVG_annotated.h5ad`                       | Highly variable gene annotation      |
| `M14_PCA.h5ad`                                 | PCA results                          |
| `M14_UMAP_Leiden.h5ad`                         | UMAP coordinates and Leiden clusters |
| `M14_all_cluster_markers_verified.csv`         | Verified cluster marker results      |
| `M14_cluster6_KEGG_enrichment_final_named.csv` | Final named KEGG enrichment results  |
| `M14_cluster6_Iol_integrated_evidence.csv`     | Integrated Iol expression evidence   |

Additional validation outputs were saved in:

```
data/processed/final_validation/
```

## 9.3 Figures

The analysis generated the following figures:

- M14_genes_per_cell.png
- M14_total_expression_per_cell.png
- M14_QC_scatter.png
- M14_highly_variable_genes.png
- M14_top20_HVG_heatmap.png
- M14_PCA_by_OD.png
- M14_UMAP_leiden.png
- M14_UMAP_by_OD.png
- M14_iol_expression_by_OD_heatmap.png
- M14_Iol_mean_expression_by_OD.png
- M14_Iol_pct_expressing_by_OD.png
- M14_Iol_cluster_Jaccard_heatmap.png

## 9.4 Software and Workflow

The analysis was performed in Python using Scanpy, AnnData, NumPy, SciPy, scikit-learn, UMAP, and Biopython.

Scripts were maintained as separate Python files to support reproducibility and modular execution.

The main analysis stages were separated into data preparation, quality control, normalization, dimensionality reduction, clustering, marker analysis, pathway enrichment, and final validation.

# 10. Repository Structure

The project was organized using the following directory structure:

```
Karimoon/
│
├── data/
│   ├── raw/
│   │   ├── GSM4594095_mRNA_M14_200.csv.gz
│   │   ├── GSM4594095_mRNA_M14_gene_names.csv.gz
│   │   ├── GSM4594095_mRNA_M14_ODannotation.csv.gz
│   │   └── PY79_genomic.gbff.gz
│   │
│   └── processed/
│       ├── M14_initial.h5ad
│       ├── M14_nonzero_cells.h5ad
│       ├── M14_normalized.h5ad
│       ├── M14_HVG_annotated.h5ad
│       ├── M14_PCA.h5ad
│       ├── M14_UMAP_Leiden.h5ad
│       ├── M14_all_cluster_markers_verified.csv
│       ├── M14_cluster6_KEGG_enrichment_final_named.csv
│       └── final_validation/
│
├── figures/
│   ├── M14_genes_per_cell.png
│   ├── M14_total_expression_per_cell.png
│   ├── M14_PCA_by_OD.png
│   ├── M14_UMAP_leiden.png
│   ├── M14_UMAP_by_OD.png
│   └── final_validation/
│
├── scripts/
│   └── [Python analysis scripts]
│
├── README.md
└── Scientific_Report.md
```

The structure above describes the intended organized repository. The final GitHub version should include the actual scripts and selected results while avoiding unnecessary large intermediate files.

# 11. References

1. GEO. NCBI Gene Expression Omnibus. Series GSE151940. Public single-cell transcriptomic dataset. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151940
2. Yoshida, K. I., Aoyama, D., Ishio, I., Shibayama, T., & Fujita, Y. (1997). Organization and transcription of the myo-inositol operon, iol, of Bacillus subtilis. Journal of Bacteriology, 179(14), 4591–4598. https://doi.org/10.1128/jb.179.14.4591-4598.1997

   Yoshida, K. I., Yamaguchi, M., Morinaga, T., Kinehara, M., Ikeuchi, M., & Ashida, H. (2008). myo-Inositol catabolism in Bacillus subtilis. Journal of Biological Chemistry, 283(16), 10415–10424. https://doi.org/10.1074/jbc.M708043200
3. Wolf, F. A., Angerer, P., and Theis, F. J. (2018). SCANPY: large-scale single-cell gene expression data analysis. Genome Biology, 19, 15. https://doi.org/10.1186/s13059-017-1382-0
4. Traag, V. A., Waltman, L., and van Eck, N. J. (2019). From Louvain to Leiden: guaranteeing well-connected communities. Scientific Reports, 9, 5233. https://doi.org/10.1038/s41598-019-41695-z
5. Kanehisa, M., and Goto, S. (2000). KEGG: Kyoto Encyclopedia of Genes and Genomes. Nucleic Acids Research, 28(1), 27–30. https://doi.org/10.1093/nar/28.1.27
6. NCBI. *Bacillus subtilis* PY79 genome assembly GCA_000497485.1. https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000497485.1/
7. McInnes, L., Healy, J., and Melville, J. UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction. arXiv:1802.03426.

**Reference note:** The precise bibliographic metadata of the two Yoshida studies should be checked against the original publications before formal submission or publication. The current report uses them as background references for the *B. subtilis* myo-inositol pathway.

# 12. Appendix: Main Analytical Parameters

| Analysis                                      | Parameter          |
| --------------------------------------------- | ------------------ |
| Primary sample                                | M14 / GSM4594095   |
| Initial cells                                 | 25,446             |
| Retained cells                                | 24,702             |
| Measured genes                                | 3,769              |
| Removed cells                                 | 744                |
| Normalization target                          | 10,000             |
| Transformation                                | log1p              |
| Highly variable genes                         | 500                |
| PCA components calculated                     | 30                 |
| PCA components used for neighbors             | 20                 |
| Number of neighbors                           | 15                 |
| UMAP random state                             | 42                 |
| Main Leiden resolution                        | 0.5                |
| Main Leiden clusters                          | 87                 |
| Cluster 6 size                                | 763                |
| Positive cluster 6 marker candidates          | 175                |
| KEGG-mapped marker genes                      | 63                 |
| KEGG-mapped background genes                  | 1,808              |
| Testable KEGG pathways                        | 100                |
| Significant KEGG pathways (adjusted p < 0.05) | 3                  |
| Tested Leiden resolutions                     | 0.2, 0.3, 0.5, 0.7 |
| Pairwise Iol-high Jaccard range               | 0.9922–0.9987      |

# Final Project Statement

This project demonstrates an end-to-end computational workflow for investigating bacterial single-cell transcriptomic heterogeneity.

By combining quality control, normalization, dimensionality reduction, graph-based clustering, marker gene analysis, pathway enrichment, genome annotation, and clustering robustness assessment, the study identified a stable myo-inositol catabolism-associated subpopulation in *Bacillus subtilis* PY79.

The project provides practical experience in single-cell bioinformatics, Python-based data analysis, functional annotation, and reproducible computational research.