# Unit 4 — Session 2

# Gene Expression Clustering Analysis

**Course:** Reproducible Bioinformatics
**Program:** PhD in Biomedical Sciences
**Student:** Luan Americo Da Silva
**Date:** December 13, 2026

---

## 1. Introduction

Clustering analysis is an exploratory tool used to identify patterns of similarity among gene expression profiles and biological samples. Through clustering methods, it is possible to identify groups of genes with similar expression patterns and assess the proximity between samples based on their molecular profiles.

In this work, clustering analysis was performed using gene expression data obtained from a microarray experiment. Only genes previously selected through differential expression analysis were included, considering the effects of genotype, treatment, and the interaction between both factors.

Two clustering strategies were implemented: partitioning clustering using K-means and hierarchical clustering. The number of clusters was evaluated using within-cluster sum of squares (SSQ) plots, while the hierarchical structure was examined through dendrograms.

## 2. Objectives

### 2.1. General objective

To identify patterns of similarity among genes and samples using clustering methods applied to normalized gene expression data previously selected through differential expression analysis.

### 2.2. Specific objectives

- Select significant genes based on differential expression analysis results.
- Process and standardize gene expression data.
- Evaluate the appropriate number of clusters using SSQ plots.
- Apply K-means to explore the clustering structure of genes and samples.
- Perform hierarchical clustering of samples using Euclidean distance.
- Perform hierarchical clustering of genes using the complement of Pearson correlation.
- Interpret the resulting clusters and discuss their limitations.

## 3. Materials and Methods

### 3.1. Data and gene selection

The results from the differential expression analysis performed in Unit 4, Session 1, were used. The expression matrix consisted of 16 samples equally distributed across four experimental conditions, defined by the combination of genotype and treatment:

- B.I: genotype B, treatment I.
- BY.I: genotype BY, treatment I.
- B.C: genotype B, treatment C.
- BY.C: genotype BY, treatment C.

Significant features were selected using an FDR threshold of < 0.05 in at least one of the following effects:

- Genotype (`FDR.Geno`).
- Treatment (`FDR.Trt`).
- Genotype × treatment interaction (`FDR.Int`).

Initially, **3,861 significant probes** were identified. After excluding probes without an identifiable gene symbol, **3,854 probes** were retained, corresponding to **3,242 unique genes**.

### 3.2. Data normalization and processing

The complete expression matrix (`Illum_data.txt`), containing 25,697 probes and 16 samples, was used. Data were normalized using quantile normalization with the `normalize.quantiles()` function from the `preprocessCore` package.

Subsequently, the selected probes were matched to their corresponding gene symbols. When a gene was represented by more than one probe, its normalized expression values were consolidated by calculating the average across the corresponding probes. This procedure followed a methodological criterion agreed upon with the instructor during class, with the aim of performing the clustering analysis at the level of unique genes.

This procedure resulted in an expression matrix containing **3,242 genes × 16 samples**.

Finally, expression profiles were standardized on a per-gene basis using Z-scores:

[
Z\_{ij}=\frac{x\_{ij}-\overline{x_i}}{s_i}
]

Where (x\_{ij}) represents the expression of gene (i) in sample (j), (\overline{x_i}) corresponds to the mean expression of gene (i) across samples, and (s_i) represents its standard deviation.

Standardization allowed relative expression patterns to be compared across samples, reducing the influence of differences in absolute expression magnitude among genes.

### 3.3. Partitioning clustering using K-means

K-means clustering was independently applied to genes and samples. Solutions ranging from k = 1 to k = 15 were evaluated using the within-cluster sum of squares (SSQ).

The number of clusters was selected through visual inspection of the elbow method, identifying the point beyond which increasing k produced progressively smaller reductions in SSQ.

A value of **k = 5** was selected for both analyses.

The models were calculated using 50 random initializations (`nstart = 50`), a maximum of 500 iterations (`iter.max = 500`), and the Lloyd algorithm to improve solution stability.

### 3.4. Hierarchical clustering of samples

To group the samples, Euclidean distances were calculated using the expression profiles of the 3,242 standardized genes.

Hierarchical clustering was performed using the `ward.D2` method, which aims to minimize the increase in within-cluster variance during cluster merging.

The resulting structure was represented by a dendrogram of 16 samples. Labels were colored according to the four experimental conditions to facilitate their identification and interpretation. In addition, a visual partition into five clusters was incorporated using rectangles on the dendrogram.

### 3.5. Hierarchical clustering of genes

To group genes according to the similarity of their expression patterns, Pearson correlation was calculated between their profiles across the 16 samples.

The distance was defined as the complement of the correlation:

[
d\_{ij}=1-r\_{ij}
]

Where (r\_{ij}) represents the Pearson correlation coefficient between the expression profiles of genes (i) and (j).

Clustering was performed using the `average` linkage method with the resulting distance matrix. The dendrogram corresponding to the 3,242 genes was plotted, and a five-cluster cut was used to visualize the clustering structure.

The `average` method was selected because the distance based on (1 − r) does not guarantee the Euclidean distance properties required to directly apply Ward's criterion.

## 4. Results

### 4.1. Gene selection and expression matrix

Applying the FDR criterion identified 3,861 significant probes in at least one of the three evaluated effects. After excluding probes without identifiable gene annotations, 3,854 probes were retained, corresponding to 3,242 unique genes.

Probe consolidation reduced redundancy associated with the representation of the same gene by multiple probes. As a result, an expression matrix containing 3,242 genes and 16 samples was obtained and used as input for subsequent analyses.

### 4.2. Determination of the number of clusters using SSQ

The within-cluster sum of squares was evaluated for solutions ranging from one to fifteen clusters, both for genes and samples.


![Gráfico SSQ para clustering de genes](output/SSQ_genes.png)

**Figure 1. Selection of the number of clusters for genes using SSQ.** Within-cluster sum of squares (SSQ) curve for k values ranging from 1 to 15, calculated from the standardized expression profiles of 3,242 genes. Visual inspection of the elbow method supported the selection of k = 5 for the clustering analysis.

The SSQ curve showed a progressive decrease as the number of clusters increased. Visual inspection of the plot identified an inflection point around k = 5, beyond which the reduction in within-cluster variability provided progressively smaller benefits. Therefore, a five-cluster solution was selected for the genes.


![Gráfico SSQ para clustering de muestras](output/SSQ_muestras.png)

**Figure 2. Selection of the number of clusters for samples using SSQ.** Within-cluster sum of squares (SSQ) curve for k values ranging from 1 to 15, calculated from the expression profiles of the 16 samples. Visual inspection of the elbow method supported the selection of k = 5 for the sample clustering analysis.

A similar pattern of SSQ reduction was observed for the samples. Visual inspection also supported the selection of k = 5 as a reasonable solution for exploring the clustering structure of the samples.

The selection of five clusters represents an exploratory criterion based on the shape of the curves and does not necessarily imply the existence of a single optimal biological solution.

### 4.3. Hierarchical clustering of samples

Hierarchical clustering of samples was performed using Euclidean distance and the Ward.D2 method on the expression profiles of the 3,242 genes.


![Dendrograma jerárquico de individuos](output/Dendrograma_individuos.png)

**Figure 3. Hierarchical dendrogram of samples.** Hierarchical clustering of the 16 samples using Euclidean distance and the Ward.D2 method, based on the standardized expression profiles of 3,242 genes. Labels are colored according to the four experimental conditions (B.I, BY.I, B.C, and BY.C), while the rectangles delimit a hierarchical partition into five clusters.

The dendrogram represents the similarity relationships among the 16 samples. Labels were colored according to their experimental conditions (B.I, BY.I, B.C, and BY.C), allowing the origin of each sample to be identified and the distribution of experimental conditions across the tree to be visually examined. In addition, rectangles were included to delimit a hierarchical partition into five clusters.

The hierarchical structure allows exploration of whether global expression similarities are associated with the experimental conditions, although proximity between samples does not, by itself, demonstrate a causal effect of genotype or treatment.

### 4.4. Hierarchical clustering of genes

Hierarchical clustering of genes was performed using the distance based on the complement of Pearson correlation (1 − r), with the `average` linkage method.


![Dendrograma jerárquico de genes](output/Dendrograma_genes.png)

**Figure 4. Hierarchical dendrogram of genes.** Hierarchical clustering of 3,242 genes using the distance based on the complement of Pearson correlation (1 − r) and the `average` linkage method. The rectangles delimit the dendrogram partition into five clusters.

The dendrogram represents similarity patterns among the 3,242 selected genes. Due to the large number of elements, the visualization displays a dense structure and does not allow individual gene labels to be identified.

Nevertheless, the hierarchical organization of the expression profiles and the partition into five clusters can be observed. These groups bring together genes that exhibit relatively similar expression patterns across the analyzed samples.

Unlike clustering based on absolute expression levels, the 1 − r distance prioritizes similarity in expression variation patterns among genes.

### 4.5. K-means results

Applying K-means with k = 5 produced the following cluster sizes:

**Genes:**

| Cluster   | Number of genes |
| --------- | --------------: |
| 1         |             753 |
| 2         |             462 |
| 3         |             738 |
| 4         |             532 |
| 5         |             757 |
| **Total** |       **3,242** |

The distribution shows that genes were assigned to five groups of different sizes, with no single cluster containing the majority of elements.

**Samples:**

| Cluster   | Number of samples |
| --------- | ----------------: |
| 1         |                 4 |
| 2         |                 4 |
| 3         |                 4 |
| 4         |                 2 |
| 5         |                 2 |
| **Total** |            **16** |

For the samples, K-means generated three groups containing four samples each and two groups containing two samples each. This distribution reflects the mathematical solution obtained by the algorithm and should not be directly confused with the four experimental groups defined by genotype and treatment.

It is important to note that K-means and hierarchical clustering are different procedures. Therefore, their cluster assignments are not necessarily expected to coincide.

## 5. Discussion

The analysis allowed the organization of gene expression profiles to be explored using two complementary clustering strategies. Prior selection based on differential expression focused the analysis on a subset of genes with statistical evidence of association with at least one of the evaluated experimental effects.

Probe consolidation by gene symbol made it possible to work with unique gene-level units and avoid redundant representation of the same gene through multiple probes. This strategy, methodologically agreed upon with the instructor during class, allowed clustering analysis to be performed at the gene level while maintaining an expression matrix representative of the selected gene profiles.

Gene-wise standardization was important for the analysis because it allowed relative expression patterns to be compared without genes with high absolute expression values dominating the distance calculations solely due to their expression magnitude.

The SSQ plots supported the selection of k = 5 for both genes and samples. This choice was based on visual inspection of the elbow method and represents an exploratory decision. The shape of the curves does not guarantee that five is the biologically true number of groups, but rather suggests a reasonable solution for summarizing the data structure.

Hierarchical clustering of samples allowed the similarity relationships among samples to be examined by considering the expression profiles of the selected genes simultaneously. Identifying experimental conditions through colors facilitates dendrogram interpretation, while the rectangles allow visualization of a hierarchical partition into five clusters.

Furthermore, hierarchical clustering of genes based on 1 − r allowed genes to be grouped according to the similarity of their expression patterns, independently of their absolute expression levels. The large number of genes limits dendrogram readability, but the overall structure allows the partition into five groups to be recognized. Further analyses, such as functional enrichment and molecular pathway assessment, would be required to investigate their biological interpretation.

Finally, the results should be interpreted considering the cohort size, consisting of 16 samples, and the exploratory nature of the methods used. FDR-based selection and subsequent clustering identify patterns of similarity but do not, by themselves, establish molecular mechanisms or causal relationships.

## 6. Conclusions

The analysis made it possible to identify and explore patterns of similarity among genes and samples using partitioning and hierarchical clustering methods.

FDR-based selection identified 3,861 significant probes, which, after annotation and consolidation, resulted in 3,242 unique genes.

Evaluation using SSQ plots supported the exploratory selection of five clusters for both genes and samples. K-means allowed the distribution of elements across groups to be characterized, while hierarchical clustering provided a visualization of similarity relationships among samples and gene expression profiles.

The use of Euclidean distance for samples and the complement of Pearson correlation for genes addressed two complementary questions: overall similarity among samples and similarity in gene expression patterns.

Overall, the implemented procedures fulfilled the exploratory objectives of the analysis. However, the biological interpretation of the groups requires complementary analyses to determine whether the identified patterns are associated with specific functional processes or molecular mechanisms.

## 7. Files

The graphical results and analysis objects were stored in the `output/` directory.

| File                                | Description                                            |
| ----------------------------------- | ------------------------------------------------------ |
| `Dendrograma_individuos.pdf`        | PDF version of the hierarchical dendrogram of samples. |
| `Dendrograma_individuos.png`        | PNG version of the hierarchical dendrogram of samples. |
| `Dendrograma_genes.pdf`             | PDF version of the hierarchical dendrogram of genes.   |
| `Dendrograma_genes.png`             | PNG version of the hierarchical dendrogram of genes.   |
| `SSQ_genes.png`                     | SSQ plot for genes.                                    |
| `SSQ_muestras.png`                  | SSQ plot for samples.                                  |
| `Resultados_clustering.RData`       | Backup of clustering objects.                          |
| `Resultados_analisis_Sesion2.RData` | Backup of the main analysis objects and results.       |

R objects were saved in `.RData` files, allowing the processed matrices, K-means results, distance matrices, and dendrograms to be recovered without repeating all calculations.
