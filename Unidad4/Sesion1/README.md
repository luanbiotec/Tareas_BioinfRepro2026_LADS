
# UNIT 4 — SESSION 1: Differential Expression Analysis of Mouse Microarray Data

**Student:** Luan Americo Da Silva  
**Program:** PhD in Biomedical Sciences, University of Chile  
**Course:** Reproducible Bioinformatics  
**Unit:** 4 — Session 1  
**Date:** December 9, 2026

## 1. General Description

This repository contains the differential expression analysis of mouse microarray data using a complete expression matrix and its corresponding annotation file. The objective was to evaluate the effects of genotype, treatment, and the interaction between these two factors on gene expression profiles.

The analysis was performed using 16 samples distributed across four experimental groups, with four replicates per group. The differential expression tutorial provided for this activity was used as a reference, adapting the quality-control criteria, filtering procedures, number of permutations, FDR threshold, and gene/probe identifier selection.

In addition to the statistical analysis, the global structure of the data was explored using Principal Component Analysis (PCA), expression intensity distributions were examined, and a functional enrichment analysis was performed using Gene Ontology (GO).

## 2. Experimental Design

The experimental design corresponds to a two-factor factorial model:

- **Genotype:** B (C57BL/6J) and BY (C57BL/6J-chrY congenic).
- **Treatment:** C (castrated) and I (intact).

Each combination of these factors constitutes an experimental group:

| Group | Genotype | Treatment | Replicates |
|---|---|---|---:|
| B.C | C57BL/6J | Castrated | 4 |
| B.I | C57BL/6J | Intact | 4 |
| BY.C | C57BL/6J-chrY congenic | Castrated | 4 |
| BY.I | C57BL/6J-chrY congenic | Intact | 4 |

This design allows the evaluation of the main effects of genotype and treatment, as well as the interaction between them. The interaction is particularly relevant because it makes it possible to identify treatment responses that may differ depending on genotype, and vice versa.

## 3. Input Data and Processing

### 3.1. Files Used

The main files used in this analysis were:

- `Illum_data.txt`: complete expression matrix containing 25,697 probes and 16 samples.
- `MouseRef-8_annot_full.txt`: annotation file corresponding to the 25,697 probes.
- `YChrom_design.csv`: file containing the experimental design information.

The complete expression matrix and annotation file were used to avoid restricting the analysis to a subset of probes.

As an independent exercise, a random subset of 5,000 probes was generated using `set.seed(2026)` and exported as `Illum_data_sample.txt`. This file was created to complete the random-selection exercise and did not replace the complete matrix used in the main analysis.

### 3.2. Quality Control and Detection Filtering

First, probe quality was evaluated using the categories available in the annotation file. Probes classified as `Bad` and `No match` were excluded, whereas probes classified as `Good` and `Perfect`, including their variants, were retained.

Of the initial 25,697 probes, 24,326 passed this first criterion.

Subsequently, a filter based on `Detection P-value` values was applied. A probe was considered present when it had a value below 0.04 in at least one of the four samples within each experimental group. Since each group contains four replicates, this criterion is equivalent to requiring detection in at least 25% of the samples in each group.

After applying both filters, 11,358 probes were retained for differential expression analysis.

### 3.3. Tutorial Parameters and Modifications

The following adaptations were introduced relative to the original tutorial:

- **Permutations:** the number of permutations was increased to 500.
- **FDR threshold:** a value of 0.19 was established.
- **Identifier selection:** the `any` criterion was replaced with `all` in the corresponding gene/probe identifier selection steps.
- **Probes without annotation:** when a probe did not have an Entrez identifier, its original `ProbeID` was used as an individual identifier in general analyses.
- **Interaction-specific contrasts:** the analysis was first restricted to probes with `FDR.Int ≤ 0.19`. Subsequently, all probes associated with each identifier within this subset were required to meet the corresponding contrast criterion.
- **GO enrichment:** probes without an Entrez identifier were excluded, and the `all` criterion was applied to annotated probes associated with each identifier.

These modifications were intended to explicitly implement the selection criteria required by the activity. It is important to distinguish between the resulting gene/probe identifiers and the number of unique genes, since probes without Entrez annotation are counted individually using their `ProbeID`.

## 4. Results

### 4.1. Quality Control and Selected Probes

The initial processing reduced the matrix from 25,697 probes to 24,326 after quality control. The detection filter subsequently reduced the dataset to 11,358 probes.

This reduction indicates that a substantial proportion of the initial probes did not meet the established quality or detection criteria. Applying both filters helps focus the analysis on probes with usable experimental information and evidence of detection across all experimental groups.

### 4.2. Principal Component Analysis

Principal Component Analysis (PCA) was used to explore the overall variability among the 16 samples after normalization and filtering.

The first two principal components explained 27.7% and 23.6% of the total variance, respectively, accounting for 51.3% cumulatively.

PC1 represents the direction of greatest variability in the dataset and explains 27.7% of the total variance. PC2 represents the second major direction of variability, independent of PC1, and explains an additional 23.6%. Together, these two components summarize 51.3% of the total variability, while the remaining 48.7% is distributed across the subsequent components.

The graphical representation shows a sample distribution compatible with genotype-associated separation along the first component and treatment-associated separation along the second component.

This visual organization suggests that both factors contribute to the global variability of the expression profiles. However, PCA is exploratory and cannot establish statistical significance or demonstrate that genotype or treatment causes the observed separation; these effects must be evaluated using the differential expression model.

![Figure 1](DE_tutorial_revision/output/PCA_samples.png)

**Figure 1. Principal Component Analysis of samples after normalization and filtering.** Each point represents one sample. Color indicates genotype (B or BY), while point shape represents treatment (C: castrated; I: intact). PC1 and PC2 explain 27.7% and 23.6% of the total variance, respectively. The distribution suggests a sample organization associated with both experimental factors.

### 4.3. Expression Intensity Distribution and Quality Control

Expression intensity distributions were examined using boxplots to evaluate variability between samples and the distribution of probes classified according to their quality.

The first plot compares the log2 intensities of probes classified as `Bad` and `Good` across the 16 arrays. The distributions of these two categories are not equivalent, supporting the importance of considering probe quality classification before performing downstream analyses.

![Figure 2](DE_tutorial_revision/output/boxplot_raw_probe_qc.png)

**Figure 2. Distribution of log2 intensities according to probe quality classification.** The boxplots represent the intensities of probes classified as `Bad` and `Good` in each of the 16 samples. The plot illustrates differences in intensity distributions between the two categories and helps assess the relevance of the applied filtering procedure.

The second plot allows the comparison of intensity distributions according to treatment and array position. Variability can be observed across the represented positions and conditions, highlighting the importance of considering the experimental structure and normalization procedures before interpreting differences between groups.

![Figure 3](DE_tutorial_revision/output/boxplot_raw_treatment.png)

**Figure 3. Distribution of log2 intensities according to treatment and array position.** The intensity distributions for the intact (I) and castrated (C) conditions are shown, grouped according to the positions indicated on the horizontal axis.

### 4.4. Relationships Between Samples

The scatterplot matrix allows the exploration of relationships between expression intensities across the different samples. Each panel represents a comparison between a pair of arrays, while the diagonal contains the distribution of each individual sample.

This figure can be used to examine the overall consistency of expression intensities between samples and identify potential differences in their distributions.

In each off-diagonal panel, the horizontal axis represents the raw log2 intensity values from one array, and the vertical axis represents the corresponding values from another array. Each point represents a probe measured in both arrays. Therefore, the position of each point indicates how the intensity of that probe compares between the two samples.

If the points form a relatively narrow cloud around a diagonal pattern, this suggests greater visual agreement between the two arrays. A wider cloud or more dispersed points indicates greater variability in the relative intensities. The diagonal panels show the individual intensity distributions of each array rather than comparisons between samples.

No Pearson or Spearman correlation coefficients were calculated in this analysis. Therefore, the interpretation is restricted to the visual patterns in the scatterplot matrix. Without numerical correlation measures, it is not possible to establish a quantitative ranking of sample similarity or conclude that all samples have equivalent concordance.

![Figure 4](DE_tutorial_revision/output/Pairs_scatter_log2.png)

**Figure 4. Scatterplot matrix of log2 expression intensities across the 16 samples.** Each off-diagonal panel shows the relationship between the intensity values of two samples. Each point represents a probe measured in both arrays, with raw log2 intensity values displayed on the horizontal and vertical axes. The diagonal panels show the individual intensity distributions of each sample. This visualization allows the inspection of overall agreement between arrays and the identification of potential patterns of variability across samples.

### 4.5. Differential Expression: Genotype, Treatment, and Interaction

Differential expression analysis allowed the simultaneous evaluation of the main effects of genotype and treatment, as well as the interaction between these two factors.

The False Discovery Rate (FDR) is a multiple-testing correction approach used to control the expected proportion of false-positive results among the identifiers declared significant. It is particularly important in microarray experiments because thousands of probes are tested simultaneously. Without multiple-testing correction, the probability of obtaining false-positive results increases substantially.

The FDR threshold used in this analysis was 0.19, following the original tutorial. This is a relatively permissive threshold and should be considered when interpreting the results.

The classification of results was performed using the FDR criteria established in the adapted tutorial. The following table summarizes the distribution of gene/probe identifiers according to the combination of results for the three effects:

| FDR genotype | FDR treatment | FDR interaction | Gene/probe identifiers |
|---:|---:|---:|---:|
| 0 | 0 | 0 | 3,905 |
| 0 | 0 | 1 | 80 |
| 0 | 1 | 0 | 1,560 |
| 0 | 1 | 1 | 97 |
| 1 | 0 | 0 | 1,661 |
| 1 | 0 | 1 | 96 |
| 1 | 1 | 0 | 938 |
| 1 | 1 | 1 | 115 |

In this classification, a value of 0 indicates that the identifier meets the established FDR criterion for the corresponding effect, whereas a value of 1 indicates that it does not meet the criterion.

A total of 388 gene/probe identifiers were identified across the four categories with significant interaction (80 + 97 + 96 + 115). This indicates that a subset of identifiers shows statistical evidence of a genotype–treatment interaction according to the model and criteria used. The presence of an interaction is relevant because the main effects should not be interpreted in isolation for these identifiers.

![Figure 5](DE_tutorial_revision/output/vennDiagram_DiffExprs.png)

**Figure 5. Distribution of gene/probe identifiers associated with genotype, treatment, and interaction effects.** The Venn diagram represents the distribution of identifiers classified according to the FDR criteria for genotype (Geno), treatment (Trt), and interaction (Int) effects. The values in the intersections indicate identifiers that simultaneously meet the criteria for the corresponding effects, whereas the value outside the sets represents identifiers that do not meet any of the three criteria. Overall, 388 identifiers belong to categories with significant interaction.

### 4.6. Interaction Decomposition

To further explore the interaction between genotype and treatment, specific contrasts were evaluated for the genotype effect within each treatment condition and for the treatment effect within each genotype.

In the first analysis, the genotype effect was compared between intact and castrated conditions:

| FDR genotype in intact animals | FDR genotype in castrated animals | Identifiers |
|---:|---:|---:|
| 0 | 0 | 17 |
| 0 | 1 | 382 |
| 1 | 0 | 124 |
| 1 | 1 | 71 |

In the second analysis, the treatment effect was compared between genotypes B and BY:

| FDR treatment in B | FDR treatment in BY | Identifiers |
|---:|---:|---:|
| 0 | 0 | 4 |
| 0 | 1 | 361 |
| 1 | 0 | 117 |
| 1 | 1 | 112 |

These results show how identifiers are distributed according to the presence or absence of statistical evidence in each contrast.

For example, in the genotype analysis, 382 identifiers meet the criterion in the intact condition but not in the castrated condition, whereas 124 show the opposite pattern.

Similarly, in the treatment analysis, 361 identifiers meet the criterion in genotype BY but not in B, whereas 117 show the opposite pattern.

It is important to note that these specific contrasts were calculated using the subset of probes that had previously met the interaction criterion (`FDR.Int ≤ 0.19`). Therefore, these results do not represent an independent evaluation of all probes in the matrix, but rather an exploration of identifiers previously associated with the interaction.

A significant result in one condition and a non-significant result in another does not, by itself, demonstrate that the effects are statistically different. The interaction term must be considered directly to establish whether the effect of one factor depends on the level of the other factor.

![Figure 6](DE_tutorial_revision/output/vennDiagram_Int.png)

**Figure 6. Distribution of identifiers according to genotype-specific and treatment-specific contrasts.** The left panel represents the genotype response under intact (I) and castrated (C) conditions. The right panel represents the treatment response in genotypes B and BY. The intersections indicate identifiers that meet the FDR criterion in both compared conditions, while the exclusive regions represent identifiers that meet the criterion in only one condition. The external values correspond to identifiers that do not meet the criterion in either of the two contrasts within the evaluated subset.

### 4.7. Functional Enrichment: Gene Ontology

Functional enrichment analysis was performed using Entrez identifiers associated with the interaction results and the Biological Process (BP) ontology.

A total of 10,140 GO terms were identified, and 4,735 non-trivial terms were evaluated using the `classic` and `elim` algorithms implemented in `topGO`, with Fisher's exact test.

Among the terms with the lowest p-values according to the `elim` algorithm were processes related to:

- Regulation of interleukin-13 production.
- Autocrine signaling.
- Regulation of glucocorticoid receptor signaling.
- Wnt signaling pathway.
- Positive chemotaxis.
- Transmembrane receptor protein tyrosine kinase signaling.
- Positive regulation of I-kappaB phosphorylation.
- Glomerular visceral epithelial cell differentiation.
- Glomerulus vasculature development.

The following table summarizes the top 10 biological processes ranked according to the Fisher `elim` p-value.

| GO ID | Biological process | Annotated identifiers | Significant identifiers | Expected | Fisher elim p-value |
|---|---|---:|---:|---:|---:|
| GO:0032656 | Regulation of interleukin-13 production | 5 | 4 | 0.23 | 2.1e-05 |
| GO:0035425 | Autocrine signaling | 6 | 4 | 0.28 | 6.2e-05 |
| GO:2000322 | Regulation of glucocorticoid receptor signaling | 7 | 4 | 0.32 | 1.4e-04 |
| GO:0016055 | Wnt signaling pathway | 231 | 23 | 10.64 | 3.9e-04 |
| GO:0050918 | Positive chemotaxis | 24 | 6 | 1.11 | 6.1e-04 |
| GO:0072112 | Glomerular visceral epithelial cell differentiation | 10 | 4 | 0.46 | 7.5e-04 |
| GO:0007169 | Transmembrane receptor protein tyrosine kinase signaling pathway | 315 | 31 | 14.51 | 8.7e-04 |
| GO:0070142 | Synaptic vesicle budding | 5 | 3 | 0.23 | 9.0e-04 |
| GO:1903721 | Positive regulation of I-kappaB phosphorylation | 5 | 3 | 0.23 | 9.0e-04 |
| GO:0072012 | Glomerulus vasculature development | 18 | 5 | 0.83 | 1.05e-03 |

The presence of terms associated with cellular signaling, immune regulation, and chemotaxis suggests that identifiers associated with the interaction may be related to several biological regulatory processes.

Among the highlighted results, the Wnt signaling pathway (`GO:0016055`) included 23 significant identifiers, compared with an expected value of 10.64. The transmembrane receptor protein tyrosine kinase signaling pathway (`GO:0007169`) also showed enrichment, with 31 significant identifiers compared with 14.51 expected.

However, these results must be interpreted cautiously. The reported values are nominal Fisher p-values and have not been adjusted for multiple testing. Therefore, the functional enrichment results should be considered exploratory and do not, by themselves, provide evidence of pathway activation or inhibition. Interpretation requires consideration of the direction of expression changes, the composition of the selected identifiers, and subsequent validation.

## 5. Discussion

The analysis allowed the characterization of expression profiles from 16 samples organized in a factorial genotype–treatment design. The application of sequential quality-control and detection criteria reduced the initial set of 25,697 probes to 11,358 probes used in the differential expression analysis.

PCA visualization showed a sample organization compatible with the contribution of both experimental factors to global variability. This observation is consistent with the factorial structure of the design and supports the joint evaluation of genotype, treatment, and their interaction.

The classification of differential expression results identified 388 gene/probe identifiers in categories with significant interaction. This finding is particularly relevant because it suggests that some expression responses cannot be adequately described by considering the main effects independently. Interaction decomposition allowed further exploration of how these responses are distributed between intact and castrated conditions, as well as between genotypes B and BY.

Nevertheless, statistical significance in one contrast must be distinguished from a direct biological difference between conditions. The presence of an identifier that is significant in one group but not in another does not, by itself, demonstrate that the two groups differ significantly. Interpretation must consider the interaction contrast and the specific comparisons defined in the model.

Functional enrichment identified terms related to Wnt signaling, transmembrane receptor protein tyrosine kinase signaling, chemotaxis, and the regulation of immune-related processes. These results provide potential directions for biological interpretation but should be considered exploratory because the reported p-values were not adjusted for multiple testing.

## 6. Limitations

The following limitations should be considered when interpreting the results:

1. The FDR threshold of 0.19 is relatively permissive and may increase the number of selected results. Therefore, the identified gene/probe identifiers should be interpreted in light of this criterion.
2. The `all` selection criterion is more restrictive than `any`, but its application depends on the probe subset considered in each analysis step.
3. GO enrichment results are based on nominal p-values and require complementary analyses and validation.
4. PCA, boxplots, and scatterplot matrices are exploratory tools and do not replace the statistical tests performed by the differential expression model.

## 7. Conclusions

This analysis implemented a workflow to study differential expression in a mouse microarray factorial design, using the complete expression matrix and its corresponding annotation.

A total of 11,358 probes were retained after applying quality-control and detection criteria. The analysis was performed using 500 permutations and an FDR threshold of 0.19, incorporating the `all` criterion for gene/probe identifier selection.

A total of 388 identifiers were identified in categories with a significant genotype–treatment interaction. Specific contrasts allowed further exploration of the distribution of these responses across the experimental conditions.

Finally, functional enrichment analysis identified potentially relevant biological processes, including Wnt signaling, chemotaxis, and transmembrane receptor protein tyrosine kinase signaling. These findings should be considered exploratory and provide a basis for subsequent analyses.

Overall, this work integrates quality control, filtering, exploratory analysis, differential expression, and functional enrichment while documenting the methodological adaptations required to reproduce the analysis.

