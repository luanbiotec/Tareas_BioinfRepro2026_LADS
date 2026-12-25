Differential Gene Expression Analysis from RNA Sequencing Data
================
Luan Americo Da Silva
23-12-2026

- [1. Introduction](#1-introduction)
- [2. Methods](#2-methods)
  - [2.1. Dataset and experimental
    design](#21-dataset-and-experimental-design)
  - [2.2. Procedures described in the tutorial: steps
    4–7](#22-procedures-described-in-the-tutorial-steps-47)
  - [2.3. Count processing and filtering (steps
    8.1–8.2)](#23-count-processing-and-filtering-steps-8182)
  - [2.4. Differential expression according to growth condition (step
    8.3)](#24-differential-expression-according-to-growth-condition-step-83)
  - [2.5. Differential expression according to genotype (step
    8.4)](#25-differential-expression-according-to-genotype-step-84)
  - [2.6. Result generation (step 8.5)](#26-result-generation-step-85)
  - [2.7. Analysis code](#27-analysis-code)
- [3. Results and Discussion](#3-results-and-discussion)
  - [3.1. Gene filtering](#31-gene-filtering)
  - [3.2. Comparison according to growth
    condition](#32-comparison-according-to-growth-condition)
  - [3.3. Comparison according to
    genotype](#33-comparison-according-to-genotype)
  - [3.4. Data visualization](#34-data-visualization)
    - [Expression according to growth
      condition](#expression-according-to-growth-condition)
    - [Expression according to
      genotype](#expression-according-to-genotype)
    - [P-value distributions](#p-value-distributions)
    - [P-values versus FDR](#p-values-versus-fdr)
  - [3.5. Discussion](#35-discussion)
- [4. Conclusions](#4-conclusions)

# 1. Introduction

RNA sequencing (RNA-seq) enables the investigation of gene expression
levels under different experimental conditions. Bioinformatics tools and
statistical methods can be used to identify genes whose expression
changes between experimental groups.

This study analyzes four RNA-seq libraries from *Sulfolobus
acidocaldarius*. The experimental design includes two genotypes,
Wildtype and Mutant (Lrs14-like knockdown), grown under two conditions:
planktonic growth and biofilm formation.

The main objective is to identify differentially expressed genes
according to growth condition and genotype, following the analytical
workflow described in the course tutorial.

# 2. Methods

## 2.1. Dataset and experimental design

Four gene-count files corresponding to the following experimental
conditions were used:

| File           | Genotype | Condition  |
|:---------------|:---------|:-----------|
| MW001_P.count  | Wildtype | Planktonic |
| MW001_B3.count | Wildtype | Biofilm    |
| 0446_P.count   | Mutant   | Planktonic |
| 0446_B3.count  | Mutant   | Biofilm    |

The four count files were copied to the student’s personal working
directory. The original files in the shared server directory were
preserved without modification.

## 2.2. Procedures described in the tutorial: steps 4–7

Although the present assignment was performed starting from step 8, the
preceding stages of the workflow are described below.

**Quality control (step 4).** The tutorial proposes using NGSQC Toolkit
through the IlluQC_PRLL.pl tool, executed via the `illuqc` alias. This
tool generates sequencing quality statistics and reports, including
information on base quality and GC content.

**Sequence filtering (step 5).** Reads are filtered according to their
Phred quality scores, removing sequences that do not meet the specified
quality criteria. The tutorial uses a Phred quality threshold of 20
across at least 80% of the read length.

**Read alignment (step 6).** Filtered reads are aligned against the *S.
acidocaldarius* reference genome using BWA-MEM. A SAM file is generated
for each library.

**Gene abundance estimation (step 7).** HTSeq-count is used to assign
aligned reads to genes defined in the GFF3 annotation file. This
procedure generates gene-level count files for each library.

These stages are described according to the tutorial’s workflow. They
were not repeated in this assignment because previously generated
`.count` files were used. Therefore, no original quality-control or
alignment results are presented as having been generated in this
analysis.

## 2.3. Count processing and filtering (steps 8.1–8.2)

The analysis was performed in R version 4.4.3 using the `edgeR` package.

The four count files were combined into a single count matrix, verifying
the correspondence of gene identifiers across all libraries.

The tutorial uses the `cpm()` function to obtain normalized values and
refers to these results as RPKM. However, `cpm()` calculates *counts per
million* (CPM), not RPKM. The computational procedure was retained to
reproduce the tutorial.

Genes with expression values greater than 1 CPM in at least three of the
four libraries were retained. HTSeq technical categories were also
excluded.

## 2.4. Differential expression according to growth condition (step 8.3)

Planktonic and biofilm conditions were compared using `edgeR`.

A `DGEList` object was created, normalization factors were calculated
using `calcNormFactors()`, and common and gene-specific dispersions were
estimated using `estimateCommonDisp()` and `estimateTagwiseDisp()`.

Finally, `exactTest()` was used to perform the comparison between
experimental groups.

Genes with an FDR below 0.1 were considered differentially expressed.

## 2.5. Differential expression according to genotype (step 8.4)

To evaluate the genotype effect, genes previously identified as
differentially expressed according to growth condition were excluded.

Wildtype and Mutant groups were compared using the same statistical
procedure described above.

An FDR threshold below 0.1 was applied again.

## 2.6. Result generation (step 8.5)

Expression plots were generated using log-transformed pseudocounts,
together with histograms of P-values and plots comparing P-values
against FDR values.

Tables containing the differential expression results for both
comparisons were also exported.

## 2.7. Analysis code

The following code block automatically incorporates the R script used to
perform the analysis.

``` r

# ============================================================
# Tarea 4.3 - Analisis de expresion diferencial RNA-seq
# Unidad 4 - Sesion 3
# R 4.4.3
# ============================================================

# 8.1 Directorios y paquetes
input_dir <- file.path("..", "count")
output_pseudo <- file.path("..", "diff_expr", "pseudocounts")
output_histogram <- file.path("..", "diff_expr", "histograms")
output_pvalue_fdr <- file.path("..", "diff_expr", "pvalue_fdr")
output_table <- file.path("..", "diff_expr", "tables")

if (!dir.exists(input_dir)) {
  stop("No existe el directorio de conteos")
}

dir.create(output_pseudo, recursive = TRUE, showWarnings = FALSE)
dir.create(output_histogram, recursive = TRUE, showWarnings = FALSE)
dir.create(output_pvalue_fdr, recursive = TRUE, showWarnings = FALSE)
dir.create(output_table, recursive = TRUE, showWarnings = FALSE)

library(edgeR)

# 8.2 Leer archivos de conteo
wild_p <- read.delim(file.path(input_dir, "MW001_P.count"),
                     sep = "\t", header = FALSE, check.names = FALSE)
wild_b <- read.delim(file.path(input_dir, "MW001_B3.count"),
                     sep = "\t", header = FALSE, check.names = FALSE)
mut_p <- read.delim(file.path(input_dir, "0446_P.count"),
                    sep = "\t", header = FALSE, check.names = FALSE)
mut_b <- read.delim(file.path(input_dir, "0446_B3.count"),
                    sep = "\t", header = FALSE, check.names = FALSE)

colnames(wild_p) <- c("Gen_ID", "Count")
colnames(wild_b) <- c("Gen_ID", "Count")
colnames(mut_p) <- c("Gen_ID", "Count")
colnames(mut_b) <- c("Gen_ID", "Count")

# Verificar correspondencia de genes
stopifnot(
  identical(wild_p$Gen_ID, wild_b$Gen_ID),
  identical(wild_p$Gen_ID, mut_p$Gen_ID),
  identical(wild_p$Gen_ID, mut_b$Gen_ID)
)

rawcounts <- data.frame(
  WildType_P = wild_p$Count,
  WildType_B = wild_b$Count,
  Mutant_P = mut_p$Count,
  Mutant_B = mut_b$Count,
  row.names = wild_p$Gen_ID
)

# CPM: el tutorial lo denomina RPKM,
# aunque cpm() calcula counts per million.
rpkm <- cpm(rawcounts)

to_remove <- rownames(rawcounts) %in% c(
  "__no_feature", "__ambiguous", "__too_low_aQual",
  "__not_aligned", "__alignment_not_unique"
)

keep <- rowSums(rpkm > 1) >= 3 & !to_remove
rawcounts <- rawcounts[keep, ]

# 8.3 Expresion diferencial: medio de cultivo
group_culture <- c(
  "planctonic", "biofilm", "planctonic", "biofilm"
)

dge_culture <- DGEList(counts = rawcounts, group = group_culture)
dge_culture <- calcNormFactors(dge_culture)
dge_culture <- estimateCommonDisp(dge_culture)
dge_culture <- estimateTagwiseDisp(dge_culture)

de_culture <- exactTest(
  dge_culture, pair = c("planctonic", "biofilm")
)

results_culture <- topTags(
  de_culture, n = nrow(dge_culture)
)$table

ids_culture <- rownames(
  results_culture[results_culture$FDR < 0.1, ]
)

# 8.4 Expresion diferencial: genotipo
rawcounts_genotype <- rawcounts[
  !rownames(rawcounts) %in% ids_culture, 
]

group_genotype <- c(
  "wildtype", "wildtype", "mutant", "mutant"
)

dge_genotype <- DGEList(
  counts = rawcounts_genotype,
  group = group_genotype
)

dge_genotype <- calcNormFactors(dge_genotype)
dge_genotype <- estimateCommonDisp(dge_genotype)
dge_genotype <- estimateTagwiseDisp(dge_genotype)

de_genotype <- exactTest(
  dge_genotype, pair = c("wildtype", "mutant")
)

results_genotype <- topTags(
  de_genotype, n = nrow(dge_genotype)
)$table

ids_genotype <- rownames(
  results_genotype[results_genotype$FDR < 0.1, ]
)

# 8.5 Generacion de resultados
de_genes_culture <- rownames(rawcounts) %in% ids_culture
de_genes_genotype <- rownames(rawcounts) %in% ids_genotype

pseudocounts <- data.frame(
  WildType_P = log10(dge_culture$pseudo.counts[, 1]),
  WildType_B = log10(dge_culture$pseudo.counts[, 2]),
  Mutant_P = log10(dge_culture$pseudo.counts[, 3]),
  Mutant_B = log10(dge_culture$pseudo.counts[, 4]),
  DE_C = de_genes_culture,
  DE_G = de_genes_genotype,
  row.names = rownames(rawcounts)
)

# Graficos de expresion por medio de cultivo
pdf(file.path(output_pseudo, "pair_expression_culture.pdf"),
    width = 8, height = 4)

par(mfrow = c(1, 2))

plot(pseudocounts$WildType_P, pseudocounts$WildType_B,
     col = ifelse(pseudocounts$DE_C, "red", "blue"),
     main = "Wild Type", xlab = "Planctonic", ylab = "Biofilm")
abline(lsfit(pseudocounts$WildType_P, pseudocounts$WildType_B))

plot(pseudocounts$Mutant_P, pseudocounts$Mutant_B,
     col = ifelse(pseudocounts$DE_C, "red", "blue"),
     main = "Mutant", xlab = "Planctonic", ylab = "Biofilm")
abline(lsfit(pseudocounts$Mutant_P, pseudocounts$Mutant_B))

dev.off()

# Graficos de expresion por genotipo
pdf(file.path(output_pseudo, "pair_expression_genotype.pdf"),
    width = 8, height = 4)

par(mfrow = c(1, 2))

plot(pseudocounts$WildType_P, pseudocounts$Mutant_P,
     col = ifelse(pseudocounts$DE_G, "red", "blue"),
     main = "Planctonic", xlab = "Wild Type", ylab = "Mutant")
abline(lsfit(pseudocounts$WildType_P, pseudocounts$Mutant_P))

plot(pseudocounts$WildType_B, pseudocounts$Mutant_B,
     col = ifelse(pseudocounts$DE_G, "red", "blue"),
     main = "Biofilm", xlab = "Wild Type", ylab = "Mutant")
abline(lsfit(pseudocounts$WildType_B, pseudocounts$Mutant_B))

dev.off()

# Histogramas de valores P
pdf(file.path(output_histogram, "histograms_pvalue.pdf"),
    width = 8, height = 4)

par(mfrow = c(1, 2))
hist(results_culture$PValue, main = "Culture", xlab = "P-value")
hist(results_genotype$PValue, main = "Genotype", xlab = "P-value")
dev.off()

# Valores P versus FDR
pdf(file.path(output_pvalue_fdr, "pvalue_fdr.pdf"),
    width = 8, height = 4)

par(mfrow = c(1, 2))
plot(results_culture$PValue, results_culture$FDR,
     main = "Culture", xlab = "P-value", ylab = "FDR")
plot(results_genotype$PValue, results_genotype$FDR,
     main = "Genotype", xlab = "P-value", ylab = "FDR")
dev.off()

# Tablas de resultados
write.table(
  results_culture,
  file.path(output_table, "table_de_genes_culture.csv"),
  quote = FALSE, sep = "\t"
)

write.table(
  results_genotype,
  file.path(output_table, "table_de_genes_genotype.csv"),
  quote = FALSE, sep = "\t"
)

# Resumen de resultados
cat("Genes iniciales:", nrow(wild_p), "\n")
cat("Genes despues del filtrado:", nrow(rawcounts), "\n")
cat("Genes DE por medio de cultivo:", length(ids_culture), "\n")
cat("Genes evaluados por genotipo:", nrow(rawcounts_genotype), "\n")
cat("Genes DE por genotipo:", length(ids_genotype), "\n")
```

# 3. Results and Discussion

## 3.1. Gene filtering

The initial count matrix contained 2,227 genes across four libraries.

After applying the filtering criteria, 993 genes were retained for
differential expression analysis.

``` r
resumen <- data.frame(
  Stage = c(
    "Initial genes",
    "Genes after filtering",
    "Genes DE by growth condition",
    "Genes evaluated by genotype",
    "Genes DE by genotype"
  ),
  Number = c(2227, 993, 163, 830, 1)
)

knitr::kable(
  resumen,
  caption = "Summary of the differential expression analysis."
)
```

| Stage                        | Number |
|:-----------------------------|-------:|
| Initial genes                |   2227 |
| Genes after filtering        |    993 |
| Genes DE by growth condition |    163 |
| Genes evaluated by genotype  |    830 |
| Genes DE by genotype         |      1 |

Summary of the differential expression analysis.

## 3.2. Comparison according to growth condition

A total of 163 genes with an FDR below 0.1 were identified in the
comparison between planktonic and biofilm conditions.

The gene `Saci_1717` showed the most significant result in the table,
with a logFC of 3.70 and an FDR of approximately 7.85 × 10⁻²¹.

``` r
culture <- read.delim(
  "diff_expr/tables/table_de_genes_culture.csv",
  row.names = 1,
  check.names = FALSE
)

culture_display <- head(culture, 10)

culture_display$PValue <- formatC(
  culture_display$PValue,
  format = "e",
  digits = 3
)

culture_display$FDR <- formatC(
  culture_display$FDR,
  format = "e",
  digits = 3
)

knitr::kable(
  culture_display,
  digits = 5,
  caption = "Top ten genes in the growth condition comparison."
)
```

|           |    logFC |   logCPM | PValue    | FDR       |
|:----------|---------:|---------:|:----------|:----------|
| Saci_1717 |  3.70387 | 11.03607 | 7.905e-24 | 7.850e-21 |
| Saci_1078 |  3.36113 | 12.06542 | 1.573e-19 | 7.811e-17 |
| Saci_2035 | -2.89893 |  9.37404 | 4.462e-13 | 1.477e-10 |
| Saci_1952 |  2.39302 |  9.19171 | 1.166e-10 | 2.432e-08 |
| Saci_1953 |  2.15474 | 11.06752 | 1.225e-10 | 2.432e-08 |
| Saci_1226 |  2.37858 | 11.13351 | 4.027e-10 | 6.664e-08 |
| Saci_1109 |  2.00665 |  8.65478 | 2.493e-09 | 3.537e-07 |
| Saci_2196 |  2.00250 |  8.59510 | 4.626e-09 | 5.518e-07 |
| Saci_1819 |  2.23538 |  9.76640 | 5.001e-09 | 5.518e-07 |
| Saci_2094 |  2.26689 |  8.37127 | 9.024e-09 | 8.961e-07 |

Top ten genes in the growth condition comparison.

The positive logFC indicates higher estimated expression in biofilm
compared with the planktonic condition, according to the group order
used in `exactTest()`.

## 3.3. Comparison according to genotype

After excluding genes differentially expressed according to growth
condition, 830 genes were evaluated.

One gene with an FDR below 0.1 was identified: `Saci_2195`, with a logFC
of 2.21 and an approximate FDR of 8.54 × 10⁻⁸.

``` r
genotype <- read.delim(
  "diff_expr/tables/table_de_genes_genotype.csv",
  row.names = 1,
  check.names = FALSE
)

genotype_display <- head(genotype, 10)

genotype_display$PValue <- formatC(
  genotype_display$PValue,
  format = "e",
  digits = 3
)

genotype_display$FDR <- formatC(
  genotype_display$FDR,
  format = "e",
  digits = 3
)

knitr::kable(
  genotype_display,
  digits = 5,
  caption = "Top ten genes in the genotype comparison."
)
```

|           |    logFC |   logCPM | PValue    | FDR       |
|:----------|---------:|---------:|:----------|:----------|
| Saci_2195 |  2.20685 | 11.09277 | 1.029e-10 | 8.543e-08 |
| Saci_2207 |  1.36933 |  9.89460 | 2.617e-04 | 1.086e-01 |
| Saci_2057 | -1.14349 |  8.87242 | 5.416e-04 | 1.499e-01 |
| Saci_1180 |  1.48797 |  8.17850 | 1.139e-03 | 2.364e-01 |
| Saci_1894 | -1.09948 | 12.15250 | 2.025e-03 | 3.361e-01 |
| Saci_0317 | -1.24537 |  7.65395 | 4.712e-03 | 5.774e-01 |
| Saci_0213 |  0.94140 | 11.47776 | 5.301e-03 | 5.774e-01 |
| Saci_1275 |  1.18882 |  8.51179 | 5.566e-03 | 5.774e-01 |
| Saci_0286 |  0.90681 |  8.96339 | 8.064e-03 | 7.437e-01 |
| Saci_0485 | -0.78053 |  9.50085 | 1.074e-02 | 8.150e-01 |

Top ten genes in the genotype comparison.

The positive logFC indicates higher estimated expression in the Mutant
group compared with Wildtype, according to the group order used in the
comparison.

## 3.4. Data visualization

### Expression according to growth condition

    ## Genes iniciales: 2227 
    ## Genes despues del filtrado: 993 
    ## Genes DE por medio de cultivo: 163 
    ## Genes evaluados por genotipo: 830 
    ## Genes DE por genotipo: 1

<div class="figure" style="text-align: center">

<img src="Informe_RNAseq_files/figure-gfm/figura-culture-1.png" alt="Pseudocount expression comparison between planktonic and biofilm conditions." width="95%" />
<p class="caption">
Pseudocount expression comparison between planktonic and biofilm
conditions.
</p>

</div>

### Expression according to genotype

<div class="figure" style="text-align: center">

<img src="Informe_RNAseq_files/figure-gfm/figura-genotype-1.png" alt="Pseudocount expression comparison between genotypes under each growth condition." width="95%" />
<p class="caption">
Pseudocount expression comparison between genotypes under each growth
condition.
</p>

</div>

### P-value distributions

<div class="figure" style="text-align: center">

<img src="Informe_RNAseq_files/figure-gfm/figura-histogramas-1.png" alt="P-value distributions for both comparisons." width="95%" />
<p class="caption">
P-value distributions for both comparisons.
</p>

</div>

### P-values versus FDR

<div class="figure" style="text-align: center">

<img src="Informe_RNAseq_files/figure-gfm/figura-fdr-1.png" alt="Relationship between P-values and FDR values for both comparisons." width="95%" />
<p class="caption">
Relationship between P-values and FDR values for both comparisons.
</p>

</div>

## 3.5. Discussion

The results show a greater number of differentially expressed genes in
the comparison between growth conditions than in the genotype comparison
performed after excluding genes associated with growth condition.

The identification of 163 genes associated with growth condition
suggests that the transition between planktonic growth and biofilm
formation is accompanied by substantial changes in gene expression
profiles.

In contrast, the identification of only one gene with an FDR below 0.1
in the genotype comparison must be interpreted considering that genes
associated with growth condition were previously excluded. Therefore,
this comparison does not represent the overall genotype effect, but
rather the effect evaluated in the remaining gene set.

An important limitation is the experimental design: only one RNA-seq
library is available for each genotype-condition combination, with no
biological replicates within experimental groups. This limits the
estimation of biological variability and the ability to generalize the
results. Consequently, statistical significance values should be
considered exploratory.

# 4. Conclusions

1.  Four RNA-seq libraries were integrated into an initial count matrix
    containing 2,227 genes.
2.  After filtering, 993 genes were retained for differential expression
    analysis.
3.  The growth condition comparison identified 163 genes with an FDR
    below 0.1.
4.  The genotype comparison, after excluding genes associated with
    growth condition, identified one gene with an FDR below 0.1.
5.  The results suggest that gene expression differences in this dataset
    are mainly associated with growth condition. However, these findings
    must be interpreted cautiously due to the absence of biological
    replicates.
