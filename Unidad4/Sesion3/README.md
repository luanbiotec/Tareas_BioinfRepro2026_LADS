# UNIT 4 — SESSION 3: Análisis de Expresión Diferencial a partir de Secuencias de RNA

**Student:** Luan Americo Da Silva  
**Program:** PhD in Biomedical Sciences, University of Chile  
**Course:** Reproducible Bioinformatics  
**Unit:** 4 — Session 3  
**Date:** December 25, 2026



# Introduction

In this session, I worked with RNA-seq data from *Sulfolobus acidocaldarius* to identify changes in gene expression under different experimental conditions. The dataset includes two genotypes (Wildtype and Mutant) and two culture conditions (planktonic and biofilm).

The main question was whether gene expression changes depending on the culture condition and whether there are also differences associated with genotype. To address these questions, I used the count files available on the course server and performed differential expression analysis in R with the `edgeR` package.

The work followed the tutorial for Unit 4, Session 3. For this assignment, I focused on the analysis described from point 8 onward. The preceding steps are also described in the Methods section to document the complete workflow, although they were not run again because the count files were already available.

# Methods

## Data preparation and steps preceding the analysis

The tutorial describes a workflow that starts with four FASTQ files, corresponding to the combinations of genotype and culture condition. These files are used for quality control, read filtering, alignment against a reference genome, and estimation of abundance for each gene.

In this case, the count files were already available. For this reason, I used those files directly and did not repeat the read-processing steps. The procedures included in the tutorial are nevertheless described below.

**1. File organization**

The input paths for the raw reads, reference genome, and annotation files are defined first. Directories are also created to store the results from each step.

**2. Read quality control**

The tutorial uses `IlluQC_PRLL.pl`, from the NGSQC Toolkit, to assess the quality of the four FASTQ libraries. The program generates reports that can be used to examine base quality, GC content, and other read characteristics.

The commands shown in the tutorial are:

```bash
illuqc -se "$RAW/MW001_P.fastq" 5 A -onlystat -t 2 -o "$QC/wild_planctonic" -c 10 &
illuqc -se "$RAW/MW001_B3.fastq" 5 A -onlystat -t 2 -o "$QC/wild_biofilm" -c 10 &
illuqc -se "$RAW/0446_P.fastq" 5 A -onlystat -t 2 -o "$QC/mut_planctonic" -c 10 &
illuqc -se "$RAW/0446_B3.fastq" 5 A -onlystat -t 2 -o "$QC/mut_biofilm" -c 10 &
```

The `-onlystat` option generates quality statistics without performing read filtering. No new quality-control reports were generated for this assignment, so no values or results are reported for this step.

**3. Read filtering**

Based on the quality assessment, the tutorial proposes removing reads that do not reach a PHRED score of 20 across at least 80% of their length.

An example of the command is:

```bash
illuqc -se "$RAW/MW001_P.fastq" 5 A -l 80 -s 20 -t 2 -o "$FIL/wild_planctonic" -c 1 &
```

This procedure is applied to all four libraries. The expected output is a set of filtered FASTQ files, which are then used for alignment. Since this step was not run for the present assignment, there are no counts of retained or discarded reads to report.

**4. Alignment against the reference genome**

The next step is to align the filtered reads against the *S. acidocaldarius* reference genome using BWA-MEM.

An example of the command shown in the tutorial is:

```bash
bwa mem "$REF/genome.fasta" -t 1 \
"$FIL/wild_planctonic/MW001_P.fastq_filtered" \
> "$ALN/MW001_P_aligned.sam"
```

Alignment locates the reads in the genome and links them to the regions corresponding to each gene. The expected output is a SAM file for each library. These alignments were not generated again for this assignment.

**5. Abundance estimation with HTSeq**

Once the alignments are available, the tutorial uses HTSeq-Count together with the GFF3 annotation file to count the reads assigned to each gene.

For example:

```bash
python -m HTSeq.scripts.count -t Gene -i GenID \
"$ALN/MW001_P_aligned.sam" "$ANN/saci.gff3" \
> "$CNT/MW001_P.count"
```

The procedure is repeated for all four libraries. The resulting `.count` files contain the number of reads assigned to each gene and are used as input for the differential expression analysis.

For this assignment, I used the four count files that were already available, without modifying the original files on the course server.

## Differential expression analysis

The analysis was performed with R version 4.4.3 and the `edgeR` package. First, the four count files were read and combined into a matrix, with one column for each library.

The files used were:

| File | Genotype | Condition |
|---|---|---|
| `MW001_P.count` | Wildtype | Planktonic |
| `MW001_B3.count` | Wildtype | Biofilm |
| `0446_P.count` | Mutant | Planktonic |
| `0446_B3.count` | Mutant | Biofilm |

The initial matrix contained 2,227 genes. Before carrying out the comparisons, HTSeq technical categories were removed and genes with low expression were filtered out.

The following criterion was used:

```r
rpkm <- cpm(rawcounts)

to_remove <- rownames(rawcounts) %in% c(
  "__no_feature",
  "__ambiguous",
  "__too_low_aQual",
  "__not_aligned",
  "__alignment_not_unique"
)

keep <- rowSums(rpkm > 1) >= 3 & !to_remove
rawcounts <- rawcounts[keep, ]
```

It is important to clarify that the `cpm()` function calculates counts per million (CPM), although the tutorial refers to these values as RPKM. The function used in the workflow was retained, and this difference is documented here.

After filtering, **993 genes** remained for the analysis.

**Comparison by culture condition**

The libraries were grouped according to culture condition, and planktonic growth was compared with biofilm growth.

```r
group_culture <- c(
  "planctonic",
  "biofilm",
  "planctonic",
  "biofilm"
)

dge_culture <- DGEList(
  counts = rawcounts,
  group = group_culture
)

dge_culture <- calcNormFactors(dge_culture)
dge_culture <- estimateCommonDisp(dge_culture)
dge_culture <- estimateTagwiseDisp(dge_culture)

de_culture <- exactTest(
  dge_culture,
  pair = c("planctonic", "biofilm")
)

results_culture <- topTags(
  de_culture,
  n = nrow(dge_culture)
)$table

ids_culture <- rownames(
  results_culture[results_culture$FDR < 0.1, ]
)
```

The `edgeR` exact test was used. This method models count data using a negative binomial distribution. Genes with an FDR below 0.1 were considered differentially expressed.

**Comparison by genotype**

For the second comparison, genes previously identified as differentially expressed according to culture condition were first excluded. Wildtype and Mutant were then compared.

```r
rawcounts_genotype <- rawcounts[
  !rownames(rawcounts) %in% ids_culture,
]

group_genotype <- c(
  "wildtype",
  "wildtype",
  "mutant",
  "mutant"
)

dge_genotype <- DGEList(
  counts = rawcounts_genotype,
  group = group_genotype
)

dge_genotype <- calcNormFactors(dge_genotype)
dge_genotype <- estimateCommonDisp(dge_genotype)
dge_genotype <- estimateTagwiseDisp(dge_genotype)

de_genotype <- exactTest(
  dge_genotype,
  pair = c("wildtype", "mutant")
)

results_genotype <- topTags(
  de_genotype,
  n = nrow(dge_genotype)
)$table

ids_genotype <- rownames(
  results_genotype[results_genotype$FDR < 0.1, ]
)
```

This means that the genotype analysis was performed only on the genes remaining after those associated with culture condition had been excluded. Therefore, it should not be interpreted as a genome-wide comparison of all genes between the two genotypes.

The complete scripts used for these analyses are available in `code/analisis_RNAseq.R`.

# Results and discussion

## Gene filtering

The four count files were combined, giving an initial set of 2,227 genes. After applying the minimum-expression criterion and removing the HTSeq technical categories, 993 genes remained for the subsequent analysis.

This step focused the analysis on genes with detectable expression in most of the libraries and reduced the number of genes with very low counts.

## Differential expression according to culture condition

The comparison between planktonic and biofilm conditions identified **163 differentially expressed genes**, using an FDR threshold below 0.1.

One of the most significant results was `Saci_1717`, with an approximate logFC of 3.70 and an FDR of 7.85 × 10⁻²¹. The positive logFC indicates higher estimated expression in biofilm than in planktonic culture, according to the order of the comparison.

`Saci_1078` was also identified, with an approximate logFC of 3.36 and an FDR of 7.81 × 10⁻¹⁷.

Overall, the culture-condition comparison accounted for the largest number of differentially expressed genes in this analysis.

### Figure 1. Expression comparison according to culture condition

![Expression comparison according to culture condition](report/Informe_RNAseq_files/figure-gfm/figura-culture-1.png)

This figure compares gene pseudocounts between planktonic and biofilm conditions, shown separately for Wildtype and Mutant. Each point represents a gene: blue points correspond to genes that were not identified as differentially expressed, while red points represent genes that met the statistical criterion.

The black line shows the trend in the relationship between the two conditions. Genes that fall farther from this trend show larger differences in expression between the two culture conditions. However, distance from the line alone does not determine statistical significance.

The figure provides a visual overview of the expression differences in both genotypes and complements the result of the 163 genes identified in this comparison.

## Differential expression according to genotype

For the genotype comparison, **830 genes** were evaluated after excluding those previously identified in the culture-condition comparison.

Only one gene had an FDR below 0.1: `Saci_2195`, with an approximate logFC of 2.21 and an FDR of 8.54 × 10⁻⁸. The positive logFC indicates higher estimated expression in Mutant than in Wildtype.

### Figure 2. Expression comparison according to genotype

![Expression comparison according to genotype](report/Informe_RNAseq_files/figure-gfm/figura-genotype-1.png)

The figure compares the pseudocounts of Wildtype and Mutant under both culture conditions: planktonic and biofilm. Red points represent genes identified as differentially expressed according to genotype, while blue points represent genes that did not meet this criterion.

Compared with the previous figure, fewer points are highlighted, which is consistent with the identification of only one differentially expressed gene. The plot also allows the expression differences between genotypes to be examined under both culture conditions.

It is important to keep in mind that this comparison was performed after removing genes associated with culture condition. Therefore, the result describes only the set of genes retained for this second test.

## Distribution of P-values

### Figure 3. P-value histograms

![P-value histograms](report/Informe_RNAseq_files/figure-gfm/figura-histogramas-1.png)

The histograms show the distribution of P-values obtained in the two comparisons. The plot on the left corresponds to culture condition, while the plot on the right corresponds to genotype.

In this analysis, the culture-condition comparison identified 163 genes with an FDR below 0.1, whereas the genotype comparison identified only one. This difference should be considered alongside the number of genes tested in each comparison and the filtering applied before the genotype test.

## Relationship between P-values and FDR

### Figure 4. Comparison between P-values and FDR

![Relationship between P-values and FDR](report/Informe_RNAseq_files/figure-gfm/figura-fdr-1.png)

This figure shows the relationship between P-values and FDR values for the culture-condition and genotype comparisons. The distinction between these measures is important: the P-value reflects the statistical evidence for each gene, whereas the FDR accounts for the multiple tests performed simultaneously.

For this reason, a small P-value does not necessarily mean that a gene meets the selected FDR threshold. This figure helps show how statistical significance changes after multiple-testing correction and why an FDR below 0.1 was used to select differentially expressed genes.

Taken together, the four figures show the results from different perspectives. The first two display expression differences between groups, while the last two help assess the distribution of the statistical evidence and the significance of the results.

## Considerations when interpreting the results

The results should be interpreted in light of an important limitation of the dataset: there is only one library for each combination of genotype and culture condition, with no biological replicates.

This limits the estimation of biological variability between samples, so the statistical results should be considered exploratory. The observed differences therefore cannot be assumed to occur in the same way in new experiments.

In addition, the genotype comparison was performed after excluding genes identified in the culture-condition comparison. This decision affects the number of genes tested and should be considered when interpreting the result for `Saci_2195`.

# Conclusions

In this session, I performed a differential expression analysis using four RNA-seq libraries from *Sulfolobus acidocaldarius*. After combining and filtering the initial count data, 993 genes remained for the comparisons.

The comparison between planktonic and biofilm conditions identified 163 differentially expressed genes. In contrast, the genotype comparison identified one gene, `Saci_2195`, among the 830 genes evaluated after the previous filtering step.

Overall, more expression differences were observed in association with culture condition than with genotype in this dataset. The figures helped visualize these differences and relate the expression results to the P-values and FDR values obtained.

Finally, the lack of biological replicates limits the conclusions that can be drawn. Even so, this exercise provided an opportunity to complete a differential expression workflow with `edgeR`, work with count matrices, and better understand how to interpret the results and their graphical representations.
