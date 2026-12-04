# Unit 3 — Session 2: Genomic Analysis of Breast Cancer Before and After Preoperative Treatment

**Student:** Luan Americo Da Silva  
**Program:** Doctoral Program in Biomedical Sciences, University of Chile  
**Course:** Reproducible Bioinformatics  
**Unit:** 3 — Session 2  
**Individual case:** PAC07  
**Date:** December 3, 2026

---

## 1. Objective

The objective of this practical session was to analyze and integrate genomic and molecular data from a cohort of eight patients with breast cancer, comparing samples obtained before and after preoperative treatment.

The individual analysis focused on patient **PAC07**, using the diagnostic biopsy (D) and the sample obtained during surgery (M). Somatic variants, tumor mutational burden, mutational signatures, copy number, structural variants, immune marker expression, and T-cell receptor repertoire (TCRβ) were evaluated.

In addition, the molecular results were integrated with the clinical background, briefly considering the technical and biological limitations of each analysis.

The complete computational commands, procedures, and results are documented in the `Practica_GenomicaCancer_PAC07.Rmd` file, which constitutes the reproducible source of this analysis.

## 2. Data and clinical context

Whole-exome sequencing (WES) data, somatic variants, forced read counts, copy number estimates, gene expression, and TCRβ repertoires were used.

The sampling time points are identified as follows:

- **D:** diagnostic biopsy, before treatment.
- **M:** sample obtained during surgery, after treatment.
- **N:** normal germline reference sample.

### 2.1. Individual case: PAC07

PAC07 corresponds to a patient with HER2-positive breast cancer (HER2+), stage T3, lymph node involvement, and histological grade 2.

| Characteristic | Result |
|---|---|
| Subtype | HER2+ |
| Tumor stage | T3 |
| Lymph nodes | Positive |
| Histological grade | 2 |
| Pathological purity D | 36.1% |
| Pathological purity M | 0% |
| Pathological complete response | Yes |
| sTIL D | 15 |
| sTIL M | 1 |

Pathological complete response (pCR) indicates that no residual tumor was identified in the pathological evaluation of the surgical sample. This information is important when interpreting the alternative reads detected in M: it is important to mention that their presence does not, by itself, constitute evidence of tumor persistence, and confirmation through routine clinical examinations is required.

### 2.2. Data organization

The files used in this work include:

| File | Content |
|---|---|
| `data/clinica_docente.tsv` | Clinical and pathological information |
| `data/vcf/PACxx_{D,M}.somatic.vcf.gz` | Somatic SNV and indel variants |
| `data/recuentos_forzados_snv.tsv` | REF/ALT reads in D and M for the evaluated SNV positions |
| `data/cnv/segmentos_sequenza.tsv` | Total, major, and minor copy number estimated by Sequenza |
| `data/pureza_y_tmb_nextneopi.tsv` | Purity, ploidy, and evaluable exonic territory |
| `data/sv_manta_pass.tsv` | Structural variants identified by Manta |
| `data/fusiones_arriba.tsv` | Fusions identified by Arriba |
| `data/expresion_inmune_tpm.tsv` | Expression of immune and lineage genes |
| `data/tcr/PACxx-T*.tsv` | TCRβ clonotypes and their counts |
| `data/cosmic_sbs_v3.4_GRCh38.tsv` | COSMIC v3.4 signature reference matrix |

The data correspond to anonymized information for educational use.

## 3. Computational environment and tools

The analysis was performed in RStudio, using R and the packages required for the practical session.

Main installed packages:

- `ggplot2`
- `ggsci`
- `patchwork`
- `nnls`
- `rmarkdown`

The auxiliary functions available in the following file were also used:

```r
source("scripts/funciones_practica.R")
```

The analysis was organized into five blocks:

1. Clinical inspection and quality control.
2. Comparison of variants between diagnosis and surgery.
3. TMB, mutational spectrum, signatures, and copy number.
4. Immune microenvironment and TCRβ repertoire.
5. Integration of results and molecular conclusion.

The R Markdown file contains the complete commands, figures, and results used to develop this README.

## 4. Analysis and results

### 4.1. Quality control and somatic variants

The PAC07 VCF files from D and M were inspected. Read depth, reference and alternative allele counts, and variant allele frequency (VAF) were evaluated.

VAF was calculated as:

\[ VAF = \frac{ALT}{REF+ALT} \]

The interpretation of differences between D and M considered tumor purity and sequencing depth. In PAC07, pathological purity was approximately 36.1% in D and 0% in M.

![Figure 1. Quality control and VAF distribution in PAC07](figuras/Fig1_QC_VAF_PAC07.png)

**Figure 1. Quality control and VAF distribution in PAC07.** - **A.** Relationship between tumor read depth and VAF, differentiated by sampling time point. **B.** VAF distribution of the variants identified in D and M.


### 4.2. Comparison between diagnosis and surgery

The variants identified in D and M were compared, complementing variant calls with forced REF and ALT read counts at the same positions.

According to the variant caller, the following results were obtained:

| Category | Number of variants |
|---|---:|
| Exclusive to D | 117 |
| Shared between D and M | 7 |
| Exclusive to M | 162 |
| Total D | 124 |
| Total M | 169 |

The low number of shared variants does not, by itself, demonstrate that the variants have disappeared or that there is a molecularly distinct residual tumor. A variant that does not meet the calling criteria may still have alternative reads in the sample.

For this reason, forced read counts were used, allowing reference and alternative reads to be evaluated in both samples, regardless of whether the variant was called at each time point.

The following counts were obtained for the selected PAC07 variants:

| Gene | REF D | ALT D | Depth D | REF M | ALT M | Depth M |
|---|---:|---:|---:|---:|---:|---:|
| AHNAK | 17 | 7 | 24 | 45 | 3 | 48 |
| HID1 | 3 | 9 | 12 | 53 | 4 | 57 |
| CNOT3 | 15 | 4 | 19 | 41 | 6 | 47 |
| CCN4 | 18 | 6 | 24 | 93 | 8 | 101 |

These variants correspond to genes selected based on their moderate-impact annotation in the analysis performed. Their identification does not demonstrate that they are tumor drivers or establish a causal role in the treatment response.

#### Evaluation of alternative reads in M

The proportion of mutated positions in D that presented at least three ALT reads in M (`frac_alt3_en_M`) was calculated.

For PAC07, the value was approximately **7.44%**. This result represents a proportion of positions with alternative reads in M, but does not demonstrate clonal persistence or the presence of residual tumor.

![Figure 2. Comparison of VAF, persistence of alternative reads, and detection power](figuras/Fig2_persistencia_D_vs_M_PAC07.png)

**Figure 2. Comparison of VAF, persistence of alternative reads, and detection power.** **A.** Comparison of VAF in D and M for the positions evaluated using forced read counts in PAC07. Variants called at both time points, only in D, or only in M are distinguished, and the selected genes of interest are identified. **B.** Relationship between the pathological purity of M and the percentage of mutated positions in D that present at least three ALT reads in M, for the eight patients. **C.** Probability of detecting at least three alternative reads as a function of tumor purity and sequencing depth, considering a clonal heterozygous mutation.

#### Question 2.2. Persistence above background noise

**In Fig. 2B, which patients show persistence above the background noise defined by samples with 0% tumor? Why is PAC05 so different?**

**A:**
The comparison should be performed considering the proportion of mutated positions in D that present at least three ALT reads in M (`frac_alt3_en_M`) and the pathological purity of each sample.

In the cohort, PAC05 presented the highest value for this metric, approximately 53.49%, clearly higher than that observed in PAC07 (7.44%). This result indicates a higher proportion of positions with alternative reads in M relative to the positions evaluated in D.

PAC07 presented 7.44%, a value that must be interpreted in the context of its 0% pathological purity and pathological complete response. It does not constitute evidence of tumor persistence.

The difference observed in PAC05 could be related to a greater amount of tumor signal in M, differences in purity, sequencing depth, or specific sample characteristics. To determine whether it represents actual tumor persistence, its purity, pathological response, and signal must be compared against the negative controls.

The definitive comparison of patients exceeding background noise must consider the values of the controls with 0% tumor, rather than simply ranking patients by their percentages.

### 4.3. TMB, substitution spectrum, and mutational signatures

Tumor mutational burden (TMB) was estimated based on the number of eligible variants and the evaluable exonic territory.

The definition used considered somatic non-synonymous coding SNVs and indels, with VAF ≥ 0.05 and tumor depth ≥ 20 reads. The evaluable exonic territory corresponds to regions with sufficient coverage in tumor and normal samples, according to the nextNEOpi estimates.

TMB was calculated as:

\[ TMB = \frac{\text{Number of eligible mutations}}{\text{Evaluable exonic territory (Mb)}} \]

The following results were obtained for PAC07:

- Eligible variants: 34.
- Evaluable exonic territory: 42.8 Mb.
- Estimated TMB: **0.79 mut/Mb**.

This was the lowest value in the analyzed cohort.

#### Substitution spectrum

Base substitutions were analyzed using the 96 SBS96 mutational contexts.

In the cohort analysis, a predominance of C>T substitutions was observed. This result is presented as a descriptive characteristic of the cohort and should not be attributed exclusively to PAC07.

#### Question 3.2. Predominant substitutions among low-VAF variants

**Which type of substitution predominates among low-VAF variants? The samples are FFPE tissue, and formalin deaminates cytosines. What does this suggest?**

**A:**
In the cohort analysis, a predominance of C>T substitutions was observed among low-VAF variants. In the VAF interval below 0.05, these substitutions represented approximately 82% of the observed substitutions.

This pattern is compatible with the presence of artifacts associated with FFPE processing. Formalin can promote cytosine deamination, generating changes that manifest as C>T substitutions after amplification and sequencing.

Therefore, the enrichment of C>T substitutions among low-frequency variants may reflect, at least partially, technical artifacts and not necessarily biological mutational processes in the tumor.

This observation reinforces the importance of applying quality filters and considering VAF when interpreting the mutational spectrum.

#### Mutational signatures

The relative contribution of COSMIC signatures was evaluated using non-negative least squares (NNLS) fitting.

Nine signatures were selected: SBS1, SBS2, SBS13, SBS3, SBS5, SBS8, SBS18, SBS30, and SBS31. The fitting was performed for three groups:

1. Cohort D, all variants.
2. Cohort D, variants with VAF ≥ 0.1.
3. PAC07 D, all variants.

For PAC07 in D, the main estimated contributions were:

| Signature | Contribution |
|---|---:|
| SBS1 | 14.06% |
| SBS2 | 27.62% |
| SBS13 | 30.26% |
| SBS5 | 13.58% |
| SBS30 | 9.67% |
| SBS31 | 3.72% |
| SBS18 | 1.09% |
| SBS3 | 0% |
| SBS8 | 0% |

SBS2 and SBS13 together represented approximately 57.9% of the estimated contribution. Both signatures are associated with APOBEC-related mutational processes.

However, this result does not, by itself, demonstrate APOBEC activation or establish causality. The attribution depends on the set of selected signatures, the number of variants, and the model's ability to distinguish signatures with similar patterns.

![Figure 3. TMB, substitution spectrum, and mutational signatures](figuras/Fig3_TMB_espectro_firmas.png)

**Figure 3. TMB, substitution spectrum, and mutational signatures.** - **A.** SBS96 spectrum of the cohort in D samples, considering variants with VAF ≥ 0.1. **B.** Proportion of substitution classes according to VAF range, for the analyzed cohort. **C.** Estimated contributions of the nine selected COSMIC signatures for the three analyzed groups, with 95% confidence intervals obtained through bootstrap. **D.** Estimated TMB in the diagnostic samples of the eight patients, differentiated by molecular subtype. The horizontal line indicates the threshold of 10 mut/Mb.

#### Question 3.3. Effect of filtering by VAF ≥0.1

**When filtering by VAF ≥0.1, which signatures gain weight? What changes in the interpretation?**

**A:**
Filtering by VAF ≥0.1 reduces the relative contribution of low-frequency variants, which may include technical artifacts associated with FFPE, and allows analysis of a set of variants with greater allelic representation.

In the cohort analysis, signature fitting showed greater similarity between the observed and reconstructed spectra after filtering. Cosine similarity increased from 0.927 for all D variants to 0.978 when considering VAF ≥0.1.

In PAC07, the individual analysis of D showed estimated contributions of SBS2 (27.62%) and SBS13 (30.26%), which together represented approximately 57.9% of the fit. Both signatures are associated with APOBEC-related mutational processes.

This result is compatible with a possible contribution of APOBEC processes, but does not demonstrate activation of these enzymes. The attribution depends on the set of selected signatures, the number of variants, and the model's ability to distinguish signatures with similar patterns.

Filtering changes the interpretation because it reduces the influence of low-VAF variants, although it may also exclude biologically real low-frequency variants.

### 4.4. Copy number and cancer cell fraction

The genomic segments estimated by Sequenza were analyzed to evaluate total and allele-specific copy number in D and M.

For PAC07, the Sequenza purity estimates were:

| Parameter | D | M |
|---|---:|---:|
| Pathological purity | 0.3606 | 0 |
| Sequenza purity | 0.57 | 0.16 |
| Sequenza ploidy | 2.0 | 1.4 |

These estimates differ from pathological purity, especially in M, so the limitations of the model must be considered. This is because Sequenza estimates purity only from genomic information.

The following estimates were obtained for the variants of interest in D:

| Gene | Protein variant | VAF | Total CN | Major CN | Minor CN | Estimated CCF |
|---|---|---:|---:|---:|---:|---:|
| AHNAK | p.Lys1280Thr | 0.282 | 2 | 1 | 1 | 0.990 |
| HID1 | p.Glu82Gln | 0.765 | 2 | 1 | 1 | 1.500 |
| CNOT3 | p.Glu70Lys | 0.233 | 2 | 1 | 1 | 0.819 |
| CCN4 | p.Arg171Gln | 0.243 | 2 | 1 | 1 | 0.853 |

These genes are presented as **genes of interest or candidates**, not as confirmed tumor drivers. They were selected because they appear among the variants annotated with moderate impact in the analysis and allow examination of the relationship between VAF, copy number, and CCF.

#### Interpretation of CCF and model assumptions

The cancer cell fraction (CCF) was estimated using VAF, tumor purity estimated by Sequenza, the total copy number of the segment, and the assumed or estimated number of mutated copies.

The calculation considered diploid normal tissue and compared two scenarios: one with one mutated copy (`m = 1`) and another with a number of mutated copies estimated from VAF and copy number.

The estimated CCF for HID1 exceeds 1. A cell fraction greater than 1 is not biologically possible: it does not mean that 150% of tumor cells carry the variant. This result reflects that the observed combination of VAF, purity, and copy number is not adequately explained by the model assumptions. Therefore, it should be interpreted as a physically implausible estimate and not as direct evidence of clonality or amplification.

In addition, two variants could not be directly associated with a copy number segment in Sequenza. To perform the calculation, the code assigned total CN = 2 as the default diploid assumption. This assignment allows an estimate to be obtained, but does not represent a measurement of the copy number at those positions.

#### Interpretation of the M profile

The copy number profile of M appears close to diploid or relatively flat. This does not demonstrate that a residual tumor has lost its chromosomal alterations.

PAC07 presented 0% tumor by pathology in M and a purity estimate of 0.16 by Sequenza. The low proportion of tumor cells may hinder the detection of copy number alterations and cause the profile to approximate the non-tumor component of the sample. Therefore, the profile must be interpreted considering the low purity, without attributing it to a reversal of tumor alterations.

![Figure 4. Copy-number profile and CCF distribution in PAC07](figuras/Fig4_CNV_CCF_PAC07.png)

**Figure 4. Copy number profile and CCF distribution in PAC07.** **A.** Allele-specific copy number profile estimated by Sequenza in D and M. Major and minor allele copies are represented along the chromosomes. **B.** Distribution of estimated CCF in D, comparing the scenario of one mutated copy (`m = 1`) with the number of mutated copies estimated by the model. The vertical line indicates CCF = 1.

### 4.5. Structural variants and fusions

Structural variants identified by Manta and gene fusions detected by Arriba were reviewed.

The following were identified for PAC07:

| Sample | BND | DEL | DUP | Total |
|---|---:|---:|---:|---:|
| PAC07D | 4 | 0 | 5 | 9 |
| PAC07M | 4 | 1 | 2 | 7 |

The categories correspond to:

- **BND (breakend):** breakpoint indicating one end of a possible structural variant. It may be part of complex rearrangements and does not, by itself, correspond to a gene fusion.
- **DEL (deletion):** loss of a DNA segment.
- **DUP (duplication):** duplication of a DNA segment.

No high-confidence fusion records were identified in PAC07D in the query performed on the Arriba results.

The absence of high-confidence fusions does not imply the absence of structural variants. Manta identifies rearrangement signals from DNA data, whereas Arriba searches for fusions using RNA data. Both methods use different criteria and evidence.

MSI status was not evaluated, and PD-L1 results are not available for PAC07.

### 4.6. Immune microenvironment and gene expression

Gene expression profiles were analyzed to describe immune and cell lineage characteristics.

The following indicators were calculated:

- **CYT:** cytolytic activity, estimated from GZMA and PRF1.
- **IFNG6:** six-gene signature associated with IFN-γ: IDO1, CXCL10, CXCL9, HLA-DRA, STAT1, and IFNG.
- **CD8A and PTPRC:** markers associated with immune cells.
- **EPCAM:** epithelial marker.
- **COL1A1:** marker associated with the stromal compartment.

The following results were obtained for PAC07:

| Indicator | D | M |
|---|---:|---:|
| sTIL | 15 | 1 |
| CYT | 1.113 | 1.490 |
| IFNG6 | 3.860 | 3.656 |
| EPCAM | 3.589 | 0.888 |
| COL1A1 | 9.525 | 10.430 |

The decrease in sTIL between D and M does not necessarily coincide with the variation in CYT, which showed an increase in M. In turn, EPCAM decreased and COL1A1 increased.

Histological and expression results describe different aspects of the tissue. sTIL corresponds to a histological assessment of lymphocytic infiltration, whereas CYT and IFNG6 are indicators calculated from gene expression in whole tissue. In this type of data, measured expression depends both on which cell types are present and on the expression level of each gene within those cells. However, these changes do not allow the proportion of each cell type to be directly determined or its functional state to be established.

Therefore, it is not possible to conclude that treatment-induced immunosuppression exists based solely on these results. To distinguish changes in cell composition from changes in expression status, single-cell sequencing or spatial transcriptomics would need to be incorporated.

![Figure 5. Immune signatures and lineage markers at diagnosis and surgery](figuras/Fig5_firmas_inmunes.png)

**Figure 5. Immune signatures and lineage markers at diagnosis and surgery.** **A.** Paired comparison between D and M of six immune and lineage features: CYT, IFNG6, CD8A, PTPRC, EPCAM, and COL1A1. Each line connects measurements from the same patient. **B.** Comparison of CYT, IFNG6, and CD8A in D samples, between responders and non-responders. **C.** Heatmap of immune, epithelial, and stromal gene expression. Values are represented as z-scores per gene, calculated from log2(TPM+1) expression.

### 4.7. T-cell receptor repertoire (TCRβ)

TCRβ repertoires were analyzed at time points T0 and T3, considering the number of molecules, clonotypes, clonality, and the fraction occupied by the ten most abundant clonotypes.

The following results were obtained for PAC07:

| Indicator | T0 | T3 |
|---|---:|---:|
| Molecules | 169 | 222 |
| Clonotypes | 57 | 74 |
| Clonality | 0.0767 | 0.0743 |
| Fraction of the 10 most abundant clonotypes | 0.4201 | 0.3874 |

The T0 sample did not reach the minimum depth of 200 molecules, so it was not possible to obtain a rarefied estimate for that time point. In T3, the estimate at 200 molecules was approximately 71.06 clonotypes and a clonality of 0.0717.

When comparing clonotypes using CDR3β, V and J segments, no shared clonotypes were identified between T0 and T3 in PAC07.

![Figure 6. Characterization of the TCRβ repertoire](figuras/Fig6_TCR.png)

**Figure 6. Characterization of the TCRβ repertoire.**  
**A.** Relationship between the number of sequenced molecules and the number of unique clonotypes for the analyzed samples. The axes are represented on a logarithmic scale. **B.** Comparison of the fraction occupied by the ten most abundant clonotypes between T0 and T3. **C.** Proportion of clonotypes exclusive to T0, shared, and exclusive to T3, compared using the CDR3β sequence.

#### Question 4.3. Biological turnover or subsampling of the TCR repertoire

**Almost no clonotypes are shared between T0 and T3. Is this biological turnover of the repertoire or subsampling? How would you distinguish between them? What would indicate that the dominant T3 clones were new or pre-existing? Can you determine whether an expanded clone recognizes a tumor antigen?**

**A:**
The absence of shared clonotypes between T0 and T3 does not, by itself, allow biological turnover of the repertoire to be distinguished from subsampling.

In PAC07, 169 molecules were analyzed in T0 and 222 in T3, identifying 57 and 74 clonotypes, respectively. These quantities represent a small sample of the potential TCR repertoire: sequencing captures only a fraction of the cells and clonotypes present in the tissue. Therefore, a clonotype that does not appear in the reads may still exist, but may not have been sampled or detected.

To distinguish biological turnover from subsampling, it would be necessary to increase sequencing depth, incorporate technical replicates, and compare the repertoires with peripheral blood samples. Longitudinal follow-up with a greater number of sampling time points would also be useful.

If a dominant T3 clonotype were detected previously in T0 through deeper sequencing, this would be compatible with a pre-existing clone that increased its representation. If it were not detected in T0, it could not automatically be stated that it emerged after treatment, because it may have been present below the detection limit.

It is also not possible to determine whether an expanded clonotype recognizes a tumor antigen solely from its TCRβ sequence. The β chain is part of the receptor, but does not, by itself, provide all the information needed to establish which antigen it recognizes. Demonstrating antitumor specificity requires also characterizing the α chain, identifying the antigen and its HLA context, and performing functional assays that demonstrate recognition of tumor cells or antigens.

## 5. Integrated molecular summary of PAC07

| Characteristic | Result |
|---|---|
| Molecular subtype | HER2+ |
| Tumor stage | T3 |
| Lymph node involvement | Positive |
| Histological grade | 2 |
| Pathological response | pCR: yes |
| Pathological purity D | 36.1% |
| Pathological purity M | 0% |
| Coding TMB in D | 0.79 mut/Mb |
| Variants eligible for TMB | 34 |
| Evaluable exonic territory | 42.8 Mb |
| Genes of interest | AHNAK, HID1, CNOT3, and CCN4 |
| Estimated ploidy by Sequenza in D | 2.0 |
| D positions with ≥3 ALT reads in M | 7.44% |
| Substitution spectrum | C>T predominance at the cohort level in low VAF |
| sTIL D → M | 15 → 1 |
| MSI | Not evaluated |
| PD-L1 | Not available |

The four genes of interest present moderate-impact variants according to the annotation used. Their identification does not, by itself, establish that they are tumor drivers or that they play a causal role in the treatment response.

The 7.44% result corresponds to positions detected in D that present at least three ALT reads in M. Given the 0% pathological purity in M and the pathological complete response of PAC07, this value should not be interpreted as demonstrating tumor persistence.

## 6. Molecular conclusion and validation

### Question 5.4. Conclusion and validation of PAC07

**Write a three-line molecular conclusion about PAC07 and propose an experiment or additional data that could change it.**

**A:**
PAC07 corresponds to a HER2+ tumor that presented a pathological complete response, with a low estimated TMB (0.79 mut/Mb) and variants of interest in AHNAK, HID1, CNOT3, and CCN4.  
The alternative reads detected in M and the differences observed in immune expression and TCRβ repertoire describe changes between both time points, but do not demonstrate tumor persistence or causal mechanisms of response.  
As validation, targeted high-depth sequencing of the variants identified in D and evaluated through forced read counts in M is proposed, incorporating negative controls. This strategy would make it possible to determine whether the alternative reads observed in M correspond to reproducible signals or technical noise, and to evaluate more accurately the sensitivity of the analysis in samples with low tumor purity.

## 7. General conclusion of the work

The integrated analysis of PAC07 made it possible to characterize somatic variants, mutational burden, mutational signatures, copy number, immune marker expression, and TCRβ repertoire before and after preoperative treatment.

PAC07 presented a HER2+ subtype, pathological complete response, and an estimated TMB of 0.79 mut/Mb. Variants of interest were identified in AHNAK, HID1, CNOT3, and CCN4, together with changes in histological and transcriptional indicators of the microenvironment.

However, the alternative read signals in M, CCF estimates, and differences in the TCRβ repertoire must be interpreted considering tumor purity, sequencing depth, and the assumptions of each method. The results make it possible to describe the molecular characteristics of PAC07 and formulate hypotheses, but they do not, by themselves, establish causal mechanisms of treatment response.

## 8. Output files

The figures generated by the Rmd are saved in the `figuras/` directory:

| Figure | File |
|---|---|
| Figure 1 — Quality control and VAF | `Fig1_QC_VAF_PAC07.png` |
| Figure 2 — Variant comparison and detection power | `Fig2_persistencia_D_vs_M_PAC07.png` |
| Figure 3 — TMB, spectrum, and signatures | `Fig3_TMB_espectro_firmas.png` |
| Figure 4 — Copy number and CCF | `Fig4_CNV_CCF_PAC07.png` |
| Figure 5 — Immune signatures | `Fig5_firmas_inmunes.png` |
| Figure 6 — TCR repertoire | `Fig6_TCR.png` |

The R Markdown file contains the commands used to generate the results and figures. When executed from the session directory, an HTML document containing the code, results, and visualizations is also generated.