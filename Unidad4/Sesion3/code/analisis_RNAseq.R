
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

