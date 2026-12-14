# GSE164073: SARS-CoV-2 vs mock in human donor cornea, limbus and sclera
# Run from the project root:  Rscript scripts/01_deseq2_infection.R
suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(EnhancedVolcano)
})

dir.create("results", showWarnings = FALSE)

#  input
samples_info <- read.csv("counts/samples.tsv", sep = "\t")
counts <- read.csv("counts/GSE164073_Eye_count_matrix.csv",
                   check.names = FALSE, row.names = 1)
countData <- as.matrix(counts)

stopifnot(ncol(countData) == 18, !anyNA(countData), all(countData >= 0))

samples   <- colnames(countData)
tissue    <- factor(rep(c("cornea", "limbus", "sclera"), each = 6),
                    levels = c("cornea", "limbus", "sclera"))
infection <- factor(rep(c("mock", "CoV2"), each = 3, times = 3),
                    levels = c("mock", "CoV2"))

# the labels built above must match the metadata table exactly
stopifnot(samples == samples_info$sample,
          as.character(tissue) == samples_info$tissue,
          as.character(infection) == samples_info$infection)

colData <- data.frame(row.names = samples, tissue = tissue, infection = infection)

#  main model (all tissues)
dds <- DESeqDataSetFromMatrix(countData = countData, colData = colData,
                              design = ~ tissue + infection)
keep <- rowSums(counts(dds)) >= 10
dds  <- dds[keep, ]
cat("genes tested:", nrow(dds), "\n")

dds <- DESeq(dds)

# quality checks
# size factors and library-size normalisation
write.csv(data.frame(sample = colnames(dds), sizeFactor = sizeFactors(dds)),
          "results/size_factors.csv", row.names = FALSE)

norm_counts <- counts(dds, normalized = TRUE)
png("results/qc_normalization_boxplots.png", width = 1400, height = 650, res = 130)
par(mfrow = c(1, 2), mar = c(9, 4, 3, 1))
boxplot(log2(counts(dds) + 1), las = 2, cex.axis = 0.6, main = "Raw counts (log2 + 1)")
boxplot(log2(norm_counts + 1), las = 2, cex.axis = 0.6, main = "Normalised counts (log2 + 1)")
dev.off()

# dispersion estimates (should fall smoothly with the mean)
png("results/qc_dispersion.png", width = 900, height = 650, res = 130)
plotDispEsts(dds)
dev.off()

res <- results(dds, contrast = c("infection", "CoV2", "mock"))
summary(res)

# p-value histogram (a peak near 0 on a flat background is expected)
png("results/qc_pvalue_histogram.png", width = 900, height = 650, res = 130)
hist(res$pvalue, breaks = 40, main = "P-value histogram", xlab = "p-value")
dev.off()
write.csv(as.data.frame(res), "results/all_genes_infection.csv")

padj_cut <- 0.01   # adjusted p-value
lfc_cut  <- 1      # |log2 fold change|
base_cut <- 20     # minimum mean normalised count

sig <- subset(res, padj < padj_cut & abs(log2FoldChange) > lfc_cut & baseMean > base_cut)
cat("DE genes:", nrow(sig), "| up:", sum(sig$log2FoldChange > 0),
    "| down:", sum(sig$log2FoldChange < 0), "\n")
write.csv(as.data.frame(sig[order(sig$padj), ]), "results/DE_genes_infection.csv")

#  plots
vsd <- vst(dds, blind = FALSE)
pca <- plotPCA(vsd, intgroup = c("tissue", "infection"), returnData = TRUE)
pv  <- round(100 * attr(pca, "percentVar"))
ggplot(pca, aes(PC1, PC2, color = tissue, shape = infection)) +
  geom_point(size = 4) +
  xlab(paste0("PC1: ", pv[1], "%")) + ylab(paste0("PC2: ", pv[2], "%")) +
  theme_bw() + ggtitle("PCA (vst)")
ggsave("results/pca_pc1_pc2.png", width = 6, height = 4.5, dpi = 150)

png("results/ma_plot.png", width = 900, height = 650, res = 130)
plotMA(res, ylim = c(-4, 4))
dev.off()

res_v <- res[!is.na(res$padj), ]
EnhancedVolcano(res_v, lab = rownames(res_v), x = "log2FoldChange", y = "padj",
                pCutoff = padj_cut, FCcutoff = lfc_cut, title = "CoV2 vs mock",
                subtitle = NULL)
ggsave("results/volcano_infection.png", width = 8, height = 7, dpi = 150)

#  per-tissue infection effects
# one model with a combined tissue_infection group, then one contrast per tissue
colData$group <- factor(paste(colData$tissue, colData$infection, sep = "_"))
dds2 <- DESeqDataSetFromMatrix(countData = countData[keep, ], colData = colData,
                               design = ~ 0 + group)
dds2 <- DESeq(dds2)

res_cornea <- results(dds2, contrast = c("group", "cornea_CoV2", "cornea_mock"))
res_limbus <- results(dds2, contrast = c("group", "limbus_CoV2", "limbus_mock"))
res_sclera <- results(dds2, contrast = c("group", "sclera_CoV2", "sclera_mock"))

write.csv(as.data.frame(res_cornea), "results/all_genes_cornea.csv")
write.csv(as.data.frame(res_limbus), "results/all_genes_limbus.csv")
write.csv(as.data.frame(res_sclera), "results/all_genes_sclera.csv")

# DE call: adjusted p, absolute fold change and expression level (NA padj -> not DE)
is_de <- function(r) {
  which(r$padj < padj_cut & abs(r$log2FoldChange) > lfc_cut & r$baseMean > base_cut)
}

summary_lines <- character()
for (nm in c("cornea", "limbus", "sclera")) {
  r  <- get(paste0("res_", nm))
  ix <- is_de(r)
  summary_lines <- c(summary_lines,
    sprintf("%s: %d DE genes (up %d, down %d)", nm, length(ix),
            sum(r$log2FoldChange[ix] > 0), sum(r$log2FoldChange[ix] < 0)))
}

common <- Reduce(intersect, list(rownames(res_cornea)[is_de(res_cornea)],
                                 rownames(res_limbus)[is_de(res_limbus)],
                                 rownames(res_sclera)[is_de(res_sclera)]))
summary_lines <- c(summary_lines,
                   sprintf("DE in all three tissues: %d genes", length(common)),
                   paste(common, collapse = ", "))

# is the infection effect different between tissues?
# (cornea_CoV2 - cornea_mock) - (sclera_CoV2 - sclera_mock)
res_diff <- results(dds2, contrast = list(c("groupcornea_CoV2", "groupsclera_mock"),
                                          c("groupcornea_mock", "groupsclera_CoV2")))
write.csv(as.data.frame(res_diff), "results/interaction_cornea_vs_sclera.csv")
summary_lines <- c(summary_lines,
  sprintf("cornea-vs-sclera difference in infection effect: %d genes with padj < %g",
          sum(res_diff$padj < padj_cut, na.rm = TRUE), padj_cut))
writeLines(summary_lines, "results/per_tissue_summary.txt")

#  NF-kB and interferon marker genes
genes <- c("SOD2", "TNFAIP3", "RELB", "IL6", "CXCL8",          # NF-kB targets
           "ISG15", "IFIT1", "MX1", "OAS1")                     # interferon-stimulated
tab <- sapply(list(all = res, cornea = res_cornea, limbus = res_limbus,
                   sclera = res_sclera),
              function(r) round(r[genes, "log2FoldChange"], 2))
rownames(tab) <- genes
print(tab)
write.csv(tab, "results/marker_genes_log2FC.csv")

writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
