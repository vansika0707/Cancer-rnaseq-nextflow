#!/usr/bin/env Rscript
# Differential expression, tumor vs normal, paired by patient (design ~ patient + condition).
# Usage: Rscript deseq2.R <txi.rds> <coldata.csv> <gene_names.csv>

suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
txi        <- readRDS(args[1])
coldata    <- read.csv(args[2], stringsAsFactors = FALSE)
gene_names <- read.csv(args[3], stringsAsFactors = FALSE)
gene_names <- gene_names[!duplicated(gene_names$GENEID), ]

# Sample table: rows in the same order as the count columns
rownames(coldata) <- coldata$sample
coldata <- coldata[colnames(txi$counts), ]
coldata$patient   <- factor(coldata$patient)
coldata$condition <- factor(coldata$condition, levels = c("normal", "tumor"))  # normal = reference

dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = ~ patient + condition)
dds <- NULL

stopifnot(!is.null(dds))

# Keep genes with at least 10 reads in at least 3 samples (removes almost-silent genes)
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]
cat("genes kept:", nrow(dds), "\n")

dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "tumor", "normal"))
summary(res)

# Results table with gene symbols, most significant first
res_df <- as.data.frame(res)
res_df$GENEID <- rownames(res_df)
res_df <- merge(res_df, gene_names, by = "GENEID", all.x = TRUE)
res_df <- res_df[order(res_df$padj), ]
write.csv(res_df, "deseq2_results.csv", row.names = FALSE)
write.csv(counts(dds, normalized = TRUE), "normalized_counts.csv")

# PCA: do tumors and normals separate?
vsd <- vst(dds, blind = FALSE)
png("pca.png", width = 900, height = 700, res = 120)
print(plotPCA(vsd, intergroup = "condition"))
dev.off()

# Volcano plot
png("volcano.png", width = 900, height = 700, res = 120)
plot(res_df$log2FoldChange, -log10(res_df$padj), pch = 20, col = rgb(0, 0, 0, 0.3),
     xlab = "log2 fold change (tumor vs normal)", ylab = "-log10 adjusted p-value")
abline(h = -log10(0.05), v = c(-1, 1), lty = 2, col = "red")
dev.off()
