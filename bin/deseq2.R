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
# vst() needs at least 1000 genes; tiny datasets (like the test profile) use the slower equivalent
vsd <- if (nrow(dds) >= 1000) vst(dds, blind = FALSE) else varianceStabilizingTransformation(dds, blind = FALSE)
png("pca.png", width = 900, height = 700, res = 120)
print(plotPCA(vsd, intgroup = "condition"))
dev.off()

# ---- Plots that show which genes belong to normal and which to tumor ----
library(ggplot2)

# Show the gene symbol when we have one, otherwise the Ensembl ID
label_of <- function(df) ifelse(is.na(df$SYMBOL) | df$SYMBOL == "", df$GENEID, df$SYMBOL)

# Genes that are clearly different: adjusted p < 0.05 and at least a 2-fold change
sig <- res_df[!is.na(res_df$padj) & res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1, ]
cat("significant genes (padj < 0.05, |log2FC| > 1):", nrow(sig),
    " | higher in tumor:", sum(sig$log2FoldChange > 0),
    " | higher in normal:", sum(sig$log2FoldChange < 0), "\n")

# Volcano plot: each dot is a gene; the most significant genes on each side are named
vol <- res_df[!is.na(res_df$padj), ]        # res_df is already ordered by padj
vol$name   <- label_of(vol)
vol$status <- "Not significant"
vol$status[vol$padj < 0.05 & vol$log2FoldChange >  1] <- "Higher in tumor"
vol$status[vol$padj < 0.05 & vol$log2FoldChange < -1] <- "Higher in normal"
vol$status <- factor(vol$status, levels = c("Higher in normal", "Not significant", "Higher in tumor"))
labelled <- rbind(head(vol[vol$status == "Higher in tumor", ], 10),
                  head(vol[vol$status == "Higher in normal", ], 10))

p_vol <- ggplot(vol, aes(log2FoldChange, -log10(pmax(padj, 1e-300)), colour = status)) +
  geom_point(alpha = 0.5, size = 1.3) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey40") +
  geom_text(data = labelled, aes(label = name), size = 3, vjust = -0.6,
            check_overlap = TRUE, show.legend = FALSE) +
  scale_colour_manual(values = c("Higher in normal" = "#2c6fbb",
                                 "Not significant"  = "grey70",
                                 "Higher in tumor"  = "#c0392b"), name = NULL) +
  labs(title = "Tumor vs normal: differentially expressed genes",
       subtitle = paste0(sum(sig$log2FoldChange > 0), " genes higher in tumor, ",
                         sum(sig$log2FoldChange < 0), " higher in normal"),
       x = "log2 fold change (tumor vs normal)", y = "-log10 adjusted p-value") +
  theme_bw()
ggsave("volcano.png", p_vol, width = 9, height = 7, dpi = 130)

# Heatmap: top 15 genes higher in tumor + top 15 higher in normal (by significance).
# Colour = expression of that gene relative to its own average (red high, blue low).
n_each <- 15
up   <- head(sig[sig$log2FoldChange > 0, ], n_each)
down <- head(sig[sig$log2FoldChange < 0, ], n_each)
top  <- rbind(up[order(-up$log2FoldChange), ], down[order(-down$log2FoldChange), ])

if (nrow(top) == 0) {
  cat("no significant genes: writing an empty heatmap\n")
  png("heatmap.png", width = 900, height = 300, res = 120)
  plot.new(); text(0.5, 0.5, "No genes with padj < 0.05 and |log2FC| > 1")
  dev.off()
} else {
mat <- assay(vsd)[top$GENEID, , drop = FALSE]
rownames(mat) <- make.unique(label_of(top))
z <- t(scale(t(mat)))                        # z-score each gene across samples

long <- data.frame(gene   = rep(rownames(z), times = ncol(z)),
                   sample = rep(colnames(z), each  = nrow(z)),
                   z      = as.vector(z),
                   stringsAsFactors = FALSE)
long <- merge(long, coldata[, c("sample", "patient", "condition")], by = "sample")
long$gene <- factor(long$gene, levels = rev(rownames(z)))   # tumor-up genes on top

p_heat <- ggplot(long, aes(patient, gene, fill = z)) +
  geom_tile(colour = "white") +
  facet_grid(. ~ condition, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#2c6fbb", mid = "white", high = "#c0392b",
                       limits = c(-2.5, 2.5), oob = scales::squish,
                       name = "Relative\nexpression") +
  labs(title = "Top genes: higher in tumor (upper half) vs higher in normal (lower half)",
       x = "Patient", y = NULL) +
  theme_minimal() +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("heatmap.png", p_heat, width = 9, height = 9, dpi = 130)
}
