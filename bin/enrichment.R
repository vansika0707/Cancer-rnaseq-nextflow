#!/usr/bin/env Rscript
# Pathway enrichment (GSEA) on the DESeq2 results, using gene sets from a GMT file.
# Usage: Rscript enrichment.R <deseq2_results.csv> <genesets.gmt>

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
res  <- read.csv(args[1], stringsAsFactors = FALSE)
gmt  <- read.gmt(args[2])   # two columns: term, gene (symbols)

# 1. Rank ALL genes by the DESeq2 test statistic (positive = higher in tumor).
#    GSEA uses the whole ranked list, so no p-value cutoff is needed.
res <- res[!is.na(res$stat) & !is.na(res$SYMBOL) & res$SYMBOL != "", ]
res <- res[order(abs(res$stat), decreasing = TRUE), ]
res <- res[!duplicated(res$SYMBOL), ]          # one value per symbol
ranks <- sort(setNames(res$stat, res$SYMBOL), decreasing = TRUE)
cat("genes ranked:", length(ranks), "\n")

# 2. Run GSEA
set.seed(42)
gsea <- GSEA(ranks, TERM2GENE = gmt, pvalueCutoff = 0.05, eps = 0, verbose = FALSE)
# GSEA() returns NULL when no gene set can be tested (can happen with tiny inputs)
tab  <- if (is.null(gsea)) data.frame() else as.data.frame(gsea)
cat("significant pathways (padj < 0.05):", nrow(tab), "\n")

# 3. Save the table, then the dot plot (skipped if nothing was significant)
write.csv(tab, "gsea_results.csv", row.names = FALSE)

png("gsea_dotplot.png", width = 1100, height = 800, res = 120)
if (nrow(tab) > 0) {
  print(dotplot(gsea, showCategory = 15, split = ".sign") +
          facet_grid(. ~ .sign) +
          theme(axis.text.y = element_text(size = 8)))
} else {
  plot.new(); text(0.5, 0.5, "No pathways with padj < 0.05")
}
dev.off()
