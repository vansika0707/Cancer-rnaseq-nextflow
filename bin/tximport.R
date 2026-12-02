#!/usr/bin/env Rscript
# Summarise Salmon transcript-level results into gene-level counts with tximport.
# Usage: Rscript tximport.R <samplesheet.csv> <tx2gene.tsv>
#
# Salmon output folders (one per sample, named after the sample) must be in the
# current directory. Nextflow stages them there automatically.

suppressPackageStartupMessages(library(tximport))

args <- commandArgs(trailingOnly = TRUE)
samplesheet  <- args[1]
tx2gene_file <- args[2]

# 1. Sample information (sample, patient, condition, ...)
samples <- read.csv(samplesheet, stringsAsFactors = FALSE)

# 2. One quant.sf file per sample, named by sample
files <- file.path(samples$sample, "quant.sf")
names(files) <- samples$sample
stopifnot(all(file.exists(files)))

# 3. Transcript -> gene table (columns: transcript ID, gene ID, gene symbol)
tx2gene_full <- read.delim(tx2gene_file, header = FALSE,
                           col.names = c("TXNAME", "GENEID", "SYMBOL"),
                           stringsAsFactors = FALSE)
tx2gene <- tx2gene_full[, c("TXNAME", "GENEID")]

txi <- tximport(files, type = "salmon", tx2gene = tx2gene, dropInfReps = TRUE)

stopifnot(!is.null(txi))

# 5. Save what the next step (DESeq2) needs
saveRDS(txi, "txi.rds")
write.csv(round(txi$counts), "gene_counts.csv")
write.csv(samples[, c("sample", "patient", "condition")], "coldata.csv", row.names = FALSE)
write.csv(unique(tx2gene_full[, c("GENEID", "SYMBOL")]), "gene_names.csv", row.names = FALSE)

cat("genes:", nrow(txi$counts), " samples:", ncol(txi$counts), "\n")
