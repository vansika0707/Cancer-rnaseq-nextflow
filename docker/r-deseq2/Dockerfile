# R environment for the statistics steps: tximport, DESeq2, enrichment, plots.
# Base image: R 4.5.1 on Ubuntu, with a fixed R version so results stay reproducible.
# (R 4.4.1 was too old: its frozen CRAN snapshot lacked "ggtangle", which enrichplot needs.)
FROM rocker/r-ver:4.5.1

# System libraries that the R packages need to compile.
# "procps" provides the `ps` command, which Nextflow uses to track task usage.
RUN apt-get update && apt-get install -y --no-install-recommends \
        libcurl4-openssl-dev libssl-dev libxml2-dev \
        libpng-dev libjpeg-dev libtiff-dev \
        libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
        libicu-dev zlib1g-dev libbz2-dev liblzma-dev \
        libglpk-dev libgmp-dev libcairo2-dev \
        procps \
    && rm -rf /var/lib/apt/lists/*

RUN Rscript -e 'install.packages("BiocManager", repos = "https://cloud.r-project.org")'

# Use live CRAN here: the base image's frozen CRAN snapshot is older than the current
# Bioconductor packages and lacks a new-enough "ggtangle". The built image itself is
# the reproducible artifact, because it is tagged and does not change once published.
RUN Rscript -e 'options(repos = c(CRAN = "https://cloud.r-project.org")); pkgs <- c("DESeq2", "tximport", "clusterProfiler", "org.Hs.eg.db", "enrichplot"); BiocManager::install(pkgs, ask = FALSE, update = FALSE); missing <- setdiff(pkgs, rownames(installed.packages())); if (length(missing) > 0) stop("These packages failed to install: ", paste(missing, collapse = ", "))'

# Plain CRAN packages for tables and plots
RUN Rscript -e 'install.packages(c("ggplot2", "dplyr", "readr", "pheatmap"), repos = "https://cloud.r-project.org")'

# Fail the build early if a key package did not install properly
RUN Rscript -e 'library(DESeq2); library(tximport); library(clusterProfiler); library(org.Hs.eg.db); library(ggplot2)'
