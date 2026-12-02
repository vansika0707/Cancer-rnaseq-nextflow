#!/bin/bash
#SBATCH --job-name=nf_crc
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=12:00:00
#SBATCH --output=logs/nf_crc_%j.out
#SBATCH --error=logs/nf_crc_%j.err

# This job is only the "manager". Nextflow submits each pipeline step as its own SLURM job.
# Submit from the repo root:  mkdir -p logs && sbatch bin/run_pipeline.sbatch

set -eu
cd "$SLURM_SUBMIT_DIR"

# The cluster's nextflow module stopped working (its OpenJDK/22 dependency was removed, and
# the only Java module left, 27, is too new for Nextflow, which supports Java 17 to 24).
# Workaround: use our own Java 21 (Eclipse Temurin), unpacked in ~/tools, with the
# cluster's Nextflow program. Compute nodes have no internet, so skip the update check.
module purge
export NXF_JAVA_HOME="$(echo "$HOME"/tools/jdk-21*)"
export PATH="/shared/EL9/explorer/nextflow/25.04.6/bin:$PATH"
export NXF_DISABLE_CHECK_LATEST=true
export NXF_OFFLINE=true

nextflow run main.nf \
    -profile apptainer,slurm \
    --samplesheet colorectal.csv \
    --transcripts "/scratch/$USER/cancer-rnaseq/ref/gencode.v50.transcripts.fa.gz" \
    --tx2gene "/scratch/$USER/cancer-rnaseq/ref/tx2gene_full.tsv" \
    --outdir "/scratch/$USER/cancer-rnaseq/results" \
    -w "/scratch/$USER/cancer-rnaseq/work" \
    -resume
