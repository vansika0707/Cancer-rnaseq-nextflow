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

# The cluster's nextflow module stopped working (its OpenJDK/22 dependency was removed).
# Workaround: the only Java module left is 27, which the stock launcher rejects, so we
# use a private copy of the launcher with the allowed Java range widened.
# Created once with:
#   cp /shared/EL9/explorer/nextflow/25.04.6/bin/nextflow ~/tools/nextflow-j27
#   sed -i 's/|24)"/|24|25|26|27)"/' ~/tools/nextflow-j27
module purge
module load OpenJDK/27.0.1.1
NEXTFLOW="$HOME/tools/nextflow-j27"

"$NEXTFLOW" run main.nf \
    -profile apptainer,slurm \
    --samplesheet colorectal.csv \
    --transcripts "/scratch/$USER/cancer-rnaseq/ref/gencode.v50.transcripts.fa.gz" \
    --tx2gene "/scratch/$USER/cancer-rnaseq/ref/tx2gene_full.tsv" \
    --outdir "/scratch/$USER/cancer-rnaseq/results" \
    -w "/scratch/$USER/cancer-rnaseq/work" \
    -resume
