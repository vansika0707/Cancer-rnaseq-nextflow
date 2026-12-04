#!/bin/bash
#SBATCH --job-name=nf_test
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=01:00:00
#SBATCH --output=logs/nf_test_%j.out
#SBATCH --error=logs/nf_test_%j.err

# Runs the whole pipeline on the tiny synthetic test data (-profile test).
# Submit from the repo root:  mkdir -p logs && sbatch bin/run_test.sbatch
# Afterwards, check the result:  bash tests/check_test_results.sh /scratch/$USER/cancer-rnaseq/results_test

set -eu
cd "$SLURM_SUBMIT_DIR"

# Same Java/Nextflow workaround as bin/run_pipeline.sbatch (see the comments there)
module purge
export NXF_JAVA_HOME="$(echo "$HOME"/tools/jdk-21*)"
export PATH="/shared/EL9/explorer/nextflow/25.04.6/bin:$PATH"
export NXF_DISABLE_CHECK_LATEST=true
export NXF_OFFLINE=true

nextflow run main.nf \
    -profile test,apptainer,slurm \
    --outdir "/scratch/$USER/cancer-rnaseq/results_test" \
    -w "/scratch/$USER/cancer-rnaseq/work_test"
