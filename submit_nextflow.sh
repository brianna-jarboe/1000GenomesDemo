#!/bin/bash
#SBATCH --job-name=nf_lung_cancer
#SBATCH --output=slurm_logs/nextflow_%j.out
#SBATCH --error=slurm_logs/nextflow_%j.err
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --partition=general_long


set -euo pipefail

mkdir -p slurm_logs

# Try to load conda if available as a module
if command -v module &> /dev/null; then
  module load conda 2>/dev/null || true
  module load java 2>/dev/null || true
fi

# Initialize conda
if [[ -f "${HOME}/anaconda3/etc/profile.d/conda.sh" ]]; then
  source "${HOME}/anaconda3/etc/profile.d/conda.sh"
elif [[ -f "${HOME}/miniconda3/etc/profile.d/conda.sh" ]]; then
  source "${HOME}/miniconda3/etc/profile.d/conda.sh"
elif command -v conda &> /dev/null; then
  source "$(conda info --base)/etc/profile.d/conda.sh"
fi

# Install/activate nextflow environment
if ! conda env list | awk '{print $1}' | grep -qx "nextflow-env"; then
  echo "Creating nextflow-env conda environment..."
  conda create -n nextflow-env -c bioconda -c conda-forge nextflow -y
fi

conda activate nextflow-env

NEXTFLOW="nextflow"

# Set parameters
TRAIT="${1:-lung cancer}"
OUTDIR="${2:-data}"
SLURM_ACCOUNT="${SLURM_JOB_ACCOUNT:-YOUR_ACCOUNT}"
SLURM_PARTITION="${3:-general_long}"

PROJECT_DIR="$PWD"

# Set TMPDIR to a location with plenty of space in the project directory
export TMPDIR="${PROJECT_DIR}/tmp"
mkdir -p "${TMPDIR}"
echo "Using TMPDIR: ${TMPDIR}"

echo "Starting Nextflow pipeline for trait: ${TRAIT}"
echo "Output directory: ${OUTDIR}"
echo "SLURM account: ${SLURM_ACCOUNT}"
echo "SLURM partition: ${SLURM_PARTITION}"

# Run the pipeline
${NEXTFLOW} run main.nf \
  --trait "${TRAIT}" \
  --outdir "${OUTDIR}" \
  --slurm_account "${SLURM_ACCOUNT}" \
  --slurm_partition "${SLURM_PARTITION}" \
  -profile slurm \
  -resume \
  -with-report "${OUTDIR}/reports/nextflow_report.html" \
  -with-timeline "${OUTDIR}/reports/nextflow_timeline.html" \
  -with-trace "${OUTDIR}/reports/nextflow_trace.txt" \
  -with-dag "${OUTDIR}/reports/nextflow_dag.svg"

echo "Pipeline complete!"
