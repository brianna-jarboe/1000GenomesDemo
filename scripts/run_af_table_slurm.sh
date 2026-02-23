#!/bin/bash
#SBATCH --job-name=af_table_1000g
#SBATCH --output=slurm_logs/af_table_%j.out
#SBATCH --error=slurm_logs/af_table_%j.err
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G

set -euo pipefail

VCF="${1:-}"
PANEL="${2:-data/external/1000g_sample_panel.tsv}"
OUT="${3:-data/processed/af_by_pop.tsv.gz}"
VARIANTS="${4:-data/processed/variants_combined.csv}"
TARGETS="${5:-data/processed/target_regions.txt}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

if [[ -z "${VCF}" ]]; then
  echo "Usage: sbatch scripts/run_af_table_slurm.sh /path/to/1000G_30X.vcf.gz [panel.tsv] [out.tsv.gz] [variants.csv] [targets.txt]"
  exit 1
fi

mkdir -p slurm_logs

if [[ -f "environment.yml" ]]; then
  if ! conda env list | awk '{print $1}' | grep -qx "lung-variant-pipeline"; then
    conda env create -f environment.yml
  fi
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate lung-variant-pipeline
fi

python scripts/build_targets.py \
  --variants "${VARIANTS}" \
  --out "${TARGETS}"

python scripts/build_af_table.py \
  --vcf "${VCF}" \
  --panel "${PANEL}" \
  --out "${OUT}" \
  --targets "${TARGETS}" \
  --threads "${THREADS}"
