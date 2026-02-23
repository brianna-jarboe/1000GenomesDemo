#!/bin/bash
#SBATCH --job-name=merge_compare_1000g
#SBATCH --output=slurm_logs/merge_compare_%j.out
#SBATCH --error=slurm_logs/merge_compare_%j.err
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G

set -euo pipefail

mkdir -p slurm_logs

# Activate conda environment if it exists
if [[ -f "environment.yml" ]]; then
  if ! conda env list | awk '{print $1}' | grep -qx "lung-variant-pipeline"; then
    conda env create -f environment.yml
  fi
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate lung-variant-pipeline
fi

echo "Merging per-chromosome AF tables..."
python scripts/merge_af_tables.py \
  --inputs "data/processed/af_by_pop_chr*.tsv.gz" \
  --out data/processed/af_by_pop.tsv.gz

echo "Comparing populations..."
python scripts/compare_populations.py \
  --af-table data/processed/af_by_pop.tsv.gz \
  --out data/processed/variant_pop_diffs.csv

echo "Pipeline complete. Results in data/processed/variant_pop_diffs.csv"
