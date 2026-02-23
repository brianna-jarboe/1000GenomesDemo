#!/bin/bash
#SBATCH --job-name=af_table_1000g_array
#SBATCH --output=slurm_logs/af_table_array_%A_%a.out
#SBATCH --error=slurm_logs/af_table_array_%A_%a.err
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G

set -euo pipefail

VCF_TEMPLATE="${1:-}"
PANEL="${2:-data/external/1000g_sample_panel.tsv}"
OUT_DIR="${3:-data/processed}"
VARIANTS="${4:-data/processed/variants_combined.csv}"
TARGETS="${5:-data/processed/target_regions.txt}"
CHR_LIST="${CHR_LIST:-1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,X}"

if [[ -z "${VCF_TEMPLATE}" ]]; then
  echo "Usage: sbatch --array=1-24 scripts/run_af_table_array.slurm.sh /path/to/1000G_30X.chr{CHR}.vcf.gz [panel.tsv] [out_dir] [variants.csv] [targets.txt]"
  exit 1
fi

mkdir -p slurm_logs "${OUT_DIR}"

IFS="," read -r -a CHR_ARRAY <<< "${CHR_LIST}"
IDX=$((SLURM_ARRAY_TASK_ID - 1))
if [[ ${IDX} -lt 0 || ${IDX} -ge ${#CHR_ARRAY[@]} ]]; then
  echo "Array index out of range for CHR_LIST=${CHR_LIST}"
  exit 1
fi

CHR="${CHR_ARRAY[${IDX}]}"
VCF="${VCF_TEMPLATE//\{CHR\}/${CHR}}"
OUT="${OUT_DIR}/af_by_pop_chr${CHR}.tsv.gz"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

if [[ -f "environment.yml" ]]; then
  if ! conda env list | awk '{print $1}' | grep -qx "lung-variant-pipeline"; then
    conda env create -f environment.yml
  fi
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate lung-variant-pipeline
fi

if [[ ! -f "${TARGETS}" ]]; then
  python scripts/build_targets.py \
    --variants "${VARIANTS}" \
    --out "${TARGETS}"
fi

python scripts/build_af_table.py \
  --vcf "${VCF}" \
  --panel "${PANEL}" \
  --out "${OUT}" \
  --targets "${TARGETS}" \
  --threads "${THREADS}"
