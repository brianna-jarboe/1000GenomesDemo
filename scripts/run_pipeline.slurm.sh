#!/bin/bash
#SBATCH --job-name=1000g_lung_pipeline
#SBATCH --output=slurm_logs/pipeline_%j.out
#SBATCH --error=slurm_logs/pipeline_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G

set -euo pipefail

TRAIT="${1:-lung cancer}"
THREADS="${SLURM_CPUS_PER_TASK:-4}"

mkdir -p slurm_logs

# Activate conda environment if it exists
if [[ -f "environment.yml" ]]; then
  if ! conda env list | awk '{print $1}' | grep -qx "lung-variant-pipeline"; then
    conda env create -f environment.yml
  fi
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate lung-variant-pipeline
fi

echo "Step 2: Fetching ClinVar and GWAS Catalog variants for '${TRAIT}'..."
python scripts/fetch_clinvar.py --term "${TRAIT}"
python scripts/fetch_gwas_catalog.py --trait "${TRAIT}"

echo "Step 3: Harmonizing variants..."
python scripts/harmonize_variants.py \
  --clinvar data/raw/clinvar_lung_cancer.csv \
  --gwas data/raw/gwas_lung_cancer.csv \
  --out data/processed/variants_combined.csv

echo "Step 4: Downloading 1000G population panel metadata..."
python scripts/download_1000g_30x_metadata.py \
  --out data/external/1000g_sample_panel.tsv

echo "Step 4b: Building target regions..."
python scripts/build_targets.py \
  --variants data/processed/variants_combined.csv \
  --assembly GRCh38 \
  --chr-prefix chr \
  --out data/processed/target_regions.txt

echo "Step 4c: Downloading 1000G 30X VCFs for target chromosomes..."
python scripts/download_1000g_30x_vcfs.py \
  --targets data/processed/target_regions.txt \
  --chroms "1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,X" \
  --out-dir data/external/1000g_30x

echo "Step 5: Submitting array job for per-chromosome AF table generation..."
JOB_ID=$(sbatch --parsable --array=1-23 scripts/run_af_table_array.slurm.sh \
  data/external/1000g_30x/1kGP_high_coverage_Illumina.chr{CHR}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz \
  data/external/1000g_sample_panel.tsv \
  data/processed \
  data/processed/variants_combined.csv \
  data/processed/target_regions.txt)

echo "Submitted array job ${JOB_ID}. Use 'sbatch --dependency=afterok:${JOB_ID} scripts/merge_and_compare.slurm.sh' to merge and compare when done."
