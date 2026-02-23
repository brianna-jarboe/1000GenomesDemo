# 1000GenomesDemo Pipeline Details

This document provides a detailed description of the lung cancer variant pipeline, including step‑by‑step commands, configuration options, and SLURM/Nextflow usage. For a high‑level overview of the project and results, see the main README.

## Quick start

### Option 1: Nextflow (recommended)

For SLURM‑specific guidance (accounts, partitions, monitoring), also see [SLURM_QUICKSTART.md](SLURM_QUICKSTART.md).

1. Install Nextflow and conda (if not already available on your cluster):

```bash
# Install Nextflow
curl -s https://get.nextflow.io | bash
chmod +x nextflow
sudo mv nextflow /usr/local/bin/

# Or use conda
conda install -c bioconda nextflow
```

2. Run the pipeline

**For SLURM HPC (recommended on clusters):**

```bash
# Edit submit_nextflow.sh to set your SLURM account
# Then submit:
sbatch submit_nextflow.sh "lung cancer"

# Or run interactively on a login node (not recommended for long jobs):
nextflow run main.nf \
  --trait "lung cancer" \
  --slurm_account YOUR_ACCOUNT \
  --slurm_partition general_long \
  -profile slurm \
  -resume
```

**For local execution (small tests only):**

```bash
nextflow run main.nf --trait "lung cancer"
```

The pipeline automatically handles all steps with optimal parallelization. Each process becomes a separate SLURM job when using `-profile slurm`.

### Option 2: Legacy SLURM batch scripts (optional)

1. Create a conda environment:

```bash
conda env create -f environment.yml
conda activate lung-variant-pipeline
```

2. Run the automated pipeline via SLURM:

```bash
# Submit the main pipeline (steps 2-5)
JOB_ID=$(sbatch --parsable scripts/run_pipeline.slurm.sh "lung cancer")

# After the array job completes, merge and compare
sbatch --dependency=afterok:${JOB_ID} scripts/merge_and_compare.slurm.sh
```

The pipeline will:
- Fetch ClinVar and GWAS Catalog variants
- Harmonize variants into a single table
- Download 1000G panel metadata and target VCFs
- Generate per‑chromosome AF tables (parallel)
- Merge AF tables and compare populations

## Manual steps (optional)

If you want to run individual steps manually instead of using the automated pipeline:

1. Fetch ClinVar and GWAS Catalog variants:

```bash
python scripts/fetch_clinvar.py --term "lung cancer"
python scripts/fetch_gwas_catalog.py --trait "lung cancer"
# Optional: set log/checkpoint files for resume support
# python scripts/fetch_gwas_catalog.py --trait "lung cancer" --log gwas_fetch.log --checkpoint gwas_checkpoint.txt
```

2. Harmonize variants:

```bash
python scripts/harmonize_variants.py \
  --clinvar data/raw/clinvar_lung_cancer.csv \
  --gwas data/raw/gwas_lung_cancer.csv \
  --out data/processed/variants_combined.csv
```

3. Download metadata and VCFs (targets are GRCh38 coordinates, prefixed with `chr`):

```bash
python scripts/download_1000g_30x_metadata.py \
  --out data/external/1000g_sample_panel.tsv

python scripts/build_targets.py \
  --variants data/processed/variants_combined.csv \
  --assembly GRCh38 \
  --chr-prefix chr \
  --out data/processed/target_regions.txt

python scripts/download_1000g_30x_vcfs.py \
  --targets data/processed/target_regions.txt \
  --chroms "1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,X" \
  --out-dir data/external/1000g_30x
```

4. Run AF table array job:

```bash
sbatch --array=1-23 scripts/run_af_table_array.slurm.sh \
  data/external/1000g_30x/1kGP_high_coverage_Illumina.chr{CHR}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz \
  data/external/1000g_sample_panel.tsv \
  data/processed \
  data/processed/variants_combined.csv \
  data/processed/target_regions.txt
```

5. Merge and compare:

```bash
python scripts/merge_af_tables.py \
  --inputs "data/processed/af_by_pop_chr*.tsv.gz" \
  --out data/processed/af_by_pop.tsv.gz

python scripts/compare_populations.py \
  --af-table data/processed/af_by_pop.tsv.gz \
  --out data/processed/variant_pop_diffs.csv
```

## Nextflow configuration

### SLURM setup

1. Edit `submit_nextflow.sh` and set your SLURM account:

```bash
#SBATCH --account=YOUR_ACCOUNT
```

2. (Optional) Edit `nextflow.config` to customize:
- Resource allocation per process (CPUs, memory, time)
- Default partition/queue names
- Scratch directories

### Example custom runs

```bash
# Different trait and chromosomes
nextflow run main.nf \
  --trait "lung adenocarcinoma" \
  --chromosomes "1,2,3,6" \
  --outdir results \
  --slurm_account YOUR_ACCOUNT \
  -profile slurm

# Submit via SLURM with custom partition
sbatch submit_nextflow.sh "lung adenocarcinoma" "results" "bigmem"
```

### Monitor progress

```bash
# Check SLURM jobs
squeue -u $USER

# View Nextflow log
tail -f slurm_logs/nextflow_*.out

# Check execution reports (after completion)
ls -lh data/reports/
```

## Notes and resource usage

- The project uses 1000G super‑populations (AFR/AMR/EAS/EUR/SAS).
- The AF table step uses a targets file derived from `variants_combined.csv`; variants without chromosome/position are excluded from AF calculations.
- Outputs are gzipped to save space; the merge step deletes per‑chromosome tables after writing the final merged file.
- The GWAS fetch step supports resume via a checkpoint file and writes a detailed log if enabled.
- Configure defaults in `config/config.yaml` (SLURM) or `nextflow.config` (Nextflow).
- Expected disk usage: ~32–35 GB for chr1‑22+X VCFs plus ~0.1–2 GB for outputs.
- Nextflow generates execution reports in `data/reports/`.
