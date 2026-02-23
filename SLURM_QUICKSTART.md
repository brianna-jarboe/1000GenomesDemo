# Quick Start Guide for SLURM Execution

## First-time setup

1. **Set your SLURM partition** in `submit_nextflow.sh` (already done if using `general`):
   ```bash
   nano submit_nextflow.sh
   # Check: #SBATCH --partition=general_long
   ```

2. **Nextflow will be installed automatically** via conda on first run, or you can pre-install:
   ```bash
   conda create -n nextflow-env -c bioconda -c conda-forge nextflow -y
   ```

## Running the pipeline

### Option 1: Submit to SLURM (recommended)
```bash
# Basic run
sbatch submit_nextflow.sh

# Custom trait
sbatch submit_nextflow.sh "lung adenocarcinoma"

# Custom output directory
sbatch submit_nextflow.sh "lung cancer" "results"

# Custom partition
sbatch submit_nextflow.sh "lung cancer" "data" "bigmem"
```

### Option 2: Run Nextflow directly on a login/interactive node
```bash
# Make sure to set your account
nextflow run main.nf \
   --slurm_account YOUR_ACCOUNT \
   --slurm_partition general_long \
   -profile slurm \
   -resume
```

## Monitoring

```bash
# Check your SLURM jobs
squeue -u $USER

# View the Nextflow head job log
tail -f slurm_logs/nextflow_*.out

# After completion, view reports
firefox data/reports/nextflow_report.html
```

## Resume a failed run

Just resubmit with the same command. Nextflow automatically resumes from the last successful step:
```bash
sbatch submit_nextflow.sh
```

## Expected outputs

```
data/
├── raw/
│   ├── clinvar_lung_cancer.csv
│   └── gwas_lung_cancer.csv
├── processed/
│   ├── variants_combined.csv
│   ├── target_regions.txt
│   ├── af_by_pop.tsv.gz
│   └── variant_pop_diffs.csv    ← FINAL RESULTS
├── external/
│   ├── 1000g_sample_panel.tsv
│   └── 1000g_30x/*.vcf.gz
└── reports/
    ├── nextflow_report.html
    ├── nextflow_timeline.html
    └── nextflow_dag.svg
```

## Troubleshooting

- **"Permission denied" on submit_nextflow.sh**: Run `chmod +x submit_nextflow.sh`
- **SLURM account errors**: Update `#SBATCH --account=` in `submit_nextflow.sh`
- **Conda not found**: Load conda module first: `module load conda`
- **Nextflow not found**: Install via conda or load module: `module load nextflow`

## Resource estimates

- **Disk space**: ~32-35 GB
- **Total walltime**: ~4-8 hours (with parallelization)
- **Peak memory**: ~16 GB per BUILD_AF_TABLE job
