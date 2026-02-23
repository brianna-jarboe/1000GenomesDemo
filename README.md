# 1000GenomesDemo: Lung Cancer Variant Pipeline

This repo implements a small, end‑to‑end pipeline to:

- Collect lung‑cancer–associated variants from ClinVar and the GWAS Catalog
- Map those variants onto 1000 Genomes Project 30× whole‑genome data
- Compute per‑population allele frequencies and cross‑population AF differences
- Produce summary tables that are explored in a demo [downstream analysis notebook](downstream_analysis/analysis_ploting.ipynb)

The primary scientific use case is to highlight variants with large allele‑frequency differences between populations (for example, East Asian vs African) that may be relevant to lung cancer risk.

## High‑level pipeline overview

At a high level, the pipeline:

1. Downloads ClinVar and GWAS variants for a user‑specified trait (default: “lung cancer”).
2. Harmonizes these variant sets into a single table with unified coordinates and annotations.
3. Builds a set of target genomic regions and downloads matching 1000G 30× VCFs.
4. Computes per‑population allele frequencies across 1000G super‑populations (AFR/AMR/EAS/EUR/SAS).
5. Aggregates results into genome‑wide allele‑frequency tables and cross‑population AF‑difference summaries.
6. Outputs final tables such as `variant_pop_diffs.csv` that feed into exploratory analysis (for example, the notebook in `downstream_analysis/`).

## How to run the pipeline

There are two main ways to run the workflow:

- **Nextflow (recommended)** – orchestrates all steps with automatic parallelization and SLURM integration via `main.nf` and `submit_nextflow.sh`.
- **Legacy SLURM scripts** – direct SLURM batch scripts in `scripts/` that reproduce the same logic without Nextflow.

For full, step‑by‑step instructions (commands, options, and manual mode), see:

- [PIPELINE_DETAILS.md](PIPELINE_DETAILS.md) – complete pipeline usage and configuration details
- [SLURM_QUICKSTART.md](SLURM_QUICKSTART.md) – minimal SLURM‑focused quickstart for running `main.nf` on an HPC cluster

## Repository layout

- `main.nf`, `nextflow.config`, `submit_nextflow.sh` – Nextflow implementation and SLURM entry point.
- `scripts/` – Python scripts for fetching, harmonizing, and aggregating variants and allele frequencies.
- `config/config.yaml` – configuration for external resources and runtime defaults.
- `data/` – input and output data tree (raw ClinVar/GWAS, processed tables, external 1000G resources, and reports).
- `downstream_analysis/` – Jupyter notebook(s) for exploring population‑level differences, including highlighted variants such as rs2607286.

To quickly jump into the scientific results, run the pipeline (Nextflow or SLURM) and then open the notebook in `downstream_analysis/`.
