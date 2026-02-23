#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
 * 1000 Genomes Lung Cancer Variant Pipeline
 * Nextflow implementation
 */

params.trait = "lung cancer"
params.config = "config/config.yaml"
params.outdir = "data"
params.chromosomes = "1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,X"

log.info """\
    1000G LUNG CANCER VARIANT PIPELINE
    ===================================
    trait        : ${params.trait}
    outdir       : ${params.outdir}
    chromosomes  : ${params.chromosomes}
    """
    .stripIndent()

/*
 * Process: Fetch ClinVar variants
 */
process FETCH_CLINVAR {
    errorStrategy 'finish'
    publishDir "${params.outdir}/raw", mode: 'copy'
    
    output:
    path "clinvar_lung_cancer.csv"
    
    script:
    """
    python ${projectDir}/scripts/fetch_clinvar.py \\
        --term "${params.trait}" \
        --config ${params.config} \\
        --out clinvar_lung_cancer.csv
    """
}

/*
 * Process: Fetch GWAS Catalog variants
 */
process FETCH_GWAS {
    errorStrategy 'finish'
    publishDir "${params.outdir}/raw", mode: 'copy'
    
    output:
    path "gwas_lung_cancer.csv"
    
    script:
    """
    python ${projectDir}/scripts/fetch_gwas_catalog.py \\
        --trait "${params.trait}" \\
        --config ${params.config} \\
        --out gwas_lung_cancer.csv \
        --log ${params.outdir}/raw/gwas_fetch.log \
        --checkpoint ${params.outdir}/raw/gwas_checkpoint.txt
    """
}

/*
 * Process: Harmonize variants from ClinVar and GWAS
 */
process HARMONIZE_VARIANTS {
    publishDir "${params.outdir}/processed", mode: 'copy'
    
    input:
    path clinvar
    path gwas
    
    output:
    path "variants_combined.csv"
    
    script:
    """
    python ${projectDir}/scripts/harmonize_variants.py \\
        --clinvar ${clinvar} \\
        --gwas ${gwas} \\
        --out variants_combined.csv
    """
}

/*
 * Process: Download 1000G population panel
 */
process DOWNLOAD_PANEL {
    errorStrategy 'finish'
    publishDir "${params.outdir}/external", mode: 'copy'
    
    output:
    path "1000g_sample_panel.tsv"
    
    script:
    """
    python ${projectDir}/scripts/download_1000g_30x_metadata.py \\
        --config ${params.config} \\
        --out 1000g_sample_panel.tsv
    """
}

/*
 * Process: Build target regions file
 */
process BUILD_TARGETS {
    publishDir "${params.outdir}/processed", mode: 'copy'
    
    input:
    path variants
    
    output:
    path "target_regions.txt"
    
    script:
    """
    python ${projectDir}/scripts/build_targets.py \\
        --variants ${variants} \\
        --chr-prefix chr \\
        --assembly GRCh38 \
        --out target_regions.txt
    """
}

/*
 * Process: Download 1000G 30X VCFs
 */
process DOWNLOAD_VCFS {
    publishDir "${params.outdir}/external/1000g_30x", mode: 'copy'
    
    input:
    path targets
    
    output:
    path "*.vcf.gz", emit: vcfs
    path "*.vcf.gz.tbi", emit: indices
    
    script:
    """
    python ${projectDir}/scripts/download_1000g_30x_vcfs.py \\
        --config ${params.config} \\
        --targets ${targets} \
        --chroms "${params.chromosomes}" \
        --out-dir .
    """
}

/*
 * Process: Build per-chromosome AF table
 */
process BUILD_AF_TABLE {
    tag "chr${chr}"
    publishDir "${params.outdir}/processed/af_chr", mode: 'copy'
    
    input:
    tuple val(chr), path(vcf), path(tbi)
    path panel
    path targets
    
    output:
    path "af_by_pop_chr${chr}.tsv.gz"
    
    script:
    """
    python ${projectDir}/scripts/build_af_table.py \\
        --vcf ${vcf} \\
        --panel ${panel} \\
        --targets ${targets} \\
        --out af_by_pop_chr${chr}.tsv.gz \\
        --threads ${task.cpus}
    """
}

/*
 * Process: Merge per-chromosome AF tables
 */
process MERGE_AF_TABLES {
    publishDir "${params.outdir}/processed", mode: 'copy'
    
    input:
    path af_tables
    
    output:
    path "af_by_pop.tsv.gz"
    
    script:
    """
    python ${projectDir}/scripts/merge_af_tables.py \\
        --inputs ${af_tables} \\
        --out af_by_pop.tsv.gz
    """
}

/*
 * Process: Compare populations
 */
process COMPARE_POPULATIONS {
    publishDir "${params.outdir}/processed", mode: 'copy'
    
    input:
    path af_table
    path variants
    
    output:
    path "variant_pop_diffs.csv"
    
    script:
    """
    python ${projectDir}/scripts/compare_populations.py \\
        --af-table ${af_table} \
        --variants ${variants} \
        --out variant_pop_diffs.csv
    """
}

/*
 * Main workflow
 */
workflow {
    // Step 1: Fetch variants
    clinvar_ch = FETCH_CLINVAR()
    gwas_ch = FETCH_GWAS()
    
    // Step 2: Harmonize variants
    variants_ch = HARMONIZE_VARIANTS(clinvar_ch, gwas_ch)
    
    // Step 3: Download panel and build targets
    panel_ch = DOWNLOAD_PANEL()
    targets_ch = BUILD_TARGETS(variants_ch)
    
    // Step 4: Download VCFs
    vcf_data = DOWNLOAD_VCFS(targets_ch)
    
    // Create channel of (chr, vcf, tbi) tuples
    chr_list = params.chromosomes.tokenize(',')
    
    vcf_ch = vcf_data.vcfs
        .flatten()
        .map { vcf ->
            def matcher = vcf.name =~ /chr(\w+)\./
            if (matcher) {
                def chr = matcher[0][1]
                return tuple(chr, vcf)
            }
            return null
        }
        .filter { it != null }
        .filter { chr, vcf -> chr in chr_list }

    tbi_ch = vcf_data.indices
        .flatten()
        .map { tbi ->
            def matcher = tbi.name =~ /chr(\w+)\./
            if (matcher) {
                def chr = matcher[0][1]
                return tuple(chr, tbi)
            }
            return null
        }
        .filter { it != null }
        .filter { chr, tbi -> chr in chr_list }

    vcf_with_index = vcf_ch
        .join(tbi_ch)
        .map { chr, vcf, tbi -> tuple(chr, vcf, tbi) }
    
    // Step 5: Build AF tables per chromosome (parallel)
    af_tables_ch = BUILD_AF_TABLE(
        vcf_with_index,
        panel_ch,
        targets_ch
    )
    
    // Step 6: Merge AF tables
    merged_af_ch = MERGE_AF_TABLES(af_tables_ch.collect())
    
    // Step 7: Compare populations
    COMPARE_POPULATIONS(merged_af_ch, variants_ch)
}

workflow.onComplete {
    log.info ( workflow.success ? "\nDone! Results in ${params.outdir}/processed/variant_pop_diffs.csv\n" : "Oops .. something went wrong" )
}
