#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

params.snv_vcf_dir = "${launchDir}/output/split_normalize_snvs"
params.combined_vcf = null
params.genome_file = null
params.intersect_bed = null
params.group = null
params.proband = null
params.dpaf_min_alt_depth = 3
params.dpaf_min_vaf_percent = 20

// Isolate the workflow's normal publishDir even when an assay profile sets outdir.
include { SPLIT_NORMALIZE_SNVS } from '../workflows/split_normalize_snvs.nf' addParams(
    outdir: workflow.workDir,
    subdir: "split_normalize_snvs-${workflow.sessionId}"
)

workflow {
    if (!params.combined_vcf || !params.genome_file || !params.intersect_bed) {
        error 'Provide --combined_vcf and either an assay profile or both --genome_file and --intersect_bed'
    }

    def vcf = file(params.combined_vcf, checkIfExists: true)
    def tbi = file("${params.combined_vcf}.tbi", checkIfExists: true)
    def group = params.group ?: vcf.name.replaceFirst(/(\.combined)?\.vcf\.gz$/, '')
    if (!(group ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) {
        error 'Use --group with a simple filename prefix for the test outputs'
    }

    log.info "Testing SPLIT_NORMALIZE_SNVS on ${vcf} with outputs in ${params.snv_vcf_dir}"
    SPLIT_NORMALIZE_SNVS(
        channel.of(tuple(group, vcf, tbi)),
        channel.of(tuple(group, params.proband == null ? '' : params.proband.toString())),
        file(params.intersect_bed, checkIfExists: true),
        file(params.genome_file, checkIfExists: true),
        file("${params.genome_file}.fai", checkIfExists: true)
    )

    // Collect each stage directly from its output channel, including the tabix index.
    def outputDir = file(params.snv_vcf_dir)
    outputDir.mkdirs()
    SPLIT_NORMALIZE_SNVS.out.vcf_multi_nonfiltered
        .mix(SPLIT_NORMALIZE_SNVS.out.vcf_tbi_normalized_unique,
             SPLIT_NORMALIZE_SNVS.out.vcf_tbi_full,
             SPLIT_NORMALIZE_SNVS.out.vcf_tbi_intersected)
        .subscribe { id, stageVcf, index ->
            stageVcf.copyTo(outputDir)
            index.copyTo(outputDir)
        }
}
