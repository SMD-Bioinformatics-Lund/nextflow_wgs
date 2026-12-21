nextflow.enable.dsl=2

workflow PRS_ANALYSIS {
    take:
    ch_bam_bai      // tuple(group, id, bam, bai)
    ch_sample_meta  // tuple(group, id, meta)

    main:
    ch_versions     = channel.empty()
    ch_chromosomes  = channel.of(1..22)
    ch_cohort_files = channel.fromPath("${params.prs_cohort_dir}/*.{bam,bai}").collect()
    ch_genome_files = channel.fromPath("${params.genome_file}*").collect()
    ch_logo_file    = channel.fromPath(params.prs_logo_image, checkIfExists: true).collect()
    ch_local_scores = channel.fromPath(params.local_ref_prs, checkIfExists: true).collect()

    ch_glimpse_inputs = ch_bam_bai
        .combine(ch_chromosomes)
        .map { group, id, target_bam, target_bai, chrom ->
            def bin_file = file("${params.prs_bins_dir}/1kGP_GRCh38_chr${chrom}_${params.prs_score_suffix}.bin", checkIfExists: true)
            tuple(group, id, target_bam, target_bai, chrom, bin_file)
        }

    GLIMPSE2_PHASE(ch_glimpse_inputs, ch_cohort_files, ch_genome_files)
    ch_versions = ch_versions.mix(GLIMPSE2_PHASE.out.versions.first())

    BCFTOOLS_VIEW(GLIMPSE2_PHASE.out.imputed_bcf)
    ch_versions = ch_versions.mix(BCFTOOLS_VIEW.out.versions.first())

    ch_to_concat = BCFTOOLS_VIEW.out.extracted_vcf
        .map { group, id, chrom, vcf -> tuple(group, id, vcf) }
        .groupTuple(by: [0, 1])

    BCFTOOLS_CONCAT(ch_to_concat)
    ch_versions = ch_versions.mix(BCFTOOLS_CONCAT.out.versions.first())

    RUN_PGSC_CALC(BCFTOOLS_CONCAT.out.imputed_wgs_vcf)
    ch_versions = ch_versions.mix(RUN_PGSC_CALC.out.pgsc_versions.first())

    ch_variance_inputs = BCFTOOLS_CONCAT.out.imputed_wgs_vcf
        .map { group, id, vcf, csi -> tuple(group, id, vcf) }
        .join(RUN_PGSC_CALC.out.match_log, by: [0, 1])
        .join(RUN_PGSC_CALC.out.ancestry_info, by: [0, 1])
        .join(RUN_PGSC_CALC.out.ancestry_pgs, by: [0, 1])
        .join(RUN_PGSC_CALC.out.ancestry_pop_sim, by: [0, 1])
        .join(ch_sample_meta, by: [0, 1])

    CALCULATE_IMPUTATION_VARIANCE(ch_variance_inputs, ch_logo_file, ch_local_scores)

    emit:
    html_report = CALCULATE_IMPUTATION_VARIANCE.out.clinical_html
    versions    = ch_versions
}

/* GLIMPSE2 Imputation Phasing */
process GLIMPSE2_PHASE {
    tag "${id} - chr${chrom}"
    container "${params.container_glimpse}"
    cpus 1
    memory '32 GB'
    time '4h'

    input:
    tuple val(group), val(id), path(target_bam, stageAs: "input_target.bam"), path(target_bai, stageAs: "input_target.bam.bai"), val(chrom), path(bin_file)
    path cohort_files
    path genome_files

    output:
    tuple val(group), val(id), val(chrom), path("${id}_chr${chrom}_imputed.bcf"), emit: imputed_bcf
    path "*versions.yml", emit: versions

    script:
    def fasta = genome_files.find { it.name.endsWith('.fna') }
    """
    set -e
    set -o pipefail

    rm -f bam_list.txt
    echo "\$(realpath input_target.bam)" > bam_list.txt

    GLIMPSE2_phase \\
        --bam-list bam_list.txt \\
        --reference ${bin_file} \\
        --fasta ${fasta} \\
        --output "${id}_chr${chrom}_imputed.bcf" \\
        --seed 42 \\
        --threads ${task.cpus}

    ${glimpse_version(task, id, "_chr${chrom}")}
    """

    stub:
    """
    touch ${id}_chr${chrom}_imputed.bcf
    ${glimpse_version(task, id, "_chr${chrom}")}
    """
}

/* Isolate Target Sample via BCFTools */
process BCFTOOLS_VIEW {
    tag "${id} - chr${chrom}"
    container "${params.container_bcftools_prs}"
    cpus 2
    memory '4 GB'
    time '30m'

    input:
    tuple val(group), val(id), val(chrom), path(bcf)

    output:
    tuple val(group), val(id), val(chrom), path("${id}_chr${chrom}_extracted.vcf.gz"), emit: extracted_vcf
    path "*versions.yml", emit: versions

    script:
    """
    set -e
    set -o pipefail

    OLD_SAMPLE_NAME=\$(bcftools query -l ${bcf} | head -n 1)
    echo "${id}" > master_name.txt

    bcftools view --samples "\${OLD_SAMPLE_NAME}" --output-type u ${bcf} | \\
    bcftools reheader --samples master_name.txt | \\
    bcftools view --output-type z --threads ${task.cpus} --output ${id}_chr${chrom}_extracted.vcf.gz

    ${bcftools_version(task, id, "_chr${chrom}")}
    """

    stub:
    """
    touch ${id}_chr${chrom}_extracted.vcf.gz
    ${bcftools_version(task, id, "_chr${chrom}")}
    """
}

/* Concatenate Chromosome VCFs */
process BCFTOOLS_CONCAT {
    tag "${id}"
    container "${params.container_bcftools_prs}"
    publishDir "${params.outdir}/${params.subdir}/imputation", mode: 'copy', pattern: "*.vcf.gz*", overwrite: true
    cpus 4
    memory '32 GB'
    time '1h'

    input:
    tuple val(group), val(id), path(vcf_files)

    output:
    tuple val(group), val(id), path("${id}_whole_genome_imputed.vcf.gz"), path("${id}_whole_genome_imputed.vcf.gz.csi"), emit: imputed_wgs_vcf
    path "*versions.yml", emit: versions

    script:
    """
    printf "%s\\n" ${vcf_files} | sort -V > manifest_concat.txt

    bcftools concat \\
        --file-list manifest_concat.txt \\
        --output-type z \\
        --threads ${task.cpus} \\
        --output ${id}_whole_genome_imputed.vcf.gz

    bcftools index \\
        --threads ${task.cpus} \\
        ${id}_whole_genome_imputed.vcf.gz

    ${bcftools_version(task, id, "")}
    """

    stub:
    """
    touch ${id}_whole_genome_imputed.vcf.gz
    touch ${id}_whole_genome_imputed.vcf.gz.csi
    ${bcftools_version(task, id, "")}
    """
}

/* Run Downstream pgsc_calc Pipeline with Ancestry Tracking */
process RUN_PGSC_CALC {
    tag "${id}"
    container null
    publishDir "${params.outdir}/${params.subdir}/pgsc_results", mode: 'copy', pattern: "*.{csv.gz,txt.gz,json.gz,log}", overwrite: true
    cpus 8
    memory '32 GB'
    time '4h'
    maxForks 2

    input:
    tuple val(group), val(id), path(vcf), path(tbi)

    output:
    tuple val(group), val(id), path("${id}_log.csv.gz"), emit: match_log
    tuple val(group), val(id), path("${id}_info.json.gz"), emit: ancestry_info
    tuple val(group), val(id), path("${id}_pgs.txt.gz"), emit: ancestry_pgs
    tuple val(group), val(id), path("${id}_popsimilarity.txt.gz"), emit: ancestry_pop_sim
    path "*.log", emit: logs
    path "*versions.yml", emit: pgsc_versions

    script:
    """
    echo "Purging old orphan scratch spaces for sample ${id} on this node..."
    rm -rf "/local/scratch/pgsc_${id}_work"

    VCF_ABS_PATH=\$(readlink -f ${vcf})
    VCF_WITHOUT_EXTENSION=\${VCF_ABS_PATH%.vcf.gz}

    echo "sampleset,path_prefix,chrom,format" > ${id}_pgsc_samplesheet.csv
    echo "${id},\${VCF_WITHOUT_EXTENSION},,vcf" >> ${id}_pgsc_samplesheet.csv

    LOCAL_NODE_WORK="/local/scratch/pgsc_${id}_work"
    mkdir -p "\${LOCAL_NODE_WORK}"
    export NXF_WORK="\${LOCAL_NODE_WORK}"
    export TMPDIR="\${LOCAL_NODE_WORK}"
    export SINGULARITY_TMPDIR="\${LOCAL_NODE_WORK}"
    export _JAVA_OPTIONS="-Djava.io.tmpdir=\${LOCAL_NODE_WORK}"

    trap 'echo "Task finished or interrupted. Cleaning scratch folder..."; rm -rf "\${LOCAL_NODE_WORK}"' EXIT

    module load Java/17.0.6
    module load singularity/3.8.0

    singularity exec --cleanenv \\
        --tmpdir "\${LOCAL_NODE_WORK}" \\
        --bind "\${LOCAL_NODE_WORK}:/tmp" \\
        --bind \$(pwd),/fs1,/fs2,/mnt/beegfs,/local \\
        ${params.pgsc_blob_sif} \\
        nextflow run ${params.pgsc_container_nf} \\
            -profile conda \\
            -work-dir "\${LOCAL_NODE_WORK}" \\
            --target_build GRCh38 \\
            --input "\$(pwd)/${id}_pgsc_samplesheet.csv" \\
            --scorefile "${params.prs_score_file}" \\
            --run_ancestry "${params.prs_ancestry_panel}" \\
            --outdir "\$(pwd)/results" \\
            |& tee "pgsc_execution_${id}_whole_genome_imputed.log"

    cp "results/${id}/match/"*_log.csv.gz ./${id}_log.csv.gz
    cp "results/${id}/score/"*_info.json.gz ./${id}_info.json.gz
    cp "results/${id}/score/"*_pgs.txt.gz ./${id}_pgs.txt.gz
    cp "results/${id}/score/"*_popsimilarity.txt.gz ./${id}_popsimilarity.txt.gz

    if [ -f ./${id}_pgs.txt.gz ]; then
        echo "Scoring completed successfully. Scrubbing temporary inner directories..."
        rm -rf ./results .nextflow* matchtmp
    fi

    echo "RUN_PGSC_CALC:" > ${id}_RUN_PGSC_CALC_versions.yml
    echo "    pgsc_calc: v2.0.0" >> ${id}_RUN_PGSC_CALC_versions.yml
    """

    stub:
    """
    touch ${id}_log.csv.gz
    touch ${id}_info.json.gz
    touch ${id}_pgs.txt.gz
    touch ${id}_popsimilarity.txt.gz
    touch pgsc_execution_${id}_whole_genome_imputed.log

    echo "RUN_PGSC_CALC:" > ${id}_RUN_PGSC_CALC_versions.yml
    echo "    pgsc_calc: v2.0.0" >> ${id}_RUN_PGSC_CALC_versions.yml
    """
}

/* Calculate Variance & Compile HTML Report via Ancestry Engine */
process CALCULATE_IMPUTATION_VARIANCE {
    tag "${id}"
    publishDir "${params.outdir}/${params.subdir}/clinical_reports", mode: 'copy', overwrite: true
    cpus 2
    memory '16 GB'
    time '30m'

    input:
    tuple val(group), val(id), path(vcf), path(match_log), path(ancestry_info), path(ancestry_pgs), path(ancestry_pop_sim), val(meta)
    path logo_file
    path local_scores

    output:
    path "${id}_clinical_prs_report.tsv"
    path "${id}_prs_report.html", emit: clinical_html

    script:
    def ref_flag = local_scores ? "-r ${local_scores}" : ""
    """
    set -e
    set -o pipefail

    get_imputation_variance_run_ancestry_mode.pl \\
        -v ${vcf} \\
        -m ${match_log} \\
        -j ${ancestry_info} \\
        -p ${ancestry_pgs} \\
        -s ${ancestry_pop_sim} \\
        -r ${local_scores} \\
        -o ${id}_clinical_prs_report.tsv

    compile_pdf_report_with_ancestry.py \\
        --csv "${id}_clinical_prs_report.tsv" \\
        --id "${id}" \\
        --image "${logo_file}" \\
        --pgsid "${params.prs_score_id}" \\
        --output "${id}_prs_report.html"
    """

    stub:
    """
    touch ${id}_clinical_prs_report.tsv
    touch ${id}_prs_report.html
    """
}

// --- SOFTWARE VERSION HELPERS ---

def glimpse_version(task, id, suffix) {
    """
    echo "${task.process}:" > ${id}_${task.process}${suffix}_versions.yml
    echo "    glimpse2: \$(GLIMPSE2_phase --help 2>&1 | grep -i 'version' | grep -oE 'v[0-9.]+' | sed 's/v//')" >> ${id}_${task.process}${suffix}_versions.yml
    """
}

def bcftools_version(task, id, suffix) {
    """
    echo "${task.process}:" > ${id}_${task.process}${suffix}_versions.yml
    echo "    bcftools: \$(bcftools --version | head -n 1 | awk '{print \$2}')" >> ${id}_${task.process}${suffix}_versions.yml
    """
}
