workflow SPLIT_NORMALIZE_SNVS {

    take:
    ch_family_snv_vcf_idx // channel: [val(group_id), path(family_vcf), path(family_tbi)]
    ch_proband_ids        // channel: [val(group_id), val(proband_id)]
    val_intersect_bed     // path value: BED file used for intersecting normalized SNVs.
    val_genome_fasta      // path value: Reference FASTA used by bcftools norm.
    val_genome_fai        // path value: Reference FASTA index used by bcftools norm.

    main:
    if (!(params.dpaf_min_alt_depth ==~ /[0-9]+/)) {
        error 'dpaf_min_alt_depth must be a non-negative integer'
    }
    if (!(params.dpaf_min_vaf_percent ==~ /[0-9]+(?:\.[0-9]+)?/) ||
        params.dpaf_min_vaf_percent.toString().toBigDecimal() > 100) {
        error 'dpaf_min_vaf_percent must be a percentage between 0 and 100'
    }

    ch_versions = channel.empty()
    
    bcftools_norm_sort(ch_family_snv_vcf_idx, val_genome_fasta, val_genome_fai)
    vcflib_vcfuniq(bcftools_norm_sort.out.vcf_tbi)
    ch_dpaf_input = vcflib_vcfuniq.out.vcf_tbi
        .join(ch_proband_ids, by: 0, failOnDuplicate: true, failOnMismatch: true)
    wgs_dpaf_filter(ch_dpaf_input)
    bedtools_intersect(wgs_dpaf_filter.out.vcf_tbi, val_intersect_bed)
    bgzip_tabix(bedtools_intersect.out.intersected_vcf)
    
    ch_versions = ch_versions.mix(bcftools_norm_sort.out.versions.first())
    ch_versions = ch_versions.mix(vcflib_vcfuniq.out.versions.first())
    ch_versions = ch_versions.mix(wgs_dpaf_filter.out.versions.first())
    ch_versions = ch_versions.mix(bedtools_intersect.out.versions.first())
    ch_versions = ch_versions.mix(bgzip_tabix.out.versions.first())

    emit:
    vcf_multi_nonfiltered   = bcftools_norm_sort.out.vcf_tbi // channel: [ val(group), path(vcf), path(tbi)]
    vcf_tbi_normalized_unique = vcflib_vcfuniq.out.vcf_tbi   // channel: [ val(group), path(vcf), path(tbi)]
    vcf_tbi_full            = wgs_dpaf_filter.out.vcf_tbi    // channel: [ val(group), path(vcf), path(tbi)]
    vcf_tbi_intersected     = bgzip_tabix.out.vcf_tbi        // channel: [ val(group), path(vcf), path(tbi)]
    versions                = ch_versions                    // channel: [ path(versions) ]
}

process bcftools_norm_sort {
    cpus 2
	tag "$group"
	memory '10 GB'
	time '1h'
    container "${params.container_bcftools}"
    publishDir "${params.outdir}/${params.subdir}/vcf", mode: 'copy', overwrite: true, pattern: '*.vcf.gz'
    
    input:
        tuple val(group), path(vcf), path(idx)
        path genome_fasta
        path genome_fai
    
    output:
	    tuple val(group), path("${group}.norm.vcf.gz"), path("${group}.norm.vcf.gz.tbi"), emit: vcf_tbi
        path "*versions.yml", emit: versions

    // TODO:  Look into replacing downstreams vcflib_vcfuniq wby moving sort step to top
    //        and adding --rm-dup flag to norm
    script:
    """
    set -o pipefail
    # With Number=. bcftools copies all allele depths to every split record.
    if ! bcftools view -h "${vcf}" | awk '
        /^##FORMAT=</ && /[<,]ID=AD[,>]/ && /[<,]Number=R[,>]/ { found=1 }
        END { exit !found }
    '; then
        echo "ERROR: ${vcf} must declare FORMAT/AD with Number=R before multiallelic splitting" >&2
        exit 1
    fi

    # Split GT, AD and PL together. DPAF expects AD[1] to count the current ALT.
    bcftools norm -m -any --multi-overlaps 0 -c w -f "${genome_fasta}" "${vcf}" |\\
        bcftools sort -O z --write-index=tbi -o ${group}.norm.vcf.gz

    ${bcftools_version(task)}
    """

    stub:
    """
    touch "${group}.norm.vcf.gz"
    touch "${group}.norm.vcf.gz.tbi"
    ${bcftools_version(task)}
    """
}
def bcftools_version(task) {
	"""
	cat <<-END_VERSIONS > ${task.process}_versions.yml
	${task.process}:
	    bcftools: \$(echo \$(bcftools --version 2>&1) | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
	END_VERSIONS
	"""
}

process vcflib_vcfuniq {
    cpus 2
	tag "$group"
	memory '10 GB'
	time '1h'
    container "${params.container_vcflib}"
    
    input:
		tuple val(group), path(vcf), path(idx)
    output:
	    tuple val(group), path("${group}.uniq.vcf.gz"), path("${group}.uniq.vcf.gz.tbi"), emit: vcf_tbi
        path "*versions.yml", emit: versions

    script:
    """
    vcfuniq ${vcf} | bgzip -c > "${group}.uniq.vcf.gz"
    tabix -p vcf "${group}.uniq.vcf.gz" 

    ${vcflib_vcfuniq_version(task)}
    """

    stub:
    """
    touch "${group}.uniq.vcf.gz"
    touch "${group}.uniq.vcf.gz.tbi"
    ${vcflib_vcfuniq_version(task)}
    """
}
def vcflib_vcfuniq_version(task) {
	"""
	cat <<-END_VERSIONS > ${task.process}_versions.yml
	${task.process}:
	    vcflib: 1.0.12
	END_VERSIONS
	"""
}

process wgs_dpaf_filter {
    cpus 2
	publishDir "${params.outdir}/${params.subdir}/vcf", mode: 'copy', overwrite: true, pattern: '*.vcf.gz'
	tag "$group"
	memory '10 GB'
	time '1h'
    container "${params.container_bcftools}"
    
    input:
        tuple val(group), path(vcf), path(idx), val(proband)
    output:
        tuple val(group), path("${group}.norm.uniq.DPAF.vcf.gz"), path("${group}.norm.uniq.DPAF.vcf.gz.tbi"), emit: vcf_tbi
        path "*versions.yml", emit: versions
    
    script:
    def sampleId = proband.replace("'", "'\\''")
    def out = "${group}.norm.uniq.DPAF.vcf.gz"
    def minAD = params.dpaf_min_alt_depth
    def minVafPct = params.dpaf_min_vaf_percent
    """
    set -o pipefail
    i=\$(bcftools query -l "${vcf}" | awk -v id='${sampleId}' '
        ("x" \$0) == ("x" id) { idx=NR-1; n++ }
        END {
            if (id == "" && NR == 1) print 0
            else if (n == 1) print idx
            else { print "Expected one matching --proband sample: " id > "/dev/stderr"; exit 1 }
        }')

    # Require fully called genotypes. A passing proband ALT overrides missing or weak parents.
    # Compare 100 * ALT depth against the configured percentage of total depth.
    child="GT[\$i]='alt' && FMT/DP[\$i]>0 && FMT/AD[\$i:1]>=${minAD} && 100*FMT/AD[\$i:1]>=${minVafPct}*FMT/DP[\$i]"
    family='N_PASS(FMT/DP>0 & (GT="ref" | (GT="alt" & FMT/AD[:1]>=${minAD} & 100*FMT/AD[:1]>=${minVafPct}*FMT/DP)))=N_SAMPLES'
    bcftools view -i "(\$child) || (\$family)" -Oz --write-index=tbi -o "${out}" "${vcf}"

    total=\$(bcftools index -n "${vcf}")
    kept=\$(bcftools index -n "${out}")
    echo "DPAF records processed=\$total retained=\$kept removed=\$((total-kept)) min_alt_depth=${minAD} min_vaf_percent=${minVafPct}" >&2

    ${bcftools_version(task)}
    """

    stub:
    """
    touch "${group}.norm.uniq.DPAF.vcf.gz"
    touch "${group}.norm.uniq.DPAF.vcf.gz.tbi"
    ${bcftools_version(task)}
    """
}
process bedtools_intersect {
	cpus 2
	tag "$group"
	memory '10 GB'
	time '1h'
    container "${params.container_bedtools}"
    
	input:
	    tuple val(group), path(vcf), path(idx) // is ids supposed to be tuple?
	    path(intersect_bed)

	output:
		tuple val(group), path("${group}.intersected.vcf"), emit: intersected_vcf
		path "*versions.yml", emit: versions

    script:
    """
    bedtools intersect \\
	        -a ${vcf} \\
			-b ${intersect_bed} \\
			-u -header > ${group}.intersected.vcf

    ${bedtool_intersect_version(task)}
    """

    stub:
    """
    touch "${group}.intersected.vcf"
    ${bedtool_intersect_version(task)}
    """
}
def bedtool_intersect_version(task) {
	"""
	cat <<-END_VERSIONS > ${task.process}_versions.yml
	${task.process}:
	    bedtools: \$(echo \$(bedtools --version 2>&1) | sed -e "s/^.*bedtools v//" )
	END_VERSIONS
	"""
}
process bgzip_tabix {
	cpus 2
    publishDir "${params.outdir}/${params.subdir}/vcf", mode: 'copy', overwrite: true, pattern: '*.vcf.gz'
	tag "$group"
	memory '10 GB'
	time '1h'

    container "${params.container_perl}"
    
	input:
	    tuple val(group), path(vcf) // is ids supposed to be tuple?

	output:
	    tuple val(group), path("${group}.intersected.vcf.gz"), path("${group}.intersected.vcf.gz.tbi"), emit: vcf_tbi
	    path "*versions.yml", emit: versions

    script:
    """
    bgzip -c ${vcf} > "${group}.intersected.vcf.gz"
    tabix -p vcf ${group}.intersected.vcf.gz

    ${bgzip_tabix_version(task)}
    """

    stub:
    """
    touch "${group}.intersected.vcf.gz"
    touch "${group}.intersected.vcf.gz.tbi"
    ${bgzip_tabix_version(task)}
    """
}
def bgzip_tabix_version(task) {
	"""
	cat <<-END_VERSIONS > ${task.process}_versions.yml
	${task.process}:
	    bgzip: \$(echo \$(bgzip --version 2>&1) | sed 's/^.*(htslib) // ; s/ Copyright.*//')
	    tabix: \$(echo \$(tabix --version 2>&1) | sed 's/^.*(htslib) // ; s/ Copyright.*//')
	END_VERSIONS
	"""
}
