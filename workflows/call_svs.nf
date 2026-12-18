include { MELT } from './melt.nf'
include { vcfHasVariants } from './util.nf'

workflow CALL_SVS {
    take:
    ch_bam_bai                 // [group, id, bam, bai]
    ch_sample_meta             // [group, id, meta]
    ch_gatk_ref_by_sample      // [group, id, gatk_ref]
    ch_gatk_ref                // [group, id, ref_part, refpart_path]
    ch_snv_vcf_tbi_intersected  // [group, vcf, tbi]
    ch_qc_mean_depth           // [group, id, mean_depth]
    ch_qc_ins_size             // [group, id, ins_size]
    val_analysis_type
    val_analysis_mode
    val_run_melt

    main:
    ch_versions = channel.empty()
    ch_vcf_for_annotation = channel.empty()
    ch_vcf_without_variants = channel.empty()
    ch_loqusdb_sv = channel.empty()
    ch_cnvkit_cns_cnr = channel.empty()

    // Attach the selected GATK-CNV reference config before collecting read counts.
    // gatk_ref.intervals is used by CollectReadCounts and gatk_ref.ploidy_model
    // is carried forward to DetermineGermlineContigPloidy.
    ch_gatk_coverage_input = ch_sample_meta
        .join(ch_gatk_ref_by_sample, by: [0, 1])
        .join(ch_bam_bai, by: [0, 1])

    gatk_coverage(ch_gatk_coverage_input)
    ch_gatk_coverage = gatk_coverage.out.coverage_tsv
    gatk_call_ploidy(ch_gatk_coverage)
    ch_gatk_ploidy = gatk_call_ploidy.out.call_ploidy

    // Run GermlineCNVCaller once per selected model shard.
    // ch_gatk_ref has already paired each sample with shards via platform/sex.
    ch_gatk_call_cnv_input = ch_gatk_coverage
        .join(ch_gatk_ploidy, by: [0, 1])
        .map { group, id, meta, gatk_ref, tsv, _meta, _gatk_ref, ploidy ->
            tuple(group, id, meta, gatk_ref, tsv, ploidy)
        }
        .combine(ch_gatk_ref, by: [0, 1])

    gatk_call_cnv(ch_gatk_call_cnv_input)

    // Recombine all shard calls for one sample, add the matching ploidy calls
    // and model shard paths, then postprocess them into the final GATK CNV VCFs.
    ch_gatk_postprocess_input = gatk_call_cnv.out.gatk_calls
        .groupTuple(by: [0, 1])
        .join(ch_gatk_ploidy.map { group, id, meta, gatk_ref, ploidy ->
            tuple(group, id, ploidy)
        }, by: [0, 1])
        .join(ch_gatk_ref.groupTuple(by: [0, 1]), by: [0, 1])
        .map { group, id, i, tar, ploidy, shard_no, shard ->
            tuple(group, id, i, tar, ploidy, shard_no, shard)
        }

    postprocessgatk(ch_gatk_postprocess_input)
    filter_merge_gatk(postprocessgatk.out.called_gatk)
    ch_filtered_merged_gatk_calls = filter_merge_gatk.out.merged_filtered_vcf

    ch_versions = ch_versions.mix(gatk_call_cnv.out.versions.first())
    ch_versions = ch_versions.mix(gatk_coverage.out.versions.first())
    ch_versions = ch_versions.mix(gatk_call_ploidy.out.versions.first())
    ch_versions = ch_versions.mix(postprocessgatk.out.versions.first())

    ch_manta_out = channel.empty()
    if (val_analysis_type == "wgs") {
        manta(ch_bam_bai)
        ch_manta_out = ch_manta_out.mix(manta.out.vcf)
        tiddit(ch_bam_bai)
        svdb_merge(
            ch_manta_out.groupTuple(),
            tiddit.out.vcf.groupTuple(),
            ch_filtered_merged_gatk_calls.groupTuple(),
            val_analysis_mode
        )
        ch_vcf_for_annotation = svdb_merge.out.merged_bndless_vcf
        ch_loqusdb_sv = ch_loqusdb_sv.mix(svdb_merge.out.merged_vcf)

        ch_versions = ch_versions.mix(manta.out.versions.first())
        ch_versions = ch_versions.mix(tiddit.out.versions.first())
        ch_versions = ch_versions.mix(svdb_merge.out.versions.first())
    }

    // Panel VCF postprocessing consumes the intersected MELT VCF.
    ch_melt_intersect_vcf = channel.empty()
    if (val_run_melt) {
        MELT(
            ch_bam_bai,
            ch_qc_mean_depth,
            ch_qc_ins_size,
            channel.value(file(params.genome_file)),
            channel.value(file("${params.genome_file}.fai")),
            channel.value(file(params.mei_list)),
            channel.value(file(params.meltheader)),
            channel.value(file(params.intersect_bed))
        )
        ch_melt_intersect_vcf = ch_melt_intersect_vcf.mix(MELT.out.vcf_intersected)
        ch_versions = ch_versions.mix(MELT.out.versions)
    }

    if (val_analysis_type == "panel") {
        ch_panel_merge = channel.empty()
        manta_panel(ch_bam_bai)
        ch_manta_out = ch_manta_out.mix(manta_panel.out.vcf)

        ch_cnvkit_panel_in = ch_bam_bai
            .combine(
                ch_snv_vcf_tbi_intersected
                    .map { group, vcf, _tbi -> [ group, vcf ] },
                by: 0
            )
            .join(ch_qc_mean_depth, by: [0, 1])

        cnvkit_panel(ch_cnvkit_panel_in)
        ch_cnvkit_out = cnvkit_panel.out.cnvkit_calls
        ch_cnvkit_cns_cnr = ch_cnvkit_cns_cnr.mix(cnvkit_panel.out.cns_cnr)

        ch_panel_merge = ch_panel_merge
            .mix(
                ch_cnvkit_out,
                ch_manta_out,
                ch_filtered_merged_gatk_calls
            )
            .groupTuple()

        svdb_merge_panel(ch_panel_merge)

        ch_loqusdb_sv = ch_loqusdb_sv.mix(svdb_merge_panel.out.loqusdb_vcf)

        postprocess_merged_panel_sv_vcf(svdb_merge_panel.out.merged_vcf, ch_melt_intersect_vcf)

        ch_panel_svs_check = postprocess_merged_panel_sv_vcf.out.merged_postprocessed_vcf.map { item ->
            def group = item[0]
            def id = item[1]
            def merged_vcf = item[2]

            def has_sv = true // to allow for stub

            if (merged_vcf.exists() && merged_vcf.size() > 0) {
                has_sv = vcfHasVariants(merged_vcf)
            }

            tuple(group, id, merged_vcf, has_sv)
        }

        ch_vcf_for_annotation = ch_panel_svs_check
            .filter { _group, _id, _merged_vcf, has_sv -> has_sv }
            .map { group, id, merged_vcf, _has_sv -> tuple(group, id, merged_vcf) }

        ch_vcf_without_variants = ch_panel_svs_check
            .filter { _group, _id, _merged_vcf, has_sv -> !has_sv }
            .map { group, _id, merged_vcf, _has_sv -> tuple(group, "proband", merged_vcf) } // Panels use the proband scoring label.

        ch_versions = ch_versions.mix(manta_panel.out.versions.first())
        ch_versions = ch_versions.mix(cnvkit_panel.out.versions.first())
        ch_versions = ch_versions.mix(svdb_merge_panel.out.versions.first())
        ch_versions = ch_versions.mix(postprocess_merged_panel_sv_vcf.out.versions.first())
    }

    emit:
    vcf_for_annotation   = ch_vcf_for_annotation    // [group, id, vcf]
    vcf_without_variants = ch_vcf_without_variants  // [group, type, vcf]
    loqusdb_vcf          = ch_loqusdb_sv            // [group, vcf]
    cnvkit_cns_cnr       = ch_cnvkit_cns_cnr        // [group, id, cns, cnr]
    versions             = ch_versions
}


process gatk_coverage {
	cpus 2
	memory '50GB'
	time '2h'
	container  "${params.container_gatk}"
	tag "$id"
	input:
		tuple val(group), val(id), val(meta), val(gatk_ref), path(bam), path(bai)

	output:
		tuple val(group), val(id), val(meta), val(gatk_ref), path("${id}.tsv"), emit: coverage_tsv
		path "*versions.yml", emit: versions


	when:
		params.gatkcnv

	script:
		"""
		export THEANO_FLAGS="base_compiledir=."
		export MKL_NUM_THREADS=${task.cpus}
		export OMP_NUM_THREADS=${task.cpus}
		set +u
		source activate gatk
		gatk --java-options "-Xmx20g" CollectReadCounts \\
			-L ${gatk_ref.intervals} \\
			-R $params.genome_file \\
			-imr OVERLAPPING_ONLY \\
			-I $bam \\
			--format TSV -O ${id}.tsv

		${gatk_coverage_version(task)}
		"""

	stub:
		"""
		export THEANO_FLAGS="base_compiledir=."
		export MKL_NUM_THREADS=${task.cpus}
		export OMP_NUM_THREADS=${task.cpus}
		set +u
		source activate gatk
		touch "${id}.tsv"

		${gatk_coverage_version(task)}
		"""
}
def gatk_coverage_version(task) {
	"""
	cat <<-END_VERSIONS > ${task.process}_versions.yml
	${task.process}:
	    gatk: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$// ; s/-SNAPSHOT//')
	END_VERSIONS
	"""
}

process gatk_call_ploidy {
	cpus 10
	memory '50GB'
	time '2h'
	container  "${params.container_gatk}"
	tag "$id"

	input:
		tuple val(group), val(id), val(meta), val(gatk_ref), path(coverage_tsv)

	output:
		tuple val(group), val(id), val(meta), val(gatk_ref), path("ploidy.tar"), emit: call_ploidy
		path "*versions.yml", emit: versions

	script:
		"""
		export THEANO_FLAGS="base_compiledir=."
		export MKL_NUM_THREADS=${task.cpus}
		export OMP_NUM_THREADS=${task.cpus}
		set +u
		source activate gatk
		gatk --java-options "-Xmx20g" DetermineGermlineContigPloidy \\
			--model ${gatk_ref.ploidy_model} \\
			-I ${coverage_tsv} \\
			-O ploidy/ \\
			--output-prefix ${group}
		tar -cvf ploidy.tar ploidy/

		${gatk_call_ploidy_version(task)}
		"""

	stub:
		"""
		export THEANO_FLAGS="base_compiledir=."
		export MKL_NUM_THREADS=${task.cpus}
		export OMP_NUM_THREADS=${task.cpus}
		set +u
		source activate gatk
		touch "ploidy.tar"

		${gatk_call_ploidy_version(task)}
		"""
}
def gatk_call_ploidy_version(task) {
	"""
	cat <<-END_VERSIONS > ${task.process}_versions.yml
	${task.process}:
	    gatk: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$// ; s/-SNAPSHOT//')
	END_VERSIONS
	"""
}

process gatk_call_cnv {
	cpus 8
	memory '50GB'
	time '3h'
	container  "${params.container_gatk}"
	tag "$id"

	input:
		tuple val(group), val(id), val(meta), val(gatk_ref), path(tsv), path(ploidy), val(ref_part), path(refpart_folder)


	output:
		tuple val(group), val(id), val(ref_part), path("${group}_${ref_part}.tar"), emit: gatk_calls
		path "*versions.yml", emit: versions

	script:
		"""
		export THEANO_FLAGS="base_compiledir=."
		set +u
		source activate gatk
		export HOME=/local/scratch
		export MKL_NUM_THREADS=${task.cpus}
		export OMP_NUM_THREADS=${task.cpus}
		tar -xvf ploidy.tar
		mkdir ${group}_${ref_part}
		gatk --java-options "-Xmx25g" GermlineCNVCaller \\
			--run-mode CASE \\
			-I $tsv \\
			--contig-ploidy-calls ploidy/${group}-calls/ \\
			--model ${refpart_folder} \\
			--output ${group}_${ref_part}/ \\
			--output-prefix ${group}_${ref_part}
		tar -cvf ${group}_${ref_part}.tar ${group}_${ref_part}/

		${gatk_call_cnv_version(task)}
		"""

	stub:
		"""
		export THEANO_FLAGS="base_compiledir=."
		set +u
		source activate gatk
		export HOME=/local/scratch
		export MKL_NUM_THREADS=${task.cpus}
		export OMP_NUM_THREADS=${task.cpus}
		source activate gatk
		touch "${group}_${ref_part}.tar"

		${gatk_call_cnv_version(task)}
		"""
}
def gatk_call_cnv_version(task) {
	"""
	cat <<-END_VERSIONS > ${task.process}_versions.yml
	${task.process}:
	    gatk: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$// ; s/-SNAPSHOT//')
	END_VERSIONS
	"""
}

process postprocessgatk {
	cpus 5
	memory '50GB'
	time '3h'
	container  "${params.container_gatk}"
	publishDir "${params.outdir}/${params.subdir}/sv_vcf/", mode: 'copy', overwrite: true, pattern: '*.vcf.gz'
	tag "$id"

	input:

		tuple val(group), val(id), val(i), path(tar), path(ploidy), val(shard_no), val(shard)

	output:
		tuple val(group), val(id), path("genotyped-intervals-${group}-vs-cohort30.vcf.gz"), path("genotyped-segments-${group}-vs-cohort30.vcf.gz"), path("denoised-${group}-vs-cohort30.vcf.gz"), emit: called_gatk
		path "*versions.yml", emit: versions


	script:
		def modelshards = shard.join(' --model-shard-path ') // join each reference shard
		def caseshards = []
		// TODO: put into func
		// // join each shard(n) that's been called
		i.each { shard_name ->
			def shard_path = group + '_' + shard_name + '/' + group + '_' + shard_name + '-calls'
			caseshards << shard_path
		}
		caseshards = caseshards.join( ' --calls-shard-path ')
		version_str = postprocessgatk_version(task)
		"""
		export THEANO_FLAGS="base_compiledir=."

		for model in ${tar}; do
			tar -xvf \$model
		done

		tar -xvf ${ploidy}

		set +u
		source activate gatk
		export MKL_NUM_THREADS=${task.cpus}
		export OMP_NUM_THREADS=${task.cpus}

		gatk --java-options "-Xmx25g" PostprocessGermlineCNVCalls \\
			--allosomal-contig X --allosomal-contig Y \\
			--contig-ploidy-calls ploidy/${group}-calls/ \\
			--sample-index 0 \\
			--output-genotyped-intervals genotyped-intervals-${group}-vs-cohort30.vcf.gz \\
			--output-genotyped-segments genotyped-segments-${group}-vs-cohort30.vcf.gz \\
			--output-denoised-copy-ratios denoised-${group}-vs-cohort30.vcf.gz \\
			--sequence-dictionary ${params.GENOMEDICT} \\
			--calls-shard-path ${caseshards} \\
			--model-shard-path ${modelshards}

		echo "${version_str}" > "${task.process}_versions.yml"
		"""

	stub:
		def modelshards = shard.join(' --model-shard-path ') // join each reference shard
		def caseshards = []
		// TODO: lsp complains about indexing var
		// // join each shard(n) that's been called
		i.each { shard_name ->
			def shard_path = group + '_' + shard_name + '/' + group + '_' + shard_name + '-calls'
			caseshards << shard_path
		}
		caseshards = caseshards.join( ' --calls-shard-path ')
		version_str = postprocessgatk_version(task)
		"""
		export THEANO_FLAGS="base_compiledir=."
		set +u
		source activate gatk
		export MKL_NUM_THREADS=${task.cpus}
		export OMP_NUM_THREADS=${task.cpus}
		source activate gatk
		touch "genotyped-intervals-${group}-vs-cohort30.vcf.gz"
		touch "genotyped-segments-${group}-vs-cohort30.vcf.gz"
		touch "denoised-${group}-vs-cohort30.vcf.gz"

		echo "${modelshards}"
		echo "${caseshards}"

		echo "${version_str}" > "${task.process}_versions.yml"
		"""
}
def postprocessgatk_version(task) {
	// TODO: Reconcile this version stub with others.
	"""${task.process}:
	    gatk: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$// ; s/-SNAPSHOT//')"""
}


process filter_merge_gatk {
	cpus 2
	tag "$group"
	time '2h'
	memory '1 GB'
	publishDir "${params.outdir}/${params.subdir}/sv_vcf", mode: 'copy', overwrite: true

	input:
		tuple val(group), val(id), path(gentotyped_intervals), path(genotyped_segments), path(denoised_copy_ration)

	output:
		tuple val(group), val(id), path("${id}.gatk.filtered.merged.vcf"), emit: merged_filtered_vcf

	script:
		"""
		filter_gatk.pl $genotyped_segments > ${id}.gatk.filtered.vcf
		mergeGATK.pl ${id}.gatk.filtered.vcf > ${id}.gatk.filtered.merged.vcf
		"""

	stub:
		"""
		touch "${id}.gatk.filtered.merged.vcf"
		"""
}


process manta {
	cpus  56
	publishDir "${params.outdir}/${params.subdir}/sv_vcf/", mode: 'copy', overwrite: true, pattern: '*.vcf.gz'
	tag "$id"
	time '15h'
	memory '150 GB'
	input:
		tuple val(group), val(id), path(bam), path(bai)

	output:
		tuple val(group), val(id), path("${id}.manta.vcf.gz"), emit: vcf
		path "*versions.yml", emit: versions

	script:
		bams = bam.join('--bam ')

		"""
		configManta.py --bam $bams --reference ${params.genome_file} --runDir .
		python runWorkflow.py -m local -j ${task.cpus}
		mv results/variants/diploidSV.vcf.gz ${id}.manta.vcf.gz
		mv results/variants/diploidSV.vcf.gz.tbi ${id}.manta.vcf.gz.tbi

		${manta_version(task)}
		"""

	stub:
		"""
		touch "${id}.manta.vcf.gz"
		${manta_version(task)}
		"""
}
def manta_version(task) {
	"""
	cat <<-END_VERSIONS > ${task.process}_versions.yml
	${task.process}:
	    manta: \$( configManta.py --version )
	END_VERSIONS
	"""
}

process manta_panel {
	cpus  20
	publishDir "${params.outdir}/${params.subdir}/sv_vcf/", mode: 'copy', overwrite: true, pattern: '*.vcf.gz'
	tag "$id"
	time '1h'
	memory '50 GB'


	input:
		tuple val(group), val(id), path(bam), path(bai)

	output:
		tuple val(group), val(id), path("${id}.manta.vcf.gz"), emit: vcf
		path "*versions.yml", emit: versions

	script:
		"""
		configManta.py --bam $bam --reference ${params.genome_file} --runDir . --exome --callRegions $params.bedgz --generateEvidenceBam
		python runWorkflow.py -m local -j ${task.cpus}
		mv results/variants/diploidSV.vcf.gz ${id}.manta.vcf.gz
		mv results/variants/diploidSV.vcf.gz.tbi ${id}.manta.vcf.gz.tbi

		${manta_panel_version(task)}
		"""

	stub:
		"""
		touch "${id}.manta.vcf.gz"
		${manta_panel_version(task)}
		"""
}
def manta_panel_version(task) {
	"""
	cat <<-END_VERSIONS > ${task.process}_versions.yml
	${task.process}:
	    manta: \$( configManta.py --version )
	END_VERSIONS
	"""
}


process cnvkit_panel {
	cpus  5
	container  "${params.container_cnvkit}"
	publishDir "${params.outdir}/${params.subdir}/sv_vcf/", mode: 'copy', overwrite: true, pattern: '*.vcf'
	publishDir "${params.outdir}/${params.subdir}/plots/", mode: 'copy', overwrite: true, pattern: '*.png'
	tag "$id"
	time '1h'
	memory '20 GB'
	input:
		tuple val(group), val(id), path(bam), path(bai), path(intersected_vcf), val(mean_depth)

	output:
		tuple val(group), val(id), path("${id}.cnvkit_filtered.vcf"), emit: cnvkit_calls
		tuple val(group), val(id), path("${id}.call.cns"), emit: unfiltered_cns
		tuple val(group), val(id), path("${id}.cns"), path("${id}.cnr"), emit: cns_cnr
		path "*versions.yml", emit: versions


	script:
		"""
		cnvkit.py batch $bam -r $params.cnvkit_reference -p 5 -d results/
		bam_base=\$(basename "$bam" .bam)
		mv results/\${bam_base}.cns ${id}.cns
		mv results/\${bam_base}.cnr ${id}.cnr
		cnvkit.py call ${id}.cns -v $intersected_vcf -o ${id}.call.cns
		filter_cnvkit.pl ${id}.call.cns $mean_depth > ${id}.filtered
		cnvkit.py export vcf ${id}.filtered -i "$id" > ${id}.cnvkit_filtered.vcf

		${cnvkit_panel_version(task)}
		"""

	stub:
		"""
		touch "${id}.cnvkit_filtered.vcf"
		touch "${id}.call.cns"
		touch "${id}.cns"
		touch "${id}.cnr"
		touch "${group}.genomic_overview.png"
		touch "${group}_oplot.INFO"

		${cnvkit_panel_version(task)}
		"""
}
def cnvkit_panel_version(task) {
	"""
	cat <<-END_VERSIONS > ${task.process}_versions.yml
	${task.process}:
	    cnvkit: \$(cnvkit.py version | sed -e 's/cnvkit v//g')
	END_VERSIONS
	"""
}


process svdb_merge_panel {
	container  "${params.container_svdb}"
	cpus 2
	cache 'deep'
	tag "$group"
	publishDir "${params.outdir}/${params.subdir}/sv_vcf/merged/", mode: 'copy', overwrite: true, pattern: '*.vcf'
	time '1h'
	memory '1 GB'
	input:
		tuple val(group), val(id), path(vcfs)

	output:
		tuple val(group), val(id), path("${group}.merged.vcf"), emit: merged_vcf
		tuple val(group), path("${group}.merged.vcf"), emit: loqusdb_vcf
		path "*versions.yml", emit: versions


	script:
		if (vcfs.size() > 1) {
			// for each sv-caller add idx, find vcf and find priority, add in priority order! //
			// index of vcfs added
			manta_idx = vcfs.findIndexOf{ vcf -> vcf =~ 'manta' }
			cnvkit_idx = vcfs.findIndexOf{ vcf -> vcf =~ 'cnvkit' }
			gatk_idx = vcfs.findIndexOf { vcf -> vcf =~ 'gatk' }

			// find vcfs //
			manta = manta_idx >= 0 ? vcfs[manta_idx].collect { vcf -> vcf + ':manta ' } : null
			cnvkit = cnvkit_idx >= 0 ? vcfs[cnvkit_idx].collect { vcf -> vcf + ':cnvkit ' } : null
			gatk = gatk_idx >= 0 ? vcfs[gatk_idx].collect { vcf -> vcf + ':gatk ' } : null
			tmp = manta + gatk + cnvkit
			tmp = tmp - null
			vcfs_svdb = tmp.join(' ')

			// find priorities //
			mantap = manta_idx >= 0 ? 'manta' : null
			gatkp = gatk_idx >= 0 ? 'gatk' : null
			cnvkitp = cnvkit_idx >= 0 ? 'cnvkit' : null
			tmpp = [mantap, gatkp, cnvkitp]
			tmpp = tmpp - null
			priority = tmpp.join(',')

			"""
			svdb \\
				--merge \\
				--vcf ${vcfs_svdb} \\
				--no_intra \\
				--pass_only \\
				--bnd_distance 2500 \\
				--overlap 0.7 \\
				--priority ${priority} \\
				--ins_distance 0 > ${group}.merged.tmp


			# copy callers out of INFO.tuple to INFO.SCOUT_CUSTOM
			add_callers_to_scout_custom.py \\
				--callers $priority \\
				--merged_vcf ${group}.merged.tmp > ${group}.merged.callers.tmp

			add_vcf_header_info_records.py \\
				--vcf ${group}.merged.callers.tmp \\
				--info SCOUT_CUSTOM . String "Custom annotations for scout" '' '' \\
				--output ${group}.merged.vcf

			${svdb_merge_panel_version(task)}
			"""
		}
		else {
			"""
			mv $vcfs ${group}.merged.vcf
			${svdb_merge_panel_version(task)}
			"""
		}

	stub:
		"""
		touch "${group}.merged.vcf"
		${svdb_merge_panel_version(task)}
		"""
}
def svdb_merge_panel_version(task) {
	"""
	cat <<-END_VERSIONS > ${task.process}_versions.yml
	${task.process}:
	    svdb: \$( echo \$(svdb) | head -1 | sed 's/usage: SVDB-\\([0-9]\\.[0-9]\\.[0-9]\\).*/\\1/' )
	END_VERSIONS
	"""
}

process postprocess_merged_panel_sv_vcf {
	cpus 2
	tag "$group"
	publishDir "${params.outdir}/${params.subdir}/sv_vcf/merged/", mode: 'copy', overwrite: true, pattern: '*.vcf'
	time '1h'
	memory '1 GB'


	input:
		tuple val(group), val(id), path(merged_vcf)
		tuple val(group2), val(id2), path(melt_vcf)

	output:
		tuple val(group), val(id), path("${group}.merged.bndless.genotypefix.melt.vcf"), emit: merged_postprocessed_vcf
		path "*versions.yml", emit: versions


	script:
		"""
		# Remove BNDs
		grep -v "BND" $merged_vcf > ${group}.merged.bndless.vcf

		# Any 0/0 GT -> 0/1, otherwise loqus will reject them.
		modify_cnv_genotypes_for_loqusdb.pl --merged_panel_sv_vcf ${group}.merged.bndless.vcf > ${group}.merged.bndless.genotypefix.vcf

		# Add MELT data to info vars:
		add_vcf_header_info_records.py \\
			--vcf ${group}.merged.bndless.genotypefix.vcf \\
			--info MELT_RANK . String "Evidence level 1-5, 5 - highest" '' '' \\
			--info MELT_QC . String "Quality of call" '' '' \\
			--output ${group}.merged.bndless.genotypefix.headers.vcf

		# Combine with MELT:
		vcf-concat  ${group}.merged.bndless.genotypefix.headers.vcf $melt_vcf | vcf-sort -c > ${group}.merged.bndless.genotypefix.melt.vcf
		${postprocess_merged_panel_sv_version(task)}
		"""

	stub:
		"""
		touch ${group}.merged.bndless.genotypefix.melt.vcf
		${postprocess_merged_panel_sv_version(task)}
		"""

}
def postprocess_merged_panel_sv_version(task) {
	"""
	cat <<-END_VERSIONS > ${task.process}_versions.yml
	${task.process}:
	    vcftools: \$(vcftools --version | cut -f 2 -d " " | tr -d "()")
	END_VERSIONS
	"""
}

process tiddit {
	cpus  2
	publishDir "${params.outdir}/${params.subdir}/sv_vcf/", mode: 'copy', overwrite: true, pattern: '*.vcf'
	time '10h'
	tag "$id"
	memory '15 GB'

	input:
		tuple val(group), val(id), path(bam), path(bai)

	output:
		tuple val(group), val(id), path("${id}.tiddit.filtered.vcf"), emit: vcf
		path "*versions.yml", emit: versions


	when:
		params.sv

	script:
		"""
		TIDDIT.py --sv -o ${id}.tiddit --bam $bam
		grep -E \"#|PASS\" ${id}.tiddit.vcf > ${id}.tiddit.filtered.vcf
		${tiddit_version(task)}
		"""

	stub:
		"""
		touch "${id}.tiddit.filtered.vcf"
		${tiddit_version(task)}
		"""
}
def tiddit_version(task) {
	"""
	cat <<-END_VERSIONS > ${task.process}_versions.yml
	${task.process}:
	    tiddit: \$(echo \$(TIDDIT.py 2>&1) | sed 's/^.*TIDDIT-//; s/ .*\$//')
	END_VERSIONS
	"""
}

process svdb_merge {
	cpus 2
	container  "${params.container_svdb}"
	tag "$group"
	publishDir "${params.outdir}/${params.subdir}/sv_vcf/merged/", mode: 'copy', overwrite: true, pattern: '*.vcf'
	time '2h'
	memory '1 GB'

	// TODO: make interface to this more general?
	//       e.g. tuple group, id, caller_name, calls
	input:
		tuple val(group), val(id), path(mantaV)
		tuple val(group2), val(id2), path(tidditV)
		tuple val(group3), val(id3), path(gatkV)
		val analysis_mode

	output:
		tuple val(group), val(id), path("${group}.merged.bndless.vcf"), emit: merged_bndless_vcf
		tuple val(group), path("${group}.merged.vcf"), emit: merged_vcf
		path "*versions.yml", emit: versions

	script:
		if (analysis_mode == "family") {
			def vcfs = []
			def manta = []
			def tiddit = []
			def gatk = []

			/*
			 Order in which VCFs are merged matters when the merged SV
			 is annotated with final position/length, which affects
			 artefact matching in loqusdb.

			 A possibly better way to sort here would be to sort the
			 file by familial-relation (e.g. always sort proband-mother-father)
			 this would ensure the same merge-order regardless of sample-id
			 */

			mantaV  = mantaV.collect  { vcf -> vcf.toString() }.sort()
			gatkV   = gatkV.collect   { vcf -> vcf.toString() }.sort()
			tidditV = tidditV.collect { vcf -> vcf.toString() }.sort()


			def vcf_idx = 1

			mantaV.each { _manta_vcf ->
				def tmp = mantaV[vcf_idx - 1] + ":manta" + "${vcf_idx}"
				def tmp1 = tidditV[vcf_idx - 1] + ":tiddit" + "${vcf_idx}"
				def tmp2 = gatkV[vcf_idx - 1] + ":gatk" + "${vcf_idx}"
				vcfs = vcfs + tmp + tmp1 + tmp2
				def mt = "manta" + "${vcf_idx}"
				def tt = "tiddit" + "${vcf_idx}"
				def ct = "gatk" + "${vcf_idx}"
				manta << mt
				tiddit << tt
				gatk << ct
				vcf_idx = vcf_idx + 1
			}

			prio = manta + tiddit + gatk
			prio = prio.join(',')
			vcfs = vcfs.join(' ')
			"""
			svdb \\
				--merge \\
				--vcf $vcfs \\
				--no_intra \\
				--pass_only \\
				--bnd_distance 2500 \\
				--overlap 0.7 \\
				--priority $prio \\
				--ins_distance 0 > ${group}.merged.vcf

			grep -v BND ${group}.merged.vcf > ${group}.merged.bndless.vcf

			${svdb_merge_version(task)}
			"""
		}

		else {
			tmp = mantaV.collect { vcf -> vcf + ':manta ' } + tidditV.collect { vcf -> vcf + ':tiddit ' } + gatkV.collect { vcf -> vcf + ':gatk ' }
			vcfs = tmp.join(' ')
			"""
			svdb \\
				--merge \\
				--vcf $vcfs \\
				--no_intra \\
				--pass_only \\
				--bnd_distance 2500 \\
				--overlap 0.7 \\
				--priority manta,tiddit,gatk \\
				--ins_distance 0 > ${group}.merged.vcf

			grep -v BND ${group}.merged.vcf > ${group}.merged.bndless.vcf

			${svdb_merge_version(task)}
			"""
		}

	stub:
		"""
		touch "${group}.merged.vcf"
		touch "${group}.merged.bndless.vcf"

		${svdb_merge_version(task)}
		"""
}
def svdb_merge_version(task) {
	"""
	cat <<-END_VERSIONS > ${task.process}_versions.yml
	${task.process}:
	    svdb: \$( echo \$(svdb) | head -1 | sed 's/usage: SVDB-\\([0-9]\\.[0-9]\\.[0-9]\\).*/\\1/' )
	END_VERSIONS
	"""
}
