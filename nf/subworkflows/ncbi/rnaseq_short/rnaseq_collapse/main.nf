#!/usr/bin/env nextflow
nextflow.enable.dsl=2

include { merge_params } from '../../utilities'


workflow rnaseq_collapse {
    take:
        genome            // path: file of genomic sequences, FASTA or ASN
        scaffold_list     // path: file with list of scaffolds
        alignments        // value channel path: align files
        sra_metadata_list // path: file with sra metadata
        stranded_runs     // path: list of runs classified as stranded (may be empty)
        unstranded_runs   // path: list of runs classified as unstranded (may be empty)
        max_jobs          // val: max number of jobs
        parameters        // Map: extra parameter and parameter update
    main:
        String create_jobs_params =  merge_params("-alignments-per-job 50000 -min-range 100000", parameters, 'rnaseq_collapse_create_jobs')
        String rnaseq_collapse_params = merge_params("-backlog 1 -max-jobs 1 -support-non-sra", parameters, 'rnaseq_collapse')
        String gpx_make_outputs_params =  merge_params("-default-output-name align -slices-for affinity -sort-by job-id -unzip align", parameters, 'gpx_make_outputs')

        // Suspect runs (failed strandedness QA) must not contribute to the
        // annotation: restrict the metadata to valid runs so the collapse
        // skips their alignments, matching GPIPE behavior where such runs
        // are kept out of all downstream processing.
        def valid_metadata = filter_valid_run_metadata(sra_metadata_list, stranded_runs, unstranded_runs).first()

        def (jobs, lines_per_file) = generate_jobs(genome, scaffold_list, max_jobs, create_jobs_params)
        def collected = run_rnaseq_collapse(genome, scaffold_list, alignments, valid_metadata, jobs.flatten(), lines_per_file, rnaseq_collapse_params) | collect
        run_gpx_make_outputs(collected, gpx_make_outputs_params)
    emit:
        alignments = run_gpx_make_outputs.out.alignments
        alignment_slices = run_gpx_make_outputs.out.alignment_slices
        exons = run_gpx_make_outputs.out.exons
        exons_slices = run_gpx_make_outputs.out.exons_slices
}


// Restrict SRA metadata to runs that passed strandedness QA (listed as
// stranded or unstranded). rnaseq_collapse skips alignments whose run is
// absent from its metadata, so suspect runs are excluded from the annotation.
process filter_valid_run_metadata {
    label 'single_cpu'
    label 'small_mem'
    input:
        path metadata
        path stranded_runs
        path unstranded_runs
    output:
        path "valid_sra_metadata.dat"
    script:
    """
    # Either run list may be absent when no run falls in that class.
    cat ${stranded_runs} ${unstranded_runs} /dev/null > valid_runs.list
    awk -F'\\t' 'FNR==NR { valid[\$1]=1; next } /^#/ { print; next } (\$1 in valid)' \\
        valid_runs.list ${metadata} > valid_sra_metadata.dat
    if ! grep -qv '^#' valid_sra_metadata.dat; then
        echo "ERROR: No RNA-seq runs passed strandedness QA (all runs are suspect or have too few alignments); cannot proceed with RNA-seq evidence" >&2
        exit 1
    fi
    """

    stub:
    """
    touch valid_sra_metadata.dat
    """
}


process generate_jobs {
    label 'single_cpu'
    label 'small_mem'
    input:
        path genome, stageAs: 'genome/*'
        path scaffold_list
        val  njobs
        val  params
    output:
        path "job.*"
        env 'lines_per_file'
    script:
    """
    echo "${scaffold_list.join('\n')}" > scaffold_list.mft
    
    # make the local LDS of the genomic sequences
    lds2_indexer -source ./genome -db ./genome_lds  

    rnaseq_collapse_create_jobs $params -nogenbank -lds2 ./genome_lds -scaffold-list scaffold_list.mft > jobs
    total_lines=\$(wc -l <jobs)
    (( lines_per_file = (total_lines + ${njobs} - 1) / ${njobs} ))
    export lines_per_file
    split -l\$lines_per_file jobs job. -da 3
    """

    stub:
    """
    for i in {1..$njobs}; do
        echo "<job query =\\\"lcl|SOME_GENOME_ID:\${i}-\${i}\\\"></job>" >> jobs
    done
    split -l1 jobs job. -da 3
    lines_per_file=1
    export lines_per_file
    """
}


process run_rnaseq_collapse {
    label 'multi_node'
    label 'med_mem'
    input:
        path genome, stageAs: 'genome/*'
        path scaffold_list
        path in_align
        path sra_metadata_list
        path job
        val  lines_per_file
        val  params
    output:
        path "output/*"
    script:
    """
    echo "${scaffold_list.join('\n')}" > scaffold_list.mft
    echo "${in_align.join('\n')}" > align.mft
    echo "${sra_metadata_list.join('\n')}" > metadata.mft

    # HACK: derive start_job_id from job file extension
    filename=\$(basename -- "$job")
    extension="\${filename##*.}"
    # NB: for successful gather phase all job id should be unique,
    # so we must supply start_job_id.
    (( start_job_id = ((10#\$extension) * $lines_per_file) + 1 ))

    mkdir -p tmp
    # make the local LDS of the genomic sequences
    lds2_indexer -source ./genome -db tmp/genome_lds  
  
    mkdir -p tmp/interim
    rnaseq_collapse $params -O tmp/interim -nogenbank -lds2 tmp/genome_lds -sorted-vols align.mft -scaffold-list scaffold_list.mft -sra-metadata-manifest metadata.mft -start-job-id \$start_job_id -input-jobs $job -workers ${task.ext.threads}

    mkdir -p output
    cat tmp/interim/* > output/rnaseq_collapse.${task.index}.gpx-job.asnb
    rm -rf tmp
    """
    
    stub:
    """
    mkdir -p output
    touch output/rnaseq_collapse.${task.index}.gpx-job.asnb
    """

}


process run_gpx_make_outputs {
    label 'single_cpu'
    label 'small_mem'
    input:
        path files, stageAs: 'input/*'
        val  params
    output:
        path "output/align.*.out", emit: 'alignments'
        path "output/align.*.out.slices", emit: 'alignment_slices'
        path "output/exon.*.out.gz", emit: 'exons'
        path "output/exon.*.out.gz.slices", emit: 'exons_slices'
    script:
    """
    mkdir -p output
    gpx_make_outputs $params -input-path input -output output/@.#.out -output-manifest output/@.mft -slices-manifest output/@_slices.mft -num-partitions 1
    """

    stub:
    """
    mkdir -p output
    echo ${files}
    for i in {1..10}; do
        touch output/align.\$i.out
        touch output/align.\$i.out.slices
        touch output/exon.\$i.out.gz
        touch output/exon.\$i.out.gz.slices
    done

    """
}
