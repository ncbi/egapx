#!/usr/bin/env nextflow
nextflow.enable.dsl=2
include { merge_params } from '../../utilities'

workflow long_read_align_report {
    take:
        gencoll_asn
        minimap_stats
        sra_metadata
        filtered_stats
        parameters  // Map : extra parameter and parameter update
    main:
        String long_read_align_report_params = merge_params('-tracking-server NONE -tracking-user Username -tracking-password Locator', parameters, 'long_read_align_report')
        run_long_read_align_report(gencoll_asn, minimap_stats, sra_metadata, filtered_stats, long_read_align_report_params)
    emit:
        align_report = run_long_read_align_report.out.align_report
}

process run_long_read_align_report {
    label 'single_cpu'
    label 'small_mem'
    input:
        path gencoll_asn
        path minimap_stats
        path sra_metadata
        path filtered_stats
        val parameters
    output:
        path "output/long_read_report.xml", emit: 'align_report'
    script:
    """
    mkdir -p output
    # adding logic to filter out relevant rows from sra_metadata.dat, and using that for the manifest
    grep "^#" -v ${sra_metadata} > sra_metadata_filtered.dat || true
    cat ${minimap_stats} > rm_me.minimap_stats_file
    grep "^#" -v ${minimap_stats} | cut -f 2 | grep -F -f - ${sra_metadata} >> sra_metadata_filtered.dat || true
    echo "sra_metadata_filtered.dat" > sra_metadata.mft
    echo "${minimap_stats.join('\n')}" > minimap_stats.mft
    echo "${filtered_stats.join('\n')}" > filtered_stats.mft
    # long_read_align_report does not need -nogenbank parameter, nor does it support it.
    long_read_align_report -filtered-stats-manifest filtered_stats.mft  $parameters \
        -gencoll-asn $gencoll_asn  -minimap-stats-manifest minimap_stats.mft  -output output/long_read_report.xml  -sra-metadata-manifest sra_metadata.mft
    """
    stub:
    """
    mkdir -p output
    touch output/long_read_report.xml
    """
}
