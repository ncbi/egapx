#!/usr/bin/env nextflow
nextflow.enable.dsl=2

include { merge_params } from '../../utilities'


workflow bam2asn {
    take:
        ch_bam          // asn: tuple(run, regionBAM) ; bam: tuple(region, mergedBAM)
        strandedness    // path: file with strandedness info for assemblies in BAM files
        genome          // path: genome in either FASTA or ASN format
        parameters      // Map: extra parameter and parameter update
    main:
        // read_tag=true: each BAM already holds all runs (ZR-tagged), convert once
        // per region, no ASN merge. Otherwise per-run -run-id + merge ASN vols.
        def read_tag = parameters.get('read_tag', false)
        conv_param = "-filter 'pct_identity_gap >= 85' -ofmt seq-align-compressed -collapse-identical -no-scores -ifmt bam"
        convert(ch_bam, strandedness, genome, merge_params(conv_param, parameters, 'sam2asn'), read_tag)

        def out_align
        def out_keylist
        if (read_tag) {
            out_align = convert.out.align.map { region, vol -> vol }
            out_keylist = convert.out.keylist.map { region, kl -> kl }
        } else {
            // Bin boundaries are identical across runs, so group each run's vols by
            // region and merge them into ONE sorted vol per region.
            def align_by_region = convert.out.align.groupTuple()    // tuple(region, [vols])
            def keys_by_region  = convert.out.keylist.groupTuple()  // tuple(region, [keylists])
            merge_region_vols(align_by_region.join(keys_by_region))
            out_align = merge_region_vols.out.align
            out_keylist = merge_region_vols.out.keylist
        }
    emit:
        align = out_align
        keylist = out_keylist
}


process convert {
    label 'long_job'
    label 'large_disk'
    label 'multi_node_single_cpu'
    label 'small_mem'
    input:
        tuple val(run), path(in_bam)
        path strandedness
        path genome, stageAs: 'genome/*'
        val  conv_param
        val  tag_mode
    output:
        tuple val(region), path("${prefix}.align.asnb.gz"), emit: 'align', optional: true
        tuple val(region), path("${prefix}.align_counts.txt"), emit: 'keylist', optional: true
    script:
        // region groups the same bin across runs (bin boundaries are identical).
        // asn path prefixes vols with the run (bins share binN names across runs);
        // tag path bams are named <assembly>-binN.bam, so use baseName (strip only
        // .bam) to keep the assembly dots and avoid simpleName collapsing them.
        region = tag_mode ? in_bam.baseName : in_bam.simpleName
        prefix = tag_mode ? in_bam.baseName : ("${run}-" + in_bam.name.replaceAll(/\.bam$/, ''))
        run_id_arg = tag_mode ? "" : "-run-id '${run}'"
        min_file_size = 100000
    """
    samtools=`which samtools`
    if [ `stat -L -c%s $in_bam` -lt $min_file_size ] && [ `\$samtools view -c $in_bam` -eq 0 ]; then
        exit 0
    fi
    mkdir -p tmp/sam
    if [[ -n \${TMPDIR-} ]]; then
        mkdir -p \${TMPDIR} || true
    fi
    if [[ -n \${TEMP-} ]]; then
        mkdir -p \${TEMP} || true
    fi

    lds2_indexer -source genome/ -db tmp/LDS2
    sam2asn $conv_param ${run_id_arg} -reads-local-by-default -refs-local-by-default -nogenbank -lds2 tmp/LDS2 -tmp-dir tmp/sam -align-counts "${prefix}.align_counts.txt" -o "${prefix}.align.asnb.gz" -strandedness $strandedness -input $in_bam -samtools-path \$samtools
    rm -rf
    """

    stub:
        region = tag_mode ? in_bam.baseName : in_bam.simpleName
        prefix = tag_mode ? in_bam.baseName : ("${run}-" + in_bam.name.replaceAll(/\.bam$/, ''))
    """
    touch ${prefix}.align_counts.txt
    touch ${prefix}.align.asnb.gz
    """
}


process merge_region_vols {
    label 'long_job'
    label 'large_disk'
    label 'multi_node_single_cpu'
    label 'small_mem'
    input:
        tuple val(region), path(vols), path(keylists)
    output:
        path "${region}.align.asnb.gz", emit: 'align', optional: true
        path "${region}.align_counts.txt", emit: 'keylist', optional: true
    script:
    """
    set -euo pipefail
    mkdir -p astmp

    # One sorted vol for this region: merge every run's already-sorted vol.
    ls *.align.asnb.gz > vols.mft
    align_sort -input-manifest vols.mft -compression gzip -ifmt seq-align -ofmt seq-align \\
        -k 'subject, subject_start, subject_end, subject_strand' -tmp ./astmp -o ${region}.align.out
    gzip -n -c ${region}.align.out > ${region}.align.asnb.gz
    rm -f ${region}.align.out

    # Combined keylist: point every scaffold at the merged vol, union ranges,
    # sum counts; aggregate run: lines. (rnaseq_collapse ignores run: lines.)
    awk -v vol="${region}.align.asnb.gz" '
        BEGIN { FS = OFS = "\\t" }
        /^run:/ { rc[\$1] += \$3; next }
        {
            key = \$1
            if (match(key, /:[0-9]+-[0-9]+\$/)) {
                scaf = substr(key, 1, RSTART - 1)
                split(substr(key, RSTART + 1), ft, "-"); f = ft[1] + 0; t = ft[2] + 0
            } else { scaf = key; f = 0; t = 0 }
            if (!(scaf in seen) || f < from[scaf]) from[scaf] = f
            if (!(scaf in seen) || t > to[scaf])   to[scaf] = t
            cnt[scaf] += \$3; seen[scaf] = 1
        }
        END {
            for (s in seen) print s ":" from[s] "-" to[s], vol, cnt[s]
            for (k in rc)   print k, vol, rc[k]
        }
    ' *.align_counts.txt > combined_counts.tmp
    mv combined_counts.tmp ${region}.align_counts.txt
    """

    stub:
    """
    touch ${region}.align.asnb.gz
    touch ${region}.align_counts.txt
    """
}
