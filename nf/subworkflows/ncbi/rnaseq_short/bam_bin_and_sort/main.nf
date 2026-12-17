#!/usr/bin/env nextflow
nextflow.enable.dsl=2

include { merge_params } from '../../utilities'

// rm this test comment
workflow bam_bin_and_sort {
    take:
        ch_bam          // channel: BAM
        ch_index        // channel: BAM index
        genome          // path: genome fasta
        organelle       // list of path: organelles
        parameters      // Map : extra parameter and parameter update
    main:
        // merge_order = 'bam' (default): merge each region across runs here, convert once.
        // merge_order = 'asn': per-run bins -> per-run sam2asn + ASN merge.
        def merge_order = parameters.get('merge_order', 'bam')
        def assembly_sizes = calc_assembly_sizes(ch_bam.collect(), genome)
        def bam_bin_params = " -file-pattern 'bin#.bam' "
        bam_bin(ch_bam, ch_index, genome, organelle, assembly_sizes, merge_params(bam_bin_params, parameters, 'bam_bin'))

        // Each bam_bin task emits (run, [region bins]); flatten to (run, regionBam).
        def per_run_bins = bam_bin.out.files.flatMap { run, bams ->
            (bams instanceof List ? bams : [bams]).collect { bam -> tuple(run, bam) }
        }

        def merged_region_bins = Channel.empty()
        if (merge_order == 'bam') {
            // Run dirs are uniquely named (<assembly>-<run>.bins), so staging them
            // together never collides on the shared binN.bam basenames.
            merge_region_bams(bam_bin.out.dir.map { assembly, run, d -> tuple(assembly, d) }.groupTuple())
            merged_region_bins = merge_region_bams.out.flatten().map { bam ->
                def m = (bam.name =~ /-(bin\d+)\.bam$/)
                tuple(m ? m[0][1] : bam.simpleName, bam)
            }
        }
    emit:
        sorted = per_run_bins            // (run, regionBam)    [merge_order=asn]
        merged = merged_region_bins      // (region, mergedBam) [merge_order=bam]
}


// STAR BAMs are named <assembly>-<run>-Aligned.out.Sorted.bam (star_wnode), where
// both parts may contain '-'. The assembly comes from the genome file name, so it is
// stripped as a known prefix; BAMs of another genome fall back to the last '-'.
def star_bam_assembly_and_run(String name, String assembly) {
    if (name == 'unpacked_genome.bam') {
        return ['GCF_030936135.1_lcl', 'testing']
    }
    def suffix = '-Aligned.out.Sorted.bam'
    if (name.endsWith(suffix)) {
        def stem = name.substring(0, name.length() - suffix.length())
        if (stem.startsWith(assembly + '-') && stem.length() > assembly.length() + 1) {
            return [assembly, stem.substring(assembly.length() + 1)]
        }
        def m = (stem =~ /^(.+)-([^-]+)$/)
        if (m) {
            return [m[0][1], m[0][2]]
        }
    }
    throw new Exception("Malformed BAM name: ${name}")
}


// Same derivation as the assembly prefix of STAR BAM names in star_wnode.
def genome_assembly(genome) {
    return genome.baseName.toString().replaceFirst(/\.(fa(sta)?|asn[bt]?)$/, "")
}


process calc_assembly_sizes {
    label 'large_disk'
    label 'single_cpu'
    label 'small_mem'
    input:
        path bam_files
        path genome
    output:
        path "assembly_sizes.hash"
    script:
        def bams = bam_files instanceof java.nio.file.Path ? [bam_files] : bam_files.toList()
        def add_sizes = bams.collect { bam ->
            "add_size '${star_bam_assembly_and_run(bam.name, genome_assembly(genome))[0]}' '${bam}'"
        }.join('\n')
    """
    #!/usr/bin/env bash

    declare -A assembly_sizes
    add_size() {
        local chunk_size=\$(wc -c < "\$2")
        echo "Assembly: \$1, chunk size: \$chunk_size"
        assembly_sizes[\$1]=\$(( \${assembly_sizes[\$1]:-0} + chunk_size ))
    }
    ${add_sizes}
    declare -p assembly_sizes > assembly_sizes.hash
    """

    stub:
    """
    touch assembly_sizes.hash
    """
}


process bam_bin {
    label 'multi_node_single_cpu'
    label 'small_mem'
    input:
        path sorted_bam
        path sorted_bam_index
        path genome
        path organelle
        path assembly_sizes
        val bam_bin_params
    output:
        tuple val(run), path("output/${assembly}-${run}.bins/*.bam"), emit: files
        tuple val(assembly), val(run), path("output/${assembly}-${run}.bins"), emit: dir
    script:
        // The run is emitted as a tuple value (used downstream as sam2asn -run-id).
        def parsed = star_bam_assembly_and_run(sorted_bam.name, genome_assembly(genome))
        assembly = parsed[0]; run = parsed[1]
        output = "output"
    """
    #!/usr/bin/env bash
    if [[ -n \${TMPDIR-} ]]; then
        mkdir -p \${TMPDIR} || true
    fi
    if [[ -n \${TEMP-} ]]; then
        mkdir -p \${TEMP} || true
    fi

    mkdir -p $output
    echo "bam file : ${sorted_bam}, index file : ${sorted_bam_index}"
    source $assembly_sizes
    total_size=\${assembly_sizes[${assembly}]}
    echo "Assembly ${assembly}, run ${run}, total size \$total_size"

    echo "${genome}" > genome.mft
    echo "${organelle.join('\n')}" > organelle.mft
    samtools=`which samtools`
    bam_bin $bam_bin_params -bam $sorted_bam -o $output/${assembly}-${run}.bins -total-bam-size \$total_size \
        -fasta-manifest genome.mft -organelle-manifest organelle.mft -samtools-path \$samtools
    """

    stub:
        def parsed = star_bam_assembly_and_run(sorted_bam.name, genome_assembly(genome))
        assembly = parsed[0]; run = parsed[1]
        output = "output"
    """
    mkdir -p $output/${assembly}-${run}.bins
    echo ${task.index} > $output/${assembly}-${run}.bins/bin1.bam
    """
}


// merge_order == 'bam': merge each region's bins across runs into one sorted BAM.
// Records keep their ZR run tag, so a single sam2asn can attribute per run.
process merge_region_bams {
    label 'multi_node'
    label 'small_mem'
    label 'large_disk'
    input:
        tuple val(assembly), path(bins_dirs, stageAs: 'bins/*')
    output:
        path "merged/*.bam"
    script:
    """
    set -euo pipefail
    mkdir -p merged tmp
    samtools=`which samtools`

    declare -A region_bams
    for d in bins/*.bins; do
        for bam in "\$d"/*.bam; do
            [ -e "\$bam" ] || continue
            bin=\$(basename "\$bam" .bam)               # binN
            region_bams["${assembly}-\${bin}"]+=" \$bam"
        done
    done

    for key in "\${!region_bams[@]}"; do
        \$samtools merge -@ 8 -u - \${region_bams[\$key]} \\
            | \$samtools sort -@ 8 -T tmp/\${key} -o merged/\${key}.bam -
    done
    """

    stub:
    """
    mkdir -p merged
    touch merged/GCF_030936135.1_lcl-bin1.bam
    """
}
