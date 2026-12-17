#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// TODO: Move to utilities or other common location

include { merge_params } from '../../utilities'
params.inpdir = ""
workflow fetch_sra_fasta  {
    take:
        sra_id_channel // Channel of SRA IDs (strings)
        parameters     // Map : parameter update
        exclude_problematic_runs // boolean : apply the known-problematic-run exclusion (rnaseq_long only)

    main:
        // split_ids is an approximate per-file target; split_min sets the minimum number of parts.
        // Defaults don't split; rnaseq_long passes split_min/split_ids from fetch_sra_fasta_long.
        def split_min = parameters.get('split_min', '0')
        def split_ids = parameters.get('split_ids', '1000000')

        // Pass the channel of IDs directly to run_fetch_sra_fasta
        c = run_fetch_sra_fasta(sra_id_channel, split_min, split_ids)

        // SRA runs with exactly this many spots (as reported by fasterq-dump/SRA metadata)
        // are known to be problematic and are excluded below. This only applies to the
        // rnaseq_long plane; rnaseq_short processes these runs normally.
        def excluded_spot_count = 163482
        def kept = exclude_problematic_runs ? c.fasta_pair_list.filter { sra, _1_files, _2_files, spot_count ->
            def skip = spot_count.toInteger() == excluded_spot_count
            if (skip) {
                log.warn "Skipping SRA run ${sra}: has exactly ${excluded_spot_count} spots, which is excluded from processing"
            }
            !skip
        } : c.fasta_pair_list

        paired = kept.flatMap { sra, _1_files, _2_files, spot_count ->
            // ensure files are sorted so that corresponding parts line up
            def list_1 = _1_files instanceof List ? _1_files.sort() : ( _1_files ? [ _1_files ] : [])
            def list_2 = _2_files instanceof List ? _2_files.sort() : ( _2_files ? [ _2_files ] : [])
            if (list_2.isEmpty()) {
                // Single-end: just emit _1 files individually
                list_1.collect { f1 -> tuple(sra, [f1]) }
            } else {
                // Paired-end: pair up corresponding files
                [list_1, list_2].transpose().collect { pair -> 
                    tuple(sra, pair)
                }
            }
        }

    emit:
        fasta_pair_list = paired
}

process read_sra_file {
    label 'single_cpu'
    label 'small_mem'
    input:
        path sra_run_file
    output:
        env 'exitvar'
    script:
    """
    exitvar=""
    while read -r line; do
        [[ \$line = \\#* ]] && continue
        exitvar="\${exitvar} \${line}"
    done < ${sra_run_file}
    exitvar="\${exitvar# }"
    export exitvar
    """

    stub:
    """
    exitvar="SRA000001 SRA000002"
    export exitvar
    """
}

process run_fetch_sra_fasta {
    label 'single_cpu'
    label 'small_mem'
    input:
        val sra
        val split_min
        val split_ids
    output:
        // "*_1.*" (not "*_1*") so X_2.part_100.fasta.gz never lands in the mate-1 list
        tuple val (sra), path ('output/*_1.*'), path ('output/*_2.*', arity: '0..*'), env ('spot_count'), emit: 'fasta_pair_list'
    script:
    """
    trap 'rm -f ${sra}.sra' EXIT
    mkdir -p output
    curl -fL --retry 5 -C - -o ${sra}.sra \$(srapath ${sra})
    fasterq-dump --skip-technical --threads 6 --split-files --seq-defline ">gnl|SRA|\\\$ac.\\\$si.\\\$ri" --fasta --outdir output  ./${sra}.sra 2> fasterq_dump.log
    cat fasterq_dump.log
    # fasterq-dump reports the SRA run's spot count (eg "spots read      : 163,482");
    # this is the authoritative "spots" value, independent of any reads later dropped as too-short.
    spot_count=\$(awk -F: '/^spots read/ { gsub(/[ ,]/, "", \$2); print \$2 }' fasterq_dump.log)
    if [[ ! \$spot_count =~ ^[0-9]+\$ ]]; then
        echo "Could not determine spot count from fasterq-dump output" >&2
        exit 1
    fi
    export spot_count
    # For genuinely single-end runs, fasterq-dump --split-files omits the "_1" suffix;
    # normalize the name so downstream globs (which expect "_1"/"_2") still match.
    if [[ ! -e output/${sra}_1.fasta && -e output/${sra}.fasta ]]; then
        mv output/${sra}.fasta output/${sra}_1.fasta
    fi
    # Shared splitter (nf/bin): parts = max(reads/split_ids, split_min), split_min 0 = off;
    # deletes each dumped FASTA right after splitting it.
    split_reads_fasta.sh ${split_min} ${split_ids} output output/${sra}_*.fasta
    ls output
    """
    stub:
    def split_parts = split_min as int
    def stub_split_cmd = split_parts > 0 ? """
    for i in \$(seq 1 ${split_min}); do
        part=\$(printf "%03d" \$i)
        touch output/${sra}_1.part_\${part}.fasta.gz
        touch output/${sra}_2.part_\${part}.fasta.gz
    done
    """ : """
    touch output/${sra}_1.fasta
    touch output/${sra}_2.fasta
    """
    """
    mkdir -p output
    ${stub_split_cmd}
    export spot_count=0
    """
}
