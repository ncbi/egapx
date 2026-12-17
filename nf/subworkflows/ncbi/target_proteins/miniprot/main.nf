#!/usr/bin/env nextflow

nextflow.enable.dsl=2

include { merge_params } from '../../utilities'


def get_effective_params(parameters, max_intron, cpus) {
    def default_params = "-t ${cpus} -G ${max_intron}"
    def value = parameters.get("miniprot", "")
    value = value.replaceFirst("-cpu-count", "-t")
    value = value.replaceFirst("-max-intron", "-G")
    parameters['miniprot'] = value
    def effective_params = merge_params(default_params, parameters, "miniprot")
    return effective_params
}

workflow miniprot {
    take:
        fasta_genome_file  //path: genome fasta file
        target_proteins_fasta  //path: protein fasta file
        max_intron          //int: max intron length
        parameters      // Map : extra parameter and parameter update
    main:
        println("Miniprot parameters ${parameters}")
        items_per_chunk = merge_params("-n 1000000000", parameters, "split_proteins").replaceFirst("-n ", "").toInteger()
        def protein_chunks
        if (items_per_chunk == 1000000000) {
            protein_chunks = target_proteins_fasta
        } else {
            protein_chunks = split_proteins(target_proteins_fasta, items_per_chunk)
        }
        run_miniprot(fasta_genome_file, protein_chunks.flatten(), max_intron, parameters)

    emit:
        miniprot_file = run_miniprot.out.miniprot_file
}


process split_proteins {
    label 'single_cpu'
    label 'small_mem'
    input:
        path target_proteins_fasta, stageAs: 'inputs/input_prots.faa*'
        val  items_per_chunk
    output:
        path 'output/*'
    script:
    """
    #!/usr/bin/env python3
    import os

    os.makedirs("output", exist_ok=True)
    with open("${target_proteins_fasta}", 'rt') as f:
        items = 0
        chunk = []
        nextfile = 1
        for line in f:
            if line and line[0] == '>':
                items += 1
                if items > ${items_per_chunk}:
                    with open(f"output/aligns.{nextfile}.faa", "w") as outf:
                        outf.write(''.join(chunk))
                        chunk = []
                        nextfile += 1
                        items = 1
            chunk.append(line)
        if chunk:
            with open(f"output/aligns.{nextfile}.faa", "w") as outf:
                outf.write(''.join(chunk))
    """
    stub:
    print("items_per_chunk ${items_per_chunk}")
    """
    # NB: see GP-40504
    mkdir -p output
    echo 1 > output/aligns.1.fa
    echo 2 > output/aligns.2.fa
    echo 3 > output/aligns.3.fa
    """
}


process run_miniprot {
    label 'long_job'
    label 'multi_node'
    label 'large_mem'
    input:
        path fasta_genome_file
        path target_proteins_fasta
        val max_intron
        val parameters
    output:
        path ('output/*.paf'), emit: 'miniprot_file'

    script:
        def paf_name = target_proteins_fasta.baseName.toString() + ".paf"
        def effective_params = get_effective_params(parameters, max_intron, task.ext.threads)
        // println("Miniprot params: ${effective_params}")
    """
    mkdir -p output
    miniprot ${effective_params}  ${fasta_genome_file} ${target_proteins_fasta} > output/${paf_name}
    """

    stub:
        def paf_name = target_proteins_fasta.baseName.toString() + ".paf"
        def effective_params = get_effective_params(parameters, max_intron, task.ext.threads)
        println("Miniprot params: ${effective_params}")
    """
    mkdir -p output
    echo ${task.index} > output/${paf_name}
    """
}
