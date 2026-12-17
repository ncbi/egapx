#!/usr/bin/env nextflow
nextflow.enable.dsl=2

include { merge_params } from '../../utilities'

workflow gnomon_biotype {
    take:
        models_files
        splices_files
        denylist 
        gencoll_asn 
        identify_proteins_asn
        lds2_source
        raw_blastp_hits
        name_cleanup_rules_file
        lineage_taxids
        parameters  // Map : extra parameter and parameter update
    main:
        def effective_params = merge_params("", parameters, 'gnomon_biotype')
        run_gnomon_biotype(models_files, splices_files, denylist, gencoll_asn, identify_proteins_asn,  lds2_source, raw_blastp_hits, name_cleanup_rules_file, lineage_taxids, effective_params)
    emit:
        biotypes = run_gnomon_biotype.out.biotypes
        prots_rpt = run_gnomon_biotype.out.prots_rpt
        contam_rpt = run_gnomon_biotype.out.contam_rpt
        all = run_gnomon_biotype.out.all
}


process run_gnomon_biotype {
    label 'single_cpu'
    label 'small_mem'
    input:
        path models_files
        path splices_files 
        path denylist 
        path gencoll_asn 
        path identify_proteins_asn
        path lds2_source, stageAs: 'genome/*'
        path raw_blastp_hits
        path name_cleanup_rules_file, stageAs:'name_cleanup_rules_file.txt'
        val  lineage_taxids
        val  parameters
    output:
        path ('output/biotypes.tsv'), emit: 'biotypes'
        path ('output/prots_rpt.tsv'), emit: 'prots_rpt'
        path ('output/contam_rpt.tsv'), emit: 'contam_rpt'
        path ('output/*'), emit: 'all'
    script:
    """
    mkdir -p output
    mkdir -p tmp/asncache/
    prime_cache -cache tmp/asncache/ -ifmt asnb-seq-entry  -i $identify_proteins_asn -oseq-ids spids -split-sequences
    prime_cache -cache tmp/asncache/ -ifmt asnb-seq-entry  -i $models_files -oseq-ids gnids -split-sequences
    lds2_indexer -source genome/ -db tmp/LDS2
    echo "${raw_blastp_hits.join('\\n')}" > raw_blastp_hits.mft
    merge_blastp_hits -asn-cache tmp/asncache/ -nogenbank -lds2 tmp/LDS2 -input-manifest raw_blastp_hits.mft -o prot_hits.asn
    echo "${models_files.join('\\n')}" > models.mft
    echo "prot_hits.asn" > prot_hits.mft
    echo "${splices_files.join('\\n')}" > splices.mft
    effective_params="$parameters"
    if [[ ! "\${effective_params}" =~ "-name_cleanup_rules_file" ]]; then
        effective_params="\${effective_params} -name_cleanup_rules_file name_cleanup_rules_file.txt"
    fi
    if [ -n "$denylist" ]; then
        effective_params="\${effective_params} -prot_denylist $denylist"
    fi
    gnomon_biotype -lineage '$lineage_taxids' \${effective_params} -logfile - -gc $gencoll_asn -asn-cache tmp/asncache/ -lds2 tmp/LDS2  -nogenbank -gnomon_models models.mft -o output/biotypes.tsv -o_prots_rpt output/prots_rpt.tsv -o_contam_rpt output/contam_rpt.tsv -prot_hits prot_hits.mft -prot_splices splices.mft -reftrack-server 'NONE' -allow_lt631 true
    rm -rf tmp
    """
    stub:
    """
    mkdir -p output
    touch output/prots_rpt.tsv
    touch output/contam_rpt.tsv
    touch output/biotypes.tsv
    """
}
