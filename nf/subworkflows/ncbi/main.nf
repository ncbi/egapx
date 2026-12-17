#!/usr/bin/env nextflow
// main nextflow script for EGAPx execution
// route data to subworkflows

nextflow.enable.dsl=2

include { cmsearch_plane_cached as cmsearch_plane } from './cmsearch/main'
include { trnascan_plane_cached as trnascan_plane } from './trna_scan/main'
include { winmask_plane_cached as winmask_plane } from './winmask/main'
include { target_proteins_plane_cached as target_proteins_plane } from './target_proteins/main'
include { rnaseq_short_plane_cached as rnaseq_short_plane } from './rnaseq_short/main'
include { rnaseq_long_plane_cached as rnaseq_long_plane } from './rnaseq_long/main'
//include { gnomon_plane_cached as gnomon_plane } from './gnomon/main'
include { gnomon_plane } from './gnomon/main'
include { orthology_plane } from './orthology/main'
include { annot_proc_plane } from './annot_proc/main'
include { setup_genome; setup_proteins } from './setup/main'
include { convert_annotations } from './default/convert_annotations/main'
include { convert_summary_files } from './default/convert_summary_files/main'
include { busco } from './busco/main'
include { report_plane } from './report/main'


params.verbose = false


workflow egapx {
    take:
        input_params     // input parameters
        // genome           // path to genome
        // target_proteins         // path to proteins, optional
        // proteins_trusted // path to trusted proteins, optional

        // // Alternative groups of parameters, one of them should be set
        // // reads_query - SRA query in the form accepted by NCBI
        // // reads_ids - list of SRA IDs
        // // reads, reads_metadata - path to reads accompanied by metadata
        // reads_query     // SRA query
        // reads_ids       // list of SRA IDs
        // reads           // path to reads
        // reads_metadata  // path to reads metadata 13 tab-delimited fields, 1-st - SRA ID, 3-rd paired or unpaired, everything else - not used, but must be present
        //                 // 4, 5, 13 - numbers, 5 - non zero number
        // organelles      // path to organelle list
        // // Alternative parameters, one of them should be set
        // // tax_id - NCBI tax id of the closest taxon to the genome
        // // hmm_params - HMM parameters
        // tax_id          // NCBI tax id of the closest taxon to the genome
        // symbol_format_class // string for how to create gene names
        // hmm_params      // HMM parameters
        // train_hmm       // Boolean, whether to train HMM
        // //
        // softmask        // softmask for GNOMON, optional
        // //
        // max_intron      // max intron length
        // genome_size_threshold // the threshold for calculating actual max intron length
        // ortho_files     // files reference genome sequence and annotation for find_orthology
        // reference_sets  // reference sets, for now only swissprot
        // prot_denylist   // path to protein denylist
        task_params     // task parameters for every task
    main:
        print "workflow.container: ${workflow.container}"

        def genome = input_params.get('genome', [])
        def target_proteins = input_params.get('proteins', [])
        def proteins_trusted = input_params.get('proteins_trusted', [])
        def additional_proteins = input_params.get('additional_proteins', [])
        def short_reads_ids = input_params.get('short_reads_ids', [])
        def short_reads = input_params.get('short_reads', [])
        def short_reads_metadata = input_params.get('short_reads_metadata', [])
        def long_reads_ids = input_params.get('long_reads_ids', [])
        def long_reads = input_params.get('long_reads', [])
        def long_reads_metadata = input_params.get('long_reads_metadata', [])
        def organelles = input_params.get('organelles', []) ?: []
        def tax_id = input_params.get('taxid', [])
        def lineage_taxids = input_params.get('lineage_taxids', [])
        def symbol_format_class = input_params.get('symbol_format_class', [])
        def name_cleanup_rules_file = input_params.get('name_cleanup_rules_file', [])
        def hmm_params = input_params.get('hmm', []) ?: []
        def train_hmm = input_params.get('train_hmm', [])
        def max_intron = input_params.get('max_intron', [])
        def genome_size_threshold = input_params.get('genome_size_threshold', [])
        def ortho_files = input_params.get('ortho', []) ?: []
        def rnaseq_alignments = input_params.get('rnaseq_alignments', []) ?: []
        def protein_alignments = input_params.get('protein_alignments', []) ?: []
        def reference_sets = input_params.get('reference_sets', []) ?: []
        def prot_denylist = input_params.get('prot_denylist', []) ?: []
        def export_bam = input_params.get('export_bam', []) ?: []
        def gnomon_filtering_scores_file = input_params.get('gnomon_filtering_scores_file', []) ?: []
        def locus_tag_prefix = input_params.get('locus_tag_prefix', []) ?: ''
        def busco_lineage = input_params.get('busco_lineage', '')
        def busco_lineage_download = input_params.get('busco_lineage_download', [])
        def busco_enabled = task_params.get('busco_enabled', true)
        def annotation_provider = input_params.get('annotation_provider', []) ?: 'GenBank submitter'
        def annotation_name_prefix = input_params.get('annotation_name_prefix', []) ?: 'EGAPx Test Assembly'
        def protein_aligner_name = input_params.get('protein_aligner_name', 'miniprot')
        def proteins_filter_taxons = input_params.get('proteins_filter_taxons', [])
        def splices_files = input_params.get('prot_splices', [])
        def assembly_taxid_list = input_params.get('assembly_taxid_list', [])
        def proteins_accessions_list = input_params.get('proteins_accessions_list', [])

        if (!(busco_enabled instanceof Boolean)) {
            error "tasks.busco_enabled must be true or false"
        }

        if (params.verbose) {
            // dump all params as yaml
            def builder = new groovy.yaml.YamlBuilder()
            builder.call(params)
            println(builder.toString())
        }

        task_params.checkpoints_save = input_params.get('checkpoints_save', false) 
        task_params.checkpoints_dir = input_params.get('checkpoints_dir', [])

        setup_genome_params = task_params.get('setup', [:])
        setup_genome_params['max_intron'] = max_intron
        setup_genome_params['genome_size_threshold'] = genome_size_threshold
        setup_genome_params['annotation_provider'] = annotation_provider
        setup_genome_params['annotation_name_prefix'] = annotation_name_prefix
        (scaffolds, gencoll_asn, unpacked_genome, genome_asn, genome_asnb, eff_max_intron) = setup_genome(genome, organelles, setup_genome_params)
        
        // Winmask
        winmask_plane (genome_asnb, scaffolds, gencoll_asn, [], [], [], task_params)  
        win_softmask = winmask_plane.out.softmask
        genome_blastdb = winmask_plane.out.blastdb

        // Protein alignments
        // def protein_alignments = []
        def unpacked_target_proteins
        def target_proteins_asn = []
        def target_proteins_asnb = []
        def tp_filtered_protein_alignments = []
        def tp_prot_align_stats = []
        if (target_proteins) {
            // miniprot plane
            (unpacked_target_proteins, target_proteins_asn) = setup_proteins(target_proteins, proteins_filter_taxons, additional_proteins, task_params.get('setup', [:]))
            target_proteins_plane(unpacked_genome, genome_asn, genome_blastdb, gencoll_asn, unpacked_target_proteins, target_proteins_asn, protein_aligner_name, eff_max_intron, assembly_taxid_list, proteins_accessions_list, proteins_filter_taxons, annotation_name_prefix, task_params)
            tp_filtered_protein_alignments = target_proteins_plane.out.filtered_protein_alignments
            tp_prot_align_stats = target_proteins_plane.out.prot_align_stats
        }

        // RNASeq short alignments
        // def rnaseq_alignments = []
        def star_bam = []
        sra_exons = []
        sra_exons_slices = []
        def rnaseq_run_stats_out = []
        def rnaseq_align_report_out = []
        def rnaseq_run_reports_out = []
        def rnaseq_short_star_logs = []
        if (short_reads_ids || short_reads) {
            rnaseq_short_plane(genome_asn, gencoll_asn, scaffolds, unpacked_genome, short_reads_ids, short_reads, short_reads_metadata, organelles, tax_id, eff_max_intron, task_params) 
            rnaseq_short_alignments = rnaseq_short_plane.out.rnaseq_alignments
            sra_exons = rnaseq_short_plane.out.sra_exons
            sra_exons_slices = rnaseq_short_plane.out.sra_exons_slices
            rnaseq_run_stats_out = rnaseq_short_plane.out.run_stats
            rnaseq_align_report_out = rnaseq_short_plane.out.align_report
            rnaseq_run_reports_out = rnaseq_short_plane.out.run_reports
            rnaseq_short_star_logs = rnaseq_short_plane.out.star_logs
            if (export_bam){
                star_bam = rnaseq_short_plane.out.star_bam.collect()
            }
        }

        // Combine RNASeq short and protein alignments
        def rnsp_alignments
        if (target_proteins && (short_reads_ids || short_reads)) {
            rnsp_alignments = rnaseq_short_alignments.combine(tp_filtered_protein_alignments)
        } else if (target_proteins) {
            rnsp_alignments = tp_filtered_protein_alignments
        } else {
            rnsp_alignments = rnaseq_short_alignments
        }

        def alignments
        def rnaseq_long_align_report_out = []
        def minimap2_stats_out = []
        def rnlp_filter_est_align_stats_out = []
        // RNASeq long alignments
        if (long_reads_ids || long_reads) {
            rnaseq_long_plane(unpacked_genome, gencoll_asn, long_reads_ids, long_reads, eff_max_intron, long_reads_metadata, task_params)
            alignments = rnsp_alignments.combine(rnaseq_long_plane.out.alignments)
            rnaseq_long_align_report_out = rnaseq_long_plane.out.align_report
            rnlp_filter_est_align_stats_out = rnaseq_long_plane.out.filter_est_align_stats
            minimap2_stats_out = rnaseq_long_plane.out.minimap2_stats
        } else {
            alignments = rnsp_alignments
        }

        // GNOMON
        
        def gnomon_models = []
        def effective_hmm
        gnomon_plane(genome_asn, scaffolds, gencoll_asn, target_proteins_asn, alignments, sra_exons, sra_exons_slices, proteins_trusted, tax_id, hmm_params, train_hmm, win_softmask, eff_max_intron, reference_sets, gnomon_filtering_scores_file, task_params) 
        gnomon_models = gnomon_plane.out.gnomon_models
        effective_hmm_params = gnomon_plane.out.effective_hmm_params

        def cmsearch_annots = []
        if (params?.tasks?.cmsearch?.enabled) {
            cmsearch_plane(unpacked_genome, task_params)
            cmsearch_annots = cmsearch_plane.out.cmsearch_annots
        } else {
            println("Note: cmsearch plane is disabled in params.")
        }

        def trnascan_annots = []
        if (params?.tasks?.trnascan?.enabled) {
            trnascan_plane(unpacked_genome, task_params)
            trnascan_annots = trnascan_plane.out.trnascan_annots
        } else {
            println("Note: trnascan plane is disabled in params.")
        }

        // outputs 
       
        def gff_annotated_file = []
        def final_asn_out = []  
        def locus_out = []
        def stats_dir = []
        def annotated_genome_file = []
        def annotation_data_comment_file = []

        annot_proc_plane(annotation_name_prefix, gnomon_models, cmsearch_annots, trnascan_annots, gencoll_asn, genome_asn, genome_asnb,
                         scaffolds, tax_id, lineage_taxids, symbol_format_class, name_cleanup_rules_file,
                         ortho_files, gnomon_plane.out.alignments, gnomon_plane.out.best_naming_hits, gnomon_plane.out.identify_proteins_asn, prot_denylist, splices_files, task_params)

        locus_out = annot_proc_plane.out.locus
        locustypes = annot_proc_plane.out.locustypes
        final_asn_out = annot_proc_plane.out.final_asn_out
        gff_annotated_file = annot_proc_plane.out.gff_annotated_file
        stats_dir = annot_proc_plane.out.stats
        annotated_genome_file = annot_proc_plane.out.annotated_genome_asn
        annotation_data_comment_file = annot_proc_plane.out.annotation_data_comment

        convert_annotations(annot_proc_plane.out.to_convert, task_params.get('convert_annotations', [:])) 
        convert_summary_files(gnomon_plane.out.gnomon_report, gnomon_plane.out.gnomon_quality_report ,locustypes, locus_tag_prefix)

        // BUSCO
        def busco_out = []
        def busco_log_file = []
        if (busco_enabled && busco_lineage) {
            busco(annot_proc_plane.out.annot_proteins, busco_lineage, busco_lineage_download, task_params.get('busco', [:]))
            busco_out = busco.out.results
            busco_log_file = busco.out.log_file
        }
        report_plane(rnaseq_short_star_logs, busco_log_file, winmask_plane.out.mask_stats, annot_proc_plane.out.feature_counts_xml, annot_proc_plane.out.feature_stats_xml, rnaseq_long_align_report_out, tp_prot_align_stats ,rnaseq_align_report_out,  task_params.get('report', [:]))

    emit:
        out_files = gff_annotated_file
        out_ggff = convert_annotations.out.genomic_gff
        out_ggtf = convert_annotations.out.genomic_gtf
        out_gfa  = convert_annotations.out.genomic_fasta
        out_rna_fa = convert_annotations.out.transcripts_fasta
        out_cds_fa = convert_annotations.out.cds_fasta
        out_prot_fa = convert_annotations.out.proteins_fasta
        locus = locus_out
        final_asn_outputs = final_asn_out
        validated = annot_proc_plane.out.validated
        stats = stats_dir
        annotated_genome_asn = annotated_genome_file
        annotation_data_comment = annotation_data_comment_file
        gnomon_summaries = gnomon_plane.out.gnomon_summaries
        gnomon_quality_report = gnomon_plane.out.gnomon_quality_report
        gnomon_report = gnomon_plane.out.gnomon_report
        out_star_bam = star_bam
        user_gnomon_report = convert_summary_files.out.gnomon_report
        user_gnomon_quality_report = convert_summary_files.out.gnomon_quality_report
        
        busco_results = busco_out
        gnomon_biotype_contam_rpt = annot_proc_plane.out.gnomon_biotype_contam_rpt 
        mask_stats = winmask_plane.out.mask_stats
        rnaseq_run_stats = rnaseq_run_stats_out
        rnaseq_align_report = rnaseq_align_report_out
        rnaseq_run_reports = rnaseq_run_reports_out
        rnaseq_long_align_report = rnaseq_long_align_report_out
        rnlp_filter_est_align_stats = rnlp_filter_est_align_stats_out
        minimap2_stats = minimap2_stats_out
        filtered_protein_alignments = tp_filtered_protein_alignments
        multiqc_report = report_plane.out.multiqc_report
        prot_align_stats = tp_prot_align_stats
        gnomon_hmm_params = effective_hmm_params 
        //converted_outs = converted_outs
}
