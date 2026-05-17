#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

process RENDER_VARIABILITY_REPORT {
    label 'process_single'
    publishDir "${params.out_dir}/reports", mode: 'copy'

    input:
    path gene_variability_tsv
    path entropy_files
    path prot_files
    path domain_tsv

    output:
    path "variability_report.html", emit: report_html

    script:
    def taxid     = params.taxid_tsv         ? params.taxid_tsv         : ''
    def fam_order = params.family_order_tsv  ? params.family_order_tsv  : ''
    def sp_tree   = params.psel_species_tree ? params.psel_species_tree : ''
    """
    GENE_VARIABILITY_TSV="${gene_variability_tsv}" \\
    ENTROPY_DIR=\$(pwd) \\
    PROT_DIR=\$(pwd) \\
    DOMAIN_TSV="${domain_tsv}" \\
    TAXID_TSV="${taxid}" \\
    FAMILY_ORDER_TSV="${fam_order}" \\
    SPECIES_TREE="${sp_tree}" \\
    quarto render ${projectDir}/subworkflows/variability/local/variability_report.qmd \\
        --output variability_report.html \\
        --output-dir .
    """
}

workflow VARIABILITY_REPORT {

    take:
    gene_variability_tsv
    entropy_files_ch
    prot_files_ch
    domain_tsv_ch

    main:

    RENDER_VARIABILITY_REPORT(
        gene_variability_tsv,
        entropy_files_ch.ifEmpty([]).collect(),
        prot_files_ch.ifEmpty([]).collect(),
        domain_tsv_ch
    )

    emit:
    report_html = RENDER_VARIABILITY_REPORT.out.report_html
}
