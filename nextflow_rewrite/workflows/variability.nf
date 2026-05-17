#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { ENTROPY           } from '../subworkflows/variability/entropy'
include { PFAM              } from '../subworkflows/variability/pfam'
include { VARIABILITY_REPORT} from '../subworkflows/variability/report'

workflow VARIABILITY {

    take:
    prot_ch   // tuple(gene_id, prot_fasta) — translated protein alignments

    main:

    ENTROPY( prot_ch )

    prot_files = prot_ch.collect { it[1] }

    if (params.run_hmmscan || params.hmmscan_domtblout) {
        PFAM(
            prot_ch,
            ENTROPY.out.entropy_tsv.collect { it[1] }
        )
        domain_tsv = PFAM.out.domain_tsv
    } else {
        domain_tsv = Channel.value(file('NO_DOMAIN_TSV'))
    }

    VARIABILITY_REPORT(
        ENTROPY.out.gene_variability_tsv,
        ENTROPY.out.entropy_tsv.collect { it[1] },
        prot_files,
        domain_tsv
    )

    emit:
    gene_variability_tsv = ENTROPY.out.gene_variability_tsv
    entropy_tsvs         = ENTROPY.out.entropy_tsv
    report_html          = VARIABILITY_REPORT.out.report_html
}

