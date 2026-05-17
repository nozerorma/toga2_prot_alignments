#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { TRIM_TRANSLATE } from '../subworkflows/translation/trim_translate'
include { TRANSLATION_REPORT } from '../subworkflows/translation/report'

workflow TRANSLATION {

    take:
    filtered_ch   // tuple(gene_id, fasta) — quality-filtered alignments

    main:

    TRIM_TRANSLATE( filtered_ch )

    TRANSLATION_REPORT(
        TRIM_TRANSLATE.out.prot.collect { it[1] },
        TRIM_TRANSLATE.out.trim.collect { it[1] }.ifEmpty([]),
        TRIM_TRANSLATE.out.map_tsv.collect { it[1] }.ifEmpty([])
    )

    emit:
    prot            = TRIM_TRANSLATE.out.prot
    trim            = TRIM_TRANSLATE.out.trim
    map_tsv         = TRIM_TRANSLATE.out.map_tsv
    report_html     = TRANSLATION_REPORT.out.report_html
    quality_tsv     = TRANSLATION_REPORT.out.quality_tsv
    quality_summary = TRANSLATION_REPORT.out.quality_summary
    metadata_files  = TRANSLATION_REPORT.out.metadata_files
}
