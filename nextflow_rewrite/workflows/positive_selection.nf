#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { HYPHY             } from '../subworkflows/positive_selection/hyphy'
include { PSEL_REPORT       } from '../subworkflows/positive_selection/report'

workflow POSITIVE_SELECTION {

    take:
    dedup_ch   // tuple(gene_id, fasta) — deduplicated CDS alignments

    main:

    assert params.psel_species_tree : "ERROR: --psel_species_tree is required for the positive_selection workflow"

    HYPHY( dedup_ch )

    PSEL_REPORT(
        HYPHY.out.fubar_tsv,
        HYPHY.out.fel_tsv,
        HYPHY.out.meme_tsv.ifEmpty(file('NO_MEME')),
        HYPHY.out.sel_variability_tsv.ifEmpty(file('NO_SEL_VAR'))
    )

    emit:
    fubar_tsv            = HYPHY.out.fubar_tsv
    fel_tsv              = HYPHY.out.fel_tsv
    report_html          = PSEL_REPORT.out.report_html
}
