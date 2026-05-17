#!/usr/bin/env nextflow

/*
 * ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 * generate-alis: Mammalian CDS alignment generation, variability, and positive selection
 * Author: Miguel Ramon (miguel.ramon@upf.edu)
 *
 * File: main.nf
 * ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

nextflow.enable.dsl = 2

include { QUALITY            } from './workflows/quality'
include { TRANSLATION        } from './workflows/translation'
include { PHYLOGENY          } from './workflows/phylogeny'
include { VARIABILITY        } from './workflows/variability'
include { POSITIVE_SELECTION } from './workflows/positive_selection'

// ── Help message ─────────────────────────────────────────────────────────────

def helpMessage() {
    log.info """
    ╔═══════════════════════════════════════════════════════════╗
    ║              generate-alis Nextflow pipeline              ║
    ╚═══════════════════════════════════════════════════════════╝

    Usage:
        nextflow run main.nf [options] -profile local|slurm

    Test mode:
        --test_mode              true/false  (default: false)
        --test_n_genes           int         (default: 100)
        --test_seed              int         (default: 42; set null for random)

    Required:
        --cds_dir             Directory of codon CDS alignments (.fa)
        --out_dir             Output directory (default: results)
        --assemblies_tsv      assemblies_and_species_mammals.tsv
        --taxid_tsv           taxid_species_family_mammals.tsv
        --species_dedup_map   species_dedup_map.tsv

    Workflow toggles (all default false except quality + translation):
        --run_quality            true/false  (default: true)
        --run_translation        true/false  (default: true)
        --run_phylogeny          true/false  (default: false)
        --run_variability        true/false  (default: false)
        --run_positive_selection true/false  (default: false)

    Quality options:
        --filter_mode            chi2|threshold|none  (default: chi2)
        --chi2_max_iter          int   (default: 3)
        --chi2_ambiguity_thresh  float (default: 0.8)
        --chi2_min_seq_frac      float (default: 0.1)
        --threshold_min_seq_frac float (default: 0.2; drop seqs with ambiguity > 1-value)
        --min_seqs               int   (default: 4)

    Translation options:
        --translation_mode       bmge|manual  (default: bmge)
        --bmge_gap_threshold     float (default: 0.1)
        --gff_file               path  (optional, BMGE mode)
        --gene_equiv_tsv         path  (optional, BMGE mode)

    Phylogeny options:
        --gene_tree_method       iqtree|codeml  (default: iqtree)
        --species_tree_method    astral|backbone (default: astral)
        --backbone_tree          path  (backbone mode only)
        --outgroup_taxa          str   comma-separated assembly names

    Variability options:
        --valdar_alpha/beta/gamma  float (default: 1.0)
        --run_hmmscan              true/false (default: false)
        --pfam_hmm                 path

    Positive selection options:
        --hyphy_methods          FUBAR,FEL[,SLAC]  (default: FUBAR,FEL)
        --psel_species_tree      path  (required)
        --fubar_threshold        float (default: 0.9)

    Profiles:
        -profile local     Local execution
        -profile slurm     SLURM cluster
        -profile singularity  Use Singularity container
        -profile apptainer    Use Apptainer container
    """.stripIndent()
}

if (params.help) {
    helpMessage()
    exit 0
}

// ── Input channel ─────────────────────────────────────────────────────────────

def make_cds_channel() {
    assert params.cds_dir : "ERROR: --cds_dir is required"
    def ch = Channel.fromPath("${params.cds_dir}/*.fa", checkIfExists: true)
    if (params.gene_list) {
        def genes = file(params.gene_list).readLines().collect { it.trim() }.toSet()
        ch = ch.filter { f -> genes.contains(f.baseName) }
    }
    if (params.test_mode) {
        def n    = params.test_n_genes as int
        def seed = params.test_seed != null ? params.test_seed as long : new Random().nextLong()
        log.warn "TEST MODE: sampling ${n} random alignments (seed=${seed})"
        ch = ch.randomSample(n, seed)
    }
    return ch.map { f -> tuple(f.baseName, f) }
}

def make_fallback_channel(String dir_param, String param_name) {
    assert params[dir_param] : "ERROR: upstream workflow was skipped — set --${dir_param} to point at existing ${param_name}"
    def ch = Channel.fromPath("${params[dir_param]}/*.fa", checkIfExists: true)
    if (params.gene_list) {
        def genes = file(params.gene_list).readLines().collect { it.trim() }.toSet()
        ch = ch.filter { f -> genes.contains(f.baseName) }
    }
    if (params.test_mode) {
        def n    = params.test_n_genes as int
        def seed = params.test_seed != null ? params.test_seed as long : new Random().nextLong()
        log.warn "TEST MODE (fallback ${param_name}): sampling ${n} random alignments (seed=${seed})"
        ch = ch.randomSample(n, seed)
    }
    return ch.map { f -> tuple(f.baseName, f) }
}

// ── Main workflow ─────────────────────────────────────────────────────────────

workflow {

    ch_dedup = Channel.empty()
    ch_prot  = Channel.empty()

    // ── Quality ───────────────────────────────────────────────────────────
    if (params.run_quality) {
        QUALITY( make_cds_channel() )
        ch_dedup = QUALITY.out.dedup
    }

    // ── Translation ───────────────────────────────────────────────────────
    if (params.run_translation) {
        def trans_in = params.run_quality
            ? ch_dedup
            : make_fallback_channel('dedup_dir', 'DEDUP')
        TRANSLATION( trans_in )
        ch_prot = TRANSLATION.out.prot
    }

    // ── Phylogeny ─────────────────────────────────────────────────────────
    if (params.run_phylogeny) {
        def phylo_in = params.run_translation
            ? ch_prot
            : make_fallback_channel('prot_dir', 'PROT')
        PHYLOGENY( phylo_in )
    }

    // ── Variability ───────────────────────────────────────────────────────
    if (params.run_variability) {
        def var_in = params.run_translation
            ? ch_prot
            : make_fallback_channel('prot_dir', 'PROT')
        VARIABILITY( var_in )
    }

    // ── Positive selection ────────────────────────────────────────────────
    if (params.run_positive_selection) {
        def psel_in = params.run_quality
            ? ch_dedup
            : make_fallback_channel('dedup_dir', 'DEDUP')
        POSITIVE_SELECTION( psel_in )
    }
}
