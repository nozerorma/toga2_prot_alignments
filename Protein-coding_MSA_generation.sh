#!/bin/bash

#
#
#  ██████╗ ██╗  ██╗██╗   ██╗██╗      ██████╗ ██████╗ ██╗  ██╗███████╗██████╗ ███████╗
#  ██╔══██╗██║  ██║╚██╗ ██╔╝██║     ██╔═══██╗██╔══██╗██║  ██║██╔════╝██╔══██╗██╔════╝
#  ██████╔╝███████║ ╚████╔╝ ██║     ██║   ██║██████╔╝███████║█████╗  ██████╔╝█████╗
#  ██╔═══╝ ██╔══██║  ╚██╔╝  ██║     ██║   ██║██╔═══╝ ██╔══██║██╔══╝  ██╔══██╗██╔══╝
#  ██║     ██║  ██║   ██║   ███████╗╚██████╔╝██║     ██║  ██║███████╗██║  ██║███████╗
#  ╚═╝     ╚═╝  ╚═╝   ╚═╝   ╚══════╝ ╚═════╝ ╚═╝     ╚═╝  ╚═╝╚══════╝╚═╝  ╚═╝╚══════╝
#
#
# PHYLOPHERE: A Nextflow pipeline including a complete set
# of phylogenetic comparative tools and analyses for Phenome-Genome studies
#
# Github: https://github.com/nozerorma/caastools/nf-phylophere
#
# Author:         Miguel Ramon (miguel.ramon@upf.edu)
#
# File: Protein-coding_MSA_generation.sh
#
# Usage:
#   bash Protein-coding_MSA_generation.sh [-b] [-d <metadata.tsv>] [-q] [-p] [-f] [-m] [-s] \
#       [-G <zoonomia_tree>] [-k <tree>] [-K] [-O <taxa>] \
#       <align_dir> <out_dir> <tmpdir> [ncpus] [gene_list]
#
# Flags (combine freely; uppercase disables a step regardless of default):
#   -d <tsv>  Enable assembly-quality deduplication (mammals only); requires metadata TSV path
#   -e <tsv>  Path to species_dedup_map.tsv (output of build_species_dedup_map.py);
#             enables species-level dedup pass 2: collapses subspecies/domestic-wild
#             groups to one representative per canonical binomial species
#   -t <tsv>  Path to taxid_species_family_mammals.tsv; normalises subspecies sequence
#             headers to canonical binomial names during the rename step
#   -D        Disable assembly-quality deduplication
#   -b / -B   Enable / disable BMGE trimming + protein projection
#   -q / -Q   Enable / disable pre-BMGE chi-square quality filter
#   -p / -P   Enable / disable IQ-TREE2 per-gene ML trees
#   -f / -F   Enable / disable post-loop deduplication
#   -m / -M   Enable / disable post-loop metadata + quality report
#   -s / -S   Enable / disable ASTRAL coalescent species tree (requires -p)
#             Always produces a raw ASTRAL tree; if -G is also given, also produces
#             a second ASTRAL tree constrained to the Zoonomia backbone.
#   -G <tree> Path to Zoonomia backbone tree; triggers a second constrained ASTRAL run
#             (output in SPECIES_TREE/astral_zoonomia/) in addition to the raw run
#   -k <tree> Enable codeML fixed-topology gene trees; requires path to reference tree
#   -K        Disable codeML gene trees
#   -O <taxa> Comma-separated outgroup taxa for ASTRAL rooting (assembly names)
#   -n <int>  Min sequences after chi2 prefilter; alignments below this are skipped
#             for BMGE/phylo (default: 4)
#
# Positional arguments:
#   align_dir   Directory containing codon alignment .fa files
#   out_dir     Base output directory
#   tmpdir      Temporary directory for GNU Parallel
#   ncpus       Number of parallel jobs (default: 6)
#   gene_list   Optional file with one gene name per line
#

# Get run directory
RUN_DIR=$(pwd)

# Generate a unique run identifier
RUN_ID=$(date +"%Y%m%d%H%M%S")
echo -e "\n\n############ Pipeline started at $(date +'%H:%M:%S') ##############\n"

# ── Default toggle values ────────────────────────────────────────────────────
run_dedup=false
run_dedup_metadata=""
run_dedup_species_map=""  # optional: path to species_dedup_map.tsv for pass-2 species-level dedup
run_taxids=""             # optional: taxid TSV for canonical subspecies renaming
run_bmge=false
run_prefilter=false
run_phylo=false
run_metadata=false
run_astral=false
run_codeml_trees=false
codeml_ref_tree=""
zoonomia_constraint=""
astral_outgroup=""
min_species=4

# ── Parse optional flags ─────────────────────────────────────────────────────
while getopts ":d:e:t:DbBqQpPfFmMsSkKG:O:n:" opt; do
    case ${opt} in
        d ) run_dedup=true; run_dedup_metadata="${OPTARG}" ;;  # Assembly-quality dedup (mammals); pass metadata TSV
        e ) run_dedup_species_map="${OPTARG}" ;;              # species_dedup_map.tsv for species-level dedup (pass 2)
        t ) run_taxids="${OPTARG}" ;;                         # taxid TSV for canonical subspecies renaming
        D ) run_dedup=false ;;
        b ) run_bmge=true       ;;   # BMGE trimming + protein projection
        B ) run_bmge=false      ;;
        q ) run_prefilter=true  ;;   # Pre-BMGE chi-square quality filter
        Q ) run_prefilter=false ;;
        p ) run_phylo=true      ;;   # IQ-TREE2 per-gene ML trees on TRIM alignments
        P ) run_phylo=false     ;;
        m ) run_metadata=true   ;;   # Post-loop metadata stats
        M ) run_metadata=false  ;;
        s ) run_astral=true     ;;   # ASTRAL coalescent species tree (raw + optionally Zoonomia)
        S ) run_astral=false    ;;
        k ) run_codeml_trees=true; codeml_ref_tree="${OPTARG}" ;;  # codeML fixed-topology gene trees
        K ) run_codeml_trees=false ;;
        G ) zoonomia_constraint="${OPTARG}" ;;  # Zoonomia backbone tree for constrained ASTRAL
        O ) astral_outgroup="${OPTARG}"     ;;  # Outgroup taxa for ASTRAL rooting
        n ) min_species="${OPTARG}"         ;;  # Min species after chi2; below → skip BMGE/phylo
        \?) echo "Invalid option: -$OPTARG" >&2; exit 1 ;;
    esac
done
shift $((OPTIND - 1))

# ── Validate dedup metadata ───────────────────────────────────────────────────
if $run_dedup && [ -z "$run_dedup_metadata" ]; then
    echo "ERROR: -d requires a metadata TSV path (e.g. -d /path/to/metadata.tsv)" >&2
    exit 1
fi

# ── Validate positional arguments ────────────────────────────────────────────
if [ $# -lt 3 ]; then
    echo "Usage: $0 [-b] [-p] [-q] [-m] [-c] [-s] <align_dir> <out_dir> <tmpdir> [ncpus] [gene_list]"
    exit 1
fi

ALIGN_DIR=${1}   # Directory containing alignment .fa files
OUT_DIR=${2}     # Base output directory
TMPDIR=${3}      # Temporary directory for GNU Parallel
NCPUS=${4:-6}    # Parallel jobs (default 6)

# ── Gene list ─────────────────────────────────────────────────────────────────
GENE_LIST_FILE=""
if [ $# -eq 5 ]; then
    GENE_LIST_FILE="${5}"
    gene_list=$(cat "$GENE_LIST_FILE")
    echo "Using gene list from file: $GENE_LIST_FILE"
else
    echo "No gene list provided. Using all unique genes in ALIGN_DIR."
    gene_list=$(ls "${ALIGN_DIR}" | cut -d. -f1 | sort | uniq)
    echo "Gene list extracted."
fi

# ── Output directories ────────────────────────────────────────────────────────
mkdir -p "${OUT_DIR}"

echo "Outdir: $OUT_DIR"

# ── Per-gene processing function (runs inside GNU Parallel) ──────────────────
process_gene() {

    echo "Starting gene processing..."
    gene=$1
    echo "Gene $gene..."
    ALIGN_DIR=$2
    echo "Ali dir $ALIGN_DIR..."
    OUT_DIR=$3
    run_bmge=$4
    run_prefilter=$5
    run_phylo=$6
    run_dedup=$7
    run_dedup_metadata=$8
    min_species=${9:-4}
    run_dedup_species_map=${10:-""}
    run_taxids=${11:-""}

    gene_name=$(basename "$gene" | cut -d. -f1)

    for ali in $(find "${ALIGN_DIR}" -maxdepth 1 -type f -name "*.fa" | grep -E "\b${gene_name}\b"); do
        ali_file=$(basename "$ali")

        # ── Step 0a: Assembly-quality dedup + rename assembly IDs → species ────
        # Dedup selects best assembly per species; rename rewrites headers and
        # strips .codonified from the filename — both land in DEDUP/ directly.
        if $run_dedup; then
            dedup_dir="${OUT_DIR}/DEDUP"
            # Final filename has .codonified stripped
            renamed_stem=$(basename "$ali_file" .fa | sed 's/\.codonified//')
            deduped_ali="${dedup_dir}/${renamed_stem}.fa"
            if [ -f "$deduped_ali" ]; then
                echo "Dedup output already exists. Skipping for $ali_file"
            else
                mkdir -p "$dedup_dir"
                echo "Running assembly-quality dedup on $ali_file"
                # Dedup writes DEDUP/<original_filename> (may include .codonified)
                bash scripts/00.dedup_assembly.sh "$ali" "$dedup_dir" "$run_dedup_metadata" "$run_dedup_species_map"
                deduped_raw="${dedup_dir}/${ali_file}"
                echo "Renaming assembly IDs to species names for $ali_file"
                python scripts/local/rename_assemblies_mammals.py \
                    --in_file  "$deduped_raw" \
                    --out_file "$deduped_ali" \
                    --metadata "$run_dedup_metadata" \
                    ${run_taxids:+--taxids "$run_taxids"}
                # Remove the intermediate raw-named file if it differs from final
                if [ "$deduped_raw" != "$deduped_ali" ]; then
                    rm -f "$deduped_raw"
                fi
            fi
            ali="$deduped_ali"
            ali_file=$(basename "$ali")
        fi

        # ── Step 0b: Pre-BMGE chi-square quality filter ───────────────────────
        if $run_prefilter; then
            prefilter_dir="${OUT_DIR}/PREFILTER"
            filtered_ali="${prefilter_dir}/${ali_file}"
            if [ -f "$filtered_ali" ]; then
                echo "Pre-filter output already exists. Skipping for $ali_file"
            else
                mkdir -p "$prefilter_dir"
                echo "Running chi2 filter on $ali_file"
                bash scripts/0.chisq_test.sh "$ali" "$prefilter_dir"
            fi
            # Use pre-filtered file as BMGE input
            ali="$filtered_ali"
            ali_file=$(basename "$ali")
        fi

        # ── Step 0c: Min-species filter ───────────────────────────────────────
        # Count sequences; skip BMGE/phylo if below threshold.
        n_seqs=$(grep -c "^>" "$ali" 2>/dev/null || echo 0)
        if [ "$n_seqs" -lt "$min_species" ]; then
            echo "SKIP $ali_file: only ${n_seqs} sequences (min: ${min_species})"
            continue
        fi

        # ── Step 1: BMGE ──────────────────────────────────────────────────────
        if $run_bmge; then
            output_bmge="${OUT_DIR}"
            if [ -f "${output_bmge}/PROT/${ali_file}" ]; then
                echo "BMGE output already exists. Skipping for $ali_file"
            else
                sleep 2   # Allow any latency in previous step output
                mkdir -p "${output_bmge}"
                echo "Running BMGE on $ali_file"
                bash scripts/1.produce_prot.sh "$ali" "$output_bmge"
            fi
        fi

        # ── Step 2: IQ-TREE2 ML phylogeny ────────────────────────────────────
        if $run_phylo; then
            trim_file="${OUT_DIR}/TRIM/${ali_file}"
            if [ ! -f "$trim_file" ]; then
                echo "TRIM file not found for $ali_file — skipping phylogeny."
            elif [ -f "${OUT_DIR}/TREES/$(basename "$ali_file" .fa).treefile" ]; then
                echo "Tree already exists. Skipping IQ-TREE2 for $ali_file"
            else
                echo "Running IQ-TREE2 on $trim_file"
                bash scripts/2.generate_phylogeny.sh "$trim_file" "$OUT_DIR"
            fi
        fi
    done

    echo "Done processing gene: $gene_name"
}

export -f process_gene

# ── Parallel per-gene loop ────────────────────────────────────────────────────
PARALLEL_EXIT=0
if parallel --version >/dev/null 2>&1; then
    PARALLEL_OPTS=(--tmpdir "$TMPDIR" -j "$NCPUS")
    if parallel --help 2>&1 | grep -q -- '--compress'; then
        PARALLEL_OPTS=(--compress "${PARALLEL_OPTS[@]}")
    fi

    echo "${gene_list}" | \
        parallel "${PARALLEL_OPTS[@]}" \
        process_gene {} "$ALIGN_DIR" "$OUT_DIR" "$run_bmge" "$run_prefilter" "$run_phylo" \
        "$run_dedup" "$run_dedup_metadata" "$min_species" "$run_dedup_species_map" "$run_taxids"

    PARALLEL_EXIT=$?
else
    echo "GNU Parallel not detected. Falling back to serial per-gene execution."
    while IFS= read -r gene; do
        [ -z "$gene" ] && continue
        process_gene "$gene" "$ALIGN_DIR" "$OUT_DIR" "$run_bmge" "$run_prefilter" \
            "$run_phylo" "$run_dedup" "$run_dedup_metadata" "$min_species" "$run_dedup_species_map" "$run_taxids"
    done <<< "${gene_list}"
fi

if [ $PARALLEL_EXIT -ne 0 ]; then
    echo "ERROR: per-gene processing failed during GNU Parallel execution (exit: ${PARALLEL_EXIT})." >&2
    exit $PARALLEL_EXIT
fi

# ── Post-loop: metadata stats + quality report ────────────────────────────────
if $run_metadata; then
    PROT_DIR="${OUT_DIR}/PROT"
    QUALITY_REPORT_NCPUS=${QUALITY_REPORT_NCPUS:-4}
    mkdir -p "${OUT_DIR}/reports"

    if [ -d "$PROT_DIR" ]; then
        echo -e "\n── Running metadata generation on ${PROT_DIR} ──"
        python scripts/3.generate_metadata.py "$PROT_DIR" "${OUT_DIR}/reports/metadata"
    else
        echo "PROT directory not found ($PROT_DIR). Skipping metadata step."
    fi

    echo -e "\n── Running quality report ──"
    python3 scripts/3.quality_report.py \
        --align_dir  "$ALIGN_DIR" \
        --out_dir    "$OUT_DIR" \
        --output     "${OUT_DIR}/reports/quality" \
        --ncpus      "$QUALITY_REPORT_NCPUS" \
        ${GENE_LIST_FILE:+--gene_list "$GENE_LIST_FILE"}
fi

# ── Post-loop: ASTRAL coalescent species tree(s) ─────────────────────────────
if $run_astral; then
    if ! $run_phylo && [ ! -d "${OUT_DIR}/TREES" ]; then
        echo "WARNING: -s (ASTRAL) requires gene trees. Run with -p first, or ensure TREES/ exists."
    else
        echo -e "\n── Inferring raw ASTRAL coalescent species tree ──"
        bash scripts/5.species_tree_astral.sh \
            "$OUT_DIR" "$astral_outgroup" "" "$NCPUS" "astral"

        if [ -n "$zoonomia_constraint" ]; then
            if [ ! -f "$zoonomia_constraint" ]; then
                echo "ERROR: Zoonomia tree not found: ${zoonomia_constraint}"
            else
                echo -e "\n── Pruning Zoonomia reference tree ──"
                ZOONOMIA_TAXID_TABLE=${ZOONOMIA_TAXID_TABLE:-taxa_info/taxid_species_family_mammals.tsv}
                bash scripts/4a.species_tree_zoonomia.sh \
                    "$zoonomia_constraint" \
                    "$ZOONOMIA_TAXID_TABLE" \
                    "$OUT_DIR"

                ZOONOMIA_PRUNED="${OUT_DIR}/SPECIES_TREE/zoonomia/zoonomia_pruned.unrooted.nwk"
                if [ ! -f "$ZOONOMIA_PRUNED" ]; then
                    echo "ERROR: Zoonomia pruning failed — skipping constrained ASTRAL."
                else
                    echo -e "\n── Inferring Zoonomia-constrained ASTRAL species tree ──"
                    bash scripts/5.species_tree_astral.sh \
                        "$OUT_DIR" "$astral_outgroup" "$ZOONOMIA_PRUNED" "$NCPUS" "astral_zoonomia"
                fi
            fi
        fi
    fi
fi

# ── Post-loop: codeML fixed-topology gene trees ───────────────────────────────
if $run_codeml_trees; then
    if [ ! -f "$codeml_ref_tree" ]; then
        echo "ERROR: codeML reference tree not found: ${codeml_ref_tree}"
    else
        echo -e "\n── Generating fixed-topology gene trees with codeML ──"
        ALIGN_SOURCE="${OUT_DIR}/PROT"
        [ ! -d "$ALIGN_SOURCE" ] && ALIGN_SOURCE="${OUT_DIR}/TRIM"
        bash scripts/6.generate_gene_trees_codeml.sh \
            "$ALIGN_SOURCE" "$codeml_ref_tree" "$OUT_DIR" "$NCPUS"
    fi
fi

echo -e "\n\n############ Pipeline finished at $(date +'%H:%M:%S') ##############\n"
