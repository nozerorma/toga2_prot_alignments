#!/bin/bash
#
# Single-gene MSA processing (no parallel)
#
# Usage:
#   bash single_gene_MSA.sh [-d <metadata.tsv>] [-D] [-b] [-B] [-q] [-Q] [-p] [-P] \
#       <gene_name> <align_dir> <out_dir>
#
# Flags:
#   -d <tsv>  Enable assembly-quality deduplication; requires metadata TSV path
#   -D        Disable assembly-quality deduplication (default)
#   -b / -B   Enable / disable BMGE trimming + protein projection (default: on)
#   -q / -Q   Enable / disable pre-BMGE chi-square quality filter (default: on)
#   -p / -P   Enable / disable IQ-TREE2 per-gene ML tree (default: off)
#
# Positional arguments:
#   gene_name   Gene name to process
#   align_dir   Directory containing codon alignment .fa files
#   out_dir     Base output directory
#

RUN_DIR=$(pwd)
echo -e "\n\n############ Pipeline started at $(date +'%H:%M:%S') ##############\n"

# ── Defaults ─────────────────────────────────────────────────────────────────
run_dedup=false
run_dedup_metadata=""
run_bmge=true
run_prefilter=true
run_phylo=false

# ── Parse flags ───────────────────────────────────────────────────────────────
while getopts ":d:DbBqQpP" opt; do
    case ${opt} in
        d ) run_dedup=true; run_dedup_metadata="${OPTARG}" ;;
        D ) run_dedup=false ;;
        b ) run_bmge=true ;;
        B ) run_bmge=false ;;
        q ) run_prefilter=true ;;
        Q ) run_prefilter=false ;;
        p ) run_phylo=true ;;
        P ) run_phylo=false ;;
        \?) echo "Invalid option: -$OPTARG" >&2; exit 1 ;;
    esac
done
shift $((OPTIND - 1))

# ── Positional arguments ──────────────────────────────────────────────────────
if [ $# -lt 3 ]; then
    echo "Usage: $0 [-d <tsv>] [-b] [-q] [-p] <gene_name> <align_dir> <out_dir>"
    exit 1
fi

gene_name="${1}"
ALIGN_DIR="${2}"
OUT_DIR="${3}"
PROT_OUT="${OUT_DIR}"

mkdir -p "${OUT_DIR}"

# ── Find alignment file ───────────────────────────────────────────────────────
ali_files=$(find "${ALIGN_DIR}" -maxdepth 1 -type f -name "*.fa" | grep -E "\b${gene_name}\b")

if [ -z "$ali_files" ]; then
    echo "No .fa file found for gene '${gene_name}' in ${ALIGN_DIR}"
    exit 1
fi

for ali in $ali_files; do
    ali_file=$(basename "$ali")
    echo "Processing: $ali_file"

    # ── Step 0a: Assembly-quality dedup ──────────────────────────────────────
    if $run_dedup; then
        dedup_dir="${PROT_OUT}/DEDUP"
        deduped_ali="${dedup_dir}/${ali_file}"
        if [ -f "$deduped_ali" ]; then
            echo "Dedup output already exists. Skipping for $ali_file"
        else
            mkdir -p "$dedup_dir"
            echo "Running assembly-quality dedup on $ali_file"
            bash scripts/00.dedup_assembly.sh "$ali" "$dedup_dir" "$run_dedup_metadata"
        fi
        ali="$deduped_ali"
        ali_file=$(basename "$ali")
    fi

    # ── Step 0b: Pre-BMGE chi-square quality filter ───────────────────────────
    if $run_prefilter; then
        prefilter_dir="${PROT_OUT}/PREFILTER"
        filtered_ali="${prefilter_dir}/${ali_file}"
        if [ -f "$filtered_ali" ]; then
            echo "Pre-filter output already exists. Skipping for $ali_file"
        else
            mkdir -p "$prefilter_dir"
            echo "Running chi2 filter on $ali_file"
            bash scripts/0.chisq_test.sh "$ali" "$prefilter_dir"
        fi
        ali="$filtered_ali"
        ali_file=$(basename "$ali")
    fi

    # ── Step 1: BMGE ──────────────────────────────────────────────────────────
    if $run_bmge; then
        if [ -f "${PROT_OUT}/PROT/${ali_file}" ]; then
            echo "BMGE output already exists. Skipping for $ali_file"
        else
            mkdir -p "${PROT_OUT}"
            echo "Running BMGE on $ali_file"
            bash scripts/1.produce_prot.sh "$ali" "${PROT_OUT}"
        fi
    fi

    # ── Step 2: IQ-TREE2 ML phylogeny ────────────────────────────────────────
    if $run_phylo; then
        trim_file="${PROT_OUT}/TRIM/${ali_file}"
        if [ ! -f "$trim_file" ]; then
            echo "TRIM file not found for $ali_file — skipping phylogeny."
        elif [ -f "${PROT_OUT}/TREES/$(basename "$ali_file" .fa).treefile" ]; then
            echo "Tree already exists. Skipping IQ-TREE2 for $ali_file"
        else
            echo "Running IQ-TREE2 on $trim_file"
            bash scripts/2.generate_phylogeny.sh "$trim_file" "$PROT_OUT"
        fi
    fi

done

echo -e "\n\n############ Pipeline finished at $(date +'%H:%M:%S') ##############\n"
