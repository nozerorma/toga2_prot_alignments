#!/bin/bash
# run_test_local.sh — local test runner for the MSA pipeline on a stratified gene subset.
#
# Selects N_ENST + N_NM + N_XM genes at random, writes a gene list, then
# runs the full Protein-coding_MSA_generation.sh pipeline on that subset.
#
# Usage:
#   bash test/run_test_local.sh [--seed <int>] [--ncpus <int>]
#
# All other parameters come from the CONFIGURATION block below.

set -euo pipefail
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"

# ══════════════════════════════════════════════════════════════════════════════
# CONFIGURATION  (edit before running)
# ══════════════════════════════════════════════════════════════════════════════

ALIGN_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/alignments/Mammals_cds"
DEDUP_METADATA="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/taxa_info/assemblies_and_species_mammals_merged.tsv"
# Pre-generated species-level dedup map (output of build_species_dedup_map.py).
DEDUP_SPECIES_MAP="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/taxa_info/species_dedup_map.tsv"
TAXIDS="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/taxa_info/taxid_species_family_mammals.tsv"

OUT_DIR="${ROOT_DIR}/test/output/test_subset_$(date +%Y%m%d_%H%M%S)"
WORK_TMPDIR="${ROOT_DIR}/test/tmp/test_subset"

# Stratified sample sizes
N_ENST=50
N_NM=50
N_XM=100     # intentionally oversample XM_ to evaluate the iterative chi2

SEED=42     # set to "" for non-deterministic
NCPUS=4

# Pipeline flags — mirrors what the production run uses
# -b  BMGE trimming + protein projection
# -q  iterative chi-square prefilter (0.chisq_test.sh → chisq_iter.py)
# -d  assembly-quality deduplication
# -m  post-loop metadata + quality report
# -p  IQ-TREE2 per-gene ML trees (set to false to skip for faster testing)
RUN_IQTREE=false   # change to true to include tree inference

# ══════════════════════════════════════════════════════════════════════════════

# ── Parse optional CLI overrides ─────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
    case "$1" in
        --seed)   SEED="$2";  shift 2 ;;
        --ncpus)  NCPUS="$2"; shift 2 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

PYTHON_BIN="${PYTHON_BIN:-python}"
mkdir -p "$WORK_TMPDIR" "$OUT_DIR"

GENE_LIST_FILE="${WORK_TMPDIR}/test_gene_list.txt"

# ── Select genes ──────────────────────────────────────────────────────────────
echo "Selecting test genes (ENST=${N_ENST}, NM_=${N_NM}, XM_=${N_XM}, seed=${SEED:-random})…"
"$PYTHON_BIN" scripts/local/select_test_genes.py \
    --align_dir "$ALIGN_DIR" \
    --n_enst    "$N_ENST" \
    --n_nm      "$N_NM" \
    --n_xm      "$N_XM" \
    ${SEED:+--seed "$SEED"} \
    --output    "$GENE_LIST_FILE"

N_GENES=$(wc -l < "$GENE_LIST_FILE" | tr -d ' ')
echo "Gene list: ${N_GENES} genes → ${GENE_LIST_FILE}"

# ── Build pipeline flags ──────────────────────────────────────────────────────
PIPELINE_FLAGS=(-b -q -d "$DEDUP_METADATA" -e "$DEDUP_SPECIES_MAP" -t "$TAXIDS" -m)
$RUN_IQTREE && PIPELINE_FLAGS+=(-p)

# ── Run pipeline ──────────────────────────────────────────────────────────────
echo ""
echo "════════════════════════════════════════════════════════"
echo " Pipeline test run"
echo " Genes   : ${N_GENES}"
echo " Out dir : ${OUT_DIR}"
echo " Flags   : ${PIPELINE_FLAGS[*]}"
echo " CPUs    : ${NCPUS}"
echo "════════════════════════════════════════════════════════"
echo ""

bash Protein-coding_MSA_generation.sh \
    "${PIPELINE_FLAGS[@]}" \
    "$ALIGN_DIR" "$OUT_DIR" "$WORK_TMPDIR" "$NCPUS" \
    "$GENE_LIST_FILE"

echo ""
echo "Done. Results in: ${OUT_DIR}"
echo "Quality report : ${OUT_DIR}/reports/"
