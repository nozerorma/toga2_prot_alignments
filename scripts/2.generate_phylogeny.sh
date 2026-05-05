#!/bin/bash

#
# scripts/2.generate_phylogeny.sh
#
# Run IQ-TREE2 ML phylogeny inference on a BMGE-filtered codon alignment.
#
# Usage: bash scripts/2.generate_phylogeny.sh <codon_alignment.fa> <output_dir>
#
# Outputs (all under <output_dir>/TREES/<gene_name>.*):
#   .treefile   — best-scoring ML tree (Newick)
#   .iqtree     — full IQ-TREE report
#   .log        — IQ-TREE run log
#   .ckp.gz     — checkpoint (allows --redo re-runs)
#

RUN_ID=$(date +"%Y%m%d")

input_codon=${1}   # Codon .fa from TRIM/
OUT_DIR=${2}       # Base output directory (same as passed to 1.produce_prot.sh)

IQTREE_MODEL=${IQTREE_MODEL:-TEST}
IQTREE_BOOTSTRAP=${IQTREE_BOOTSTRAP:-1000}
IQTREE_THREADS=${IQTREE_THREADS:-AUTO}

ali_name=$(basename "$input_codon" .fa)
logdir="${OUT_DIR}/logs/IQTREE"

mkdir -p "$logdir" "${OUT_DIR}/TREES"

echo "Running IQ-TREE2 on $input_codon"

# Filter out all-gap / all-N sequences before running IQ-TREE
# (safety net for sequences that lost all data after BMGE trimming)
clean_input=$(mktemp --suffix=".fa")
python3 - "$input_codon" "$clean_input" <<'PYEOF'
import sys
from Bio import SeqIO
valid = [r for r in SeqIO.parse(sys.argv[1], "fasta")
         if set(str(r.seq).upper()) - {'-', 'N', '?', 'X'}]
SeqIO.write(valid, sys.argv[2], "fasta")
PYEOF

# Use a .running prefix for atomicity — only rename to final on success
RUNNING_PREFIX="${OUT_DIR}/TREES/${ali_name}.running"
FINAL_PREFIX="${OUT_DIR}/TREES/${ali_name}"

iqtree \
    -s "$clean_input" \
    -m "$IQTREE_MODEL" \
    -B "$IQTREE_BOOTSTRAP" \
    -T "$IQTREE_THREADS" \
    --prefix "$RUNNING_PREFIX" \
    --redo \
    -quiet \
    >> "${logdir}/iqtree-${RUN_ID}.log" 2>&1
IQTREE_EXIT=$?

# Remove temp FASTA regardless of outcome
rm -f "$clean_input"

if [ "$IQTREE_EXIT" -eq 0 ] && [ -f "${RUNNING_PREFIX}.treefile" ]; then
    for f in "${RUNNING_PREFIX}".*; do
        suffix="${f#${RUNNING_PREFIX}}"
        mv "$f" "${FINAL_PREFIX}${suffix}"
    done
    echo "IQ-TREE2 completed for $ali_name"
else
    rm -f "${RUNNING_PREFIX}".*
    echo "ERROR: IQ-TREE2 failed for ${ali_name} (exit: ${IQTREE_EXIT})" >&2
    exit 1
fi
