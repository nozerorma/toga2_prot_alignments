#!/bin/bash

#
# scripts/4.species_tree_concat.sh
#
# Build a species tree by running IQ-TREE2 on a concatenated supermatrix
# produced by scripts/3.concatenate_alis.py.
# Optionally applies a backbone constraint tree (e.g. Zoonomia) to guide
# topology, pruned to the species in the supermatrix.
#
# Usage:
#   bash scripts/4.species_tree_concat.sh <prot_dir> <out_dir> [ncpus] [constraint_tree]
#
# Arguments:
#   prot_dir         Protein alignment directory (input to concatenation script)
#   out_dir          Base output directory
#   ncpus            Threads for IQ-TREE2 (default: AUTO)
#   constraint_tree  Optional backbone constraint tree (Newick or Nexus).
#                    If provided, pruned to supermatrix species and passed to
#                    IQ-TREE2 via -g flag.
#
# Inputs  (expected under <out_dir>/SPECIES_TREE/concat/):
#   supermatrix.fa    — concatenated protein alignment
#   partitions.txt    — per-gene partition definitions
#
# Outputs (written to <out_dir>/SPECIES_TREE/concat/):
#   species_tree.treefile    — best-scoring ML species tree (Newick)
#   species_tree.unrooted.nwk — explicit unrooted copy
#   species_tree.rooted.nwk  — midpoint-rooted tree
#   species_tree.iqtree      — full IQ-TREE2 report
#   species_tree.log         — IQ-TREE2 run log
#
# Model strategy:
#   -m MFP+MERGE  per-partition model selection with greedy partition merging
#   -B 1000       ultrafast bootstrap
#

RUN_ID=$(date +"%Y%m%d")

PROT_DIR=${1}                # Protein alignment directory (input to concatenation)
OUT_DIR=${2}                 # Base output directory
NCPUS=${3:-AUTO}             # Threads for IQ-TREE2 (AUTO = let IQ-TREE2 decide)
CONSTRAINT_TREE=${4:-""}     # Optional backbone constraint tree path

IQTREE_CONCAT_MODEL=${IQTREE_CONCAT_MODEL:-MFP+MERGE}
IQTREE_CONCAT_BOOTSTRAP=${IQTREE_CONCAT_BOOTSTRAP:-1000}
IQTREE_CONCAT_THREADS=${IQTREE_CONCAT_THREADS:-$NCPUS}
# Partition mode flag passed to IQ-TREE2 before the partition file:
#   -Q  linked edge lengths across partitions (10-20× less RAM than -p; default)
#   -p  fully independent edge lengths per partition (highest accuracy, highest RAM)
# Set IQTREE_CONCAT_PARTITION_FLAG="" to disable partitioning entirely (single model).
IQTREE_CONCAT_PARTITION_FLAG=${IQTREE_CONCAT_PARTITION_FLAG:--Q}

CONCAT_DIR="${OUT_DIR}/SPECIES_TREE/concat"
LOGDIR="${OUT_DIR}/logs/CONCAT"
mkdir -p "$CONCAT_DIR" "$LOGDIR"

# ── Step 1: build supermatrix ─────────────────────────────────────────────────
SUPERMATRIX="${CONCAT_DIR}/supermatrix.fa"
PARTITIONS="${CONCAT_DIR}/partitions.txt"

if [ -f "$SUPERMATRIX" ] && [ -f "$PARTITIONS" ]; then
    echo "Supermatrix already exists. Skipping concatenation."
else
    echo "Building supermatrix from ${PROT_DIR} ..."
    python scripts/4.concatenate_alis.py "$PROT_DIR" "$CONCAT_DIR"
fi

# ── Step 2: (optional) prune constraint tree to supermatrix species ───────────
CONSTRAINT_FLAG=""
if [ -n "$CONSTRAINT_TREE" ]; then
    if [ ! -f "$CONSTRAINT_TREE" ]; then
        echo "WARNING: Constraint tree not found: ${CONSTRAINT_TREE}. Proceeding without constraint."
    else
        echo "Constraint tree provided: ${CONSTRAINT_TREE}"
        echo "Extracting species from supermatrix ..."

        SPECIES_TMPFILE=$(mktemp /tmp/supermatrix_species_XXXXXX.txt)
        grep "^>" "$SUPERMATRIX" | sed 's/>//' > "$SPECIES_TMPFILE"
        N_SP=$(wc -l < "$SPECIES_TMPFILE")
        echo "  ${N_SP} species in supermatrix."

        echo "Pruning constraint tree to supermatrix species ..."
        python scripts/4b.prune_reference_tree.py \
            --tree    "$CONSTRAINT_TREE" \
            --keep    "$SPECIES_TMPFILE" \
            --out_dir "$CONCAT_DIR" \
            --prefix  constraint_backbone \
            2>&1 | tee -a "${LOGDIR}/iqtree-concat-${RUN_ID}.log"

        rm -f "$SPECIES_TMPFILE"

        CONSTRAINT_UNROOTED="${CONCAT_DIR}/constraint_backbone.unrooted.nwk"
        if [ -f "$CONSTRAINT_UNROOTED" ]; then
            CONSTRAINT_FLAG="-g ${CONSTRAINT_UNROOTED}"
            echo "Constraint backbone → ${CONSTRAINT_UNROOTED}"
        else
            echo "WARNING: Constraint pruning failed. Proceeding without constraint."
        fi
    fi
fi

# ── Step 3: IQ-TREE2 on supermatrix with partition model ─────────────────────
TREE_PREFIX="${CONCAT_DIR}/species_tree"

if [ -f "${TREE_PREFIX}.treefile" ]; then
    echo "Concatenation species tree already exists. Skipping IQ-TREE2."
else
    # Build partition argument array (-Q/-p + file, or empty for single model)
    PARTITION_ARGS=()
    if [ -n "$IQTREE_CONCAT_PARTITION_FLAG" ]; then
        PARTITION_ARGS=("$IQTREE_CONCAT_PARTITION_FLAG" "$PARTITIONS")
    fi

    echo "Running IQ-TREE2 on supermatrix (partition=${IQTREE_CONCAT_PARTITION_FLAG:-none}, model=${IQTREE_CONCAT_MODEL}, boots=${IQTREE_CONCAT_BOOTSTRAP}) ..."
    (
        iqtree \
            -s "$SUPERMATRIX" \
            "${PARTITION_ARGS[@]}" \
            -m "$IQTREE_CONCAT_MODEL" \
            -B "$IQTREE_CONCAT_BOOTSTRAP" \
            -T "$IQTREE_CONCAT_THREADS" \
            $CONSTRAINT_FLAG \
            --prefix "$TREE_PREFIX" \
            --redo \
            -quiet
    ) >> "${LOGDIR}/iqtree-concat-${RUN_ID}.log" 2>&1

    echo "Concatenation species tree → ${TREE_PREFIX}.treefile"
fi

# ── Step 4: Produce rooted and unrooted Newick outputs ───────────────────────
TREEFILE="${TREE_PREFIX}.treefile"
UNROOTED_OUT="${TREE_PREFIX}.unrooted.nwk"
ROOTED_OUT="${TREE_PREFIX}.rooted.nwk"

if [ ! -f "$TREEFILE" ]; then
    echo "ERROR: IQ-TREE2 treefile not found: ${TREEFILE}"
    exit 1
fi

if [ ! -f "$UNROOTED_OUT" ]; then
    cp "$TREEFILE" "$UNROOTED_OUT"
    echo "Unrooted species tree → ${UNROOTED_OUT}"
fi

if [ ! -f "$ROOTED_OUT" ]; then
    python3 - "$TREEFILE" "$ROOTED_OUT" <<'PYEOF'
import dendropy
import sys

in_path  = sys.argv[1]
out_path = sys.argv[2]

tree = dendropy.Tree.get(path=in_path, schema='newick', preserve_underscores=True)
tree.reroot_at_midpoint(update_bipartitions=False)
tree.write(path=out_path, schema='newick',
           suppress_rooting=False,
           suppress_internal_node_labels=True)
print(f"Rooted (midpoint) species tree written -> {out_path}")
PYEOF

    echo "Rooted species tree  → ${ROOTED_OUT}"
fi
