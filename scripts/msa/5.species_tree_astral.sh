#!/bin/bash

#
# scripts/5.species_tree_astral.sh
#
# Build a coalescent-aware species tree with ASTRAL-IV.
# Collects all IQ-TREE2 gene trees from the TREES/ directory,
# merges them into a single file, and runs ASTRAL-IV.
# Optionally roots the output tree on a specified outgroup (or midpoint).
# Optionally uses a fully resolved reference tree as a backbone constraint
# (e.g. the Zoonomia 241-mammal tree) to place additional taxa.
#
# Usage:
#   bash scripts/5.species_tree_astral.sh <out_dir> [outgroup] [constraint_tree] [threads] [subdir]
#
# Arguments:
#   out_dir          Base output directory
#   outgroup         Comma-separated outgroup tip labels for rooting (default: midpoint).
#                    Use assembly names as they appear in the gene trees, e.g.:
#                      "HLornAna1,HLtacAcu1"
#                    A single taxon is also passed to ASTRAL-IV's --root for accurate
#                    branch length estimation (CASTLES-II).
#   constraint_tree  Path to a fully resolved reference species tree (optional).
#                    ASTRAL-IV will place any taxa absent from this tree onto it.
#                    Use this with the Zoonomia tree to add new assemblies.
#   threads          Number of CPU threads for ASTRAL-IV (default: 4).
#   subdir           Output subdirectory name under SPECIES_TREE/ (default: astral).
#                    Use "astral_zoonomia" when running with a Zoonomia constraint so
#                    raw and constrained outputs do not collide.
#
# Inputs  (expected under <out_dir>/TREES/):
#   *.treefile   — per-gene ML trees produced by scripts/2.generate_phylogeny.sh
#
# Outputs (written to <out_dir>/SPECIES_TREE/<subdir>/):
#   gene_trees.nwk            — all gene trees concatenated (input to ASTRAL-IV)
#   species_tree.nwk          — ASTRAL-IV species tree (unrooted)
#   species_tree.unrooted.nwk — explicit copy of unrooted tree
#   species_tree.rooted.nwk   — rooted on outgroup (or midpoint)
#   astral.log                — full ASTRAL-IV log
#
# Notes:
#   - ASTRAL-IV must be on PATH as "astral4".
#     Fallback: "astral" or "astral-pro" (ASTRAL-III) if astral4 is not found.
#   - Branch lengths are in substitution-per-site units (CASTLES-II, ASTRAL-IV)
#     or coalescent units (ASTRAL-III fallback).
#   - Local posterior support values are annotated on internal nodes.
#   - When a constraint tree is given (-c), ASTRAL-IV places taxa missing from the
#     reference onto the existing topology without modifying resolved relationships.
#

RUN_ID=$(date +"%Y%m%d")

OUT_DIR=${1}              # Base output directory
OUTGROUP=${2:-""}         # Comma-separated outgroup taxa for rooting (optional)
CONSTRAINT_TREE=${3:-""}  # Path to fully resolved backbone tree (optional)
THREADS=${4:-4}           # CPU threads for ASTRAL-IV
SUBDIR=${5:-"astral"}     # Output subdir under SPECIES_TREE/ (astral or astral_zoonomia)

TREES_DIR="${OUT_DIR}/TREES"
ASTRAL_DIR="${OUT_DIR}/SPECIES_TREE/${SUBDIR}"
LOGDIR="${OUT_DIR}/logs/ASTRAL"
mkdir -p "$ASTRAL_DIR" "$LOGDIR"

GENE_TREES_FILE="${ASTRAL_DIR}/gene_trees.nwk"
SPECIES_TREE_OUT="${ASTRAL_DIR}/species_tree.nwk"

# ── Collect gene trees ────────────────────────────────────────────────────────
if [ ! -d "$TREES_DIR" ]; then
    echo "ERROR: TREES directory not found at ${TREES_DIR}."
    echo "       Run the pipeline with -p first to generate gene trees."
    exit 1
fi

N_TREES=$(find "$TREES_DIR" -name "*.treefile" | wc -l)
echo "Found ${N_TREES} gene tree(s) in ${TREES_DIR}"

MIN_TREES=10
if [ "$N_TREES" -lt "$MIN_TREES" ]; then
    echo "ERROR: Only ${N_TREES} gene trees found (minimum required: ${MIN_TREES})."
    echo "       Ensure -p was run and IQ-TREE2 completed successfully."
    exit 1
fi

find "$TREES_DIR" -name "*.treefile" -not -empty | sort | xargs cat > "$GENE_TREES_FILE"
echo "Merged ${N_TREES} gene trees → ${GENE_TREES_FILE}"

# ── Validate constraint tree ──────────────────────────────────────────────────
if [ -n "$CONSTRAINT_TREE" ]; then
    if [ ! -f "$CONSTRAINT_TREE" ]; then
        echo "ERROR: Constraint tree not found: ${CONSTRAINT_TREE}"
        exit 1
    fi
    echo "Using constraint tree: ${CONSTRAINT_TREE}"
fi

# ── Resolve ASTRAL command ────────────────────────────────────────────────────
if command -v astral4 &>/dev/null; then
    ASTRAL_VERSION="4"
    ASTRAL_CMD="astral4"
elif command -v astral &>/dev/null; then
    ASTRAL_VERSION="3"
    ASTRAL_CMD="astral"
    echo "WARNING: astral4 not found on PATH. Falling back to ASTRAL-III (astral)."
    echo "         Constraint tree (-c) and --root options require ASTRAL-IV."
elif command -v astral-pro &>/dev/null; then
    ASTRAL_VERSION="3"
    ASTRAL_CMD="astral-pro"
    echo "WARNING: astral4 not found on PATH. Falling back to astral-pro."
    echo "         Constraint tree (-c) and --root options require ASTRAL-IV."
else
    echo "ERROR: ASTRAL not found on PATH."
    echo "       Install ASTRAL-IV: conda install -c bioconda aster"
    echo "       or build from source: https://github.com/chaoszhang/ASTER"
    exit 1
fi

# ── Build ASTRAL-IV arguments ─────────────────────────────────────────────────
ASTRAL_ARGS=()

if [ "$ASTRAL_VERSION" = "4" ]; then
    # Threading (ASTRAL-IV supports -t)
    ASTRAL_ARGS+=(-t "$THREADS")

    # Constraint / backbone tree for placing new taxa on a resolved reference
    if [ -n "$CONSTRAINT_TREE" ]; then
        ASTRAL_ARGS+=(-c "$CONSTRAINT_TREE")
    fi

    # Pass single outgroup to ASTRAL-IV for accurate CASTLES-II branch lengths
    if [ -n "$OUTGROUP" ] && [[ "$OUTGROUP" != *","* ]]; then
        ASTRAL_ARGS+=(--root "$OUTGROUP")
    fi

    # ASTRAL-IV: output then positional input
    ASTRAL_ARGS+=(-o "$SPECIES_TREE_OUT" "$GENE_TREES_FILE")
else
    # ASTRAL-III fallback: uses -i flag
    ASTRAL_ARGS+=(-i "$GENE_TREES_FILE" -o "$SPECIES_TREE_OUT")

    if [ -n "$CONSTRAINT_TREE" ]; then
        echo "WARNING: Constraint tree (-c) ignored — requires ASTRAL-IV."
    fi
fi

# ── Run ASTRAL ────────────────────────────────────────────────────────────────
if [ -f "$SPECIES_TREE_OUT" ]; then
    echo "ASTRAL species tree already exists. Skipping."
else
    echo "Running ASTRAL-${ASTRAL_VERSION} on ${N_TREES} gene trees (threads: ${THREADS}) ..."
    (
        $ASTRAL_CMD "${ASTRAL_ARGS[@]}" 2>&1
    ) | tee "${LOGDIR}/astral-${RUN_ID}.log"

    echo "ASTRAL species tree → ${SPECIES_TREE_OUT}"
fi

# ── Produce rooted and unrooted outputs ───────────────────────────────────────
UNROOTED_OUT="${ASTRAL_DIR}/species_tree.unrooted.nwk"
ROOTED_OUT="${ASTRAL_DIR}/species_tree.rooted.nwk"

if [ ! -f "$SPECIES_TREE_OUT" ]; then
    echo "ERROR: ASTRAL output not found: ${SPECIES_TREE_OUT}"
    exit 1
fi

# Copy native ASTRAL output as the explicit unrooted file
cp "$SPECIES_TREE_OUT" "$UNROOTED_OUT"
echo "Unrooted species tree → ${UNROOTED_OUT}"

# Root using dendropy (outgroup or midpoint)
python3 - "$SPECIES_TREE_OUT" "${OUTGROUP}" "$ROOTED_OUT" <<'PYEOF'
import dendropy
import sys

in_path  = sys.argv[1]
outgroup_str = sys.argv[2].strip()
out_path = sys.argv[3]

tree = dendropy.Tree.get(path=in_path, schema='newick', preserve_underscores=True)

if outgroup_str:
    outgroups = [t.strip() for t in outgroup_str.split(',')]
    present = [t for t in outgroups
               if tree.find_node_with_taxon_label(t) is not None]
    if present:
        print(f"Rooting on outgroup: {present}")
        if len(present) == 1:
            mrca = tree.find_node_with_taxon_label(present[0])
        else:
            mrca = tree.mrca(taxon_labels=present)
        tree.reroot_at_edge(mrca.edge, update_bipartitions=False)
    else:
        print(f"WARNING: Outgroup taxa not found in tree ({outgroups}). Falling back to midpoint.")
        tree.reroot_at_midpoint(update_bipartitions=False)
else:
    print("No outgroup specified. Using midpoint rooting.")
    tree.reroot_at_midpoint(update_bipartitions=False)

tree.write(path=out_path, schema='newick',
           suppress_rooting=False,
           suppress_internal_node_labels=True)
print(f"Rooted species tree written -> {out_path}")
PYEOF

echo "Rooted species tree  → ${ROOTED_OUT}"
