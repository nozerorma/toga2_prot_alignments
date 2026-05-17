#!/bin/bash

#
# scripts/6.generate_gene_trees_codeml.sh
#
# Generate fixed-topology gene trees using codeML (PAML) by pruning a
# master species tree to the taxa present in each alignment and running
# codeML in branch-length estimation mode (runmode=-2).
#
# Usage:
#   bash scripts/6.generate_gene_trees_codeml.sh \
#       <align_dir> <species_tree> <out_dir> [ncpus] [seqtype]
#
# Arguments:
#   align_dir     Directory containing .fa alignment files
#   species_tree  Rooted master species tree in Newick format
#                   (tip labels must match FASTA headers)
#   out_dir       Base output directory
#   ncpus         Number of parallel jobs (default: 4)
#   seqtype       1=codon, 2=protein (default: 2)
#
# Outputs:
#   <out_dir>/GENE_TREES_CODEML/<gene>.nwk   — per-gene tree with branch lengths
#
# Log:
#   <out_dir>/logs/CODEML/codeml-<RUN_ID>.log
#
# Dependencies:
#   - codeml (PAML) on PATH or in common conda install paths
#   - WAG rate matrix file (searched in common PAML data directories)
#   - GNU parallel
#   - Python 3 with dendropy (scripts/local/run_codeml_per_gene.py)
#

RUN_ID=$(date +"%Y%m%d%H%M%S")

ALIGN_DIR=${1}
SPECIES_TREE=${2}
OUT_DIR=${3}
NCPUS=${4:-4}
SEQTYPE=${5:-2}

CODEML_DIR="${OUT_DIR}/GENE_TREES_CODEML"
LOGDIR="${OUT_DIR}/logs/CODEML"
mkdir -p "$CODEML_DIR" "$LOGDIR"

LOGFILE="${LOGDIR}/codeml-${RUN_ID}.log"

# ── Validate inputs ───────────────────────────────────────────────────────────
if [ -z "$ALIGN_DIR" ] || [ ! -d "$ALIGN_DIR" ]; then
    echo "ERROR: align_dir not found: ${ALIGN_DIR}" | tee -a "$LOGFILE"
    exit 1
fi

if [ -z "$SPECIES_TREE" ] || [ ! -f "$SPECIES_TREE" ]; then
    echo "ERROR: species_tree not found: ${SPECIES_TREE}" | tee -a "$LOGFILE"
    exit 1
fi

echo "align_dir:    ${ALIGN_DIR}"  | tee -a "$LOGFILE"
echo "species_tree: ${SPECIES_TREE}" | tee -a "$LOGFILE"
echo "out_dir:      ${OUT_DIR}"    | tee -a "$LOGFILE"
echo "ncpus:        ${NCPUS}"      | tee -a "$LOGFILE"
echo "seqtype:      ${SEQTYPE}"    | tee -a "$LOGFILE"

# ── Find codeml binary ────────────────────────────────────────────────────────
CODEML_BIN=""

if command -v codeml &>/dev/null; then
    CODEML_BIN=$(command -v codeml)
else
    # Search common conda/micromamba paths
    for candidate in \
        ~/micromamba/envs/*/bin/codeml \
        ~/miniconda3/envs/*/bin/codeml \
        ~/anaconda3/envs/*/bin/codeml \
        /usr/local/bin/codeml \
        /usr/bin/codeml
    do
        # Expand glob
        for f in $candidate; do
            if [ -x "$f" ]; then
                CODEML_BIN="$f"
                break 2
            fi
        done
    done
fi

if [ -z "$CODEML_BIN" ]; then
    echo "ERROR: codeml binary not found. Install PAML (conda install -c bioconda paml)." | tee -a "$LOGFILE"
    exit 1
fi

echo "codeml binary: ${CODEML_BIN}" | tee -a "$LOGFILE"
# Ensure codeml is on PATH for subprocesses
export PATH="$(dirname "$CODEML_BIN"):${PATH}"

# ── Find WAG rate file ────────────────────────────────────────────────────────
WAG_DAT=""

if [ "$SEQTYPE" -eq 2 ]; then
    CODEML_BIN_DIR=$(dirname "$CODEML_BIN")

    for candidate in \
        "${CODEML_BIN_DIR}/../share/paml/dat/wag.dat" \
        "${CODEML_BIN_DIR}/../share/paml4/dat/wag.dat" \
        /usr/share/paml/dat/wag.dat \
        /usr/local/share/paml/dat/wag.dat
    do
        if [ -f "$candidate" ]; then
            WAG_DAT=$(realpath "$candidate")
            break
        fi
    done

    # Also search conda envs
    if [ -z "$WAG_DAT" ]; then
        for candidate in \
            ~/micromamba/envs/*/share/paml/dat/wag.dat \
            ~/miniconda3/envs/*/share/paml/dat/wag.dat \
            ~/anaconda3/envs/*/share/paml/dat/wag.dat
        do
            for f in $candidate; do
                if [ -f "$f" ]; then
                    WAG_DAT=$(realpath "$f")
                    break 2
                fi
            done
        done
    fi

    if [ -z "$WAG_DAT" ]; then
        echo "ERROR: WAG rate matrix file (wag.dat) not found." | tee -a "$LOGFILE"
        echo "       Set WAG_DAT env var or install PAML properly." | tee -a "$LOGFILE"
        exit 1
    fi
    echo "WAG rate file: ${WAG_DAT}" | tee -a "$LOGFILE"
else
    WAG_DAT="none"
    echo "seqtype=1 (codon): WAG rate file not needed." | tee -a "$LOGFILE"
fi

# ── Count alignments ──────────────────────────────────────────────────────────
N_ALI=$(find "$ALIGN_DIR" -maxdepth 1 -name "*.fa" | wc -l)
echo "Found ${N_ALI} alignment files in ${ALIGN_DIR}" | tee -a "$LOGFILE"

if [ "$N_ALI" -eq 0 ]; then
    echo "ERROR: No .fa files found in ${ALIGN_DIR}." | tee -a "$LOGFILE"
    exit 1
fi

# ── Run per-gene codeML via GNU parallel ──────────────────────────────────────
echo "Launching codeML on ${N_ALI} genes with ${NCPUS} parallel jobs ..." | tee -a "$LOGFILE"

RUN_SCRIPT="$(dirname "$0")/local/run_codeml_per_gene.py"
if [ ! -f "$RUN_SCRIPT" ]; then
    # Try relative to the calling script's location
    RUN_SCRIPT="scripts/local/run_codeml_per_gene.py"
fi

if [ ! -f "$RUN_SCRIPT" ]; then
    echo "ERROR: run_codeml_per_gene.py not found at: ${RUN_SCRIPT}" | tee -a "$LOGFILE"
    exit 1
fi

find "$ALIGN_DIR" -maxdepth 1 -name "*.fa" | sort | \
    parallel --jobs "$NCPUS" \
    python3 "$RUN_SCRIPT" {} "$SPECIES_TREE" "$CODEML_DIR" "$SEQTYPE" "$WAG_DAT" \
    2>&1 | tee -a "$LOGFILE"

# ── Summary ───────────────────────────────────────────────────────────────────
N_DONE=$(find "$CODEML_DIR" -maxdepth 1 -name "*.nwk" | wc -l)
echo "" | tee -a "$LOGFILE"
echo "codeML gene trees complete: ${N_DONE} / ${N_ALI}" | tee -a "$LOGFILE"
echo "Output directory: ${CODEML_DIR}" | tee -a "$LOGFILE"
echo "Log: ${LOGFILE}"
