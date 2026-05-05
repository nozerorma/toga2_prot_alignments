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
# File: SBATCH_run_gene_trees_mammals.sh
#
# Submits a single SLURM job that generates fixed-topology per-gene trees
# with codeML (PAML) for the mammals dataset.
#
# The master species tree is pruned to the taxa in each alignment; branch
# lengths are estimated with codeML runmode=-2.
#
# Prerequisite: the MSA array + species-tree jobs must have completed so that
#   <OUT_DIR>/TRIM/        — BMGE-trimmed alignments (.fa)
#   <OUT_DIR>/SPECIES_TREE/astral_zoonomia/species_tree.rooted.nwk
#                          — rooted Zoonomia-constrained ASTRAL tree
# both exist.  The Zoonomia-constrained tree is used as the master species
# tree; fall back to the raw ASTRAL tree if not available (edit SPECIES_TREE).
#
# Usage:
#   1. Edit the CONFIGURATION block below.
#   2. bash SBATCH_run_gene_trees_mammals.sh
#

mkdir -p Slurm

# ══════════════════════════════════════════════════════════════════════════════
# CONFIGURATION  (edit before submitting)
# ══════════════════════════════════════════════════════════════════════════════

OUT_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/alignments/Mammals_BMGE"

# Directory containing the BMGE-trimmed .fa alignments (codeML input)
ALIGN_DIR="${OUT_DIR}/TRIM"

# Rooted master species tree — Zoonomia-constrained ASTRAL (preferred)
# Switch to astral/species_tree.rooted.nwk if the Zoonomia run is missing
SPECIES_TREE="${OUT_DIR}/SPECIES_TREE/astral_zoonomia/species_tree.rooted.nwk"

NCPUS=16      # Parallel codeML jobs (GNU parallel --jobs inside the script)
MEM="64G"
SEQTYPE=2     # 1=codon, 2=protein (default: 2 — BMGE outputs protein projections)

# ══════════════════════════════════════════════════════════════════════════════

# ── Sanity checks ─────────────────────────────────────────────────────────────
[ -d "$ALIGN_DIR" ] || {
    echo "ERROR: ALIGN_DIR not found: $ALIGN_DIR" >&2
    echo "       Run the MSA array job (-b) first." >&2
    exit 1
}

[ -f "$SPECIES_TREE" ] || {
    echo "ERROR: Species tree not found: $SPECIES_TREE" >&2
    echo "       Run the species-tree job (-s) first, or update SPECIES_TREE." >&2
    exit 1
}

N_FA=$(find "$ALIGN_DIR" -maxdepth 1 -name "*.fa" | wc -l)
echo "Found ${N_FA} alignment files in ${ALIGN_DIR}."
[ "$N_FA" -gt 0 ] || { echo "ERROR: No .fa files found." >&2; exit 1; }

# ── Job: codeML per-gene trees ────────────────────────────────────────────────
submit_gene_trees_job() {
    sbatch --parsable <<EOF
#!/bin/bash
#SBATCH --job-name=gtree-codeml-mammals
#SBATCH --partition=haswell
#SBATCH -t 120:00:00
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=${NCPUS}
#SBATCH --mem=${MEM}
#SBATCH -e Slurm/slurm-%j.err
#SBATCH -o Slurm/slurm-%j.out
#SBATCH --mail-type=START,END,FAIL
#SBATCH --mail-user=miguel.ramon@upf.edu

module load modulepath/haswell
module load Miniconda3
module load parallel

source /homes/users/mramon/.bashrc
conda deactivate
conda activate bmge

echo "======================================================"
echo " JOB ID        : \${SLURM_JOB_ID}"
echo " STEP          : codeML per-gene trees (mammals)"
echo " ALIGN_DIR     : ${ALIGN_DIR}"
echo " SPECIES_TREE  : ${SPECIES_TREE}"
echo " OUT_DIR       : ${OUT_DIR}"
echo " NCPUS         : ${NCPUS}"
echo " SEQTYPE       : ${SEQTYPE}"
echo " NODE          : \$(hostname)"
echo "======================================================"

bash scripts/6.generate_gene_trees_codeml.sh \\
    "${ALIGN_DIR}" \\
    "${SPECIES_TREE}" \\
    "${OUT_DIR}" \\
    "${NCPUS}" \\
    "${SEQTYPE}"
EOF
}

# ── Submit ────────────────────────────────────────────────────────────────────
job_id=$(submit_gene_trees_job)
echo "Submitted codeML gene-trees job : ${job_id}  (mammals, ${N_FA} alignments)"
echo ""
echo "Monitor with : squeue -u \$USER"
echo "codeML log   : ${OUT_DIR}/logs/CODEML/codeml-*.log"
echo "Output dir   : ${OUT_DIR}/GENE_TREES_CODEML/"
echo "SLURM logs   : Slurm/slurm-${job_id}.err / .out"
