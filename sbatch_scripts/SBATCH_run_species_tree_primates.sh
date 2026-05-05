#!/bin/bash
#
# SBATCH_run_species_tree_primates.sh
#
# Re-submits only the species-tree stages for a primates run whose per-gene
# trees (TREES/) already exist.
#
# Single job:
#   Kuderna tree reconciliation + raw ASTRAL coalescent species tree
#
# Usage:
#   1. Edit the CONFIGURATION block.
#   2. bash SBATCH_run_species_tree_primates.sh
#

mkdir -p Slurm

# ══════════════════════════════════════════════════════════════════════════════
# CONFIGURATION  (edit before submitting)
# ══════════════════════════════════════════════════════════════════════════════

ALIGN_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/alignments/Primates_cds"
OUT_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/alignments/Primates_BMGE"
WORK_TMPDIR="/data/samanthafs/scratch/lab_anavarro/mramon/3.Work_dirs/Alignment_generation/primates/tmp"

# Kuderna primate tree inputs
KUDERNA_TREE="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/external_phylogenies/primates_233_fossil-cal.tree"
TAXID_TSV="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/taxa_info/taxid_species_family_primates.tsv"

# Outgroup assembly name(s) for ASTRAL rooting (comma-separated; leave empty for midpoint)
ASTRAL_OUTGROUP=""

NCPUS=16       # CPUs for ASTRAL-IV
MEM="64G"

# ══════════════════════════════════════════════════════════════════════════════

# Sanity checks
[ -d "$OUT_DIR/TREES" ] || { echo "ERROR: TREES/ not found in $OUT_DIR — run per-gene step first." >&2; exit 1; }
[ -f "$KUDERNA_TREE" ]  || { echo "ERROR: Kuderna tree not found: $KUDERNA_TREE" >&2; exit 1; }
[ -f "$TAXID_TSV" ]     || { echo "ERROR: Taxid TSV not found: $TAXID_TSV" >&2; exit 1; }

N_TREES=$(find "$OUT_DIR/TREES" -name "*.treefile" | wc -l)
echo "Found ${N_TREES} gene trees in ${OUT_DIR}/TREES."
[ "$N_TREES" -gt 0 ] || { echo "ERROR: No gene trees found." >&2; exit 1; }

# ── Job: Kuderna reconciliation + raw ASTRAL ─────────────────────────────────
submit_speciestree_job() {
    sbatch --parsable <<EOF
#!/bin/bash
#SBATCH --job-name=msa-kuderna-astral
#SBATCH --partition=haswell
#SBATCH -t 24:00:00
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
echo " STEP          : Kuderna reconciliation + ASTRAL"
echo " OUT_DIR       : ${OUT_DIR}"
echo " NCPUS         : ${NCPUS}"
echo " NODE          : \$(hostname)"
echo "======================================================"

echo "── Kuderna reconciliation ──"
export WORK_TMPDIR="${WORK_TMPDIR}"
# bash scripts/4b.species_tree_kuderna.sh \\
#     "${KUDERNA_TREE}" \\
#     "${OUT_DIR}" \\
#     "${ALIGN_DIR}" \\
#     "${TAXID_TSV}"

echo "── Raw ASTRAL coalescent species tree ──"
bash scripts/5.species_tree_astral.sh \\
    "${OUT_DIR}" "${ASTRAL_OUTGROUP}" "" "${NCPUS}" "astral"
EOF
}

# ── Submit ────────────────────────────────────────────────────────────────────
job_id=$(submit_speciestree_job)
echo "Submitted species-tree job : ${job_id}  (Kuderna + ASTRAL)"
echo ""
echo "Monitor with : squeue -u \$USER"
echo "ASTRAL log   : ${OUT_DIR}/logs/ASTRAL/astral-\$(date +%Y%m%d).log"
echo "Kuderna log  : ${OUT_DIR}/logs/KUDERNA/kuderna-*.log"
echo "SLURM logs   : Slurm/slurm-${job_id}.err / .out"
