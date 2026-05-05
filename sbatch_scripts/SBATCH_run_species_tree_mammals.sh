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

ALIGN_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/alignments/Mammals_cds"
OUT_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/alignments/Mammals_BMGE_iterchi"
WORK_TMPDIR="/data/samanthafs/scratch/lab_anavarro/mramon/3.Work_dirs/Alignment_generation/mammals/tmp"
# Phylogeny inputs
ZOONOMIA_TREE="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/external_phylogenies/447-mammalian-2022v1_zoonomia.nw"
ZOONOMIA_TAXID_TABLE="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/taxa_info/taxid_species_family_mammals.tsv"
ASTRAL_OUTGROUP="HLornAna4,HLtacAcu2"   # Platypus + echidna (monotreme outgroup)


NCPUS=16       # CPUs for ASTRAL-IV
MEM="64G"

# ══════════════════════════════════════════════════════════════════════════════

# Sanity checks
[ -d "$OUT_DIR/TREES" ] || { echo "ERROR: TREES/ not found in $OUT_DIR — run per-gene step first." >&2; exit 1; }

N_TREES=$(find "$OUT_DIR/TREES" -name "*.treefile" | wc -l)
echo "Found ${N_TREES} gene trees in ${OUT_DIR}/TREES."
[ "$N_TREES" -gt 0 ] || { echo "ERROR: No gene trees found." >&2; exit 1; }

# ── Job: Kuderna reconciliation + raw ASTRAL ─────────────────────────────────
submit_speciestree_job() {
    local after_id=$1
    sbatch --parsable --dependency=afterok:${after_id} <<EOF
#!/bin/bash
#SBATCH --job-name=msa-speciestree
#SBATCH --partition=haswell
#SBATCH -t 72:00:00
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=${NCPUS_TREE}
#SBATCH --mem=64G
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
echo " STEP          : species tree (5 raw ASTRAL + 4a Zoonomia prune + 5 Zoonomia ASTRAL)"
echo " OUT_DIR       : ${OUT_DIR}"
echo " NCPUS         : ${NCPUS_TREE}"
echo " NODE          : \$(hostname)"
echo "======================================================"

bash Protein-coding_MSA_generation.sh \\
    -s \\
    ${PHYLACINE_TREE:+-y "${PHYLACINE_TREE}"} \\
    ${ZOONOMIA_TREE:+-G "${ZOONOMIA_TREE}"} \\
    ${ASTRAL_OUTGROUP:+-O "${ASTRAL_OUTGROUP}"} \\
    "${ALIGN_DIR}" "${OUT_DIR}" "${WORK_TMPDIR}" ${NCPUS_TREE} \\
    ${GENE_LIST:+"${GENE_LIST}"}
EOF
}

# ── Submit ────────────────────────────────────────────────────────────────────
job_id=$(submit_speciestree_job)
echo "Submitted species-tree job : ${job_id}  (Phylacine + ZOONOMIA + ASTRAL)"
echo ""
echo "Monitor with : squeue -u \$USER"
echo "ASTRAL log    : ${OUT_DIR}/logs/ASTRAL/astral-\$(date +%Y%m%d).log"
echo "PHYLACINE log : ${OUT_DIR}/logs/PHYLACINE/phylacine-*.log"
echo "ZOONOMIA log   : ${OUT_DIR}/logs/ZOONOMIA/zoonomia-*.log"
echo "SLURM logs   : Slurm/slurm-${job_id}.err / .out"
echo "Other logs    : Slurm/slurm-<job_id>.err / .out"

