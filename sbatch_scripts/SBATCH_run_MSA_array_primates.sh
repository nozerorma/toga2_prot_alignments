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
# File: SBATCH_run_MSA_array_primates.sh
#
# Submits three chained SLURM jobs:
#   1. Array job  — per-gene BMGE trimming + IQ-TREE2
#                   one array task per gene chunk; resumes cleanly via file-existence checks
#   2. Post-loop  — metadata/quality-report (afterok: array)
#   3. Species tree — Kuderna reconciliation + raw ASTRAL (afterok: post-loop)
#   4. Cleanup    — removes chunk files and parallel tmpdir (afterany: species tree)
#
# Usage:
#   1. Edit the CONFIGURATION block below.
#   2. bash SBATCH_run_MSA_array.sh
#

mkdir -p Slurm

# ══════════════════════════════════════════════════════════════════════════════
# CONFIGURATION  (edit before submitting)
# ══════════════════════════════════════════════════════════════════════════════

ALIGN_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/alignments/Primates_cds"
OUT_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/alignments/Primates_BMGE"
WORK_TMPDIR="/data/samanthafs/scratch/lab_anavarro/mramon/3.Work_dirs/Alignment_generation/primates_nofilt/tmp"

# Phylogeny inputs (relative to pipeline root)
KUDERNA_TREE="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/external_phylogenies/primates_233_fossil-cal.tree"
TAXID_TSV="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/taxa_info/taxid_species_family_primates.tsv"
ASTRAL_OUTGROUP=""         # Comma-separated outgroup assembly names; leave empty for midpoint

NCPUS_ARRAY=4      # CPUs per array task (BMGE / IQ-TREE2 per gene)
NCPUS_TREE=16      # CPUs for ASTRAL + Kuderna
CHUNK_SIZE=50      # Genes per array task
MAX_PARALLEL=50    # Max simultaneous array tasks

# Optional: path to a gene list file (one gene name per line, no extension).
# Leave empty to use all .fa files found in ALIGN_DIR.
GENE_LIST=""

# Per-gene flags for the array job — never include -m -s here
#   -b  BMGE trimming + protein projection  (always keep)
#   -p  IQ-TREE2 per-gene ML trees
# NOTE: -q (chi-square filter) is intentionally omitted — input CDS are
#       already chi-square filtered upstream (Alejandro et al. section 2.2).
ARRAY_FLAGS="-b -p"

# ══════════════════════════════════════════════════════════════════════════════

mkdir -p "$WORK_TMPDIR"

# ── Build gene list on submission node ────────────────────────────────────────
if [ -n "$GENE_LIST" ] && [ -f "$GENE_LIST" ]; then
    GENES_FILE="$GENE_LIST"
    echo "Using provided gene list: $GENES_FILE"
else
    GENES_FILE="${WORK_TMPDIR}/gene_list_full.txt"
    find "${ALIGN_DIR}" -maxdepth 1 -name "*.fa" -printf "%f\n" | sed 's/\.fa$//' | sort -u > "$GENES_FILE"
    echo "Gene list: $(wc -l < "$GENES_FILE") genes → $GENES_FILE"
fi

N_GENES=$(wc -l < "$GENES_FILE")
if [ "$N_GENES" -eq 0 ]; then
    echo "ERROR: No genes found in ${ALIGN_DIR}." >&2; exit 1
fi

# Write per-task chunk files now so array tasks can index into them directly
N_CHUNKS=$(( (N_GENES + CHUNK_SIZE - 1) / CHUNK_SIZE ))
for (( i=0; i<N_CHUNKS; i++ )); do
    START=$(( i * CHUNK_SIZE + 1 ))
    END=$(( (i + 1) * CHUNK_SIZE ))
    sed -n "${START},${END}p" "$GENES_FILE" > "${WORK_TMPDIR}/chunk_${i}.txt"
done

echo "Splitting ${N_GENES} genes into ${N_CHUNKS} chunks of up to ${CHUNK_SIZE}"
echo ""

# ── Job 1: per-gene array ─────────────────────────────────────────────────────
submit_array_job() {
    sbatch --parsable --array=0-$((N_CHUNKS - 1))%${MAX_PARALLEL} <<EOF
#!/bin/bash
#SBATCH --job-name=msa-array
#SBATCH --partition=haswell
#SBATCH -t 48:00:00
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=${NCPUS_ARRAY}
#SBATCH --mem=32G
#SBATCH -e Slurm/slurm-%A_%a.err
#SBATCH -o Slurm/slurm-%A_%a.out
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=miguel.ramon@upf.edu

module purge
module load modulepath/haswell
module load Miniconda3
module load parallel

source /homes/users/mramon/.bashrc
conda deactivate
conda activate bmge

CHUNK_FILE="${WORK_TMPDIR}/chunk_\${SLURM_ARRAY_TASK_ID}.txt"
N_IN_CHUNK=\$(wc -l < "\$CHUNK_FILE")

echo "======================================================"
echo " ARRAY TASK    : \${SLURM_ARRAY_JOB_ID}_\${SLURM_ARRAY_TASK_ID}"
echo " CHUNK FILE    : \${CHUNK_FILE}  (\${N_IN_CHUNK} genes)"
echo " ALIGN_DIR     : ${ALIGN_DIR}"
echo " OUT_DIR       : ${OUT_DIR}"
echo " FLAGS         : ${ARRAY_FLAGS}"
echo " NCPUS         : ${NCPUS_ARRAY}"
echo " NODE          : \$(hostname)"
echo "======================================================"

bash Protein-coding_MSA_generation.sh \\
    ${ARRAY_FLAGS} \\
    "${ALIGN_DIR}" "${OUT_DIR}" "${WORK_TMPDIR}" ${NCPUS_ARRAY} \\
    "\${CHUNK_FILE}"
EOF
}

# ── Job 2: post-loop (dedup + metadata) ──────────────────────────────────────
submit_postloop_job() {
    local after_id=$1
    sbatch --parsable --dependency=afterok:${after_id} <<EOF
#!/bin/bash
#SBATCH --job-name=msa-postloop
#SBATCH --partition=haswell
#SBATCH -t 04:00:00
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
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
echo " STEP          : post-loop (dedup + metadata)"
echo " OUT_DIR       : ${OUT_DIR}"
echo " NODE          : \$(hostname)"
echo "======================================================"

bash Protein-coding_MSA_generation.sh \\
    -m \\
    "${ALIGN_DIR}" "${OUT_DIR}" "${WORK_TMPDIR}" 4 \\
    ${GENE_LIST:+"${GENE_LIST}"}
EOF
}

# ── Job 3: species tree (Kuderna + raw ASTRAL) ───────────────────────────────
submit_speciestree_job() {
    local after_id=$1
    sbatch --parsable --dependency=afterok:${after_id} <<EOF
#!/bin/bash
#SBATCH --job-name=msa-speciestree
#SBATCH --partition=haswell
#SBATCH -t 12:00:00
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
echo " STEP          : species tree (4b Kuderna + 5 raw ASTRAL)"
echo " OUT_DIR       : ${OUT_DIR}"
echo " NCPUS         : ${NCPUS_TREE}"
echo " NODE          : \$(hostname)"
echo "======================================================"

echo "── Kuderna reconciliation ──"
bash scripts/4b.species_tree_kuderna.sh \\
    "${KUDERNA_TREE}" \\
    "${OUT_DIR}" \\
    "${ALIGN_DIR}" \\
    "${TAXID_TSV}"

echo "── Raw ASTRAL coalescent species tree ──"
bash scripts/5.species_tree_astral.sh \\
    "${OUT_DIR}" "${ASTRAL_OUTGROUP}" "" "${NCPUS_TREE}" "astral"
EOF
}

# ── Job 4: cleanup ────────────────────────────────────────────────────────────
submit_cleanup_job() {
    local after_id=$1
    sbatch --parsable --dependency=afterany:${after_id} <<EOF
#!/bin/bash
#SBATCH --job-name=msa-cleanup
#SBATCH --partition=haswell
#SBATCH -t 00:30:00
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH -e Slurm/slurm-%j.err
#SBATCH -o Slurm/slurm-%j.out
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=miguel.ramon@upf.edu

echo "======================================================"
echo " JOB ID        : \${SLURM_JOB_ID}"
echo " STEP          : cleanup"
echo " WORK_TMPDIR   : ${WORK_TMPDIR}"
echo "======================================================"

echo "Removing chunk files..."
rm -f "${WORK_TMPDIR}"/chunk_*.txt
rm -f "${WORK_TMPDIR}"/gene_list_full.txt

echo "Removing GNU Parallel tmpdir contents..."
find "${WORK_TMPDIR}" -maxdepth 1 -name 'par*' -type d -exec rm -rf {} + 2>/dev/null || true

echo "Cleanup done."
EOF
}

# ── Chain and submit ──────────────────────────────────────────────────────────
array_job_id=$(submit_array_job)
echo "Submitted array job   : ${array_job_id}  (${N_CHUNKS} tasks, flags: ${ARRAY_FLAGS})"

postloop_job_id=$(submit_postloop_job "$array_job_id")
echo "Submitted post-loop   : ${postloop_job_id}  (afterok:${array_job_id})"

speciestree_job_id=$(submit_speciestree_job "$postloop_job_id")
echo "Submitted species tree: ${speciestree_job_id}  (afterok:${postloop_job_id})"

cleanup_job_id=$(submit_cleanup_job "$speciestree_job_id")
echo "Submitted cleanup     : ${cleanup_job_id}  (afterany:${speciestree_job_id})"

echo ""
echo "Monitor with  : squeue -u \$USER"
echo "Array logs    : Slurm/slurm-${array_job_id}_<task>.err / .out"
echo "Other logs    : Slurm/slurm-<job_id>.err / .out"
echo "ASTRAL log    : ${OUT_DIR}/logs/ASTRAL/astral-\$(date +%Y%m%d).log"
echo "Kuderna log   : ${OUT_DIR}/logs/KUDERNA/kuderna-*.log"
