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
# File: SBATCH_run_MSA_array_mammals.sh
#
# Submits three chained SLURM jobs:
#   1. Array job  — per-gene BMGE trimming + (optional) pre-filter + IQ-TREE2
#                   one array task per gene chunk; resumes cleanly via file-existence checks
#   2. Post-loop  — deduplication and metadata/quality-report (afterok: array)
#   3. Species tree — raw ASTRAL + Zoonomia-constrained ASTRAL (afterok: post-loop)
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

ALIGN_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/alignments/Mammals_cds"
OUT_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/alignments/Mammals_BMGE"
WORK_TMPDIR="/data/samanthafs/scratch/lab_anavarro/mramon/3.Work_dirs/Alignment_generation/mammals/tmp"
DEDUP_METADATA="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/taxa_info/assemblies_and_species_mammals_merged.tsv"
# Pre-generated species-level dedup map (output of build_species_dedup_map.py).
# Leave empty to skip pass-2 (subspecies/domestic-wild) deduplication.
DEDUP_SPECIES_MAP="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/taxa_info/species_dedup_map.tsv"

# Phylogeny inputs
ZOONOMIA_TREE="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/external_phylogenies/447-mammalian-2022v1_zoonomia.nw"
ZOONOMIA_TAXID_TABLE="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/taxa_info/taxid_species_family_mammals.tsv"
ASTRAL_OUTGROUP="HLornAna4,HLtacAcu2"   # Platypus + echidna (monotreme outgroup)

NCPUS_ARRAY=4      # CPUs per array task (BMGE / IQ-TREE2 per gene)
NCPUS_TREE=20      # CPUs for species-tree job (ASTRAL)
CHUNK_SIZE=50      # Genes per array task
MAX_PARALLEL=15    # Max simultaneous array tasks

# Optional: path to a gene list file (one gene name per line, no extension).
# Leave empty to use all .fa files found in ALIGN_DIR.
GENE_LIST=""

# Per-gene flags for the array job — never include -f -m -s -G here
#   -b              BMGE trimming + protein projection  (always keep)
#   -d <metadata>   Assembly-quality deduplication (path set via DEDUP_METADATA above)
#   -p              IQ-TREE2 per-gene ML trees
#   -q              CHI2 test (iterative)
#   -e              DEDUPLICATION mapping
#   -t              TAXID table
ARRAY_FLAGS="-b -d ${DEDUP_METADATA} -e ${DEDUP_SPECIES_MAP} -t ${ZOONOMIA_TAXID_TABLE} -q -p"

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
#SBATCH -t 144:00:00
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
#SBATCH --mem=32G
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

# ── Job 3a: Phylacine pruning + raw ASTRAL ────────────────────────────────────
submit_astral_raw_job() {
    local after_id=$1
    sbatch --parsable --dependency=afterok:${after_id} <<EOF
#!/bin/bash
#SBATCH --job-name=msa-astral-raw
#SBATCH --partition=haswell
#SBATCH -t 144:00:00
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
echo " STEP          : 5 raw ASTRAL"
echo " OUT_DIR       : ${OUT_DIR}"
echo " NCPUS         : ${NCPUS_TREE}"
echo " NODE          : \$(hostname)"
echo "======================================================"

bash Protein-coding_MSA_generation.sh \\
    -s \\
    ${ASTRAL_OUTGROUP:+-O "${ASTRAL_OUTGROUP}"} \\
    "${ALIGN_DIR}" "${OUT_DIR}" "${WORK_TMPDIR}" ${NCPUS_TREE} \\
    ${GENE_LIST:+"${GENE_LIST}"}
EOF
}

# ── Job 3b: Zoonomia pruning + constrained ASTRAL (independent of 3a) ─────────
submit_astral_zoonomia_job() {
    local after_id=$1
    sbatch --parsable --dependency=afterok:${after_id} <<EOF
#!/bin/bash
#SBATCH --job-name=msa-astral-zoonomia
#SBATCH --partition=haswell
#SBATCH -t 144:00:00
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
echo " STEP          : 4a Zoonomia pruning + 5 Zoonomia-constrained ASTRAL"
echo " OUT_DIR       : ${OUT_DIR}"
echo " NCPUS         : ${NCPUS_TREE}"
echo " NODE          : \$(hostname)"
echo "======================================================"

# ── Prune Zoonomia reference tree to dataset taxa ─────────────────────────────
ZOONOMIA_TAXID_TABLE=\${ZOONOMIA_TAXID_TABLE:-taxa_info/taxid_species_family_mammals.tsv}
bash scripts/4a.species_tree_zoonomia.sh \\
    "${ZOONOMIA_TREE}" \\
    "\${ZOONOMIA_TAXID_TABLE}" \\
    "${OUT_DIR}"

ZOONOMIA_PRUNED="${OUT_DIR}/SPECIES_TREE/zoonomia/zoonomia_pruned.unrooted.nwk"
if [ ! -f "\${ZOONOMIA_PRUNED}" ]; then
    echo "ERROR: Zoonomia pruning failed — aborting constrained ASTRAL." >&2
    exit 1
fi

# ── Constrained ASTRAL (gene trees already in TREES/ from the array job) ──────
bash scripts/5.species_tree_astral.sh \\
    "${OUT_DIR}" "${ASTRAL_OUTGROUP}" "\${ZOONOMIA_PRUNED}" ${NCPUS_TREE} "astral_zoonomia"
EOF
}

# ── Job 4: cleanup ────────────────────────────────────────────────────────────
submit_cleanup_job() {
    local after_id_a=$1
    local after_id_b=$2
    sbatch --parsable --dependency=afterany:${after_id_a}:${after_id_b} <<EOF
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
echo "Submitted array job      : ${array_job_id}  (${N_CHUNKS} tasks, flags: ${ARRAY_FLAGS})"

postloop_job_id=$(submit_postloop_job "$array_job_id")
echo "Submitted post-loop      : ${postloop_job_id}  (afterok:${array_job_id})"

# 3a and 3b both depend only on post-loop — they run in parallel
astral_raw_job_id=$(submit_astral_raw_job "$postloop_job_id")
echo "Submitted astral-raw     : ${astral_raw_job_id}  (afterok:${postloop_job_id})"

if [ -n "$ZOONOMIA_TREE" ]; then
    astral_zoo_job_id=$(submit_astral_zoonomia_job "$postloop_job_id")
    echo "Submitted astral-zoonomia: ${astral_zoo_job_id}  (afterok:${postloop_job_id})"
    cleanup_job_id=$(submit_cleanup_job "$astral_raw_job_id" "$astral_zoo_job_id")
    echo "Submitted cleanup        : ${cleanup_job_id}  (afterany:${astral_raw_job_id}:${astral_zoo_job_id})"
else
    cleanup_job_id=$(submit_cleanup_job "$astral_raw_job_id" "$astral_raw_job_id")
    echo "Submitted cleanup        : ${cleanup_job_id}  (afterany:${astral_raw_job_id})"
fi

echo ""
echo "Monitor with  : squeue -u \$USER"
echo "Array logs    : Slurm/slurm-${array_job_id}_<task>.err / .out"
echo "Other logs    : Slurm/slurm-<job_id>.err / .out"
echo "ASTRAL (raw) log      : ${OUT_DIR}/logs/ASTRAL/astral-\$(date +%Y%m%d).log"
echo "ASTRAL (zoonomia) log : ${OUT_DIR}/logs/ASTRAL/astral_zoonomia-\$(date +%Y%m%d).log"
