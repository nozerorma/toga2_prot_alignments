#!/bin/bash
#
# SBATCH_run_test_mammals.sh — SLURM test runner for the MSA pipeline.
#
# Submits two chained jobs:
#   1. Pipeline job — runs the full per-gene loop + post-loop on the test subset
#   2. Cleanup      — removes tmp files (afterany)
#
# Gene selection happens on the submit node before submission so the gene list
# is available to both jobs and can be inspected before the run starts.
#
# Usage:
#   bash test/SBATCH_run_test_mammals.sh
#
# Edit the CONFIGURATION block below, then submit.

mkdir -p Slurm

# ══════════════════════════════════════════════════════════════════════════════
# CONFIGURATION  (edit before submitting)
# ══════════════════════════════════════════════════════════════════════════════

ALIGN_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/alignments/Mammals_cds"
DEDUP_METADATA="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/taxa_info/assemblies_and_species_mammals_merged.tsv"
DEDUP_SPECIES_MAP="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/taxa_info/species_dedup_map.tsv"
TAXIDS="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/taxa_info/taxid_species_family_mammals.tsv"

OUT_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/alignments/test_subset_$(date +%Y%m%d_%H%M%S)"
WORK_TMPDIR="/data/samanthafs/scratch/lab_anavarro/mramon/3.Work_dirs/Alignment_generation/mammals/test_tmp"

# Stratified sample sizes
N_ENST=50
N_NM=50
N_XM=100
SEED=42       # set to "" for non-deterministic

# Resources — test jobs are small; no array needed
NCPUS=8
PARTITION="haswell"
TIME_PIPELINE="08:00:00"
# TIME_CLEANUP="00:15:00"

# Pipeline flags (same logic as run_test_local.sh)
# Add -p to include IQ-TREE2 per-gene trees; add TIME to taste.
RUN_IQTREE=false

# ══════════════════════════════════════════════════════════════════════════════

PYTHON_BIN="${PYTHON_BIN:-python}"
mkdir -p "$WORK_TMPDIR"

GENE_LIST_FILE="${WORK_TMPDIR}/test_gene_list.txt"

# ── Select genes on submit node ───────────────────────────────────────────────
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
PIPELINE_FLAGS="-b -q -d ${DEDUP_METADATA} -e ${DEDUP_SPECIES_MAP} -t ${TAXIDS} -m"
$RUN_IQTREE && PIPELINE_FLAGS="${PIPELINE_FLAGS} -p"

# ── Job 1: pipeline ───────────────────────────────────────────────────────────
submit_pipeline_job() {
    sbatch --parsable <<EOF
#!/bin/bash
#SBATCH --job-name=msa-test
#SBATCH --partition=${PARTITION}
#SBATCH -t ${TIME_PIPELINE}
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=${NCPUS}
#SBATCH --mem=32G
#SBATCH -e Slurm/slurm-test-%j.err
#SBATCH -o Slurm/slurm-test-%j.out
#SBATCH --mail-type=START,END,FAIL
#SBATCH --mail-user=miguel.ramon@upf.edu

module purge
module load modulepath/haswell
module load Miniconda3
module load parallel

source /homes/users/mramon/.bashrc
conda deactivate
conda activate bmge

echo "======================================================"
echo " JOB ID     : \${SLURM_JOB_ID}"
echo " STEP       : test pipeline run"
echo " GENES      : ${N_GENES}  (${GENE_LIST_FILE})"
echo " OUT_DIR    : ${OUT_DIR}"
echo " FLAGS      : ${PIPELINE_FLAGS}"
echo " NCPUS      : ${NCPUS}"
echo " NODE       : \$(hostname)"
echo "======================================================"

bash Protein-coding_MSA_generation.sh \\
    ${PIPELINE_FLAGS} \\
    "${ALIGN_DIR}" "${OUT_DIR}" "${WORK_TMPDIR}" ${NCPUS} \\
    "${GENE_LIST_FILE}"
EOF
}

# # ── Job 2: cleanup ────────────────────────────────────────────────────────────
# submit_cleanup_job() {
#     local after_id=$1
#     sbatch --parsable --dependency=afterany:${after_id} <<EOF
# #!/bin/bash
# #SBATCH --job-name=msa-test-cleanup
# #SBATCH --partition=${PARTITION}
# #SBATCH -t ${TIME_CLEANUP}
# #SBATCH -N 1
# #SBATCH --ntasks=1
# #SBATCH --cpus-per-task=1
# #SBATCH --mem=2G
# #SBATCH -e Slurm/slurm-test-cleanup-%j.err
# #SBATCH -o Slurm/slurm-test-cleanup-%j.out
# #SBATCH --mail-type=END,FAIL
# #SBATCH --mail-user=miguel.ramon@upf.edu
#
# echo "======================================================"
# echo " JOB ID     : \${SLURM_JOB_ID}"
# echo " STEP       : cleanup"
# echo " WORK_TMPDIR: ${WORK_TMPDIR}"
# echo "======================================================"
#
# find "${WORK_TMPDIR}" -maxdepth 1 -name 'par*' -type d -exec rm -rf {} + 2>/dev/null || true
# echo "Cleanup done."
# EOF
# }
#
# # ── Chain and submit ──────────────────────────────────────────────────────────
# pipeline_job_id=$(submit_pipeline_job)
# echo "Submitted pipeline job : ${pipeline_job_id}  (${N_GENES} genes, flags: ${PIPELINE_FLAGS})"
#
# cleanup_job_id=$(submit_cleanup_job "$pipeline_job_id")
# echo "Submitted cleanup      : ${cleanup_job_id}  (afterany:${pipeline_job_id})"

echo ""
echo "Monitor with : squeue -u \$USER"
echo "Pipeline log : Slurm/slurm-test-${pipeline_job_id}.out"
echo "Results      : ${OUT_DIR}"
