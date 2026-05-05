#!/bin/bash
#
# File: SBATCH_run_MSA_array_mammals.sh
#
# Submits only the metadata + quality-control step.
#
# Usage:
#   1. Edit the CONFIGURATION block below.
#   2. bash SBATCH_run_MSA_array_mammals.sh
#

mkdir -p Slurm

# CONFIGURATION (edit before submitting)
ALIGN_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/alignments/Mammals_cds"
OUT_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/alignments/Mammals_BMGE_20260409_234008_frozen"
WORK_TMPDIR="/data/samanthafs/scratch/lab_anavarro/mramon/3.Work_dirs/Alignment_generation/mammals/tmp"

# Optional: path to a gene list file (one gene name per line, no extension).
# Leave empty to use all .fa files found in ALIGN_DIR.
GENE_LIST=""

mkdir -p "$WORK_TMPDIR"

# Build gene list on submission node
if [ -n "$GENE_LIST" ] && [ -f "$GENE_LIST" ]; then
    GENES_FILE="$GENE_LIST"
    echo "Using provided gene list: $GENES_FILE"
else
    GENES_FILE="${WORK_TMPDIR}/gene_list_full.txt"
    find "${ALIGN_DIR}" -maxdepth 1 -name "*.fa" -printf "%f\n" | sed 's/\.fa$//' | sort -u > "$GENES_FILE"
    echo "Gene list: $(wc -l < "$GENES_FILE") genes -> $GENES_FILE"
fi

N_GENES=$(wc -l < "$GENES_FILE")
if [ "$N_GENES" -eq 0 ]; then
    echo "ERROR: No genes found in ${ALIGN_DIR}." >&2
    exit 1
fi

submit_metadata_qc_job() {
    sbatch --parsable <<EOF_INNER
#!/bin/bash
#SBATCH --job-name=msa-metadata-qc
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
echo " STEP          : metadata + quality report"
echo " OUT_DIR       : ${OUT_DIR}"
echo " NODE          : \$(hostname)"
echo "======================================================"

bash Protein-coding_MSA_generation.sh \\
    -m \\
    "${ALIGN_DIR}" "${OUT_DIR}" "${WORK_TMPDIR}" 4 \\
    ${GENE_LIST:+"${GENE_LIST}"}
EOF_INNER
}

job_id=$(submit_metadata_qc_job)
echo "Submitted metadata/QC job: ${job_id}"
echo ""
echo "Monitor with: squeue -u \$USER"
echo "Job logs   : Slurm/slurm-${job_id}.err / .out"
