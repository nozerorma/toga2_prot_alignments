#!/bin/bash
#SBATCH --job-name=move_alis
#SBATCH -p haswell
#SBATCH --nodes=1
#SBATCH --ntasks=5               # Request 5 tasks
#SBATCH --cpus-per-task=1         # Each task uses 1 CPU core
#SBATCH --mem-per-cpu=2G          # Memory per CPU core
#SBATCH -t 1:00:00
#SBATCH -e /gpfs42/robbyfs/scratch/lab_anavarro/mramon/1.Mammals/NEOPLASIA_DATA_MAMMALS/2.Mammals_alignments/Slurm/slurm-%A_%a.err
#SBATCH -o /gpfs42/robbyfs/scratch/lab_anavarro/mramon/1.Mammals/NEOPLASIA_DATA_MAMMALS/2.Mammals_alignments/Slurm/slurm-%A_%a.out
#SBATCH --mail-type=START,END,FAIL
#SBATCH --mail-user=miguel.ramon@upf.edu
#SBATCH --array=1-5%5             # SLURM array setup

# Define directories
IN_DIR="/gpfs42/robbyfs/scratch/lab_anavarro/mramon/1.Mammals/NEOPLASIA_DATA_MAMMALS/2.Mammals_alignments/codon_alignments_phase_3-out"
OUT_DIR="/gpfs42/robbyfs/scratch/lab_anavarro/mramon/1.Mammals/NEOPLASIA_DATA_MAMMALS/2.Mammals_alignments/Mammals_proteins"
TMPDIR="/gpfs42/robbyfs/scratch/lab_anavarro/mramon/3.Work_dirs/Prune_ali_tmp"

# Create directories for this portion
mkdir -p "${OUT_DIR}/portion_${SLURM_ARRAY_TASK_ID}"

# Calculate file index
FILE_INDEX=$SLURM_ARRAY_TASK_ID

# Alignment directories
ALI_IN="${IN_DIR}/portion_${FILE_INDEX}"
ALI_OUT="${OUT_DIR}/portion_${FILE_INDEX}"

echo "Processing Folder: $ALI_IN, Output dir: $ALI_OUT, index=$FILE_INDEX"

process_dir() {
    ALI_IN=$1
    ALI_OUT=$2

    cp -r ${ALI_IN}/3.Prot_out-BGME/PROT/* ${ALI_OUT}

    echo "Done processing directory: $ALI_IN"
}

# Parallelize the processing
export -f process_dir
parallel --compress --tmpdir $TMPDIR -j 5 process_dir {} $ALI_OUT ::: $ALI_IN
