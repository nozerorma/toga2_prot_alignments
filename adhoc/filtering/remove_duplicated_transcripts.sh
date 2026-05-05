#!/bin/bash

# #SBATCH --job-name=remove-dups
#SBATCH -p normal
#SBATCH --nodes=1
#SBATCH --ntasks=1                # Request 5 tasks
#SBATCH --cpus-per-task=8         # Each task uses 1 CPU core
#SBATCH --mem-per-cpu=2G          # Memory per CPU core
#SBATCH -t 1:00:00
#SBATCH -e /gpfs42/robbyfs/scratch/lab_anavarro/mramon/1.Mammals/NEOPLASIA_DATA_MAMMALS/2.Mammals_alignments/Slurm/slurm-%A_%a.err
#SBATCH -o /gpfs42/robbyfs/scratch/lab_anavarro/mramon/1.Mammals/NEOPLASIA_DATA_MAMMALS/2.Mammals_alignments/Slurm/slurm-%A_%a.out
#SBATCH --mail-type=START,END,FAIL
#SBATCH --mail-user=miguel.ramon@upf.edu

CONDA_DIR="/gpfs42/robbyfs/homes/users/mramon/.local/bin/"

# Define directories
ROOT_DIR="/gpfs42/robbyfs/scratch/lab_anavarro/mramon/1.Mammals/NEOPLASIA_DATA_MAMMALS/2.Mammals_alignments/Mammals_proteins-nodup2"

# Source Micromamba from the specified directory
baseshell=$(basename $SHELL)
export MAMBA_ROOT_PREFIX=/gpfs42/robbyfs/homes/users/mramon/micromamba
eval "$(/gpfs42/robbyfs/homes/users/mramon/.local/bin/micromamba shell hook --shell $baseshell)"
micromamba activate bmge-tools

python ./remove_duplicated_transcripts.py $ROOT_DIR

#
# wait
#
# find ${ROOT_DIR} -type f -exec basename {} \; > ./Mammals_proteins-nodup-list.txt
