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
# File: remove_workdir_sbatch.sh
#

#SBATCH --job-name=rm-empty
#SBATCH -p normal
#SBATCH --nodes=1
#SBATCH --ntasks=5               # Request 5 tasks
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH -e slurm-%j.err
#SBATCH -o slurm-%j.out
#SBATCH --time=1:00:00
#SBATCH --array=1-5%5             # SLURM array setup



# send mail if needed
#SBATCH --mail-type=START,END,FAIL
#SBATCH --mail-user=miguel.ramon@upf.edu

ROOT_DIR="/gpfs42/robbyfs/scratch/lab_anavarro/mramon/1.Mammals/NEOPLASIA_DATA_MAMMALS/2.Mammals_alignments/codon_alignments_phase_3-out"

# Calculate file index
FILE_INDEX=$SLURM_ARRAY_TASK_ID

PORTION_DIR="${ROOT_DIR}/portion_${FILE_INDEX}/3.Prot_out-BGME"

# Find and remove empty files in the directory
find $PORTION_DIR -type f -empty -delete


