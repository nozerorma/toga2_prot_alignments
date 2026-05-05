#!/bin/bash

#!/bin/bash
#SBATCH --job-name=qmd_comparison
#SBATCH --partition=haswell
#SBATCH --output=logs/qmd_report_%j.out
#SBATCH --error=logs/qmd_report_%j.err
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=02:00:00

module purge
module load modulepath/haswell
module load Miniconda3
module load parallel

source /homes/users/mramon/.bashrc
conda deactivate
conda activate bmge

# ── Paths ──────────────────────────────────────────────────────────────────────
SCRIPT_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/scripts"
REPORT_OUT="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/reports"

WORK_DIR="/tmp/quarto_7_$$"
mkdir -p "$WORK_DIR"
mkdir -p "$REPORT_OUT"

cp "$SCRIPT_DIR/7.primates_comparison_alejandro_new.qmd" "$WORK_DIR/"

# ── Render ─────────────────────────────────────────────────────────────────────
cd "$WORK_DIR"

quarto render 7.primates_comparison_alejandro_new.qmd \
  --to html \
  --output-dir "$REPORT_OUT" \
  --execute-daemon-restart

# Also render PDF (typst)
RENDER_FORMAT=pdf quarto render 7.primates_comparison_alejandro_new.qmd \
  --to typst \
  --output-dir "$REPORT_OUT"

rm -rf "$WORK_DIR"

echo "Report written to $REPORT_OUT/7.primates_comparison_alejandro_new"
