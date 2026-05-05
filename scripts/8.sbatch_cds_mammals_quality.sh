#!/bin/bash
#SBATCH --job-name=cds_mammals_report
#SBATCH --partition=haswell
#SBATCH --output=logs/cds_quality_report_%j.out
#SBATCH --error=logs/cds_quality_report_%j.err
#SBATCH --partition=haswell
#SBATCH --cpus-per-task=8       # N_JOBS=-1 will use all available CPUs
#SBATCH --mem=32G
#SBATCH --time=04:00:00          # target: ~20-30 min with Python; generous ceiling

module purge
module load modulepath/haswell
module load Miniconda3

source /homes/users/mramon/.bashrc
conda deactivate
conda activate bmge

# ── Paths ──────────────────────────────────────────────────────────────────────
SCRIPT_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/scripts"
REPORT_OUT="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/reports"

WORK_DIR="/tmp/quarto_8_$$"
mkdir -p "$WORK_DIR"
mkdir -p "$REPORT_OUT"

cp "$SCRIPT_DIR/8.cds_mammals_quality_report.qmd" "$WORK_DIR/"
cp -r "$SCRIPT_DIR/local" "$WORK_DIR/"

# ── Render ─────────────────────────────────────────────────────────────────────
cd "$WORK_DIR"

quarto render 8.cds_mammals_quality_report.qmd \
  --to html \
  --output-dir "$REPORT_OUT" \
  --execute-daemon-restart

# Also render PDF (typst)
RENDER_FORMAT=pdf quarto render 8.cds_mammals_quality_report.qmd \
  --to typst \
  --output-dir "$REPORT_OUT"

rm -rf "$WORK_DIR"

echo "Report written to $REPORT_OUT/8.cds_mammals_quality_report"
