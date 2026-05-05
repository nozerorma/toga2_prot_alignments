#!/bin/bash
#SBATCH --job-name=cds_primates_quality
#SBATCH --output=logs/cds_primates_quality_%j.out
#SBATCH --error=logs/cds_primates_quality_%j.err
#SBATCH --partition=haswell
#SBATCH --cpus-per-task=32
#SBATCH --mem=32G
#SBATCH --time=02:00:00

module purge
module load modulepath/haswell
module load Miniconda3

source /homes/users/mramon/.bashrc
conda deactivate
conda activate bmge

# ── Paths ──────────────────────────────────────────────────────────────────────
SCRIPT_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/scripts"
REPORT_OUT="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons/reports"

# Each job gets its own working copy to avoid .quarto/ temp dir collisions
WORK_DIR="/tmp/quarto_9_$$"
mkdir -p "$WORK_DIR"
mkdir -p "$REPORT_OUT"

cp "$SCRIPT_DIR/9.cds_primates_quality_report.qmd" "$WORK_DIR/"
# local/ scripts needed for chisq import
cp -r "$SCRIPT_DIR/local" "$WORK_DIR/"

# ── Render ─────────────────────────────────────────────────────────────────────
cd "$WORK_DIR"

quarto render 9.cds_primates_quality_report.qmd \
  --to html \
  --output-dir "$REPORT_OUT" \
  --execute-daemon-restart

# Also render PDF (typst)
RENDER_FORMAT=pdf quarto render 9.cds_primates_quality_report.qmd \
  --to typst \
  --output-dir "$REPORT_OUT"

rm -rf "$WORK_DIR"

echo "Report written to $REPORT_OUT/9.cds_primates_quality_report"
