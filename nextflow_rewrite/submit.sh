#!/bin/bash
#
# generate-alis Nextflow Pipeline SLURM Launcher
#
# ─── PURPOSE ──────────────────────────────────────────────────────────────────
# Submits a single SLURM job that runs the Nextflow master process.
# The master process submits all per-gene child jobs via Nextflow's SLURM
# executor (-profile slurm). Only this one job needs to be submitted manually.
# Resources here are for the orchestrator only; heavy compute is in
# conf/resources.config.
#
# ─── USAGE ────────────────────────────────────────────────────────────────────
#   bash nextflow_rewrite/submit.sh
#
# Author: Miguel Ramon (miguel.ramon@upf.edu)
# File: nextflow_rewrite/submit.sh

mkdir -p Slurm

# ============================================================
# CONFIGURATION  (edit before submitting)
# ============================================================
ROOT="/data/samanthafs/scratch/lab_anavarro/mramon/4.Generate_alignments_from_codons"
NF_DIR="${ROOT}/nextflow_rewrite"
SLURM_LOG_DIR="${NF_DIR}/Slurm"

# ── Input CDS alignments ──────────────────────────────────────────────────────
CDS_DIR="${ROOT}/alignments/Mammals_cds"

# ── Reference / metadata files ───────────────────────────────────────────────
ASSEMBLIES_TSV="${ROOT}/taxa_info/assemblies_and_species_mammals.tsv"
SPECIES_DEDUP_MAP="${ROOT}/taxa_info/species_dedup_map.tsv"
TAXID_TSV="${ROOT}/taxa_info/taxid_species_family_mammals.tsv"
FAMILY_ORDER_TSV="${ROOT}/taxa_info/family_to_order.tsv"

# ── Output ────────────────────────────────────────────────────────────────────
OUT_DIR="${ROOT}/results_var/$(date +%Y%m%d_%H%M%S)"
WORK_DIR="/data/samanthafs/scratch/lab_anavarro/mramon/3.Work_dirs/generate_alis_nf/work"

# ── Workflow stages to run ────────────────────────────────────────────────────
RUN_QUALITY=true
RUN_TRANSLATION=true
RUN_VARIABILITY=true
RUN_PHYLOGENY=true
RUN_POSITIVE_SELECTION=true

# ── Filter / translation modes ────────────────────────────────────────────────
FILTER_MODE="threshold"       # chi2 | threshold | none
TRANSLATION_MODE="manual"     # bmge | manual

# ── Test mode: run on a random subset of TEST_N_GENES genes ──────────────────
TEST_MODE=true
TEST_N_GENES=100

# ── Optional: restrict to a gene list ────────────────────────────────────────
GENE_LIST=""    # path to plain-text file (one gene name per line); leave empty for all

# ── Positive selection: species tree (required when RUN_POSITIVE_SELECTION=true) ──
PSEL_SPECIES_TREE=""   # /path/to/species_tree.nwk

# ── IQ-TREE options ───────────────────────────────────────────────────────────
IQTREE_MSET="LG"       # restrict ModelFinder to this model family; set "" for all models

# ── Pre-build optional Nextflow args as a single string ──────────────────────
NF_OPTIONAL=""
[[ -n "$GENE_LIST"         ]] && NF_OPTIONAL+=" --gene_list $GENE_LIST"
[[ -f "$FAMILY_ORDER_TSV"  ]] && NF_OPTIONAL+=" --family_order_tsv $FAMILY_ORDER_TSV"
[[ "$TEST_MODE" == "true"  ]] && NF_OPTIONAL+=" --test_mode true --test_n_genes $TEST_N_GENES"
[[ -n "$PSEL_SPECIES_TREE" ]] && NF_OPTIONAL+=" --psel_species_tree $PSEL_SPECIES_TREE"
[[ -n "$IQTREE_MSET"       ]] && NF_OPTIONAL+=" --iqtree_mset $IQTREE_MSET"

# ============================================================

submit_job() {
    sbatch --parsable <<EOF
#!/bin/bash
#SBATCH --job-name=generate-alis
#SBATCH --partition=haswell
#SBATCH -t 96:00:00
#SBATCH -N 1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH -e ${SLURM_LOG_DIR}/slurm-%j.err
#SBATCH -o ${SLURM_LOG_DIR}/slurm-%j.out
#SBATCH --mail-type=START,END,FAIL
#SBATCH --mail-user=miguel.ramon@upf.edu

module purge; module load modulepath/haswell
module load Miniconda3

source ~/.bashrc
conda deactivate
conda activate bmge

# bmge bundles its own JVM; unset it so Nextflow uses the module-loaded Java
unset JAVA_HOME JAVA_CMD

module load Nextflow


echo "======================================================"
echo " JOB ID  : \${SLURM_JOB_ID}"
echo " NODE    : \$(hostname)"
echo " STARTED : \$(date)"
echo "======================================================"

nextflow run "${NF_DIR}/main.nf" \\
    -with-tower \\
    --cds_dir                "${CDS_DIR}" \\
    --out_dir                "${OUT_DIR}" \\
    --assemblies_tsv         "${ASSEMBLIES_TSV}" \\
    --species_dedup_map      "${SPECIES_DEDUP_MAP}" \\
    --taxid_tsv              "${TAXID_TSV}" \\
    --run_quality            "${RUN_QUALITY}" \\
    --run_translation        "${RUN_TRANSLATION}" \\
    --run_variability        "${RUN_VARIABILITY}" \\
    --run_phylogeny          "${RUN_PHYLOGENY}" \\
    --run_positive_selection "${RUN_POSITIVE_SELECTION}" \\
    --filter_mode            "${FILTER_MODE}" \\
    --translation_mode       "${TRANSLATION_MODE}" \\
    ${NF_OPTIONAL} \\
    -profile slurm \\
    -work-dir "${WORK_DIR}" \\
    -resume

echo "[\$(date)] Pipeline complete"
EOF
}

# Main
job_id=$(submit_job)
echo "Submitted job : ${job_id}"
echo ""
echo "Monitor with  : squeue -u \$USER"
echo "Logs in       : ${SLURM_LOG_DIR}/"

mkdir -p SBATCH_runner
mv slurm-*.out SBATCH_runner
mv slurm-*.err SBATCH_runner

