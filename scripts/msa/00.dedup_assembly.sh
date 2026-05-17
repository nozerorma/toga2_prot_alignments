#!/bin/bash

# Deduplicate a codon alignment by selecting the best assembly per species
# using assembly-quality metadata (mammals only).
#
# Usage:
#   bash scripts/00.dedup_assembly.sh <ali.fa> <out_dir> <metadata.tsv>

RUN_ID=$(date +"%Y%m%d")

ali=${1}
OUT_DIR=${2}
METADATA=${3}

ali_file=$(basename "$ali")
ali_name=$(basename "$ali" .fa)

logdir="${OUT_DIR}/logs/dedup_assembly"
report_dir="${OUT_DIR}/TESTS/Dedup-assembly"

mkdir -p "$logdir" "${report_dir}/no_metadata"

python scripts/local/dedup_by_assembly_quality.py \
    -i  "$ali" \
    -o  "${OUT_DIR}/${ali_file}" \
    -m  "$METADATA" \
    --report              "${report_dir}/${ali_name}-dedup.tsv" \
    --no_metadata_report  "${report_dir}/no_metadata/${ali_name}-no_metadata.tsv" \
    >> "${logdir}/dedup-${RUN_ID}.log" 2>&1

if [ $? -ne 0 ]; then
    echo "ERROR: dedup_by_assembly_quality failed for ${ali_name}" >&2
    exit 1
fi
