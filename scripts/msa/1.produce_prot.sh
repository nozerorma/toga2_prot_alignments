#!/bin/bash

# Generate a unique run identifier using the current date and time
RUN_ID=$(date +"%Y%m%d")

# Set parameters from command-line arguments
ali=${1}       # Input alignment file
OUT_DIR=${2}   # Directory to store the output

# Extract the base name of the alignment file
ali_name=$(basename "$ali" .fa)
echo "Alignment name: $ali_name"

# Log directory
logdir="${OUT_DIR}/logs/BMGE"

# Create the necessary directories
mkdir -p "$logdir"
mkdir -p "${OUT_DIR}/TRIM"
mkdir -p "${OUT_DIR}/TRACK"
mkdir -p "${OUT_DIR}/PROT"

# Temp output paths (written first for atomicity)
TRIM_TMP="${OUT_DIR}/TRIM/${ali_name}.fa.tmp"
TRACK_TMP="${OUT_DIR}/TRACK/${ali_name}.html.tmp"
PROT_TMP="${OUT_DIR}/PROT/${ali_name}.fa.tmp"

# Final output paths
TRIM_FINAL="${OUT_DIR}/TRIM/${ali_name}.fa"
TRACK_FINAL="${OUT_DIR}/TRACK/${ali_name}.html"
PROT_FINAL="${OUT_DIR}/PROT/${ali_name}.fa"

run_bmge() {
    local input="$1"
    timeout 7200 bmge -i "$input" -t CODON -g 0.1 \
        -of "$TRIM_TMP" \
        -oh "$TRACK_TMP" \
        -oaaf "$PROT_TMP" \
        >> "${logdir}/bmge-${RUN_ID}.log" 2>&1
}

run_bmge "$ali"
BMGE_EXIT=$?

# BMGE v1.12 seems to have a MST bug: hangs indefinitely on certain alignments
# at specific sequence counts (timeout exit = 124). Workaround: append a
# duplicate of the first sequence to shift the count, then strip it from output.
if [ "$BMGE_EXIT" -eq 124 ]; then
    echo "WARNING: BMGE timed out for ${ali_name} — retrying with duplicate-sequence workaround" >&2
    echo "WARNING: BMGE timed out for ${ali_name} — retrying with duplicate-sequence workaround" >> "${logdir}/bmge-${RUN_ID}.log"
    rm -f "$TRIM_TMP" "$TRACK_TMP" "$PROT_TMP"

    # Append a duplicate of the first sequence, labelled with a sentinel tag
    SENTINEL="BMGE_WORKAROUND_DUP"
    ALI_DUP="${TRIM_TMP}.dup_input.fa"
    first_header=$(grep -m1 "^>" "$ali" | sed 's/^>//')
    first_seq=$(awk '/^>/{if(f)exit; f=1; next} f{printf $0}' "$ali")
    cp "$ali" "$ALI_DUP"
    printf ">%s__%s\n%s\n" "$first_header" "$SENTINEL" "$first_seq" >> "$ALI_DUP"

    run_bmge "$ALI_DUP"
    BMGE_EXIT=$?
    rm -f "$ALI_DUP"

    # Strip the sentinel duplicate from all output files
    if [ "$BMGE_EXIT" -eq 0 ] && [ -s "$PROT_TMP" ]; then
        for f in "$TRIM_TMP" "$PROT_TMP"; do
            awk -v tag="__${SENTINEL}" '
                /^>/ { skip = (index($0, tag) > 0); }
                { if (!skip) print }
            ' "$f" > "${f}.clean" && mv "${f}.clean" "$f"
        done
        # HTML track: just remove the sentinel entry line
        if [ -f "$TRACK_TMP" ]; then
            grep -v "$SENTINEL" "$TRACK_TMP" > "${TRACK_TMP}.clean" && mv "${TRACK_TMP}.clean" "$TRACK_TMP"
        fi
    fi
fi

if [ "$BMGE_EXIT" -eq 0 ] && [ -s "$PROT_TMP" ]; then
    mv "$TRIM_TMP"  "$TRIM_FINAL"
    mv "$TRACK_TMP" "$TRACK_FINAL"
    mv "$PROT_TMP"  "$PROT_FINAL"
    echo "BMGE completed for $ali_name"
else
    rm -f "$TRIM_TMP" "$TRACK_TMP" "$PROT_TMP"
    echo "ERROR: BMGE failed for ${ali_name} (exit: ${BMGE_EXIT})" >&2
    exit 1
fi
