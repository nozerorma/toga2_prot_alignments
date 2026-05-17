#!/bin/sh

PYTHON_BIN="${PYTHON_BIN:-python}"

if ! command -v "$PYTHON_BIN" >/dev/null 2>&1; then
    echo "ERROR: Python interpreter not found: ${PYTHON_BIN}" >&2
    exit 1
fi

# Generate a unique run identifier using the current date and time
RUN_ID=`date +"%Y%m%d"`

# Set parameters from command-line arguments
ali=${1} # Directory containing the alignment files
OUT_DIR=${2}   # Directory to store the output

# Extract the base name of the alignment file
ali_file=$(basename $ali)
# Extract the name without the .fa extension
ali_name=$(basename $ali .fa)

# Subdirectory for storing chisq-square test results
ALI_TEST=${OUT_DIR}/TESTS

# Log directory for recording the output of the script's operations
logdir="${OUT_DIR}/logs/Ali_chisq"

# Create the necessary directories
mkdir -p $logdir
mkdir -p ${ALI_TEST}/Removed-species

# Perform chisq test on the alignment using the chisq-test.py script
($PYTHON_BIN scripts/local/chisq-test.py -i $ali \
    -o ${OUT_DIR}/${ali_file} \
    -ot ${ALI_TEST}/${ali_name}.txt \
    -or ${ALI_TEST}/Removed-species/${ali_name}-summary.txt
) >> ${logdir}/alichisq-${RUN_ID}.log
