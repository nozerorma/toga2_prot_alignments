#!/bin/sh

# Set number of arguments
# Set parameters
ALIGN_DIR=${1} # Expand from CLI if needed
OUT_DIR=${2}

# Cry if no parameters are provided
if [ $# -ne 2 ]; then
    echo "Usage: $0 <alignment_dir> <output_dir>"
    exit 1
fi

for name in ${ALIGN_DIR}/*; do
    gene_file=$(basename $name)
    gene_name=$(basename $name | cut -d. -f1)
    echo "$gene_name"
    echo "$gene_name" >> $OUT_DIR/gene_list.txt
done
