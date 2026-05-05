#!/bin/bash

#
# scripts/4c.species_tree_phylacine.sh
#
# Prune the PHYLACINE mammal supertree to the mammalian dataset, then write
# rooted and unrooted Newick outputs.
#
# Usage:
#   New taxid/species mode:
#     bash scripts/4c.species_tree_phylacine.sh \
#         <phylacine_tree> <taxid_table> <resolution_table> <out_dir>
#
#   Legacy assembly mode:
#     bash scripts/4c.species_tree_phylacine.sh \
#         <phylacine_tree> <synonym_table> <assembly_map_tsv> <out_dir>
#
# Arguments:
#   phylacine_tree     Path to Complete_phylogeny_phylacine.nex (Nexus format)
#   taxid_table        Path to taxa_info/taxid_species_family_mammals.tsv
#   resolution_table   Path to taxa_info/phylacine_resolution_mammals.tsv
#   synonym_table      Path to taxa_info/synonym_resolution_final.tsv (legacy)
#   assembly_map_tsv   Path to assemblies_and_species_mammals_merged.tsv (legacy)
#   out_dir            Base output directory
#
# In the new taxid/species mode, collisions against a single PHYLACINE tip are
# expanded into zero-length sister leaves so every dataset species is preserved.
#
# Outputs:
#   <out_dir>/SPECIES_TREE/phylacine/phylacine_pruned.rooted.nwk
#   <out_dir>/SPECIES_TREE/phylacine/phylacine_pruned.unrooted.nwk
#
# Log:
#   <out_dir>/logs/PHYLACINE/phylacine-<RUN_ID>.log
#

RUN_ID=$(date +"%Y%m%d%H%M%S")

PHYLACINE_TREE=${1}
ARG2=${2}
ARG3=${3}
OUT_DIR=${4}

if [ -z "$PHYLACINE_TREE" ] || [ -z "$ARG2" ] || [ -z "$ARG3" ] || [ -z "$OUT_DIR" ]; then
    echo "ERROR: Missing required arguments."
    exit 1
fi

ARG2_HEADER=$(head -n 1 "$ARG2" 2>/dev/null || true)
if [[ "$ARG2_HEADER" == tax_id$'\t'species$'\t'family* ]]; then
    TAXID_TABLE=${ARG2}
    RESOLUTION_TABLE=${ARG3}

    PHYLACINE_DIR="${OUT_DIR}/SPECIES_TREE/phylacine"
    LOGDIR="${OUT_DIR}/logs/PHYLACINE"
    mkdir -p "$PHYLACINE_DIR" "$LOGDIR"

    LOGFILE="${LOGDIR}/phylacine-${RUN_ID}.log"

    for f in "$PHYLACINE_TREE" "$TAXID_TABLE" "$RESOLUTION_TABLE"; do
        if [ ! -f "$f" ]; then
            echo "ERROR: Required file not found: ${f}" | tee -a "$LOGFILE"
            exit 1
        fi
    done

    ROOTED_OUT="${PHYLACINE_DIR}/phylacine_pruned.rooted.nwk"
    UNROOTED_OUT="${PHYLACINE_DIR}/phylacine_pruned.unrooted.nwk"

    if [ -f "$ROOTED_OUT" ] && [ -f "$UNROOTED_OUT" ]; then
        echo "PHYLACINE pruned trees already exist. Skipping." | tee -a "$LOGFILE"
        echo "  Rooted:   ${ROOTED_OUT}"
        echo "  Unrooted: ${UNROOTED_OUT}"
        exit 0
    fi

    (
        python scripts/4c.prune_phylacine_taxid.py \
            --tree             "$PHYLACINE_TREE" \
            --taxid_table      "$TAXID_TABLE" \
            --resolution_table "$RESOLUTION_TABLE" \
            --out_dir          "$PHYLACINE_DIR" \
            --prefix           phylacine_pruned
    ) 2>&1 | tee -a "$LOGFILE"

    EXIT_CODE=${PIPESTATUS[0]}
    if [ $EXIT_CODE -ne 0 ]; then
        echo "ERROR: 4c.prune_phylacine_taxid.py failed (exit code ${EXIT_CODE})." | tee -a "$LOGFILE"
        exit $EXIT_CODE
    fi

    echo "" | tee -a "$LOGFILE"
    echo "PHYLACINE pruned tree (rooted)   → ${ROOTED_OUT}" | tee -a "$LOGFILE"
    echo "PHYLACINE pruned tree (unrooted) → ${UNROOTED_OUT}" | tee -a "$LOGFILE"
    echo "Log → ${LOGFILE}"
    exit 0
fi

SYNONYM_TABLE=${ARG2}
ASSEMBLY_MAP=${ARG3}

PHYLACINE_DIR="${OUT_DIR}/SPECIES_TREE/phylacine"
LOGDIR="${OUT_DIR}/logs/PHYLACINE"
mkdir -p "$PHYLACINE_DIR" "$LOGDIR"

LOGFILE="${LOGDIR}/phylacine-${RUN_ID}.log"

# ── Check inputs ──────────────────────────────────────────────────────────────
for f in "$PHYLACINE_TREE" "$SYNONYM_TABLE" "$ASSEMBLY_MAP"; do
    if [ ! -f "$f" ]; then
        echo "ERROR: Required file not found: ${f}" | tee -a "$LOGFILE"
        exit 1
    fi
done

if [ -z "$OUT_DIR" ]; then
    echo "ERROR: out_dir must be specified." | tee -a "$LOGFILE"
    exit 1
fi

# ── Check for existing output ──────────────────────────────────────────────────
ROOTED_OUT="${PHYLACINE_DIR}/phylacine_pruned.rooted.nwk"
UNROOTED_OUT="${PHYLACINE_DIR}/phylacine_pruned.unrooted.nwk"

if [ -f "$ROOTED_OUT" ] && [ -f "$UNROOTED_OUT" ]; then
    echo "PHYLACINE pruned trees already exist. Skipping." | tee -a "$LOGFILE"
    echo "  Rooted:   ${ROOTED_OUT}"
    echo "  Unrooted: ${UNROOTED_OUT}"
    exit 0
fi

# ── Step 1: Build name_map and keep_set using Python ─────────────────────────
NAME_MAP_FILE=$(mktemp /tmp/phylacine_namemap_XXXXXX.tsv)
KEEP_FILE=$(mktemp /tmp/phylacine_keep_XXXXXX.txt)
OUTGROUP_FILE=$(mktemp /tmp/phylacine_outgroup_XXXXXX.txt)

python3 - "$SYNONYM_TABLE" "$ASSEMBLY_MAP" "$NAME_MAP_FILE" "$KEEP_FILE" "$OUTGROUP_FILE" <<'PYEOF'
import sys
import os

synonym_table  = sys.argv[1]
assembly_map   = sys.argv[2]
name_map_file  = sys.argv[3]
keep_file      = sys.argv[4]
outgroup_file  = sys.argv[5]

OUTGROUP_SPECIES = {"Ornithorhynchus_anatinus", "Tachyglossus_aculeatus"}

# ── Parse assembly map: col1=Directory Name (contains assembly name field),
#    col2=Species (space-separated -> underscore for matching)
# Format: "DirName\tSpecies\t..."
# Assembly name is field 7 (0-indexed col6) in Directory Name: HLxxx or GCA...
# Actually, col1 is the full "Directory Name" like:
#   Accipiter_cooperii__Coopers_hawk__HLaccCoo1__GCA_024222105.1
# The assembly name is the 3rd double-underscore field (index 2).
# col2 (index 1) is "Species" with spaces -> we underscore it for comparison.

species_to_assembly = {}   # species_underscore -> assembly_name
outgroup_assemblies = {}   # species_underscore -> assembly_name (only monotremes)

with open(assembly_map) as fh:
    header = fh.readline()  # skip header
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 7:
            continue
        dir_name = parts[0].strip()
        species  = parts[1].strip()

        # Extract assembly name from directory name (__ separated)
        dir_fields = dir_name.split("__")
        if len(dir_fields) >= 3:
            assembly = dir_fields[2].strip()
        else:
            # Fallback: use col7 if available
            assembly = parts[6].strip() if len(parts) > 6 else dir_fields[0]

        species_underscore = species.replace(" ", "_")
        species_to_assembly[species_underscore] = assembly

        if species_underscore in OUTGROUP_SPECIES:
            outgroup_assemblies[species_underscore] = assembly

# ── Parse synonym table: col1=dataset_name, col4=phylacine_match (1-indexed)
# Header: dataset_name  taxid  ncbi_accepted_name  phylacine_match  match_type
synonym_to_dataset = {}  # phylacine_name -> dataset_name (species_underscore)

with open(synonym_table) as fh:
    header = fh.readline()  # skip header
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 4:
            continue
        dataset_name   = parts[0].strip()   # col1: e.g. Alexandromys_fortis
        phylacine_name = parts[3].strip()   # col4: e.g. Microtus_fortis
        if phylacine_name and dataset_name:
            # Map phylacine_name -> the dataset_name (which is species_underscore)
            synonym_to_dataset[phylacine_name] = dataset_name

# ── Build name_map: phylacine_name -> assembly_name
# Strategy:
#   1. Direct match: species_underscore in species_to_assembly
#   2. Synonym match: phylacine_name found via synonym_to_dataset -> dataset -> assembly
name_map = {}   # phylacine_name -> assembly_name
used_assemblies = set()

for species_underscore, assembly in species_to_assembly.items():
    # Direct match: the species is present in PHYLACINE under its own name
    phylacine_name = species_underscore
    if phylacine_name not in name_map:
        name_map[phylacine_name] = assembly
        used_assemblies.add(assembly)

# Synonym overrides: if a species_underscore has a known PHYLACINE synonym,
# map that synonym to the assembly instead
for phylacine_name, dataset_name in synonym_to_dataset.items():
    if dataset_name in species_to_assembly:
        assembly = species_to_assembly[dataset_name]
        # Override with the synonym mapping (PHYLACINE name -> assembly)
        name_map[phylacine_name] = assembly

# ── Write outputs
with open(name_map_file, "w") as fh:
    for phylacine_name, assembly in sorted(name_map.items()):
        fh.write(f"{phylacine_name}\t{assembly}\n")

keep_set = sorted(set(name_map.values()))
with open(keep_file, "w") as fh:
    for a in keep_set:
        fh.write(a + "\n")

# ── Determine outgroup assembly names
outgroup_parts = []
for sp in ["Ornithorhynchus_anatinus", "Tachyglossus_aculeatus"]:
    if sp in outgroup_assemblies:
        outgroup_parts.append(outgroup_assemblies[sp])
    elif sp in name_map:
        # name_map key IS the phylacine name (same as species_underscore here)
        outgroup_parts.append(name_map[sp])

with open(outgroup_file, "w") as fh:
    fh.write(",".join(outgroup_parts) + "\n")

print(f"name_map: {len(name_map)} entries")
print(f"keep_set: {len(keep_set)} assemblies")
print(f"outgroup assemblies: {outgroup_parts}")
PYEOF

EXIT_CODE=$?
if [ $EXIT_CODE -ne 0 ]; then
    echo "ERROR: Building name_map failed (exit code ${EXIT_CODE})." | tee -a "$LOGFILE"
    rm -f "$NAME_MAP_FILE" "$KEEP_FILE" "$OUTGROUP_FILE"
    exit $EXIT_CODE
fi

OUTGROUP=$(cat "$OUTGROUP_FILE" | tr -d '[:space:]')
N_MAP=$(wc -l < "$NAME_MAP_FILE")
N_KEEP=$(wc -l < "$KEEP_FILE")

echo "Built name_map with ${N_MAP} entries and keep_set with ${N_KEEP} assemblies." | tee -a "$LOGFILE"
echo "Outgroup taxa for rooting: ${OUTGROUP}" | tee -a "$LOGFILE"

# ── Step 2: Prune and root PHYLACINE tree ─────────────────────────────────────
echo "Pruning PHYLACINE tree ..." | tee -a "$LOGFILE"

(
    python scripts/4b.prune_reference_tree.py \
        --tree       "$PHYLACINE_TREE" \
        --schema     nexus \
        --keep       "$KEEP_FILE" \
        --name_map   "$NAME_MAP_FILE" \
        --outgroup   "$OUTGROUP" \
        --out_dir    "$PHYLACINE_DIR" \
        --prefix     phylacine_pruned
) 2>&1 | tee -a "$LOGFILE"

EXIT_CODE=${PIPESTATUS[0]}

# ── Clean up temp files ───────────────────────────────────────────────────────
rm -f "$NAME_MAP_FILE" "$KEEP_FILE" "$OUTGROUP_FILE"

if [ $EXIT_CODE -ne 0 ]; then
    echo "ERROR: prune_reference_tree.py failed (exit code ${EXIT_CODE})." | tee -a "$LOGFILE"
    exit $EXIT_CODE
fi

echo "" | tee -a "$LOGFILE"
echo "PHYLACINE pruned tree (rooted)   → ${ROOTED_OUT}" | tee -a "$LOGFILE"
echo "PHYLACINE pruned tree (unrooted) → ${UNROOTED_OUT}" | tee -a "$LOGFILE"
echo "Log → ${LOGFILE}"
