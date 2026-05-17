#!/bin/bash

#
# scripts/4a.species_tree_zoonomia.sh
#
# Prune the Zoonomia 241-mammal reference tree to the taxa present in the
# dataset, reconciling non-matching taxa through the mammal taxid table, then
# write rooted and unrooted Newick outputs.
#
# The unrooted output is intended for use as a backbone constraint (-c) in
# scripts/5.species_tree_astral.sh. ASTRAL-IV will place any dataset taxa
# absent from the Zoonomia tree onto the pruned backbone.
#
# Usage:
#   bash scripts/4a.species_tree_zoonomia.sh \
#       <zoonomia_tree> <taxid_table> <out_dir> [taxa_source] [outgroup]
#
# Arguments:
#   zoonomia_tree   Path to the Zoonomia reference tree (Newick, species-name tips)
#   taxid_table     Path to taxa_info/taxid_species_family_mammals.tsv
#                   used to reconcile assembly names to Zoonomia tip labels.
#   out_dir         Base output directory (creates SPECIES_TREE/zoonomia/ subdir)
#   taxa_source     One of:
#                     - path to a text file with assembly names (one per line)
#                     - path to a directory of .fa alignment files (extracts >headers)
#                   Default: auto-detects TRIM/ dir relative to out_dir
#   outgroup        Comma-separated outgroup assembly names for rooting.
#                   Default: auto-detects monotremes (Ornithorhynchus_anatinus,
#                   Tachyglossus_aculeatus) if present in the dataset.
#
# Outputs:
#   <out_dir>/SPECIES_TREE/zoonomia/zoonomia_pruned.rooted.nwk
#   <out_dir>/SPECIES_TREE/zoonomia/zoonomia_pruned.unrooted.nwk
#   <out_dir>/SPECIES_TREE/zoonomia/zoonomia_taxa_reconciliation.tsv
#
# Log:
#   <out_dir>/logs/ZOONOMIA/zoonomia-<RUN_ID>.log
#

RUN_ID=$(date +"%Y%m%d%H%M%S")

ZOONOMIA_TREE=${1}
TAXID_TABLE=${2}
OUT_DIR=${3}
TAXA_SOURCE=${4:-""}
OUTGROUP=${5:-""}

ZOONOMIA_DIR="${OUT_DIR}/SPECIES_TREE/zoonomia"
LOGDIR="${OUT_DIR}/logs/ZOONOMIA"
mkdir -p "$ZOONOMIA_DIR" "$LOGDIR"

LOGFILE="${LOGDIR}/zoonomia-${RUN_ID}.log"

# ── Check inputs ──────────────────────────────────────────────────────────────
if [ -z "$ZOONOMIA_TREE" ] || [ ! -f "$ZOONOMIA_TREE" ]; then
    echo "ERROR: Zoonomia tree not found: ${ZOONOMIA_TREE}" | tee -a "$LOGFILE"
    exit 1
fi

if [ -z "$TAXID_TABLE" ] || [ ! -f "$TAXID_TABLE" ]; then
    echo "ERROR: Taxid table not found: ${TAXID_TABLE}" | tee -a "$LOGFILE"
    exit 1
fi

if [ -z "$OUT_DIR" ]; then
    echo "ERROR: out_dir must be specified." | tee -a "$LOGFILE"
    exit 1
fi

# ── Resolve taxa source ────────────────────────────────────────────────────────
if [ -z "$TAXA_SOURCE" ]; then
    TAXA_SOURCE="${OUT_DIR}/TRIM"
    echo "No taxa_source provided. Auto-detecting: ${TAXA_SOURCE}" | tee -a "$LOGFILE"
fi

# ── Check for existing output ──────────────────────────────────────────────────
ROOTED_OUT="${ZOONOMIA_DIR}/zoonomia_pruned.rooted.nwk"
UNROOTED_OUT="${ZOONOMIA_DIR}/zoonomia_pruned.unrooted.nwk"

if [ -f "$ROOTED_OUT" ] && [ -f "$UNROOTED_OUT" ]; then
    echo "Zoonomia pruned trees already exist. Skipping." | tee -a "$LOGFILE"
    echo "  Rooted:   ${ROOTED_OUT}"
    echo "  Unrooted: ${UNROOTED_OUT}"
    exit 0
fi

# ── Step 1: Extract taxa list ─────────────────────────────────────────────────
RAW_TAXA_FILE=$(mktemp /tmp/zoonomia_taxa_raw_XXXXXX.txt)
KEEP_TAXA_FILE=$(mktemp /tmp/zoonomia_taxa_keep_XXXXXX.txt)
NAME_MAP_FILE=$(mktemp /tmp/zoonomia_namemap_XXXXXX.tsv)
OUTGROUP_FILE=$(mktemp /tmp/zoonomia_outgroup_XXXXXX.txt)
RECON_REPORT="${ZOONOMIA_DIR}/zoonomia_taxa_reconciliation.tsv"

if [ -f "$TAXA_SOURCE" ]; then
    echo "Reading taxa from file: ${TAXA_SOURCE}" | tee -a "$LOGFILE"
    cp "$TAXA_SOURCE" "$RAW_TAXA_FILE"
elif [ -d "$TAXA_SOURCE" ]; then
    echo "Extracting taxa from FASTA headers in: ${TAXA_SOURCE}" | tee -a "$LOGFILE"
    grep "^>" "${TAXA_SOURCE}"/*.fa 2>/dev/null | sed 's/^.*>//' | sort -u > "$RAW_TAXA_FILE"
    N_TAXA=$(wc -l < "$RAW_TAXA_FILE")
    echo "  Extracted ${N_TAXA} unique taxa." | tee -a "$LOGFILE"
else
    echo "ERROR: taxa_source is neither a file nor a directory: ${TAXA_SOURCE}" | tee -a "$LOGFILE"
    rm -f "$RAW_TAXA_FILE" "$KEEP_TAXA_FILE" "$NAME_MAP_FILE" "$OUTGROUP_FILE"
    exit 1
fi

# ── Step 1b: Reconcile assembly names against Zoonomia tips via taxid table ───
python3 - "$ZOONOMIA_TREE" "$RAW_TAXA_FILE" "$TAXID_TABLE" \
    "$KEEP_TAXA_FILE" "$NAME_MAP_FILE" "$OUTGROUP_FILE" "$RECON_REPORT" <<'PYEOF'
import csv
import re
import sys
from collections import defaultdict

MONOTREME_SPECIES = {"Ornithorhynchus_anatinus", "Tachyglossus_aculeatus"}

zoonomia_tree  = sys.argv[1]
raw_taxa_file  = sys.argv[2]
taxid_tsv      = sys.argv[3]
keep_out       = sys.argv[4]
name_map_out   = sys.argv[5]
outgroup_out   = sys.argv[6]
report_out     = sys.argv[7]

# ── Load Zoonomia tip labels ──────────────────────────────────────────────────
with open(zoonomia_tree) as fh:
    text = fh.read().strip()

tips = re.findall(r"'([^']+)'(?=[:),])", text)
if not tips:
    tips = re.findall(r"(?<=[,(])([A-Za-z0-9_.-]+)(?=[:),])", text)
zoonomia_tips = set(tips)

# ── Load raw taxa (assembly names) ────────────────────────────────────────────
raw_taxa = []
seen_raw = set()
with open(raw_taxa_file) as fh:
    for line in fh:
        name = line.strip()
        if not name:
            continue
        if name not in seen_raw:
            raw_taxa.append(name)
            seen_raw.add(name)

# ── Load taxid table: maps assembly names → taxid, taxid → species names ──────
# Header: tax_id  species  family  ...  assembly_name  name_class  ...
# We build: assembly_name → taxid, taxid → list of species names
assembly_to_taxid = {}
taxid_to_species  = defaultdict(list)

with open(taxid_tsv) as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    fieldnames = reader.fieldnames or []
    has_assembly = "assembly_name" in fieldnames

    for row in reader:
        taxid   = row.get("tax_id", "").strip()
        species = row.get("species", "").strip()
        if not taxid or not species:
            continue
        taxid_to_species[taxid].append(species)
        if has_assembly:
            asm = row.get("assembly_name", "").strip()
            if asm:
                assembly_to_taxid[asm] = taxid
        # Also map species_underscore → taxid for direct matching
        sp_und = species.replace(" ", "_")
        if sp_und not in assembly_to_taxid:
            assembly_to_taxid[sp_und] = taxid

def find_zoonomia_tip(taxid):
    """Return the best matching Zoonomia tip for a taxid, or None."""
    candidates = taxid_to_species.get(taxid, [])
    for sp in candidates:
        sp_und = sp.replace(" ", "_")
        if sp_und in zoonomia_tips:
            return sp_und, "taxid_species_match"
        if sp in zoonomia_tips:
            return sp, "taxid_species_match"
    return None, "no_zoonomia_tip_for_taxid"

# ── Reconcile each raw assembly name ─────────────────────────────────────────
keep = []
name_map = {}          # zoonomia_tip → assembly_name
used_tip = {}          # zoonomia_tip → assembly_name (collision detection)
report_rows = []
monotreme_assemblies = {}

for raw in raw_taxa:
    if raw in zoonomia_tips:
        # Assembly name directly matches a Zoonomia tip (unlikely but handled)
        tip    = raw
        method = "direct_tip_match"
        status = "resolved"
        taxid  = assembly_to_taxid.get(raw, "")
    else:
        taxid = assembly_to_taxid.get(raw, "")
        if not taxid:
            tip    = ""
            method = "no_taxid_in_table"
            status = "unresolved"
        else:
            tip, method = find_zoonomia_tip(taxid)
            status = "resolved" if tip else "unresolved"

    if status == "resolved":
        prev = used_tip.get(tip)
        if prev is not None and prev != raw:
            status = "unresolved"
            method = "conflict_same_zoonomia_tip"
            tip    = ""
        else:
            used_tip[tip] = raw
            keep.append(raw)
            if tip != raw:
                name_map[tip] = raw
            # Track monotremes for outgroup
            sp_und = tip  # tip is already underscore form
            if sp_und in MONOTREME_SPECIES:
                monotreme_assemblies[sp_und] = raw

    report_rows.append({
        "dataset_assembly": raw,
        "tax_id":           taxid,
        "zoonomia_tip":     tip,
        "final_label":      raw if status == "resolved" else "",
        "status":           status,
        "method":           method,
    })

with open(keep_out, "w") as fh:
    for name in sorted(set(keep)):
        fh.write(name + "\n")

with open(name_map_out, "w") as fh:
    for tip, final in sorted(name_map.items()):
        fh.write(f"{tip}\t{final}\n")

# Outgroup: monotremes (assembly names) if present, else empty
outgroup_parts = [
    monotreme_assemblies[sp]
    for sp in ["Ornithorhynchus_anatinus", "Tachyglossus_aculeatus"]
    if sp in monotreme_assemblies
]
with open(outgroup_out, "w") as fh:
    fh.write(",".join(outgroup_parts) + "\n")

with open(report_out, "w", newline="") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=["dataset_assembly", "tax_id", "zoonomia_tip", "final_label", "status", "method"],
        delimiter="\t",
    )
    writer.writeheader()
    writer.writerows(report_rows)

n_total      = len(raw_taxa)
n_resolved   = sum(1 for r in report_rows if r["status"] == "resolved")
n_unresolved = n_total - n_resolved
n_renamed    = len(name_map)

print(f"Zoonomia tips loaded:          {len(zoonomia_tips)}")
print(f"Dataset assemblies input:      {n_total}")
print(f"Resolved for pruning:          {n_resolved}")
print(f"Unresolved (absent in Zoonomia — will be placed by ASTRAL): {n_unresolved}")
print(f"Renamed tips via taxid table:  {n_renamed}")
print(f"Outgroup assemblies:           {outgroup_parts}")
print(f"Reconciliation report -> {report_out}")
PYEOF

EXIT_CODE=$?
if [ $EXIT_CODE -ne 0 ]; then
    echo "ERROR: Zoonomia taxa reconciliation failed (exit code ${EXIT_CODE})." | tee -a "$LOGFILE"
    rm -f "$RAW_TAXA_FILE" "$KEEP_TAXA_FILE" "$NAME_MAP_FILE" "$OUTGROUP_FILE"
    exit $EXIT_CODE
fi

N_KEEP=$(wc -l < "$KEEP_TAXA_FILE")
N_REMAP=$(wc -l < "$NAME_MAP_FILE")
N_TOTAL=$(wc -l < "$RAW_TAXA_FILE")
N_UNRESOLVED=$(( N_TOTAL - N_KEEP ))

echo "Pruning Zoonomia tree to ${N_KEEP} reconciled taxa (renamed=${N_REMAP}, absent_from_zoonomia=${N_UNRESOLVED}) ..." | tee -a "$LOGFILE"

# Resolve outgroup: use provided outgroup arg if given, else auto-detected monotremes
if [ -n "$OUTGROUP" ]; then
    ROOTING_OUTGROUP="$OUTGROUP"
else
    ROOTING_OUTGROUP=$(cat "$OUTGROUP_FILE" | tr -d '[:space:]')
fi
echo "Outgroup for rooting: ${ROOTING_OUTGROUP:-none (midpoint)}" | tee -a "$LOGFILE"

# ── Step 2: Prune tree via shared Python script ───────────────────────────────
(
    python scripts/4b.prune_reference_tree.py \
        --tree       "$ZOONOMIA_TREE" \
        --schema     newick \
        --keep       "$KEEP_TAXA_FILE" \
        --name_map   "$NAME_MAP_FILE" \
        ${ROOTING_OUTGROUP:+--outgroup "$ROOTING_OUTGROUP"} \
        --out_dir    "$ZOONOMIA_DIR" \
        --prefix     zoonomia_pruned
) 2>&1 | tee -a "$LOGFILE"

EXIT_CODE=${PIPESTATUS[0]}

# ── Clean up temp files ───────────────────────────────────────────────────────
rm -f "$RAW_TAXA_FILE" "$KEEP_TAXA_FILE" "$NAME_MAP_FILE" "$OUTGROUP_FILE"

if [ $EXIT_CODE -ne 0 ]; then
    echo "ERROR: prune_reference_tree.py failed (exit code ${EXIT_CODE})." | tee -a "$LOGFILE"
    exit $EXIT_CODE
fi

echo "" | tee -a "$LOGFILE"
echo "Zoonomia pruned tree (rooted)   → ${ROOTED_OUT}" | tee -a "$LOGFILE"
echo "Zoonomia pruned tree (unrooted) → ${UNROOTED_OUT}" | tee -a "$LOGFILE"
echo "  → Pass unrooted tree to ASTRAL-IV: -c ${UNROOTED_OUT}" | tee -a "$LOGFILE"
echo "Log → ${LOGFILE}"
