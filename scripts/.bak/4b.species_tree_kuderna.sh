#!/bin/bash

#
# scripts/4b.species_tree_kuderna.sh
#
# Prune the Kuderna 2023 primate tree to the taxa present in TRIM alignments
# (or a provided taxa list), reconciling non-matching taxa through
# taxa_info/taxid_species_family_primates.tsv, then write rooted and unrooted
# Newick outputs.
#
# Usage:
#   bash scripts/4b.species_tree_kuderna.sh \
#       <kuderna_tree> <out_dir> [taxa_source] [primate_taxid_table]
#
# Arguments:
#   kuderna_tree   Path to primates_233_fossil-cal.tree (Newick, species-name tips)
#   out_dir        Base output directory (creates SPECIES_TREE/kuderna/ subdir)
#   taxa_source    One of:
#                    - path to a text file with species names (one per line)
#                    - path to a directory of .fa alignment files (extracts >headers)
#                  Default: auto-detects TRIM/ dir relative to out_dir
#   primate_taxid_table
#                  Path to taxa_info/taxid_species_family_primates.tsv
#                  used to reconcile taxa names absent from Kuderna tips.
#                  Default: taxa_info/taxid_species_family_primates.tsv
#
# Outgroup for rooting: Mus_musculus,Oryctolagus_cuniculus (rodent outgroups
#   present in Kuderna 2023 tree)
#
# Outputs:
#   <out_dir>/SPECIES_TREE/kuderna/kuderna_pruned.rooted.nwk
#   <out_dir>/SPECIES_TREE/kuderna/kuderna_pruned.unrooted.nwk
#   <out_dir>/SPECIES_TREE/kuderna/kuderna_taxa_reconciliation.tsv
#
# Log:
#   <out_dir>/logs/KUDERNA/kuderna-<RUN_ID>.log
#

RUN_ID=$(date +"%Y%m%d%H%M%S")

KUDERNA_TREE=${1}
OUT_DIR=${2}
TAXA_SOURCE=${3:-""}
PRIMATE_TAXID_TABLE=${4:-"taxa_info/taxid_species_family_primates.tsv"}

KUDERNA_DIR="${OUT_DIR}/SPECIES_TREE/kuderna"
LOGDIR="${OUT_DIR}/logs/KUDERNA"
mkdir -p "$KUDERNA_DIR" "$LOGDIR"

LOGFILE="${LOGDIR}/kuderna-${RUN_ID}.log"

# ── Check inputs ──────────────────────────────────────────────────────────────
if [ -z "$KUDERNA_TREE" ] || [ ! -f "$KUDERNA_TREE" ]; then
    echo "ERROR: Kuderna tree not found: ${KUDERNA_TREE}" | tee -a "$LOGFILE"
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
ROOTED_OUT="${KUDERNA_DIR}/kuderna_pruned.rooted.nwk"
UNROOTED_OUT="${KUDERNA_DIR}/kuderna_pruned.unrooted.nwk"

if [ -f "$ROOTED_OUT" ] && [ -f "$UNROOTED_OUT" ]; then
    echo "Kuderna pruned trees already exist. Skipping." | tee -a "$LOGFILE"
    echo "  Rooted:   ${ROOTED_OUT}"
    echo "  Unrooted: ${UNROOTED_OUT}"
    exit 0
fi

# ── Step 1: Extract taxa list ─────────────────────────────────────────────────
# Prefer WORK_TMPDIR (set in SBATCH scripts), then SLURM's $TMPDIR, then /tmp
_KUDERNA_TMPDIR="${WORK_TMPDIR:-${TMPDIR:-/tmp}}"
echo "DEBUG: using tmpdir=${_KUDERNA_TMPDIR}" | tee -a "$LOGFILE"
mkdir -p "$_KUDERNA_TMPDIR"

RAW_TAXA_FILE=$(mktemp "${_KUDERNA_TMPDIR}/kuderna_taxa_raw_XXXXXX.txt")
KEEP_TAXA_FILE=$(mktemp "${_KUDERNA_TMPDIR}/kuderna_taxa_keep_XXXXXX.txt")
NAME_MAP_FILE=$(mktemp "${_KUDERNA_TMPDIR}/kuderna_namemap_XXXXXX.tsv")
RECON_REPORT="${KUDERNA_DIR}/kuderna_taxa_reconciliation.tsv"

echo "DEBUG: RAW_TAXA_FILE=${RAW_TAXA_FILE}" | tee -a "$LOGFILE"
echo "DEBUG: KEEP_TAXA_FILE=${KEEP_TAXA_FILE}" | tee -a "$LOGFILE"
echo "DEBUG: NAME_MAP_FILE=${NAME_MAP_FILE}" | tee -a "$LOGFILE"

if [ -f "$TAXA_SOURCE" ]; then
    # taxa_source is a plain text file — use directly
    echo "Reading taxa from file: ${TAXA_SOURCE}" | tee -a "$LOGFILE"
    cp "$TAXA_SOURCE" "$RAW_TAXA_FILE"
elif [ -d "$TAXA_SOURCE" ]; then
    # taxa_source is a directory of .fa files — extract FASTA headers
    echo "Extracting taxa from FASTA headers in: ${TAXA_SOURCE}" | tee -a "$LOGFILE"
    N_FA=$(find "${TAXA_SOURCE}" -maxdepth 1 -name "*.fa" | wc -l)
    echo "DEBUG: found ${N_FA} .fa files in ${TAXA_SOURCE}" | tee -a "$LOGFILE"
    grep "^>" "${TAXA_SOURCE}"/*.fa 2>/dev/null | sed 's/^.*>//' | sort -u > "$RAW_TAXA_FILE"
    N_TAXA=$(wc -l < "$RAW_TAXA_FILE")
    echo "  Extracted ${N_TAXA} unique taxa." | tee -a "$LOGFILE"
    if [ "$N_TAXA" -eq 0 ]; then
        echo "ERROR: Extracted 0 taxa from ${TAXA_SOURCE}. Check .fa files and FASTA headers." | tee -a "$LOGFILE"
        rm -f "$RAW_TAXA_FILE" "$KEEP_TAXA_FILE" "$NAME_MAP_FILE"
        exit 1
    fi
else
    echo "ERROR: taxa_source is neither a file nor a directory: ${TAXA_SOURCE}" | tee -a "$LOGFILE"
    rm -f "$RAW_TAXA_FILE" "$KEEP_TAXA_FILE" "$NAME_MAP_FILE"
    exit 1
fi

# ── Step 1b: Reconcile taxa names against Kuderna tips via primate taxid table ─
if [ ! -f "$PRIMATE_TAXID_TABLE" ]; then
    echo "ERROR: primate taxid table not found: ${PRIMATE_TAXID_TABLE}" | tee -a "$LOGFILE"
    rm -f "$RAW_TAXA_FILE" "$KEEP_TAXA_FILE" "$NAME_MAP_FILE"
    exit 1
fi

python3 - "$KUDERNA_TREE" "$RAW_TAXA_FILE" "$PRIMATE_TAXID_TABLE" \
    "$KEEP_TAXA_FILE" "$NAME_MAP_FILE" "$RECON_REPORT" <<'PYEOF'
import csv
import re
import sys
from collections import defaultdict

kuderna_tree = sys.argv[1]
raw_taxa_file = sys.argv[2]
taxid_tsv = sys.argv[3]
keep_out = sys.argv[4]
name_map_out = sys.argv[5]
report_out = sys.argv[6]

with open(kuderna_tree) as fh:
    text = fh.read().strip()

tips = re.findall(r"'([^']+)'(?=[:),])", text)
if not tips:
    tips = re.findall(r"(?<=[,(])([A-Za-z0-9_.-]+)(?=[:),])", text)
kuderna_tips = set(tips)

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

rows = []
name_to_taxid = {}
taxid_to_rows = defaultdict(list)
with open(taxid_tsv) as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    for row in reader:
        rows.append(row)
        species = row["species"].strip()
        taxid = row["tax_id"].strip()
        if species and taxid:
            name_to_taxid[species] = taxid
            taxid_to_rows[taxid].append(row)

def choose_candidate_for_taxid(taxid):
    entries = taxid_to_rows.get(taxid, [])
    scientific = [e["species"] for e in entries
                  if e.get("name_class", "").strip() == "scientific name"
                  and e["species"] in kuderna_tips]
    if scientific:
        return scientific[0], "taxid_scientific_name"

    aliases = [e["species"] for e in entries if e["species"] in kuderna_tips]
    if aliases:
        return sorted(set(aliases))[0], "taxid_synonym_alias"

    return None, "no_kuderna_alias_for_taxid"

resolved = []
name_map = {}
keep = []
used_tip_to_target = {}
report_rows = []

for raw in raw_taxa:
    if raw in kuderna_tips:
        tip = raw
        method = "direct_tip_match"
        taxid = name_to_taxid.get(raw, "")
        status = "resolved"
    else:
        taxid = name_to_taxid.get(raw, "")
        if not taxid:
            tip = ""
            method = "no_taxid_in_primates_table"
            status = "unresolved"
        else:
            tip, method = choose_candidate_for_taxid(taxid)
            status = "resolved" if tip else "unresolved"

    if status == "resolved":
        # Avoid mapping the same Kuderna tip to different dataset taxa.
        prev = used_tip_to_target.get(tip)
        if prev is not None and prev != raw:
            status = "unresolved"
            method = "conflict_same_kuderna_tip"
            tip = ""
        else:
            used_tip_to_target[tip] = raw
            keep.append(raw)
            if tip != raw:
                name_map[tip] = raw
            resolved.append(raw)

    report_rows.append({
        "dataset_taxon": raw,
        "tax_id": taxid,
        "kuderna_tip": tip,
        "final_label": raw if status == "resolved" else "",
        "status": status,
        "method": method,
    })

with open(keep_out, "w") as fh:
    for name in sorted(set(keep)):
        fh.write(name + "\n")

with open(name_map_out, "w") as fh:
    for tip, final in sorted(name_map.items()):
        fh.write(f"{tip}\t{final}\n")

with open(report_out, "w", newline="") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=["dataset_taxon", "tax_id", "kuderna_tip", "final_label", "status", "method"],
        delimiter="\t",
    )
    writer.writeheader()
    writer.writerows(report_rows)

n_total = len(raw_taxa)
n_resolved = sum(1 for r in report_rows if r["status"] == "resolved")
n_unresolved = n_total - n_resolved
n_renamed = len(name_map)

print(f"Kuderna tips loaded: {len(kuderna_tips)}")
print(f"Dataset taxa input: {n_total}")
print(f"Resolved for pruning: {n_resolved}")
print(f"Unresolved: {n_unresolved}")
print(f"Renamed tips via taxid reconciliation: {n_renamed}")
print(f"Reconciliation report -> {report_out}")
PYEOF

EXIT_CODE=$?
if [ $EXIT_CODE -ne 0 ]; then
    echo "ERROR: Kuderna taxa reconciliation failed (exit code ${EXIT_CODE})." | tee -a "$LOGFILE"
    rm -f "$RAW_TAXA_FILE" "$KEEP_TAXA_FILE" "$NAME_MAP_FILE"
    exit $EXIT_CODE
fi

N_KEEP=$(wc -l < "$KEEP_TAXA_FILE")
N_REMAP=$(wc -l < "$NAME_MAP_FILE")
N_UNRESOLVED=$(( $(wc -l < "$RAW_TAXA_FILE") - N_KEEP ))
echo "Pruning Kuderna tree to ${N_KEEP} reconciled taxa (renamed=${N_REMAP}, unresolved=${N_UNRESOLVED}) ..." | tee -a "$LOGFILE"

# ── Step 2: Prune tree via Python script ──────────────────────────────────────
(
    python scripts/4b.prune_reference_tree.py \
        --tree       "$KUDERNA_TREE" \
        --schema     newick \
        --keep       "$KEEP_TAXA_FILE" \
        --name_map   "$NAME_MAP_FILE" \
        --outgroup   "Mus_musculus,Oryctolagus_cuniculus" \
        --out_dir    "$KUDERNA_DIR" \
        --prefix     kuderna_pruned
) 2>&1 | tee -a "$LOGFILE"

EXIT_CODE=${PIPESTATUS[0]}

# ── Clean up temp files ───────────────────────────────────────────────────────
rm -f "$RAW_TAXA_FILE" "$KEEP_TAXA_FILE" "$NAME_MAP_FILE"

if [ $EXIT_CODE -ne 0 ]; then
    echo "ERROR: prune_reference_tree.py failed (exit code ${EXIT_CODE})." | tee -a "$LOGFILE"
    exit $EXIT_CODE
fi

echo "" | tee -a "$LOGFILE"
echo "Kuderna pruned tree (rooted)   → ${ROOTED_OUT}" | tee -a "$LOGFILE"
echo "Kuderna pruned tree (unrooted) → ${UNROOTED_OUT}" | tee -a "$LOGFILE"
echo "Log → ${LOGFILE}"
