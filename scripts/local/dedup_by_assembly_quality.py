#!/usr/bin/env python3
"""
Deduplicate a codon MSA by selecting the best assembly per species using
assembly-quality metadata.  Sequences whose assembly name cannot be found in
the metadata are kept as-is (never deduplicated against each other) and are
listed in a separate no-metadata report.

Header format expected: >vs_<Assembly name>   (e.g. >vs_HLcarPer3)

Priority order for selecting the best assembly per species:
  1. NCBI assembly status  (Complete Genome / Chromosome > Scaffold > Contig > unknown)
  2. scaffold N50 (bp)     (higher is better)
  3. No. ancestral genes with intact ORF  (higher is better)
  4. contig N50 (bp)       (higher is better)
  5. Non-gap length in the alignment  (fallback, higher is better)
"""

import argparse
import csv
import os
from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment

# ---------------------------------------------------------------------------
# Assembly-status ranking (lower rank = higher quality)
# ---------------------------------------------------------------------------
STATUS_RANK = {
    "Complete Genome": 0,
    "Chromosome":      0,
    "Scaffold":        1,
    "Contig":          2,
}

def _status_rank(status: str) -> int:
    return STATUS_RANK.get(status.strip(), 3)


def _non_gap_len(record) -> int:
    return sum(1 for c in str(record.seq) if c not in "-?")


# ---------------------------------------------------------------------------
# Metadata loading
# ---------------------------------------------------------------------------
def load_metadata(tsv_path: str) -> dict:
    """
    Return a dict keyed by 'Assembly name' with the full metadata row as a dict.
    Column names are used verbatim as they appear in the TSV header.
    """
    meta = {}
    with open(tsv_path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            asm = row["Assembly name"].strip()
            if asm:
                meta[asm] = row
    return meta


# ---------------------------------------------------------------------------
# Quality sort key
# ---------------------------------------------------------------------------
def quality_key(record, meta_row):
    """
    Returns a tuple used for sorting; *lower* tuple = *better* quality.
    Negate numeric fields because max is better but we use min-sort convention.
    """
    if meta_row is None:
        return (4, 0, 0, 0, -_non_gap_len(record))

    def _int(field):
        try:
            return int(str(meta_row[field]).replace(",", "").strip())
        except (ValueError, KeyError):
            return 0

    return (
        _status_rank(meta_row["NCBI assembly status"]),
        -_int("scaffold N50 (bp)"),
        -_int("No. ancestral genes with intact ORF"),
        -_int("contig N50 (bp)"),
        -_non_gap_len(record),
    )


# ---------------------------------------------------------------------------
# Core deduplication
# ---------------------------------------------------------------------------
def dedup_alignment(alignment, meta: dict):
    """
    Group sequences by species (via metadata lookup on assembly name).
    For each species keep the record with the best quality key.
    Sequences not found in metadata are kept without deduplication.

    Returns:
        deduplicated MultipleSeqAlignment
        list of dedup report rows  (species with >1 assembly resolved)
        list of no-metadata report rows  (sequences not in metadata)
    """
    known_species: dict[str, list] = {}   # species_name -> [(record, meta_row)]
    unknown: list = []                     # records with no metadata match
    no_meta_rows: list = []

    for record in alignment:
        asm = record.id
        if asm.startswith("vs_"):
            asm = asm[3:]
        asm = asm.split()[0]

        row = meta.get(asm)
        if row is None:
            unknown.append(record)
            no_meta_rows.append({"sequence_id": record.id, "assembly_name": asm})
        else:
            sp = row["Species"].strip()
            known_species.setdefault(sp, []).append((record, row))

    kept = []
    dedup_rows = []

    for sp, candidates in known_species.items():
        best_rec, best_row = min(candidates, key=lambda x: quality_key(x[0], x[1]))
        kept.append(best_rec)
        if len(candidates) > 1:
            dedup_rows.append({
                "species":            sp,
                "n_assemblies":       len(candidates),
                "kept_assembly":      best_row["Assembly name"],
                "kept_status":        best_row["NCBI assembly status"],
                "kept_scaffold_N50":  best_row["scaffold N50 (bp)"],
                "kept_intact_ORF":    best_row["No. ancestral genes with intact ORF"],
                "kept_contig_N50":    best_row["contig N50 (bp)"],
                "discarded":          ",".join(
                    r["Assembly name"] for rec, r in candidates
                    if r["Assembly name"] != best_row["Assembly name"]
                ),
            })

    kept.extend(unknown)
    return MultipleSeqAlignment(kept), dedup_rows, no_meta_rows


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(
        description=(
            "Deduplicate a codon MSA by keeping the best assembly per species "
            "according to assembly-quality metadata."
        )
    )
    parser.add_argument("-i", "--input",           required=True,
                        help="Input codon alignment (.fa, FASTA format)")
    parser.add_argument("-o", "--output",          required=True,
                        help="Output deduplicated alignment (.fa)")
    parser.add_argument("-m", "--metadata",        required=True,
                        help="Path to assemblies_and_species_mammals.tsv")
    parser.add_argument("--report",                default=None,
                        help="TSV report of resolved multi-assembly species")
    parser.add_argument("--no_metadata_report",    default=None,
                        help="TSV report of sequences not found in metadata")
    args = parser.parse_args()

    meta = load_metadata(args.metadata)
    alignment = AlignIO.read(args.input, "fasta")

    deduped, dedup_rows, no_meta_rows = dedup_alignment(alignment, meta)

    AlignIO.write(deduped, args.output, "fasta")
    print(f"Wrote {len(deduped)} sequences to {args.output}")

    # ── Dedup report ──────────────────────────────────────────────────────────
    if dedup_rows:
        print(f"Resolved {len(dedup_rows)} species with multiple assemblies")
        if args.report:
            os.makedirs(os.path.dirname(args.report) or ".", exist_ok=True)
            fields = [
                "species", "n_assemblies", "kept_assembly", "kept_status",
                "kept_scaffold_N50", "kept_intact_ORF", "kept_contig_N50",
                "discarded",
            ]
            with open(args.report, "w", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
                writer.writeheader()
                writer.writerows(dedup_rows)
            print(f"Dedup report written to {args.report}")
    else:
        print("No duplicate assemblies found.")

    # ── No-metadata report ────────────────────────────────────────────────────
    if no_meta_rows:
        print(f"WARNING: {len(no_meta_rows)} sequences not found in metadata — kept without quality-based dedup")
        if args.no_metadata_report:
            os.makedirs(os.path.dirname(args.no_metadata_report) or ".", exist_ok=True)
            with open(args.no_metadata_report, "w", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=["sequence_id", "assembly_name"],
                                        delimiter="\t")
                writer.writeheader()
                writer.writerows(no_meta_rows)
            print(f"No-metadata report written to {args.no_metadata_report}")
    else:
        print("All sequences matched to metadata.")


if __name__ == "__main__":
    main()
