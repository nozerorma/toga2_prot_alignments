#!/usr/bin/env python3
"""
scripts/3.concatenate_alis.py

Concatenate all protein .fa alignments in a directory into a single
supermatrix (FASTA) and a matching RAxML/IQ-TREE2 partition file.

Missing taxa in individual alignments are padded with gap columns so
that every sequence in the supermatrix has the same total length.

Usage:
    python scripts/3.concatenate_alis.py <prot_dir> <out_dir> [--min-taxa N]

Outputs (written to <out_dir>/):
    supermatrix.fa       — concatenated FASTA, one sequence per species
    partitions.txt       — IQ-TREE2/RAxML partition file (WAG model placeholder)
    supermatrix_log.tsv  — per-gene summary (n_taxa, alignment_length, start, end)
"""

import os
import glob
import argparse
import csv
from Bio import AlignIO, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("prot_dir", help="Directory containing protein .fa files")
    p.add_argument("out_dir", help="Output directory")
    p.add_argument(
        "--min-taxa", type=int, default=4,
        help="Minimum number of taxa required to include a gene (default: 4)"
    )
    return p.parse_args()


def species_id(record):
    """Return the species name: first token of the FASTA header."""
    return record.id.split()[0]


def main():
    args = parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    fa_files = sorted(glob.glob(os.path.join(args.prot_dir, "*.fa")))
    if not fa_files:
        raise SystemExit(f"No .fa files found in {args.prot_dir}")

    print(f"Found {len(fa_files)} alignment files.")

    # ── Pass 1: read alignments, collect all species, apply min-taxa filter ──
    alignments = {}   # gene_name → {species: seq_str}
    aln_lengths = {}  # gene_name → int

    skipped = 0
    for f in fa_files:
        gene = os.path.splitext(os.path.basename(f))[0]
        try:
            aln = AlignIO.read(f, "fasta")
        except Exception as e:
            print(f"  Warning: could not read {f}: {e} — skipping.")
            skipped += 1
            continue

        records = {species_id(r): str(r.seq) for r in aln}

        if len(records) < args.min_taxa:
            print(f"  Skipping {gene}: only {len(records)} taxa (< {args.min_taxa})")
            skipped += 1
            continue

        alignments[gene] = records
        aln_lengths[gene] = len(next(iter(records.values())))

    included = len(alignments)
    print(f"Included: {included} genes  |  Skipped: {skipped}")

    if included == 0:
        raise SystemExit("No genes passed the minimum-taxa filter. Aborting.")

    # ── Collect union of all species ─────────────────────────────────────────
    all_species = sorted({sp for records in alignments.values() for sp in records})
    print(f"Total species across supermatrix: {len(all_species)}")

    # ── Pass 2: build concatenated sequences ─────────────────────────────────
    concat = {sp: [] for sp in all_species}
    partitions = []
    log_rows = []
    pos = 1

    for gene, records in alignments.items():
        aln_len = aln_lengths[gene]
        gap_col = "-" * aln_len

        for sp in all_species:
            concat[sp].append(records.get(sp, gap_col))

        partitions.append(f"WAG, {gene} = {pos}-{pos + aln_len - 1}")
        log_rows.append({
            "gene": gene,
            "n_taxa": len(records),
            "aln_length": aln_len,
            "supermatrix_start": pos,
            "supermatrix_end": pos + aln_len - 1,
        })
        pos += aln_len

    total_len = pos - 1
    print(f"Supermatrix dimensions: {len(all_species)} taxa × {total_len} sites")

    # ── Write supermatrix ─────────────────────────────────────────────────────
    sm_path = os.path.join(args.out_dir, "supermatrix.fa")
    records_out = [
        SeqRecord(Seq("".join(frags)), id=sp, description="")
        for sp, frags in concat.items()
    ]
    SeqIO.write(records_out, sm_path, "fasta")
    print(f"Supermatrix written → {sm_path}")

    # ── Write partition file ──────────────────────────────────────────────────
    part_path = os.path.join(args.out_dir, "partitions.txt")
    with open(part_path, "w") as fh:
        fh.write("\n".join(partitions) + "\n")
    print(f"Partition file written → {part_path}")

    # ── Write log ─────────────────────────────────────────────────────────────
    log_path = os.path.join(args.out_dir, "supermatrix_log.tsv")
    with open(log_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=log_rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(log_rows)
    print(f"Log written → {log_path}")


if __name__ == "__main__":
    main()
