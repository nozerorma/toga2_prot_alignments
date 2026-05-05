#!/usr/bin/env python3
"""
Build mammal taxonomy and PHYLACINE-resolution tables from the local metadata.

Outputs:
  1. taxid_species_family_mammals.tsv
     Columns aligned with taxa_info/taxid_species_family_primates.tsv:
       tax_id, species, family, rank, name_class

  2. phylacine_resolution_mammals.tsv
     One row per mammal species in the assembly table, recording whether the
     species is present directly in PHYLACINE and, if not, how it was resolved.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly_map", required=True, help="Merged assembly TSV")
    parser.add_argument("--synonym_table", required=True, help="Resolved PHYLACINE synonym TSV")
    parser.add_argument("--phylacine_tree", required=True, help="PHYLACINE nexus tree")
    parser.add_argument("--taxid_out", required=True, help="Output mammal taxid TSV")
    parser.add_argument("--companion_out", required=True, help="Output PHYLACINE companion TSV")
    return parser.parse_args()


def load_phylacine_tip_labels(path: str) -> set[str]:
    text = Path(path).read_text()
    match = re.search(r"TRANSLATE\s+(.*?)\s*;", text, re.IGNORECASE | re.DOTALL)
    if not match:
        raise ValueError(f"Could not find TRANSLATE block in {path}")

    labels = set()
    for raw_line in match.group(1).splitlines():
        line = raw_line.strip().rstrip(",")
        if not line:
            continue
        parts = line.split(None, 1)
        if len(parts) == 2:
            labels.add(parts[1].strip())
    if not labels:
        raise ValueError(f"No PHYLACINE labels parsed from {path}")
    return labels


def load_synonym_table(path: str) -> dict[str, dict[str, str]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = {row["dataset_name"]: row for row in reader}
    return rows


def normalize_species_name(name: str) -> str:
    return name.strip().replace(" ", "_")


def extract_assembly_name(row: dict[str, str]) -> str:
    directory_name = row["Directory Name"].strip()
    if directory_name:
        parts = directory_name.split("__")
        if len(parts) >= 3 and parts[2].strip():
            return parts[2].strip()
    return row["Assembly name"].strip()


def infer_rank(species_name: str) -> str:
    return "subspecies" if len(species_name.split()) >= 3 else "species"


def extract_family(lineage: str) -> str:
    parts = [part.strip() for part in lineage.split(";") if part.strip()]
    for part in reversed(parts):
        if part.endswith("idae"):
            return part
    if len(parts) >= 2:
        return parts[-2]
    return "NA"


def summarize_action(species: str, rank: str, phylacine_match: str, match_type: str) -> tuple[str, str]:
    if match_type == "direct_present":
        return "direct_present", f"Present in PHYLACINE as {species}."
    if match_type == "truncated_to_species":
        if rank == "subspecies":
            return (
                "subspecies_collapsed_to_species",
                f"Subspecies not represented in PHYLACINE; collapsed to species-level tip {phylacine_match}.",
            )
        return (
            "name_truncated_to_species",
            f"Only the species-level PHYLACINE tip {phylacine_match} is available; dataset name was collapsed to species rank.",
        )
    if match_type == "domestic_to_wild_ancestor":
        return (
            "domestic_to_wild_ancestor",
            f"Domestic taxon mapped to the wild PHYLACINE representative {phylacine_match}.",
        )
    if match_type == "curated_species_fix":
        return (
            "curated_species_fix",
            f"Mapped manually to the closest or historically lumped PHYLACINE taxon {phylacine_match}.",
        )
    if match_type.startswith("genus_rename:"):
        rename = match_type.split(":", 1)[1]
        return (
            "modern_clade_genus_rename",
            f"Modern genus or clade name is newer than PHYLACINE; reconciled via genus rename {rename} to {phylacine_match}.",
        )
    if match_type == "exact":
        return (
            "exact_synonym_match",
            f"Resolved through an exact accepted-name or synonym match to PHYLACINE tip {phylacine_match}.",
        )
    return ("unresolved", "No PHYLACINE mapping was found.")


def load_mammal_species(path: str) -> list[dict[str, str]]:
    species_rows: dict[str, dict[str, object]] = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            lineage = row["Taxonomic Lineage"].strip()
            if not lineage.startswith("Mammalia;"):
                continue

            species_name = row["Species"].strip()
            if not species_name:
                continue
            species_key = normalize_species_name(species_name)
            assembly_name = extract_assembly_name(row)

            if species_key not in species_rows:
                species_rows[species_key] = {
                    "tax_id": row["Species Taxonomy ID"].strip(),
                    "species": species_key,
                    "family": extract_family(lineage),
                    "rank": infer_rank(species_name),
                    "name_class": "scientific name",
                    "taxonomic_lineage": lineage,
                    "assemblies": set(),
                }

            if assembly_name:
                species_rows[species_key]["assemblies"].add(assembly_name)

    output = []
    for species_key, info in species_rows.items():
        record = dict(info)
        record["assembly_count"] = len(info["assemblies"])
        record["assembly_names"] = ",".join(sorted(info["assemblies"]))
        output.append(record)

    output.sort(key=lambda row: (int(row["tax_id"]) if row["tax_id"].isdigit() else sys.maxsize, row["species"]))
    return output


def build_outputs(
    mammal_species: list[dict[str, str]],
    synonym_rows: dict[str, dict[str, str]],
    phylacine_labels: set[str],
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    taxid_rows = []
    companion_rows = []
    unresolved = []

    for row in mammal_species:
        species = row["species"]
        taxid_rows.append(
            {
                "tax_id": row["tax_id"],
                "species": species,
                "family": row["family"],
                "rank": row["rank"],
                "name_class": row["name_class"],
            }
        )

        present_direct = species in phylacine_labels
        if present_direct:
            ncbi_accepted_name = species
            phylacine_match = species
            match_type = "direct_present"
        else:
            syn = synonym_rows.get(species)
            if not syn or not syn.get("phylacine_match"):
                unresolved.append(species)
                ncbi_accepted_name = syn.get("ncbi_accepted_name", "") if syn else ""
                phylacine_match = ""
                match_type = "unresolved"
            else:
                ncbi_accepted_name = syn.get("ncbi_accepted_name", "")
                phylacine_match = syn["phylacine_match"]
                match_type = syn["match_type"]

        action_group, action_detail = summarize_action(
            species=species,
            rank=row["rank"],
            phylacine_match=phylacine_match,
            match_type=match_type,
        )

        companion_rows.append(
            {
                "tax_id": row["tax_id"],
                "species": species,
                "family": row["family"],
                "rank": row["rank"],
                "name_class": row["name_class"],
                "assembly_count": str(row["assembly_count"]),
                "assembly_names": row["assembly_names"],
                "present_in_phylacine": "yes" if present_direct else "no",
                "resolved_for_pruning": "yes" if phylacine_match else "no",
                "phylacine_match": phylacine_match,
                "match_type": match_type,
                "action_group": action_group,
                "action_detail": action_detail,
                "ncbi_accepted_name": ncbi_accepted_name,
                "taxonomic_lineage": row["taxonomic_lineage"],
            }
        )

    if unresolved:
        raise ValueError(
            "Unresolved mammal species remain: " + ", ".join(sorted(unresolved))
        )

    return taxid_rows, companion_rows


def write_tsv(path: str, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    args = parse_args()

    phylacine_labels = load_phylacine_tip_labels(args.phylacine_tree)
    synonym_rows = load_synonym_table(args.synonym_table)
    mammal_species = load_mammal_species(args.assembly_map)

    taxid_rows, companion_rows = build_outputs(
        mammal_species=mammal_species,
        synonym_rows=synonym_rows,
        phylacine_labels=phylacine_labels,
    )

    write_tsv(
        args.taxid_out,
        taxid_rows,
        ["tax_id", "species", "family", "rank", "name_class"],
    )
    write_tsv(
        args.companion_out,
        companion_rows,
        [
            "tax_id",
            "species",
            "family",
            "rank",
            "name_class",
            "assembly_count",
            "assembly_names",
            "present_in_phylacine",
            "resolved_for_pruning",
            "phylacine_match",
            "match_type",
            "action_group",
            "action_detail",
            "ncbi_accepted_name",
            "taxonomic_lineage",
        ],
    )

    counter = Counter(row["action_group"] for row in companion_rows)
    direct_count = sum(1 for row in companion_rows if row["present_in_phylacine"] == "yes")
    print(f"Mammal species processed: {len(companion_rows)}")
    print(f"Directly present in PHYLACINE: {direct_count}")
    print(f"Resolved via reconciliation: {len(companion_rows) - direct_count}")
    for action_group, count in sorted(counter.items()):
        print(f"  {action_group}: {count}")
    print(f"taxid table -> {args.taxid_out}")
    print(f"companion table -> {args.companion_out}")


if __name__ == "__main__":
    main()
