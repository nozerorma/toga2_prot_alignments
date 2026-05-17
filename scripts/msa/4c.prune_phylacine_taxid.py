#!/usr/bin/env python3

"""
Prune the PHYLACINE nexus tree to the mammal dataset defined by the taxid table.

Unlike the legacy assembly-name wrapper, this script keeps all dataset species.
If several dataset taxa reconcile to the same PHYLACINE tip, that tip is
expanded into a zero-length polytomy so each dataset species remains present in
the final tree.
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import defaultdict

import dendropy


OUTGROUP_LABELS = ["Ornithorhynchus_anatinus", "Tachyglossus_aculeatus"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", required=True, help="PHYLACINE nexus tree")
    parser.add_argument("--taxid_table", required=True, help="taxid_species_family_mammals.tsv")
    parser.add_argument(
        "--resolution_table",
        required=True,
        help="phylacine_resolution_mammals.tsv",
    )
    parser.add_argument("--out_dir", required=True, help="Output directory")
    parser.add_argument("--prefix", default="phylacine_pruned", help="Output file prefix")
    return parser.parse_args()


def load_taxid_species(path: str) -> list[str]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return [row["species"] for row in reader]


def load_resolution_table(path: str) -> dict[str, dict[str, str]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return {row["species"]: row for row in reader}


def reroot_tree(tree: dendropy.Tree, outgroup_labels: list[str]) -> dendropy.Tree:
    present_labels = {taxon.label for taxon in tree.taxon_namespace}
    present_outgroup = [label for label in outgroup_labels if label in present_labels]

    if present_outgroup:
        print(f"Rooting on outgroup: {present_outgroup}")
        if len(present_outgroup) == 1:
            mrca_node = tree.find_node_with_taxon_label(present_outgroup[0])
        else:
            mrca_node = tree.mrca(taxon_labels=present_outgroup)
        tree.reroot_at_edge(mrca_node.edge, update_bipartitions=False)
    else:
        print(
            f"WARNING: none of the outgroup taxa ({outgroup_labels}) are present. "
            "Falling back to midpoint rooting."
        )
        tree.reroot_at_midpoint(update_bipartitions=False)
    return tree


def main() -> None:
    args = parse_args()

    dataset_species = load_taxid_species(args.taxid_table)
    resolution = load_resolution_table(args.resolution_table)

    species_to_phylacine = {}
    phylacine_to_species = defaultdict(list)
    missing = []

    for species in dataset_species:
        row = resolution.get(species)
        if not row or row.get("resolved_for_pruning") != "yes" or not row.get("phylacine_match"):
            missing.append(species)
            continue
        match = row["phylacine_match"]
        species_to_phylacine[species] = match
        phylacine_to_species[match].append(species)

    if missing:
        print(
            "ERROR: unresolved species remain in the PHYLACINE companion table: "
            + ", ".join(sorted(missing)),
            file=sys.stderr,
        )
        sys.exit(1)

    keep_labels = set(phylacine_to_species)
    print(f"Dataset species: {len(dataset_species)}")
    print(f"Unique PHYLACINE tips to retain: {len(keep_labels)}")

    tree = dendropy.Tree.get(
        path=args.tree,
        schema="nexus",
        preserve_underscores=True,
    )

    taxa_to_prune = [
        taxon for taxon in tree.taxon_namespace if taxon.label not in keep_labels
    ]
    print(f"Pruning {len(taxa_to_prune)} taxa not in keep set ...")
    tree.prune_taxa(taxa_to_prune)
    tree.purge_taxon_namespace()

    retained_labels = {taxon.label for taxon in tree.taxon_namespace}
    missing_matches = sorted(keep_labels - retained_labels)
    if missing_matches:
        print(
            "ERROR: some expected PHYLACINE labels were not retained after pruning: "
            + ", ".join(missing_matches[:20]),
            file=sys.stderr,
        )
        sys.exit(1)

    for leaf in list(tree.leaf_node_iter()):
        source_label = leaf.taxon.label
        mapped_species = sorted(phylacine_to_species[source_label])

        if len(mapped_species) == 1:
            leaf.taxon.label = mapped_species[0]
            continue

        # Convert the leaf into an internal node at the same edge position,
        # then attach each dataset species as a zero-length child.
        leaf.taxon = None
        for species in mapped_species:
            child = leaf.new_child(edge_length=0.0)
            child.taxon = tree.taxon_namespace.require_taxon(label=species)

    tree.purge_taxon_namespace()

    leaf_labels = sorted(taxon.label for taxon in tree.taxon_namespace)
    if len(leaf_labels) != len(dataset_species):
        print(
            f"ERROR: final tree has {len(leaf_labels)} leaves but expected {len(dataset_species)}.",
            file=sys.stderr,
        )
        sys.exit(1)

    if set(leaf_labels) != set(dataset_species):
        missing_labels = sorted(set(dataset_species) - set(leaf_labels))
        extra_labels = sorted(set(leaf_labels) - set(dataset_species))
        if missing_labels:
            print("ERROR: missing dataset species: " + ", ".join(missing_labels[:20]), file=sys.stderr)
        if extra_labels:
            print("ERROR: unexpected extra labels: " + ", ".join(extra_labels[:20]), file=sys.stderr)
        sys.exit(1)

    os.makedirs(args.out_dir, exist_ok=True)
    unrooted_path = os.path.join(args.out_dir, f"{args.prefix}.unrooted.nwk")
    rooted_path = os.path.join(args.out_dir, f"{args.prefix}.rooted.nwk")

    tree.write(
        path=unrooted_path,
        schema="newick",
        suppress_rooting=True,
        suppress_internal_node_labels=True,
    )
    print(f"Unrooted tree written -> {unrooted_path}")

    reroot_tree(tree, OUTGROUP_LABELS)
    tree.write(
        path=rooted_path,
        schema="newick",
        suppress_rooting=False,
        suppress_internal_node_labels=True,
    )
    print(f"Rooted tree written   -> {rooted_path}")


if __name__ == "__main__":
    main()
