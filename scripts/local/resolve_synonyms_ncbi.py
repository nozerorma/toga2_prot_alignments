#!/usr/bin/env python3
"""
resolve_synonyms_ncbi.py

For each mammal species in the dataset that is absent from PHYLACINE,
query NCBI Taxonomy to retrieve the accepted scientific name and all
synonyms, then attempt to match against PHYLACINE tip labels.

Usage:
    python resolve_synonyms_ncbi.py \
        --taxid_table  /tmp/mammals_with_taxid.txt \
        --phylacine    <path_to_phylacine_taxa.txt> \
        --missing      <path_to_missing_from_phylacine.txt> \
        --out          <output_synonym_table.tsv>

Output TSV columns:
    dataset_name | taxid | ncbi_accepted_name | phylacine_match | match_type
"""

import argparse
import time
import sys
import re
import xml.etree.ElementTree as ET
from pathlib import Path

try:
    import requests
except ImportError:
    sys.exit("requests not installed. Run: pip install requests")


EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
BATCH_SIZE = 50
SLEEP_BETWEEN_BATCHES = 0.4   # stay well under NCBI's 3 req/s limit


def load_lines(path):
    return {l.strip() for l in open(path) if l.strip()}


def taxon_name_to_underscore(name):
    return name.strip().replace(" ", "_")


def fetch_taxonomy_batch(taxids):
    """
    Query NCBI efetch for a list of taxids.
    Returns dict: taxid (str) -> {"accepted": str, "synonyms": [str]}
    """
    params = {
        "db": "taxonomy",
        "id": ",".join(taxids),
        "rettype": "xml",
        "retmode": "xml",
    }
    resp = requests.get(EFETCH_URL, params=params, timeout=30)
    resp.raise_for_status()

    results = {}
    try:
        root = ET.fromstring(resp.content)
    except ET.ParseError as e:
        print(f"  XML parse error: {e}", file=sys.stderr)
        return results

    for taxon in root.findall(".//Taxon"):
        tid_el = taxon.find("TaxId")
        sci_el = taxon.find("ScientificName")
        if tid_el is None or sci_el is None:
            continue
        tid = tid_el.text.strip()
        accepted = taxon_name_to_underscore(sci_el.text)

        synonyms = []
        for other in taxon.findall(".//OtherName"):
            for syn_tag in ("Synonym", "GenbankSynonym", "Includes", "EquivalentName"):
                for el in other.findall(syn_tag):
                    synonyms.append(taxon_name_to_underscore(el.text))

        results[tid] = {"accepted": accepted, "synonyms": synonyms}

    return results


def best_match(names_to_try, phylacine_set):
    """Try each candidate name against PHYLACINE. Return (match, match_type) or (None, None)."""
    for name in names_to_try:
        if name in phylacine_set:
            return name, "exact"
    # fuzzy: ignore subspecies suffix (take first 2 tokens)
    for name in names_to_try:
        parts = name.split("_")
        if len(parts) >= 2:
            two_part = "_".join(parts[:2])
            if two_part in phylacine_set:
                return two_part, "truncated_to_species"
    return None, None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--taxid_table",  required=True, help="TSV: dataset_name<TAB>taxid")
    ap.add_argument("--phylacine",    required=True, help="One PHYLACINE tip label per line")
    ap.add_argument("--missing",      required=True, help="Species absent from PHYLACINE (one per line)")
    ap.add_argument("--out",          required=True, help="Output TSV path")
    args = ap.parse_args()

    phylacine = load_lines(args.phylacine)
    missing   = load_lines(args.missing)

    # Build name→taxid map for missing species only
    name2taxid = {}
    for line in open(args.taxid_table):
        parts = line.strip().split("\t")
        if len(parts) < 2:
            continue
        name, taxid = parts[0], parts[1]
        if name in missing and taxid:
            name2taxid[name] = taxid

    print(f"Missing from PHYLACINE: {len(missing)}")
    print(f"With TaxID available:   {len(name2taxid)}")

    # Invert: taxid → dataset_name (handle multiple dataset names per taxid)
    taxid2names = {}
    for name, taxid in name2taxid.items():
        taxid2names.setdefault(taxid, []).append(name)

    # Batch fetch from NCBI
    taxids = list(taxid2names.keys())
    ncbi_data = {}
    print(f"Querying NCBI Taxonomy for {len(taxids)} taxids in batches of {BATCH_SIZE}...")
    for i in range(0, len(taxids), BATCH_SIZE):
        batch = taxids[i : i + BATCH_SIZE]
        print(f"  Batch {i//BATCH_SIZE + 1} / {-(-len(taxids)//BATCH_SIZE)} ...", end=" ", flush=True)
        result = fetch_taxonomy_batch(batch)
        ncbi_data.update(result)
        print(f"got {len(result)} records")
        time.sleep(SLEEP_BETWEEN_BATCHES)

    # Resolve matches
    rows = []
    unresolved = []
    for name in sorted(missing):
        taxid = name2taxid.get(name, "")
        if not taxid or taxid not in ncbi_data:
            rows.append((name, taxid, "", "", "no_ncbi_data"))
            unresolved.append(name)
            continue

        info = ncbi_data[taxid]
        accepted = info["accepted"]
        synonyms = info["synonyms"]

        candidates = [name, accepted] + synonyms
        match, mtype = best_match(candidates, phylacine)

        if match:
            rows.append((name, taxid, accepted, match, mtype))
        else:
            rows.append((name, taxid, accepted, "", "unresolved"))
            unresolved.append(name)

    # Write output
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as fh:
        fh.write("dataset_name\ttaxid\tncbi_accepted_name\tphylacine_match\tmatch_type\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")

    matched = sum(1 for r in rows if r[3])
    print(f"\nResults: {matched}/{len(missing)} resolved")
    print(f"Unresolved ({len(unresolved)}):")
    for u in unresolved:
        print(f"  {u}")
    print(f"\nOutput written → {out_path}")


if __name__ == "__main__":
    main()
