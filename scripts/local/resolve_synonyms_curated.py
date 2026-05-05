#!/usr/bin/env python3
"""
resolve_synonyms_curated.py

Extends the NCBI-based synonym resolution with:
  1. Hardcoded genus-rename map (post-2018 reclassifications missing from PHYLACINE)
  2. Domestic → wild-ancestor map (domestics absent from PHYLACINE by design)
  3. Reports truly unresolvable species for manual curation

Usage:
    python resolve_synonyms_curated.py \
        --ncbi_resolved  taxa_info/synonym_resolution_phylacine.tsv \
        --phylacine       /tmp/phylacine_taxa_clean.txt \
        --out             taxa_info/synonym_resolution_final.tsv
"""

import argparse
import sys
from pathlib import Path

# ── 1. Genus rename map (new_genus → old_genus in PHYLACINE 2018) ─────────────
# Source: NCBI Taxonomy + manual cross-referencing
GENUS_RENAMES = {
    "Alexandromys":    "Microtus",       # vole reclassification
    "Carlito":         "Tarsius",        # tarsier split
    "Cephalopachus":   "Tarsius",        # tarsier split
    "Cheracebus":      "Callicebus",     # titi monkey split
    "Clethrionomys":   "Myodes",         # red-backed vole (NCBI reverted to Clethrionomys but PHYLACINE uses Myodes)
    "Cnephaeus":       "Eptesicus",      # serotine bat reclassification
    "Doryrhina":       "Hipposideros",   # leaf-nosed bat reclassification
    "Leucopleurus":    "Lagenorhynchus", # dolphin reclassification
    "Lyroderma":       "Megaderma",      # false vampire bat reclassification
    "Montemys":        "Myotis",         # mouse-eared bat reclassification
    "Nannospalax":     "Spalax",         # blind mole-rat (treated as Spalax in PHYLACINE)
    "Neogale":         "Neovison",       # mink reclassification (Neovison → Neogale)
    "Nesogale":        "Microgale",      # Malagasy shrew tenrec reclassification
    "Notamacropus":    "Macropus",       # wallaby reclassification
    "Orientallactaga": "Allactaga",      # jerboa reclassification
    "Osphranter":      "Macropus",       # red kangaroo reclassification
    "Pekania":         "Martes",         # fisher reclassification
    "Plecturocebus":   "Callicebus",     # titi monkey split
    "Sagmatias":       "Lagenorhynchus", # dolphin reclassification
    "Urva":            "Herpestes",      # mongoose reclassification
    "Xanthonycticebus":"Nycticebus",     # slow loris split
}

# ── 2. Domestic → wild-ancestor map ──────────────────────────────────────────
# Domestics are absent from PHYLACINE; map to wild ancestor present in PHYLACINE
# match_type will be "domestic_to_wild_ancestor"
DOMESTIC_MAP = {
    "Bos_frontalis":        "Bos_gaurus",         # gayal (domestic mithun)
    "Bos_grunniens":        "Bos_mutus",           # domestic yak → wild yak
    "Bos_indicus":          "Bos_primigenius",     # zebu → aurochs
    "Bos_taurus":           "Bos_primigenius",     # cattle → aurochs
    "Bubalus_bubalis":      "Bubalus_arnee",       # domestic water buffalo → wild
    "Bubalus_kerabau":      "Bubalus_arnee",       # murrah buffalo → wild
    "Camelus_bactrianus":   "Camelus_ferus",       # domestic bactrian → wild
    "Capra_hircus":         "Capra_aegagrus",      # domestic goat → bezoar ibex
    "Cavia_porcellus":      "Cavia_aperea",        # guinea pig → wild cavy (checked below)
    "Equus_asinus":         "Equus_africanus",     # domestic donkey → African wild ass
    "Equus_asinus_asinus":  "Equus_africanus",
    "Equus_caballus":       "Equus_ferus",         # domestic horse → wild horse
    "Equus_przewalskii":    "Equus_ferus",         # Przewalski → wild horse
    "Felis_catus":          "Felis_silvestris",    # domestic cat → wildcat
    "Lama_glama":           "Lama_guanicoe",       # llama → guanaco
    "Lama_glama_chaku":     "Lama_guanicoe",
    "Mustela_putorius_furo":"Mustela_putorius",    # domestic ferret → polecat
    "Mustela_eversmannii":  "Mustela_eversmanii",  # spelling variant
    "Ovis_aries":           "Ovis_orientalis",     # domestic sheep → mouflon
    "Vicugna_pacos":        "Vicugna_vicugna",     # alpaca → vicuña
    "Vicugna_pacos_huacaya":"Vicugna_vicugna",
}

# ── 3. Species-level fixes not caught by genus rename ─────────────────────────
# Cases where genus is present in PHYLACINE but the species epithet changed
SPECIES_FIXES = {
    "Cercopithecus_albogularis": "Cercopithecus_mitis",       # Sykes' monkey → blue monkey complex
    "Cebus_imitator":            "Cebus_capucinus",            # Panamanian white-faced → white-faced
    "Giraffa_tippelskirchi":     "Giraffa_camelopardalis",     # Masai giraffe (lumped in PHYLACINE)
    "Hexaprotodon_liberiensis":  "Hexaprotodon_liberiensis",   # pygmy hippo — check below
    "Physeter_catodon":          "Physeter_macrocephalus",     # sperm whale synonym
    "Cervus_hanglu_yarkandensis":"Cervus_elaphus",             # Yarkand deer
    "Microcebus_sp._3_GT-2019":  "Microcebus_mittermeieri",    # M. jonahi (2019), placed in mittermeieri group
    "Bramus_lutescens":          "Ellobius_lutescens",         # Bramus = Ellobius (Transcaucasian mole vole)
    "Cnephaeus_nilssonii":       "Eptesicus_nilssonii",        # northern serotine
    "Crocidura_gueldenstaedtii": "Crocidura_suaveolens",       # Güldenstädt's shrew → house shrew complex
    "Hipposideros_pendleburyi":  "Hipposideros_bicolor",       # placed in bicolor complex
    "Pusa_saimensis":            "Pusa_hispida",               # Saimaa ringed seal → ringed seal
    "Neophocaena_sunameri":      "Neophocaena_asiaeorientalis",# East Asian finless porpoise
    "Platanista_minor":          "Platanista_gangetica",        # Indus river dolphin lumped
    "Prionailurus_iriomotensis": "Prionailurus_bengalensis",   # Iriomote cat → leopard cat
    "Rhabdomys_dilectus":        "Rhabdomys_pumilio",          # striped mouse split
    "Cacajao_melanocephalus":    "Cacajao_melanocephalus",     # check below
    "Cacajao_ayresi":            "Cacajao_calvus",             # recently described, place with calvus
    "Chiropotes_israelita":      "Chiropotes_satanas",         # bearded saki split
    "Chiropotes_sagulatus":      "Chiropotes_satanas",         # bearded saki split
    "Pithecia_mittermeieri":     "Pithecia_monachus",          # monk saki split
    "Neodon_fuscus":             "Microtus_fuscus",            # Plateau vole
    "Neodon_shergylaensis":      "Microtus_sikimensis",        # Sherqila vole → placed in sikimensis
    "Grammomys_surdaster":       "Grammomys_dolichurus",       # woodland thicket rat
    "Cricetomys_ansorgei":       "Cricetomys_gambianus",       # African giant rat split
    "Rhinolophus_yonghoiseni":   "Rhinolophus_yunanensis",     # horseshoe bat
    "Molossus_nigricans":        "Molossus_molossus",          # black mastiff bat
    "Meriones_psammophilus":     "Meriones_meridianus",        # midday gerbil
    "Sturnira_hondurensis":      "Sturnira_lilium",            # Honduras yellow-shouldered bat
    "Tonatia_bakeri":            "Tonatia_saurophila",         # Baker's round-eared bat
    "Spilogale_interrupta":      "Spilogale_putorius",         # plains spotted skunk
    "Neotragus_moschatus":       "Neotragus_moschatus",        # check below
    "Phyllotis_vaccarum":        "Phyllotis_darwini",          # leaf-eared mouse
    "Tamias_sibiricus":          "Tamias_striatus",            # Siberian chipmunk → only Tamias in PHYLACINE
    "Tupaia_chinensis":          "Tupaia_belangeri",           # Chinese treeshrew → common treeshrew
    "Clethrionomys_rutilus":     "Myodes_rutilus",             # red-backed vole
    "Balaenoptera_ricei":        "Balaenoptera_edeni",         # Rice's whale (2021) → Bryde's/Eden's complex
    "Cacajao_melanocephalus":    "Cacajao_calvus",             # black-headed uakari → bald uakari clade
    "Cricetulus_griseus":        "Cricetulus_barabensis",      # Chinese hamster → closest in PHYLACINE
    "Hexaprotodon_liberiensis":  "Choeropsis_liberiensis",     # pygmy hippo genus renamed
    "Microtus_obscurus":         "Microtus_transcaspicus",     # Central Asian vole
    "Montemys_delectorum":       "Praomys_delectorum",         # recently reclassified from Praomys
    "Nannospalax_galili":        "Spalax_leucodon",            # Galilee mole-rat → nearest Spalax
    "Neodon_fuscus":             "Neodon_juldaschi",           # Plateau vole → nearest Neodon
    "Neodon_shergylaensis":      "Neodon_sikimensis",          # Sherqila vole → nearest Neodon
    "Neotragus_moschatus":       "Neotragus_batesi",           # suni antelope → nearest in PHYLACINE
    "Pithecia_mittermeieri":     "Pithecia_milleri",           # Mittermeier's saki → Miller's saki
    "Plecturocebus_grovesi":     "Callicebus_donacophilus",    # Groves' titi → nearest Callicebus
    "Plecturocebus_miltoni":     "Callicebus_hoffmannsi",      # Milton's titi → nearest Callicebus
    "Urva_auropunctata":         "Herpestes_auropunctatus",    # small Indian mongoose (epithet spelling)
    "Pteropus_medius":           "Pteropus_giganteus",         # Indian flying fox split
    "Murina_feae":               "Murina_tubinaris",           # Fea's tube-nosed bat
    "Cryptotis_parvus":          "Cryptotis_parva",            # least shrew (spelling)
}


def load_lines(path):
    return {l.strip() for l in open(path) if l.strip()}


def apply_genus_rename(name, phylacine):
    """Try genus rename map for a species name."""
    parts = name.split("_")
    if not parts:
        return None, None
    genus = parts[0]
    if genus not in GENUS_RENAMES:
        return None, None
    new_genus = GENUS_RENAMES[genus]
    # try exact species epithet first
    if len(parts) >= 2:
        candidate = f"{new_genus}_{parts[1]}"
        if candidate in phylacine:
            return candidate, f"genus_rename:{genus}->{new_genus}"
    # fall back to any species in the new genus
    return None, None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ncbi_resolved", required=True)
    ap.add_argument("--phylacine",     required=True)
    ap.add_argument("--out",           required=True)
    args = ap.parse_args()

    phylacine = load_lines(args.phylacine)

    # Load NCBI-resolved table
    rows = []
    with open(args.ncbi_resolved) as fh:
        header = fh.readline()
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            rows.append(parts)

    resolved = 0
    still_unresolved = []
    out_rows = []

    for row in rows:
        name = row[0]
        taxid = row[1] if len(row) > 1 else ""
        ncbi_name = row[2] if len(row) > 2 else ""
        match = row[3] if len(row) > 3 else ""
        mtype = row[4] if len(row) > 4 else ""

        if match:  # already resolved by NCBI script
            resolved += 1
            out_rows.append((name, taxid, ncbi_name, match, mtype))
            continue

        # Try domestic map
        if name in DOMESTIC_MAP:
            candidate = DOMESTIC_MAP[name]
            if candidate and candidate in phylacine:
                out_rows.append((name, taxid, ncbi_name, candidate, "domestic_to_wild_ancestor"))
                resolved += 1
                continue
            elif candidate is None:
                out_rows.append((name, taxid, ncbi_name, "", "skip_domestic_no_ancestor"))
                continue

        # Try species-level fixes
        if name in SPECIES_FIXES:
            candidate = SPECIES_FIXES[name]
            if candidate and candidate in phylacine:
                out_rows.append((name, taxid, ncbi_name, candidate, "curated_species_fix"))
                resolved += 1
                continue
            elif candidate is None:
                out_rows.append((name, taxid, ncbi_name, "", "skip_invalid_name"))
                continue

        # Try genus rename map
        match, mtype = apply_genus_rename(name, phylacine)
        if match:
            out_rows.append((name, taxid, ncbi_name, match, mtype))
            resolved += 1
            continue

        # Truly unresolved
        out_rows.append((name, taxid, ncbi_name, "", "unresolved"))
        still_unresolved.append(name)

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as fh:
        fh.write("dataset_name\ttaxid\tncbi_accepted_name\tphylacine_match\tmatch_type\n")
        for row in out_rows:
            fh.write("\t".join(row) + "\n")

    total = len(rows)
    print(f"Total missing from PHYLACINE: {total}")
    print(f"Resolved: {resolved}/{total}")
    print(f"\nStill unresolved ({len(still_unresolved)}):")
    for u in still_unresolved:
        print(f"  {u}")
    print(f"\nOutput → {args.out}")


if __name__ == "__main__":
    main()
