#!/usr/bin/env python3
"""
Rename the leaves of a species tree from organism names to proteome file names.

FastOMA requires every leaf of its species tree to match a proteome file name
exactly (UP000000437_7955), but the QfO 2020 tree names its leaves by organism,
using NCBI Taxonomy scientific names (Bacillus_subtilis_subsp._subtilis_str._168).
Each file name ends in its NCBI taxon ID, so leaves are matched in this order:

  1. pairs given by hand with --match
  2. the NCBI scientific name of the file's taxon ID, fetched from NCBI
     E-utilities, ignoring case, spaces and punctuation (exact match)
  3. for any leaf still unmatched, the one remaining proteome whose names
     (UniProt OS= field plus NCBI name) contain every word of the leaf

UniProt's OS= names alone are not enough: NCBI has renamed some organisms
since 2020 (Mycoplasma genitalium is now Mycoplasmoides genitalium) and writes
strains differently ("str. 168" against "strain 168").

The tree is written only if every leaf matches exactly one proteome and every
proteome is used once. Otherwise the script lists the problem leaves with their
closest candidates and stops, so a wrong match cannot reach FastOMA silently.
Pairs it cannot work out can be given by hand with --match.

Reads the RAW proteomes: prep_inputs.py removes the OS= field from headers.

Requires network access to NCBI. Without it, only steps 1 and 3 run.

Example (from the project root):
  python test/test-scripts/relabel_species_tree.py \\
      -i TestData/Testing_datasets/species_tree_2020.nw \\
      -p data/qfo2020_raw -o data/qfo2020_species_tree.nw -e user@email.com
"""

import argparse
import glob
import json
import os
import re
import sys
import urllib.parse
import urllib.request

# A leaf label: after "(" or ",", either a quoted label (which may contain
# parentheses, as in 'Streptomyces_coelicolor_A3(2)') or an unquoted one
LEAF = re.compile(r"(?<=[(,])(\s*)('[^']*'|[^(),:;\s]+)")
ORGANISM = re.compile(r"\bOS=(.*?)\s+OX=")
FASTA_EXT = (".fasta", ".fa", ".faa", ".fas")
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"


# Function to split a name into lowercase words, removing punctuation and "strain"
def words(name):
    return set(re.findall(r"[a-z0-9]+", name.lower())) - {"strain", "subsp", "sp"}


# Function to change a name to lowercase letters and digits
def squash(name):
    return re.sub(r"[^a-z0-9]", "", name.lower())


# Function to get the NCBI taxon ID at the end of a proteome file name
def taxid_of(stem):
    tail = stem.rsplit("_", 1)[-1]
    return tail if tail.isdigit() else None


# Function to fetch the NCBI scientific name for each taxon ID in one request
def ncbi_names(taxids, email):
    params = {"db": "taxonomy", "id": ",".join(sorted(taxids)),
              "retmode": "json", "tool": "bioi500-ortho-benchmark"}
    if email:
        params["email"] = email
    data = urllib.parse.urlencode(params).encode()
    with urllib.request.urlopen(ESUMMARY, data=data, timeout=60) as fh:
        result = json.load(fh)["result"]
    return {uid: result[uid]["scientificname"] for uid in result.get("uids", [])
            if "scientificname" in result.get(uid, {})}


# Function to read the organism name (OS= field) from a proteome's first header
def organism_of(path):
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                m = ORGANISM.search(line)
                return m.group(1) if m else None
    return None


# Function to collect every proteome's file name and organism name
def read_proteomes(folder):
    proteomes = {}
    for f in sorted(glob.glob(os.path.join(folder, "*"))):
        if f.endswith(FASTA_EXT):
            stem = os.path.splitext(os.path.basename(f))[0]
            proteomes[stem] = organism_of(f) or ""
    return proteomes


# Function to match each leaf to a proteome; returns {leaf: (stem or None, note)}
def match_leaves(leaves, proteomes, ncbi, forced):
    result = {leaf: (forced[leaf], "given with --match") for leaf in leaves if leaf in forced}

    # Exact match on the NCBI name of each file's taxon ID
    by_name = {}
    for stem in proteomes:
        name = ncbi.get(taxid_of(stem))
        if name:
            by_name.setdefault(squash(name), []).append(stem)
    for leaf in leaves:
        hits = by_name.get(squash(leaf), [])
        if leaf not in result and len(hits) == 1:
            result[leaf] = (hits[0], "NCBI name")

    # Word match for whatever is left, among proteomes not yet used
    taken = {stem for stem, _ in result.values()}
    org_words = {stem: words(org) | words(ncbi.get(taxid_of(stem), ""))
                 for stem, org in proteomes.items() if stem not in taken}
    for leaf in leaves:
        if leaf in result:
            continue
        lw = words(leaf)
        full = [s for s, ow in org_words.items() if lw and lw <= ow]
        if len(full) == 1:
            result[leaf] = (full[0], "word match, check by eye")
            continue
        # No unique match: report the closest candidates for a manual decision
        ranked = [s for s in sorted(org_words, key=lambda s: -len(lw & org_words[s]))
                  if lw & org_words[s]][:3]
        hint = "; ".join(f"{s} ({proteomes[s]})" for s in ranked) or "none share a word"
        why = "matches several proteomes" if full else "no proteome matches"
        result[leaf] = (None, f"{why}. Closest: {hint}")
    return result


# Function to validate command line arguments
def check_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-i", "--input", required=True,
                        help="species tree in Newick format, leaves named by organism")
    parser.add_argument("-o", "--output", required=True,
                        help="output Newick tree, leaves named by proteome file")
    parser.add_argument("-p", "--proteomes", required=True,
                        help="folder of RAW proteome FASTAs (headers still contain OS=)")
    parser.add_argument("-e", "--email", default=None,
                        help="your email, sent to NCBI with the lookup (NCBI policy)")
    parser.add_argument("--match", nargs="+", default=[], metavar="LEAF=FILE",
                        help="pairs to set by hand, e.g. Danio_rerio=UP000000437_7955")
    args = parser.parse_args()
    for path in (args.input, args.proteomes):
        if not os.path.exists(path):
            parser.error(f"not found: {path}")
    return args


# Function to match the leaves, check the matching is one-to-one, and write the tree
def main(args):
    tree = open(args.input).read().strip()
    leaves = [m.group(2).strip("'") for m in LEAF.finditer(tree)]
    proteomes = read_proteomes(args.proteomes)
    forced = dict(pair.split("=", 1) for pair in args.match)

    no_organism = [s for s, org in proteomes.items() if not org]
    if no_organism:
        sys.exit(f"no OS= field in headers of: {no_organism[:5]}. "
                 "Point -p at the raw proteomes, not prep_inputs.py output.")

    taxids = {t for t in map(taxid_of, proteomes) if t}
    try:
        ncbi = ncbi_names(taxids, args.email)
        print(f"NCBI names found for {len(ncbi)} of {len(taxids)} taxon IDs")
    except Exception as exc:
        ncbi = {}
        print(f"[warn] NCBI lookup failed ({exc}); matching on UniProt names only")

    result = match_leaves(leaves, proteomes, ncbi, forced)
    problems = {leaf: note for leaf, (stem, note) in result.items() if stem is None}
    used = [stem for stem, _ in result.values() if stem]
    reused = sorted({s for s in used if used.count(s) > 1})
    unused = sorted(set(proteomes) - set(used))

    print(f"{len(leaves)} leaves, {len(proteomes)} proteomes, "
          f"{len(leaves) - len(problems)} leaves matched")
    for leaf, note in problems.items():
        print(f"  UNMATCHED {leaf}: {note}")
    for stem in reused:
        print(f"  USED TWICE {stem} ({proteomes[stem]}): "
              + ", ".join(l for l, (s, _) in result.items() if s == stem))
    for stem in unused:
        print(f"  NOT IN TREE {stem} ({proteomes[stem]})")
    if problems or reused or unused:
        sys.exit("Tree not written. Fix the leaves above with --match LEAF=FILE.")

    # Replace leaf labels only; branch lengths and internal node names are kept
    renamed = LEAF.sub(lambda m: m.group(1) + result[m.group(2).strip("'")][0], tree)
    with open(args.output, "w") as fh:
        fh.write(renamed + "\n")

    # Matching table, so every pair can be checked by eye
    table = os.path.splitext(args.output)[0] + "_matches.tsv"
    with open(table, "w") as fh:
        fh.write("leaf\tproteome\tncbi_name\tuniprot_organism\tmatched_by\n")
        for leaf, (stem, note) in sorted(result.items()):
            fh.write(f"{leaf}\t{stem}\t{ncbi.get(taxid_of(stem), '')}\t"
                     f"{proteomes[stem]}\t{note}\n")
    print(f"Wrote {args.output}")
    print(f"Check every pair in {table}")


if __name__ == "__main__":
    main(check_args())