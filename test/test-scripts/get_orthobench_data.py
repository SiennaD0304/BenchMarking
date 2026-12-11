#!/usr/bin/env python3
"""
Prepare the OrthoBench proteomes for prep_inputs.py and write the species tree
and taxonomy that FastOMA and OrthoPhy need.

Links each proteome in <orthobench>/BENCHMARKS/Input into the raw data folder under
its species name (Homo_sapiens.GRCh38.pep.all.fa -> Homo_sapiens.fa), so the
species tags prep_inputs.py writes match the species tree's leaf names. The
species tree and taxonomy are written only if they do not exist yet, unless
--force is given, so files already used in a run are never changed.

Example (from the project root):
  git clone --depth 1 https://github.com/davidemms/Open_Orthobench.git tools/Open_Orthobench
  python test/test-scripts/get_orthobench_data.py -i tools/Open_Orthobench -o TestData/orthobench_raw
"""

import argparse
import glob
import os
import re
import sys

# Scripts live in test/test-scripts/; config.py lives in config/, two levels up.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
import config  # noqa: E402

# Gene count benchmark.py expects across the 12 input proteomes
EXPECTED_GENES = 251378

# Species tree for FastOMA; leaf names match the raw file names written below
SPECIES_TREE = (
    "((Drosophila_melanogaster,Caenorhabditis_elegans)Ecdysozoa,(Ciona_intestinalis,"
    "((Danio_rerio,Tetraodon_nigroviridis)Teleostei,(Gallus_gallus,(Monodelphis_domestica,"
    "(((Homo_sapiens,Pan_troglodytes)Hominini,(Mus_musculus,Rattus_norvegicus)Murinae)"
    "Euarchontoglires,Canis_familiaris)Boreoeutheria)Theria)Amniota)Euteleostomi)Olfactores)"
    "Bilateria;")

# OrthoPhy's monophyletic groups: the two clades at the tree's root, the same
# level as the QfO taxonomy's domains
ECDYSOZOA = {"Drosophila_melanogaster", "Caenorhabditis_elegans"}


# Function to get the species name from an Ensembl proteome file name
def species_of(path):
    return os.path.basename(path).split(".")[0]


# Function to count the FASTA headers in a file
def count_genes(path):
    with open(path) as fh:
        return sum(1 for line in fh if line.startswith(">"))


# Function to write a file unless it already exists, reporting which happened
def write_once(path, text, force):
    if os.path.isfile(path) and not force:
        same = open(path).read() == text
        print(f"kept existing {path}" + ("" if same else " (differs from this script's version)"))
        return
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)
    print(f"wrote {path}")


# Function to validate command line arguments
def check_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-i", "--input", required=True,
                        help="Open_Orthobench folder (holds BENCHMARKS/Input)")
    parser.add_argument("-o", "--output", required=True,
                        help="raw proteome folder for prep_inputs.py, e.g. data/orthobench_raw")
    parser.add_argument("--species-tree",
                        default=os.path.join(config.DATA_DIR, "orthobench_species_tree.nwk"),
                        help="species tree to write (default: data/orthobench_species_tree.nwk)")
    parser.add_argument("--taxonomy",
                        default=os.path.join(config.DATA_DIR, "orthobench_taxonomy.tsv"),
                        help="OrthoPhy taxonomy to write (default: data/orthobench_taxonomy.tsv)")
    parser.add_argument("--force", action="store_true",
                        help="overwrite an existing species tree and taxonomy")
    args = parser.parse_args()
    args.proteomes = sorted(glob.glob(os.path.join(args.input, "BENCHMARKS", "Input", "*.fa")))
    if len(args.proteomes) != 12:
        parser.error(f"expected 12 .fa files in {args.input}/BENCHMARKS/Input, "
                     f"found {len(args.proteomes)}")
    return args


# Function to link the proteomes, check them, and write the tree and taxonomy
def main(args):
    os.makedirs(args.output, exist_ok=True)
    total = 0
    for path in args.proteomes:
        link = os.path.join(args.output, species_of(path) + ".fa")
        if os.path.lexists(link):
            os.remove(link)
        os.symlink(os.path.abspath(path), link)
        n = count_genes(path)
        total += n
        print(f"{species_of(path):<26} {n:>7}")
    print(f"{'total':<26} {total:>7}")
    if total != EXPECTED_GENES:
        sys.exit(f"expected {EXPECTED_GENES} genes, found {total}: wrong OrthoBench version?")

    # The tree's leaves and the file names must match exactly, or FastOMA fails
    leaves = set(re.findall(r"[(,]([A-Za-z_]+)", SPECIES_TREE))
    species = {species_of(p) for p in args.proteomes}
    if leaves != species:
        sys.exit(f"species tree and proteomes differ: {sorted(leaves ^ species)}")

    write_once(args.species_tree, SPECIES_TREE + "\n", args.force)
    taxonomy = "".join(f"{sp}\t{'Ecdysozoa' if sp in ECDYSOZOA else 'Olfactores'}\n"
                       for sp in sorted(species))
    write_once(args.taxonomy, taxonomy, args.force)


if __name__ == "__main__":
    main(check_args())