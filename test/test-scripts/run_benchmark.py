#!/usr/bin/env python3
"""
Run every orthology tool on one input dataset and write only the results that
will be compared into a single output folder.

Each tool gets its own copy of the input proteomes, checked against the source
by SHA-256. Raw tool output stays in a separate work folder. Every gene ID in
the output folder is mapped back to the shared Species|accession format, so
the tools can be compared row for row.

Output folder:
  groups.tsv              tool, group_id, species, gene_id
  pairwise_orthologs.tsv  tool, gene_a, gene_b (one row per unordered pair)
  gene_trees/<tool>/      one Newick file per group, tips relabeled to shared IDs
  timing.tsv              exit code, wall time, CPU time and peak memory per tool
  qc.tsv                  what each parser found, to catch silent misparsing
  run_info.json           input checksums, parameters and tool versions

Broccoli writes no per-group gene trees (its phylome trees are query-centric)
and OrthoPhy writes no pairwise orthologs, so those entries are absent.
OrthoVenn3 is web-based: pass its exported cluster table with --orthovenn3.

Example (from the project root):
  python test/test-scripts/run_benchmark.py -i data/qfo2020 -o results/compare/qfo2020 \
      --species-tree data/qfo2020_species_tree.nw --taxonomy data/qfo2020_taxonomy.tsv
  python test/test-scripts/run_benchmark.py -i data/qfo2020 -o results/compare/qfo2020 --collect-only
"""

import argparse
import csv
import datetime
import glob
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time

# Scripts live in test/test-scripts/; config.py lives in config/, two levels up.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
import config  # noqa: E402

# Separators between gene IDs inside one table cell. "||" is split on because
# it never occurs inside a Species|accession ID, while a single "|" does.
CELL_SPLIT = re.compile(r"[\s,;]+|\|\|")
# A Newick tip label: the token after "(" or "," up to ":", ",", ")" or ";"
NEWICK_TIP = re.compile(r"(?<=[(,])('[^']*'|[^(),:;\[\]\s]+)")
# One tree per line, "NAME: (tree);" (OrthoFinder's Resolved_Gene_Trees.txt)
TREE_LINE = re.compile(r"^\s*([^\s:()]+)\s*:\s*(\(.*;)\s*$")


# Function to compute the SHA-256 checksum of a file
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(65536), b""):
            h.update(block)
    return h.hexdigest()


# Function to get the species tag from a proteome filename
def species_of(path):
    return os.path.basename(path)[: -len(config.SHARED_EXT)]


# Function to read the species-to-clade map used to nest OrthoPhy's input
def read_taxonomy():
    tax = {}
    with open(config.TAXONOMY) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                sp, path = line.rstrip("\n").split("\t")
                tax[sp] = path
    return tax


# Function to copy the proteomes into a tool's input folder (optionally nested
# by clade) and confirm every copy is byte-identical to its source
def copy_input(files, dest, nested=None):
    identical = True
    for f in files:
        target_dir = os.path.join(dest, nested[species_of(f)]) if nested else dest
        os.makedirs(target_dir, exist_ok=True)
        target = os.path.join(target_dir, os.path.basename(f))
        shutil.copy2(f, target)
        identical &= sha256(target) == sha256(f)
    return identical


# Function to normalize an ID the way OrthoPhy rewrites headers (every
# non-word character becomes "_")
def sanitize(gene_id):
    return re.sub(r"\W", "_", gene_id)


class IdResolver:
    """Maps a tool's version of a gene ID back to the shared Species|accession."""

    # Function to index every input ID, both exactly and in sanitized form
    def __init__(self, files):
        self.exact, sanitized, clashes = {}, {}, set()
        for f in files:
            with open(f) as fh:
                for line in fh:
                    if line.startswith(">"):
                        gid = line[1:].split()[0]
                        self.exact[gid] = gid
                        key = sanitize(gid)
                        if key in sanitized and sanitized[key] != gid:
                            clashes.add(key)
                        sanitized[key] = gid
        # IDs that sanitize to the same string cannot be told apart, so drop them
        self.sanitized = {k: v for k, v in sanitized.items() if k not in clashes}
        # Longest first, so one species tag that prefixes another cannot match early
        self.species = sorted({g.split("|")[0] for g in self.exact}, key=len, reverse=True)

    # Function to list the forms a tool may have written an ID in, most likely first
    def _candidates(self, token):
        yield token
        # FastOMA can join extra fields onto an ID with "||"
        yield token.split("||")[0]
        # OrthoFinder writes tree tips as "<species>_<gene>". Species tags can
        # contain "_" themselves (UP000000536_69014), so strip a known tag
        # rather than splitting on the first "_".
        for sp in self.species:
            if token.startswith(sp + "_"):
                yield token[len(sp) + 1:]

    # Function to resolve one token to a shared ID, or None if it is not a gene
    def resolve(self, token):
        token = token.strip().strip("'\"")
        for cand in self._candidates(token):
            if cand in self.exact:
                return cand
            if sanitize(cand) in self.sanitized:
                return self.sanitized[sanitize(cand)]
        return None


# Function to open a text file, decompressing it if gzipped. Checks the first
# two bytes rather than the name, because some tools gzip files without a
# .gz extension.
def open_text(path):
    with open(path, "rb") as fh:
        gzipped = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gzipped else open(path)


# Function to read a whole text file, or return None if it is not text
# (binary intermediates such as pickles sit beside some tools' results)
def read_text(path):
    try:
        with open_text(path) as fh:
            return fh.read()
    except (UnicodeDecodeError, EOFError, OSError):
        return None


# Function to read one group file into {group_id: set of gene IDs}.
# A FASTA file is one group named after the file (OrthoPhy). Anything else is
# read as a table, one group per row: the group ID is in the first column and
# every token elsewhere that resolves to a gene is kept, so header rows and
# non-gene columns (OG IDs, clade names) drop out. If the first column is
# itself a gene, the row is read as "gene <TAB> group" instead.
def parse_groups(path, resolver, whole_file=None):
    groups = {}
    text = read_text(path)
    if text is None:
        return None                          # not a text file
    # One group per file (OrthoPhy): every gene ID anywhere in the file
    # belongs to the group named `whole_file`, whatever the file's layout
    if whole_file:
        genes = {g for tok in re.split(r"[\s,;>]+", text)
                 if tok and (g := resolver.resolve(tok))}
        return {whole_file: genes} if genes else {}
    lines = text.splitlines()
    if lines and lines[0].startswith(">"):
        genes = {g for l in lines if l.startswith(">")
                 if (g := resolver.resolve(l[1:].split()[0]))}
        name = re.sub(r"\.[^.]*$", "", os.path.basename(path))
        return {name: genes} if genes else {}
    for line in lines:
        if not line.strip() or line.startswith("#"):
            continue
        cols = line.split("\t")
        first = resolver.resolve(cols[0])
        if first and len(cols) > 1:
            groups.setdefault(cols[1], set()).add(first)
            continue
        genes = {g for cell in cols[1:] for tok in CELL_SPLIT.split(cell)
                 if tok and (g := resolver.resolve(tok))}
        if genes:
            groups.setdefault(cols[0], set()).update(genes)
    return groups


# Function to read pairwise orthologs: genes in one column are paired with
# genes in the next. OrthoFinder lists many-to-many orthologs per row; Broccoli
# and FastOMA list one pair per row. Returns the number of rows that held a
# gene with no partner, which signals a format the parser misread.
def parse_pairs(path, resolver, pairs):
    orphan_rows = 0
    with open_text(path) as fh:
        for line in fh:
            sides = [{g for tok in CELL_SPLIT.split(cell)
                      if tok and (g := resolver.resolve(tok))}
                     for cell in line.rstrip("\n").split("\t")]
            sides = [s for s in sides if s]
            if len(sides) == 1:
                orphan_rows += 1
            if len(sides) >= 2:
                pairs.update(tuple(sorted((a, b)))
                             for a in sides[0] for b in sides[1] if a != b)
    return orphan_rows


# Function to rewrite a Newick tree's tip labels as shared gene IDs
def relabel_tree(text, resolver, stats):
    def swap(match):
        label = match.group(1)
        gid = resolver.resolve(label)
        stats["tips"] += 1
        if gid is None:
            stats["unmapped"] += 1
            stats.setdefault("example", label)
            return label
        return gid
    return NEWICK_TIP.sub(swap, text)


# Function to run one tool in its conda env and record its own resource use.
# os.wait4 reports usage for this child alone. resource.getrusage with
# RUSAGE_CHILDREN would instead carry the largest earlier tool's peak memory
# into every tool that runs after it.
def profile(tool, cmd, work, cwd=None):
    start = time.perf_counter()
    with open(os.path.join(work, "run.log"), "w") as log:
        proc = subprocess.Popen(config.conda_run(tool) + cmd, stdout=log,
                                stderr=subprocess.STDOUT, cwd=cwd or work)
        _, status, usage = os.wait4(proc.pid, 0)
        proc.returncode = os.waitstatus_to_exitcode(status)
    rec = {"tool": tool,
           "exit_code": proc.returncode,
           "wall_s": round(time.perf_counter() - start, 1),
           "user_s": round(usage.ru_utime, 1),
           "sys_s": round(usage.ru_stime, 1),
           "max_rss_mb": round(usage.ru_maxrss / 1024, 1),   # Linux reports KB
           "threads": config.THREADS}
    print(f"  exit {rec['exit_code']}  wall {rec['wall_s']} s  "
          f"peak {rec['max_rss_mb']} MB")
    return rec


# Function to run OrthoFinder (it writes results inside its input folder)
def run_orthofinder(files, work):
    inp = os.path.join(work, "input")
    identical = copy_input(files, inp)
    return identical, profile("orthofinder", [
        "orthofinder", "-f", inp, "-M", "msa", "-A", "mafft",
        "-T", config.OF_TREE_METHOD, "-t", str(config.THREADS)], work)


# Function to run Broccoli
def run_broccoli(files, work):
    inp, out = os.path.join(work, "input"), os.path.join(work, "out")
    identical = copy_input(files, inp)
    os.makedirs(out)
    return identical, profile("broccoli", [
        config.BROCCOLI_CMD, "-dir", inp, "-o", out,
        "-threads", str(config.THREADS)], work, cwd=out)


# Function to run FastOMA. Parameters go in a JSON file because Nextflow passes
# command-line values as strings, which nf-schema rejects for boolean options.
def run_fastoma(files, work):
    inp = os.path.join(work, "in_folder")
    identical = copy_input(files, os.path.join(inp, "proteome"))
    # Symlinked rather than copied: the OMAmer database is about 9 GB
    os.symlink(os.path.abspath(config.SPECIES_TREE), os.path.join(inp, "species_tree.nwk"))
    os.symlink(os.path.abspath(config.OMAMER_DB), os.path.join(inp, "omamerdb.h5"))
    with open(os.path.join(work, "params.json"), "w") as fh:
        json.dump({"input": "in_folder", "output_folder": "out",
                   "omamer_db": "in_folder/omamerdb.h5",
                   "species_tree": "in_folder/species_tree.nwk",
                   "write_genetrees": True, "write_msas": True}, fh, indent=2)
    return identical, profile("fastoma", [
        "nextflow", "run", "dessimozlab/FastOMA", "-r", config.FASTOMA_REVISION,
        "-params-file", "params.json"], work)


# Function to run OrthoPhy. It reads taxonomy from folder nesting, so its copy
# of the input is arranged by clade; the files themselves are unchanged.
def run_orthophy(files, work):
    inp = os.path.join(work, "input")
    identical = copy_input(files, inp, nested=read_taxonomy())
    return identical, profile("orthophy", [
        "python", config.ORTHOPHY_PY, "--indir", inp,
        "--out", os.path.join(work, "out"), "--threads", str(config.THREADS),
        "--no_concatenate", "--force"], work)


RUNNERS = {"orthofinder": run_orthofinder, "broccoli": run_broccoli,
           "fastoma": run_fastoma, "orthophy": run_orthophy}


# Function to locate the files holding each tool's comparable results:
# (group files, pairwise ortholog files, gene tree files)
def locate(tool, work):
    if tool == "orthofinder":
        runs = sorted(glob.glob(os.path.join(work, "input", "OrthoFinder", "Results_*")))
        res = runs[-1] if runs else work
        # N0.tsv holds the root-level phylogenetic hierarchical orthogroups,
        # which OrthoFinder recommends over the older Orthogroups.tsv
        n0 = os.path.join(res, "Phylogenetic_Hierarchical_Orthogroups", "N0.tsv")
        groups = n0 if os.path.isfile(n0) else os.path.join(res, "Orthogroups", "Orthogroups.tsv")
        return ([groups],
                glob.glob(os.path.join(res, "Orthologues", "*", "*__v__*.tsv")),
                glob.glob(os.path.join(res, "Resolved_Gene_Trees", "*")))   # one file, one tree per line
    out = os.path.join(work, "out")
    if tool == "broccoli":
        return ([os.path.join(out, "dir_step3", "table_OGs_protein_names.txt")],
                [os.path.join(out, "dir_step4", "orthologous_pairs.txt")], [])
    if tool == "fastoma":
        # RootHOGs keeps paralogs; OrthologousGroups.tsv keeps one gene per species
        return ([os.path.join(out, "RootHOGs.tsv")],
                [os.path.join(out, "orthologs.tsv.gz")],
                glob.glob(os.path.join(out, "genetrees", "*")))
    if tool == "orthophy":
        # One folder per MCL inflation value (1.2 ... 2.0). Each pass keeps the
        # groups it accepts and re-clusters the rest at the next value, so the
        # final set is every folder combined.
        return (glob.glob(os.path.join(out, "05_orthologs", "*", "*.ortholog")), [],
                glob.glob(os.path.join(out, "04_gene_trees", "*", "fasttree", "*")))
    return ([], [], [])


# Function to name an OrthoPhy group or tree by its inflation folder and file
# stem (1.2_OG00004), since the same OG number recurs in different passes
def orthophy_id(path):
    parts = os.path.normpath(path).split(os.sep)
    for folder in ("05_orthologs", "04_gene_trees"):
        if folder in parts:
            inflation = parts[parts.index(folder) + 1]
            return f"{inflation}_{os.path.basename(path).split('.')[0]}"
    return os.path.basename(path).split(".")[0]


# Function to list the trees in a file as (name, newick) pairs: a file holds
# either one tree, or one "NAME: (tree);" per line
def iter_trees(path):
    text = (read_text(path) or "").strip()
    name = re.sub(r"(_tree)?\.[^.]*$", "", re.sub(r"\.gz$", "", os.path.basename(path)))
    if text.startswith("(") and text.endswith(";") and text.count(";") == 1:
        return [(name, text)]
    return [(m.group(1), m.group(2)) for line in text.splitlines()
            if (m := TREE_LINE.match(line))]


# Function to keep one tree per group, where a tool writes several
def select_trees(tool, trees, group_files):
    if tool == "fastoma":
        # One tree per taxonomic level and iteration of each family
        # (HOG_F0001141_internal_1_it4): keep the largest, then the latest
        best = {}
        for name, text in trees:
            family = re.match(r"HOG_[^_]+", name)
            key = family.group(0) if family else name
            it = re.search(r"_it(\d+)$", name)
            score = (len(NEWICK_TIP.findall(text)), int(it.group(1)) if it else 0)
            if key not in best or score > best[key][0]:
                best[key] = (score, text)
        return ([(k, t) for k, (_, t) in best.items()],
                f"largest of {len(trees)} level trees kept per family")
    if tool == "orthophy":
        # A tree exists for every cluster tried, including rejected ones;
        # keep those of accepted groups, named like their group
        accepted = {orthophy_id(f) for f in group_files}
        kept = [(n, t) for n, t in trees if n in accepted]
        return kept, f"{len(kept)} of {len(trees)} cluster trees belong to accepted groups"
    return trees, ""


# Function to gather every tool's comparable results into the output folder
def collect(tools, work_root, outdir, resolver, orthovenn3):
    group_rows, pair_rows, timing_rows, qc_rows, sources = [], [], [], [], {}
    n_input = len(resolver.exact)
    sources_for = {t: locate(t, os.path.join(work_root, t)) for t in tools}
    if orthovenn3:
        sources_for["orthovenn3"] = ([orthovenn3], [], [])

    for tool, (group_files, pair_files, tree_files) in sources_for.items():
        found = [f for f in group_files if os.path.isfile(f)]
        sources[tool] = [os.path.relpath(f, config.PROJECT_ROOT) for f in found]

        # Groups
        groups, skipped = {}, 0
        for f in found:
            parsed = parse_groups(f, resolver,
                                  whole_file=orthophy_id(f) if tool == "orthophy" else None)
            if parsed is None:
                skipped += 1
                continue
            for gid, genes in parsed.items():
                groups.setdefault(gid, set()).update(genes)
        membership = {}
        for gid, genes in sorted(groups.items()):
            for gene in sorted(genes):
                group_rows.append((tool, gid, gene.split("|")[0], gene))
                membership[gene] = membership.get(gene, 0) + 1
        qc_rows.append((tool, "groups", len(groups),
                        f"{len(membership)}/{n_input} input genes assigned; "
                        f"{sum(c > 1 for c in membership.values())} in more than one group"
                        + (f"; {skipped} non-text files skipped" if skipped else "")
                        if found else "no group file found"))

        # Pairwise orthologs
        if pair_files:
            pairs, orphans = set(), 0
            for f in pair_files:
                if os.path.isfile(f):
                    try:
                        orphans += parse_pairs(f, resolver, pairs)
                    except (UnicodeDecodeError, EOFError, OSError) as exc:
                        print(f"  [warn] {tool}: could not read {f}: {exc}")
            pair_rows += [(tool, a, b) for a, b in sorted(pairs)]
            qc_rows.append((tool, "pairwise_orthologs", len(pairs),
                            f"{orphans} rows held a gene with no partner"))

        # Gene trees, one file per group, tips relabeled to shared IDs
        tree_dir = os.path.join(outdir, "gene_trees", tool)
        shutil.rmtree(tree_dir, ignore_errors=True)
        stats, not_newick, written, trees = {"tips": 0, "unmapped": 0}, 0, set(), []
        for f in sorted(tree_files):
            if not os.path.isfile(f):
                continue
            found_trees = iter_trees(f)
            if not found_trees:
                not_newick += 1              # alignments, logs, binary files
            # OrthoPhy trees take their group's name; others keep their own
            trees += [(orthophy_id(f) if tool == "orthophy" else n, t) for n, t in found_trees]
        trees, kept_note = select_trees(tool, trees, found)
        for name, text in trees:
            os.makedirs(tree_dir, exist_ok=True)
            # Never let two trees overwrite each other
            base, k = name, 2
            while name in written:
                name, k = f"{base}_{k}", k + 1
            written.add(name)
            with open(os.path.join(tree_dir, name + ".nwk"), "w") as fh:
                fh.write(relabel_tree(text, resolver, stats) + "\n")
        if tree_files:
            qc_rows.append((tool, "gene_trees", len(trees),
                            f"{stats['tips']} tips, {stats['unmapped']} unmapped"
                            + (f" (e.g. {stats['example']})" if "example" in stats else "")
                            + f"; {not_newick} non-tree files skipped"
                            + (f"; {kept_note}" if kept_note else "")))

        # Timing, written by the run step
        run_json = os.path.join(work_root, tool, "run.json")
        if os.path.isfile(run_json):
            timing_rows.append(json.load(open(run_json)))

    write_tsv(os.path.join(outdir, "groups.tsv"),
              ("tool", "group_id", "species", "gene_id"), group_rows)
    write_tsv(os.path.join(outdir, "pairwise_orthologs.tsv"),
              ("tool", "gene_a", "gene_b"), pair_rows)
    write_tsv(os.path.join(outdir, "qc.tsv"),
              ("tool", "output", "count", "detail"), qc_rows)
    if timing_rows:
        fields = ("tool", "exit_code", "wall_s", "user_s", "sys_s",
                  "max_rss_mb", "threads", "input_identical")
        write_tsv(os.path.join(outdir, "timing.tsv"), fields,
                  [tuple(r.get(k, "") for k in fields) for r in timing_rows])
    return sources, qc_rows


# Function to write a tab-separated table with a header row
def write_tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(header)
        w.writerows(rows)


# Function to record the installed version of each tool
def tool_versions(tools):
    packages = {"orthofinder": "orthofinder", "broccoli": "broccoli", "fastoma": "fastoma"}
    versions = {}
    for tool in tools:
        try:
            if tool == "orthophy":
                versions[tool] = "git " + subprocess.run(
                    ["git", "-C", config.ORTHOPHY_DIR, "rev-parse", "--short", "HEAD"],
                    capture_output=True, text=True).stdout.strip()
            else:
                listing = json.loads(subprocess.run(
                    ["conda", "list", "-n", config.ENVS[tool], "--json", packages[tool]],
                    capture_output=True, text=True).stdout)
                versions[tool] = next(p["version"] for p in listing
                                      if p["name"].lower() == packages[tool])
        except Exception:
            versions[tool] = "unknown"
    return versions


# Function to validate command line arguments
def check_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-i", "--input", required=True,
                        help="directory of standardized proteomes (prep_inputs.py output)")
    parser.add_argument("-o", "--output", required=True,
                        help="output folder for comparable results only")
    parser.add_argument("-t", "--tools", nargs="+", default=config.CLI_TOOLS,
                        choices=config.CLI_TOOLS, help="tools to run (default: all)")
    parser.add_argument("-w", "--work", default=None,
                        help="folder for raw tool output (default: results/raw/<output name>)")
    parser.add_argument("--species-tree", default=config.SPECIES_TREE,
                        help="Newick species tree for FastOMA; leaf names must match "
                             "the proteome file names (default: data/species_tree.nwk)")
    parser.add_argument("--taxonomy", default=config.TAXONOMY,
                        help="species-to-clade table for OrthoPhy "
                             "(default: data/taxonomy.tsv)")
    parser.add_argument("--orthovenn3", default=None,
                        help="OrthoVenn3 cluster table exported from the web server")
    parser.add_argument("--collect-only", action="store_true",
                        help="skip running; re-collect results from an existing work folder")
    args = parser.parse_args()

    if not os.path.isdir(args.input):
        parser.error(f"input directory not found: {args.input}")
    if args.orthovenn3 and not os.path.isfile(args.orthovenn3):
        parser.error(f"OrthoVenn3 file not found: {args.orthovenn3}")
    args.work = args.work or os.path.join(
        config.RESULTS_DIR, "raw", os.path.basename(os.path.normpath(args.output)))

    # The rest of the script reads these from config, so point config at them
    config.SPECIES_TREE = os.path.abspath(args.species_tree)
    config.TAXONOMY = os.path.abspath(args.taxonomy)

    # Fail before any tool starts, not hours into a run
    if not args.collect_only:
        needs = {"fastoma": [config.SPECIES_TREE, config.OMAMER_DB],
                 "orthophy": [config.ORTHOPHY_PY, config.TAXONOMY]}
        missing = [p for t in args.tools for p in needs.get(t, []) if not os.path.isfile(p)]
        if missing:
            parser.error("missing required files: " + ", ".join(missing))
    return args


# Function to run the tools, collect their comparable results, and record the run
def main(args):
    files = sorted(glob.glob(os.path.join(args.input, "*" + config.SHARED_EXT)))
    if not files:
        sys.exit(f"no {config.SHARED_EXT} files in {args.input}; run prep_inputs.py first")
    work_root = os.path.abspath(args.work)
    os.makedirs(args.output, exist_ok=True)

    if not args.collect_only:
        if "orthophy" in args.tools:
            missing = {species_of(f) for f in files} - set(read_taxonomy())
            if missing:
                sys.exit(f"species missing from {config.TAXONOMY}: {sorted(missing)}")
        for tool in args.tools:
            work = os.path.join(work_root, tool)
            shutil.rmtree(work, ignore_errors=True)
            os.makedirs(work)
            print(f"running {tool}")
            identical, rec = RUNNERS[tool](files, work)
            rec["input_identical"] = identical
            with open(os.path.join(work, "run.json"), "w") as fh:
                json.dump(rec, fh, indent=2)

    resolver = IdResolver(files)
    sources, qc_rows = collect(args.tools, work_root, args.output, resolver, args.orthovenn3)

    with open(os.path.join(args.output, "run_info.json"), "w") as fh:
        json.dump({
            "date": datetime.datetime.now().isoformat(timespec="seconds"),
            "input": os.path.relpath(os.path.abspath(args.input), config.PROJECT_ROOT),
            "input_sha256": {os.path.basename(f): sha256(f) for f in files},
            "work_folder": os.path.relpath(work_root, config.PROJECT_ROOT),
            "result_sources": sources,
            "parameters": {"threads": config.THREADS,
                           "orthofinder_tree_method": config.OF_TREE_METHOD,
                           "fastoma_revision": config.FASTOMA_REVISION,
                           "omamer_db": os.path.basename(os.path.realpath(config.OMAMER_DB)),
                           "species_tree": os.path.relpath(config.SPECIES_TREE, config.PROJECT_ROOT),
                           "taxonomy": os.path.relpath(config.TAXONOMY, config.PROJECT_ROOT),
                           "orthophy_flags": "--no_concatenate"},
            "versions": tool_versions(args.tools),
        }, fh, indent=2)

    print(f"\nComparable results: {args.output}")
    for tool, output, count, detail in qc_rows:
        print(f"  {tool:<12} {output:<19} {count:>7}  {detail}")


if __name__ == "__main__":
    main(check_args())