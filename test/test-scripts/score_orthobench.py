#!/usr/bin/env python3
"""
Score each tool's orthogroups against the 70 OrthoBench reference orthogroups
(RefOGs), and each tool's gene trees against the RefOG trees.

Reads one run_benchmark.py output folder (groups.tsv, gene_trees/) and writes:

  orthobench_scores.tsv       per tool: genes assigned, F-score, precision,
                              recall, RefOGs exactly right, RefOGs split, and
                              benchmark.py's own scores as a cross-check
  orthobench_per_refog.tsv    per tool and RefOG: gene pairs right, wrong and
                              missed, groups the RefOG is spread over, and
                              RefOG genes left out of every group
  refog_tree_comparisons.tsv  per tool and RefOG: Robinson-Foulds distance
                              between the tool's gene tree holding the most
                              RefOG genes and the curators' RefOG tree, both
                              pruned to the RefOG genes they share
  refog_tree_agreement.tsv    refog_tree_comparisons summarized per tool
  <tool>_orthogroups.txt      the tool's groups, one per line, the format
                              benchmark.py reads

Scoring follows calculate_benchmarks_pairwise in Open_Orthobench's
benchmark.py: low-certainty genes are removed from each RefOG and from every
group that overlaps it, and each RefOG's pair counts are divided by its gene
count minus one, so large RefOGs do not dominate. A gene listed in more than
one group keeps its first group; benchmark.py refuses such files. benchmark.py
also refuses files with fewer than half the genes in groups, so OrthoPhy gets only this script's scores.

The RefOG trees (Supporting_Data/Data_for_RefOGs/trees_tight) are trees the
researchers inferred to decide RefOG membership, not known true trees. Trees are
compared unrooted, on certain RefOG genes only.

Example (from the project root):
  python test/test-scripts/score_orthobench.py -i results/compare/orthobench \\
      -o results/analysis/orthobench
"""

import argparse
import glob
import os
import re
import statistics
import subprocess
import sys
from collections import defaultdict

# Scripts live in test/test-scripts/; config.py lives in config/
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
import config  # noqa: E402
# compare_results.py sits beside this script; its tree code is reused so both
# scripts compute Robinson-Foulds distance the same way
from compare_results import (MIN_SHARED_TIPS, clades, parse_newick, read_tsv,  # noqa: E402
                             splits, tool_key, write_tsv)

# A Newick tip label: the token after "(" or "," up to ":", ",", ")" or ";"
NEWICK_TIP = re.compile(r"(?<=[(,])('[^']*'|[^(),:;\[\]\s]+)")


# Function to read the RefOGs with their low-certainty genes, following benchmark.py
def read_refogs(bench):
    refogs = {}
    for path in sorted(glob.glob(os.path.join(bench, "RefOGs", "RefOG*.txt"))):
        name = os.path.basename(path)[:-len(".txt")]
        uncertain = os.path.join(bench, "RefOGs", "low_certainty_assignments", name + ".txt")
        refogs[name] = (set(open(path).read().split()),
                        set(open(uncertain).read().split()) if os.path.isfile(uncertain) else set())
    return refogs


# Function to list every gene ID in the OrthoBench input proteomes
def read_input_ids(bench):
    ids = set()
    for path in glob.glob(os.path.join(bench, "Input", "*.fa")):
        with open(path) as fh:
            ids.update(line[1:].split()[0] for line in fh if line.startswith(">"))
    return ids


# Function to read groups.tsv into {tool: {gene: group}} with the species tag
# removed (OrthoBench uses bare accessions). A gene listed in more than one
# group keeps its first group; the extra listings are counted.
def read_groups(path):
    assign, multi = defaultdict(dict), defaultdict(int)
    for row in read_tsv(path):
        gene = row["gene_id"].split("|", 1)[-1]
        if gene in assign[row["tool"]]:
            multi[row["tool"]] += 1
        else:
            assign[row["tool"]][gene] = row["group_id"]
    return assign, multi


# Function to score one tool against every RefOG
def score(tool, gene_to_group, refogs):
    members = defaultdict(set)
    for gene, group in gene_to_group.items():
        members[group].add(gene)
    rows, total = [], {"tp": 0.0, "fp": 0.0, "fn": 0.0}
    for name, (genes, uncertain) in refogs.items():
        ref = genes - uncertain
        n = len(ref)
        tp = fp = fn = 0
        unassigned = set(ref)
        hit = {gene_to_group[g] for g in ref if g in gene_to_group}
        for group in hit:
            pred = members[group] - uncertain
            overlap = len(ref & pred)
            unassigned -= pred
            tp += overlap * (overlap - 1) // 2
            fp += overlap * (len(pred) - overlap)
            fn += (n - overlap) * overlap
        # An unassigned gene misses its pair with every other RefOG gene. Both
        # terms count each missed pair twice, once from each gene.
        fn = (fn + len(unassigned) * (n - 1)) // 2
        for key, value in (("tp", tp), ("fp", fp), ("fn", fn)):
            total[key] += value / (n - 1)
        rows.append({"tool": tool, "refog": name, "refog_genes": n,
                     "true_pairs": tp, "false_pairs": fp, "missed_pairs": fn,
                     "groups_spread_over": len(hit), "unassigned_genes": len(unassigned),
                     "exact": int(fp == 0 and fn == 0)})
    tp, fp, fn = total["tp"], total["fp"], total["fn"]
    precision = tp / (tp + fp) if tp + fp else 0.0
    recall = tp / (tp + fn) if tp + fn else 0.0
    f_score = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    summary = {"f_score": round(100 * f_score, 1), "precision": round(100 * precision, 1),
               "recall": round(100 * recall, 1),
               "refogs_exact": sum(r["exact"] for r in rows),
               "refogs_split": sum(1 for r in rows if r["groups_spread_over"] > 1),
               "refogs_missing_genes": sum(1 for r in rows if r["unassigned_genes"])}
    return summary, rows


# Function to write a tool's groups in the format benchmark.py reads
def export_groups(gene_to_group, path):
    members = defaultdict(list)
    for gene, group in gene_to_group.items():
        members[group].append(gene)
    with open(path, "w") as fh:
        for genes in members.values():
            fh.write("\t".join(sorted(genes)) + "\n")


# Function to run benchmark.py on a file and read back its scores
def official_scores(bench, path):
    proc = subprocess.run([sys.executable, os.path.join(bench, "benchmark.py"), path],
                          capture_output=True, text=True)
    out = proc.stdout + proc.stderr
    found = {}
    for key, label in (("benchmark_py_f_score", "F-score"),
                       ("benchmark_py_precision", "Precision"),
                       ("benchmark_py_recall", "Recall")):
        m = re.search(rf"([\d.]+)% {label}", out)
        found[key] = float(m.group(1)) if m else ""
    m = re.search(r"(\d+) Orthogroups exactly correct", out)
    found["benchmark_py_exact"] = int(m.group(1)) if m else ""
    if found["benchmark_py_f_score"] == "":
        lines = [line for line in out.splitlines() if line.strip()]
        errors = [line for line in lines if "ERROR" in line] or lines[-1:]
        found["note"] = "benchmark.py: " + (errors[0] if errors else "no output")
    return found


# Function to read the RefOG trees as clades of accessions
def read_refog_trees(orthobench, species):
    trees = {}
    folder = os.path.join(orthobench, "Supporting_Data", "Data_for_RefOGs", "trees_tight")
    for path in sorted(glob.glob(os.path.join(folder, "RefOG*.tre"))):
        tree = parse_newick(open(path).read())
        if isinstance(tree, list):
            trees[os.path.basename(path).split(".")[0]] = [
                {bare_tip(t, species) for t in c} for c in clades(tree)]
    return trees


# Function to strip a known species prefix from a tree tip
def bare_tip(tip, species):
    for sp in species:
        if tip.startswith(sp + "_"):
            return re.sub(r"_\d+$", "", tip[len(sp) + 1:])
    return tip


# Function to compare each RefOG's tree with the tool tree that holds
# the most of its certain genes
def compare_refog_trees(tool, folder, refogs, ref_trees):
    certain = {name: genes - unc for name, (genes, unc) in refogs.items()}
    all_refog_genes = set().union(*certain.values())
    tips_of = {}
    for path in sorted(glob.glob(os.path.join(folder, "*.nwk"))):
        text = open(path).read()
        tips = {t.strip("'").split("|", 1)[-1] for t in NEWICK_TIP.findall(text)}
        if tips & all_refog_genes:
            tips_of[path] = tips
    rows = []
    for name, ref in certain.items():
        if name not in ref_trees or not tips_of:
            continue
        path = max(tips_of, key=lambda p: len(tips_of[p] & ref))
        ref_tips = set().union(*ref_trees[name])
        keep = ref & tips_of[path] & ref_tips
        if len(keep) < MIN_SHARED_TIPS:
            continue
        try:
            tree = parse_newick(open(path).read())
        except IndexError:
            continue                          # unbalanced parentheses
        tool_clades = [{t.split("|", 1)[-1] for t in c} for c in clades(tree)]
        rf = len(splits(tool_clades, keep) ^ splits(ref_trees[name], keep))
        max_rf = 2 * (len(keep) - 3)
        rows.append({"tool": tool, "refog": name,
                     "tree": os.path.splitext(os.path.basename(path))[0],
                     "refog_genes": len(ref), "refog_genes_in_tree": len(ref & tips_of[path]),
                     "shared_tips": len(keep), "rf": rf, "max_rf": max_rf,
                     "normalized_rf": round(rf / max_rf, 4)})
    return rows


# Function to summarize the RefOG tree comparisons per tool
def summarize_trees(rows, n_refogs):
    by_tool = defaultdict(list)
    for r in rows:
        by_tool[r["tool"]].append(r)
    return [{"tool": tool, "refogs": n_refogs, "refogs_compared": len(rs),
             "identical_topology": sum(1 for r in rs if r["rf"] == 0),
             "median_normalized_rf": round(statistics.median(r["normalized_rf"] for r in rs), 4),
             "mean_normalized_rf": round(statistics.mean(r["normalized_rf"] for r in rs), 4),
             "median_shared_tips": statistics.median(r["shared_tips"] for r in rs)}
            for tool, rs in sorted(by_tool.items(), key=lambda kv: tool_key(kv[0]))]


# Function to validate command line arguments
def check_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-i", "--input", required=True,
                        help="run_benchmark.py output folder, e.g. results/compare/orthobench")
    parser.add_argument("-o", "--output", required=True,
                        help="folder for scores, e.g. results/analysis/orthobench")
    parser.add_argument("-b", "--orthobench", default=os.path.join(config.TOOLS_DIR, "Open_Orthobench"),
                        help="Open_Orthobench folder (default: tools/Open_Orthobench)")
    args = parser.parse_args()
    args.bench = os.path.join(args.orthobench, "BENCHMARKS")
    for path in (os.path.join(args.input, "groups.tsv"),
                 os.path.join(args.bench, "benchmark.py"),
                 os.path.join(args.bench, "RefOGs")):
        if not os.path.exists(path):
            parser.error(f"not found: {path}")
    return args


# Function to score every tool in the run and write the tables
def main(args):
    os.makedirs(args.output, exist_ok=True)
    refogs = read_refogs(args.bench)
    input_ids = read_input_ids(args.bench)
    species = sorted({os.path.basename(p).split(".")[0]
                      for p in glob.glob(os.path.join(args.bench, "Input", "*.fa"))})
    assign, multi = read_groups(os.path.join(args.input, "groups.tsv"))
    print(f"{len(refogs)} RefOGs, {len(input_ids)} input genes")

    scores, per_refog = [], []
    for tool in sorted(assign, key=tool_key):
        summary, rows = score(tool, assign[tool], refogs)
        export = os.path.join(args.output, f"{tool}_orthogroups.txt")
        export_groups(assign[tool], export)
        scores.append({"tool": tool, "genes_in_groups": len(assign[tool]),
                       "pct_of_input": round(100 * len(assign[tool]) / len(input_ids), 1),
                       "genes_in_two_or_more_groups": multi[tool],
                       "ids_not_in_input": len(assign[tool].keys() - input_ids),
                       **summary, **official_scores(args.bench, export)})
        per_refog += rows
        print(f"  {tool:<12} F {summary['f_score']:>5}  P {summary['precision']:>5}  "
              f"R {summary['recall']:>5}  exact {summary['refogs_exact']}")

    ref_trees = read_refog_trees(args.orthobench, species)
    tree_rows = []
    for tool in sorted(assign, key=tool_key):
        folder = os.path.join(args.input, "gene_trees", tool)
        if os.path.isdir(folder):
            tree_rows += compare_refog_trees(tool, folder, refogs, ref_trees)

    print("\nWriting:")
    write_tsv(os.path.join(args.output, "orthobench_scores.tsv"), scores,
              ["tool", "genes_in_groups", "pct_of_input", "genes_in_two_or_more_groups",
               "ids_not_in_input", "f_score", "precision", "recall", "refogs_exact",
               "refogs_split", "refogs_missing_genes", "benchmark_py_f_score",
               "benchmark_py_precision", "benchmark_py_recall", "benchmark_py_exact", "note"])
    write_tsv(os.path.join(args.output, "orthobench_per_refog.tsv"), per_refog,
              ["tool", "refog", "refog_genes", "true_pairs", "false_pairs", "missed_pairs",
               "groups_spread_over", "unassigned_genes", "exact"])
    write_tsv(os.path.join(args.output, "refog_tree_comparisons.tsv"), tree_rows,
              ["tool", "refog", "tree", "refog_genes", "refog_genes_in_tree", "shared_tips",
               "rf", "max_rf", "normalized_rf"])
    write_tsv(os.path.join(args.output, "refog_tree_agreement.tsv"),
              summarize_trees(tree_rows, len(refogs)),
              ["tool", "refogs", "refogs_compared", "identical_topology",
               "median_normalized_rf", "mean_normalized_rf", "median_shared_tips"])


if __name__ == "__main__":
    main(check_args())