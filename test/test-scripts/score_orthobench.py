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
  bootstrap_ci.tsv            95% bootstrap intervals for precision, recall,
                              F-score and the median tree distance
  accuracy_bars.png           precision, recall and F-score per tool
  precision_recall.png        precision against recall, with curves of equal
                              F-score
  tree_accuracy.png           RefOGs with a comparable tree, and the median
                              distance from the RefOG trees, per tool

Scoring follows calculate_benchmarks_pairwise in Open_Orthobench's
benchmark.py: low-certainty genes are removed from each RefOG and from every
group that overlaps it, and each RefOG's pair counts are divided by its gene
count minus one, so large RefOGs do not dominate. A gene listed in more than
one group keeps its first group; benchmark.py refuses such files. benchmark.py
also refuses files with fewer than half the genes in groups, so OrthoPhy gets only this script's scores.

The RefOG trees (Supporting_Data/Data_for_RefOGs/trees_tight) are trees the
researchers inferred to decide RefOG membership, not known true trees. Trees are
compared unrooted, on certain RefOG genes only.

Error bars are 95% bootstrap intervals: the RefOGs are resampled with
replacement and every score is recomputed, so an interval shows how much a
score depends on which gene families the benchmark contains. Each tool ran
once, so the intervals do not include run-to-run variation. The figures need
matplotlib (in the treepipe environment); without it the script writes every
table and skips the figures.

Example (from the project root):
  python test/test-scripts/score_orthobench.py -i results/compare/orthobench \\
      -o results/analysis/orthobench
"""

import argparse
import glob
import os
import random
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

# Bootstrap settings for the error bars (fixed seed, so reruns give the same bars)
BOOTSTRAP_RESAMPLES = 2000
BOOTSTRAP_SEED = 1

# Tool colors, the same in every figure in the project
TOOL_COLORS = {"orthofinder": "#257de0", "broccoli": "#f47230",
               "fastoma": "#00b894", "orthophy": "#f2a600", "orthovenn3": "#8a63d2"}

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


# Function to compute 95% bootstrap intervals by resampling RefOGs with
# replacement: precision, recall and F-score from the per-RefOG pair counts
# (weighted as in score), and the median tree distance from the per-RefOG
# tree comparisons. Returns {(tool, measure): (low, high)} and table rows.
def bootstrap_ci(per_refog, tree_rows, resamples=BOOTSTRAP_RESAMPLES, seed=BOOTSTRAP_SEED):
    rng = random.Random(seed)
    lo_i, hi_i = int(0.025 * resamples), int(0.975 * resamples) - 1
    ci = {}
    counts = defaultdict(list)
    for r in per_refog:
        w = int(r["refog_genes"]) - 1
        if w > 0:
            counts[r["tool"]].append((int(r["true_pairs"]) / w, int(r["false_pairs"]) / w,
                                      int(r["missed_pairs"]) / w))
    for tool, w in counts.items():
        draws = {"precision": [], "recall": [], "f_score": []}
        for _ in range(resamples):
            tp = fp = fn = 0.0
            for _ in range(len(w)):
                a, b, c = w[rng.randrange(len(w))]
                tp, fp, fn = tp + a, fp + b, fn + c
            p = tp / (tp + fp) if tp + fp else 0.0
            rc = tp / (tp + fn) if tp + fn else 0.0
            draws["precision"].append(100 * p)
            draws["recall"].append(100 * rc)
            draws["f_score"].append(100 * 2 * p * rc / (p + rc) if p + rc else 0.0)
        for measure, vals in draws.items():
            vals.sort()
            ci[(tool, measure)] = (vals[lo_i], vals[hi_i])
    dists = defaultdict(list)
    for r in tree_rows:
        dists[r["tool"]].append(float(r["normalized_rf"]))
    for tool, d in dists.items():
        meds = sorted(statistics.median(rng.choice(d) for _ in d) for _ in range(resamples))
        ci[(tool, "median_normalized_rf")] = (meds[lo_i], meds[hi_i])
    rows = [{"tool": tool, "measure": measure, "ci95_low": round(low, 4),
             "ci95_high": round(high, 4), "resamples": resamples}
            for (tool, measure), (low, high) in sorted(ci.items(), key=lambda kv: tool_key(kv[0][0]))]
    return ci, rows


# Function to give a figure's axes the project's light styling
def style_axes(ax, grid_axis="y"):
    ax.grid(True, axis=grid_axis, color="#e6e6e6", linewidth=0.8, zorder=0)
    ax.tick_params(colors="#666666", labelsize=8, length=0)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#e6e6e6")


# Function to draw error bars from (low, high) intervals and return the top of
# each bar or interval, so value labels can sit above it
def draw_errorbars(ax, xs, vals, intervals, color):
    tops = []
    for x, v, iv in zip(xs, vals, intervals):
        if iv:
            ax.errorbar(x, v, yerr=[[v - iv[0]], [iv[1] - v]], fmt="none", ecolor=color,
                        elinewidth=1, capsize=4, zorder=3)
        tops.append(max(v, iv[1]) if iv else v)
    return tops


# Function to draw the accuracy figures: precision, recall and F-score as bars;
# precision against recall with curves of equal F-score; and how the tools'
# trees compare with the RefOG trees
def plot_accuracy(scores, tree_summary, n_refogs, outdir, ci):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("  matplotlib not installed: skipped the figures "
              "(run with the treepipe environment's Python to get them)")
        return
    text, muted = "#191919", "#666666"
    rows = sorted(scores, key=lambda r: tool_key(r["tool"]))
    tools = [r["tool"] for r in rows]
    colors = [TOOL_COLORS.get(t, "#999999") for t in tools]
    # Each tool's coverage sits under its name: it explains OrthoPhy's recall
    names = [f"{r['tool']}\n{float(r['pct_of_input']):.1f}%" for r in rows]

    # 1. Precision, recall and F-score, one panel each
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.8), dpi=200, sharey=True)
    for ax, (key, label) in zip(axes, (("precision", "Precision"), ("recall", "Recall"),
                                       ("f_score", "F-score"))):
        vals = [float(r[key]) for r in rows]
        ax.bar(range(len(tools)), vals, width=0.62, color=colors, zorder=2)
        tops = draw_errorbars(ax, range(len(tools)), vals,
                              [ci.get((t, key)) for t in tools], text)
        for x, (v, top) in enumerate(zip(vals, tops)):
            ax.text(x, top + 1.5, f"{v:.1f}", ha="center", va="bottom", fontsize=8, color=text)
        ax.set_xticks(range(len(tools)), names)
        ax.set_ylim(0, 105)
        ax.set_title(label, loc="left", fontsize=10, color=text)
        style_axes(ax)
    axes[0].set_ylabel("Percent", fontsize=8, color=muted)
    fig.suptitle(f"Accuracy on OrthoBench ({n_refogs} reference orthogroups), scored as in "
                 "benchmark.py. The percentage under each tool is the share of all genes "
                 "it placed in groups.\nError bars: 95% bootstrap intervals over RefOGs "
                 f"({BOOTSTRAP_RESAMPLES:,} resamples).", x=0.01, ha="left", fontsize=8,
                 color=muted)
    fig.tight_layout()
    path = os.path.join(outdir, "accuracy_bars.png")
    fig.savefig(path, facecolor="white")
    plt.close(fig)
    print(f"  wrote {os.path.relpath(path)}")

    # 2. Precision against recall; grey curves join points of equal F-score
    fig, ax = plt.subplots(figsize=(5.6, 5.2), dpi=200)
    for f in (20, 40, 60, 80):
        rec = [f / 2 + k * (100 - f / 2) / 200 + 0.01 for k in range(201)]
        pts = [(r, f * r / (2 * r - f)) for r in rec]
        pts = [(r, p) for r, p in pts if p <= 100]
        ax.plot([r for r, _ in pts], [p for _, p in pts], color="#cccccc",
                linewidth=1, zorder=1)
        ax.text(100 * f / (200 - f) + 1, 101, f"F = {f}", fontsize=7, color=muted,
                ha="left", va="bottom")
    for r, c in zip(rows, colors):
        x, y = float(r["recall"]), float(r["precision"])
        cx, cy = ci.get((r["tool"], "recall")), ci.get((r["tool"], "precision"))
        if cx and cy:
            ax.errorbar(x, y, xerr=[[x - cx[0]], [cx[1] - x]], yerr=[[y - cy[0]], [cy[1] - y]],
                        fmt="none", ecolor=c, elinewidth=1.2, capsize=3, zorder=2)
        ax.scatter(x, y, s=110, color=c, edgecolors="white", linewidths=1.5, zorder=3)
        # Label on the left when another point sits just to the right, and
        # past the end of the horizontal error bar either way
        crowded = any(0 < float(o["recall"]) - x < 25 and abs(float(o["precision"]) - y) < 6
                      for o in rows)
        anchor = (cx[0] if crowded else cx[1]) if cx else x
        ax.annotate(f"{r['tool']} (F {float(r['f_score']):.1f})", (anchor, y),
                    xytext=(-8 if crowded else 8, 0), textcoords="offset points",
                    ha="right" if crowded else "left", va="center", fontsize=8, color=text)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 108)
    ax.set_xlabel("Recall (%)", fontsize=8, color=muted)
    ax.set_ylabel("Precision (%)", fontsize=8, color=muted)
    ax.set_title("Precision and recall on OrthoBench", loc="left", fontsize=10,
                 color=text, pad=18)
    ax.text(0, 1.02, "Grey curves join points with equal F-score; "
            "error bars are 95% bootstrap intervals over RefOGs", transform=ax.transAxes,
            fontsize=7, color=muted)
    style_axes(ax, grid_axis="both")
    fig.tight_layout()
    path = os.path.join(outdir, "precision_recall.png")
    fig.savefig(path, facecolor="white")
    plt.close(fig)
    print(f"  wrote {os.path.relpath(path)}")

    # 3. Trees: how many RefOGs each tool's trees covered, and how far they
    # were from the RefOG trees there
    trees = sorted(tree_summary, key=lambda r: tool_key(r["tool"]))
    if not trees:
        return
    ttools = [r["tool"] for r in trees]
    tcolors = [TOOL_COLORS.get(t, "#999999") for t in ttools]
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), dpi=200)
    compared = [int(r["refogs_compared"]) for r in trees]
    axes[0].bar(range(len(ttools)), compared, width=0.62, color=tcolors, zorder=2)
    for x, v in enumerate(compared):
        axes[0].text(x, v + 1, f"{v} of {n_refogs}", ha="center", va="bottom",
                     fontsize=8, color=text)
    axes[0].set_ylim(0, n_refogs * 1.12)
    axes[0].set_title("RefOGs with a comparable tree", loc="left", fontsize=10, color=text)
    nrf = [float(r["median_normalized_rf"]) for r in trees]
    axes[1].bar(range(len(ttools)), nrf, width=0.62, color=tcolors, zorder=2)
    tops = draw_errorbars(axes[1], range(len(ttools)), nrf,
                          [ci.get((t, "median_normalized_rf")) for t in ttools], text)
    for x, (top, v, r) in enumerate(zip(tops, nrf, trees)):
        axes[1].text(x, top + max(tops) * 0.02,
                     f"{v:.3f}\n{r['identical_topology']} identical\n"
                     f"{float(r['median_shared_tips']):.0f} genes per tree",
                     ha="center", va="bottom", fontsize=8, color=text)
    axes[1].set_ylim(0, max(tops) * 1.5)
    axes[1].set_title("Median distance from the RefOG tree", loc="left",
                      fontsize=10, color=text)
    for ax in axes:
        ax.set_xticks(range(len(ttools)), ttools)
        style_axes(ax)
    fig.suptitle("Gene trees against the RefOG trees. Distance is the normalized "
                 "Robinson-Foulds distance (0 = same branching, lower is closer),\n"
                 "measured on the RefOG genes both trees hold (median per tree shown); "
                 "smaller trees have fewer branches to disagree on.\n"
                 "Error bars: 95% bootstrap intervals for the median.",
                 x=0.01, ha="left", fontsize=8, color=muted)
    fig.tight_layout()
    path = os.path.join(outdir, "tree_accuracy.png")
    fig.savefig(path, facecolor="white")
    plt.close(fig)
    print(f"  wrote {os.path.relpath(path)}")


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
    tree_summary = summarize_trees(tree_rows, len(refogs))
    write_tsv(os.path.join(args.output, "refog_tree_agreement.tsv"), tree_summary,
              ["tool", "refogs", "refogs_compared", "identical_topology",
               "median_normalized_rf", "mean_normalized_rf", "median_shared_tips"])

    # Error bars: resample the RefOGs, then draw the figures
    ci, ci_rows = bootstrap_ci(per_refog, tree_rows)
    write_tsv(os.path.join(args.output, "bootstrap_ci.tsv"), ci_rows,
              ["tool", "measure", "ci95_low", "ci95_high", "resamples"])
    plot_accuracy(scores, tree_summary, len(refogs), args.output, ci)


if __name__ == "__main__":
    main(check_args())