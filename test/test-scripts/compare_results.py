#!/usr/bin/env python3
"""
Compare the tools' results written by run_benchmark.py.

Reads every run folder under --input (groups.tsv,
pairwise_orthologs.tsv, gene_trees/, timing.tsv and run_info.json) and writes:

  summary_by_tool.tsv          per run and tool: groups, genes assigned, group
                               sizes, single-copy groups
  group_agreement.tsv          per run and tool pair: adjusted Rand index,
                               Jaccard of co-grouped gene pairs, identical
                               groups, groups one tool splits that the other keeps
  ortholog_pair_agreement.tsv  per run and tool pair: shared pairwise orthologs
  tree_comparisons.tsv         each gene tree against the other tool's tree with
                               the most shared tips; Robinson-Foulds distance
                               after pruning both to those tips
  tree_agreement.tsv           tree_comparisons summarized per run and tool pair,
                               overall and for trees sharing 10 or more tips
  timing_all.tsv               every run's timing with its proteome count
  runtime_memory.png           wall time and peak memory against proteome count,
                               for the scaling runs only (--scaling-prefix);
                               replicates plot as their mean with a min-max bar
                               (written only if matplotlib is installed)
  replicate_runs.tsv           for runs repeated on the same input (names that
                               differ only by _rep2, _rep3, ...): each tool's
                               mean, standard deviation, coefficient of
                               variation and range of wall time and peak
                               memory, and whether every run grouped the same
                               genes the same way
  replicates_<run>.png         each repeated run's time and memory as a
                               percentage difference from the tool's mean

Group agreement uses only genes that both tools placed in a group, so it
only measures how the tools divide genes they share, not how many they assign
(summary_by_tool.tsv reports that). Trees are compared unrooted. A tree is
compared only when it shares at least 4 tips with its match, the minimum for a
tree to have a split. Shared tips are limited to genes both tools placed in a
group.

Example (from the project root):
  python test/test-scripts/compare_results.py -i results/compare -o results/analysis
"""

import argparse
import csv
import glob
import json
import os
import re
import statistics
import sys
from collections import Counter, defaultdict
from itertools import combinations

# Scripts live in test/test-scripts/; config.py lives in config/, two levels up.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
import config  # noqa: E402

# Fixed tool order: sets table row order and each tool's color in the figure
TOOL_ORDER = ["orthofinder", "broccoli", "fastoma", "orthophy", "orthovenn3"]
MIN_SHARED_TIPS = 4
# A 4-tip tree has a single internal split, so tools agree on most of them by
# default; comparisons with at least this many shared tips are also reported
LARGE_TREE_TIPS = 10


# Function to sort tool names in a set order
def tool_key(tool):
    return (TOOL_ORDER.index(tool) if tool in TOOL_ORDER else len(TOOL_ORDER), tool)


# Function to read a tab-separated file with a header into a list of dicts
def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# Function to write a list of dicts as a tab-separated file
def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"  wrote {os.path.relpath(path)} ({len(rows)} rows)")


# Function to find every run folder (any folder holding a groups.tsv)
def find_runs(root):
    return sorted(os.path.dirname(p) for p in
                  glob.glob(os.path.join(root, "**", "groups.tsv"), recursive=True))


# Function to count the input proteomes and genes of a run from run_info.json
def run_size(run):
    info_path = os.path.join(run, "run_info.json")
    if not os.path.isfile(info_path):
        return None, None
    info = json.load(open(info_path))
    n_species = len(info.get("input_sha256", {}))
    n_genes = 0
    folder = os.path.join(config.PROJECT_ROOT, info.get("input", ""))
    for f in glob.glob(os.path.join(folder, "*" + config.SHARED_EXT)):
        with open(f) as fh:
            n_genes += sum(1 for line in fh if line.startswith(">"))
    return n_species, n_genes or None


# Function to read groups.tsv into {tool: {gene: group}}. A gene listed in more
# than one group keeps its first group; the number of such genes is returned.
def read_groups(path):
    assign, multi = defaultdict(dict), Counter()
    for row in read_tsv(path):
        tool, gene = row["tool"], row["gene_id"]
        if gene in assign[tool]:
            multi[tool] += 1
        else:
            assign[tool][gene] = row["group_id"]
    return assign, multi


# Function to describe one tool's grouping
def summarize(tool, gene_to_group, multi, n_species, n_genes):
    groups = defaultdict(list)
    for gene, group in gene_to_group.items():
        groups[group].append(gene)
    sizes = sorted(len(g) for g in groups.values())
    # Single-copy: every input species present, each exactly once
    single_copy = 0
    for genes in groups.values():
        per_species = Counter(g.split("|")[0] for g in genes)
        if n_species and len(per_species) == n_species and max(per_species.values()) == 1:
            single_copy += 1
    assigned = len(gene_to_group)
    return {
        "tool": tool,
        "groups": len(groups),
        "genes_assigned": assigned,
        "pct_assigned": round(100 * assigned / n_genes, 1) if n_genes else "",
        "genes_in_two_or_more_groups": multi,
        "median_group_size": float(statistics.median(sizes)) if sizes else "",
        "largest_group": sizes[-1] if sizes else "",
        "single_copy_groups": single_copy,
    }


# Function to count unordered pairs
def pairs_of(n):
    return n * (n - 1) // 2


# Function to compare two groupings on the genes
def group_agreement(a, b):
    shared = a.keys() & b.keys()
    n = len(shared)
    row = {"shared_genes": n}
    if n < 2:
        return row
    cells = Counter((a[g], b[g]) for g in shared)
    rows_a = Counter(a[g] for g in shared)
    cols_b = Counter(b[g] for g in shared)

    # Adjusted Rand index
    index = sum(pairs_of(c) for c in cells.values())
    sum_a = sum(pairs_of(c) for c in rows_a.values())
    sum_b = sum(pairs_of(c) for c in cols_b.values())
    expected = sum_a * sum_b / pairs_of(n)
    top = (sum_a + sum_b) / 2
    row["adjusted_rand_index"] = round((index - expected) / (top - expected), 4) \
        if top != expected else 1.0
    # Of all gene pairs either tool groups together, the share both group together
    union = sum_a + sum_b - index
    row["co_grouped_pair_jaccard"] = round(index / union, 4) if union else 1.0

    # Identical groups, and groups one tool splits across several of the other's
    a_to_b, b_to_a = defaultdict(set), defaultdict(set)
    for ga, gb in cells:
        a_to_b[ga].add(gb)
        b_to_a[gb].add(ga)
    row["identical_groups"] = sum(1 for ga, gbs in a_to_b.items()
                                  if len(gbs) == 1 and b_to_a[next(iter(gbs))] == {ga})
    row["a_groups_split_by_b"] = sum(1 for gbs in a_to_b.values() if len(gbs) > 1)
    row["b_groups_split_by_a"] = sum(1 for gas in b_to_a.values() if len(gas) > 1)
    return row


# Function to read pairwise_orthologs.tsv into {tool: set of (gene_a, gene_b)}
def read_pairs(path):
    pairs = defaultdict(set)
    if os.path.isfile(path):
        for row in read_tsv(path):
            pairs[row["tool"]].add((row["gene_a"], row["gene_b"]))
    return pairs


# Function to parse a Newick string into nested lists: a leaf is its label
# (str), an internal node is the list of its children. Branch lengths, support
# values and internal node names are dropped.
def parse_newick(text):
    stack, prev = [[]], None
    for tok in re.findall(r"'[^']*'|[(),;]|[^(),;]+", text):
        tok = tok.strip()
        if not tok:
            continue
        if tok == "(":
            child = []
            stack[-1].append(child)
            stack.append(child)
        elif tok == ")":
            stack.pop()
        elif tok not in (",", ";") and prev in ("(", ","):
            # A label straight after "(" or "," is a leaf; anything after ")" is
            # an internal name or support value, and ":x" alone is a length
            stack[-1].append(tok.strip("'") if tok.startswith("'") else tok.split(":")[0])
        prev = tok
    top = stack[0]
    return top[0] if len(top) == 1 else top


# Function to list the leaf set below every internal node, without recursion
# (gene trees can be deeper than Python's recursion limit)
def clades(tree):
    below, order, stack = {}, [], [tree]
    while stack:
        node = stack.pop()
        if isinstance(node, list):
            order.append(node)
            stack.extend(node)
    for node in reversed(order):
        leaves = set()
        for child in node:
            leaves |= {child} if isinstance(child, str) else below[id(child)]
        below[id(node)] = leaves
    return [below[id(node)] for node in order]


# Function to list a tree's splits after pruning it to the tips in `keep`.
def splits(tree_clades, keep):
    ref = min(keep)
    out = set()
    for leaves in tree_clades:
        side = leaves & keep
        if 2 <= len(side) <= len(keep) - 2:
            out.add(frozenset(keep - side if ref in side else side))
    return out


# Function to load every Newick tree a tool wrote for one run
def read_trees(run, tool):
    trees = {}
    for path in sorted(glob.glob(os.path.join(run, "gene_trees", tool, "*.nwk"))):
        try:
            tree = parse_newick(open(path).read())
        except IndexError:
            continue                          # unbalanced parentheses
        tree_clades = clades(tree) if isinstance(tree, list) else []
        tips = set().union(*tree_clades) if tree_clades else set()
        if tips:
            trees[os.path.splitext(os.path.basename(path))[0]] = (tree_clades, tips)
    return trees


# Function to compare each of tool A's trees with tool B's best-overlapping tree.
# Only genes both tools placed in a group count as shared tips: OrthoPhy builds
# trees before removing paralogs, so its trees hold genes its groups exclude.
def compare_trees(run_name, tool_a, trees_a, tool_b, trees_b, grouped):
    tip_index = defaultdict(list)
    for name, (_, tips) in trees_b.items():
        for tip in tips:
            tip_index[tip].append(name)
    rows = []
    for name_a, (clades_a, tips_a) in trees_a.items():
        overlap = Counter(n for tip in tips_a for n in tip_index.get(tip, ()))
        if not overlap:
            continue
        name_b, n_shared = overlap.most_common(1)[0]
        if n_shared < MIN_SHARED_TIPS:
            continue
        clades_b, tips_b = trees_b[name_b]
        keep = tips_a & tips_b & grouped
        if len(keep) < MIN_SHARED_TIPS:
            continue
        rf = len(splits(clades_a, keep) ^ splits(clades_b, keep))
        max_rf = 2 * (len(keep) - 3)
        rows.append({"run": run_name, "tool_a": tool_a, "tree_a": name_a,
                     "tool_b": tool_b, "tree_b": name_b,
                     "tips_a": len(tips_a), "tips_b": len(tips_b),
                     "shared_tips": len(keep), "rf": rf, "max_rf": max_rf,
                     "normalized_rf": round(rf / max_rf, 4)})
    return rows


# Function to summarize tree comparisons per run and directed tool pair
def summarize_trees(comparisons, tree_counts):
    grouped = defaultdict(list)
    for row in comparisons:
        grouped[(row["run"], row["tool_a"], row["tool_b"])].append(row)
    out = []
    for (run, a, b), rows in sorted(grouped.items()):
        nrf = [r["normalized_rf"] for r in rows]
        large = [r for r in rows if r["shared_tips"] >= LARGE_TREE_TIPS]
        large_nrf = [r["normalized_rf"] for r in large]
        out.append({"run": run, "tool_a": a, "tool_b": b,
                    "trees_a": tree_counts[(run, a)],
                    "trees_compared": len(rows),
                    "identical_topology": sum(1 for r in rows if r["rf"] == 0),
                    "median_normalized_rf": round(statistics.median(nrf), 4),
                    "mean_normalized_rf": round(statistics.mean(nrf), 4),
                    "median_shared_tips": statistics.median(r["shared_tips"] for r in rows),
                    "compared_10plus_tips": len(large),
                    "identical_10plus_tips": sum(1 for r in large if r["rf"] == 0),
                    "median_normalized_rf_10plus_tips":
                        round(statistics.median(large_nrf), 4) if large else "",
                    "mean_normalized_rf_10plus_tips":
                        round(statistics.mean(large_nrf), 4) if large else ""})
    return out


# Function to plot wall time and peak memory against proteome count, one line
# per tool. Two panels, never two y-scales on one axis. Only runs whose folder
# name starts with `prefix` are plotted, so other datasets stay off the curve.
def plot_timing(timing, path, prefix):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("  matplotlib not installed: skipped runtime_memory.png "
              "(run with the treepipe environment's Python to get it)")
        return
    colors = ["#257de0", "#f47230", "#00b894", "#f2a600"]
    markers = ["o", "s", "^", "D"]
    text, muted, grid = "#191919", "#666666", "#e6e6e6"

    ok = [r for r in timing if str(r.get("exit_code")) == "0" and r.get("n_proteomes")
          and os.path.basename(r["run"]).startswith(prefix)]
    tools = sorted({r["tool"] for r in ok}, key=tool_key)

    panels = [("wall_s", 1 / 60, "Wall time (minutes, log scale)", True),
              ("max_rss_mb", 1 / 1024, "Peak memory (GB)", False)]

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), dpi=200)
    for ax, (field, scale, label, log) in zip(axes, panels):
        ends = []
        for i, tool in enumerate(tools):
            # Replicates of one input size: plot their mean, with a vertical
            # bar from the fastest to the slowest replicate
            by_n = defaultdict(list)
            for r in ok:
                if r["tool"] == tool:
                    by_n[int(r["n_proteomes"])].append(float(r[field]) * scale)
            xs = sorted(by_n)
            ys = [statistics.mean(by_n[x]) for x in xs]
            slot = TOOL_ORDER.index(tool) if tool in TOOL_ORDER else i
            for x in xs:
                if len(by_n[x]) > 1:
                    ax.vlines(x, min(by_n[x]), max(by_n[x]), color=colors[slot % len(colors)],
                              linewidth=1.5, zorder=2)
            ax.plot(xs, ys, color=colors[slot % len(colors)], linewidth=2,
                    marker=markers[slot % len(markers)], markersize=7,
                    markeredgecolor="white", markeredgewidth=1.5, label=tool, zorder=3)
            ends.append((tool, xs[-1], ys[-1]))
        if log:
            ax.set_yscale("log")
        ax.margins(x=0.15)
        ax.autoscale_view()
        gap = 11 * fig.dpi / 72                    # minimum spacing, in pixels
        placed = sorted((ax.transData.transform((x, y))[1], tool) for tool, x, y in ends)
        for k in range(1, len(placed)):
            if placed[k][0] - placed[k - 1][0] < gap:
                placed[k] = (placed[k - 1][0] + gap, placed[k][1])
        target = dict((tool, y_px) for y_px, tool in placed)
        for tool, x, y in ends:
            shift = (target[tool] - ax.transData.transform((x, y))[1]) * 72 / fig.dpi
            ax.annotate(tool, (x, y), xytext=(7, shift), textcoords="offset points",
                        va="center", fontsize=8, color=text)
        ax.set_xlabel("Proteomes in input", color=muted)
        ax.set_title(label, loc="left", fontsize=10, color=text)
        ax.grid(True, color=grid, linewidth=0.8, zorder=0)
        ax.tick_params(colors=muted, labelsize=8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(grid)
    legend = axes[0].legend(frameon=False, fontsize=8, labelcolor=text, loc="best")
    for handle in legend.legend_handles:
        handle.set_markeredgewidth(0)              # solid sample lines in the legend
    fig.tight_layout()
    fig.savefig(path, facecolor="white")
    print(f"  wrote {os.path.relpath(path)}")


# Function to find sets of repeated runs: runs whose names differ only by a
# _repN suffix, such as qfo2020_n6, qfo2020_n6_rep2 and qfo2020_n6_rep3
def replicate_sets(names):
    sets = defaultdict(list)
    for name in names:
        sets[re.sub(r"_rep\d+$", "", name)].append(name)
    # Sorted names put the first run before _rep2 and _rep3
    return {base: sorted(runs) for base, runs in sets.items() if len(runs) > 1}


# Function to summarize each tool's time and memory over a set of repeated
# runs, and check whether every run gave the same groups: the same genes
# grouped, divided the same way (adjusted Rand index 1 between every pair)
def replicate_summary(timing, sets, root):
    rows = []
    for base, runs in sets.items():
        groups = {run: read_groups(os.path.join(root, run, "groups.tsv"))[0] for run in runs}
        for tool in sorted({r["tool"] for r in timing if r["run"] in runs}, key=tool_key):
            recs = [r for r in timing if r["run"] in runs and r["tool"] == tool
                    and str(r["exit_code"]) == "0"]
            if len(recs) < 2:
                continue
            row = {"run": base, "tool": tool, "runs": len(recs)}
            for field, scale, key in (("wall_s", 1 / 60, "wall_min"),
                                      ("max_rss_mb", 1 / 1024, "peak_gb")):
                vals = [float(r[field]) * scale for r in recs]
                mean, sd = statistics.mean(vals), statistics.stdev(vals)
                row.update({f"{key}_mean": round(mean, 3), f"{key}_sd": round(sd, 3),
                            f"{key}_cv_pct": round(100 * sd / mean, 2) if mean else "",
                            f"{key}_min": round(min(vals), 3), f"{key}_max": round(max(vals), 3)})
            assigned = [groups[r["run"]].get(tool, {}) for r in recs]
            aris = [group_agreement(a, b).get("adjusted_rand_index")
                    for a, b in combinations(assigned, 2)]
            row["same_genes_grouped"] = all(a.keys() == assigned[0].keys() for a in assigned)
            row["min_ari_between_runs"] = min(aris) if None not in aris else ""
            rows.append(row)
    return rows


# Function to plot each repeated run's time and memory as a percentage
# difference from its tool's mean 
def plot_replicates(rows, timing, sets, outdir):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("  matplotlib not installed: skipped replicates figure "
              "(run with the treepipe environment's Python to get it)")
        return
    colors = ["#257de0", "#f47230", "#00b894", "#f2a600"]
    text, muted, grid = "#191919", "#666666", "#e6e6e6"
    for base, runs in sets.items():
        summary = {r["tool"]: r for r in rows if r["run"] == base}
        tools = sorted(summary, key=tool_key)
        if not tools:
            continue
        panels = [("wall_s", 1 / 60, "wall_min", "Wall time", "{:.0f} min"),
                  ("max_rss_mb", 1 / 1024, "peak_gb", "Peak memory", "{:.1f} GB")]
        fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), dpi=200)
        for ax, (field, scale, key, label, unit) in zip(axes, panels):
            devs = []
            for i, tool in enumerate(tools):
                slot = TOOL_ORDER.index(tool) if tool in TOOL_ORDER else i
                mean = summary[tool][f"{key}_mean"]
                for k, run in enumerate(runs):
                    rec = [r for r in timing if r["run"] == run and r["tool"] == tool
                           and str(r["exit_code"]) == "0"]
                    if not rec or not mean:
                        continue
                    dev = 100 * (float(rec[0][field]) * scale - mean) / mean
                    devs.append(abs(dev))
                    # Runs side by side within each tool's column, in run order
                    ax.scatter(i + (k - (len(runs) - 1) / 2) * 0.16, dev, s=55,
                               color=colors[slot % len(colors)], edgecolors="white",
                               linewidths=1.5, zorder=3)
                ax.annotate(f"CV {summary[tool][f'{key}_cv_pct']}%", (i, 1), xycoords=("data", "axes fraction"),
                            ha="center", va="bottom", fontsize=7.5, color=muted)
            ax.axhline(0, color=muted, linewidth=1, zorder=1)
            span = max(max(devs, default=0) * 1.3, 1.0)       # at least +/-1%
            ax.set_ylim(-span, span)
            ax.set_xlim(-0.6, len(tools) - 0.4)
            ax.set_xticks(range(len(tools)),
                          [f"{t}\n{unit.format(summary[t][f'{key}_mean'])}" for t in tools])
            ax.set_ylabel("Difference from the tool's mean (%)", fontsize=8, color=muted)
            ax.set_title(label, loc="left", fontsize=10, color=text, pad=16)
            ax.grid(True, axis="y", color=grid, linewidth=0.8, zorder=0)
            ax.tick_params(colors=muted, labelsize=8, length=0)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            for side in ("left", "bottom"):
                ax.spines[side].set_color(grid)
        fig.suptitle(f"{len(runs)} runs of {base}: each dot is one run, in run order; "
                     "CV = standard deviation / mean", x=0.01, ha="left",
                     fontsize=8, color=muted)
        fig.tight_layout()
        path = os.path.join(outdir, f"replicates_{base}.png")
        fig.savefig(path, facecolor="white")
        plt.close(fig)
        print(f"  wrote {os.path.relpath(path)}")


# Function to validate command line arguments
def check_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-i", "--input", required=True,
                        help="folder of run_benchmark.py outputs, e.g. results/compare")
    parser.add_argument("-o", "--output", required=True,
                        help="folder for comparison tables and figure")
    parser.add_argument("--only", default="",
                        help="compare only runs whose folder name starts with this")
    parser.add_argument("--scaling-prefix", default="qfo2020_n",
                        help="plot only runs whose folder name starts with this "
                             "(default: qfo2020_n, the QfO subsets)")
    args = parser.parse_args()
    if not os.path.isdir(args.input):
        parser.error(f"input folder not found: {args.input}")
    return args


# Function to compare every run's results and write the tables and figure
def main(args):
    runs = find_runs(args.input)
    runs = [r for r in runs if os.path.relpath(r, args.input).startswith(args.only)]
    if not runs:
        sys.exit(f"no run folders (groups.tsv) under {args.input}")
    runs.sort(key=lambda r: (run_size(r)[0] or 0, r))
    os.makedirs(args.output, exist_ok=True)

    summary, agreement, pair_agreement, comparisons, timing = [], [], [], [], []
    tree_counts = {}
    for run in runs:
        name = os.path.relpath(run, args.input)
        if name == ".":        # --input is a single run folder
            name = os.path.basename(os.path.normpath(run))
        n_species, n_genes = run_size(run)
        print(f"{name}: {n_species} proteomes, {n_genes} genes")

        assign, multi = read_groups(os.path.join(run, "groups.tsv"))
        tools = sorted(assign, key=tool_key)
        for tool in tools:
            summary.append({"run": name, "proteomes": n_species, "input_genes": n_genes,
                            **summarize(tool, assign[tool], multi[tool], n_species, n_genes)})
        for a, b in combinations(tools, 2):
            agreement.append({"run": name, "tool_a": a, "tool_b": b,
                              **group_agreement(assign[a], assign[b])})

        pairs = read_pairs(os.path.join(run, "pairwise_orthologs.tsv"))
        for a, b in combinations(sorted(pairs, key=tool_key), 2):
            both = len(pairs[a] & pairs[b])
            union = len(pairs[a] | pairs[b])
            pair_agreement.append({"run": name, "tool_a": a, "tool_b": b,
                                   "pairs_a": len(pairs[a]), "pairs_b": len(pairs[b]),
                                   "shared": both,
                                   "jaccard": round(both / union, 4) if union else ""})

        trees = {t: read_trees(run, t) for t in tools}
        trees = {t: tr for t, tr in trees.items() if tr}
        for t, tr in trees.items():
            tree_counts[(name, t)] = len(tr)
        for a in trees:
            for b in trees:
                if a != b:
                    grouped = assign[a].keys() & assign[b].keys()
                    comparisons += compare_trees(name, a, trees[a], b, trees[b], grouped)

        timing_path = os.path.join(run, "timing.tsv")
        if os.path.isfile(timing_path):
            for row in read_tsv(timing_path):
                timing.append({"run": name, "n_proteomes": n_species, **row})

    print("\nWriting:")
    write_tsv(os.path.join(args.output, "summary_by_tool.tsv"), summary,
              ["run", "proteomes", "input_genes", "tool", "groups", "genes_assigned",
               "pct_assigned", "genes_in_two_or_more_groups", "median_group_size",
               "largest_group", "single_copy_groups"])
    write_tsv(os.path.join(args.output, "group_agreement.tsv"), agreement,
              ["run", "tool_a", "tool_b", "shared_genes", "adjusted_rand_index",
               "co_grouped_pair_jaccard", "identical_groups",
               "a_groups_split_by_b", "b_groups_split_by_a"])
    write_tsv(os.path.join(args.output, "ortholog_pair_agreement.tsv"), pair_agreement,
              ["run", "tool_a", "tool_b", "pairs_a", "pairs_b", "shared", "jaccard"])
    write_tsv(os.path.join(args.output, "tree_comparisons.tsv"), comparisons,
              ["run", "tool_a", "tree_a", "tool_b", "tree_b", "tips_a", "tips_b",
               "shared_tips", "rf", "max_rf", "normalized_rf"])
    write_tsv(os.path.join(args.output, "tree_agreement.tsv"),
              summarize_trees(comparisons, tree_counts),
              ["run", "tool_a", "tool_b", "trees_a", "trees_compared",
               "identical_topology", "median_normalized_rf", "mean_normalized_rf",
               "median_shared_tips", "compared_10plus_tips", "identical_10plus_tips",
               "median_normalized_rf_10plus_tips", "mean_normalized_rf_10plus_tips"])
    write_tsv(os.path.join(args.output, "timing_all.tsv"), timing,
              ["run", "n_proteomes", "tool", "exit_code", "wall_s", "user_s", "sys_s",
               "max_rss_mb", "threads", "input_identical"])
    plot_timing(timing, os.path.join(args.output, "runtime_memory.png"), args.scaling_prefix)

    # Runs repeated on the same input: how much time and memory vary, and
    # whether the groups change
    sets = replicate_sets({r["run"] for r in timing})
    if sets:
        reps = replicate_summary(timing, sets, args.input)
        write_tsv(os.path.join(args.output, "replicate_runs.tsv"), reps,
                  ["run", "tool", "runs", "wall_min_mean", "wall_min_sd", "wall_min_cv_pct",
                   "wall_min_min", "wall_min_max", "peak_gb_mean", "peak_gb_sd",
                   "peak_gb_cv_pct", "peak_gb_min", "peak_gb_max",
                   "same_genes_grouped", "min_ari_between_runs"])
        plot_replicates(reps, timing, sets, args.output)


if __name__ == "__main__":
    main(check_args())