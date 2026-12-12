# BenchMarking 
Orthologs are a type of homolog which occur due to speciation, resulting in conserved sequences and function. As a result, orthologs are frequently used in comparative genomics, and gene annotation, and determining species phylogeny. The use of orthologs in bioinformatics has resulted in the development of numerous tools. In particular, recent influx of whole genome sequencing has resulted in a greater need for fast, and accurate ortholog tools. Here we present benchmarking of four recently made, or updated tools: OrthoFinder V3, Broccoli V2, FastOMA and OrthoPhy. 

This guide walks through the whole benchmark, from installing the software to the final tables,
assuming no coding experience. Every command is written so you can copy it, paste it into a
terminal, and press Enter.

## Contents
1. [What the benchmark does](#what-the-benchmark-does)
2. [What you need](#what-you-need)
3. [Terminal basics](#terminal-basics)
4. [Part 1: Install the software](#part-1-install-the-software)
5. [Part 2: Start every work session](#part-2-start-every-work-session)
6. [Part 3: Prepare a QfO dataset](#part-3-prepare-a-qfo-dataset)
7. [Part 4: Prepare the OrthoBench dataset](#part-4-prepare-the-orthobench-dataset)
8. [Part 5: Run the tools](#part-5-run-the-tools)
9. [Part 6: Check the run](#part-6-check-the-run)
10. [Part 7: Compare the tools](#part-7-compare-the-tools)
11. [Part 8: Score accuracy (OrthoBench only)](#part-8-score-accuracy-orthobench-only)
12. [Part 9: Optional extras](#part-9-optional-extras)
13. [Where everything is saved](#where-everything-is-saved)
14. [Settings](#settings)
15. [Troubleshooting](#troubleshooting)
16. [Tool links](#tool-links)
## What the benchmark does
Every tool receives exactly the same protein files. A script runs the tools one after another,
records how long each one takes and how much memory it uses, and converts each tool's results
into one shared format. Further scripts then measure how closely the tools agree with each other
and, for OrthoBench, how closely each tool matches a reference answer.
There are two kinds of included dataset.
| Dataset | What it is | What it measures |
|---|---|---|
| QfO 2020 and QfO 2022 | Reference proteomes from the Quest for Orthologs consortium, 78
species each, stored in `TestData/`. | Run time, memory, and agreement between tools as the
number of species grows |
| OrthoBench | 12 animal proteomes (251,378 proteins) with 70 reference orthogroups.
Downloaded in Part 4. | Accuracy: how closely each tool's groups and gene trees match the
reference |
The tools:
| Tool | Version we used | Extra input it needs |
|---|---|---|
| OrthoFinder | 3.1.2 | none |
| Broccoli | 2.0.1 | none |
| FastOMA | GitHub | a species tree and the OMAmer LUCA database |
| OrthoPhy | GitHub | a table assigning each species to a group (a taxonomy) |
The scripts create species trees and taxonomy tables for you.

## What you need
- A Linux computer or server. The scripts keep long runs going in the background with
`systemd`, which most Linux systems have. Part 5 has an alternative for systems without it.
- At least 8 processor cores and 32 GB of memory. Every run uses 8 threads, and the largest
memory use we saw was 22.7 GB (OrthoFinder on OrthoBench).
- At least 50 GB of free disk space. The project folder is about 4 GB, the FastOMA database is
about 9 GB, and each run writes several more.
- An internet connection, for downloads and for looking up species names at NCBI.
- An email address. NCBI asks for one when scripts look up data.
- Time. Installation takes about 1 to 2 hours, most of it the database download. Run times are in
Part 5.

## Part 1: Installing Software 
Part one only needs to be run once. 

# Installation
To ensure that our results are replicable, instructions on how to install each tool are given below. 

### 1.1 Installing Conda
Conda installs software into separate "environments", so tools that need different versions of the
same thing don't interfere with each other. First check whether you already have it:
```bash
conda --version
```
If that prints a version number (for example `conda 25.5.1`), skip to step 1.2. If it prints
`command not found`, install Miniconda:
```bash
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh
```
The installer shows a license. Press Enter to scroll through it, type `yes` to accept, press Enter to
accept the suggested install location, and type `yes` when it asks whether to initialize conda.
Then **close the terminal and open a new one**. The prompt should now start with `(base)`.

### 1.2 Istalling mamba (optional)

Mamba creates environments faster than conda. Install it into the base environment:
```bash
conda install -n base -c conda-forge mamba
```
If this fails, skip it and type `conda` wherever step 1.4 says `mamba`.

### 1.3 Download this repo
```bash
cd ~
git clone https://github.com/SiennaD0304/BenchMarking.git
cd BenchMarking
```
The download is about 4 GB because it includes the QfO proteomes, so it can take several
minutes. Every command from here on must be run from inside the `BenchMarking` folder.
Check with:
```bash
pwd
```
The output should end in `/BenchMarking`.

### 1.4 Creating the five environments 
The environments are needed to run each of the ortholog tools due to the large amount of dependancies associated with each tool. These environments are all created using .yml files. The trees environment allows for the visualization of the gene trees outputted by each tool. 

Each file in `environments/` lists the software for one environment. These commands read those
files and install everything in them. Each one can take 5 to 20 minutes.

```bash
# creating conda environments
mamba env create -f environments/orthofinder_environment.yml
mamba env create -f environments/fastoma_environment.yml
mamba env create -f environments/broccoli_environment.yml
mamba env create -f environments/orthophy_environment.yml
mamba env create -f environments/trees_environment.yml
```
List your environments: 

```bash
conda env list
```
You should see these five names:
| File | Environment name | What it holds |
|---|---|---|
| `orthofinder_environment.yml` | `of3` | OrthoFinder and the programs it calls |
| `broccoli_environment.yml` | `broccoli` | Broccoli |
| `fastoma_environment.yml` | `fastoma` | FastOMA, Nextflow, Java, and OMAmer |
| `orthophy_environment.yml` | `orthophy` | everything OrthoPhy calls (OrthoPhy itself is
downloaded in step 1.5) |
| `trees_environment.yml` | `treepipe` | Python and plotting libraries for this project's own scripts
|

### 1.5 Downloading OrthoPhy 

Installing databases and dependancies:
OrthoFinder, Broccoli and FastOMA are all available through bioconda. However Orthophy is not and therefore their Github must be installed directly. 

```bash
mkdir -p tools
git clone https://github.com/tmakwtnb/OrthoPhy.git tools/OrthoPhy 
```
### 1.6 Download the FastOMA database

The tool FastOMA requires the OMAmer LUCA database to produce ortholog groups. The file is about 9 GB, too large for GitHub, so download it yourself. The command saves it under the name the scripts
expect, `data/omamerdb.h5`:

```bash
mkdir -p data
wget -c -O data/omamerdb.h5 https://omabrowser.org/All/LUCA.h5
```
This takes about an hour. Keep the terminal open until the prompt comes back. If the download is interrupted, run the same command again; `-c` makes it continue where it stopped.

### 1.7 Check that each tool starts
To verify that each tool was correctly installed and conda environments are functioning correctly 

```
conda run -n of3 orthofinder -h | head -5
conda run -n broccoli broccoli --help | head -5
conda run -n fastoma nextflow -version
conda run -n fastoma omamer --help | head -3
conda run -n orthophy python tools/OrthoPhy/OrthoPhy.py --help | head -10
conda run -n treepipe iqtree --version
```
Each line should print a few lines of help text or a version number.  If one prints `command not found` or an error, recreate that environment (step 1.4).

### 1.8 Test the tools on a small set (optional)
To verify if the tools run on test data and ensure that all dependancies were installed correctly, run python scripts test_tools.py This runs every tool on a few known protein families, which confirms the installation works
before you start runs that take hours.

```bash
# runs every tool and reports PASS or FAIL for each check
python test/test-scripts/test_tools.py -i TestData/install_check -o results/test-data
# if one tool fails, you can test it alone:
python test/test-scripts/test_tools.py -i TestData/install_check -o results/test-data -t fastoma
```
All tools should pass every check.
## Part 2: Start every work session
Do this every time you open a new terminal for this project.
```bash
cd ~/BenchMarking
conda activate treepipe
```
The prompt should now start with `(treepipe)`. This environment has the Python libraries the
project's scripts use to draw figures. The scripts start each tool's own environment by themselves,
so you never need to activate `of3`, `broccoli`, `fastoma`, or `orthophy`.
### Keep runs going after you log out

Do this once, so background runs continue after you disconnect.
```bash
loginctl enable-linger $USER
loginctl show-user $USER --property=Linger
```
The second command should print `Linger=yes`. If the first one says access is denied, ask the
server's administrator to run it for you.

## Part 3: Set up a QfO run
Skip to Part 4 if you are only running OrthoBench.
The QfO proteomes, species trees, and taxonomy tables are already in `data/`. Repeat this part
for each release and size you run.

### 3.1 Choose the release and size
Set `DATASET` to `qfo2020` or `qfo2022`, and set `N` to 6, 12, or 18. Then paste the block into
your terminal.
```bash
DATASET=qfo2020
N=6
RUN=${DATASET}_n${N}
TREE=data/${DATASET}_species_tree.nw
TAX=data/${DATASET}_taxonomy.tsv
echo $RUN
```
The last line prints the run's name, for example `qfo2020_n6`.

### 3.2 Make the subset
The species for each size are listed in `TestData/subsets/`, so a given size uses the same species
in both releases.
```bash
mkdir -p data/qfo2020_n6
while read -r f; do
if [ -e "data/qfo2020/$f" ]; then
ln -sfn "data/qfo2020/$f" "data/qfo2020_n6/$f"
else
echo "missing from qfo2020: $f"
fi
done < TestData/subsets/qfo_n6.txt
ls data/qfo2020_n6 | wc -l
```
The last line should print the size you chose. If a line says `missing`, that species isn't in this
release under the same file name.

## Part 4: Prepare OrthoBench
Skip this part if you are only running a QfO dataset.

### 4.1 Download and prepare the data
```bash
git clone --depth 1 https://github.com/davidemms/Open_Orthobench.git tools/Open_Orthobench
python test/test-scripts/get_orthobench_data.py -i tools/Open_Orthobench -o data/
orthobench_raw
python test/test-scripts/prep_inputs.py -i data/orthobench_raw -o data/orthobench --min-length 1
```
The first command downloads OrthoBench data: 12 proteomes, 70 reference orthogroups, the
curators' trees, and OrthoBench's scoring script. The second links each proteome into `data/
orthobench_raw` and writes the species tree for FastOMA and the taxonomy for OrthoPhy. It
should report 251378 proteins in total. The third rewrites the protein files into one format all four
tools accept, naming each protein `species|accession` and removing stop codon symbols. With `--
min-length 1`, it keeps every protein, because OrthoBench's scoring counts all of them. It should
end with `12 species written to data/orthobench`.

### 4.2 Set the run names
```bash
RUN=orthobench
TREE=data/orthobench_species_tree.nwk
TAX=data/orthobench_taxonomy.tsv
echo $RUN
```
## Part 5: Run the tools

### 5.1 Start the run
Check that the run names are set. This prints three lines, and none should be empty:
```bash
echo $RUN; echo $TREE; echo $TAX
```
If a line is empty, go back to step 3.1 or 4.2. Then start the run:
```bash
python test/test-scripts/run_benchmark.py -i data/$RUN -o results/compare/$RUN --species-tree
$TREE --taxonomy $TAX
```
The script runs OrthoFinder, Broccoli, FastOMA, and OrthoPhy one after another on the protein
files in `data/$RUN`. It records each tool's run time and memory, then copies the results worth
comparing to `results/compare/$RUN`. FastOMA uses the species tree, and OrthoPhy uses the
taxonomy.
The run takes hours, and it stops if the terminal closes.
How long it takes on our server, with 8 threads:
| Run | Proteins | Time |
|---|---|---|
| QfO 2020, 6 species | 51,942 | about 1.5 hours |
| QfO 2020, 12 species | about 75,000 | about 2 to 4 hours |
| QfO 2020, 18 species | about 116,000 | about 6 to 8 hours |
| OrthoBench | 251,378 | about 18.5 hours (OrthoFinder 8.9, OrthoPhy 6.8, FastOMA 1.3,
Broccoli 1.3) |

### 5.2 Follow the run
The terminal prints one line as each tool starts (`running orthofinder`, `running broccoli`,
`running fastoma`, `running orthophy`). To read the end of a log, open a second terminal and run
the commands below, with your run's name in place of `qfo2020_n6` and the tool's name in place
of `orthofinder`:
```bash
cd ~/BenchMarking
tail -n 5 results/raw/qfo2020_n6/orthofinder/run.log
```
When the run finishes, it prints `Comparable results: results/compare/<run>`, and the prompt
comes back.

## Part 6: Check the run
```bash
column -t -s $'\t' results/compare/$RUN/timing.tsv
column -t -s $'\t' results/compare/$RUN/qc.tsv
```
`timing.tsv` has one line per tool:
| Column | Meaning |
|---|---|
| `exit_code` | `0` if the tool finished without an error. For any other number, read the tool's log in
`results/raw/<run>/<tool>/run.log`. |
| `wall_s` | run time, in seconds |
| `user_s`, `sys_s` | processor time, in seconds (larger than `wall_s` because the tool uses several
cores) |
| `max_rss_mb` | peak memory, in megabytes |
| `threads` | threads the tool was given (8) |
| `input_identical` | `True` if the tool received the same input files as the others |
`qc.tsv` counts the groups, ortholog pairs, and gene trees collected from each tool. Every count
should be above 0.

## Part 7: Compare the tools
```bash
python test/test-scripts/compare_results.py -i results/compare -o results/analysis/$RUN --only
$RUN --scaling-prefix $RUN
```
This writes these files to `results/analysis/<run>`:
| File | What it holds |
|---|---|
| `summary_by_tool.tsv` | per tool: number of groups, proteins placed in a group (count and
percentage), group sizes, and single-copy groups |
| `group_agreement.tsv` | how similar each pair of tools' groupings are |
| `ortholog_pair_agreement.tsv` | ortholog pairs shared by each pair of tools |
| `tree_comparisons.tsv` | every gene tree comparison between two tools, with its Robinson-
Foulds distance |
| `tree_agreement.tsv` | tree comparisons summarized per pair of tools, with a separate summary
for trees sharing 10 or more proteins |
| `timing_all.tsv` | the timing table of every run included |
| `runtime_memory.png` | run time and peak memory against number of species |
The adjusted Rand index (`adjusted_rand_index`) compares two tools' groupings of the proteins
both placed in groups. 1 means identical groupings, and 0 means no more alike than chance. The
normalized Robinson-Foulds distance (`normalized_rf`) compares two gene trees trimmed to the
proteins they share. 0 means the same branching pattern, and 1 means no branch in common.

### Compare all sizes of one QfO release
Run every size you want first (Parts 3, 5, and 6 for each), then:
```bash
python test/test-scripts/compare_results.py -i results/compare -o results/analysis/$DATASET --
only ${DATASET}_n --scaling-prefix ${DATASET}_n
## Part 8: Score accuracy (OrthoBench only)
OrthoBench's reference orthogroups let you measure accuracy directly.
```bash
python test/test-scripts/score_orthobench.py -i results/compare/orthobench -o results/analysis/
orthobench
```
It writes these files to `results/analysis/orthobench`:
| File | What it holds |
|---|---|
| `orthobench_scores.tsv` | one line per tool: proteins placed in groups, precision, recall, F-score,
and how many of the 70 reference groups the tool got exactly right |
| `orthobench_per_refog.tsv` | the same scoring for each reference group separately |
| `refog_tree_comparisons.tsv` | for each reference group, the distance between the tool's gene
tree and the curators' tree for that group |
| `refog_tree_agreement.tsv` | the tree comparisons summarized per tool |
| `<tool>_orthogroups.txt` | each tool's groups in the format OrthoBench's own scoring script
reads |
How to read the scores:
Precision is the share of the protein pairs a tool grouped together that belong together in the
reference. Recall is the share of the reference's protein pairs that the tool found. The F-score
combines the two into one number. All three run from 0 to 100, and higher is better.
The script follows the scoring rules of OrthoBench's `benchmark.py`, and it also runs
`benchmark.py` itself as a check. Its results are in the `benchmark_py_` columns, and they
should match. OrthoPhy is an exception: `benchmark.py` refuses results that place fewer than
half of all proteins in groups, and OrthoPhy places far fewer by design. Its line shows only this
script's scores, with a note explaining why.
The OrthoBench trees are trees built to decide which proteins belong in each reference group,
and are a curated reference, not a known true tree. One reference group has only 3 proteins, too
few to compare trees, so at most 69 groups are compared.

## Part 9: Optional extras
### 9.1 Repeat a run to measure timing variation
Run times vary a little from run to run. To repeat a run without overwriting the first one, give the
copy its own output name (replacing the curly brackets with the dataset name or run title):
```bash
python test/test-scripts/run_benchmark.py -i data/{dataset} -o results/compare/{run}_rep2 --
species-tree $TREE --taxonomy $TAX
```
For a third repeat, change `_rep2` to `_rep3`.
The comparison in Part 7 picks up repeats automatically, because their names start with the run's
name. The figure shows them as a range around the average.
## Where everything is saved
```
BenchMarking/
├── config/config.py settings every script reads
├── environments/ the five environment files
├── TestData/ QfO 2020 and 2022 proteomes, species trees, and subset lists
├── test/test-scripts/ the project's scripts
├── tools/ OrthoPhy and OrthoBench (downloaded in steps 1.5 and 4.1)
├── data/ the FastOMA database and every prepared dataset
│ ├── <dataset>_raw/ shortcuts to the original protein files
│ ├── <dataset>/ standardized protein files
│ └── <dataset>_n6/ ... subsets
└── results/
├── raw/<run>/<tool>/ ├── compare/<run>/ └── analysis/<run>/ each tool's complete, untouched output, including its run.log
the comparable results of one run
comparison tables, scores, and the figure
```
Each `results/compare/<run>` folder holds:
| File | What it holds |
|---|---|
| `groups.tsv` | every protein each tool placed in a group, one line per protein |
| `pairwise_orthologs.tsv` | every ortholog pair each tool reported |
| `gene_trees/<tool>/` | each tool's gene trees, with proteins named the same way for every tool |
| `timing.tsv` | run time and memory per tool (Part 6) |
| `qc.tsv` | counts of what was collected per tool (Part 6) |
| `run_info.json` | the date, input files and their checksums, settings, and tool versions |
The scripts, in the order you use them:
| Script | What it does | Step |
|---|---|---|
| `get_test_data.py` | downloads the small installation test set | 1.8 |
| `test_tools.py` | checks that each tool runs | 1.8 |
| `relabel_species_tree.py` | renames QfO species tree leaves to file names | 3.4 |
| `get_orthobench_data.py` | collects the OrthoBench proteomes and writes its tree and taxonomy
| 4.2 |
| `run_benchmark.py` | runs every tool and collects comparable results | 5.1 |
| `compare_results.py` | measures agreement between tools | 7 |
| `score_orthobench.py` | measures accuracy against OrthoBench | 8 |
Every script explains its options when run with `-h`, for example `python test/test-scripts/
run_benchmark.py -h`.
## Settings
The settings shared by every script are in `config/config.py`. You can open it in any text editor.
| Setting | Value we used | What it controls |
|---|---|---|
| `THREADS` | `8` | threads each tool gets. Changing it changes run times, so keep 8 to compare
with our numbers. |
| `OF_TREE_METHOD` | `"fasttree"` | how OrthoFinder builds gene trees |
| `FASTOMA_REVISION` | `"main"` | which version of FastOMA Nextflow downloads |
## Troubleshooting
#### `conda: command not found`
Close the terminal and open a new one. If that doesn't help, run `~/miniconda3/bin/conda init
bash`, then close and reopen the terminal again.
#### `git: command not found` or `wget: command not found`
Install them with `conda install -n base -c conda-forge git wget`.
#### Environment creation stops with a message about Terms of Service
Run the `conda tos accept` command that the message shows, then run the environment
command again.
#### `mamba: command not found`
Use `conda` in place of `mamba` (step 1.2).
#### `missing required files: .../data/omamerdb.h5`
The FastOMA database is missing or has a different name. Repeat step 1.6.
#### `missing required files: .../tools/OrthoPhy/OrthoPhy.py`
Repeat step 1.5.
#### `species missing from .../taxonomy.tsv`
The taxonomy doesn't list every species in the run. Check that `
𝑇𝐴𝑋`𝑏𝑒𝑙𝑜𝑛𝑔𝑠𝑡𝑜𝑡ℎ𝑒𝑠𝑎𝑚𝑒𝑑𝑎𝑡𝑎𝑠𝑒𝑡𝑎𝑠`
RUN` (`echo $RUN $TAX`), or repeat step 3.2.
#### `relabel_species_tree.py` prints `Tree not written`
It lists the leaves it couldn't pair as `UNMATCHED`, each with its closest protein file. If that
closest file is the right species, add it to the command with `--match`, in the form `--match
Leaf_name=FILE_NAME` (several pairs can follow one `--match`, separated by spaces). If it
says `NCBI lookup failed`, check the internet connection and try again.
#### `no .fasta files in data/...`
The run name doesn't match a prepared folder. Type `echo $RUN` and `ls data` to compare them.
You may need to set the names again (step 3.6 or 4.4) or make the subset (step 3.5).
#### A command uses an empty name, for example `-i data/ -o results/compare/`
The names from Part 3 or Part 4 were forgotten because the terminal was closed. Paste the blocks
from step 3.1, 3.5, and 3.6 (or 4.4) again.
#### The run stopped before the prompt came back
The terminal closed, the connection to the server dropped, or the computer went to sleep. The
run can't continue from where it stopped. Set the names again (step 3.1, 3.5, and 3.6, or 4.4) and
start it again from step 5.1.
#### `matplotlib not installed: skipped runtime_memory.png`
The `treepipe` environment isn't active. Run `conda activate treepipe` and repeat the command.
#### A tool has a nonzero `exit_code`
Read the end of that tool's own log, for example `tail -n 30 results/raw/$RUN/fastoma/run.log`.
## Tool links
- OrthoFinder: https://github.com/davidemms/OrthoFinder
- Broccoli: https://github.com/rderelle/Broccoli
- FastOMA: https://github.com/DessimozLab/FastOMA
- OrthoPhy: https://github.com/tmakwtnb/OrthoPhy
- OrthoVenn3: https://orthovenn3.bioinfotoolkits.net
- OrthoBench: https://github.com/davidemms/Open_Orthobench
- Quest for Orthologs reference proteomes: https://questfororthologs.org
