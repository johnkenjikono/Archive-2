# Ecotype Discovery Pipeline

Give it a bacterial species name. It downloads complete genomes from NCBI, builds a core-genome phylogeny, and runs **Ecotype Simulation (EcoSim)** to estimate how many ecotypes the species contains. A rarefaction shows how stable that number is: EcoSim is run many times for random subsets of the core genes, and the number of ecotypes should settle on one value as genes are added.

```
NCBI Datasets ─► Bakta ─► Panaroo ─► VeryFastTree ─► reroot ─► rarefaction ─► EcoSim ─► ecotype counts
  (download)    (annotate) (core genes)  (tree)     (outgroup)  (gene subsets)   (demarcate)  (CSV, figure)
```

Run it from the desktop window (`python ui/ui.py`) or from the terminal, one species at a time or a whole CSV of species.

---

## Contents

- [The idea in plain language](#the-idea-in-plain-language)
- [Getting started, step by step](#getting-started-step-by-step)
- [Requirements](#requirements)
- [Installation](#installation)
  - [On Windows (WSL)](#on-windows-wsl)
- [Usage](#usage)
  - [Graphical interface](#graphical-interface)
  - [One species](#one-species)
  - [Many species from a CSV](#many-species-from-a-csv)
  - [On Modal (cloud Linux)](#on-modal-cloud-linux)
- [How the pipeline works](#how-the-pipeline-works)
- [Outputs](#outputs)
  - [How far to trust the results](#how-far-to-trust-the-results)
  - [Node support on the tree](#node-support-on-the-tree)
  - [The interactive page](#the-interactive-page)
  - [Step timings](#step-timings)
  - [Gene-content groups](#gene-content-groups)
  - [Habitat association up the tree](#habitat-association-up-the-tree)
  - [EcoSim below well-supported nodes](#ecosim-below-well-supported-nodes)
- [Performance tuning](#performance-tuning)
- [Running steps on their own](#running-steps-on-their-own)
- [Repository layout](#repository-layout)
- [Troubleshooting](#troubleshooting)
- [Citations](#citations)

---

## The idea in plain language

**The question.** A bacterial species like *Streptococcus pyogenes* is not one uniform population. Inside it there are groups of cells that live in slightly different ways (different hosts, tissues, or niches) and that compete mainly with their own group. These groups are called **ecotypes**. This pipeline asks: *how many ecotypes does this species contain, and which genomes belong to which?*

**How we answer it, in everyday terms.**

| Step | What it does | Analogy |
|---|---|---|
| Download | Fetches complete genomes of the species from NCBI, plus one close relative (the **outgroup**) | Collecting specimens, plus one cousin to use as a reference point |
| Annotate (Bakta) | Finds and labels every gene in each genome | Labeling every sentence in every book |
| Core genes (Panaroo) | Finds the genes that **every** genome has and lines them up | Keeping only the chapters that appear in every book |
| Tree (VeryFastTree) | Builds a family tree from differences in those shared genes | Drawing who is related to whom |
| Reroot | Places the root of the tree at the outgroup | Deciding which end of the tree is "oldest" |
| Rarefaction | Draws many random subsets of the core genes: 1, 3, 7, 20, 100 and 500 genes at a time | Checking whether a few chapters give the same answer as the whole book |
| EcoSim | Cuts the tree into ecotypes using a model of how populations diversify and are purged by selection. It runs once for every gene subset and many times for the whole core genome | The actual counting step |
| Summary and plots | Writes tables, colored trees and the rarefaction figure | The figures for your report |

**Why rarefaction matters.** For each number of genes, EcoSim counts the ecotypes for many random gene subsets (100 by default), always on the same tree. What you read off is the number of ecotypes that occurs most often among those replicates. As genes are added, that number should settle on one value. If it still changes at the largest gene numbers, the count is not stable yet. The whole core genome is run just as many times. The species' ecotypes are those of one of these runs, picked at random among the runs that gave the most frequent number.

**Words you will see.**

- **Core genome**: genes present in every genome analysed.
- **Outgroup**: a related but different species, used only to anchor the root of the tree. It is never counted as part of an ecotype.
- **Clones**: genomes with (nearly) identical core genes. The pipeline merges them so they do not inflate the tree, then gives each clone its representative's ecotype in the final tables.
- **Replicate**: one random draw of genes and the EcoSim run for it. Every replicate runs on the one full core-genome tree. EcoSim reads the tree and never the sequences, so a gene subset changes only the alignment length EcoSim is told (`--per-replicate-trees` builds a tree per replicate instead).
- **Node support**: a number from 0 to 1 on each branch of the tree saying how well the data back that branch (SH-like local support from the tree builder). It is not a bootstrap percentage, and not the ecotype bootstrap either: see [Node support on the tree](#node-support-on-the-tree).
- **Recombination**: DNA a genome picked up from another strain. `--mask-recombination` hides it before the tree is built, because EcoSim assumes differences come from mutation alone.
- **Terminal / command line**: the text window where you type commands. Everything below that starts with `bash`, `python`, `conda` or `source` goes there.

---

## Getting started, step by step

These steps are written for a Mac with Apple Silicon and assume no prior setup. Intel Macs, Linux and Windows (through WSL) work too: [DOWNLOAD.md](DOWNLOAD.md) has the one command for each, and [Installation](#installation) the details. Budget about 30 minutes for installing, plus the database download. Setup commands are run once. Only steps 4 and 5 repeat each session.

### 0. Check you have what you need

| Need | Why | How to check |
|---|---|---|
| A terminal | Setup and optional command-line use | Open **Terminal** (Applications > Utilities) |
| **Conda or Miniforge** | Installs every tool the pipeline needs, including Python and Java. This is the only thing you install by hand | `conda --version`. If not found, install [Miniforge](https://github.com/conda-forge/miniforge) first, then open a new terminal |
| Git | Gets the code (not needed for a downloaded bundle) | `git --version` (macOS offers to install it if missing) |
| On a Mac: [Homebrew](https://brew.sh) with `gcc` and `libomp` | EcoSim's helper programs use their libraries; without them step 8 cannot run | `brew install gcc libomp` (on an Intel Mac `brew install gcc`). `bash install.sh` checks this for you |
| Internet | Downloads genomes from NCBI | n/a |
| Disk space | Full Bakta database is about 70 GB; `light` is much smaller (less precise). Each run needs more for genomes and intermediates | `df -h .` |
| RAM and cores | 8 cores and 16 GB is enough for a small test run | `sysctl -n hw.ncpu` |

### 1. Get the code

```bash
git clone https://github.com/johnkenjikono/Archive-2.git
cd Archive-2
```

All commands below are run from inside the new `Archive-2` folder.

**Easiest: download a ready-to-run bundle.** Instead of cloning, you can download one file for your machine (Apple Silicon Mac, Intel Mac, or Linux, which is also the one for Windows with WSL), unpack it and run one command. [DOWNLOAD.md](DOWNLOAD.md) has the table of files and the exact command for each. The bundle is this same code with EcoSim's helper programs for that platform already in place; the commands below are then run from inside the unpacked `ecotype-pipeline-...` folder instead of `Archive-2`. The bundles are attached to a release when a maintainer tags a version, so if the release page has no file for your machine, clone as above: `install.sh` works from a clone as well.

### 2. Install everything (one time)

```bash
bash install.sh
```

`install.sh` works out which machine it is on, checks that EcoSim's helper programs for it are present and that the libraries they need are installed, creates the conda environment, and checks that the pipeline starts and finds its tools. It is safe to run again, and if it stops, its last line says what to install or do. What it cannot do for you:

- It does not install Miniforge or Homebrew. On a Mac, install [Homebrew](https://brew.sh) and run `brew install gcc libomp` first (see step 0).
- On Linux and WSL it builds EcoSim's helpers on your machine (needs `build-essential`, `gfortran` and `git`) unless the bundle you downloaded already holds them.
- A clone carries only the Apple Silicon helpers. On an Intel Mac, download the Intel bundle, or build them with the one command `install.sh` prints.

To do the same by hand on an Apple Silicon Mac:

```bash
CONDA_SUBDIR=osx-64 conda env create -f environment.yml
```

Either way this takes 5 to 15 minutes. It creates one conda environment called `ecotype` holding Bakta, Panaroo, MAFFT, VeryFastTree, the NCBI download tool, Java, Python and every Python package. The `CONDA_SUBDIR=osx-64` part is needed on Apple Silicon Macs because Panaroo is not built natively for them. The Intel versions run through Rosetta. If a program later complains about Rosetta, run `softwareupdate --install-rosetta --agree-to-license` once.

Check it worked:

```bash
conda activate ecotype
datasets --version              # NCBI download tool
java -version                   # needed by EcoSim
javac -version                  # the Java compiler, which the EcoSim step needs too
bakta --version
```

All four should print a version number, not an error.

### 3. Download the Bakta database (one time)

Bakta needs a reference database to name genes. This is the largest download.

```bash
bakta_db download --output ~/bakta_db --type light  # smaller, good for a first test
```

When it finishes, the database is in `~/bakta_db/db-light` (the full database, downloaded without `--type light`, goes to `~/bakta_db/db`). **Remember this path.** You give the `db-light` or `db` folder to the pipeline, not `bakta_db` itself.

### 4. Activate the environment (every new terminal)

```bash
cd Archive-2
conda activate ecotype
```

Your prompt now starts with `(ecotype)`. If you skip this, you will see `NCBI 'datasets' CLI tool not found`.

### 5. Run a small test first

Do not start with the default of 200 genomes: that takes hours. Use **10 genomes** on a species with a close, well-known relative. This one took about 25 minutes on an 8-core laptop with `db-light` when it was timed. That was before step 8 ran 100 replicates at every gene number, and the run has not been timed since.

**Option A: the window (no commands to remember)**

```bash
python ui/ui.py
```

1. Set **Start mode** to **Species name**.
2. Species: `Treponema pallidum`. Outgroup: `Treponema paraluiscuniculi`.
3. **Bakta database folder**: click Browse and choose `~/bakta_db/db-light` (or `db`, if you downloaded the full database).
4. **Sample size**: `10`.
5. Click **Run pipeline**. The log scrolls as each step runs. **Stop** ends the run and keeps what was written.

**Option B: the terminal**

```bash
python pipeline.py \
  --species "Treponema pallidum" \
  --outgroup "Treponema paraluiscuniculi" \
  --sample-size 10 \
  --db ~/bakta_db/db-light \
  --threads 8
```

Set `--threads` to the number of cores you can spare. If your machine slows to a crawl or a step is "Killed", add `--bakta-jobs 1`.

**What you should see:** the log announces each step in order (download, Bakta, Panaroo, tree, rarefaction, EcoSim, parsing, plotting). Bakta and EcoSim take the longest. During EcoSim the log counts the replicates that are done and, after each gene number, says how many replicates gave each number of ecotypes. As each step ends, a line starting with ⏱ says how long it took, and the run ends with a table of all of them (see [Step timings](#step-timings)). After Panaroo, a line starting with `Dataset:` gives the number of genomes, gene families and core genes. If the run is interrupted, rerun the same command: finished genomes and trees are skipped. A run that was interrupted during EcoSim can instead go on from the replicates that were done (see [Resuming](#resuming)).

### 6. Read the results

Everything is in a folder named after the species, inside the folder you ran from:

```
Treponema_pallidum/ecosim_output_core_gene_alignment/
```

Start with these:

| File | What it tells you |
|---|---|
| `CONFIDENCE.md` | How far to trust each result of this run, in plain words: high, moderate, low or cannot say, with the reasons (see [How far to trust the results](#how-far-to-trust-the-results)) |
| `ecotype_plots/full_core_genome_results.png` | The tree with each ecotype in its own color and the support of each branch written beside it. This is the main figure |
| `ecotype_plots/full_core_genome_results_pie.png` | How many genomes fall in each ecotype |
| `ecotype_plots/rarefaction_ecotype_counts.png` | The rarefaction: one panel per gene number, with a bar on every number of ecotypes that occurred, as tall as the number of replicates that gave it (no bar is drawn lower than one point of the page, so that a single run among hundreds still shows; the exact numbers are in `rarefaction_counts.csv`). The count is stable when the tallest bar stays on one number as genes are added |
| `ecotype_plots/full_core_genome_results_interactive.html` | The tree as a page for your browser, with the dataset's numbers at the top (see [The interactive page](#the-interactive-page)). Its **Rarefaction** view shows the same panels and names the most frequent number at each gene number. Hover a bar for its numbers. On the tree, a dot on a node is its ecotype bootstrap (see `ecotype_bootstrap.csv`): red where that group of strains was one ecotype in half the runs or more, green in fewer, none where never. Click a node for its number and the tree's own support of the clade; beside each ecotype one column gives its bootstrap |
| `ecotype_bootstrap.csv` | The ecotype bootstrap: for every group of strains that was one ecotype in a run of 500 genes (the rarefaction's 100 runs at that gene number, on the one tree), in how many of those runs it was. The ecotypes of the species' result come first (`in_result`). On the fixed tree the runs differ only in the alignment length and in EcoSim's own random numbers, so this says how steadily EcoSim demarcates a group; the tree's support value (`ecotype_tree_support.csv`) is the sequences' |
| `ecotype_summary.csv` | The species' result, in one row: its number of ecotypes and EcoSim's parameters with their confidence intervals. `fit_ok` is `False` when EcoSim could not fit that run: do not read its count as an estimate then |
| `rarefaction_counts.csv` | The number of ecotypes of every rarefaction replicate, one row each |
| `rarefaction_by_gene_count.csv` | One row per gene number: the number of ecotypes that occurs most often (`modal_ecotypes`) and how many replicates gave it (`modal_replicates`). The whole core genome is the last row, under the number of its genes |
| `ecotype_membership.csv` | Which genome belongs to which ecotype |

Open the CSVs in Excel, Numbers or LibreOffice. The full list of files is under [Outputs](#outputs).

### 7. Run your own species

1. Pick a species with **several complete genomes** on NCBI and a close relative to use as the outgroup. With very few genomes and a distant outgroup, Panaroo can find 0 core genes and the run stops before the tree is built.
2. Run the same command or window settings with your species. Raise `--sample-size` gradually (10, then 50, then more). Time and memory grow with every extra genome.
3. For many species at once, use a CSV: see [Many species from a CSV](#many-species-from-a-csv).
4. To resume a run that stopped partway through, raise **Start step** or add `--start-step N`: see [Resuming](#resuming).

### If something goes wrong

Read the last red or error line of the log, then look it up in [Troubleshooting](#troubleshooting). The most common causes are: environment not activated (step 4), `--db` pointing at `bakta_db` instead of `bakta_db/db-light` (or `bakta_db/db`), and a species with too few genomes.

---

## Requirements

| Tool | Used in | Installed by `environment.yml`? |
|---|---|---|
| [Conda / Miniforge](https://github.com/conda-forge/miniforge) | Everything below | No, install it first |
| Python | The pipeline and the desktop window (`tkinter`) | Yes |
| [NCBI Datasets CLI](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/download-and-install/) (`datasets`) | Step 1, outgroup/type-strain lookup | Yes |
| [Bakta](https://github.com/oschwengers/bakta) + its database | Step 2 | Bakta yes. You download the database |
| [Panaroo](https://github.com/gtonkinhill/panaroo) + MAFFT | Step 3 | Yes |
| [VeryFastTree](https://github.com/citiususc/veryfasttree) | Step 5 | Yes |
| [Gubbins](https://github.com/nickjcroucher/gubbins) | Step 4d, only with `--mask-recombination` | No: its own `gubbins` env from `environment-gubbins.yml` (see below) |
| A Java JDK, version 8 or later (`java` and the compiler, `javac`) | Step 8 (EcoSim). It compiles a small program against `ecosim.jar`, so a Java runtime without the compiler is not enough, except with `--per-replicate-trees`. A Mac without a JDK still has a `java` and a `javac` in `/usr/bin` that only say none is installed: the check before the run passes there, and step 8 stops with `EcoSim could not be started` before it removes anything | Yes (OpenJDK, which is a JDK) |

**EcoSim is bundled.** `tools/ecosim.jar` and its helper binaries in `tools/bin/` ship with the repo. The binaries in `tools/bin/` are **macOS arm64 (Apple Silicon)** builds, linked against Homebrew's `gcc` and `libomp` libraries, which therefore have to be installed (`brew install gcc libomp`). The pipeline picks the helpers for the machine it runs on: `tools/bin/` on Apple Silicon, `tools/intel/bin/` on an Intel Mac and `tools/linux/bin/` on Linux and WSL. The last two are not in the repository: the per-platform download bundles carry them ([DOWNLOAD.md](DOWNLOAD.md)), and `tools/build_ecosim_linux.sh` builds them. The jar gives its version as 2.1.8, and EcoSim writes that version into every result it saves. `tools/build_ecosim_linux.sh` names the source repository and commit that the Linux helpers are built from. The jar reads an alignment through a buffered reader, which upstream commit [48b2499](https://github.com/sandain/ecosim/commit/48b249933c72f0afdfb79eeecefdbd43698e1b95) introduced. Before it, EcoSim 2.1.7 fetched one byte per system call there, and step 8 spent about 50 minutes on Modal (5 minutes on a Mac) reading a 200-genome core alignment. On the shared tree step 8 no longer gives EcoSim an alignment to read, only the genomes' names (see step 7); with `--per-replicate-trees` it reads one for every replicate. On any other platform, supply EcoSim binaries built for it (see [Configuration](#configuration)): with helper programs that the machine cannot start, step 8 stops at its first replicate and says so (see [Troubleshooting](#troubleshooting)).

---

## Installation

`bash install.sh` does step 1 of this section for the machine it is run on (Apple Silicon Mac, Intel Mac, Linux or WSL) and checks the result; [DOWNLOAD.md](DOWNLOAD.md) lists what to install before it on each platform and what it does. The commands below are the same thing by hand.

### 1. Environment and dependencies

```bash
CONDA_SUBDIR=osx-64 conda env create -f environment.yml
```

Creates the `ecotype` conda environment from conda-forge + bioconda only. `CONDA_SUBDIR=osx-64` is for Apple Silicon (see [step 2](#2-install-everything-one-time)); skip it on Linux.

On Linux, also build EcoSim's helper programs once. The ones in `tools/bin/` are macOS builds, and step 8 cannot run without Linux ones:

```bash
bash tools/build_ecosim_linux.sh   # needs git, make, gcc and gfortran; writes tools/linux/bin/, which the pipeline then uses
```

Until that folder exists, a run that includes step 8 is refused at the start (`needs its helper programs`). Helper programs that are there and cannot be started, such as builds for another kind of machine, stop step 8 at its first replicate (`EcoSim could not start one of its helper programs`, see [Troubleshooting](#troubleshooting)).

On an Intel Mac the helpers go in `tools/intel/bin/`. The Intel download bundle holds them; from a clone, build them once with Homebrew's GCC (Apple's compiler lacks OpenMP), where `gcc-15` stands for the `gcc-NN` Homebrew installed:

```bash
brew install gcc && ECOSIM_CC=gcc-15 bash tools/build_ecosim_linux.sh tools/intel
```

Only for `--mask-recombination`, also create the `gubbins` environment (about 450 MB; it has native Apple Silicon builds, so no `CONDA_SUBDIR`):

```bash
conda env create -f environment-gubbins.yml
```

It is separate because Gubbins pins Python 3.10 and numpy 1.23.0, which the `ecotype` environment cannot share. The pipeline calls it with `conda run -n gubbins`, so it never needs activating, and falls back to a `run_gubbins.py` on `PATH`.

### 2. Bakta database (one-time)

```bash
conda activate ecotype
bakta_db download --output bakta_db                # full database (recommended, ~70 GB unpacked)
# bakta_db download --output bakta_db --type light  # much smaller, less precise
```

Pass the **`db` (or `db-light`) subfolder** to the pipeline, e.g. `--db /path/to/bakta_db/db`.

### 3. Activate the environment before each session

```bash
conda activate ecotype
```

### On Windows (WSL)

On Windows, run the pipeline inside WSL 2 (Windows Subsystem for Linux), which follows the Linux path. Use Windows 11 so the desktop window can open (WSLg). Use an x86 PC: on Windows on ARM, bioconda lacks some tools (Panaroo may not install).

**1. Install WSL (one time).** In PowerShell **as Administrator**:

```powershell
wsl --install
```

Reboot, open **Ubuntu** from the Start menu and create a Linux user. `wsl -l -v` should show `VERSION 2`.

**2. Give WSL enough memory.** By default WSL gets only part of your RAM. Create `C:\Users\<you>\.wslconfig`:

```ini
[wsl2]
memory=24GB      # leave Windows 4–8 GB
processors=12
swap=8GB
```

Then run `wsl --shutdown` in PowerShell for the change to take effect.

**3. Install the system packages, Miniforge, the code and the environment.** Everything from here on runs in the Ubuntu terminal:

```bash
sudo apt update && sudo apt install -y build-essential gfortran git curl tmux wslu xdg-utils
echo 'export BROWSER=wslview' >> ~/.bashrc   # lets the UI's "Open..." buttons open Windows apps

curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3-*.sh -b && ~/miniforge3/bin/conda init bash && exec bash

git clone https://github.com/johnkenjikono/Archive-2.git ~/Archive-2
cd ~/Archive-2
conda env create -f environment.yml          # no CONDA_SUBDIR on Linux
bash tools/build_ecosim_linux.sh             # Linux EcoSim helpers → tools/linux/bin (used automatically)
conda run -n ecotype bakta_db download --output ~/bakta_db --type light
```

After that, use the pipeline exactly as on macOS: `conda activate ecotype`, then `python ui/ui.py` or `python pipeline.py ... --db ~/bakta_db/db-light`.

**WSL pitfalls:**

| Pitfall | What to do |
|---|---|
| Code or data under `/mnt/c/...` | Keep the repo, `bakta_db` and results in your Linux home (`~`). Windows drives are many times slower from WSL, and Bakta and Panaroo touch thousands of files. Reach your Linux files from Explorer at `\\wsl$\Ubuntu\home\<you>` |
| A step is "Killed" | WSL hit its `memory=` limit. Raise it in `.wslconfig` or add `--bakta-jobs 1` |
| Run dies when the terminal closes or the PC sleeps | Start long runs inside `tmux` (detach with Ctrl-b d, reattach with `tmux attach`) and stop Windows from sleeping |
| C: fills up | The full Bakta database (~70 GB) lives in WSL's virtual disk on C:. Move it with `wsl --manage Ubuntu --move D:\WSL` |

### Configuration

No configuration is needed if you use the bundled EcoSim. To use your own copy, set:

| Variable | Default | Purpose |
|---|---|---|
| `ECOSIM_JAR` | `tools/ecosim.jar` | Path to the EcoSim jar |
| `ECOSIM_DIR` | `tools/` (`tools/linux/` on Linux and WSL; `tools/intel/` on an Intel Mac that has `tools/intel/bin/`) | Working directory for EcoSim (must contain its `bin/` helpers) |

Step 8 compiles `steps/EcoSimSteps.java` against the jar, so a jar of your own has to be one that program compiles against. If it is not, step 8 stops and says so. `--per-replicate-trees` starts the jar through EcoSim's own command line and compiles nothing. The helper programs in `bin/` have to be builds for the machine the pipeline runs on: if EcoSim cannot start one of them, no replicate can give a result, and step 8 stops at its first replicate (see [Resuming](#resuming)).

---

## Usage

### Graphical interface

The window collects the common `pipeline.py` options and runs it for you, so you do not need to assemble a command. Some options exist only on the command line: `--oversample`, `--no-dedup`, `--mask-recombination`, `--gene-counts`, `--rarefaction-fit`, `--per-replicate-trees`, `--shared-tree`, `--no-auto-outgroup`, `--subtree-ecosim`, `--gene-content-measure` and `--gene-content-linkage`. The window's gene-content checkbox always uses the default threshold of 0.9; another threshold (`--split-gene-content 0.85`) also needs the command line.

```bash
python ui/ui.py
```

Run it with the `ecotype` environment active (`conda activate ecotype`).

**Start mode** (only the fields for the chosen mode are shown):

| Mode | What you provide | What it runs |
|---|---|---|
| **Species name** | Species, optional outgroup, sample size, random seed | NCBI download, then the full pipeline |
| **Batch CSV** | A CSV file (column 1 = species, column 4 = optional outgroup) | One row after another, same as `--csv-file`. **Fill blank outgroups** runs `fill_outgroups.py` first and switches the CSV field to the filled file for review |
| **Local genome folder** | Species (names the results folder) and a folder of `.fna` / `.fasta` / `.fa` files | Copies those genomes into `input/` and starts at step 2 (Bakta). Sample size and seed are hidden. Start step cannot be 1 |

**Options** (Browse buttons pick files and folders). Working directory, Bakta database, Start step, Stop step and Core-alignment FASTA are always on the screen; the rest, plus the **Analysis**, **Extra analyses**, **Other delimitation methods** and **Outputs to keep** boxes, are in the window that **Advanced settings…** opens:

| Window field | Same as |
|---|---|
| Working directory | `--workdir` (default: the folder you launched from, resolved to an absolute path). A run that includes step 3 needs a path without spaces |
| Bakta database folder | `--db` (required for steps 1–2; point at the `db` or `db-light` subfolder) |
| CPU load | `--threads`, set as a share of this computer's cores: Light (a quarter), Balanced (half, the default), Heavy (all but two) or Maximum (all) |
| Bakta parallel jobs | `--bakta-jobs` (leave blank to use `threads // 4`) |
| Start at step | `--start-step` (1–10, listed by name, e.g. "5 · Build tree") |
| Stop after step | `--stop-step` (1–10; default 10 runs everything. "6 · Reroot tree" stops at the tree) |
| Core-alignment FASTA | `--input-fasta` (needed when starting at step 4+ unless that file already exists in the species folder) |
| Outgroup ID | `--outgroup-id` (force a tree leaf) |
| Setup only | `--setup-only` (create folders and stop) |
| **Analysis** box | Clone threshold (`--clone-threshold`), Run the whole core genome too (`--no-full-core` when unchecked: the whole core genome is then left out of the rarefaction, and the species' result is chosen at the largest gene number), every gene at the 1-gene level (`--each-gene`), double-precision trees (`--double-precision`, which is the default; `--no-double-precision` when unchecked), replicates per gene count (`--replicates`), split by gene content (`--split-gene-content`, at 0.9) |
| **Extra analyses** box | ANI within vs. between ecotypes (`--ani`), source papers with Claude summaries (`--papers`), ecotype x host/niche (`--niche`), gene content x ecotype (`--gene-content`). These run after step 10, so they need Stop step 10; ANI also needs start step 1 or 2 (or an existing `fastani.tsv`) |
| **Other delimitation methods** box | GMYC (`--gmyc`), MED (`--med`), AdaptML (`--adaptml`, after step 10), TreeCluster with its default thresholds (`--treecluster`), mPTP (`--mptp`), fastbaps (`--fastbaps`), PopPUNK (`--poppunk`) and PopCOGenT (`--popcogent`). Each needs its tool installed (see [All options](#all-options)). TreeCluster and mPTP need a run that includes step 6, fastbaps one that includes step 6 or step 8, PopPUNK and PopCOGenT a start at step 1 or 2 |
| **Outputs to keep** box | One checkbox per `--keep` item (see [Outputs](#outputs)). Unchecking a default adds `--discard`, checking an extra one adds `--keep` |

**Run:** **Run pipeline** starts one job at a time. The status line next to the buttons shows the current step and elapsed time, and the progress bar below counts genomes during Bakta and replicates during EcoSim (it pulses during steps that don't report a count). Below it, **Step times** lists each finished step with how long it took, with the gene counts of the steps that time their files one by one indented under them (and, in a CSV batch, a line for each species it moves on to); the same times are saved in `step_timings.csv` (see [Step timings](#step-timings)). The working directory and Bakta database folder are remembered between launches (in `~/.ecotype_ui.json`). The log is the same output as the terminal, including the quoted command so you can replay it, with step headers in bold and errors and warnings in color. **Open results folder** opens the results once a run finishes, and **Open interactive tree** opens the ecotype tree in your browser (with a CSV batch, you pick which species). **Stop** ends the job and leaves partial output on disk so you can raise **Start step** and continue; a run that ends at **Stop after step** keeps what the next step needs, so it can be resumed the same way. A run stopped during EcoSim can be started again at step 8: it goes on from the replicates it had saved (see [Resuming](#resuming)). Closing the window while a run is going asks before it stops the job.

Results land under `<workdir>/<Species_name>/` (or `<workdir>/` for a CSV batch). If `ecotype_summary.csv` was written, the log prints its path.

**Local genome folder** still contacts NCBI to pick an outgroup when the run includes annotation (start step 2). There is no checkbox for `--no-auto-outgroup`; use the CLI if you need that. For a resume from an existing alignment, use **Start step** 4+ and **Core-alignment FASTA**.

### One species

```bash
python pipeline.py --species "Bacillus subtilis" --db /path/to/bakta_db/db --threads 12
```

### Many species from a CSV

```bash
python pipeline.py --csv-file species.csv --db /path/to/bakta_db/db
```

The first row is treated as a header. **Column 1** is the species and **column 4** is an optional outgroup (an accession or species name). Other columns are ignored. Leave the outgroup blank to auto-detect one. A species name, here or with `--outgroup`, stands for that species' RefSeq reference genome, or for its lowest accession if it has none; the log prints the accession chosen.

```csv
Species Name,Genomes,Notes,Outgroup
Bacillus subtilis,,,Bacillus licheniformis
Treponema paraluiscuniculi,,,
```

`species_200plus.csv` and `species_100to199.csv` in the repository are ready-made batch files: species with that many chromosome-level or complete genomes on NCBI, with an outgroup already filled in. `species_50to99.csv` lists the 89 species with 50 to 99 such genomes; 36 of its rows have an outgroup and the rest are blank, so the pipeline chooses one at run time (or fill them first, below). To list the species of another range (needs the `datasets` tool and takes a few minutes; the outgroup column is left blank, and species whose genus has no other species with a genome are left out):

```bash
python tools/list_species_by_genome_count.py --min 50 --max 99 -o species_50to99_fresh.csv
```

If one species fails, the pipeline logs the failure and moves on to the next row. A success/failure tally prints at the end, and the command exits with status 1 if any row failed.

To choose outgroups once and review them before a batch run, fill the blanks ahead of time:

```bash
python fill_outgroups.py species.csv
```

The outgroup is measured, not guessed: the type strain of every other species in the genus is compared by FastANI to a sample of ingroup genomes, and the closest one whose ANI to every ingroup genome is below the lowest ingroup-to-ingroup ANI is chosen. If none qualifies the row is left blank with the reason. The pipeline's automatic outgroup uses the same rule. Needs `fastANI`.

This writes `species_outgroups.csv`. Rows that already have an outgroup are left alone. A new **Outgroup Source** column records the measured ANI values behind each choice, and the pipeline ignores that column.

### On Modal (cloud Linux)

`modal_app.py` runs the same `pipeline.py` in a Linux container on [Modal](https://modal.com). The image holds the same `ecotype` conda env (from `environment.yml`), the `gubbins` env for `--mask-recombination` (from `environment-gubbins.yml`) and Linux builds of the EcoSim helpers (built by `tools/build_ecosim_linux.sh`). The Bakta database and all results live in Modal Volumes (`bakta-db`, `ecotype-results-v2`), so they survive between runs and `--start-step` resumes work.

Run these commands with the `ecotype` environment active (`conda activate ecotype`), and install `modal` into it: the batch command reads the CSV with `pipeline.py`, which needs that environment's packages on your computer as well.

```bash
pip install modal && modal setup   # one-time: installs the client, logs in
modal run modal_app.py::download_bakta_db                      # one-time; add --light for db-light (then pass --db db-light)

modal run --detach modal_app.py --species "Treponema pallidum" --outgroup "Treponema paraluiscuniculi" --extra "--sample-size 10"   # --detach required; returns at once
modal run --detach modal_app.py --csv-file species.csv --extra "--niche --papers --keep annotations,core_alignment"   # one container per row, all in parallel; --detach required

modal volume get ecotype-results-v2 Treponema_pallidum/ecosim_output_core_gene_alignment .
```

`--extra` passes any other `pipeline.py` flags, e.g. `--extra "--start-step 8 --outgroup-id outgroup"`. Each container gets 16 CPUs and 64 GB RAM (`CPUS` / `MEMORY_MB` at the top of `modal_app.py`) and a 24-hour limit, which is Modal's maximum. If a run fails, whatever it wrote is kept in the volume.

**The batch command returns at once.** It hands every row to Modal with `spawn` and prints one call ID per row; with `--detach` the containers keep running after the command exits, so the terminal can close and the computer can sleep (a 97-species batch ran this way for 19 hours). Without `--detach`, Modal stops every container when the command returns. Nothing prints an `ok` or `failed` per row at the end, and the Modal dashboard shows a species whose `pipeline.py` failed as a successful call (so that Modal does not retry it). Each species instead gets a file in the volume's `run_status/` folder when its run ends: `<Species_name>.ok` or `<Species_name>.failed`, holding `pipeline.py`'s exit code. `modal volume ls ecotype-results-v2 run_status` lists the whole batch; a species with neither file is still running, or its container timed out or was lost. The log of a failed run is on the dashboard or in `modal app logs <app id>`.

A container that times out or is lost (preempted, say) is started once more from step 1 (`retries=1`). A run that ends with `pipeline.py` failing is not: it would fail the same way again. Genomes that already have a Bakta annotation in the volume are not annotated again if the run keeps them (`--keep annotations`), but Panaroo and everything after it are redone. Modal can preempt any container; launching with `ECOTYPE_NONPREEMPTIBLE=1` in the environment avoids that at three times the price. Running the same CSV again starts every row at step 1, the finished ones included.

The optional analyses run on Modal too. `ANTHROPIC_API_KEY` and `NCBI_API_KEY` from the repository's `.env` are sent to the containers as a Modal secret, so `--niche`, `--adaptml` and the `--papers` summaries find the key there. Nothing else in `.env` is sent: a local `ECOSIM_DIR` or `ECOSIM_JAR` would replace the image's EcoSim. The image also holds PopPUNK and TreeCluster (a `delimitation` conda env), mPTP (built from source) and R with fastbaps, ape and splits (a `fastbaps` env), so `--poppunk`, `--treecluster`, `--mptp`, `--fastbaps` and `--gmyc` work, beside `--ani`, `--med` and `--gene-content`, which need nothing extra:

```bash
modal run --detach modal_app.py --csv-file species.csv --extra "--niche --papers --ani --gene-content --gmyc --med --adaptml --treecluster --mptp --fastbaps --poppunk --keep annotations,core_alignment"
```

Only `--popcogent` is missing: PopCOGenT needs a 2017 conda environment, Mugsy and Infomap 0.18 installed by hand, and it aligns every pair of genomes, which at 200 genomes does not fit in a container's 24 hours. Use a local run for it.

`drive_export.py` copies the results in the volume to Google Drive (`modal run --detach drive_export.py`; its header says what it needs). It copies with `rclone copy`, which adds files and overwrites those that changed and never deletes one, so what an earlier export put on Drive stays there. A species that was exported when every rarefaction replicate still kept a result file of its own therefore has those files (`sim_species_*_results.xml`) on Drive beside the tables of its rerun, which do not describe them. Remove the species' folder on Drive before you export a rerun, or ignore those files.

### Resuming

Every step can be skipped with `--start-step N`. For example, to rebuild the tree and everything after it from an existing core alignment:

```bash
python pipeline.py --species "Bacillus subtilis" --start-step 4 \
  --input-fasta path/to/core_gene_alignment.aln \
  --outgroup-id GCF_000009045.1
```

When resuming at step 3 or later, pass `--outgroup-id` to skip the NCBI lookup. Use `--outgroup-id outgroup` if an outgroup genome was annotated in the original run. `--no-auto-outgroup` adds nothing there: an outgroup is only chosen in a run that annotates genomes (one that includes step 2).

`--keep` and `--discard` hold for the run they are given to, so give them again when you resume: a resumed run deletes the rarefaction inputs, for example, unless it is itself told to keep them. `output_roary/` is the exception. A resume leaves it in place when an earlier run of the folder was told to keep it (`--keep panaroo` or `--keep all`), because the alignment in it can otherwise only be made again by annotating and clustering the genomes.

A step can be skipped only while the files it reads are still on disk. Steps 5–7 read `pipeline_temp_<alignment>/` (the sorted alignment and the unrooted tree), which a run deletes when it finishes (unless a step 8 of the folder is unfinished, see below). Step 8 reads the rooted tree, the list of gene subsets (`rarefaction_genes.csv`) and the rarefaction inputs in `rarefaction_fastas_<alignment>/`, and those inputs are deleted after EcoSim unless you `--keep rarefaction`. So in a folder whose run finished, resume at step 4 (with the alignment) or at step 9 (to parse the results again). If the inputs of the step you start at are gone, the pipeline says which and stops before it deletes any earlier results. A start at step 8 on the shared tree is refused in the same way when the rarefaction inputs name other genomes than the rooted tree holds, as they do once the tree has been built again on another set of genomes (`were set up for other genomes than the rooted tree`). Start at step 7 then: it sets the rarefaction up for the tree that is there. A start at step 6 or 7 is refused when the tree it would go on with holds other genomes than the sorted alignment, as after a step 4 that was run again without the tree being built again (`holds other genomes than the sorted alignment`): start at step 5. And a start at step 8 with `--med`, or on the shared tree with `--fastbaps`, reads more than EcoSim does: the sorted alignment in `pipeline_temp_<alignment>/`, and for the rarefaction of the two methods Panaroo's gene coordinates (`core_alignment_header.embl`, beside the core alignment), by which the gene subsets are cut out of it. While either is missing the start is refused (`cannot start at step 8: the sorted alignment ... is missing ..., and --med reads it`, or `the gene coordinates ... are missing`), with the step to start at instead: step 4 for the sorted alignment and step 3 for the gene coordinates, or an earlier one where what that step reads is gone as well (Panaroo's core alignment for step 4, the annotations for step 3; a run deletes both unless `--keep core_alignment` or `--keep annotations` keeps them). Leaving the option out runs step 8 without the method.

Step 8 runs many EcoSim replicates, and one that gives no result does not stop it. A replicate EcoSim fails on is tried twice more. If it still has no result, the run prints a warning and goes on: the replicate's `ecotype_count` is blank in `rarefaction_counts.csv`, and the numbers of ecotypes are those of the other replicates. The log says why, and does not wait for the end of the step to do so: once the first replicate of a gene number has ended without a result, it prints the last lines EcoSim printed for that replicate (`gave no result in 3 tries. The last lines EcoSim printed for it:`), while the other replicates of the gene number are still running. Where EcoSim reported a helper program that failed, the lines are the stage it was in and that report, each once with how often it came. The same reason is not printed again at the next gene number. A replicate also counts as failed when EcoSim reports that a helper program did not run during its fit or demarcation: EcoSim exits normally all the same, and without its demarcation helper it saves every genome as its own ecotype.

Step 8 stops, with a non-zero exit status, in four cases. The first is that EcoSim cannot be started: the jar is missing, the Java compiler is missing or does not run, or `steps/EcoSimSteps.java` does not compile against the jar. Step 8 compiles that program before it removes anything, so in a run that starts at step 8 the results of an earlier run are still in the folder then (in a run that includes step 7, that step has removed them already). The second is that EcoSim cannot read the rooted tree or the genome names, so that no replicate is run. The third is that no replicate of the largest gene number gave a result, since the species' demarcation is chosen there. With `--rarefaction-fit once` every replicate depends on the one fit: if EcoSim gives no result for it, or a fit whose rates or likelihood are not finite numbers, no replicate has a number of ecotypes and the step stops in the same way. The fourth is that EcoSim cannot start one of its helper programs (`hillclimb`, `demarcation`, `npopCI`, `omegaCI` and `sigmaCI`, in the `bin/` folder of `ECOSIM_DIR`): the file is not there, may not be executed, or is built for another kind of machine. No replicate can give a result then, so the replicate that met it is not tried again and no other is started. The run prints what EcoSim said of the program (`EcoSim could not start one of its helper programs`) and chooses no demarcation, not even where replicates of the largest gene number have a result, as they do after an earlier start that was interrupted (`step 8 did not run every replicate`); where none has, its last line is the third case's. With `--rarefaction-fit once` it is the one fit that meets such a program: the step stops as in the third case, and the lines above its error give what EcoSim said of the program. In all four cases the rarefaction inputs and the rooted tree are **kept**, and so are the replicates that did finish. In the last three the results of an earlier run are gone: step 8 removes them before it runs the replicates (see step 8), so that the folder never shows an old result as this run's. Starting at step 9 instead is then no way on: in a folder with neither an EcoSim result nor an `ecotype_summary.csv` it stops and says that step 8 has not finished. It says the same after a step 7 that drew the gene subsets anew and no step 8, since step 7 removes the earlier results as well; where step 7 has not run in the folder at all, it says that and names `--start-step 7`. A start at step 10 in a folder where step 7 set the rarefaction up and step 8 gave no result is refused in the same way, before it removes anything (`step 8 has not finished. Start at step 8`): it would draw nothing, end as a finished run and delete the sorted alignment that steps 7 and 8 read.

`--start-step 8` then goes on from the replicates that were done: it says how many there are and runs only the others. The same holds for a step 8 that was interrupted. Interrupted with Ctrl-C, it ends at once: the replicates that were in EcoSim are not tried again, none that was waiting is started, and those that had finished are saved. Step 8 also saves its progress in `rarefaction_fastas_<alignment>/ecosim_runs/` as it goes, about twenty times during the run, at least once a minute while replicates finish, and after every gene number. A run that is ended without the chance of that last save (the window's **Stop** ends it so, as does a machine that goes down) therefore runs again only the replicates that finished after the last save, at most a minute's worth. A replicate is taken over only by a run that starts at step 8 with the same `--rarefaction-fit`, and only if it was made from what that run reads: the same rooted tree, genome names, gene subsets, EcoSim jar and helper programs. A start at step 8 that leaves `--rarefaction-fit` out runs its replicates the way the ones it finds were run, so `once` need not be given again: the run says that it goes on that way (`this start goes on that way`). Given the other value, it runs every replicate anew. `made_from.json` in that folder holds the `--rarefaction-fit` and a checksum of each of those files; of the helper programs they are the five that step 8 starts (`hillclimb`, `demarcation`, `npopCI`, `omegaCI` and `sigmaCI` in the `bin/` folder of `ECOSIM_DIR`), and no other file of that folder. After a tree that was built again, say, the run says that the replicates it found were made from another tree, other gene subsets or another EcoSim than this run's, or with the other `--rarefaction-fit`, and runs every replicate. Any run that includes step 7, such as the original command run again, draws the gene subsets again and reruns every replicate. The rerun need not repeat the `--replicates` of the first run: the gene subsets are the ones step 7 drew, and the whole core genome is run as often as step 7 drew subsets for a gene number, whatever `--replicates` the rerun is given (it says so when the two differ). Only where step 7 drew no random subsets at all does the rerun's own `--replicates` count. A step 8 that finishes removes that folder, so a later start at step 8 (possible with `--keep rarefaction`) runs every replicate anew. If EcoSim cannot compute a confidence interval of the chosen result, the result is saved without it and that interval is blank in `ecotype_summary.csv`; the ecotypes do not depend on it. `--gmyc` and `--med` belong to step 8 and run there after EcoSim's replicates, as does the rarefaction of `--fastbaps`, so a step 8 that stopped has not run them, and the rerun does. A step 8 can also be stopped after it has saved the species' result and before it is done, while one of those methods runs, say. A start at step 9 then finds a result and goes on with it, with a warning (`step 8 did not finish in this folder after it saved the species' result`): the other methods and their rarefaction, the clean-up of step 8's inputs and its settings in `run_parameters.json` are still to do. A run that ends in such a folder does not delete `pipeline_temp_<alignment>/` (`Kept: pipeline_temp_<alignment>/`), because the `--start-step 8` that completes the step reads the sorted alignment there for `--med` and `--fastbaps`. That start goes on from the replicates that are done, and once step 8 is complete a run that finishes deletes the folder as any other does.

With `--per-replicate-trees`, EcoSim's own command line runs every replicate, and one run that fails does stop the pipeline. If EcoSim fails on any run, the pipeline stops after step 8 with a non-zero exit status and the rarefaction FASTAs, their trees and the rooted tree are **kept**, so `--start-step 8` can pick up from there: results that already finished are reused and only the failed runs are repeated. A result is reused only if it is complete (it holds a hill-climb result and demarcated ecotypes) and was saved by the same EcoSim version as the jar now in use, and only by a run that starts at step 8: any run that includes step 7, such as the original command run again, rewrites the rarefaction FASTAs and redoes every EcoSim run. A run also counts as failed when EcoSim reports that its demarcation helper program did not run: it exits normally all the same and saves every genome as its own ecotype. If one of its confidence-interval helpers fails, the result is kept with a warning and that interval is blank in `ecotype_summary.csv`; the ecotypes do not depend on it. A run can also fail the same way on every rerun: EcoSim throws an exception on some very small trees, and a draw whose own tree step 7b could not build has none for step 8 to use (step 8 builds no trees, so only a start at step 7 can repair that). `--start-step 9` goes on without the failed runs. It summarises the results that exist and then removes the inputs step 8 had kept for the rerun (unless you `--keep rarefaction`), but it stops if the full core genome result is the one missing, because the plots and niche tests would show a rarefaction replicate in its place (that fallback is for `--no-full-core` runs). With a tree per replicate, `--gmyc` and `--med` run in step 8 whether or not an EcoSim run failed, as long as one succeeded.

### All options

```
python pipeline.py [OPTIONS]

Input (one required)
  --species TEXT           Species to download, e.g. "Bacillus subtilis"
  --csv-file PATH          Batch file: column 1 = species, column 4 = outgroup

Download (step 1)
  --sample-size INT        Distinct genomes to end up with (default: 200; more = longer runs, more memory)
  --oversample PERCENT     Extra assemblies to download, trimmed after clone collapsing (default: 15, so 200 becomes 230; 0 = off)
  --seed INT               Random seed (default: 42), for the genome sample and, later in the run, the trim to the sample size,
                           the rarefaction's gene subsets and the pick of the species' demarcation

Annotation / pan-genome (steps 2–3)
  -d, --db PATH            Bakta database (required when starting at step 1 or 2)
  --bakta-jobs INT         Genomes annotated in parallel (default: threads // 4)

Gene-content groups (steps 3b-3c; see "Gene-content groups")
  --split-gene-content [THRESHOLD]
                           Take the genomes that share under THRESHOLD (0.9 when no value is given) of the main group's
                           gene content out of this run, run Panaroo again on the main group, and give every divergent
                           group of at least 4 genomes a run of its own in <Species>__split_N/. Without this option the
                           groups are only reported, with a warning that says how many genomes are under 0.9
  --gene-content-measure {core,overlap,jaccard}
                           What "gene content shared" means (default: core)
  --gene-content-linkage {average,single,complete}
                           How the genomes are clustered for the grouping (default: average)

Outgroup / rooting
  --outgroup TEXT          Accession or species name to download as the outgroup
  --no-auto-outgroup       Don't auto-detect an outgroup
  --outgroup-id TEXT       Root on this exact leaf ID (overrides everything else)

Execution
  -w, --workdir PATH       Where per-species folders are created (default: .). No space anywhere in its full path
                           if the run includes step 3: Panaroo fails there, so such a run is refused at the start
  -t, --threads INT        Total threads for Bakta, Panaroo, tree building and EcoSim (default: 8)
  --start-step {1..10}     Step to start from (default: 1)
  --no-dedup               Keep every genome (skip clone collapsing in step 4)
  --clone-threshold FLOAT  Max per-site divergence for two genomes to count as clones (default: 1e-5; 0 = identical only)
  --mask-recombination     Mask recombination found by Gubbins in step 4 (needs the gubbins env)
  --no-double-precision    Build trees in single precision, as runs before this option did. That puts a floor of about
                           0.0005 under every branch and inflates EcoSim's ecotype count; it needs less memory (see step 5)
  --input-fasta PATH       Core alignment to use when starting at steps 4-7 (core_alignment_header.embl must be next to it)
  --setup-only             Create the folder structure and exit
  --stop-step {1..10}      Last step to run (default: 10). At 6 or earlier the tree uses every genome (e.g. --sample-size 890 --stop-step 6);
                           a run that goes further keeps at most 300 sequences (see step 4c)

Rarefaction (steps 7-9)
  --gene-counts N [N ...]  Numbers of core genes to draw, without replacement (default: 1 3 7 20 100 500); one the species has too
                           few core genes for is left out, and one given twice is drawn once. The whole core genome is one more level.
                           Read by step 7: a start at step 8 runs what step 7 drew
  --replicates INT         Random gene subsets per gene number (default: 100), and runs of the whole core genome. Each one is an
                           EcoSim run. The number is settled when step 7 draws the subsets: a start at step 8 keeps it, whatever
                           is given there (what is given counts there only when step 7 drew no random subsets)
  --rarefaction-fit {each,once}  How a replicate is run on the shared tree (default: each). each: EcoSim fits it anew and
                           demarcates it, without confidence intervals. once: the largest gene number is fitted once, and
                           every replicate reruns only the demarcation with that fit. The one fit's tolerance is kept, so at
                           gene numbers too short for the model to match the tree at that tolerance the count is EcoSim's
                           rule by clade size (see step 8). Not with --per-replicate-trees. A start at step 8 without the
                           option goes on the way the replicates of an interrupted step 8 were run
  --each-gene              At the 1-gene level, run every core gene once instead of random replicates (read by step 7)
  --no-full-core           Leave the whole core genome out of the rarefaction's levels. The species' demarcation is then chosen
                           among the replicates of the largest gene number, and the comparison with the full core is skipped.
                           Read by step 7: a start at step 8 runs the levels step 7 drew
  --per-replicate-trees    Build one tree per replicate (step 7b) and run EcoSim's own command line on each, instead of running
                           every replicate against the full core-genome tree (the default). With the default gene numbers and
                           replicates that is up to 600 trees and 601 full EcoSim runs: lower --replicates for such a run
  --shared-tree            Run every replicate against the full core-genome tree. That is the default in a run that includes
                           step 7; a run that starts at step 8 goes on with the per-replicate trees it finds unless this is given

Outputs (see "Outputs")
  --keep ITEM[,ITEM]       Also keep these (repeatable; "all" keeps everything). For this run only: give it again on a resume
  --discard ITEM[,ITEM]    Drop these defaults (repeatable; "all" drops every item, which leaves the tables that are always
                           kept: ecotype_summary.csv, rarefaction_counts.csv, clone_groups.csv and rarefaction_genes.csv stay
                           whatever is discarded). --keep wins

Optional analyses
  --ani                    FastANI all-vs-all on the genomes (step 2), then ANI within vs. between ecotypes
  --papers                 Each genome's BioProject and linked PubMed papers, with Claude summaries (ANTHROPIC_API_KEY)
  --niche                  Ecotype x host/niche/country association from BioSample metadata (ANTHROPIC_API_KEY), and the
                           same test repeated up the tree (see "Habitat association up the tree")
  --gene-content           Accessory genes associated with ecotype, and genes specific to one ecotype
  --gmyc                   GMYC delimitation on the full core-genome tree (needs R, see below)
  --med                    Minimum Entropy Decomposition on the core alignment (adapted to one row per genome; see steps/med.py),
                           and in step 8 its number of nodes on the rarefaction's gene subsets (not with --per-replicate-trees).
                           Needs the sorted alignment that step 4 writes (pipeline_temp_<alignment>/, which a run that
                           finishes deletes)
  --adaptml                AdaptML habitats/populations from the tree and the --niche labels (re-implementation; see steps/adaptml.py)
  --subtree-ecosim         EcoSim again on the subtree below each well-supported node (about 21 more EcoSim runs), to say
                           how good each node is as the base of an ecotype analysis (see "EcoSim below well-supported nodes")

Other delimitation methods, beside EcoSim (steps/delimitation.py; output in <species>/delimitation/)
  --treecluster [T ...]    TreeCluster max_clade on the rerooted tree, one clustering per threshold T
                           (substitutions/site); without values the ladder 0.001 0.003 0.01 0.03
  --fastbaps               fastbaps (BAPS) populations from the core alignment, and in step 8 its number of clusters on the
                           rarefaction's gene subsets (not with --per-replicate-trees; needs R with the fastbaps package)
  --mptp                   mPTP on the rerooted tree (needs mptp)
  --poppunk                PopPUNK strain clusters from the assemblies, in step 2 (needs poppunk)
  --popcogent              PopCOGenT gene-flow units from the assemblies, in step 2 (needs a PopCOGenT checkout)
```

`--niche` and `--adaptml` need an Anthropic credential: `ANTHROPIC_API_KEY`, set in the shell or in a `.env` file in the repository folder. The pipeline looks for it when it starts and stops at once without one, instead of finding out after step 10. `--papers` only prints a warning, because its BioProject and paper tables are written without the summaries.

The other delimitation methods are checked at the start in the same way, each only when the step that runs it is in the run: `--poppunk` needs `poppunk` and `--popcogent` its four variables (step 2), `--treecluster` needs `TreeCluster.py` and `--mptp` needs `mptp` (step 6), `--fastbaps` needs `Rscript` and the fastbaps package in the R that it starts (step 6, and step 8 for its rarefaction, which is run on the shared tree only), and `--gmyc` needs `Rscript` with `ape` and `splits` (step 8). A run that asks for a method whose tool is missing stops at once, rather than print one warning when it reaches that step, hours in: for the two step-2 methods the genomes they need are deleted straight after. An R without the fastbaps package counts as missing: the run is refused with the path of the `Rscript` it found (`--fastbaps needs R with the fastbaps package`; see the `PATH` line below). With `--per-replicate-trees` only step 6 runs fastbaps, so such a run is refused when step 6 is not in it, because the option would do nothing (`its rarefaction in step 8 is not run with --per-replicate-trees`). Java is looked for at the start too. A run that includes step 8 stops at once without `java`, whichever tree mode it uses, and one on the shared tree also without the compiler, `javac` (see [Requirements](#requirements)). A start at step 8 with neither tree option may find per-replicate trees to go on with, so it is not asked for the compiler until step 8, which stops before it removes anything if EcoSim cannot be started.

Each method writes `<method>_membership.csv` in `ecotype_membership.csv`'s columns. TreeCluster writes one
file per threshold (`treecluster_t0.01_membership.csv`). With `--niche`, every method's clusters are tested
against host, niche and country beside EcoSim's ecotypes; the same goes for GMYC's and MED's.
The tests are in `method_niche_association.csv` and the counts behind them in `method_niche_crosstab.csv`,
both in the EcoSim output folder. PopPUNK, PopCOGenT and fastbaps run on the ingroup only, since an outgroup's
distances would set their thresholds. With the *C. muridarum* outgroup in its alignment, fastbaps split 23
*C. trachomatis* genomes 22 + 1; without it, it found 4 populations, which refine PopPUNK's 3 lineages.
MED and fastbaps read the alignment, so step 8 also counts their clusters on the rarefaction's gene subsets
(see step 8); the methods that read only the tree or the assemblies are not rarefied.
The tools are not in `environment.yml`; they need their own
conda environments, added to the end of `PATH` so they don't hide the pipeline's own Python:

```bash
mamba create -n delimitation -c conda-forge -c bioconda poppunk treecluster "setuptools<81"   # PopPUNK 2.7 imports pkg_resources
mamba create -n fastbaps -c conda-forge -c bioconda r-fastbaps
export PATH="$PATH:$HOME/miniforge3/envs/delimitation/bin:$HOME/miniforge3/envs/fastbaps/bin"
```

The `delimitation` environment takes about 2.6 GB. Bioconda has no Apple Silicon (osx-arm64) build of
r-fastbaps; on those Macs, put `CONDA_SUBDIR=osx-64` before the second command to install the Intel build,
which runs under Rosetta.

The pipeline starts the first `Rscript` on `PATH`. Another R that is installed comes before the `fastbaps`
environment in the line above, and if it lacks the package a run with `--fastbaps` is refused at the start.
Put the fastbaps environment's `bin` folder before any other R on `PATH` then, as the message says, or
install fastbaps in the R that comes first. `--gmyc` starts the same `Rscript`: a run with both options
needs one R that has fastbaps, `ape` and `splits`.

`--gmyc` needs `Rscript` with the `ape` and `splits` packages; they are not in `environment.yml`:

```bash
Rscript -e 'install.packages(c("ape", "paran")); install.packages("splits", repos="http://R-Forge.R-project.org")'
```

To start a run from an NCBI link (taxonomy or genome page, taxid, or accession) instead of a species name: `python run_from_link.py <link> -d <bakta_db> [pipeline options]`.

---

## How the pipeline works

| # | Step | What happens |
|---|---|---|
| 1 | **Download** | Lists every *chromosome* or *complete* GenBank (`GCA_`) assembly for the species and draws a random sample of `--sample-size` plus `--oversample` percent (230 by default) with a fixed seed, so the same seed always gives the same genomes. Then downloads the `.fna` files. |
| – | **Outgroup** | Uses `--outgroup` if given. Otherwise it is measured, by the rule `fill_outgroups.py` uses: the type strain of every other species in the genus is compared by FastANI to a sample of the downloaded genomes, and the closest one whose ANI to every ingroup genome is below the lowest ingroup-to-ingroup ANI is chosen. If none qualifies the run stops: pass `--outgroup`, or `--no-auto-outgroup` to run without one. The outgroup is annotated alongside the other genomes and appears in the alignment as `outgroup`. |
| 2 | **Bakta** | Annotates every genome, several at a time. A run that starts at step 1 annotates at most the number it downloads plus the outgroup (231 by default); a run that starts at step 2 or 3, such as a local genome folder or a resume, annotates and clusters every genome present. If that leaves more than 300 sequences for a run that goes on to EcoSim, step 4c cuts them to 300. Non-coding RNA searches and plots are skipped because Panaroo only uses coding genes. Genomes Bakta fails on are named in a warning and left out; if it fails on the outgroup, or on every genome, the run stops here with the genomes and finished annotations kept. Start again at step 2 then (the same command with `--start-step 2`): that annotates only the genomes still without an annotation. A rerun from step 1 would draw the sample again, and the draw changes whenever NCBI's list of assemblies has. If it is the outgroup that Bakta cannot annotate at all, give another with `--outgroup`. To go on without one, delete `input/outgroup.fna`, leave out `--outgroup` and add `--no-auto-outgroup`. |
| 3 | **Panaroo** | Builds the pan-genome in `strict` clean mode and a core-gene alignment with MAFFT (`core_gene_alignment.aln`). Panaroo's core includes the outgroup, so `pangenome/core_gene_counts.csv` also reports the ingroup-only core (genes in ≥95% of ingroup genomes) and how many of those the outgroup shares. The step ends with a `Dataset:` line in the log (genomes in the pangenome, gene families, core genes and the share of genomes that defines them), followed by `WARNING: small core genome` when there are fewer than 1,000 core genes: the tree and the ecotypes then rest on less sequence, and rarefaction has fewer genes to draw from. The same counts are saved as `pangenome/dataset_counts.json`, whatever `--keep` says, for [the interactive page](#the-interactive-page). |
| 3b | **Gene-content groups** | Groups the ingroup genomes by the genes they carry, from Panaroo's presence/absence table, and writes `gene_content_similarity.csv`, `gene_content_groups.csv` and `gene_content_note.txt` into the species folder. If some genomes share under 90% of the main group's gene content, a warning says how many; they stay in the run unless `--split-gene-content` is given. See [Gene-content groups](#gene-content-groups). |
| 3c | **Panaroo again** | Only with `--split-gene-content`, and only when genomes were taken out: Panaroo runs once more on the main group (and the outgroup) alone, so that the core genes are those of the genomes that stay. Each group taken out that has at least 4 genomes is run on its own, from step 3, after this species' run has finished. |
| 4 | **Sort** | Checks that all sequences are the same length, moves the outgroup to the top of the alignment and puts the other genomes in name order. Panaroo writes them in a different order on each run, and the next steps depend on that order. |
| 4b | **Collapse clones** | Genomes whose core alignments differ at no more than 10⁻⁵ of sites (`--clone-threshold`; 0 means identical only) are collapsed to one representative. A gap against a base counts as a difference. Groups are built greedily in alignment order: each genome joins the closest representative within the threshold, so members are within the threshold of their representative (and at most twice it of each other). `clone_groups.csv` records each genome's differences from its representative. The root genome is never collapsed, and genomes identical to it form their own group, because EcoSim never places the outgroup in an ecotype. Identical sequences give EcoSim zero-length branches and extra taxa without adding information. Every genome is listed in `clone_groups.csv`, and collapsed genomes get their representative's ecotype in the parsed results. `--no-dedup` turns this off. |
| 4c | **Trim to sample size** | If more than `--sample-size` representatives remain, a seeded random pick cuts them down to that number, plus the outgroup. A dropped representative's clones go with it and leave `clone_groups.csv`. Skipped with `--oversample 0`, `--no-dedup` or `--input-fasta`, and in a run that starts after step 1: a resume keeps every genome the earlier run downloaded. Whatever those options say, a run that goes on to EcoSim (one that does not stop at step 6 or earlier) is held to 300 sequences by the same pick: the root and 299 others. The tree step builds on no more than 300, and would otherwise leave out the genomes with the highest accession numbers while the rarefaction inputs and `clone_groups.csv` kept them, so that they reached EcoSim and got no ecotype. A run that stops at step 6 or earlier keeps every genome. Resumed with more than 300 sequences, a start at step 5, or at step 6 or 7 with `--per-replicate-trees`, is refused, because it would build a tree on only part of the set: start at step 4 to have the set cut. A start at step 6 or 7 on the shared tree builds no tree, and gives EcoSim every genome of the tree that is there. |
| 4d | **Mask recombination** | Only with `--mask-recombination`. [Gubbins](https://github.com/nickjcroucher/gubbins) finds stretches of each branch whose SNP density marks them as imported by recombination, and they are replaced by gaps, leaving the clonal frame that EcoSim's model assumes. Gubbins reads where SNPs sit along the genome, and Panaroo concatenates core genes in file-name order, so the genes are first put back in the order they sit in one reference genome (Bakta locus tags count along the chromosome; the genome placing the most core genes is used), and Gubbins's blocks are mapped back afterwards. Only the ingroup goes to Gubbins (VeryFastTree as its tree builder, `--filter-percentage 100` so no genome is dropped, and the run stops if one is missing from its tree); the outgroup is another species, whose long branch is where false positives are likeliest, and is left unmasked. Masking happens after clone collapsing. EcoSim bins on the tree and VeryFastTree treats gaps as missing data, so a masked site counts as unknown rather than as a difference. Writes `recombination_masking.csv`, `recombination_predictions.gff` and `recombination_per_branch.tsv`. A restart reuses Gubbins's results for an identical alignment. |
| 5 | **Tree** | Builds a maximum-likelihood tree with VeryFastTree (`-nt -gtr -gamma -double-precision`) on all threads, with SH-like local support values (0 to 1, not bootstrap percentages; see [Node support on the tree](#node-support-on-the-tree)), saved as `full_core_tree_support.nwk`. The per-replicate trees of `--per-replicate-trees` skip support (`-nosupport`). The tree is built in double precision because a single-precision build cannot hold a branch shorter than about 0.0005 substitutions per site, and writes every shorter one at that length. On a two-megabase alignment that is a thousand substitutions, so genomes a handful of substitutions apart come out as far apart as genomes a thousand apart, and EcoSim, which reads its clusters off the branch lengths, reports too many ecotypes. `--no-double-precision` builds with that floor, as every run before this option did. A tree file shows which it is: nine decimals in double precision, five in single. A cached tree of the other precision is built again, a start at step 6 or 7 on one is refused (start at step 5), and a start at step 8 on one warns. The builder is chosen for that: VeryFastTree if it is installed, otherwise the builder that sits beside EcoSim's helper programs (a VeryFastTree in `tools/bin`; on Linux and Intel Macs EcoSim's own FastTree, which `tools/build_ecosim_linux.sh` compiles in double precision). A single-precision FastTree on the `PATH` is passed over, and the run says so. Only a machine with no other builder is stopped, when the run starts. |
| 6 | **Reroot** | Roots the tree on the outgroup with Biopython. GCA/GCF accession variants are matched automatically. Support values are dropped from the rooted tree file, because rerooting leaves the ones near the root on the wrong branches; the figures put each value back on its own branch by matching it to the unrooted tree. Branch lengths are written with ten decimals, so the short branches of a double-precision tree reach EcoSim as they were built (five decimals would write every branch under ten substitutions in two megabases as zero). `--stop-step 6` stops here. |
| 7 | **Rarefaction** | Draws the gene subsets: by default 100 random subsets at each of 1, 3, 7, 20, 100 and 500 core genes (change with `--gene-counts` / `--replicates`; `--each-gene` takes every core gene once at the 1-gene level). A subset is made of whole core genes drawn at random without replacement. All subsets come from one random stream seeded by `--seed`, so the same seed draws the same subsets from the same alignment again. A gene number larger than the number of genes there are to draw from is left out, with a note in the log, and one given twice is drawn once. If that leaves nothing to run (every gene number is left out, and `--no-full-core` leaves out the whole core genome), step 7 stops with an error before it removes anything: the inputs and results of an earlier run stay as they were. Otherwise it replaces the earlier run's rarefaction inputs and, once the new subsets are written, removes that run's EcoSim results, stored replicates and `rarefaction_counts.csv`, which belong to the earlier subsets, and with them everything else that step 8 removes of an earlier run (see step 8): the summary, the membership and the other tables made of those results, and the plots. Left in place they would pass at step 9 for the results of a step 8 that has not run yet, so a start at step 9 straight after such a step 7 stops and says that step 8 has not finished. Gene boundaries come from Panaroo's `core_alignment_header.embl`, which must sit next to the alignment (checked before step 4 starts). Genes that are all gaps in any genome, which is how Panaroo pads a gene a genome lacks, are not sampled. With `--mask-recombination` the draws come from the masked alignment, so a gene Gubbins masks entirely in some genome leaves the pool too (step 4d logs how many). `rarefaction_genes.csv` lists the genes of each subset and the length of their alignment. The whole core genome (every core gene) is one more level, the largest, listed there as `full_core_genome`; `--no-full-core` leaves it out. No sub-alignment is written: on one tree a subset matters to EcoSim only through its length (see step 8), so step 7 writes only the list of genome names that EcoSim reads, `rarefaction_fastas_<alignment>/genome_names.fasta`. With `--per-replicate-trees` it writes a sub-alignment for every subset instead, and step 7b builds a tree for each. |
| 8 | **EcoSim** | Runs Ecotype Simulation for every replicate on the step-6 full core-genome tree: once for each gene subset, and for the whole core genome as often as step 7 drew subsets for a gene number (100 by default). A gene number that takes every core gene of the alignment is the whole core genome, so its subsets are not run a second time (with `--no-full-core` they are). EcoSim's own command line always runs the fit, three confidence intervals and the demarcation together. Step 8 needs hundreds of demarcations and no interval, so it compiles a small Java program (`steps/EcoSimSteps.java`) against `ecosim.jar` that runs EcoSim's steps one at a time. This is why step 8 needs the Java compiler, `javac`. It compiles the program first, and only then removes what an earlier run left in the results folder: the result files, `ecotype_summary.csv`, `ecotype_membership.csv`, `ecotype_tree_support.csv`, the rarefaction's tables and stored replicates, the tables of `--niche`, `--ani` and `--gene-content`, and the `ecotype_plots/` folder. A step 8 that cannot start EcoSim therefore removes nothing, and one that ends without the species' result leaves no earlier result in its place. With `--rarefaction-fit each` (the default) every replicate is fitted anew and demarcated. With `once`, the largest gene number is fitted once (the whole core genome, unless `--no-full-core`), and every replicate reruns only the demarcation with that fit, its two rates converted to the replicate's alignment length. The fit's tolerance (EcoSim's precision, the `criterion` column) is kept for every replicate. Where a replicate's alignment is too short for the model to match the tree at that tolerance, the demarcation has no likelihood to go by and splits the clades by size alone (the fit's `npop` times the clade's share of the genomes), so the replicates of such a gene number all give about the same number of ecotypes: there the figure shows EcoSim's size rule, set by the one fit, and not a test of the model. With `once`, a replicate's `criterion`, `likelihood`, `fit_ok`, `npop`, `omega` and `sigma` in `rarefaction_counts.csv` are also those of the one fit (the two rates converted to its length), not something measured for that replicate. `--threads` replicates run at a time. The log says how far the replicates are and, after each gene number, how many replicates gave each number of ecotypes. A replicate EcoSim fails on is tried twice more; one that still has no result only gets a warning, and the log gives EcoSim's last lines for the first such replicate of a gene number. If EcoSim cannot start one of its helper programs, no replicate can give a result, and step 8 stops without running the rest (for both see [Resuming](#resuming)). Step 8 then chooses the species' demarcation among the replicates of the largest gene number, has EcoSim compute its three confidence intervals and saves it as `full_core_genome_results.xml` (how it is chosen is described below the table). Every replicate is saved with its ecotypes in `rarefaction_replicates.jsonl.gz`. `--gmyc` and `--med` run here too. MED and fastbaps read the alignment, so with `--med` or `--fastbaps` step 8 also counts their clusters on the same gene subsets, once each, and once on the whole core genome. They take the gene subsets from the rarefaction and nothing from EcoSim's results: each number is the method's own answer on the alignment columns of a subset's genes, so for them the genes that were drawn matter, and not only their length. More genes give them more variable sites to split on, so their numbers can keep rising with the gene number and need not settle as EcoSim's do. The whole core genome's level is not only more genes either: it holds the genes that some genome lacks, which step 7 never draws, and both methods read them there (to MED a gap is a character like any other). The log says how many genes that is (`are in no gene subset`). fastbaps takes as a site only a variant that two or more genomes share: for a gene subset without such a site its number is 1, and for one with exactly one such site it gives no number, which leaves blanks in `rarefaction_counts.csv` and fewer runs in its panels at small gene numbers. If one of these rarefactions fails, the run prints a warning of its own (`the rarefaction of MED failed` or `the rarefaction of fastbaps failed`) and goes on, and the method's own result is kept. Methods that read only the tree are not rarefied, and with `--per-replicate-trees` neither are MED and fastbaps: step 8 says so (`With a tree per replicate the rarefaction is EcoSim's alone`). With `--per-replicate-trees`, EcoSim's own command line (6 GB heap) runs each sub-alignment on its own tree instead, with its fit, confidence intervals and demarcation, and the full core genome once: that run is the species' result, and every replicate keeps a result file. Per-replicate trees left by an older run are deleted by a step 7 on the shared tree. A start at step 8 goes on with such trees if it finds them, unless `--shared-tree` is given: that deletes them and reruns every replicate on the one tree. |
| 9 | **Parse** | Counts the demarcated ecotypes of the species' result and writes `ecotype_summary.csv` (one row), plus `ecotype_membership.csv` listing which genome is in which of its ecotypes (clones expanded). `rarefaction_counts.csv` gets a row for every rarefaction replicate with the number of ecotypes it gave, blank for a replicate without a result. Its `fit` column says how the replicate was run (`each`, `once`, or `own_tree` with `--per-replicate-trees`), `chosen` marks the species' demarcation, and `method` is `ecosim`, or `med` or `fastbaps` for those methods' counts on the same gene subsets. Step 9 then compares every replicate, as step 8 stored it in `rarefaction_replicates.jsonl.gz`, with the species' result: `rarefaction_comparison.csv` (per replicate), `rarefaction_by_gene_count.csv` (per gene number, with the number of ecotypes that occurs most often in `modal_ecotypes` and the replicates that gave it in `modal_replicates`) and `ecotype_support.csv` (how often each of the species' ecotypes is recovered exactly at each gene number). The runs of the whole core genome are the last level of these three tables: the first two list them under the number of its genes, and in `ecotype_support.csv` their column is `support_all` (a gene number's is `support_g<genes>`). One of those runs is the species' result itself. It keeps its row in `rarefaction_comparison.csv` and is counted among its level's replicates and numbers of ecotypes in `rarefaction_by_gene_count.csv`, but a result is not compared with itself: that level's `mean_adjusted_rand_index` and `mean_full_core_ecotypes_recovered`, and `support_all`, are those of the other runs of the whole core genome. Where there is no other run the two averages are blank and the column is absent. With `--no-full-core` the three tables are not written. `ecotype_summary.csv` also carries EcoSim's own confidence intervals for npop (number of ecotypes), omega and sigma, and `ecotype_tree_support.csv` gives the SH-like support of each full-core ecotype's clade. `ecotype_summary.csv` also says how well each run fitted: `criterion` is the fit tolerance EcoSim ended at (it starts at 1.50x and loosens it to 2.00x, then 5.00x, while the fit has zero likelihood), `likelihood` is the likelihood it reached there, and `fit_ok` is `False` when that likelihood is zero or npop, omega or sigma is not a finite number. EcoSim saves a result and demarcates ecotypes even then, and step 9 prints a warning when a result file in the folder is such a run, and another that says for how many of the rarefaction replicates EcoSim found no fit. `rarefaction_counts.csv` has the same three columns for every replicate. Replicates that did not fit are **not** left out of the averages or the support values: `rarefaction_comparison.csv` repeats `criterion` and `fit_ok` for each replicate, and `rarefaction_by_gene_count.csv` counts them per gene number in `failed_fits`. Step 9 stops with an error in a folder where step 8 has not finished, which it knows by there being neither an EcoSim result nor an `ecotype_summary.csv` (see [Resuming](#resuming)): that is the folder a stopped step 8 leaves, and the one a step 7 leaves once it has drawn the gene subsets anew. Where step 8 saved the species' result and was stopped before its end, a start at step 9 goes on with that result and warns that step 8 did not finish (see [Resuming](#resuming)). Where the result of a run on the shared tree is there but its stored replicates are gone, it says so and leaves the rarefaction's tables as they are, since there is nothing to make them from again. It knows such a folder by the `chosen` mark in `rarefaction_counts.csv`, which it reads whatever its case, so a table that a spreadsheet program saved again (`TRUE`) keeps its mark; a file of that name that cannot be read as a table counts as one without a mark. Where both were discarded (`--discard ecosim_xml`), it finds nothing to parse and leaves every table as it is, and says so (`There is no EcoSim result file in ...`). With `--per-replicate-trees` every replicate has a result file of its own, so `ecotype_summary.csv` and `ecotype_membership.csv` have its rows as well. On the shared tree step 9 also writes `ecotype_bootstrap.csv`, the ecotype bootstrap: for every group of strains that was one ecotype in one of the runs of 500 genes (the largest drawn gene number where 500 was not drawn), in how many of those runs it was. With `--no-full-core` the species' result is one of those runs and is left out of the count. |
| 10 | **Plot** | Draws the tree of the species' result (the full core genome's; with `--no-full-core` the chosen replicate's; with `--no-full-core` and `--per-replicate-trees` the tree of every replicate with the most genes) with every ecotype in its own color and each branch's support value beside it (`ecotype_plots/*.png`), plus an iTOL `TREE_COLORS` file per tree for the [iTOL](https://itol.embl.de) viewer, and a pie chart of genomes per ecotype (`*_pie.png`) in the same colors, and an interactive tree (`*_interactive.html`, opens offline in any browser) whose tips show ecotype, clones and any `--niche` / `--papers` metadata, with links to NCBI and PubMed. The rarefaction figure, `rarefaction_ecotype_counts.png`, has one panel per gene number, the fewest genes at the top and the whole core genome at the bottom. In each panel a black bar stands on every number of ecotypes that occurred, as tall as the number of replicates that gave it, except that no bar is drawn lower than one point of the page, so that a single run among hundreds still shows (the exact numbers are in `rarefaction_counts.csv`). All panels have the same categories and the same height scale, so they can be read against one another. A panel whose gene number has a single run with a result, as the whole core genome has for MED and fastbaps, names that run's number above the panel as well (`Whole core genome (880 genes): 16 (one run)`). The heights are marked in whole numbers. Every bar has its number of ecotypes under it where there is room; where there is not, the numbers are turned on their side, and if they still run into one another only every few bars are named, starting with each panel's most frequent number. The figure is at most 20 inches wide, however many numbers occurred. A gene number of which no replicate gave a result has no panel. `--med` and `--fastbaps` get a figure of the same kind for their numbers of clusters (`rarefaction_ecotype_counts_med.png`, `rarefaction_ecotype_counts_fastbaps.png`). The interactive tree has the same panels in its **Rarefaction** view, which also names the most frequent number at each gene number (for a gene number with a single run, that run's number), lists a gene number that gave no result, and says how the replicates were run and, for a run on the shared tree, that the demarcation the page shows is that of one replicate. Under the numbers of MED and of fastbaps it says that they are the method's own answer on the columns of each subset's genes and need not settle as Ecotype Simulation's do. If `rarefaction_counts.csv` is not the table step 9 writes, the figure is not drawn, the page is written without that view, and the log says so. A table that a spreadsheet program saved again is still read (with a byte-order mark before its first column, or `TRUE` for `True`). When step 9 wrote `ecotype_support.csv`, two more figures of the full core result show each ecotype's rarefaction support: `*_summary.png` (one wedge per ecotype) and `*_tracks.png` (the whole tree beside data tracks). Their last column, `all`, is the support among the other runs of the whole core genome (`support_all`), as their header says; the interactive page shows the same column beside its ecotypes. The page also gives the dataset's numbers at the top (see [The interactive page](#the-interactive-page)). Each figure carries one line on how far to trust it, and the step ends by writing `CONFIDENCE.md` and `confidence_notes.csv` (see [How far to trust the results](#how-far-to-trust-the-results)). |

**What a rarefaction replicate is.** The procedure follows the lab's *Bacillus* genome paper (its Figure 4; its scripts are in [Bacillus-Genomes](https://github.com/Jocelyn0830/Bacillus-Genomes), the rarefaction in [`Rare.sh`](https://github.com/Jocelyn0830/Bacillus-Genomes/blob/main/rarefaction/Rare.sh)), with two differences in how a replicate is run: the genes of a subset are drawn without replacement, and no confidence interval is computed for a replicate, only for the one result that is kept. The gene numbers, the number of replicates and the rule for which genes can be drawn (step 7) are this pipeline's own. Every replicate runs on the same tree. EcoSim reads its sequence-identity levels off the tree and never the sequences, so a gene subset changes only the alignment length EcoSim is told. The length enters EcoSim's model twice: the finest identity level, 1.0, is replaced by 1 − 1/(2 × length), and the model counts time in whole substitutions over the sequence, so divergence comes in steps of about 1/length. With few genes the model therefore cannot tell apart genomes that the tree does, the fit can end at a looser tolerance (the `criterion` column), and the demarcation can come out differently. Which genes were drawn, beyond their total length, has no effect. EcoSim seeds its own random numbers, so two runs of the same replicate can differ. The runs of the whole core genome all have the same input and show that spread. With `--rarefaction-fit once` the replicates are not fitted: each reruns the demarcation with the one fit and its tolerance, and at gene numbers too short for the model to match the tree at that tolerance the demarcation splits the clades by size alone, so the replicates of such a gene number all give about the same number and say little about the model (see step 8). For MED and fastbaps, which read the alignment, the genes that were drawn do matter (see step 8). `--per-replicate-trees` gives every replicate a tree built from its own genes instead (see [Performance tuning](#performance-tuning)).

**How the species' demarcation is chosen.** It is one replicate of the largest gene number: the whole core genome, or with `--no-full-core` the largest gene number that was drawn. Step 8 takes the number of ecotypes that occurs most often among that level's replicates (of several numbers that tie, the smallest). Among the replicates that gave it, it picks one at random, seeded by `--seed`: the same seed picks the same one from the same replicates. A replicate EcoSim found a fit for is preferred to one it did not. EcoSim then computes the three confidence intervals of that replicate's fit, and the result is saved as `full_core_genome_results.xml` (with `--no-full-core`, under the replicate's own name, for example `sim_species_g500_t17_results.xml`). The tree figures and `ecotype_membership.csv` show this one result.

**How the root is chosen, in order of priority:** `--outgroup-id` → the downloaded outgroup genome → the species' RefSeq reference genome (a proxy for the type strain), if it is among the sampled genomes → the sequence whose accession number is largest. An `--outgroup-id` or downloaded outgroup that is not in the alignment stops the run at step 4.

---

## Outputs

Each species gets its own folder, `<workdir>/<Species_name>/`. Intermediates are deleted once the next step has used them, to keep disk use down on large batches. **What is kept is set with `--keep` and `--discard`** (or the **Outputs to keep** checkboxes in the window):

| Item | Default | What it keeps |
|---|---|---|
| `genomes` | deleted after Bakta | `input/*.fna` |
| `annotations` | deleted after Panaroo | `intermediate_bakta/<accession>/` |
| `pangenome` | **kept** | `pangenome/gene_presence_absence.csv`, `.Rtab`, `gene_presence_absence_roary.csv`, `summary_statistics.txt` |
| `core_alignment` | deleted at the end | `pangenome/core_gene_alignment.aln` + `core_alignment_header.embl`. A later `--start-step 4` finds it there |
| `panaroo` | deleted at the end | the whole `output_roary/` folder. Once a run has kept it, a later resume leaves it too (see [Resuming](#resuming)) |
| `rerooted_tree` | **kept** | `rerooted_trees/<Species name>.nwk`, the rooted full core-genome tree |
| `rarefaction` | deleted after EcoSim | `rarefaction_fastas_<alignment>/`: the list of genome names that EcoSim reads (`genome_names.fasta`). With `--per-replicate-trees`, the sub-alignments, which take many times the space of the alignment (see [Performance tuning](#performance-tuning)), and their trees in `rarefaction_trees_<alignment>/` |
| `ecosim_xml` | **kept** | EcoSim's raw results: the species' result (`full_core_genome_results.xml`) and `rarefaction_replicates.jsonl.gz`, which holds every replicate's ecotypes. With `--per-replicate-trees`, an XML per replicate. Needed to rerun steps 9–10 |
| `ecotypes` | **kept** | `ecotype_membership.csv` and the three full-core comparison tables |
| `tree_plots` | **kept** | the tree figures and the rarefaction figure in `ecotype_plots/`, the iTOL color files and the interactive page |
| `pie_charts` | **kept** | `ecotype_plots/*_pie.png` |

`ecotype_summary.csv`, `rarefaction_counts.csv`, `clone_groups.csv` and `rarefaction_genes.csv` are always kept: no `--discard` removes them, and a run given `--discard all` begins with `Keeping: only the tables that are always kept (ecotype_summary.csv, rarefaction_counts.csv, clone_groups.csv, rarefaction_genes.csv)`. A step that is run again still replaces its own: step 8, for one, removes the earlier run's `ecotype_summary.csv` and `rarefaction_counts.csv` before it runs the replicates, and so does a step 7 that draws the gene subsets anew. `CONFIDENCE.md` and `confidence_notes.csv` are always written ([How far to trust the results](#how-far-to-trust-the-results)), and so are these files in the species folder itself: `step_timings.csv` ([Step timings](#step-timings)), `pangenome/dataset_counts.json`, and the three gene-content reports `gene_content_similarity.csv`, `gene_content_groups.csv` and `gene_content_note.txt` ([Gene-content groups](#gene-content-groups)). `pipeline_temp_<alignment>/` (sorted FASTA, unrooted tree) is deleted when a run finishes step 10, except while a step 8 of the folder is unfinished (see [Resuming](#resuming)); a run that stops earlier or fails keeps it so it can be resumed, and the tree in it is reused only while the sorted FASTA is unchanged and the precision asked for is the one it was built in. Every run also writes `run_parameters.json` with its settings and the kept/discarded items.

A resume (`--start-step 2` or later) does not replace `run_parameters.json`: it is added to the file's `invocations` list with its own settings, software versions and start and stop steps. The settings at the top are the ones the data in the folder was made with. A resume leaves there what belongs to the steps it skips, such as the sample size and seed of step 1, and as it finishes a step it puts that step's settings there: the Bakta database, `--ani`, `--poppunk` and `--popcogent` (step 2, which also settles `outgroup`), the clone threshold, `--no-dedup`, `--mask-recombination` and `--outgroup-id` (step 4), the tree's precision (`double_precision`, step 5; a record without it is from a run before the option, whose tree is single precision), the tree-based methods (step 6), the gene counts, replicates, `--each-gene`, `--no-full-core` and the tree mode (step 7), and `--gmyc`, `--med` and `--rarefaction-fit` (step 8). Step 8 also puts there what it settled itself and the options do not say: the tree mode it ran in (`shared_tree` is true or false after step 8, also in the entry of a start that was given neither tree option), `fastbaps` once it has stored fastbaps's numbers for the gene subsets, its own `replicates` where the list of gene subsets holds no random subsets, so that this number set how often the whole core genome was run, and the way it ran the replicates on the shared tree (`rarefaction_fit`, also in the entry of a start that left the option out and went on the way an interrupted run's replicates were run). A resume does not put its `--seed` at the top: one that draws the gene subsets (step 7) or picks the species' demarcation (step 8) with another seed lists it in its own invocation only. The other entries at the top (`started`, `threads`, `kept`, `software` and the analyses that run after step 10) stay those of the run that began the record; every invocation lists its own. A start at step 2 on genomes that step 1 did not draw, as from the window's Local genome folder mode, begins a new record. Step 1 also saves the assemblies it drew, and how many NCBI listed at the time, in `sampled_accessions.json`.

```bash
python pipeline.py --species "Bacillus subtilis" --db bakta_db/db --keep core_alignment   # defaults + the alignment
python pipeline.py --species "Bacillus subtilis" --db bakta_db/db --discard all --keep rerooted_tree,ecotypes
python pipeline.py --species "Bacillus subtilis" --db bakta_db/db --keep all               # keep every intermediate
```

`<alignment>` is the alignment file name without its extension, which is `core_gene_alignment` in a normal run.

The final results folder contains:

```
ecosim_output_core_gene_alignment/
├── full_core_genome_results.xml      # the species' result: the run of the whole core genome that step 8 chose
├── rarefaction_replicates.jsonl.gz   # every rarefaction replicate with its ecotypes, one JSON object per line (gzip)
├── rarefaction_counts.csv            # one row per replicate with the number of ecotypes it gave:
│                                     #   method,level,gene_count,trial,file,alignment_bp,ecotype_count,criterion,likelihood,fit_ok,npop,omega,sigma,fit,chosen
├── ecotype_summary.csv               # file,ecotype_count + EcoSim npop/omega/sigma and their confidence intervals,
│                                     #   then criterion,likelihood,fit_ok (how well EcoSim fitted that run); one row, the species' result
├── ecotype_tree_support.csv          # SH-like support of each full-core ecotype's clade, then confidence,confidence_note
├── full_core_tree_support.nwk        # step-5 tree (unrooted) with support values
├── ecotype_ani.csv                   # --ani: ANI within vs. between ecotypes (+ to the outgroup)
├── genome_sources.csv, papers.csv    # --papers: BioProject, submitter, linked papers + Claude summaries
├── rarefaction_comparison.csv        # per replicate vs. the species' result: count difference, adjusted Rand index,
│                                     #   ecotypes recovered, criterion, fit_ok
├── rarefaction_by_gene_count.csv     # the same per gene number, the whole core genome last: averages, and the number of ecotypes
│                                     #   that occurs most often (modal_ecotypes, modal_replicates); failed_fits = replicates with
│                                     #   fit_ok False (included)
├── ecotype_support.csv               # per ecotype of the species' result: share of replicates that recover it exactly, per gene
│                                     #   number (support_g<genes>), and of the other runs of the whole core genome (support_all),
│                                     #   then confidence,confidence_note
├── ecotype_bootstrap.csv             # members,size,runs_as_ecotype,runs,share,gene_count,in_result: each group of strains
│                                     #   that was one ecotype in a run of 500 genes (else the largest drawn gene number), and
│                                     #   in how many; the result's ecotypes first. Not written with --per-replicate-trees
├── CONFIDENCE.md                     # how far to trust each output of this run, with the reasons (read this first)
├── confidence_notes.csv              # the same as a table: item,kind,level,reasons,note
├── ecotype_membership.csv            # file,gene_count,trial,ecotype,ecotype_size,taxon,representative
├── clone_groups.csv                  # representative,member,group_size (one row per genome)
├── recombination_masking.csv         # --mask-recombination: genome,blocks,masked_sites,masked_fraction; the "all"
│                                     #   row counts every block and the columns masked in at least one genome
├── recombination_predictions.gff     # --mask-recombination: Gubbins blocks (coordinates in reference gene order)
├── recombination_per_branch.tsv      # --mask-recombination: Gubbins per-branch statistics, incl. r/m
├── rarefaction_genes.csv             # which core genes went into each gene subset, and the length of their alignment
├── habitat_tree_levels.csv, habitat_tree_nodes.csv, habitat_tree_nodes.nwk, habitat_tree_summary.md
│                                     # --niche: the habitat test repeated from the ecotypes up the tree
├── subtree_ecosim_nodes.csv, subtree_ecosim_nodes.nwk, subtree_ecosim_summary.md, subtree_ecosim/
│                                     # --subtree-ecosim: EcoSim below each well-supported node, and its runs
└── ecotype_plots/
    ├── full_core_genome_results.png               # tree colored by ecotype, with node support values
    ├── full_core_genome_results_itol_colors.txt
    ├── full_core_genome_results_pie.png           # genomes per ecotype
    ├── full_core_genome_results_summary.png       # one wedge per ecotype beside its rarefaction support
    ├── full_core_genome_results_tracks.png        # the whole tree beside tracks for ecotype, clones and rarefaction support
    ├── rarefaction_ecotype_counts.png             # the rarefaction: per gene number, how many replicates gave each number of ecotypes
    ├── rarefaction_ecotype_counts_med.png         # --med: the same for MED's numbers of nodes
    ├── rarefaction_ecotype_counts_fastbaps.png    # --fastbaps: the same for fastbaps's numbers of clusters
    └── full_core_genome_results_interactive.html  # ecotype overview; click to zoom to every strain, with per-genome metadata and paper links;
                                                   #   its Rarefaction view shows the rarefaction's panels
```

With `--per-replicate-trees` the folder also holds one EcoSim result per replicate (`sim_species_g1_t1_results.xml` and so on), `full_core_genome_results.xml` is the one run of the full core genome, and there is no `rarefaction_replicates.jsonl.gz`.

Beside that folder, the species folder holds:

```
<Species_name>/
├── run_parameters.json               # settings, software versions, what was kept
├── step_timings.csv                  # how long each step took
├── gene_content_similarity.csv       # step 3b: one row per genome
├── gene_content_groups.csv           # step 3b: genome, group, what happens to it, why
├── gene_content_note.txt             # step 3b: the grouping in words, with a confidence statement
├── gene_content_split.json           # only after --split-gene-content took genomes out: the decision
├── pangenome/dataset_counts.json     # genomes, gene families and core genes, for the interactive page
└── rerooted_trees/<Species name>.nwk # the rooted full core-genome tree
```

To re-plot after the run:

```bash
python steps/visualize_ecotypes.py Species_name/ecosim_output_core_gene_alignment
```

This draws the species' result and the rarefaction figure again. With `--per-replicate-trees`, where every replicate has a result file, `--gene-count 20` plots the 20-gene replicates instead and `--gene-count all` every result.

`ecotype_membership.csv` already lists which genome is in which ecotype, including collapsed clones. For a spreadsheet with one row per ecotype (it lists only the representatives EcoSim saw, not collapsed clones), run:

```bash
python steps/post_processing.py Species_name/ecosim_output_core_gene_alignment
# → .../parsed_results/*.xlsx
```

### How far to trust the results

Every run ends by saying, in plain words, how far each of its outputs can be trusted. `steps/confidence.py` reads the EcoSim output folder and writes this in several places, all from one assessment, so they agree:

| Where | What it says |
|---|---|
| **`CONFIDENCE.md`** | Start here. The run as a whole (the ecotypes as drawn, the tree, the rarefaction tables), then one entry for every output file in the folder, then one note per ecotype of the species' result. It also lists what the run did not assess, such as recombination and how well the genomes represent the species |
| **`confidence_notes.csv`** | The same as a table, one row per judgement, output file and ecotype: `item`, `kind`, `level`, `reasons`, `note` |
| **`ecotype_support.csv`, `ecotype_tree_support.csv`** | Two columns added at the end, `confidence` and `confidence_note`, for each ecotype |
| The figures in `ecotype_plots/` | One line on each: `Confidence in the N ecotypes as drawn: <level> (<reason>). See CONFIDENCE.md.` The summary and tracks figures add a level for their support cells. A figure of a single rarefaction replicate says only that confidence is assessed for the result the run reports |
| The interactive page | A **How far to trust this** banner under the Dataset line, a level and a sentence in each ecotype's panel, and a note on every other method's tab and on the Compare tab |

**The levels** are **high**, **moderate**, **low** and **cannot say**. There is no score. Each rule either leaves a level alone or caps it, the worst cap is the level, and every cap is listed with the numbers that triggered it. "Cannot say" means the files a judgement needs are not in the folder. A file that records what was done rather than estimating something (settings, timings, which genes were drawn) is listed as a *record*, without a level. The thresholds are named constants at the top of `steps/confidence.py`, round numbers chosen to be explainable, not published cut-offs. For example:

- Fewer than 50 unique sequences in EcoSim's tree caps the ecotypes at moderate, and fewer than 20 at low (`FEW_SEQUENCES`, `VERY_FEW_SEQUENCES`).
- EcoSim's own confidence interval for npop (the number of ecotypes) caps them at moderate when it is wider than half the number of ecotypes demarcated, and at low when wider than twice that number (`NPOP_CI_TIGHT`, `NPOP_CI_WIDE`). An interval of zero width caps them at moderate too: it is no sign of a precise estimate, and the same input has given a wide one in another run.
- The tree is capped at moderate unless at least 80% of its internal branches have strong support (0.9 or more), and at low when over 30% are weak (under 0.7) (`TREE_STRONG_SHARE`, `TREE_WEAK_SHARE`).
- The ecotypes as drawn are capped at moderate when fewer than half of the replicates of the largest gene number gave the modal number of ecotypes, when the modal number is not the same at every gene number, or when the largest gene number has fewer than 10 replicates (`MIN_DRAWS`).
- One ecotype is high only if its clade has strong support in the phylogeny and at least 80% of the runs of 500 genes demarcated it as one ecotype (its row in `ecotype_bootstrap.csv`); under 50% it is low (`ECOTYPE_STABLE`, `ECOTYPE_UNSTABLE`). Without that table, as with `--per-replicate-trees`, the share is that of the replicates that recovered it exactly (`ecotype_support.csv`).
- A result that is a single EcoSim run, as the full core genome's run is with `--per-replicate-trees`, is capped at moderate. Only repeats of that run on identical input lift the cap: at least 5 of them, the result counted (`MIN_REPEATS`), that agree with an adjusted Rand index of 0.9 or more; below 0.6 the level is low (`REPEAT_ARI_SAME`, `REPEAT_ARI_DIFFERENT`). `--subtree-ecosim` makes such repeats, two by default; `python -m steps.subtree_ecosim <folder> --repeats 5` makes enough.

**Why a single run is capped: EcoSim's result is not reproducible.** Its fit is a random simulation and the jar offers no seed to fix. Repeated runs on identical input gave 2 to 10 ecotypes for *Vibrio vulnificus* (15 runs) and 17 to 43 for *Legionella pneumophila* (7 runs). Any single ecotype count is therefore one draw from a range that a single run does not show. On the shared tree the whole core genome is run as often as a gene number has replicates, and the species' result is one of the runs that gave the modal number (see [How the pipeline works](#how-the-pipeline-works)), so the notes give the share of runs that found that number instead.

The rarefaction support of an ecotype in `ecotype_support.csv` is all or nothing: a replicate that cuts one genome off the ecotype, or cuts it in two, scores 0. Only a large ecotype has room to be split, so large ecotypes tend to have low support because replicates subdivide them, and small ones because replicates merge them; neither says the group is not real. The measurements behind this are in [docs/rarefaction_support_investigation.md](docs/rarefaction_support_investigation.md).

A level is about whether another run would draw the same thing. High does not mean that an ecotype is known to be ecologically distinct: that is EcoSim's model, which no run tests.

**When it is written.** After step 10 of every run, a resume at step 9 or 10 included, and once more after the optional analyses (`--niche`, `--subtree-ecosim` and the rest) have added their files; a figure whose printed line that changes is drawn again. Rerunning step 8 or 9 removes the two files and the two columns first, because they describe results that step replaces. If the assessment fails, the run prints a warning and its results are unaffected. To write it again for a finished folder:

```bash
python steps/confidence.py Species_name/ecosim_output_core_gene_alignment --replot --print
```

`--replot` draws again the figures whose confidence line is missing or out of date (it needs the EcoSim XML files); `--print` also prints the report.

### Node support on the tree

The values on the internal branches of `full_core_genome_results.png` and of the interactive tree are **SH-like local support** values from VeryFastTree (or FastTree), on a scale from 0 to 1. They are **not bootstrap percentages**, and not the ecotype bootstrap either (`ecotype_bootstrap.csv`, which counts EcoSim runs, not trees). Each one tests a single branch against its two nearest alternative arrangements by resampling the site likelihoods 1,000 times, with the rest of the tree held fixed. A classic (Felsenstein) bootstrap rebuilds the whole tree from resampled alignments. The two are not interchangeable, and SH-like support is known to be generous: 0.9 is a floor for taking a branch seriously, not proof that the clade is real.

| Value | Called | Tree PNG |
|---|---|---|
| 0.9 and above | strong | green number |
| 0.7 to under 0.9 | moderate | orange number |
| under 0.7 | weak | red number |

The values are read from `full_core_tree_support.nwk` (the unrooted step-5 tree) and placed on the rooted tree branch by branch, so rerooting cannot put one on the wrong branch. A branch without a value has none in that file. On a crowded PNG a value that would be printed over another is left out, the weakest being kept; the interactive tree has every value: click a node for its support beside its ecotype bootstrap. `ecotype_tree_support.csv` gives the support of the branch that holds each ecotype of the species' result (`is_clade`, `sh_support`). If the file's labels are not between 0 and 1 (a tree from another program, say), no values are shown rather than be passed off as SH-like support.

### The interactive page

`ecotype_plots/full_core_genome_results_interactive.html` is one file that opens in any browser without internet.

- **Dataset line**, at the top: genomes in the pangenome (and how many were downloaded, of how many NCBI listed), genomes in the tree and unique sequences after clone collapsing, gene families, core genes with the share of genomes that defines them, how many of the core genes can be used for rarefaction (a gene is drawn only when every genome has it), and the length of the core alignment. With fewer than 1,000 core genes a **Small core genome** badge says so: treat the ecotypes with more caution. The counts come from `pangenome/dataset_counts.json`, `sampled_accessions.json` and `rarefaction_genes.csv`; a number an older run did not record shows as "not recorded".
- **How far to trust this**, a banner under the Dataset line: the level for the ecotypes as drawn, and, when opened, the reasons, the level for the tree and what the run did not assess (see [How far to trust the results](#how-far-to-trust-the-results)).
- **One tab per delimitation method.** EcoSim's tab is first. Every other method the run left a membership file for (GMYC, MED, AdaptML, TreeCluster at each threshold, mPTP, fastbaps, PopPUNK, PopCOGenT) gets a tab of its own: the same tree with the tips in the same order, colored by that method's groups, with its number of groups, its singletons and its adjusted Rand index with EcoSim. A method that did not run has no tab.
- **Compare tab** (when there is more than one method): the tree once, with one color strip per method, and a table of the adjusted Rand index of every pair of methods (1 = the same groups, 0 = no better than chance).
- The **Rarefaction** view, with the panels of the rarefaction figure (see step 10 under [How the pipeline works](#how-the-pipeline-works)).

Clicking an ecotype zooms into it with every strain named; hovering or clicking a strain shows its ecotype, clones and any `--niche` / `--papers` metadata. Each ecotype's panel gives its confidence level with the reason. A dot on a node is its ecotype bootstrap; click the node for the number of runs and the clade's SH-like support in the tree. Every other method's tab says that the run has no measure of how reliable that method's groups are, and what the method reads, since one that reads EcoSim's own tree agrees with EcoSim partly by construction.

### Step timings

Every run times its steps.

- **In the log**, a line as each step ends, and with `--per-replicate-trees` one more line per gene count for the sub-alignments (step 7), the per-replicate trees (step 7b) and EcoSim (step 8):

  ```
  ⏱  Step 5 (Build full core tree) took 12m 04s
  ⏱  Step 8 (EcoSim) took 1h 02m 03s
  ⏱  Step 8/g20 (EcoSim, 20 genes) took 10m 00s [20 runs, mean 30s]
  ```

  A step that ends on an error reads `failed after` in place of `took`. The optional analyses (FastANI, each delimitation method, `--niche`, `--papers` and the rest) are timed as steps of their own.
- **At the end of each species**, a table of every step with its duration, its share of the total and its status. The per-gene-count lines are listed under their step and are not counted twice in the total.
- **In `<Species_name>/step_timings.csv`**, with these columns:

  | Column | Meaning |
  |---|---|
  | `step`, `label` | The step (`5`, `4b`, `niche`; `8/g20` for a gene count within step 8) and its name |
  | `start`, `end` | When it began and ended (local time with the UTC offset) |
  | `seconds` | How long it took |
  | `status` | `completed`, `failed`, `skipped` (nothing to do in this run), `resumed-from-earlier-run`, or `running` while the step is going on |
  | `parent` | For a per-gene-count row, the step it belongs to; blank for a step |
  | `runs`, `mean_seconds` | For a per-gene-count row, the number of files and the mean time for one |
  | `run_started` | When the run that measured this row began |

The file is written as each step starts and ends, so a run that is killed still leaves the times of the steps it finished. **On a resume**, only the steps the new run actually runs are replaced; the rows of the steps it skips stay, marked `resumed-from-earlier-run`, with the times the earlier run measured, so the table still describes how the whole folder was made. A step that was running when its run died is marked `failed`. A run from step 1 starts the file again. In the desktop window the same lines fill the **Step times** list. `--setup-only` times nothing.

Two things to know when reading the file. A step that a resume runs again replaces its earlier row, so only the rerun's time is left: resuming at step 8 to finish the replicates of an interrupted run records the time of those replicates, not the hours step 8 took the first time. And a `step_timings.csv` that is damaged or was edited by hand never stops a run: a file that cannot be read is ignored, a row without a step is dropped, and a time that is not a number is left blank.

### Gene-content groups

Genomes downloaded under one species name do not always share one gene pool: a mislabeled genome, a divergent lineage or a partial assembly may lack many of the genes the others have in common, and every such genome shrinks the core genome the tree is built from. After Panaroo, step 3b groups the ingroup genomes by gene content and **always** writes three files into the species folder:

| File | What is in it |
|---|---|
| **`gene_content_similarity.csv`** | One row per genome: its gene count (and a flag when it has under 80% of the median, a likely partial or low-quality assembly), its group, its nearest neighbor, and its similarity to the main group by all three measures |
| **`gene_content_groups.csv`** | `genome`, `group` (`main`, `split_1`, `split_2` … or `low_quality`), `fate` (what happens to it) and `reason` |
| **`gene_content_note.txt`** | The measure and threshold, how many genomes are outside the main group, how the grouping changes at 0.85, 0.90 and 0.95 and under the other measures, and a confidence statement (high, moderate or low). Read this one first |

Two rules decide the borderline cases:

- **Genomes left alone are grouped among themselves.** A genome can leave the main group singly, or be taken out of a group because it lacks too much of that group's core. All such genomes are then grouped by the same rule, so a small related lineage whose genomes left one at a time comes together as one group and can reach the 4-genome minimum for a run of its own, while unrelated genomes stay alone. In *Pantoea agglomerans* (94 genomes), four genomes that each lack about 450 of the main group's 3,608 core genes, largely the same ones, form one group this way and get their own run.
- **Genomes with few genes.** A genome under the 80% gene-count cut-off takes no part in building the groups. Afterwards it joins the group it fits at the threshold. If it fits none, but the genome most like it is all but the same genome (Jaccard of 0.95 or more) and sits outside the main group, it goes into that genome's group: the 80% line is a hard one and can fall between two near-twins. Otherwise it is listed as `low_quality`.

Without `--split-gene-content` nothing else happens: the log says how many genomes are outside the main group, and a warning names the option. **With `--split-gene-content`** (optionally followed by a threshold; 0.9 if none is given) the genomes outside the main group leave the run:

- Panaroo runs again on the main group and the outgroup alone (step 3c), and the rest of the run uses that group's core genes.
- Every group taken out that has **at least 4 genomes** becomes a run of its own, from step 3, in `<Species_name>__split_1/`, `<Species_name>__split_2/` …, with the same annotations, outgroup and settings. These runs start after the species' own run has finished without an error. Smaller groups and `low_quality` genomes are reported but not run: a rooted tree needs three ingroup tips before there is anything to demarcate, and clones may still be collapsed among them.
- The decision is saved in `gene_content_split.json`, and the table it was made on as `gene_presence_absence_before_split.Rtab.gz`. A later run of the folder keeps to that decision and is never split a second time; to group the genomes from scratch, delete that file and the `__split_N` folders and start again at step 3. A split run can itself be split once more, and no further.
- A run that starts the folder afresh (from step 1, or at step 2 on genomes step 1 did not draw) has other genomes, so the recorded decision no longer holds. Without `--split-gene-content` such a run discards the decision with a message and groups its genomes anew at step 3; the old `__split_N` folders are not deleted and are no longer runs of this folder. With `--split-gene-content` it is refused before anything is downloaded while those folders still hold the earlier split's runs, because a new split would need their names: move or rename them first.
- The option says so at the start when it cannot act: in a run that stops before step 3 (`--stop-step` 1 or 2), and in a run that starts at step 4 or later in a folder with no recorded decision.
- The split is refused, with the reason in the log and the note, if the main group would be left with fewer than 4 genomes. It needs the Bakta annotations, so give the option to a run that includes step 2, or to `--start-step 3` in a folder that kept them (`--keep annotations`).

**What "gene content shared" means** (`--gene-content-measure`):

| Measure | Meaning |
|---|---|
| **`core`** (default) | The share of the main group's core genes (those in at least 95% of its genomes) that a genome carries. It asks only for the genes the group has in common |
| **`overlap`** | Genes two genomes share ÷ genes of the smaller one, for every pair |
| **`jaccard`** | Genes two genomes share ÷ genes either has, for every pair |

The two pairwise measures count every accessory gene, and two ordinary strains of one species commonly share under 90% of their genes, so at 0.90 they cut a normal species to pieces. On the nine species folders with a Panaroo table at the time of writing (12 to 230 genomes each), the `core` measure at 0.90 put between 0 and 11 genomes outside the main group; `overlap` at 0.90 put up to 156 outside, in up to 59 groups, and `jaccard` put most of the genomes outside in every one of them. Keep the default unless you have a reason not to; the note gives all three side by side.

`--gene-content-linkage` sets how the genomes are clustered before the groups are read off: `average` (default), `single` or `complete`. With average linkage one odd genome neither chains two groups together nor breaks one apart.

Limits to keep in mind: gene counts cannot tell a real difference in gene content from an assembly problem, so check the genomes named in the note (assembly statistics, ANI) before reading the groups as biology. When the sample is mostly one clone, the main group's "core" is nearly a whole genome and ordinary strains can look divergent; the note then says confidence is low. And a lineage that has only *lost* genes stays in the main group.

To see the grouping for a finished run without changing anything:

```bash
python -m steps.gene_content_split Species_name/pangenome/gene_presence_absence.Rtab --out some_folder
```

### Habitat association up the tree

`--niche` tests whether habitat goes with ecotype. Ecotypes may be too fine or too coarse a level for that, so `--niche` also repeats the test while climbing the rooted tree from the ecotypes toward the root, for niche and for host. It adds four files to the EcoSim output folder:

| File | What is in it |
|---|---|
| **`habitat_tree_summary.md`** | Start here: which level of the tree shows the strongest association, where the significant splits are, and how far to trust it |
| **`habitat_tree_levels.csv`** | One row per variable and level. Level 0 is the ecotypes; each further level merges the two groups that join furthest from the root, down to two groups. Each row has the chi-squared test, Cramér's V (plain and bias-corrected), a permutation p-value and its q-value, and how many groups have fewer than 5 labelled genomes |
| **`habitat_tree_nodes.csv`** | One row per variable and node above the ecotypes: do the clades below that node differ in habitat? Labels are shuffled among the genomes below that node only. A node is tested only if at least two of its child clades hold 5 or more labelled genomes |
| **`habitat_tree_nodes.nwk`** | The tree with those nodes named `N1`, `N2` …, to find them in a tree viewer |

Genomes without a label are left out, collapsed clones count as genomes on their representative's tip, and the outgroup takes no part. An ecotype that is not one clade on the tree is tested whole at level 0 and split into its clades (`3#1`, `3#2` …) above it.

How far to trust it (the summary repeats this with the run's own numbers):

- A habitat is the label Claude gave a genome's BioSample text; mislabels and "unknown" weaken every test.
- Genomes are not an even sample of nature. Isolates from one study often share both a clade and a source, which makes associations look stronger than they are, and no test here corrects for that.
- Related genomes are not independent observations. One habitat shift on one branch can give a very small p-value. A significant split says the two clades differ in these genomes, not that habitat drove the split.
- The levels are nested and the strongest is picked after looking at all of them: read it as a description, not as a tested claim that this level beats its neighbors. Levels are compared on the bias-corrected V, because many small groups inflate the plain one.
- A node that could not be tested (too few labelled genomes) is not a node without a difference.

A failure of this part only prints a warning; the other `--niche` tables are written first.

### EcoSim below well-supported nodes

The species' result is EcoSim's demarcation of the whole ingroup. `--subtree-ecosim` asks whether the result depends on where the tree is cut: after step 10 it runs EcoSim again on the subtree below each well-supported node and compares the ecotypes found there with the whole-tree run's ecotypes for the same genomes.

- **Candidates**: internal nodes with support of 0.9 or more and at least 10 tips (tips are the sequences EcoSim saw, so clone representatives), other than the root and the node that holds the whole ingroup. The largest are taken first, up to 10; the others are listed as not run. The largest nodes of a real tree are often a nested chain of nearly the same clade, so a candidate that shares more than 90% of its tips with a node already chosen is skipped, listed as `not run: nearly the same tips as <node>`, and does not count towards the 10. Skipping is a way to spend the runs, not a claim that the two would agree: `--max-overlap 1` on the standalone command runs the near-duplicates too.
- **Repeats**: EcoSim's fit is a random simulation, and two runs on the same input can give very different ecotypes (on one test tree: 2, 3, 4 and 9 ecotypes for the whole tree). A difference between a subtree's run and the whole tree's would mean nothing by itself, so every subtree is run twice and the whole tree once more: about 21 more EcoSim runs by default, each at most as long as a run of the whole core genome. "Repeatability" is the agreement (adjusted Rand index) between the repeats on one input.
- **Verdict** per node, the worst that applies:

  | Verdict | When |
  |---|---|
  | **poor** | EcoSim gave no result or found no fit; or its repeats on this subtree disagree with each other (repeatability under 0.6); or the ecotypes disagree with the whole-tree runs (adjusted Rand index under 0.6) although those agree with each other |
  | **usable** | In any one of its runs: it fitted only at the loosest tolerance (5.00x) or only barely (likelihood below 0.01); or the npop interval is missing or has no width (EcoSim's search for it stopped at its first step, which is no sign of a precise estimate); or npop equals the number of tips. Or the runs' npop intervals taken together are wider than half the tips; or repeatability or agreement is between 0.6 and 0.9; or it was run once only; or the node's support is unknown or below 0.9; or there is one ecotype in both runs; or the whole-tree run is no yardstick (it did not fit, or its own repeats disagree about these tips) |
  | **good** | None of the above |

It writes, into the EcoSim output folder: `subtree_ecosim_summary.md` (the verdicts in words; start here), `subtree_ecosim_nodes.csv` (one row per candidate node, with the `verdict` and a `why` column giving the reasons), `subtree_ecosim_nodes.nwk` (the rooted tree with the nodes named `N1`, `N2` …, the same names as in `habitat_tree_nodes.nwk`) and the folder `subtree_ecosim/` with every run's EcoSim result. A rerun reuses the finished runs in that folder.

In the CSV, a column describes all the repeats of a node by their worst case: `npop_low` and `npop_high` are the lowest lower bound and the highest upper bound of the runs' npop intervals, `criterion` is the loosest tolerance any run ended at, and `likelihood` the lowest. `npop_min` and `npop_max` give the range of the runs' npop estimates. The columns `repeat_npop`, `repeat_npop_low`, `repeat_npop_high`, `repeat_criterion` and `repeat_likelihood` list every run's own value, separated by semicolons in the order of the runs. `npop` and `ecotype_count` are those of the first run that gave a result.

**The outgroup.** EcoSim needs an outgroup for each subtree, and each run gets the species' own outgroup at the distance it has from that node in the whole tree. Which tip serves as outgroup does not affect the fit (npop, omega, sigma and their intervals). It can affect the demarcation's first test, of the whole subtree as one clade, which counts the outgroup as an ordinary tip: a close outgroup makes "all one ecotype" a likelier answer there.

**Caution.** Because EcoSim's result varies between runs on identical input, two runs per input is a small sample: a node near a cut-off can change verdict on a rerun, and `--repeats 3` or more (standalone command, under [Running steps on their own](#running-steps-on-their-own)) gives a firmer answer. Agreement is consistency, not truth: a node that disagrees with the whole-tree runs shows that the result depends on the base, not which of the two is right. Repeated runs on identical input gave 2 to 10 ecotypes for *Vibrio vulnificus* (15 runs) and 17 to 43 for *Legionella pneumophila* (7 runs). Nested nodes share most of their tips, so the rows are not independent.

---

## Performance tuning

| Knob | Effect |
|---|---|
| `--threads` | Used by every step. VeryFastTree builds the tree on all of them, and step 8 runs that many rarefaction replicates at a time, each EcoSim process on one thread. |
| `--bakta-jobs` | Genomes annotated at the same time. Each job gets `threads / jobs` threads. Lower it if you run out of RAM, since every Bakta job loads its own database indexes. |
| `--sample-size` | Bakta time grows linearly with genome count; Panaroo and tree building grow faster than that. |
| `--replicates`, `--gene-counts`, `--rarefaction-fit` | Step 8 runs EcoSim once for every gene subset, and the whole core genome as often as a gene number has subsets: 700 replicates with the defaults. With the default fit every replicate is fitted anew, which takes longer the more genomes the tree has and the longer the replicate's alignment is. Measured on single trees, one replicate on one thread: on a tree of 200 genomes a fitted replicate took about 15 s at 1,000 bp, 51 s at 20,000 bp and about 150 s at 4.2 Mbp, and on a tree of 112 genomes 5 to 8 s. A replicate that reruns only the demarcation (`--rarefaction-fit once`) took 1 to 3 s. With the defaults that puts step 8 for a 200-genome species on the order of 12 CPU-hours with the default fit and under half an hour with `--rarefaction-fit once`, divided by `--threads`. These are measurements on single trees, not guarantees. Fewer replicates or gene numbers shorten the step in proportion. `once` is faster, but it does not measure the same thing at small gene numbers: the one fit's tolerance is kept, and where a replicate's alignment is too short for the model to match the tree at that tolerance its count is EcoSim's rule by clade size, not a test of the model (see step 8). |
| `memory_gb` in `pipeline.py` | EcoSim's Java heap with `--per-replicate-trees` (6 GB). Raise it for very large alignments. On the shared tree every EcoSim process is started with a heap of at most 2 GB (set in `steps/ecosim_steps.py`), and `--threads` of them run at a time. |
| `--per-replicate-trees` | Off by default. Adds step 7b, one VeryFastTree run per replicate, one after another, and has EcoSim's own command line run each replicate in full (fit, three confidence intervals, demarcation). With the default gene numbers and replicates that is up to 600 trees and 601 EcoSim runs, which has not been timed: lower `--replicates` for such a run. The one measurement is of a smaller run: on the 200-genome *Listeria* test (2.4 Mb alignment, 16 CPUs) the 25 trees of 5 replicates × 1–100 genes took about 12 minutes, most of it the 100-gene draws. Step 7 also writes a sub-alignment for every replicate then, and says how much before it writes (`Writing ... FASTA files, ... in all`). With the default gene numbers and replicates the sub-alignments hold 63,100 copies of a gene for every genome (100 × (1 + 3 + 7 + 20 + 100 + 500)), so they take about 63,100 × the mean gene length × the number of genomes: by that estimate about 12.6 GB for 200 genomes and genes of 1,000 bp on average, and the whole core genome's copy on top. Without the option the rarefaction replicates differ only in alignment length (see step 8), and no sub-alignment is written. |
| `--no-double-precision` | Double-precision trees are the default and take about as long as single-precision ones, with more memory: 1.8 GB against 1.1 GB for 200 genomes and 120,000 sites in one test. Memory grows with the alignment length, which by extrapolation makes 16 to 21 GB for 200 genomes and two megabases; nothing that large has been measured. If the tree step is killed for lack of memory, `--start-step 5 --no-double-precision` builds the tree with the single-precision floor (see step 5), and its ecotype count should be read with that in mind. |
| `--mask-recombination` | Adds one Gubbins run in step 4. Its time grows roughly with the square of the number of genomes; the core-genome size and the number of SNPs matter too. |
| `--subtree-ecosim` | Adds about 21 EcoSim runs after step 10, each at most as long as a run of the whole core genome. |
| `--split-gene-content` | When genomes are taken out, adds a second Panaroo run on the main group, and a whole run from step 3 for each group of 4 or more genomes. |

Steps 2 and 5 skip genomes and trees whose output already exists, so an interrupted run can be restarted without redoing that work. Step 5 reuses a tree only if it was built on the same sorted FASTA and in the precision asked for. A step 8 that stopped or was interrupted goes on from the replicates that were done when the run is started again with `--start-step 8` (see [Resuming](#resuming)).

To see where a run's time went, read the table printed at its end or `step_timings.csv` (see [Step timings](#step-timings)).

---

## Running steps on their own

Most step modules also work as standalone scripts. The rarefaction on one tree (`steps/rarefaction_counts.py`, `steps/ecosim_steps.py`) has no command of its own: run it through `pipeline.py` with `--start-step 7` or `8`.

```bash
# Put the outgroup (or the largest accession number) first
python steps/move_largest_numeric.py alignment.aln sorted.fasta

# Build trees for every *.fasta in ./tree_rdy_fastas → ./trees_final
python steps/run_trees.py [--fast] [--max-sequences N]

# Root a tree
python steps/reroot_tree.py sorted.fasta unrooted.nwk rooted.nwk [outgroup_id]

# Mask recombination found by Gubbins, in place (same as `pipeline.py --mask-recombination`)
python steps/recombination.py sorted.fasta core_alignment_header.embl gene_presence_absence.csv out_dir [outgroup_id]

# Rarefaction sub-alignments, a FASTA per gene subset, as --per-replicate-trees uses them: by default
# 100 at each of 1, 3, 7, 20, 100 and 500 genes, plus the whole alignment (--trials and --gene-counts change that).
# It says how much it is about to write before it writes: with those defaults 63,100 copies of a gene for every
# genome, by estimate about 12.6 GB for 200 genomes and genes of 1,000 bp on average.
# Panaroo's core_alignment_header.embl is looked for next to the alignment
python steps/rarefaction.py sorted.fasta [--output-folder DIR] [--gene-header core_alignment_header.embl]

# EcoSim's own command line on a folder of FASTAs: the fit, three confidence intervals and the demarcation for each
# (the pipeline runs it this way only with --per-replicate-trees). --ecosim-dir is the folder whose bin/ holds
# EcoSim's helpers (tools on an Apple Silicon Mac, tools/intel on an Intel Mac, tools/linux on Linux); without it
# EcoSim finds no helpers and writes no results
python steps/run_ecosim.py rarefaction_fastas/ --full-tree-path rooted.nwk \
  --output-dir ecosim_results --ecosim-dir tools [--memory-gb 24]

# Summaries. parsing.py counts the ecotypes of every EcoSim result in a folder (./ecosim_results when none is given)
# and writes ecotype_membership.csv there. In a results folder of the pipeline it also makes the three comparison
# tables again, from the stored replicates (rarefaction_replicates.jsonl.gz); the other tables are step 9's.
# Where no replicate can be read from that file it says so and compares the replicates' result files in the
# folder instead; where the folder has none of those either, it leaves the tables as they are
python steps/parsing.py Species_name/ecosim_output_core_gene_alignment
python steps/post_processing.py ecosim_results # per-ecotype membership spreadsheets

# Do ecotypes match host / isolation source / country? (Claude labels the BioSample metadata;
# needs ANTHROPIC_API_KEY. Same as `pipeline.py --niche`.)
python steps/niche_metadata.py Species_name/ecosim_output_core_gene_alignment "Species name"

# The habitat test from the ecotypes up the tree, on labels --niche already saved (genome_metadata.csv);
# no Claude call. Part of `pipeline.py --niche`.
python -m steps.habitat_tree Species_name/ecosim_output_core_gene_alignment [--variables niche,host] [--tree rooted.nwk] [--min-size 5]

# EcoSim below each well-supported node (same as `pipeline.py --subtree-ecosim`). --dry-run lists the nodes
# and the number of EcoSim runs and stops; --help lists the other settings
python -m steps.subtree_ecosim Species_name/ecosim_output_core_gene_alignment [--min-support 0.9] [--min-tips 10] \
  [--max-nodes 10] [--max-overlap 0.9] [--repeats 2] [--dry-run]

# How far to trust each output: writes CONFIDENCE.md and confidence_notes.csv into the folder (the pipeline does
# this after step 10). --replot redraws figures whose confidence line is out of date; --print shows the report
python steps/confidence.py Species_name/ecosim_output_core_gene_alignment [--replot] [--print]

# Gene-content groups from a Panaroo table (step 3b); prints the note, and with --out writes the three files
python -m steps.gene_content_split Species_name/pangenome/gene_presence_absence.Rtab [--threshold 0.9] \
  [--measure core] [--linkage average] [--out some_folder]

# Source BioProjects and papers (same as `pipeline.py --papers`; --no-summaries skips Claude).
# NCBI requests retry on throttling, dropped connections and error answers; an optional NCBI_API_KEY
# raises NCBI's limit from 3 to 10 requests a second.
python steps/papers.py Species_name/ecosim_output_core_gene_alignment "Species name"

# ANI within vs. between ecotypes from a FastANI table (same as `pipeline.py --ani`)
python steps/ani.py Species_name/fastani.tsv Species_name/ecosim_output_core_gene_alignment

# Rebuild the interactive tree (picks up genome_metadata.csv / papers.csv if present)
python steps/interactive_tree.py Species_name/ecosim_output_core_gene_alignment
```

---

## Repository layout

```
pipeline.py        Orchestrator: CLI, steps 1–10, batch mode (start here)
environment.yml    Conda environment with every dependency (`conda env create -f environment.yml`)
environment-gubbins.yml  Separate `gubbins` environment, only for --mask-recombination
modal_app.py       Run the pipeline on Modal (see "On Modal")
drive_export.py    Copy the results in the Modal volume to Google Drive (see "On Modal")
install.sh         One-command installer: checks EcoSim's helpers and their libraries, creates the environment
DOWNLOAD.md        Which ready-to-run bundle to download for each platform, and what install.sh needs first
QUICKSTART.md      The short version of this README

steps/             One module per pipeline step; most also run on their own
  download_outgroup.py      NCBI outgroup / type-strain lookup and download
  gene_content_split.py     Steps 3b-3c: gene-content groups, and --split-gene-content
  move_largest_numeric.py   Step 4: alignment check and outgroup ordering
  recombination.py          Step 4d (--mask-recombination): Gubbins on genome-ordered core genes, masking
  test_recombination.py     Unit tests for step 4d (a fake run_gubbins.py, so Gubbins is not needed)
  run_trees.py              Step 5: VeryFastTree/FastTree wrapper
  reroot_tree.py            Step 6: outgroup rooting
  rarefaction.py            Step 7: the rarefaction's gene subsets (with --per-replicate-trees, a sub-alignment for each)
  rarefaction_counts.py     Step 8: every replicate on the one tree, the choice of the species' demarcation, the replicate store
  ecosim_steps.py           Step 8: runs EcoSim's fit, demarcation and confidence intervals as single steps
  EcoSimSteps.java          The Java program that ecosim_steps.py compiles against ecosim.jar to do so
  run_ecosim.py             Step 8 with --per-replicate-trees: EcoSim's own command line on a folder of FASTAs
  test_rarefaction_counts.py    Unit tests for the rarefaction on one tree, with a stand-in for EcoSim
  test_rarefaction_pipeline.py  Tests of steps 7-10 of the pipeline with that stand-in
  test_ecosim_steps.py          Unit tests for the single EcoSim steps; one class runs the real EcoSim where it can
  test_rarefaction_trees.py     Unit tests for steps 7-8: the tree cache and the two tree modes
  parsing.py                Step 9: ecotype counts
  confidence.py             After step 10: CONFIDENCE.md, confidence_notes.csv, and the confidence lines on the figures
                            and the interactive page
  timing.py                 Step timings: the ⏱ log lines, the end-of-species table, step_timings.csv
  niche_metadata.py         Optional (--niche): ecotype x host/niche/country association
  habitat_tree.py           Part of --niche: the same association from the ecotypes up the tree
  subtree_ecosim.py         Optional (--subtree-ecosim): EcoSim below each well-supported node
  ani.py                    Optional (--ani): FastANI, ANI within vs. between ecotypes
  gene_content.py           Optional (--gene-content): gene x ecotype association, ecotype-specific genes
  gmyc.py, gmyc.R           Optional (--gmyc): GMYC via the R package splits
  med.py                    Optional (--med): Minimum Entropy Decomposition
  adaptml.py                Optional (--adaptml): AdaptML re-implementation
  papers.py                 Optional (--papers): source BioProjects, PubMed papers, Claude summaries
  interactive_tree.py       Step 10: clickable HTML tree
  post_processing.py        Optional: XML → Excel membership tables

ui/                Desktop window
  ui.py                     The common pipeline.py options, live log, Start/Stop
  test_ui.py                Unit tests for the window's validation and commands
                            (run from ui/: `cd ui && python -m unittest test_ui`)

tools/             Bundled EcoSim, and maintenance scripts
  ecosim.jar, bin/          EcoSim and its native helpers (macOS arm64)
  build_ecosim_linux.sh     Builds the helpers for Linux into tools/linux/bin (used by install.sh and modal_app.py),
                            or for an Intel Mac into tools/intel/bin; neither folder is in the repository
  make_bundles.sh           For maintainers: writes the three per-platform download bundles to dist/
  list_species_by_genome_count.py   Lists species by number of complete genomes on NCBI, as a batch CSV

.github/workflows/release-bundles.yml   On a version tag: builds the Linux and Intel helpers, makes the bundles,
                            attaches them to a GitHub release

docs/              Background notes
  rarefaction_support_investigation.md   Why rarefaction support drops for large ecotypes: the measurements
  databases.md              Survey of other genome and habitat-metadata databases the pipeline could draw on
```

The unit tests sit beside the modules as `steps/test_*.py` (run one from the repository folder with, for example, `python -m unittest steps.test_readme`, which checks this README against the code).

---

## Troubleshooting

| Symptom | Fix |
|---|---|
| `python ui/ui.py` fails with `No module named '_tkinter'` or `python: command not found` | The `ecotype` environment is not active. Run `conda activate ecotype` |
| Local genomes copied but Bakta says no FASTA files | Check **Working directory** — genomes are copied into `<workdir>/<Species_name>/input/` |
| `NCBI 'datasets' CLI tool not found` | Run `conda activate ecotype`. If that environment does not exist, redo [step 2](#2-install-everything-one-time) |
| `--db ... is required` | Starting at step 1 or 2 needs `--db /path/to/bakta_db/db` |
| Bakta fails right away | Check that `--db` points to the `db`/`db-light` subfolder, and that `bakta --version` works (with `ecotype` active) |
| Bakta is killed or the machine swaps | Lower `--bakta-jobs` |
| `the working directory ... has a space in its path` | Panaroo (step 3) runs cd-hit and MAFFT through unquoted shell commands, so it fails under a folder such as `My Drive`. Pass a `--workdir` (in the window: **Working directory**) whose full path has no space |
| `Sequences have different lengths` | The input isn't an alignment. Use Panaroo's `core_gene_alignment.aln` or align with MAFFT first |
| `Outgroup ... could not be matched to any sequence in the alignment` (step 4) or `... to any tree leaf` (step 6) | Pass the exact leaf name with `--outgroup-id` (leaf names are the genome file names, e.g. `GCA_000217655.1` or `outgroup`) |
| `Skipping g=500: only ... core genes available` | Not an error. The species has fewer core genes to draw from than that gene number, so the rarefaction leaves that level out. If even the small gene numbers are left out, too few genes are shared: check the genome set and outgroup |
| `there is nothing for the rarefaction to run` (step 7) | Every gene number of `--gene-counts` is above the number of core genes there are to draw from, and `--no-full-core` leaves out the whole core genome. Lower `--gene-counts` or drop `--no-full-core`. Nothing of an earlier run was removed |
| `needs Java, which was not found`, `Java not found` or `EcoSim jar not found` | EcoSim is a Java program, so a run that includes step 8 is refused at the start without `java`. Activate the `ecotype` environment, whose OpenJDK provides it, or install a JDK (version 8 or later). Set `ECOSIM_JAR` if you moved the jar |
| `needs the Java compiler, javac`, `The Java compiler (javac) was not found` or `The Java compiler (javac) did not run` | Step 8 compiles a small program against `ecosim.jar`, which takes a JDK and not only a Java runtime. Activate the `ecotype` environment, whose OpenJDK is one, or install a JDK. The last message is step 8's own: a Mac without a JDK still has a `javac` on the `PATH` that only says none is installed, so the check at the start passes. In a run that includes step 7, `--per-replicate-trees` runs EcoSim without the compiler, but it is another rarefaction: a tree is built for every replicate, and MED and fastbaps are not counted on the gene subsets |
| `cannot start at step 8: ... were set up for other genomes` | The rarefaction inputs name other genomes than the rooted tree holds, as they do when the tree was built again on another set of genomes after step 7. Start at step 7 (`--start-step 7`), which sets the rarefaction up for the tree that is there |
| `EcoSim could not be started`, `no replicate was run`, `EcoSim gave no result for the largest gene number` or `step 8 did not run every replicate` (step 8) | Step 8 stopped and kept its inputs and the replicates that had finished. The reason is in the message itself or in the lines the run printed above it: what EcoSim printed for the first replicate that gave no result (`gave no result in 3 tries`), or its report of the helper program it could not start (`EcoSim could not start one of its helper programs`: a program in the `bin/` folder of `ECOSIM_DIR` is missing, may not be executed or is built for another kind of machine). Put that right, then go on with `--start-step 8` (see [Resuming](#resuming)) |
| `step 8 has not finished` (step 9 or 10) | The folder has neither an EcoSim result nor an `ecotype_summary.csv`, because step 8 stopped or was interrupted, or because step 7 drew the gene subsets anew, which removes the earlier results, and step 8 has not run since. Run it with `--start-step 8`; a step 9 or 10 on its own has nothing to summarise or draw. Where step 7 has not run either, step 9 says so (`steps 7 and 8 have not run in this folder`): start at step 7 |
| `rarefaction_counts.csv is not the table step 9 writes` (step 10) | The table could not be read, so the rarefaction figure is not drawn and the interactive page is written without its Rarefaction view. `--start-step 9` writes the table again from the replicates step 8 stored (`rarefaction_replicates.jsonl.gz`) or from the replicates' result files; where those are gone, step 8 has to be run again |
| EcoSim fails on Intel Macs: step 8 stops at its first replicate and says that EcoSim could not start one of its helper programs (`Bad CPU type in executable`) | The bundled `tools/bin/` helpers are Apple Silicon only. Download the Intel bundle ([DOWNLOAD.md](DOWNLOAD.md)), which has them in place, point `ECOSIM_DIR` at a directory with binaries for your platform, or build them into `tools/intel/`, which the pipeline then uses on an Intel Mac (the header of `tools/build_ecosim_linux.sh` gives the command). Then go on with `--start-step 8` |
| `install.sh` stops with `The helpers need these libraries, which are missing` | On a Mac: `brew install gcc libomp` (Intel: `brew install gcc`). On Ubuntu or WSL: `sudo apt install -y libgfortran5 libgomp1`. Then run `bash install.sh` again |
| macOS blocks EcoSim's helpers in a bundle that was unpacked by double-clicking | Run `bash install.sh` once in the unpacked folder: it clears the "downloaded from the internet" mark from the helpers |
| `WARNING: small core genome` after step 3 | Fewer than 1,000 core genes. The run goes on, but the tree and ecotypes rest on less sequence. A distant outgroup, or a few divergent or partial genomes, can be the cause: see `gene_content_note.txt` and [Gene-content groups](#gene-content-groups) |
| `genome(s) share under 0.9 of the main group's gene content and stay in this run` | A report, not an error. Read `gene_content_note.txt`; to take those genomes out, add `--split-gene-content` to a run that includes step 2 (or `--start-step 3` with the annotations kept) |
| `cannot split by gene content: ... already exists and is not the run of these genomes` | A `<Species_name>__split_N` folder from another run is in the way. Move it away, or run without `--split-gene-content` |
| `this run starts ... again with --split-gene-content, and the split recorded there ... has its runs in ...` | The `<Species_name>__split_N` folders of an earlier split are in the way of a new one. Move or rename them (they are not deleted for you), or run without `--split-gene-content` |
| Node values on the tree look too high to be bootstraps | They are not bootstraps: they are SH-like local supports from 0 to 1 (see [Node support on the tree](#node-support-on-the-tree)) |
| A batch row failed | Look for `Row N failed` in the output, fix the problem, then rerun that species with `--species` |
| A species failed in a Modal batch | `modal volume ls ecotype-results-v2 run_status` lists it as `<Species_name>.failed`. Read its log on the Modal dashboard (the call shows as successful) or with `modal app logs <app id>`, fix the problem, then rerun that species with `--species` |

---

## Citations

If this pipeline contributes to published work, please cite the tools it runs:

- **Bakta**: Schwengers O. *et al.* (2021). Bakta: rapid and standardized annotation of bacterial genomes via alignment-free sequence identification. *Microbial Genomics*.
- **Panaroo**: Tonkin-Hill G. *et al.* (2020). Producing polished prokaryotic pangenomes with the Panaroo pipeline. *Genome Biology*.
- **VeryFastTree**: Piñeiro C., Abuín J.M., Pichel J.C. (2020). Very Fast Tree: speeding up the estimation of phylogenies for large alignments through parallelization and vectorization strategies. *Bioinformatics*.
- **FastTree 2**: Price M.N., Dehal P.S., Arkin A.P. (2010). FastTree 2: approximately maximum-likelihood trees for large alignments. *PLoS ONE*.
- **Ecotype Simulation**: Koeppel A. *et al.* (2008). Identifying the fundamental units of bacterial diversity: a paradigm shift to incorporate ecology into bacterial systematics. *PNAS*.
- **Gubbins** (`--mask-recombination`): Croucher N.J. *et al.* (2015). Rapid phylogenetic analysis of large samples of recombinant bacterial whole genome sequences using Gubbins. *Nucleic Acids Research*.
- **FastANI** (`--ani`): Jain C. *et al.* (2018). High throughput ANI analysis of 90K prokaryotic genomes reveals clear species boundaries. *Nature Communications*.
- **NCBI Datasets**: O'Leary N.A. *et al.* (2024). Exploring and retrieving sequence and metadata for species across the tree of life with NCBI Datasets. *Scientific Data*.
