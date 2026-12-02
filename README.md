# Ecotype Discovery Pipeline

Give it a bacterial species name. It downloads complete genomes from NCBI, builds a core-genome phylogeny, and runs **Ecotype Simulation (EcoSim)** to estimate how many ecotypes the species contains, and how stable that estimate is as more genes are sampled.

```
NCBI Datasets ─► Bakta ─► Panaroo ─► VeryFastTree ─► reroot ─► rarefaction ─► EcoSim ─► ecotype counts
  (download)    (annotate) (core genes)  (tree)     (outgroup)  (gene subsets)   (demarcate)   (CSV)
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
| Rarefaction | Repeats the analysis using only 1, 4, 6, 20 or 100 random genes | Checking whether a small sample gives the same answer as the whole book |
| EcoSim | Cuts the tree into ecotypes using a model of how populations diversify and are purged by selection | The actual counting step |
| Summary and plots | Writes tables and colored trees | The figures for your report |

**Why rarefaction matters.** If the ecotype count stays the same whether you use 7 genes or 100, the estimate is stable. If it keeps climbing, you have not sampled enough of the genome to trust it yet.

**Words you will see.**

- **Core genome**: genes present in every genome analysed.
- **Outgroup**: a related but different species, used only to anchor the root of the tree. It is never counted as part of an ecotype.
- **Clones**: genomes with (nearly) identical core genes. The pipeline merges them so they do not inflate the tree, then gives each clone its representative's ecotype in the final tables.
- **Replicate**: one random draw of genes. Each replicate gets its own EcoSim run against the one full core-genome tree (`--per-replicate-trees` builds a tree per replicate instead).
- **Recombination**: DNA a genome picked up from another strain. `--mask-recombination` hides it before the tree is built, because EcoSim assumes differences come from mutation alone.
- **Terminal / command line**: the text window where you type commands. Everything below that starts with `bash`, `python`, `conda` or `source` goes there.

---

## Getting started, step by step

This branch targets macOS (Apple Silicon) and assumes no prior setup. Budget about 30 minutes for installing, plus the database download. Setup commands are run once. Only steps 4 and 5 repeat each session.

### 0. Check you have what you need

| Need | Why | How to check |
|---|---|---|
| A terminal | Setup and optional command-line use | Open **Terminal** (Applications > Utilities) |
| **Conda or Miniforge** | Installs every tool the pipeline needs, including Python and Java. This is the only thing you install by hand | `conda --version`. If not found, install [Miniforge](https://github.com/conda-forge/miniforge) first, then open a new terminal |
| Git | Gets the code | `git --version` (macOS offers to install it if missing) |
| Internet | Downloads genomes from NCBI | n/a |
| Disk space | Full Bakta database is about 70 GB; `light` is much smaller (less precise). Each run needs more for genomes and intermediates | `df -h .` |
| RAM and cores | 8 cores and 16 GB is enough for a small test run | `sysctl -n hw.ncpu` |

### 1. Get the code

```bash
git clone https://github.com/johnkenjikono/Archive-2.git
cd Archive-2
```

All commands below are run from inside the new `Archive-2` folder.

### 2. Install everything (one time)

```bash
CONDA_SUBDIR=osx-64 conda env create -f environment.yml
```

This takes 5 to 15 minutes. It creates one conda environment called `ecotype` holding Bakta, Panaroo, MAFFT, VeryFastTree, the NCBI download tool, Java, Python and every Python package. The `CONDA_SUBDIR=osx-64` part is needed on Apple Silicon Macs because Panaroo is not built natively for them. The Intel versions run through Rosetta. If a program later complains about Rosetta, run `softwareupdate --install-rosetta --agree-to-license` once.

Check it worked:

```bash
conda activate ecotype
datasets --version              # NCBI download tool
java -version                   # needed by EcoSim
bakta --version
```

All three should print a version number, not an error.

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

Do not start with the default of 200 genomes: that takes hours. Use **10 genomes** on a species with a close, well-known relative. This one takes about 25 minutes on an 8-core laptop with `db-light`.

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

**What you should see:** the log announces each step in order (download, Bakta, Panaroo, tree, rarefaction, EcoSim, parsing, plotting). Bakta and EcoSim take the longest. If the run is interrupted, rerun the same command: finished genomes and trees are skipped.

### 6. Read the results

Everything is in a folder named after the species, inside the folder you ran from:

```
Treponema_pallidum/ecosim_output_core_gene_alignment/
```

Start with these:

| File | What it tells you |
|---|---|
| `ecotype_plots/full_core_genome_results.png` | The tree with each ecotype in its own color. This is the main figure |
| `ecotype_plots/full_core_genome_results_pie.png` | How many genomes fall in each ecotype |
| `ecotype_summary.csv` | Ecotype count for every replicate, including the full core genome. `fit_ok` is `False` for a run EcoSim could not fit: do not read its count as an estimate |
| `rarefaction_by_gene_count.csv` | How the count changes with 1, 4, 6, 20, 100 genes. Stable numbers mean a trustworthy estimate |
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
| Java 8+ | Step 8 (EcoSim) | Yes (OpenJDK) |

**EcoSim is bundled.** `tools/ecosim.jar` and its helper binaries in `tools/bin/` ship with the repo. The binaries in `tools/bin/` are **macOS arm64 (Apple Silicon)** builds. The jar is EcoSim 2.1.7 plus upstream commit [48b2499](https://github.com/sandain/ecosim/commit/48b249933c72f0afdfb79eeecefdbd43698e1b95) (Java only), which replaces an alignment reader that fetched one byte per system call: without it, step 8 spent about 50 minutes on Modal (5 minutes on a Mac) reading a 200-genome core alignment that EcoSim then analyses in a few seconds. The binaries are unchanged 2.1.7 builds (see `tools/build_ecosim_linux.sh`). On Intel Macs or any other platform, supply EcoSim binaries built for that platform (see [Configuration](#configuration)).

---

## Installation

### 1. Environment and dependencies

```bash
CONDA_SUBDIR=osx-64 conda env create -f environment.yml
```

Creates the `ecotype` conda environment from conda-forge + bioconda only. `CONDA_SUBDIR=osx-64` is for Apple Silicon (see [step 2](#2-install-everything-one-time)); skip it on Linux.

On Linux, also build EcoSim's helper programs once. The ones in `tools/bin/` are macOS builds, and step 8 cannot run without Linux ones:

```bash
bash tools/build_ecosim_linux.sh   # needs git, make, gcc and gfortran; writes tools/linux/bin/, which the pipeline then uses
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
| `ECOSIM_DIR` | `tools/` (`tools/linux/` on Linux and WSL) | Working directory for EcoSim (must contain its `bin/` helpers) |

---

## Usage

### Graphical interface

The window collects the common `pipeline.py` options and runs it for you, so you do not need to assemble a command. Some options exist only on the command line: `--oversample`, `--no-dedup`, `--mask-recombination`, `--gene-counts`, `--per-replicate-trees`, `--shared-tree` and `--no-auto-outgroup`.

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
| **Analysis** box | Clone threshold (`--clone-threshold`), Full core genome comparison (`--no-full-core` when unchecked), every gene at the 1-gene level (`--each-gene`), double-precision trees (`--double-precision`, which is the default; `--no-double-precision` when unchecked), replicates per gene count (`--replicates`) |
| **Extra analyses** box | ANI within vs. between ecotypes (`--ani`), source papers with Claude summaries (`--papers`), ecotype x host/niche (`--niche`), gene content x ecotype (`--gene-content`). These run after step 10, so they need Stop step 10; ANI also needs start step 1 or 2 (or an existing `fastani.tsv`) |
| **Other delimitation methods** box | GMYC (`--gmyc`), MED (`--med`), AdaptML (`--adaptml`, after step 10), TreeCluster with its default thresholds (`--treecluster`), mPTP (`--mptp`), fastbaps (`--fastbaps`), PopPUNK (`--poppunk`) and PopCOGenT (`--popcogent`). Each needs its tool installed (see [All options](#all-options)). TreeCluster, mPTP and fastbaps need a run that includes step 6, PopPUNK and PopCOGenT a start at step 1 or 2 |
| **Outputs to keep** box | One checkbox per `--keep` item (see [Outputs](#outputs)). Unchecking a default adds `--discard`, checking an extra one adds `--keep` |

**Run:** **Run pipeline** starts one job at a time. The status line next to the buttons shows the current step and elapsed time, and the progress bar below counts genomes during Bakta and replicates during EcoSim (it pulses during steps that don't report a count). The working directory and Bakta database folder are remembered between launches (in `~/.ecotype_ui.json`). The log is the same output as the terminal, including the quoted command so you can replay it, with step headers in bold and errors and warnings in color. **Open results folder** opens the results once a run finishes, and **Open interactive tree** opens the ecotype tree in your browser (with a CSV batch, you pick which species). **Stop** ends the job and leaves partial output on disk so you can raise **Start step** and continue; a run that ends at **Stop after step** keeps what the next step needs, so it can be resumed the same way. Closing the window while a run is going asks before it stops the job.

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

### Resuming

Every step can be skipped with `--start-step N`. For example, to rebuild the tree and everything after it from an existing core alignment:

```bash
python pipeline.py --species "Bacillus subtilis" --start-step 4 \
  --input-fasta path/to/core_gene_alignment.aln \
  --outgroup-id GCF_000009045.1
```

When resuming at step 3 or later, pass `--outgroup-id` to skip the NCBI lookup. Use `--outgroup-id outgroup` if an outgroup genome was annotated in the original run. `--no-auto-outgroup` adds nothing there: an outgroup is only chosen in a run that annotates genomes (one that includes step 2).

`--keep` and `--discard` hold for the run they are given to, so give them again when you resume: a resumed run deletes the rarefaction FASTAs, for example, unless it is itself told to keep them. `output_roary/` is the exception. A resume leaves it in place when an earlier run of the folder was told to keep it (`--keep panaroo` or `--keep all`), because the alignment in it can otherwise only be made again by annotating and clustering the genomes.

A step can be skipped only while the files it reads are still on disk. Steps 5–7 read `pipeline_temp_<alignment>/` (the sorted alignment and the unrooted tree), which a run deletes when it finishes, and step 8 reads the rarefaction FASTAs, which are deleted after EcoSim unless you `--keep rarefaction`. So in a folder whose run finished, resume at step 4 (with the alignment) or at step 9 (to parse the results again). If the inputs of the step you start at are gone, the pipeline says which and stops before it deletes any earlier results.

If EcoSim can't be found or fails on any run, the pipeline stops after step 8 with a non-zero exit status and the rarefaction FASTAs and rooted tree are **kept**, so `--start-step 8` can pick up from there: results that already finished are reused and only the failed runs are repeated. A result is reused only if it is complete (it holds a hill-climb result and demarcated ecotypes) and was saved by the same EcoSim version as the jar now in use, and only by a run that starts at step 8: any run that includes step 7, such as the original command run again, rewrites the rarefaction FASTAs and redoes every EcoSim run. A run also counts as failed when EcoSim reports that its demarcation helper program did not run: it exits normally all the same and saves every genome as its own ecotype. If one of its confidence-interval helpers fails, the result is kept with a warning and that interval is blank in `ecotype_summary.csv`; the ecotypes do not depend on it. A run can also fail the same way on every rerun: EcoSim throws an exception on some very small trees, and with `--per-replicate-trees` a draw whose own tree step 7b could not build has none for step 8 to use (step 8 builds no trees, so only a start at step 7 can repair that). `--start-step 9` goes on without the failed runs. It summarises the results that exist and then removes the inputs step 8 had kept for the rerun (unless you `--keep rarefaction`), but it stops if the full core genome result is the one missing, because the plots and niche tests would show a rarefaction replicate in its place (that fallback is for `--no-full-core` runs). `--gmyc` and `--med` belong to step 8 and run there whether or not an EcoSim run failed, as long as one succeeded.

### All options

```
python pipeline.py [OPTIONS]

Input (one required)
  --species TEXT           Species to download, e.g. "Bacillus subtilis"
  --csv-file PATH          Batch file: column 1 = species, column 4 = outgroup

Download (step 1)
  --sample-size INT        Distinct genomes to end up with (default: 200; more = longer runs, more memory)
  --oversample PERCENT     Extra assemblies to download, trimmed after clone collapsing (default: 15, so 200 becomes 230; 0 = off)
  --seed INT               Sampling seed, for reproducible genome sets (default: 42)

Annotation / pan-genome (steps 2–3)
  -d, --db PATH            Bakta database (required when starting at step 1 or 2)
  --bakta-jobs INT         Genomes annotated in parallel (default: threads // 4)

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
  --gene-counts N [N ...]  Core genes per replicate (default: 1 4 6 20 100)
  --replicates INT         Random replicates per gene count (default: 20); each one is an EcoSim run
  --each-gene              At the 1-gene level, run every core gene once instead of random replicates
  --no-full-core           Skip the EcoSim run on the complete core genome (and the comparison to it)
  --per-replicate-trees    Build one tree per replicate (step 7b) instead of running every replicate against the full core-genome tree (the default)

Outputs (see "Outputs")
  --keep ITEM[,ITEM]       Also keep these (repeatable; "all" keeps everything). For this run only: give it again on a resume
  --discard ITEM[,ITEM]    Drop these defaults (repeatable; "all" drops everything). --keep wins

Optional analyses
  --ani                    FastANI all-vs-all on the genomes (step 2), then ANI within vs. between ecotypes
  --papers                 Each genome's BioProject and linked PubMed papers, with Claude summaries (ANTHROPIC_API_KEY)
  --niche                  Ecotype x host/niche/country association from BioSample metadata (ANTHROPIC_API_KEY)
  --gene-content           Accessory genes associated with ecotype, and genes specific to one ecotype
  --gmyc                   GMYC delimitation on the full core-genome tree (needs R, see below)
  --med                    Minimum Entropy Decomposition on the core alignment (adapted to one row per genome; see steps/med.py)
  --adaptml                AdaptML habitats/populations from the tree and the --niche labels (re-implementation; see steps/adaptml.py)

Other delimitation methods, beside EcoSim (steps/delimitation.py; output in <species>/delimitation/)
  --treecluster [T ...]    TreeCluster max_clade on the rerooted tree, one clustering per threshold T
                           (substitutions/site); without values the ladder 0.001 0.003 0.01 0.03
  --fastbaps               fastbaps (BAPS) populations from the core alignment (needs R with fastbaps)
  --mptp                   mPTP on the rerooted tree (needs mptp)
  --poppunk                PopPUNK strain clusters from the assemblies, in step 2 (needs poppunk)
  --popcogent              PopCOGenT gene-flow units from the assemblies, in step 2 (needs a PopCOGenT checkout)
```

`--niche` and `--adaptml` need an Anthropic credential: `ANTHROPIC_API_KEY`, set in the shell or in a `.env` file in the repository folder. The pipeline looks for it when it starts and stops at once without one, instead of finding out after step 10. `--papers` only prints a warning, because its BioProject and paper tables are written without the summaries.

The other delimitation methods are checked at the start in the same way, each only when the step that runs it is in the run: `--poppunk` needs `poppunk` and `--popcogent` its four variables (step 2), `--treecluster` needs `TreeCluster.py`, `--mptp` needs `mptp` and `--fastbaps` needs `Rscript` (step 6), and `--gmyc` needs `Rscript` with `ape` and `splits` (step 8). A run that asks for a method whose tool is missing stops at once, rather than print one warning when it reaches that step, hours in: for the two step-2 methods the genomes they need are deleted straight after.

Each method writes `<method>_membership.csv` in `ecotype_membership.csv`'s columns. TreeCluster writes one
file per threshold (`treecluster_t0.01_membership.csv`). With `--niche`, every method's clusters are tested
against host, niche and country beside EcoSim's ecotypes; the same goes for GMYC's and MED's.
The tests are in `method_niche_association.csv` and the counts behind them in `method_niche_crosstab.csv`,
both in the EcoSim output folder. PopPUNK, PopCOGenT and fastbaps run on the ingroup only, since an outgroup's
distances would set their thresholds. With the *C. muridarum* outgroup in its alignment, fastbaps split 23
*C. trachomatis* genomes 22 + 1; without it, it found 4 populations, which refine PopPUNK's 3 lineages.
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
| 3 | **Panaroo** | Builds the pan-genome in `strict` clean mode and a core-gene alignment with MAFFT (`core_gene_alignment.aln`). Panaroo's core includes the outgroup, so `pangenome/core_gene_counts.csv` also reports the ingroup-only core (genes in ≥95% of ingroup genomes) and how many of those the outgroup shares. |
| 4 | **Sort** | Checks that all sequences are the same length, moves the outgroup to the top of the alignment and puts the other genomes in name order. Panaroo writes them in a different order on each run, and the next steps depend on that order. |
| 4b | **Collapse clones** | Genomes whose core alignments differ at no more than 10⁻⁵ of sites (`--clone-threshold`; 0 means identical only) are collapsed to one representative. A gap against a base counts as a difference. Groups are built greedily in alignment order: each genome joins the closest representative within the threshold, so members are within the threshold of their representative (and at most twice it of each other). `clone_groups.csv` records each genome's differences from its representative. The root genome is never collapsed, and genomes identical to it form their own group, because EcoSim never places the outgroup in an ecotype. Identical sequences give EcoSim zero-length branches and extra taxa without adding information. Every genome is listed in `clone_groups.csv`, and collapsed genomes get their representative's ecotype in the parsed results. `--no-dedup` turns this off. |
| 4c | **Trim to sample size** | If more than `--sample-size` representatives remain, a seeded random pick cuts them down to that number, plus the outgroup. A dropped representative's clones go with it and leave `clone_groups.csv`. Skipped with `--oversample 0`, `--no-dedup` or `--input-fasta`, and in a run that starts after step 1: a resume keeps every genome the earlier run downloaded. Whatever those options say, a run that goes on to EcoSim (one that does not stop at step 6 or earlier) is held to 300 sequences by the same pick: the root and 299 others. The tree step builds on no more than 300, and would otherwise leave out the genomes with the highest accession numbers while the rarefaction FASTAs and `clone_groups.csv` kept them, so that they reached EcoSim and got no ecotype. A run that stops at step 6 or earlier keeps every genome. Resumed with more than 300 sequences, a start at step 5, or at step 6 or 7 with `--per-replicate-trees`, is refused, because it would build a tree on only part of the set: start at step 4 to have the set cut. A start at step 6 or 7 on the shared tree builds no tree, and gives EcoSim every genome of the tree that is there. |
| 4d | **Mask recombination** | Only with `--mask-recombination`. [Gubbins](https://github.com/nickjcroucher/gubbins) finds stretches of each branch whose SNP density marks them as imported by recombination, and they are replaced by gaps, leaving the clonal frame that EcoSim's model assumes. Gubbins reads where SNPs sit along the genome, and Panaroo concatenates core genes in file-name order, so the genes are first put back in the order they sit in one reference genome (Bakta locus tags count along the chromosome; the genome placing the most core genes is used), and Gubbins's blocks are mapped back afterwards. Only the ingroup goes to Gubbins (VeryFastTree as its tree builder, `--filter-percentage 100` so no genome is dropped, and the run stops if one is missing from its tree); the outgroup is another species, whose long branch is where false positives are likeliest, and is left unmasked. Masking happens after clone collapsing. EcoSim bins on the tree and VeryFastTree treats gaps as missing data, so a masked site counts as unknown rather than as a difference. Writes `recombination_masking.csv`, `recombination_predictions.gff` and `recombination_per_branch.tsv`. A restart reuses Gubbins's results for an identical alignment. |
| 5 | **Tree** | Builds a maximum-likelihood tree with VeryFastTree (`-nt -gtr -gamma -double-precision`) on all threads, with SH-like local support values, saved as `full_core_tree_support.nwk`. Rarefaction trees skip support (`-nosupport`). The tree is built in double precision because a single-precision build cannot hold a branch shorter than about 0.0005 substitutions per site, and writes every shorter one at that length. On a two-megabase alignment that is a thousand substitutions, so genomes a handful of substitutions apart come out as far apart as genomes a thousand apart, and EcoSim, which reads its clusters off the branch lengths, reports too many ecotypes. `--no-double-precision` builds with that floor, as every run before this option did. A tree file shows which it is: nine decimals in double precision, five in single. A cached tree of the other precision is built again, a start at step 6 or 7 on one is refused (start at step 5), and a start at step 8 on one warns. The builder is chosen for that: VeryFastTree if it is installed, otherwise the builder that sits beside EcoSim's helper programs (a VeryFastTree in `tools/bin`; on Linux and Intel Macs EcoSim's own FastTree, which `tools/build_ecosim_linux.sh` compiles in double precision). A single-precision FastTree on the `PATH` is passed over, and the run says so. Only a machine with no other builder is stopped, when the run starts. |
| 6 | **Reroot** | Roots the tree on the outgroup with Biopython. GCA/GCF accession variants are matched automatically. Support values are dropped from the rooted tree, because rerooting leaves the ones near the root on the wrong branches. Branch lengths are written with ten decimals, so the short branches of a double-precision tree reach EcoSim as they were built (five decimals would write every branch under ten substitutions in two megabases as zero). `--stop-step 6` stops here. |
| 7 | **Rarefaction** | Creates 100 sub-alignments (change with `--gene-counts` / `--replicates`; `--each-gene` runs every core gene once at the 1-gene level) by concatenating whole core genes drawn at random without replacement: 1, 4, 6, 20 and 100 genes, 20 replicates each. Gene boundaries come from Panaroo's `core_alignment_header.embl`, which must sit next to the alignment (checked before step 4 starts). Genes that are all gaps in any genome, which is how Panaroo pads a gene a genome lacks, are not sampled. With `--mask-recombination` the draws come from the masked alignment, so a gene Gubbins masks entirely in some genome leaves the pool too (step 4d logs how many). The genes in each replicate are listed in `rarefaction_genes.csv`. This shows how the ecotype estimate changes with the number of genes. The whole core alignment is also added as one more replicate, `full_core_genome` (every core gene), so each subset can be compared with it; its tree is the step-5 tree. `--no-full-core` turns this off. |
| 8 | **EcoSim** | Runs `ecosim.jar` (demarcation mode, no GUI, 6 GB heap) on each sub-alignment against the step-6 full core-genome tree, the lab's [`Rare.sh`](https://github.com/Jocelyn0830/Bacillus-Genomes/blob/main/rarefaction/Rare.sh) protocol. EcoSim reads only the alignment's length and outgroup name from the FASTA; the binning curve it fits comes from the tree, so replicates differ only through their sequence length. Per-replicate trees left by an older run are deleted, and a resume at step 8 reruns any result that may have used one. |
| 9 | **Parse** | Counts the demarcated ecotypes in each EcoSim XML file and writes `ecotype_summary.csv`, plus `ecotype_membership.csv` listing which genome is in which ecotype for every replicate (clones expanded). It then compares every replicate with the full core genome: `rarefaction_comparison.csv` (per replicate), `rarefaction_by_gene_count.csv` (per gene count) and `ecotype_support.csv` (how often each full-core ecotype is recovered exactly at each gene count). `ecotype_summary.csv` also carries EcoSim's own confidence intervals for npop (number of ecotypes), omega and sigma, and `ecotype_tree_support.csv` gives the SH-like support of each full-core ecotype's clade. `ecotype_summary.csv` also says how well each run fitted: `criterion` is the fit tolerance EcoSim ended at (it starts at 1.50x and loosens it to 2.00x, then 5.00x, while the fit has zero likelihood), `likelihood` is the likelihood it reached there, and `fit_ok` is `False` when that likelihood is zero or npop, omega or sigma is not a finite number. EcoSim saves a result and demarcates ecotypes even then, and step 9 prints a warning with the number of such runs. They are **not** left out of the averages or the support values: `rarefaction_comparison.csv` repeats `criterion` and `fit_ok` for each replicate, and `rarefaction_by_gene_count.csv` counts them per gene count in `failed_fits`. |
| 10 | **Plot** | Draws the tree EcoSim used for the full core genome (or, with `--no-full-core`, each 100-gene replicate) with every ecotype in its own color (`ecotype_plots/*.png`), plus an iTOL `TREE_COLORS` file per tree for the [iTOL](https://itol.embl.de) viewer, and a pie chart of genomes per ecotype (`*_pie.png`) in the same colors, and an interactive tree (`*_interactive.html`, opens offline in any browser) whose tips show ecotype, clones and any `--niche` / `--papers` metadata, with links to NCBI and PubMed. |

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
| `rarefaction` | deleted after EcoSim | `rarefaction_fastas_<alignment>/` |
| `ecosim_xml` | **kept** | the EcoSim XML per replicate. Needed to rerun steps 9–10 |
| `ecotypes` | **kept** | `ecotype_membership.csv` and the three full-core comparison tables |
| `tree_plots` | **kept** | `ecotype_plots/*.png` + iTOL color files |
| `pie_charts` | **kept** | `ecotype_plots/*_pie.png` |

`ecotype_summary.csv`, `clone_groups.csv` and `rarefaction_genes.csv` are always kept. `pipeline_temp_<alignment>/` (sorted FASTA, unrooted tree) is deleted when a run finishes step 10; a run that stops earlier or fails keeps it so it can be resumed, and the tree in it is reused only while the sorted FASTA is unchanged and the precision asked for is the one it was built in. Every run also writes `run_parameters.json` with its settings and the kept/discarded items.

A resume (`--start-step 2` or later) does not replace `run_parameters.json`: it is added to the file's `invocations` list with its own settings, software versions and start and stop steps. The settings at the top are the ones the data in the folder was made with. A resume leaves there what belongs to the steps it skips, such as the sample size and seed of step 1, and as it finishes a step it puts that step's settings there: the Bakta database, `--ani`, `--poppunk` and `--popcogent` (step 2, which also settles `outgroup`), the clone threshold, `--no-dedup`, `--mask-recombination` and `--outgroup-id` (step 4), the tree's precision (`double_precision`, step 5; a record without it is from a run before the option, whose tree is single precision), the tree-based methods (step 6), the gene counts, replicates and tree mode (step 7), and `--gmyc` and `--med` (step 8). The other entries at the top (`started`, `threads`, `kept`, `software` and the analyses that run after step 10) stay those of the run that began the record; every invocation lists its own. A start at step 2 on genomes that step 1 did not draw, as from the window's Local genome folder mode, begins a new record. Step 1 also saves the assemblies it drew, and how many NCBI listed at the time, in `sampled_accessions.json`.

```bash
python pipeline.py --species "Bacillus subtilis" --db bakta_db/db --keep core_alignment   # defaults + the alignment
python pipeline.py --species "Bacillus subtilis" --db bakta_db/db --discard all --keep rerooted_tree,ecotypes
python pipeline.py --species "Bacillus subtilis" --db bakta_db/db --keep all               # keep every intermediate
```

`<alignment>` is the alignment file name without its extension, which is `core_gene_alignment` in a normal run.

The final results folder contains:

```
ecosim_output_core_gene_alignment/
├── sim_species_g1_t1_results.xml     # one EcoSim result per rarefaction replicate
├── ...
├── sim_species_g100_t20_results.xml
├── full_core_genome_results.xml      # EcoSim on every core gene
├── ecotype_summary.csv               # file,ecotype_count + EcoSim npop/omega/sigma and their confidence intervals,
│                                     #   then criterion,likelihood,fit_ok (how well EcoSim fitted that run)
├── ecotype_tree_support.csv          # SH-like support of each full-core ecotype's clade
├── full_core_tree_support.nwk        # step-5 tree (unrooted) with support values
├── ecotype_ani.csv                   # --ani: ANI within vs. between ecotypes (+ to the outgroup)
├── genome_sources.csv, papers.csv    # --papers: BioProject, submitter, linked papers + Claude summaries
├── rarefaction_comparison.csv        # per replicate vs. full core: count difference, adjusted Rand index, ecotypes recovered,
│                                     #   criterion, fit_ok
├── rarefaction_by_gene_count.csv     # the same, averaged per gene count; failed_fits = replicates with fit_ok False (included)
├── ecotype_support.csv               # per full-core ecotype: share of replicates that recover it exactly, per gene count
├── ecotype_membership.csv            # file,gene_count,trial,ecotype,ecotype_size,taxon,representative
├── clone_groups.csv                  # representative,member,group_size (one row per genome)
├── recombination_masking.csv         # --mask-recombination: genome,blocks,masked_sites,masked_fraction; the "all"
│                                     #   row counts every block and the columns masked in at least one genome
├── recombination_predictions.gff     # --mask-recombination: Gubbins blocks (coordinates in reference gene order)
├── recombination_per_branch.tsv      # --mask-recombination: Gubbins per-branch statistics, incl. r/m
├── rarefaction_genes.csv             # which core genes went into each replicate
└── ecotype_plots/
    ├── full_core_genome_results.png               # tree colored by ecotype
    ├── full_core_genome_results_itol_colors.txt
    ├── full_core_genome_results_pie.png           # genomes per ecotype
    └── full_core_genome_results_interactive.html  # ecotype overview; click to zoom to every strain, with per-genome metadata and paper links
```

To plot other replicates, or to re-plot after the run:

```bash
python steps/visualize_ecotypes.py Species_name/ecosim_output_core_gene_alignment --gene-count 20
```

`ecotype_membership.csv` already lists which genome is in which ecotype, including collapsed clones. For a spreadsheet with one row per ecotype (it lists only the representatives EcoSim saw, not collapsed clones), run:

```bash
python steps/post_processing.py Species_name/ecosim_output_core_gene_alignment
# → .../parsed_results/*.xlsx
```

---

## Performance tuning

| Knob | Effect |
|---|---|
| `--threads` | Used by every step. VeryFastTree and EcoSim scale well with more threads. |
| `--bakta-jobs` | Genomes annotated at the same time. Each job gets `threads / jobs` threads. Lower it if you run out of RAM, since every Bakta job loads its own database indexes. |
| `--sample-size` | Bakta time grows linearly with genome count; Panaroo and tree building grow faster than that. |
| `memory_gb` in `pipeline.py` | EcoSim Java heap (default 6 GB). Raise it for very large alignments. |
| `--per-replicate-trees` | Off by default. Adds step 7b, one VeryFastTree run per replicate, one after another: on the 200-genome *Listeria* test (2.4 Mb alignment, 16 CPUs) the 25 trees of 5 replicates × 1–100 genes took about 12 minutes, most of it the 100-gene draws, so the default 20 replicates cost roughly 45 minutes. Without it the rarefaction replicates differ only in alignment length (see step 7b). |
| `--no-double-precision` | Double-precision trees are the default and take about as long as single-precision ones, with more memory: 1.8 GB against 1.1 GB for 200 genomes and 120,000 sites in one test. Memory grows with the alignment length, which by extrapolation makes 16 to 21 GB for 200 genomes and two megabases; nothing that large has been measured. If the tree step is killed for lack of memory, `--start-step 5 --no-double-precision` builds the tree with the single-precision floor (see step 5), and its ecotype count should be read with that in mind. |
| `--mask-recombination` | Adds one Gubbins run in step 4. Its time grows roughly with the square of the number of genomes; the core-genome size and the number of SNPs matter too. |

Steps 2 and 5 skip genomes and trees whose output already exists, so an interrupted run can be restarted without redoing that work. Step 5 reuses a tree only if it was built on the same sorted FASTA and in the precision asked for.

---

## Running steps on their own

Every module also works as a standalone script:

```bash
# Put the outgroup (or the largest accession number) first
python steps/move_largest_numeric.py alignment.aln sorted.fasta

# Build trees for every *.fasta in ./tree_rdy_fastas → ./trees_final
python steps/run_trees.py [--fast] [--max-sequences N]

# Root a tree
python steps/reroot_tree.py sorted.fasta unrooted.nwk rooted.nwk [outgroup_id]

# Mask recombination found by Gubbins, in place (same as `pipeline.py --mask-recombination`)
python steps/recombination.py sorted.fasta core_alignment_header.embl gene_presence_absence.csv out_dir [outgroup_id]

# Rarefaction sub-alignments (Panaroo's core_alignment_header.embl is looked for next to the alignment)
python steps/rarefaction.py sorted.fasta [--output-folder DIR] [--gene-header core_alignment_header.embl]

# EcoSim on a folder of FASTAs. --ecosim-dir is the folder whose bin/ holds EcoSim's helpers (tools on a Mac,
# tools/linux on Linux); without it EcoSim finds no helpers and writes no results
python steps/run_ecosim.py rarefaction_fastas/ --full-tree-path rooted.nwk \
  --output-dir ecosim_results --ecosim-dir tools [--memory-gb 24]

# Summaries
python steps/parsing.py                        # counts ecotypes in ./ecosim_results
python steps/post_processing.py ecosim_results # per-ecotype membership spreadsheets

# Do ecotypes match host / isolation source / country? (Claude labels the BioSample metadata;
# needs ANTHROPIC_API_KEY. Same as `pipeline.py --niche`.)
python steps/niche_metadata.py Species_name/ecosim_output_core_gene_alignment "Species name"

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

steps/             One module per pipeline step, each also runnable on its own
  download_outgroup.py      NCBI outgroup / type-strain lookup and download
  move_largest_numeric.py   Step 4: alignment check and outgroup ordering
  recombination.py          Step 4d (--mask-recombination): Gubbins on genome-ordered core genes, masking
  test_recombination.py     Unit tests for step 4d (a fake run_gubbins.py, so Gubbins is not needed)
  test_rarefaction_trees.py Unit tests for steps 7-8 (shared full core-genome tree)
  run_trees.py              Step 5: VeryFastTree/FastTree wrapper
  reroot_tree.py            Step 6: outgroup rooting
  rarefaction.py            Step 7: gene-window sub-alignments
  run_ecosim.py             Step 8: EcoSim batch runner
  parsing.py                Step 9: ecotype counts
  niche_metadata.py         Optional (--niche): ecotype x host/niche/country association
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

tools/             Bundled EcoSim
  ecosim.jar, bin/          EcoSim and its native helpers (macOS arm64)
  build_ecosim_linux.sh     Builds the Linux helpers (used by modal_app.py)
```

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
| `gene_length (1000) exceeds alignment length` | The core alignment is too short for rarefaction, usually because too few genes are shared. Check the genome set and outgroup |
| `EcoSim jar not found` / `Java not found` | Install Java 8+. Set `ECOSIM_JAR` if you moved the jar |
| EcoSim fails on Intel Macs | The bundled `tools/bin/` helpers are Apple Silicon only. Point `ECOSIM_DIR` at a directory with binaries for your platform |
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
