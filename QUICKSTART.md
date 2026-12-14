# Quick Start Guide

The short version of [README.md](README.md). Works on Apple Silicon and Intel Macs, Linux, and Windows through WSL.

## 🚀 First Time Setup

You need [Miniforge](https://github.com/conda-forge/miniforge) (or any conda). On a Mac you also need [Homebrew](https://brew.sh) and `brew install gcc libomp`, for the libraries EcoSim's helper programs use. The conda environment provides Python and everything else.

Either download the ready-to-run bundle for your machine (see [DOWNLOAD.md](DOWNLOAD.md)) and unpack it, or clone:

```bash
git clone https://github.com/johnkenjikono/Archive-2.git
cd Archive-2

# One time: checks EcoSim's helpers, creates the "ecotype" conda environment, checks that the pipeline starts.
# On Linux it builds the helpers; on an Intel Mac a clone lacks them and it prints the command that builds them.
bash install.sh

# Bakta database: light (~4 GB unpacked) for a first test, or drop --type light for the full ~70 GB one
conda run -n ecotype bakta_db download --output ~/bakta_db --type light
```

## 🏃 Running the Pipeline

Activate the environment in every new terminal:

```bash
conda activate ecotype
```

```bash
# Desktop UI (no CLI flags)
python ui/ui.py

# Small test run: 10 genomes. It took about 25 minutes on an 8-core laptop when it was timed,
# before the EcoSim step ran 100 replicates per gene number; it has not been timed since
python pipeline.py --species "Treponema pallidum" --outgroup "Treponema paraluiscuniculi" \
    --sample-size 10 --db ~/bakta_db/db-light --threads 8

# Many species from a CSV (column 1 = species, column 4 = optional outgroup)
python pipeline.py --csv-file species.csv --db ~/bakta_db/db-light

# Resume a stopped run from a later step
python pipeline.py --species "Treponema pallidum" --db ~/bakta_db/db-light --start-step 5

# An EcoSim step (8) that stopped or was interrupted goes on from the replicates that were done
python pipeline.py --species "Treponema pallidum" --start-step 8 --outgroup-id outgroup

# All options
python pipeline.py --help
```

`--db` takes the `db` or `db-light` subfolder, not `bakta_db` itself.

## 🔧 Running steps on their own

```bash
python steps/move_largest_numeric.py input.fasta output.fasta
python steps/run_trees.py [--fast] [--max-sequences N]
python steps/reroot_tree.py sorted.fasta tree.nwk output.nwk
python steps/dedup_clones.py sorted.fasta sorted.fasta clone_groups.csv   # --threshold, default 1e-5
python steps/rarefaction.py core_gene_alignment.aln                        # a FASTA per gene subset; needs core_alignment_header.embl alongside
python steps/parsing.py ecosim_output_X                                    # ecotype counts + membership CSV, and the comparison tables from the stored replicates (from the replicates' result files where none can be read from the store)
python steps/visualize_ecotypes.py ecosim_output_X                         # trees colored by ecotype + the rarefaction figure
python -m steps.habitat_tree ecosim_output_X                               # habitat test up the tree (after --niche)
python -m steps.subtree_ecosim ecosim_output_X --dry-run                   # nodes --subtree-ecosim would run
python steps/confidence.py ecosim_output_X --print                         # write CONFIDENCE.md again and show it
```

The rarefaction itself, many EcoSim replicates on one tree, has no command of its own: it runs in steps 7 and 8 of `pipeline.py`. `steps/rarefaction.py` writes the sub-alignments that `--per-replicate-trees` uses, and says how much that is before it writes: with the default gene numbers and replicates 63,100 copies of a gene for every genome, by estimate about 12.6 GB for 200 genomes and genes of 1,000 bp on average.

## 📁 Output Files

Everything lands in `<Species_name>/`:

- `ecosim_output_core_gene_alignment/` - the species' EcoSim result, `CONFIDENCE.md` (how far to trust each output: high, moderate, low or cannot say, with the reasons; read it first), `ecotype_summary.csv` (its number of ecotypes), `rarefaction_counts.csv` (the number of ecotypes of every rarefaction replicate), `rarefaction_by_gene_count.csv`, `ecotype_membership.csv`, and `ecotype_plots/` (the tree colored by ecotype and the rarefaction figure, `rarefaction_ecotype_counts.png`)
- `pangenome/` - Panaroo gene presence/absence table and summary statistics
- `gene_content_note.txt` (with two CSVs) - whether some genomes lack much of the gene content the others share
- `step_timings.csv` - how long each step took (also printed as ⏱ lines and a table at the end of the run)
- `run_parameters.json` - settings, tool and database versions, and which outputs were kept

Choose what is kept with `--keep ITEM` / `--discard ITEM` (e.g. `--keep core_alignment`, `--discard all --keep rerooted_tree`).

## ❌ Troubleshooting

| Issue | Solution |
|-------|----------|
| `VeryFastTree/FastTree not found` or `datasets` not found | `conda activate ecotype` |
| EcoSim fails on Intel Mac: step 8 stops with `EcoSim could not start one of its helper programs` | The bundled `tools/bin` helpers are Apple Silicon only. Use the Intel bundle ([DOWNLOAD.md](DOWNLOAD.md)) or build them: `brew install gcc && ECOSIM_CC=gcc-15 bash tools/build_ecosim_linux.sh tools/intel` |
| `needs Java` / `needs the Java compiler, javac` / `EcoSim could not be started` | The EcoSim step needs a JDK: `conda activate ecotype`. If step 8 had begun, go on with `--start-step 8` |
| `step 8 has not finished` | The EcoSim step stopped or was interrupted, or step 7 drew the gene subsets again since it ran: run it with `--start-step 8` |
| `install.sh` says libraries are missing | Mac: `brew install gcc libomp`. Ubuntu/WSL: `sudo apt install -y libgfortran5 libgomp1`. Then run it again |
| `No module named '_tkinter'` | The `ecotype` environment is not active. Run `conda activate ecotype` |
| Panaroo finds 0 core genes | Use a closer outgroup or more genomes (`--sample-size`) |
| A step is "Killed" | Out of memory: add `--bakta-jobs 1` or lower `--threads` |

More in the [README's Troubleshooting section](README.md#troubleshooting).
