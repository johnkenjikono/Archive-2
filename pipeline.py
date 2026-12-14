import argparse
import contextlib
import io
import csv
import glob
import hashlib
import inspect
import platform
import subprocess
import sys
import shutil
import os
import zipfile
import json
import random
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from datetime import datetime

from Bio import Phylo
from Bio.SeqIO.FastaIO import SimpleFastaParser

# For outgroup download
from steps.download_outgroup import (download_ncbi_fasta, select_outgroup, find_typestrain,
                                     OUTGROUP_INFO, outgroup_label, datasets_lookup)

# Imports for the tree and ecosim steps
from steps.move_largest_numeric import move_largest_numeric_to_top
from steps.run_trees import (make_trees_batch, write_error_log, find_fasttree_executable, tree_precision,
                             double_precision_route, single_precision_only)
from steps.reroot_tree import reroot_tree_by_first_fasta, _resolve_outgroup_name
from steps.gmyc import run_gmyc, check_r
from steps.adaptml import run_adaptml
from steps.med import run_med, rarefaction_counts as med_rarefaction_counts
from steps.gene_content import run_gene_content
from steps.rarefaction import (create_rarefaction_fastas, plan_rarefaction, find_gene_header, load_gene_coordinates,
                               genome_names_from_replicates, rarefaction_genome_names, check_genes_tile,
                               NothingToDraw,
                               FULL_CORE_NAME, NAMES_FASTA, DEFAULT_GENE_COUNTS, DEFAULT_REPLICATES)
from steps.rarefaction_counts import (run_rarefaction, start_ecosim, read_store, write_store,
                                      rows_from_result_files, marks_a_chosen_replicate,
                                      write_counts_table, replicate_plan, whole_core_runs, read_manifest,
                                      other_method_rows, describe_level, level_order, STORE, COUNTS_TABLE,
                                      FIT_MODES, ALL_GENES, EXTRA_TRIES, BOOTSTRAP_TABLE, write_bootstrap_table)
from steps.ecosim_steps import EcoSimStepsError
from steps.run_ecosim import run_ecosim_batch, _resolve_ecosim_jar, _resolve_tree_path
from steps.parsing import (summarize_ecotypes_in_folder, write_membership_csv, compare_to_full_core,
                           parse_ecosim_xml, write_tree_support, FULL_CORE_XML)
from steps.dedup_clones import collapse_identical_sequences, trim_representatives, DEFAULT_CLONE_THRESHOLD
from steps.recombination import (mask_recombinant_regions, find_presence_absence, gubbins_command, GUBBINS_ENV,
                                 _sha256)
from steps.visualize_ecotypes import plot_folder
from steps.outputs import KEEP_ITEMS, DEFAULT_KEEP, ALWAYS_KEPT, resolve_keep
from steps.niche_metadata import run_niche_analysis, NICHE_TABLES
from steps.dotenv import load_dotenv
from steps.ani import run_fastani, summarize_ani
from steps.papers import run_paper_lookup
from steps.interactive_tree import write_interactive_tree, record_pangenome_counts
from steps.confidence import note_confidence, clear_confidence
from steps.delimitation import (run_treecluster, run_mptp, run_fastbaps, fastbaps_rarefaction, run_poppunk, run_popcogent,
                                treecluster_thresholds, find_memberships, clear_treecluster, POPCOGENT_VARIABLES)
from steps.timing import StepTimer, TIMINGS_FILE, NUMBERED_STEPS, RESUMED, FAILED
from steps.gene_content_split import (recorded_main_group, split_by_gene_content, launch_split_runs,
                                      check_split_request, forget_recorded_split,
                                      DEFAULT_THRESHOLD as GENE_CONTENT_THRESHOLD, MEASURES as GENE_CONTENT_MEASURES,
                                      LINKAGES as GENE_CONTENT_LINKAGES)

# Falls back to the bundled tools/ecosim.jar / tools/ dir (where bin/ lives) when env vars are unset.
ECOSIM_JAR = _resolve_ecosim_jar()
# tools/bin holds macOS arm64 binaries; Linux ones come from tools/build_ecosim_linux.sh.
# Intel Macs use tools/intel (ECOSIM_CC=gcc-15 bash tools/build_ecosim_linux.sh tools/intel).
def _default_ecosim_dir():
    tools = Path(__file__).resolve().parent / "tools"
    if sys.platform.startswith("linux"):
        return tools / "linux"
    if sys.platform == "darwin" and (tools / "intel" / "bin").is_dir():
        # Not platform.machine(): the osx-64 conda env reports x86_64 under Rosetta on Apple Silicon too.
        try:
            probe = subprocess.run(["/usr/sbin/sysctl", "-n", "hw.optional.arm64"],
                                   capture_output=True, text=True)
            apple_silicon = probe.stdout.strip() == "1"
        except OSError:
            apple_silicon = True  # can't tell: keep the bundled tools/bin
        if not apple_silicon:
            return tools / "intel"
    return tools


def _resolve_ecosim_dir():
    """ECOSIM_DIR, or the bundled folder for this platform. A "~" is expanded here, as run_ecosim_batch does
    when it starts EcoSim: a value set in .env never passes through a shell that would."""
    return os.path.expanduser(os.environ.get("ECOSIM_DIR") or str(_default_ecosim_dir()))


ECOSIM_DIR = _resolve_ecosim_dir()

# Default cap on genomes annotated/clustered: 200 sampled + the outgroup. Raised by --sample-size and --oversample.
# Applied only to a run that starts at step 1.
MAX_GFF_FILES = 201

PANGENOME_FILES = (
    "gene_presence_absence.csv",
    "gene_presence_absence.Rtab",
    "gene_presence_absence_roary.csv",
    "summary_statistics.txt",
)
CORE_ALIGNMENT_FILES = ("core_gene_alignment.aln", "core_alignment_header.embl")

def save_pangenome_outputs(panaroo_results: Path, dest: Path, keep):
    """Copy the Panaroo files named by keep into dest before output_roary/ is deleted."""
    names = (PANGENOME_FILES if "pangenome" in keep else ()) + \
            (CORE_ALIGNMENT_FILES if "core_alignment" in keep else ())
    saved = []
    for name in names:
        src = panaroo_results / name
        if src.exists():
            dest.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dest / name)
            saved.append(name)
    if saved:
        print(f"Saved {', '.join(saved)} to {dest}")

def write_core_gene_counts(panaroo_results: Path, dest: Path, threshold=0.95):
    """Core genes of the ingroup alone, and how many of them the outgroup also carries.

    Panaroo's own core (and so the alignment) is computed with the outgroup included;
    this gives the ingroup-only core for reference. threshold matches Panaroo's default
    --core_threshold. Writes core_gene_counts.csv into dest; None without an outgroup.
    """
    rtab = panaroo_results / "gene_presence_absence.Rtab"
    if not rtab.exists():
        return None
    with open(rtab) as f:
        rows = list(csv.reader(f, delimiter="\t"))
    genomes = rows[0][1:]
    if "outgroup" not in genomes:
        print("No outgroup genome in the Panaroo table; skipped the ingroup/outgroup core gene counts.")
        return None
    og = genomes.index("outgroup")
    ingroup = [i for i in range(len(genomes)) if i != og]
    core = [r[1:] for r in rows[1:] if sum(r[1 + i] != "0" for i in ingroup) >= threshold * len(ingroup)]
    shared = sum(r[og] != "0" for r in core)
    dest.mkdir(parents=True, exist_ok=True)
    out = dest / "core_gene_counts.csv"
    with open(out, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["ingroup_genomes", "core_threshold", "ingroup_core_genes",
                         "shared_with_outgroup", "ingroup_only"])
        writer.writerow([len(ingroup), threshold, len(core), shared, len(core) - shared])
    print(f"Ingroup core genes (in >= {threshold:.0%} of {len(ingroup)} genomes): {len(core)}; "
          f"{shared} also in the outgroup, {len(core) - shared} not. Saved {out}")
    return out
# make_trees_batch builds each tree on at most this many leading sequences.
TREE_SEQ_CAP = inspect.signature(make_trees_batch).parameters["max_sequences_per_run"].default

def oversampled_size(sample_size, percent):
    """Genomes to download so that sample_size distinct ones can survive clone collapsing (rounds up)."""
    return sample_size + (sample_size * percent + 99) // 100

def _cleanup(path, label=None):
    p = str(path)
    name = label or os.path.basename(p)
    try:
        if os.path.isdir(p):
            shutil.rmtree(p)
            print(f"Removed: {name}")
        elif os.path.isfile(p):
            os.remove(p)
            print(f"Removed: {name}")
    except Exception as e:
        print(f"Warning: could not remove {name}: {e}")

def _drop_stale_trees(fasta_path, tree_paths, label, cap=TREE_SEQ_CAP):
    """
    Delete cached trees whose leaves are not the sequences in fasta_path.

    Step 5 and make_trees_batch reuse any non-empty tree file, so after step 4
    rewrites the sorted FASTA with a different set of genomes (e.g. --no-dedup
    toggled, or a new alignment) the old trees would be paired with new FASTAs.
    """
    with open(fasta_path) as handle:
        ids = [title.split(None, 1)[0] for title, _ in SimpleFastaParser(handle)]
    expected = set(ids[:cap])
    stale = 0
    for path in tree_paths:
        if not (os.path.exists(path) and os.path.getsize(path) > 0):
            continue
        try:
            leaves = {c.name for c in Phylo.read(path, "newick").get_terminals()}
        except Exception:
            leaves = None
        if leaves != expected:
            os.remove(path)
            stale += 1
    if stale:
        print(f"Removed {stale} cached {label} built on a different set of sequences.")

def _stopped_after(step, stop_step):
    """True (and says how to resume) when --stop-step is this step."""
    if step != stop_step:
        return False
    print(f"\n--stop-step {step}: stopping here. Resume with --start-step {step + 1}.")
    return True

def setup_directories(base_dir: Path):
    input_dir = base_dir / "input"
    bakta_dir = base_dir / "intermediate_bakta"
    roary_dir = base_dir / "output_roary"
    
    for d in [input_dir, bakta_dir, roary_dir]:
        d.mkdir(parents=True, exist_ok=True)
        
    return input_dir, bakta_dir, roary_dir

def get_random_accessions(species_name, sample_size=200, random_seed=42, info=None):
    """info, when given, is a dict that receives how many distinct assemblies NCBI listed: the pool drawn from."""
    cmd = [
        "datasets", "summary", "genome", "taxon", species_name,
        "--assembly-level", "chromosome,complete",
        "--assembly-source", "genbank",
        "--as-json-lines"
    ]

    # Raises RuntimeError if the lookup itself fails: that is not a species without assemblies.
    accessions = []
    for line in datasets_lookup(cmd, species_name).splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            record = json.loads(line)
        except json.JSONDecodeError:
            continue

        accession = record.get("accession") or record.get("assembly_accession")
        if accession:
            accessions.append(accession)

    # Sort the deduplicated accessions so the sampling population is deterministic
    # (independent of NCBI's response ordering).
    # GCA_x and GCF_x are the GenBank/RefSeq copies of one assembly; keep one (GCF sorts last, wins).
    # Duplicate identical genomes crash Panaroo (KeyError in collapse_families).
    accessions = sorted({a[4:]: a for a in sorted(set(accessions))}.values())
    if info is not None:
        info["assemblies_listed"] = len(accessions)
    if not accessions:
        return []

    if len(accessions) <= sample_size:
        print(
            f"Found {len(accessions)} distinct assemblies (fewer than or equal to {sample_size}); downloading all."
        )
        return accessions

    # Seed so the same species + seed always yields the same assemblies.
    selected = random.Random(random_seed).sample(accessions, sample_size)
    print(f"Selected {sample_size} random distinct assemblies out of {len(accessions)} total (seed={random_seed}).")
    return selected

def download_accessions_zip(accessions, zip_filename):
    with tempfile.NamedTemporaryFile(mode="w", delete=False, suffix=".txt") as temp_file:
        for accession in accessions:
            temp_file.write(f"{accession}\n")
        accession_file = temp_file.name

    cmd = [
        "datasets", "download", "genome", "accession",
        "--inputfile", accession_file,
        "--include", "genome",
        "--filename", zip_filename
    ]

    try:
        subprocess.run(cmd, check=True)
        return True
    except subprocess.CalledProcessError:
        return False
    finally:
        if os.path.exists(accession_file):
            os.remove(accession_file)

def process_species_genome(species_name, sample_size, output_dir, random_seed=42):
    print(f"\n============================================================")
    print(f"--- Downloading genomes for {species_name} ---")
    print(f"============================================================\n")

    drawn = {}
    try:
        selected_accessions = get_random_accessions(species_name, sample_size, random_seed, drawn)
    except RuntimeError as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)
    if not selected_accessions:
        print(f"No chromosome/complete assemblies found for {species_name}")
        sys.exit(1)

    os.makedirs(output_dir, exist_ok=True)
    # A run ended by a signal (the window's Stop button, a preempted container) never removes its download
    # folder, and on Modal the species folder is the results volume. Only folders that hold nothing but what
    # this step puts there are taken for one.
    for leftover in glob.glob(os.path.join(glob.escape(os.path.dirname(os.path.abspath(output_dir))), "download_*")):
        if os.path.isdir(leftover) and set(os.listdir(leftover)) <= {"genomes.zip", "temp_ext"}:
            _cleanup(leftover, "download folder left by a run that was stopped")
    # Download and unpack in a folder of this run's own beside input/, removed however the step ends.
    # A fixed ./temp_ext in the current directory let a leftover from a failed run, or a second run
    # started from the same directory, put another species' genomes into this species' input/.
    with tempfile.TemporaryDirectory(prefix="download_", dir=os.path.dirname(os.path.abspath(output_dir))) as scratch:
        zip_filename = os.path.join(scratch, "genomes.zip")
        if not download_accessions_zip(selected_accessions, zip_filename):
            print(f"Failed to download selected assemblies for {species_name}")
            sys.exit(1)

        extract_path = os.path.join(scratch, "temp_ext")
        with zipfile.ZipFile(zip_filename, 'r') as zip_ref:
            zip_ref.extractall(extract_path)

        data_path = os.path.join(extract_path, "ncbi_dataset", "data")

        arrived = set()  # without the GCA_/GCF_ prefix: the two name one assembly
        if os.path.exists(data_path):
            for root, dirs, files in os.walk(data_path):
                for file in files:
                    if file.endswith(".fna"):
                        old_file_path = os.path.join(root, file)
                        accession = os.path.basename(root)
                        new_file_path = os.path.join(output_dir, f"{accession}.fna")
                        shutil.move(old_file_path, new_file_path)
                        arrived.add(accession[4:])
                        print(f"Moved: {accession}.fna to {output_dir}/")

    # Nothing else checks the zip against the request, and a short download would pass as complete.
    missing = [accession for accession in selected_accessions if accession[4:] not in arrived]
    if missing:
        print(f"Warning: {len(missing)} of the {len(selected_accessions)} requested assemblies did not arrive: "
              f"{', '.join(missing)}", file=sys.stderr)
        if len(missing) == len(selected_accessions):
            print(f"Error: none of the assemblies requested for {species_name} were downloaded.", file=sys.stderr)
            sys.exit(1)
    print(f"Download complete. Files are in {output_dir}/\n")

    # NCBI's list changes, and the same seed then draws other genomes, so keep which ones these were and out
    # of how many. Beside output_dir, which is deleted after Bakta, and only now that the genomes are here:
    # a download that failed has exited above and leaves the list of an earlier run's sample.
    with open(os.path.join(os.path.dirname(os.path.abspath(output_dir)), "sampled_accessions.json"), "w") as f:
        json.dump({**drawn, "accessions": selected_accessions}, f, indent=2)

def find_fasta_files(input_dir: Path):
    extensions = ("*.fasta", "*.fa", "*.fna")
    files = []
    for ext in extensions:
        files.extend(input_dir.glob(ext))
    return files

def find_gff_files(bakta_dir: Path):
    """Recursively find all .gff3 files in the bakta directory."""
    return list(bakta_dir.glob("**/*.gff3"))

def run_bakta(fasta_file: Path, bakta_dir: Path, db_path: str, threads: int):
    sample_name = fasta_file.stem
    output_dir = bakta_dir / sample_name
    expected_gff = output_dir / f"{sample_name}.gff3"

    if expected_gff.exists():
        print(f"Skipping {fasta_file.name}: Bakta output already exists at {expected_gff}")
        return expected_gff
    
    output_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        "bakta",
        "--db", str(db_path),
        "--output", str(output_dir),
        "--prefix", sample_name,
        "--threads", str(threads),
        # Panaroo only reads CDS features: skip the slow ncRNA (Infernal) searches and plots.
        "--skip-ncrna", "--skip-ncrna-region", "--skip-plot",
        "--force",
        str(fasta_file)
    ]
    
    print(f"============================================================")
    print(f"Running Bakta on {fasta_file.name}...")
    print(f"Command: {' '.join(cmd)}")
    print(f"============================================================")
    
    try:
        subprocess.run(cmd, check=True)
        print(f"Successfully processed {fasta_file.name}\n")
        return expected_gff
    except subprocess.CalledProcessError as e:
        print(f"Error running Bakta on {fasta_file.name}: {e}\n", file=sys.stderr)
        return None

def run_panaroo(gff_files: list[Path], roary_dir: Path, threads: int, error_log=None):
    # ponytail: dir/arg still named roary_* so the downstream core_gene_alignment.aln
    # path keeps working unchanged.
    if not gff_files:
        error_msg = "No GFF3 files found to run Panaroo."
        print(error_msg, file=sys.stderr)
        if error_log:
            write_error_log(error_log, f"SKIP: {error_msg}")
        return

    run_output_dir = roary_dir / "results"

    if error_log is None:
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        error_log = str(roary_dir / f"panaroo_errors_{timestamp}.log")

    # Initialize error log
    try:
        os.makedirs(os.path.dirname(error_log), exist_ok=True)
        open(error_log, "w").close()
    except Exception as e:
        print(f"Warning: Could not initialize error log at {error_log}: {e}")

    if run_output_dir.exists():
        print(f"Removing previous Panaroo results directory at {run_output_dir}...")
        shutil.rmtree(run_output_dir)
    run_output_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        # Wrapper works around a panaroo <=1.8.0 crash; see steps/panaroo_patched.py.
        sys.executable,
        str(Path(__file__).parent / "steps" / "panaroo_patched.py"),
        "-i", *[str(f) for f in gff_files],
        "-o", str(run_output_dir),
        "--clean-mode", "strict",
        "-a", "core",            # build core-gene alignment (core_gene_alignment.aln)
        "-t", str(threads),
    ]

    print(f"============================================================")
    print(f"Running Panaroo on {len(gff_files)} files...")
    print(f"Command: panaroo -i *.gff3 -o {run_output_dir} --clean-mode strict -a core -t {threads}")
    print(f"============================================================")

    try:
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        success_msg = f"Successfully ran Panaroo! Results available in: {run_output_dir}"
        print(f"\n✅ {success_msg}")
        write_error_log(error_log, success_msg)
    except subprocess.CalledProcessError as e:
        error_msg = f"Panaroo failed with exit code {e.returncode}"
        print(f"\n❌ {error_msg}", file=sys.stderr)
        # Full stderr to the log: the real traceback sits between tqdm bars and conda's command echo.
        write_error_log(error_log, f"{error_msg} | stderr:\n{e.stderr}")
        print(f"Error log: {error_log}")
        sys.exit(1)
    except Exception as e:
        error_msg = f"Exception running Panaroo: {str(e)}"
        print(f"\n❌ {error_msg}", file=sys.stderr)
        write_error_log(error_log, error_msg)
        print(f"Error log: {error_log}")
        sys.exit(1)

def _outgroup_leaf(tree_path, outgroup_id):
    """The tip step 6 rooted on: it maps e.g. a type strain's GCF_x to the sampled GCA_x leaf, and GMYC,
    MED and AdaptML need that exact name."""
    if not outgroup_id:
        return None
    return _resolve_outgroup_name(outgroup_id, [t.name for t in Phylo.read(tree_path, "newick").get_terminals()])

def _set_up_for_other_genomes(rarefaction_dir, tree_path):
    """True if the rarefaction inputs name other genomes than the rooted tree has leaves: step 7 set them up
    for another tree than the one now in the folder. False where either cannot be read; step 8 says so."""
    try:
        names = rarefaction_genome_names(rarefaction_dir)
        leaves = {leaf.name for leaf in Phylo.read(tree_path, "newick").get_terminals()}
    except Exception:
        return False
    return bool(names) and set(names) != leaves

def _tree_of_other_genomes(tree_path, fasta_path):
    """True if the tree's leaves are not the genomes of the alignment (the first word of each record's title),
    whatever their order: step 4 has written the alignment again since the tree was built. False where either
    cannot be read; the step that reads it says so."""
    try:
        with open(fasta_path) as handle:
            names = {title.split(None, 1)[0] for title, _ in SimpleFastaParser(handle)}
        leaves = {leaf.name for leaf in Phylo.read(tree_path, "newick").get_terminals()}
    except Exception:
        return False
    return bool(names) and names != leaves

# The tables that the analyses after step 10 derive from the ecotypes (steps/ani.py, steps/gene_content.py).
ADD_ON_TABLES = ("ecotype_ani.csv", "gene_ecotype_association.csv", "ecotype_unique_genes.csv")

def _remove_earlier_ecotypes(ecosim_out_dir, plots_out_dir, results=True):
    """Remove from the EcoSim output folder what describes the ecotypes of a run that is being replaced: left
    there, it would be shown beside the new run's results, or in their place when the new run ends without one.
    Step 7 calls this once its new draws are written, and step 8 once EcoSim can run.

    results=False keeps the result files and the three tables step 9 makes of them. Step 8 with a tree per
    replicate asks for that: it runs only the replicates without a result file, and the others' stay its own.

    What does not describe the ecotypes stays: the genomes' labels (genome_metadata.csv, which the interactive
    tree shows), the clone map, the list of gene subsets and the support tree. So does what GMYC, MED and
    AdaptML wrote, which each of them replaces itself."""
    # Step 9 rewrites the first three only sometimes; an older run's copy would be plotted against the new
    # results. Only --niche rewrites its tables, and only --ani and --gene-content theirs.
    names = ["rarefaction_comparison.csv", "rarefaction_by_gene_count.csv", "ecotype_support.csv",
             BOOTSTRAP_TABLE, COUNTS_TABLE, STORE, *NICHE_TABLES, *ADD_ON_TABLES]
    # The tables of --niche's climb up the tree and of --subtree-ecosim compare with the ecotypes replaced here;
    # the per-node results in subtree_ecosim/ stay, they depend on the tree alone and are reused.
    names += [p.name for pattern in ("habitat_tree_*", "subtree_ecosim_*")
              for p in Path(ecosim_out_dir).glob(pattern) if p.is_file()]
    clear_confidence(ecosim_out_dir)  # CONFIDENCE.md and its columns describe the results replaced here
    if results:
        # If the new run ends without a result, the folder must not show the old one. The summary goes with
        # the result files: step 9 takes a summary without a result file for a finished run's (see there).
        names += ["ecotype_summary.csv", "ecotype_membership.csv", "ecotype_tree_support.csv"]
        names += [os.path.basename(path)
                  for path in glob.glob(os.path.join(glob.escape(ecosim_out_dir), "*_results.xml"))]
    for name in names:
        with contextlib.suppress(FileNotFoundError):
            os.remove(os.path.join(ecosim_out_dir, name))
    # Figures are named after the result they draw, so step 10 only overwrites those this run draws again.
    # Cleared here, not at step 10: a re-plot after --discard ecosim_xml has nothing to redraw them from.
    _cleanup(plots_out_dir, "plots from an earlier run")

def _has_results(ecosim_out_dir):
    """Whether the EcoSim output folder holds a result file. Without one (--discard ecosim_xml, then a start at
    step 9 or 10) step 9 leaves the tables as they are, and the confidence notes on them stay with them."""
    return bool(glob.glob(os.path.join(glob.escape(str(ecosim_out_dir)), "*_results.xml")))

def _draws_without_a_tree(fasta_dir, tree_dir):
    """The rarefaction FASTAs for which run_ecosim_batch finds no tree in tree_dir, by name."""
    missing = []
    for fasta in sorted(Path(fasta_dir).glob("*.fasta")):
        try:
            _resolve_tree_path(fasta, tree_dir=tree_dir)
        except FileNotFoundError:
            missing.append(fasta.stem)
    return missing

def _count_sequences(fasta_path):
    with open(fasta_path) as handle:
        return sum(1 for _ in SimpleFastaParser(handle))

def _sampled_genome(alignment_path, accession):
    """The alignment record an accession names, matched as steps 4-6 match the root; None if it was not sampled."""
    with open(alignment_path) as handle:
        return _resolve_outgroup_name(accession, [title.split(None, 1)[0] for title, _ in SimpleFastaParser(handle)])


def _alignment_rarefaction(method, name, count, alignment, gene_header, manifest_path):
    """The rarefaction of a method that reads the alignment (MED, fastbaps): its number of clusters for every
    gene subset the rarefaction drew, and once for the whole core genome (such a method has no random
    element, so that level has one answer), as rows for the replicate store.

    count(column_ranges) gives the numbers for a list whose entries are a subset's column ranges, or None
    for every column. name: the method as it is printed. alignment: the one the columns are cut from.
    The header is read again here, perhaps long after step 7 drew the subsets from it: one that is not this
    alignment's, or not the one the subsets were drawn with, is refused, as its columns would be other genes'."""
    if not gene_header:
        raise FileNotFoundError("the gene coordinates (core_alignment_header.embl beside the alignment) are gone")
    genes = load_gene_coordinates(gene_header)
    with open(alignment) as handle:
        first = next(SimpleFastaParser(handle), None)
    if first is None:
        raise ValueError(f"{alignment} holds no sequence")
    check_genes_tile(genes, len(first[1]), gene_header)
    where = {gene: (start, end) for gene, start, end in genes}
    if len(where) != len(genes):
        raise ValueError(f"{gene_header} names a gene twice")
    manifest = read_manifest(manifest_path)
    genes_of = {row["file"]: row["genes"].split(";") for row in manifest}
    plan = replicate_plan(manifest, 1)
    columns = []
    for spec in plan:
        if spec["level"] == ALL_GENES:
            columns.append(None)
            continue
        unknown = [gene for gene in genes_of[spec["file"]] if gene not in where]
        if unknown:
            raise ValueError(f"{os.path.basename(gene_header)} does not name {unknown[0]}, a gene of "
                             f"{spec['file']}: it is not the header the gene subsets were drawn with")
        ranges = [where[gene] for gene in genes_of[spec["file"]]]
        if sum(end - start for start, end in ranges) != spec["alignment_bp"]:
            raise ValueError(f"the genes of {spec['file']} are {sum(end - start for start, end in ranges):,} bp long "
                             f"in {os.path.basename(gene_header)} and {spec['alignment_bp']:,} bp in the list of "
                             "gene subsets: it is not the header the gene subsets were drawn with")
        columns.append(ranges)
    rows = other_method_rows(method, zip(plan, count(columns)))
    print(f"{name} on the same gene subsets:")
    for level in level_order(rows):
        # MED's and fastbaps's numbers are of clusters, as their figures and the page say.
        print("  " + describe_level(level, [row for row in rows if row["level"] == level], counted="clusters"))
    outside = _genes_outside_the_draws(manifest)
    if outside:
        # EcoSim is told a length and never reads these columns; a method that reads the alignment does.
        left_out, whole = outside
        print(f"  {left_out:,} of the whole core genome's {whole:,} genes {'is' if left_out == 1 else 'are'} in no "
              f"gene subset: step 7 draws only genes that no genome lacks. {name} reads "
              f"{'it' if left_out == 1 else 'them'} in the whole core genome's level, so its number there is not "
              "only that of more genes.")
    return rows


def _genes_outside_the_draws(manifest):
    """(how many genes of the whole core genome the gene subsets of this list were not drawn from, how many
    genes it has): step 7 draws only from the genes that no genome lacks (sampled_from). None when every gene
    was drawn from, when the list has no whole core genome or no drawn subset, and when it does not say what
    its subsets were drawn from (a list from before it did)."""
    try:
        whole = next(int(row["gene_count"]) for row in manifest if row["file"] == FULL_CORE_NAME)
        drawn_from = min(int(row["sampled_from"]) for row in manifest if row["file"] != FULL_CORE_NAME)
    except (StopIteration, KeyError, TypeError, ValueError):
        return None
    return (whole - drawn_from, whole) if drawn_from < whole else None


def _med_rarefaction(sorted_fasta, gene_header, manifest_path, outgroup):
    """MED's number of nodes for every gene subset the rarefaction drew (see _alignment_rarefaction)."""
    return _alignment_rarefaction(
        "med", "MED", lambda columns: med_rarefaction_counts(sorted_fasta, columns, outgroup=outgroup),
        sorted_fasta, gene_header, manifest_path)


def _not_rarefied(method):
    """What step 8 says of MED or fastbaps when every replicate has a tree of its own: the method's own
    rarefaction (_alignment_rarefaction) is run only beside EcoSim's on the one tree."""
    return (f"With a tree per replicate the rarefaction is EcoSim's alone: {method} is not counted on the gene "
            "subsets. For that, run the rarefaction with --shared-tree, on the full core-genome tree (every "
            "replicate is then run again there).")


def run_tree_pipeline(input_fasta, start_step, outgroup_id, base_dir, output_tree_name=None, threads=8, dedup=True,
                      clone_threshold=DEFAULT_CLONE_THRESHOLD,
                      keep=None, full_core=True, gene_counts=None, replicates=DEFAULT_REPLICATES, each_gene=False,
                      stop_step=10, mask_recombination=False, shared_tree=None, sample_size=None, seed=42,
                      gmyc=False, med=False, treecluster=None, mptp=False, fastbaps=False, step_done=None,
                      double_precision=True, rarefaction_fit=None, timer=None):
    """timer: the run's StepTimer (steps/timing.py); each step marks its start on it. None: nothing is timed.
    sample_size: after collapsing clones, randomly trim to this many representatives (None keeps them all,
    up to the TREE_SEQ_CAP sequences that a run going on to EcoSim is held to).
    seed: for that trim, for the rarefaction's gene subsets and for the choice of the species' demarcation.
    rarefaction_fit: on the shared tree, "each" fits every rarefaction replicate anew and "once" fits the
    largest gene number once and reruns only the demarcation (steps/rarefaction_counts.py). None: the way the
    replicates an interrupted step 8 left were run, else "each".
    step_done: called with the number of step 4, 5, 6, 7 or 8 once this run has applied that step's settings.
    Step 8 adds, as keywords, what it settled at run time and its options do not say, by the names of
    run_parameters.json: shared_tree always, rarefaction_fit on the shared tree, fastbaps (True) when it
    stored fastbaps's rarefaction, and replicates when that number set how often the whole core genome was
    run (see _record_step_settings).
    double_precision: build the trees of steps 5 and 7b in double precision (False: with the single-precision
    floor under every branch, as runs before this option did)."""
    keep = DEFAULT_KEEP if keep is None else keep
    step_done = step_done or (lambda step, **settled: None)
    timer = timer or StepTimer(quiet=True)
    # Steps 8-10 only read files under base_dir; the alignment path just names them.
    if start_step <= 7 and not os.path.exists(input_fasta):
        print(f" Error: Input fasta '{input_fasta}' does not exist.")
        sys.exit(1)
    # Check before the (slow) tree steps rather than failing at step 7.
    gene_header = find_gene_header(input_fasta) if start_step <= 7 else None
    if start_step <= 7 and not gene_header:
        print(f" Error: no core_alignment_header.embl next to '{input_fasta}'.")
        print("   Step 7 samples whole core genes and needs the gene coordinates Panaroo writes")
        print("   alongside core_gene_alignment.aln. Keep both files in the same folder.")
        sys.exit(1)
    # Step 4d puts the core genes in genome order using Panaroo's gene table.
    presence_csv = find_presence_absence(input_fasta, base_dir) if mask_recombination and start_step <= 4 else None
    if mask_recombination and start_step <= 4 and not presence_csv:
        print(f" Error: --mask-recombination needs Panaroo's gene_presence_absence.csv next to '{input_fasta}'")
        print(f"   or in {os.path.join(base_dir, 'pangenome')}, from the same Panaroo run as the alignment.")
        sys.exit(1)

    species_name = os.path.basename(input_fasta).replace(".fasta", "").replace(".aln", "")
    print("\n==========================================")
    print(f" Starting Tree Pipeline for {species_name} at Step {start_step}")
    print("==========================================\n")

    # Define directories and files
    temp_tree_rdy = os.path.join(base_dir, f"pipeline_temp_{species_name}", "tree_rdy_fastas")
    temp_trees_final = os.path.join(base_dir, f"pipeline_temp_{species_name}", "trees_final")
    final_rerooted_dir = os.path.join(base_dir, "rerooted_trees")
    rarefaction_out_dir = os.path.join(base_dir, f"rarefaction_fastas_{species_name}")
    rarefaction_tree_dir = os.path.join(base_dir, f"rarefaction_trees_{species_name}")
    # Written by a step 8 that stopped on a failed run and so did not delete its inputs. A run that then
    # starts at step 9, to go on without that run, deletes them in its place.
    kept_for_rerun = os.path.join(rarefaction_out_dir, "kept_for_step_8.txt")
    if shared_tree is None:
        # Neither flag given: a new step 7 uses the shared tree, but a resume keeps the per-draw trees an
        # earlier run built (the old default) instead of deleting its finished EcoSim results.
        shared_tree = start_step <= 7 or not glob.glob(os.path.join(glob.escape(rarefaction_tree_dir), "*.nwk"))
        if not shared_tree:
            print("Per-draw trees from an earlier run found; using them (pass --shared-tree to rerun on the full tree).")
    if rarefaction_fit == "once" and not shared_tree and start_step <= 8 <= stop_step:
        # The command line refuses the two options together; here the trees may have been found in the folder.
        print("Error: --rarefaction-fit once reruns the demarcation with one fit on one tree, and this run gives "
              "every replicate a tree of its own. Pass --shared-tree to run every replicate on the full "
              "core-genome tree, or leave out --rarefaction-fit once.", file=sys.stderr)
        sys.exit(1)
    temp_rare_trees = os.path.join(base_dir, f"pipeline_temp_{species_name}", "rarefaction_trees_unrooted")
    ecosim_out_dir = os.path.join(base_dir, f"ecosim_output_{species_name}")
    # Kept with the EcoSim results: rarefaction/tree intermediates are deleted after step 8.
    clone_map_path = os.path.join(ecosim_out_dir, "clone_groups.csv")
    rarefaction_genes_path = os.path.join(ecosim_out_dir, "rarefaction_genes.csv")
    plots_out_dir = os.path.join(ecosim_out_dir, "ecotype_plots")
    # Step 5's tree with FastTree support values, for ecotype support in step 9.
    support_tree = os.path.join(ecosim_out_dir, "full_core_tree_support.nwk")
    # A run stopping at the tree is not fed to EcoSim, so it is built on every genome. Any other is cut to
    # TREE_SEQ_CAP sequences in step 4, before the tree builder can leave out rows of its own accord, and is
    # refused below if it starts after step 4 on a larger set that it would build a tree on.
    tree_cap = None if stop_step <= 6 else TREE_SEQ_CAP

    os.makedirs(temp_tree_rdy, exist_ok=True)
    os.makedirs(ecosim_out_dir, exist_ok=True)
    os.makedirs(temp_trees_final, exist_ok=True)
    os.makedirs(final_rerooted_dir, exist_ok=True)

    sorted_fasta = os.path.join(temp_tree_rdy, f"{species_name}_sorted.fasta")
    unrooted_tree = os.path.join(temp_trees_final, f"{species_name}_sorted_tree.nwk")
    final_tree_name = f"{output_tree_name}.nwk" if output_tree_name else f"{species_name}.nwk"
    rerooted_tree = os.path.join(final_rerooted_dir, final_tree_name)
    aligned_fasta = os.path.join(temp_tree_rdy, f"{species_name}_aligned.fasta")
    # Written by step 4d, so its presence says the alignment behind the cached trees was masked.
    masking_csv = os.path.join(ecosim_out_dir, "recombination_masking.csv")

    # A run that finishes deletes pipeline_temp_<name>/ and, unless kept, the rarefaction FASTAs. Check that
    # what this start step reads is still there before step 7 or 8 deletes the earlier run's results.
    def gone(path):
        return not (os.path.exists(path) and os.path.getsize(path) > 0)
    # What step 8 runs besides EcoSim that reads the sorted alignment: MED itself and, on the one tree, the
    # rarefaction of MED and of fastbaps, which cuts the gene subsets out of it by the gene coordinates.
    read_alignment = [option for option, asked in (("--med", med), ("--fastbaps", fastbaps and shared_tree)) if asked]
    rarefied = [option for option, asked in (("--med", med), ("--fastbaps", fastbaps)) if asked and shared_tree]

    def or_without(options):
        return ("leave the option out to run step 8 without it" if len(options) == 1
                else "leave the options out to run step 8 without them")

    def start_from(step):
        """'Start at step <step>' (3 or 4), or at an earlier step where what that one reads is gone as well."""
        if step == 4 and os.path.exists(input_fasta):
            return "Start at step 4"
        if any((Path(base_dir) / "intermediate_bakta").glob("**/*.gff3")):
            return "Start at step 3" + ("" if step == 3 else " (Panaroo's core alignment is gone as well)")
        return ("Start at step 2 or earlier (Panaroo's core alignment and the annotations are gone as well; "
                "--keep core_alignment or --keep annotations keeps them for a later start)")

    def has_a_result():
        return (os.path.exists(os.path.join(ecosim_out_dir, "ecotype_summary.csv"))
                or bool(glob.glob(os.path.join(glob.escape(ecosim_out_dir), "*_results.xml"))))
    missing = None
    if 5 <= start_step <= 7 and gone(sorted_fasta):
        missing = (f"the sorted alignment {sorted_fasta} is missing (a run that finishes deletes "
                   f"pipeline_temp_{species_name}/). Start at step 4.")
    elif tree_cap is not None and (start_step == 5 or start_step in (6, 7) and not shared_tree) \
            and _count_sequences(sorted_fasta) > tree_cap:
        # Step 4 cuts a run for EcoSim to tree_cap sequences. It keeps every genome in a run that stops at
        # step 6 or earlier, and on the sorted FASTA of such a run the tree builder (step 5, or step 7b for
        # per-draw trees) would take the first tree_cap rows and leave the others out of the tree only.
        missing = (f"the sorted alignment {sorted_fasta} holds more than the {tree_cap} sequences a tree is built "
                   "on in a run that goes on to EcoSim (the run that wrote it stopped at step 6 or earlier, "
                   "which keeps every genome). Start at step 4, which cuts the set to that size by the seeded pick.")
    elif start_step == 6 and gone(unrooted_tree):
        missing = f"the unrooted tree {unrooted_tree} is missing. Start at step 4 or 5."
    elif start_step == 6 and _tree_of_other_genomes(unrooted_tree, sorted_fasta):
        # Only step 5 looks whether a tree is the alignment's own. Step 6 would root the earlier tree, step 7
        # draw from the alignment as it is now, and step 8 demarcate the earlier tree's genomes.
        missing = (f"the unrooted tree {unrooted_tree} holds other genomes than the sorted alignment {sorted_fasta} "
                   "(step 4 was run again and the tree was not built again). Start at step 5.")
    elif start_step == 7 and gone(rerooted_tree):
        missing = f"the rooted tree {rerooted_tree} is missing. Start at step 6 or earlier."
    elif start_step == 7 and not shared_tree and full_core and gone(unrooted_tree):
        missing = (f"the unrooted tree {unrooted_tree} is missing (with per-replicate trees it is also the "
                   "full core genome's tree). Start at step 4 or 5.")
    elif start_step == 7 and _tree_of_other_genomes(rerooted_tree, sorted_fasta):
        missing = (f"the rooted tree {rerooted_tree} holds other genomes than the sorted alignment {sorted_fasta} "
                   "(step 4 was run again and the tree was not built again). Start at step 5.")
    elif start_step == 8 and not any(Path(rarefaction_out_dir).glob("*.fasta")):
        # On the shared tree the one file is the genome list; with a tree per replicate, a FASTA for each.
        if has_a_result():
            missing = (f"there are no rarefaction inputs in {rarefaction_out_dir} (they are deleted once EcoSim "
                       f"has finished, unless you --keep rarefaction). {start_from(4)}, or at step 9 to parse "
                       "the existing results again.")
        else:
            missing = (f"there are no rarefaction inputs in {rarefaction_out_dir}: step 7, which sets the "
                       "rarefaction up, has not run in this folder. Start at step 7.")
    elif start_step == 8 and shared_tree and gone(rerooted_tree):
        missing = f"the rooted tree {rerooted_tree} is missing. Start at step 6 or earlier."
    elif start_step == 8 and shared_tree and gone(rarefaction_genes_path):
        # On the shared tree a replicate is the alignment length this table states for it.
        missing = (f"{rarefaction_genes_path}, the list of the rarefaction's gene subsets, is missing. Start at "
                   "step 7, which draws them again (it needs the sorted alignment), or at step 4.")
    elif start_step == 8 and shared_tree and _set_up_for_other_genomes(rarefaction_out_dir, rerooted_tree):
        missing = (f"the rarefaction inputs in {rarefaction_out_dir} were set up for other genomes than the rooted "
                   f"tree {rerooted_tree} holds (was the tree built again on another set of genomes?). Start at "
                   "step 7, which sets the rarefaction up for this tree.")
    elif start_step == 8 and read_alignment and gone(sorted_fasta):
        # Found out in step 8 itself, this would come after the earlier results are removed and every
        # replicate has run again. (Step 8 still looks before it reads: a file can go in between.)
        missing = (f"the sorted alignment {sorted_fasta} is missing (a run that finishes deletes "
                   f"pipeline_temp_{species_name}/), and {' and '.join(read_alignment)} "
                   f"read{'s' if len(read_alignment) == 1 else ''} it. {start_from(4)}, or {or_without(read_alignment)}.")
    elif start_step == 8 and rarefied and not find_gene_header(input_fasta):
        missing = (f"the gene coordinates (core_alignment_header.embl beside {input_fasta}) are missing (a run that "
                   "gets through step 8 deletes Panaroo's output unless it is told to keep it), and the rarefaction "
                   f"of {' and '.join(rarefied)} cuts the gene subsets out of the alignment by them. "
                   f"{start_from(3)}, or {or_without(rarefied)}.")
    # A tree on disk of the other precision. Steps 6 and 7 would root it, build the per-draw trees beside it and
    # hand it to EcoSim, with a run record that says the precision asked for; step 5 builds it again.
    wanted = "double" if double_precision else "single"
    # A FastTree compiled in double precision (EcoSim's) has no single-precision mode: a run that asks for
    # single precision gets nine-decimal trees from it, so those are the ones it keeps.
    forced_double = False
    if not double_precision:
        try:
            forced_double = double_precision_route(find_fasttree_executable(double_precision=False)) == "always"
        except FileNotFoundError:
            pass  # no builder: a step that builds a tree says so itself
        if forced_double:
            wanted = "double"
    built = tree_precision(unrooted_tree) or tree_precision(support_tree)
    if not missing and start_step in (6, 7) and built not in (None, wanted):
        if forced_double:
            advice = "its tree builder only builds in double precision. Start at step 5 to build it again."
        else:
            advice = (f"this run asks for {wanted} precision{' (the default)' if double_precision else ''}. "
                      f"Start at step 5 to build it again, or {'pass' if double_precision else 'leave out'} "
                      "--no-double-precision to go on with that tree.")
        missing = f"the tree of the earlier run was built in {built} precision, and {advice}"
    if not missing and start_step == 10 and not has_a_result() and (
            os.path.exists(rarefaction_genes_path) or os.path.isdir(rarefaction_out_dir)):
        # Step 7 set the rarefaction up here and step 8 gave no result: step 10 would draw nothing, end as a
        # finished run and delete the sorted alignment that steps 7 and 8 read.
        missing = (f"there is no EcoSim result with ecotypes in {ecosim_out_dir}, and no summary of an earlier "
                   "one: step 8 has not finished. Start at step 8.")
    if missing:
        print(f"Error: cannot start at step {start_step}: {missing}", file=sys.stderr)
        sys.exit(1)
    if start_step == 8 and double_precision and built == "single":
        # Step 8 builds no tree: it runs EcoSim on the trees that are there. Say what they are.
        print("Warning: the tree in this folder was built in single precision, which writes every branch "
              "shorter than about 0.0005 substitutions per site at that length and inflates EcoSim's ecotype "
              "count. Start at step 5 (step 4 if pipeline_temp_*/ is gone) to build it in double precision.",
              file=sys.stderr)

    # --- Step 4: Move largest numeric outgroup to top ---
    if start_step <= 4:
        timer.start("4")
        print(f"--- 4. Placing outgroup at the top ---")
        moved_ok = move_largest_numeric_to_top(input_fasta, sorted_fasta, target_id=outgroup_id)
        if not moved_ok:
            print("Tree pipeline requires a Panaroo core-gene alignment with equal-length sequences that includes the outgroup.")
            print("Please inspect the Panaroo output in output_roary/results/core_gene_alignment.aln.")
            sys.exit(1)
        # In place: make_trees_batch builds a tree for every .fasta in temp_tree_rdy.
        if dedup:
            timer.start("4b")
            print(f"--- 4b. Collapsing clones (per-site divergence <= {clone_threshold:g}) ---")
            if collapse_identical_sequences(sorted_fasta, sorted_fasta, clone_map_path, outgroup_id,
                                            threshold=clone_threshold) is None:
                sys.exit(1)
        else:
            _cleanup(clone_map_path, "stale clone map")
        # 4c. The tree builder takes the first tree_cap rows and no more, and the rows are now in name order.
        # Left to it, a larger set loses its highest accessions from the tree while the rarefaction FASTAs and
        # the clone map keep them, and those genomes reach EcoSim and get no ecotype. So whatever the options,
        # a run that goes on to EcoSim is held to that limit here, by the same seeded pick.
        limits = [(sample_size, "--sample-size")] if dedup and sample_size is not None else []
        if tree_cap is not None:
            limits.append((tree_cap - 1, "the tree step's limit of"))
        if limits:
            timer.start("4c")
            size, limit = min(limits)
            trim_representatives(sorted_fasta, clone_map_path, size, outgroup_id, seed, limit=limit)
        # Steps 5 and 7b reuse cached trees whose leaves match, and masking changes the
        # sequences but not the leaves, so drop trees built on the other kind of alignment.
        was_masked = os.path.exists(masking_csv)
        if was_masked != mask_recombination:
            for cached in (unrooted_tree, temp_rare_trees, rarefaction_tree_dir):
                _cleanup(cached, f"cached tree(s) built on the {'masked' if was_masked else 'unmasked'} alignment")
        if mask_recombination:
            timer.start("4d")
            print("--- 4d. Masking recombinant regions with Gubbins ---")
            if mask_recombinant_regions(sorted_fasta, gene_header, presence_csv, ecosim_out_dir,
                                        os.path.join(base_dir, f"pipeline_temp_{species_name}", "gubbins"),
                                        outgroup_id, threads=threads) is None:
                # The sorted FASTA is unmasked again: an earlier masked run's outputs (a resume reads the
                # CSV as "masked") and the trees built on its masked alignment must not outlive this failure.
                for name in ("recombination_masking.csv", "recombination_predictions.gff",
                             "recombination_per_branch.tsv"):
                    _cleanup(os.path.join(ecosim_out_dir, name), f"{name} from an earlier masked run")
                for cached in (unrooted_tree, temp_rare_trees, rarefaction_tree_dir):
                    _cleanup(cached, "cached tree(s) built on the masked alignment")
                sys.exit(1)
        elif was_masked:
            for name in ("recombination_masking.csv", "recombination_predictions.gff", "recombination_per_branch.tsv"):
                _cleanup(os.path.join(ecosim_out_dir, name), f"{name} from an earlier masked run")
        step_done(4)
    else:
        print("--- Skipping Step 4: Using existing sorted FASTA ---")
        if os.path.exists(masking_csv):
            # Said with or without the flag: nothing else in a resumed run's log tells masked results apart.
            print("Recombination was masked in step 4 of an earlier run (recombination_masking.csv); "
                  "this run continues from the masked alignment.")
        elif mask_recombination:
            print("Warning: --mask-recombination is applied in step 4, and the existing sorted FASTA was not "
                  "masked. Start at step 4 to mask it.", file=sys.stderr)
    timer.stop()
    # Early stops keep pipeline_temp_*/ (sorted FASTA, unrooted tree) so the run can resume.
    if _stopped_after(4, stop_step):
        return

    # --- Step 5: Run FastTree ---
    if start_step <= 5:
        timer.start("5")
        _drop_stale_trees(sorted_fasta, [unrooted_tree], "full-alignment tree", cap=tree_cap)
        # The same leaf names can carry other sequences (another outgroup genome, a re-run Panaroo), so a
        # cached tree is reused only for the sorted FASTA it was built from, as run_gubbins reuses its results.
        tree_stamp = f"{unrooted_tree}.sha256"
        checksum = _sha256(sorted_fasta)
        if not (os.path.exists(tree_stamp) and Path(tree_stamp).read_text().strip() == checksum):
            for cached in (unrooted_tree, temp_rare_trees, rarefaction_tree_dir):
                _cleanup(cached, "cached tree(s) not recorded as built on this sorted FASTA")
        elif tree_precision(unrooted_tree) not in (None, wanted):
            # The tree file says which precision wrote it (five decimals or nine), so no record is needed.
            for cached in (unrooted_tree, temp_rare_trees, rarefaction_tree_dir):
                _cleanup(cached, f"cached tree(s) not built in {wanted} precision")
        if os.path.exists(unrooted_tree) and os.path.getsize(unrooted_tree) > 0:
            print(f"\n--- Skipping Step 5: Existing tree found for {species_name} ---")
            timer.set_status(RESUMED)  # the time of the run that built the tree stays in step_timings.csv
        else:
            print(f"\n--- 5. Building unrooted tree using FastTree ---")
            make_trees_batch(final_folder=temp_tree_rdy, tree_folder=temp_trees_final, threads=threads,
                             support=True, max_sequences_per_run=tree_cap, double_precision=double_precision)

            if not os.path.exists(unrooted_tree) or os.path.getsize(unrooted_tree) == 0:
                print("FastTree failed to produce an output tree. Exiting pipeline.")
                sys.exit(1)
            Path(tree_stamp).write_text(checksum + "\n")
        shutil.copy2(unrooted_tree, support_tree)
        step_done(5)
    else:
        print("\n--- Skipping Step 5: Using existing unrooted tree ---")
    timer.stop()
    if _stopped_after(5, stop_step):
        return

    # --- Step 6: Reroot Tree ---
    if start_step <= 6:
        timer.start("6")
        print(f"\n--- 6. Rerooting tree using outgroup ---")
        rerooted_ok = reroot_tree_by_first_fasta(
            sorted_fasta,
            unrooted_tree,
            rerooted_tree,
            outgroup_name=outgroup_id,
        )
        # Not whether the file exists: a rooted tree kept from an earlier run would pass for this one.
        if not rerooted_ok:
            print("Rerooting tree failed. Exiting pipeline.")
            sys.exit(1)
    else:
        print("\n--- Skipping Step 6: Using existing rerooted tree ---")

    # Other delimitation methods on the same tree and alignment EcoSim gets; a failure only warns.
    if start_step <= 6:
        delim_dir = os.path.join(base_dir, "delimitation")
        # Only a downloaded outgroup is dropped; a type strain root is a real ingroup genome.
        og = outgroup_id if outgroup_id == "outgroup" else None
        thresholds = treecluster_thresholds(treecluster) if treecluster is not None else []
        if thresholds and os.path.isdir(delim_dir):
            clear_treecluster(delim_dir)  # an earlier run's thresholds may not be this run's
        for name, enabled, run in (
                *((f"TreeCluster (threshold {t:g})", True,
                   lambda t=t: run_treecluster(rerooted_tree, delim_dir, t, og, clone_map_path)) for t in thresholds),
                ("mPTP", mptp, lambda: run_mptp(rerooted_tree, delim_dir, og, clone_map_path)),
                ("fastbaps", fastbaps, lambda: run_fastbaps(sorted_fasta, delim_dir, og, clone_map_path))):
            if enabled:
                timer.start(name.split()[0].lower())  # treecluster (its thresholds together), mptp, fastbaps
                print(f"\n--- 6b. {name} ---")
                try:
                    os.makedirs(delim_dir, exist_ok=True)
                    run()
                except Exception as exc:
                    timer.set_status(FAILED)
                    print(f"Warning: {name} failed: {exc}", file=sys.stderr)
        step_done(6)

    timer.stop()
    if _stopped_after(6, stop_step):
        print(f"Rooted tree: {rerooted_tree}\nUnrooted tree with support values: {support_tree}")
        return

    # --- Step 7: Rarefaction Fasta Creation ---
    if start_step <= 7:
        timer.start("7")
        print("\n--- 7. Drawing the rarefaction gene subsets ---" if shared_tree
              else "\n--- 7. Creating Rarefaction FASTAs ---")
        old_manifest = Path(rarefaction_genes_path).read_text() if os.path.exists(rarefaction_genes_path) else None
        # On the shared tree a replicate is its genes' alignment length and nothing more (EcoSim reads its
        # identity levels off the tree), so no FASTA is written for it; a tree of its own needs its sequences.
        try:
            (plan_rarefaction if shared_tree else create_rarefaction_fastas)(
                input_fasta=sorted_fasta,
                output_folder=rarefaction_out_dir,
                gene_header=gene_header,
                gene_counts=gene_counts,
                trials_per_count=replicates,
                random_seed=seed,
                manifest_path=rarefaction_genes_path,
                each_gene=each_gene,
                include_full=full_core,
                # Replicates from an earlier run with other settings would otherwise be run through EcoSim
                # too. They go once the new draws are settled: a step 7 that cannot draw leaves that run's.
                before_writing=lambda: _cleanup(rarefaction_out_dir, "previous rarefaction inputs"),
                # Only the FASTAs of per-replicate trees are timed one by one (steps/timing.py).
                **({} if shared_tree else {"on_timed": timer.items("rarefaction draws")}),
            )
        except NothingToDraw as problem:
            # Nothing has been written or removed: the earlier run's inputs and results are as they were.
            print(f"Error: {problem}", file=sys.stderr)
            sys.exit(1)
        # Only now that the new draws are written: a step 7 that fails leaves the earlier results in place.
        # They are the results of the earlier draws, and the summary, the tables and the figures made of them
        # go with them: left here, they would pass at step 9 for the results of a step 8 that has not run yet.
        _remove_earlier_ecotypes(ecosim_out_dir, plots_out_dir)
    if start_step <= 7 and shared_tree:
        # The lab's Rare.sh protocol: EcoSim runs every draw against the one full core-genome tree.
        # EcoSim bins sequences on the tree it is given, so the draws then differ only in length;
        # per-draw trees from an earlier run are dropped so step 8 can never pick them up.
        print("Shared tree: each draw runs against the step-6 full core-genome tree (no per-draw trees).")
        _cleanup(temp_rare_trees, "per-draw trees from an earlier run")
        _cleanup(rarefaction_tree_dir, "per-draw trees from an earlier run")
        timer.skip("7b")  # no per-draw trees to build
    elif start_step <= 7:
        timer.start("7b")
        print(f"\n--- 7b. Building one tree per rarefaction replicate ---")
        # Every draw has the same leaves, so only the manifest shows a draw now holds other genes.
        if Path(rarefaction_genes_path).read_text() != old_manifest:
            _cleanup(temp_rare_trees, "per-draw trees built on an earlier run's genes")
            _cleanup(rarefaction_tree_dir, "per-draw trees built on an earlier run's genes")
        _drop_stale_trees(
            sorted_fasta,
            glob.glob(os.path.join(glob.escape(temp_rare_trees), "*.nwk"))
            + glob.glob(os.path.join(glob.escape(rarefaction_tree_dir), "*.nwk")),
            "rarefaction tree(s)",
        )
        # make_trees_batch reuses any tree already in its folder: not one an interrupted run built in the
        # other precision.
        for cached in glob.glob(os.path.join(glob.escape(temp_rare_trees), "*.nwk")):
            if tree_precision(cached) not in (None, wanted):
                os.remove(cached)
        if full_core:
            # The full core genome is the step-5 alignment, so reuse its tree instead of rebuilding it.
            os.makedirs(temp_rare_trees, exist_ok=True)
            shutil.copy2(unrooted_tree, os.path.join(temp_rare_trees, f"{FULL_CORE_NAME}_tree.nwk"))
        make_trees_batch(
            final_folder=rarefaction_out_dir,
            tree_folder=temp_rare_trees,
            threads=threads,
            double_precision=double_precision,
            on_timed=timer.items("per-draw trees"),
        )
        os.makedirs(rarefaction_tree_dir, exist_ok=True)
        rerooted = 0
        for fasta in sorted(glob.glob(os.path.join(glob.escape(rarefaction_out_dir), "*.fasta"))):
            stem = Path(fasta).stem
            unrooted = os.path.join(temp_rare_trees, f"{stem}_tree.nwk")
            if not (os.path.exists(unrooted) and os.path.getsize(unrooted) > 0):
                print(f"  {stem}: no tree was built. EcoSim cannot run this draw, and step 8 will stop on it as a "
                      "failed run")
                continue
            # Rerooting is chatty and runs 100x; only show the log when it fails.
            log = io.StringIO()
            with contextlib.redirect_stdout(log):
                ok = reroot_tree_by_first_fasta(
                    fasta,
                    unrooted,
                    os.path.join(rarefaction_tree_dir, f"{stem}_tree.nwk"),
                    outgroup_name=outgroup_id,
                )
            if ok:
                rerooted += 1
            else:
                print(f"  {stem}: reroot failed. EcoSim cannot run this draw, and step 8 will stop on it as a "
                      "failed run")
                print(log.getvalue())
        print(f"Rerooted {rerooted} sub-alignment trees in {rarefaction_tree_dir}")
    else:
        print("\n--- Skipping Step 7: Using existing rarefaction "
              f"{'gene subsets' if shared_tree else 'FASTAs and trees'} ---")
    if start_step <= 7:
        step_done(7)
    timer.stop()
    if _stopped_after(7, stop_step):
        return

    # --- Step 8: Run EcoSim ---
    if start_step <= 8:
        timer.start("8")
        print(f"\n--- 8. Running EcoSim ---")
        if not (ECOSIM_JAR and os.path.exists(ECOSIM_JAR)):
            print("EcoSim jar not found. Set ECOSIM_JAR: export ECOSIM_JAR=~/ecosim/ecosim.jar")
            sys.exit(1)  # keep rarefaction FASTAs + tree so the run can resume with --start-step 8
        ecosim_steps = None
        if shared_tree:
            # Before anything of an earlier run is removed: a step 8 that cannot start EcoSim (its single steps
            # need a Java compiler) puts nothing in the place of what is there.
            try:
                ecosim_steps = start_ecosim(ECOSIM_JAR, ECOSIM_DIR, os.path.join(rarefaction_out_dir, "ecosim_runs"))
            except EcoSimStepsError as problem:
                print(f"Error: EcoSim could not be started: {problem}\nThe inputs are kept for a rerun with "
                      "--start-step 8.", file=sys.stderr)
                sys.exit(1)
        has_draw_trees = bool(glob.glob(os.path.join(glob.escape(rarefaction_tree_dir), "*.nwk")))
        if shared_tree and has_draw_trees:
            # Left by a default step 7, so finished results may have used them: rerun every draw
            # against the full tree instead. (The results themselves are removed just below.)
            print("Per-draw trees found; --shared-tree reruns every draw on the full core-genome tree.")
            _cleanup(rarefaction_tree_dir, "per-draw rarefaction trees")
        elif not shared_tree and not has_draw_trees:
            # Running every draw on the full tree would make the rarefaction vacuous (EcoSim bins on
            # the tree it is given), so refuse rather than fall back silently.
            print("Error: no per-draw rarefaction trees found. Start at step 7 to build them, or drop "
                  "--per-replicate-trees to run every draw against the full core-genome tree.", file=sys.stderr)
            sys.exit(1)
        # Only now that EcoSim will run: a start refused above has replaced nothing, so it deletes nothing.
        # On the one tree every replicate is run and the result of an earlier run goes first, with step 9's
        # tables of it. With a tree per replicate the result files stay: a rerun repeats only the failed runs.
        _remove_earlier_ecotypes(ecosim_out_dir, plots_out_dir, results=shared_tree)
        with contextlib.suppress(FileNotFoundError):
            os.remove(kept_for_rerun)  # this step 8 says for itself whether it kept its inputs
        rarefaction_rows = []
        # What this step settles at run time and its options do not say, for the record of the run
        # (_record_step_settings): the tree mode, which a start with neither tree option takes from the folder.
        settled = {"shared_tree": shared_tree}
        if shared_tree:
            # Every replicate runs on the one rooted tree and is counted; the species' result is chosen among
            # the replicates of the largest gene number (steps/rarefaction_counts.py).
            failed = 0
            names_fasta = os.path.join(rarefaction_out_dir, NAMES_FASTA)
            if not os.path.exists(names_fasta):
                # A step 7 that wrote a FASTA per replicate: for --per-replicate-trees, and in every run from
                # before the rarefaction ran on lengths alone. On the one tree only the genomes' names are
                # read from them; each replicate's length is in the manifest.
                genome_names_from_replicates(rarefaction_out_dir)
                print("The rarefaction inputs in this folder are a FASTA per replicate. On the full core-genome "
                      "tree EcoSim reads only the genomes' names from them; each replicate is run at the "
                      "alignment length rarefaction_genes.csv states for it.")
            rarefaction_rows, chosen, result_xml = run_rarefaction(
                names_fasta=names_fasta,
                rooted_tree=rerooted_tree,
                manifest_path=rarefaction_genes_path,
                out_dir=ecosim_out_dir,
                runs_dir=os.path.join(rarefaction_out_dir, "ecosim_runs"),
                ecosim_jar=ECOSIM_JAR,
                ecosim_dir=ECOSIM_DIR,
                replicates=replicates,
                fit_mode=rarefaction_fit,
                threads=threads,
                seed=seed,
                steps=ecosim_steps,
            )
            succeeded = sum(row.get("ecotype_count") is not None for row in rarefaction_rows)
            if rarefaction_rows:
                # Without --rarefaction-fit, the way the replicates an interrupted run left were run.
                settled["rarefaction_fit"] = rarefaction_rows[0]["fit"]
            if chosen is None and not rarefaction_rows:
                # EcoSim did not get as far as a replicate, and has said why. A rerun reads the same files.
                print("Error: no replicate was run. The inputs are kept; --start-step 8 runs the step again once "
                      "what EcoSim could not read is put right (the rooted tree is step 6's).", file=sys.stderr)
                sys.exit(1)
            if chosen is None:
                # The replicates that did finish are kept with the inputs, and a rerun goes on from them. It
                # ends here again unless what stopped EcoSim, which the runner has printed, is put right.
                most = level_order(rarefaction_rows)[-1]
                if any(row["level"] == most and row.get("ecotype_count") is not None for row in rarefaction_rows):
                    # The largest gene number has results, of an earlier start that was interrupted, and still
                    # none is chosen: EcoSim could not start a helper program, and replicates were left.
                    print("Error: step 8 did not run every replicate (EcoSim could not start one of its helper "
                          "programs, as said above), so no demarcation is chosen for the species. The inputs and "
                          "the replicates that did finish are kept: --start-step 8 goes on from them once the "
                          "helper programs start, and runs every replicate again if they were built anew.",
                          file=sys.stderr)
                    sys.exit(1)
                print("Error: EcoSim gave no result for the largest gene number, which the species' demarcation is "
                      "chosen from (the lines above say why). The inputs and the replicates that did finish are "
                      "kept: --start-step 8 goes on from them, and runs every replicate again if EcoSim or its "
                      "helper programs were changed in between.", file=sys.stderr)
                sys.exit(1)
            manifest = read_manifest(rarefaction_genes_path)
            if any(row["file"] == FULL_CORE_NAME for row in manifest) and whole_core_runs(manifest, None) is None:
                # The list holds no gene number of random subsets, so how often the whole core genome was run
                # is this start's --replicates and not the number step 7 was given.
                settled["replicates"] = replicates
            if succeeded < len(rarefaction_rows):
                print(f"Warning: {len(rarefaction_rows) - succeeded} of {len(rarefaction_rows)} replicates gave no "
                      f"result in {1 + EXTRA_TRIES} tries each. The numbers of ecotypes are those of the others.",
                      file=sys.stderr)
            at_top = [row for row in rarefaction_rows if row["level"] == chosen["level"]]
            with_count = sum(row.get("ecotype_count") is not None for row in at_top)
            # Whether the intervals could be computed is in the file (run_rarefaction warns when they could not).
            saved = parse_ecosim_xml(str(result_xml)) or {}
            intervals = any(saved.get(f"{name}_ci", (None, None)) != (None, None) for name in ("npop", "omega", "sigma"))
            print(f"The species' demarcation: {chosen['file']}, picked at random (seed {seed}) among the replicates "
                  f"of the largest gene number that gave its modal number of ecotypes, {chosen['ecotype_count']} "
                  f"({sum(row.get('ecotype_count') == chosen['ecotype_count'] for row in at_top)} of "
                  f"{with_count} replicate{'' if with_count == 1 else 's'}). "
                  f"Saved {'with its confidence intervals ' if intervals else ''}as "
                  f"{os.path.basename(str(result_xml))}.")
        else:
            succeeded, failed = run_ecosim_batch(
                fasta_dir=rarefaction_out_dir,
                tree_dir=rarefaction_tree_dir,
                # With per-draw trees no full tree is passed: a draw whose own tree is missing is then reported
                # as failed instead of repeating the full core genome's binning (see the refusal above).
                full_tree_path=None,
                output_dir=ecosim_out_dir,
                ecosim_jar=ECOSIM_JAR,
                ecosim_dir=ECOSIM_DIR,
                memory_gb=6,
                threads=threads,
                on_timed=timer.items("EcoSim"),
            )
            if not succeeded:
                print("EcoSim produced no results; keeping inputs for a rerun with --start-step 8.")
                sys.exit(1)
        if failed:
            timer.set_status(FAILED)  # the step stops the run below; GMYC and MED are timed on their own
        # Other delimitation methods on EcoSim's own inputs, run here before those inputs are cleaned up.
        # The EcoSim results are already saved, so a failure only warns. With a tree per replicate they run
        # before the stop for a failed EcoSim run too: neither method reads EcoSim's results, and a start at
        # step 9 goes on without coming back to them. On the one tree a step 8 without the species' result has
        # stopped above, and the rerun at step 8 that it asks for runs them.
        if gmyc:
            timer.start("gmyc")
            print("\n--- GMYC on the full core-genome tree ---")
            try:
                run_gmyc(rerooted_tree, ecosim_out_dir, outgroup=_outgroup_leaf(rerooted_tree, outgroup_id),
                         clone_map=clone_map_path)
            except Exception as exc:
                timer.set_status(FAILED)
                print(f"Warning: GMYC failed: {exc}", file=sys.stderr)
        if med:
            timer.start("med")
            print("\n--- Minimum Entropy Decomposition on the core alignment ---")
            med_dir = os.path.join(base_dir, f"med_output_{species_name}")
            med_ran = False
            try:
                # run_med removes an earlier run's membership itself, but the check below fails before it is called.
                with contextlib.suppress(FileNotFoundError):
                    os.remove(os.path.join(med_dir, "ecotype_membership.csv"))
                if not os.path.exists(sorted_fasta):
                    raise FileNotFoundError(f"{sorted_fasta} is gone; start at step 4 or earlier with --med")
                run_med(sorted_fasta, med_dir,
                        outgroup=_outgroup_leaf(rerooted_tree, outgroup_id), clone_map=clone_map_path)
                med_ran = True
            except Exception as exc:
                timer.set_status(FAILED)
                print(f"Warning: MED failed: {exc}", file=sys.stderr)
            if med_ran and rarefaction_rows:
                # The same gene subsets as EcoSim's replicates. MED reads the alignment, so here the genes
                # drawn do matter; it has no random element, so the whole core genome has one answer.
                try:
                    med_rows = _med_rarefaction(sorted_fasta, gene_header or find_gene_header(input_fasta),
                                                rarefaction_genes_path, _outgroup_leaf(rerooted_tree, outgroup_id))
                    rarefaction_rows = [row for row in rarefaction_rows if row["method"] != "med"] + med_rows
                    write_store(os.path.join(ecosim_out_dir, STORE), rarefaction_rows)
                except Exception as exc:
                    print(f"Warning: the rarefaction of MED failed: {exc}", file=sys.stderr)
            elif not shared_tree:
                print(_not_rarefied("MED"))
        if fastbaps and rarefaction_rows:
            # fastbaps itself ran after step 6. Like MED it reads the alignment, so the genes drawn matter to
            # it, and it has no random element either.
            print("\n--- fastbaps on the rarefaction's gene subsets ---")
            try:
                if not os.path.exists(sorted_fasta):
                    raise FileNotFoundError(f"{sorted_fasta} is gone; start at step 4 or earlier with --fastbaps")
                fastbaps_rows = _alignment_rarefaction(
                    "fastbaps", "fastbaps",
                    lambda columns: fastbaps_rarefaction(
                        sorted_fasta, columns, os.path.join(base_dir, "delimitation"),
                        # Only a downloaded outgroup is left out, as when step 6 runs fastbaps.
                        outgroup_id if outgroup_id == "outgroup" else None),
                    sorted_fasta, gene_header or find_gene_header(input_fasta), rarefaction_genes_path)
                rarefaction_rows = [row for row in rarefaction_rows if row["method"] != "fastbaps"] + fastbaps_rows
                write_store(os.path.join(ecosim_out_dir, STORE), rarefaction_rows)
                settled["fastbaps"] = True  # step 6's setting, but the folder now holds fastbaps's numbers
            except Exception as exc:
                print(f"Warning: the rarefaction of fastbaps failed: {exc}", file=sys.stderr)
        elif fastbaps and not shared_tree:
            print(_not_rarefied("fastbaps"))
        timer.stop()
        # What the step's settings govern (GMYC, MED) has been run, whatever EcoSim did.
        step_done(8, **settled)
        if shared_tree:
            # Not left for a later start at step 8 to take as an interrupted run's.
            _cleanup(os.path.join(rarefaction_out_dir, "ecosim_runs"), "EcoSim's work files for the replicates")
        if failed:
            # Going on would delete the inputs the failed runs need and summarise a partial set as the result.
            # A run can fail the same way every time (EcoSim throws an exception on some small trees), so the
            # way on without it is named as well.
            print(f"EcoSim failed on {failed} of {succeeded + failed} run(s). The inputs are kept: --start-step 8 "
                  "repeats only the failed run(s). If a run fails the same way again, --start-step 9 goes on "
                  "without it: it summarises the results that exist and then removes the kept inputs.")
            if (os.path.exists(os.path.join(rarefaction_out_dir, f"{FULL_CORE_NAME}.fasta"))
                    and not os.path.exists(os.path.join(ecosim_out_dir, FULL_CORE_XML))):
                if shared_tree:
                    # Step 9 reports a modal run of the largest sample size, with or without this result.
                    print("The full core genome run is among the failed ones. Step 9 reports a modal run of the "
                          "largest sample size and can go on without it, but the folder then has no EcoSim "
                          "result for the whole core genome: repeat it with --start-step 8 to have one.")
                else:
                    # Step 9 stops rather than present a replicate as the species' result (see there).
                    print("The full core genome run is among the failed ones, and step 9 does not go on without "
                          "its result: repeat it with --start-step 8, or start at step 7 with --no-full-core.")
            no_tree = [] if shared_tree else _draws_without_a_tree(rarefaction_out_dir, rarefaction_tree_dir)
            if no_tree:
                # With per-draw trees no tree is passed for such a draw to fall back on (see above).
                named = ", ".join(no_tree[:5]) + (f" and {len(no_tree) - 5} more" if len(no_tree) > 5 else "")
                print(f"{len(no_tree)} of the failed run(s) had no tree of their own ({named}). Step 8 builds no "
                      "trees, so repeating it cannot help these: start at step 7, which builds the per-draw trees "
                      "again and redoes every EcoSim run, or use --start-step 9 to go on without them.")
            if "rarefaction" not in keep:
                Path(kept_for_rerun).write_text(
                    f"EcoSim failed on {failed} of {succeeded + failed} run(s) in step 8, which therefore did "
                    "not delete these inputs.\nA run started at step 8 repeats the failed run(s); a run started "
                    "at step 9 goes on without them and deletes this folder.\n")
            sys.exit(1)
        if "rarefaction" not in keep:
            _cleanup(rarefaction_out_dir, "rarefaction inputs")
            _cleanup(rarefaction_tree_dir, "rarefaction trees")
        if "rerooted_tree" not in keep:
            _cleanup(rerooted_tree, "rerooted tree")
    else:
        print("\n--- Skipping Step 8 ---")
    if _stopped_after(8, stop_step):
        return

    # --- Step 9: Parse Results ---
    if start_step <= 9:
        timer.start("9")
        print(f"\n--- 9. Parsing EcoSim Output ---")
        if _has_results(ecosim_out_dir):
            # The notes are written again after step 10, from this step's tables. Without a result file step 9
            # leaves the tables of the run that made them as they are, and the notes on them as well.
            clear_confidence(ecosim_out_dir)
        runs_dir = os.path.join(rarefaction_out_dir, "ecosim_runs")
        if start_step == 9 and os.path.isdir(runs_dir) and os.path.exists(os.path.join(ecosim_out_dir, STORE)):
            # Step 8 on the one tree removes its work folder as its last act, and stores the replicates as it
            # saves the species' result: it was stopped between the two (in GMYC, MED, the rarefaction of MED
            # or fastbaps, or the clean-up). Nothing is removed and the run goes on with the result that is
            # there. (Where step 8 stopped before its result, there is no summary and step 9 stops below.)
            print(f"Warning: step 8 did not finish in this folder after it saved the species' result: its work "
                  f"folder {runs_dir} is still there. What it had left to do (the other methods and their "
                  "rarefaction, the clean-up of its inputs, its settings in run_parameters.json) was not done. "
                  "--start-step 8 completes it and goes on from the replicates that are done.", file=sys.stderr)
        summary = summarize_ecotypes_in_folder(ecosim_out_dir)
        print("\n📊 Final Ecotype Counts per File:")
        if summary:
            for filename, count in sorted(summary.items()):
                print(f"{filename}: {count} ecotype{'' if count == 1 else 's'}")
            csv_path = os.path.join(ecosim_out_dir, "ecotype_summary.csv")
            not_fitted = []
            with open(csv_path, "w", newline="") as f:
                writer = csv.writer(f)
                writer.writerow(["file", "ecotype_count", "npop", "npop_ci_lower", "npop_ci_upper",
                                 "omega", "omega_ci_lower", "omega_ci_upper",
                                 "sigma", "sigma_ci_lower", "sigma_ci_upper",
                                 "criterion", "likelihood", "fit_ok"])
                for filename, count in sorted(summary.items()):
                    r = parse_ecosim_xml(os.path.join(ecosim_out_dir, filename)) or {}
                    writer.writerow([filename, count]
                                    + [v for name in ("npop", "omega", "sigma")
                                       for v in (r.get(name), *r.get(f"{name}_ci", (None, None)))]
                                    + [r.get("criterion"), r.get("likelihood"), r.get("fit_ok")])
                    if r.get("fit_ok") is False:
                        not_fitted.append(filename)
            print(f"Summary (with EcoSim confidence intervals) saved to {csv_path}")
            if not_fitted:
                # EcoSim still saves a result and demarcates ecotypes when its hill climb found no fit.
                print(f"Warning: {len(not_fitted)} of {len(summary)} EcoSim result(s) have zero likelihood or "
                      "non-finite parameters (fit_ok is False in ecotype_summary.csv)"
                      + (", the full core genome result among them" if FULL_CORE_XML in not_fitted else "")
                      + ". They are still counted in the tables, averages and plots.", file=sys.stderr)
            full_xml = os.path.join(ecosim_out_dir, FULL_CORE_XML)
            tree_support_csv = os.path.join(ecosim_out_dir, "ecotype_tree_support.csv")
            if os.path.exists(full_xml) and os.path.exists(support_tree):
                path = write_tree_support(full_xml, support_tree, tree_support_csv)
                if path:
                    print(f"Ecotype clade support saved to {path}")
            elif not os.path.exists(full_xml):
                # An earlier run's table: its ecotype numbers are not those of the results now in the folder.
                _cleanup(tree_support_csv, "ecotype clade support from an earlier run")
            # The number of ecotypes of every rarefaction replicate: the table the figure and the page's
            # Rarefaction view are drawn from. On the shared tree step 8 stored the replicates; with one tree
            # per replicate (and in a folder from before the replicates were stored) each is a result file.
            stored = read_store(os.path.join(ecosim_out_dir, STORE))
            unreadable = not stored and os.path.exists(os.path.join(ecosim_out_dir, STORE))
            counts_csv = os.path.join(ecosim_out_dir, COUNTS_TABLE)
            # A table that marks a chosen replicate is step 8's on the one tree. Once its store is gone, the
            # result file in the folder is the species' result and no replicate of a run that kept each as a
            # file: there is nothing to make the tables from again, and they stay as they are. (Steps 7 and 8
            # remove them before they redo the replicates, so they are this folder's own.)
            store_gone = not stored and marks_a_chosen_replicate(counts_csv)
            if stored:
                replicate_rows = stored
            elif store_gone:
                replicate_rows = []
                print(f"The stored replicates ({STORE}) "
                      f"{'cannot be read' if unreadable else 'are no longer in this folder'}: the rarefaction's "
                      "tables are left as they are.")
            else:
                if unreadable:
                    print(f"Warning: the stored replicates ({STORE}) cannot be read, so the rarefaction's table and "
                          "figure are made only from replicate result files in this folder, where there are any. "
                          "Steps 7 and 8 make the replicates again.", file=sys.stderr)
                replicate_rows = rows_from_result_files(
                    ecosim_out_dir, rarefaction_genes_path,
                    # This run's own step 8 gave every replicate its tree; of an earlier run the results say.
                    own_trees=True if start_step <= 8 and not shared_tree else None)
            if stored or any(row["level"] != ALL_GENES for row in replicate_rows):
                write_counts_table(counts_csv, replicate_rows)
                others = sum(row["method"] != "ecosim" for row in replicate_rows)
                print(f"Ecotype numbers of {len(replicate_rows) - others} rarefaction replicate(s)"
                      + (f" and {others} counts of the other methods on the same gene subsets" if others else "")
                      + f" saved to {counts_csv}")
            unfitted = [row for row in stored if row["method"] == "ecosim" and row.get("fit_ok") is False]
            if unfitted:
                # As for a result file above: EcoSim demarcates all the same, and the number is counted.
                print(f"Warning: EcoSim found no fit for {len(unfitted)} of the "
                      f"{sum(row['method'] == 'ecosim' for row in stored)} rarefaction replicates (fit_ok is False "
                      f"in {COUNTS_TABLE}). Their numbers of ecotypes are still counted in the tables and the "
                      "figure.", file=sys.stderr)
            if "ecotypes" in keep:
                membership_csv = write_membership_csv(ecosim_out_dir, clone_map_path)
                if membership_csv:
                    print(f"Taxon -> ecotype membership saved to {membership_csv}")
                comparison = [] if store_gone else compare_to_full_core(
                    ecosim_out_dir, [row for row in stored if row["method"] == "ecosim"] if stored else None)
                for path in comparison:
                    print(f"Saved {path}")
                if not comparison and not store_gone:
                    print(("No rarefaction replicate with ecotypes" if os.path.exists(full_xml)
                           else "No full core genome result")
                          + "; skipped the rarefaction vs. full-core comparison.")
                # The ecotype bootstrap: how often each group of genomes was one ecotype in the runs of 500
                # genes on the one tree. It needs the stored replicates and the species' result among them.
                if not store_gone:
                    bootstrap_csv = os.path.join(ecosim_out_dir, BOOTSTRAP_TABLE)
                    chosen_row = next((row for row in stored if row["method"] == "ecosim" and row.get("chosen")),
                                      None)
                    made = (write_bootstrap_table(bootstrap_csv, stored, chosen_row.get("ecotypes") or [],
                                                  leave_out=chosen_row["file"]) if chosen_row
                            else write_bootstrap_table(bootstrap_csv, [], []))
                    if made:
                        print(f"Ecotype bootstrap (the {made[1]} runs of {made[0]} genes) saved to {bootstrap_csv}")
            if not os.path.exists(full_xml) and os.path.exists(rarefaction_genes_path):
                with open(rarefaction_genes_path, newline="") as f:
                    full_core_set_up = any(row.get("file") == FULL_CORE_NAME for row in csv.DictReader(f))
                if full_core_set_up:
                    # Step 10, the interactive tree and --niche would fall back to the replicate with the most
                    # genes and present it as the species' result. That fallback is for --no-full-core runs.
                    print(f"Error: step 7 set up a full core genome run (see rarefaction_genes.csv), but its result "
                          f"{FULL_CORE_XML} is missing. Rerun EcoSim with --start-step 8, or start at step 7 with "
                          "--no-full-core to go without it.", file=sys.stderr)
                    sys.exit(1)
        else:
            print("No ecotypes found or error in parsing.")
            if not os.path.exists(os.path.join(ecosim_out_dir, "ecotype_summary.csv")):
                # Neither a result nor the summary of one (which stays when the result files are discarded):
                # step 8 has not finished here. Step 7 removes both once it has drawn anew, and step 8 on the
                # one tree before it runs the replicates, so this is the folder that a step 7 without its step 8
                # or a stopped step 8 leaves, and going on would end as a finished run.
                print(f"Error: there is no EcoSim result with ecotypes in {ecosim_out_dir}, and no summary of an "
                      "earlier one: " + ("step 8 has not finished. Run it with --start-step 8."
                                         if os.path.exists(rarefaction_genes_path) else
                                         "steps 7 and 8 have not run in this folder. Start at step 7."),
                      file=sys.stderr)
                sys.exit(1)
            if not glob.glob(os.path.join(glob.escape(ecosim_out_dir), "*.xml")):
                # The summary of a finished run whose result files were discarded: nothing to parse again.
                print(f"There is no EcoSim result file in {ecosim_out_dir} (they were not kept), so the summary "
                      "and the tables of the run that made them are left as they are.")
        if start_step == 9 and summary and os.path.exists(kept_for_rerun):
            # Step 8 stopped on a failed run and kept its inputs for a rerun. This run has gone on without
            # that run instead, so the clean-up step 8 would have done falls to it.
            print("Step 8 had kept its inputs for a rerun; this run goes on without the EcoSim run(s) that "
                  "did not finish.")
            if "rarefaction" not in keep:
                _cleanup(rarefaction_out_dir, "rarefaction FASTAs")
                _cleanup(rarefaction_tree_dir, "rarefaction trees")
            else:
                os.remove(kept_for_rerun)  # kept on request from here on
            if "rerooted_tree" not in keep:
                _cleanup(rerooted_tree, "rerooted tree")
    timer.stop()
    if _stopped_after(9, stop_step):
        return

    # --- Step 10: Color the phylogeny by ecotype ---
    trees, pies = "tree_plots" in keep, "pie_charts" in keep
    if start_step <= 10 and (trees or pies):
        timer.start("10")
        print(f"\n--- 10. Plotting ecotypes (trees: {'yes' if trees else 'no'}, pie charts: {'yes' if pies else 'no'}) ---")
        # The summary and tracks figures are tree plots too, so the tree_plots setting covers them.
        n_plots = plot_folder(ecosim_out_dir, plots_out_dir, clone_map_path=clone_map_path, trees=trees, pies=pies,
                              # Only the downloaded genome is named in outgroup.json; a type strain or
                              # --outgroup-id root must not inherit its species name. plot_folder goes by each
                              # result's own root: on a resume, outgroup_id need not be what the run was rooted on.
                              outgroup_info=Path(base_dir) / OUTGROUP_INFO,
                              summary=trees, tracks=trees)
        print(f"Plotted {n_plots} EcoSim result(s) into {plots_out_dir}")
    elif start_step <= 10:
        print("\n--- Skipping Step 10: tree plots and pie charts not kept ---")
        timer.skip("10")
    timer.stop()
    if start_step <= 10:
        if _has_results(ecosim_out_dir):  # else step 9 left the earlier run's tables, and their notes, as they were
            note_confidence(ecosim_out_dir)  # CONFIDENCE.md: how far to trust each output (steps/confidence.py)

    print(f"\nPipeline for {species_name} completed successfully!")
    
    # Cleanup temporary directories
    if start_step <= 10:
        if os.path.isdir(os.path.join(rarefaction_out_dir, "ecosim_runs")) and not gone(sorted_fasta):
            # Step 8 has not finished in this folder: its work folder is there, which it removes once it is done,
            # so this run started after it (at step 9 it has warned of it, where the result was saved). The start
            # at step 8 that completes it reads the sorted alignment for --med and --fastbaps and is refused
            # without it, so this run does not end by deleting it. The run that completes step 8 does.
            print(f"Kept: pipeline_temp_{species_name}/ (step 8 did not finish in this folder: --start-step 8 "
                  "completes it, and with --med or --fastbaps it reads the sorted alignment in that folder)")
        else:
            try:
                shutil.rmtree(os.path.join(base_dir, f"pipeline_temp_{species_name}"))
                print("Cleaned up temporary tree directory.")
            except Exception as e:
                print(f"Warning: Could not clean up temporary directory pipeline_temp_{species_name}: {e}")

def _annotated_outgroup(base_dir, input_fasta=None):
    """For folders from before outgroup.json: True if an earlier run annotated a downloaded genome
    named outgroup (Bakta folder, Panaroo's gene table header, or a core alignment record)."""
    base_dir = Path(base_dir)
    if (base_dir / "intermediate_bakta" / "outgroup").is_dir():
        return True
    results = [base_dir / "output_roary" / "results", base_dir / "pangenome"]
    for table in (d / "gene_presence_absence.csv" for d in results):
        if table.is_file():
            with open(table, newline="") as f:
                return "outgroup" in next(csv.reader(f), [])
    alignments = ([Path(input_fasta)] if input_fasta else []) + [d / "core_gene_alignment.aln" for d in results]
    for aln in alignments:
        if aln.is_file():
            with open(aln) as f:
                return any(line.startswith(">") and line[1:].split()[0] == "outgroup" for line in f)
    return False


def load_species_outgroups_from_csv(csv_path):
    """Load species and outgroup pairs from the summary CSV, starting at row 2."""
    rows = []

    with open(csv_path, newline="", encoding="utf-8-sig") as csv_file:
        reader = csv.reader(csv_file)
        next(reader, None)  # skip header row

        for row_number, row in enumerate(reader, start=2):
            if not row or all(not cell.strip() for cell in row):
                continue

            species_name = row[0].strip() if len(row) > 0 else ""
            outgroup_name = row[3].strip() if len(row) > 3 else ""

            if not species_name:
                continue

            rows.append((row_number, species_name, outgroup_name))

    return rows

def _outgroup_first(paths):
    """Sorted, with the outgroup genome first so a file cap never drops it
    (plain sorting puts lowercase 'outgroup' after every GCA_/GCF_ accession)."""
    return sorted(paths, key=lambda p: (Path(p).stem != "outgroup", str(p)))

def _probe_version(cmd, conda_env=None, timeout=90):
    """First line of a tool's version output, or None if it cannot be run.

    A tool is probed the way its step runs it, or the record would name a version the run never
    used. run_bakta calls bare `bakta`, and Panaroo (which calls mafft) runs under the pipeline's
    own interpreter, so with the pipeline's environment active these are the copies on PATH and
    are probed bare. conda_env is for a tool the pipeline itself runs with `conda run -n <env>`
    when that environment exists (Gubbins, steps/recombination.py): the env is tried first and the
    bare command only as a fallback, because another copy of the tool may sit on PATH (conda's
    base env is a common source of one).

    Version text goes to stderr for several of these tools (mafft, FastTree), so
    both streams are read. Anything that exits non-zero yields None: recording nothing is safer
    than recording an error message as if it were a version.
    """
    attempts = ([["conda", "run", "-n", conda_env, *cmd]] if conda_env else []) + [list(cmd)]
    for attempt in attempts:
        try:
            p = subprocess.run(attempt, capture_output=True, text=True,
                               timeout=timeout, stdin=subprocess.DEVNULL)
        except (OSError, subprocess.SubprocessError):
            continue
        if p.returncode != 0:
            continue
        for line in ((p.stdout or "") + "\n" + (p.stderr or "")).splitlines():
            if line.strip():
                return line.strip()
    return None

def _fasttree_version(double_precision=None):
    """VeryFastTree/FastTree builds disagree on how to report a version; try the usual spellings.
    double_precision: as the run builds its trees, so that the builder asked is the one the run uses."""
    try:
        exe = find_fasttree_executable(double_precision=double_precision)
    except Exception:
        return None
    for flag in ("--version", "-h"):
        found = _probe_version([exe, flag])
        if found:
            return found
    return None

def _bakta_db_version(db_path):
    """Bakta ships a version.json in its database directory recording the database release, its
    Zenodo DOI, and the release of every source it was built from (RefSeq, Pfam, UniProt, ...).

    Copy it verbatim. `bakta_db download` always fetches the current database, so two installs
    months apart annotate the same genomes differently -- which changes which genes Panaroo
    calls core, and so the alignment, the tree and every ecotype count downstream. Without this
    the results folder cannot say which reference data produced it.
    """
    if not db_path:
        return None
    try:
        with open(Path(db_path).expanduser() / "version.json") as f:
            return json.load(f)
    except (OSError, ValueError):
        return None

def _ecosim_jar_info():
    """ecosim.jar is a committed binary with no --version, so identify it by content hash."""
    if not ECOSIM_JAR or not Path(ECOSIM_JAR).exists():
        return None
    try:
        return {"path": ECOSIM_JAR,
                "sha256": hashlib.sha256(Path(ECOSIM_JAR).read_bytes()).hexdigest()}
    except OSError:
        return None

def _pipeline_commit():
    """The pipeline's own commit. `dirty` matters: with uncommitted edits the hash alone
    does not identify the code that ran."""
    repo = str(Path(__file__).resolve().parent)
    try:
        rev = subprocess.run(["git", "-C", repo, "rev-parse", "HEAD"],
                             capture_output=True, text=True, timeout=15)
        if rev.returncode != 0:
            return None
        status = subprocess.run(["git", "-C", repo, "status", "--porcelain"],
                                capture_output=True, text=True, timeout=15)
        return {"commit": rev.stdout.strip(),
                "dirty": bool(status.stdout.strip()) if status.returncode == 0 else None}
    except (OSError, subprocess.SubprocessError):
        return None

# Prints R's version, then each package named after the script with its own:
# "R version 4.5.3 (2026-03-11); fastbaps 1.0.8". A package that is not installed makes it fail.
R_VERSIONS = ('p <- commandArgs(TRUE); '
              'cat(R.version.string, paste(p, sapply(p, function(x) as.character(packageVersion(x)))), sep = "; ")')

def _delimitation_versions(args):
    """Versions of the other delimitation tools, for the methods this run asked for.

    Each is probed bare on PATH, which is how steps/delimitation.py and steps/gmyc.py run it. A
    method the run did not ask for is not probed and gets no entry: a default run starts none of
    these tools, and several are slow to answer. PopCOGenT is run from a checkout (POPCOGENT_DIR),
    so that checkout's commit is recorded.
    """
    versions = {}
    if getattr(args, "treecluster", None) is not None:
        versions["treecluster"] = _probe_version(["TreeCluster.py", "--version"])
    if getattr(args, "mptp", False):
        versions["mptp"] = _probe_version(["mptp", "--version"])
    if getattr(args, "fastbaps", False):
        versions["fastbaps"] = _probe_version(["Rscript", "-e", R_VERSIONS, "fastbaps"])
    if getattr(args, "poppunk", False):
        versions["poppunk"] = _probe_version(["poppunk", "--version"])
    if getattr(args, "popcogent", False):
        # Only with the folder set: `git -C ""` would answer with the current directory's commit.
        checkout = os.environ.get("POPCOGENT_DIR")
        versions["popcogent"] = _probe_version(["git", "-C", checkout, "rev-parse", "HEAD"]) if checkout else None
    if getattr(args, "gmyc", False):
        versions["gmyc"] = _probe_version(["Rscript", "-e", R_VERSIONS, "ape", "splits"])
    return versions

def collect_provenance(db_path, args=None):
    """Versions of everything that shapes the numbers in this results folder.

    Takes a few seconds of subprocess calls, once per run. None for any entry means the probe
    failed, not that the tool was unused -- an honest gap rather than a guess. The exception is
    the other delimitation tools, listed only for the methods args asks for (_delimitation_versions).
    """
    return {
        "pipeline": _pipeline_commit(),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "bakta": _probe_version(["bakta", "--version"]),
        "panaroo": _probe_version(["panaroo", "--version"]),
        "mafft": _probe_version(["mafft", "--version"]),
        "veryfasttree": _fasttree_version(getattr(args, "double_precision", None)),
        "datasets": _probe_version(["datasets", "--version"]),
        "gubbins": _probe_version(["run_gubbins.py", "--version"], conda_env=GUBBINS_ENV),
        "ecosim_jar": _ecosim_jar_info(),
        **_delimitation_versions(args),
    }

# The settings each step works from, by their names in run_parameters.json. Step 1's (sample_size, seed,
# oversample) are not listed: a run that includes step 1 starts the record anew. See _record_step_settings.
STEP_SETTINGS = {
    2: ("db", "bakta_db", "ani", "poppunk", "popcogent"),
    4: ("no_dedup", "clone_threshold", "mask_recombination", "outgroup_id"),
    5: ("double_precision",),
    6: ("treecluster", "mptp", "fastbaps"),
    7: ("gene_counts", "replicates", "each_gene", "no_full_core", "shared_tree"),
    8: ("gmyc", "med", "rarefaction_fit"),
}

def write_run_parameters(base_dir, species_name, outgroup_name, args, started=None, new_record=False):
    """Record the settings and what was kept, so a results folder explains itself.

    A run from step 1 starts the record. A resume is added to its "invocations" list instead, with
    its own start_step and stop_step: replacing the record would put the resume's defaults where
    the sample size, seed and clone threshold of the run it resumes are. The settings of a step that
    the resume runs again are moved to the top as that step finishes (_record_step_settings).
    started is when the invocation began, for a caller that gets here later than that.
    new_record: start the record with this invocation although it does not begin at step 1.
    """
    params = {
        "species": species_name,
        "outgroup": outgroup_name or None,
        "started": started or datetime.now().isoformat(timespec="seconds"),
        "kept": sorted(args.keep),
        "discarded": sorted(set(KEEP_ITEMS) - args.keep),
        **{k: v for k, v in vars(args).items()
           if k in ("sample_size", "seed", "start_step", "threads", "no_dedup", "clone_threshold", "no_full_core",
                    "gene_counts", "replicates", "each_gene", "outgroup_id", "db",
                    "stop_step", "ani", "papers", "niche", "oversample", "mask_recombination", "shared_tree",
                    "double_precision", "rarefaction_fit",
                    "gmyc", "med", "gene_content", "adaptml", "treecluster", "mptp", "fastbaps", "poppunk", "popcogent",
                    "split_gene_content", "gene_content_measure", "gene_content_linkage")},
        # The settings above do not pin the software, and the tools and the Bakta database are
        # both unpinned, so without these a result cannot be reproduced or even diagnosed later.
        "software": collect_provenance(getattr(args, "db", None), args),
        "bakta_db": _bakta_db_version(getattr(args, "db", None)),
    }
    if params.get("rarefaction_fit", "") is None:
        # Not given: "each", unless step 8 goes on from an interrupted run's replicates that were run with one
        # fit. Step 8 then puts that at the top and into this entry (_record_step_settings).
        params["rarefaction_fit"] = "each"
    path = Path(base_dir) / "run_parameters.json"
    record = params
    if args.start_step > 1 and not new_record:
        try:
            earlier = json.loads(path.read_text())
        except (OSError, ValueError):
            earlier = None  # no record yet, or an unreadable one: this run starts it
        if isinstance(earlier, dict):
            earlier.setdefault("invocations", []).append(params)
            record = earlier
    with open(path, "w") as f:
        json.dump(record, f, indent=2)

def _record_step_settings(base_dir, step, **settled):
    """Once a resume has run a step again, put the settings that step worked from at the top of run_parameters.json.

    The top is the record of what the data in the folder was made with. A resume leaves it alone, which is
    right for the steps it skips (the sample size and seed of step 1, say) and wrong for a step it reruns
    with other settings: after "--start-step 4 --mask-recombination" every result is from the masked
    alignment. Called as each step finishes, so a resume that fails changes nothing for the steps it
    never completed.

    settled: what the step worked from that this invocation's options do not say, by its name in the record.
    Step 8 gives these (see step_done in run_tree_pipeline). The tree mode is step 7's setting, but a start at
    step 8 with neither tree option runs in the mode it finds the folder in, and one given --shared-tree in
    a folder of per-replicate trees runs every replicate again on the full tree: the counts are then that
    run's, whatever step 7 was given. They go to the top, and into this invocation's own entry where the
    option was not given (it says null there, and nothing else in the record would say what was run).
    """
    path = Path(base_dir) / "run_parameters.json"
    try:
        record = json.loads(path.read_text())
        resumes = record.get("invocations")
        # This invocation's own entry: a resume's is the last of the list (write_run_parameters added it),
        # and the invocation that started the record has its settings at the top.
        latest = resumes[-1] if resumes else record
        record.update({name: latest[name] for name in STEP_SETTINGS.get(step, ()) if name in latest})
        record.update(settled)
        # The fit too: one that differs from this entry's was not given, but taken from the folder.
        latest.update({name: value for name, value in settled.items()
                       if latest.get(name) is None or name == "rarefaction_fit"})
    except (OSError, ValueError, LookupError, TypeError, AttributeError):
        return  # no record, or not one this code wrote
    if resumes or settled:  # else the top is this invocation's own already, and nothing was moved
        with open(path, "w") as f:
            json.dump(record, f, indent=2)

def _genomes_step_1_did_not_draw(base_dir, input_dir):
    """True if input/ holds genomes other than the ones step 1 drew (sampled_accessions.json; the outgroup
    aside). They were put there for this run, as the window's Local genome folder mode does, so a start at
    step 2 is then a new run of the folder and not the resume of an earlier one. False without genomes."""
    try:
        drawn = {accession[4:] for accession in
                 json.loads((Path(base_dir) / "sampled_accessions.json").read_text())["accessions"]}
    except (OSError, ValueError, LookupError, TypeError):
        drawn = set()  # step 1 has not run in this folder
    genomes = {fasta.stem[4:] for fasta in find_fasta_files(Path(input_dir)) if fasta.stem != "outgroup"}
    return bool(genomes - drawn)

def _kept_by_an_earlier_run(base_dir, item):
    """True if run_parameters.json lists item among the outputs an earlier invocation in this folder kept.

    --keep holds for one invocation. A resume that goes by its own alone deletes what an earlier run was
    asked to keep. The record's last entry is the invocation that is asking: write_run_parameters added it.
    """
    try:
        record = json.loads((Path(base_dir) / "run_parameters.json").read_text())
        earlier = [record, *record.get("invocations", [])][:-1]
        return any(item in run.get("kept", ()) for run in earlier)
    except (OSError, ValueError, AttributeError, TypeError):  # no record, or not one this code wrote
        return False

def _record_outgroup(base_dir, outgroup_name):
    """Name the outgroup in run_parameters.json, for a run that includes step 2 and so settles which
    genome it is. One chosen by ANI is not yet known when write_run_parameters runs."""
    path = Path(base_dir) / "run_parameters.json"
    record = json.loads(path.read_text())
    # At the top, where steps/interactive_tree.py reads it, and in this run's own entry if it is a resume.
    for entry in (record, *record.get("invocations", [])[-1:]):
        entry["outgroup"] = outgroup_name or None
    with open(path, "w") as f:
        json.dump(record, f, indent=2)

def run_pipeline_for_species(species_name, outgroup_name, args):
    """Run the full pipeline for one species/outgroup pair, timing each step (steps/timing.py).

    Every step prints how long it took as it ends, the species ends with a table of them, and
    step_timings.csv in the species folder keeps them: a resume replaces only the steps it runs again,
    and a step that fails is recorded with the time it had run. A run that ends on an error only saves
    them: its error stays the last line of the log."""
    folder = Path(args.workdir).resolve() / species_name.replace(" ", "_")
    timer = StepTimer(folder / TIMINGS_FILE, quiet=bool(args.setup_only))
    for step in NUMBERED_STEPS[:max(0, min(args.start_step, 11) - 1)]:
        timer.skip(step, status=RESUMED)  # only a placeholder: an earlier run's time for the step is kept
    try:
        _run_pipeline_for_species(species_name, outgroup_name, args, timer)
    except BaseException:
        timer.out = lambda *_: None  # saved to step_timings.csv, not printed after the error
        with contextlib.suppress(Exception):  # the run's own error or exit status is what goes on
            timer.fail()
        raise
    finally:
        try:
            timer.finish(f"Step timings for {species_name}")
        except Exception as exc:  # the timings are a record of the run, never what it ends on
            print(f"Warning: could not report the step timings: {exc}", file=sys.stderr)
    # The groups --split-gene-content took out of this run at step 3, each as a run of its own (and timed
    # as one, in its own folder). Only once this run has ended without an error.
    launch_split_runs(folder, species_name, outgroup_name, args, run_pipeline_for_species)

def _run_pipeline_for_species(species_name, outgroup_name, args, timer):
    # Create a subfolder for this run using the species name (spaces replaced with underscores)
    run_folder = Path(args.workdir).resolve() / species_name.replace(" ", "_")
    run_folder.mkdir(parents=True, exist_ok=True)
    print(f"Base repository directory: {run_folder}")

    base_dir = run_folder
    input_dir, bakta_dir, roary_dir = setup_directories(base_dir)
    pangenome_dir = base_dir / "pangenome"

    if args.setup_only:
        print("Setup complete. Place your .fasta files into the input directory and run the script again without the --setup-only flag.")
        return

    core_alignment_path = None
    outgroup_fasta_path = None
    started = datetime.now().isoformat(timespec="seconds")

    # --split-gene-content: say so now if it can do nothing in this run, and stop now, not at step 3, a run
    # that starts this folder again while an earlier split's runs still hold the folders a new split needs.
    check_split_request(base_dir, args, restarts=args.start_step <= 1 or (
        args.start_step == 2 and _genomes_step_1_did_not_draw(base_dir, input_dir)))

    # --- Step 1: Download ---
    if args.start_step <= 1:
        if not shutil.which("datasets"):
            print("Error: NCBI 'datasets' CLI tool not found. Run `conda activate ecotype` first (see README).", file=sys.stderr)
            sys.exit(1)
        timer.start("1")
        process_species_genome(species_name, oversampled_size(args.sample_size, args.oversample), str(input_dir), args.seed)
    # Once the genomes are here, not before: a rerun that cannot download its sample has exited above and
    # leaves the earlier run's record with the earlier run's results.
    new_record = args.start_step == 2 and _genomes_step_1_did_not_draw(base_dir, input_dir)
    write_run_parameters(base_dir, species_name, outgroup_name, args, started, new_record=new_record)
    # As for run_parameters.json: a run that starts the folder's record again starts its step timings again.
    timer.fresh = args.start_step <= 1 or new_record
    if timer.fresh:
        # And a split by gene content recorded for the earlier run's genomes (gene_content_split.json) is not
        # this run's: left in place it would stop the run at step 3, after the annotation.
        forget_recorded_split(base_dir)
    timer.stop()
    if _stopped_after(1, args.stop_step):
        return

    # --- Outgroup: explicit arg, or measured against the ingroup genomes on disk ---
    selection = None
    if not outgroup_name and not args.no_auto_outgroup:
        if args.start_step > 2:
            # Genomes were annotated in an earlier run; its outgroup.json says whether an outgroup was among them.
            info = base_dir / OUTGROUP_INFO
            if info.exists():
                outgroup_name = json.loads(info.read_text()).get("accession")
            elif _annotated_outgroup(base_dir, args.input_fasta):
                outgroup_name = "outgroup"  # unknown accession; only its presence matters from here on
                print("No outgroup.json, but this folder's data has an 'outgroup' genome; rooting on it.")
        else:
            timer.start("outgroup")
            print(f"\n--- Choosing outgroup for {species_name} by fastANI ---")
            try:
                outgroup_name, og_org, selection = select_outgroup(
                    species_name, find_fasta_files(input_dir), base_dir, args.threads, args.seed)
            except RuntimeError as e:
                print(f"Error: could not choose an outgroup: {e}. "
                      "Pass --outgroup, or --no-auto-outgroup to run without one.", file=sys.stderr)
                sys.exit(1)
            print(f"Chosen outgroup: {og_org} ({outgroup_name}); max ANI to the ingroup "
                  f"{selection['chosen_max_ani']} < ingroup minimum {selection['ingroup_min_ani']}")

    if not outgroup_name and args.start_step <= 2:
        # A record left by an earlier run in this species folder would name a genome this run lacks.
        # Only when this run annotates: a later start reuses the earlier run's genomes, its outgroup among them.
        (base_dir / OUTGROUP_INFO).unlink(missing_ok=True)
    if args.start_step <= 2:
        # Likewise run_parameters.json, which was written before an automatically chosen outgroup was known.
        _record_outgroup(base_dir, outgroup_name)

    # --- Outgroup Download (only needed when it will be annotated in Step 2) ---
    if outgroup_name and args.start_step <= 2:
        timer.start("outgroup")  # goes on with the choice above, when there was one
        print(f"\n--- Downloading outgroup genome: {outgroup_name} ---")
        try:
            outgroup_fasta_path = download_ncbi_fasta(outgroup_name, str(input_dir), info_path=base_dir / OUTGROUP_INFO,
                                                      selection=selection)
        except RuntimeError as e:  # an outgroup given as a species name could not be looked up
            print(f"Error: {e}", file=sys.stderr)
            sys.exit(1)
        if not outgroup_fasta_path:
            print(f"Error: Could not download outgroup genome for {outgroup_name}", file=sys.stderr)
            sys.exit(1)
        print(f"Outgroup genome downloaded to {outgroup_fasta_path}")

    # --- Step 2: Bakta ---
    if args.start_step <= 2:
        timer.start("2")
        if not args.db:
            print("Error: --db (Bakta database path) is required if starting at Step 1 or 2.", file=sys.stderr)
            sys.exit(1)

        fasta_files = find_fasta_files(input_dir)
        if not fasta_files:
            print(f"No FASTA files found in {input_dir}. Please add some '.fasta', '.fa', or '.fna' files or run Step 1.")
            sys.exit(1)

        # Ensure deterministic ordering and cap the number of files Bakta will process
        fasta_files = _outgroup_first(fasta_files)
        max_files = max(MAX_GFF_FILES, oversampled_size(args.sample_size, args.oversample) + 1)
        # The cap is what this run's own step 1 downloads. A local genome folder or a resume was not sized
        # by this invocation's --sample-size, so every genome present is used (as with the trim in step 4).
        if args.start_step <= 1 and len(fasta_files) > max_files:
            print(f"Found {len(fasta_files)} FASTA files; limiting to first {max_files} for Bakta processing.")
            fasta_files = fasta_files[:max_files]

        # Bakta scales poorly past a few threads, so run several genomes at once.
        jobs = args.bakta_jobs or max(1, args.threads // 4)
        threads_per_job = max(1, args.threads // jobs)
        print(f"Found {len(fasta_files)} FASTA files to process ({jobs} parallel Bakta job(s), {threads_per_job} thread(s) each).")
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            results = list(pool.map(lambda f: run_bakta(f, bakta_dir, args.db, threads_per_job), fasta_files))
        failed = [f.name for f, r in zip(fasta_files, results) if r is None]
        if failed:
            print(f"Warning: Bakta failed on {len(failed)}/{len(fasta_files)} genome(s): {', '.join(failed)}",
                  file=sys.stderr)
            outgroup_failed = any(Path(name).stem == "outgroup" for name in failed)
            if outgroup_failed or len(failed) == len(fasta_files):
                # Stop here, before input/ is deleted: with no genome annotated there is nothing for Panaroo,
                # and without its outgroup the run would only fail at step 4, after Panaroo. Any other failed
                # genomes are left out and the run goes on, which the spare genomes of --oversample allow for;
                # how many are too many is not settled, so no share of them stops a run.
                reason = "every genome" if len(failed) == len(fasta_files) else "the outgroup"
                # Not "rerun the same command": step 1 would draw the sample again, NCBI's list changes, and a
                # new draw joins the genomes kept in input/.
                print(f"Error: Bakta failed on {reason}. The genomes and the finished annotations are kept: "
                      "fix the cause and start again at step 2 (the same command with --start-step 2). That "
                      "annotates only the genomes still without an annotation and does not draw the sample again.",
                      file=sys.stderr)
                if reason == "the outgroup":
                    # The genome stays in input/, so every start at step 2 annotates it again and stops here.
                    print("If Bakta cannot annotate this outgroup at all, give another with --outgroup. To go on "
                          f"without one, delete {input_dir / 'outgroup.fna'}, leave out --outgroup and add "
                          "--no-auto-outgroup.", file=sys.stderr)
                sys.exit(1)
        if args.ani:
            timer.start("ani")
            print(f"\n--- FastANI all-vs-all on {len(fasta_files)} genomes ---")
            if run_fastani(fasta_files, base_dir / "fastani.tsv", args.threads):
                print(f"Saved {base_dir / 'fastani.tsv'}")
        # Genome-based delimitation needs the assemblies, which are deleted just below.
        for name, wanted, run in (("PopPUNK", args.poppunk, run_poppunk), ("PopCOGenT", args.popcogent, run_popcogent)):
            if wanted:
                timer.start(name.lower())
                print(f"\n--- {name} on {len(fasta_files)} genomes ---")
                try:
                    run(fasta_files, base_dir / "delimitation", args.threads)
                except Exception as exc:
                    timer.set_status(FAILED)
                    print(f"Warning: {name} failed: {exc}", file=sys.stderr)
        if "genomes" not in args.keep:
            _cleanup(input_dir, "input genomes")
        _record_step_settings(base_dir, 2)
    timer.stop()
    if _stopped_after(2, args.stop_step):
        return

    # --- Step 3: Panaroo ---
    if args.start_step <= 3:
        timer.start("3")
        gff_files = find_gff_files(bakta_dir)
        if not gff_files:
            print(f"No GFF3 files found in {bakta_dir}. Cannot run Panaroo.", file=sys.stderr)
            sys.exit(1)

        # Ensure deterministic ordering and cap the number of GFF files Panaroo will process
        gff_files = _outgroup_first(gff_files)
        max_files = max(MAX_GFF_FILES, oversampled_size(args.sample_size, args.oversample) + 1)
        if args.start_step <= 1 and len(gff_files) > max_files:  # as for Bakta above
            print(f"Found {len(gff_files)} GFF3 files; limiting to first {max_files} for Panaroo processing.")
            gff_files = gff_files[:max_files]
        # A folder that --split-gene-content has split keeps to the genomes of its main group.
        gff_files = recorded_main_group(base_dir, gff_files)

        # Setup error logging for Panaroo
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        error_log = str(roary_dir / f"panaroo_errors_{timestamp}.log")

        run_panaroo(gff_files, roary_dir, args.threads, error_log)
        # Gene-content groups from Panaroo's table (steps/gene_content_split.py). With --split-gene-content
        # the genomes outside the main group leave this run, and the core genes of those that stay are
        # theirs alone only if Panaroo clusters and aligns them again.
        timer.start("3b")
        main_group_gffs = split_by_gene_content(base_dir, roary_dir / "results", gff_files, args, species_name)
        if main_group_gffs:
            timer.start("3c")
            run_panaroo(main_group_gffs, roary_dir, args.threads, error_log)
            # Only checks the main group against its own table and notes the result: it is never split again.
            split_by_gene_content(base_dir, roary_dir / "results", main_group_gffs, args, species_name)
        core_alignment_path = roary_dir / "results" / "core_gene_alignment.aln"
        # What an earlier Panaroo run saved is not this run's: a later --start-step 4 falls back to
        # pangenome/ and would find that run's alignment there, beside this run's gene tables.
        for name in PANGENOME_FILES + CORE_ALIGNMENT_FILES:
            (pangenome_dir / name).unlink(missing_ok=True)
        save_pangenome_outputs(roary_dir / "results", pangenome_dir, args.keep)
        write_core_gene_counts(roary_dir / "results", pangenome_dir)
        # Genomes, gene families and core genes, with a warning for a small core: printed here and saved
        # as pangenome/dataset_counts.json for the interactive page, whatever --keep says.
        record_pangenome_counts(roary_dir / "results", pangenome_dir)
        # Keep annotations when Panaroo finds no core genes, so a rerun needn't redo Bakta.
        if not core_alignment_path.exists():
            print(f"No core gene alignment produced; see {roary_dir / 'results' / 'summary_statistics.txt'}", file=sys.stderr)
        elif "annotations" not in args.keep:
            _cleanup(bakta_dir, "Bakta annotations")
    else:
        # If starting from step 4+, require an input fasta or use a default one if it exists
        if args.input_fasta:
            core_alignment_path = Path(args.input_fasta)
        else:
            # output_roary/ is deleted after a full run; --keep core_alignment saves a copy in pangenome/.
            candidates = [roary_dir / "results" / "core_gene_alignment.aln", pangenome_dir / "core_gene_alignment.aln"]
            core_alignment_path = next((p for p in candidates if p.exists()), None)
    timer.stop()
    if _stopped_after(3, args.stop_step):
        return

    # --- Steps 4-10: Tree Pipeline ---
    if args.start_step <= 10:
        if not core_alignment_path or not core_alignment_path.exists():
            if args.start_step <= 7:
                print(f"\nError: Could not find core gene alignment file. Please provide --input-fasta or run previous steps.")
                sys.exit(1)
            # Steps 8-10 don't read the alignment (deleted after a full run); its name still names the output folders.
            core_alignment_path = core_alignment_path or roary_dir / "results" / "core_gene_alignment.aln"
        # Outgroup ID priority: explicit flag > outgroup genome > typestrain
        if args.outgroup_id:
            resolved_outgroup_id = args.outgroup_id
        elif outgroup_fasta_path or (outgroup_name and args.start_step > 2):
            resolved_outgroup_id = "outgroup"
        else:
            timer.start("typestrain")
            print(f"\n--- Auto-detecting typestrain for {species_name} ---")
            try:
                ts_acc, ts_org = find_typestrain(species_name)
            except RuntimeError as e:
                if args.start_step <= 4:
                    # Not "no type strain": step 4 would put another genome first and the tree be rooted on it.
                    print(f"Error: {e}. Rerun with --start-step 4, or name the root with --outgroup-id.", file=sys.stderr)
                    sys.exit(1)
                # Later steps root on the record step 4 already put first, so the run can go on.
                print(f"Warning: {e}", file=sys.stderr)
                ts_acc, ts_org = None, None
            # Steps 8-10 run without the alignment; by then the tree is already rooted.
            if ts_acc and core_alignment_path.exists() and not _sampled_genome(core_alignment_path, ts_acc):
                # Root priority (README): a reference genome that was not sampled gives way to the largest accession.
                print(f"Typestrain {ts_org} ({ts_acc}) is not among the sampled genomes; "
                      "rooting on the largest accession number instead.")
                ts_acc = None
            elif ts_acc:
                print(f"No external outgroup; using typestrain {ts_org} ({ts_acc}) as tree root.")
            else:
                print("Could not identify typestrain from NCBI.")
            resolved_outgroup_id = ts_acc

        timer.stop()  # the type strain lookup ends here: the checks run_tree_pipeline starts with are not its time
        run_tree_pipeline(
            input_fasta=str(core_alignment_path),
            start_step=max(4, args.start_step),
            outgroup_id=resolved_outgroup_id,
            base_dir=str(base_dir),
            output_tree_name=species_name,
            threads=args.threads,
            dedup=not args.no_dedup,
            clone_threshold=args.clone_threshold,
            keep=args.keep,
            full_core=not args.no_full_core,
            gene_counts=args.gene_counts,
            replicates=args.replicates,
            each_gene=args.each_gene,
            stop_step=args.stop_step,
            mask_recombination=args.mask_recombination,
            shared_tree=args.shared_tree,
            double_precision=args.double_precision,
            gmyc=args.gmyc,
            med=args.med,
            # An alignment passed with --input-fasta is the user's chosen set of genomes, so it is not cut.
            # Trim only when this invocation oversampled in step 1; a resume keeps what the earlier run downloaded.
            sample_size=args.sample_size if args.oversample and args.start_step <= 1 and not args.input_fasta else None,
            seed=args.seed,
            treecluster=args.treecluster,
            mptp=args.mptp,
            fastbaps=args.fastbaps,
            step_done=lambda step, **settled: _record_step_settings(base_dir, step, **settled),
            rarefaction_fit=args.rarefaction_fit,
            timer=timer,
        )
        timer.stop()
        # Steps 4-7 read the alignment, so keep it for a run that stopped before step 8. The run that gets
        # through step 8 deletes it, resumed or not; a re-plot (start step 9 or 10) leaves it as it found it.
        if args.start_step <= 8 <= args.stop_step and "panaroo" not in args.keep:
            if args.start_step > 3 and (roary_dir / "results" / "core_gene_alignment.aln").exists():
                # Step 3, which saves what a run keeps, did not run with this run's --keep. Without its
                # alignment the folder is from a Panaroo run that did not finish, and nothing of it is saved.
                save_pangenome_outputs(roary_dir / "results", pangenome_dir, args.keep)
            if args.start_step > 3 and _kept_by_an_earlier_run(base_dir, "panaroo"):
                # A resume did not make this folder. With the annotations deleted, the alignment in it can
                # only be made again by Bakta and Panaroo, so it is not deleted for want of a repeated --keep.
                print("Kept: Panaroo output (an earlier run of this folder was told to keep it)")
            else:
                _cleanup(roary_dir, "Panaroo output")
        if args.stop_step < 10:  # the add-ons below need the finished ecotype results
            return

        alignment_name = core_alignment_path.name.replace(".fasta", "").replace(".aln", "")  # as run_tree_pipeline names it
        ecosim_dir = base_dir / f"ecosim_output_{alignment_name}"
        # Optional add-ons: the ecotype results are already saved, so a failure only warns.
        if args.ani:
            timer.start("ani_summary")
            print("\n--- ANI within vs. between ecotypes ---")
            ani_tsv = base_dir / "fastani.tsv"
            if not ani_tsv.exists():
                print(f"No {ani_tsv.name}: FastANI runs in step 2, so start at step 1 or 2 with --ani.")
            else:
                try:
                    path = summarize_ani(ani_tsv, ecosim_dir)
                    if path:
                        print(f"Saved {path}")
                except Exception as exc:
                    timer.set_status(FAILED)
                    print(f"Warning: ANI summary failed: {exc}", file=sys.stderr)

        if args.niche:
            timer.start("niche")
            print("\n--- Ecotype x niche association (Claude-labelled BioSample metadata) ---")
            try:
                # The other delimitations this run asked for are tested against the same labels.
                families = {name for name, on in (
                    ("treecluster", args.treecluster is not None), ("mptp", args.mptp), ("fastbaps", args.fastbaps),
                    ("poppunk", args.poppunk), ("popcogent", args.popcogent), ("gmyc", args.gmyc), ("med", args.med)) if on}
                run_niche_analysis(ecosim_dir, species_name,
                                   memberships=find_memberships(base_dir, ecosim_dir, families) if families else None)
            except Exception as exc:
                timer.set_status(FAILED)
                print(f"Warning: niche analysis failed: {exc}", file=sys.stderr)

        if args.adaptml:
            timer.start("adaptml")
            print("\n--- AdaptML habitats and populations (from the --niche labels) ---")
            try:
                # The tree is kept for this (see main); the labels are --niche's genome_metadata.csv.
                tree = base_dir / "rerooted_trees" / f"{species_name}.nwk"
                run_adaptml(tree, ecosim_dir / "genome_metadata.csv", ecosim_dir,
                            outgroup=_outgroup_leaf(tree, resolved_outgroup_id), clone_map=ecosim_dir / "clone_groups.csv",
                            seed=args.seed)
            except Exception as exc:
                timer.set_status(FAILED)
                print(f"Warning: AdaptML failed: {exc}", file=sys.stderr)

        if args.gene_content:
            timer.start("gene_content")
            print("\n--- Gene content x ecotype association and ecotype-specific genes ---")
            try:
                if run_gene_content(ecosim_dir, pangenome_dir / "gene_presence_absence.csv") is None:
                    print("Skipped: needs the kept 'pangenome' output (gene_presence_absence.csv), ecotype_membership.csv "
                          "and at least two ecotypes.")
            except Exception as exc:
                timer.set_status(FAILED)
                print(f"Warning: gene content analysis failed: {exc}", file=sys.stderr)

        if args.papers:
            timer.start("papers")
            print("\n--- Source BioProjects and papers (Claude summaries) ---")
            try:
                run_paper_lookup(ecosim_dir, species_name)
            except Exception as exc:
                timer.set_status(FAILED)
                print(f"Warning: paper lookup failed: {exc}", file=sys.stderr)

        if args.subtree_ecosim:
            timer.start("subtree_ecosim", "EcoSim below well-supported nodes")
            print("\n--- EcoSim below each well-supported node: how good is each as the base of an ecotype tree ---")
            try:
                from steps.subtree_ecosim import run_subtree_ecosim
                run_subtree_ecosim(ecosim_dir, tree_path=base_dir / "rerooted_trees" / f"{species_name}.nwk",
                                   ecosim_jar=ECOSIM_JAR, ecosim_dir=ECOSIM_DIR, memory_gb=6, threads=args.threads,
                                   on_timed=timer.items("EcoSim below nodes"))
            except Exception as exc:
                timer.set_status(FAILED)
                print(f"Warning: EcoSim below the nodes failed: {exc}", file=sys.stderr)

        if "tree_plots" in args.keep:
            timer.start("interactive_tree")
            html_path = write_interactive_tree(ecosim_dir)
            if html_path:
                print(f"Interactive tree saved to {html_path}")
        # Again, now that the optional analyses have added their files (and --subtree-ecosim its repeats of the
        # whole-tree run): a figure whose printed confidence line this changes is drawn again.
        if _has_results(ecosim_dir):
            note_confidence(ecosim_dir, replot=True)

        # Kept until here: the interactive tree reads the tree and ecotypes from the XML.
        if "ecosim_xml" not in args.keep:
            for xml_file in ecosim_dir.glob("*.xml"):
                xml_file.unlink()
            (ecosim_dir / STORE).unlink(missing_ok=True)  # every replicate's ecotypes: EcoSim's raw results too
            print("Removed: EcoSim XML files")

def run_csv_batch(csv_path, args):
    """Run the pipeline for every species/outgroup row in the CSV file."""
    rows = load_species_outgroups_from_csv(csv_path)
    if not rows:
        print(f"No species rows found in CSV file: {csv_path}", file=sys.stderr)
        sys.exit(1)

    print(f"Loaded {len(rows)} species row(s) from {csv_path}")

    succeeded = 0
    failed = 0

    for row_number, species_name, outgroup_name in rows:
        print("\n" + "=" * 80)
        print(f"Row {row_number}: {species_name}")
        print(f"Outgroup: {outgroup_name or '(none specified)'}")
        print("=" * 80)

        try:
            run_pipeline_for_species(species_name, outgroup_name, args)
            succeeded += 1
        except SystemExit as exc:
            failed += 1
            code = exc.code if isinstance(exc.code, int) else 1
            print(f"\nRow {row_number} failed with exit code {code}; continuing to next row.")
        except Exception as exc:
            failed += 1
            print(f"\nRow {row_number} failed: {exc}; continuing to next row.")

    print("\n" + "=" * 80)
    print(f"CSV batch complete. Succeeded: {succeeded}, Failed: {failed}")
    print("=" * 80)
    if failed:
        sys.exit(1)  # scripts and the window read the exit status, not the tally

def _claude_unavailable():
    """Why --niche and --papers could not reach Claude, or None when the Anthropic SDK finds a credential.

    Builds the client the way steps/niche_metadata.py and steps/papers.py do, so whatever the SDK accepts
    counts: ANTHROPIC_API_KEY from the shell or .env, ANTHROPIC_AUTH_TOKEN, or an `ant auth login` profile.
    Nothing is sent, and the credential is never read out or printed.
    """
    try:
        import anthropic  # only needed for these steps
        client = anthropic.Anthropic()
    except ImportError:
        return "the anthropic package is not installed in this Python environment"
    except Exception as exc:  # e.g. ANTHROPIC_PROFILE names a profile that does not exist
        return f"the Anthropic client could not be set up ({type(exc).__name__})"
    if client.api_key or client.auth_token or getattr(client, "credentials", None):
        return None
    return "no Anthropic credential was found (set ANTHROPIC_API_KEY in the shell or in the repository's .env file)"

# Asks R for the fastbaps package by exit status, as steps/gmyc.check_r asks for ape and splits.
HAS_FASTBAPS_R = 'quit(status = !requireNamespace("fastbaps", quietly = TRUE))'

def _r_without_fastbaps():
    """Why the Rscript on PATH cannot run fastbaps, or None when that R has the package. An R without it is
    common: the README's PATH line puts the fastbaps environment behind every other folder, so another R
    that is installed comes first. Started bare, as steps/delimitation.py starts it."""
    try:
        probe = subprocess.run(["Rscript", "-e", HAS_FASTBAPS_R], capture_output=True, timeout=90,
                               stdin=subprocess.DEVNULL)
        answer = "does not have it" if probe.returncode else None
    except subprocess.TimeoutExpired:
        answer = "gave no answer when asked for it"
    except (OSError, subprocess.SubprocessError) as exc:
        answer = f"could not be started ({exc})"
    if answer is None:
        return None
    return (f"--fastbaps needs R with the fastbaps package, and the Rscript on PATH ({shutil.which('Rscript')}) "
            f"{answer}. The README installs it in a conda environment of its own (fastbaps): put that "
            "environment's bin folder before any other R on PATH")

def _delimitation_unavailable(args):
    """Why the other delimitation methods this run asks for could not run, one reason per method; [] when
    they all can. Each is asked the way its own step looks for its tool (steps/delimitation.py, steps/gmyc.py),
    and only when that step is in the run."""
    def in_run(step):
        return args.start_step <= step <= args.stop_step

    wanted = [(flag, program) for flag, on, steps, program in (
        ("--poppunk", args.poppunk, (2,), "poppunk"),
        ("--treecluster", args.treecluster is not None, (6,), "TreeCluster.py"),
        ("--mptp", args.mptp, (6,), "mptp"),
        # After step 6 the clustering itself, in step 8 its rarefaction. That is run on the one tree only, so
        # a run told to give every replicate a tree has nothing for R to do in step 8. (A start at step 8
        # with neither tree option may still find such trees in the folder: step 8 says it then.)
        ("--fastbaps", args.fastbaps, (6,) if args.shared_tree is False else (6, 8), "Rscript"))
        if on and any(in_run(step) for step in steps)]
    problems = [f"{flag} needs {program}, which is not on PATH" for flag, program in wanted if not shutil.which(program)]
    if ("--fastbaps", "Rscript") in wanted and shutil.which("Rscript"):
        # An R that is there may still lack the package, and step 8 would say so only once every replicate
        # has run.
        without_package = _r_without_fastbaps()
        if without_package:
            problems.append(without_package)
    if args.popcogent and in_run(2):
        unset = [name for name in POPCOGENT_VARIABLES if not os.environ.get(name)]
        if unset:
            problems.append(f"--popcogent needs {', '.join(unset)} set (see steps/delimitation.py)")
    if args.gmyc and in_run(8):
        try:
            check_r()
        except RuntimeError as exc:
            problems.append(f"--gmyc needs R with ape and splits: {exc}")
    return problems

def main():
    # Each line goes out as it is printed, also into a file or a pipe (a log, nohup, Modal): an error on
    # stderr then comes after the lines on stdout that it speaks of, as in a terminal.
    with contextlib.suppress(AttributeError, ValueError):
        sys.stdout.reconfigure(line_buffering=True)
    parser = argparse.ArgumentParser(
        description="A complete end-to-end pipeline from downloading genomes to phylogenetic trees and EcoSim."
    )

    parser.add_argument("--csv-file", help="CSV file with Species Name and Outgroup columns to process row by row from row 2 onward.")
    
    # Download Step arguments
    parser.add_argument("--species", help="Species name to download from NCBI (e.g., 'Treponema paraluiscuniculi'). Required if starting at Step 1.")
    parser.add_argument("--sample-size", type=int, default=200,
                        help="Number of random distinct assemblies to download if starting at Step 1 (default: 200). "
                             "Run time and memory grow with this: Bakta linearly, Panaroo, tree building and EcoSim faster than that.")
    parser.add_argument("--oversample", type=int, default=15, metavar="PERCENT",
                        help="Download this many percent extra assemblies, then after collapsing clones in step 4 randomly "
                             "trim to --sample-size distinct genomes (default: 15, so 200 becomes 230; 0 = off; off with --no-dedup)")
    parser.add_argument("--seed", type=int, default=42,
                        help="Random seed (default: 42), for the genome sample and, later in the run, the trim to the "
                             "sample size, the rarefaction's gene subsets and the pick of the species' demarcation")
    
    # Bakta/Panaroo arguments
    parser.add_argument("-d", "--db", help="Path to the Bakta database. Required if starting at Step 2.")
    parser.add_argument("-w", "--workdir", default=".", help="Base directory for the pipeline (default: current directory)")
    parser.add_argument("-t", "--threads", type=int, default=8, help="Total threads for Bakta, Panaroo, tree building and EcoSim (default: 8)")
    parser.add_argument("--bakta-jobs", type=int, default=None, help="Genomes to annotate in parallel (default: threads // 4). Lower it if RAM is tight.")
    
    # Control flow arguments
    parser.add_argument("--start-step", type=int, default=1, choices=range(1, 11),
                        help="Step to start at (1=Download, 2=Bakta, 3=Panaroo, 4=Sort+Dedup, 5=FastTree, 6=Reroot, 7=Rarefaction, 8=EcoSim, 9=Parse, 10=Plot)")
    parser.add_argument("--stop-step", type=int, default=10, choices=range(1, 11),
                        help="Last step to run (default: 10). Stopping at 6 or earlier builds the tree on every "
                             "genome, not just the 300 sequences (the root and a seeded random pick of the others) "
                             "that step 4 keeps for EcoSim (e.g. --sample-size 890 --stop-step 6)")
    parser.add_argument("--no-dedup", action="store_true",
                        help="Keep every genome instead of collapsing clones in step 4")
    parser.add_argument("--clone-threshold", type=float, default=DEFAULT_CLONE_THRESHOLD,
                        help=f"Genomes whose core alignments differ at no more than this fraction of sites are "
                             f"collapsed as clones in step 4 (default: {DEFAULT_CLONE_THRESHOLD:g}; 0 = identical only)")
    parser.add_argument("--mask-recombination", action="store_true",
                        help="In step 4, after collapsing clones, detect recombination with Gubbins and mask it "
                             "(as gaps) in the ingroup before the tree is built. Needs the gubbins conda env "
                             "(environment-gubbins.yml) or run_gubbins.py on PATH")

    # Rarefaction arguments
    parser.add_argument("--gene-counts", type=int, nargs="+", default=list(DEFAULT_GENE_COUNTS), metavar="N",
                        help="Numbers of core genes the rarefaction draws, without replacement "
                             f"(default: {' '.join(map(str, DEFAULT_GENE_COUNTS))}); a number given twice is drawn "
                             "once, and one the species has too few core genes for is left out. The whole core "
                             "genome is one more level. Read by step 7: a start at step 8 runs what step 7 drew")
    parser.add_argument("--replicates", type=int, default=DEFAULT_REPLICATES,
                        help=f"Random gene subsets per gene number (default: {DEFAULT_REPLICATES}), and runs of the "
                             "whole core genome. Step 7 draws the subsets, so a run that starts at step 8 runs those "
                             "and the whole core genome as often, whatever is given here (the number given counts "
                             "there only when step 7 drew no random subsets)")
    parser.add_argument("--rarefaction-fit", choices=FIT_MODES, default=None,
                        help="each: fit every rarefaction replicate anew and demarcate it, as EcoSim would run it, "
                             "without the confidence intervals (default: each). once: fit the largest gene number "
                             "once and rerun only the demarcation for every replicate; the one fit's tolerance is "
                             "kept, so at gene numbers too short for the model to match the tree at that tolerance "
                             "the count is EcoSim's rule by clade size (see the README). Not with "
                             "--per-replicate-trees")
    parser.add_argument("--each-gene", action="store_true",
                        help="At the 1-gene level, run every core gene once instead of --replicates random genes "
                             "(one EcoSim run per core gene: can be thousands). Read by step 7")
    parser.add_argument("--no-full-core", action="store_true",
                        help="Leave the whole core genome out of the rarefaction's levels. The species' demarcation "
                             "is then chosen among the replicates of the largest gene number, and the comparison "
                             "of the replicates with it is skipped. Read by step 7: a start at step 8 runs the levels "
                             "step 7 drew")
    parser.add_argument("--shared-tree", action="store_true", default=None,
                        help="Every rarefaction replicate runs against the step-6 full core-genome tree (the lab's "
                             "Rare.sh protocol). The default for a new step 7; a run resumed at step 8 keeps the "
                             "per-draw trees an earlier run built unless this is given")
    parser.add_argument("--per-replicate-trees", dest="shared_tree", action="store_false", default=None,
                        help="Build one tree per rarefaction replicate (step 7b) instead of reusing the full "
                             "core-genome tree. EcoSim bins sequences on the tree it is given, so with the shared "
                             "tree the replicates differ only in alignment length")

    # Output arguments
    keep_help = "; ".join(f"{name}{' (default)' if default else ''}: {desc}" for name, (default, desc) in KEEP_ITEMS.items())
    parser.add_argument("--keep", action="append", metavar="ITEM[,ITEM]",
                        help=f"Also keep these outputs ('all' for everything). It holds for this run only, so "
                             f"give it again on a resume. Items: {keep_help}")
    parser.add_argument("--discard", action="append", metavar="ITEM[,ITEM]",
                        help="Don't keep these default outputs ('all' for every item). The tables that are always "
                             f"kept ({', '.join(ALWAYS_KEPT)}) stay whatever is discarded, and --keep wins over "
                             "--discard.")
    
    # Tree arguments
    parser.add_argument("--input-fasta", help="Optional: Path to core gene alignment FASTA, with Panaroo's core_alignment_header.embl in the same folder. Needed when starting at Steps 4-7 unless the species folder still has it.")
    parser.add_argument("--outgroup-id", default=None, help="Optional outgroup ID to force rooting (supports GCA/GCF and .fna/.fasta suffixes)")
    parser.add_argument("--double-precision", action=argparse.BooleanOptionalAction, default=True,
                        help="Build trees in double precision (the default). A single-precision tree cannot hold a "
                             "branch shorter than about 0.0005 substitutions per site and writes every shorter one "
                             "at that length, so close relatives look far apart and EcoSim reports too many "
                             "ecotypes. --no-double-precision builds with that floor, as runs before this option "
                             "did; it needs less memory (a double-precision tree took 1.7 times as much in one test)")
    
    parser.add_argument("--setup-only", action="store_true", help="Only create the directory structure and exit")

    # Outgroup genome argument
    parser.add_argument("--outgroup", help="NCBI accession or species name for outgroup genome to download. Auto-detected from genus if omitted.")
    parser.add_argument("--no-auto-outgroup", action="store_true", help="Disable automatic outgroup detection; run without an outgroup unless --outgroup is set.")
    parser.add_argument("--niche", action="store_true",
                        help="After the run, fetch NCBI BioSample metadata, have Claude label host/niche, and test "
                             "ecotype x niche association. Needs ANTHROPIC_API_KEY.")
    parser.add_argument("--ani", action="store_true",
                        help="Run FastANI all-vs-all on the genomes (step 2) and compare ANI within vs. between "
                             "ecotypes (ecotype_ani.csv). Needs fastANI on PATH.")
    parser.add_argument("--gmyc", action="store_true",
                        help="Also delimit with GMYC (R package 'splits') on the full core-genome tree "
                             "(gmyc_membership.csv, gmyc_summary.csv). Needs Rscript with ape and splits.")
    parser.add_argument("--med", action="store_true",
                        help="Also delimit with Minimum Entropy Decomposition on the core alignment "
                             "(med_output_<alignment>/), and in step 8 on the full core-genome tree count its nodes "
                             "on the rarefaction's gene subsets (not with --per-replicate-trees). Needs the sorted "
                             "alignment that step 4 writes (pipeline_temp_<alignment>/, which a run that finishes "
                             "deletes).")
    parser.add_argument("--adaptml", action="store_true",
                        help="After the run, learn habitats and populations with a re-implementation of AdaptML "
                             "(Hunt et al. 2008) from the tree and the --niche labels (adaptml_*.csv). Implies --niche.")
    parser.add_argument("--gene-content", action="store_true",
                        help="After the run, test each accessory gene for association with ecotype and list "
                             "ecotype-specific genes (gene_ecotype_association.csv, ecotype_unique_genes.csv).")
    parser.add_argument("--treecluster", type=float, nargs="*", metavar="THRESHOLD",
                        help="After step 6, also cluster the rerooted tree with TreeCluster (max_clade): clades whose "
                             "tips are at most THRESHOLD substitutions/site apart, one membership file per threshold. "
                             "Without values, the ladder 0.001 0.003 0.01 0.03. Needs TreeCluster.py.")
    parser.add_argument("--mptp", action="store_true",
                        help="After step 6, also delimit with mPTP (multi-rate PTP) on the rerooted tree. Needs mptp.")
    parser.add_argument("--fastbaps", action="store_true",
                        help="After step 6, also cluster the core alignment with fastbaps, and in step 8 count its "
                             "clusters on the rarefaction's gene subsets (not with --per-replicate-trees). Needs R "
                             "with the fastbaps package.")
    parser.add_argument("--poppunk", action="store_true",
                        help="In step 2, also cluster the genomes with PopPUNK (DBSCAN model). Needs poppunk.")
    parser.add_argument("--popcogent", action="store_true",
                        help="In step 2, also find gene-flow units with PopCOGenT. Needs a PopCOGenT checkout: set "
                             "POPCOGENT_DIR, MUGSY_PATH, MUGSY_ENV and INFOMAP_PATH (see steps/delimitation.py).")
    parser.add_argument("--papers", action="store_true",
                        help="After the run, look up each genome's BioProject and linked PubMed papers, and have "
                             "Claude summarise what each study did (genome_sources.csv, papers.csv, and links in the "
                             "interactive tree). Needs ANTHROPIC_API_KEY for the summaries.")
    parser.add_argument("--subtree-ecosim", action="store_true",
                        help="After the run, run EcoSim again on the subtree below each well-supported node (support "
                             ">= 0.9, 10+ tips, the 10 largest, twice each: about 21 more EcoSim runs, each at most as "
                             "long as the full core genome's) and say how good each node is as the base of an ecotype "
                             "analysis (subtree_ecosim_nodes.csv, subtree_ecosim_summary.md). Other settings: "
                             "python -m steps.subtree_ecosim <ecosim output folder> --help.")
    parser.add_argument("--split-gene-content", type=float, nargs="?", const=GENE_CONTENT_THRESHOLD, default=None,
                        metavar="THRESHOLD",
                        help="After Panaroo, take the genomes that share under THRESHOLD (default "
                             f"{GENE_CONTENT_THRESHOLD:g}) of the main group's gene content out of this run: Panaroo "
                             "is run again on the main group alone, and every divergent group of at least 4 genomes "
                             "becomes a run of its own in <Species>__split_N/, from the same annotations, outgroup "
                             "and settings. Without it the groups are only reported (gene_content_groups.csv, "
                             "gene_content_note.txt) and a warning names how many genomes are under the threshold.")
    parser.add_argument("--gene-content-measure", choices=GENE_CONTENT_MEASURES, default="core",
                        help="What 'gene content shared' means for the grouping: core (default) = the share of the "
                             "main group's core genes a genome carries; overlap = shared genes / genes of the smaller "
                             "genome, pairwise; jaccard = shared genes / genes of either, pairwise. The pairwise "
                             "measures count every accessory gene and split ordinary species at 0.90.")
    parser.add_argument("--gene-content-linkage", choices=GENE_CONTENT_LINKAGES, default="average",
                        help="How the genomes are clustered for the gene-content grouping (default: average)")

    args = parser.parse_args()
    if args.split_gene_content is not None and not 0 < args.split_gene_content <= 1:
        parser.error("--split-gene-content takes a share between 0 and 1, for example 0.9")
    try:
        args.keep = resolve_keep(args.keep, args.discard)
    except argparse.ArgumentTypeError as e:
        parser.error(str(e))
    if args.adaptml:
        args.niche = True  # AdaptML's habitat labels are --niche's
        args.keep = args.keep | {"rerooted_tree"}  # step 8 deletes the tree otherwise
    if not 0 <= args.clone_threshold < 1:
        parser.error("--clone-threshold must be at least 0 and below 1")
    if args.stop_step < args.start_step:
        parser.error("--stop-step must not be before --start-step")
    if args.oversample < 0:
        parser.error("--oversample must not be negative")
    if (args.poppunk or args.popcogent) and args.start_step > 2:
        parser.error("--poppunk and --popcogent run in step 2 on the genomes: start at step 1 or 2")
    if (args.treecluster is not None or args.mptp) and not args.start_step <= 6 <= args.stop_step:
        parser.error("--treecluster and --mptp run after step 6: include step 6 in the run")
    if args.fastbaps and not (args.start_step <= 6 <= args.stop_step or args.start_step <= 8 <= args.stop_step):
        parser.error("--fastbaps runs after step 6, and its rarefaction in step 8: include one of them in the run")
    if args.fastbaps and args.shared_tree is False and not args.start_step <= 6 <= args.stop_step:
        # Step 8 is in the run and step 6 is not, so the option would do nothing: fastbaps is counted on the
        # gene subsets only beside EcoSim's rarefaction on the one tree.
        parser.error("--fastbaps runs after step 6, and its rarefaction in step 8 is not run with "
                     "--per-replicate-trees: include step 6 in the run, or leave out one of the two options")
    if args.no_dedup:  # nothing is collapsed, so extra genomes would only be downloaded to be thrown away
        args.oversample = 0
    if args.replicates < 1 or any(n < 1 for n in args.gene_counts):
        parser.error("--replicates and --gene-counts must be positive")
    if args.rarefaction_fit == "once" and args.shared_tree is False:
        parser.error("--rarefaction-fit once reruns the demarcation on one tree with one fit: not with "
                     "--per-replicate-trees, where every replicate has a tree and a fit of its own")
    # Check now rather than after hours of annotation.
    workdir = str(Path(args.workdir).resolve())
    if args.start_step <= 3 <= args.stop_step and any(c.isspace() for c in workdir):
        parser.error(f"the working directory '{workdir}' has a space in its path, and Panaroo (step 3) fails there: "
                     "it runs cd-hit and MAFFT through unquoted shell commands. Choose a --workdir without one")
    if args.mask_recombination and args.start_step <= 4 and not gubbins_command():
        parser.error(f"--mask-recombination needs Gubbins: conda env create -f environment-gubbins.yml "
                     f"(the '{GUBBINS_ENV}' env), or run_gubbins.py on PATH")
    # Bakta exits on every genome when --db is not a folder, and step 2 then deletes the genomes all the same.
    if args.db and args.start_step <= 2 <= args.stop_step and not args.setup_only and not Path(args.db).is_dir():
        parser.error(f"--db '{args.db}' is not a folder. Give the db or db-light folder that `bakta_db download` "
                     "created, for example ~/bakta_db/db-light")
    ecosim_bin = Path(os.path.expanduser(ECOSIM_DIR)) / "bin"  # where step 8 will look: it expands a "~" as well
    if args.start_step <= 8 <= args.stop_step and not args.setup_only and not ecosim_bin.is_dir():
        parser.error(f"EcoSim (step 8) needs its helper programs in '{ecosim_bin}', which does not "
                     "exist. On Linux build them once with `bash tools/build_ecosim_linux.sh`; otherwise set "
                     "ECOSIM_DIR to the folder that holds bin/ (see Configuration in the README)")
    # EcoSim is a Java program, whichever way step 8 runs it. Found at step 8, a missing Java would stop the
    # run after the hours of annotation, and after that step has removed the results of an earlier run.
    if args.start_step <= 8 <= args.stop_step and not args.setup_only and not shutil.which("java"):
        parser.error("EcoSim (step 8) needs Java, which was not found: install a JDK (the ecotype environment's "
                     "openjdk is one) and make sure `java` is on PATH")
    # On the shared tree step 8 runs EcoSim's steps one by one through a small Java program that it compiles
    # against ecosim.jar (steps/ecosim_steps.py), so a Java runtime alone is not enough. A run that starts at
    # step 8 with neither tree option may still find per-replicate trees to go on with: step 8 says it then.
    on_shared_tree = args.shared_tree or (args.shared_tree is None and args.start_step <= 7)
    if (args.start_step <= 8 <= args.stop_step and not args.setup_only and on_shared_tree
            and not shutil.which("javac")):
        parser.error("the rarefaction (step 8) needs the Java compiler, javac, which was not found: it compiles a "
                     "small program against ecosim.jar, so a JDK is needed and not only a Java runtime (the ecotype "
                     "environment's openjdk is one). Install a JDK. (In a run that includes step 7, "
                     "--per-replicate-trees needs no compiler: it is another rarefaction, with a tree built for "
                     "every replicate and without the counts of MED and fastbaps.)")
    # And for the tree: a single-precision FastTree cannot build the one step 5 (or 7b) is asked for. The
    # search passes such a builder over for one that can, so this stops only a machine that has no other.
    builds_trees = args.start_step <= 5 <= args.stop_step or (
        args.shared_tree is False and args.start_step <= 7 <= args.stop_step)
    if args.double_precision and builds_trees and not args.setup_only:
        try:
            tree_builder = find_fasttree_executable(double_precision=True)
        except FileNotFoundError:
            tree_builder = None  # step 5 says so itself
        if tree_builder and double_precision_route(tree_builder) is None:
            parser.error(single_precision_only(tree_builder))
    # Likewise for the steps that call Claude: they run after step 10, and a missing key would only show there.
    if (args.niche or args.papers) and args.stop_step >= 10 and not args.setup_only:
        problem = _claude_unavailable()
        if problem and args.niche:
            parser.error(f"--niche and --adaptml have Claude label the genomes, but {problem}")
        if problem:
            # The BioProject and paper tables need no key, so --papers goes ahead without the summaries.
            print(f"Warning: --papers will write its tables without Claude's summaries: {problem}", file=sys.stderr)
    # And for the other delimitation methods. A missing tool only warns at the step that runs it: after the
    # annotation, and for PopPUNK and PopCOGenT just before the genomes they need are deleted.
    if not args.setup_only:
        problems = _delimitation_unavailable(args)
        if problems:
            parser.error("; ".join(problems) + ". Install what is missing or leave the option out "
                         "(see All options in the README)")
    print("Keeping: " + (", ".join(sorted(args.keep))
                         or f"only the tables that are always kept ({', '.join(ALWAYS_KEPT)})"))

    if args.csv_file:
        run_csv_batch(args.csv_file, args)
        return
    

    if not args.species:
        print("Error: --species is required unless --csv-file is provided.", file=sys.stderr)
        sys.exit(1)

    run_pipeline_for_species(args.species, args.outgroup, args)

if __name__ == "__main__":
    load_dotenv()
    # Both were resolved at import, before .env was read: resolve them again so .env can set them.
    ECOSIM_JAR = _resolve_ecosim_jar()
    ECOSIM_DIR = _resolve_ecosim_dir()
    main()
