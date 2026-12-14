import os
import re
import subprocess
import shutil
import tempfile
import time
from Bio.SeqIO.FastaIO import SimpleFastaParser
from datetime import datetime

def validate_sequences(fasta_path):
    """
    Validate that all sequences are aligned (same length).
    Returns: (num_seqs, seq_length) or (None, None) if invalid
    """
    try:
        # Stream lengths only; don't hold the whole alignment in memory.
        with open(fasta_path) as handle:
            lengths = [len(seq) for _, seq in SimpleFastaParser(handle)]
        if not lengths:
            print(f"  ⚠️  No sequences found in {os.path.basename(fasta_path)}")
            return None, None

        # Check that all sequences have same length
        distinct = set(lengths)
        if len(distinct) > 1:
            print(f"  ⚠️  ERROR: Sequences are not aligned!")
            print(f"     Found {len(distinct)} different lengths: {sorted(distinct)}")
            return None, None

        return len(lengths), lengths[0]
    except Exception as e:
        print(f"  ⚠️  ERROR reading FASTA: {e}")
        return None, None

def write_error_log(error_file, error_message):
    """Write error message to a log file with timestamp."""
    with open(error_file, "a") as f:
        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        f.write(f"[{timestamp}] {error_message}\n")

_TOOLS = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools"))
# Where a tree builder may be when none is on PATH.
KNOWN_LOCATIONS = ["/usr/local/bin/veryfasttree", "/usr/local/bin/fasttree", "/opt/local/bin/veryfasttree"]
_HELP = {}


def bundled_builders():
    """The tree builders that sit beside EcoSim's helper programs: in ECOSIM_DIR if that is set, then in
    tools/linux and tools/intel (built there by tools/build_ecosim_linux.sh: EcoSim's own FastTree, which is
    compiled in double precision) and in tools (the Apple Silicon build, which is a VeryFastTree)."""
    folders = [os.path.join(_TOOLS, "linux"), os.path.join(_TOOLS, "intel"), _TOOLS]
    if os.environ.get("ECOSIM_DIR"):
        folders.insert(0, os.path.expanduser(os.environ["ECOSIM_DIR"]))
    return [os.path.join(folder, "bin", "fasttree") for folder in folders]


def _help_text(fasttree_exe):
    """What the program prints when asked for its help, whose first line names it; "" if it cannot be run."""
    if fasttree_exe not in _HELP:
        try:
            asked = subprocess.run([fasttree_exe, "-help"], capture_output=True, text=True, timeout=60,
                                   stdin=subprocess.DEVNULL)
        except (OSError, subprocess.SubprocessError):
            return ""
        text = (asked.stdout or "") + (asked.stderr or "")
        if not text:
            return ""
        _HELP[fasttree_exe] = text  # only an answer is remembered: a program may be installed later
    return _HELP[fasttree_exe]


def is_veryfasttree(fasttree_exe):
    """True for VeryFastTree, by what the program says it is. Its file name does not tell: the builder in
    tools/bin is a VeryFastTree called fasttree. The name decides only for a program that cannot be asked."""
    text = _help_text(fasttree_exe)
    return "veryfasttree" in (text or os.path.basename(fasttree_exe)).lower()


def tree_builders():
    """Every tree builder on this machine that runs, the preferred one first: on PATH, in the common install
    locations, then the ones that ship with the pipeline (a build for another platform does not run)."""
    found = [shutil.which(name) for name in ("veryfasttree", "VeryFastTree", "fasttree", "FastTree", "FastTreeMP")]
    found += [path for path in KNOWN_LOCATIONS + bundled_builders() if os.path.exists(path)]
    builders = []
    for path in found:
        # samefile: on a file system that ignores case, fasttree and FastTree are one program found twice.
        if path and not any(os.path.samefile(path, known) for known in builders) and _help_text(path):
            builders.append(path)
    return builders


def find_fasttree_executable(double_precision=None):
    """Find VeryFastTree/FastTree on PATH, in common install locations or beside EcoSim's helper programs.

    double_precision=True: the first one that can build in double precision, so a single-precision FastTree
    on PATH does not stand in the way of a VeryFastTree, or of EcoSim's own FastTree, further down. When none
    can, the first one found is returned, for the caller to refuse (double_precision_route).
    """
    builders = tree_builders()
    if not builders:
        raise FileNotFoundError(
            "VeryFastTree not found. Run `conda activate ecotype` (see README)."
        )
    if double_precision:
        for path in builders:
            if double_precision_route(path):
                return path
    return builders[0]

# FastTree and VeryFastTree write branch lengths with nine decimals in double precision and with five in
# single (FP_FORMAT in FastTree's source), so a tree they wrote says which it was built in.
_BRANCH_LENGTH = re.compile(r":\d*\.(\d+)")


def tree_precision(tree_path):
    """'double' or 'single' for a tree file as FastTree or VeryFastTree wrote it: every branch length with nine
    decimals, or every one with five. None for any other file (missing, or not written by either program, such
    as the rooted tree, to which step 6 gives its own decimals).

    A single-precision build cannot hold a branch shorter than about 0.0005 substitutions per site and writes
    every shorter one at that floor (MLMinBranchLength in FastTree's source), so genomes that differ at a
    handful of sites come out as far apart as genomes that differ at a thousand. EcoSim reads its clusters
    off those lengths.
    """
    try:
        with open(tree_path) as handle:
            decimals = {len(digits) for digits in _BRANCH_LENGTH.findall(handle.read())}
    except OSError:
        return None
    return {frozenset({9}): "double", frozenset({5}): "single"}.get(frozenset(decimals))


def double_precision_route(fasttree_exe):
    """How this tree builder gets to double precision: 'flag' for VeryFastTree, which takes -double-precision;
    'always' for a FastTree compiled with -DUSE_DOUBLE, such as EcoSim's own (tools/build_ecosim_linux.sh);
    None for a single-precision FastTree, which has no way to."""
    if is_veryfasttree(fasttree_exe):
        return "flag"
    # FastTree names its build in the first line of its help: "FastTree 2.1.11 Double precision".
    return "always" if "Double precision" in _help_text(fasttree_exe) else None


def single_precision_only(fasttree_exe):
    """What to tell someone who asked for a double-precision tree from a builder that cannot make one."""
    return (f"the only tree builder found, {fasttree_exe}, is a single-precision FastTree, which writes every "
            "branch shorter than about 0.0005 substitutions per site at that length. Install VeryFastTree (it is "
            "in the ecotype conda environment; on Linux, `bash tools/build_ecosim_linux.sh` also builds EcoSim's "
            "double-precision FastTree), or pass --no-double-precision to build the tree with that floor")


def make_trees_batch(final_folder="tree_rdy_fastas", tree_folder="trees_final", 
                     stable_mode=True, fasttree_exe=None, max_retries=1,
                     max_sequences_per_run=300, error_log=None, threads=None, support=False,
                     double_precision=True, on_timed=None):
    """
    Build phylogenetic trees using FastTree.
    
    Args:
        final_folder: Input FASTA directory
        tree_folder: Output tree directory
        stable_mode: If True, use conservative flags for stability. If False, use -fastest.
        fasttree_exe: Path to FastTree executable (auto-detect if None)
        max_retries: Number of attempts per file (FastTree is deterministic, so retries rarely help)
        max_sequences_per_run: Max sequences per FASTA file (uses first X sequences, None = no limit)
        error_log: Path to error log file (auto-generated if None)
        threads: Threads for tree building (default: all CPUs)
        support: Compute SH-like local support values (only the full core tree needs them)
        double_precision: Build in double precision (the default), so that branches shorter than the
            single-precision floor of about 0.0005 keep their lengths. Raises RuntimeError when the builder
            is a single-precision FastTree. False builds with the floor, as the pipeline did before.
        on_timed: called as on_timed(file, seconds) for each tree this call builds or fails to build
            (not for one it finds already built); steps/timing.py sums these per gene count.
    """
    os.makedirs(tree_folder, exist_ok=True)

    if error_log is None:
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        error_log = os.path.join(tree_folder, f"tree_building_errors_{timestamp}.log")

    try:
        # Clear error log at start of run
        open(error_log, "w").close()
    except Exception as e:
        print(f"Warning: Could not initialize error log at {error_log}: {e}")

    try:
        if fasttree_exe is None:
            fasttree_exe = find_fasttree_executable(double_precision=double_precision)
            first = tree_builders()[0]
            if first != fasttree_exe:
                print(f"Passing over {first}: it is a single-precision FastTree")
        print(f"Using tree builder: {fasttree_exe}")
    except Exception as e:
        error_msg = f"FATAL: Could not find FastTree executable: {e}"
        print(f"  ❌ {error_msg}")
        write_error_log(error_log, error_msg)
        raise

    # EcoSim only needs topology + branch lengths; support is computed only when asked for
    # (the full core tree, for ecotype support).
    if stable_mode:
        # Conservative flags: better for stability with diverse sequences
        base_flags = ["-nt", "-gtr", "-gamma", "-nosupport"]
        print("Running in STABLE mode (recommended for large/diverse datasets)")
    else:
        # Faster but less stable flags
        base_flags = ["-nt", "-fastest", "-gtr", "-nosupport"]
        print("Running in FAST mode (less stable)")

    threads = threads or os.cpu_count() or 1
    # VeryFastTree defaults to 1 thread; OpenMP FastTree builds read OMP_NUM_THREADS.
    if support:
        base_flags.remove("-nosupport")
    if is_veryfasttree(fasttree_exe):
        base_flags += ["-threads", str(threads)]
    route = double_precision_route(fasttree_exe)
    if double_precision and route is None:
        error_msg = f"FATAL: {single_precision_only(fasttree_exe)}"
        print(f"  ❌ {error_msg}")
        write_error_log(error_log, error_msg)
        raise RuntimeError(single_precision_only(fasttree_exe))
    if double_precision and route == "flag":
        base_flags.append("-double-precision")
    if double_precision or route == "always":
        print("Branch lengths: double precision"
              + ("" if double_precision else " (this FastTree build has no single-precision mode)"))
    else:
        print("Branch lengths: single precision. Every branch shorter than about 0.0005 substitutions per site "
              "is written at that length, which inflates EcoSim's ecotype count")
    run_env = {**os.environ, "OMP_NUM_THREADS": str(threads)}
    print(f"Using {threads} thread(s)")

    if max_sequences_per_run is not None:
        print(f"Sequence cap per FASTA: {max_sequences_per_run}")

    failed_files = []
    succeeded_files = []
    skipped_files = []
    truncated_files = []
    processed_sequences = 0

    for file in sorted(os.listdir(final_folder)):
        if not file.endswith(".fasta"):
            continue

        input_path = os.path.join(final_folder, file)
        output_path = os.path.join(tree_folder, file.replace(".fasta", "_tree.nwk"))

        # Skip only if output exists and is non-empty
        if os.path.exists(output_path):
            if os.path.getsize(output_path) > 0:
                print(f"✓ Skipping {file} (already built)")
                skipped_files.append(file)
                continue
            print(f"⚠️  Found empty tree file for {file}; rebuilding...")
            os.remove(output_path)

        # Validate input
        num_seqs, seq_len = validate_sequences(input_path)
        if num_seqs is None:
            error_msg = f"SKIP: Validation failed for {file}"
            write_error_log(error_log, error_msg)
            skipped_files.append(file)
            continue

        run_input_path = input_path
        run_num_seqs = num_seqs
        temp_subset_path = None

        if max_sequences_per_run is not None and num_seqs > max_sequences_per_run:
            # Build on the first X sequences when FASTA is larger than requested cap.
            run_num_seqs = max_sequences_per_run
            fd, temp_subset_path = tempfile.mkstemp(suffix=".fasta", prefix="tree_subset_")
            os.close(fd)

            with open(input_path) as src, open(temp_subset_path, "w") as dst:
                for i, (title, seq) in enumerate(SimpleFastaParser(src)):
                    if i >= max_sequences_per_run:
                        break
                    dst.write(f">{title}\n{seq}\n")
            run_input_path = temp_subset_path
            truncated_files.append((file, num_seqs, run_num_seqs))
            print(
                f"✂️  {file}: using first {run_num_seqs} of {num_seqs} sequences "
                f"(cap={max_sequences_per_run})"
            )

        print(f"Building tree for {file} ({run_num_seqs} sequences, length={seq_len})...")

        cmd = [fasttree_exe] + base_flags + [run_input_path]
        began = time.perf_counter()

        # Retry mechanism for crashes
        for attempt in range(1, max_retries + 1):
            try:
                with open(output_path, "w") as f:
                    result = subprocess.run(
                        cmd,
                        stdout=f,
                        stderr=subprocess.PIPE,
                        text=True,
                        env=run_env,
                    )

                if result.returncode == 0:
                    print(f"  ✅ Tree written to {output_path}")
                    succeeded_files.append(file)
                    processed_sequences += run_num_seqs
                    break
                else:
                    error_msg = (
                        f"FastTree failed for {file} "
                        f"(Attempt {attempt}/{max_retries}, Exit code: {result.returncode})"
                    )
                    if result.stderr:
                        error_msg += f" | stderr: {result.stderr[:300]}"
                    if result.returncode < 0 and double_precision:
                        # A build the system kills (signal 9) is what running out of memory looks like.
                        error_msg += (f" | the tree builder was killed (signal {-result.returncode}). If it ran out "
                                      "of memory: a double-precision tree needs more of it than a single-precision "
                                      "one (1.7 times as much in one test). Use a machine with more memory, or "
                                      "pass --no-double-precision and read the ecotype count with the "
                                      "single-precision floor in mind")
                    print(f"  ❌ {error_msg}")
                    write_error_log(error_log, error_msg)
                    if os.path.exists(output_path):
                        os.remove(output_path)

                    if attempt == max_retries:
                        failed_files.append(f"{file} (all retries exhausted)")

            except Exception as e:
                error_msg = f"Exception for {file} (Attempt {attempt}/{max_retries}): {str(e)}"
                print(f"  ⚠️  {error_msg}")
                write_error_log(error_log, error_msg)
                if os.path.exists(output_path):
                    os.remove(output_path)
                if attempt == max_retries:
                    failed_files.append(f"{file} ({str(e)})")

        if on_timed:
            on_timed(file, time.perf_counter() - began)
        if temp_subset_path and os.path.exists(temp_subset_path):
            os.remove(temp_subset_path)

    # Summary
    print("\n" + "="*50)
    print("Tree building complete!")
    print(f"  ✅ Succeeded: {len(succeeded_files)}")
    print(f"  🧬 Sequences processed: {processed_sequences}")
    print(f"  ⏭️  Skipped: {len(skipped_files)} (already built)")
    if truncated_files:
        print(f"  ✂️  Truncated by sequence cap: {len(truncated_files)}")
        for name, original_n, used_n in truncated_files:
            print(f"     - {name}: used first {used_n}/{original_n}")
    if failed_files:
        print(f"  ❌ Failed: {len(failed_files)}")
        for f in failed_files:
            print(f"     - {f}")
    print("="*50)

    # Write summary to error log
    if failed_files or skipped_files:
        summary = "\n=== FINAL SUMMARY ===\n"
        summary += f"Succeeded: {len(succeeded_files)}\n"
        summary += f"Failed: {len(failed_files)}\n"
        if failed_files:
            summary += "Failed files:\n"
            for f in failed_files:
                summary += f"  - {f}\n"
        if skipped_files:
            summary += f"Skipped: {len(skipped_files)}\n"
        write_error_log(error_log, summary)
        print(f"Error log written to: {error_log}")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Build phylogenetic trees with VeryFastTree/FastTree")
    parser.add_argument("--fast", action="store_true", help="Use faster but less stable mode")
    parser.add_argument("--no-double-precision", dest="double_precision", action="store_false",
                        help="Build in single precision, which writes every branch shorter than about 0.0005 "
                             "substitutions per site at that length (the default is double precision)")
    parser.add_argument(
        "--max-sequences",
        type=int,
        default=None,
        help="Maximum sequences to use per FASTA file (takes first X sequences)",
    )
    args = parser.parse_args()

    if args.max_sequences is not None and args.max_sequences <= 0:
        raise ValueError("--max-sequences must be greater than 0")

    make_trees_batch(stable_mode=not args.fast, max_sequences_per_run=args.max_sequences,
                     double_precision=args.double_precision)
