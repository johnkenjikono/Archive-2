import filecmp
import os
import shutil
import subprocess
import tempfile
import time
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path


# What EcoSim prints when a helper program in bin/ did not start, or left no output for it to read. It still
# exits 0, and after its demarcation helper it saves a complete result in which every genome is its own
# ecotype. Not the bare word "Error": with working helpers it prints "Error running the omega confidence
# interval program!" and "Error, the precision can not be reduced." whenever it cannot narrow an interval.
HELPER_FAILED = ("is not executable or was not found", "Error reading the output file.")
# EcoSim's log line as its last stage begins. It logs stage by stage, so what follows this line is the demarcation's.
DEMARCATION_STARTED = "Running demarcation..."


def _helper_failures(stdout):
    """What EcoSim printed about a failed helper program (HELPER_FAILED), as (in the demarcation, before it),
    with None where it printed nothing of the kind.

    The stages differ in what a failure costs. Without its demarcation helper EcoSim saves every genome as
    its own ecotype, and nothing in the file says so. A confidence-interval helper that fails only leaves
    that interval out of the file: the ecotypes come from the hill climb, and a failed hill climb saves no
    result at all (see _finished_result). If the stage cannot be told, because this EcoSim words its log
    differently, the line is taken as the demarcation's.
    """
    start = stdout.rfind(DEMARCATION_STARTED)
    before, during = (stdout[:start], stdout[start:]) if start >= 0 else ("", stdout)

    def said(text):
        return next((line for line in HELPER_FAILED if line in text), None)
    return said(during), said(before)


def jar_beside_the_right_helpers(ecosim_jar, ecosim_dir, scratch):
    """The jar to start EcoSim from so that it runs this platform's helper programs.

    EcoSim looks for bin/ beside its jar first and only then in the folder it is started in. The bundled jar
    sits in tools/, beside the Apple-silicon helpers of tools/bin, while the helpers for Linux and for Intel
    Macs are in tools/linux/bin and tools/intel/bin: started there, EcoSim would still take the ones beside
    its jar, which cannot run. So when the jar's own bin/ is not ecosim_dir's, EcoSim is started from a copy
    of the jar in scratch, which has no bin/ beside it. A copy left there by an earlier run is used again
    only if it is this jar byte for byte: another jar under the same name may be older than the copy."""
    jar, wanted = Path(ecosim_jar).resolve(), Path(ecosim_dir).expanduser().resolve() / "bin"
    beside = jar.parent / "bin"
    if not beside.is_dir() or (wanted.is_dir() and beside.samefile(wanted)):
        return str(jar)
    scratch = Path(scratch)
    scratch.mkdir(parents=True, exist_ok=True)
    copy = scratch / jar.name
    if not copy.exists() or not filecmp.cmp(jar, copy, shallow=False):
        shutil.copy2(jar, copy)
    return str(copy)


def _resolve_ecosim_jar(ecosim_jar=None):
    if ecosim_jar:
        return str(Path(ecosim_jar).expanduser().resolve())

    env_jar = os.environ.get("ECOSIM_JAR")
    if env_jar:
        return str(Path(env_jar).expanduser().resolve())

    default_jar = Path(__file__).resolve().parent.parent / "tools" / "ecosim.jar"
    if default_jar.exists():
        return str(default_jar.resolve())

    return None


def _jar_version(jar_path):
    """The Implementation-Version in the jar's manifest, which EcoSim writes into every result it saves
    (the root's version attribute). None if the jar does not state one."""
    try:
        with zipfile.ZipFile(jar_path) as jar:
            manifest = jar.read("META-INF/MANIFEST.MF").decode("utf-8", "replace")
    except (OSError, KeyError, zipfile.BadZipFile):
        return None
    for line in manifest.splitlines():
        if line.startswith("Implementation-Version:"):
            return line.split(":", 1)[1].strip()
    return None


def _finished_result(xml_path, *inputs, version=None):
    """True if xml_path is a complete EcoSim result at least as new as every input it was built from.

    Lets a run that starts at Step 8 (--start-step 8) skip jobs that already finished. Any run that includes
    Step 7 rewrites the rarefaction FASTAs and deletes the old results, so it redoes every EcoSim run.
    Parsing rejects a file cut off mid-write. EcoSim saves a stage only if it ran, so a file without a
    hill-climb result or demarcated ecotypes is from a run in which one failed. The age check stops a result
    being reused after the alignment or tree behind it was regenerated. With version (see _jar_version), a
    result saved by another EcoSim version is not finished either.
    """
    try:
        if xml_path.stat().st_size == 0:
            return False
        root = ET.parse(xml_path).getroot()
        if (root.tag != "ecosim" or root.find("hillclimb/result") is None
                or root.find("demarcation/ecotypes/ecotype") is None):
            return False
        if version is not None and root.get("version") != version:
            return False
        return all(xml_path.stat().st_mtime >= Path(p).stat().st_mtime for p in inputs)
    except (OSError, ET.ParseError):
        return False


def _iter_fasta_files(fasta_dir):
    base = Path(fasta_dir)
    if base.is_file():
        return [base]

    if not base.is_dir():
        raise FileNotFoundError(f"FASTA directory not found: {fasta_dir}")

    files = []
    for pattern in ("*.fasta", "*.fa", "*.fna"):
        files.extend(base.glob(pattern))
    return sorted(files)


def _resolve_tree_path(fasta_path, tree_dir=None, full_tree_path=None):
    if tree_dir:
        tree_root = Path(tree_dir)
        # A missing tree_dir is not fatal: fall through to full_tree_path below.
        stem = fasta_path.stem
        candidates = [
            tree_root / f"{stem}_tree.nwk",
            tree_root / f"{stem}.nwk",
            tree_root / f"{stem}_tree.newick",
            tree_root / f"{stem}.newick",
        ]
        for candidate in candidates:
            if candidate.is_file():
                return candidate.resolve()

    if full_tree_path:
        tree_path = Path(full_tree_path)
        if not tree_path.exists():
            raise FileNotFoundError(f"Tree file not found: {full_tree_path}")
        return tree_path.resolve()

    raise FileNotFoundError(
        f"No tree found for {fasta_path.name}. Provide --tree-dir or --full-tree-path."
    )


def run_ecosim_batch(
    fasta_dir,
    tree_dir=None,
    output_dir="ecosim_results",
    ecosim_jar=None,
    ecosim_dir=None,
    memory_gb=12,
    full_tree_path=None,
    threads=None,
    on_timed=None,
):
    """Run EcoSim.jar on a batch of FASTA files.

    Parameters
    ----------
    fasta_dir : str or Path
        Directory containing FASTA files, or a single FASTA file.
    tree_dir : str or Path, optional
        Directory containing per-FASTA tree files.
    output_dir : str or Path
        Directory where XML results are written.
    ecosim_jar : str, optional
        Path to ecosim.jar. Falls back to ECOSIM_JAR or a local ecosim.jar.
    ecosim_dir : str, optional
        Working directory for the EcoSim process.
    memory_gb : int
        Java heap size in gigabytes.
    full_tree_path : str or Path, optional
        Tree file to reuse for every FASTA if no per-file tree exists.
    threads : int, optional
        EcoSim worker threads (EcoSim defaults to all CPUs).
    on_timed : callable, optional
        Called as on_timed(fasta_name, seconds) for each EcoSim run this call starts, finished or failed
        (not for a result reused from an earlier run); steps/timing.py sums these per gene count.

    Returns (succeeded, failed): the number of FASTA files with a result (new or reused) and without one.
    """

    if not shutil.which("java"):
        raise FileNotFoundError(
            "Java not found. Install a JRE/JDK and make sure `java` is on PATH."
        )

    ecosim_jar = _resolve_ecosim_jar(ecosim_jar)
    if not ecosim_jar or not Path(ecosim_jar).exists():
        raise FileNotFoundError(
            "EcoSim jar not found. Set ECOSIM_JAR or pass ecosim_jar=/path/to/ecosim.jar"
        )
    jar_version = _jar_version(ecosim_jar)

    output_path = Path(output_dir).expanduser().resolve()
    output_path.mkdir(parents=True, exist_ok=True)

    fasta_files = _iter_fasta_files(fasta_dir)
    if not fasta_files:
        raise FileNotFoundError(f"No FASTA files found in {fasta_dir}")

    if tree_dir is None and full_tree_path is None:
        raise ValueError("Either tree_dir or full_tree_path must be provided.")

    print(f"📁 Found {len(fasta_files)} FASTA file(s) in {Path(fasta_dir)}")
    print(f"☕ Using EcoSim jar: {ecosim_jar}")
    jar_copies = None
    if ecosim_dir is not None:
        ecosim_dir = str(Path(ecosim_dir).expanduser().resolve())
        # EcoSim takes the helper programs beside its jar before those of the folder it is started in.
        jar_copies = tempfile.TemporaryDirectory(prefix="ecosim_jar_")
        ecosim_jar = jar_beside_the_right_helpers(ecosim_jar, ecosim_dir, jar_copies.name)

    succeeded = 0
    failed = 0
    skipped = 0

    if ecosim_dir:
        print(f"📂 Working directory: {ecosim_dir}")

    for fasta_file in fasta_files:
        fasta_path = fasta_file.resolve()
        try:
            tree_path = _resolve_tree_path(
                fasta_path,
                tree_dir=tree_dir,
                full_tree_path=full_tree_path,
            )
        except FileNotFoundError as e:
            print(f"⚠️  {e}")
            failed += 1
            continue

        xml_output = output_path / f"{fasta_path.stem}_results.xml"

        if _finished_result(xml_output, fasta_path, tree_path, version=jar_version):
            print(f"⏭️  Skipping {fasta_path.name}: finished result already at {xml_output.name}")
            succeeded += 1
            skipped += 1
            continue
        if xml_output.exists():
            xml_output.unlink()  # incomplete or stale: never leave it behind for Step 9 to parse

        print(f"🌱 Running EcoSim for {fasta_path.name}...")
        cmd = [
            "java",
            f"-Xmx{memory_gb}G",
            "-jar",
            ecosim_jar,
            f"-s={fasta_path}",
            f"-p={tree_path}",
            f"-o={xml_output}",
            "-r",
            "-n",
        ]
        if threads:
            # EcoSim exits 1 if -t exceeds the CPU count.
            cmd.append(f"-t={min(threads, os.cpu_count() or threads)}")
        began = time.perf_counter()

        try:
            result = subprocess.run(
                cmd,
                check=True,
                capture_output=True,
                text=True,
                cwd=ecosim_dir,
            )

            if result.stdout.strip():
                print(result.stdout.strip())
            # EcoSim exits 0 on most of its own failures (a helper in bin/ that cannot start, a FASTA it
            # rejects, an exception in its worker thread), so only a complete result file counts. Its age
            # is not compared with the inputs here: an earlier file was removed above, so this run wrote it.
            # A complete file does not count either when EcoSim said that its demarcation helper failed. A
            # confidence-interval helper that failed costs the result that interval and nothing else, so the
            # result is kept: failing it would stop step 8 on a run that fails the same way every time.
            in_demarcation, before_it = _helper_failures(result.stdout)
            if _finished_result(xml_output) and not in_demarcation:
                print(f"✅ EcoSim output saved: {xml_output}")
                if before_it:
                    print(f'⚠️  {fasta_path.name}: a helper program failed before the demarcation (EcoSim printed '
                          f'"{before_it}"), so this result lacks a confidence interval. Its ecotypes are not affected.')
                succeeded += 1
            else:
                failed += 1
                xml_output.unlink(missing_ok=True)  # as above: nothing incomplete or wrong for Step 9 to parse
                helper_said = in_demarcation or before_it
                reason = (f'a helper program in bin/ failed (EcoSim printed "{helper_said}")' if helper_said
                          else "exited without a complete result")
                print(f"❌ EcoSim error for {fasta_path.name}: {reason}. {(result.stderr or '').strip()[-500:]}")
        except subprocess.CalledProcessError as e:
            failed += 1
            xml_output.unlink(missing_ok=True)  # as above: a run that was cut off may have left part of one
            stderr = (e.stderr or "").strip()
            stdout = (e.stdout or "").strip()
            if stdout:
                print(stdout)
            if stderr:
                print(f"❌ EcoSim error for {fasta_path.name}: {stderr[:500]}")
            else:
                print(f"❌ EcoSim error for {fasta_path.name}: {e}")
        if on_timed:
            on_timed(fasta_path.name, time.perf_counter() - began)

    if jar_copies:
        jar_copies.cleanup()
    print("\n" + "=" * 50)
    print("EcoSim analysis complete!")
    print(f"  ✅ Succeeded: {succeeded} ({skipped} reused from an earlier run)")
    print(f"  ❌ Failed: {failed}")
    print(f"  📊 Output directory: {output_path}")
    print("=" * 50)
    return succeeded, failed


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(
        description="Run EcoSim.jar on a batch of FASTA files"
    )
    parser.add_argument("fasta_dir", help="Directory containing FASTA files")
    parser.add_argument(
        "--tree-dir",
        default=None,
        help="Directory containing per-FASTA tree files (optional)",
    )
    parser.add_argument(
        "--full-tree-path",
        default=None,
        help="Single tree file to use for every FASTA if no per-file tree exists",
    )
    parser.add_argument(
        "--output-dir",
        default="ecosim_results",
        help="Directory to write EcoSim XML results (default: ecosim_results)",
    )
    parser.add_argument(
        "--ecosim-jar",
        default=None,
        help="Path to ecosim.jar (defaults to ECOSIM_JAR or ./ecosim.jar)",
    )
    parser.add_argument(
        "--ecosim-dir",
        default=None,
        help="Working directory for EcoSim (optional)",
    )
    parser.add_argument(
        "--memory-gb",
        type=int,
        default=12,
        help="Java heap size in gigabytes (default: 12)",
    )

    args = parser.parse_args()

    run_ecosim_batch(
        fasta_dir=args.fasta_dir,
        tree_dir=args.tree_dir,
        output_dir=args.output_dir,
        ecosim_jar=args.ecosim_jar,
        ecosim_dir=args.ecosim_dir,
        memory_gb=args.memory_gb,
        full_tree_path=args.full_tree_path,
    )
