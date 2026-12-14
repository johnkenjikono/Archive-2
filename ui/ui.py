from __future__ import annotations

import os
import json
import queue
import re
import shutil
import signal
import subprocess
import sys
import threading
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))  # run as `python ui/ui.py`: make `steps` importable
from steps.outputs import DEFAULT_KEEP, KEEP_ITEMS  # noqa: E402

FASTA_SUFFIXES = (".fna", ".fasta", ".fa")

# Index = pipeline step number (pipeline.py --start-step).
STEP_NAMES = (
    None,
    "Download genomes",
    "Annotate (Bakta)",
    "Core genes (Panaroo)",
    "Place outgroup + collapse clones",
    "Build tree",
    "Reroot tree",
    "Rarefaction gene subsets",
    "EcoSim",
    "Count ecotypes",
    "Plot ecotypes",
)
LAST_STEP = len(STEP_NAMES) - 1


def step_label(n: int) -> str:
    return f"{n} · {STEP_NAMES[n]}"


def parse_step_label(label: str) -> int:
    return int(label.split()[0])


def step_from_line(line: str) -> int | None:
    """Which step a pipeline.py log line announces, if any."""
    # ponytail: matches pipeline.py's print() headers; update both together.
    if "--- Downloading genomes for" in line:
        return 1
    if "Running Bakta on" in line or "FASTA files to process" in line:
        return 2
    if "Running Panaroo on" in line:
        return 3
    m = re.match(r"--- (\d+)b?\. ", line.strip())
    return int(m.group(1)) if m else None


def line_kind(line: str) -> str | None:
    """Log highlight tag for a line: 'step', 'error', 'warn' or None."""
    if step_from_line(line):
        return "step"
    lower = line.lower()
    if "error" in lower or "failed" in lower or "❌" in line or "traceback" in lower:
        return "error"
    if "warning" in lower:
        return "warn"
    return None


def format_elapsed(seconds: float) -> str:
    s = int(seconds)
    return f"{s // 3600}:{s % 3600 // 60:02d}:{s % 60:02d}"


# The line pipeline.py prints as each step ends (steps/timing.py timing_line): change both together.
#   ⏱  Step 5 (Build full core tree) took 12m 04s
#   ⏱  Step 8 (EcoSim) failed after 1h 02m 03s
#   ⏱  Step 8/g20 (EcoSim, 20 genes) took 10m 00s [20 runs, mean 30s]
_TIMING_LINE = re.compile(r"^⏱\s+Step (\S+) \((.*)\) (took|failed after) (.+?)(?: \[(\d+) runs?, mean (.+)\])?$")
_DURATION = re.compile(r"^(?:(\d+)h )?(?:(\d+)m )?(\d+(?:\.\d+)?)s$")
_BATCH_ROW = re.compile(r"^Row \d+: (.+)$")


@dataclass(frozen=True)
class StepTiming:
    """One finished step, as its timing line in the log gives it."""
    step: str            # "5", "4b", "niche"; "8/g20" for a gene count within step 8
    label: str
    seconds: float
    failed: bool = False
    runs: int | None = None           # only for a gene count within a step
    mean_seconds: float | None = None

    @property
    def is_detail(self) -> bool:
        return "/" in self.step


def parse_duration(text: str) -> float | None:
    """Seconds in a duration as the pipeline prints it: 3.2s, 42s, 12m 04s, 1h 02m 03s."""
    m = _DURATION.match(text.strip())
    if not m:
        return None
    return int(m.group(1) or 0) * 3600 + int(m.group(2) or 0) * 60 + float(m.group(3))


def format_duration(seconds: float) -> str:
    """The same form back, for the step that is still running."""
    s = int(seconds)
    if s < 60:
        return f"{s}s"
    if s < 3600:
        return f"{s // 60}m {s % 60:02d}s"
    return f"{s // 3600}h {s % 3600 // 60:02d}m {s % 60:02d}s"


def parse_timing_line(line: str) -> StepTiming | None:
    """The step a log line reports the time of, or None for any other line."""
    m = _TIMING_LINE.match(line.strip())
    if not m:
        return None
    seconds = parse_duration(m.group(4))
    if seconds is None:
        return None
    return StepTiming(step=m.group(1), label=m.group(2), seconds=seconds, failed=m.group(3) != "took",
                      runs=int(m.group(5)) if m.group(5) else None,
                      mean_seconds=parse_duration(m.group(6)) if m.group(6) else None)


def timing_entry(line: str) -> str | None:
    """What a log line adds to the window's list of step times, if anything: a finished step with its
    duration, a gene count within it (indented), or the species a CSV batch has moved on to."""
    if parse_timing_line(line) is None:
        row = _BATCH_ROW.match(line.strip())
        return f"— {row.group(1)} —" if row else None
    step, label, verb, duration, runs, mean = _TIMING_LINE.match(line.strip()).groups()
    if "/" in step:
        return f"      {label}: {duration}" + (f" ({runs} run{'' if runs == '1' else 's'}, mean {mean})" if runs else "")
    return f"{step} · {label}: {duration}" + ("" if verb == "took" else "  (failed)")


def progress_status(step_text: str, done: int, total: int, step_seconds: float, elapsed_seconds: float) -> str:
    """The status line of a run in progress: the step, its item count if it reports one, how long this
    step has been running and how long the whole run has."""
    count = f" · {done}/{total}" if total else ""
    return f"{step_text}{count}  ·  step {format_duration(step_seconds)}  ·  {format_elapsed(elapsed_seconds)} elapsed"


# Only Bakta (genomes) and EcoSim (replicates) announce a total and print one line per item;
# other steps get an indeterminate bar. Matches print()s in pipeline.py and steps/run_ecosim.py.
_PROGRESS_TOTAL = re.compile(r"Found (\d+) FASTA file(?:s to process|\(s\) in)")
# The rarefaction on one tree says how far it is in so many words (steps/rarefaction_counts.py, PROGRESS).
_PROGRESS_COUNT = re.compile(r"(\d+) of (\d+) replicates done")
_PROGRESS_TICKS = (
    "Successfully processed",
    "Bakta output already exists",
    "Error running Bakta on",
    "EcoSim output saved",
    "EcoSim error for",
)


def progress_total(line: str) -> int | None:
    m = _PROGRESS_TOTAL.search(line)
    return int(m.group(1)) if m else None


def is_progress_tick(line: str) -> bool:
    return any(marker in line for marker in _PROGRESS_TICKS)


def progress_count(line: str) -> tuple[int, int] | None:
    """(done, total) from a line that states both, as the rarefaction's replicates do."""
    m = _PROGRESS_COUNT.search(line)
    return (int(m.group(1)), int(m.group(2))) if m else None


def parse_number(raw: str, label: str, default: str, cast=int):
    """cast(raw or default), or a ValueError that names the field."""
    raw = raw.strip() or default
    try:
        return cast(raw)
    except ValueError:
        kind = "a whole number" if cast is int else "a number"
        raise ValueError(f'{label} must be {kind} (got "{raw}").') from None


def load_levels(cpus: int) -> dict[str, int]:
    """Dropdown label -> --threads. Bakta runs threads // 4 jobs, each with its own db in RAM, so fewer threads also means less memory."""
    levels = {
        "Light": max(1, cpus // 4),
        "Balanced": max(1, cpus // 2),
        "Heavy": max(1, cpus - 2),
        "Maximum": cpus,
    }
    return {f"{name} ({n} of {cpus} cores)": n for name, n in levels.items()}


LOAD_LEVELS = load_levels(os.cpu_count() or 4)
DEFAULT_LOAD = next(label for label in LOAD_LEVELS if label.startswith("Balanced"))


SETTINGS_PATH = Path.home() / ".ecotype_ui.json"


def load_settings(path: Path) -> dict[str, str]:
    try:
        data = json.loads(path.read_text())
    except (OSError, ValueError):
        return {}
    return {k: v for k, v in data.items() if isinstance(v, str)} if isinstance(data, dict) else {}


def save_settings(path: Path, settings: dict[str, str]) -> None:
    try:
        path.write_text(json.dumps(settings, indent=2))
    except OSError:
        pass  # remembering paths is a convenience; never block a run over it

Mode = Literal["species", "csv", "local"]


@dataclass
class FormValues:
    mode: Mode
    species: str = ""
    outgroup: str = ""
    sample_size: int = 200
    seed: int = 42
    csv_path: str = ""
    local_folder: str = ""
    workdir: str = "."
    db: str = ""
    threads: int = 8
    bakta_jobs: int | None = None
    start_step: int = 1
    stop_step: int = LAST_STEP
    input_fasta: str = ""
    outgroup_id: str = ""
    setup_only: bool = False
    keep: frozenset[str] = field(default_factory=lambda: frozenset(DEFAULT_KEEP))
    full_core: bool = True
    each_gene: bool = False
    double_precision: bool = True
    replicates: int = 100
    clone_threshold: float = 1e-5
    ani: bool = False
    papers: bool = False
    niche: bool = False
    gene_content: bool = False
    split_gene_content: bool = False
    gmyc: bool = False
    med: bool = False
    adaptml: bool = False
    treecluster: bool = False
    mptp: bool = False
    fastbaps: bool = False
    poppunk: bool = False
    popcogent: bool = False


# The box that, unticked, passes --no-full-core: the species' demarcation then comes from the largest gene number.
FULL_CORE_LABEL = ("Run the whole core genome too (the species' demarcation is chosen among its runs; without it, "
                   "among the largest gene number's)")

# pipeline.py's optional delimitation methods, with their checkbox labels.
DELIMITATION = {
    "gmyc": "GMYC on the full core-genome tree (needs R with ape and splits)",
    "med": "Minimum Entropy Decomposition on the core alignment (reads step 4's sorted alignment)",
    "adaptml": "AdaptML habitats and populations (after step 10; turns on the niche analysis)",
    "treecluster": "TreeCluster on the rerooted tree (thresholds 0.001-0.03)",
    "mptp": "mPTP on the rerooted tree",
    "fastbaps": "fastbaps on the core alignment (needs R)",
    "poppunk": "PopPUNK on the genomes (step 2)",
    "popcogent": "PopCOGenT on the genomes (step 2; needs a PopCOGenT install)",
}
DELIMITATION_FLAGS = tuple(DELIMITATION)
# The check boxes of the Advanced settings window stand two in a row, and the descriptions of the "Outputs to
# keep" are wrapped at this width (points): one box a row, the longest of them on one line each, made the
# window wider and taller than a laptop screen, and it has a fixed size.
KEEP_WRAP = 520


def build_command(values: FormValues, python_exe: str, pipeline_py: Path) -> list[str]:
    argv = [python_exe, str(pipeline_py)]
    if values.mode == "csv":
        argv.extend(["--csv-file", values.csv_path])
        argv.extend(["--sample-size", str(values.sample_size), "--seed", str(values.seed)])
    elif values.mode == "species":
        argv.extend(["--species", values.species])
        if values.outgroup.strip():
            argv.extend(["--outgroup", values.outgroup.strip()])
        argv.extend(["--sample-size", str(values.sample_size), "--seed", str(values.seed)])
    else:
        argv.extend(["--species", values.species])

    argv.extend(
        [
            "--workdir",
            values.workdir,
            "--threads",
            str(values.threads),
            "--start-step",
            str(values.start_step),
        ]
    )
    if values.stop_step != LAST_STEP:
        argv.extend(["--stop-step", str(values.stop_step)])
    if values.db.strip():
        argv.extend(["--db", values.db.strip()])
    if values.bakta_jobs is not None:
        argv.extend(["--bakta-jobs", str(values.bakta_jobs)])
    if values.input_fasta.strip():
        argv.extend(["--input-fasta", values.input_fasta.strip()])
    if values.outgroup_id.strip():
        argv.extend(["--outgroup-id", values.outgroup_id.strip()])
    if values.setup_only:
        argv.append("--setup-only")
    # Only the differences from the pipeline's defaults, so the logged command stays short.
    keep, discard = sorted(values.keep - DEFAULT_KEEP), sorted(DEFAULT_KEEP - values.keep)
    if discard:
        argv.extend(["--discard", ",".join(discard)])
    if keep:
        argv.extend(["--keep", ",".join(keep)])
    if not values.full_core:
        argv.append("--no-full-core")
    if values.each_gene:
        argv.append("--each-gene")
    if not values.double_precision:
        argv.append("--no-double-precision")
    if values.replicates != 100:  # pipeline.py's own default (steps/rarefaction.py, DEFAULT_REPLICATES)
        argv.extend(["--replicates", str(values.replicates)])
    if values.clone_threshold != 1e-5:
        argv.extend(["--clone-threshold", f"{values.clone_threshold:g}"])
    for flag in ("ani", "papers", "niche", "gene_content", "split_gene_content") + DELIMITATION_FLAGS:
        if getattr(values, flag):
            argv.append("--" + flag.replace("_", "-"))
    return argv


def build_fill_command(csv_path: str, python_exe: str, fill_py: Path) -> list[str]:
    return [python_exe, str(fill_py), csv_path]


def filled_csv_path(csv_path: str) -> Path:
    # Matches fill_outgroups.py's default output name.
    path = Path(csv_path)
    return path.with_name(f"{path.stem}_outgroups.csv")


def resolve_workdir(raw: str) -> str:
    return str(Path(raw).expanduser().resolve())


def species_folder_name(species: str) -> str:
    return species.replace(" ", "_")


def local_input_dir(values: FormValues) -> Path:
    return Path(values.workdir) / species_folder_name(values.species) / "input"


def results_dir(values: FormValues) -> Path:
    if values.mode == "csv":
        return Path(values.workdir)
    return Path(values.workdir) / species_folder_name(values.species)


def find_ecotype_summaries(root: Path) -> list[Path]:
    direct = sorted(root.glob("ecosim_output_*/ecotype_summary.csv"))
    nested = sorted(root.glob("*/ecosim_output_*/ecotype_summary.csv"))
    seen: set[Path] = set()
    out: list[Path] = []
    for path in direct + nested:
        resolved = path.resolve()
        if resolved not in seen:
            seen.add(resolved)
            out.append(path)
    return out


def find_interactive_trees(root: Path) -> list[Path]:
    pattern = "ecosim_output_*/ecotype_plots/*_interactive.html"
    return sorted(root.glob(pattern)) + sorted(root.glob(f"*/{pattern}"))


def failed_status(values: FormValues, step_text: str) -> str:
    """Status line for a run that exited non-zero."""
    if values.mode == "csv":
        # pipeline.py exits non-zero when any row failed; step_text is only where the last row ended.
        return "❌ Batch ended with errors — see the log"
    return f"❌ Failed at {step_text}"


def find_bakta_dbs(roots: list[Path] | None = None) -> list[str]:
    """Installed Bakta DB folders (`db` / `db-light` holding version.json) in the usual download spots."""
    if roots is None:
        env = os.environ.get("BAKTA_DB")
        roots = [Path(env)] if env else []
        roots += [Path.home() / "bakta_db", REPO_ROOT / "bakta_db", Path.cwd() / "bakta_db"]
    found: list[str] = []
    for root in roots:
        for cand in (root, root / "db", root / "db-light"):
            path = str(cand.resolve())
            if (cand / "version.json").is_file() and path not in found:
                found.append(path)
    return found


def copy_local_fastas(src_folder: Path, dest_input: Path) -> list[Path]:
    if not src_folder.is_dir():
        raise FileNotFoundError(f"Genome folder does not exist: {src_folder}")
    dest_input.mkdir(parents=True, exist_ok=True)
    copied: list[Path] = []
    for path in sorted(src_folder.iterdir()):
        if path.is_file() and path.suffix.lower() in FASTA_SUFFIXES:
            dest = dest_input / path.name
            shutil.copy2(path, dest)
            copied.append(dest)
    return copied


def default_alignment_path(values: FormValues) -> Path:
    return (
        Path(values.workdir)
        / species_folder_name(values.species)
        / "output_roary"
        / "results"
        / "core_gene_alignment.aln"
    )


def saved_alignment_path(values: FormValues) -> Path:
    # Where --keep core_alignment copies it once output_roary/ is deleted.
    return Path(values.workdir) / species_folder_name(values.species) / "pangenome" / "core_gene_alignment.aln"


def validate_form(values: FormValues) -> list[str]:
    errors: list[str] = []
    if values.mode == "species":
        if not values.species.strip():
            errors.append("Enter a species name.")
    elif values.mode == "csv":
        if not values.csv_path.strip():
            errors.append("Choose a CSV file.")
        elif not Path(values.csv_path).is_file():
            errors.append("CSV file does not exist.")
    elif values.mode == "local":
        if not values.species.strip():
            errors.append("Enter a species name.")
        if not values.local_folder.strip():
            errors.append("Choose a folder of genome files.")
        elif not Path(values.local_folder).is_dir():
            errors.append("Genome folder does not exist.")
        if values.start_step < 2:
            errors.append(
                "Local genome folder runs start at step 2 (Bakta). Choose 2 or later."
            )

    if values.stop_step < values.start_step:
        errors.append("The stop step must not come before the start step.")
    # Panaroo runs cd-hit and MAFFT through unquoted shell commands; pipeline.py refuses such a run as well.
    if values.start_step <= 3 <= values.stop_step and any(c.isspace() for c in values.workdir):
        errors.append("The working directory has a space in its path, and Panaroo (step 3) fails there. "
                      "Choose a folder whose full path has none.")
    # ponytail: CSV batches check this per species folder at run time instead.
    if values.ani and values.start_step > 2 and values.mode != "csv" \
            and not (results_dir(values) / "fastani.tsv").is_file():
        errors.append("ANI needs FastANI to run in step 2: start at step 1 or 2, or untick ANI.")
    if (values.ani or values.papers or values.niche or values.adaptml or values.gene_content) \
            and values.stop_step < LAST_STEP:
        errors.append(f"ANI, paper, niche, AdaptML and gene-content analyses run after step {LAST_STEP}: "
                      f"set the stop step to {LAST_STEP}.")

    if values.start_step <= 2:
        if not values.db.strip():
            errors.append("Choose a Bakta database folder (required for steps 1–2).")
        elif not Path(values.db).is_dir():
            errors.append("Bakta database folder does not exist.")

    if values.input_fasta.strip():
        if not Path(values.input_fasta).is_file():
            errors.append("Core-alignment FASTA does not exist.")
    elif 4 <= values.start_step <= 7 and values.mode != "csv":
        if not (default_alignment_path(values).is_file() or saved_alignment_path(values).is_file()):
            errors.append("Choose a core-alignment FASTA, or lower the start step.")
    return errors


class PipelineRunner:
    def __init__(self) -> None:
        self._proc: subprocess.Popen[str] | None = None
        self._thread: threading.Thread | None = None
        self.was_stopped = False

    @property
    def running(self) -> bool:
        return self._proc is not None and self._proc.poll() is None

    def start(self, argv: list[str], cwd: Path, events: queue.Queue) -> None:
        if self.running:
            return
        self.was_stopped = False
        env = os.environ.copy()
        env["PYTHONUNBUFFERED"] = "1"
        self._proc = subprocess.Popen(
            argv,
            cwd=str(cwd),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            start_new_session=True,
            env=env,
        )
        self._thread = threading.Thread(
            target=self._pump, args=(events,), daemon=True
        )
        self._thread.start()

    def stop(self) -> None:
        proc = self._proc
        if proc is None or proc.poll() is not None:
            return
        self.was_stopped = True
        try:
            os.killpg(os.getpgid(proc.pid), signal.SIGTERM)
        except ProcessLookupError:
            return
        deadline = time.time() + 5
        while time.time() < deadline:
            if proc.poll() is not None:
                return
            time.sleep(0.1)
        try:
            os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
        except ProcessLookupError:
            return

    def _pump(self, events: queue.Queue) -> None:
        proc = self._proc
        assert proc is not None
        try:
            assert proc.stdout is not None
            with proc.stdout:
                for line in proc.stdout:
                    events.put(("line", line.rstrip("\n")))
        finally:
            code = proc.wait()
            events.put(("done", code))


import shlex

PIPELINE_PY = REPO_ROOT / "pipeline.py"
FILL_OUTGROUPS_PY = REPO_ROOT / "fill_outgroups.py"


def quote_command(argv: list[str]) -> str:
    return shlex.join(argv)


def main() -> None:
    import tkinter as tk
    from tkinter import filedialog, messagebox, ttk
    from tkinter import font as tkfont

    class App(tk.Tk):
        def __init__(self) -> None:
            super().__init__()
            self.title("Ecotype discovery pipeline")
            self.minsize(720, 640)
            self.runner = PipelineRunner()
            self.events: queue.Queue = queue.Queue()
            self._form_widgets: list[tk.Widget] = []
            self._pending_values = FormValues(mode="species")
            self._pending_fill_csv: Path | None = None
            self._started_at = 0.0
            self._step_text = ""
            self._step = 0
            self._step_started_at = 0.0  # when the step now running began, as far as the log shows
            self._total = self._done = 0  # items in the current step, when it reports a count
            self._build()
            self.protocol("WM_DELETE_WINDOW", self._on_close)
            self.after(100, self._drain_events)

        def _track(self, widget: tk.Widget) -> tk.Widget:
            self._form_widgets.append(widget)
            return widget

        def _row(self, parent, row: int, label: str, var: tk.Variable, browse: str | None = None, values: list[str] | None = None):
            ttk.Label(parent, text=label).grid(row=row, column=0, sticky="w", padx=4, pady=2)
            if values:
                state = "normal" if browse else "readonly"  # a browsable combobox still takes typed/picked paths
                entry = self._track(ttk.Combobox(parent, textvariable=var, values=values, width=46, state=state))
            else:
                entry = self._track(ttk.Entry(parent, textvariable=var, width=48))
            entry.grid(row=row, column=1, sticky="ew", padx=4, pady=2)
            if browse == "file":
                btn = self._track(
                    ttk.Button(parent, text="Browse", command=lambda: var.set(filedialog.askopenfilename() or var.get()))
                )
                btn.grid(row=row, column=2, padx=4)
            elif browse == "dir":
                btn = self._track(
                    ttk.Button(parent, text="Browse", command=lambda: var.set(filedialog.askdirectory() or var.get()))
                )
                btn.grid(row=row, column=2, padx=4)
            parent.columnconfigure(1, weight=1)
            return entry

        def _build(self) -> None:
            self.mode_var = tk.StringVar(value="species")
            self.species_var = tk.StringVar()
            self.outgroup_var = tk.StringVar()
            self.sample_size_var = tk.StringVar(value="200")
            self.seed_var = tk.StringVar(value="42")
            self.csv_var = tk.StringVar()
            self.local_folder_var = tk.StringVar()
            saved = load_settings(SETTINGS_PATH)
            self.workdir_var = tk.StringVar(value=saved.get("workdir", "."))
            self.db_var = tk.StringVar(value=saved.get("db") or next(iter(find_bakta_dbs()), ""))
            self.threads_var = tk.StringVar(value=DEFAULT_LOAD)
            self.bakta_jobs_var = tk.StringVar()
            self.start_step_var = tk.StringVar(value=step_label(1))
            self.stop_step_var = tk.StringVar(value=step_label(LAST_STEP))
            self.ani_var = tk.BooleanVar(value=False)
            self.papers_var = tk.BooleanVar(value=False)
            self.niche_var = tk.BooleanVar(value=False)
            self.gene_content_var = tk.BooleanVar(value=False)
            self.split_gene_content_var = tk.BooleanVar(value=False)
            self.delim_vars = {name: tk.BooleanVar(value=False) for name in DELIMITATION}
            self.status_var = tk.StringVar(value="Ready.")
            self.input_fasta_var = tk.StringVar()
            self.outgroup_id_var = tk.StringVar()
            self.setup_only_var = tk.BooleanVar(value=False)
            self.keep_vars = {name: tk.BooleanVar(value=name in DEFAULT_KEEP) for name in KEEP_ITEMS}
            self.full_core_var = tk.BooleanVar(value=True)
            self.each_gene_var = tk.BooleanVar(value=False)
            self.double_precision_var = tk.BooleanVar(value=True)
            self.replicates_var = tk.StringVar(value="100")
            self.clone_threshold_var = tk.StringVar(value="1e-5")

            mode = ttk.LabelFrame(self, text="Start mode")
            mode.pack(fill="x", padx=8, pady=6)
            for value, text in (
                ("species", "Species name"),
                ("csv", "Batch CSV"),
                ("local", "Local genome folder"),
            ):
                rb = self._track(
                    ttk.Radiobutton(
                        mode,
                        text=text,
                        value=value,
                        variable=self.mode_var,
                        command=self._show_mode,
                    )
                )
                rb.pack(side="left", padx=8, pady=4)

            self.species_frame = ttk.Frame(self)
            self._row(self.species_frame, 0, "Species", self.species_var)
            self._row(self.species_frame, 1, "Outgroup (optional, auto-detected)", self.outgroup_var)
            self._row(self.species_frame, 2, "Sample size", self.sample_size_var)
            self._row(self.species_frame, 3, "Random seed", self.seed_var)
            ttk.Label(
                self.species_frame,
                text="Default 200. More genomes means longer runs and more memory at every step.",
                foreground="gray",
            ).grid(row=4, column=1, sticky="w", padx=4)

            self.csv_frame = ttk.Frame(self)
            self._row(self.csv_frame, 0, "CSV file", self.csv_var, browse="file")
            self._row(self.csv_frame, 1, "Sample size", self.sample_size_var)
            self._row(self.csv_frame, 2, "Random seed", self.seed_var)
            fill = ttk.Frame(self.csv_frame)
            fill.grid(row=3, column=1, sticky="w", padx=4, pady=2)
            self._track(
                ttk.Button(fill, text="Fill blank outgroups", command=self._on_fill_outgroups)
            ).pack(side="left", padx=8)

            self.local_frame = ttk.Frame(self)
            self._row(self.local_frame, 0, "Species", self.species_var)
            self._row(self.local_frame, 1, "Genome folder", self.local_folder_var, browse="dir")

            options = ttk.LabelFrame(self, text="Options")
            self.options_frame = options
            options.pack(fill="x", padx=8, pady=6)
            self._row(options, 0, "Working directory", self.workdir_var, browse="dir")
            db_box = self._row(options, 1, "Bakta database folder", self.db_var, browse="dir", values=find_bakta_dbs() or [""])
            db_box.configure(postcommand=lambda: db_box.configure(values=find_bakta_dbs()))  # rescan on open
            ttk.Label(options, text="Start at step").grid(row=2, column=0, sticky="w", padx=4, pady=2)
            step = self._track(
                ttk.Combobox(
                    options,
                    textvariable=self.start_step_var,
                    values=[step_label(n) for n in range(1, LAST_STEP + 1)],
                    width=32,
                    state="readonly",
                )
            )
            step.grid(row=2, column=1, sticky="w", padx=4, pady=2)
            ttk.Label(options, text="Stop after step").grid(row=3, column=0, sticky="w", padx=4, pady=2)
            self._track(
                ttk.Combobox(
                    options,
                    textvariable=self.stop_step_var,
                    values=[step_label(n) for n in range(1, LAST_STEP + 1)],
                    width=32,
                    state="readonly",
                )
            ).grid(row=3, column=1, sticky="w", padx=4, pady=2)
            self._row(options, 4, "Core-alignment FASTA (steps 4–7)", self.input_fasta_var, browse="file")
            ttk.Button(options, text="Advanced settings…", command=self._show_advanced).grid(
                row=5, column=1, sticky="w", padx=4, pady=2
            )

            # Its own window so the main one never outgrows the screen; the defaults suit most runs.
            self.advanced_window = tk.Toplevel(self)
            self.advanced_window.title("Advanced settings")
            self.advanced_window.transient(self)
            self.advanced_window.resizable(False, False)
            self.advanced_window.withdraw()
            self.advanced_window.protocol("WM_DELETE_WINDOW", self.advanced_window.withdraw)
            self.advanced_frame = ttk.Frame(self.advanced_window, padding=8)
            self.advanced_frame.pack(fill="both", expand=True)
            advanced = ttk.LabelFrame(self.advanced_frame, text="Advanced")
            advanced.pack(fill="x", pady=6)
            self._row(advanced, 0, "CPU load", self.threads_var, values=list(LOAD_LEVELS))
            self._row(advanced, 1, "Bakta parallel jobs (blank = auto)", self.bakta_jobs_var)
            self._row(advanced, 2, "Outgroup ID (blank = auto)", self.outgroup_id_var)
            setup = self._track(
                ttk.Checkbutton(advanced, text="Setup only (create folders, don't run)", variable=self.setup_only_var)
            )
            setup.grid(row=3, column=1, sticky="w", padx=4, pady=2)

            analysis = ttk.LabelFrame(self.advanced_frame, text="Analysis")
            analysis.pack(fill="x", pady=6)
            self._track(
                ttk.Checkbutton(analysis, text=FULL_CORE_LABEL,
                                variable=self.full_core_var)
            ).grid(row=0, column=0, columnspan=2, sticky="w", padx=4, pady=2)
            self._track(
                ttk.Checkbutton(analysis, text="1-gene level: run every core gene (slow)",
                                variable=self.each_gene_var)
            ).grid(row=1, column=0, columnspan=2, sticky="w", padx=4, pady=2)
            self._track(
                ttk.Checkbutton(analysis, text="Double-precision trees (uncheck only if the tree step runs out "
                                               "of memory)",
                                variable=self.double_precision_var)
            ).grid(row=2, column=0, columnspan=2, sticky="w", padx=4, pady=2)
            self._row(analysis, 3, "Replicates per gene count", self.replicates_var)
            self._row(analysis, 4, "Clone threshold (divergence)", self.clone_threshold_var)
            self._track(
                ttk.Checkbutton(analysis, text="Split by gene content: genomes carrying under 90% of the main group's "
                                               "core genes leave the run; groups of 4 or more are run on their own "
                                               "(step 3)",
                                variable=self.split_gene_content_var)
            ).grid(row=5, column=0, columnspan=2, sticky="w", padx=4, pady=2)

            extras = ttk.LabelFrame(self.advanced_frame, text="Extra analyses (after step 10)")
            extras.pack(fill="x", pady=6)
            for i, (var, text) in enumerate((
                (self.ani_var, "ANI within vs. between ecotypes (FastANI runs in step 2)"),
                (self.papers_var, "Source papers per genome, summarised by Claude (needs ANTHROPIC_API_KEY)"),
                (self.niche_var, "Ecotype x host/niche association (needs ANTHROPIC_API_KEY)"),
                (self.gene_content_var, "Gene content x ecotype association (needs the kept pangenome output)"),
            )):
                self._track(ttk.Checkbutton(extras, text=text, variable=var)).grid(
                    row=i // 2, column=i % 2, sticky="w", padx=4, pady=1)

            delim = ttk.LabelFrame(self.advanced_frame, text="Other delimitation methods")
            delim.pack(fill="x", pady=6)
            for i, (name, text) in enumerate(DELIMITATION.items()):
                self._track(ttk.Checkbutton(delim, text=text, variable=self.delim_vars[name])).grid(
                    row=i // 2, column=i % 2, sticky="w", padx=4, pady=1)

            outputs = ttk.LabelFrame(self.advanced_frame, text="Outputs to keep")
            outputs.pack(fill="x", pady=6)
            ttk.Style(self).configure("Keep.TCheckbutton", wraplength=KEEP_WRAP)
            for i, (name, (_, desc)) in enumerate(KEEP_ITEMS.items()):
                self._track(
                    ttk.Checkbutton(outputs, text=desc[0].upper() + desc[1:], variable=self.keep_vars[name],
                                    style="Keep.TCheckbutton")
                ).grid(row=i // 2, column=i % 2, sticky="w", padx=4, pady=1)
            ttk.Button(self.advanced_frame, text="Done", command=self.advanced_window.withdraw).pack(anchor="e")

            run = ttk.LabelFrame(self, text="Run")
            self.run_frame = run
            run.pack(fill="both", expand=True, padx=8, pady=6)
            btns = ttk.Frame(run)
            btns.pack(fill="x")
            self._track(ttk.Button(btns, text="Run pipeline", command=self._on_run)).pack(side="left", padx=4, pady=4)
            self.stop_btn = ttk.Button(btns, text="Stop", command=self._on_stop, state="disabled")
            self.stop_btn.pack(side="left", padx=4, pady=4)
            self.open_btn = ttk.Button(btns, text="Open results folder", command=self._open_results, state="disabled")
            self.open_btn.pack(side="left", padx=4, pady=4)
            self.tree_btn = ttk.Button(btns, text="Open interactive tree", command=self._open_tree, state="disabled")
            self.tree_btn.pack(side="left", padx=4, pady=4)
            ttk.Label(btns, textvariable=self.status_var).pack(side="left", padx=12)
            self.progress = ttk.Progressbar(run, mode="determinate")
            self.progress.pack(fill="x", padx=4)
            # Finished steps with how long each took, from the pipeline's own timing lines (also in
            # step_timings.csv in the species folder). The running step's time is in the status line.
            times_box = ttk.Frame(run)
            times_box.pack(fill="x", padx=4, pady=(4, 0))
            ttk.Label(times_box, text="Step times").pack(side="left", anchor="n", padx=(0, 6))
            self.times_list = tk.Listbox(times_box, height=4, activestyle="none", exportselection=False)
            times_scroll = ttk.Scrollbar(times_box, command=self.times_list.yview)
            self.times_list.configure(yscrollcommand=times_scroll.set)
            times_scroll.pack(side="right", fill="y")
            self.times_list.pack(side="left", fill="x", expand=True)
            log_box = ttk.Frame(run)
            log_box.pack(fill="both", expand=True, padx=4, pady=4)
            # Shorter on small screens so the window fits; the log grows if the window is enlarged.
            log_lines = 16 if self.winfo_screenheight() >= 900 else 8
            self.log = tk.Text(log_box, height=log_lines, wrap="word", state="disabled")
            scroll = ttk.Scrollbar(log_box, command=self.log.yview)
            self.log.configure(yscrollcommand=scroll.set)
            scroll.pack(side="right", fill="y")
            self.log.pack(side="left", fill="both", expand=True)
            bold = tkfont.nametofont("TkFixedFont").copy()
            bold.configure(weight="bold")
            self.log.tag_configure("step", font=bold)
            self.log.tag_configure("error", foreground="#c62828")
            self.log.tag_configure("warn", foreground="#b26a00")
            self._show_mode()

        def _show_advanced(self) -> None:
            self.advanced_window.deiconify()
            self.advanced_window.lift()

        def _show_mode(self) -> None:
            self.species_frame.pack_forget()
            self.csv_frame.pack_forget()
            self.local_frame.pack_forget()
            mode = self.mode_var.get()
            if mode == "species":
                self.species_frame.pack(fill="x", padx=8, before=self.options_frame)
            elif mode == "csv":
                self.csv_frame.pack(fill="x", padx=8, before=self.options_frame)
            else:
                self.local_frame.pack(fill="x", padx=8, before=self.options_frame)
                if parse_step_label(self.start_step_var.get()) < 2:
                    self.start_step_var.set(step_label(2))

        def _collect(self) -> FormValues:
            jobs_raw = self.bakta_jobs_var.get().strip()
            bakta_jobs = parse_number(jobs_raw, "Bakta parallel jobs", "") if jobs_raw else None
            return FormValues(
                mode=self.mode_var.get(),  # type: ignore[arg-type]
                species=self.species_var.get().strip(),
                outgroup=self.outgroup_var.get().strip(),
                sample_size=parse_number(self.sample_size_var.get(), "Sample size", "200"),
                seed=parse_number(self.seed_var.get(), "Random seed", "42"),
                csv_path=self.csv_var.get().strip(),
                local_folder=self.local_folder_var.get().strip(),
                workdir=resolve_workdir(self.workdir_var.get().strip() or "."),
                db=self.db_var.get().strip(),
                threads=LOAD_LEVELS[self.threads_var.get()],
                bakta_jobs=bakta_jobs,
                start_step=parse_step_label(self.start_step_var.get()),
                stop_step=parse_step_label(self.stop_step_var.get()),
                input_fasta=self.input_fasta_var.get().strip(),
                outgroup_id=self.outgroup_id_var.get().strip(),
                setup_only=bool(self.setup_only_var.get()),
                keep=frozenset(name for name, var in self.keep_vars.items() if var.get()),
                full_core=bool(self.full_core_var.get()),
                each_gene=bool(self.each_gene_var.get()),
                double_precision=bool(self.double_precision_var.get()),
                replicates=parse_number(self.replicates_var.get(), "Replicates per gene count", "100"),
                clone_threshold=parse_number(self.clone_threshold_var.get(), "Clone threshold", "1e-5", float),
                ani=bool(self.ani_var.get()),
                papers=bool(self.papers_var.get()),
                niche=bool(self.niche_var.get()),
                gene_content=bool(self.gene_content_var.get()),
                split_gene_content=bool(self.split_gene_content_var.get()),
                **{name: bool(var.get()) for name, var in self.delim_vars.items()},
            )

        def _set_form_enabled(self, enabled: bool) -> None:
            state = "normal" if enabled else "disabled"
            combo_state = "readonly" if enabled else "disabled"
            for widget in self._form_widgets:
                try:
                    if isinstance(widget, ttk.Combobox):
                        widget.configure(state=combo_state)
                    else:
                        widget.configure(state=state)
                except tk.TclError:
                    pass
            self.stop_btn.configure(state="disabled" if enabled else "normal")

        def _begin(self, status: str) -> None:
            self._started_at = time.time()
            self._step_text = status
            self._step = 0
            self._step_started_at = self._started_at
            self.times_list.delete(0, "end")
            self._total = self._done = 0
            self.open_btn.configure(state="disabled")
            self.tree_btn.configure(state="disabled")
            self._set_form_enabled(False)

        def _track_progress(self, line: str) -> None:
            step = step_from_line(line)
            if step and step != self._step:
                self._step, self._total = step, 0
                self._step_started_at = time.time()
                self._step_text = f"Step {step} of {LAST_STEP} · {STEP_NAMES[step]}"
            entry = timing_entry(line)
            if entry:
                self.times_list.insert("end", entry)
                self.times_list.see("end")
                timing = parse_timing_line(line)
                if timing and not timing.is_detail:
                    self._step_started_at = time.time()  # a step ended, so what runs now began here
            total = progress_total(line)
            count = progress_count(line)
            if total:
                self._total, self._done = total, 0
            elif count:
                self._done, self._total = count
            elif self._total and is_progress_tick(line):
                self._done = min(self._done + 1, self._total)

        def _show_progress(self) -> None:
            now = time.time()
            status = progress_status(self._step_text, self._done, self._total,
                                     now - self._step_started_at, now - self._started_at)
            if self._total:
                if str(self.progress.cget("mode")) != "determinate":
                    self.progress.stop()
                    self.progress.configure(mode="determinate")
                self.progress.configure(maximum=self._total, value=self._done)
                self.status_var.set(status)
            else:
                if str(self.progress.cget("mode")) != "indeterminate":
                    self.progress.configure(mode="indeterminate")
                    self.progress.start(15)
                self.status_var.set(status)

        def _finish(self, status: str, success: bool = False) -> None:
            self.progress.stop()
            self.progress.configure(mode="determinate", maximum=1, value=1 if success else 0)
            self.status_var.set(f"{status} ({format_elapsed(time.time() - self._started_at)})")

        def _open_results(self) -> None:
            opener = "open" if sys.platform == "darwin" else "xdg-open"
            subprocess.Popen([opener, str(results_dir(self._pending_values))])

        def _open_tree(self) -> None:
            root = results_dir(self._pending_values)
            trees = find_interactive_trees(root)
            # A CSV batch has one tree per species, so let the user pick rather than open them all.
            tree = trees[0] if len(trees) == 1 else filedialog.askopenfilename(
                initialdir=root, title="Choose an interactive tree", filetypes=[("Interactive tree", "*_interactive.html")])
            if tree:
                opener = "open" if sys.platform == "darwin" else "xdg-open"
                subprocess.Popen([opener, str(tree)])

        def _log(self, line: str) -> None:
            try:
                self.log.configure(state="normal")
                self.log.insert("end", line + "\n", line_kind(line) or ())
                self.log.see("end")
                self.log.configure(state="disabled")
            except tk.TclError:
                return

        def _on_run(self) -> None:
            if self.runner.running:
                return
            if not PIPELINE_PY.is_file():
                messagebox.showerror("Missing pipeline", f"Could not find {PIPELINE_PY}")
                return
            try:
                values = self._collect()
            except ValueError as exc:
                messagebox.showerror("Cannot run", str(exc))
                return
            errors = validate_form(values)
            if errors:
                for error in errors:
                    self._log(error)
                messagebox.showerror("Cannot run", "\n".join(errors))
                return
            save_settings(SETTINGS_PATH, {"workdir": values.workdir, "db": values.db})
            if values.mode == "local" and values.start_step <= 2:
                try:
                    copied = copy_local_fastas(
                        Path(values.local_folder), local_input_dir(values)
                    )
                except OSError as exc:
                    self._log(str(exc))
                    messagebox.showerror("Cannot copy genomes", str(exc))
                    return
                if not copied:
                    msg = "No .fna, .fasta, or .fa files in that folder."
                    self._log(msg)
                    messagebox.showerror("Cannot copy genomes", msg)
                    return
                self._log(f"Copied {len(copied)} genome file(s) to {local_input_dir(values)}")
            argv = build_command(values, sys.executable, PIPELINE_PY)
            self._pending_values = values
            self._log(quote_command(argv))
            self._begin("Starting…")
            try:
                self.runner.start(argv, REPO_ROOT, self.events)
            except OSError as exc:
                self._set_form_enabled(True)
                self.status_var.set("Could not start.")
                self._log(str(exc))
                messagebox.showerror("Cannot start pipeline", str(exc))

        def _on_fill_outgroups(self) -> None:
            if self.runner.running:
                return
            csv_path = self.csv_var.get().strip()
            if not csv_path or not Path(csv_path).is_file():
                messagebox.showerror("Cannot fill outgroups", "Choose an existing CSV file.")
                return
            csv_path = str(Path(csv_path).resolve())  # the script runs with cwd=REPO_ROOT
            argv = build_fill_command(csv_path, sys.executable, FILL_OUTGROUPS_PY)
            self._pending_fill_csv = filled_csv_path(csv_path)
            self._log(quote_command(argv))
            self._begin("Filling blank outgroups…")
            try:
                self.runner.start(argv, REPO_ROOT, self.events)
            except OSError as exc:
                self._pending_fill_csv = None
                self._set_form_enabled(True)
                self._log(str(exc))
                messagebox.showerror("Cannot fill outgroups", str(exc))

        def _on_stop(self) -> None:
            if self.runner.running:
                self._log("Stopping the run…")
                self.update_idletasks()
                self.runner.stop()

        def _drain_events(self) -> None:
            try:
                while True:
                    kind, payload = self.events.get_nowait()
                    if kind == "line":
                        self._track_progress(str(payload))
                        self._log(str(payload))
                    elif kind == "done":
                        self._on_done(int(payload))
            except queue.Empty:
                pass
            except tk.TclError:
                pass
            if self.runner.running:
                self._show_progress()
            self.after(100, self._drain_events)

        def _on_done(self, code: int) -> None:
            self._set_form_enabled(True)
            fill_csv, self._pending_fill_csv = self._pending_fill_csv, None
            if fill_csv is not None:
                if code == 0 and not self.runner.was_stopped:
                    self.csv_var.set(str(fill_csv))
                    self._log(f"CSV file set to {fill_csv}. Review the Outgroup Source column, then Run pipeline.")
                    self._finish("Outgroups filled", success=True)
                else:
                    self._log("Filling outgroups did not finish — the CSV file was not changed.")
                    self._finish("Filling outgroups did not finish")
                return
            if self.runner.was_stopped:
                self._log("Run stopped. Partial output was left on disk.")
                self._finish(f"Stopped at {self._step_text}")
                return
            if code == 0:
                out = results_dir(self._pending_values)
                self._log(f"Pipeline finished. Results: {out}")
                for summary in find_ecotype_summaries(out):
                    self._log(f"Ecotype summary: {summary}")
                self._finish("✅ Finished", success=True)
                self.open_btn.configure(state="normal")
                if find_interactive_trees(out):
                    self.tree_btn.configure(state="normal")
                return
            self._log("Pipeline failed — see the messages above.")
            self._finish(failed_status(self._pending_values, self._step_text))
            if self._pending_values.mode == "csv":
                # A failed row fails the batch, but the rows that finished still have results to open.
                out = results_dir(self._pending_values)
                if find_ecotype_summaries(out):
                    self.open_btn.configure(state="normal")
                if find_interactive_trees(out):
                    self.tree_btn.configure(state="normal")

        def _on_close(self) -> None:
            if self.runner.running:
                if not messagebox.askyesno(
                    "Stop and quit",
                    "A run is still going. Stop it and quit?",
                ):
                    return
                self.runner.stop()
            save_settings(SETTINGS_PATH, {"workdir": self.workdir_var.get().strip() or ".", "db": self.db_var.get().strip()})
            self.destroy()

    App().mainloop()


if __name__ == "__main__":
    main()
