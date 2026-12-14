"""How long each pipeline step took: a line per step in the log, a table at the end of a species, and
step_timings.csv in the species folder.

pipeline.py marks where a step starts (StepTimer.start); the step before it ends there. The steps are
therefore one after another and never overlap, so their shares add up to the whole. Inside the heavy
steps (rarefaction draws, per-draw trees, EcoSim) every file is timed as well and summed per gene count:
those rows have the step in their "parent" column and are not counted again in the total.

The file is written when a step starts and when it ends, so a run that is killed still leaves the times
of the steps it finished, and the start of the one it was in.
"""
import csv
import math
import os
import re
import time
from datetime import datetime, timedelta
from pathlib import Path

TIMINGS_FILE = "step_timings.csv"
FIELDS = ["step", "label", "start", "end", "seconds", "status", "parent", "runs", "mean_seconds", "run_started"]

COMPLETED = "completed"
SKIPPED = "skipped"
RESUMED = "resumed-from-earlier-run"
FAILED = "failed"
RUNNING = "running"  # only while the step runs: in a file left by a killed run it becomes "failed"

# The order the pipeline runs its steps in, which is the order of the rows in the file and the table.
STEP_LABELS = {
    "1": "Download genomes",
    "outgroup": "Choose and download the outgroup",
    "2": "Annotate genomes (Bakta)",
    "ani": "FastANI all-vs-all",
    "poppunk": "PopPUNK",
    "popcogent": "PopCOGenT",
    "3": "Core genes (Panaroo)",
    "3b": "Gene-content groups",
    "3c": "Core genes of the main group (Panaroo again)",
    "typestrain": "Find the type strain for the root",
    "4": "Place outgroup at the top",
    "4b": "Collapse clones",
    "4c": "Trim to the sample size and tree limit",
    "4d": "Mask recombination (Gubbins)",
    "5": "Build full core tree",
    "6": "Reroot tree",
    "treecluster": "TreeCluster",
    "mptp": "mPTP",
    "fastbaps": "fastbaps",
    "7": "Rarefaction draws",
    "7b": "Per-draw trees",
    "8": "EcoSim",
    "gmyc": "GMYC",
    "med": "MED",
    "9": "Parse EcoSim results",
    "10": "Plot ecotypes",
    "ani_summary": "ANI within vs. between ecotypes",
    "niche": "Niche association",
    "adaptml": "AdaptML",
    "gene_content": "Gene content",
    "papers": "Papers",
    "interactive_tree": "Interactive tree",
}
STEP_ORDER = list(STEP_LABELS)
NUMBERED_STEPS = [str(n) for n in range(1, 11)]

_DRAW = re.compile(r"sim_species_g(\d+)_t\d+")
_BOOTSTRAP = re.compile(r"bootstrap_g(\d+)_t\d+")


def format_duration(seconds):
    """3.2s, 42s, 12m 04s, 1h 02m 03s. Tenths only under ten seconds."""
    if seconds is None or seconds == "":
        return ""
    seconds = max(0.0, float(seconds))
    if seconds < 9.95:
        return f"{seconds:.1f}s"
    whole = int(round(seconds))
    if whole < 60:
        return f"{whole}s"
    if whole < 3600:
        return f"{whole // 60}m {whole % 60:02d}s"
    return f"{whole // 3600}h {whole % 3600 // 60:02d}m {whole % 60:02d}s"


def gene_count_group(name):
    """(key, label, sort key) of the gene count a rarefaction file belongs to, by its name:
    sim_species_g20_t3[.fasta] -> ("g20", "20 genes", 20); full_core_genome -> ("full_core", "full core", inf)."""
    stem = os.path.basename(str(name))
    for suffix in (".fasta", "_tree.nwk", "_results.xml"):
        if stem.endswith(suffix):
            stem = stem[:-len(suffix)]
    m = _DRAW.fullmatch(stem)
    if m:
        n = int(m.group(1))
        return f"g{n}", f"{n} gene{'' if n == 1 else 's'}", n
    m = _BOOTSTRAP.fullmatch(stem)
    if m:  # the ecotype bootstrap's samples (genes drawn with replacement), after every rarefaction level
        return f"b{m.group(1)}", f"bootstrap, {m.group(1)} genes", 1e12 + int(m.group(1))
    if stem == "full_core_genome":
        return "full_core", "full core", float("inf")
    return "other", "other files", float("inf")


def timing_line(row):
    """The one line printed when a step ends. ui/ui.py reads it (parse_timing_line): change both together."""
    verb = "failed after" if row["status"] == FAILED else "took"
    line = f"⏱  Step {row['step']} ({row['label']}) {verb} {format_duration(row['seconds'])}"
    if row.get("runs"):
        line += f" [{row['runs']} run{'' if int(row['runs']) == 1 else 's'}, mean {format_duration(row['mean_seconds'])}]"
    return line


def read_timings(path):
    """The rows of a step_timings.csv; [] if there is none or it cannot be read."""
    try:
        with open(path, newline="") as handle:
            rows = [{name: row.get(name) or "" for name in FIELDS} for row in csv.DictReader(handle)]
    except (OSError, csv.Error, UnicodeDecodeError):
        return []
    # A file that was edited by hand or damaged must not stop a run when its table is printed: a row
    # without a step is dropped, and a time or a count that is not a number is left out of its row.
    rows = [row for row in rows if row["step"]]
    for row in rows:
        for name in ("seconds", "mean_seconds"):
            if not _is_seconds(row[name]):
                row[name] = ""
        if not row["runs"].isdigit() or not int(row["runs"]) or not row["mean_seconds"]:
            row["runs"] = row["mean_seconds"] = ""
    return rows


def _is_seconds(text):
    try:
        return math.isfinite(float(text)) and float(text) >= 0
    except ValueError:
        return False


def _top(row):
    return row["parent"] or row["step"]


def _order(row):
    top = _top(row)
    return STEP_ORDER.index(top) if top in STEP_ORDER else len(STEP_ORDER)


def merge_timings(earlier, new):
    """The rows to write: this run's, and those of earlier runs for the steps this run did not run again.

    earlier: the rows that were in the file when this run began (not this run's own earlier saves).
    A step this run ran (completed or failed) replaces the earlier row of that step and
    the per-gene-count rows under it. A step it skipped, or took over from an earlier run, replaces
    nothing that has a time. A completed step kept from an earlier run is marked resumed-from-earlier-run,
    with its times as they were; one that was still running when its run died is marked failed.
    """
    earlier = [dict(row) for row in earlier]
    ran = {_top(row) for row in new if row["status"] in (COMPLETED, FAILED, RUNNING)}
    kept = []
    for row in earlier:
        if _top(row) in ran:
            continue
        if row["status"] == COMPLETED:
            row["status"] = RESUMED
        elif row["status"] == RUNNING:
            row["status"] = FAILED
        kept.append(row)
    timed_before = {_top(row) for row in kept if row["seconds"] != ""}
    known_before = {_top(row) for row in kept}
    for row in new:
        top = _top(row)
        if top in ran:
            kept.append(row)
        elif top in timed_before:
            continue  # skipped or reused here: the time the earlier run measured stays
        else:
            if top in known_before:  # an earlier placeholder without a time: this run's replaces it
                kept = [r for r in kept if _top(r) != top]
                known_before.discard(top)
            kept.append(row)
    # Stable: rows of one step stay as they came, the step's own row before its per-gene-count rows.
    return sorted(kept, key=lambda row: (_order(row), bool(row["parent"])))


def write_timings(path, rows):
    """Write the rows whole, by way of a temporary file so a reader never sees half a table."""
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows({name: row.get(name, "") for name in FIELDS} for row in rows)
    os.replace(tmp, path)


def timing_table(rows, title="Step timings"):
    """The table printed at the end of a species: step, duration, share of the total, status."""
    steps = [row for row in rows if not row["parent"]]
    total = sum(float(row["seconds"]) for row in steps if row["seconds"] != "")
    lines = [f"⏱  {title}",
             f"  {'step':<18}{'what':<40}{'duration':>12}{'share':>8}  status"]
    for row in rows:
        seconds = float(row["seconds"]) if row["seconds"] != "" else None
        duration = format_duration(seconds) if seconds is not None else "-"
        if row["parent"]:
            mean = f"{row['runs']} run(s), mean {format_duration(row['mean_seconds'])}" if row["runs"] else ""
            lines.append(f"    {row['step']:<16}{row['label'][:39]:<40}{duration:>12}{'':>8}  {mean}")
        else:
            share = f"{100 * seconds / total:.1f}%" if seconds is not None and total > 0 else "-"
            lines.append(f"  {row['step']:<18}{row['label'][:39]:<40}{duration:>12}{share:>8}  {row['status']}")
    lines.append(f"  {'total (timed steps)':<58}{format_duration(total):>12}{'100.0%' if total > 0 else '-':>8}")
    return "\n".join(lines)


def _local_now():
    """Now, with the machine's UTC offset, so that a file copied from another machine still says when."""
    return datetime.now().astimezone()


class StepTimer:
    """Times the steps of one species run.

    path: the species folder's step_timings.csv (None: nothing is written).
    clock: seconds that only go forward, for the durations. now: the wall clock, for the timestamps.
    out: where the lines go (print). quiet: print nothing and write nothing, for callers without a run.
    fresh: this run starts the folder's record again (a run from step 1), so earlier rows are not kept.
    """

    def __init__(self, path=None, clock=time.monotonic, now=_local_now, out=print, quiet=False, fresh=False):
        self.path = Path(path) if path else None
        self.clock, self.now, self.out, self.quiet, self.fresh = clock, now, out, quiet, fresh
        self.run_started = now().isoformat(timespec="seconds")
        self._began = clock()
        self.rows = []      # this run's finished rows, per-gene-count rows after their step
        self._open = None   # the step that is running
        # Read now, before this run's first save: what is merged with is the file as earlier runs left it.
        self._earlier = read_timings(self.path) if self.path and not quiet else []

    # --- marking steps ---

    def start(self, step, label=None):
        """A step begins, and the one before it has ended. Starting the step that is already running
        (the outgroup's choice and its download, TreeCluster's several thresholds) goes on with it."""
        step = str(step)
        if self._open and self._open["step"] == step:
            return
        self.stop()
        self._open = {"step": step, "label": label or STEP_LABELS.get(step, step), "t0": self.clock(),
                      "start": self.now(), "status": COMPLETED, "items": {}, "item_label": None}
        self._save()

    def set_status(self, status):
        """What the running step will be recorded as when it ends (failed, or taken from an earlier run)."""
        if self._open:
            self._open["status"] = status

    def items(self, label):
        """A callback(name, seconds) for the files the running step works through one by one. They are
        summed per gene count (by file name) into rows under the step, e.g. 8/g20 "EcoSim, 20 genes"."""
        step = self._open
        if step is None:
            return lambda name, seconds: None
        step["item_label"] = label

        def record(name, seconds):
            key, group_label, order = gene_count_group(name)
            group = step["items"].setdefault(key, {"label": group_label, "order": order, "seconds": 0.0,
                                                   "runs": 0, "start": None, "end": None})
            end = self.now()
            group["seconds"] += seconds
            group["runs"] += 1
            group["start"] = group["start"] or end - timedelta(seconds=seconds)
            group["end"] = end
        return record

    def stop(self, status=None):
        """The running step has ended: record it and print its line. Nothing to do when none is running."""
        step, self._open = self._open, None
        if step is None:
            return None
        row = self._row(step["step"], step["label"], step["start"], self.now(), self.clock() - step["t0"],
                        status or step["status"])
        self.rows.append(row)
        self._say(timing_line(row))
        for key, group in sorted(step["items"].items(), key=lambda item: item[1]["order"]):
            detail = self._row(f"{step['step']}/{key}", f"{step['item_label']}, {group['label']}", group["start"],
                               group["end"], group["seconds"], COMPLETED, parent=step["step"], runs=group["runs"])
            self.rows.append(detail)
            self._say(timing_line(detail))
        self._save()
        return row

    def skip(self, step, label=None, status=SKIPPED):
        """A step this run does not run: a row without a time. It never replaces a time an earlier run measured."""
        step = str(step)
        self.stop()
        self.rows.append(self._row(step, label or STEP_LABELS.get(step, step), None, None, None, status))
        self._save()

    def fail(self):
        """The run is ending on an error: the running step failed, and its time so far is recorded."""
        return self.stop(FAILED)

    def finish(self, title="Step timings"):
        """The species is done (or has stopped): end the running step, write the file, print the table."""
        self.stop()
        rows = self._merged()
        if self.quiet or not rows:
            return rows
        self._say("")
        self._say(timing_table(rows, title))
        self._say(f"  this run: {format_duration(self.clock() - self._began)} from start to end"
                  + (f"; saved to {self.path}" if self._writable() else ""))
        return rows

    # --- the record ---

    def _row(self, step, label, start, end, seconds, status, parent="", runs=None):
        return {"step": step, "label": label,
                "start": start.isoformat(timespec="seconds") if start else "",
                "end": end.isoformat(timespec="seconds") if end else "",
                "seconds": "" if seconds is None else f"{seconds:.3f}",
                "status": status, "parent": parent,
                "runs": "" if runs is None else str(runs),
                "mean_seconds": "" if not runs else f"{seconds / runs:.3f}",
                "run_started": self.run_started}

    def _say(self, text):
        if not self.quiet:
            self.out(text)

    def _writable(self):
        # Never creates the species folder: a run that stops before it has one has no steps to record.
        return bool(self.path) and not self.quiet and self.path.parent.is_dir()

    def _merged(self):
        rows = list(self.rows)
        if self._open:
            rows.append(self._row(self._open["step"], self._open["label"], self._open["start"], None, None, RUNNING))
        return merge_timings([] if self.fresh else self._earlier, rows)

    def _save(self):
        if not self._writable():
            return
        try:
            write_timings(self.path, self._merged())
        except OSError as exc:  # the timings are a record of the run, never a reason to stop it
            self._say(f"Warning: could not write {self.path}: {exc}")
