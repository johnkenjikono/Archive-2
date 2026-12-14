"""Rarefaction of the number of ecotypes on one fixed tree.

For each gene number (1, 3, 7, 20, 100, 500 by default) and for the whole core genome, many random subsets
of core genes are drawn, EcoSim demarcates ecotypes for each, and the number of ecotypes is counted. What is
reported per gene number is how the replicates are spread over those numbers, and the one that occurs most
often (the mode). The species' demarcation is one replicate, chosen at random, among those at the largest
gene number that gave the modal number. This follows the rarefaction of the lab's Bacillus genome paper (Wang
et al., Figure 4). As the lab asked, genes are drawn without replacement and a replicate gets no confidence
interval. For the demarcation alone on the fixed tree there is fit "once" below (one fit, then only the
demarcation per replicate); the default, "each", fits every replicate anew as the paper did. The gene
numbers, the number of replicates and the whole core genome as the largest level also differ from the paper
(1, 3, 7, 20, 100, 200, 400 and 700 genes, 500 subsets each, drawn with replacement).

What a replicate is, for EcoSim. EcoSim reads its identity levels off the tree and never the sequences, so on
one tree a subset of genes changes only the alignment length it is told. The length enters its model twice.
The last identity level, 1.0, is replaced by 1 - 1/(2 x length). And simulated time is counted in whole
substitutions over the sequence and divided by the length, so divergence comes in steps of about 1/length
and the two rates are per substitution in the whole sequence (why a fit is converted before it is used at
another length). The starting estimate uses the length the same way. So with few genes the model cannot tell
apart genomes that the tree does, the fit ends at a looser tolerance, and the demarcation can come out
differently. Which genes were drawn, beyond their total length, has no effect.

    fit "each" (default): every replicate is fitted anew (starting estimate, hill climb) and demarcated,
                          as EcoSim would run it, without the three confidence intervals.
    fit "once":           the first replicate of the largest gene number (the whole core genome, unless it
                          is left out) is fitted once; every other replicate reruns only the demarcation
                          with that fit, its two rates converted to the replicate's length.
                          The fit's tolerance is kept. At a length too short for the model to match the
                          tree at that tolerance, EcoSim's demarcation has no likelihood to go by and splits
                          the clades by size alone (the fit's npop x clade size / genomes), so the
                          replicates of such a gene number all give about the same number, set by the one
                          fit. Each replicate's criterion, likelihood, fit_ok and npop are then the one
                          fit's too, and say nothing about the replicate's own length.

EcoSim seeds itself, so two runs of the same replicate can differ; that spread is part of what the counts
show, most plainly at the whole core genome, where every replicate has the same input.
"""
import contextlib
import csv
import gzip
import hashlib
import io
import json
import random
import re
import shutil
import threading
import time
import xml.etree.ElementTree as ET
import zlib
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

try:
    from steps.ecosim_steps import EcoSimSteps, EcoSimStepsError, read_fit, replicate_project
    from steps.parsing import parse_ecosim_xml, replicate_key, FULL_CORE_XML
    from steps.rarefaction import DEFAULT_REPLICATES, FULL_CORE_NAME
    from steps.run_ecosim import HELPER_FAILED
except ImportError:  # run as a script
    from ecosim_steps import EcoSimSteps, EcoSimStepsError, read_fit, replicate_project
    from parsing import parse_ecosim_xml, replicate_key, FULL_CORE_XML
    from rarefaction import DEFAULT_REPLICATES, FULL_CORE_NAME
    from run_ecosim import HELPER_FAILED

# Every replicate with its ecotypes, one JSON object per line; the tables and the figure are made from it.
STORE = "rarefaction_replicates.jsonl.gz"
COUNTS_TABLE = "rarefaction_counts.csv"
FIT_MODES = ("each", "once")
# In the fit column of a replicate that was run on a tree of its own (--per-replicate-trees), not on the one tree.
OWN_TREE = "own_tree"
ALL_GENES = "all"  # the level that is the whole core genome
ECOSIM = "ecosim"
# A replicate EcoSim fails on is run again this many times before it is given up.
EXTRA_TRIES = 2
# Seconds a replicate waits before it is tried again. Ctrl-C ends the EcoSim runs in flight as well, and each
# looks like a failed try to the thread that started it: the pause lets the interrupt be seen first.
RETRY_PAUSE = 0.2
# Seconds after which the replicates done are saved, whatever their number: a run ended without a word (a
# signal such as the window's Stop, a machine that goes away) loses at most what finished since.
CHECKPOINT_SECONDS = 60
# In the work folder of a run: what its replicates are made from (see run_rarefaction).
MADE_FROM = "made_from.json"
# The programs of bin/ that EcoSim starts in step 8 (its Execs.java). Nothing else in that folder is a part of
# the EcoSim a replicate is made with: a .DS_Store that Finder leaves there, say, or fasttree, which this step
# never starts.
HELPER_PROGRAMS = ("hillclimb", "demarcation", "npopCI", "omegaCI", "sigmaCI")
# What EcoSim prints when it cannot start a helper program of its bin/ at all. Both lines are EcoSim's own
# (Execs.java): the file is not there or not executable; or it is built for another kind of machine, which
# EcoSim looks at itself on Linux and Windows only, never on a Mac. No replicate can end otherwise on that
# machine, so the first one that says it ends the step's replicates.
HELPER_NOT_STARTED = (HELPER_FAILED[0], "is not built for your current architecture")
# The same in Java's words, when it is the system that refuses to start the file: a helper built for another
# processor on a Mac (error=86, Bad CPU type in executable), a file that is no program of this system (8), one
# whose loader is missing (2), one that may not be run (13). A shortage that passes (no memory, too many
# processes) is worded alike with another number; such a replicate is tried again like any other.
HELPER_REFUSED = re.compile(r'Cannot run program "[^"\n]*"[^\n]*: error=(?:2|8|13|86),')
# How far the replicates are, as printed while they run. ui/ui.py reads these lines for its progress bar.
PROGRESS = "{done} of {total} replicates done"
COUNT_COLUMNS = ["method", "level", "gene_count", "trial", "file", "alignment_bp", "ecotype_count", "criterion",
                 "likelihood", "fit_ok", "npop", "omega", "sigma", "fit", "chosen"]


def read_manifest(manifest_path):
    """rarefaction_genes.csv as a list of dicts (see steps/rarefaction.py)."""
    with open(manifest_path, newline="") as handle:
        return list(csv.DictReader(handle))


def replicate_plan(manifest, replicates):
    """What to run, from the manifest's rows: one replicate per drawn subset, and `replicates` of the whole
    core genome if the manifest lists it. Each is a dict: file, level, gene_count, trial, alignment_bp.
    A drawn level that holds every gene of the alignment is the whole core genome, and is left to that level."""
    whole = next((int(row["gene_count"]) for row in manifest if row["file"] == FULL_CORE_NAME), None)
    manifest = [row for row in manifest if row["file"] == FULL_CORE_NAME or int(row["gene_count"]) != whole]
    plan = []
    for row in manifest:
        if row["file"] == FULL_CORE_NAME:
            plan.extend({"file": f"{FULL_CORE_NAME}_t{trial}", "level": ALL_GENES, "gene_count": int(row["gene_count"]),
                         "trial": trial, "alignment_bp": int(row["alignment_bp"])}
                        for trial in range(1, replicates + 1))
        else:
            plan.append({"file": row["file"], "level": str(int(row["gene_count"])), "gene_count": int(row["gene_count"]),
                         "trial": int(row["trial"]), "alignment_bp": int(row["alignment_bp"])})
    return plan


def whole_core_runs(manifest, replicates):
    """How many times the whole core genome is run: as often as step 7 drew gene subsets at the largest gene
    number, so that every level has as many replicates whatever number a later start at step 8 is given.
    A 1-gene level that holds every gene once (--each-gene) is not such a number; where no other level was
    drawn, `replicates`. Such a level is known by its genes: as many subsets as there are genes to draw from,
    and no gene twice (random 1-gene subsets that happen to be just those are the same level)."""
    drawn = [row for row in manifest if row["file"] != FULL_CORE_NAME]
    for gene_count in sorted({int(row["gene_count"]) for row in drawn}, reverse=True):
        level = [row for row in drawn if int(row["gene_count"]) == gene_count]
        every_gene_once = (gene_count == 1 and str(len(level)) == str(level[0].get("sampled_from"))
                           and len({row.get("genes") for row in level}) == len(level))
        if not every_gene_once:
            return len(level)
    return replicates


def level_order(rows):
    """The levels of these rows from the fewest genes to the most, the whole core genome last."""
    numbered = sorted({int(row["level"]) for row in rows if row["level"] != ALL_GENES})
    return [str(n) for n in numbered] + ([ALL_GENES] if any(row["level"] == ALL_GENES for row in rows) else [])


def modal_count(counts):
    """(the number that occurs most often, how often); of several that tie, the smallest. None if empty."""
    if not counts:
        return None
    tally = Counter(counts)
    most = max(tally.values())
    return min(count for count, times in tally.items() if times == most), most


def choose_modal(rows, seed=42, method=ECOSIM):
    """The replicate whose demarcation stands for the species: one, picked at random by seed, of the
    replicates at the largest gene number that gave the modal number of ecotypes. A replicate EcoSim found a
    fit for is preferred to one it did not. None when that level has no replicate with a result."""
    rows = [row for row in rows if row["method"] == method]
    if not rows:
        return None
    # The largest gene number that was run, whether or not it gave a result: a level below it is not taken
    # in its place.
    top = level_order(rows)[-1]
    at_top = [row for row in rows if row["level"] == top and row.get("ecotype_count") is not None]
    if not at_top:
        return None
    mode, _ = modal_count([row["ecotype_count"] for row in at_top])
    modal = [row for row in at_top if row["ecotype_count"] == mode]
    fitted = [row for row in modal if row.get("fit_ok") is not False]
    return random.Random(seed).choice(sorted(fitted or modal, key=lambda row: row["trial"]))


def helper_not_started(said):
    """True if this output of EcoSim says that a helper program could not be started at all."""
    return any(phrase in said for phrase in HELPER_NOT_STARTED) or bool(HELPER_REFUSED.search(said))


def _last_lines(log, count=8):
    """The last lines EcoSim printed, set in, for a message."""
    lines = [line.rstrip() for line in (log or "").splitlines() if line.strip()]
    return "\n".join(f"      {line}" for line in lines[-count:]) or "      (it printed nothing)"


def _what_ecosim_said(log, count=8):
    """What to show of EcoSim's log for a run without a result, as (a sentence that says what follows, the
    lines set in for a message, the reason in a form that is the same for every run that fails this way).

    Where EcoSim reports a helper program that failed, that is shown: the stage it was in ("Running
    demarcation...") and each such line once, with how often it came. After a failed demarcation helper
    EcoSim goes on, asks it again for every clade and then prints every genome as an ecotype of its own, so
    the end of such a log says nothing. (After a failed hill-climb helper the run ends there.) Else its last
    lines, and the reason is the last of them."""
    lines = [line.strip() for line in (log or "").splitlines() if line.strip()]
    failed = [n for n, line in enumerate(lines)
              if any(phrase in line for phrase in HELPER_FAILED) or helper_not_started(line)]
    if not failed:
        return "The last lines EcoSim printed for it:", _last_lines(log, count), (lines or [""])[-1]
    stage = next((lines[n] for n in range(failed[0], -1, -1) if lines[n].startswith("Running ")), None)
    often = Counter(lines[n] for n in failed)
    shown = ([stage] if stage else []) + [line + (f" ({times} times)" if times > 1 else "")
                                           for line, times in often.items()]
    return ("A helper program of EcoSim (one of those in the bin/ folder of ECOSIM_DIR) failed. EcoSim said:",
            "\n".join(f"      {line}" for line in shown[:count]), "\n".join([stage or "", *often]))


def _row(spec, fit_mode, xml_path=None):
    """One replicate's line of the store: the plan's fields and what EcoSim found (None: no result)."""
    result = parse_ecosim_xml(xml_path) if xml_path else None
    row = {"method": ECOSIM, **spec, "fit": fit_mode, "ecotype_count": None, "criterion": None,
           "likelihood": None, "fit_ok": None, "npop": None, "omega": None, "sigma": None, "ecotypes": None}
    if result and result["ecotypes"]:
        row.update(ecotype_count=len(result["ecotypes"]), criterion=result["criterion"],
                   likelihood=result["likelihood"], fit_ok=result["fit_ok"], npop=result["npop"],
                   omega=result["omega"], sigma=result["sigma"],
                   ecotypes=[sorted(ecotype["members"]) for ecotype in result["ecotypes"]])
    return row


def run_ecosim_replicates(steps, base_text, plan, runs_dir, fit_mode="each", threads=1, done=(), say=print,
                          checkpoint=None, cut_short=None):
    """Run EcoSim for every replicate of the plan and return their rows, in the plan's order.

    steps: an EcoSimSteps; base_text: the project steps.prepare saved (the tree as EcoSim holds it).
    Each replicate's result is left in runs_dir as <file>_results.xml only for the largest gene number,
    which the species' demarcation is chosen from; the others are read and removed.
    done: rows of an earlier, interrupted run on the same tree; a replicate of the plan that has a result
    there is not run again (for the largest gene number, only if its result file is still in runs_dir).
    A replicate EcoSim fails on is tried again; one that still fails is returned without a count, and what
    EcoSim printed for the first such replicate of a gene number is said as soon as it is known (once per
    reason). When EcoSim cannot start one of its helper programs, no replicate can give a result: the rest
    are not run, and cut_short, a threading.Event the caller may hand in, is set.
    checkpoint: called with the rows so far, now and then, so that an interrupted run can go on.
    Says how far it is about twenty times in all ("N of M replicates done"; the window's progress bar reads
    these lines) and, after each gene number, what its replicates gave.
    """
    if fit_mode not in FIT_MODES:
        raise ValueError(f"unknown fit mode {fit_mode!r}; choose from {', '.join(FIT_MODES)}")
    runs_dir = Path(runs_dir)
    runs_dir.mkdir(parents=True, exist_ok=True)
    if not plan:
        return []
    top = level_order(plan)[-1]
    planned = {spec["file"]: spec for spec in plan}
    # Of the earlier run, what this one would run the same way: a replicate of the plan, at its length.
    finished = {row["file"]: row for row in done
                if row.get("file") in planned and row.get("alignment_bp") == planned[row["file"]]["alignment_bp"]
                and row.get("ecotype_count") is not None and row.get("fit") == fit_mode
                and (planned[row["file"]]["level"] != top or (runs_dir / f"{row['file']}_results.xml").exists())}
    # With one fit for every replicate, that fit is the first whole-core replicate's (or the largest level's,
    # without the whole core). When it has to be made again, no replicate of the earlier run is kept: each
    # was demarcated with the fit that was made then, and this one is another.
    first = next(spec for spec in plan if spec["level"] == top) if fit_mode == "once" else None
    if first and first["file"] not in finished:
        finished = {}
    if finished:
        say(f"Going on from an interrupted run: {len(finished)} replicate(s) are already done.")

    stopping = threading.Event()    # the step is being left (Ctrl-C, an error): nothing is started or tried again
    no_helpers = threading.Event()  # EcoSim cannot start a helper program: no replicate can give a result

    def run_one(spec, mode, fit=None, threads=1):
        """(the replicate's row, what EcoSim printed on its last try if that gave no result, else None)."""
        project, result = runs_dir / f"{spec['file']}_project.xml", runs_dir / f"{spec['file']}_results.xml"
        row, said = _row(spec, fit_mode), None
        try:
            for tried in range(1 + EXTRA_TRIES):
                if no_helpers.is_set() or (stopping.wait(RETRY_PAUSE) if tried else stopping.is_set()):
                    break
                project.write_text(replicate_project(base_text, spec["alignment_bp"], fit))
                ok, log = steps.run(mode, project, result, threads=threads)
                if ok:
                    row = _row(spec, fit_mode, result)
                    if row["ecotype_count"] is not None:
                        said = None
                        break
                said = log or ""
                if helper_not_started(said):
                    no_helpers.set()  # it would fail the same way every time, and so would every other replicate
                    break
        finally:
            # Also when the run ends in an error: no project file is left, and no result file without a count.
            project.unlink(missing_ok=True)
            if spec["level"] != top or row["ecotype_count"] is None:
                result.unlink(missing_ok=True)
        return row, said

    def helper_lines(said):
        return "\n".join(f"      {line.strip()}" for line in said.splitlines() if helper_not_started(line))

    todo = [spec for spec in plan if spec["file"] not in finished]
    rows = dict(finished)
    fit = None
    if first:
        said = None
        if first["file"] not in rows:
            # The one fit has the step's threads: nothing else runs beside it.
            rows[first["file"]], said = run_one(first, "fit", threads=threads)
            todo = [spec for spec in todo if spec["file"] != first["file"]]
        fit = read_fit(runs_dir / f"{first['file']}_results.xml")
        if fit is None:
            # No replicate has a number of ecotypes then, the fitted one included: EcoSim demarcates with rates
            # that are not numbers too, and that one count would stand alone as the species' result. Its file
            # goes, so that a rerun fits again instead of taking the replicate for done.
            (runs_dir / f"{first['file']}_results.xml").unlink(missing_ok=True)
            say(f"The fit of {first['file']} failed, and with --rarefaction-fit once every replicate uses it: "
                "no replicate was run."
                + ("" if said is None else " {}\n{}".format(
                    *_what_ecosim_said(said)[:2]).replace("printed for it:", "printed:", 1)))
            return [_row(spec, fit_mode) for spec in plan]
        say(f"One fit for every replicate ({first['file']}): npop {fit['npop']}, omega {fit['omega']:.6g}, "
            f"sigma {fit['sigma']:.6g} at {fit['length']:,} bp.")
    mode = "fit" if fit_mode == "each" else "demarcation"
    told, every = len(rows), max(1, len(plan) // 20)
    saved = time.monotonic()
    reasons, helper_said = set(), None

    def so_far():
        return [rows[spec["file"]] for spec in plan if spec["file"] in rows]

    with ThreadPoolExecutor(max_workers=max(1, threads)) as pool:
        try:
            for level in level_order(plan):
                batch = [spec for spec in todo if spec["level"] == level]
                told_why = False  # of this gene number's first replicate without a result
                for row, said in pool.map(lambda spec: run_one(spec, mode, fit), batch):
                    if no_helpers.is_set() and row["ecotype_count"] is None:
                        # Nothing more is run. The replicates that were not are left out of the rows so far.
                        if said is not None and helper_not_started(said) and helper_said is None:
                            helper_said = said
                        continue
                    rows[row["file"]] = row
                    if said is not None and not told_why:
                        # Said at once, not when the gene number is through: its other replicates may take
                        # hours, and they are likely to end the same way.
                        told_why = True
                        what, lines, reason = _what_ecosim_said(said)
                        reason = reason.replace(row["file"], "")  # EcoSim's last line may name the replicate's file
                        if reason not in reasons:  # the same failure at the next gene number is not said again
                            reasons.add(reason)
                            say(f"    {row['file']} gave no result in {1 + EXTRA_TRIES} tries. {what}\n{lines}")
                    if len(rows) - told >= every or len(rows) == len(plan):
                        told = len(rows)
                        say(f"  {PROGRESS.format(done=told, total=len(plan))}")
                        if checkpoint:
                            checkpoint(so_far())
                            saved = time.monotonic()
                    elif checkpoint and time.monotonic() - saved >= CHECKPOINT_SECONDS:
                        checkpoint(so_far())
                        saved = time.monotonic()
                if no_helpers.is_set():
                    if checkpoint:
                        checkpoint(so_far())  # what had finished with a count is there for the rerun
                    break
                at_level = [rows[spec["file"]] for spec in plan if spec["level"] == level]
                say("  " + describe_level(level, at_level))
                if checkpoint:
                    checkpoint(so_far())
        except BaseException:
            # Ctrl-C, or an error in one replicate. The pool waits for the replicates in flight before the
            # step is left: they are not to be tried again, and none that waits is to be started.
            stopping.set()
            if checkpoint:
                with contextlib.suppress(Exception):
                    checkpoint(so_far())
            raise
    if no_helpers.is_set():
        if cut_short is not None:
            cut_short.set()
        say("EcoSim could not start one of its helper programs, so no replicate can give a result; the "
            "replicates that were left were not run. EcoSim said:\n" + helper_lines(helper_said or "")
            + "\n    The helper programs are those of the bin/ folder EcoSim is run in (ECOSIM_DIR); they must be "
              "built for this machine.")
    return [rows.get(spec["file"]) or _row(spec, fit_mode) for spec in plan]


def describe_level(level, rows, counted="ecotypes"):
    """One line for a level: its replicates' numbers of ecotypes (or of what else is counted), most frequent
    first, and the mode."""
    counts = [row["ecotype_count"] for row in rows if row.get("ecotype_count") is not None]
    genes = rows[0]["gene_count"] if rows else 0
    name = f"whole core genome ({genes:,} genes)" if level == ALL_GENES else f"{genes:,} gene{'s' if genes != 1 else ''}"
    if not counts:
        return f"{name}: no replicate of {len(rows)} gave a result"
    tally = Counter(counts).most_common()
    shown = ", ".join(f"{count} x{times}" for count, times in sorted(tally, key=lambda item: (-item[1], item[0]))[:6])
    more = f" and {len(tally) - 6} more" if len(tally) > 6 else ""
    failed = len(rows) - len(counts)
    # EcoSim demarcates all the same when its hill climb finds no fit; such a number is counted, and said.
    unfitted = sum(row.get("fit_ok") is False for row in rows if row.get("ecotype_count") is not None)
    return (f"{name}: {len(counts)} replicate{'' if len(counts) == 1 else 's'}, {counted} {shown}{more}; "
            f"mode {modal_count(counts)[0]}" + (f"; {failed} without a result" if failed else "")
            + (f"; no fit found for {unfitted}" if unfitted else ""))


def write_store(path, rows):
    """Save every replicate, with its ecotypes, one JSON object per line (gzip)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    try:
        # No time and no file name in the gzip header: the same replicates are the same bytes.
        with open(tmp, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as packed, \
                io.TextIOWrapper(packed, encoding="utf-8") as handle:
            for row in rows:
                handle.write(json.dumps(row, separators=(",", ":")) + "\n")
        tmp.replace(path)
    except BaseException:
        tmp.unlink(missing_ok=True)  # a full disk, a run that was stopped: no half-written file is left
        raise
    return path


def read_store(path):
    """The rows write_store saved; [] when there is no such file or it cannot be read (cut off, damaged,
    or not such a file at all)."""
    try:
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            rows = [json.loads(line) for line in handle if line.strip()]
    except (OSError, ValueError, EOFError, zlib.error):
        return []
    return rows if all(isinstance(row, dict) for row in rows) else []


def marks_a_chosen_replicate(counts_table):
    """True if this rarefaction_counts.csv marks a replicate as the chosen one: step 8 on the one tree wrote it,
    from the replicates it stored. False without the table, and for one that cannot be read as such a table.
    The mark is read as a spreadsheet program may have saved it again (TRUE, a byte-order mark before the
    first column)."""
    try:
        with open(counts_table, newline="", encoding="utf-8-sig") as handle:
            return any(str(row.get("chosen") or "").strip().lower() == "true" for row in csv.DictReader(handle))
    except (OSError, ValueError, csv.Error):
        return False


def write_counts_table(path, rows):
    """rarefaction_counts.csv: a row per replicate with the number of ecotypes it gave (none: no result).
    Written whole or not at all, as the store is: step 10 reads it, and a run can be stopped while it is written."""
    whole = Path(path)
    tmp = whole.with_name(whole.name + ".tmp")
    try:
        with open(tmp, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(COUNT_COLUMNS)
            for row in rows:
                writer.writerow(["" if row.get(column) is None else row.get(column) for column in COUNT_COLUMNS])
        tmp.replace(whole)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    return path


# The ecotype bootstrap (the lab's Figure 3): on the fixed tree, how often a group of genomes is demarcated as
# one ecotype in the runs of 500 genes. Those runs are the rarefaction's own, drawn without replacement. On one
# tree a gene subset changes only the alignment length EcoSim is told, so drawing with replacement would
# change little: what varies from run to run is mostly EcoSim's own random numbers.
BOOTSTRAP_GENES = 500
BOOTSTRAP_TABLE = "ecotype_bootstrap.csv"
BOOTSTRAP_COLUMNS = ["members", "size", "runs_as_ecotype", "runs", "share", "gene_count", "in_result"]


def bootstrap_level(rows, method=ECOSIM):
    """The drawn gene number the ecotype bootstrap is read from: BOOTSTRAP_GENES where it was drawn, else the
    largest gene number drawn (the whole core genome is no sample of genes). None where none was drawn."""
    drawn = {int(row["level"]) for row in rows if row["method"] == method and row["level"] != ALL_GENES}
    if not drawn:
        return None
    return BOOTSTRAP_GENES if BOOTSTRAP_GENES in drawn else max(drawn)


def ecotype_bootstrap(rows, method=ECOSIM, leave_out=None):
    """(gene number, runs with a result, Counter of frozenset(members) -> the runs in which those genomes were
    one ecotype), over the runs at bootstrap_level. leave_out: the file of a run not to count, the species'
    result where it is one of those runs (with --no-full-core): a result is not compared with itself. None
    where there is no such level or none of its runs has its ecotypes."""
    level = bootstrap_level(rows, method)
    if level is None:
        return None
    runs = [row["ecotypes"] for row in rows if row["method"] == method and row["level"] == str(level)
            and row.get("ecotype_count") is not None and row.get("ecotypes") and row["file"] != leave_out]
    if not runs:
        return None
    return level, len(runs), Counter(frozenset(members) for ecotypes in runs for members in ecotypes)


def write_bootstrap_table(path, rows, result_ecotypes, method=ECOSIM, leave_out=None):
    """BOOTSTRAP_TABLE: a line for every group of genomes that was one ecotype in a run of the bootstrap's
    gene number, and for every ecotype of the species' result (result_ecotypes: its lists of members), also
    one that no run had. The result's ecotypes come first, the others by how often they were found; members
    are joined with ";". leave_out: see ecotype_bootstrap. Written whole, as the counts table is. Returns
    (gene number, runs), or None where there are no such runs (then nothing is written and a table of an
    earlier run is removed)."""
    found = ecotype_bootstrap(rows, method, leave_out)
    whole = Path(path)
    if found is None:
        whole.unlink(missing_ok=True)
        return None
    level, runs, times = found
    result = [frozenset(members) for members in result_ecotypes]
    others = sorted((members for members in times if members not in set(result)),
                    key=lambda members: (-times[members], -len(members), sorted(members)))
    tmp = whole.with_name(whole.name + ".tmp")
    try:
        with open(tmp, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(BOOTSTRAP_COLUMNS)
            for members in result + others:
                writer.writerow([";".join(sorted(members)), len(members), times.get(members, 0), runs,
                                 f"{times.get(members, 0) / runs:.4f}", level, members in result])
        tmp.replace(whole)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    return level, runs


def read_bootstrap_table(path):
    """What BOOTSTRAP_TABLE holds: (gene number, runs, {frozenset(members): runs as one ecotype}), or None for
    a file that is not there or cannot be read as that table."""
    try:
        with open(path, newline="", encoding="utf-8-sig") as handle:
            lines = list(csv.DictReader(handle))
        levels = {(int(line["gene_count"]), int(line["runs"])) for line in lines}
        if len(levels) != 1:
            return None
        (level, runs), = levels
        return level, runs, {frozenset(line["members"].split(";")): int(line["runs_as_ecotype"]) for line in lines}
    except (OSError, KeyError, TypeError, ValueError, AttributeError, csv.Error):
        return None


def start_ecosim(ecosim_jar, ecosim_dir, runs_dir):
    """EcoSim's step runner for a rarefaction whose work folder is runs_dir, its program compiled and ready.
    EcoSimStepsError when it cannot be (no Java compiler, a jar the program does not compile against); the
    work folder is then as it was, also after Ctrl-C while the program compiles. Step 8 asks for it before it
    removes anything of an earlier run."""
    runs_dir = Path(runs_dir)
    try:
        return EcoSimSteps(ecosim_jar, ecosim_dir, runs_dir / "program")
    except BaseException:
        shutil.rmtree(runs_dir / "program", ignore_errors=True)
        with contextlib.suppress(OSError):
            runs_dir.rmdir()  # only when it is empty, as when this start made it
        raise


def _made_from(**files):
    """The SHA-256 of each of these files, by the name given (None for one that cannot be read)."""
    made = {}
    for name, path in files.items():
        try:
            made[name] = hashlib.sha256(Path(path).read_bytes()).hexdigest()
        except (OSError, TypeError):
            made[name] = None
    return made


def run_rarefaction(names_fasta, rooted_tree, manifest_path, out_dir, runs_dir, ecosim_jar, ecosim_dir,
                    replicates=DEFAULT_REPLICATES, fit_mode=None, threads=1, seed=42, say=print, steps=None):
    """
    Step 8 on one fixed tree: run every replicate of the manifest, choose the species' demarcation, give it
    its confidence intervals and save it and the replicates in out_dir.

    names_fasta: every genome's name, the outgroup first (steps/rarefaction.py writes it); rooted_tree: the
    full core-genome tree; runs_dir: a work folder, where an interrupted run's replicates are found again.
    They are gone on from only if they were made from this tree, these genomes and gene subsets, this
    EcoSim (its jar and the helper programs it starts, HELPER_PROGRAMS of ecosim_dir/bin) and with this
    fit_mode. fit_mode None: the way those replicates were run, and "each" where there are none.
    replicates: how often the whole core genome is run where the manifest lists no drawn gene number; else
    it is run as often as the largest of them has subsets (whole_core_runs).
    steps: EcoSim's step runner, where the caller has started it already (start_ecosim).
    Returns (rows, chosen, result): every replicate's row, the chosen one and the path of the species'
    result: full_core_genome_results.xml when the whole core genome was a level, else the chosen replicate's
    own <file>_results.xml. chosen and result are None when the largest gene number has no replicate with a
    result, and when EcoSim could not start a helper program, so that replicates were left without being
    run: nothing is chosen from a part of them, and the work folder stays as it is for the rerun.
    """
    out_dir, runs_dir = Path(out_dir), Path(runs_dir)
    runs_dir.mkdir(parents=True, exist_ok=True)
    steps = steps or start_ecosim(ecosim_jar, ecosim_dir, runs_dir)
    base = runs_dir / "ecosim_base.xml"
    ok, log = steps.prepare(names_fasta, rooted_tree, base)
    if not ok:
        say("EcoSim could not read the tree and the genome names:\n" + "\n".join(log.strip().splitlines()[-8:]))
        return [], None, None
    manifest = read_manifest(manifest_path)
    runs = whole_core_runs(manifest, replicates)
    if runs != replicates and any(row["file"] == FULL_CORE_NAME for row in manifest):
        say(f"The whole core genome is run {runs} times, as often as step 7 drew gene subsets for a gene number "
            f"(not {replicates}: the number of replicates is set when step 7 draws them).")
    plan = replicate_plan(manifest, runs)
    progress, results = runs_dir / "replicates_so_far.jsonl.gz", runs_dir / "results"
    # What an interrupted run left here is gone on from only if it was made from what this run reads. After
    # a tree that was built again, say, its replicates are the old tree's, and they do not belong in one
    # table with this run's. The same holds for another EcoSim, of which the helper programs are a part, and
    # for the other way of fitting, whose rows could not be used and whose result files would be in the way.
    helpers = Path(ecosim_dir).expanduser() / "bin" if ecosim_dir else None
    earlier = read_store(progress)
    if fit_mode is None:
        # Not given: "each", or the way the replicates an interrupted run left here were run, so that a start
        # at step 8 that does not repeat --rarefaction-fit once goes on from them.
        try:
            left = json.loads((runs_dir / MADE_FROM).read_text()).get("fit")
        except (OSError, ValueError, AttributeError):
            left = None
        fit_mode = left if earlier and left in FIT_MODES else "each"
        if fit_mode != "each":
            say(f"The replicates an interrupted run left here were run with --rarefaction-fit {fit_mode}: this start "
                "goes on that way (--rarefaction-fit each runs every replicate anew).")
    made_from = {**_made_from(tree=rooted_tree, genomes=names_fasta, gene_subsets=manifest_path, ecosim=ecosim_jar,
                              **{f"helper_{name}": helpers / name for name in HELPER_PROGRAMS if helpers}),
                 "fit": fit_mode}
    try:
        same = json.loads((runs_dir / MADE_FROM).read_text()) == made_from
    except (OSError, ValueError):
        same = False
    if earlier and not same:
        say("An interrupted run left replicates here that were made from another tree, other gene subsets or "
            "another EcoSim than this run's, or with the other --rarefaction-fit. None of them is used: every "
            "replicate is run.")
        earlier = []
    if not earlier:
        progress.unlink(missing_ok=True)
        shutil.rmtree(results, ignore_errors=True)
    (runs_dir / MADE_FROM).write_text(json.dumps(made_from))
    say(f"{len(plan)} EcoSim replicates on the full core-genome tree "
        + ("(each fitted anew and demarcated; no confidence intervals)" if fit_mode == "each"
           else "(one fit; each replicate reruns the demarcation)") + f", {max(1, threads)} at a time:")
    cut_short = threading.Event()
    rows = run_ecosim_replicates(steps, base.read_text(), plan, results, fit_mode, threads, done=earlier, say=say,
                                 checkpoint=lambda so_far: write_store(progress, so_far), cut_short=cut_short)
    if cut_short.is_set():
        # The replicates that were left were not run. No result is chosen from the ones an earlier run had
        # finished: the rerun, with helper programs that start, goes on from them.
        return rows, None, None
    chosen = choose_modal(rows, seed)
    if chosen is None:
        return rows, None, None
    for row in rows:
        row["chosen"] = row is chosen
    result = out_dir / (FULL_CORE_XML if chosen["level"] == ALL_GENES else f"{chosen['file']}_results.xml")
    picked = results / f"{chosen['file']}_results.xml"
    ok, log = steps.run("intervals", picked, result, threads=threads)
    if ok:
        # The intervals are those of the chosen replicate's fit, and its ecotypes are saved as they were.
        saved = parse_ecosim_xml(result)
        ok = bool(saved) and [sorted(ecotype["members"]) for ecotype in saved["ecotypes"]] == chosen["ecotypes"]
    if not ok:
        # The ecotypes are the chosen replicate's own; only the intervals of its fit are missing.
        say("Warning: EcoSim's confidence intervals could not be computed for the chosen result, which is "
            "saved without them. Its ecotypes are not affected.")
        shutil.copy2(picked, result)
    else:
        without = [name for name in ("npop", "omega", "sigma") if saved[f"{name}_ci"] == (None, None)]
        if without:
            say(f"EcoSim gave no confidence interval for {', '.join(without)}; the result is saved without.")
    write_store(out_dir / STORE, rows)
    return rows, chosen, result


def _tree_text(xml_path):
    """The tree an EcoSim result holds, as it is written there; None when it cannot be read."""
    try:
        tree = ET.parse(xml_path).getroot().find("phylogeny/tree")
    except (OSError, ET.ParseError):
        return None
    return None if tree is None else tree.get("value")


def rows_from_result_files(folder, manifest_path=None, own_trees=None):
    """The replicates of a run that saved each as an EcoSim result file in the folder (EcoSim's own command
    line: with a tree per replicate, and in every run from before the replicates were stored): the same rows
    as the store's, so that the same table and figure can be made.

    own_trees: True when every replicate is known to have run on a tree of its own (fit OWN_TREE). Left
    out, the results say it themselves: where all of them hold one and the same tree, the replicates
    shared it and each was fitted anew, which is the fit "each"."""
    stated = {}
    if manifest_path and Path(manifest_path).exists():
        stated = {row["file"]: row for row in read_manifest(manifest_path)}

    def number(name, column):
        try:
            return int(stated[name][column])
        except (KeyError, TypeError, ValueError):
            return None

    rows, trees = [], set()
    for xml_file in sorted(Path(folder).glob("*_results.xml")):
        gene_count, trial = replicate_key(xml_file.name)
        if gene_count == "":
            continue
        name = xml_file.name[:-len("_results.xml")]
        if gene_count == "full":
            spec = {"file": name, "level": ALL_GENES, "gene_count": number(FULL_CORE_NAME, "gene_count"),
                    "trial": 1, "alignment_bp": number(FULL_CORE_NAME, "alignment_bp")}
        else:
            spec = {"file": name, "level": str(int(gene_count)), "gene_count": int(gene_count),
                    "trial": int(trial), "alignment_bp": number(name, "alignment_bp")}
        rows.append(_row(spec, OWN_TREE, xml_file))
        if own_trees is None:
            trees.add(_tree_text(xml_file))
    if own_trees is False or (len(rows) > 1 and len(trees) == 1 and None not in trees):
        for row in rows:
            row["fit"] = "each"
    return rows


def other_method_rows(method, counts):
    """Rows for a method other than EcoSim: counts is [(replicate of the plan, number of clusters), ...]."""
    return [{"method": method, **spec, "fit": None, "ecotype_count": count, "criterion": None, "likelihood": None,
             "fit_ok": None, "npop": None, "omega": None, "sigma": None, "ecotypes": None}
            for spec, count in counts]
