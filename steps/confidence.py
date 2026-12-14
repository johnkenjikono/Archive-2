"""
How far to trust each output of a run, in plain words, from the facts of that run.

Reads an EcoSim output folder (and the species folder above it) and writes into it:
  CONFIDENCE.md         the run as a whole, then one entry per output file present, then one note per
                        full-core ecotype
  confidence_notes.csv  the same, one row per output file and per ecotype: item, kind, level, reasons, note
and adds two columns, confidence and confidence_note, to the per-ecotype tables ecotype_support.csv and
ecotype_tree_support.csv (their other columns and their order are left as step 9 wrote them).

The interactive page (steps/interactive_tree.py) and the figures (steps/visualize_ecotypes.py) take their
banner, panel lines and captions from assess(), so every output says the same thing.

Levels: high, moderate, low, cannot say. There is no score. Each rule below either leaves a level alone
or caps it, the worst cap is the level, and every cap is reported with the numbers that triggered it.
"cannot say" is given when the files a judgement needs are not in the folder. A file that is a record
rather than an estimate (settings, timings, which genes were drawn) is listed as "record".

What is judged:
  the ecotypes as drawn   the number of ecotypes and where the tree is cut (EcoSim's fit, its own interval
                          for npop, the full-core run against this run's other EcoSim runs, repeats if any,
                          the size of the dataset)
  the tree                the tree builder's SH-like local support (not bootstrap) of the internal branches
  the rarefaction tables  what the sample runs can and cannot show (rarefaction_counts.csv, the support
                          tables of step 9 and ecotype_bootstrap.csv; steps/rarefaction_counts.py)
  each full-core ecotype  its clade's support, and how often the runs of 500 genes demarcated it (or, without
                          that table, how often the sample runs recovered it)
  niche outputs           the share of genomes with a label, and how thin the table is
What nothing here measures is listed too (recombination, how the genomes were sampled, and so on).

On the one tree (the default) the result a folder reports is itself one of the rarefaction's runs: one
replicate, picked at random among those of the largest gene number (the whole core genome, unless
--no-full-core) that gave the modal number of ecotypes. With --per-replicate-trees it is a full core genome
run of its own, which the sample runs are set beside.

  python steps/confidence.py Species_name/ecosim_output_core_gene_alignment [--replot]
"""
import csv
import datetime
import json
import os
import re
import statistics
import sys
import textwrap
from pathlib import Path

try:
    from steps.parsing import (parse_ecosim_xml, load_clone_map, reference_position, _adjusted_rand_index,
                               FULL_CORE_XML, WHOLE_CORE_LEVEL, WHOLE_CORE_SUPPORT)
    from steps.reroot_tree import branch_support_by_split, SUPPORT_WEAK, SUPPORT_STRONG
    from steps.rarefaction_counts import modal_count, COUNTS_TABLE, BOOTSTRAP_TABLE, STORE, OWN_TREE
except ImportError:  # run as a script: python steps/confidence.py
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    from steps.parsing import (parse_ecosim_xml, load_clone_map, reference_position, _adjusted_rand_index,
                               FULL_CORE_XML, WHOLE_CORE_LEVEL, WHOLE_CORE_SUPPORT)
    from steps.reroot_tree import branch_support_by_split, SUPPORT_WEAK, SUPPORT_STRONG
    from steps.rarefaction_counts import modal_count, COUNTS_TABLE, BOOTSTRAP_TABLE, STORE, OWN_TREE

REPORT_MD = "CONFIDENCE.md"
NOTES_CSV = "confidence_notes.csv"
OUTPUTS = (REPORT_MD, NOTES_CSV)
# The per-ecotype tables that get the two columns, and the columns.
ECOTYPE_TABLES = ("ecotype_support.csv", "ecotype_tree_support.csv")
COLUMNS = ("confidence", "confidence_note")
NOTES_COLUMNS = ("item", "kind", "level", "reasons", "note")
# The key under which a figure's caption is stored in the PNG itself, so that a later call can tell
# whether the caption printed on a figure is still the one the folder's facts give.
PNG_KEY = "Confidence"

HIGH, MODERATE, LOW, CANNOT_SAY, RECORD = "high", "moderate", "low", "cannot say", "record"
LEVELS = (HIGH, MODERATE, LOW, CANNOT_SAY)
_RANK = {HIGH: 0, MODERATE: 1, LOW: 2}

# --- The rules -------------------------------------------------------------------------------------
# Each constant is one rule's threshold, with why it is there. They are round numbers chosen to be
# explainable, not published cut-offs; change one and every output follows.

# EcoSim fits three parameters to how the tree's lineages merge with divergence. Under 50 unique sequences
# that curve has few points (moderate at best); under 20 it has almost none (low).
FEW_SEQUENCES, VERY_FEW_SEQUENCES = 50, 20
# EcoSim starts at a fit tolerance of 1.50x and loosens it (2.00x, then 5.00x) only while the fit has zero
# likelihood. A fit that ended at 1.50x or tighter was found at the first try; a looser one was not.
STRICT_CRITERIA = ("1.50x", "1.25x", "1.10x", "1.05x")
# EcoSim's own confidence interval for npop (the number of ecotypes), as a width relative to the number
# demarcated. Up to half the count: the count is known to about a quarter either way. Over twice the
# count: the interval says little more than "somewhere between a few and many".
NPOP_CI_TIGHT, NPOP_CI_WIDE = 0.5, 2.0
# With --per-replicate-trees the full-core run is one EcoSim run beside this run's sample runs.
# parsing.reference_position calls it coarser or finer when it lies outside the middle 90% of them; with
# fewer than 10 runs to compare with, being below or above all of them is too likely by chance to say.
# Also the fewest runs of a gene number from which its mode is read.
MIN_DRAWS = 10
# If the sample runs' ecotype counts range over more than half the full-core count, the cut level moves
# a lot from run to run on this tree.
DRAW_SPREAD_WIDE = 0.5
# Repeats of the whole-tree run (--subtree-ecosim makes them). Adjusted Rand index from which two
# demarcations are called the same, and below which different: steps/subtree_ecosim.py's own cut-offs.
REPEAT_ARI_SAME, REPEAT_ARI_DIFFERENT = 0.9, 0.6
# Whole-tree runs on identical input (the full-core run counted) needed before their agreement is taken to
# show that the result is reproducible. Two runs that agree can do so by chance: on real data, repeated
# runs gave 2 to 10 ecotypes (15 runs, Vibrio vulnificus) and 17 to 43 (7 runs, Legionella pneumophila).
# --subtree-ecosim makes 2 by default (its --repeats), so its default alone cannot lift this cap.
MIN_REPEATS = 5
# More than a fifth of the sample runs without a fit: the support values are mostly from failed fits.
FAILED_DRAWS_MANY = 0.2
# A sample that takes over a quarter of the usable genes shares, on average, over a quarter of its genes
# with any other sample of that size: such samples are not independent. (Matters only when each sample
# has a tree of its own; on the shared tree the genes drawn never reach EcoSim.)
POOL_SHARE_LARGE = 0.25
# The tree: well resolved when at least 80% of its internal branches have strong SH-like support (0.9 or
# more, reroot_tree.SUPPORT_STRONG); poorly when over 30% are weak (under 0.7, SUPPORT_WEAK).
TREE_STRONG_SHARE, TREE_WEAK_SHARE = 0.8, 0.3
# One ecotype: the share of sample runs that cut it exactly as the full-core run did. From 80% it is
# called a stable unit; under 50% most runs cut it differently.
ECOTYPE_STABLE, ECOTYPE_UNSTABLE = 0.8, 0.5
# Niche outputs: with labels for at least 70% of the genomes a table speaks for most of the sample;
# with under 50% it speaks for a minority, and which genomes have labels is not random.
LABELLED_ENOUGH, LABELLED_FEW = 0.7, 0.5
# The usual rule of thumb for a contingency table: an average of 5 genomes per cell. Below it Cramer's V
# is inflated by the many near-empty cells (the permutation p-value is not).
MEAN_CELL_MIN = 5

# What each other delimitation method reads, for the note on how independent of EcoSim it is.
METHOD_BASIS = {
    "gmyc": "the same rooted tree EcoSim was given",
    "treecluster": "the same rooted tree EcoSim was given",
    "mptp": "the same rooted tree EcoSim was given",
    "adaptml": "the same rooted tree EcoSim was given, plus the --niche habitat labels",
    "med": "the core alignment the tree was built from",
    "fastbaps": "the core alignment the tree was built from",
    "poppunk": "the genome assemblies themselves (k-mer distances), not the core alignment",
    "popcogent": "the genome assemblies themselves (pairwise genome alignments), not the core alignment",
}
NOT_INDEPENDENT = ("gmyc", "treecluster", "mptp", "adaptml")
# Step 10's figure of the rarefaction's counts (steps/visualize_ecotypes.COUNTS_FIGURE), one per method:
# rarefaction_ecotype_counts.png for EcoSim, rarefaction_ecotype_counts_<method>.png for MED and fastbaps.
COUNTS_FIGURE = "rarefaction_ecotype_counts"


# --- Small helpers ---------------------------------------------------------------------------------
def _pct(share):
    return f"{round(share * 100):d}%"


def _plural(n, word, plural=None):
    return f"{n:,} {word if n == 1 else plural or word + 's'}"


def _float(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if number == number and abs(number) != float("inf") else None


def _int(value):
    number = _float(value)
    return None if number is None else int(round(number))


def _bool(value):
    """True / False / None from a table cell or a parsed value."""
    if isinstance(value, bool):
        return value
    return {"true": True, "false": False}.get(str(value).strip().lower())


def _table(path):
    """The rows of a CSV as dicts; [] when the file is missing, empty or cannot be read."""
    try:
        with open(path, newline="", errors="replace") as handle:
            return list(csv.DictReader(handle))
    except (OSError, csv.Error):
        return []


def _json(path):
    try:
        loaded = json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return {}
    return loaded if isinstance(loaded, dict) else {}


def _sentence(text):
    text = text.strip()
    return text[:1].upper() + text[1:] + ("" if text.endswith((".", "?", "!")) else ".")


def _join(parts):
    parts = [str(p) for p in parts]
    return parts[0] if len(parts) == 1 else ", ".join(parts[:-1]) + " and " + parts[-1]


class Verdict:
    """A level and its reasons: starts at high, each cap can only lower it, the worst cap wins."""

    def __init__(self):
        self.caps = []      # (level, full sentence, a few words for a caption)
        self.favour = []    # facts that were checked and did not lower the level
        self.unknown = None  # set: the level is "cannot say", for this reason

    def cap(self, level, reason, short):
        self.caps.append((level, reason, short))

    def ok(self, fact):
        self.favour.append(fact)

    def cannot_say(self, reason):
        self.unknown = reason

    @property
    def level(self):
        if self.unknown:
            return CANNOT_SAY
        return max((level for level, _, _ in self.caps), key=_RANK.get, default=HIGH)

    @property
    def reasons(self):
        """The caps' sentences, the worst first; for "cannot say", why."""
        if self.unknown:
            return [self.unknown]
        return [reason for _, reason, _ in sorted(self.caps, key=lambda c: -_RANK[c[0]])]

    def short(self, limit=2):
        """A few words for a caption: the reasons that set the level, at most `limit` of them."""
        if self.unknown:
            return "the files needed are not in the folder"
        own = [short for level, _, short in self.caps if level == self.level]
        if not own:
            return "no rule lowered it"
        return "; ".join(own[:limit]) + (f"; {len(own) - limit} more" if len(own) > limit else "")

    def capped_by(self, other, what):
        """This level can be no better than `other`'s: the thing judged is built on what `other` judges.
        what: a plural phrase, "the ecotypes being compared"."""
        if other.level == CANNOT_SAY:
            self.cannot_say(f"{what} could not be judged ({other.reasons[0].rstrip('.')})")
        elif other.level != HIGH:
            self.cap(other.level, f"{what} are themselves {other.level} confidence ({other.short()})",
                     f"ecotypes {other.level}")


# --- The facts of a run ----------------------------------------------------------------------------
def _counts_rows(folder):
    """The Ecotype Simulation rows of rarefaction_counts.csv (steps/rarefaction_counts.COUNT_COLUMNS); [] without
    the table. A table saved again by a spreadsheet program is read too (a byte-order mark, TRUE for true)."""
    try:
        with open(folder / COUNTS_TABLE, newline="", encoding="utf-8-sig", errors="replace") as handle:
            rows = list(csv.DictReader(handle))
    except (OSError, csv.Error):
        return []
    return [r for r in rows if isinstance(r.get("method"), str) and r["method"].strip() == "ecosim"
            and str(r.get("level") or "").strip()]


def _chosen_row(rows):
    """The row of rarefaction_counts.csv that is the species' result (chosen True), or None."""
    return next((r for r in rows if str(r.get("chosen") or "").strip().lower() == "true"), None)


def _reference_xml(folder):
    """The result the plots and the page show: the full core genome's, else the replicate rarefaction_counts.csv
    marks as chosen (--no-full-core on the one tree), else the replicate with most genes."""
    full = folder / FULL_CORE_XML
    if full.exists():
        return full
    chosen = _chosen_row(_counts_rows(folder))
    if chosen and chosen.get("file") and (folder / f"{chosen['file']}_results.xml").exists():
        return folder / f"{chosen['file']}_results.xml"
    by_genes = [(int(m.group(1)), -int(m.group(2)), f) for f in folder.glob("*_results.xml")
                if (m := re.search(r"_g(\d+)_t(\d+)", f.name))]
    return max(by_genes)[2] if by_genes else None


def _ecosim_version(xml_path):
    try:
        with open(xml_path, errors="replace") as handle:
            found = re.search(r'<ecosim\b[^>]*\bversion="([^"]+)"', handle.read(600))
    except OSError:
        return None
    return found.group(1) if found else None


def _fit_facts(folder, result, summary_rows, reference_name):
    """How the reference result fitted, from its XML, else from its row of ecotype_summary.csv."""
    row = next((r for r in summary_rows if r.get("file") == reference_name), {})
    if result:
        lower, upper = result["npop_ci"]
        return {"known": True, "fit_ok": result["fit_ok"], "criterion": result["criterion"],
                "likelihood": _float(result["likelihood"]), "npop": _float(result["npop"]),
                "npop_low": _float(lower), "npop_high": _float(upper)}
    if not row:
        return {"known": False}
    return {"known": "fit_ok" in row or "criterion" in row, "fit_ok": _bool(row.get("fit_ok")),
            "criterion": row.get("criterion") or None, "likelihood": _float(row.get("likelihood")),
            "npop": _float(row.get("npop")), "npop_low": _float(row.get("npop_ci_lower")),
            "npop_high": _float(row.get("npop_ci_upper"))}


def _ecotypes_from_membership(folder, reference_name):
    """[{"number", "members"}] of the reference result from ecotype_membership.csv (members: the unique
    sequences EcoSim saw), for a folder whose XML files were not kept."""
    groups = {}
    for row in _table(folder / "ecotype_membership.csv"):
        if row.get("file") == reference_name and row.get("ecotype") and row.get("representative"):
            groups.setdefault(row["ecotype"], set()).add(row["representative"])
    return [{"number": _int(number) if _int(number) is not None else number, "members": sorted(members)}
            for number, members in groups.items()]


def _level_key(level):
    """A level of rarefaction_counts.csv as the facts key it: the number of genes drawn, or "all"."""
    level = str(level).strip()
    return WHOLE_CORE_LEVEL if level == WHOLE_CORE_LEVEL else _int(level)


def _level_name(level, genes=None):
    """"20 genes", "the whole core genome (2,950 genes)"."""
    if level == WHOLE_CORE_LEVEL:
        return "the whole core genome" + (f" ({genes:,} genes)" if genes else "")
    return _plural(level, "gene")


def _draw_facts(folder, n_full, params, is_full):
    """The rarefaction's EcoSim runs as rarefaction_counts.csv lists them (steps/rarefaction_counts.py), or None
    without that table. counts: {level: [number of ecotypes of each run with a result]}, the levels from the
    fewest genes to the whole core genome ("all").

    "picked": a row is marked chosen, so the result the folder reports is itself one of these runs (step 8 on
    the one tree), one of the modal ones at the largest gene number; "top", "mode", "with_mode" say which level
    and number that is and how many runs found it. Otherwise (--per-replicate-trees) the result is a full
    core genome run of its own, the runs are samples set beside it ("position"), and that run itself (level
    "all") is not among them."""
    rows = _counts_rows(folder)
    if not rows:
        return None
    chosen = _chosen_row(rows)
    if not chosen and not is_full:
        return None  # a replicate shown for want of a full core result: not judged against its own kind
    if not chosen:
        rows = [r for r in rows if _level_key(r["level"]) != WHOLE_CORE_LEVEL]
    fits = {str(r.get("fit") or "").strip() for r in rows} - {""}
    counted = [r for r in rows if _int(r.get("ecotype_count")) is not None and _level_key(r["level"]) is not None]
    if not counted:
        return None
    counts, genes = {}, {}
    for row in sorted(counted, key=lambda r: (_level_key(r["level"]) == WHOLE_CORE_LEVEL,
                                              _int(r["level"]) or 0, _int(r.get("trial")) or 0)):
        level = _level_key(row["level"])
        counts.setdefault(level, []).append(_int(row["ecotype_count"]))
        genes.setdefault(level, _int(row.get("gene_count")))
    if OWN_TREE in fits:
        shared, shared_from = False, "the table"
    elif fits:
        shared, shared_from = True, "the table"
    elif "shared_tree" in params or "start_step" in params:
        # --per-replicate-trees is recorded as shared_tree false; anything else is the default, one tree.
        shared, shared_from = params.get("shared_tree") is not False, "the run's settings"
    else:
        shared, shared_from = None, None
    fit_column = "fit_ok" in rows[0]
    all_counts = [c for values in counts.values() for c in values]
    facts = {"counts": counts, "genes": genes, "all": all_counts, "n": len(all_counts),
             "no_result": len(rows) - len(counted),
             "failed": sum(_bool(r.get("fit_ok")) is False for r in counted) if fit_column else None,
             "fit_recorded": fit_column, "shared_tree": shared, "shared_from": shared_from,
             # --rarefaction-fit once: one fit, and every other run only demarcated again with it
             "one_fit": "once" in fits, "picked": chosen is not None}
    if chosen:
        top = _level_key(chosen["level"])
        mode = modal_count(counts.get(top, []))
        facts.update(position=None, position_at={g: None for g in counts}, top=top,
                     mode=mode[0] if mode else _int(chosen.get("ecotype_count")),
                     with_mode=mode[1] if mode else 1, chosen_file=chosen.get("file"))
    else:
        position = lambda values: reference_position(n_full, values) if len(values) >= MIN_DRAWS else None  # noqa: E731
        facts.update(position=position(all_counts), position_at={g: position(v) for g, v in counts.items()})
    return facts


def _bootstrap_facts(folder, ecotypes):
    """{ecotype number: entry} from ecotype_bootstrap.csv (steps/rarefaction_counts.BOOTSTRAP_COLUMNS), in the
    shape of _support_facts: "exact" is the share of the runs of the bootstrap's gene number (500 genes, else
    the largest drawn) that demarcated exactly this ecotype's members as one ecotype, and "bootstrap" is
    (those runs, all those runs, the gene number)."""
    members = {frozenset(eco["members"]): str(eco["number"]) for eco in ecotypes}
    found = {}
    for row in _table(folder / BOOTSTRAP_TABLE):
        number = members.get(frozenset(filter(None, (row.get("members") or "").split(";"))))
        runs, total, g = _int(row.get("runs_as_ecotype")), _int(row.get("runs")), _int(row.get("gene_count"))
        if number is None or runs is None or not total or g is None:
            continue
        found[number] = {"gene_counts": [g], "exact": {g: runs / total}, "split": None, "lumped": None,
                         "mixed": None, "pieces": None, "bootstrap": (runs, total, g)}
    return found


def _support_facts(folder, ecotypes, trust):
    """{ecotype number: {"gene_counts", "exact": {level: share}, "split", "lumped", "mixed", "pieces"}} from
    ecotype_support.csv (support_g<N> per gene number, support_all for the whole core genome's other runs), for
    rows whose members are this result's (an earlier run's numbers mean other strains). The outcome maps are
    None unless the table has split_g<N>, lumped_g<N> and mixed_g<N> columns (step 9 of main writes none)."""
    members = {str(eco["number"]): set(eco["members"]) for eco in ecotypes}
    found = {}
    for row in _table(folder / "ecotype_support.csv") if trust else []:
        number = row.get("ecotype")
        if number not in members or set(filter(None, (row.get("members") or "").split(";"))) != members[number]:
            continue
        # (a row with more cells than the header has a None key: csv.DictReader's rest key)
        columns = {int(k[len("support_g"):]): k for k in row if isinstance(k, str)
                   and k.startswith("support_g") and k[len("support_g"):].isdigit()}
        columns = dict(sorted(columns.items()))
        if WHOLE_CORE_SUPPORT in row:
            columns[WHOLE_CORE_LEVEL] = WHOLE_CORE_SUPPORT
        if not columns:
            continue
        levels = list(columns)
        entry = {"gene_counts": levels, "exact": {g: _float(row[column]) or 0.0 for g, column in columns.items()}}
        numbered = [g for g in levels if g != WHOLE_CORE_LEVEL]
        has_outcomes = bool(numbered) and all(f"{kind}_g{g}" in row for kind in ("split", "lumped", "mixed")
                                              for g in numbered)
        for kind in ("split", "lumped", "mixed"):
            entry[kind] = {g: _float(row[f"{kind}_g{g}"]) or 0.0 for g in numbered} if has_outcomes else None
        entry["pieces"] = ({g: _float(row.get(f"pieces_g{g}")) for g in numbered} if has_outcomes else None)
        if has_outcomes:
            entry["gene_counts"] = numbered  # the outcomes are per gene number: judge those levels alone
            entry["exact"] = {g: entry["exact"][g] for g in numbered}
        found[number] = entry
    return found


def _tree_facts(folder):
    """The SH-like support values of the internal branches of full_core_tree_support.nwk, or None."""
    path = folder / "full_core_tree_support.nwk"
    if not path.exists():
        return None
    try:
        from Bio import Phylo
        values = list(branch_support_by_split(Phylo.read(str(path), "newick"))[0].values())
    except Exception:  # not a tree: nothing to read from it
        return None
    if not values:
        return None
    try:
        from steps.run_trees import tree_precision
        precision = tree_precision(path)
    except Exception:
        precision = None
    return {"branches": len(values), "strong": sum(v >= SUPPORT_STRONG for v in values),
            "weak": sum(v < SUPPORT_WEAK for v in values), "precision": precision}


def _repeat_facts(folder, result, xml_path):
    """Whole-tree EcoSim runs on the same tips (--subtree-ecosim repeats them into subtree_ecosim/):
    their ecotype counts and the mean adjusted Rand index between them, or None with fewer than two."""
    if not result:
        return None
    tips = {m for eco in result["ecotypes"] for m in eco["members"]}
    version = _ecosim_version(xml_path)
    runs = [result]
    for path in sorted((folder / "subtree_ecosim").glob("whole_tree*_results.xml")):
        other = parse_ecosim_xml(path)
        if other and other["ecotypes"] and {m for eco in other["ecotypes"] for m in eco["members"]} == tips:
            if _ecosim_version(path) != version and runs and runs[0] is result:
                runs = runs[1:]  # the full-core result is from another EcoSim: compare the repeats only
            runs.append(other)
    if len(runs) < 2:
        return None
    labels = [{m: eco["number"] for eco in run["ecotypes"] for m in eco["members"]} for run in runs]
    aris = [a for i, x in enumerate(labels) for y in labels[i + 1:] if (a := _adjusted_rand_index(x, y)) is not None]
    intervals = [(_float(run["npop_ci"][0]), _float(run["npop_ci"][1])) for run in runs]
    return {"counts": [len(run["ecotypes"]) for run in runs], "ari": statistics.mean(aris) if aris else None,
            "includes_reference": runs[0] is result,
            # When the folder's result is left out (another EcoSim version): that version, and the repeats'
            "reference_version": version, "repeat_version": _ecosim_version(sorted(
                (folder / "subtree_ecosim").glob("whole_tree*_results.xml"))[0]) if runs[0] is not result else version,
            # each run's own npop interval (those that have one), and how many of the runs found no fit
            "intervals": [pair for pair in intervals if None not in pair],
            "failed": sum(run.get("fit_ok") is False for run in runs)}


def _niche_facts(folder):
    """Labels per variable from genome_metadata.csv and the tests of ecotype_niche_association.csv."""
    rows = _table(folder / "genome_metadata.csv")
    if not rows:
        return None
    labelled = {}
    for variable in rows[0]:
        if variable in ("accession", "ecotype") or not isinstance(variable, str):
            continue
        labelled[variable] = sum(str(row.get(variable) or "").strip().lower() not in ("", "unknown") for row in rows)
    tests = {row.get("variable"): row for row in _table(folder / "ecotype_niche_association.csv")}
    return {"genomes": len(rows), "labelled": labelled, "tests": tests}


def _method_facts(folder, result, clones):
    """[(key, label, groups, adjusted Rand index with EcoSim over the tree's tips, path)] for the other
    delimitations that left a membership file, compared as the interactive page compares them."""
    try:
        from steps.interactive_tree import method_memberships, _tip_groups
    except Exception:
        return []
    found = []
    ecotype_of = {m: eco["number"] for eco in result["ecotypes"] for m in eco["members"]} if result else {}
    try:
        methods = method_memberships(folder)
    except Exception:
        return []
    for key, label, labels, path in methods:
        group_of, _ = _tip_groups(list(ecotype_of), clones, labels)
        ari = _adjusted_rand_index(ecotype_of, group_of) if ecotype_of else None
        found.append({"key": key, "label": label, "groups": len(set(labels.values())), "ari": ari,
                      "shared": len(ecotype_of.keys() & group_of.keys()), "path": Path(path)})
    return found


def gather(folder):
    """Everything the rules look at, read from the files of one EcoSim output folder. A fact is None
    (or an empty collection) when no file records it; nothing is guessed."""
    folder = Path(folder).resolve()
    base = folder.parent
    params = _json(base / "run_parameters.json")
    summary_rows = _table(folder / "ecotype_summary.csv")
    xml_path = _reference_xml(folder)
    result = parse_ecosim_xml(xml_path) if xml_path else None
    if result and not result["ecotypes"]:
        result = None
    if xml_path:
        reference = xml_path.name
    else:  # the XML files were not kept: what the tables say about the full core result
        named = {r.get("file") for r in summary_rows} | {r.get("file") for r in _table(folder / "ecotype_membership.csv")[:1]}
        reference = FULL_CORE_XML if FULL_CORE_XML in named or (folder / "ecotype_support.csv").exists() else None
    ecotypes = result["ecotypes"] if result else (_ecotypes_from_membership(folder, reference) if reference else [])
    clones = load_clone_map(folder / "clone_groups.csv")
    unique = sum(len(eco["members"]) for eco in ecotypes)
    genomes = sum(len(clones.get(m, [m])) for eco in ecotypes for m in eco["members"])
    is_full = reference == FULL_CORE_XML

    dataset = {}
    try:
        from steps.interactive_tree import dataset_summary
        dataset = dataset_summary(folder, tree_genomes=genomes or None, unique_sequences=unique or None,
                                  xml_path=xml_path, params=params)
    except Exception:  # the dataset line is a summary of other files: without it those facts are "not recorded"
        dataset = {}

    outgroup = result["outgroup"] if result else None
    tree_support = {row.get("ecotype"): row for row in _table(folder / "ecotype_tree_support.csv")} if is_full else {}
    return {
        "folder": folder, "base": base, "params": params,
        "species": params.get("species") or base.name.replace("_", " "),
        "reference": reference, "is_full_core": is_full, "has_xml": result is not None, "xml_path": xml_path,
        "ecotypes": ecotypes, "clones": clones, "unique": unique, "genomes": genomes,
        "outgroup": outgroup, "outgroup_downloaded": outgroup == "outgroup" if outgroup else None,
        "outgroup_name": params.get("outgroup") if outgroup == "outgroup" else outgroup,
        "fit": _fit_facts(folder, result, summary_rows, reference) if reference else {"known": False},
        "summary_rows": summary_rows,
        "draws": _draw_facts(folder, len(ecotypes), params, is_full) if ecotypes else None,
        "support": (_bootstrap_facts(folder, ecotypes) if is_full else {}) or _support_facts(folder, ecotypes, is_full),
        "tree_support": tree_support,
        "tree": _tree_facts(folder) if is_full else None,
        "repeats": _repeat_facts(folder, result, xml_path) if is_full else None,
        "dataset": dataset,
        "niche": _niche_facts(folder),
        "methods": _method_facts(folder, result, clones),
        "ecosim_version": _ecosim_version(xml_path) if xml_path else None,
    }


# --- Judging ---------------------------------------------------------------------------------------
def _medians(draws):
    """"sample-run medians 49, 48 and 31.5 at 1, 4 and 100 genes"."""
    sizes = list(draws["counts"])
    return (f"sample-run medians {_join(f'{statistics.median(draws['counts'][g]):g}' for g in sizes)} at "
            f"{_join(sizes)} gene{'' if sizes == [1] else 's'}")


def _position_reason(facts):
    """(level, sentence, short) for the full-core run against the sample runs, or None when it lies
    within them (or there are too few to say)."""
    draws, n_full = facts["draws"], len(facts["ecotypes"])
    spread = f"median {statistics.median(draws['all']):g}, range {min(draws['all'])} to {max(draws['all'])}"
    if draws["position"] == "coarser":
        more = sum(c > n_full for c in draws["all"])
        return (LOW, f"{more} of this run's {draws['n']} sample runs gave more ecotypes than the full-core run's "
                     f"{n_full} ({spread}): the full-core cut is unusually coarse, and it is the one every table "
                     "and figure shows", f"coarser than {more} of {draws['n']} sample runs")
    if draws["position"] == "finer":
        fewer = sum(c < n_full for c in draws["all"])
        return (LOW, f"{fewer} of this run's {draws['n']} sample runs gave fewer ecotypes than the full-core run's "
                     f"{n_full} ({spread}): the full-core cut is unusually fine, and it is the one every table "
                     "and figure shows", f"finer than {fewer} of {draws['n']} sample runs")
    parts = []
    for g, where in draws["position_at"].items():
        values = draws["counts"][g]
        if where == "coarser":
            parts.append(f"at {_plural(g, 'gene')} {sum(c > n_full for c in values)} of {len(values)} sample runs "
                         "gave more ecotypes")
        elif where == "finer":
            parts.append(f"at {_plural(g, 'gene')} {sum(c < n_full for c in values)} of {len(values)} gave fewer")
    if parts:
        return (MODERATE, f"the full-core run's {n_full} ecotypes lie outside the middle 90% of the sample runs at "
                          f"some sample sizes ({'; '.join(parts)}; {_medians(draws)}): where the tree is cut moves "
                          "with the sequence length EcoSim is told", "cut level moves with sample size")
    return None


def judge_run(facts):
    """The ecotypes as drawn: how far to trust the number of ecotypes and where the tree is cut."""
    v = Verdict()
    ecotypes, fit = facts["ecotypes"], facts["fit"]
    if not ecotypes:
        v.cannot_say("no EcoSim result with ecotypes was found in the folder (no result XML, and no "
                     "ecotype_membership.csv naming the full core result)")
        return v
    n = len(ecotypes)

    # The fit of the run every output shows
    if not facts["is_full_core"]:
        v.cap(MODERATE, f"there is no full core genome result: the ecotypes shown are those of one rarefaction "
                        f"replicate ({facts['reference']}), a sample of the core genes",
              "a replicate, not the full core")
    if not fit.get("known") or (fit.get("fit_ok") is None and not fit.get("criterion")):
        v.cannot_say("how well EcoSim fitted is not recorded here: the result XML is not in the folder and "
                     "ecotype_summary.csv has no fit_ok or criterion column (rerun step 9 with the XML files kept)")
        return v
    elif fit.get("fit_ok") is False:
        at = f" at the {fit['criterion']} tolerance" if fit.get("criterion") else ""
        likelihood = "" if fit.get("likelihood") is None else f" (likelihood {abs(fit['likelihood']):g}{at})"
        v.cap(LOW, f"EcoSim's fit of the full-core run failed{likelihood or at}: it found no parameters under which its "
                   "simulations resemble this tree, and still demarcated ecotypes from the last values it tried",
              "EcoSim fit failed")
    else:
        if fit.get("fit_ok") is None:
            v.cap(MODERATE, "the result states no likelihood, so whether EcoSim's fit succeeded is not known",
                  "fit not recorded")
        if fit.get("criterion") and fit["criterion"] not in STRICT_CRITERIA:
            v.cap(MODERATE, f"EcoSim found a fit only after loosening its tolerance from 1.50x to {fit['criterion']}"
                            + (", the loosest it has" if fit["criterion"] == "5.00x" else "")
                            + (f" (likelihood {fit['likelihood']:g})" if fit.get("likelihood") is not None else ""),
                  f"fit only at {fit['criterion']}")
        elif fit.get("criterion"):
            v.ok(f"EcoSim fitted at its starting tolerance ({fit['criterion']}"
                 + (f", likelihood {fit['likelihood']:g})" if fit.get("likelihood") is not None else ")"))
        low, high = fit.get("npop_low"), fit.get("npop_high")
        if low is None or high is None:
            v.cap(MODERATE, "EcoSim gave no confidence interval for npop (the number of ecotypes)",
                  "no npop interval")
        else:
            said = (f"EcoSim's own confidence interval for the number of ecotypes (npop) is {low:g} to {high:g}; the run "
                    f"demarcated {n}")
            # That interval is itself one run's: with whole-tree repeats in the folder, judge the widest
            # span their intervals cover, because the same input has given 3 to 3 in one run and 2 to 44 in
            # the next.
            others = (facts["repeats"] or {}).get("intervals") or []
            if len(others) > 1 and (min(a for a, _ in others), max(b for _, b in others)) != (low, high):
                low, high = min([low] + [a for a, _ in others]), max([high] + [b for _, b in others])
                said = (f"EcoSim's own confidence interval for the number of ecotypes (npop) differed between the "
                        f"{len(others)} whole-tree runs on identical input ({_join(f'{a:g} to {b:g}' for a, b in others)}), "
                        f"{low:g} to {high:g} taken together; the run demarcated {n}")
            width = (high - low) / n
            if high == low:
                # No better than no interval at all: the same input that gave 3 to 3 gave 2 to 44 in another run.
                v.cap(MODERATE, f"{said}. An interval of zero width is not precision: it says only that EcoSim's "
                                "search for the interval's ends did not move off its estimate, and it has been much "
                                "wider in another run on identical input"
                                + ("" if low <= n <= high else f". It does not contain the {n} ecotypes demarcated"),
                      f"npop interval of zero width ({low:g})")
            elif width > NPOP_CI_WIDE:
                v.cap(LOW, f"{said}. The interval is {width:.1f} times the count wide, so the fit hardly constrains "
                           "how many ecotypes there are", f"npop interval {low:g} to {high:g}")
            elif width > NPOP_CI_TIGHT:
                v.cap(MODERATE, f"{said}. The interval is {high - low:g} wide, {width:.1f} times the count",
                      f"npop interval {low:g} to {high:g}")
            else:
                # Not counted for the result: a narrow interval, or one of zero width, is not precision.
                v.ok(f"{said} (a narrow interval was not taken as evidence for the count: the interval changes from "
                     "run to run on identical input)")

    # The result against this run's other EcoSim runs
    draws = facts["draws"]
    if draws and draws["picked"]:
        # Step 8 on the one tree: the result is one of the rarefaction's runs (steps/rarefaction_counts.py).
        top = draws["top"]
        at_top = len(draws["counts"].get(top, [])) or 1
        same_input = " (runs on identical input)" if top == WHOLE_CORE_LEVEL else ""
        said = (f"the ecotypes shown are those of one rarefaction run, picked at random among the {draws['with_mode']} "
                f"of {at_top} runs of {_level_name(top, draws['genes'].get(top))}{same_input} that found the modal "
                f"number of ecotypes ({draws['mode']})")
        if draws["with_mode"] / at_top < 0.5:
            values = draws["counts"].get(top) or [draws["mode"]]
            v.cap(MODERATE, f"{said}; fewer than half the runs found that number (they ranged from "
                            f"{min(values)} to {max(values)})",
                  f"mode {draws['mode']} in {draws['with_mode']} of {at_top} runs")
        else:
            v.ok(said)
        modes = {g: _mode(values) for g, values in draws["counts"].items()}
        if len(set(modes.values())) > 1:
            v.cap(MODERATE, "the modal number of ecotypes has not settled across the gene numbers ("
                            + ", ".join(f"{m} at {_level_name(g)}" for g, m in modes.items()) + ")",
                  "mode differs between gene numbers")
        if at_top < MIN_DRAWS:
            v.cap(MODERATE, f"only {at_top} runs at the largest gene number, too few for a mode", "few runs")
        if draws["one_fit"]:
            v.cap(MODERATE, f"the {draws['n']} rarefaction runs share one fit (--rarefaction-fit once): every run but "
                            "the first only demarcated the tree again with it, so they differ only by the chance in "
                            "the demarcation, and their agreement on a number is not that of independent fits",
                  "runs reuse one fit")
    elif draws:
        position = _position_reason(facts)
        spread = (max(draws["all"]) - min(draws["all"])) / n
        if position:
            v.cap(*position)
        elif spread > DRAW_SPREAD_WIDE:
            v.cap(MODERATE, f"the ecotype count ranged from {min(draws['all'])} to {max(draws['all'])} across this "
                            f"run's {draws['n']} sample runs (the full-core run has {n}; {_medians(draws)})",
                  f"sample runs give {min(draws['all'])} to {max(draws['all'])}")
        else:
            v.ok(f"the full-core count of {n} lies within this run's {draws['n']} sample runs "
                 f"({min(draws['all'])} to {max(draws['all'])})")

    # Repeats
    repeats = facts["repeats"]
    if repeats and repeats["ari"] is not None:
        said = (f"the whole-tree EcoSim run was made {len(repeats['counts'])} times on identical input "
                f"({_join(repeats['counts'])} ecotypes; adjusted Rand index between them {repeats['ari']:.2f})")
        if repeats["ari"] < REPEAT_ARI_DIFFERENT:
            v.cap(LOW, f"{said}: the result is not reproducible from run to run", "repeat runs disagree")
        elif repeats["ari"] < REPEAT_ARI_SAME:
            v.cap(MODERATE, f"{said}: repeat runs agree only in part", "repeat runs agree in part")
        elif len(repeats["counts"]) < MIN_REPEATS:
            v.cap(MODERATE, f"{said}: they agree, but {len(repeats['counts'])} runs are too few to show how far "
                            f"EcoSim's results spread on this input (fewer than {MIN_REPEATS}; python -m "
                            f"steps.subtree_ecosim <this folder> --repeats {MIN_REPEATS} makes more)", f"only {len(repeats['counts'])} EcoSim runs, which agree")
        else:
            v.ok(said)
        if not repeats["includes_reference"]:
            # The result every table and figure shows is not one of the runs compared above.
            saved = (f"the result shown ({n} ecotypes) was saved by EcoSim {repeats['reference_version'] or 'of an unstated version'}"
                     f" and is not among the whole-tree repeat runs, which EcoSim "
                     f"{repeats['repeat_version'] or 'of another version'} made on the same tree")
            if not min(repeats["counts"]) <= n <= max(repeats["counts"]):
                v.cap(LOW, f"{saved}: its count lies outside theirs ({_join(repeats['counts'])}), so the version that "
                           "made the repeats does not reproduce it (rerun step 8 for a result from that version)",
                      "not reproduced by the EcoSim version of its repeats")
            else:
                v.cap(MODERATE, saved, "result from another EcoSim version than its repeats")
        if repeats.get("failed") and fit.get("fit_ok") is not False:
            v.cap(MODERATE, f"{repeats['failed']} of the {len(repeats['counts'])} whole-tree runs on identical input "
                            "found no fit", "a repeat run found no fit")
    elif draws and draws["picked"] and not draws["one_fit"]:
        pass  # the rarefaction runs are EcoSim runs of their own on this tree, the result among them: judged above
    else:
        v.cap(MODERATE, "the full-core result is a single EcoSim run. EcoSim's fit is a stochastic search, and "
                        "repeat runs on identical input can cut the tree differently; no repeat was made here "
                        "(--subtree-ecosim makes them)", "single EcoSim run, not repeated")

    # The dataset
    unique = facts["unique"]
    if unique < VERY_FEW_SEQUENCES:
        v.cap(LOW, f"only {unique} unique sequences went into EcoSim (fewer than {VERY_FEW_SEQUENCES}): too few "
                   "lineages for its three parameters to be estimated", f"{unique} unique sequences")
    elif unique < FEW_SEQUENCES:
        v.cap(MODERATE, f"only {unique} unique sequences went into EcoSim (fewer than {FEW_SEQUENCES})",
              f"{unique} unique sequences")
    dataset = facts["dataset"]
    if dataset.get("small_core"):
        v.cap(MODERATE, f"small core genome: {dataset['judged_core_genes']:,} {dataset['judged_core_is']}, fewer than "
                        f"{dataset['small_core_limit']:,}, so the tree's branch lengths rest on less sequence",
              "small core genome")
    tree = facts["tree"]
    if tree and tree["precision"] == "single":
        v.cap(MODERATE, "the tree was built in single precision, which writes every branch shorter than about "
                        "0.0005 substitutions per site at that length; EcoSim reads its clusters off the branch "
                        "lengths and tends to report too many ecotypes from such a tree", "single-precision tree")
    if facts["outgroup"] and facts["outgroup_downloaded"] is False:
        v.cap(MODERATE, f"the tree is rooted on {facts['outgroup']}, a sequence of the alignment itself rather than "
                        "a separately downloaded outgroup; whether it is a true outgroup is not recorded, and "
                        "EcoSim's clade-by-clade demarcation starts from the root", "no downloaded outgroup")
    elif not facts["outgroup"] and facts["has_xml"]:
        v.cap(MODERATE, "the result names no outgroup", "no outgroup")
    return v


def judge_tree(facts):
    """The tree: SH-like local support of its internal branches."""
    v = Verdict()
    tree = facts["tree"]
    if not tree:
        v.cannot_say("the tree with the builder's support values (full_core_tree_support.nwk) is not in the folder"
                     if facts["is_full_core"] else
                     "the support values are those of the full core genome's tree, and this result is not on it")
        return v
    strong, weak = tree["strong"] / tree["branches"], tree["weak"] / tree["branches"]
    said = (f"{tree['strong']} of the tree's {tree['branches']} internal branches ({_pct(strong)}) have SH-like local "
            f"support of {SUPPORT_STRONG} or more and {tree['weak']} ({_pct(weak)}) are below {SUPPORT_WEAK}")
    if weak > TREE_WEAK_SHARE:
        v.cap(LOW, said, f"{_pct(weak)} of branches weakly supported")
    elif strong < TREE_STRONG_SHARE:
        v.cap(MODERATE, said, f"{_pct(strong)} of branches strongly supported")
    else:
        v.ok(said)
    if facts["dataset"].get("small_core"):
        v.cap(MODERATE, f"small core genome ({facts['dataset']['judged_core_genes']:,} "
                        f"{facts['dataset']['judged_core_is']})", "small core genome")
    return v


def _mode(values):
    """The modal number of ecotypes, as step 8 takes it (the smallest of several that tie)."""
    return modal_count(values)[0]


def judge_rarefaction(facts, run):
    """The rarefaction tables and the support cells of the figures: what the sample runs can show."""
    v = Verdict()
    draws = facts["draws"]
    if not draws:
        v.cannot_say(f"{COUNTS_TABLE} is not in the folder (no sample runs were made or counted)")
        return v

    def levels(values):
        return _join([_level_name(g) for g in values])

    if draws["picked"]:
        # The counts are exact; what they, the support values and the bootstrap can be taken to show depends on
        # how the runs were made.
        if draws["one_fit"]:
            v.cap(MODERATE, f"the {draws['n']} rarefaction runs share one fit (--rarefaction-fit once): every run "
                            "but the first only demarcated the tree again with it, so they are not fits of their own "
                            "and differ only by the chance in the demarcation", "runs are not independent fits")
        v.cap(MODERATE, "every run was made on the one full core-genome tree, and EcoSim takes from a gene subset "
                        "only its sequence length. The counts, the support values and the bootstrap therefore show "
                        "how EcoSim's result varies with that length and from run to run on this tree, not whether "
                        "different genes support different trees (--per-replicate-trees would test that)",
              "samples share one tree")
        if draws["failed"]:
            share = draws["failed"] / draws["n"]
            v.cap(LOW if share > FAILED_DRAWS_MANY else MODERATE,
                  f"{draws['failed']} of the {draws['n']} rarefaction runs found no fit and are still counted",
                  f"{draws['failed']} runs without a fit")
        thin = [g for g, values in draws["counts"].items() if len(values) < MIN_DRAWS]
        if thin:
            v.cap(MODERATE, f"fewer than {MIN_DRAWS} runs at {levels(thin)}, too few for a mode",
                  "few runs per gene number")
        return v
    fit = facts["fit"]
    if fit.get("fit_ok") is False:
        v.cap(LOW, "every value compares the sample runs with the full-core ecotypes, and those come from a fit "
                   "that failed", "reference fit failed")
    if draws["position"] in ("coarser", "finer"):
        _, sentence, short = _position_reason(facts)
        v.cap(LOW, sentence + ". Support values then mostly record that mismatch: "
              + ("the sample runs split its larger ecotypes" if draws["position"] == "coarser"
                 else "the sample runs merge its smaller ecotypes"), short)
    if draws["one_fit"]:
        v.cap(MODERATE, f"the {draws['n']} sample runs share one fit (--rarefaction-fit once): they are not "
                        "independent fits, so agreement among them overstates how stable the ecotypes are",
              "sample runs are not independent fits")
    if draws["shared_tree"]:
        v.cap(MODERATE, f"every sample run cut the same full-core tree (per {draws['shared_from']}), and EcoSim was "
                        "told only each sample's sequence length. The values therefore show how stable the cut is "
                        "from run to run, not whether different genes give the same ecotypes "
                        "(--per-replicate-trees would test that)", "samples share one tree")
    elif draws["shared_tree"] is None:
        v.cap(MODERATE, "nothing in the folder records whether the sample runs shared the full-core tree or each had "
                        "a tree of its own, so what their agreement measures is not known", "tree sharing not recorded")
    else:
        pool = facts["dataset"].get("rarefaction_pool")
        heavy = [g for g in draws["counts"] if pool and g != WHOLE_CORE_LEVEL and g / pool > POOL_SHARE_LARGE]
        if heavy:
            v.cap(MODERATE, f"samples of {_join(heavy)} genes each take over {_pct(POOL_SHARE_LARGE)} of the {pool:,} "
                            "genes that could be drawn, so those samples share many genes and are not independent",
                  f"gene pool of {pool:,}")
    if draws["failed"]:
        share = draws["failed"] / draws["n"]
        v.cap(LOW if share > FAILED_DRAWS_MANY else MODERATE,
              f"{draws['failed']} of the {draws['n']} sample runs found no fit and are still counted in every value",
              f"{draws['failed']} sample runs without a fit")
    elif not draws["fit_recorded"]:
        v.cap(MODERATE, f"{COUNTS_TABLE} does not record whether each sample run's fit succeeded (rerun step 9)",
              "sample fits not recorded")
    thin = [g for g, values in draws["counts"].items() if len(values) < MIN_DRAWS]
    if thin:
        v.cap(MODERATE, f"fewer than {MIN_DRAWS} sample runs at {levels(thin)}, so a percentage there moves in "
                        f"steps of {_pct(1 / min(len(draws['counts'][g]) for g in thin))} or more", "few runs per sample size")
    return v


def _pooled(entry, kind, weights):
    values = entry[kind]
    total = sum(weights.get(g, 1) for g in entry["gene_counts"])
    return sum(values[g] * weights.get(g, 1) for g in entry["gene_counts"]) / total


def _ecotype_note(eco, facts, run):
    """(Verdict, sentence) for one full-core ecotype."""
    v = Verdict()
    number, members = eco["number"], eco["members"]
    unique = len(members)
    genomes = sum(len(facts["clones"].get(m, [m])) for m in members)
    size = _plural(genomes, "genome") + (f", {unique} unique" if unique != genomes else "")
    entry = facts["support"].get(str(number))
    clade = facts["tree_support"].get(str(number))
    if clade is not None and _int(clade.get("size")) != unique:
        clade = None  # an earlier run's table: its numbers mean other ecotypes
    parts = []

    # Its clade in the tree
    sh = _float(clade.get("sh_support")) if clade else None
    is_clade = _bool(clade.get("is_clade")) if clade else None
    if unique == 1:
        parts.append("one unique sequence, so it has no branch of its own whose support could be read")
        v.cap(MODERATE, "it rests on a single unique sequence", "one unique sequence")
    elif clade is None:
        parts.append("clade support not recorded")
        v.cap(MODERATE, "its clade's support is not recorded (no ecotype_tree_support.csv row)", "clade support not recorded")
    elif is_clade is False:
        parts.append("not a single clade in the tree")
        v.cap(LOW, "its members are not one clade of the tree", "not one clade")
    elif sh is None:
        parts.append("its branch has no support value (it holds the whole ingroup, or the builder gave none)")
        v.cap(MODERATE, "its branch has no support value", "no support value")
    else:
        word = "strong" if sh >= SUPPORT_STRONG else "moderate" if sh >= SUPPORT_WEAK else "weak"
        parts.append(f"clade support {sh:.2f} (SH-like, {word})")
        if sh < SUPPORT_WEAK:
            v.cap(LOW, f"its clade has weak SH-like support ({sh:.2f})", "weak clade support")
        elif sh < SUPPORT_STRONG:
            v.cap(MODERATE, f"its clade has moderate SH-like support ({sh:.2f})", "moderate clade support")

    # What the sample runs did with it
    draws = facts["draws"]
    if entry is None:
        if clade is None and unique > 1:
            v.cannot_say("neither its clade's support nor any rarefaction result for it is in the folder")
            return v, f"Ecotype {number} ({size}): nothing in the folder says how well supported it is."
        parts.append("no sample runs to say whether another run would cut it the same way")
        v.cap(MODERATE, "no rarefaction result says whether another run would cut it the same way", "cut not tested")
        conclusion = ""
    else:
        weights = {g: len(values) for g, values in draws["counts"].items()} if draws else {}
        exact = _pooled(entry, "exact", weights)
        boot = entry.get("bootstrap")
        by_g = entry["exact"]
        varies = max(by_g.values()) - min(by_g.values()) >= 0.5
        lo_g, hi_g = min(by_g, key=by_g.get), max(by_g, key=by_g.get)
        detail = (f" ({_pct(by_g[lo_g])} at {_level_name(lo_g)}, {_pct(by_g[hi_g])} at {_level_name(hi_g)})"
                  if varies else "")
        # The ecotype bootstrap (ecotype_bootstrap.csv): the rarefaction's own runs of 500 genes on the one tree
        runs_of = f"runs of {_plural(boot[2], 'gene')}" if boot else ""
        said = (f"demarcated as one ecotype in {boot[0]} of the {boot[1]} {runs_of} ({_pct(exact)})" if boot
                else f"sample runs cut it the same way in {_pct(exact)}{detail}")
        most = "about half the runs" if exact < 0.505 else "most runs"  # the middle band starts at 50%
        if boot:
            conclusion = (f"the {runs_of} nearly always demarcate it" if exact >= ECOTYPE_STABLE
                          else f"most {runs_of} demarcate this clade differently" if exact < ECOTYPE_UNSTABLE
                          else f"demarcated by most {runs_of}, not by the rest")
        elif entry["split"] is None:  # a table from before step 9 recorded what the other runs did
            conclusion = ("a stable unit in this run's cuts" if exact >= ECOTYPE_STABLE
                          else "most runs cut it differently" if exact < ECOTYPE_UNSTABLE
                          else f"kept as drawn by {most}, cut differently by the rest")
        else:
            split, lumped, mixed = (_pooled(entry, kind, weights) for kind in ("split", "lumped", "mixed"))
            pieces = sorted({p for g, p in entry["pieces"].items() if p and entry["split"][g] > 0})
            if split > 0.004:
                whole = sorted({int(p + 0.5) for p in pieces})  # a median of an even number of runs can end in .5
                k = ("several" if not whole else str(whole[0]) if len(whole) == 1 else f"{whole[0]} to {whole[-1]}")
                k = ("about " if whole and (len(whole) > 1 or whole != pieces) else "") + k
                said += f", split it into {k} smaller ecotypes in {_pct(split)}"
            if lumped > 0.004:
                said += f", merged it into a larger ecotype in {_pct(lumped)}"
            if mixed > 0.004:
                said += f", regrouped some of its genomes with outsiders in {_pct(mixed)}"
            others = [word for share, word in ((split, "split"), (lumped, "merged into a larger one")) if share > 0.004]
            if exact >= ECOTYPE_STABLE:
                conclusion = "a stable unit in this run's cuts"
            elif mixed >= 0.5:
                conclusion = "its membership itself changes from run to run"
            elif exact >= ECOTYPE_UNSTABLE:
                conclusion = f"kept as drawn by {most}, {' or '.join(others) if others else 'cut differently'} by the rest"
            elif split >= 0.5 and lumped + mixed < 0.005:
                conclusion = ("its genomes stay together and were never grouped with outsiders, but whether it is one "
                              "ecotype or several is unsettled")
            elif split >= 0.5:
                conclusion = "it is mostly cut finer: whether it is one ecotype or several is unsettled"
            elif lumped >= 0.5:
                conclusion = ("it is mostly absorbed whole into a larger ecotype: whether it is distinct from its "
                              "neighbours is unsettled")
            else:
                conclusion = "the cut around it is not stable: no single outcome holds in most runs"
        parts.append(said)
        which = runs_of if boot else "sample runs"
        if exact < ECOTYPE_UNSTABLE:
            v.cap(LOW, f"only {_pct(exact)} of the {which} "
                       + ("demarcated it" if boot else "cut it as the full-core run did"),
                  f"{'bootstrap' if boot else 'same cut in'} {_pct(exact)}{'' if boot else ' of runs'}")
        elif exact < ECOTYPE_STABLE:
            v.cap(MODERATE, f"{_pct(exact)} of the {which} "
                            + ("demarcated it" if boot else "cut it as the full-core run did"),
                  f"{'bootstrap' if boot else 'same cut in'} {_pct(exact)}{'' if boot else ' of runs'}")
        if draws and draws["one_fit"]:
            v.cap(MODERATE, "the rarefaction runs share one fit (--rarefaction-fit once)",
                  "sample runs are not independent fits")
    # Caps that come from the run, not from this ecotype: nothing in the parts above shows them, so the
    # line says them when they are what holds the level down.
    held = []
    if entry is not None and draws and draws["one_fit"]:
        held.append("the rarefaction runs share one fit (--rarefaction-fit once), so they are not independent "
                    "tests of it")
    if facts["fit"].get("fit_ok") is False:
        v.cap(MODERATE, "the full-core fit that drew it failed", "full-core fit failed")
        held.append("the full-core EcoSim fit that drew it failed")
    note = f"Ecotype {number} ({size}): " + "; ".join(parts) + (f". In short: {conclusion}" if conclusion else "") + "."
    if held and v.level == MODERATE:
        note += f" No higher than moderate because {_join(held)}."
    return v, note


# --- Output files ----------------------------------------------------------------------------------
def _niche_verdict(facts, run, variables, llm=False, tables=True):
    """How far a niche table for these variables can be trusted, with the numbers per variable."""
    v = Verdict()
    niche = facts["niche"]
    if not niche:
        v.cannot_say("genome_metadata.csv, which holds the labels, is not in the folder")
        return v
    v.capped_by(run, "the ecotypes being compared")
    if v.level == CANNOT_SAY:
        return v
    few, some, thin = [], [], []
    for variable in variables:
        if variable not in niche["labelled"]:
            continue
        labelled, total = niche["labelled"][variable], niche["genomes"]
        share = labelled / total if total else 0
        test = niche["tests"].get(variable) or {}
        said = f"{variable} is known for {labelled} of {total} genomes ({_pct(share)})"
        (few if share < LABELLED_FEW else some if share < LABELLED_ENOUGH else v.favour).append(said)
        groups, categories, with_data = (_int(test.get(k)) for k in ("ecotypes", "categories", "genomes_with_data"))
        if tables and groups and categories and with_data and with_data / (groups * categories) < MEAN_CELL_MIN:
            thin.append(f"{variable}: {with_data} labelled genomes over {groups} ecotypes x {categories} categories, "
                        f"{with_data / (groups * categories):.1f} per cell")
    if few:
        v.cap(LOW, "; ".join(few) + f": under {_pct(LABELLED_FEW)}, so the table speaks for a minority of the genomes, "
              "and which genomes have a label is not random", "labels for under half the genomes")
    if some:
        v.cap(MODERATE, "; ".join(some) + f": under {_pct(LABELLED_ENOUGH)}", "labels for part of the genomes")
    if thin:
        v.cap(MODERATE, "the table is thin (" + "; ".join(thin) + f"; under {MEAN_CELL_MIN} per cell), so Cramer's V is "
              "inflated by near-empty cells: go by the permutation p-value", "thin table")
    if llm:
        v.cap(MODERATE, "host and niche labels were assigned by Claude from free-text BioSample fields and were not "
                        "checked by hand", "labels not hand-checked")
    return v


def _fixed(level, reason, short=None):
    v = Verdict()
    if level == CANNOT_SAY:
        v.cannot_say(reason)
    elif level == HIGH:
        v.ok(reason)
    else:
        v.cap(level, reason, short or reason)
    return v


def _file_entries(facts, run, tree, rarefaction):
    """[(names, what it is, Verdict or None for a record, extra sentence)] for the output files present."""
    folder, base = facts["folder"], facts["base"]
    plots = folder / "ecotype_plots"
    stem = Path(facts["reference"]).stem if facts["reference"] else None
    entries = []

    def present(directory, *patterns):
        return sorted({p for pattern in patterns for p in directory.glob(pattern) if p.is_file()})

    def add(paths, what, verdict, extra=""):
        if paths:
            entries.append({"paths": paths, "what": what, "verdict": verdict, "extra": extra})

    def same_as(verdict, what):
        v = Verdict()
        v.caps, v.favour, v.unknown = list(verdict.caps), list(verdict.favour), verdict.unknown
        v.inherits = what
        return v

    draws, fit = facts["draws"], facts["fit"]
    picked = bool(draws and draws["picked"])
    chosen = (f"One of the {len(draws['counts'].get(draws['top'], []))} runs of "
              f"{_level_name(draws['top'], draws['genes'].get(draws['top']))} on the one tree, picked at random among "
              f"those that gave the modal number of ecotypes ({draws['mode']}), with EcoSim's confidence intervals "
              "added afterwards." if picked else "")
    add(present(folder, FULL_CORE_XML), "EcoSim's result for the full core genome: the ecotypes every table and "
        "figure shows", same_as(run, "the ecotypes as drawn"), chosen)
    reference = folder / facts["reference"] if facts["reference"] and facts["reference"] != FULL_CORE_XML else None
    if reference and reference.exists():
        add([reference], "the species' result (there is no full core genome result): the ecotypes every table and "
            "figure shows", same_as(run, "the ecotypes as drawn"), chosen)
    samples = [p for p in present(folder, "sim_*_results.xml") if p != reference]
    if samples:
        failed = ("" if not draws or draws["failed"] is None else f"; {draws['failed']} of them found no fit"
                  if draws["failed"] else "; all of them found a fit")
        entries.append({"paths": [folder / "sim_*_results.xml"], "count": len(samples),
                        "what": "EcoSim's result for each rarefaction sample", "verdict": same_as(rarefaction, "the rarefaction support values"),
                        "extra": f"Each is one EcoSim run of its own{failed}."})
    rows = facts["summary_rows"]
    if rows:
        bad = sum(_bool(r.get("fit_ok")) is False for r in rows) if "fit_ok" in rows[0] else None
        extra = ("The table has no fit_ok column (written before step 9 recorded it), so failed fits cannot be told "
                 "from it." if bad is None else "")
        if bad is not None:
            full_bad = any(r.get("file") == FULL_CORE_XML and _bool(r.get("fit_ok")) is False for r in rows)
            blank = sum(_bool(r.get("fit_ok")) is None for r in rows)
            if bad:
                extra = (f"{bad} of its {len(rows)} runs {'has' if bad == 1 else 'have'} fit_ok False (EcoSim found no "
                         "fit)" + (", the full-core run itself among them" if full_bad and bad > 1 else
                                   ": it is the full-core run itself, the one every table and figure shows" if full_bad
                                   else "")
                         + f"; {'it is' if bad == 1 else 'they are'} in the table like any other.")
            elif blank:
                extra = f"{len(rows) - blank} of its {len(rows)} runs have fit_ok True and none has False."
            else:
                extra = f"All {len(rows)} runs found a fit (fit_ok True)."
            if blank:
                extra += f" {_plural(blank, 'row')} of an EcoSim run state no fit_ok."
        add(present(folder, "ecotype_summary.csv"), "ecotype count, npop with its interval and the fit of every "
            "EcoSim run", same_as(run, "the ecotypes as drawn"), extra)
    add(present(folder, "ecotype_membership.csv"), "which genome is in which ecotype, for every run (clones "
        "take their representative's ecotype)", same_as(run, "the ecotypes as drawn"),
        "A genome's ecotype number is only as settled as that ecotype: see the per-ecotype notes.")
    clone_rows = _table(folder / "clone_groups.csv")
    if clone_rows:
        clone_rows = [r for r in clone_rows if r.get("member") != facts["outgroup"]]
        collapsed = sum(1 for r in clone_rows if r.get("member") != r.get("representative"))
        threshold = facts["params"].get("clone_threshold")
        add(present(folder, "clone_groups.csv"), "which genomes were collapsed into one representative before the tree",
            _fixed(HIGH, f"an exact count of differences in the core alignment: {collapsed} of {len(clone_rows)} genomes "
                         "were collapsed into another"
                         + (f" at a threshold of {threshold:g} of sites" if isinstance(threshold, (int, float)) else "")),
            "A clone carries its representative's ecotype by construction; that is an assumption, not a result.")

    add(present(folder, "ecotype_tree_support.csv"), "SH-like local support of each full-core ecotype's clade",
        same_as(tree, "the tree"),
        "These are the tree builder's SH-like local support values (0 to 1), not bootstrap percentages: each tests one "
        "branch against its nearest rearrangements only. A well-supported clade says the genomes belong together in "
        "the tree; it does not say the clade is one ecotype.")
    add(present(folder, "full_core_tree_support.nwk"), "the unrooted tree with the builder's support values",
        same_as(tree, "the tree"))
    add(present(base / "rerooted_trees", "*.nwk"), "the rooted tree EcoSim was given (support values dropped on rerooting)",
        same_as(tree, "the tree"))

    missing = (f" {draws['no_result']} of EcoSim's replicates gave no result and are not counted."
               if draws and draws["no_result"] else "")
    add(present(folder, COUNTS_TABLE, STORE),
        "the rarefaction: the number of ecotypes of every replicate, per gene number and method (EcoSim, and MED "
        "and fastbaps where they were run), the species' result marked as chosen; and every replicate with its "
        "ecotypes", same_as(rarefaction, "the rarefaction and bootstrap values"),
        "The numbers are exact counts over the runs; the level is about what they can be taken to show." + missing)
    boot = _table(folder / BOOTSTRAP_TABLE)
    genes = _int(boot[0].get("gene_count")) if boot else None
    add(present(folder, BOOTSTRAP_TABLE),
        f"the ecotype bootstrap: for each group of genomes, in how many of the rarefaction's runs of "
        f"{_plural(genes, 'gene') if genes else 'its largest drawn gene number'} on the one tree EcoSim demarcated it "
        "as one ecotype (the result's own ecotypes first, in_result)", same_as(rarefaction, "the rarefaction and bootstrap values"),
        "The runs are the rarefaction's own, of gene subsets drawn without replacement; the species' result is left "
        "out of its own count. It is not the tree's own support: ecotype_tree_support.csv has that.")
    add(present(plots, f"{COUNTS_FIGURE}*.png"), "the rarefaction figure: replicates per number of ecotypes, one "
        "panel per gene number (a figure per method; another method's counts its clusters)",
        same_as(rarefaction, "the rarefaction and bootstrap values"),
        "Only EcoSim's figure is judged here; another method's has no measure of how reliable its groups are.")
    add(present(folder, "rarefaction_comparison.csv", "rarefaction_by_gene_count.csv", "ecotype_support.csv"),
        "each sample run against the full-core ecotypes: per run, per gene number (with the modal number of "
        "ecotypes) and per ecotype (support_all: the whole core genome's other runs)",
        same_as(rarefaction, "the rarefaction support values"),
        "The numbers are exact counts over the runs; the level is about what they can be taken to show.")
    if (folder / "rarefaction_genes.csv").exists():
        pool, aligned = facts["dataset"].get("rarefaction_pool"), facts["dataset"].get("alignment_genes")
        extra = ""
        if pool is not None:
            extra = (f"Samples were drawn from {pool:,} genes"
                     + (f" of the {aligned:,} in the core alignment (the genes every genome has)" if aligned and pool < aligned else "")
                     + ".")
        add(present(folder, "rarefaction_genes.csv"), "which core genes went into each sample", None, extra)

    # Figures and the page
    if stem:
        add(present(plots, f"{stem}.png", f"{stem}_itol_colors.txt"), "the tree colored by ecotype (and the same "
            "colors for iTOL)", same_as(run, "the ecotypes as drawn"),
            f"Colors are the ecotypes as drawn; the node values are SH-like support (tree: {tree.level}).")
        add(present(plots, f"{stem}_pie.png"), "genomes per ecotype", same_as(run, "the ecotypes as drawn"),
            "Slice sizes also reflect which genomes NCBI happened to hold, not how common an ecotype is in nature.")
        add(present(plots, f"{stem}_summary.png", f"{stem}_tracks.png"), "the ecotypes beside what the sample runs did "
            "with each", same_as(rarefaction, "the rarefaction support values"),
            f"The ecotypes themselves: {run.level}. A cell is the share of one gene number's runs that recovered "
            "exactly this ecotype (all: the other runs of the whole core genome).")
        page = plots / f"{stem}_interactive.html"
        try:  # what the page itself says: its banner's level, if it has one (banner_html writes the class)
            on_page = re.search(r'<section id="confidence" class="conf-([a-z-]+)"', page.read_text(errors="replace"))
        except OSError:
            on_page = None
        rebuild = "rebuild it with `python steps/interactive_tree.py <this folder>`"
        add(present(plots, page.name), "the interactive tree with every method's groups",
            same_as(run, "the ecotypes as drawn"),
            f"This page was built before the assessment and says nothing about confidence: {rebuild}." if not on_page
            else f"Its banner still says {on_page.group(1).replace('-', ' ')}, from before the level changed: {rebuild}."
            if on_page.group(1).replace("-", " ") != run.level
            else "It carries this run-level statement as a banner, and a line per ecotype and per method.")
        shown = {f"{stem}.png", f"{stem}_pie.png", f"{stem}_summary.png", f"{stem}_tracks.png",
                 f"{stem}_itol_colors.txt", f"{stem}_interactive.html"}
        samples = [p for p in present(plots, "*.png", "*_itol_colors.txt", "*_interactive.html")
                   if p.name not in shown and not p.name.startswith(COUNTS_FIGURE)]
        if samples:
            entries.append({"paths": [plots / "sim_*"] if all(p.name.startswith("sim_") for p in samples) else samples,
                            "count": len(samples), "what": "figures of single rarefaction samples", "verdict": None,
                            "extra": "Each shows one sample run's ecotypes; confidence is assessed for the result the run "
                                     "reports, not for single samples."})

    # Optional analyses
    niche = facts["niche"]
    if niche:
        main = [v for v in ("host", "niche", "country", "year") if v in niche["labelled"]]
        add(present(folder, "genome_metadata.csv"), "host, niche, country and year of each genome (--niche)",
            _niche_labels_verdict(facts), "Country and year are read from the BioSample record as submitted.")
        ps = [f"{x} {p:g}" for x in main if (p := _float((niche["tests"].get(x) or {}).get("permutation_p"))) is not None]
        add(present(folder, "ecotype_niche_association.csv", *(f"ecotype_x_{x}.csv" for x in main)),
            "is ecotype associated with host, niche, country or year, and the genome counts behind each test",
            _niche_verdict(facts, run, main, llm=True),
            (f"Permutation p-values: {'; '.join(ps)}. " if ps else "")
            + "An association can also come from sampling: genomes from one study are often one lineage from one place.")
        raw = present(folder, "ecotype_x_raw_*.csv")
        if raw:
            shares = [niche["labelled"].get(p.stem[len("ecotype_x_"):], 0) / niche["genomes"] for p in raw]
            v = Verdict()
            v.capped_by(run, "the ecotypes being compared")
            if v.level != CANNOT_SAY:
                level = LOW if max(shares) < LABELLED_FEW else MODERATE
                v.cap(level, f"each raw BioSample field is filled in for {_pct(min(shares))} to {_pct(max(shares))} of the "
                             "genomes, in the submitters' own wording (the same thing can be spelled several ways)",
                      "raw fields are sparse")
            add(raw, "ecotype by each raw BioSample field: genome counts", v)
        add(present(folder, "method_niche_association.csv", "method_niche_crosstab.csv"),
            "every delimitation method against the same labels",
            same_as(_niche_verdict(facts, run, main, llm=True), "the tables of ecotype against each label"),
            "The methods are tested on the same genomes and labels, so they can be compared with each other; "
            "the level given is EcoSim's. A method with more, smaller groups gets a higher Cramer's V for that alone.")
    habitat = present(folder, "habitat_tree_*")
    if habitat:
        v = _niche_verdict(facts, run, [x for x in ("niche", "host") if niche and x in niche["labelled"]], llm=True)
        add(habitat, "which level of the tree, from the ecotypes up to the root, best matches habitat", v,
            "habitat_tree_summary.md has its own section on how far to trust it; read that first.")
    add(present(folder, "ecotype_ani.csv"), "average nucleotide identity within and between ecotypes (--ani)",
        same_as(run, "the ecotypes as drawn"),
        "The ANI values are FastANI measurements of the genomes; only the grouping into ecotypes carries the "
        "uncertainty above.")
    gene = present(folder, "gene_ecotype_association.csv", "ecotype_unique_genes.csv")
    if gene:
        v = Verdict()
        v.capped_by(run, "the ecotypes being compared")
        db = str(facts["params"].get("db") or "")
        extra = ("Gene presence is Panaroo's clustering of Bakta annotations; an ecotype of one or two genomes has "
                 "'unique' genes by chance alone.")
        if "light" in Path(db).name.lower():
            extra += " The genomes were annotated with Bakta's light database, whose gene names are less precise."
        add(gene, "accessory genes associated with ecotype, and genes found in one ecotype only (--gene-content)", v, extra)
    add(present(folder, "genome_sources.csv", "papers.csv"), "BioProject, submitter and linked papers per genome, "
        "with summaries (--papers)",
        _fixed(CANNOT_SAY, "nothing in the run checks these: the links are NCBI's own records, and the summaries were "
                           "written by Claude from each paper's PubMed record and were not checked against the papers"))
    for method in facts["methods"]:
        family = "treecluster" if method["key"].startswith("treecluster") else "med" if method["key"].startswith("med") else method["key"]
        ari = "not computed" if method["ari"] is None else f"{method['ari']:.2f}"
        add([method["path"]], f"{method['label']}'s groups ({method['groups']} groups)",
            _fixed(CANNOT_SAY, f"this run has no measure of how reliable {method['label']}'s groups are"),
            f"Adjusted Rand index with EcoSim's ecotypes: {ari} over {method['shared']} unique sequences. "
            f"{method['label']} reads {METHOD_BASIS.get(family, 'its own input')}"
            + (", so agreement with EcoSim is partly built in" if family in NOT_INDEPENDENT else "")
            + ". Agreement between methods is not evidence that either is right.")
    add(present(folder, "adaptml_genomes.csv", "adaptml_habitats.csv", "adaptml_run.json"),
        "AdaptML's habitats and populations (--adaptml)",
        _niche_verdict(facts, _fixed(HIGH, ""), ["niche"], llm=True, tables=False) if niche else _fixed(CANNOT_SAY, "genome_metadata.csv is not in the folder"),
        "AdaptML learns habitats from the niche labels, so it can be no better than they are; genomes without a "
        "label take no part.")
    subtree = present(folder, "subtree_ecosim_*")
    if subtree:
        verdicts = [r.get("verdict") for r in _table(folder / "subtree_ecosim_nodes.csv") if r.get("verdict")]
        tally = ", ".join(f"{verdicts.count(word)} {word}" for word in ("good", "usable", "poor") if word in verdicts)
        add(subtree, "EcoSim run again below each well-supported node (--subtree-ecosim)", None,
            (f"Its own verdicts for the {len(verdicts)} nodes run: {tally}. " if verdicts else "")
            + "subtree_ecosim_summary.md says how far to trust them; its repeats of the whole-tree run are what the "
              "run-level statement above uses.")
    # The other methods' own output beside their membership files (the membership files are entered above)
    add(present(folder, "gmyc_summary.csv", "gmyc_clusters.csv") + present(base, "med_output_*/med_summary.txt"),
        "GMYC's and MED's own summaries of their runs", None,
        "How far to trust the groups is said in the entry of each method's membership file.")
    raw = sorted(p for name in ("treecluster", "mptp", "fastbaps", "poppunk", "popcogent") if (p := folder / name).is_dir())
    if raw:
        entries.append({"paths": raw, "what": "each delimitation tool's output as it wrote it", "verdict": None,
                        "extra": "The groups read from it are in the tool's membership file, which has its own entry."})
    add(present(folder, "recombination_masking.csv", "recombination_predictions.gff", "recombination_per_branch.tsv"),
        "the recombination Gubbins predicted and step 4 masked (--mask-recombination)",
        _fixed(CANNOT_SAY, "nothing in the run checks Gubbins' predictions; masking removes the recombination it finds, "
                           "not necessarily all there is"))
    # Written into the species folder by step 3 (steps/gene_content_split.py); pangenome/ for a note put there by hand
    for where in (base, base / "pangenome"):
        note = where / "gene_content_note.txt"
        if not note.exists():
            continue
        try:
            found = re.search(r"^Confidence: (high|moderate|low)\. (.+)$", note.read_text(errors="replace"), re.M)
        except OSError:
            found = None
        add(present(where, "gene_content_note.txt", "gene_content_similarity.csv", "gene_content_groups.csv",
                    "gene_content_split.json"),
            "grouping of the genomes by gene content, from Panaroo's gene table: which genomes stand apart from the "
            "main group", _fixed(found.group(1), found.group(2).rstrip("."), "threshold sensitivity") if found else None,
            "The level is the note's own, and is about the threshold only (see the note).")
        break
    add(present(base, "run_parameters.json", "step_timings.csv", "sampled_accessions.json", "outgroup.json"),
        "the run's settings, software versions, timings, the genomes drawn and the outgroup", None)
    add(present(base, "fastani.tsv"), "FastANI's identity for each pair of genomes (--ani; ecotype_ani.csv is made from it)",
        None, "Measurements, not judged here.")
    add(present(base / "pangenome", "gene_presence_absence.csv", "gene_presence_absence.Rtab",
                "gene_presence_absence_roary.csv", "summary_statistics.txt", "core_gene_counts.csv", "dataset_counts.json"),
        "Panaroo's pangenome tables and the core-gene counts", None,
        "Panaroo's output as it wrote it; not judged here.")
    return entries


def _niche_labels_verdict(facts):
    niche = facts["niche"]
    v = Verdict()
    total = niche["genomes"]
    shares = {x: niche["labelled"][x] / total for x in ("host", "niche", "country", "year") if x in niche["labelled"] and total}
    said = "; ".join(f"{x} known for {niche['labelled'][x]} of {total} genomes ({_pct(s)})" for x, s in shares.items())
    llm = [s for x, s in shares.items() if x in ("host", "niche")]
    v.cap(LOW if llm and max(llm) < LABELLED_FEW else MODERATE,
          f"{said}. Host and niche were assigned by Claude from free-text BioSample fields and were not checked by "
          "hand; 'unknown' means the record did not say", "labels not hand-checked")
    return v


# --- The assessment --------------------------------------------------------------------------------
def _dataset_sentence(facts):
    d, parts = facts["dataset"], []
    if facts["genomes"]:
        parts.append(f"{facts['genomes']:,} genomes, {facts['unique']:,} unique sequences after clone collapsing")
        single = sum(len(eco["members"]) == 1 for eco in facts["ecotypes"])
        if single:
            parts.append(f"{single} of the {len(facts['ecotypes'])} ecotypes hold a single unique sequence")
    if d.get("judged_core_genes") is not None:
        parts.append(f"{d['judged_core_genes']:,} {d['judged_core_is']}")
    if d.get("alignment_bp") is not None:
        parts.append(f"a core alignment of {d['alignment_bp']:,} bp")
    pool, aligned = d.get("rarefaction_pool"), d.get("alignment_genes")
    if pool is not None:
        parts.append(f"{pool:,} genes usable for rarefaction" + (f" (of {aligned:,} in the alignment)" if aligned and pool < aligned else ""))
    if facts["outgroup"]:
        parts.append(f"rooted on the downloaded outgroup{' ' + str(facts['outgroup_name']) if facts['outgroup_name'] else ''}"
                     if facts["outgroup_downloaded"] else f"rooted on {facts['outgroup']}, a sequence of the alignment")
    return _sentence("The data: " + "; ".join(parts)) if parts else ""


def _not_assessed(facts):
    """What nothing in the folder measures, said for this run."""
    out = []
    params, d = facts["params"], facts["dataset"]
    if not facts["repeats"]:
        out.append("how much the ecotypes change when EcoSim is run again on the same input (no repeat was made)")
    if "mask_recombination" in params:
        if not params.get("mask_recombination"):
            out.append("recombination: it was not masked (--mask-recombination), and both the tree and EcoSim's model "
                       "assume the core genes share one history; high branch support on a concatenated alignment does "
                       "not rule it out")
    else:
        out.append("recombination (whether it was masked is not recorded)")
    listed, downloaded = d.get("assemblies_listed"), d.get("downloaded")
    if listed and downloaded:
        out.append(f"how well the genomes represent the species: {downloaded:,} were drawn at random from the {listed:,} "
                   "assemblies NCBI listed, which over-represent clinical and outbreak isolates for many species")
    else:
        out.append("how well the genomes represent the species (the sample is whatever assemblies were available)")
    out.append("assembly and annotation quality of the individual genomes")
    if d.get("judged_core_genes") is None:
        out.append("the size of the core genome (not recorded in this folder)")
    if facts["tree"] is None and facts["is_full_core"]:
        out.append("the tree's branch support (full_core_tree_support.nwk is not in the folder)")
    if facts["draws"] is None:
        out.append("whether another EcoSim run would cut the tree the same way (no rarefaction tables)")
    if facts["draws"] and facts["draws"]["shared_tree"]:
        out.append("whether different sets of genes give the same ecotypes (the sample runs all cut the full-core tree)")
    if not facts["niche"]:
        out.append("whether the ecotypes differ in habitat (no --niche labels in the folder)")
    out.append("whether the ecotypes are ecologically distinct populations: that is EcoSim's model, not something "
               "this run tests" + (" beyond the niche tables" if facts["niche"] else ""))
    return out


def _in_practice(facts, run, tree, ecotype_levels):
    """One or two sentences on what to rely on, chosen by the levels."""
    n = len(facts["ecotypes"])
    if run.level == CANNOT_SAY:
        return "Nothing can be said about the ecotypes from this folder as it is."
    counts = {level: sum(1 for x in ecotype_levels if x == level) for level in LEVELS}
    per_ecotype = (f"Of the {n} ecotypes, {counts[HIGH]} are high, {counts[MODERATE]} moderate and {counts[LOW]} low "
                   "confidence as units" + (f" ({counts[CANNOT_SAY]} cannot be judged)" if counts[CANNOT_SAY] else "")
                   + "; the notes at the end say which, and why.") if ecotype_levels else ""
    if run.level == HIGH:
        lead = "The number of ecotypes and where they are cut can be relied on as far as this run can show."
    elif tree.level in (HIGH, MODERATE) and run.level in (LOW, MODERATE):
        lead = ("Read the tree's well-supported clades as the firmer result and the ecotype boundaries as "
                + ("provisional" if run.level == LOW else "approximate")
                + f": the count of {n} could well be different in another run.")
    else:
        lead = f"Treat the count of {n} ecotypes and their boundaries as {'provisional' if run.level == LOW else 'approximate'}."
    return " ".join(filter(None, (lead, per_ecotype)))


def _caption(text, width=150):
    return "\n".join(textwrap.wrap(text, width))


def assess(folder):
    """The whole assessment of one EcoSim output folder, as a dict:

    facts         gather()'s facts
    run, tree, rarefaction   Verdicts (level, reasons, short())
    ecotypes      [{"number", "level", "reasons", "note"}] for the result's ecotypes, in its order
    files         [{"paths", "what", "verdict" (None for a record), "extra"}]
    not_assessed  [phrase]
    summary       the run-level paragraph's sentences
    captions      {"tree" | "pie" | "summary" | "tracks": one line for the figure}
    """
    facts = gather(folder)
    run = judge_run(facts)
    tree = judge_tree(facts)
    rarefaction = judge_rarefaction(facts, run)
    ecotypes = []
    if facts["is_full_core"]:
        for eco in facts["ecotypes"]:
            verdict, note = _ecotype_note(eco, facts, run)
            ecotypes.append({"number": eco["number"], "level": verdict.level, "reasons": verdict.reasons, "note": note})
    n = len(facts["ecotypes"])
    what = f"{n} ecotypes" if n else "the ecotypes"
    see = f"See {REPORT_MD}."
    drawn = f"Confidence in the {what} as drawn: {run.level} ({run.short()})."
    cells = f"Support cells: {rarefaction.level} ({rarefaction.short(1)})."
    captions = {"tree": _caption(f"{drawn} {see}"), "pie": _caption(f"{drawn} {see}", 110),
                "summary": _caption(f"{drawn} {cells} {see}", 150), "tracks": _caption(f"{drawn} {cells} {see}", 170)}
    return {"facts": facts, "run": run, "tree": tree, "rarefaction": rarefaction, "ecotypes": ecotypes,
            "files": _file_entries(facts, run, tree, rarefaction), "not_assessed": _not_assessed(facts),
            "in_practice": _in_practice(facts, run, tree, [e["level"] for e in ecotypes]),
            "dataset": _dataset_sentence(facts), "captions": captions}


def figure_captions(folder):
    """{figure kind: caption} for the figures of the result this folder's plots show, and that result's
    file name; ({}, None) when nothing can be assessed. Never raises and prints nothing: a caption must not
    stop a plot."""
    try:
        found = assess(folder)
        return found["captions"], found["facts"]["reference"]
    except Exception:  # quietly: the figures are then drawn without the line, and CONFIDENCE.md says why
        return {}, None


REPLICATE_CAPTION = (f"One rarefaction sample's ecotypes. Confidence is assessed for the result the run reports, "
                     f"not for single samples ({REPORT_MD}).")


# --- The interactive page --------------------------------------------------------------------------
def page_data(found):
    """What the interactive page shows: the banner's parts, a line per ecotype and a note per method."""
    facts, run = found["facts"], found["run"]
    methods = {}
    for method in facts["methods"]:
        family = ("treecluster" if method["key"].startswith("treecluster") else
                  "med" if method["key"].startswith("med") else method["key"])
        methods[method["key"]] = (
            f"Confidence: cannot say. This run has no measure of how reliable {method['label']}'s groups are. "
            f"{method['label']} reads {METHOD_BASIS.get(family, 'its own input')}"
            + (", so agreement with EcoSim is partly built in" if family in NOT_INDEPENDENT else "")
            + ". Agreement with EcoSim is not evidence that either is right.")
    shared = [m["label"] for m in facts["methods"] if any(m["key"].startswith(f) for f in NOT_INDEPENDENT)]
    compare = ("How far to trust this comparison: agreement between methods shows that they cut the same data alike, "
               "not that the groups are real. "
               + (f"{_join(shared)} read{'s' if len(shared) == 1 else ''} the same tree as EcoSim, so "
                  f"{'its' if len(shared) == 1 else 'their'} agreement with it is partly built in. " if shared else "")
               + f"EcoSim's own ecotypes are {run.level} confidence here ({run.short()}).")
    return {
        "level": run.level, "reasons": run.reasons[:4], "more": max(0, len(run.reasons) - 4),
        "favour": run.favour[:3], "not_assessed": found["not_assessed"],
        "in_practice": found["in_practice"].replace("the notes at the end say which, and why",
                                                    "click an ecotype for its level and why"),
        # False only when the sample runs are known to have had trees of their own (--per-replicate-trees)
        "shared_tree": (facts["draws"] or {}).get("shared_tree"),
        "tree": {"level": found["tree"].level, "reasons": found["tree"].reasons or found["tree"].favour},
        "ecosim": f"Confidence in these ecotypes as drawn: {run.level} ({run.short()}). The banner above and "
                  f"{REPORT_MD} give the reasons.",
        "methods": methods, "compare": compare,
        "ecotypes": {str(e["number"]): {"level": e["level"], "note": e["note"].split(": ", 1)[-1]} for e in found["ecotypes"]},
    }


def banner_html(page):
    """The run-level banner under the page's Dataset line, from page_data()."""
    import html
    esc = html.escape
    reasons = "".join(f"<li>{esc(_sentence(r))}</li>" for r in page["reasons"])
    if page["more"]:
        reasons += f"<li>{page['more']} more in {REPORT_MD}.</li>"
    favour = (" <span class=\"muted\">Checked, and did not lower it: " + esc("; ".join(page["favour"])) + ".</span>"
              if page["favour"] else "")
    tree = page["tree"]
    tree_line = (f"<b>The tree:</b> {esc(tree['level'])} ({esc(tree['reasons'][0].rstrip('.'))}; SH-like local "
                 "support, not bootstrap). " if tree["reasons"] else "")
    return (f'<section id="confidence" class="conf-{esc(page["level"]).replace(" ", "-")}" aria-label="Confidence">'
            f'<p><b class="head">How far to trust this</b><span class="level">{esc(page["level"])}</span> '
            f'for the ecotypes as drawn (the number of ecotypes and where the tree is cut).{favour}</p>'
            f'<details><summary>Why, and what was not assessed</summary><ul>{reasons}</ul>'
            f'<p>{tree_line}{esc(page["in_practice"])}</p>'
            f'<p class="muted">Not assessed by this run: {esc("; ".join(page["not_assessed"]))}.</p>'
            f'<p class="muted">Every output file has its own entry in {REPORT_MD}, beside the EcoSim results.</p>'
            '</details></section>')


# --- Writing ---------------------------------------------------------------------------------------
def _names(entry, folder):
    """How an entry's files are named in the report: relative to the EcoSim folder, or ../ for the species folder."""
    names = []
    for path in entry["paths"]:
        try:
            names.append(str(path.relative_to(folder)))
        except ValueError:
            names.append("../" + str(path.relative_to(folder.parent)))
    return names


def _group_name(names, count=None):
    if count:
        return f"`{names[0]}` ({count} files)"
    if len(names) > 4:
        return f"`{names[0]}` and {len(names) - 1} more like it"
    return ", ".join(f"`{name}`" for name in names)


def _png_caption(path):
    """The confidence caption stored in a figure when it was drawn; "" for none, None if it cannot be read."""
    try:
        from PIL import Image
        with Image.open(path) as image:
            return (getattr(image, "text", None) or image.info or {}).get(PNG_KEY, "")
    except Exception:
        return None


def _figure_state(found):
    """{figure path: "current" | "none" | "stale" | "unknown"}: is the caption on each figure the one the
    folder's facts give now?"""
    facts = found["facts"]
    if not facts["reference"]:
        return {}
    plots, stem = facts["folder"] / "ecotype_plots", Path(facts["reference"]).stem
    state = {}
    for kind, name in (("tree", f"{stem}.png"), ("pie", f"{stem}_pie.png"), ("summary", f"{stem}_summary.png"),
                       ("tracks", f"{stem}_tracks.png")):
        path = plots / name
        if path.exists():
            on_figure = _png_caption(path)
            state[path] = ("unknown" if on_figure is None else "none" if not on_figure
                           else "current" if on_figure == found["captions"][kind] else "stale")
    return state


def report_markdown(found, figures=None):
    """The text of CONFIDENCE.md."""
    facts, run, tree, rarefaction = found["facts"], found["run"], found["tree"], found["rarefaction"]
    folder = facts["folder"]
    n = len(facts["ecotypes"])

    def brief(verdict):
        """The one reason that most sets a level, in a few words, and how many more there are."""
        more = len(verdict.reasons) - 1
        return verdict.short(1).split("; ")[0] + (f"; {more} more below" if more > 0 and not verdict.unknown else "")

    lines = [f"# How far to trust these results: {facts['species']}", "",
             f"Written {datetime.datetime.now():%Y-%m-%d %H:%M} by `steps/confidence.py` from the files in this folder"
             + (f" (result judged: `{facts['reference']}`)." if facts["reference"] else "."),
             "",
             "Levels are **high**, **moderate**, **low** and **cannot say**. There is no score: each rule either leaves "
             "a level alone or caps it, the worst cap is the level, and every cap is listed with the numbers behind it. "
             "The rules and their thresholds are named constants at the top of `steps/confidence.py`. A *sample run* is "
             "one of the rarefaction's EcoSim runs: on a random subset of core genes, or on the whole core genome "
             "again.",
             "", "## In brief", "",
             f"- **The ecotypes as drawn{f' ({n})' if n else ''}: {run.level}** ({brief(run)}).",
             f"- **The tree: {tree.level}** ({brief(tree)}).",
             f"- **The rarefaction support values: {rarefaction.level}** ({brief(rarefaction)}).",
             "", found["in_practice"],
             "", "## The run as a whole", ""]

    def block(title, verdict):
        out = [f"**{title}: {verdict.level}.**"]
        if verdict.level == CANNOT_SAY:
            out.append(_sentence(verdict.reasons[0]))
        else:
            if verdict.reasons:
                out.append("What lowers it: " + " ".join(f"({i}) {_sentence(r)}" for i, r in enumerate(verdict.reasons, 1)))
            if verdict.favour:
                out.append("Checked, and did not lower it: " + "; ".join(verdict.favour) + ".")
        return " ".join(out)

    lines += [block(f"The ecotypes as drawn ({n} ecotypes: how many there are and where the tree is cut)" if n
                    else "The ecotypes as drawn", run), ""]
    if found["dataset"]:
        lines += [found["dataset"], ""]
    lines += [block("The tree (which genomes group together)", tree)
              + (" These are the tree builder's SH-like local support values, not bootstrap percentages."
                 if tree.level != CANNOT_SAY else ""), "",
              block("The rarefaction support values (what the sample runs did with each ecotype)", rarefaction), "",
              "**Not assessed by this run:** " + "; ".join(found["not_assessed"]) + ".", "",
              "## Each output file", "",
              "Paths are relative to this folder. A file that is a record of what was done, not an estimate, has no level.", ""]
    figures = figures or {}
    for entry in found["files"]:
        names = _names(entry, folder)
        verdict = entry["verdict"]
        text = f"- {_group_name(names, entry.get('count'))}: {entry['what']}. "
        if verdict is None:
            text += "*Record.* "
        elif getattr(verdict, "inherits", None):
            text += f"**{verdict.level}**, as for {verdict.inherits} above ({verdict.short()}). "
        else:
            text += f"**{verdict.level}**: " + " ".join(_sentence(r) for r in verdict.reasons or verdict.favour) + " "
            if verdict.reasons and verdict.favour and verdict.level != CANNOT_SAY:
                text += "Did not lower it: " + "; ".join(verdict.favour) + ". "
        text += entry["extra"]
        lines.append(text.rstrip())
    # Said once for all the figures, not in each one's entry
    states = {p.name: state for p, state in figures.items() if state in ("none", "stale", "unknown")}
    stale = sorted(states)
    if stale:
        lines += ["", f"The confidence line printed on {_join(stale)} is "
                  + ("missing or out of date" if any(state != "unknown" for state in states.values()) else "not readable")
                  + f": the figure{'s were' if len(stale) > 1 else ' was'} drawn before this assessment (redraw with "
                    "`python steps/confidence.py <this folder> --replot`)."]
    known = {p for entry in found["files"] for p in entry["paths"]}
    other = sorted(p.name for p in folder.iterdir() if p.is_file() and p not in known and p.name not in OUTPUTS
                   and not re.fullmatch(r"sim_.*_results\.xml", p.name) and not p.name.startswith("."))
    if other:
        lines += ["", "Files in this folder that this module does not know and did not judge: "
                  + ", ".join(f"`{name}`" for name in other) + "."]

    lines += ["", "## Each ecotype", ""]
    if not found["ecotypes"]:
        lines.append("No per-ecotype notes: " + ("there is no full core genome result in the folder."
                                                  if not facts["is_full_core"] else "no ecotypes were read."))
    else:
        draws = facts["draws"]
        boot = next((entry["bootstrap"] for entry in facts["support"].values() if entry.get("bootstrap")), None)
        tested = (f"the rarefaction's runs of {_plural(boot[2], 'gene')} demarcated as one ecotype ({BOOTSTRAP_TABLE})"
                  if boot else "this run's sample runs cut out exactly as the full-core run did")
        intro = ("The level is for the ecotype as a unit: whether another run would draw this same group. High means a "
                 f"clade with strong support that at least {_pct(ECOTYPE_STABLE)} of {tested}; it does not mean the "
                 "group is known to be ecologically distinct. Clade support is the tree builder's SH-like local "
                 "support (0 to 1), not the ecotype bootstrap.")
        if draws and draws["shared_tree"]:
            intro += (" Every sample run cut the same full-core tree, so a run can only cut an ecotype the same way, "
                      "split it into smaller ecotypes or merge it whole into a larger one.")
        if draws and draws["position"] in ("coarser", "finer"):
            intro += (f" The full-core cut is unusually {'coarse' if draws['position'] == 'coarser' else 'fine'} here, "
                      f"so {'its larger ecotypes are split' if draws['position'] == 'coarser' else 'its smaller ecotypes are merged'} "
                      "by most sample runs for that reason alone.")
        lines += [intro, ""]
        for eco in found["ecotypes"]:
            lines.append(f"- **{eco['level']}**. {eco['note']}")
    return "\n".join(lines) + "\n"


def notes_rows(found):
    """The rows of confidence_notes.csv: the run-level judgements, each output file, each ecotype."""
    facts, folder = found["facts"], found["facts"]["folder"]
    rows = []

    def row(item, kind, verdict, note=""):
        if verdict is None:
            rows.append({"item": item, "kind": kind, "level": RECORD, "reasons": "", "note": note})
        else:
            rows.append({"item": item, "kind": kind, "level": verdict.level,
                         "reasons": " | ".join(verdict.reasons or verdict.favour), "note": note})
    row("ecotypes as drawn", "run", found["run"], found["in_practice"])
    row("tree", "run", found["tree"], "SH-like local support, not bootstrap")
    row("rarefaction support", "run", found["rarefaction"])
    rows.append({"item": "not assessed", "kind": "run", "level": CANNOT_SAY,
                 "reasons": " | ".join(found["not_assessed"]), "note": ""})
    for entry in found["files"]:
        for name in _names(entry, folder):
            row(name, "file", entry["verdict"], " ".join(filter(None, (_sentence(entry["what"]), entry["extra"]))))
    for eco in found["ecotypes"]:
        rows.append({"item": f"ecotype {eco['number']}", "kind": "ecotype", "level": eco["level"],
                     "reasons": " | ".join(eco["reasons"]), "note": eco["note"]})
    return rows


def _annotate_table(path, by_ecotype):
    """Set the confidence columns of a per-ecotype table, leaving its other columns as they are. A row for
    an ecotype that was not judged (an earlier run's row) gets blanks. Returns True if the file was written."""
    try:
        with open(path, newline="") as handle:
            reader = csv.reader(handle)
            header = next(reader, None)
            rows = list(reader)
    except (OSError, csv.Error):
        return False
    if not header or "ecotype" not in header:
        return False
    keep = [i for i, name in enumerate(header) if name not in COLUMNS]
    key = header.index("ecotype")
    temp = Path(str(path) + ".tmp")
    with open(temp, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow([header[i] for i in keep] + (list(COLUMNS) if by_ecotype is not None else []))
        for line in rows:
            line = line + [""] * (len(header) - len(line))
            found = (by_ecotype or {}).get(line[key])
            extra = [] if by_ecotype is None else [found["level"], found["note"]] if found else ["", ""]
            writer.writerow([line[i] for i in keep] + extra)
    os.replace(temp, path)
    return True


def clear_confidence(folder):
    """Remove what write_confidence() wrote: the two files, and the two columns of the per-ecotype tables.
    The pipeline calls it before step 8 and step 9 replace the results the notes describe."""
    folder = Path(folder)
    for name in OUTPUTS:
        (folder / name).unlink(missing_ok=True)
    for name in ECOTYPE_TABLES:
        path = folder / name
        if path.exists():
            try:
                with open(path, newline="") as handle:
                    header = next(csv.reader(handle), [])
            except (OSError, csv.Error):
                continue
            if any(column in header for column in COLUMNS):
                _annotate_table(path, None)


def _replot(found, figures):
    """Draw again the figures whose caption is missing or out of date (only the kinds already there)."""
    from steps.visualize_ecotypes import plot_folder
    facts = found["facts"]
    folder, stem = facts["folder"], Path(facts["reference"]).stem
    plots = folder / "ecotype_plots"
    stale = {p.name for p, state in figures.items() if state in ("none", "stale")}
    if not stale or not facts["has_xml"]:
        return False
    clone_map = folder / "clone_groups.csv"
    plot_folder(str(folder), str(plots), clone_map_path=str(clone_map) if clone_map.exists() else None,
                trees=f"{stem}.png" in stale, pies=f"{stem}_pie.png" in stale,
                summary=f"{stem}_summary.png" in stale, tracks=f"{stem}_tracks.png" in stale,
                outgroup_info=facts["base"] / "outgroup.json")
    return True


def write_confidence(folder, replot=False):
    """Assess the folder and write CONFIDENCE.md, confidence_notes.csv and the per-ecotype columns.

    replot: draw again any figure whose printed confidence line is missing or no longer what the folder's
    facts give (after --subtree-ecosim has repeated the whole-tree run, for instance). Without it such a
    figure is left alone and its entry in the report says so.
    Returns the path of CONFIDENCE.md.
    """
    folder = Path(folder).resolve()
    found = assess(folder)
    figures = _figure_state(found)
    if replot and _replot(found, figures):
        figures = _figure_state(found)
    (folder / REPORT_MD).write_text(report_markdown(found, figures))
    with open(folder / NOTES_CSV, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=NOTES_COLUMNS)
        writer.writeheader()
        writer.writerows(notes_rows(found))
    if found["ecotypes"]:
        by_ecotype = {str(e["number"]): e for e in found["ecotypes"]}
        for name in ECOTYPE_TABLES:
            if (folder / name).exists():
                _annotate_table(folder / name, by_ecotype)
    return folder / REPORT_MD


def note_confidence(folder, replot=False):
    """write_confidence() for the pipeline: says what it saved, and a failure only warns, because the
    results the notes describe are already on disk. Returns the report's path or None."""
    try:
        if not Path(folder).is_dir():
            return None
        report = write_confidence(folder, replot=replot)
    except Exception as exc:
        print(f"Warning: could not write {REPORT_MD} ({exc}); the results themselves are unaffected.", file=sys.stderr)
        return None
    print(f"Confidence notes saved to {report} (and {NOTES_CSV})")
    return report


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ecosim_out_dir")
    parser.add_argument("--replot", action="store_true",
                        help="also draw again the figures whose confidence line is missing or out of date")
    parser.add_argument("--print", action="store_true", dest="show", help="print the report as well as saving it")
    args = parser.parse_args()
    report = write_confidence(args.ecosim_out_dir, replot=args.replot)
    print(f"Saved {report} and {report.parent / NOTES_CSV}")
    if args.show:
        print(report.read_text())
