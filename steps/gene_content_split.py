"""
Which genomes do not share the main group's gene content, and what to do with them.

After Panaroo (step 3) the gene presence/absence table says which gene family each genome carries.
This module groups the ingroup genomes by gene content, writes the grouping into the species folder,
and, with --split-gene-content, takes the genomes outside the main group out of the run and gives
every divergent group that is large enough a pipeline run of its own.

Measures (--gene-content-measure), all reported for every genome whichever one decides:
  core     (default) the share of the main group's core genes (in >= 95% of its genomes) that a genome
           carries. "Shares 90% of its gene content with the main group" read as genome against group.
  overlap  genes two genomes share / genes of the smaller one, pairwise.
  jaccard  genes two genomes share / genes either has, pairwise.
The pairwise measures count every accessory gene, and two ordinary strains of one species share only
80-93% of their genes by overlap (65-85% by Jaccard), so at 0.90 they cut a species into tens of
groups. The core measure asks only for the genes the group has in common and is what the threshold
of 0.90 was tried with on real runs (see the README).

Grouping. A tree of the genomes is built from their pairwise similarity (--gene-content-linkage,
average by default: one odd genome neither chains two groups together, as with single linkage, nor
breaks one apart, as with complete linkage). With a pairwise measure the tree is cut at the threshold.
With the core measure it is walked from the root: at each fork the two sides part, and each is walked in
turn, when the genomes of the smaller side carry under the threshold share of the larger side's core
genes and (where the smaller side has three genomes or more, so a core of its own) the larger side's
carry under the threshold of the smaller's; then any genome short of its own group's core is taken out.
The genomes left alone, parted singly at a fork or taken out, are grouped among themselves by the same walk, so a lineage that left one genome at
a time is one group again and unrelated genomes stay alone; among so few genomes a side of one or two
counts as a core too (its genes), which for two genomes is their overlap. Asking both ways keeps a sample that is mostly one clone, whose "core" is nearly its whole genome,
from sending every other strain away; the price is that a lineage that has only lost genes stays in. The largest group
is the main group, every other one is split_1, split_2, ... by size.

Assembly quality. A genome with fewer than 80% of the median number of genes is flagged as a likely
partial or low-quality assembly. Flagged genomes take no part in building the groups; afterwards each
joins the group it fits (at the threshold) or is listed as low_quality, which is never run on its own.
One that fits no group but is all but the same genome (Jaccard >= 0.95) as an unflagged one outside the
main group goes where that genome went: the 80% line is a hard one and can fall between two such genomes.

Files written into the species folder:
  gene_content_similarity.csv  one row per genome: gene count, flag, group, nearest neighbour, and its
                               similarity to the main group by all three measures
  gene_content_groups.csv      genome, group (main, split_N or low_quality), what happens to it, reason
  gene_content_note.txt        the threshold and measure, how many genomes are outside the main group,
                               how the grouping changes at 0.85 / 0.90 / 0.95, and a confidence statement
  gene_content_split.json      only once a split was acted on: the decision, so a rerun keeps to it

  python -m steps.gene_content_split pangenome/gene_presence_absence.Rtab --out some_folder
"""
import argparse
import copy
import csv
import gzip
import json
import math
import os
import shutil
import sys
from datetime import datetime
from pathlib import Path

import numpy as np

DEFAULT_THRESHOLD = 0.90
MEASURES = ("core", "overlap", "jaccard")
LINKAGES = ("average", "single", "complete")
SENSITIVITY_THRESHOLDS = (0.85, 0.90, 0.95)
CORE_FRACTION = 0.95        # a group's core genes: in at least this share of its genomes (Panaroo's default)
MIN_CORE_GENOMES = 3        # fewer genomes than this have no core to speak of: their "core" is a whole genome
LOW_GENE_FRACTION = 0.80    # fewer genes than this share of the median: a likely partial or poor assembly
# A flagged genome this alike (Jaccard, so in size as well as in genes: a fragment is never the twin of the
# genome it is a piece of) to an unflagged genome outside the main group follows it into its group.
TWIN_JACCARD = 0.95
# A divergent group gets its own run only with this many genomes. A rooted tree needs three ingroup tips
# before it has any topology to demarcate ecotypes on, and step 4 may still collapse clones among them.
MIN_SPLIT_GENOMES = 4
CLONAL_CORE = 0.90          # a main-group core over this share of the median genome: the group is nearly one clone
MAX_SPLIT_DEPTH = 2         # the species run is depth 0; a split run (1) may split once more (2), and no further
OUTGROUP = "outgroup"
MAIN, LOW_QUALITY = "main", "low_quality"

SIMILARITY_CSV = "gene_content_similarity.csv"
GROUPS_CSV = "gene_content_groups.csv"
NOTE_TXT = "gene_content_note.txt"
STATE_JSON = "gene_content_split.json"
MATRIX_BEFORE_SPLIT = "gene_presence_absence_before_split.Rtab.gz"
SPLIT_SUFFIX = "__split_"


# --- the table ---

def load_rtab(path):
    """Panaroo's gene_presence_absence.Rtab as (ingroup genomes in name order, genes x genomes 0/1 matrix).
    The outgroup's column is left out, and so are genes no ingroup genome has."""
    with open(path, newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)[1:]
        rows = [[cell != "0" and cell != "" for cell in row[1:]] for row in reader if row]
    keep = sorted((name, i) for i, name in enumerate(header) if name != OUTGROUP)
    genomes = [name for name, _ in keep]
    matrix = np.array(rows, dtype=np.float32).reshape(len(rows), len(header))[:, [i for _, i in keep]]
    return genomes, matrix[matrix.sum(axis=1) > 0]


def pairwise(matrix):
    """{"overlap": n x n, "jaccard": n x n} and the gene count of each genome. A genome without genes is
    similar to nothing."""
    counts = matrix.sum(axis=0)
    shared = matrix.T @ matrix
    with np.errstate(divide="ignore", invalid="ignore"):
        overlap = np.nan_to_num(shared / np.minimum.outer(counts, counts))
        jaccard = np.nan_to_num(shared / (np.add.outer(counts, counts) - shared))
    return {"overlap": overlap, "jaccard": jaccard}, counts


def core_genes(matrix, members):
    """Row mask of the genes in at least CORE_FRACTION of the given genomes (columns)."""
    need = math.ceil(CORE_FRACTION * len(members) - 1e-9)
    return matrix[:, members].sum(axis=1) >= need


def core_share(matrix, members, genomes):
    """For each of `genomes`, the share of the core genes of `members` that it carries (0 if there are none)."""
    core = core_genes(matrix, members)
    total = int(core.sum())
    if not total:
        return np.zeros(len(genomes))
    return matrix[core][:, genomes].sum(axis=0) / total


# --- the tree ---

def build_tree(similarity, items, linkage="average"):
    """Agglomerative clustering of `items` (indices into similarity). Returns the root node:
    {"members": [...], "height": similarity at which its two children joined, "children": (a, b)}.
    Ties go to the pair that comes first, so the result does not depend on anything but the input."""
    if linkage not in LINKAGES:
        raise ValueError(f"linkage must be one of {', '.join(LINKAGES)}")
    nodes = [{"members": [i], "height": 1.0, "children": None} for i in items]
    if not nodes:
        return None
    sim = similarity[np.ix_(items, items)].astype(float)
    np.fill_diagonal(sim, -np.inf)
    sizes = np.ones(len(items))
    alive = np.ones(len(items), dtype=bool)
    for _ in range(len(items) - 1):
        masked = np.where(alive[:, None] & alive[None, :], sim, -np.inf)
        a, b = divmod(int(masked.argmax()), len(items))
        height = float(masked[a, b])
        if linkage == "single":
            merged = np.maximum(sim[a], sim[b])
        elif linkage == "complete":
            merged = np.minimum(sim[a], sim[b])
        else:
            merged = (sim[a] * sizes[a] + sim[b] * sizes[b]) / (sizes[a] + sizes[b])
        sim[a, :] = sim[:, a] = merged
        sim[a, a] = -np.inf
        alive[b] = False
        sizes[a] += sizes[b]
        nodes[a] = {"members": nodes[a]["members"] + nodes[b]["members"], "height": height,
                    "children": (nodes[a], nodes[b])}
    return nodes[int(np.flatnonzero(alive)[0])]


def _walk(root, parts):
    """The groups left when every fork for which parts(node) is true is cut, and the forks that were cut."""
    groups, cuts, stack = [], [], [root] if root else []
    while stack:
        node = stack.pop()
        if node["children"] and parts(node):
            cuts.append(node)
            stack.extend(node["children"])
        else:
            groups.append(sorted(node["members"]))
    return groups, cuts


def _group_eligible(matrix, sims, eligible, threshold, measure, linkage, min_core=MIN_CORE_GENOMES):
    """Groups (lists of genome indices) of the unflagged genomes. min_core: the fewest genomes whose
    common genes are asked about as a core; 1 when the genomes are ones taken out of their groups."""
    if measure != "core":
        groups, _ = _walk(build_tree(sims[measure], eligible, linkage), lambda node: node["height"] < threshold)
        return groups

    def parts(node):
        larger, smaller = sorted(node["children"], key=lambda child: -len(child["members"]))
        if len(larger["members"]) < min_core:
            return False
        if float(np.median(core_share(matrix, larger["members"], smaller["members"]))) >= threshold:
            return False
        # And the other way round where the smaller side has a core of its own. The "core" of a side that is
        # one clone is nearly its whole genome, accessory genes included, and ordinary strains of the
        # species carry well under 90% of that; the clone carries all of theirs.
        return len(smaller["members"]) < min_core or \
            float(np.median(core_share(matrix, smaller["members"], larger["members"]))) < threshold

    groups, _ = _walk(build_tree(sims["overlap"], eligible, linkage), parts)
    final, removed = [], []
    for group in groups:  # a genome that came in on a fork that held may still be short of the group's core
        while len(group) >= MIN_CORE_GENOMES:
            share = core_share(matrix, group, group)
            short = [g for g, s in zip(group, share) if s < threshold]
            if not short or len(short) == len(group):
                break
            removed.extend(short)
            group = [g for g in group if g not in short]
        final.append(group)
    if min_core > 1 and len(final) > 1:
        # A genome that parted alone at a fork was only ever asked about against the larger side. It is one
        # of the genomes left alone too. (Not on the way back in here: those were just asked about.)
        removed += [group[0] for group in final if len(group) == 1]
        final = [group for group in final if len(group) > 1]
    if removed:
        # Not each alone: a lineage with fewer genes leaves its group one genome at a time, and is one group.
        # Grouped among themselves, from every group together and in index order (so whatever the order of
        # the table's columns), with the same walk. They are few, so a side of one or two genomes is asked
        # about as well: two genomes then stay together when one carries the threshold share of the other's
        # genes. It ends: from here on only genomes taken out of a group that keeps one are grouped again.
        final.extend(_group_eligible(matrix, sims, sorted(removed), threshold, measure, linkage, min_core=1))
    return final


def _fit(matrix, sims, genome, group, measure):
    """How well one genome fits a group: the share of the group's core it carries, or its mean similarity."""
    others = [g for g in group if g != genome]
    if not others:
        return None
    if measure == "core":
        if len(others) < MIN_CORE_GENOMES:
            return None
        return float(core_share(matrix, others, [genome])[0])
    return float(sims[measure][genome, others].mean())


def group_genomes(genomes, matrix, threshold=DEFAULT_THRESHOLD, measure="core", linkage="average",
                  sims=None, counts=None):
    """Group the genomes. Returns {"groups": {name: [genome index, ...]}, "low": {index, ...}, "twins":
    {flagged genome: the genome it followed}} with "main" first, then split_1, split_2, ... by size, then
    "low_quality" when a flagged genome fits no group."""
    if measure not in MEASURES:
        raise ValueError(f"measure must be one of {', '.join(MEASURES)}")
    if sims is None:
        sims, counts = pairwise(matrix)
    median = float(np.median(counts)) if len(counts) else 0.0
    low = {i for i in range(len(genomes)) if counts[i] < LOW_GENE_FRACTION * median}
    eligible = [i for i in range(len(genomes)) if i not in low]
    groups = _group_eligible(matrix, sims, eligible, threshold, measure, linkage)
    groups.sort(key=lambda group: (-len(group), genomes[group[0]]))
    unplaced, twins = [], {}
    placed_in = {g: n for n, group in enumerate(groups) for g in group}  # the unflagged genomes only
    for genome in sorted(low):
        fits = [(_fit(matrix, sims, genome, group, measure), -n) for n, group in enumerate(groups)]
        fits = [(fit, order) for fit, order in fits if fit is not None and fit >= threshold]
        twin = max(eligible, key=lambda j: (sims["jaccard"][genome, j], -j)) if eligible else None
        if fits and groups:
            groups[-max(fits)[1]].append(genome)
        elif twin is not None and sims["jaccard"][genome, twin] >= TWIN_JACCARD and placed_in[twin] != 0:
            # Never into the main group, which a genome is in by the threshold alone.
            groups[placed_in[twin]].append(genome)
            twins[genome] = twin
        else:
            unplaced.append(genome)
    named = {}
    for n, group in enumerate(groups):
        named[MAIN if n == 0 else f"split_{n}"] = sorted(group)
    if unplaced:
        named[LOW_QUALITY] = unplaced
    return {"groups": named, "low": low, "twins": twins}


# --- the analysis and its reports ---

def _fate(name, members):
    if name == MAIN:
        return "main run"
    if name == LOW_QUALITY:
        return "not run: likely low-quality assembly"
    if len(members) < MIN_SPLIT_GENOMES:
        return f"not run: fewer than {MIN_SPLIT_GENOMES} genomes"
    return "own run"


def analyse(rtab_path, threshold=DEFAULT_THRESHOLD, measure="core", linkage="average"):
    """Everything the reports say, from one presence/absence table. See write_reports for the files."""
    genomes, matrix = load_rtab(rtab_path)
    sims, counts = pairwise(matrix)
    median = float(np.median(counts)) if len(counts) else 0.0
    grouping = group_genomes(genomes, matrix, threshold, measure, linkage, sims, counts)
    groups, low = grouping["groups"], grouping["low"]
    main = groups.get(MAIN, [])
    group_of = {g: name for name, members in groups.items() for g in members}

    rows = []
    twins = grouping["twins"]
    # The core the grouping asks about: of the main group as it is, the genome itself included when it is a
    # member. (Leaving it out would give a number that the rule which keeps or removes a genome never used.)
    main_core = core_genes(matrix, main) if len(main) >= MIN_CORE_GENOMES else None
    for i, genome in enumerate(genomes):
        others = [j for j in range(len(genomes)) if j != i]
        nearest = max(others, key=lambda j: (sims["overlap"][i, j], -j)) if others else None
        rest = [j for j in main if j != i]
        to_main = {m: float(sims[m][i, rest].mean()) if rest else None for m in ("overlap", "jaccard")}
        to_main["core"] = None
        if main_core is not None:
            to_main["core"] = float(matrix[main_core, i].sum() / main_core.sum()) if main_core.any() else 0.0
        name = group_of[i]
        value = to_main[measure]
        shown = "" if value is None else f"{value:.3f}"
        what = "of the main group's core genes carried" if measure == "core" else f"mean {measure} with the main group"
        if name == MAIN:
            reason = f"main group: {shown or 'n/a'} {what} (threshold {threshold:g})"
        elif name == LOW_QUALITY:
            reason = (f"likely partial or low-quality assembly: {int(counts[i])} genes, "
                      f"{counts[i] / median:.0%} of the median {median:.0f}; {shown or 'n/a'} {what}")
        elif value is not None and value >= threshold:  # its group left at a fork, on the median of its genomes
            reason = f"{shown} {what}; its group as a whole is under the threshold {threshold:g}"
        else:
            reason = f"{shown or 'n/a'} {what}, under the threshold {threshold:g}"
        if i in twins:
            reason += (f"; low gene count ({int(counts[i])}, {counts[i] / median:.0%} of the median), in this group "
                       f"with {genomes[twins[i]]}, which it all but equals (Jaccard {sims['jaccard'][i, twins[i]]:.3f})")
        elif i in low and name != LOW_QUALITY:
            reason += f"; low gene count ({int(counts[i])}, {counts[i] / median:.0%} of the median) but fits this group"
        rows.append({
            "genome": genome, "genes": int(counts[i]),
            "genes_vs_median": round(counts[i] / median, 3) if median else "",
            "flag": "low_gene_count" if i in low else "",
            "group": name, "fate": _fate(name, groups[name]), "reason": reason,
            "nearest_neighbour": genomes[nearest] if nearest is not None else "",
            "nearest_overlap": round(float(sims["overlap"][i, nearest]), 4) if nearest is not None else "",
            "nearest_jaccard": round(float(sims["jaccard"][i, nearest]), 4) if nearest is not None else "",
            "core_share_of_main": "" if to_main["core"] is None else round(to_main["core"], 4),
            "mean_overlap_to_main": "" if to_main["overlap"] is None else round(to_main["overlap"], 4),
            "mean_jaccard_to_main": "" if to_main["jaccard"] is None else round(to_main["jaccard"], 4),
        })

    def outside(result):
        return {genomes[g] for name, members in result["groups"].items() if name != MAIN for g in members}

    sensitivity = []
    for t in sorted(set(SENSITIVITY_THRESHOLDS) | {threshold}):
        for m in MEASURES:
            if m != measure and t != threshold:
                continue
            other = grouping if (t, m) == (threshold, measure) else \
                group_genomes(genomes, matrix, t, m, linkage, sims, counts)
            sensitivity.append({"threshold": t, "measure": m, "outside_main": len(outside(other)),
                                "groups": len(other["groups"]), "main": len(other["groups"].get(MAIN, [])),
                                "outside": sorted(outside(other))})
    return {
        "threshold": threshold, "measure": measure, "linkage": linkage,
        "genomes": genomes, "median_genes": median, "rows": rows,
        "groups": {name: [genomes[g] for g in members] for name, members in groups.items()},
        "low_gene_count": sorted(genomes[g] for g in low),
        "twins": {genomes[g]: genomes[twin] for g, twin in sorted(twins.items())},
        "main_core_genes": int(core_genes(matrix, main).sum()) if main else 0,
        "sensitivity": sensitivity,
    }


def confidence(result):
    """(word, sentence) on how far the grouping depends on the threshold, from the sensitivity rows.
    high: the same genomes are outside the main group at every threshold tried. moderate: the same at
    the threshold on one side at least, or only a genome or two change. low: otherwise."""
    own = [row for row in result["sensitivity"] if row["measure"] == result["measure"]]
    sets = {row["threshold"]: set(row["outside"]) for row in own}
    here = sets.pop(result["threshold"])
    changes = {t: len(s ^ here) for t, s in sorted(sets.items())}
    if here and result["measure"] == "core" and result["main_core_genes"] > CLONAL_CORE * result["median_genes"]:
        return "low", (f"the main group's core ({result['main_core_genes']} genes) is over {CLONAL_CORE:.0%} of a "
                       f"genome ({result['median_genes']:.0f} genes), as when the sample is mostly one clone: its "
                       "accessory genes then count as core, and ordinary strains of the species can look divergent")
    if not any(changes.values()):
        return "high", ("the same genomes are outside the main group at every threshold tried ("
                        + ", ".join(f"{t:g}" for t in sorted([*changes, result["threshold"]])) + ")")
    said = "; ".join(f"at {t:g} " + (f"{n} genome(s) are on the other side" if n else "the grouping is the same")
                     for t, n in changes.items())
    few = max(2, round(0.02 * len(result["genomes"])))
    if min(changes.values()) == 0 or max(changes.values()) <= few:
        return "moderate", said + "; look at those genomes in gene_content_similarity.csv before relying on the split"
    return "low", said + ": the grouping follows the threshold more than a gap in the data"


def note_text(result, applied=None):
    """The text of gene_content_note.txt. applied: what was done about the groups, a sentence or None."""
    measure, threshold = result["measure"], result["threshold"]
    meaning = {
        "core": f"the share of the main group's core genes (in >= {CORE_FRACTION:.0%} of its genomes) a genome carries",
        "overlap": "genes two genomes share / genes of the smaller genome (overlap coefficient)",
        "jaccard": "genes two genomes share / genes either has (Jaccard)",
    }[measure]
    groups = result["groups"]
    outside = sum(len(members) for name, members in groups.items() if name != MAIN)
    splits = {name: members for name, members in groups.items() if name not in (MAIN, LOW_QUALITY)}
    word, why = confidence(result)
    lines = [
        "Gene-content grouping of the ingroup genomes (the outgroup is left out)",
        "",
        f"Measure: {measure} = {meaning}",
        f"Threshold: {threshold:g}   Linkage of the tree: {result['linkage']}",
        f"Genomes: {len(result['genomes'])}; median gene families per genome: {result['median_genes']:.0f}; "
        f"core genes of the main group: {result['main_core_genes']}",
        f"Main group: {len(groups.get(MAIN, []))} genomes. Outside it: {outside} genome(s) in "
        f"{len(groups) - 1} group(s).",
    ]
    for name, members in splits.items():
        lines.append(f"  {name}: {len(members)} genome(s), {_fate(name, members)}: {', '.join(members)}")
    if LOW_QUALITY in groups:
        lines.append(f"  low_quality: {len(groups[LOW_QUALITY])} genome(s) with under {LOW_GENE_FRACTION:.0%} of the "
                     f"median gene count that fit no group, never run on their own: {', '.join(groups[LOW_QUALITY])}")
    twins = result.get("twins", {})
    placed = [g for g in result["low_gene_count"] if g not in groups.get(LOW_QUALITY, []) and g not in twins]
    if placed:
        lines.append(f"Low gene count but kept in a group they fit: {', '.join(placed)}")
    if twins:
        lines.append(f"Low gene count, put with the genome each all but equals (Jaccard >= {TWIN_JACCARD:g}): "
                     + ", ".join(f"{g} with {twin}" for g, twin in twins.items()))
    if measure == "core":
        lines.append("core_share_of_main in gene_content_similarity.csv is the share of the main group's core genes "
                     "a genome carries, the core being that of the whole main group (the genome itself included "
                     "when it is a member), as the grouping counts it.")
    lines += ["", "Sensitivity (genomes outside the main group / number of groups):"]
    for row in result["sensitivity"]:
        mark = "  <- this run" if (row["threshold"], row["measure"]) == (threshold, measure) else ""
        lines.append(f"  {row['measure']:8s} {row['threshold']:.2f}: {row['outside_main']:4d} outside, "
                     f"{row['groups']:3d} group(s){mark}")
    lines += ["", f"Confidence: {word}. {why[0].upper()}{why[1:]}."]
    if outside:
        lines.append("The confidence is in the threshold only. Gene counts cannot tell a real difference in gene "
                     "content from an assembly problem: a genome with few genes may be a partial assembly or a "
                     "lineage with a smaller genome, and one with the usual number that lacks the core may be "
                     "divergent, contaminated or of another species. Check the genomes named above (assembly "
                     "statistics, ANI) before reading the groups as biology.")
    if measure != "core":
        lines.append("Note: pairwise measures count every accessory gene, and strains of one species commonly "
                     "share under 90% of their genes; compare the core rows above before acting on this.")
    lines += ["", applied or "Nothing was done about these groups: the run was not given --split-gene-content."]
    return "\n".join(lines) + "\n"


def write_reports(result, out_dir, applied=None):
    """Write the two tables and the note into out_dir; returns their paths."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    similarity = ["genome", "genes", "genes_vs_median", "flag", "group", "nearest_neighbour", "nearest_overlap",
                  "nearest_jaccard", "core_share_of_main", "mean_overlap_to_main", "mean_jaccard_to_main"]
    for name, fields in ((SIMILARITY_CSV, similarity), (GROUPS_CSV, ["genome", "group", "fate", "reason"])):
        with open(out_dir / name, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(result["rows"])
    (out_dir / NOTE_TXT).write_text(note_text(result, applied))
    return [out_dir / SIMILARITY_CSV, out_dir / GROUPS_CSV, out_dir / NOTE_TXT]


# --- acting on it: the pipeline's hooks ---

def _load_state(base_dir):
    try:
        state = json.loads((Path(base_dir) / STATE_JSON).read_text())
        return state if isinstance(state, dict) else {}
    except (OSError, ValueError):
        return {}


def _save_state(base_dir, state):
    path = Path(base_dir) / STATE_JSON
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(state, indent=2))
    os.replace(tmp, path)


def _record(base_dir, key, value):
    """Put key at the top of run_parameters.json, where the run describes itself. No record, no entry."""
    path = Path(base_dir) / "run_parameters.json"
    try:
        record = json.loads(path.read_text())
        record[key] = value
        path.write_text(json.dumps(record, indent=2))
    except (OSError, ValueError, TypeError):
        pass


def _settings(args):
    """(threshold, measure, linkage, act) from the command line. act: --split-gene-content was given."""
    asked = getattr(args, "split_gene_content", None)
    return (DEFAULT_THRESHOLD if asked is None else asked, getattr(args, "gene_content_measure", None) or "core",
            getattr(args, "gene_content_linkage", None) or "average", asked is not None)


def _ingroup(gff_files):
    return {Path(gff).stem for gff in gff_files} - {OUTGROUP}


def _child_folders(decision, taken_only=False):
    """The folders of a decision's split runs; taken_only: those that exist and hold something."""
    folders = [Path(child["folder"]) for child in (decision.get("children") or {}).values()]
    return [f for f in folders if not taken_only or (f.is_dir() and any(f.iterdir()))]


def check_split_request(base_dir, args, restarts, out=print):
    """Before the run does anything. Says so when --split-gene-content cannot have an effect in this run,
    and stops a run that would only fail at step 3, after the download and the annotation: one that starts
    the folder's record again (restarts) and may split, while the folders its split runs would be made in
    still hold the runs of the split recorded here for the earlier genomes."""
    if getattr(args, "split_gene_content", None) is None or getattr(args, "setup_only", False):
        return
    decision = _load_state(base_dir).get("decision")
    start, stop = getattr(args, "start_step", 1), getattr(args, "stop_step", 10)
    if stop < 3:
        out(f"Note: --split-gene-content does nothing in this run: the genomes are grouped after Panaroo (step 3), "
            f"and the run stops after step {stop}. Give it again to the run that includes step 3.")
        return
    if start >= 4 and not decision:
        out(f"Note: --split-gene-content does nothing in this run: the genomes are grouped after Panaroo (step 3), "
            f"which --start-step {start} skips, and this folder has no recorded split. Start at step 3 to split "
            "(it needs the annotations: --keep annotations).")
        return
    taken = _child_folders(decision, taken_only=True) if restarts and decision else []
    if taken:
        print(f"Error: this run starts {Path(base_dir).name} again with --split-gene-content, and the split recorded "
              f"there on {decision['decided']} has its runs in {', '.join(str(f) for f in taken)}. A new split would "
              "need those folder names for other genomes and could only stop at step 3, after the annotation. Move "
              "or rename those folders (they are not deleted for you), or run without --split-gene-content.",
              file=sys.stderr)
        sys.exit(1)


def forget_recorded_split(base_dir, out=print):
    """For a run that starts the folder's record again (from step 1, or at step 2 on genomes step 1 did not
    draw): the split recorded for the earlier run's genomes is not this run's, as its run_parameters.json
    and step timings are not. The decision leaves gene_content_split.json, where "superseded" keeps a line
    on it; the folders of its split runs are left alone and are no longer runs of this folder."""
    state = _load_state(base_dir)
    decision = state.pop("decision", None)
    if not decision:
        return
    folders = [str(folder) for folder in _child_folders(decision)]
    state.setdefault("superseded", []).append({
        "decided": decision.get("decided"), "genomes": len(decision.get("all_genomes", ())),
        "main": len(decision.get("main", ())), "split_runs": folders,
        "superseded": datetime.now().isoformat(timespec="seconds")})
    _save_state(base_dir, state)
    out(f"Gene content: this run starts {Path(base_dir).name} again, so the split recorded there on "
        f"{decision.get('decided')} (for {len(decision.get('all_genomes', ()))} genomes) no longer holds: the "
        f"genomes of this run are grouped afresh at step 3. "
        + (f"Its split run(s) are not deleted and are no longer runs of this folder: {', '.join(folders)}."
           if folders else "It had no split runs."))


def recorded_main_group(base_dir, gff_files, out=print):
    """Before Panaroo. In a folder that was split, the annotations of the main group and the outgroup only,
    so that a rerun of step 3 works on the genomes the split left. Stops the run when the genomes are not
    the ones the split was decided on: the split runs beside this folder hold the other half of that set.
    In a split run's own folder, also notes in run_parameters.json where the run came from."""
    base_dir = Path(base_dir)
    state = _load_state(base_dir)
    if state.get("split_from"):
        _record(base_dir, "split_from", state["split_from"])
    decision = state.get("decision")
    if not decision:
        return gff_files
    present, main = _ingroup(gff_files), set(decision["main"])
    if present == main:
        return gff_files
    if present == set(decision["all_genomes"]):
        out(f"Gene content: this folder was split on {decision['decided']} ({STATE_JSON}); Panaroo runs on the "
            f"{len(main)} genomes of its main group, not on the {len(present) - len(main)} taken out then.")
        return [gff for gff in gff_files if Path(gff).stem in main or Path(gff).stem == OUTGROUP]
    folders = ", ".join(child["folder"] for child in decision.get("children", {}).values()) or "none"
    print(f"Error: {base_dir} was split by gene content on {decision['decided']} for a different set of genomes "
          f"({len(decision['all_genomes'])} then, {len(present)} now, {len(present & set(decision['all_genomes']))} "
          f"in common), and its split runs ({folders}) hold genomes of that set. To group the genomes now here "
          f"from scratch, delete {base_dir / STATE_JSON} and those folders, then start again at step 3.",
          file=sys.stderr)
    sys.exit(1)


def _link_or_copy(src, dest):
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        return
    try:
        os.link(src, dest)  # the parent run deletes its own name for the file, not the file
    except OSError:
        shutil.copy2(src, dest)


def _prepare_child(base_dir, child_dir, origin, gffs, outgroup_gff):
    """Make the folder of a split run: the group's annotations (and the outgroup's) where step 3 looks for
    them, the outgroup's record, and a note of where the run comes from. Safe to repeat for the same group."""
    child_dir.mkdir(parents=True, exist_ok=True)
    for gff in gffs + ([outgroup_gff] if outgroup_gff else []):
        gff = Path(gff)
        _link_or_copy(gff, child_dir / "intermediate_bakta" / gff.stem / gff.name)
    info = Path(base_dir) / "outgroup.json"
    if outgroup_gff and info.exists():
        shutil.copy2(info, child_dir / "outgroup.json")
    ani = Path(base_dir) / "fastani.tsv"  # step 2's, which the split run does not repeat; --ani reads it
    if ani.exists() and not (child_dir / ani.name).exists():
        shutil.copy2(ani, child_dir / ani.name)
    state = _load_state(child_dir)
    state.update({"depth": origin["depth"], "split_from": origin})
    _save_state(child_dir, state)


def _child_conflict(child_dir, origin):
    """Why child_dir cannot take this group, or None. A folder is free, or already this very group's."""
    if not child_dir.exists() or not any(child_dir.iterdir()):
        return None
    earlier = _load_state(child_dir).get("split_from") or {}
    if earlier.get("parent_folder") == origin["parent_folder"] and set(earlier.get("genomes", ())) == set(origin["genomes"]):
        return None
    return f"{child_dir} already exists and is not the run of these genomes"


def split_by_gene_content(base_dir, panaroo_results, gff_files, args, species_name, out=print):
    """After Panaroo. Writes the grouping, and with --split-gene-content acts on it: prepares the folders
    of the split runs, records the decision, and returns the annotations Panaroo has to be run on again
    (the main group and the outgroup). Returns None when Panaroo's results stand as they are."""
    base_dir, results = Path(base_dir), Path(panaroo_results)
    rtab = results / "gene_presence_absence.Rtab"
    if not rtab.exists():
        return None
    threshold, measure, linkage, act = _settings(args)
    state = _load_state(base_dir)
    try:
        result = analyse(rtab, threshold, measure, linkage)
    except Exception as exc:  # a report on the genomes, never a reason to lose the Panaroo run
        print(f"Warning: gene-content grouping failed: {exc}", file=sys.stderr)
        return None
    groups = result["groups"]
    outside = sum(len(members) for name, members in groups.items() if name != MAIN)
    summary = {"threshold": threshold, "measure": measure, "linkage": linkage, "genomes": len(result["genomes"]),
               "outside_main": outside, "groups": len(groups), "confidence": confidence(result)[0]}

    decision = state.get("decision")
    if decision:
        # Panaroo has just run on the main group alone. Its tables are that group's, and the reports of
        # the split stay as the split wrote them: grouping these genomes again would split a second time.
        decision["main_group_check"] = summary
        _save_state(base_dir, state)
        if outside:
            out(f"Gene content: {outside} genome(s) of the main group are under {threshold:g} ({measure}) in its own "
                f"gene table. Not split again; the decision of {decision['decided']} stands.")
        return None

    if not result["genomes"]:
        return None
    depth = int(state.get("depth", 0))
    runnable = {name: members for name, members in groups.items() if _fate(name, members) == "own run"}
    main = groups.get(MAIN, [])
    refusal = None
    if not outside:
        applied = f"Every genome is in the main group at {threshold:g}: nothing to split."
    elif not act:
        applied = None
    elif depth >= MAX_SPLIT_DEPTH:
        refusal = (f"this run is itself a split of a split (depth {depth}), and runs are not split further "
                   f"than {MAX_SPLIT_DEPTH} levels")
    elif len(main) < MIN_SPLIT_GENOMES:
        refusal = f"the main group would be left with {len(main)} genome(s), fewer than {MIN_SPLIT_GENOMES}"
    gffs = {Path(gff).stem: Path(gff) for gff in gff_files}
    unannotated = [g for g in result["genomes"] if g not in gffs]
    if outside and act and not refusal and unannotated:
        refusal = (f"{len(unannotated)} genome(s) of the gene table have no annotation in this folder "
                   f"(first: {unannotated[0]}), and the runs are made from the annotations")
    if outside and act and not refusal:
        children = {}
        for name, members in runnable.items():
            child_dir = base_dir.parent / f"{base_dir.name}{SPLIT_SUFFIX}{name.split('_')[1]}"
            origin = {
                "parent_species": species_name, "parent_folder": str(base_dir), "group": name, "depth": depth + 1,
                "genomes": members, "threshold": threshold, "measure": measure, "linkage": linkage,
                "decided": datetime.now().isoformat(timespec="seconds"),
                "reason": next(row["reason"] for row in result["rows"] if row["genome"] == members[0]),
            }
            children[name] = (child_dir, origin)
            refusal = refusal or _child_conflict(child_dir, origin)
        if refusal:
            print(f"Error: cannot split by gene content: {refusal}. Move that folder away, or run without "
                  "--split-gene-content.", file=sys.stderr)
            sys.exit(1)
        for name, (child_dir, origin) in children.items():
            _prepare_child(base_dir, child_dir, origin, [gffs[g] for g in origin["genomes"]], gffs.get(OUTGROUP))
        with open(rtab, "rb") as src, gzip.open(base_dir / MATRIX_BEFORE_SPLIT, "wb") as dest:
            shutil.copyfileobj(src, dest)  # the table the decision was made on; Panaroo is about to replace it
        decision = {
            **summary, "decided": datetime.now().isoformat(timespec="seconds"),
            "all_genomes": result["genomes"], "main": main,
            "children": {name: {"species": f"{species_name}{SPLIT_SUFFIX}{name.split('_')[1]}",
                                "folder": str(child_dir), "genomes": origin["genomes"], "status": "pending"}
                         for name, (child_dir, origin) in children.items()},
            "not_run": {name: {"genomes": members, "why": _fate(name, members)}
                        for name, members in groups.items() if name != MAIN and name not in runnable},
        }
        state["decision"] = decision
        _save_state(base_dir, state)  # from here on a rerun keeps to this split
        applied = (f"Applied ({decision['decided']}): the main run goes on with the {len(main)} genomes of the main "
                   f"group, with Panaroo run again on them alone. {len(children)} group(s) run on their own"
                   + (": " + ", ".join(Path(c['folder']).name for c in decision["children"].values()) if children else "")
                   + f". {sum(len(g['genomes']) for g in decision['not_run'].values())} genome(s) are in groups "
                   "that are reported but not run. The table this was decided on is kept as "
                   f"{MATRIX_BEFORE_SPLIT}.")
    elif refusal:
        applied = f"Not applied although --split-gene-content was given: {refusal}."

    paths = write_reports(result, base_dir, applied)
    _record(base_dir, "gene_content_split", {**summary, "applied": bool(state.get("decision"))})
    word, why = confidence(result)
    if not outside:
        out(f"Gene content: all {len(result['genomes'])} genomes are in one group at {threshold:g} ({measure}). "
            f"Saved {paths[1].name}.")
        return None
    out(f"Gene content: {outside} of {len(result['genomes'])} genomes are outside the main group at {threshold:g} "
        f"({measure}), in {len(groups) - 1} group(s); confidence {word} ({why}). See {paths[2]}.")
    if not state.get("decision"):
        if refusal:
            print(f"Warning: --split-gene-content was not applied: {refusal}.", file=sys.stderr)
        else:
            print(f"Warning: {outside} genome(s) share under {threshold:g} of the main group's gene content and stay "
                  "in this run. --split-gene-content takes them out and runs each group of at least "
                  f"{MIN_SPLIT_GENOMES} on its own; it needs the annotations, so add it to a run that includes "
                  "step 2, or to --start-step 3 where they were kept (--keep annotations).", file=sys.stderr)
        return None
    for name, child in decision["children"].items():
        out(f"  {name}: {len(child['genomes'])} genomes, to be run in {child['folder']} when this run has finished")
    for name, group in decision["not_run"].items():
        out(f"  {name}: {len(group['genomes'])} genome(s), {group['why']}")
    out(f"Running Panaroo again on the {len(main)} genomes of the main group: its core genes are theirs alone.")
    # In the order they came in (outgroup first), which is the order recorded_main_group gives a rerun:
    # Panaroo's clustering is not independent of the order of its input.
    keep = set(main) | {OUTGROUP}
    return [gff for gff in gff_files if Path(gff).stem in keep]


def _largest_accession(genomes):
    """The genome steps/move_largest_numeric.py would put first: the one whose digits make the largest number."""
    return max(genomes, key=lambda name: int("".join(ch for ch in name if ch.isdigit()) or -1))


def launch_split_runs(base_dir, species_name, outgroup_name, args, run_species, out=print):
    """After the species' own run has ended well: run the split groups still waiting, each as a pipeline run
    from step 3 in its own folder, with this run's settings and outgroup. run_species is
    pipeline.run_pipeline_for_species. A group whose run failed is tried again only while its annotations
    are still there; the others are named with the command that resumes them. Exits 1 if any failed."""
    base_dir = Path(base_dir)
    state = _load_state(base_dir)
    children = (state.get("decision") or {}).get("children") or {}
    waiting = {name: child for name, child in children.items() if child.get("status") != "completed"}
    # A split run starts at step 3: a run that stops before it has none to start.
    if not waiting or getattr(args, "setup_only", False) or getattr(args, "stop_step", 10) < 3:
        return
    for name, child in list(waiting.items()):
        child_dir = Path(child["folder"])
        if list((child_dir / "intermediate_bakta").glob("**/*.gff3")):
            continue
        del waiting[name]  # cannot be started from here; it stays in the state file as it is
        ended = f"{child.get('status')} {child.get('finished', '')}".strip()
        if child.get("resume_notice") != ended:  # said once for each time it ended, not by every later run
            out(f"Gene content: {child_dir.name} ({child.get('status')}) no longer has its annotations, so it is not "
                f"started again from here. Resume it with --species \"{child['species']}\" --start-step 4.")
            child["resume_notice"] = ended
            _save_state(base_dir, state)
    if not waiting:
        return
    if getattr(args, "split_gene_content", None) is None:
        out(f"Gene content: {len(waiting)} split run(s) of this folder have not finished "
            f"({', '.join(Path(c['folder']).name for c in waiting.values())}). Give --split-gene-content to run them.")
        return
    failed = []
    for name, child in waiting.items():
        child_dir = Path(child["folder"])
        child_args = copy.copy(args)
        child_args.start_step, child_args.input_fasta, child_args.csv_file = 3, None, None
        child_args.species = child["species"]
        if not (child_dir / "intermediate_bakta" / OUTGROUP).is_dir() and not args.outgroup_id:
            # Without an outgroup the root is the species' type strain, looked up by a name this run does not
            # have; it would not be among these genomes in any case. Root as the pipeline then does.
            child_args.outgroup_id = _largest_accession(child["genomes"])
        out("\n" + "=" * 80)
        out(f"Gene content: {name} of {species_name}, {len(child['genomes'])} genomes, as its own run in {child_dir}")
        out("=" * 80)
        child["status"] = "running"
        _save_state(base_dir, state)
        try:
            run_species(child["species"], outgroup_name, child_args)
            child["status"] = "completed"
        except SystemExit as exc:
            child["status"] = "completed" if exc.code in (0, None) else "failed"
        except Exception as exc:
            child["status"] = "failed"
            print(f"Split run {child_dir.name} failed: {exc}", file=sys.stderr)
        child["finished"] = datetime.now().isoformat(timespec="seconds")
        _save_state(base_dir, state)
        if child["status"] == "failed":
            failed.append(child_dir.name)
    if failed:
        print(f"Error: the run of {species_name} finished, but its split run(s) {', '.join(failed)} failed "
              "(see above).", file=sys.stderr)
        sys.exit(1)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Group the genomes of a Panaroo gene_presence_absence.Rtab by gene content.")
    parser.add_argument("rtab")
    parser.add_argument("--threshold", type=float, default=DEFAULT_THRESHOLD)
    parser.add_argument("--measure", choices=MEASURES, default="core")
    parser.add_argument("--linkage", choices=LINKAGES, default="average")
    parser.add_argument("--out", help="folder for the tables and the note (default: only print the note)")
    args = parser.parse_args(argv)
    result = analyse(args.rtab, args.threshold, args.measure, args.linkage)
    applied = "Nothing was done about these groups: this is the grouping alone, outside a pipeline run."
    if args.out:
        write_reports(result, args.out, applied)
    print(note_text(result, applied))


if __name__ == "__main__":
    main()
