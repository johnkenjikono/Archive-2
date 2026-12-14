"""
How good is each well-supported node as the base (root) of an ecotype analysis?

The pipeline runs EcoSim once, on the whole ingroup. This step runs it again on the subtree below each
well-supported internal node and compares what it finds there with the whole-tree run. A node is a good
base when an analysis rooted there fits, gives a narrow estimate, and demarcates the same ecotypes as the
larger analysis does for the same genomes: then the result does not depend on where the tree was cut.

Reads from an EcoSim output folder: full_core_genome_results.xml (the whole-tree run: its ecotypes, the
alignment length, the outgroup's name and the tree), full_core_tree_support.nwk (SH-like support, put on
the rooted tree by bipartition, steps/reroot_tree.py) and, when it is there, the rooted tree EcoSim was
given (../rerooted_trees/*.nwk, or --tree): it keeps ten decimals where the tree inside the XML has five.

Candidate nodes: internal nodes with support >= --min-support (default 0.9, reroot_tree.SUPPORT_STRONG)
and at least --min-tips tips (default 10), other than the root and the node that holds the whole ingroup
(that is the run that already exists). The largest are run first, up to --max-nodes (default 10); the
others are listed as not run. Tips are the sequences EcoSim saw: clone representatives, not every genome.

Distinct bases: the largest candidates of a real tree are a nested chain of nearly the same clade (on the
Vibrio vulnificus test tree N3, N4, N5, N6, N7 and N8 hold 27, 25, 24, 23, 22 and 18 of the same tips), so
the largest ten would mostly examine one set of tips. Going from the largest down, a candidate is therefore
left out when its tips overlap those of a node already chosen by more than --max-overlap (default 0.9): the
Jaccard index of the two tip sets, which for a node and its descendant is the share of the ancestor's tips
the descendant keeps. It is listed as "not run: nearly the same tips as <node>" and does not count towards
--max-nodes. Skipping is a way to spend the runs, not a claim that the two would agree: on the test tree N3
(27 tips) gave 2 ecotypes and N4 (25 of them) 15 to 21. --max-overlap 1 runs the near-duplicates too, which
is how to see that sensitivity to the base; 0 runs only nodes with no tip in common.

Why 10 tips: EcoSim itself sets no such limit. On the Vibrio vulnificus test tree it ran and fitted every
subtree from 4 tips up. The limit is what can be judged: EcoSim fits npop, omega and sigma to the binning
curve (the number of clusters at each identity level), which takes at most one distinct value per tip,
and npop is a whole number between 1 and the number of tips. With 6 tips there are 15 pairs, so one tip
placed differently moves the adjusted Rand index by tenths, and one ecotype more or less is a sixth of
the range of npop: neither the agreement nor the interval can separate a good base from a poor one there.

Repeats: EcoSim's fit is a stochastic simulation, and on real trees two runs on the same input can give
very different ecotypes (on the test tree, 2, 3, 4 and 9 ecotypes for the whole tree). A difference between a
subtree's run and the whole tree's therefore says nothing by itself. Every subtree is run --repeats times
(default 2) and so is the whole tree; "repeatability" is the mean adjusted Rand index between the repeats
of one input, and agreement with the whole tree is the mean over every pair of a subtree run and a
whole-tree run.

The outgroup: EcoSim needs one, and uses it to root the tree (ecosim.tree.Tree.reroot). The outgroup tip
is left out of the binning the fit is made on (Binning.getNumberBins returns 0 for it) and is never
placed in an ecotype (Demarcation skips it by name), and no between-clade distance enters either: both
work on the largest distance between tips inside each clade. So npop, omega, sigma and their intervals do
not depend on which tip is attached above the subtree's root, or how far away. One thing does: the
demarcation's first test is of the root clade, whose Newick text is read back with the outgroup as an
ordinary tip (Demarcation.runSample), so that one test bins the outgroup too and counts it in nu. If it
answers "one population", the whole subtree is one ecotype and nothing below is tested. A distant
outgroup makes that answer unlikely, as in the whole-tree run. "original" (the default) attaches the
run's own outgroup at exactly the distance it has from the node in the whole tree, so that test sees
what it would see there. "sister" attaches the nearest tip of the sister clade instead, a close relative
with which the first test can more easily call everything one ecotype, and "both" adds one sister run per
node as a check: sister_same_binning says whether the binning the fit was made on is identical (on the
test tree: all 23 nodes; it says nothing about that first test).

What EcoSim reads from the FASTA is the first record's name (the outgroup) and the sequence length
(ecosim.Fasta / Simulation.loadSequenceFile); the sequences are not compared with the tree. So each run
gets a one-record FASTA of the whole-tree run's alignment length (one file on disk, hard-linked under each
run's name), and the alignment itself, which the pipeline deletes after step 8, is not needed.

Measures per node (subtree_ecosim_nodes.csv). With repeats, a column describes all the runs that gave a
result, by their worst case, and the repeat_* columns list every run's value, separated by semicolons in
the order of the runs (r1;r2;..., an empty entry where a run states none), so nothing is hidden:
  fit            fit_ok (False if any run found no fit), criterion (the loosest tolerance any run ended
                 at) and likelihood (the lowest of the runs), as in ecotype_summary.csv; repeat_criterion
                 and repeat_likelihood give each run's pair
  precision      npop_low and npop_high are the envelope of the runs' npop confidence intervals (the
                 lowest lower bound and the highest upper bound), npop_ci_share_of_tips its width as a
                 share of the tips; repeat_npop_low and repeat_npop_high give each run's interval.
                 npop_min and npop_max are the range of the runs' npop estimates and repeat_npop lists
                 them. npop and ecotype_count stay single numbers: those of the first run that gave a
                 result (result_file)
  repeatability  mean adjusted Rand index between the repeats on this subtree (repeat_ecotype_counts lists
                 their ecotype counts)
  agreement      with the whole-tree runs' ecotypes for the same tips: adjusted Rand index, the share of
                 those ecotypes found again with exactly the same members (both means over the pairs of
                 runs), and how many of them reach outside the node (the node cuts through them).
                 whole_tree_repeatability is how well the whole-tree runs agree with each other about
                 these tips: agreement with them cannot be expected to be higher
  stability      the same against the runs at the nearest ancestor node that was also run (the "parent")
  support        the node's own SH-like support

Verdict, the worst that applies:
  poor     EcoSim gave no result, found no fit (fit_ok False), its repeats on this subtree disagree with
           each other (repeatability below 0.6), or the ecotypes disagree with the whole-tree runs
           (adjusted Rand index below 0.6) although those agree with each other
  usable   fitted, but only at the loosest tolerance (5.00x) or with a likelihood below 0.01, or the npop
           interval is missing, has no width or is wider than half the tips, or npop is at its ceiling
           (the number of tips): each of these in any one run, the width taken over the runs' intervals
           together; or repeatability or the
           agreement with the whole-tree or parent runs is between 0.6 and 0.9 (for the whole tree also
           when that is as well as its own runs agree with each other), or it was run once only,
           or the node's support is unknown or below 0.9, or there is nothing to demarcate (one ecotype
           in both runs), or the whole-tree run is no yardstick (it did not fit, or its own repeats
           disagree about these tips: agreement is then reported but not counted)
  good     none of the above
The "why" column gives the reasons in words.

Writes into the EcoSim output folder:
  subtree_ecosim_nodes.csv    one row per candidate node (status says "run", or why it was not)
  subtree_ecosim_nodes.nwk    the rooted tree with the nodes named N1, N2 ... (habitat_tree_nodes.nwk's names)
  subtree_ecosim_summary.md   the verdicts in words, with a note on how far to trust them
  subtree_ecosim/             <node>_results.xml per run (<node>_r2_results.xml ... for the repeats,
                              whole_tree*_results.xml for the whole tree run again), and inputs/ (the tree
                              and FASTA given to EcoSim)

  python -m steps.subtree_ecosim ecosim_output_dir [--min-support 0.9] [--min-tips 10] [--max-nodes 10]
                                 [--max-overlap 0.9] [--repeats 2] [--outgroup original|sister|both]
                                 [--tree rooted.nwk] [--dry-run]
"""
import argparse
import copy
import csv
import os
import re
import statistics
import sys
import xml.etree.ElementTree as ET
from io import StringIO
from pathlib import Path

from Bio import Phylo
from Bio.Phylo.BaseTree import Clade, Tree

try:
    from steps.habitat_tree import name_nodes
    from steps.parsing import parse_ecosim_xml, _adjusted_rand_index, FULL_CORE_XML
    from steps.reroot_tree import read_branch_support, SUPPORT_STRONG
    from steps.run_ecosim import run_ecosim_batch, _resolve_ecosim_jar, _jar_version
except ImportError:  # run as a script: python steps/subtree_ecosim.py
    from habitat_tree import name_nodes
    from parsing import parse_ecosim_xml, _adjusted_rand_index, FULL_CORE_XML
    from reroot_tree import read_branch_support, SUPPORT_STRONG
    from run_ecosim import run_ecosim_batch, _resolve_ecosim_jar, _jar_version

MIN_TIPS = 10        # tips a subtree needs to be run (see the docstring)
MAX_NODES = 10       # nodes run by default, the largest first
MAX_OVERLAP = 0.9    # a candidate sharing more of its tips than this (Jaccard) with a chosen node is not run
REPEATS = 2          # EcoSim runs per subtree, and of the whole tree
ARI_GOOD = 0.9       # adjusted Rand index from which two demarcations are called the same
ARI_USABLE = 0.6     # ... and below which they are called different
CI_WIDE = 0.5        # an npop interval wider than this share of the tips says little about npop
LOOSEST = "5.00x"    # the last tolerance EcoSim falls back to
LIKELIHOOD_WEAK = 0.01  # a fit below this rests on fewer than 100 of EcoSim's 10,000 simulations
OUTGROUP_MODES = ("original", "sister", "both")
SUBDIR = "subtree_ecosim"
WHOLE_TREE = "whole_tree"  # the name of a whole-tree run repeated here, and of the whole tree as a parent run
OUTPUTS = ("subtree_ecosim_nodes.csv", "subtree_ecosim_nodes.nwk", "subtree_ecosim_summary.md")
COLUMNS = ("node", "support", "tips", "root_distance", "status", "outgroup", "npop", "npop_low", "npop_high",
           "npop_ci_share_of_tips", "ecotype_count", "whole_tree_ecotypes_here", "whole_tree_ecotypes_cut",
           "adjusted_rand_index", "whole_tree_ecotypes_recovered", "parent_run", "parent_ecotypes_here",
           "parent_adjusted_rand_index", "criterion", "likelihood", "fit_ok", "repeats", "repeat_ecotype_counts",
           "repeatability", "whole_tree_repeatability", "seconds", "sister_outgroup", "sister_ecotype_count",
           "sister_adjusted_rand_index", "sister_same_binning", "verdict", "why", "result_file",
           # Added after the others, so a reader that goes by position still finds those where they were.
           "npop_min", "npop_max", "repeat_npop", "repeat_npop_low", "repeat_npop_high", "repeat_criterion",
           "repeat_likelihood")
NEAR_DUPLICATE = "not run: nearly the same tips as "  # + the chosen node's name: the status of a skipped candidate


def _tips(clade):
    return frozenset(tip.name for tip in clade.get_terminals())


def name_like_habitat_tree(tree, naming_tree):
    """{internal clade of tree: 'N1', 'N2' ...} with the names steps/habitat_tree.py gives the same nodes.

    habitat_tree names the nodes of the tree inside the EcoSim XML in preorder. tree may be that tree or the
    rooted file EcoSim was given, whose children can be in another order, so a name is carried over by the
    set of tips below the node. None if some node of tree has no counterpart (the trees differ)."""
    by_tips = {_tips(clade): name for clade, name in name_nodes(naming_tree).items()}
    names = {clade: by_tips.get(_tips(clade)) for clade in tree.get_nonterminals()}
    return None if any(name is None for name in names.values()) else names


def tip_overlap(a, b):
    """Jaccard index of two sets of tips: shared / in either. For a node and a descendant, the share of the
    ancestor's tips the descendant keeps."""
    return len(a & b) / len(a | b) if a or b else 0.0


def select_candidates(tree, node_id, support, outgroup, min_support=SUPPORT_STRONG, min_tips=MIN_TIPS,
                      max_nodes=MAX_NODES, max_overlap=MAX_OVERLAP):
    """(to run, candidates over the cap, counts, near-duplicates) for the internal nodes of a rooted tree.

    support is {clade: value} (reroot_tree.map_branch_support). A node with no value is a candidate only when
    min_support is 0 or less. Left out whatever their support: the root, the node holding the whole ingroup
    (the whole-tree run), and any node with the outgroup below it. The largest subtrees come first; among
    equals the one nearer the root, then the lower node number.

    The candidates are taken in that order. One whose tips overlap those of a node already chosen by more
    than max_overlap (tip_overlap; None, or 1 or more, for no limit) is not chosen and does not use up the
    cap: near-duplicates is {that candidate: the chosen node it repeats}, in the same order. The first
    max_nodes of the others are run (None: all), the rest are over the cap."""
    ingroup = _tips(tree.root) - {outgroup}
    depth = tree.depths()
    counts = {"internal": 0, "whole_tree": 0, "too_few_tips": 0, "low_support": 0, "no_support_value": 0}
    found = []
    for clade in tree.get_nonterminals():
        tips = _tips(clade)
        if clade is tree.root or outgroup in tips or tips == ingroup:
            counts["whole_tree"] += 1
            continue
        counts["internal"] += 1
        value = support.get(clade)
        if len(tips) < min_tips:
            counts["too_few_tips"] += 1
        elif value is None and min_support > 0:
            counts["no_support_value"] += 1
        elif value is not None and value < min_support:
            counts["low_support"] += 1
        else:
            found.append(clade)
    found.sort(key=lambda c: (-c.count_terminals(), depth[c], int(node_id[c][1:])))
    cap = len(found) if max_nodes is None else max(0, max_nodes)
    limit = None if max_overlap is None or max_overlap >= 1 else max_overlap
    tips_of = {clade: _tips(clade) for clade in found}
    chosen, over_cap, near = [], [], {}
    for clade in found:
        mine, twin = tips_of[clade], None
        if limit is not None:
            # Every chosen node is at least as large, so the overlap is at most the ratio of the sizes.
            twin = next((c for c in chosen if len(mine) > limit * len(tips_of[c])
                         and tip_overlap(mine, tips_of[c]) > limit), None)
        if twin is not None:
            near[clade] = twin
        elif len(chosen) < cap:
            chosen.append(clade)
        else:
            over_cap.append(clade)
    return chosen, over_cap, counts, near


def _parents(tree):
    return {child: clade for clade in tree.find_clades() for child in clade.clades}


def sister_tip(tree, clade, parents, outgroup=None):
    """(name, distance from clade's parent) of the nearest tip in clade's sister clades. The run's own
    outgroup is passed over unless it is the only sister there is."""
    parent = parents[clade]
    found = [(parent.distance(tip), tip.name) for sister in parent.clades if sister is not clade
             for tip in sister.get_terminals()]
    real = [pair for pair in found if pair[1] != outgroup] or found
    distance, name = min(real)
    return name, distance


def build_subtree(tree, clade, parents, outgroup, mode="original"):
    """(rooted Tree, outgroup tip name) for an EcoSim run on the tips below clade.

    The new root has two children: a copy of clade on its own stem, and the outgroup tip at the distance it
    has from clade's parent in tree. mode "original" uses the run's outgroup, "sister" the nearest tip of the
    sister clade (see the module docstring: EcoSim's result does not depend on which)."""
    if mode == "sister":
        name, distance = sister_tip(tree, clade, parents, outgroup)
    else:
        tip = next(t for t in tree.get_terminals() if t.name == outgroup)
        name, distance = outgroup, tree.distance(parents[clade], tip)  # the path through the root, not below the parent
    below = copy.deepcopy(clade)
    for node in below.get_nonterminals():
        node.name = node.confidence = None
    below.branch_length = clade.branch_length or 0.0
    return Tree(root=Clade(clades=[below, Clade(name=name, branch_length=distance)]), rooted=True), name


def _write_if_changed(path, text):
    """Leave an identical file alone: run_ecosim_batch reuses a result only if it is newer than its inputs."""
    if not (path.exists() and path.read_text() == text):
        path.write_text(text)


def write_inputs(inputs_dir, stem, tree, outgroup_name, length):
    """<stem>.nwk and <stem>.fasta for run_ecosim_batch. The FASTA is one record, the outgroup's name over
    `length` placeholder bases: the name and the length are all EcoSim takes from it. Megabases long and the
    same for every run with that outgroup, so it is written once (sequence_<outgroup>.txt, a name
    run_ecosim_batch does not pick up) and hard-linked under each run's name; copied where links fail."""
    handle = StringIO()
    Phylo.write(tree, handle, "newick", format_branch_length="%1.10f")
    _write_if_changed(inputs_dir / f"{stem}.nwk", handle.getvalue())
    header = f">{outgroup_name}\n"

    def right(path):  # compared by its size and first line, not read whole
        if not path.exists() or path.stat().st_size != len(header) + length + 1:
            return False
        with open(path) as f:
            return f.readline() == header

    fasta = inputs_dir / f"{stem}.fasta"
    if right(fasta):
        return
    shared = inputs_dir / f"sequence_{re.sub(r'[^A-Za-z0-9._-]', '_', outgroup_name)}.txt"
    if not right(shared):
        shared.unlink(missing_ok=True)  # not written through: other runs' FASTAs may be links to it
        shared.write_text(header + "A" * length + "\n")
    fasta.unlink(missing_ok=True)
    try:
        os.link(shared, fasta)
    except OSError:
        fasta.write_text(header + "A" * length + "\n")


def _labels(result, tips):
    """{tip: ecotype} of one parsed EcoSim result, for the given tips only."""
    return {m: eco["number"] for eco in result["ecotypes"] for m in eco["members"] if m in tips}


def _clusters(labels):
    groups = {}
    for tip, eco in labels.items():
        groups.setdefault(eco, set()).add(tip)
    return {frozenset(members) for members in groups.values()}


def compare(result, reference, tips):
    """How one run's ecotypes for `tips` compare with a reference run's (the whole tree's, or a parent node's).

    Returns ecotypes_here (the reference's ecotypes with a tip here), cut (those that also hold tips of the
    reference run outside `tips`), ari, and recovered (the share of the reference's ecotypes, as they are
    within `tips`, that the run has with exactly the same members)."""
    mine, theirs = _labels(result, tips), _labels(reference, tips)
    here = _clusters(theirs)
    whole = {eco["number"]: set(eco["members"]) for eco in reference["ecotypes"]}
    cut = sum(1 for number in set(theirs.values()) if whole[number] - tips)
    found = _clusters(mine)
    return {"ecotypes_here": len(here), "cut": cut, "ari": _adjusted_rand_index(mine, theirs),
            "recovered": sum(1 for members in here if members in found) / len(here) if here else None}


def _number(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def _mean(values):
    values = [v for v in values if v is not None]
    return statistics.mean(values) if values else None


def repeatability(results, tips):
    """Mean adjusted Rand index between every two of the runs, for `tips`. None with fewer than two runs."""
    labels = [_labels(result, tips) for result in results]
    return _mean([_adjusted_rand_index(a, b) for i, a in enumerate(labels) for b in labels[i + 1:]])


def compare_runs(results, references, tips):
    """compare() for several runs against several reference runs: ecotypes_here and cut are the first
    reference's, ari and recovered the means over every pair."""
    pairs = [compare(result, reference, tips) for result in results for reference in references]
    return {"ecotypes_here": pairs[0]["ecotypes_here"], "cut": pairs[0]["cut"],
            "ari": _mean([pair["ari"] for pair in pairs]), "recovered": _mean([pair["recovered"] for pair in pairs])}


def _joined(values):
    """One value per run as the text of a repeat_* column: semicolons between runs, nothing for a missing one."""
    return ";".join("" if v is None else f"{v:g}" if isinstance(v, float) else str(v) for v in values)


def _per_run(row, name):
    """The repeat_<name> column of a row as one text per run ('' where that run states none). [] when the row
    has no such column, or one run that states nothing."""
    value = row.get(f"repeat_{name}")
    return [] if value in (None, "") else str(value).split(";")


def _interval_text(low, high):
    return "none" if low is None or high is None else f"{low:g}-{high:g}"


def _loosest(criteria):
    """The loosest of the runs' fit tolerances as EcoSim labels them ("5.00x" is looser than "1.50x"); where
    none reads as such a label, the first that is stated."""
    def factor(label):
        return _number(label[:-1]) if isinstance(label, str) and label.endswith("x") else None

    known = [label for label in criteria if factor(label) is not None]
    return max(known, key=factor) if known else next((label for label in criteria if label is not None), None)


def judge(row, baseline_fit_ok=True, min_strong=SUPPORT_STRONG):
    """(verdict, why) for one node's row of measures: "good", "usable" or "poor", and the reasons in words.

    row holds the values of score_node (numbers, not the CSV's text). baseline_fit_ok False means the
    whole-tree run found no fit: its ecotypes are then no yardstick, and agreement with them is not counted.

    With repeats the fit, the npop interval and the npop ceiling are judged by the worst run: the row's
    criterion is the loosest, its likelihood the lowest, its interval the envelope of the runs' intervals and
    npop_max the highest npop, and the repeat_* values say which runs had no interval or one without width."""
    if row.get("ecotype_count") is None:
        return "poor", "Against: EcoSim gave no result for this subtree (see the log)."
    poor, limits, favour = [], [], []
    tips = row["tips"]

    criteria, likelihoods = _per_run(row, "criterion"), _per_run(row, "likelihood")
    fits = list(zip(criteria, likelihoods))
    each = ("" if len(set(fits)) < 2 else
            "the runs gave " + ", ".join(f"{c or 'no tolerance'} with likelihood {v or 'not stated'}" for c, v in fits))
    if row["fit_ok"] is False:
        poor.append("EcoSim found no fit in at least one run (zero likelihood at its loosest tolerance), so the "
                    "ecotypes it lists rest on nothing")
    elif row["fit_ok"] is None:
        limits.append("the result states no likelihood, so the fit cannot be checked")
    elif row.get("criterion") == LOOSEST:
        limits.append(f"fitted only at the loosest tolerance ({LOOSEST})"
                      + (f" in at least one run ({each})" if len(set(criteria)) > 1 else ""))
    elif (_number(row.get("likelihood")) or 0) < LIKELIHOOD_WEAK:
        # EcoSim accepts any likelihood above 1e-6 as a fit; the likelihood is the share of its 10,000
        # simulations that came within the tolerance of the real binning curve.
        limits.append((f"fitted, but barely in at least one run ({each}): the lowest likelihood is {row.get('likelihood')}"
                       if each else f"fitted at {row.get('criterion')}, but barely: likelihood {row.get('likelihood')}")
                      + " (the share of EcoSim's simulations that matched the tree), so another run may not fit at "
                        "this tolerance at all")
    elif each:
        favour.append(f"fitted in every run ({each})")
    else:
        favour.append(f"fitted at {row.get('criterion')} (likelihood {row.get('likelihood')})")

    low, high = row.get("npop_low"), row.get("npop_high")
    intervals = list(zip((_number(v) for v in _per_run(row, "npop_low")),
                         (_number(v) for v in _per_run(row, "npop_high")))) or [(low, high)]
    runs, differ = len(intervals), len(set(intervals)) > 1
    missing = sum(1 for a, b in intervals if a is None or b is None)
    flat = [(a, b) for a, b in intervals if a is not None and a == b]
    if low is None or high is None:
        limits.append("EcoSim gave no confidence interval for npop")
    else:
        if missing:
            limits.append(f"EcoSim gave no confidence interval for npop in {missing} of {runs} runs")
        if flat:
            # npopCI stops at the first neighbouring npop whose one noisy likelihood is zero or fails the ratio
            # test: runs on one identical input gave 3-3, 4-4, 4-43 and 2-44.
            limits.append(f"the npop interval has no width ({flat[0][0]:g}-{flat[0][1]:g})"
                          + (f" in {len(flat)} of {runs} runs" if differ else "") + ": EcoSim's search for it stopped "
                          "at its first step, which is not a sign of a precise estimate")
        over = f" over the {runs} runs' intervals ({', '.join(_interval_text(a, b) for a, b in intervals)})" if differ else ""
        if (high - low) / tips > CI_WIDE:
            limits.append(f"npop is barely constrained (interval {low:g}-{high:g}{over} with {tips} tips)")
        elif not flat and not missing:
            favour.append(f"npop interval {low:g}-{high:g}{over}")
    top = row.get("npop_max") if row.get("npop_max") is not None else row.get("npop")
    if top is not None and top >= tips > 1:
        some = " in at least one run" if row.get("npop_min") not in (None, top) else ""
        limits.append(f"npop is at its ceiling{some} ({top:g} for {tips} tips: every sequence its own population)")

    repeats, same = row.get("repeats") or 1, row.get("repeatability")
    counts = f"ecotype counts {str(row.get('repeat_ecotype_counts', '')).replace(';', ', ')}"
    if same is None:
        limits.append("run once, so it is not known whether EcoSim would find these ecotypes again"
                      if repeats < 2 else "only one of the repeats gave a result")
    elif same < ARI_USABLE:
        poor.append(f"{repeats} runs on this same subtree disagree with each other (adjusted Rand index {same:.2f}, "
                    f"{counts}): EcoSim gives no reproducible result from this base")
    elif same < ARI_GOOD:
        limits.append(f"{repeats} runs on this same subtree agree only partly (adjusted Rand index {same:.2f}, {counts})")
    else:
        favour.append(f"{repeats} runs on this subtree give the same ecotypes (adjusted Rand index {same:.2f}, {counts})")

    def agreement(ari, recovered, count, count_there, what):
        detail = (f"{count} ecotypes here against {count_there} in {what}, adjusted Rand index {ari:.2f}"
                  + ("" if recovered is None else f", {recovered:.0%} of its ecotypes found again exactly"))
        if ari < ARI_USABLE:
            poor.append(f"the ecotypes disagree with {what} ({detail}): the result depends on the base")
        elif ari < ARI_GOOD:
            limits.append(f"the ecotypes agree only partly with {what} ({detail})")
        else:
            favour.append(f"same ecotypes as {what} ({detail})")

    ari, yardstick = row.get("adjusted_rand_index"), row.get("whole_tree_repeatability")
    if baseline_fit_ok is False:
        limits.append("the whole-tree run itself found no fit, so agreement with it was not counted")
    elif yardstick is not None and yardstick < ARI_USABLE:
        limits.append("the whole-tree runs disagree with each other about these tips (adjusted Rand index "
                      f"{yardstick:.2f}), so agreement with them"
                      + ("" if ari is None else f" ({ari:.2f})") + " was not counted")
    elif ari is not None:
        if yardstick is not None and yardstick <= ari < ARI_GOOD:
            # No run can be expected to agree with the whole-tree runs better than they agree with each other.
            limits.append(f"the ecotypes agree with the whole-tree runs (adjusted Rand index {ari:.2f}) as well as "
                          f"those agree with each other about these tips ({yardstick:.2f}), which is only partly")
        else:
            agreement(ari, row.get("whole_tree_ecotypes_recovered"), row["ecotype_count"],
                      row["whole_tree_ecotypes_here"], "the whole-tree run")
        if row.get("whole_tree_ecotypes_cut"):
            limits.append(f"{row['whole_tree_ecotypes_cut']} ecotype(s) of the whole-tree run reach outside this node")
        if row["ecotype_count"] == 1 and row["whole_tree_ecotypes_here"] == 1:
            limits.append("one ecotype in both runs: nothing to demarcate below this node")
    parent_ari = row.get("parent_adjusted_rand_index")
    if parent_ari is not None and row.get("parent_run") not in (None, "", WHOLE_TREE):
        agreement(parent_ari, None, row["ecotype_count"], row["parent_ecotypes_here"], f"the run at {row['parent_run']}")

    support = row.get("support")
    if support is None:
        limits.append("the node has no support value")
    elif support < min_strong:
        limits.append(f"the node itself is not well supported ({support:.2f})")
    else:
        favour.append(f"node support {support:.2f}")

    verdict = "poor" if poor else "usable" if limits else "good"
    parts = []
    if poor:
        parts.append("Against: " + "; ".join(poor) + ".")
    if limits:
        parts.append("Limits: " + "; ".join(limits) + ".")
    if favour:
        parts.append("In favour: " + "; ".join(favour) + ".")
    return verdict, " ".join(parts)


def score_node(node, tips, support, root_distance, results, baselines, parent_name=WHOLE_TREE, parent_results=None,
               planned=None):
    """One node's measures as a dict of numbers (COLUMNS' names; verdict and why are added by judge).

    results: the node's parsed EcoSim runs that gave a result; baselines: the whole-tree runs;
    parent_results: the runs of the nearest ancestor node that has any (None: the whole tree is the parent);
    planned: the runs asked for, when some gave no result.

    The fit and the npop interval are an envelope of the runs, the worst case of each: npop_low and npop_high
    the lowest lower and the highest upper bound, criterion the loosest tolerance, likelihood the lowest,
    npop_min and npop_max the range of npop. The repeat_* values give every run's, in the order of results.
    npop and ecotype_count are the first run's."""
    row = {"node": node, "support": support, "tips": len(tips), "root_distance": root_distance,
           "repeats": planned or len(results)}
    if not results:
        return row
    first = results[0]
    npops = [_number(result["npop"]) for result in results]
    lows = [_number(result["npop_ci"][0]) for result in results]
    highs = [_number(result["npop_ci"][1]) for result in results]
    low, high = min((v for v in lows if v is not None), default=None), max((v for v in highs if v is not None), default=None)
    criteria, likelihoods = [result["criterion"] for result in results], [result["likelihood"] for result in results]
    fits = [result["fit_ok"] for result in results]
    row.update(npop=npops[0], npop_low=low, npop_high=high,
               npop_min=min((v for v in npops if v is not None), default=None),
               npop_max=max((v for v in npops if v is not None), default=None),
               npop_ci_share_of_tips=None if low is None or high is None else (high - low) / len(tips),
               ecotype_count=len(first["ecotypes"]), criterion=_loosest(criteria),
               likelihood=min((v for v in likelihoods if _number(v) is not None), key=_number, default=None),
               fit_ok=False if False in fits else None if None in fits else True,
               repeat_npop=_joined(npops), repeat_npop_low=_joined(lows), repeat_npop_high=_joined(highs),
               repeat_criterion=_joined(criteria), repeat_likelihood=_joined(likelihoods),
               repeat_ecotype_counts=";".join(str(len(result["ecotypes"])) for result in results),
               repeatability=repeatability(results, tips), whole_tree_repeatability=repeatability(baselines, tips))
    whole = compare_runs(results, baselines, tips)
    row.update(whole_tree_ecotypes_here=whole["ecotypes_here"], whole_tree_ecotypes_cut=whole["cut"],
               adjusted_rand_index=whole["ari"], whole_tree_ecotypes_recovered=whole["recovered"])
    parent = compare_runs(results, parent_results, tips) if parent_results else whole
    row.update(parent_run=parent_name if parent_results else WHOLE_TREE,
               parent_ecotypes_here=parent["ecotypes_here"], parent_adjusted_rand_index=parent["ari"])
    return row


def _csv_row(row):
    def text(name):
        value = row.get(name)
        if value is None:
            return ""
        if name in ("support",):
            return f"{value:.3f}"
        if name in ("npop", "npop_low", "npop_high", "npop_min", "npop_max"):
            return f"{value:g}"
        if name == "root_distance":
            return f"{value:.8f}"
        if name == "seconds":
            return f"{value:.1f}"
        if isinstance(value, float):
            return f"{value:.4f}"
        return str(value)
    return {name: text(name) for name in COLUMNS}


def _load_trees(out, baseline, tree_path=None):
    """(tree to cut subtrees from, {its internal clades: name}, where the tree came from), or (None, None, why not).

    The rooted file EcoSim was given is preferred to the tree inside the XML, which EcoSim rounds to five
    decimals. It is used only if it is the same tree: the same tips and the same clades."""
    if not baseline.get("tree"):
        return None, None, f"{FULL_CORE_XML} holds no tree"
    xml_tree = Phylo.read(StringIO(baseline["tree"]), "newick")
    if tree_path is None:
        found = sorted((out.parent / "rerooted_trees").glob("*.nwk"), key=lambda p: p.stat().st_mtime)
        tree_path = found[-1] if found else None  # as steps/habitat_tree.py: the newest, if there are several
    elif not Path(tree_path).exists():
        print(f"{tree_path} is not there; using the tree inside {FULL_CORE_XML} (five decimals).")
        tree_path = None
    if tree_path is not None:
        try:
            tree = Phylo.read(tree_path, "newick")
            names = name_like_habitat_tree(tree, Phylo.read(StringIO(baseline["tree"]), "newick"))
            if names:
                return tree, names, str(tree_path)
            print(f"{tree_path} is not the tree in {FULL_CORE_XML}; using the tree inside the XML (five decimals).")
        except Exception as exc:
            print(f"Could not read {tree_path} ({exc}); using the tree inside {FULL_CORE_XML} (five decimals).")
    return xml_tree, name_nodes(xml_tree), f"{FULL_CORE_XML} (branch lengths to five decimals)"


def _bins(xml_path):
    """The binning curve EcoSim saved in a result: [(identity level, clusters)], None if it cannot be read."""
    try:
        return [(b.get("crit"), b.get("value")) for b in ET.parse(xml_path).getroot().findall("./binning/bins/bin")] or None
    except (OSError, ET.ParseError):
        return None


def _baseline_meta(xml_path):
    """(alignment length, EcoSim version) stated in a result file; None where it states none."""
    root = ET.parse(xml_path).getroot()
    phylogeny = root.find("./phylogeny")
    length = phylogeny.get("length") if phylogeny is not None else None
    return (int(length) if length and length.isdigit() else None), root.get("version")


def summarise(rows, not_run, info):
    """The markdown summary: settings, a table, the reasons per node, and how far to trust it."""
    def cell(row, name, digits=2):
        value = row.get(name)
        return "-" if value is None else f"{value:.{digits}f}" if isinstance(value, float) else str(value)

    ran = [row for row in rows if row["status"] == "run"]
    limit = info.get("max_overlap")  # None: near-duplicates were not passed over
    lines = ["# EcoSim below each well-supported node", "",
             f"Tree: {info['tree_source']}. Whole-tree run(s): {info['baseline_source']} "
             f"({info['baseline_ecotypes']} ecotypes, {info['ingroup']} tips, fit_ok {info['baseline_fit_ok']}).",
             f"Candidates: internal nodes with support >= {info['min_support']:g} and at least {info['min_tips']} tips. "
             f"Of {info['counts']['internal']} internal nodes below the whole ingroup, {info['counts']['too_few_tips']} "
             f"have too few tips, {info['counts']['low_support']} have lower support and "
             f"{info['counts']['no_support_value']} have no support value; {len(rows) + len(not_run)} are candidates, "
             f"{len(ran)} were run (the largest first, at most {info['max_nodes']}"
             + (f", passing over a node that shares more than {limit:.0%} of its tips with one already chosen"
                if limit is not None else "") + f"), {info['repeats']} time(s) each.",
             f"Outgroup attached to each subtree: {info['outgroup_mode']} "
             "(EcoSim roots the tree on it and leaves it out of the fit; it enters only the demarcation's first "
             "test, of the whole subtree as one ecotype, where a close outgroup makes \"one ecotype\" likelier).",
             "Node names are those in subtree_ecosim_nodes.nwk (and habitat_tree_nodes.nwk). "
             "Tips are the sequences EcoSim saw, so collapsed clones count once.", ""]
    if info.get("notes"):
        lines += [f"- {note}" for note in info["notes"]] + [""]
    if ran:
        tally = {v: sum(1 for row in ran if row["verdict"] == v) for v in ("good", "usable", "poor")}
        lines += [f"**{tally['good']} good, {tally['usable']} usable, {tally['poor']} poor** of {len(ran)} node(s) run.", "",
                  "| node | support | tips | ecotypes per run | whole-tree ecotypes here | agreement with whole tree | "
                  "repeatability | whole-tree repeatability here | npop per run (interval over the runs) | "
                  "fit (loosest tolerance, lowest likelihood) | seconds per run | verdict |",
                  "|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for row in ran:
            npops = ", ".join(v or "-" for v in _per_run(row, "npop")) or cell(row, "npop", 0)
            interval = (f"{npops} ({cell(row, 'npop_low', 0)}-{cell(row, 'npop_high', 0)})"
                        if row.get("npop") is not None else "-")
            fit = ("-" if row.get("ecotype_count") is None else
                   f"{row.get('criterion')}, likelihood {row.get('likelihood')}, fit_ok {row.get('fit_ok')}")
            lines += [f"| {row['node']} | {cell(row, 'support')} | {row['tips']} | "
                      f"{str(row.get('repeat_ecotype_counts') or '-').replace(';', ', ')} | "
                      f"{cell(row, 'whole_tree_ecotypes_here')} | {cell(row, 'adjusted_rand_index')} | "
                      f"{cell(row, 'repeatability')} | {cell(row, 'whole_tree_repeatability')} | {interval} | "
                      f"{fit} | {cell(row, 'seconds', 1)} | **{row['verdict']}** |"]
        lines += ["", "Agreement and repeatability are adjusted Rand indices (1 = the same ecotypes, 0 = no better than "
                  "chance). The fit and the npop interval describe all the runs of a node by their worst case: the "
                  "loosest tolerance any run ended at, the lowest likelihood, and the interval from the lowest lower "
                  "bound to the highest upper bound of the runs' intervals; fit_ok is False if any run found no fit. "
                  "Each run's own values are in the repeat_* columns of subtree_ecosim_nodes.csv.", ""]
        lines += [f"- **{row['node']}: {row['verdict']}.** {row['why']}" for row in ran] + [""]
    else:
        lines += ["No node was run.", ""]
    near = [row for row in not_run if row.get("near")]
    over_cap = [row for row in not_run if not row.get("near")]
    if near:
        lines += [f"Near-duplicates not run ({len(near)}): "
                  + ", ".join(f"{row['node']} ({row['tips']} tips, {row['overlap']:.0%} shared with {row['near']})"
                              for row in near) + ". "
                  f"Each shares more than {limit:.0%} of its tips with a larger node that was chosen (--max-overlap "
                  f"{limit:g}), and was passed over so that the {info['max_nodes']} run(s) cover different parts of the "
                  "tree instead of one clade several times. That is not a finding that it would give the same result: "
                  "EcoSim can answer very differently for two subtrees that differ by a few tips, and where it does, "
                  "that shows how much the result depends on the base. To see it, run them too: --max-overlap 1 "
                  "(with a higher --max-nodes, since each then takes a place under the cap).", ""]
    if over_cap:
        lines += [f"Candidates not run (over the cap of {info['max_nodes']}; raise --max-nodes to run them): "
                  + ", ".join(f"{row['node']} ({row['tips']} tips)" for row in over_cap) + ".", ""]
    lines += ["## How the verdict is made", "",
              "- **poor**: EcoSim gave no result or found no fit; or its repeated runs on this same subtree disagree "
              f"with each other (repeatability below {ARI_USABLE}); or the ecotypes below the node disagree with the "
              f"whole-tree runs' for the same tips (adjusted Rand index below {ARI_USABLE}) although the whole-tree runs "
              "agree with each other there.",
              f"- **usable**: it fitted, but only at the loosest tolerance ({LOOSEST}) or with a likelihood below "
              f"{LIKELIHOOD_WEAK:g}; or the npop interval is missing, has no width or is wider than {CI_WIDE:.0%} of "
              "the tips; or npop equals the number of tips (each of these in any one of the runs; the width is that of "
              "the runs' intervals taken together); or repeatability, or the "
              "agreement with the whole-tree runs or with the runs at the nearest ancestor node, is between "
              f"{ARI_USABLE} and {ARI_GOOD}; or it was run once; or the node's support is below {SUPPORT_STRONG}; or "
              "there is one ecotype in both runs; or the whole-tree run is no yardstick (it did not fit, or its own "
              "repeats disagree about these tips).",
              "- **good**: none of these.", "",
              "## Confidence", "",
              "- EcoSim's fit is a stochastic simulation: two runs on identical input can give different ecotypes. That "
              "is why each subtree and the whole tree are run more than once, and why a node whose own repeats disagree "
              f"is called poor whatever else is true of it. {info['repeats']} run(s) per input is still a small sample: "
              "a node near a cut-off may change verdict on a rerun, and --repeats 3 or more gives a firmer answer. "
              "\"good\" means that these few runs agreed, not that the ecotypes are established.",
              "- EcoSim cannot be made to repeat a run: it has no seed option, and its helper programs give different "
              "answers for an identical input file. The fit, the tolerance it ends at and the npop interval all change "
              f"between runs on one input. Those columns give the worst of the {info['repeats']} run(s) made, which is "
              "still a few draws: more runs can only loosen the tolerance, lower the likelihood and widen the interval "
              "reported here.",
              "- Agreement is consistency, not truth: a node that disagrees with the whole-tree runs shows that the "
              "result depends on the base, not which of the two is right.",
              "- Support is SH-like local support from VeryFastTree, not a bootstrap: it is known to be generous, so "
              f"{info['min_support']:g} is a floor for considering a node, not evidence that the clade is real.",
              "- Subtrees are nested, so the rows are not independent: a child node shares its tips with its parent"
              + ("." if limit is None else f" (at most {limit:.0%} of them among the nodes run: see --max-overlap)."),
              f"- Small subtrees give EcoSim few points to fit (at most one per tip); {info['min_tips']} tips is the "
              "least this step runs, and intervals there are wide.",
              "- The sequence length given to EcoSim is the whole alignment's, as in the whole-tree run.", ""]
    return lines


def _stem(name, repeat):
    return name if repeat == 1 else f"{name}_r{repeat}"


def run_subtree_ecosim(ecosim_out_dir, tree_path=None, min_support=SUPPORT_STRONG, min_tips=MIN_TIPS,
                       max_nodes=MAX_NODES, repeats=REPEATS, outgroup_mode="original", refresh_baseline="auto",
                       dry_run=False, ecosim_jar=None, ecosim_dir=None, memory_gb=6, threads=None, on_timed=None,
                       runner=run_ecosim_batch, max_overlap=MAX_OVERLAP):
    """Run the step on one EcoSim output folder. Returns the summary path; None if nothing could be done
    (or with dry_run, which only prints the nodes and the number of EcoSim runs).

    max_overlap: a candidate sharing more than this share of its tips (tip_overlap) with a larger node
    already chosen is listed as a near-duplicate and not run; None, or 1 or more, runs those too.

    repeats: EcoSim runs per subtree. The whole tree gets as many: the result in the folder counts as its
    first, the others are run here (subtree_ecosim/whole_tree_r2_results.xml ...).
    refresh_baseline: "auto" does not count the folder's result, and runs the whole tree once more instead
    (subtree_ecosim/whole_tree_results.xml), when that result was saved by another EcoSim version than the
    jar that will run the subtrees; "always" does so regardless, "never" uses the folder's result as it is.
    runner is run_ecosim_batch, or a stand-in with its keyword arguments (the tests')."""
    if outgroup_mode not in OUTGROUP_MODES:
        raise ValueError(f"outgroup_mode must be one of {', '.join(OUTGROUP_MODES)}")
    repeats = max(1, int(repeats))
    out = Path(ecosim_out_dir)
    if not dry_run:
        for name in OUTPUTS:  # an earlier run's are about other settings or other ecotypes
            (out / name).unlink(missing_ok=True)
    baseline_xml = out / FULL_CORE_XML
    baseline = parse_ecosim_xml(baseline_xml) if baseline_xml.exists() else None
    if not baseline or not baseline["ecotypes"] or not baseline["outgroup"]:
        print(f"EcoSim below each node needs the whole-tree run ({FULL_CORE_XML}) in {out}; skipped.")
        return None
    length, baseline_version = _baseline_meta(baseline_xml)
    if not length:
        print(f"{FULL_CORE_XML} does not state the alignment length; skipped.")
        return None
    outgroup = baseline["outgroup"]
    tree, node_id, tree_source = _load_trees(out, baseline, tree_path)
    if tree is None:
        print(f"EcoSim below each node skipped: {tree_source}.")
        return None
    if outgroup not in _tips(tree.root):
        print(f"EcoSim below each node skipped: the outgroup '{outgroup}' is not a tip of {tree_source}.")
        return None

    support = read_branch_support(tree, str(out / "full_core_tree_support.nwk"))
    max_overlap = None if max_overlap is None or max_overlap >= 1 else max_overlap
    to_run, over_cap, counts, near = select_candidates(tree, node_id, support, outgroup, min_support, min_tips,
                                                       max_nodes, max_overlap)
    jar = _resolve_ecosim_jar(ecosim_jar)
    jar_version = _jar_version(jar) if jar and Path(jar).exists() else None
    notes = []
    other_version = jar_version is not None and baseline_version != jar_version
    refresh = bool(to_run) and (refresh_baseline == "always" or (refresh_baseline == "auto" and other_version))
    if refresh and other_version:
        notes.append(f"The whole-tree result in the folder was saved by EcoSim {baseline_version}, and the subtrees "
                     f"are run with {jar_version}: the whole tree was run again with {jar_version} "
                     f"({SUBDIR}/{WHOLE_TREE}_results.xml) and the nodes are compared with that, not with the folder's.")
    elif other_version:
        notes.append(f"The whole-tree result was saved by EcoSim {baseline_version}, the subtrees are run with "
                     f"{jar_version}: differences may come from the version.")
    if not support:
        notes.append("No support values could be read (full_core_tree_support.nwk missing, or not this tree)"
                     + (": every node counts as a candidate." if min_support <= 0 else
                        ", so no node qualifies. --min-support 0 runs the nodes whatever their support."))
    both = outgroup_mode == "both"
    main_mode = "sister" if outgroup_mode == "sister" else "original"
    whole_stems = ([WHOLE_TREE] if refresh else []) + [_stem(WHOLE_TREE, k) for k in range(2, repeats + 1) if to_run]
    n_runs = len(to_run) * (repeats + int(both)) + len(whole_stems)
    print(f"EcoSim below each node ({tree_source}): {len(to_run) + len(over_cap) + len(near)} candidate node(s) with "
          f"support >= {min_support:g} and {min_tips}+ tips; running {len(to_run)}"
          + (f", {len(near)} passed over as nearly the same tips as a node that is run (--max-overlap {max_overlap:g}; "
             "1 runs them too)" if near else "")
          + (f", {len(over_cap)} over the cap of {max_nodes} left out" if over_cap else "") + ".")
    print(f"  {n_runs} EcoSim run(s) expected: {len(to_run)} node(s) x {repeats} repeat(s)"
          + (f", {len(to_run)} with the sister outgroup" if both else "")
          + (f", the whole tree {len(whole_stems)} more time(s)" if whole_stems else "")
          + ". Each takes at most about as long as the full core genome's run (EcoSim's 'full core' row in "
            "step_timings.csv). Finished runs from an earlier call are reused.")
    for clade in to_run:
        print(f"    {node_id[clade]}: {clade.count_terminals()} tips, support "
              + ("unknown" if support.get(clade) is None else f"{support[clade]:.3f}"))
    for clade, twin in near.items():
        print(f"    {node_id[clade]}: {clade.count_terminals()} tips, not run: "
              f"{tip_overlap(_tips(clade), _tips(twin)):.0%} of its tips shared with {node_id[twin]}")
    for note in notes:
        print(f"  Note: {note}")
    if dry_run:
        return None

    work = out / SUBDIR
    inputs = work / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    parents = _parents(tree)
    used_outgroup, wanted = {}, set()  # (clade, mode) -> outgroup tip name; the stems of every run asked for
    for clade in to_run:
        for mode in ("original", "sister") if both else (main_mode,):
            subtree, used_outgroup[clade, mode] = build_subtree(tree, clade, parents, outgroup, mode)
            names = ([f"{node_id[clade]}_sister"] if both and mode == "sister"
                     else [_stem(node_id[clade], k) for k in range(1, repeats + 1)])
            for stem in names:
                write_inputs(inputs, stem, subtree, used_outgroup[clade, mode], length)
            wanted.update(names)
    if whole_stems:
        whole = copy.deepcopy(tree)
        for clade in whole.get_nonterminals():
            clade.name = clade.confidence = None
        for stem in whole_stems:
            write_inputs(inputs, stem, whole, outgroup, length)
        wanted.update(whole_stems)
    # run_ecosim_batch runs every FASTA in the folder, so what an earlier call with other settings left goes.
    for path in list(inputs.iterdir()) + list(work.glob("*_results.xml")):
        stem = path.name[:-len("_results.xml")] if path.name.endswith("_results.xml") else path.stem
        if path.is_file() and stem not in wanted and not path.name.startswith("sequence_"):
            path.unlink()

    seconds = {}

    def timed(name, took):
        seconds[Path(name).stem] = took
        if on_timed:
            on_timed(name, took)

    if wanted:
        runner(fasta_dir=str(inputs), tree_dir=str(inputs), output_dir=str(work), ecosim_jar=ecosim_jar,
               ecosim_dir=ecosim_dir, memory_gb=memory_gb, threads=threads, on_timed=timed)

    def parsed(stem):
        path = work / f"{stem}_results.xml"
        result = parse_ecosim_xml(path) if path.exists() else None
        return result if result and result["ecotypes"] else None

    again = {stem: parsed(stem) for stem in whole_stems}
    baselines, sources = [], []
    if refresh and not again[WHOLE_TREE]:
        notes.append(f"The whole tree's run with this EcoSim failed, so the nodes are compared with {FULL_CORE_XML} "
                     f"(EcoSim {baseline_version}).")
    if not (refresh and again[WHOLE_TREE]):
        baselines, sources = [baseline], [FULL_CORE_XML]
    for stem in whole_stems:
        if again[stem]:
            baselines.append(again[stem])
            sources.append(f"{SUBDIR}/{stem}_results.xml")
    baseline = baselines[0]
    ingroup = _tips(tree.root) - {outgroup}
    baseline_fit_ok = False if any(b["fit_ok"] is False for b in baselines) else baseline["fit_ok"]
    if baseline_fit_ok is False:
        notes.append("A whole-tree run found no fit (fit_ok False), so agreement with the whole tree's ecotypes is "
                     "reported but not counted in the verdicts, and no node is called good.")
    whole_same = repeatability(baselines, ingroup)
    if whole_same is not None:
        notes.append(f"The {len(baselines)} whole-tree runs gave {', '.join(str(len(b['ecotypes'])) for b in baselines)} "
                     f"ecotypes; adjusted Rand index between them {whole_same:.2f}"
                     + (": the whole-tree result is itself not reproducible, which limits what any comparison with "
                        "it can show." if whole_same < ARI_USABLE else "."))

    depth = tree.depths()
    results = {clade: [r for r in (parsed(_stem(node_id[clade], k)) for k in range(1, repeats + 1)) if r]
               for clade in to_run}
    rows = []
    for clade in to_run:
        ancestor = parents.get(clade)
        while ancestor is not None and not results.get(ancestor):
            ancestor = parents.get(ancestor)
        tips, name = _tips(clade), node_id[clade]
        row = score_node(name, tips, support.get(clade), depth[clade], results[clade], baselines,
                         node_id[ancestor] if ancestor is not None else WHOLE_TREE,
                         results[ancestor] if ancestor is not None else None, planned=repeats)
        first = next((_stem(name, k) for k in range(1, repeats + 1) if parsed(_stem(name, k))), None)
        row.update(status="run", outgroup=used_outgroup[clade, main_mode],
                   seconds=_mean([seconds.get(_stem(name, k)) for k in range(1, repeats + 1)]),
                   result_file=f"{SUBDIR}/{first}_results.xml" if first else "")
        if both:
            other = parsed(f"{name}_sister")
            row["sister_outgroup"] = used_outgroup[clade, "sister"]
            if other and first:
                row["sister_ecotype_count"] = len(other["ecotypes"])
                row["sister_adjusted_rand_index"] = _adjusted_rand_index(_labels(other, tips), _labels(results[clade][0], tips))
                bins = _bins(work / f"{name}_sister_results.xml"), _bins(work / f"{first}_results.xml")
                row["sister_same_binning"] = None if None in bins else bins[0] == bins[1]
        row["verdict"], row["why"] = judge(row, baseline_fit_ok)
        rows.append(row)
    # "near" and "overlap" are for the summary; the CSV says it in status.
    not_run = [{"node": node_id[clade], "support": support.get(clade), "tips": clade.count_terminals(),
                "root_distance": depth[clade], "status": f"not run: over the cap of {max_nodes} nodes"}
               for clade in over_cap]
    not_run += [{"node": node_id[clade], "support": support.get(clade), "tips": clade.count_terminals(),
                 "root_distance": depth[clade], "status": NEAR_DUPLICATE + node_id[twin], "near": node_id[twin],
                 "overlap": tip_overlap(_tips(clade), _tips(twin))} for clade, twin in near.items()]
    not_run.sort(key=lambda row: (-row["tips"], row["root_distance"], int(row["node"][1:])))  # as the candidates

    with open(out / OUTPUTS[0], "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(_csv_row(row) for row in rows + not_run)
    labelled = copy.deepcopy(tree)
    for clade, original in zip(labelled.find_clades(), tree.find_clades()):
        if not clade.is_terminal():
            clade.name, clade.confidence = node_id[original], None
    Phylo.write(labelled, out / OUTPUTS[1], "newick", format_branch_length="%1.10f")
    info = {"tree_source": tree_source, "baseline_source": ", ".join(sources),
            "baseline_ecotypes": "/".join(str(len(b["ecotypes"])) for b in baselines),
            "baseline_fit_ok": baseline_fit_ok, "ingroup": len(ingroup), "min_support": min_support,
            "min_tips": min_tips, "max_nodes": "all" if max_nodes is None else max_nodes, "counts": counts,
            "outgroup_mode": outgroup_mode, "repeats": repeats, "notes": notes, "max_overlap": max_overlap}
    (out / OUTPUTS[2]).write_text("\n".join(summarise(rows, not_run, info)))
    for row in rows:
        took = "" if row.get("seconds") is None else f", {row['seconds']:.1f}s per run"
        print(f"  {row['node']} ({row['tips']} tips{took}): {row['verdict']}. {row['why']}")
    print(f"Saved {out / OUTPUTS[2]}")
    return out / OUTPUTS[2]


def _default_ecosim_dir():
    """ECOSIM_DIR as pipeline.py resolves it (the bundled helpers for this platform), for a standalone run."""
    try:
        import pipeline
        return pipeline.ECOSIM_DIR
    except Exception:  # run from another folder: the variable, or the folder beside the jar
        return os.environ.get("ECOSIM_DIR") or str(Path(__file__).resolve().parent.parent / "tools")


if __name__ == "__main__":
    import shutil
    import subprocess

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ecosim_out_dir")
    parser.add_argument("--min-support", type=float, default=SUPPORT_STRONG,
                        help="SH-like support a node needs (default: %(default)s; 0 runs nodes whatever their support)")
    parser.add_argument("--min-tips", type=int, default=MIN_TIPS, help="tips a node needs (default: %(default)s)")
    parser.add_argument("--max-nodes", type=int, default=MAX_NODES,
                        help="nodes to run, the largest first (default: %(default)s; 0 = every candidate)")
    parser.add_argument("--max-overlap", type=float, default=MAX_OVERLAP,
                        help="pass over a node sharing more than this share of its tips (Jaccard) with a larger node "
                             "already chosen, so the runs cover different clades (default: %(default)s; 1 = no limit, "
                             "near-duplicates are run too; 0 = only nodes with no tip in common)")
    parser.add_argument("--repeats", type=int, default=REPEATS,
                        help="EcoSim runs per subtree and of the whole tree; its fit is stochastic (default: %(default)s)")
    parser.add_argument("--outgroup", choices=OUTGROUP_MODES, default="original",
                        help="tip attached above each subtree as its outgroup (default: %(default)s; both adds one run per node)")
    parser.add_argument("--refresh-baseline", choices=("auto", "always", "never"), default="auto",
                        help="repeat the whole-tree run when its result is from another EcoSim version (default: auto)")
    parser.add_argument("--tree", help="rooted Newick tree EcoSim was given (default: ../rerooted_trees, else the XML's)")
    parser.add_argument("--dry-run", action="store_true", help="list the nodes and the number of EcoSim runs, then stop")
    parser.add_argument("--threads", type=int, default=None)
    parser.add_argument("--memory-gb", type=int, default=6)
    args = parser.parse_args()
    # The conda env's Java when the env is not activated: macOS has a /usr/bin/java that only says none is installed.
    jvm = Path(sys.prefix) / "lib" / "jvm" / "bin"
    java = shutil.which("java")
    if (jvm / "java").exists() and (not java or subprocess.run([java, "-version"], capture_output=True).returncode):
        os.environ["PATH"] = f"{jvm}{os.pathsep}{os.environ.get('PATH', '')}"
    run_subtree_ecosim(args.ecosim_out_dir, tree_path=args.tree, min_support=args.min_support, min_tips=args.min_tips,
                       max_nodes=args.max_nodes or None, max_overlap=args.max_overlap, repeats=args.repeats,
                       outgroup_mode=args.outgroup,
                       refresh_baseline=args.refresh_baseline, dry_run=args.dry_run,
                       ecosim_dir=None if args.dry_run else _default_ecosim_dir(),
                       memory_gb=args.memory_gb, threads=args.threads)
