import csv
import re
import statistics
import xml.etree.ElementTree as ET
from collections import Counter
from math import comb, isfinite
from pathlib import Path

try:
    from steps.rarefaction import FULL_CORE_NAME
except ImportError:  # run as a script: python steps/parsing.py
    from rarefaction import FULL_CORE_NAME

_RAREFACTION_RE = re.compile(r"_g(\d+)_t(\d+)")
FULL_CORE_XML = f"{FULL_CORE_NAME}_results.xml"
# The level of a replicate that is a run of the whole core genome, as steps/rarefaction_counts.py stores it
# (its ALL_GENES), and the name of that level's column in ecotype_support.csv.
WHOLE_CORE_LEVEL = "all"
WHOLE_CORE_SUPPORT = "support_all"
# EcoSim's names for <criterion value>, its fit tolerance: a simulation counts towards the likelihood when
# its bin counts are within this factor of the observed ones. A run starts at 3 and EcoSim lowers it each
# time the hill climb ends with zero likelihood.
_CRITERION_LABELS = {"1": "5.00x", "2": "2.00x", "3": "1.50x", "4": "1.25x", "5": "1.10x", "6": "1.05x"}

def replicate_key(filename):
    """(gene_count, trial) from a rarefaction file name; ("full", "") for the full core genome."""
    if Path(filename).name.startswith(FULL_CORE_NAME):
        return "full", ""
    match = _RAREFACTION_RE.search(filename)
    return match.groups() if match else ("", "")

def count_ecotypes_in_file(file_path):
    try:
        # Count only demarcated ecotypes (matches post_processing.py). A bare
        # './/ecotype' also matches ecotype elements outside the demarcation
        # block and inflates the count.
        return len(ET.parse(file_path).getroot().findall('.//demarcation/ecotypes/ecotype'))
    except ET.ParseError as e:
        print(f"Error parsing {file_path}: {e}")
        return None

def summarize_ecotypes_in_folder(folder_path):
    summary = {}
    for xml_file in Path(folder_path).glob('*.xml'):
        count = count_ecotypes_in_file(xml_file)
        if count is not None:
            summary[xml_file.name] = count
    return summary

def load_clone_map(clone_map_path):
    """Read the clone_groups.csv from dedup_clones.py into {representative: [members]}."""
    groups = {}
    if clone_map_path and Path(clone_map_path).exists():
        with open(clone_map_path, newline="") as handle:
            for row in csv.DictReader(handle):
                groups.setdefault(row["representative"], []).append(row["member"])
    return groups

def _fit_ok(hillclimb):
    """False when the hill climb found no fit: no result, a likelihood at or below 1e-6 (EcoSim's own test
    for "zero likelihood"), or an npop, omega or sigma that is not a finite number. None when the result
    states no likelihood at all, as a file from another EcoSim version may: not known is not the same as
    not fitted."""
    try:
        parameters = [float(hillclimb.get(name)) for name in ("npop", "omega", "sigma")]
    except (AttributeError, TypeError, ValueError):  # no <hillclimb> result, or one without these attributes
        return False
    if not all(isfinite(value) for value in parameters):
        return False
    if hillclimb.get("likelihood") is None:
        return None
    try:
        return float(hillclimb.get("likelihood")) > 1e-6
    except ValueError:
        return False

def parse_ecosim_xml(file_path):
    """
    Parse one EcoSim result XML into a dict with the outgroup, the newick tree
    EcoSim ran on, the hill-climb npop/omega/sigma, and the demarcated ecotypes
    as [{"number", "members": [...]}, ...]. Returns None if the XML is invalid.

    criterion, likelihood and fit_ok say how well the hill climb fitted: EcoSim saves
    a result and demarcates ecotypes from it even when it found no fit at all.
    """
    try:
        root = ET.parse(file_path).getroot()
    except ET.ParseError as e:
        print(f"Error parsing {file_path}: {e}")
        return None

    outgroup = root.find("./phylogeny/outgroup")
    tree = root.find("./phylogeny/tree")
    hillclimb = root.find("./hillclimb/result")
    criterion = root.find("./criterion")
    criterion = criterion.get("value") if criterion is not None else None

    def ci(name):
        lower, upper = root.find(f"./{name}CI/lower"), root.find(f"./{name}CI/upper")
        return (lower.get("value"), upper.get("value")) if lower is not None and upper is not None else (None, None)
    ecotypes = [
        {"number": int(eco.get("number", i + 1)),
         "members": [m.get("name") for m in eco.findall("member")]}
        for i, eco in enumerate(root.findall("./demarcation/ecotypes/ecotype"))
    ]
    return {
        "file": Path(file_path).name,
        "outgroup": outgroup.get("value") if outgroup is not None else None,
        "tree": tree.get("value") if tree is not None else None,
        "npop": hillclimb.get("npop") if hillclimb is not None else None,
        "omega": hillclimb.get("omega") if hillclimb is not None else None,
        "sigma": hillclimb.get("sigma") if hillclimb is not None else None,
        # EcoSim's own confidence intervals ((lower, upper), or (None, None) when it skipped one)
        "npop_ci": ci("npop"),
        "omega_ci": ci("omega"),
        "sigma_ci": ci("sigma"),
        # The fit tolerance EcoSim ended at (as it labels it, e.g. "1.50x") and the likelihood it reached there
        "criterion": _CRITERION_LABELS.get(criterion, criterion),
        "likelihood": hillclimb.get("likelihood") if hillclimb is not None else None,
        "fit_ok": _fit_ok(hillclimb),
        "ecotypes": ecotypes,
    }

def get_ecotype_membership(file_path, clone_map=None):
    """
    {taxon: ecotype_number} for one EcoSim XML. With a clone_map, genomes that
    were collapsed before EcoSim get their representative's ecotype.
    """
    result = parse_ecosim_xml(file_path)
    if result is None:
        return None
    clone_map = clone_map or {}
    return {taxon: eco["number"]
            for eco in result["ecotypes"]
            for member in eco["members"]
            for taxon in clone_map.get(member, [member])}

def write_membership_csv(folder_path, clone_map_path=None, csv_path=None):
    """
    Write taxon -> ecotype for every EcoSim XML in folder_path to
    ecotype_membership.csv (one row per replicate and genome, clones expanded).
    Returns the CSV path, or None if there was nothing to parse.
    """
    clone_map = load_clone_map(clone_map_path)
    rep_of = {m: rep for rep, members in clone_map.items() for m in members}

    rows = []
    for xml_file in sorted(Path(folder_path).glob("*.xml")):
        result = parse_ecosim_xml(xml_file)
        if result is None:
            continue
        gene_count, trial = replicate_key(result["file"])
        for eco in result["ecotypes"]:
            genomes = [t for m in eco["members"] for t in clone_map.get(m, [m])]
            for taxon in genomes:
                rows.append([result["file"], gene_count, trial, eco["number"],
                             len(genomes), taxon, rep_of.get(taxon, taxon)])

    if not rows:
        return None
    csv_path = csv_path or str(Path(folder_path) / "ecotype_membership.csv")
    with open(csv_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["file", "gene_count", "trial", "ecotype", "ecotype_size",
                         "taxon", "representative"])
        writer.writerows(rows)
    return csv_path

def _adjusted_rand_index(labels_a, labels_b):
    """Adjusted Rand index of two {taxon: cluster} maps, over the taxa they share."""
    shared = labels_a.keys() & labels_b.keys()
    n = len(shared)
    if n < 2:
        return None
    pairs = sum(comb(c, 2) for c in Counter((labels_a[t], labels_b[t]) for t in shared).values())
    rows = sum(comb(c, 2) for c in Counter(labels_a[t] for t in shared).values())
    cols = sum(comb(c, 2) for c in Counter(labels_b[t] for t in shared).values())
    expected = rows * cols / comb(n, 2)
    maximum = (rows + cols) / 2
    if maximum == expected:  # both partitions all-singletons or one cluster
        return 1.0
    return (pairs - expected) / (maximum - expected)

# What a replicate did with a full-core ecotype it did not reproduce exactly (see classify_ecotype).
OUTCOMES = ("exact", "split", "lumped", "mixed")
# The by-gene-count table also gives the outcomes for full-core ecotypes of this many members or more
# alone: only a large ecotype can be split, so the overall shares hide what happens to them.
LARGE_ECOTYPE = 10
# The full core result is called unusually coarse (or fine) when fewer than this share of the draws have
# as few (or as many) ecotypes as it has: it lies outside the middle 90% of the draws.
_REFERENCE_TAIL = 0.05
# With fewer draws than this, the full core result being below or above all of them is too likely by
# chance (2 in 6 for five draws) to warn about; the table still gives the counts.
_MIN_DRAWS_TO_WARN = 10

def classify_ecotype(members, replicate_sets):
    """
    What one replicate's demarcation did with one full-core ecotype: (outcome, pieces, jaccard).

    - "exact": the replicate has an ecotype with exactly these members.
    - "split": the members are exactly the union of two or more whole replicate ecotypes
      (pieces says how many): the replicate cut the same group finer.
    - "lumped": the ecotype lies wholly inside one larger replicate ecotype: cut coarser.
    - "mixed": anything else (some members grouped with outsiders and others not, or members the
      replicate did not demarcate). Replicates that share the full-core tree cannot produce it.

    pieces is the number of replicate ecotypes holding any of the members. jaccard is the best overlap
    of the ecotype with any one replicate ecotype (shared members / members of either), 1.0 when exact.
    """
    members = frozenset(members)
    touching = [s for s in replicate_sets if s & members]
    jaccard = max((len(s & members) / len(s | members) for s in touching), default=0.0)
    if members in touching:
        return "exact", 1, 1.0
    if len(touching) >= 2 and frozenset().union(*touching) == members:
        return "split", len(touching), jaccard
    if len(touching) == 1 and members < touching[0]:
        return "lumped", 1, jaccard
    return "mixed", len(touching), jaccard

def reference_position(n_full, draw_counts):
    """
    Where the full core result's ecotype count lies among the draws': "coarser" when fewer than 5% of
    the draws have as few ecotypes as it has, "finer" when fewer than 5% have as many, else "within"
    (the middle 90%). A coarse reference has its large ecotypes split by nearly every draw and a fine
    one has its small ecotypes lumped, whatever the genes drawn, so every support value follows from it.
    """
    n = len(draw_counts)
    if sum(c <= n_full for c in draw_counts) / n < _REFERENCE_TAIL:
        return "coarser"
    if sum(c >= n_full for c in draw_counts) / n < _REFERENCE_TAIL:
        return "finer"
    return "within"

def _reference_warning(n_full, draw_counts, where):
    """A plain sentence for a reference outside the middle 90% of enough draws, else ""."""
    position = reference_position(n_full, draw_counts)
    if position == "within" or len(draw_counts) < _MIN_DRAWS_TO_WARN:
        return ""
    n = len(draw_counts)
    spread = (f"median {statistics.median(draw_counts):g}, range {min(draw_counts)} to {max(draw_counts)}")
    if position == "coarser":
        return (f"The full core genome run has {n_full} ecotypes and {sum(c > n_full for c in draw_counts)} "
                f"of the {n} draws {where} have more ({spread}). Its cut is unusually coarse, so the "
                "draws split its larger ecotypes and their support is low for that reason.")
    return (f"The full core genome run has {n_full} ecotypes and {sum(c < n_full for c in draw_counts)} "
            f"of the {n} draws {where} have fewer ({spread}). Its cut is unusually fine, so the "
            "draws merge its smaller ecotypes and their support is low for that reason.")


def _replicate_result_files(folder):
    """The EcoSim result files in a folder that are a rarefaction replicate's by their names, in the order
    of their names. The full core genome's own result is not a replicate."""
    return [xml_file for xml_file in sorted(Path(folder).glob("*.xml"))
            if replicate_key(xml_file.name)[0] not in ("", "full")]


def _replicates_in_folder(folder):
    """The rarefaction replicates saved as EcoSim result files in a folder (one tree per replicate keeps
    them so), as compare_to_full_core takes them: dicts with file, gene_count, trial, ecotypes (lists of
    members), criterion, fit_ok. The full core genome's own result is not a replicate."""
    replicates = []
    for xml_file in _replicate_result_files(folder):
        gene_count, trial = replicate_key(xml_file.name)
        result = parse_ecosim_xml(xml_file)
        if result is None:
            continue
        replicates.append({"file": xml_file.name, "gene_count": int(gene_count), "trial": int(trial),
                           "ecotypes": [eco["members"] for eco in result["ecotypes"]],
                           "criterion": result["criterion"], "fit_ok": result["fit_ok"]})
    return replicates


def compare_to_full_core(folder_path, replicates=None):
    """
    Compare every rarefaction replicate with the species' result
    (full_core_genome_results.xml). Writes, into folder_path:

    - rarefaction_comparison.csv: per replicate, its ecotype count, the full-core
      count, the adjusted Rand index between the two demarcations, the share of
      full-core ecotypes it recovers with exactly the same members, and its fit
      (criterion, fit_ok; see parse_ecosim_xml).
    - rarefaction_by_gene_count.csv: the same, summarised per gene count, with the number of
      ecotypes that occurs most often (modal_ecotypes; the smallest of several that tie) and in
      how many replicates. Replicates that did not fit are counted in failed_fits and are part
      of every average.
    - ecotype_support.csv: for each full-core ecotype, how often each gene count
      recovers it exactly (support_g<genes>), and how often the runs of the whole core
      genome do (support_all).

    replicates: the replicates as dicts with file, gene_count, trial, ecotypes (lists of members),
    criterion and fit_ok, as steps/rarefaction_counts.py stores them, there with level and chosen as
    well; one without ecotypes (no result) is left out. Without the argument they are the replicate
    result files in the folder.

    The runs of the whole core genome (level "all") are the last level of the three tables, in the first
    two under the number of its genes. One of them is the species' result itself (chosen). It has its row
    and is counted among its level's numbers of ecotypes, but a result is not compared with itself: the
    level's two averages and support_all are those of the other runs, and are left out where there is no
    other.

    Members are compared as EcoSim saw them (clone representatives), since every
    replicate uses the same deduplicated sequences. Returns the written paths,
    or [] when there is no full-core result.
    """
    folder = Path(folder_path)
    full = parse_ecosim_xml(folder / FULL_CORE_XML) if (folder / FULL_CORE_XML).exists() else None
    if not full or not full["ecotypes"]:
        return []

    full_labels = {m: eco["number"] for eco in full["ecotypes"] for m in eco["members"]}
    full_sets = {eco["number"]: frozenset(eco["members"]) for eco in full["ecotypes"]}

    given = _replicates_in_folder(folder) if replicates is None else replicates
    runs = []
    for replicate in given:
        if not replicate.get("ecotypes"):
            continue
        labels = {m: number for number, members in enumerate(replicate["ecotypes"], start=1) for m in members}
        sets = {frozenset(members) for members in replicate["ecotypes"]}
        whole = replicate.get("level") == WHOLE_CORE_LEVEL
        runs.append({"whole": whole, "gene_count": int(replicate["gene_count"]), "trial": int(replicate["trial"]),
                     "file": replicate["file"], "count": len(replicate["ecotypes"]),
                     "ari": _adjusted_rand_index(full_labels, labels),
                     "recovered": {num for num, members in full_sets.items() if members in sets},
                     "criterion": replicate["criterion"], "fit_ok": replicate["fit_ok"],
                     "is_result": whole and replicate.get("chosen") is True})
    if not runs:
        return []
    runs.sort(key=lambda run: (run["whole"], run["gene_count"], run["trial"], run["file"]))
    n_full = len(full["ecotypes"])

    def fmt(x):
        return "" if x is None else f"{x:.4f}"

    per_replicate = folder / "rarefaction_comparison.csv"
    with open(per_replicate, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["file", "gene_count", "trial", "ecotype_count", "full_core_ecotype_count",
                         "difference", "adjusted_rand_index", "full_core_ecotypes_recovered",
                         "criterion", "fit_ok"])
        for run in runs:
            writer.writerow([run["file"], run["gene_count"], run["trial"], run["count"], n_full,
                             run["count"] - n_full, fmt(run["ari"]), fmt(len(run["recovered"]) / n_full),
                             run["criterion"], run["fit_ok"]])

    levels = {}  # (a run of the whole core genome?, number of genes) -> its runs, the whole core genome last
    for run in runs:
        levels.setdefault((run["whole"], run["gene_count"]), []).append(run)
    # What a level is compared by: its runs other than the species' result itself.
    others = {level: [run for run in reps if not run["is_result"]] for level, reps in levels.items()}
    per_count = folder / "rarefaction_by_gene_count.csv"
    with open(per_count, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["gene_count", "replicates", "mean_ecotypes", "median_ecotypes", "min_ecotypes",
                         "max_ecotypes", "full_core_ecotype_count", "mean_adjusted_rand_index",
                         "mean_full_core_ecotypes_recovered", "failed_fits", "modal_ecotypes", "modal_replicates"])
        for level, reps in levels.items():
            counts = [run["count"] for run in reps]
            aris = [run["ari"] for run in others[level] if run["ari"] is not None]
            tally = Counter(counts)
            most = max(tally.values())
            writer.writerow([level[1], len(reps), fmt(statistics.mean(counts)), statistics.median(counts),
                             min(counts), max(counts), n_full,
                             fmt(statistics.mean(aris)) if aris else "",
                             fmt(statistics.mean(len(run["recovered"]) / n_full for run in others[level]))
                             if others[level] else "",
                             sum(run["fit_ok"] is False for run in reps),
                             min(count for count, times in tally.items() if times == most), most])

    compared = [level for level in levels if others[level]]
    support = folder / "ecotype_support.csv"
    with open(support, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["ecotype", "size"]
                        + [WHOLE_CORE_SUPPORT if whole else f"support_g{genes}" for whole, genes in compared]
                        + ["members"])
        for eco in full["ecotypes"]:
            num = eco["number"]
            writer.writerow([num, len(eco["members"])]
                            + [fmt(sum(num in run["recovered"] for run in others[level]) / len(others[level]))
                               for level in compared]
                            + [";".join(eco["members"])])

    return [per_replicate, per_count, support]

def write_tree_support(xml_path, support_tree_path, csv_path):
    """
    FastTree SH-like support for each ecotype in one EcoSim XML, written to csv_path.

    Read off the unrooted tree by bipartition (members vs. every other leaf), so the
    rooting cannot move a value onto the wrong branch. An ecotype without such a
    branch is not a clade (support blank); single-member ecotypes have no internal branch.
    An ecotype holding the whole ingroup is a clade, but its branch is the outgroup's own,
    which carries no support value (support blank).
    Returns csv_path, or None if the XML or the tree is unreadable.
    """
    from Bio import Phylo

    result = parse_ecosim_xml(xml_path)
    if result is None or not Path(support_tree_path).exists():
        return None
    tree = Phylo.read(support_tree_path, "newick")
    leaves = frozenset(t.name for t in tree.get_terminals())
    support, splits = {}, set()
    for clade in tree.find_clades():
        if clade is not tree.root:
            side = frozenset(t.name for t in clade.get_terminals())
            splits.update((side, leaves - side))
            if clade.confidence is not None:
                support[side] = support[leaves - side] = clade.confidence

    with open(csv_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["ecotype", "size", "is_clade", "sh_support"])
        for eco in result["ecotypes"]:
            members = frozenset(eco["members"])
            value = support.get(members) if len(members) > 1 else None
            writer.writerow([eco["number"], len(members),
                             "" if len(members) == 1 else members in splits,
                             "" if value is None else f"{value:.3f}"])
    return csv_path

if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Ecotype counts and taxon -> ecotype membership from EcoSim XMLs")
    parser.add_argument("folder", nargs="?", default="ecosim_results", help="Folder of EcoSim XML files")
    parser.add_argument("--clone-map", default=None,
                        help="clone_groups.csv from dedup_clones.py (default: <folder>/clone_groups.csv if present)")
    args = parser.parse_args()

    summary = summarize_ecotypes_in_folder(args.folder)
    print("Ecotype Counts per File:")
    for filename, count in sorted(summary.items()):
        print(f"{filename}: {count} ecotype{'' if count == 1 else 's'}")

    clone_map = args.clone_map or str(Path(args.folder) / "clone_groups.csv")
    path = write_membership_csv(args.folder, clone_map)
    if path:
        print(f"Membership saved to {path}")
    # On one tree for every replicate, step 8 stores the replicates in one file instead of a result file each.
    stored = None
    if (Path(args.folder) / "rarefaction_replicates.jsonl.gz").exists():
        try:
            from steps.rarefaction_counts import ECOSIM, STORE, read_store
        except ImportError:  # run as a script: python steps/parsing.py
            from rarefaction_counts import ECOSIM, STORE, read_store
        rows = read_store(Path(args.folder) / STORE)
        if rows:
            stored = [row for row in rows if row["method"] == ECOSIM]
        elif _replicate_result_files(args.folder):
            # A store that is empty, cut off or damaged gives no replicate. Comparing its none would leave
            # the folder without the tables and without a word: the result files are what there is to go by.
            print(f"No replicate can be read from the stored replicates ({STORE}): the replicates' result files "
                  "in this folder are compared instead.")
        else:
            # The folder of a run on the one tree, which keeps no result file per replicate: there is nothing
            # to compare, and the tables step 9 made of the replicates stay.
            print(f"No replicate can be read from the stored replicates ({STORE}), and this folder has no "
                  "replicate result file either: the rarefaction's tables are left as they are.")
    for path in compare_to_full_core(args.folder, stored):
        print(f"Saved {path}")
