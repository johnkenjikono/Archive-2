"""
At what depth of the tree do habitat differences appear?

--niche tests whether habitat goes with ecotype membership. Ecotypes may be too fine or too coarse a
level for that, so this step repeats the test while climbing the rooted tree from the ecotypes to the
root: sister ecotypes are merged at their parent node, the test is run again, and so on.

Reads from an EcoSim output folder: ecotype_membership.csv, genome_metadata.csv (--niche's labels),
clone_groups.csv, and the rooted tree EcoSim ran on (inside the full core genome XML; without the XML,
the one tree in ../rerooted_trees, or --tree).

Two kinds of test, per variable (niche and host by default):
  levels  the genomes are partitioned by cutting the tree, from the ecotypes (level 0) down to two
          groups, and habitat x group is tested at each cut (chi-squared, Cramer's V, permutation p,
          as niche_metadata.association). Nodes are merged from the tips towards the root, in order of
          their distance from the root: the partition with k groups is the tree cut at that distance.
  nodes   at each node above the ecotypes, do its child clades differ in habitat composition? Habitat
          labels are permuted among the genomes below that node only; Benjamini-Hochberg q across nodes.

What is done with the awkward cases:
  - genomes with no label for the variable are left out, and the tree is reduced to the tips that still
    hold a genome (a node left with one child is passed through), so every merge changes the grouping;
  - the outgroup is not in an ecotype and is left out; a tip with no ecotype genome is ignored;
  - collapsed clones sit on their representative's tip, each counted as a genome with its own label
    (clone_groups.csv), as in ecotype_membership.csv;
  - an ecotype that is not one clade on the tree: level 0 tests the ecotypes as EcoSim gave them (the
    same test as ecotype_niche_association.csv). For climbing, such an ecotype is split into its
    largest single-ecotype clades (named 3#1, 3#2 ...), which is reported as its own level-0 row, and
    the pieces come together again at the node that holds them all, with whatever sits between them;
  - tiny groups: a node is tested only if at least two of its child clades hold MIN_SIZE (5) or more
    labelled genomes; smaller children are left out of that node's test and the node says so. The level
    tests keep every labelled genome, so that all levels test the same genomes (the permutation p-value
    is valid for sparse tables), and report how many groups are below MIN_SIZE. Cramer's V is inflated
    by many small groups, so the levels are compared on the bias-corrected V (Bergsma 2013).

Writes into the EcoSim output folder:
  habitat_tree_levels.csv   one row per variable and level
  habitat_tree_nodes.csv    one row per variable and node above the ecotypes
  habitat_tree_nodes.nwk    the tree with those nodes named (N1, N2 ...), to find them in a tree viewer
  habitat_tree_summary.md   which level is strongest, where the significant splits are, and how far to trust it

  python -m steps.habitat_tree ecosim_output_dir [--variables niche,host] [--tree rooted.nwk] [--min-size 5]
"""
import argparse
import csv
from collections import Counter
from io import StringIO
from math import sqrt
from pathlib import Path

from Bio import Phylo

try:
    from steps import niche_metadata
    from steps.niche_metadata import UNKNOWN, MISSING, association, chi2, load_membership
    from steps.gene_content import bh_qvalues
    from steps.parsing import parse_ecosim_xml, load_clone_map
except ImportError:  # run as a script: python steps/habitat_tree.py
    import niche_metadata
    from niche_metadata import UNKNOWN, MISSING, association, chi2, load_membership
    from gene_content import bh_qvalues
    from parsing import parse_ecosim_xml, load_clone_map

MIN_SIZE = 5       # labelled genomes a child clade needs to take part in a node test
ALPHA = 0.05       # q-value at or below which a level or node is called significant
MARGIN = 0.05      # a higher level "explains habitat better" only if its corrected V beats the ecotypes' by this
DEFAULT_VARIABLES = ("niche", "host")
OUTPUTS = ("habitat_tree_levels.csv", "habitat_tree_nodes.csv", "habitat_tree_nodes.nwk", "habitat_tree_summary.md")
LEVEL_COLUMNS = ("variable", "level", "grouping", "groups", "merged_node", "cut_root_distance", "genomes_with_data",
                 "categories", "chi2", "cramers_v", "cramers_v_corrected", "permutation_p", "q_bh",
                 "smallest_group", "groups_below_min_size", "strongest")
NODE_COLUMNS = ("variable", "node", "split", "merged_at_level", "root_distance", "genomes_with_data", "children",
                "child_ecotypes", "child_genomes", "child_habitats", "tested", "categories", "chi2", "cramers_v",
                "permutation_p", "q_bh", "significant")


class _Node:
    """A node of the tree reduced to the tips that hold a labelled genome."""
    __slots__ = ("clade", "kids", "genomes", "ecotypes", "order")

    def __init__(self, clade, kids, genomes, ecotypes, order):
        self.clade, self.kids, self.genomes, self.ecotypes, self.order = clade, kids, genomes, ecotypes, order


def _natural(names):
    return sorted(names, key=lambda e: (len(e), e))


def name_nodes(tree):
    """{internal clade: 'N1', 'N2' ...} in preorder, the root first. The same for every variable."""
    return {clade: f"N{i}" for i, clade in enumerate(tree.get_nonterminals(order="preorder"), 1)}


def corrected_v(stat, n, rows, cols):
    """Bias-corrected Cramer's V (Bergsma 2013): the plain V grows with the number of small groups."""
    if n < 2 or rows < 2 or cols < 2:
        return None
    phi2 = max(0.0, stat / n - (rows - 1) * (cols - 1) / (n - 1))
    smaller = min(rows - (rows - 1) ** 2 / (n - 1), cols - (cols - 1) ** 2 / (n - 1)) - 1
    return round(sqrt(phi2 / smaller), 3) if smaller > 0 else 0.0


def _reduce(tree, genomes_at, ecotype_of, category_of):
    """The root _Node of the tree reduced to tips with a labelled genome, or None when there is none."""
    reduced = {}
    for order, clade in enumerate(tree.find_clades(order="postorder")):
        if clade.is_terminal():
            genomes = [g for g in genomes_at.get(clade.name, ())
                       if g in ecotype_of and category_of.get(g, UNKNOWN) != UNKNOWN]
            reduced[clade] = _Node(clade, [], genomes, {ecotype_of[g] for g in genomes}, order) if genomes else None
        else:
            kids = [reduced[c] for c in clade.clades if reduced[c]]
            if len(kids) == 1:
                reduced[clade] = kids[0]
            else:
                reduced[clade] = _Node(clade, kids, [g for k in kids for g in k.genomes],
                                       set().union(*(k.ecotypes for k in kids)), order) if kids else None
    return reduced[tree.root]


def _units(root):
    """(units, backbone): the largest single-ecotype clades, and the nodes above them."""
    units, backbone, stack = [], [], [root]
    while stack:
        node = stack.pop()
        if len(node.ecotypes) == 1 or not node.kids:
            units.append(node)
        else:
            backbone.append(node)
            stack.extend(node.kids)
    return sorted(units, key=lambda n: n.order), backbone


def split_ecotypes(tree, genomes_at, ecotype_of):
    """{ecotype: number of clades} for the ecotypes that are not one clade on the tree, labels aside."""
    root = _reduce(tree, genomes_at, ecotype_of, {g: "x" for g in ecotype_of})
    pieces = Counter(next(iter(u.ecotypes)) for u in _units(root)[0] if len(u.ecotypes) == 1) if root else {}
    return {eco: n for eco, n in pieces.items() if n > 1}


def analyse(tree, genomes_at, ecotype_of, category_of, min_size=MIN_SIZE, seed=42, node_id=None):
    """Climb the tree for one variable. Returns (level rows, node rows, info), rows as dicts.
    tree: rooted Bio.Phylo tree. genomes_at: {tip name: [genomes]}. ecotype_of / category_of: per genome."""
    node_id = node_id or name_nodes(tree)
    depth = tree.depths()
    root = _reduce(tree, genomes_at, ecotype_of, category_of)
    placed = set(root.genomes) if root else set()
    genomes = [g for g in ecotype_of if g in placed]  # ecotype_of's order, as niche_metadata tests them
    info = {"genomes": len(genomes), "categories": len({category_of[g] for g in genomes}),
            "ecotypes": len({ecotype_of[g] for g in genomes}), "min_size": min_size, "split_ecotypes": {}}
    if info["ecotypes"] < 2 or info["categories"] < 2:
        return [], [], info

    units, backbone = _units(root)
    pieces = Counter("+".join(_natural(u.ecotypes)) for u in units)
    seen, unit_name = Counter(), {}
    for unit in units:
        eco = "+".join(_natural(unit.ecotypes))
        seen[eco] += 1
        unit_name[unit] = f"{eco}#{seen[eco]}" if pieces[eco] > 1 else eco
    info["split_ecotypes"] = {eco: n for eco, n in pieces.items() if n > 1}

    def partition(closed):
        group, stack = {}, [root]
        while stack:
            node = stack.pop()
            if node in closed or node in unit_name:
                label = unit_name.get(node) or node_id[node.clade]
                group.update((g, label) for g in node.genomes)
            else:
                stack.extend(node.kids)
        return {g: group[g] for g in genomes}

    def level_row(level, grouping, group_of, node=None):
        n, k, c, stat, v, p = association(group_of, category_of, seed)
        sizes = Counter(group_of.values())
        exact = chi2([(group_of[g], category_of[g]) for g in genomes])
        return {"level": level, "grouping": grouping, "groups": k,
                "merged_node": node_id[node.clade] if node else "",
                "cut_root_distance": round(depth[node.clade], 8) if node else "",
                "genomes_with_data": n, "categories": c, "chi2": stat, "cramers_v": v,
                "cramers_v_corrected": corrected_v(exact, n, k, c), "permutation_p": p,
                "smallest_group": min(sizes.values()),
                "groups_below_min_size": sum(size < min_size for size in sizes.values())}

    levels = [level_row(0, "ecotypes", {g: ecotype_of[g] for g in genomes})]
    if info["split_ecotypes"]:
        levels.append(level_row(0, "ecotype clades (ecotypes that are not one clade, split)", partition(set())))
    closed, k_now, merged_at = set(), len(units), {}
    # Deepest node first: closing the nodes further than d from the root is cutting the tree at d.
    for node in sorted(backbone, key=lambda n: (-depth[n.clade], n.order)):
        closed.add(node)
        group_of = partition(closed)
        k = len(set(group_of.values()))
        if k == k_now or k < 2:  # already inside a merged clade (a negative branch length), or the root
            continue
        k_now = k
        merged_at[node] = levels[-1]["level"] + 1
        levels.append(level_row(merged_at[node], f"merged at {node_id[node.clade]}: ecotypes "
                                + ";".join(_natural(node.ecotypes)), group_of, node))
    for row, q in zip(levels, bh_qvalues([row["permutation_p"] for row in levels])):
        row["q_bh"] = round(q, 4)
    significant = [row for row in levels if row["q_bh"] <= ALPHA]
    best = max(significant, key=lambda r: (r["cramers_v_corrected"], -r["groups"])) if significant else None
    for row in levels:
        row["strongest"] = "yes" if row is best else ""

    nodes = []
    for node in sorted(backbone, key=lambda n: (depth[n.clade], n.order)):  # from the root towards the tips
        big = [kid for kid in node.kids if len(kid.genomes) >= min_size]
        row = {"node": node_id[node.clade],
               "split": "sister ecotypes" if all(kid in unit_name for kid in node.kids) else "deeper",
               "merged_at_level": merged_at.get(node, ""), "root_distance": round(depth[node.clade], 8),
               "genomes_with_data": len(node.genomes), "children": len(node.kids),
               "child_ecotypes": " | ".join(unit_name.get(kid) or ";".join(_natural(kid.ecotypes)) for kid in node.kids),
               "child_genomes": " | ".join(str(len(kid.genomes)) for kid in node.kids),
               "child_habitats": " | ".join(
                   " ".join(f"{cat}:{n}" for cat, n in sorted(Counter(category_of[g] for g in kid.genomes).items()))
                   for kid in node.kids)}
        if len(big) < 2:
            row["tested"] = f"no: fewer than two child clades with {min_size}+ labelled genomes"
        else:
            child_of = {g: i for i, kid in enumerate(big) for g in kid.genomes}
            child_of = {g: child_of[g] for g in genomes if g in child_of}
            n, _, c, stat, v, p = association(child_of, category_of, seed)
            if p is None:
                row["tested"] = "no: one habitat only below this node"
            else:
                left_out = len(node.kids) - len(big)
                row.update(tested="yes" + (f" ({left_out} child clade(s) under {min_size} genomes left out)"
                                           if left_out else ""),
                           genomes_with_data=n, categories=c, chi2=stat, cramers_v=v, permutation_p=p)
        nodes.append(row)
    tested = [row for row in nodes if "permutation_p" in row]
    for row, q in zip(tested, bh_qvalues([row["permutation_p"] for row in tested])):
        row["q_bh"] = round(q, 4)
        row["significant"] = "yes" if q <= ALPHA else ""
    return levels, nodes, info


def summarise(variable, levels, nodes, info):
    """Plain-language paragraphs (markdown lines) for one variable."""
    lines = [f"## {variable}", ""]
    if not levels:
        return lines + [f"Not tested: {info['genomes']} genome(s) on the tree have a '{variable}' label, in "
                        f"{info['ecotypes']} ecotype(s) and {info['categories']} categor(y/ies). At least two of each "
                        "are needed.", ""]
    eco = levels[0]
    best = next((row for row in levels if row["strongest"]), None)

    def describe(row):
        where = "the ecotypes themselves" if row["grouping"] == "ecotypes" else row["grouping"]
        return (f"level {row['level']} ({where}; {row['groups']} groups): corrected V = {row['cramers_v_corrected']}, "
                f"V = {row['cramers_v']}, p = {row['permutation_p']}, q = {row['q_bh']}")

    tested = [row for row in nodes if "permutation_p" in row]
    hits = sorted((row for row in tested if row["significant"]), key=lambda r: (r["q_bh"], r["permutation_p"]))
    sisters = [row for row in tested if row["split"] == "sister ecotypes"]
    sister_hits = sum(1 for row in sisters if row["significant"])
    lines += [f"- Ecotype level: {describe(eco)}."]
    if best is None:
        lines += [f"- **No level is significant** (q <= {ALPHA}) between the ecotypes and two groups: no cut of this tree "
                  f"into groups shows an association with {variable} on these labels"
                  + (f". {len(hits)} single split(s) below do differ, which is a narrower claim: two clades differ, "
                     "not the grouping as a whole." if hits else ".")]
    else:
        lines += [f"- **Strongest association:** {describe(best)}."]
        gain = best["cramers_v_corrected"] - eco["cramers_v_corrected"]
        # The strongest level is often one of several near-equal ones: the fewest groups that do about as well.
        coarse = min((row for row in levels if row["q_bh"] <= ALPHA
                      and best["cramers_v_corrected"] - row["cramers_v_corrected"] <= MARGIN), key=lambda r: r["groups"])
        if coarse is not best:
            lines += [f"- Fewest groups within {MARGIN} of that corrected V: {describe(coarse)}."]
        if gain > MARGIN or eco["q_bh"] > ALPHA:
            verdict = (f"**A level above the ecotypes explains {variable} best**: {best['groups']} groups against "
                       f"{eco['groups']} ecotypes, corrected V {best['cramers_v_corrected']} against "
                       f"{eco['cramers_v_corrected']}"
                       + ("" if eco["q_bh"] <= ALPHA else "; the ecotype level itself is not significant") + ".")
        elif coarse["groups"] >= eco["groups"]:
            verdict = (f"**The ecotypes explain {variable} best**: every cut higher in the tree lowers the corrected V "
                       f"by more than {MARGIN}.")
        else:
            verdict = (f"**A level above the ecotypes explains {variable} as well as the ecotypes do, with fewer groups** "
                       f"({coarse['groups']} instead of {eco['groups']}; corrected V {coarse['cramers_v_corrected']} "
                       f"against {eco['cramers_v_corrected']}, and differences under {MARGIN} are not taken as real): these "
                       "labels do not separate the ecotype level from that one"
                       + (f". {sister_hits} tested split(s) between sister ecotypes do differ, though, so some "
                          "ecotype-level splits carry a habitat difference." if sister_hits else
                          ", which is not evidence that the ecotypes within those groups share a habitat."))
        lines += [f"- {verdict}"]
    for kind in ("sister ecotypes", "deeper"):
        of_kind = [row for row in tested if row["split"] == kind]
        lines += [f"- Splits between {'sister ecotypes' if kind == 'sister ecotypes' else 'larger clades (deeper nodes)'}: "
                  f"{sum(1 for row in of_kind if row['significant'])} of {len(of_kind)} tested differ in {variable} "
                  f"(q <= {ALPHA})."]
    if not sisters:
        lines += [f"- Whether sister ecotypes differ in {variable} is not known: no sister-ecotype split could be tested "
                  f"(too few labelled genomes in them)."]
    elif best is not None and best is not eco and not sister_hits:
        lines += [f"- No tested split between sister ecotypes differs, which fits the differences lying above the ecotype "
                  f"level; with only {len(sisters)} such split(s) testable, it does not show it."]
    for row in hits[:10]:
        lines += [f"  - {row['node']} ({row['split']}, {row['root_distance']} from the root): {row['child_ecotypes']} "
                  f"-> {row['child_habitats']}; V = {row['cramers_v']}, q = {row['q_bh']}"]
    if len(hits) > 10:
        lines += [f"  - ... and {len(hits) - 10} more in habitat_tree_nodes.csv"]
    small = eco["groups_below_min_size"]
    lines += ["", "Confidence:",
              f"- {info['genomes']} of {info['total']} genomes have a '{variable}' label and a place on the tree "
              f"({info['categories']} categories, {eco['groups']} ecotypes). Unlabelled genomes are left out"
              + (f"; {info['off_tree']} genome(s) are not on the tree" if info.get("off_tree") else "") + ".",
              f"- {small} of {eco['groups']} ecotypes have fewer than {info['min_size']} labelled genomes. They are kept in "
              "the level tests (the permutation p-value allows for them) but inflate the plain V; compare levels on "
              "the corrected V.",
              f"- {len(tested)} of {len(nodes)} nodes above the ecotypes could be tested; the others have fewer than two "
              f"child clades with {info['min_size']}+ labelled genomes, or one habitat only: a difference there cannot be "
              "seen, which does not rule it out.",
              f"- p-values come from {niche_metadata.PERMUTATIONS} permutations (smallest possible "
              f"{1 / (niche_metadata.PERMUTATIONS + 1):.4f}). q is Benjamini-Hochberg across the {len(levels)} levels, and "
              f"separately across the {len(tested)} tested node(s). The levels are nested, so their tests are not "
              "independent, and the strongest level is picked after looking at all of them: read it as a description, "
              "not as a tested claim that this level beats its neighbours."]
    if info["split_ecotypes"]:
        lines += [f"- {len(info['split_ecotypes'])} ecotype(s) are not one clade among the labelled genomes "
                  f"({', '.join(_natural(info['split_ecotypes']))}); above level 0 they are split into their clades."]
    return lines + [""]


def _load_tree(out, xml_used, tree_path=None):
    """(tree, outgroup tip or None, where it came from), or (None, None, why not)."""
    if tree_path is None and (out / xml_used).exists():
        result = parse_ecosim_xml(out / xml_used)
        if result and result["tree"]:
            return Phylo.read(StringIO(result["tree"]), "newick"), result["outgroup"], xml_used
    if tree_path is None:
        found = sorted((out.parent / "rerooted_trees").glob("*.nwk"), key=lambda p: p.stat().st_mtime)
        if not found:
            return None, None, f"no tree in {xml_used} and none in {out.parent / 'rerooted_trees'}; give --tree"
        tree_path = found[-1]  # ponytail: several rooted trees there (an older species name), so the newest
    return Phylo.read(tree_path, "newick"), None, str(tree_path)


def run_habitat_tree(ecosim_out_dir, variables=DEFAULT_VARIABLES, tree_path=None, min_size=MIN_SIZE, seed=42):
    """Run the step on one EcoSim output folder that --niche has labelled. Returns the summary path, or None."""
    out = Path(ecosim_out_dir)
    for name in OUTPUTS:  # an earlier run's are about other ecotypes or labels
        (out / name).unlink(missing_ok=True)
    membership_csv, metadata_csv = out / "ecotype_membership.csv", out / "genome_metadata.csv"
    if not membership_csv.exists() or not metadata_csv.exists():
        print(f"Habitat along the tree needs {membership_csv.name} and {metadata_csv.name} (from --niche) in {out}; skipped.")
        return None
    xml_used, ecotype_of = load_membership(membership_csv)
    with open(metadata_csv, newline="") as f:
        metadata = {row["accession"]: row for row in csv.DictReader(f)}
    unlisted = [g for g in ecotype_of if g not in metadata]
    if unlisted:  # --niche labels GCA_/GCF_ accessions only
        print(f"Note: {len(unlisted)} genome(s) in {membership_csv.name} are not in {metadata_csv.name} and are left "
              f"out (e.g. {unlisted[0]}).")
    ecotype_of = {g: e for g, e in ecotype_of.items() if g in metadata}
    if not ecotype_of or any(metadata[g].get("ecotype") != e for g, e in ecotype_of.items()):
        print(f"{metadata_csv.name} is not about the ecotypes in {membership_csv.name}: run --niche again; skipped.")
        return None
    tree, outgroup, source = _load_tree(out, xml_used, tree_path)
    if tree is None:
        print(f"Habitat along the tree skipped: {source}.")
        return None

    tips = {tip.name for tip in tree.get_terminals()} - {outgroup}
    representative = {m: rep for rep, members in load_clone_map(out / "clone_groups.csv").items() for m in members}
    genomes_at = {}
    for genome in ecotype_of:
        tip = genome if genome in tips else representative.get(genome)
        if tip in tips:
            genomes_at.setdefault(tip, []).append(genome)
    on_tree = sum(len(g) for g in genomes_at.values())
    node_id = name_nodes(tree)
    whole = split_ecotypes(tree, genomes_at, ecotype_of)
    print(f"Habitat along the tree ({source}): {on_tree} of {len(ecotype_of)} genomes on the tree"
          + (f"; {len(whole)} ecotype(s) are not one clade: {', '.join(_natural(whole))}" if whole else ""))
    if on_tree < len(ecotype_of):
        missing = [g for g in ecotype_of if g not in tips and representative.get(g) not in tips]
        print(f"Warning: {len(missing)} genome(s) have no tip on that tree and are left out (e.g. {missing[0]}): "
              "check that the tree is the one these ecotypes were demarcated on.")

    level_rows, node_rows = [], []
    summary = ["# Habitat association from the ecotypes up the tree", "",
               f"Tree: {source}. Ecotypes: {xml_used}. {on_tree} of {len(ecotype_of)} genomes are on the tree "
               "(collapsed clones on their representative's tip; the outgroup is left out).",
               "Level 0 is the ecotypes; each further level merges the node furthest from the root that is still "
               "split, down to two groups. Tables: habitat_tree_levels.csv, habitat_tree_nodes.csv; node names are "
               "in habitat_tree_nodes.nwk.",
               (f"{len(whole)} ecotype(s) are not one clade on the tree ({', '.join(_natural(whole))}): above level 0 "
                "each is split into its clades (3#1, 3#2 ...)." if whole else
                "Every ecotype is one clade on the tree."), ""]
    for variable in variables:
        if not metadata or variable not in next(iter(metadata.values())):
            print(f"  {variable}: no such column in {metadata_csv.name}; skipped.")
            continue
        category_of = {g: metadata[g][variable].strip().lower() for g in ecotype_of}
        category_of = {g: UNKNOWN if c in MISSING else c for g, c in category_of.items()}
        levels, nodes, info = analyse(tree, genomes_at, ecotype_of, category_of, min_size, seed, node_id)
        info.update(total=len(ecotype_of), off_tree=len(ecotype_of) - on_tree)
        level_rows += [{"variable": variable, **row} for row in levels]
        node_rows += [{"variable": variable, **row} for row in nodes]
        summary += summarise(variable, levels, nodes, info)
        best = next((row for row in levels if row["strongest"]), None)
        print(f"  {variable}: {info['genomes']} labelled genomes, {len(levels)} levels, "
              f"{sum(1 for row in nodes if row.get('significant'))} of {sum(1 for row in nodes if 'q_bh' in row)} "
              "tested nodes significant; strongest level: "
              + (f"{best['level']} ({best['groups']} groups, corrected V {best['cramers_v_corrected']})" if best else "none"))
    summary += ["## How to read this", "",
                "- A genome's habitat is the label Claude gave its BioSample text; mislabels and 'unknown' weaken every test.",
                "- Genomes are not an even sample of nature: isolates from one study often share both a clade and a "
                "source, which makes associations look stronger than they are. No test here corrects for that.",
                "- Related genomes are not independent observations. The permutations treat every genome as one, but "
                "the genomes of a clade share a habitat by descent: one habitat shift on one branch can give a very "
                "small p-value. A significant split says the two clades differ in these genomes, not that habitat "
                "changed more than once or that it drove the split.",
                "- The tree is cut by distance from the root, which matches time only as far as lineages evolve at "
                "one rate, and the nodes carry no support values here: a merge at a poorly supported node may not be real.",
                ""]
    for name, columns, rows in (("habitat_tree_levels.csv", LEVEL_COLUMNS, level_rows),
                                ("habitat_tree_nodes.csv", NODE_COLUMNS, node_rows)):
        with open(out / name, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=columns, restval="")
            writer.writeheader()
            writer.writerows(rows)
    for clade, name in node_id.items():
        clade.name, clade.confidence = name, None
    Phylo.write(tree, out / "habitat_tree_nodes.nwk", "newick")
    (out / "habitat_tree_summary.md").write_text("\n".join(summary))
    print(f"Saved {out / 'habitat_tree_summary.md'}")
    return out / "habitat_tree_summary.md"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ecosim_out_dir")
    parser.add_argument("--variables", default=",".join(DEFAULT_VARIABLES),
                        help="genome_metadata.csv columns to test, comma-separated (default: %(default)s)")
    parser.add_argument("--tree", help="rooted Newick tree (default: the tree inside the EcoSim XML)")
    parser.add_argument("--min-size", type=int, default=MIN_SIZE,
                        help="labelled genomes a child clade needs for a node test (default: %(default)s)")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    if run_habitat_tree(args.ecosim_out_dir, [v.strip() for v in args.variables.split(",") if v.strip()],
                        args.tree, args.min_size, args.seed) is None:
        raise SystemExit(1)  # skipped: the reason is printed above
