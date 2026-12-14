"""Draw EcoSim phylogenies with each ecotype colored (PNG + iTOL TREE_COLORS file).

Uses the tree embedded in each EcoSim XML by default: step 7b gives every
rarefaction replicate its own tree, and step 8 deletes the tree files after EcoSim.

For the full core genome result it also draws two figures that add rarefaction
support, the share of random gene samples that recovered each ecotype exactly:
*_summary.png (one wedge per ecotype) and *_tracks.png (the whole tree with data tracks).
The tree figure writes the tree builder's SH-like local support at its nodes (full_core_tree_support.nwk).

Every figure of the result the run reports carries one line on how far to trust it, from
steps/confidence.py (which also stores the line in the PNG, so a later run can tell a stale one).
"""
import csv
import math
import os
import re
import glob
from io import StringIO

import matplotlib
matplotlib.use("Agg")  # headless (Modal containers have no display)
import matplotlib.pyplot as plt
from matplotlib import colors as mcolors
from matplotlib import patheffects
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch, Polygon, Rectangle
from matplotlib.ticker import MaxNLocator
from Bio import Phylo

try:
    from steps.parsing import (parse_ecosim_xml, load_clone_map, FULL_CORE_XML, WHOLE_CORE_LEVEL,
                               WHOLE_CORE_SUPPORT)
    from steps.download_outgroup import OUTGROUP_INFO, outgroup_label as read_outgroup_label
    from steps.reroot_tree import read_branch_support, SUPPORT_WEAK, SUPPORT_STRONG
    from steps import confidence
except ImportError:  # run as a script: python steps/visualize_ecotypes.py
    from parsing import parse_ecosim_xml, load_clone_map, FULL_CORE_XML, WHOLE_CORE_LEVEL, WHOLE_CORE_SUPPORT
    from download_outgroup import OUTGROUP_INFO, outgroup_label as read_outgroup_label
    from reroot_tree import read_branch_support, SUPPORT_WEAK, SUPPORT_STRONG
    import confidence

OUTGROUP_COLOR = "#000000"
SINGLETON_COLOR = "#8c8c8c"
UNASSIGNED_COLOR = "#d0d0d0"
SUPPORT_TREE = "full_core_tree_support.nwk"
SUPPORT_COLORS = ("#1b7837", "#b35806", "#c51b29")  # strong, moderate, weak: the interactive tree's
_GENE_COUNT_RE = re.compile(r"_g(\d+)_t(\d+)")
CAPTION_STYLE = dict(fontsize=8, color="#52514e")
# Step 9's table of the number of ecotypes each rarefaction replicate gave, and the figures drawn from it.
COUNTS_CSV = "rarefaction_counts.csv"
# What step 9 makes that table from on the one tree: the replicates step 8 stored (STORE in
# steps/rarefaction_counts.py). Named where a table that cannot be read is reported.
REPLICATES_STORE = "rarefaction_replicates.jsonl.gz"
COUNTS_FIGURE = "rarefaction_ecotype_counts"
# The widest that figure is made, in inches. It has a bar's width for every number of ecotypes that occurred,
# and a method whose replicates nearly all give another number would get a figure no screen or page holds.
COUNTS_FIGURE_MAX_WIDTH = 20.0
# In that figure, the least a bar is drawn tall and the least white that is left between two neighbouring
# bars, in points (1/72 inch): about 2 and 1.5 pixels of the file step 10 saves at 150 dots per inch.
LEAST_BAR_HEIGHT = 1.0
LEAST_BAR_GAP = 0.75
METHOD_NAMES = {"ecosim": "Ecotype Simulation", "med": "Minimum Entropy Decomposition", "fastbaps": "fastbaps"}


def _save(fig, out_png, caption=None, **kwargs):
    """Save a figure; a confidence caption is also stored in the PNG (confidence.PNG_KEY)."""
    os.makedirs(os.path.dirname(os.path.abspath(out_png)), exist_ok=True)
    if caption and str(out_png).lower().endswith(".png"):
        kwargs["metadata"] = {confidence.PNG_KEY: caption}
    fig.savefig(out_png, dpi=150, **kwargs)
    plt.close(fig)


def _ecotype_palette(n):
    """n distinct hex colors, skipping the grays reserved for singletons/outgroup."""
    # Saturated tab20 shades first (== tab10), then the light shades, so sister
    # ecotypes don't get two tints of the same hue until more than ~9 are needed.
    tab20 = [mcolors.to_hex(plt.get_cmap("tab20")(i)) for i in range(20)]
    base = tab20[0::2] + tab20[1::2]
    for name in ("tab20b", "tab20c"):
        cmap = plt.get_cmap(name)
        base.extend(mcolors.to_hex(cmap(i)) for i in range(cmap.N))
    base = [c for c in base if len({c[1:3], c[3:5], c[5:7]}) > 1]  # drop pure grays
    if n <= len(base):
        return base[:n]
    hsv = plt.get_cmap("hsv")
    return [mcolors.to_hex(hsv(i / n)) for i in range(n)]


def _ecotype_colors(result):
    """{ecotype number: color} for multi-member ecotypes; single-member ones use SINGLETON_COLOR."""
    multi = [eco for eco in result["ecotypes"] if len(eco["members"]) > 1]
    return dict(zip((eco["number"] for eco in multi), _ecotype_palette(len(multi))))


def _ecotypes_text(n):
    """The number of ecotypes of a result as a figure's title names it: "1 ecotype", "2 ecotypes"."""
    return f"{n} ecotype" + ("" if n == 1 else "s")


def plot_ecotype_pie(xml_path, out_png, clone_map_path=None, caption=None):
    """
    Pie chart of how the genomes split into ecotypes, colored like the tree plot.

    Slices count genomes (collapsed clones expanded), so an ecotype of one unique
    sequence shared by ten genomes counts ten. Ecotypes of a single unique sequence
    are pooled into one gray slice, matching the tree plot's gray tips.
    """
    result = parse_ecosim_xml(xml_path)
    if result is None or not result["ecotypes"]:
        return False
    clone_map = load_clone_map(clone_map_path)
    palette = _ecotype_colors(result)

    def genomes(eco):
        return sum(len(clone_map.get(m, [m])) for m in eco["members"])

    slices = sorted(((genomes(eco), eco["number"]) for eco in result["ecotypes"] if eco["number"] in palette),
                    reverse=True)
    singles = [eco for eco in result["ecotypes"] if eco["number"] not in palette]
    sizes = [n for n, _ in slices]
    labels = [f"E{num} ({n})" for n, num in slices]
    colors = [palette[num] for _, num in slices]
    if singles:
        sizes.append(sum(genomes(eco) for eco in singles))
        labels.append(f"{len(singles)} single-member ecotype{'' if len(singles) == 1 else 's'} ({sizes[-1]})")
        colors.append(SINGLETON_COLOR)
    total = sum(sizes)

    fig, ax = plt.subplots(figsize=(8, 8))
    ax.pie(sizes, colors=colors, startangle=90, counterclock=False,
           wedgeprops={"edgecolor": "white", "linewidth": 0.8},
           autopct=lambda pct: f"{pct:.0f}%" if pct >= 3 else "", pctdistance=0.8)
    ax.set_title(f"{result['file']}: {_ecotypes_text(len(result['ecotypes']))}, {total} genomes")
    ax.legend(labels, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=8,
              title="Ecotype (genomes)")
    if caption:  # one line under the pie, on how far to trust the ecotypes it counts
        ax.annotate(caption, (0.5, 0), xycoords="axes fraction", xytext=(0, -6), textcoords="offset points",
                    ha="center", va="top", **CAPTION_STYLE)
    _save(fig, out_png, caption, bbox_inches="tight")
    return True


def _draw_node_support(ax, tree, node_support):
    """Write each internal node's SH-like support beside it, at the place Phylo.draw put the node."""
    depths = tree.depths()
    if not max(depths.values()):
        depths = tree.depths(unit_branch_lengths=True)
    rows = {tip: i for i, tip in enumerate(tree.get_terminals(), start=1)}
    for clade in tree.find_clades(order="postorder"):
        if clade not in rows:
            rows[clade] = (rows[clade.clades[0]] + rows[clade.clades[-1]]) / 2
    # Weakest first, and a value that would sit on one already written is left out: on a crowded tree the
    # doubtful branches are the ones worth reading, and the interactive tree has every value.
    placed, w, h = [], 13, 6  # a label's box in points
    to_points = 72 / ax.figure.dpi
    for clade, value in sorted(node_support.items(), key=lambda item: item[1]):
        kind = 0 if value >= SUPPORT_STRONG else 1 if value >= SUPPORT_WEAK else 2
        px, py = ax.transData.transform((depths[clade], rows[clade])) * to_points
        if any(abs(px - qx) < w and abs(py - qy) < h for qx, qy in placed):
            continue
        placed.append((px, py))
        ax.annotate(f"{value:.2f}", (depths[clade], rows[clade]), xytext=(-1.5, 1), textcoords="offset points",
                    ha="right", va="bottom", fontsize=4.5, color=SUPPORT_COLORS[kind],
                    fontweight="bold" if kind == 2 else "normal", zorder=5,
                    # a white edge: the value often lies across a branch, which would strike it through
                    path_effects=[patheffects.withStroke(linewidth=1.1, foreground="white")])
    return len(placed)


def plot_ecotype_tree(xml_path, out_png, tree_path=None, clone_map_path=None, itol_path=None,
                      outgroup_label=None, support_tree_path=None, caption=None):
    """
    Draw the phylogeny with each EcoSim ecotype colored.

    Ecotypes that form a clade are colored at their common ancestor, so the whole
    clade shares one color; non-monophyletic ecotypes color only their tips.
    Single-member ecotypes are gray and the outgroup is black. Leaf labels show
    the ecotype number and how many clones were collapsed into the leaf.
    outgroup_label (e.g. "Listeria innocua ATCC 33090 (GCF_028596125.1)") names the
    outgroup tip and legend entry; the pipeline renames that genome to plain "outgroup".
    support_tree_path is the tree builder's unrooted tree with SH-like local support values
    (full_core_tree_support.nwk); each is written at the node below its branch, found by bipartition.
    caption: one line on how far to trust the ecotypes drawn, written under the axis.
    """
    result = parse_ecosim_xml(xml_path)
    if result is None:
        return False
    if tree_path:
        tree = Phylo.read(tree_path, "newick")
    elif result["tree"]:
        tree = Phylo.read(StringIO(result["tree"]), "newick")
    else:
        raise ValueError(f"No tree in {result['file']} and no tree_path given.")

    # Only the full core result is sure to be drawn on the tree the values were computed for.
    node_support = read_branch_support(
        tree, support_tree_path,
        same_topology=bool(tree_path) or os.path.basename(xml_path) != FULL_CORE_XML) if support_tree_path else {}

    clone_map = load_clone_map(clone_map_path)
    leaves = {leaf.name: leaf for leaf in tree.get_terminals()}
    ecotype_of = {m: eco["number"] for eco in result["ecotypes"] for m in eco["members"]}
    missing = [m for m in ecotype_of if m not in leaves]
    if missing:
        print(f"⚠️  {len(missing)} ecotype member(s) not in tree, e.g. {missing[:3]}")

    multi = [eco for eco in result["ecotypes"] if len(eco["members"]) > 1]
    palette = _ecotype_colors(result)

    itol_rows = []
    for eco in result["ecotypes"]:
        members = [leaves[m] for m in eco["members"] if m in leaves]
        if not members:
            continue
        color = palette.get(eco["number"], SINGLETON_COLOR)
        mrca = tree.common_ancestor(members) if len(members) > 1 else members[0]
        if {t.name for t in mrca.get_terminals()} <= set(eco["members"]):
            mrca.color = color  # Phylo.draw passes a clade's color down to its descendants
            if len(members) > 1:
                itol_rows.append(f"{members[0].name}|{members[-1].name}\tclade\t{color}\tnormal\t2")
        else:
            for leaf in members:
                leaf.color = color
        itol_rows.extend(f"{leaf.name}\trange\t{color}\tEcotype {eco['number']}" for leaf in members)

    outgroup = result["outgroup"]
    if outgroup in leaves:
        leaves[outgroup].color = OUTGROUP_COLOR

    def label_for(clade):
        if not clade.is_terminal():
            return ""
        name = clade.name
        extra = len(clone_map.get(name, [name])) - 1
        if name == outgroup:
            if outgroup_label:
                return f"{outgroup_label} [outgroup]"
            tag = "[outgroup]"
        elif name in ecotype_of:
            tag = f"[E{ecotype_of[name]}]"
        else:
            tag = "[unassigned]"
        return f"{name} {tag}" + (f" (+{extra} clones)" if extra > 0 else "")

    def color_for(name):
        if name == outgroup:
            return OUTGROUP_COLOR
        if name in ecotype_of:
            return palette.get(ecotype_of[name], SINGLETON_COLOR)
        return UNASSIGNED_COLOR

    label_colors = {label_for(leaf): color_for(name) for name, leaf in leaves.items()}

    fig, ax = plt.subplots(figsize=(11, max(4, 0.22 * len(leaves))))
    Phylo.draw(tree, axes=ax, do_show=False, show_confidence=False,
               label_func=label_for, label_colors=label_colors)
    ax.set_title(f"{result['file']}: {_ecotypes_text(len(result['ecotypes']))} "
                 f"(npop={result['npop']}), {len(leaves)} leaves"
                 + (f"\nNode values: SH-like local support, 0 to 1 (not bootstrap percentages)\n"
                    f"green \u2265 {SUPPORT_STRONG}, orange {SUPPORT_WEAK} to < {SUPPORT_STRONG}, red < {SUPPORT_WEAK}; "
                    f"overlapping values left out"
                    if node_support else ""), **({"fontsize": 10} if node_support else {}))
    _draw_node_support(ax, tree, node_support)
    ax.set_ylabel("")
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)

    handles = [Patch(color=palette[eco["number"]], label=f"E{eco['number']} ({len(eco['members'])})")
               for eco in multi[:40]]
    handles.append(Patch(color=SINGLETON_COLOR, label="single-member ecotype"))
    if outgroup in leaves:
        handles.append(Patch(color=OUTGROUP_COLOR,
                             label=f"outgroup: {outgroup_label}" if outgroup_label else "outgroup"))
    # Below the figure: tip labels run past the axes and would overlap a legend on the right.
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0),
               ncol=min(5, len(handles)), frameon=False, fontsize=8, title="Ecotype (unique seqs)")
    if caption:  # under the axis label and above the legend, which hangs below the figure
        ax.annotate(caption, (0, 0), xycoords="axes fraction", xytext=(0, -34), textcoords="offset points",
                    ha="left", va="top", **CAPTION_STYLE)

    _save(fig, out_png, caption, bbox_inches="tight")

    if itol_path:
        with open(itol_path, "w") as handle:
            handle.write("TREE_COLORS\nSEPARATOR TAB\nDATA\n" + "\n".join(itol_rows) + "\n")
    return True


# --- Rarefaction support figures (full core genome result only) -------------------------------
# A support cell is the share of random gene samples whose EcoSim run produced an ecotype with
# exactly this ecotype's members; parsing.compare_to_full_core writes them to ecotype_support.csv.
# Its last column, where the whole core genome was run more than once, is the same share of those
# runs other than the species' result itself: no gene samples, and labelled "all".
SUPPORT_CSV = "ecotype_support.csv"
MIXED_COLOR = "#52514e"  # branches spanning several ecotypes
SUPPORT_CMAP = LinearSegmentedColormap.from_list(
    "support", ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"])
# Tips end at different depths, so a faint dotted line runs from each tip to its label or strip.
_LEADER = dict(colors="#d3d2cc", linewidths=0.45, linestyles=(0, (1, 1.6)))


def load_rarefaction_support(ecosim_dir):
    """
    What the support figures need from an EcoSim output folder, or None without ecotype_support.csv:
    {"support": {ecotype: {gene_count: fraction}}, "gene_counts": [...], "replicates": {gene_count: n},
    "pool": genes the samples were drawn from, or None for runs made before rarefaction recorded it}.
    gene_counts are the table's support columns in the order they are drawn in: the gene numbers and, last,
    "all" (WHOLE_CORE_LEVEL) where the table has the column of the whole core genome's other runs.
    """
    path = os.path.join(ecosim_dir, SUPPORT_CSV)
    if not os.path.exists(path):
        return None
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return None
    columns = {g: f"support_g{g}" for g in sorted(int(k[len("support_g"):]) for k in rows[0]
                                                  if k.startswith("support_g"))}
    if WHOLE_CORE_SUPPORT in rows[0]:
        columns[WHOLE_CORE_LEVEL] = WHOLE_CORE_SUPPORT
    gene_counts = list(columns)
    support = {int(r["ecotype"]): {g: float(r[column] or 0) for g, column in columns.items()} for r in rows}
    replicates = {}
    by_count = os.path.join(ecosim_dir, "rarefaction_by_gene_count.csv")
    if os.path.exists(by_count):
        with open(by_count, newline="") as f:
            for r in csv.DictReader(f):
                # The first row of a gene number: the table's last row is the whole core genome under the
                # number of its genes, which can be a number that was drawn as well.
                replicates.setdefault(int(r["gene_count"]), int(r["replicates"]))
    pool = None
    manifest = os.path.join(ecosim_dir, "rarefaction_genes.csv")
    if os.path.exists(manifest):
        with open(manifest, newline="") as f:
            pool = next((int(r["sampled_from"]) for r in csv.DictReader(f)
                         if r.get("trial") and r.get("sampled_from")), None)
    return {"support": support, "gene_counts": gene_counts, "replicates": replicates, "pool": pool}


def _sampled_gene_counts(rarefaction):
    """The support columns that are gene samples: every one but the whole core genome's ("all"), whose runs
    all take every gene. The sample count of the header and the ticks is judged by these alone."""
    return [g for g in rarefaction["gene_counts"] if g != WHOLE_CORE_LEVEL]


def _support_header(rarefaction):
    """The support columns' header, with the run's own sample count and gene pool where known, and what the
    column "all" is where there is one."""
    reps = {rarefaction["replicates"].get(g) for g in _sampled_gene_counts(rarefaction)}
    # Equal counts: "5 random". Unequal (e.g. --each-gene) or unknown: per-column n in the ticks.
    n = f"{reps.pop()} random " if len(reps) == 1 and None not in reps else ""
    # On a line of its own: in one line with "(columns: genes per sample" the header is wider than the room
    # the tracks figure has over its support columns, and ran past the right edge of the page.
    drawn = f",\ndrawn from {rarefaction['pool']:,} core genes" if rarefaction["pool"] else ""
    # The whole core genome's runs are no gene samples: the same input run again, the species' result aside.
    whole = (f";\n{WHOLE_CORE_LEVEL} = the other runs of the whole core genome"
             if WHOLE_CORE_LEVEL in rarefaction["gene_counts"] else "")
    return f"% of {n}gene samples that\nrecovered this exact ecotype\n(columns: genes per sample{drawn}{whole})"


def _header_room(header):
    """The inches the top margin of a support figure grows by for this header. The margins were made for a
    header of up to four lines. Each line more (9 point type, line spacing 1.3) would lift the header's first
    line to the height of the line under the figure's title, and that line reaches as far as the header when
    the outgroup's name is long."""
    return max(0, header.count("\n") - 3) * 9 * 1.3 / 72


def _support_ticks(rarefaction):
    reps = rarefaction["replicates"]
    uniform = len({reps.get(g) for g in _sampled_gene_counts(rarefaction)}) == 1
    return [str(g) if uniform or g not in reps else f"{g}\nn={reps[g]}" for g in rarefaction["gene_counts"]]


def _layout(root):
    """{id(clade): x} as distance from root and {id(clade): y} as tip index, internal nodes midway."""
    xs, ys = {id(root): 0.0}, {}
    for clade in root.find_clades(order="preorder"):
        for child in clade.clades:
            xs[id(child)] = xs[id(clade)] + (child.branch_length or 0.0)
    for i, tip in enumerate(root.get_terminals()):
        ys[id(tip)] = float(i)
    for clade in root.find_clades(order="postorder"):
        if clade.clades:
            child_ys = [ys[id(child)] for child in clade.clades]
            ys[id(clade)] = (min(child_ys) + max(child_ys)) / 2
    return xs, ys


def _runs(values):
    """[value, first index, last index] for each run of equal consecutive values."""
    out = []
    for i, v in enumerate(values):
        if out and out[-1][0] == v:
            out[-1][2] = i
        else:
            out.append([v, i, i])
    return out


def _spread(targets, gap, lo, hi):
    """Nudge sorted label positions at least `gap` apart, staying within [lo, hi]."""
    pos = list(targets)
    for i in range(1, len(pos)):
        pos[i] = max(pos[i], pos[i - 1] + gap)
    pos[-1] = min(pos[-1], hi)
    for i in range(len(pos) - 2, -1, -1):
        pos[i] = min(pos[i], pos[i + 1] - gap)
    pos[0] = max(pos[0], lo)
    return pos


def _scale_bar_length(xmax):
    """A round branch length, about a sixth of the tree's depth."""
    target = xmax / 6
    base = 10 ** math.floor(math.log10(target))
    return max(m * base for m in (1, 2, 5) if m * base <= target)


def _genomes_text(n):
    return f"{n} genome" + ("" if n == 1 else "s")


def _support_figure_data(xml_path, clone_map_path):
    """Everything both support figures draw from: the ingroup tree, ecotypes, colors and genome counts."""
    result = parse_ecosim_xml(xml_path)
    if result is None or not result["ecotypes"] or not result["tree"]:
        return None
    tree = Phylo.read(StringIO(result["tree"]), "newick")
    tips = [t for t in tree.get_terminals() if t.name != result["outgroup"]]
    root = tree.common_ancestor(tips) if len(tips) > 1 else tips[0]
    ecotype_of = {m: eco["number"] for eco in result["ecotypes"] for m in eco["members"]}
    clone_map = load_clone_map(clone_map_path)
    palette = _ecotype_colors(result)
    sets = {}  # id(clade) -> ecotypes of its tips (None = unassigned); per call, as ids are reused
    for clade in root.find_clades(order="postorder"):
        sets[id(clade)] = ({ecotype_of.get(clade.name)} if clade.is_terminal()
                           else set().union(*(sets[id(child)] for child in clade.clades)))

    def color_of(clade):
        found = sets[id(clade)]
        if len(found) != 1:
            return MIXED_COLOR
        eco = next(iter(found))
        return UNASSIGNED_COLOR if eco is None else palette.get(eco, SINGLETON_COLOR)

    genomes = {eco["number"]: sum(len(clone_map.get(m, [m])) for m in eco["members"]) for eco in result["ecotypes"]}
    unique = {eco["number"]: len(eco["members"]) for eco in result["ecotypes"]}
    return {"result": result, "root": root, "sets": sets, "color_of": color_of, "palette": palette,
            "clone_map": clone_map, "ecotype_of": ecotype_of, "genomes": genomes, "unique": unique}


def _support_titles(fig, data, outgroup_label, what, caption=None):
    height = fig.get_figheight()
    title = (f"{_ecotypes_text(len(data['result']['ecotypes']))}, {sum(data['genomes'].values())} genomes "
             f"(full core genome)")
    fig.text(0.015, 1 - 0.12 / height, title, ha="left", va="top", fontsize=13, weight="bold")
    root = outgroup_label or data["result"]["outgroup"] or "outgroup"  # unlabelled: the root leaf's own name
    fig.text(0.015, 1 - 0.42 / height, f"{what}  Rooted with outgroup {root}; "
             "outgroup branch not drawn.", ha="left", va="top", fontsize=9, color=MIXED_COLOR)
    if caption:
        # How far to trust the figure (steps/confidence.py), under the line below the title. It takes no room of
        # its own: confidence.py wraps it short enough to stay left of the support columns' header. Written on
        # the tree's axes, as the tree and pie figures write theirs; the figure's own texts are the two above.
        fig.axes[0].annotate(caption, (0.015, 1 - 0.63 / height), xycoords="figure fraction", ha="left", va="top",
                             fontsize=8.5, color=MIXED_COLOR, linespacing=1.35)


def plot_ecotype_summary(xml_path, out_png, rarefaction, clone_map_path=None, outgroup_label=None, caption=None):
    """
    One wedge per ecotype (height scaled to its distinct genomes) beside its rarefaction support.
    A compact view of the full-core result for talks; an ecotype that is split across the tree
    shows as numbered parts, with its support row on the first.
    """
    data = _support_figure_data(xml_path, clone_map_path)
    if data is None:
        return False
    root, sets, color_of = data["root"], data["sets"], data["color_of"]
    xs, _ = _layout(root)
    units = []  # the largest clades whose tips all share one ecotype, in tree order

    def walk(clade):
        if len(sets[id(clade)]) == 1:
            units.append(clade)
        else:
            for child in clade.clades:
                walk(child)
    walk(root)
    unit_ids = {id(u) for u in units}
    inside = {id(d) for u in units for d in u.find_clades()}
    ys, heights, y = {}, {}, 0.0
    for unit in units:
        h = 0.5 + 0.06 * len(unit.get_terminals())
        ys[id(unit)], heights[id(unit)] = y + h / 2, h
        y += h + 0.35

    def set_y(clade):
        if id(clade) not in unit_ids:
            child_ys = [set_y(child) for child in clade.clades]
            ys[id(clade)] = (min(child_ys) + max(child_ys)) / 2
        return ys[id(clade)]
    set_y(root)
    ytot = y
    xmax = max(xs[id(t)] for t in root.get_terminals()) or 1.0

    header = _support_header(rarefaction)
    top_in, bottom_in = 1.75 + _header_room(header), 0.55
    fig_h = top_in + bottom_in + 0.43 * len(units)
    fig = plt.figure(figsize=(14, fig_h))
    rect_y, rect_h = bottom_in / fig_h, (fig_h - top_in - bottom_in) / fig_h
    ax = fig.add_axes([0.03, rect_y, 0.44, rect_h])
    segs, cols = [], []
    for clade in root.find_clades(order="preorder"):
        if id(clade) in inside or not clade.clades:
            continue
        child_ys = [ys[id(child)] for child in clade.clades]
        segs.append([(xs[id(clade)], min(child_ys)), (xs[id(clade)], max(child_ys))]); cols.append(MIXED_COLOR)
        for child in clade.clades:
            segs.append([(xs[id(clade)], ys[id(child)]), (xs[id(child)], ys[id(child)])])
            cols.append(color_of(child) if id(child) in unit_ids else MIXED_COLOR)
    lines = LineCollection(segs, colors=cols, linewidths=1.6)
    lines.set_capstyle("round")
    ax.add_collection(lines)

    parts = {}
    for unit in units:
        parts.setdefault(next(iter(sets[id(unit)])), []).append(unit)
    rows = []
    for unit in units:
        eco = next(iter(sets[id(unit)]))
        x0, yc, h = xs[id(unit)], ys[id(unit)], heights[id(unit)]
        x1 = max(xs[id(t)] for t in unit.get_terminals())
        if unit.is_terminal():
            ax.plot([x0], [yc], "o", ms=6, color=color_of(unit), mec="white", mew=1.5)
        else:
            ax.add_patch(Polygon([(x0, yc), (x1, yc - 0.45 * h), (x1, yc + 0.45 * h)], closed=True,
                                 facecolor=color_of(unit), edgecolor="white", linewidth=1.5))
        k = parts[eco].index(unit)
        rows.append((yc, eco, f"  (part {k + 1} of {len(parts[eco])})" if len(parts[eco]) > 1 else "", k == 0))
    bar = _scale_bar_length(xmax)
    ax.plot([0, bar], [ytot + 0.25, ytot + 0.25], color="black", lw=1.5)
    ax.text(bar / 2, ytot + 0.45, f"{bar:g} subst./site", ha="center", va="top", fontsize=8, color=MIXED_COLOR)
    ax.set_xlim(-xmax * 0.02, xmax * 1.02)
    ax.set_ylim(ytot + 1.0, -0.4)
    ax.axis("off")

    labels = fig.add_axes([0.47, rect_y, 0.25, rect_h], sharey=ax)
    labels.axis("off")
    for yc, eco, suffix, _ in rows:
        if eco is None:
            labels.text(0.02, yc, "unassigned" + suffix, fontsize=9, va="center", color=MIXED_COLOR)
            continue
        uniq = data["unique"][eco]
        detail = _genomes_text(data["genomes"][eco]) + (f" · {uniq} unique" if uniq != data["genomes"][eco] else "")
        labels.text(0.02, yc, f"E{eco}", fontsize=11, weight="bold", va="center")
        labels.text(0.17, yc, detail + suffix, fontsize=9, va="center", color=MIXED_COLOR)

    gene_counts = rarefaction["gene_counts"]
    grid = fig.add_axes([0.73, rect_y, 0.24, rect_h], sharey=ax)
    for yc, eco, _, first in rows:
        if not first or eco not in rarefaction["support"]:
            continue
        for j, g in enumerate(gene_counts):
            v = rarefaction["support"][eco][g]
            grid.add_patch(Rectangle((j + 0.06, yc - 0.42), 0.88, 0.84, facecolor=SUPPORT_CMAP(v), edgecolor="white"))
            # Halves rounded up, as the page writes the same share (Python's "{:.0%}" rounds them to even).
            grid.text(j + 0.5, yc, f"{int(v * 100 + 0.5)}%", ha="center", va="center", fontsize=8,
                      color="white" if v >= 0.55 else "black")
    grid.set_xlim(0, len(gene_counts))
    grid.set_xticks([j + 0.5 for j in range(len(gene_counts))])
    grid.set_xticklabels(_support_ticks(rarefaction))
    grid.xaxis.set_ticks_position("top")
    grid.tick_params(length=0, labelsize=9, colors=MIXED_COLOR)
    grid.set_xlabel(header, fontsize=9, color=MIXED_COLOR, labelpad=8, linespacing=1.3)
    grid.xaxis.set_label_position("top")
    grid.set_yticks([])
    for spine in grid.spines.values():
        spine.set_visible(False)

    _support_titles(fig, data, outgroup_label, "One wedge per ecotype, its height scaled to distinct genomes.",
                    caption)
    _save(fig, out_png, caption)
    return True


def plot_ecotype_tracks(xml_path, out_png, rarefaction, clone_map_path=None, outgroup_label=None, caption=None):
    """
    The whole tree without tip names, beside tracks for ecotype, clones collapsed into each tip and
    rarefaction support. A paper-style figure; genome names are in ecotype_membership.csv.
    """
    data = _support_figure_data(xml_path, clone_map_path)
    if data is None:
        return False
    root, color_of, ecotype_of = data["root"], data["color_of"], data["ecotype_of"]
    tips = root.get_terminals()
    n_tips = len(tips)
    xs, ys = _layout(root)
    xmax = max(xs[id(t)] for t in tips) or 1.0
    extra = {t.name: len(data["clone_map"].get(t.name, [t.name])) - 1 for t in tips}

    header = _support_header(rarefaction)
    top_in, bottom_in = 1.8 + _header_room(header), 0.55
    blocks = _runs([ecotype_of.get(t.name) for t in tips])
    # Tall enough for the tips, and for the block labels: one 0.135 inch line each within rows 0 to n_tips + 1.
    fig_h = max(6.0, top_in + bottom_in + 0.035 * n_tips,
                top_in + bottom_in + 0.135 * len(blocks) * (n_tips + 4) / (n_tips + 1))
    fig = plt.figure(figsize=(15, fig_h))
    grid_spec = fig.add_gridspec(1, 5, width_ratios=[6.5, 0.35, 1.5, 1.1, 2.4], wspace=0.04, left=0.02, right=0.98,
                                 top=1 - top_in / fig_h, bottom=bottom_in / fig_h)
    ax_tree, ax_strip, ax_label, ax_clone, ax_grid = (fig.add_subplot(grid_spec[0, i]) for i in range(5))

    segs, cols = [], []
    for clade in root.find_clades(order="preorder"):
        if not clade.clades:
            continue
        child_ys = [ys[id(child)] for child in clade.clades]
        segs.append([(xs[id(clade)], min(child_ys)), (xs[id(clade)], max(child_ys))]); cols.append(color_of(clade))
        for child in clade.clades:
            segs.append([(xs[id(clade)], ys[id(child)]), (xs[id(child)], ys[id(child)])]); cols.append(color_of(child))
    lines = LineCollection(segs, colors=cols, linewidths=0.9)
    lines.set_capstyle("round")
    ax_tree.add_collection(lines)
    ax_tree.add_collection(LineCollection([[(xs[id(t)], ys[id(t)]), (xmax * 1.01, ys[id(t)])] for t in tips], **_LEADER))
    bar = _scale_bar_length(xmax)
    ax_tree.plot([0, bar], [n_tips + 1.5, n_tips + 1.5], color="black", lw=1.5)
    ax_tree.text(bar / 2, n_tips + 2.5, f"{bar:g} subst./site", ha="center", va="top", fontsize=8, color=MIXED_COLOR)
    ax_tree.set_xlim(-xmax * 0.01, xmax * 1.01)

    gene_counts = rarefaction["gene_counts"]
    for eco, i0, i1 in blocks:
        strip_color = UNASSIGNED_COLOR if eco is None else data["palette"].get(eco, SINGLETON_COLOR)
        ax_strip.add_patch(Rectangle((0, i0 - 0.5), 1, i1 - i0 + 1, facecolor=strip_color, edgecolor="white", linewidth=1.2))
        for j, g in enumerate(gene_counts):
            v = rarefaction["support"].get(eco, {}).get(g, 0.0)
            ax_grid.add_patch(Rectangle((j, i0 - 0.5), 1, i1 - i0 + 1, facecolor=SUPPORT_CMAP(v),
                                        edgecolor="white", linewidth=1.0))
    # Keep block labels about one text line apart, with a short connector back to the block.
    row_in = fig_h * (1 - (top_in + bottom_in) / fig_h) / (n_tips + 4)
    mids = [(i0 + i1) / 2 for _, i0, i1 in blocks]
    for (eco, _, _), ym, yl in zip(blocks, mids, _spread(mids, 0.135 / row_in, 0, n_tips + 1)):
        ax_label.plot([0, 0.05, 0.09], [ym, ym, yl], color=SINGLETON_COLOR, lw=0.7)
        if eco is None:
            ax_label.text(0.11, yl, "unassigned", fontsize=8.5, va="center", color=MIXED_COLOR)
            continue
        ax_label.text(0.11, yl, f"E{eco}", fontsize=9.5, weight="bold", va="center")
        ax_label.text(0.36, yl, _genomes_text(data["genomes"][eco]), fontsize=8.5, va="center", color=MIXED_COLOR)
    ax_clone.barh([ys[id(t)] for t in tips], [extra[t.name] for t in tips], height=0.8, color=SINGLETON_COLOR)
    ax_clone.set_xlim(0, max(extra.values()) + 1)

    for axis in (ax_tree, ax_strip, ax_label, ax_clone, ax_grid):
        axis.set_ylim(n_tips + 3, -1)
        axis.set_yticks([])
        for spine in axis.spines.values():
            spine.set_visible(False)
    for axis in (ax_tree, ax_strip, ax_label):
        axis.set_xticks([])
    ax_strip.set_xlim(0, 1)
    ax_label.set_xlim(0, 1)
    ax_clone.tick_params(axis="x", labelsize=8, colors=MIXED_COLOR, length=0)
    ax_clone.set_title("Clones collapsed\ninto each tip", fontsize=9, color=MIXED_COLOR)
    ax_grid.set_xlim(0, len(gene_counts))
    ax_grid.set_xticks([j + 0.5 for j in range(len(gene_counts))])
    ax_grid.set_xticklabels(_support_ticks(rarefaction), fontsize=9, color=MIXED_COLOR)
    ax_grid.tick_params(length=0)
    ax_grid.xaxis.set_ticks_position("top")
    ax_grid.set_title(header, fontsize=9, color=MIXED_COLOR, pad=16, linespacing=1.3)
    scale = plt.cm.ScalarMappable(cmap=SUPPORT_CMAP, norm=plt.Normalize(0, 1))
    # The color bar gets its own axes in the bottom margin: taking the room from ax_grid would shorten
    # that track alone and draw its rows above the tips they belong to.
    box = ax_grid.get_position()
    cax = fig.add_axes([box.x0 + 0.1 * box.width, 0.25 / fig_h, 0.8 * box.width, 0.10 / fig_h])
    bar_axis = fig.colorbar(scale, cax=cax, orientation="horizontal", format=lambda v, _: f"{v:.0%}")
    bar_axis.ax.tick_params(labelsize=8, colors=MIXED_COLOR, length=0)
    bar_axis.outline.set_visible(False)

    _support_titles(fig, data, outgroup_label, "Tree with data tracks; genome names are in ecotype_membership.csv.",
                    caption)
    _save(fig, out_png, caption)
    return True


def load_rarefaction_counts(ecosim_dir):
    """
    The rarefaction's ecotype numbers, from rarefaction_counts.csv, for the figure and the interactive page:
    [{"method", "name", "fit", "levels": [{"level", "genes", "label", "replicates", "without_result",
    "counts": {number of ecotypes: replicates}, "mode"}, ...]}, ...], Ecotype Simulation first, each method's
    levels from the fewest genes to the whole core genome. fit is how its replicates were run ("each", "once",
    "own_tree"; "" for a method that has no fit); chosen says whether one of them was chosen as the species'
    demarcation. [] without the table; ValueError for a file that is not the table step 9 writes, or that
    ends in the middle of a line.
    """
    path = os.path.join(ecosim_dir, COUNTS_CSV)
    if not os.path.exists(path):
        return []
    try:
        # utf-8-sig: a table saved again from a spreadsheet program can start with a byte-order mark.
        with open(path, newline="", encoding="utf-8-sig") as f:
            text = f.read()
        rows = list(csv.DictReader(StringIO(text, newline="")))
        # A copy that was stopped ends in the middle of a line: the last line has no line break and not
        # every column, and the number it ends with may be the beginning of another, or missing. (A whole
        # line that is short is read: a spreadsheet program can leave out the empty cells at the end of a
        # line when it saves the table again.) Or the line has every column and ends inside the last one,
        # the mark of the chosen replicate: "Tr" and "Fal" are marks that nothing writes.
        if rows and not text.endswith(("\n", "\r")) and (None in rows[-1].values()
                                                         or _chosen_mark(rows[-1]) not in ("", "true", "false")):
            raise ValueError("its last line is cut off")
        # A line of empty cells is no replicate: a spreadsheet program writes one for a row that was cleared.
        # (Cells beyond the header's come under the key None, as a list.)
        rows = [r for r in rows if any(str(cell).strip() for value in r.values()
                                       for cell in (value if isinstance(value, list) else [value]) if cell)]
        return _counts_by_method(rows)
    except (KeyError, TypeError, ValueError, AttributeError, csv.Error) as problem:
        # Step 9 can only make the table again from what step 8 left: no more is promised.
        raise ValueError(f"{COUNTS_CSV} is not the table step 9 writes ({type(problem).__name__}: {problem}); "
                         f"a start at step 9 writes it again from the replicates step 8 stored "
                         f"({REPLICATES_STORE}) or from the replicates' result files, and where those are gone "
                         f"step 8 has to be run again") from problem


def _chosen_mark(row):
    """A row's mark of the chosen replicate as it is read: in small letters and without the blanks around
    it ("" for a row that has none). A spreadsheet program that saves the table again writes TRUE and FALSE."""
    return (row.get("chosen") or "").strip().lower()


def _counts_by_method(rows):
    """What load_rarefaction_counts returns, from the rows of the table."""
    methods = []
    for method in sorted({r["method"] for r in rows}, key=lambda name: (name != "ecosim", name)):
        of_method = [r for r in rows if r["method"] == method]
        levels = []
        for level in sorted({r["level"] for r in of_method}, key=lambda lv: (lv == "all", int(lv) if lv.isdigit() else 0)):
            at_level = [r for r in of_method if r["level"] == level]
            # No number (or no cell for one, in a whole line saved without its empty cells): no result.
            counted = [int(r["ecotype_count"]) for r in at_level if r["ecotype_count"]]
            genes = int(at_level[0]["gene_count"]) if at_level[0]["gene_count"] else None
            if level == "all":
                label = f"Whole core genome ({genes:,} genes)" if genes else "Whole core genome"
            else:
                label = f"{genes:,} gene{'' if genes == 1 else 's'}"
            tally = {}
            for count in counted:
                tally[count] = tally.get(count, 0) + 1
            most = max(tally.values(), default=0)
            levels.append({"level": level, "genes": genes, "label": label, "replicates": len(counted),
                           "without_result": len(at_level) - len(counted), "counts": dict(sorted(tally.items())),
                           "mode": min((c for c, n in tally.items() if n == most), default=None)})
        methods.append({"method": method, "name": METHOD_NAMES.get(method, method),
                        "fit": next((r["fit"] for r in of_method if r.get("fit")), ""),
                        "chosen": any(_chosen_mark(r) == "true" for r in of_method),
                        "levels": levels})
    return methods


def _counted(method):
    """What a method's rarefaction counts: ecotypes for Ecotype Simulation, clusters for another method."""
    return "ecotypes" if method["method"] == "ecosim" else "clusters"


def _bars_to_name(count, every, first=()):
    """
    The places on the x axis (0 to count - 1) that get their number written under them when only every
    `every`-th one has room for it: those in `first`, in that order, and then every `every`-th, each left
    out if it is nearer than `every` places to one already taken. With every=1 that is all of them.
    """
    named = []
    for place in [*first, *range(0, count, every)]:
        if all(abs(place - taken) >= every for taken in named):
            named.append(place)
    return sorted(named)


def _strip_label(level):
    """What the strip over a panel says: the level's gene number. A level with a single run that gave a
    result (the whole core genome of a method without a random element, or of a run with a tree per
    replicate) is one bar of one run on a height scale that other panels may fill with a hundred, so its
    strip names the number as well."""
    if level["replicates"] == 1:
        return f"{level['label']}: {level['mode']} (one run)"
    return level["label"]


def _a_point(ax):
    """What one point (1/72 inch) on the page is on the two axes of a panel, as the figure is laid out now:
    (places along the x axis, runs up the height axis)."""
    left, right = ax.get_xlim()
    floor, ceiling = ax.get_ylim()
    points = 72 / ax.figure.dpi  # the panel's box is in the pixels of the figure's own resolution
    return (right - left) / (ax.bbox.width * points), (ceiling - floor) / (ax.bbox.height * points)


def _bar_width(across):
    """How wide a bar of the rarefaction figure is, as a share of its place on the x axis, where one point of
    the page is `across` places: 0.9, or less where that would leave less than LEAST_BAR_GAP of white to the
    next bar (a few hundred numbers side by side would close into one black band). A bar is never narrower
    than that gap itself: with more numbers than the page can keep apart, the white goes before a bar does."""
    gap = LEAST_BAR_GAP * across
    return max(min(0.9, 1 - gap), gap)


def plot_rarefaction_counts(method, out_png, title=None):
    """
    The rarefaction figure of the lab's genome paper (Wang et al., Figure 4): one panel per gene number,
    the fewest genes at the top; in each, a black bar per number of ecotypes that occurred. A bar is as tall
    as its number of runs and never lower than one point, so that a single run shows. Every panel has the
    same categories and the same height scale, so the panels can be read against one another. The bars are
    all drawn alike: none is set apart, the most frequent number's neither. method: one entry of
    load_rarefaction_counts.
    Returns True if a figure was written.
    """
    levels = [level for level in method["levels"] if level["counts"]]
    if not levels:
        return False
    categories = sorted({count for level in levels for count in level["counts"]})
    position = {count: i for i, count in enumerate(categories)}
    tallest = max(n for level in levels for n in level["counts"].values())
    runs = {level["replicates"] + level["without_result"] for level in levels}
    fig, axes = plt.subplots(len(levels), 1, sharex=True, sharey=True, squeeze=False,
                             figsize=(min(COUNTS_FIGURE_MAX_WIDTH, max(6.0, 0.42 * len(categories) + 2.4)),
                                      max(3.2, 1.25 * len(levels) + 1.5)))
    for ax, level in zip(axes[:, 0], levels):
        ax.set_axisbelow(True)
        ax.grid(axis="both", color="#e6e6e6", linewidth=0.8, zorder=0)
        ax.set_ylim(0, tallest * 1.08)
        # A bar is as tall as a number of runs: whole numbers, and few enough to stand clear of one another
        # beside a panel that is one of seven.
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
        ax.set_xlim(-0.6, len(categories) - 0.4)
        # A band over the panel with its gene number, as ggplot draws a facet's strip.
        ax.add_patch(Rectangle((0, 1), 1, 0.26, transform=ax.transAxes, clip_on=False,
                               facecolor="#d9d9d9", edgecolor="#333333", linewidth=0.8))
        ax.text(0.5, 1.13, _strip_label(level), transform=ax.transAxes, ha="center", va="center", fontsize=10)
        for spine in ax.spines.values():
            spine.set_color("#333333")
            spine.set_linewidth(0.8)
        ax.tick_params(length=3, labelsize=9)
    last = axes[-1, 0]
    last.set_xlabel(f"Number of {_counted(method)}", fontsize=11)
    of = f"(out of {next(iter(runs)):,})" if len(runs) == 1 else ""
    # On a line of its own where the panels are too few for the whole label to fit beside them.
    fig.supylabel("Number of replicate runs" + (("\n" if len(levels) < 3 else " ") + of if of else ""), fontsize=11)
    height = fig.get_figheight()
    if title:
        # Placed in inches from the top, as the tree figures' titles are, with the panels laid out below it.
        fig.text(0.02, 1 - 0.08 / height, title, ha="left", va="top", fontsize=11)

    def name_bars(every, turned):
        """Write their numbers under the bars (every `every`-th), lay the figure out, and return how much of
        the room between two bars the widest number takes: from 1 on they run into one another."""
        places = _bars_to_name(len(categories), every, modal)
        last.set_xticks(places)
        last.set_xticklabels([str(categories[place]) for place in places], rotation=90 if turned else 0)
        fig.tight_layout(rect=(0.02, 0, 1, 1 - 0.30 / height if title else 1), h_pad=1.6)
        apart = last.transData.transform((1, 0))[0] - last.transData.transform((0, 0))[0]
        return max(name.get_window_extent().width for name in last.get_xticklabels()) / apart

    # The numbers are categories, each beside the next that occurred, so a bar without its number under it
    # cannot be told from its neighbours. Every bar is named where the numbers have room: level, or else
    # turned on their side. Only where even those run into one another is every second, third ... bar named,
    # the most frequent number of each panel before any other (the whole core genome's first).
    modal = [position[level["mode"]] for level in reversed(levels)]
    if name_bars(1, False) >= 1 and (crowding := name_bars(1, True)) >= 1:
        name_bars(math.floor(crowding) + 1, True)

    # The bars are drawn last, on the layout as it now stands: two of their measures are taken on the page
    # and not on the axes. They are black and have no edge. A bar is as tall as its number of runs, but never
    # lower than LEAST_BAR_HEIGHT: one run among a hundred or five hundred would be lower than the axis line
    # it stands on is thick, and nothing of it would be left to see. For its width see _bar_width.
    for ax, level in zip(axes[:, 0], levels):
        across, up = _a_point(ax)
        ax.bar([position[c] for c in level["counts"]],
               [max(n, LEAST_BAR_HEIGHT * up) for n in level["counts"].values()],
               width=_bar_width(across), color="black", linewidth=0, zorder=3)
    os.makedirs(os.path.dirname(os.path.abspath(out_png)), exist_ok=True)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    return True


def _downloaded_outgroup_label(xml_path, info_path):
    """
    The name outgroup.json (info_path) gives the outgroup of this EcoSim result, or None. That file
    names only the downloaded genome, which the pipeline calls "outgroup": a result rooted on another
    leaf (--outgroup-id, a type strain) must not show its species name on the root.
    """
    result = parse_ecosim_xml(xml_path) if info_path else None
    if result is None or result["outgroup"] != "outgroup":
        return None
    return read_outgroup_label(info_path)


def plot_folder(ecosim_dir, output_dir, clone_map_path=None, gene_count="max", trees=True, pies=True,
                outgroup_label=None, summary=True, tracks=True, outgroup_info=None):
    """
    Plot EcoSim XMLs in ecosim_dir into output_dir: a tree (PNG + *_itol_colors.txt)
    and/or a pie chart (*_pie.png) per XML. outgroup_label names the outgroup on the trees;
    without one, a result rooted on the downloaded genome takes its name from outgroup_info
    (the species folder's outgroup.json).
    For the full core genome result, when step 9 wrote ecotype_support.csv, summary and
    tracks add *_summary.png and *_tracks.png, which show each ecotype's rarefaction support.
    The trees write the SH-like support of full_core_tree_support.nwk at their nodes, where the folder has it.
    The figures of the result the run reports carry steps/confidence.py's line on how far to trust them;
    those of another result (a single rarefaction replicate) say that confidence is not assessed for it.

    gene_count="max" plots the full core genome result when there is one, otherwise
    the replicates with the most genes (the best-resolved demarcations); an int
    plots that gene count; None plots all.
    Returns the number of XMLs plotted.
    """
    xml_files = sorted(glob.glob(os.path.join(glob.escape(ecosim_dir), "*.xml")))
    full_core = os.path.join(ecosim_dir, FULL_CORE_XML)
    counts = {f: int(m.group(1)) for f in xml_files if (m := _GENE_COUNT_RE.search(os.path.basename(f)))}
    if gene_count == "max" and full_core in xml_files:
        xml_files = [full_core]
    elif gene_count == "max" and counts:
        gene_count = max(counts.values())
    if isinstance(gene_count, int):
        xml_files = [f for f in xml_files if counts.get(f) == gene_count]

    rarefaction = None
    if (summary or tracks) and full_core in xml_files:
        rarefaction = load_rarefaction_support(ecosim_dir)
        if rarefaction is None:
            print(f"No {SUPPORT_CSV} (no rarefaction replicates?); skipping the summary and tracks figures.")

    # The rarefaction's own figure, one per method: how many replicates gave each number of ecotypes.
    if trees:
        try:
            counts = load_rarefaction_counts(ecosim_dir)
        except (OSError, ValueError) as e:  # the other plots do not need the table
            print(f"❌ Failed to plot the rarefaction counts: {e}")
            counts = []
        for method in counts:
            suffix = "" if method["method"] == "ecosim" else f"_{method['method']}"
            try:
                plot_rarefaction_counts(method, os.path.join(output_dir, f"{COUNTS_FIGURE}{suffix}.png"),
                                        title=f"Rarefaction of the number of {_counted(method)}: {method['name']}")
            except Exception as e:
                print(f"❌ Failed to plot the rarefaction counts of {method['method']}: {e}")

    # One line per figure on how far to trust it, for the result the run reports; a single sample says so.
    captions, assessed = confidence.figure_captions(ecosim_dir) if xml_files else ({}, None)

    plotted = 0
    for xml_file in xml_files:
        stem = os.path.splitext(os.path.basename(xml_file))[0]
        try:
            ok = True
            label = outgroup_label or _downloaded_outgroup_label(xml_file, outgroup_info)
            caption = (captions.get if os.path.basename(xml_file) == assessed
                       else lambda kind: confidence.REPLICATE_CAPTION if assessed else None)
            if trees:
                ok = plot_ecotype_tree(xml_file, os.path.join(output_dir, f"{stem}.png"),
                                       clone_map_path=clone_map_path,
                                       itol_path=os.path.join(output_dir, f"{stem}_itol_colors.txt"),
                                       outgroup_label=label,
                                       support_tree_path=os.path.join(ecosim_dir, SUPPORT_TREE),
                                       caption=caption("tree"))
            if pies:
                ok = plot_ecotype_pie(xml_file, os.path.join(output_dir, f"{stem}_pie.png"),
                                      clone_map_path=clone_map_path, caption=caption("pie")) and ok
            if rarefaction and xml_file == full_core:
                if summary:
                    ok = plot_ecotype_summary(xml_file, os.path.join(output_dir, f"{stem}_summary.png"), rarefaction,
                                              clone_map_path=clone_map_path, outgroup_label=label,
                                              caption=caption("summary")) and ok
                if tracks:
                    ok = plot_ecotype_tracks(xml_file, os.path.join(output_dir, f"{stem}_tracks.png"), rarefaction,
                                             clone_map_path=clone_map_path, outgroup_label=label,
                                             caption=caption("tracks")) and ok
            plotted += ok
        except Exception as e:
            print(f"❌ Failed to plot {os.path.basename(xml_file)}: {e}")
    return plotted


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Color EcoSim phylogenies by ecotype")
    parser.add_argument("input", help="EcoSim XML file, or an ecosim_output_* folder")
    parser.add_argument("--tree", default=None, help="Newick tree to draw instead of the one in the XML (single file only)")
    parser.add_argument("--clone-map", default=None,
                        help="clone_groups.csv (default: clone_groups.csv in the XML's folder if present)")
    parser.add_argument("--output", default=None, help="Output PNG or folder (default: <folder>/ecotype_plots)")
    parser.add_argument("--gene-count", default="max",
                        help="Folder mode: 'max' (default: full core genome if present, else most genes), 'all', or e.g. 20")
    parser.add_argument("--no-trees", action="store_true", help="Skip the colored tree plots")
    parser.add_argument("--no-pies", action="store_true", help="Skip the ecotype pie charts")
    parser.add_argument("--no-summary", action="store_true",
                        help="Skip the one-wedge-per-ecotype summary with rarefaction support (full core result)")
    parser.add_argument("--no-tracks", action="store_true",
                        help="Skip the tree-with-tracks figure with rarefaction support (full core result)")
    parser.add_argument("--outgroup-label", default=None,
                        help=f"Name to show for the outgroup (default: read from {OUTGROUP_INFO} in the species folder, "
                             "for a result rooted on the downloaded outgroup)")
    args = parser.parse_args()

    folder = args.input if os.path.isdir(args.input) else os.path.dirname(os.path.abspath(args.input))
    clone_map = args.clone_map or os.path.join(folder, "clone_groups.csv")
    output = args.output or os.path.join(folder, "ecotype_plots")
    # The species folder is the parent of ecosim_output_*.
    og_info = os.path.join(os.path.dirname(os.path.abspath(folder)), OUTGROUP_INFO)

    if os.path.isdir(args.input):
        gc = None if args.gene_count == "all" else ("max" if args.gene_count == "max" else int(args.gene_count))
        n = plot_folder(args.input, output, clone_map, gc, trees=not args.no_trees, pies=not args.no_pies,
                        outgroup_label=args.outgroup_label, summary=not args.no_summary, tracks=not args.no_tracks,
                        outgroup_info=og_info)
        print(f"Saved {n} plot(s) to {output}")
    else:
        og_label = args.outgroup_label or _downloaded_outgroup_label(args.input, og_info)
        captions, assessed = confidence.figure_captions(folder)
        if os.path.basename(args.input) != assessed:
            captions = dict.fromkeys(captions, confidence.REPLICATE_CAPTION)
        out_png = output if output.endswith(".png") else os.path.join(
            output, os.path.splitext(os.path.basename(args.input))[0] + ".png")
        if not args.no_trees:
            plot_ecotype_tree(args.input, out_png, args.tree, clone_map,
                              itol_path=os.path.splitext(out_png)[0] + "_itol_colors.txt",
                              outgroup_label=og_label, support_tree_path=os.path.join(folder, SUPPORT_TREE),
                              caption=None if args.tree else captions.get("tree"))
            print(f"Saved {out_png}")
        if not args.no_pies:
            pie_png = os.path.splitext(out_png)[0] + "_pie.png"
            plot_ecotype_pie(args.input, pie_png, clone_map, caption=captions.get("pie"))
            print(f"Saved {pie_png}")
        support = load_rarefaction_support(folder) if os.path.basename(args.input) == FULL_CORE_XML else None
        for flag, suffix, plot in ((args.no_summary, "_summary.png", plot_ecotype_summary),
                                   (args.no_tracks, "_tracks.png", plot_ecotype_tracks)):
            if support and not flag:
                extra_png = os.path.splitext(out_png)[0] + suffix
                plot(args.input, extra_png, support, clone_map, outgroup_label=og_label,
                     caption=captions.get(suffix[1:-len(".png")]))
                print(f"Saved {extra_png}")
