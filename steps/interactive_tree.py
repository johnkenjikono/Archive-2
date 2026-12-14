"""
Interactive ecotype tree: one self-contained HTML file, no server or internet needed.

Opens on the full core genome EcoSim tree (or the replicate with the most genes) with
each ecotype collapsed to a wedge, next to how often rarefaction subsets recover it
(and, in a last column "all", how often the other runs of the whole core genome do).
Clicking an ecotype zooms into it with every strain drawn and named; "All strains"
shows the whole tree expanded. Hovering or clicking a strain shows its ecotype, the
clones collapsed into it, and whatever metadata earlier steps saved next to the XML:
  genome_metadata.csv  host / niche / country / year      (--niche)
  genome_sources.csv   BioProject, submitter, PubMed ids (--papers)
  papers.csv           paper title, link and Claude summary (--papers)
  ecotype_tree_support.csv  SH-like support of each ecotype's clade
  ecotype_support.csv  share of rarefaction subsets recovering each ecotype
  ecotype_bootstrap.csv  step 9's ecotype bootstrap: a dot on every node, and one column beside the ecotypes
                       in place of the column per gene number
  rarefaction_counts.csv  step 9's counts of the number of ecotypes, drawn in the Rarefaction view
  full_core_tree_support.nwk  the tree builder's SH-like local support of every internal branch, put on
                       the nodes of the drawn tree by the genomes on either side of the branch


Method tabs. Every other delimitation the run left a membership file for (GMYC, MED, AdaptML, TreeCluster
at each threshold, mPTP, fastbaps, PopPUNK, PopCOGenT) gets a tab beside EcoSim's: the same tree, tips in
the same order, coloured by that method's groups, with its group count, its singletons and its adjusted
Rand index with EcoSim. A "Compare" tab draws the tree once with one colour strip per method, and the
adjusted Rand index of every pair of methods. A method that did not run has no tab.

Dataset summary. Above the tabs: genomes in the pangenome and in the tree, gene families, core genes (with
the threshold Panaroo's summary_statistics.txt states), the genes usable for rarefaction and the alignment
length, read from <species>/pangenome/, sampled_accessions.json and rarefaction_genes.csv. A core of
fewer than SMALL_CORE_GENES genes gets a "small core genome" warning. record_pangenome_counts() prints the
same counts after step 3 and saves them as pangenome/dataset_counts.json, for runs that discard the tables.

Confidence. Under the Dataset line: how far to trust the ecotypes as drawn (high, moderate, low or cannot say)
with the reasons, from steps/confidence.py, which also gives each ecotype's panel a line and each method's tab
and the Compare tab a note. CONFIDENCE.md beside the EcoSim results says the same for every output file.

  python steps/interactive_tree.py ecosim_output_dir
"""
import csv
import html
import json
import re
import sys
from collections import Counter
from io import StringIO
from pathlib import Path

from Bio import Phylo

try:
    from steps.parsing import (parse_ecosim_xml, load_clone_map, FULL_CORE_XML, WHOLE_CORE_LEVEL, WHOLE_CORE_SUPPORT,
                               _adjusted_rand_index)
    from steps.visualize_ecotypes import _ecotype_colors, _ecotype_palette, load_rarefaction_counts, SINGLETON_COLOR
    from steps.rarefaction_counts import BOOTSTRAP_TABLE, read_bootstrap_table
    from steps.reroot_tree import SUPPORT_WEAK, SUPPORT_STRONG
    from steps.delimitation import find_memberships
    from steps import confidence
except ImportError:  # run as a script: python steps/interactive_tree.py
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))  # steps.delimitation imports steps.parsing
    from steps.parsing import (parse_ecosim_xml, load_clone_map, FULL_CORE_XML, WHOLE_CORE_LEVEL, WHOLE_CORE_SUPPORT,
                               _adjusted_rand_index)
    from steps.visualize_ecotypes import _ecotype_colors, _ecotype_palette, load_rarefaction_counts, SINGLETON_COLOR
    from steps.rarefaction_counts import BOOTSTRAP_TABLE, read_bootstrap_table
    from steps.reroot_tree import SUPPORT_WEAK, SUPPORT_STRONG
    from steps.delimitation import find_memberships
    from steps import confidence

BRANCH_COLOR = "#555555"
MISSING_COLOR = "#ffffff"  # a tip the method put in no group: drawn hollow, with a dashed outline
SUPPORT_TREE = "full_core_tree_support.nwk"
# A core genome of fewer genes than this is called small on the page and in the pipeline log.
SMALL_CORE_GENES = 1000
DATASET_COUNTS = "dataset_counts.json"
ECOSIM = "ecosim"
METHOD_LABELS = {ECOSIM: "EcoSim", "gmyc": "GMYC", "med": "MED", "adaptml": "AdaptML", "mptp": "mPTP",
                 "fastbaps": "fastbaps", "poppunk": "PopPUNK", "popcogent": "PopCOGenT"}
# Tab order after EcoSim; TreeCluster's thresholds sit together, smallest first. Anything else goes last.
METHOD_ORDER = ("gmyc", "med", "adaptml", "treecluster", "mptp", "fastbaps", "poppunk", "popcogent")


def _pick_xml(folder):
    full = folder / FULL_CORE_XML
    if full.exists():
        return full
    by_genes = [(int(m.group(1)), -int(m.group(2)), f) for f in folder.glob("*_results.xml")
                if (m := re.search(r"_g(\d+)_t(\d+)", f.name))]
    return max(by_genes)[2] if by_genes else None


def _rows(path, key):
    if not path.exists():
        return {}
    with open(path, newline="") as f:
        return {row[key]: row for row in csv.DictReader(f)}


def _run_parameters(folder):
    path = folder.parent / "run_parameters.json"
    return json.loads(path.read_text()) if path.exists() else {}


# The one column of the ecotype bootstrap, where step 9 has written it, in place of a column per gene number.
BOOTSTRAP_COLUMN = "bootstrap"


def _split_support(path):
    """{frozenset(genomes on one side of a branch): its SH-like support} for the unrooted tree of step 5
    (full_core_tree_support.nwk), both sides of each branch; {} where the tree is not there or unreadable."""
    try:
        tree = Phylo.read(str(path), "newick")
    except (OSError, ValueError):
        return {}
    leaves = frozenset(t.name for t in tree.get_terminals())
    support = {}
    for clade in tree.find_clades():
        if clade is not tree.root and clade.confidence is not None:
            side = frozenset(t.name for t in clade.get_terminals())
            support[side] = support[leaves - side] = clade.confidence
    return support


def _tree_support(path, tree, same_topology=False):
    """_split_support of step 5's tree for the tree drawn (before its outgroup is pruned), or {} where its values
    are no SH-like local supports (labels outside 0-1: bootstrap percentages from another program, say).

    same_topology is for a tree that may not be step 5's (a replicate's own tree under --per-replicate-trees):
    values are given only if every internal branch of tree is in step 5's tree. A branch the two trees merely
    share would otherwise show the support it has in another alignment's tree."""
    support = _split_support(path)
    if any(not 0 <= value <= 1 for value in support.values()):
        print(f"{path} has node labels outside 0-1, so they are not SH-like local supports; "
              "no node support values are shown.")
        return {}
    if support and same_topology:
        n = tree.count_terminals()
        for clade in tree.get_nonterminals():
            below = frozenset(t.name for t in clade.get_terminals())
            if clade is not tree.root and 1 < len(below) < n - 1 and below not in support:
                return {}
    return support


# --- Dataset summary -------------------------------------------------------------------------------
SMALL_CORE_MEANING = ("The core alignment holds less sequence, so the tree's branch lengths and the ecotypes read "
                      "from them rest on less evidence, and rarefaction has fewer genes to draw from: treat the "
                      "ecotypes with more caution.")
# A row of Panaroo's summary_statistics.txt: "Soft core genes<TAB>(95% <= strains < 99%)<TAB>153"
_STATS_ROW = re.compile(r"^(.+?)\s*\(\s*([\d.]+)%\s*<=\s*strains\s*<=?\s*([\d.]+)%\s*\)\s*(\d+)\s*$")


def _read_json(path):
    try:
        loaded = json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return {}
    return loaded if isinstance(loaded, dict) else {}


def _int(value):
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def pangenome_counts(folder):
    """The counts Panaroo's tables in folder hold; a key is absent when its file is.

    genomes / outgroup / gene_families  gene_presence_absence.Rtab (a column per genome, a row per family)
    core_genes / core_threshold         summary_statistics.txt: its "Core" and "Soft core" rows together are
                                        the genes of the core alignment, and the threshold is the lower bound
                                        the file itself states for the soft core (Panaroo's --core_threshold)
    ingroup_genomes / ingroup_core_genes / ingroup_core_threshold   core_gene_counts.csv (pipeline.py)
    """
    folder, counts = Path(folder), {}
    rtab = folder / "gene_presence_absence.Rtab"
    if rtab.exists():
        with open(rtab, errors="replace") as f:
            genomes = f.readline().rstrip("\r\n").split("\t")[1:]
            families = sum(1 for line in f if line.strip())
        if genomes:  # an empty or truncated table counts nothing: "not recorded", never "0 genomes"
            counts["gene_families"] = families
            counts["genomes"], counts["outgroup"] = len(genomes), "outgroup" in genomes
    stats = folder / "summary_statistics.txt"
    if stats.exists():
        rows = {m.group(1).strip().lower(): (float(m.group(2)), int(m.group(4)))
                for line in stats.read_text(errors="replace").splitlines() if (m := _STATS_ROW.match(line))}
        if "total genes" in rows:
            counts.setdefault("gene_families", rows["total genes"][1])
        core = [rows[name] for name in ("core genes", "soft core genes") if name in rows]
        if core:
            counts["core_genes"] = sum(n for _, n in core)
            counts["core_threshold"] = min(low for low, _ in core) / 100
    ingroup = folder / "core_gene_counts.csv"
    if ingroup.exists():
        with open(ingroup, newline="", errors="replace") as f:
            row = next(csv.DictReader(f), None) or {}
        for key, column, cast in (("ingroup_genomes", "ingroup_genomes", _int),
                                  ("ingroup_core_genes", "ingroup_core_genes", _int),
                                  ("ingroup_core_threshold", "core_threshold", float)):
            try:
                value = cast(row.get(column))
            except (TypeError, ValueError):
                value = None
            if value is not None:
                counts[key] = value
    return counts


def _core_judged(counts):
    """(the core gene count the small-core rule is applied to, what it counts), or (None, None)."""
    for key, what in (("core_genes", "core genes"), ("alignment_genes", "genes in the core alignment"),
                      ("ingroup_core_genes", "ingroup core genes")):
        if counts.get(key) is not None:
            return counts[key], what
    return None, None


def is_small_core(core_genes):
    """True below SMALL_CORE_GENES, False at or above it, None when the count is not known."""
    return None if core_genes is None else core_genes < SMALL_CORE_GENES


def _percent(threshold):
    return f"{threshold * 100:g}%"


def dataset_log(counts):
    """The lines the pipeline prints after step 3: the same counts and warning as the page's summary."""
    parts = []
    if counts.get("genomes") is not None:
        ingroup = counts["genomes"] - bool(counts.get("outgroup"))
        parts.append(f"{ingroup:,} genomes in the pangenome" + (" (plus the outgroup)" if counts.get("outgroup") else ""))
    if counts.get("gene_families") is not None:
        parts.append(f"{counts['gene_families']:,} gene families")
    if counts.get("core_genes") is not None:
        core = f"{counts['core_genes']:,} core genes (in >= {_percent(counts['core_threshold'])} of "
        core += f"all {counts['genomes']:,} genomes" if counts.get("genomes") is not None else "the genomes"
        if counts.get("ingroup_core_genes") is not None and counts.get("ingroup_core_threshold") is not None:
            core += (f"; {counts['ingroup_core_genes']:,} in >= {_percent(counts['ingroup_core_threshold'])} "
                     "of the ingroup alone")
        parts.append(core + ")")
    elif counts.get("ingroup_core_genes") is not None:
        parts.append(f"{counts['ingroup_core_genes']:,} ingroup core genes")
    lines = ["Dataset: " + "; ".join(parts) + "."] if parts else []
    judged, what = _core_judged(counts)
    if is_small_core(judged):
        lines.append(f"WARNING: small core genome: {judged:,} {what}, fewer than {SMALL_CORE_GENES:,}. "
                     f"{SMALL_CORE_MEANING}")
    return lines


def record_pangenome_counts(panaroo_results, dest):
    """After step 3: print the dataset counts (and the small-core warning) and save them as
    dest/dataset_counts.json, so that a run which discards Panaroo's tables still has them for the
    interactive page. Returns the counts; with nothing to count, removes an earlier run's record."""
    dest = Path(dest)
    try:  # a summary only: tables that cannot be read or a record that cannot be written must not stop step 3
        counts = pangenome_counts(panaroo_results)
        if counts.get("outgroup"):  # write_core_gene_counts has just written the ingroup's core beside it
            counts.update({k: v for k, v in pangenome_counts(dest).items() if k.startswith("ingroup_")})
        if not counts:
            (dest / DATASET_COUNTS).unlink(missing_ok=True)
            return {}
        dest.mkdir(parents=True, exist_ok=True)
        (dest / DATASET_COUNTS).write_text(json.dumps(counts, indent=2) + "\n")
    except (OSError, ValueError, csv.Error) as exc:
        print(f"Could not record the dataset counts ({exc}); continuing without them.")
        return {}
    for line in dataset_log(counts):
        print(line)
    return counts


def dataset_summary(folder, tree_genomes=None, unique_sequences=None, xml_path=None, params=None):
    """The numbers of the page's Dataset line for one EcoSim output folder; None for what no file records.

    Read from <species>/pangenome/ (Panaroo's tables, else the dataset_counts.json step 3 saved),
    <species>/sampled_accessions.json (step 1) and rarefaction_genes.csv (step 7): its full core row gives the
    genes and length of the core alignment, and sampled_from the genes the replicates could be drawn from.
    """
    folder = Path(folder)
    base, params = folder.parent, params or {}
    counts = {**_read_json(base / "pangenome" / DATASET_COUNTS), **pangenome_counts(base / "pangenome")}
    sampled = _read_json(base / "sampled_accessions.json")
    accessions = sampled.get("accessions")

    alignment_genes = alignment_bp = pool = None
    manifest = folder / "rarefaction_genes.csv"
    if manifest.exists():
        with open(manifest, newline="") as f:
            drawn = list(csv.DictReader(f))
        full = next((row for row in drawn if row.get("file") == FULL_CORE_XML[:-len("_results.xml")]), None)
        if full:
            alignment_genes, alignment_bp = _int(full.get("gene_count")), _int(full.get("alignment_bp"))
        pools = [n for row in drawn if row is not full and (n := _int(row.get("sampled_from"))) is not None]
        pool = min(pools) if pools else None
    if alignment_bp is None and xml_path and Path(xml_path).name == FULL_CORE_XML:
        with open(xml_path, errors="replace") as f:  # <phylogeny size="200" length="2443692">
            length = re.search(r'<phylogeny\b[^>]*\blength="(\d+)"', f.read(4096))
        alignment_bp = int(length.group(1)) if length else None

    genomes = counts.get("genomes")
    has_outgroup = counts.get("outgroup")
    ingroup = genomes - bool(has_outgroup) if genomes is not None else counts.get("ingroup_genomes")
    judged, what = _core_judged({**counts, "alignment_genes": alignment_genes})
    return {
        "pangenome_genomes": ingroup,
        "all_genomes": genomes,
        "outgroup_in_pangenome": has_outgroup,
        "outgroup_name": params.get("outgroup"),
        "downloaded": len(accessions) if isinstance(accessions, list) else None,
        "assemblies_listed": _int(sampled.get("assemblies_listed")),
        "tree_genomes": tree_genomes,
        "unique_sequences": unique_sequences,
        "gene_families": counts.get("gene_families"),
        "core_genes": counts.get("core_genes"),
        "core_threshold": counts.get("core_threshold"),
        "ingroup_core_genes": counts.get("ingroup_core_genes"),
        "ingroup_core_threshold": counts.get("ingroup_core_threshold"),
        "alignment_genes": alignment_genes,
        "rarefaction_pool": pool,
        "alignment_bp": alignment_bp,
        "mask_recombination": bool(params.get("mask_recombination")),
        "judged_core_genes": judged,
        "judged_core_is": what,
        "small_core_limit": SMALL_CORE_GENES,
        "small_core": is_small_core(judged),
    }


def dataset_html(d):
    """The Dataset line above the tabs, from dataset_summary()'s numbers."""
    missing = '<span class="muted">not recorded</span>'
    esc = html.escape
    items = []

    if d["pangenome_genomes"] is not None:
        text = f"<b>{d['pangenome_genomes']:,}</b> genomes in the pangenome"
        if d["outgroup_in_pangenome"]:
            text += " + outgroup" + (f" ({esc(str(d['outgroup_name']))})" if d["outgroup_name"] else "")
        if d["downloaded"] is not None:
            listed = f" of the {d['assemblies_listed']:,} NCBI listed" if d["assemblies_listed"] is not None else ""
            text += f' <span class="muted">({d["downloaded"]:,} downloaded{listed})</span>'
        items.append(text)
    else:
        items.append(f"Genomes in the pangenome: {missing}")

    if d["tree_genomes"] is not None and d["unique_sequences"] is not None:
        items.append(f"<b>{d['tree_genomes']:,}</b> genomes in the tree, <b>{d['unique_sequences']:,}</b> unique "
                     "sequences after clone collapsing")

    items.append(f"<b>{d['gene_families']:,}</b> gene families in the pangenome" if d["gene_families"] is not None
                 else f"Gene families in the pangenome: {missing}")

    if d["core_genes"] is not None:
        scope = f"all {d['all_genomes']:,} genomes" if d["all_genomes"] is not None else "the genomes"
        if d["outgroup_in_pangenome"]:
            scope += ", outgroup included"
        definition = f"in &ge; {_percent(d['core_threshold'])} of {scope}"
        if d["ingroup_core_genes"] is not None and d["ingroup_core_threshold"] is not None:
            definition += (f"; {d['ingroup_core_genes']:,} in &ge; {_percent(d['ingroup_core_threshold'])} of the "
                           "ingroup alone")
        items.append(f'<b>{d["core_genes"]:,}</b> core genes <span class="muted">({definition})</span>')
    elif d["alignment_genes"] is not None:
        items.append(f'<b>{d["alignment_genes"]:,}</b> core genes in the alignment '
                     '<span class="muted">(core threshold not recorded)</span>')
    elif d["ingroup_core_genes"] is not None:
        threshold = (f"in &ge; {_percent(d['ingroup_core_threshold'])} of the ingroup genomes"
                     if d["ingroup_core_threshold"] is not None else "core threshold not recorded")
        items.append(f'<b>{d["ingroup_core_genes"]:,}</b> core genes <span class="muted">({threshold})</span>')
    else:
        items.append(f"Core genes: {missing}")

    pool, aligned = d["rarefaction_pool"], d["alignment_genes"]
    if pool is None:
        items.append(f"Core genes usable for rarefaction: {missing}")
    elif aligned is not None and pool < aligned:
        why = ("a gene is drawn only when every genome has it: Panaroo pads a gene a genome lacks with gaps"
               + (", and a gene Gubbins masked entirely in a genome is left out too" if d["mask_recombination"] else ""))
        items.append(f"<b>{pool:,}</b> of the {aligned:,} genes in the core alignment usable for rarefaction "
                     f'<span class="muted">({why})</span>')
    else:
        items.append(f"<b>{pool:,}</b> core genes usable for rarefaction")

    items.append(f"core alignment <b>{d['alignment_bp']:,}</b> bp" if d["alignment_bp"] is not None
                 else f"Core alignment length: {missing}")

    badge = ""
    if d["small_core"]:
        badge = (f'<p class="warn"><span class="badge">Small core genome</span> {d["judged_core_genes"]:,} '
                 f'{esc(d["judged_core_is"])}, fewer than {d["small_core_limit"]:,}. {esc(SMALL_CORE_MEANING)}</p>')
    return ('<section id="dataset" aria-label="Dataset"><p><b class="head">Dataset</b>'
            + "".join(f'<span class="stat">{item}</span>' for item in items) + f"</p>{badge}</section>")


# --- Delimitation methods ----------------------------------------------------------------------------
def _method_sort_key(key):
    family = "treecluster" if key.startswith("treecluster_t") else "med" if key.startswith("med") else key
    rank = METHOD_ORDER.index(family) if family in METHOD_ORDER else len(METHOD_ORDER)
    try:
        threshold = float(key[len("treecluster_t"):]) if family == "treecluster" else 0.0
    except ValueError:
        threshold = 0.0
    return rank, threshold, key


def _method_label(key):
    if key.startswith("treecluster_t"):
        return f"TreeCluster {key[len('treecluster_t'):]}"
    if key.startswith("med_"):
        return f"MED ({key[len('med_'):]})"
    return METHOD_LABELS.get(key, key)


def method_memberships(folder):
    """[(key, tab label, {genome: group id}, csv path)] for every delimitation besides EcoSim that left a
    membership file for the run whose EcoSim folder this is, in tab order. find_memberships() finds them;
    AdaptML's is beside the EcoSim results. A method that did not run, or whose file cannot be read or
    names no genome, is not listed."""
    folder = Path(folder)
    found = dict(find_memberships(folder.parent, folder))
    if (folder / "adaptml_membership.csv").exists():
        found.setdefault("adaptml", folder / "adaptml_membership.csv")
    methods = []
    for key in sorted(found, key=_method_sort_key):
        try:
            with open(found[key], newline="") as f:
                labels = {row["taxon"]: row["ecotype"].strip() for row in csv.DictReader(f)
                          if row.get("taxon") and (row.get("ecotype") or "").strip()}
        except (OSError, KeyError, csv.Error, UnicodeDecodeError) as exc:
            print(f"Interactive tree: could not read {found[key]} ({exc}); no {_method_label(key)} tab.")
            continue
        if labels:
            methods.append((key, _method_label(key), labels, found[key]))
    return methods


def _tip_groups(tip_names, clones, labels):
    """({tip: group id}, tips whose genomes are in more than one group). A tip stands for the clones
    collapsed into it. The tree and alignment methods give them all the tip's group (write_membership);
    PopPUNK and PopCOGenT cluster every genome on its own, so the tip takes its own genome's group, or
    the commonest among its clones when the method left the tip's own genome out."""
    group_of, mixed = {}, 0
    for name in tip_names:
        seen = [labels[g] for g in clones.get(name, [name]) if g in labels]
        if name in labels:
            group_of[name] = labels[name]
        elif seen:
            group_of[name] = Counter(seen).most_common(1)[0][0]
        mixed += len(set(seen)) > 1
    return group_of, mixed


def _method_colors(tips_of, eco_tips, eco_palette):
    """{group: color} for a method's groups of two or more tips. A group takes the color of the EcoSim
    ecotype it shares most tips with, largest groups first and each ecotype's color once, so that the same
    color in two tabs means largely the same strains. The other groups get colors no ecotype has."""
    multi = sorted((g for g, names in tips_of.items() if len(names) > 1), key=lambda g: (-len(tips_of[g]), g))
    colors, used = {}, set()
    for g in multi:
        shared, best = max(((len(tips_of[g] & eco_tips[e]), -e) for e in eco_palette), default=(0, 0))
        if shared and eco_palette[-best] not in used:
            colors[g] = eco_palette[-best]
            used.add(colors[g])
    rest = [g for g in multi if g not in colors]
    taken = set(eco_palette.values())
    spare = [c for c in _ecotype_palette(len(taken) + len(rest)) if c not in taken]
    if len(spare) < len(rest):
        spare = _ecotype_palette(len(rest))
    colors.update(zip(sorted(rest), spare))
    return colors



def write_interactive_tree(ecosim_out_dir, out_html=None):
    """Write the HTML viewer. Returns its path, or None when there is no EcoSim XML with a tree."""
    folder = Path(ecosim_out_dir).resolve()
    xml_path = _pick_xml(folder)
    result = parse_ecosim_xml(xml_path) if xml_path else None
    if not result or not result["tree"]:
        print(f"No EcoSim XML with a tree in {folder}; skipping the interactive tree.")
        return None
    out_html = Path(out_html or folder / "ecotype_plots" / f"{xml_path.stem}_interactive.html")

    tree = Phylo.read(StringIO(result["tree"]), "newick")
    clones = load_clone_map(folder / "clone_groups.csv")
    metadata = _rows(folder / "genome_metadata.csv", "accession")
    sources = _rows(folder / "genome_sources.csv", "accession")
    papers = _rows(folder / "papers.csv", "pmid")
    # Step 9 writes ecotype_tree_support.csv for the full core result only; beside any other XML it is an
    # earlier run's, numbered for that run's ecotypes.
    support = _rows(folder / "ecotype_tree_support.csv", "ecotype") if xml_path.name == FULL_CORE_XML else {}
    # ecotype_support.csv may be left over from an earlier run whose ecotype numbers mean other strains:
    # trust a row only for the full core tree and only when its members are this ecotype's members.
    members_key = {str(eco["number"]): ";".join(eco["members"]) for eco in result["ecotypes"]}
    recovery = {eco: row for eco, row in _rows(folder / "ecotype_support.csv", "ecotype").items()
                if xml_path.name == FULL_CORE_XML and row.get("members") == members_key.get(eco)}
    params = _run_parameters(folder)
    # The ecotype bootstrap (step 9's table, from the runs of 500 genes) and the support values of step 5's
    # tree, for every node: both are read by the genomes below a node, so the trees' rooting and numbering do
    # not matter. A click on a node shows them. Before the outgroup is pruned: a branch is a split of all the
    # leaves, the outgroup among them.
    boot = read_bootstrap_table(folder / BOOTSTRAP_TABLE)
    split_support = _tree_support(folder / SUPPORT_TREE, tree, same_topology=xml_path.name != FULL_CORE_XML)
    ecotype_of = {m: eco["number"] for eco in result["ecotypes"] for m in eco["members"]}
    palette = _ecotype_colors(result)

    # The outgroup's long branch would squeeze the whole tree against one edge, and it has no ecotype.
    outgroup = result["outgroup"]
    if outgroup and any(t.name == outgroup for t in tree.get_terminals()):
        tree.prune(outgroup)
        tree.root.branch_length = 0  # the old root's other branch would otherwise indent the whole tree

    depths = tree.depths()
    has_lengths = any(depths.values())
    if not has_lengths:  # no branch lengths: fall back to node depth
        depths = tree.depths(unit_branch_lengths=True)
    tips = tree.get_terminals()
    tip_index = {tip: i for i, tip in enumerate(tips)}

    def color_of(name):
        return palette.get(ecotype_of.get(name), SINGLETON_COLOR)

    def genomes_of(names):
        return sum(len(clones.get(name, [name])) for name in names)

    # The support columns in the order they are shown: one for each gene number and, last, the one of the
    # whole core genome's other runs ("all") where step 9 wrote it. Those runs are no gene subsets, and the
    # page names the column for what it is.
    saved_columns = next(iter(recovery.values()), {})
    support_columns = {g: f"support_g{g}" for g in sorted(int(k[len("support_g"):]) for k in saved_columns
                                                          if k.startswith("support_g"))}
    if WHOLE_CORE_SUPPORT in saved_columns:
        support_columns[WHOLE_CORE_LEVEL] = WHOLE_CORE_SUPPORT
    gene_counts = list(support_columns)
    if boot:
        # One column: how often each ecotype of the result was one ecotype in the runs of the bootstrap.
        gene_counts = [BOOTSTRAP_COLUMN]

    preorder = list(tree.find_clades(order="preorder"))
    index_of = {clade: i for i, clade in enumerate(preorder)}
    parent_index = [-1] * len(preorder)
    for clade in preorder:
        for child in clade.clades:
            parent_index[index_of[child]] = index_of[clade]

    def layout(group_of, colors, members_of, none_color=SINGLETON_COLOR):
        """How one method's groups ({tip name: group}) are drawn on the tree, which is the same for all.

        Returns (c, r, h, rows), the first three one value per node in preorder: the branch's color, the
        overview row the node is the crown of (-1 for none) and whether it is hidden inside a collapsed
        clade. colors holds the groups drawn in a color of their own; a group of one tip is gray and a
        tip in no group takes none_color.
        """
        # A branch takes its group's color when every tip below it is in that one (multi-member) group.
        # uniform[clade] is the one group every tip below shares; unassigned tips never merge with anything.
        branch_color, uniform = {}, {}
        for clade in tree.find_clades(order="postorder"):
            if clade.is_terminal():
                uniform[clade] = group_of.get(clade.name, clade)
                branch_color[clade] = colors.get(group_of.get(clade.name), BRANCH_COLOR)
            else:
                below = {branch_color[c] for c in clade.clades}
                branch_color[clade] = below.pop() if len(below) == 1 else BRANCH_COLOR
                kinds = {uniform[c] for c in clade.clades}
                uniform[clade] = kinds.pop() if len(kinds) == 1 else None

        # One overview row per collapsed clade: the highest node whose tips all share a group.
        r, h, rows, crowns_of = [-1] * len(preorder), [False] * len(preorder), [], {}
        for i, clade in enumerate(preorder):
            parent = parent_index[i]
            if parent >= 0 and (h[parent] or r[parent] >= 0):
                h[i] = True
            elif uniform[clade] is not None:
                r[i] = len(rows)
                below = clade.get_terminals()
                group = group_of.get(below[0].name)
                crowns_of[group] = crowns_of.get(group, 0) + 1
                rows.append({"eco": group,
                             "color": none_color if group is None else colors.get(group, SINGLETON_COLOR),
                             "first": tip_index[below[0]], "last": tip_index[below[-1]],
                             "name": below[0].name if group is None else None,
                             # this row's own tips: fewer than the group's when the group is split
                             "part_unique": len(below), "part_genomes": genomes_of(t.name for t in below),
                             "tip_x": round(max(depths[t] for t in below), 8)})
        for row in rows:
            members = members_of.get(row["eco"], [row["name"]])
            row["unique"], row["genomes"] = len(members), genomes_of(members)
            row["split"] = row["eco"] is not None and crowns_of[row["eco"]] > 1
        return [branch_color[clade] for clade in preorder], r, h, rows

    # How far to trust it (steps/confidence.py): the banner, a line per ecotype, a note per method. A page
    # is still written when the assessment fails; it then says nothing about confidence.
    trust = None
    try:
        found = confidence.assess(folder)
        if found["facts"]["reference"] == xml_path.name:
            trust = confidence.page_data(found)
    except Exception as exc:
        print(f"Interactive tree: could not assess confidence ({exc}); the page is written without it.")

    members_of = {eco["number"]: eco["members"] for eco in result["ecotypes"]}
    colors, crown, hidden, rows = layout(ecotype_of, palette, members_of)
    ecotype_by_members = {frozenset(eco["members"]): eco["number"] for eco in result["ecotypes"]}
    nodes = []
    for i, clade in enumerate(preorder):
        below = frozenset(t.name for t in clade.get_terminals())
        value = split_support.get(below) if len(below) > 1 else None
        nodes.append({"p": parent_index[i], "x": round(depths[clade], 8), "t": tip_index.get(clade, -1),
                      "c": colors[i], "r": crown[i], "h": hidden[i],
                      # genomes and unique sequences below, the result's ecotype these are (if they are one),
                      # the runs of the bootstrap in which they were one ecotype, and the tree's support
                      "g": genomes_of(below), "u": len(below), "e": ecotype_by_members.get(below),
                      "b": boot[2].get(below, 0) if boot else None,
                      "s": None if value is None else round(value, 3)})
    for row in rows:
        eco = row["eco"]
        members = members_of.get(eco, [row["name"]])
        row["sh"] = (support.get(str(eco)) or {}).get("sh_support", "")
        saved = recovery.get(str(eco))
        row["support"] = [float(saved[column]) for column in support_columns.values()] if saved else None
        if boot:
            row["support"] = [boot[2].get(frozenset(members), 0) / boot[1]]
        # What the subsets that did not recover the ecotype did with it: the shares that split it and that merged
        # it into a larger one, and the median number of pieces of those that split it (None where none did).
        # None for a table that does not record them, and beside the ecotype bootstrap.
        row["outcomes"] = None
        kinds = ("split", "lumped", "pieces")
        if saved and not boot and all(f"{kind}_g{g}" in saved for kind in kinds for g in gene_counts):
            row["outcomes"] = {"split": [float(saved[f"split_g{g}"] or 0) for g in gene_counts],
                               "lumped": [float(saved[f"lumped_g{g}"] or 0) for g in gene_counts],
                               "mixed": [float(saved.get(f"mixed_g{g}") or 0) for g in gene_counts],
                               "pieces": [float(saved[f"pieces_g{g}"]) if saved[f"pieces_g{g}"] else None
                                          for g in gene_counts]}
        row["conf"] = trust["ecotypes"].get(str(eco)) if trust else None

    # --- Methods: EcoSim first, then every other delimitation that left a membership file ---
    tip_names = [tip.name for tip in tips]
    in_tree = {g for name in tip_names for g in clones.get(name, [name])}
    eco_tips = {n: set(members) & set(tip_names) for n, members in members_of.items()}
    eco_numbers = sorted(n for n, members in eco_tips.items() if members)
    eco_index = {n: i for i, n in enumerate(eco_numbers)}
    methods = [{
        "key": ECOSIM, "label": METHOD_LABELS[ECOSIM], "source": xml_path.name,
        "groups": [{"key": n, "id": str(n), "label": f"E{n}", "unique": len(eco_tips[n]),
                    "genomes": genomes_of(eco_tips[n]), "color": palette.get(n, SINGLETON_COLOR)}
                   for n in eco_numbers],
        "tip": [eco_index.get(ecotype_of.get(name), -1) for name in tip_names],
        "mixed_tips": 0, "extra_genomes": 0, "conf": trust["ecosim"] if trust else None,
    }]
    tip_labels = [{name: ecotype_of[name] for name in tip_names if name in ecotype_of}]
    for key, label, labels, path in method_memberships(folder):
        group_of_tip, mixed = _tip_groups(tip_names, clones, labels)
        ids = list(dict.fromkeys(group_of_tip[name] for name in tip_names if name in group_of_tip))
        index = {group_id: i for i, group_id in enumerate(ids)}
        group_of = {name: index[group_id] for name, group_id in group_of_tip.items()}
        tips_of = {i: [name for name in tip_names if group_of.get(name) == i] for i in range(len(ids))}
        colors = _method_colors({i: set(names) for i, names in tips_of.items()}, eco_tips, palette)
        c, r, h, method_rows = layout(group_of, colors, tips_of, MISSING_COLOR)
        groups = [{"key": i, "id": group_id, "label": group_id if len(group_id) <= 4 else f"#{i + 1}",
                   "unique": len(tips_of[i]), "genomes": genomes_of(tips_of[i]),
                   "color": colors.get(i, SINGLETON_COLOR)} for i, group_id in enumerate(ids)]
        for row in method_rows:
            if row["eco"] is None:
                row["missing"] = True
            else:
                row["label"] = groups[row["eco"]]["label"]
        methods.append({
            "key": key, "label": label, "source": str(Path(path).relative_to(folder.parent)),
            "groups": groups, "tip": [group_of.get(name, -1) for name in tip_names],
            # tips whose collapsed clones the method put in more than one group (the tip shows its own),
            # and genomes the file names that are not in this tree (the outgroup aside)
            "mixed_tips": mixed, "extra_genomes": len(labels.keys() - in_tree - {outgroup, "outgroup"}),
            "c": c, "r": r, "h": [int(x) for x in h], "rows": method_rows,
            "conf": trust["methods"].get(key) if trust else None,
        })
        tip_labels.append(group_of)
    for method, labelled in zip(methods, tip_labels):
        unassigned = [name for name in tip_names if name not in labelled]
        method["n_groups"] = len(method["groups"])
        method["n_singletons"] = sum(g["unique"] == 1 for g in method["groups"])
        method["missing_tips"], method["missing_genomes"] = len(unassigned), genomes_of(unassigned)
    # Adjusted Rand index of every pair, over the tips (unique sequences) both methods put in a group: the
    # units EcoSim saw, as in rarefaction_comparison.csv. None when fewer than two tips are shared.
    ari = [[_adjusted_rand_index(a, b) for b in tip_labels] for a in tip_labels]
    comparison = {"ari": [[None if v is None else round(v, 4) for v in line] for line in ari],
                  "n": [[len(a.keys() & b.keys()) for b in tip_labels] for a in tip_labels],
                  "tips": len(tip_names)}

    tip_info = []
    for tip in tips:
        name = tip.name
        genomes = clones.get(name, [name])
        eco = ecotype_of.get(name)
        tip_info.append({
            "name": name,
            "color": color_of(name),
            "ecotype": eco,
            "ecotype_size": len(members_of.get(eco, [])),
            "support": (support.get(str(eco)) or {}).get("sh_support", ""),
            "genomes": [{
                "accession": g,
                **{k: metadata.get(g, {}).get(k, "") for k in ("host", "niche", "country", "year")},
                **{k: sources.get(g, {}).get(k, "") for k in ("bioproject", "bioproject_title", "submitter")},
                "papers": [{k: papers[p][k] for k in ("pmid", "title", "journal", "year", "url", "summary")}
                           for p in sources.get(g, {}).get("pmids", "").split(";") if p in papers],
            } for g in genomes],
        })

    species = params.get("species") or folder.parent.name.replace("_", " ")
    source = "full core genome" if xml_path.name == FULL_CORE_XML else result["file"]
    n_genomes = genomes_of(t.name for t in tips)
    n_ecotypes = len(result["ecotypes"])
    title = f"{species} · {n_genomes} genomes · {n_ecotypes} ecotype{'' if n_ecotypes == 1 else 's'} ({source})"
    # EcoSim only knows the downloaded outgroup as "outgroup"; the run parameters hold its real name. A result
    # rooted on another leaf (--outgroup-id, a type strain) is named by that leaf, the rule the static plots
    # follow (_downloaded_outgroup_label): after a resume that roots the tree elsewhere, the record still
    # names the downloaded genome.
    root_name = params.get("outgroup") if outgroup == "outgroup" else outgroup
    subtitle = f"Rooted with outgroup{f' {root_name}' if root_name else ''}; outgroup branch not drawn" if outgroup else ""
    # What the page says of the tree's own support values: the cut-offs its colors use, the program that
    # computed them and how many of the internal nodes have one. None where no node has a value.
    internal = sum(1 for clade in preorder if not clade.is_terminal())
    labelled = sum(1 for node in nodes if node["s"] is not None)
    builder = ((params.get("software") or {}).get("veryfasttree") or "VeryFastTree").split(" (")[0]
    node_support_info = {"weak": SUPPORT_WEAK, "strong": SUPPORT_STRONG, "builder": builder,
                         "labelled": labelled, "internal": internal} if labelled else None
    dataset = dataset_summary(folder, tree_genomes=n_genomes, unique_sequences=len(tips), xml_path=xml_path,
                              params=params)
    try:
        rarefaction = load_rarefaction_counts(str(folder))
    except (OSError, ValueError) as problem:  # the tree and its ecotypes do not need the table
        print(f"Warning: {problem}. The page is written without its Rarefaction view.")
        rarefaction = []
    data = {"title": title, "subtitle": subtitle, "gene_counts": gene_counts, "has_lengths": has_lengths,
            "nodes": nodes, "rows": rows, "tips": tip_info, "node_support": node_support_info,
            "methods": methods, "comparison": comparison, "dataset": dataset,
            # The Rarefaction view: per method and gene number, how many replicates gave each number of
            # ecotypes (step 9's rarefaction_counts.csv). Empty without that table.
            "rarefaction": rarefaction, "n_ecotypes": n_ecotypes,
            # The ecotype bootstrap: its gene number and runs (None without step 9's table).
            "bootstrap": {"genes": boot[0], "runs": boot[1]} if boot else None,
            "confidence": {k: trust[k] for k in ("level", "reasons", "in_practice", "not_assessed", "compare",
                                                 "shared_tree")} if trust else None}
    page = (_TEMPLATE
            .replace("__TITLE__", html.escape(title))
            .replace("__SUBTITLE__", html.escape(subtitle))
            .replace("__DATASET__", dataset_html(dataset))
            .replace("__CONFIDENCE__", confidence.banner_html(trust) if trust else "")
            .replace("__DATA__", json.dumps(data, ensure_ascii=False).replace("<", "\\u003c")))
    out_html.parent.mkdir(parents=True, exist_ok=True)
    out_html.write_text(page)
    return out_html


_TEMPLATE = """<!doctype html>
<html lang="en"><head><meta charset="utf-8"><title>__TITLE__</title>
<style>
html,body{height:100%}
body{margin:0;font:13px system-ui,sans-serif;color:#222;background:#fcfcfb;display:flex;height:100vh}
#main{flex:1;min-width:0;display:flex;flex-direction:column}
header{padding:10px 14px 6px}
h1{font-size:15px;margin:0 0 3px}
#subtitle{margin:0 0 7px;color:#666;font-size:12px}
nav a{display:inline-block;padding:3px 10px;margin-right:4px;border:1px solid #ccc;border-radius:4px;color:#222;
  text-decoration:none;background:#fff}
nav a[hidden]{display:none}
nav a[aria-current=page]{background:#222;border-color:#222;color:#fff}
nav span{margin-left:8px;color:#666}
#tree{flex:1;min-height:0;overflow:auto}
svg{display:block}
svg text{font-size:11px;fill:#444}
.b{fill:none;stroke-width:1.3}
.band{fill:transparent;cursor:pointer}
.band:hover,.sel{fill:#00000012}
[data-z]{cursor:pointer}
[data-z]:hover .lab{text-decoration:underline}
[data-z]:focus,[data-i]:focus{outline:2px solid #0b5cad;outline-offset:-1px}
.lab{font-weight:700;fill:#222}
.axis{fill:#777}
.strain{font:11px ui-monospace,monospace;fill:#222;pointer-events:none}
.dim{opacity:.35}
#side{width:340px;flex:none;border-left:1px solid #ddd;padding:12px 16px;overflow:auto;background:#fafafa}
#side h2{font-size:15px;margin:0 0 8px}
#method-box{border-bottom:1px solid #ddd;margin-bottom:10px;padding-bottom:2px;overflow-wrap:anywhere}
#method-box p{margin:0 0 8px}
#method-box:empty{display:none}
#dataset{margin:0 0 8px;font-size:12px;line-height:1.5;max-width:1100px}
#dataset p{margin:0}
#dataset .head{margin-right:8px}
#dataset .stat:not(:last-child)::after{content:"·";margin:0 7px;color:#999}
#dataset .warn{margin-top:4px;padding:4px 8px;border-left:3px solid #b35806;background:#fdf3e3;color:#4a2c00}
#confidence{margin:0 0 8px;font-size:12px;line-height:1.5;max-width:1100px;padding:3px 8px;border-left:3px solid #888;background:#f3f3f1}
#confidence p{margin:0 0 3px}
#confidence .head{margin-right:8px}
#confidence .level,.conf{display:inline-block;padding:0 7px;border-radius:9px;background:#777;color:#fff;font-weight:700}
#confidence ul{margin:3px 0 4px;padding-left:20px}
#confidence summary{cursor:pointer;color:#0b5cad}
#confidence.conf-high{border-left-color:#1b7837}
#confidence.conf-moderate{border-left-color:#b35806}
#confidence.conf-low{border-left-color:#c51b29}
.conf-high .level,.conf.high{background:#1b7837}
.conf-moderate .level,.conf.moderate{background:#b35806}
.conf-low .level,.conf.low{background:#c51b29}
.badge{display:inline-block;margin-right:6px;padding:0 7px;border-radius:9px;background:#b35806;color:#fff;font-weight:700}
#tabs{display:flex;flex-wrap:wrap;gap:3px;margin:0 0 7px;border-bottom:1px solid #ccc}
#tabs button{font:inherit;padding:4px 10px;border:1px solid #ccc;border-bottom:none;border-radius:5px 5px 0 0;
  background:#f1f1ef;color:#222;cursor:pointer;margin-bottom:-1px}
#tabs button[aria-selected=true]{background:#fcfcfb;border-bottom:1px solid #fcfcfb;font-weight:700}
#tabs button span{color:#666;font-weight:400;margin-left:3px}
#tabs .muted{align-self:center;margin-left:8px;font-size:12px}
table.ari{border-collapse:collapse;font-size:10px;margin:0 0 8px}
table.ari th{font-weight:400;text-align:left;padding:1px 5px 1px 0;white-space:nowrap}
table.ari thead th{text-align:center;padding:1px 0}
table.ari td{width:23px;height:17px;text-align:center;padding:0;border:1px solid #fafafa}
.cell{cursor:pointer}
.cell:hover{stroke:#000;stroke-width:1}
.genome{border-top:1px solid #e3e3e3;padding:8px 0}
.paper{margin:6px 0 0 10px}
.muted{color:#777}
#support-ui{margin:7px 0 0;color:#555;font-size:12px;line-height:1.45;max-width:1100px}
#support-ui label{color:#222;margin-right:6px;white-space:nowrap}
#support-ui .key{white-space:nowrap;margin-right:10px}
#support-ui .key svg{display:inline;vertical-align:-1px;margin-right:3px}
svg text.sup{font-size:9px;pointer-events:none;paint-order:stroke;stroke:#fcfcfb;stroke-width:2.5px}
#panel a{color:#0b5cad}
.node{cursor:pointer}
.node:hover,.node:focus{stroke:#222;stroke-width:1.5;outline:none}
</style></head><body>
<div id="main">
<header><h1>__TITLE__</h1><p id="subtitle">__SUBTITLE__</p>
__DATASET__
__CONFIDENCE__
<div id="tabs" role="tablist" aria-label="Delimitation method"></div>
<nav><a id="to-overview" href="#">Ecotypes</a><a id="to-all" href="#all">All strains</a><a id="to-rarefaction" href="#rarefaction">Rarefaction</a><span id="where"></span></nav>
<div id="support-ui" hidden></div></header>
<div id="tree"></div>
</div>
<div id="side"><div id="method-box"></div><div id="panel"></div></div>
<script>
const DATA = __DATA__;
const {nodes: NODES, tips: TIPS, methods: METHODS, comparison: CMP} = DATA;
// ROWS, GENES and the color, crown row and hidden flag of every node are those of the method whose tab is
// open (setMethod); the tree, its node order and the tips never change.
let ROWS = DATA.rows, GENES = DATA.gene_counts;
const RARE = DATA.rarefaction || [];
const BOOT = DATA.bootstrap;  // the ecotype bootstrap: {genes, runs}, or null
const BOOT_HIGH = "#c0504d", BOOT_LOW = "#5b9b5f";
document.getElementById("to-rarefaction").hidden = !RARE.length;
const box = document.getElementById("tree"), panel = document.getElementById("panel");
const esc = s => String(s ?? "").replace(/[&<>"]/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]));
const kids = NODES.map(() => []);
NODES.forEach((n, i) => { if (n.p >= 0) kids[n.p].push(i); });
const MAX_X = Math.max(...NODES.map(n => n.x)) || 1;
const CLONES = TIPS.map(t => t.genomes.length - 1), MAX_CLONES = Math.max(0, ...CLONES);
const CELL = 38, heatWidth = () => GENES.length ? GENES.length * CELL + 8 : 0;
let HEAT_W = heatWidth();
const NAMES_W = 230, MIN_NAME_ROW = 11, DETAIL_TOP = 52, DETAIL_BOTTOM = 46, COMPARE_TOP = 118, STRIP_W = 20;
// tab: the index in METHODS of the method shown (0 is EcoSim) or "compare". keep: the zoom to carry into
// the tab being opened, so that switching tabs leaves the same strains in view.
// nodeShown: the node whose values the side panel shows (a click on its dot), or null.
let pinned = null, view = null, current = null, frame = null, nodeShown = null, tab = 0, keep = null;
const ECOSIM_LAYOUT = {c: NODES.map(n => n.c), r: NODES.map(n => n.r), h: NODES.map(n => n.h), rows: DATA.rows};
const method = () => METHODS[typeof tab === "string" ? 0 : tab];
// The address of a view: "#", "#all" and "#E3" are EcoSim's, as they were before the page had tabs;
// "#med", "#med/all" and "#med/3" are another method's (3 is the group's index); "#compare"; "#rarefaction".
const hashOf = (k, v) => k === "compare" ? "#compare" : k === 0
  ? (v === "overview" ? "#" : v === "all" ? "#all" : `#E${v}`)
  : `#${encodeURIComponent(METHODS[k].key)}${v === "overview" ? "" : `/${v}`}`;

function setMethod(k) {
  const src = k === 0 ? ECOSIM_LAYOUT : METHODS[k];
  NODES.forEach((n, i) => { n.c = src.c[i]; n.r = src.r[i]; n.h = !!src.h[i]; });
  ROWS = src.rows;
  GENES = k === 0 && typeof tab !== "string" ? DATA.gene_counts : [];
  HEAT_W = heatWidth();
}

// One hue, light to dark: 0% is still a visible cell, so "never recovered" differs from "no data".
function heat(v) {
  const a = [214, 228, 251], b = [18, 48, 95];
  return `rgb(${a.map((c, i) => Math.round(c + (b[i] - c) * v)).join()})`;
}
const pct = v => `${Math.round(v * 100)}%`;
// What the subsets of one gene count did with an ecotype, for a table that records it (r.outcomes): the parts
// that are zero are left out. pieces is a median, so it may end in .5: "about".
const outcomeParts = (r, c) => {
  const o = r.outcomes, parts = [`same ecotype in ${pct(r.support[c])}`];
  if (o.split[c] > 0) parts.push(`split into ${o.pieces[c] ? `about ${Math.round(o.pieces[c])}` : "several"} smaller ecotypes in ${pct(o.split[c])}`);
  if (o.lumped[c] > 0) parts.push(`merged into a larger ecotype in ${pct(o.lumped[c])}`);
  if (o.mixed[c] > 0) parts.push(`regrouped some other way in ${pct(o.mixed[c])}`);
  return parts;
};
const SAME_TREE_NOTE = "Every subset's EcoSim run cuts the same full-core tree, so this measures how often a subset's run cut the tree at the same place, not whether different genes give the same ecotype.";
const confBadge = level => `<span class="conf ${esc(level).replace(" ", "-")}">${esc(level)}</span>`;
const genomesText = r => `${r.genomes} genome${r.genomes === 1 ? "" : "s"}` +
  (r.unique !== r.genomes ? ` · ${r.unique} unique` : "");
const rowLabel = r => r.missing ? "–" : r.eco === null ? r.name : r.label ?? `E${r.eco}`;
// A group that is not one clade has a row per piece: each gives its own share, not the group's total again.
const ownUnique = r => r.split ? r.part_unique : r.unique;
const rowText = r => r.missing ? `${esc(r.name)} · in no group`
  : r.split ? `${r.part_genomes} of ${r.genomes} genome${r.genomes === 1 ? "" : "s"} · split clade` : genomesText(r);
// What a support column is a share of: the subsets of its gene number or, for the last column ("all"), the
// runs of the whole core genome other than the one that is the species' result. Those are no gene subsets.
const sharedOf = g => g === "bootstrap" ? `the ${BOOT.runs} runs of ${BOOT.genes} genes` :
  g === "all" ? "the other runs of the whole core genome" : `${g}-gene subsets`;
// What a support cell says when it is hovered, with what the other subsets did where the table records it.
const cellTitle = (r, c) => `${esc(rowLabel(r))}: recovered in ${pct(r.support[c])} of ${sharedOf(GENES[c])}` +
  (r.outcomes && outcomeParts(r, c).length > 1 ? `; ${outcomeParts(r, c).slice(1).join(", ")}` : "");
const target = r => hashOf(tab, r.eco === null ? "all" : r.eco);
const missingStroke = r => r.missing ? ' stroke="#888" stroke-width=".8" stroke-dasharray="2 1.5"' : "";

function heatHeader(x, y) {
  if (!GENES.length) return "";
  if (BOOT) return `<text x="${x + HEAT_W / 2}" y="${y - 30}" text-anchor="end">Ecotype bootstrap</text>` +
    `<text x="${x + HEAT_W / 2}" y="${y - 17}" text-anchor="end">(${BOOT.runs} runs of ${BOOT.genes} genes)</text>`;
  let h = `<text x="${x + HEAT_W / 2}" y="${y - 30}" text-anchor="middle">Recovered in rarefaction</text>` +
    `<text x="${x + HEAT_W / 2}" y="${y - 17}" text-anchor="middle">subsets (genes per subset)</text>`;
  GENES.forEach((g, c) => h += `<text class="axis" x="${x + 4 + (c + .5) * CELL}" y="${y - 3}" text-anchor="middle">${g}</text>`);
  return h;
}

// --- Node values -----------------------------------------------------------------------------------
// NODES[i].b is the number of runs of the ecotype bootstrap in which the strains below node i were one ecotype
// (null without the bootstrap); NODES[i].s the SH-like local support (0-1) of the clade below it in step 5's
// tree, or null where that tree has no such branch.
const SUP = DATA.node_support;
const SUP_KINDS = [{word: "strong", color: "#1b7837"}, {word: "moderate", color: "#b35806"}, {word: "weak", color: "#c51b29"}];
// What the dots on the nodes show: "boot", the ecotype bootstrap; "sh", the tree builder's support of the
// branch above the node, with a doubtful branch dashed; or "none". The dots are there to click in every mode:
// a click shows both values of that node in the side panel.
let nodeMode = BOOT ? "boot" : SUP ? "sh" : "none";
const supKind = s => s >= SUP.strong ? 0 : s >= SUP.weak ? 1 : 2;
const supOn = n => SUP && nodeMode === "sh" && n.s !== null && n.s !== undefined;
const weakDash = n => supOn(n) && supKind(n.s) === 2 ? ' stroke-dasharray="3 2"' : "";
const supDot = (x, y, kind, r = 3, extra = "") => kind === 2
  ? `<circle cx="${x}" cy="${y}" r="${r * .87}" fill="#fff" stroke="${SUP_KINDS[2].color}" stroke-width="${r * .45}"${extra}>`
  : `<circle cx="${x}" cy="${y}" r="${r}" fill="${SUP_KINDS[kind].color}"${extra}>`;

// A node of the tree as a dot: in "boot" mode red where it was one ecotype in half the bootstrap's runs or
// more, green in fewer, none (but still clickable) in none; in "sh" mode the color of its support. A click
// shows its values in the panel.
const bootShare = n => BOOT && n.b != null ? n.b / BOOT.runs : 0;
function nodeSays(i) {
  const n = NODES[i], said = [];
  if (BOOT && n.b != null) said.push(`ecotype bootstrap ${n.b} of ${BOOT.runs} (${pct(n.b / BOOT.runs)})`);
  if (n.s != null) said.push(`tree support ${n.s}`);
  return `${n.g} genome${n.g === 1 ? "" : "s"}` + (said.length ? ": " + said.join(", ") : "");
}
function dot(i, x, y) {
  const n = NODES[i], open = `<circle class="node" data-n="${i}" tabindex="0" role="button" aria-label="Show the values of this node" `;
  if (supOn(n)) {
    const kind = supKind(n.s);
    return open + `cx="${x}" cy="${y}" r="${kind === 2 ? 3.9 : 4.5}" fill="${kind === 2 ? "#fff" : SUP_KINDS[kind].color}" ` +
      `stroke="${kind === 2 ? SUP_KINDS[2].color : "#fff"}" stroke-width="${kind === 2 ? 2 : .8}"><title>` +
      esc(`SH-like local support ${n.s.toFixed(2)} (${SUP_KINDS[kind].word}) of the branch above this node; ${nodeSays(i)}. ` +
        `${SUP.builder} value, 0 to 1; not a bootstrap percentage.`) + `</title></circle>`;
  }
  const share = nodeMode === "boot" ? bootShare(n) : 0;
  return open + `cx="${x}" cy="${y}" r="${share > 0 ? 4.5 : 3.5}" fill="${share >= .5 ? BOOT_HIGH : share > 0 ? BOOT_LOW : "#fff0"}"` +
    `${share > 0 ? ' stroke="#fff" stroke-width=".8"' : ""}><title>${esc(nodeSays(i))}</title></circle>`;
}
function dotLegend(x, y) {
  if (!BOOT || nodeMode !== "boot") return "";
  return `<text x="${x}" y="${y}">Ecotype bootstrap (${BOOT.runs} runs of ${BOOT.genes} genes):</text>` +
    `<circle cx="${x + 268}" cy="${y - 4}" r="4.5" fill="${BOOT_HIGH}"/><text x="${x + 276}" y="${y}">50% or more</text>` +
    `<circle cx="${x + 358}" cy="${y - 4}" r="4.5" fill="${BOOT_LOW}"/><text x="${x + 366}" y="${y}">less (click a node)</text>`;
}
// In "sh" mode, points: [{i, x, y}] of the internal nodes in view. A node's value is written beside its dot
// unless it would overlap one already written, the weakest first.
function supportLabels(points) {
  if (nodeMode !== "sh") return "";
  const placed = [], W = 22, H = 10;
  let labels = "";
  for (const {i, x, y} of points.filter(p => supOn(NODES[p.i])).sort((a, b) => NODES[a.i].s - NODES[b.i].s)) {
    const n = NODES[i], color = SUP_KINDS[supKind(n.s)].color;
    const flip = x - 6 - W < 0;  // no room on the left (a node at the root's depth): write it on the right
    const bx = flip ? x + 6 : x - 6 - W, by = y - 3 - H;
    if (placed.some(q => bx < q[0] + W && q[0] < bx + W && by < q[1] + H && q[1] < by + H)) continue;
    placed.push([bx, by]);
    labels += `<text class="sup" x="${flip ? x + 6 : x - 6}" y="${y - 3}" text-anchor="${flip ? "start" : "end"}" style="fill:${color}">${n.s.toFixed(2)}</text>`;
  }
  return labels;
}

function supportControls() {
  const ui = document.getElementById("support-ui");
  if (!SUP && !BOOT) return;
  const key = (dot, text) => `<span class="key"><svg width="10" height="10">${dot}</circle></svg>${text}</span>`;
  const option = (mode, text) => `<label><input type="radio" name="node-mode" value="${mode}"${nodeMode === mode ? " checked" : ""}> ${text}</label>`;
  let h = `<b>On the nodes:</b> ` + (BOOT ? option("boot", "Ecotype bootstrap") : "") + (SUP ? option("sh", "Tree support") : "") + option("none", "Nothing");
  if (nodeMode === "sh") {
    h += `<br>` + key(supDot(5, 5, 0), `&ge; ${SUP.strong.toFixed(2)} strong`) + key(supDot(5, 5, 1), `${SUP.weak.toFixed(2)} to &lt; ${SUP.strong.toFixed(2)} moderate`) +
      key(supDot(5, 5, 2), `&lt; ${SUP.weak.toFixed(2)} weak (branch dashed)`) +
      `<span>${SUP.labelled} of ${SUP.internal} internal nodes have a value; hover a node for it, click for all its values.</span><br>` +
      `These are SH-like local support values (0 to 1) from ${esc(SUP.builder)}, not classic bootstrap percentages: ` +
      `each one tests a single branch against its two nearest-neighbour rearrangements by resampling the site ` +
      `likelihoods 1,000 times with the rest of the tree held fixed, whereas a non-parametric (Felsenstein) bootstrap ` +
      `rebuilds the whole tree from resampled alignments, so the two are not interchangeable.`;
  }
  ui.innerHTML = h;
}
document.getElementById("support-ui").addEventListener("change", e => {
  if (e.target.name !== "node-mode") return;
  nodeMode = e.target.value;
  supportControls();
  draw();
  if (view === "overview" && nodeShown === null) showHelp();
});

function showNode(i) {
  const n = NODES[i];
  let h = `<h2>${n.e != null ? `Ecotype ${n.e}` : n.t >= 0 ? esc(TIPS[n.t].name) : "Node of the tree"}</h2>` +
    `<p>${n.g} genome${n.g === 1 ? "" : "s"}${n.u !== n.g ? ` &middot; ${n.u} unique` : ""}` +
    (n.e == null && n.u > 1 ? " &middot; not an ecotype of the species' result" : "") + `</p>`;
  h += BOOT && n.b != null
    ? `<p>Ecotype bootstrap: one ecotype in ${n.b} of the ${BOOT.runs} runs of ${BOOT.genes} genes (${pct(n.b / BOOT.runs)}).</p>`
    : `<p class="muted">This folder has no ecotype bootstrap (step 9 writes it from the runs of 500 genes).</p>`;
  h += n.s != null ? `<p>Support of this clade in the tree (SH-like, step 5): ${n.s}.</p>`
    : `<p class="muted">The tree gives ${n.u === 1 ? "a single strain" : "this node"} no support value.</p>`;
  if (SUP && n.s != null) h += `<p class="muted">That is ${SUP_KINDS[supKind(n.s)].word} support: an SH-like local support ` +
    `from ${esc(SUP.builder)}, 0 to 1, not a bootstrap percentage.</p>`;
  if (BOOT) h += `<p class="muted">The runs share one tree and differ only in the alignment length and in Ecotype ` +
    `Simulation's own random numbers: the bootstrap says how steadily it demarcates this group, the tree's support ` +
    `how well the sequences support the clade.</p>`;
  panel.innerHTML = h;
}

function scaleBar(sx, x, y) {
  if (!DATA.has_lengths) return "";
  const raw = 80 / sx, pow = 10 ** Math.floor(Math.log10(raw));
  const v = [5, 2, 1].map(m => m * pow).find(m => m <= raw) ?? pow;
  return `<path d="M${x},${y}h${v * sx}" stroke="#222" stroke-width="1.3"/>` +
    `<text x="${x}" y="${y + 14}">${+v.toPrecision(1)} subst./site</text>`;
}

function overview() {
  const W = Math.max(box.clientWidth, 640), H = box.clientHeight;
  const top = 48, bottom = 40, GAP = 6, MIN_ROW = 21;
  const heightOf = (u, r) => Math.max(u * ownUnique(r) + GAP, MIN_ROW);
  let lo = 0, hi = 3;  // px per unique sequence, as large as fits (capped so few rows stay wedges)
  for (let k = 0; k < 24; k++) {
    const u = (lo + hi) / 2;
    if (ROWS.reduce((s, r) => s + heightOf(u, r), 0) <= H - top - bottom) lo = u; else hi = u;
  }
  const unit = lo;
  const heatX = W - HEAT_W - 14, labelX = heatX - 210, treeR = labelX - 16, treeL = 16;
  const sx = (treeR - treeL) / MAX_X, px = x => treeL + x * sx;
  let y = top, out = heatHeader(heatX, top);
  const rowMid = ROWS.map(r => { const m = y + heightOf(unit, r) / 2; y += heightOf(unit, r); return m; });
  const ny = NODES.map(() => 0);
  for (let i = NODES.length - 1; i >= 0; i--) {
    const n = NODES[i];
    if (n.h) continue;
    ny[i] = n.r >= 0 ? rowMid[n.r] : (ny[kids[i][0]] + ny[kids[i][kids[i].length - 1]]) / 2;
  }
  ROWS.forEach((r, ri) => {
    const m = rowMid[ri], rh = heightOf(unit, r);
    out += `<g data-z="${target(r)}" tabindex="0" role="link" aria-label="Zoom to ${esc(rowLabel(r))}: ${genomesText(r)}">` +
      `<rect class="band" x="0" y="${m - rh / 2}" width="${W}" height="${rh}"/>` +
      `<text class="lab" x="${labelX}" y="${m + 4}" style="font-size:13px">${esc(rowLabel(r))}</text>` +
      `<text x="${labelX + 38}" y="${m + 4}">${rowText(r)}</text>`;
    (r.support || []).forEach((v, c) => {
      const cy = m - 8, cx = heatX + 4 + c * CELL;
      out += `<rect x="${cx + 1}" y="${cy}" width="${CELL - 2}" height="16" fill="${heat(v)}"><title>${cellTitle(r, c)}</title></rect>` +
        `<text x="${cx + CELL / 2}" y="${m + 4}" text-anchor="middle" style="fill:${v >= .6 ? "#fff" : "#223"};font-size:10px;pointer-events:none">${pct(v)}</text>`;
    });
    out += `</g>`;
  });
  NODES.forEach((n, i) => {
    if (n.h) return;
    const x = px(n.x);
    if (n.p >= 0) out += `<path class="b" pointer-events="none" d="M${px(NODES[n.p].x)},${ny[i]}H${x}" stroke="${n.r >= 0 ? n.c : "#444"}"${weakDash(n)}/>`;
    if (n.r >= 0) {
      const r = ROWS[n.r], m = ny[i];
      if (ownUnique(r) === 1) out += `<circle pointer-events="none" cx="${x}" cy="${m}" r="3" fill="${r.color}"${missingStroke(r)}/>`;
      else {
        const half = Math.max(unit * ownUnique(r), 5) / 2, end = Math.max(px(r.tip_x), x + 4);
        out += `<path pointer-events="none" d="M${x},${m}L${end},${m - half}V${m + half}Z" fill="${r.color}"/>`;
      }
    } else if (kids[i].length) {
      out += `<path class="b" pointer-events="none" d="M${x},${ny[kids[i][0]]}V${ny[kids[i][kids[i].length - 1]]}" stroke="#444"/>`;
    }
  });
  out += supportLabels(NODES.flatMap((n, i) => n.h || n.t >= 0 ? [] : [{i, x: px(n.x), y: ny[i]}]));
  NODES.forEach((n, i) => {
    if (!n.h && (n.r >= 0 || kids[i].length)) out += dot(i, px(n.x), ny[i]);
  });
  out += dotLegend(treeL, 18) + scaleBar(sx, treeL, y + 14);
  return `<svg width="${W}" height="${y + bottom}" role="img" aria-label="${esc(DATA.title)}">${out}</svg>`;
}

function detail(d) {
  // Fixed tracks need about 530px; below that the pane scrolls sideways rather than squeezing the tree away.
  // The Compare tab is this view with one strip per method where a method's tab has its one strip and labels.
  const cmp = tab === "compare", ink = n => cmp ? "#555555" : n.c;
  const W = Math.max(box.clientWidth, 750 + d.names + (cmp ? METHODS.length * STRIP_W : 0));
  const top = cmp ? COMPARE_TOP : DETAIL_TOP, bottom = DETAIL_BOTTOM;
  const span = d.y1 - d.y0, plotH = Math.max(box.clientHeight - top - bottom, 60);
  const row = Math.max(plotH / span, d.minRow), H = top + span * row + bottom;
  const heatX = W - HEAT_W - 14, cloneW = MAX_CLONES ? 92 : 0, cloneX = heatX - cloneW - 8;
  // 78px right of the strips: their slanted headings run into it
  const labelX = cloneX - 150, stripX = cmp ? cloneX - METHODS.length * STRIP_W - 78 : labelX - 40, STRIP = 24;
  const treeL = 16, treeR = stripX - 8 - d.names;
  const sx = (treeR - treeL) / (d.x1 - d.x0), px = x => treeL + (x - d.x0) * sx, py = t => top + (t - d.y0) * row;
  const named = row >= MIN_NAME_ROW;
  const ny = NODES.map(() => 0);
  for (let i = NODES.length - 1; i >= 0; i--) {
    const n = NODES[i];
    ny[i] = n.t >= 0 ? n.t : (ny[kids[i][0]] + ny[kids[i][kids[i].length - 1]]) / 2;
  }
  const dim = t => d.focus && (t < d.focus[0] || t > d.focus[1]);
  let branches = "", names = "", bands = "", tracks = "", dots = "";
  const internal = [];
  NODES.forEach((n, i) => {
    const x = px(n.x), y = py(ny[i]);
    if ((kids[i].length || bootShare(n) > 0) && y >= top - row && y <= H - bottom + row) dots += dot(i, x, y);
    if (n.p >= 0) branches += `<path class="b" d="M${px(NODES[n.p].x)},${y}H${x}" stroke="${ink(n)}"${weakDash(n)}/>`;
    if (n.t < 0 && y >= top && y <= H - bottom && x >= 0 && x <= stripX) internal.push({i, x, y});
    if (kids[i].length) branches += `<path class="b" d="M${x},${py(ny[kids[i][0]])}V${py(ny[kids[i][kids[i].length - 1]])}" stroke="${ink(n)}"/>`;
    if (n.t < 0) return;
    const t = TIPS[n.t], c = CLONES[n.t];
    if (py(n.t) < top - row || py(n.t) > H - bottom + row) return;
    branches += `<path d="M${x + 2},${y}H${stripX - 2}" stroke="#ececec" stroke-width=".7"/>`;
    bands += `<rect class="band${pinned === n.t ? " sel" : ""}" data-i="${n.t}" x="0" y="${y - row / 2}" width="${stripX - 2}" height="${row}"` +
      (named ? ` tabindex="0" role="button" aria-label="Show details of ${esc(t.name)}"` : "") + `/>`;
    if (named) names += `<text class="strain${dim(n.t) ? " dim" : ""}" x="${x + 5}" y="${y + 4}">${esc(t.name)}${c ? ` (+${c} clone${c > 1 ? "s" : ""})` : ""}</text>`;
    if (c) tracks += `<rect x="${cloneX}" y="${y - Math.min(row, 3) / 2}" width="${c / MAX_CLONES * (cloneW - 6)}" height="${Math.min(row, 3)}" fill="#888"><title>${esc(t.name)}: ${c} clone${c > 1 ? "s" : ""} collapsed</title></rect>`;
  });
  // Labels sit beside their strip, pushed apart where small ecotypes would overlap, with a leader line.
  let lastY = -Infinity;
  const labels = [];
  (cmp ? [] : ROWS).forEach((r, ri) => {
    const a = py(r.first - .5), b = py(r.last + .5);
    if (b <= top || a >= H - bottom) return;
    const mid = (Math.max(a, top) + Math.min(b, H - bottom)) / 2;  // of the part in view
    const ly = Math.max(mid, lastY + 15);
    lastY = ly;
    labels.push({r, ri, a, b, mid, ly});
  });
  for (let k = labels.length - 1, floor = H - bottom; k >= 0; k--) {
    labels[k].ly = Math.min(labels[k].ly, floor);
    floor = labels[k].ly - 15;
  }
  labels.forEach(({r, a, b, mid, ly}) => {
    const faded = d.focus && (r.first < d.focus[0] || r.last > d.focus[1]);
    tracks += `<g data-z="${target(r)}" tabindex="0" role="link" aria-label="Zoom to ${esc(rowLabel(r))}: ${genomesText(r)}"${faded ? ' class="dim"' : ""}>` +
      `<rect x="${stripX}" y="${a + .5}" width="${STRIP}" height="${Math.max(b - a - 1, 1)}" fill="${r.color}"${missingStroke(r)}/>` +
      `<path d="M${stripX + STRIP + 1},${mid}L${labelX - 3},${ly - 4}" stroke="#999" stroke-width=".7"/>` +
      `<text class="lab" x="${labelX}" y="${ly}">${esc(rowLabel(r))}</text>` +
      `<text x="${labelX + 32}" y="${ly}">${r.missing ? "in no group" : `${r.split ? `${r.part_genomes} of ` : ""}${r.genomes} genome${r.genomes === 1 ? "" : "s"}`}</text>`;
    (r.support || []).forEach((v, c) => {
      tracks += `<rect x="${heatX + 4 + c * CELL + 1}" y="${a + .5}" width="${CELL - 2}" height="${Math.max(b - a - 1, 1)}" fill="${heat(v)}"><title>${cellTitle(r, c)}</title></rect>`;
    });
    tracks += `</g>`;
  });
  let chrome = heatHeader(heatX, top - 4) + dotLegend(treeL, 18);
  // Compare: a column per method, a cell per run of neighbouring tips the method put in one group.
  if (cmp) METHODS.forEach((m, k) => {
    const cx = stripX + k * STRIP_W, gap = row >= 4 ? .5 : 0;
    const lo = Math.max(0, Math.floor(d.y0)), hi = Math.min(TIPS.length - 1, Math.ceil(d.y1));
    chrome += `<text class="lab" transform="translate(${cx + STRIP_W / 2 + 3},${top - 7}) rotate(-50)">${esc(m.label)}</text>`;
    for (let t = lo; t <= hi;) {
      const gi = m.tip[t], g = m.groups[gi];
      let end = t;
      while (gi >= 0 && end < hi && m.tip[end + 1] === gi) end++;
      const a = py(t - .5) + gap, h = Math.max(py(end + .5) - gap - a, .5);
      tracks += gi < 0
        ? `<rect x="${cx + 1.5}" y="${a}" width="${STRIP_W - 3}" height="${h}" fill="#fff" stroke="#aaa" stroke-width=".5"><title>${esc(m.label)}: ${esc(TIPS[t].name)} is in no group</title></rect>`
        : `<rect class="cell" data-z="${hashOf(k, g.key)}" x="${cx + 1}" y="${a}" width="${STRIP_W - 2}" height="${h}" fill="${g.color}"><title>${esc(m.label)} ${groupName(k, g)}: ` +
          `${g.unique} unique sequence${g.unique === 1 ? "" : "s"}, ${g.genomes} genome${g.genomes === 1 ? "" : "s"}. Click to open it in the ${esc(m.label)} tab.</title></rect>`;
      t = end + 1;
    }
  });
  if (MAX_CLONES) chrome += `<text x="${cloneX + cloneW / 2 - 3}" y="${top - 21}" text-anchor="middle">Clones collapsed</text>` +
    `<text x="${cloneX + cloneW / 2 - 3}" y="${top - 7}" text-anchor="middle">into each tip</text>` +
    `<text class="axis" x="${cloneX}" y="${H - bottom + 18}" text-anchor="middle">0</text>` +
    `<text class="axis" x="${cloneX + cloneW - 6}" y="${H - bottom + 18}" text-anchor="middle">${MAX_CLONES}</text>`;
  if (GENES.length) {
    const lx = heatX + 4, lw = GENES.length * CELL;
    for (let k = 0; k < lw; k += 2) chrome += `<rect x="${lx + k}" y="${H - bottom + 8}" width="2.5" height="8" fill="${heat(k / lw)}"/>`;
    [0, .5, 1].forEach(v => chrome += `<text class="axis" x="${lx + v * lw}" y="${H - bottom + 28}" text-anchor="middle">${pct(v)}</text>`);
  }
  return `<svg width="${W}" height="${H}" role="img" aria-label="${esc(DATA.title)}">` +
    `<defs><clipPath id="pane"><rect x="0" y="${top}" width="${stripX - 2}" height="${H - top - bottom}"/></clipPath></defs>` +
    `<clipPath id="rows"><rect x="0" y="${top}" width="${W}" height="${H - top - bottom}"/></clipPath>` +
    `<g clip-path="url(#pane)"><g pointer-events="none">${branches}</g>${bands}${names}${supportLabels(internal)}${dots}</g>` +
    `<g clip-path="url(#rows)">${tracks}</g>${chrome}` +
    scaleBar(sx, treeL, H - bottom + 14) + `</svg>`;
}

function restoringFocus(html) {
  const f = document.activeElement, keep = f && (f.dataset?.z || f.dataset?.i);
  box.innerHTML = html;
  if (keep != null) box.querySelector(`[data-z="${f.dataset.z}"],[data-i="${f.dataset.i}"]`)?.focus();
}
const draw = () => restoringFocus(view === "overview" ? overview() : view === "rarefaction" ? rarefaction() : detail(current));

// One block per method; in it one panel per gene number, the fewest genes on top. Every panel has the same
// categories (each number of ecotypes that occurred anywhere) and the same height scale, as in the figure
// rarefaction_ecotype_counts.png, so the panels read against one another.
const counted = (m, n) => (m.method === "ecosim" ? "ecotype" : "cluster") + (n === 1 ? "" : "s");
// The runs of a gene number, with and without a result, and whether it is the whole core genome.
const runsOf = l => l.replicates + l.without_result, isWhole = l => l.level === "all";
// What a replicate is for Ecotype Simulation where every replicate ran on the one tree.
const ON_ONE_TREE = " Ecotype Simulation reads the tree and never the sequences, so on the one tree a gene subset " +
  "changes only the alignment length it is told.";
// How the replicates of Ecotype Simulation were run, as the table's fit column says it.
const HOW_RUN = {
  each: "Every replicate ran on the same tree: the model was fitted anew and the ecotypes demarcated." + ON_ONE_TREE,
  once: "Every replicate ran on the same tree and with one fit of the model, made on the largest gene number: " +
    "only the demarcation was run again, at the length of the gene subset's alignment." + ON_ONE_TREE +
    " The fit's tolerance is kept, so at gene numbers too short for the model to match the tree at that tolerance " +
    "the demarcation splits the clades by size alone, and the replicates of such a gene number all give about the " +
    "same number, set by the one fit.",
  own_tree: "Every replicate ran on a tree of its own, built from its genes.",
};
// Under the list of any other method (MED, fastbaps): what its numbers are, since they stand beside those of
// Ecotype Simulation and are read against them.
const otherMethod = m => `${esc(m.name)} gives its own answer on the alignment columns of each subset's genes: ` +
  `nothing in these numbers comes from Ecotype Simulation.` +
  (m.levels.some(l => isWhole(l) && runsOf(l) === 1)
    ? ` It has no random element, so the whole core genome is one run.` : ``) +
  ` More genes give it more variable sites to split on, so its number can keep rising with the gene number and ` +
  `need not settle as Ecotype Simulation's does.`;
// The places under the bars (0 to count - 1) that get their number written where only every `every`-th has
// room for it: those in `first`, in that order, and then every `every`-th, each left out if it is nearer than
// `every` places to one already taken. As _bars_to_name of steps/visualize_ecotypes.py names them in the figure.
function placesToName(count, every, first) {
  const named = [];
  for (const place of [...first, ...Array.from({length: Math.ceil(count / every)}, (_, k) => k * every)])
    if (named.every(taken => Math.abs(place - taken) >= every)) named.push(place);
  return named;
}
function rarefaction() {
  // 18px narrower than the box: the panels are taller than it, and its scrollbar takes that much.
  const W = Math.max(box.clientWidth - 18, 640), left = 70, PH = 84, STRIP = 20, GAP = 12;
  let y = 16, h = "";
  for (const m of RARE) {
    const levels = m.levels.filter(l => Object.keys(l.counts).length);
    if (!levels.length) continue;
    const cats = [...new Set(levels.flatMap(l => Object.keys(l.counts).map(Number)))].sort((a, b) => a - b);
    const tallest = Math.max(...levels.flatMap(l => Object.values(l.counts)));
    const runs = new Set(levels.map(l => l.replicates + l.without_result));
    const plotW = Math.min(W - left - 30, Math.max(280, cats.length * 44)), step = plotW / cats.length;
    const every = Math.ceil(cats.length / Math.max(1, Math.floor(plotW / 26)));
    const top0 = y + 12;
    h += `<text class="lab" x="${left}" y="${y}">${esc(m.name)}</text>`;
    y += 12;
    for (const l of levels) {
      const top = y + STRIP, base = top + PH;
      h += `<rect x="${left}" y="${y}" width="${plotW}" height="${STRIP}" fill="#d9d9d9" stroke="#333"/>` +
        `<text x="${left + plotW / 2}" y="${y + 14}" text-anchor="middle" style="fill:#222">${esc(l.label)}</text>` +
        `<rect x="${left}" y="${top}" width="${plotW}" height="${PH}" fill="#fff" stroke="#333"/>`;
      for (const f of tallest % 2 ? [0, 1] : [0, .5, 1]) {
        const gy = base - f * (PH - 8);
        if (f) h += `<path d="M${left},${gy}h${plotW}" stroke="#e6e6e6"/>`;
        h += `<text class="axis" x="${left - 6}" y="${gy + 4}" text-anchor="end">${Math.round(f * tallest)}</text>`;
      }
      cats.forEach((c, k) => {
        const n = l.counts[c] || 0;
        if (!n) return;
        // No edge of another color: it would cover a bar of one run among a hundred, which is under a pixel
        // tall. Such a bar is drawn 2px tall, so that it is seen; hovering it gives its number of runs.
        const bh = Math.max(n / tallest * (PH - 8), 2), bw = Math.min(step * .9, 56);
        h += `<rect x="${left + (k + .5) * step - bw / 2}" y="${base - bh}" width="${bw}" height="${bh}" fill="#000">` +
          `<title>${esc(l.label)}: ${n} of ${l.replicates} replicate${l.replicates === 1 ? "" : "s"} gave ${c} ${counted(m, c)}</title></rect>`;
      });
      y = base + GAP;
    }
    // Where not every bar has room for its number, the most frequent number of each panel is named before
    // any other (the last panel's first), and a number that would run into it is left out.
    const named = new Set(placesToName(cats.length, every, [...levels].reverse().map(l => cats.indexOf(l.mode))));
    cats.forEach((c, k) => {
      if (named.has(k)) h += `<text class="axis" x="${left + (k + .5) * step}" y="${y + 2}" text-anchor="middle">${c}</text>`;
    });
    h += `<text x="${left + plotW / 2}" y="${y + 20}" text-anchor="middle">Number of ${counted(m, 2)}</text>`;
    const mid = (top0 + y - GAP) / 2, of = runs.size === 1 ? `(out of ${[...runs][0]})` : "";
    // On a line of its own where the panels are too few for the whole label to fit beside them.
    h += `<text transform="rotate(-90 16 ${mid})" x="16" y="${mid}" text-anchor="middle">` +
      (of && levels.length < 3 ? `<tspan x="16">Number of replicate runs</tspan><tspan x="16" dy="15">${of}</tspan>`
        : "Number of replicate runs" + (of && " " + of)) + `</text>`;
    y += 52;
  }
  return `<svg width="${W}" height="${y}">${h}</svg>`;
}

function domainOf(eco) {
  const rows = ROWS.filter(r => r.eco === eco);
  const first = Math.min(...rows.map(r => r.first)), last = Math.max(...rows.map(r => r.last));
  const crowns = NODES.filter(n => n.r >= 0 && ROWS[n.r].eco === eco);
  const left = Math.min(...crowns.map(n => NODES[n.p]?.x ?? n.x));
  const right = Math.max(...rows.map(r => r.tip_x));
  const pad = Math.max((right - left) * .04, MAX_X * .002);
  // At most 22px a row: a small ecotype shows its neighbours (faded) for context, not giant rows.
  const fit = Math.max(Math.ceil((box.clientHeight - DETAIL_TOP - DETAIL_BOTTOM) / 22), last - first + 3);
  const mid = (first + last) / 2;
  let y0 = mid - fit / 2, y1 = mid + fit / 2;
  if (y0 < -.5) { y1 += -.5 - y0; y0 = -.5; }
  if (y1 > TIPS.length - .5) { y0 = Math.max(-.5, y0 - (y1 - TIPS.length + .5)); y1 = TIPS.length - .5; }
  return {x0: left - pad, x1: right + pad, y0, y1, names: NAMES_W, minRow: 14, focus: [first, last]};
}
const allDomain = () => ({x0: 0, x1: MAX_X * 1.01, y0: -.5, y1: TIPS.length - .5, names: 0, minRow: 1.5, focus: null});

function animateTo(to) {
  clearTimeout(frame);
  const from = current || allDomain(), still = matchMedia("(prefers-reduced-motion: reduce)").matches;
  const start = performance.now(), T = 320;
  (function step() {  // a timer, not requestAnimationFrame: the last frame still lands in a throttled tab
    const k = still ? 1 : Math.min((performance.now() - start) / T, 1), e = k * k * (3 - 2 * k);
    current = {...to};
    if (k < 1) {
      for (const p of ["x0", "x1", "y0", "y1", "names", "minRow"]) current[p] = from[p] + (to[p] - from[p]) * e;
      frame = setTimeout(step, 16);
    }
    draw();
  })();
}

// --- Method tabs ---------------------------------------------------------------------------------
const tabsEl = document.getElementById("tabs"), methodBox = document.getElementById("method-box");
const groupName = (k, g) => k === 0 ? `ecotype ${esc(g.id)}` : `group ${esc(g.id)}`;
const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;
const ariText = v => v === null ? "n/a" : v.toFixed(2);

function renderTabs() {
  // The Rarefaction view is no method's: no tab is marked open on it.
  const open = k => view !== "rarefaction" && tab === k;
  tabsEl.innerHTML = METHODS.map((m, k) =>
    `<button role="tab" data-tab="${k}" aria-selected="${open(k)}" title="${esc(m.label)}: ${plural(m.n_groups, k ? "group" : "ecotype")}">` +
    `${esc(m.label)}<span>${m.n_groups}</span></button>`).join("") +
    (METHODS.length > 1
      ? `<button role="tab" data-tab="compare" aria-selected="${open("compare")}" title="Every method side by side on one tree">Compare</button>`
      : `<span class="muted">No other delimitation method left results for this run (--gmyc, --med, --treecluster, ...), so there is nothing to compare EcoSim with.</span>`);
  const to = document.getElementById("to-overview"), all = document.getElementById("to-all");
  to.textContent = tab === 0 ? "Ecotypes" : "Groups";
  to.hidden = tab === "compare";
  to.href = hashOf(tab, "overview");
  all.href = hashOf(tab, "all");
  document.getElementById("support-ui").hidden = view === "rarefaction" || !(SUP || BOOT);
}

// What the open tab's method found, and how far it agrees with EcoSim; on Compare, every pair of methods.
// Nothing beside the Rarefaction view, whose panel says what it shows.
function describeMethod() {
  if (view === "rarefaction") { methodBox.innerHTML = ""; return; }
  if (METHODS.length < 2) { methodBox.innerHTML = METHODS[0].conf ? `<p class="muted">${esc(METHODS[0].conf)}</p>` : ""; return; }
  if (tab === "compare") {
    let h = `<h2>Compare methods</h2><p>One column per method, in the tabs' order. A cell is a run of neighbouring tips the method put in one group; ` +
      `gray is a group of a single unique sequence, an empty box a tip in no group. A group has the color of the EcoSim ecotype it shares most tips with, ` +
      `so a color that runs across a row means the methods agree there. Click a cell to open that group in its method's tab.</p>` +
      `<p><b>Adjusted Rand index</b> of each pair (1 = the same groups, 0 = no better than chance):</p><table class="ari"><thead><tr><th></th>` +
      METHODS.map((m, k) => `<th title="${esc(m.label)}">${k + 1}</th>`).join("") + `</tr></thead><tbody>`;
    METHODS.forEach((m, a) => {
      h += `<tr><th>${a + 1} ${esc(m.label)}</th>` + METHODS.map((o, b) => {
        const v = CMP.ari[a][b], n = CMP.n[a][b];
        if (v === null) return `<td class="muted" title="${esc(m.label)} and ${esc(o.label)}: fewer than two unique sequences in common">&ndash;</td>`;
        const shade = Math.max(0, Math.min(1, v));
        return `<td style="background:${heat(shade)};color:${shade >= .6 ? "#fff" : "#223"}" title="${esc(m.label)} and ${esc(o.label)}: ${v.toFixed(3)} over ${n} unique sequences">${v.toFixed(2).replace(/^(-?)0\\./, "$1.")}</td>`;
      }).join("") + `</tr>`;
    });
    methodBox.innerHTML = h + `</tbody></table><p class="muted">Each pair is compared over the unique sequences (the tree's ${CMP.tips} tips, one per group of ` +
      `collapsed clones, outgroup left out) that both methods put in a group; hover a value for how many.</p>` +
      (DATA.confidence ? `<p class="muted">${esc(DATA.confidence.compare)}</p>` : "");
    return;
  }
  const m = METHODS[tab], unit = tab === 0 ? "ecotype" : "group";
  let h = `<h2>${esc(m.label)}</h2><p><b>${m.n_groups}</b> ${unit}${m.n_groups === 1 ? "" : "s"} over the tree's ${CMP.tips} unique sequences &middot; ` +
    `<b>${m.n_singletons}</b> singleton${m.n_singletons === 1 ? "" : "s"} (a single unique sequence, gray)`;
  h += m.missing_tips ? ` &middot; <b>${m.missing_tips}</b> unique sequence${m.missing_tips === 1 ? "" : "s"} (${plural(m.missing_genomes, "genome")}) in no ${unit}, drawn as empty boxes</p>` : `</p>`;
  if (tab === 0) h += `<p class="muted">The other tabs show the same tree, with the tips in the same order, colored by another method's groups, and how far each agrees with these ecotypes.</p>`;
  else {
    const v = CMP.ari[0][tab], n = CMP.n[0][tab];
    h += `<p>Agreement with EcoSim: adjusted Rand index <b>${ariText(v)}</b>` + (v === null ? ` (fewer than two unique sequences in common).`
      : ` (1 = the same groups, 0 = no better than chance), over the ${n} of ${CMP.tips} unique sequences that both put in a group.`) +
      ` A tip stands for the clones collapsed into it.</p>`;
    if (m.mixed_tips) h += `<p>${plural(m.mixed_tips, "tip")} hold${m.mixed_tips === 1 ? "s" : ""} clones that ${esc(m.label)} put in more than one group; the tip shows its own genome's group.</p>`;
    if (m.extra_genomes) h += `<p class="muted">${plural(m.extra_genomes, "genome")} in ${esc(m.label)}'s results ${m.extra_genomes === 1 ? "is" : "are"} not in this tree and not shown.</p>`;
    h += `<p class="muted">A group has the color of the EcoSim ecotype it shares most tips with, where that color is free. From ${esc(m.source)}.</p>`;
  }
  if (m.conf) h += `<p class="muted">${esc(m.conf)}</p>`;
  methodBox.innerHTML = h;
}

tabsEl.addEventListener("click", e => {
  const b = e.target.closest("[data-tab]");
  if (!b) return;
  const k = isNaN(+b.dataset.tab) ? b.dataset.tab : +b.dataset.tab;
  if (k === tab && view !== "rarefaction") return;
  // From the collapsed overview to the other method's overview; from any drawn-out view to the same
  // part of the tree, at the same zoom, in the other tab.
  keep = view !== "overview" && view !== "rarefaction" && current ? {...current, scroll: box.scrollTop} : null;
  location.hash = hashOf(k, keep ? "all" : "overview");
});
// "All strains" while a carried-over zoom is shown: its address is already this one, so nothing would happen.
for (const id of ["to-overview", "to-all"]) document.getElementById(id).addEventListener("click", e => {
  if (e.currentTarget.hash === location.hash) { e.preventDefault(); route(); }
});

function route() {
  let hash = location.hash.slice(1);
  try { hash = decodeURIComponent(hash); } catch (e) { /* a stray %: read it as written */ }
  const [name, sub = ""] = hash.split("/");
  const other = METHODS.findIndex((m, k) => k > 0 && m.key === name);
  const nextTab = hash === "compare" && METHODS.length > 1 ? "compare" : other > 0 ? other : 0;
  const group = nextTab === 0 ? /^E([0-9]+)$/.exec(hash) : nextTab === "compare" ? null : /^([0-9]+)$/.exec(sub);
  const n = group && +group[1];
  if (nextTab !== tab || view === null) {
    tab = nextTab;
    setMethod(typeof tab === "string" ? 0 : tab);
  }
  const known = group !== null && ROWS.some(r => r.eco === n);
  const wantsAll = nextTab === "compare" || (nextTab === 0 ? hash === "all" : sub === "all");
  const next = known ? n : wantsAll ? "all" : hash === "rarefaction" && RARE.length ? "rarefaction" : "overview";
  const was = view, carried = keep;
  keep = null;
  view = next;
  nodeShown = null;
  renderTabs();
  describeMethod();
  for (const id of ["to-overview", "to-all", "to-rarefaction"]) document.getElementById(id).toggleAttribute("aria-current", false);
  if (next === "overview") document.getElementById("to-overview").setAttribute("aria-current", "page");
  if (next === "all") document.getElementById("to-all").setAttribute("aria-current", "page");
  if (next === "rarefaction") document.getElementById("to-rarefaction").setAttribute("aria-current", "page");
  document.getElementById("where").textContent = known
    ? (tab === 0 ? `Zoomed to ecotype E${n}` : `Zoomed to ${method().label} group ${method().groups[n].id}`)
    : carried && next === "all" && carried.focus ? "Same strains in view as in the last tab; All strains shows the whole tree" : "";
  clearTimeout(frame);
  if (next === "overview") { current = null; draw(); box.scrollTop = 0; return showHelp(); }
  if (next === "rarefaction") { current = null; pinned = null; draw(); box.scrollTop = 0; return showRarefaction(); }
  if (carried && next === "all") {
    current = {...carried};
    draw();
    box.scrollTop = carried.scroll;
    return pinned === null ? showHelp() : show(pinned);
  }
  if (was === "overview" || was === "rarefaction" || was === null) current = allDomain();
  if (next === "all") animateTo(allDomain()); else animateTo(domainOf(n));
  box.scrollTop = 0;
  if (known) showEcotype(n);
  else if (pinned === null) showHelp();
}

// The group of the open tab's method that tip i is in, as its rows name it (ROWS[].eco), or null.
const groupOfTip = i => { const g = method().groups[method().tip[i]]; return g ? g.key : null; };
// Where the tips of one group fall in every other method: "MED: 3 (12), 5 (1)".
function elsewhere(k, key) {
  const m = METHODS[k], gi = m.groups.findIndex(g => g.key === key);
  return METHODS.map((o, j) => {
    if (j === k) return "";
    const count = new Map();
    m.tip.forEach((g, t) => { if (g === gi) count.set(o.tip[t], (count.get(o.tip[t]) || 0) + 1); });
    const parts = [...count].sort((a, b) => b[1] - a[1]).map(([g, c]) => `${g < 0 ? "no group" : esc(o.groups[g].label)} (${c})`);
    return `<br>${esc(o.label)}: ${parts.slice(0, 8).join(", ")}${parts.length > 8 ? `, and ${parts.length - 8} more` : ""}`;
  }).join("");
}

function showHelp() {
  if (pinned !== null) return show(pinned);
  const unit = tab === 0 ? "ecotype" : "group";
  panel.innerHTML = (tab === "compare" ? `<p class="muted">Click a colored cell to open that group in its method's tab.</p>`
    : `<p class="muted">Click ${tab === 0 ? "an ecotype" : "a group"} to zoom in and see every strain.</p>`) +
    (BOOT && nodeMode === "boot" ? `<p class="muted">The dots on the tree are the ecotype bootstrap: how often a group of strains was one ` +
      `ecotype in the ${BOOT.runs} runs of ${BOOT.genes} genes. Click a node for that number and the tree's own ` +
      `support of the clade.</p>` : "") + `
<p class="muted">Hover or click a strain for its ${unit}, clones, metadata and source papers. Click keeps the selection.</p>`;
}
function showRarefaction() {
  // The opening paragraph is put together for the run that is shown: the whole core genome is named only where
  // it has a panel, a replicate is said to be a draw of genes only where gene numbers were drawn, and the runs
  // of the whole core genome, which are no draw, are explained where Ecotype Simulation has more than one.
  const ecosim = RARE.find(m => m.method === "ecosim"), shown = DATA.n_ecotypes;
  let h = `<h2>Rarefaction</h2><p>Each panel is one number of core genes` +
    (RARE.some(m => m.levels.some(l => isWhole(l) && l.replicates)) ? `, the whole core genome last` : ``) +
    `. A bar is as tall as the number of replicate runs that gave that number of ecotypes` +
    (RARE.some(m => m.method !== "ecosim") ? ` (of clusters, for a method that finds clusters)` : ``) + `.` +
    (RARE.some(m => m.levels.some(l => !isWhole(l) && runsOf(l)))
      ? ` A replicate of a gene number is that many core genes, drawn at random without replacement.` : ``) +
    (ecosim && ecosim.levels.some(l => isWhole(l) && runsOf(l) > 1)
      ? ` The runs of the whole core genome all have the same input, so their spread is Ecotype Simulation's own ` +
        `(it draws random numbers).` : ``) + `</p>`;
  for (const m of RARE) {
    // A gene number of which no replicate gave a result has no panel: here it is said that it was run.
    const levels = m.levels.filter(runsOf);
    if (!levels.length) continue;
    h += `<p><b>${esc(m.name)}</b></p><p>` + levels.map(l => `${esc(l.label)}: ` + (l.mode === null
      ? `no result from ${l.without_result} replicate run${l.without_result === 1 ? "" : "s"}`
      // A single run has no most frequent number: it has the one it gave.
      : (l.replicates === 1 ? `${l.mode} (one run)` : `most often ${l.mode} (${l.counts[l.mode]} of ${l.replicates})`) +
        (l.without_result ? `, ${l.without_result} without a result` : ""))).join("<br>") + `</p>`;
    // Under each method's list, what a replicate is for it.
    if (m !== ecosim) { h += `<p class="muted">${otherMethod(m)}</p>`; continue; }
    if (HOW_RUN[m.fit]) h += `<p class="muted">${HOW_RUN[m.fit]}</p>`;
    if (m.chosen)
      h += `<p class="muted">The demarcation under Ecotypes and All strains (${shown} ecotype${shown === 1 ? "" : "s"}) is that ` +
        `of one replicate, picked at random among the replicates of the largest gene number that gave its most ` +
        `frequent number of ecotypes.</p>`;
  }
  h += `<p class="muted">Hover a bar for its numbers.</p>`;
  panel.innerHTML = h;
}
function showEcotype(eco) {
  if (pinned !== null && groupOfTip(pinned) === eco) return show(pinned);
  pinned = null;
  const rows = ROWS.filter(r => r.eco === eco), r = rows[0];
  let h = (tab === 0 ? `<h2>Ecotype ${eco}</h2>` : `<h2>${esc(method().label)} group ${esc(method().groups[eco].id)}</h2>`) +
    `<p>${genomesText(r)}` + (r.sh ? ` &middot; SH-like clade support ${esc(r.sh)}` : "") +
    (r.split ? ` &middot; not a single clade in this tree` : "") + `</p>`;
  if (r.conf) h += `<p>Confidence in this ecotype as a unit: ${confBadge(r.conf.level)}<br>${esc(r.conf.note)}</p>`;
  if (r.support && r.outcomes) h += `<p>` + r.support.map((v, c) => `${GENES[c]}-gene subsets: ${outcomeParts(r, c).join(", ")}`).join(".<br>") +
    `.</p>` + (DATA.confidence && DATA.confidence.shared_tree === false ? "" : `<p class="muted">${SAME_TREE_NOTE}</p>`);
  else if (r.support) h += `<p>Recovered exactly in: ` + r.support.map((v, c) => `${pct(v)} of ${sharedOf(GENES[c])}`).join(", ") + `.</p>`;
  if (METHODS.length > 1) h += `<p>Its unique sequences in the other methods' groups (number of sequences):${elsewhere(tab, eco)}</p>`;
  panel.innerHTML = h + `<p class="muted">Hover or click a strain for its clones, metadata and source papers.</p>`;
}
function show(i) {
  const t = TIPS[i];
  let h = `<h2>${esc(t.name)}</h2>`;
  if (t.ecotype) h += `<p><b>Ecotype ${t.ecotype}</b> &middot; ${t.ecotype_size} unique sequence(s)` +
    (t.support ? ` &middot; SH-like clade support ${esc(t.support)}` : "") + `</p>`;
  const own = t.ecotype ? DATA.rows.find(r => r.eco === t.ecotype && r.conf) : null;
  if (own) h += `<p>Confidence in ecotype ${t.ecotype} as a unit: ${confBadge(own.conf.level)} <span class="muted">(click the ecotype for why)</span></p>`;
  if (METHODS.length > 1) h += `<p>` + METHODS.slice(1).map((m, k) => {
    const g = m.groups[m.tip[i]];
    return `${esc(m.label)}: ${g ? `group ${esc(g.id)} (${g.unique} unique)` : "in no group"}`;
  }).join("<br>") + `</p>`;
  h += `<p class="muted">${t.genomes.length} genome(s) in this tip</p>`;
  for (const g of t.genomes) {
    h += `<div class="genome"><b><a href="https://www.ncbi.nlm.nih.gov/datasets/genome/${esc(g.accession)}/" target="_blank">${esc(g.accession)}</a></b>`;
    const meta = ["host", "niche", "country", "year"].filter(k => g[k] && g[k] !== "unknown").map(k => `${k}: ${esc(g[k])}`);
    if (meta.length) h += `<br>${meta.join(" &middot; ")}`;
    if (g.bioproject) h += `<br>BioProject <a href="https://www.ncbi.nlm.nih.gov/bioproject/${esc(g.bioproject)}" target="_blank">${esc(g.bioproject)}</a> ${esc(g.bioproject_title)}`;
    if (g.submitter) h += `<br><span class="muted">Submitted by ${esc(g.submitter)}</span>`;
    for (const p of g.papers) h += `<div class="paper"><a href="${esc(p.url)}" target="_blank">${esc(p.title)}</a>
      <span class="muted">${esc(p.journal)} ${esc(p.year)}</span>${p.summary ? `<br>${esc(p.summary)}` : ""}</div>`;
    if (g.bioproject && !g.papers.length) h += `<div class="paper muted">No paper linked to this BioProject in NCBI.</div>`;
    h += `</div>`;
  }
  panel.innerHTML = h;
}

function activate(el) {
  if (el.dataset.n != null) {
    pinned = null;
    nodeShown = +el.dataset.n;
    return showNode(nodeShown);
  }
  nodeShown = null;
  if (el.dataset.z) {
    if (location.hash === el.dataset.z) route();
    else location.hash = el.dataset.z;
    return;
  }
  const i = +el.dataset.i;
  pinned = pinned === i ? null : i;
  draw();
  if (pinned !== null) show(pinned);
}
box.addEventListener("click", e => { const el = e.target.closest("[data-n],[data-z],[data-i]"); if (el) activate(el); });
box.addEventListener("mouseover", e => {
  const el = e.target.closest("[data-i]");
  if (el && pinned === null && nodeShown === null) show(+el.dataset.i);
});
document.addEventListener("keydown", e => {
  const el = e.target.closest?.("[data-n],[data-z],[data-i]");
  if (el && (e.key === "Enter" || e.key === " ")) { e.preventDefault(); activate(el); }
  // Back to the overview of the open tab; from Compare and the Rarefaction view to EcoSim's.
  if (e.key === "Escape" && view !== "overview")
    location.hash = typeof tab === "string" || view === "rarefaction" ? "" : hashOf(tab, "overview");
});
addEventListener("hashchange", route);
addEventListener("resize", () => {
  if (typeof view === "number") current = domainOf(view); else if (view === "all") current = allDomain();
  if (view !== null) draw();
});
supportControls();
route();
</script></body></html>
"""


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ecosim_out_dir")
    parser.add_argument("--output", default=None, help="HTML path (default: ecotype_plots/<xml>_interactive.html)")
    args = parser.parse_args()
    path = write_interactive_tree(args.ecosim_out_dir, args.output)
    if path:
        print(f"Saved {path}")
