"""Run from the repo root: python -m unittest steps.test_interactive_tree"""
import contextlib
import html
import io
import json
import re
import shutil
import subprocess
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from steps.delimitation import write_membership
from steps.interactive_tree import (write_interactive_tree, method_memberships, _method_colors, dataset_summary,
                                    dataset_html, dataset_log, record_pangenome_counts, is_small_core,
                                    SMALL_CORE_GENES, SINGLETON_COLOR)
from steps.parsing import FULL_CORE_XML
from steps.rarefaction_counts import (ALL_GENES, COUNTS_TABLE, FIT_MODES, OWN_TREE, STORE, read_store, run_rarefaction,
                                      write_counts_table)
from steps.test_rarefaction_counts import fake_ecosim, write_manifest
from steps.test_visualize_ecotypes import replicates, write_table
from steps.visualize_ecotypes import _bars_to_name, load_rarefaction_counts

# outgroup is sister to everything; E1 = (a,b) and E2 = c are clades, E3 = d + e is split by c2 (E4).
TREE = "(outgroup:0.5,((a:0.1,b:0.2):0.1,(c:0.3,(d:0.1,(c2:0.1,e:0.2):0.1):0.1):0.1):0.1);"
ECOTYPES = {1: ["a", "b"], 2: ["c"], 3: ["d", "e"], 4: ["c2"]}

# The same tree as the builder writes it: unrooted, from a node in the middle, with a support value per
# internal branch. 0.81 and 0.66 sit on nodes that TREE, rooted on the outgroup, does not have.
UNROOTED_SUPPORT_TREE = ("(d:0.1,(c2:0.1,e:0.2)0.420:0.1,"
                         "(c:0.3,((a:0.1,b:0.2)0.950:0.1,outgroup:0.6)0.810:0.1)0.660:0.1);")


def support_by_tips(data):
    """{names of the tips below a node, joined: its support} for the internal nodes of the page's tree."""
    nodes, below = data["nodes"], {}
    for i in range(len(nodes) - 1, -1, -1):
        if nodes[i]["t"] >= 0:
            below[i] = [data["tips"][nodes[i]["t"]]["name"]]
        if nodes[i]["p"] >= 0:
            below.setdefault(nodes[i]["p"], []).extend(below[i])
    return {"+".join(sorted(below[i])): n["s"] for i, n in enumerate(nodes) if n["t"] < 0}


def write_run(folder, support=True, whole_core=False):
    """An EcoSim output folder with the species' result and, with support, step 9's support table: for one gene
    and for 20 genes and, with whole_core, for the other runs of the whole core genome (the column support_all)."""
    ecotypes = "".join(
        f'<ecotype number="{n}">' + "".join(f'<member name="{m}"/>' for m in members) + "</ecotype>"
        for n, members in ECOTYPES.items())
    (folder / FULL_CORE_XML).write_text(
        f'<root><phylogeny><outgroup value="outgroup"/><tree value="{TREE}"/></phylogeny>'
        f"<demarcation><ecotypes>{ecotypes}</ecotypes></demarcation></root>")
    (folder / "clone_groups.csv").write_text(
        "representative,member,group_size,differences,divergence\n"
        "a,a,3,0,0\na,a2,3,0,0\na,a3,3,0,0\nb,b,1,0,0\n")
    (folder / "genome_metadata.csv").write_text("accession,host,niche,country,year\na2,cow,soil,Peru,2001\n")
    if support and whole_core:
        (folder / "ecotype_support.csv").write_text(
            "ecotype,size,support_g1,support_g20,support_all,members\n"
            "1,2,0.0000,0.2500,0.7500,a;b\n2,1,0.5000,1.0000,1.0000,c\n3,2,0.0000,0.0000,0.9900,d;e\n"
            "4,1,0.0000,0.0000,0.9900,c2\n")
    elif support:
        (folder / "ecotype_support.csv").write_text(
            "ecotype,size,support_g1,support_g20,members\n"
            "1,2,0.0000,0.2500,a;b\n2,1,0.5000,1.0000,c\n3,2,0.0000,0.0000,d;e\n4,1,0.0000,0.0000,c2\n")


def data_in(page):
    """The data a page's script draws from."""
    return json.loads(re.search(r"const DATA = (.*);\n", page).group(1))


def tree_data(folder):
    return data_in(write_interactive_tree(folder).read_text())


def script_of(page):
    return re.search(r"<script>(.*)</script>", page, re.S).group(1)


def rarefaction_script(page):
    """The part of a page's script that draws the Rarefaction view and writes the panel beside it."""
    script = script_of(page)
    return (re.search(r"\nconst counted = .*?(?=\nfunction domainOf\()", script, re.S).group(0)
            + re.search(r"\nfunction showRarefaction\(\).*?(?=\nfunction showEcotype\()", script, re.S).group(0))


NODE = shutil.which("node")
# Runs a page's own script under Node, with a stand-in for the browser's document, and prints as JSON what the
# page then shows: its drawing, the panel beside it, whether the Rarefaction link is hidden and which links of
# the navigation are marked as the current view. Arguments: the page, the hash of its address ("#rarefaction",
# or nothing), the width and the height of the box the drawing goes into.
PAGE_RUNNER = r"""
const [file, hash, width, height] = process.argv.slice(2);
const page = require("fs").readFileSync(file, "utf8");
const script = page.slice(page.indexOf("<script>") + "<script>".length, page.lastIndexOf("</script>"));
const made = {};
const element = id => made[id] || (made[id] = {
  id, hidden: false, innerHTML: "", textContent: "", scrollTop: 0, dataset: {}, attributes: {},
  clientWidth: Number(width), clientHeight: Number(height),
  setAttribute(name, value) { this.attributes[name] = String(value); },
  toggleAttribute(name, on) { if (on) this.attributes[name] = ""; else delete this.attributes[name]; },
  addEventListener() {}, querySelector() { return null; }, focus() {},
});
globalThis.document = {getElementById: element, addEventListener() {}, activeElement: null};
globalThis.location = {hash};
globalThis.addEventListener = () => {};
globalThis.matchMedia = () => ({matches: true});  // "reduce motion": a view is drawn at once, without a timer
new Function(script)();
console.log(JSON.stringify({
  drawn: element("tree").innerHTML, panel: element("panel").innerHTML, link_hidden: element("to-rarefaction").hidden,
  current: Object.keys(made).filter(id => made[id].attributes["aria-current"] === "page"),
}));
"""


def show_page(page, at="#rarefaction", width=1100, height=700):
    """What a page shows when a browser opens it at this address: see PAGE_RUNNER."""
    done = subprocess.run([NODE, "-", str(page), at, str(width), str(height)], input=PAGE_RUNNER,
                          capture_output=True, encoding="utf-8", timeout=120)
    if done.returncode:
        raise AssertionError("The page's script stopped under Node. (Where it uses a part of the browser that "
                             f"PAGE_RUNNER does not stand in for, that part is to be added there.)\n{done.stderr}")
    return json.loads(done.stdout)


def paragraphs(panel):
    """The text of the panel beside the drawing: its heading and its paragraphs in order, each as the reader
    sees it. A line break within a paragraph is a new line."""
    return [html.unescape(re.sub(r"<[^>]+>", "", text.replace("<br>", "\n")))
            for text in re.findall(r"<(?:h2|p)\b[^>]*>(.*?)</(?:h2|p)>", panel, re.S)]


BAR_SAYS = re.compile(r"(?P<label>.+): (?P<gave>\d+) of (?P<with_result>\d+) replicates? gave (?P<number>\d+) "
                      r"(?P<counted>[a-z]+)")


def view_bars(drawing):
    """The bars of a drawn Rarefaction view, from the top panel down and from the left. For each: what it
    says of itself when it is hovered, that taken apart (its gene number's label, how many replicates gave
    its number, the number, and what is counted), and where it stands in the drawing: the middle of the bar,
    its foot and its height, in pixels, and the color of its edge (None: it has none)."""
    bars = []
    for rect in ET.fromstring(drawing).iter("rect"):
        if rect.find("title") is not None:
            says = rect.find("title").text
            x, y, width, height = (float(rect.get(side)) for side in ("x", "y", "width", "height"))
            said = BAR_SAYS.fullmatch(says)
            bars.append({"says": says, "label": said["label"], "gave": int(said["gave"]), "number": int(said["number"]),
                         "counted": said["counted"], "middle": round(x + width / 2, 6), "foot": round(y + height, 6),
                         "height": height, "edge": rect.get("stroke")})
    return bars


def names_under_the_bars(drawing):
    """The numbers written under the bars of a drawn Rarefaction view of one method, from the left."""
    under = [(float(element.get("x")), int(text)) for text, element in texts_of(drawing)
             if text.isdigit() and element.get("text-anchor") == "middle"]
    return [number for _, number in sorted(under)]


def cell_notes(drawing):
    """What the support cells of a drawn tree say when they are hovered, in the order they are drawn."""
    notes = [rect.find("title").text for rect in ET.fromstring(drawing).iter("rect") if rect.find("title") is not None]
    return [note for note in notes if ": recovered in " in note]


def column_names(drawing):
    """The names over the support columns of a drawn tree, from the left: what is written in the line right
    under the two lines of their header."""
    texts = texts_of(drawing)
    (header,) = [element for text, element in texts if text == "subsets (genes per subset)"]
    line = float(header.get("y")) + 14
    names = [(float(element.get("x")), text) for text, element in texts
             if element.get("class") == "axis" and abs(float(element.get("y")) - line) < 1e-6]
    return [name for _, name in sorted(names)]


def texts_of(drawing):
    """Every text of a drawing in the order it was written: (text, its element)."""
    return [(" ".join(element.itertext()), element) for element in ET.fromstring(drawing).iter("text")]


class InteractiveTreeDataTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name) / "Listeria_monocytogenes" / "ecosim_output_x"
        self.folder.mkdir(parents=True)

    def row(self, data, eco):
        return next(r for r in data["rows"] if r["eco"] == eco)

    def test_outgroup_branch_is_not_drawn(self):
        write_run(self.folder)
        data = tree_data(self.folder)
        self.assertEqual([t["name"] for t in data["tips"]], ["a", "b", "c", "d", "c2", "e"])
        self.assertEqual(len(data["nodes"]), 11)
        self.assertIn("outgroup branch not drawn", data["subtitle"])
        self.assertEqual(data["nodes"][0]["x"], 0)  # the tree starts at the left edge, not one pruned branch in

    def test_subtitle_names_the_outgroup_only_when_the_run_recorded_it(self):
        write_run(self.folder)
        self.assertNotIn("outgroup outgroup", tree_data(self.folder)["subtitle"])
        (self.folder.parent / "run_parameters.json").write_text('{"outgroup": "Listeria innocua"}')
        self.assertIn("Rooted with outgroup Listeria innocua;", tree_data(self.folder)["subtitle"])

    def test_subtitle_names_the_root_leaf_of_a_result_not_rooted_on_the_downloaded_outgroup(self):
        # The record names the genome the pipeline calls "outgroup". A result rooted on another leaf
        # (--outgroup-id, a type strain) must not carry that name.
        write_run(self.folder)
        (self.folder.parent / "run_parameters.json").write_text('{"outgroup": "Listeria innocua"}')
        xml = self.folder / FULL_CORE_XML
        xml.write_text(xml.read_text().replace('<outgroup value="outgroup"/>', '<outgroup value="c2"/>'))
        self.assertIn("Rooted with outgroup c2;", tree_data(self.folder)["subtitle"])

    def test_overview_row_counts_unique_sequences_and_expanded_genomes(self):
        write_run(self.folder)
        row = self.row(tree_data(self.folder), 1)
        self.assertEqual((row["unique"], row["genomes"]), (2, 4))
        self.assertEqual((row["first"], row["last"]), (0, 1))

    def test_each_clade_collapses_to_one_crown_with_its_tips_hidden(self):
        write_run(self.folder)
        data = tree_data(self.folder)
        crown = next(i for i, n in enumerate(data["nodes"]) if n["r"] == data["rows"].index(self.row(data, 1)))
        below = [n for n in data["nodes"] if n["p"] == crown]
        self.assertEqual(len(below), 2)
        self.assertTrue(all(n["h"] for n in below))
        self.assertFalse(data["nodes"][crown]["h"])

    def test_non_monophyletic_ecotype_gets_a_row_per_clade(self):
        write_run(self.folder)
        rows = [r for r in tree_data(self.folder)["rows"] if r["eco"] == 3]
        self.assertEqual([(r["first"], r["last"]) for r in rows], [(3, 3), (5, 5)])
        self.assertTrue(all(r["split"] for r in rows))
        self.assertFalse(self.row(tree_data(self.folder), 1)["split"])
        # each piece gives its own tips beside the ecotype's total, so the pieces add up to the ecotype
        self.assertEqual([(r["part_unique"], r["unique"]) for r in rows], [(1, 2), (1, 2)])
        self.assertIn("${r.part_genomes} of ${r.genomes} genome", write_interactive_tree(self.folder).read_text())

    def test_rarefaction_recovery_follows_gene_count_order(self):
        write_run(self.folder)
        data = tree_data(self.folder)
        self.assertEqual(data["gene_counts"], [1, 20])
        self.assertEqual(self.row(data, 2)["support"], [0.5, 1.0])

    def test_the_whole_core_genomes_column_is_the_last_recovery_column_under_the_name_all(self):
        # Step 9 writes it (support_all) where the whole core genome was run more than once: how often its
        # other runs recover each ecotype of the species' result.
        write_run(self.folder, whole_core=True)
        data = tree_data(self.folder)
        self.assertEqual(data["gene_counts"], [1, 20, "all"])
        self.assertEqual(self.row(data, 1)["support"], [0.0, 0.25, 0.75])
        self.assertEqual(self.row(data, 2)["support"], [0.5, 1.0, 1.0])
        # Before the columns of the gene numbers in the table, it is still shown last.
        table = self.folder / "ecotype_support.csv"
        header, *lines = table.read_text().splitlines()
        self.assertEqual(header, "ecotype,size,support_g1,support_g20,support_all,members")
        moved = [",".join((cells[0], cells[1], cells[4], cells[3], cells[2], cells[5]))
                 for cells in (line.split(",") for line in [header, *lines])]
        table.write_text("\n".join(moved) + "\n")
        self.assertEqual(table.read_text().splitlines()[0], "ecotype,size,support_all,support_g20,support_g1,members")
        data = tree_data(self.folder)
        self.assertEqual(data["gene_counts"], [1, 20, "all"])
        self.assertEqual(self.row(data, 1)["support"], [0.0, 0.25, 0.75])

    def test_no_support_table_means_no_recovery_columns(self):
        write_run(self.folder, support=False)
        data = tree_data(self.folder)
        self.assertEqual(data["gene_counts"], [])
        self.assertIsNone(self.row(data, 1)["support"])

    def test_stale_support_rows_with_other_members_are_ignored(self):
        write_run(self.folder)
        (self.folder / "ecotype_support.csv").write_text(
            "ecotype,size,support_g1,support_g20,members\n1,2,0.9,0.9,x;y\n2,1,0.5,1.0,c\n")
        data = tree_data(self.folder)
        self.assertIsNone(self.row(data, 1)["support"])
        self.assertEqual(self.row(data, 2)["support"], [0.5, 1.0])

    def test_no_matching_support_rows_means_no_recovery_columns(self):
        write_run(self.folder)
        (self.folder / "ecotype_support.csv").write_text("ecotype,size,support_g1,members\n1,2,0.9,x;y\n")
        data = tree_data(self.folder)
        self.assertEqual(data["gene_counts"], [])
        self.assertIsNone(self.row(data, 1)["support"])

    def test_support_is_only_used_with_the_full_core_tree(self):
        write_run(self.folder)
        (self.folder / FULL_CORE_XML).rename(self.folder / "core_g20_t1_results.xml")
        data = tree_data(self.folder)
        self.assertEqual(data["gene_counts"], [])
        self.assertIsNone(self.row(data, 1)["support"])

    def test_clade_support_is_only_used_with_the_full_core_tree(self):
        # Step 9 computes it for the full core result only, so beside any other XML it is an earlier run's.
        write_run(self.folder)
        (self.folder / "ecotype_tree_support.csv").write_text("ecotype,size,is_clade,sh_support\n1,2,True,0.268\n")
        data = tree_data(self.folder)
        self.assertEqual(self.row(data, 1)["sh"], "0.268")
        self.assertEqual(data["tips"][0]["support"], "0.268")
        (self.folder / FULL_CORE_XML).rename(self.folder / "core_g20_t1_results.xml")
        data = tree_data(self.folder)
        self.assertEqual(self.row(data, 1)["sh"], "")
        self.assertEqual({tip["support"] for tip in data["tips"]}, {""})

    def test_every_internal_node_carries_the_support_of_its_own_branch(self):
        write_run(self.folder)
        (self.folder / "full_core_tree_support.nwk").write_text(UNROOTED_SUPPORT_TREE + "\n")
        data = tree_data(self.folder)
        self.assertEqual(support_by_tips(data), {
            "a+b+c+c2+d+e": None,  # the root: the branch above it was the outgroup's
            "a+b": 0.95, "c2+e": 0.42,
            "c+c2+d+e": 0.81,      # written in the file on the node above a, b and the outgroup
            "c2+d+e": 0.66,        # written on the node above a, b, c and the outgroup
        })
        self.assertTrue(all(n["s"] is None for n in data["nodes"] if n["t"] >= 0))
        self.assertEqual(data["node_support"], {"weak": 0.7, "strong": 0.9, "builder": "VeryFastTree",
                                                "labelled": 4, "internal": 5})

    def test_the_page_holds_the_values_and_says_what_they_are(self):
        write_run(self.folder)
        (self.folder / "full_core_tree_support.nwk").write_text(UNROOTED_SUPPORT_TREE + "\n")
        (self.folder.parent / "run_parameters.json").write_text(
            '{"software": {"veryfasttree": "VeryFastTree 4.0.5 (OpenMP, SSE4.1)"}}')
        page = write_interactive_tree(self.folder).read_text()
        for value in ("0.95", "0.42", "0.81", "0.66"):
            self.assertIn(f'"s": {value}', page)
        self.assertIn('"builder": "VeryFastTree 4.0.5"', page)
        for text in ('name="node-mode"', "SH-like local support", "not classic bootstrap percentages",
                     "not a bootstrap percentage", "weak (branch dashed)"):
            self.assertIn(text, page)

    def test_no_support_tree_means_no_node_values_and_no_controls(self):
        write_run(self.folder)
        data = tree_data(self.folder)
        self.assertIsNone(data["node_support"])
        self.assertEqual({n["s"] for n in data["nodes"]}, {None})

    def test_a_replicate_s_own_tree_takes_no_values_from_another_topology(self):
        # Under --per-replicate-trees a replicate's tree is not the full core tree. Sharing a branch with it
        # is not enough: the value would be that branch's support in another alignment's tree.
        write_run(self.folder)
        (self.folder / FULL_CORE_XML).rename(self.folder / "core_g20_t1_results.xml")
        (self.folder / "full_core_tree_support.nwk").write_text(
            "(d:0.1,(c:0.1,e:0.2)0.420:0.1,(c2:0.3,((a:0.1,b:0.2)0.950:0.1,outgroup:0.6)0.810:0.1)0.660:0.1);\n")
        self.assertIsNone(tree_data(self.folder)["node_support"])
        # The shared full core tree (the default) is the tree every replicate was run on.
        (self.folder / "full_core_tree_support.nwk").write_text(UNROOTED_SUPPORT_TREE + "\n")
        self.assertEqual(tree_data(self.folder)["node_support"]["labelled"], 4)

    @unittest.skipUnless(NODE, "node is not installed")
    def test_without_the_bootstrap_the_dots_show_the_trees_support_and_a_weak_branch_is_dashed(self):
        write_run(self.folder)
        (self.folder / "full_core_tree_support.nwk").write_text(UNROOTED_SUPPORT_TREE + "\n")
        page = write_interactive_tree(self.folder)
        data = data_in(page.read_text())
        drawn = show_page(page, at="#all")["drawn"]
        dots = {int(c.get("data-n")): (c.get("fill"), c.get("stroke"))
                for c in ET.fromstring(drawn).iter("circle") if c.get("data-n")}
        strong, moderate, weak = "#1b7837", "#b35806", "#c51b29"
        expected = {0.95: (strong, "#fff"), 0.81: (moderate, "#fff"), 0.66: ("#fff", weak), 0.42: ("#fff", weak),
                    None: ("#fff0", None)}  # the root has no value: a dot to click, without a color
        for i, node in enumerate(data["nodes"]):
            if node["t"] < 0:
                self.assertEqual(dots[i], expected[node["s"]], node["s"])
        self.assertEqual(drawn.count('stroke-dasharray="3 2"'), 2)  # the branches above the two weak nodes
        self.assertEqual(sorted(text for text, element in texts_of(drawn) if element.get("class") == "sup"),
                         ["0.42", "0.66", "0.81", "0.95"])

    def test_strain_keeps_clones_and_environmental_metadata(self):
        write_run(self.folder)
        tip = tree_data(self.folder)["tips"][0]
        self.assertEqual(tip["ecotype"], 1)
        clone = next(g for g in tip["genomes"] if g["accession"] == "a2")
        self.assertEqual((clone["host"], clone["niche"], clone["country"], clone["year"]),
                         ("cow", "soil", "Peru", "2001"))

    def test_text_in_the_data_cannot_end_or_hide_the_script_block(self):
        # In a script block, "<!--" and then "<script" make a browser ignore the closing tag, which leaves
        # a page without a tree; "</script>" would close it early. So no "<" goes into the page as it is.
        write_run(self.folder)
        (self.folder / "genome_sources.csv").write_text(
            "accession,ecotype,bioproject,bioproject_title,submitter,pmids\n"
            "a,1,PRJNA1,<!--,Lab,\nb,1,PRJNA1,uses <script> tags,</script>,\n")
        page = write_interactive_tree(self.folder).read_text()
        self.assertNotIn("<", re.search(r"const DATA = (.*);\n", page).group(1))
        first, second = (tip["genomes"][0] for tip in tree_data(self.folder)["tips"][:2])
        self.assertEqual(first["bioproject_title"], "<!--")
        self.assertEqual((second["bioproject_title"], second["submitter"]), ("uses <script> tags", "</script>"))

    def test_title_names_species_genomes_and_ecotypes(self):
        write_run(self.folder)
        title = tree_data(self.folder)["title"]
        self.assertEqual(title, "Listeria monocytogenes · 8 genomes · 4 ecotypes (full core genome)")

    def test_the_title_names_a_single_ecotype_in_the_singular(self):
        write_run(self.folder)
        (self.folder / FULL_CORE_XML).write_text(
            '<root><phylogeny><outgroup value="outgroup"/><tree value="(outgroup:0.5,(a:0.1,b:0.2):0.1);"/></phylogeny>'
            '<demarcation><ecotypes><ecotype number="1"><member name="a"/><member name="b"/></ecotype></ecotypes>'
            "</demarcation></root>")
        page = write_interactive_tree(self.folder).read_text()
        self.assertEqual(data_in(page)["title"], "Listeria monocytogenes · 4 genomes · 1 ecotype (full core genome)")
        self.assertIn("<title>Listeria monocytogenes · 4 genomes · 1 ecotype (full core genome)</title>", page)


# Step 9's ecotype bootstrap for TREE (100 runs of 500 genes) and step 5's tree with its support values.
BOOTSTRAP = ("members,size,runs_as_ecotype,runs,share,gene_count,in_result\n"
             "a;b,2,90,100,0.9000,500,True\nc,1,100,100,1.0000,500,True\nd;e,2,0,100,0.0000,500,True\n"
             "c2,1,40,100,0.4000,500,True\nc2;e,2,60,100,0.6000,500,False\nc;c2;d;e,4,30,100,0.3000,500,False\n")
SUPPORT_TREE = "(outgroup:0.5,((a:0.1,b:0.2)0.95:0.1,(c:0.3,(d:0.1,(c2:0.1,e:0.2)0.40:0.1)0.70:0.1)0.88:0.1)0.99:0.1);"


def node_members(data):
    """The strains below each node of the page's tree, in the order of its nodes."""
    below = [set() for _ in data["nodes"]]
    for i in range(len(data["nodes"]) - 1, -1, -1):
        node = data["nodes"][i]
        if node["t"] >= 0:
            below[i].add(data["tips"][node["t"]]["name"])
        if node["p"] >= 0:
            below[node["p"]] |= below[i]
    return [frozenset(names) for names in below]


class EcotypeBootstrapTest(unittest.TestCase):
    """The ecotype bootstrap on the page: a value and the tree's support for every node, and one column."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name) / "Listeria_monocytogenes" / "ecosim_output_x"
        self.folder.mkdir(parents=True)
        write_run(self.folder)
        (self.folder / "ecotype_bootstrap.csv").write_text(BOOTSTRAP)
        (self.folder / "full_core_tree_support.nwk").write_text(SUPPORT_TREE)

    def node(self, data, *names):
        return data["nodes"][node_members(data).index(frozenset(names))]

    def test_every_node_has_its_bootstrap_value_and_the_trees_support(self):
        data = tree_data(self.folder)
        self.assertEqual(data["bootstrap"], {"genes": 500, "runs": 100})
        values = {names: (node["b"], node["s"], node["e"]) for names, node in zip(node_members(data), data["nodes"])}
        self.assertEqual(values[frozenset("ab")], (90, 0.95, 1))
        self.assertEqual(values[frozenset(["c2", "e"])], (60, 0.4, None))  # found in runs, not the result's
        self.assertEqual(values[frozenset(["c", "d", "c2", "e"])], (30, 0.88, None))
        self.assertEqual(values[frozenset(["d", "c2", "e"])], (0, 0.7, None))  # never one ecotype
        self.assertEqual(values[frozenset(["c"])], (100, None, 2))  # a strain has no branch of its own to support
        self.assertEqual(values[frozenset(["a", "b", "c", "d", "c2", "e"])], (0, 0.99, None))
        # Genomes below a node count the clones collapsed into its strains (a stands for three).
        self.assertEqual((self.node(data, "a", "b")["g"], self.node(data, "a", "b")["u"]), (4, 2))

    def test_the_ecotypes_have_one_column_their_bootstrap(self):
        data = tree_data(self.folder)
        self.assertEqual(data["gene_counts"], ["bootstrap"])
        self.assertEqual({row["eco"]: row["support"] for row in data["rows"]},
                         {1: [0.9], 2: [1.0], 3: [0.0], 4: [0.4]})

    def test_without_the_table_the_page_is_as_it_was(self):
        (self.folder / "ecotype_bootstrap.csv").unlink()
        data = tree_data(self.folder)
        self.assertIsNone(data["bootstrap"])
        self.assertEqual(data["gene_counts"], [1, 20])  # a column per gene number, from ecotype_support.csv
        self.assertEqual({node["b"] for node in data["nodes"]}, {None})
        self.assertEqual(self.node(data, "a", "b")["s"], 0.95)  # the tree's support is shown all the same

    @unittest.skipUnless(NODE, "node is not installed")
    def test_the_dots_on_the_tree_are_red_from_half_the_runs_and_green_below(self):
        page = write_interactive_tree(self.folder)
        data = data_in(page.read_text())
        for at in ("", "#all"):
            with self.subTest(at=at or "overview"):
                dots = {int(c.get("data-n")): c.get("fill")
                        for c in ET.fromstring(show_page(page, at=at)["drawn"]).iter("circle") if c.get("data-n")}
                index = {names: i for i, names in enumerate(node_members(data))}
                self.assertEqual(dots[index[frozenset("ab")]], "#c0504d")  # 90 of 100
                self.assertEqual(dots[index[frozenset(["c", "d", "c2", "e"])]], "#5b9b5f")  # 30 of 100
                self.assertEqual(dots[index[frozenset(["d", "c2", "e"])]], "#fff0")  # never: no colour, clickable
        drawn = show_page(page, at="")["drawn"]
        self.assertIn("Ecotype bootstrap (100 runs of 500 genes):", [text for text, _ in texts_of(drawn)])

    @unittest.skipUnless(NODE, "node is not installed")
    def test_a_click_on_a_node_shows_its_bootstrap_and_its_support(self):
        page = write_interactive_tree(self.folder)
        data = data_in(page.read_text())
        i = node_members(data).index(frozenset(["c2", "e"]))
        runner = PAGE_RUNNER.replace("new Function(script)();", f"new Function(script + ';showNode({i})')();")
        done = subprocess.run([NODE, "-", str(page), "", "1100", "700"], input=runner, capture_output=True,
                              encoding="utf-8", timeout=120)
        self.assertEqual(done.returncode, 0, done.stderr)
        said = paragraphs(json.loads(done.stdout)["panel"])
        self.assertEqual(said[:4], ["Node of the tree", "2 genomes · not an ecotype of the species' result",
                                    "Ecotype bootstrap: one ecotype in 60 of the 100 runs of 500 genes (60%).",
                                    "Support of this clade in the tree (SH-like, step 5): 0.4."])


class RarefactionViewTest(unittest.TestCase):
    """The page's Rarefaction view: the counts in its data, the link to it and its route. The script is not
    run here (RarefactionViewShownTest runs it, where Node is installed), so its text is read where the data
    cannot show a thing."""

    # One gene with a replicate that gave no result, three genes where none did, and MED's one answer for
    # the whole core genome.
    ROWS = (replicates("1", [9, 7, None, 9]) + replicates("3", [None, None]) + replicates(ALL_GENES, [4, 5, 4])
            + replicates("1", [30, 40], method="med") + replicates(ALL_GENES, [12], method="med"))

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name) / "Listeria_monocytogenes" / "ecosim_output_x"
        self.folder.mkdir(parents=True)
        write_run(self.folder)

    def page(self, rows=None):
        """The folder's page, with the counts table of these rows beside the result (None: without a table)."""
        if rows is not None:
            write_table(self.folder, rows)
        return write_interactive_tree(self.folder).read_text()

    def test_the_data_holds_the_rarefaction_counts_and_the_number_of_ecotypes(self):
        data = data_in(self.page(self.ROWS))
        # What the figure is drawn from, as JSON writes it: a number of ecotypes becomes a key's text.
        self.assertEqual(data["rarefaction"], json.loads(json.dumps(load_rarefaction_counts(str(self.folder)))))
        ecosim, med = data["rarefaction"]
        self.assertEqual((ecosim["method"], ecosim["name"], ecosim["fit"]), ("ecosim", "Ecotype Simulation", "each"))
        self.assertEqual([(level["label"], level["counts"], level["mode"], level["replicates"], level["without_result"])
                          for level in ecosim["levels"]],
                         [("1 gene", {"7": 1, "9": 2}, 9, 3, 1), ("3 genes", {}, None, 0, 2),
                          ("Whole core genome (500 genes)", {"4": 2, "5": 1}, 4, 3, 0)])
        self.assertEqual((med["method"], med["name"], med["fit"]), ("med", "Minimum Entropy Decomposition", ""))
        self.assertEqual([(level["label"], level["counts"]) for level in med["levels"]],
                         [("1 gene", {"30": 1, "40": 1}), ("Whole core genome (500 genes)", {"12": 1})])
        self.assertEqual(data["n_ecotypes"], 4)  # of the result the tree shows

    def test_the_ecotypes_shown_are_as_many_as_most_replicates_of_the_largest_gene_number_gave(self):
        # The page says so of the result it shows. Here on what step 8 itself leaves, with EcoSim stood in for:
        # the first run of the whole core genome gives three ecotypes, the other two give two.
        folder = self.folder.parent / "ecosim_output_y"
        folder.mkdir()
        names, tree = folder.parent / "genome_names.fasta", folder.parent / "rooted.nwk"
        names.write_text(">outgroup\nA\n>a\nA\n>b\nA\n>c\nA\n>d\nA\n")
        tree.write_text("(outgroup:1,(a:0.1,(b:0.1,(c:0.1,d:0.1):0.1):0.1):0.1);")
        manifest = write_manifest(folder / "rarefaction_genes.csv", {1: [10, 12, 14]}, (9, 999))
        whole = iter([[["a"], ["b"], ["c", "d"]], [["a"], ["b", "c", "d"]], [["a"], ["b", "c", "d"]]])
        with fake_ecosim(lambda length, genomes: [[name] for name in genomes] if length < 100 else next(whole)):
            run_rarefaction(names, tree, manifest, folder, folder.parent / "ecosim_runs", "ecosim.jar", "ecosim_dir",
                            replicates=3, say=lambda line: None)
        write_counts_table(folder / COUNTS_TABLE, read_store(folder / STORE))  # as step 9 makes the table
        data = data_in(write_interactive_tree(folder).read_text())
        (ecosim,) = data["rarefaction"]
        self.assertEqual([(level["label"], level["counts"], level["mode"]) for level in ecosim["levels"]],
                         [("1 gene", {"4": 3}, 4), ("Whole core genome (9 genes)", {"2": 2, "3": 1}, 2)])
        self.assertEqual(data["n_ecotypes"], ecosim["levels"][-1]["mode"])
        self.assertEqual(ecosim["fit"], "each")

    def test_a_mode_is_one_of_the_numbers_counted_and_none_where_nothing_was(self):
        # The script looks the mode up among the counts' keys, and leaves out a gene number whose mode is null.
        levels = [level for method in data_in(self.page(self.ROWS))["rarefaction"] for level in method["levels"]]
        self.assertEqual([level["mode"] for level in levels], [9, None, 4, 30, 12])
        for level in levels:
            if level["mode"] is None:
                self.assertEqual(level["counts"], {})
            else:
                self.assertEqual(level["counts"][str(level["mode"])], max(level["counts"].values()))

    def test_a_folder_without_the_counts_table_gives_a_page_without_rarefaction_data(self):
        data = data_in(self.page())
        self.assertEqual(data["rarefaction"], [])
        self.assertEqual(data["n_ecotypes"], 4)
        self.assertEqual(data_in(self.page(rows=[]))["rarefaction"], [])  # nor does a table with only its header

    def test_the_rarefaction_link_leads_to_a_view_the_script_draws(self):
        page = self.page(self.ROWS)
        nav = re.search(r"<nav>(.*?)</nav>", page, re.S).group(1)
        link = re.search(r'<a id="to-rarefaction" href="#([^"]*)">([^<]*)</a>', nav)
        self.assertEqual(link.groups(), ("rarefaction", "Rarefaction"))
        script = script_of(page)
        self.assertIn("const RARE = DATA.rarefaction", script)
        self.assertIn('hash === "rarefaction"', script)  # the route of that link
        self.assertIn('view === "rarefaction" ? rarefaction()', script)  # and what is drawn on it
        self.assertIn("function rarefaction()", script)

    def test_the_script_hides_the_link_and_does_not_take_the_route_without_data(self):
        script = script_of(self.page())
        self.assertIn('document.getElementById("to-rarefaction").hidden = !RARE.length;', script)
        # A page opened at #rarefaction then shows the ecotypes, as at any hash it does not know.
        self.assertIn('hash === "rarefaction" && RARE.length ? "rarefaction" : "overview"', script)

    def test_the_style_sheet_does_not_show_a_link_that_the_script_hides(self):
        # The hidden attribute is no more than the browser's own "display: none", and any display the page's
        # style sheet gives the element wins over it. A rule that sets one for the links of the nav therefore
        # needs another for the hidden ones, or the link stays on a page that has no Rarefaction view.
        page = self.page()
        self.assertIn('getElementById("to-rarefaction").hidden', script_of(page))
        style = re.search(r"<style>(.*?)</style>", page, re.S).group(1)
        rules = [(selector.strip(), body) for selector, body in re.findall(r"([^{}]+)\{([^{}]*)\}", style)]
        shown = [selector for selector, body in rules
                 if any(re.search(r"(^|[\s>+~])a$", part.strip()) for part in selector.split(","))
                 and re.search(r"(^|;)\s*display\s*:", body)]
        kept_hidden = [selector for selector, body in rules
                       if "[hidden]" in selector and re.search(r"(^|;)\s*display\s*:\s*none", body)]
        self.assertTrue(kept_hidden or not shown,
                        f"{shown} set(s) a display for the link, and no rule keeps a hidden one from being shown")

    def test_text_of_the_counts_table_cannot_end_or_hide_the_script_block(self):
        # The table's method and fit columns go into the data as they are (see the test of the same rule above).
        page = self.page(replicates("1", [3, 3], method="</script><!--") + replicates("1", [2], fit="<script>"))
        self.assertNotIn("<", re.search(r"const DATA = (.*);\n", page).group(1))
        ecosim, other = data_in(page)["rarefaction"]
        self.assertEqual(ecosim["fit"], "<script>")
        self.assertEqual((other["method"], other["name"]), ("</script><!--", "</script><!--"))

    def test_names_from_the_counts_table_are_escaped_where_the_script_writes_them_into_the_page(self):
        view = rarefaction_script(self.page(self.ROWS))
        written = re.findall(r"\$\{([^{}]*\.(?:name|label)\b[^{}]*)\}", view)
        self.assertGreaterEqual(len(written), 4)  # a method's name and a gene number's label, drawn and listed
        for expression in written:
            self.assertRegex(expression, r"^esc\(")

    def test_the_script_reads_only_what_the_data_holds(self):
        # A key renamed on one side only would be drawn as "undefined", and no error would say so.
        page = self.page(self.ROWS)
        data, script, view = data_in(page), script_of(page), rarefaction_script(page)
        method = data["rarefaction"][0]
        for name, read, held in (("DATA", script, data), ("m", view, method), ("ecosim", view, method),
                                 ("l", view, method["levels"][0])):
            fields = set(re.findall(rf"\b{name}\.(\w+)", read))
            self.assertTrue(fields, name)
            self.assertLessEqual(fields, set(held), name)

    def test_every_way_the_replicates_can_have_been_run_is_explained(self):
        # The table's fit column, by which the page says how Ecotype Simulation's replicates were run.
        script = script_of(self.page(self.ROWS))
        explained = re.search(r"const HOW_RUN = \{(.*?)\n\};", script, re.S).group(1)
        self.assertEqual(set(re.findall(r"^\s*(\w+): \"", explained, re.M)), {*FIT_MODES, OWN_TREE})
        for fit in (*FIT_MODES, OWN_TREE):
            self.assertEqual(data_in(self.page(replicates(ALL_GENES, [4], fit=fit)))["rarefaction"][0]["fit"], fit)
        # With a tree per replicate the result shown is the full core genome's own run, not a replicate picked
        # among those of the largest gene number: the page says that only where the table marks a chosen one.
        self.assertIn("if (m.chosen)", script)
        chosen = [dict(r, chosen=r["trial"] == 2) for r in replicates(ALL_GENES, [4, 4])]
        self.assertTrue(data_in(self.page(chosen))["rarefaction"][0]["chosen"])
        self.assertFalse(data_in(self.page(replicates(ALL_GENES, [4], fit=OWN_TREE)))["rarefaction"][0]["chosen"])

    def test_a_counts_table_that_cannot_be_read_is_warned_of_and_the_page_is_written_without_the_view(self):
        def another_table(table):
            table.write_text("gene_count,replicates,modal_ecotypes,modal_replicates\n500,3,5,2\n")

        def cut_off(table):
            whole = table.read_bytes()
            table.write_bytes(whole[:whole.rindex(b"full_core_genome_t3") + len(b"full_core")])  # in an EcoSim line

        def a_folder(table):  # it cannot be opened at all
            table.unlink()
            table.mkdir()

        table = self.folder / COUNTS_TABLE
        for spoil in (another_table, cut_off, a_folder):
            with self.subTest(spoil.__name__):
                write_table(self.folder, self.ROWS)
                spoil(table)
                said = io.StringIO()
                with contextlib.redirect_stdout(said):
                    page = write_interactive_tree(self.folder)
                (line,) = said.getvalue().splitlines()
                self.assertTrue(line.startswith("Warning: "), line)
                self.assertTrue(line.endswith(". The page is written without its Rarefaction view."), line)
                self.assertIn(COUNTS_TABLE, line)
                # The tree and its ecotypes are on the page as ever, and nothing for the Rarefaction view.
                data = data_in(page.read_text())
                self.assertEqual(data["rarefaction"], [])
                self.assertEqual(([tip["name"] for tip in data["tips"]], data["n_ecotypes"]),
                                 (["a", "b", "c", "d", "c2", "e"], 4))
                if table.is_dir():
                    table.rmdir()

    def test_the_script_holds_what_the_panel_beside_the_view_says(self):
        # RarefactionViewShownTest runs the script and reads the panel; where Node is not installed, this at
        # least tells that the sentences are still there. A sentence is put together from pieces: `...` + `...`.
        script = re.sub(r"` \+\s*`", "", rarefaction_script(self.page(self.ROWS)))
        for said in ("Each panel is one number of core genes", ", the whole core genome last",
                     "A replicate of a gene number is that many core genes, drawn at random without replacement.",
                     "The runs of the whole core genome all have the same input, so their spread is Ecotype "
                     "Simulation's own (it draws random numbers).",
                     "(of clusters, for a method that finds clusters)", "no result from ", " replicate run",
                     "most often ", " (one run)", " without a result",
                     "The demarcation under Ecotypes and All strains (",
                     ") is that of one replicate, picked at random ",
                     "nothing in these numbers comes from Ecotype Simulation.",
                     "It has no random element, so the whole core genome is one run.",
                     "its number can keep rising with the gene number"):
            self.assertIn(said, script)
        # What a replicate is for Ecotype Simulation on one tree, and what one fit for all of them means: these
        # are pieces in double quotes, "..." + "...".
        script = re.sub(r'" \+\s*"', "", script)
        for said in ("Ecotype Simulation reads the tree and never the sequences, so on the one tree a gene subset "
                     "changes only the alignment length it is told.",
                     "The fit's tolerance is kept, so at gene numbers too short for the model to match the tree at "
                     "that tolerance the demarcation splits the clades by size alone, and the replicates of such a "
                     "gene number all give about the same number, set by the one fit."):
            self.assertIn(said, script)


@unittest.skipUnless(NODE, "node is not on PATH, and the page's script is run with it")
class RarefactionViewShownTest(unittest.TestCase):
    """What the page shows in its Rarefaction view. The page's own script is run for it, under Node and with
    a stand-in for the browser's document (PAGE_RUNNER)."""

    WHOLE = "Whole core genome (500 genes)"
    # Ecotype Simulation: with one gene a replicate without a result, with three genes none with one, and of
    # the whole core genome a replicate that gave a single ecotype. Nine ecotypes were found with one gene
    # and with all. MED has one answer for the whole core genome.
    ROWS = (replicates("1", [9, 7, None, 9, 12, 9]) + replicates("3", [None, None])
            + replicates(ALL_GENES, [4, 9, 4, 1])
            + replicates("1", [30, 40], method="med") + replicates(ALL_GENES, [12], method="med"))
    # How the paragraph begins that says whose demarcation the page shows.
    PICKED = "The demarcation under Ecotypes and All strains ({shown}) is that of one replicate, picked at random "

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name) / "Listeria_monocytogenes" / "ecosim_output_x"
        self.folder.mkdir(parents=True)
        write_run(self.folder)

    def shown(self, rows=None, at="#rarefaction"):
        """What the folder's page shows, opened at this address, with the counts table of these rows beside
        the result (None: with the folder as it is)."""
        if rows is not None:
            write_table(self.folder, rows)
        return show_page(write_interactive_tree(self.folder), at)

    def panel_of(self, rows):
        """The panel beside the Rarefaction view of these rows (see paragraphs), and of its paragraphs those
        that say whose demarcation the page shows."""
        said = paragraphs(self.shown(rows)["panel"])
        self.assertEqual(said[0], "Rarefaction")
        return said, [paragraph for paragraph in said if "The demarcation under" in paragraph]

    def test_each_gene_number_with_a_result_is_a_panel_of_bars_as_tall_as_the_replicates_that_gave_each_number(self):
        shown = self.shown(self.ROWS)
        bars, texts = view_bars(shown["drawn"]), texts_of(shown["drawn"])
        self.assertCountEqual([bar["says"] for bar in bars], [
            "1 gene: 1 of 5 replicates gave 7 ecotypes", "1 gene: 3 of 5 replicates gave 9 ecotypes",
            "1 gene: 1 of 5 replicates gave 12 ecotypes", f"{self.WHOLE}: 1 of 4 replicates gave 1 ecotype",
            f"{self.WHOLE}: 2 of 4 replicates gave 4 ecotypes", f"{self.WHOLE}: 1 of 4 replicates gave 9 ecotypes",
            "1 gene: 1 of 2 replicates gave 30 clusters", "1 gene: 1 of 2 replicates gave 40 clusters",
            f"{self.WHOLE}: 1 of 1 replicate gave 12 clusters"])
        # A method after the other, each under its name, and three genes, which gave no result, without a panel.
        ecosim, med = "Ecotype Simulation", "Minimum Entropy Decomposition"
        self.assertEqual([text for text, _ in texts if text in (ecosim, med, "1 gene", "3 genes", self.WHOLE)],
                         [ecosim, "1 gene", self.WHOLE, med, "1 gene", self.WHOLE])
        numbers = [(round(float(element.get("x")), 6), float(element.get("y")), text) for text, element in texts
                   if text.isdigit() and element.get("text-anchor") == "middle"]
        for counted, below in (("ecotype", "Number of ecotypes"), ("cluster", "Number of clusters")):
            with self.subTest(counted=counted):
                of_method = [bar for bar in bars if bar["counted"].startswith(counted)]
                # A replicate is as tall in every panel of the method,
                self.assertEqual(len({round(bar["height"] / bar["gave"], 6) for bar in of_method}), 1)
                # and a number of ecotypes has its place in all of them: the larger the number, the further right.
                place = {bar["number"]: bar["middle"] for bar in of_method}
                self.assertEqual([bar["middle"] for bar in of_method], [place[bar["number"]] for bar in of_method])
                self.assertEqual(sorted(place.values()), [place[number] for number in sorted(place)])
                self.assertEqual(len(set(place.values())), len(place))
                # The bars of a panel stand on one line, and the panel of the fewest genes is on top.
                feet = {label: {bar["foot"] for bar in of_method if bar["label"] == label}
                        for label in ("1 gene", self.WHOLE)}
                self.assertEqual([len(lines) for lines in feet.values()], [1, 1])
                self.assertLess(max(feet["1 gene"]), min(feet[self.WHOLE]))
                # Under the last panel each number is written below its bars, and under them what is counted.
                row = min(y for _, y, _ in numbers if y > max(feet[self.WHOLE]))
                self.assertEqual(sorted((x, text) for x, y, text in numbers if y == row),
                                 sorted((middle, str(number)) for number, middle in place.items()))
                self.assertIn(below, [text for text, _ in texts])
        for said in (shown["drawn"], shown["panel"]):
            self.assertNotRegex(said, "undefined|NaN")

    def test_the_height_label_says_out_of_how_many_runs_when_every_gene_number_has_as_many(self):
        # A replicate that gave no result is one of the runs all the same.
        rows = replicates("1", [9, None, 9, 7]) + replicates(ALL_GENES, [5] * 4)
        self.assertIn("Number of replicate runs (out of 4)", [text for text, _ in texts_of(self.shown(rows)["drawn"])])
        # No number where the gene numbers differ in their runs, as with MED's one answer for the whole core genome.
        drawn = [text for text, _ in texts_of(self.shown(self.ROWS)["drawn"])]
        self.assertEqual([text for text in drawn if text.startswith("Number of replicate")],
                         ["Number of replicate runs", "Number of replicate runs"])

    def test_the_panel_names_the_most_frequent_number_of_each_gene_number(self):
        said = paragraphs(self.shown(self.ROWS)["panel"])
        self.assertEqual(said[0], "Rarefaction")
        self.assertEqual(said[said.index("Ecotype Simulation") + 1].split("\n"),
                         ["1 gene: most often 9 (3 of 5), 1 without a result",
                          "3 genes: no result from 2 replicate runs",
                          f"{self.WHOLE}: most often 4 (2 of 4)"])
        # Of numbers that are as frequent the smaller one, as step 8 takes it: 30 and 40 clusters with one gene.
        # MED's one answer for the whole core genome is no most frequent number: it is the number of one run.
        self.assertEqual(said[said.index("Minimum Entropy Decomposition") + 1].split("\n"),
                         ["1 gene: most often 30 (1 of 2)", f"{self.WHOLE}: 12 (one run)"])

    def test_a_gene_number_with_a_single_run_is_listed_with_the_number_of_that_run(self):
        # The full core genome of a run with a tree per replicate, and any gene number of which exactly one
        # run gave a result: beside it the runs that gave none are still counted.
        rows = (replicates("1", [3, 2, 3], fit=OWN_TREE) + replicates("3", [None, 7, None], fit=OWN_TREE)
                + replicates("20", [5, 5], fit=OWN_TREE) + replicates(ALL_GENES, [16], fit=OWN_TREE, gene_count=880))
        said = paragraphs(self.shown(rows)["panel"])
        self.assertEqual(said[said.index("Ecotype Simulation") + 1].split("\n"),
                         ["1 gene: most often 3 (2 of 3)", "3 genes: 7 (one run), 2 without a result",
                          "20 genes: most often 5 (2 of 2)", "Whole core genome (880 genes): 16 (one run)"])
        self.assertNotIn("(1 of 1)", " ".join(said))

    def test_a_gene_number_without_a_result_is_listed_with_its_replicate_runs_and_has_no_panel(self):
        rows = replicates("1", [None]) + replicates("3", [None, None, None]) + replicates(ALL_GENES, [5, 5])
        shown = self.shown(rows)
        said = paragraphs(shown["panel"])
        self.assertEqual(said[said.index("Ecotype Simulation") + 1].split("\n"),
                         ["1 gene: no result from 1 replicate run", "3 genes: no result from 3 replicate runs",
                          f"{self.WHOLE}: most often 5 (2 of 2)"])
        self.assertEqual({bar["label"] for bar in view_bars(shown["drawn"])}, {self.WHOLE})
        drawn = [text for text, _ in texts_of(shown["drawn"])]
        self.assertIn(self.WHOLE, drawn)
        self.assertFalse({"1 gene", "3 genes"} & set(drawn))

    def test_the_panel_says_that_a_method_other_than_ecotype_simulation_counts_clusters(self):
        note = " (of clusters, for a method that finds clusters)"
        self.assertIn(f"the number of replicate runs that gave that number of ecotypes{note}. ",
                      paragraphs(self.shown(self.ROWS)["panel"])[1])
        # Not where Ecotype Simulation alone was rarefied.
        alone = paragraphs(self.shown(replicates("1", [9, 9]) + replicates(ALL_GENES, [5, 5]))["panel"])[1]
        self.assertIn("the number of replicate runs that gave that number of ecotypes. ", alone)
        self.assertNotIn("clusters", alone)

    PANELS = "Each panel is one number of core genes"
    BARS = "A bar is as tall as the number of replicate runs that gave that number of ecotypes"
    DRAWN = "A replicate of a gene number is that many core genes, drawn at random without replacement."
    SAME_INPUT = ("The runs of the whole core genome all have the same input, so their spread is Ecotype Simulation's "
                  "own (it draws random numbers).")
    CLUSTERS = " (of clusters, for a method that finds clusters)"

    def test_the_opening_paragraph_is_said_of_the_run_that_is_shown(self):
        med = replicates("1", [30, 40], method="med") + replicates(ALL_GENES, [12], method="med")
        for what, rows, said in (
                # Gene numbers that were drawn, and several runs of the whole core genome: a default run.
                ("a default run", replicates("1", [9, 9]) + replicates(ALL_GENES, [5, 4, 5]),
                 f"{self.PANELS}, the whole core genome last. {self.BARS}. {self.DRAWN} {self.SAME_INPUT}"),
                ("with another method", self.ROWS,
                 f"{self.PANELS}, the whole core genome last. {self.BARS}{self.CLUSTERS}. {self.DRAWN} "
                 f"{self.SAME_INPUT}"),
                # --no-full-core: no panel is the whole core genome's.
                ("without the whole core genome", replicates("1", [9, 9]) + replicates("7", [5, 4]),
                 f"{self.PANELS}. {self.BARS}. {self.DRAWN}"),
                # A tree per replicate: the whole core genome is one run, so there is no spread to explain.
                ("a tree per replicate",
                 replicates("1", [3, 2], fit=OWN_TREE) + replicates(ALL_GENES, [2], fit=OWN_TREE),
                 f"{self.PANELS}, the whole core genome last. {self.BARS}. {self.DRAWN}"),
                # No gene number was drawn: every run is one of the whole core genome, and none a draw of genes.
                ("the whole core genome alone", replicates(ALL_GENES, [5, 5]),
                 f"{self.PANELS}, the whole core genome last. {self.BARS}. {self.SAME_INPUT}"),
                # Several runs of the whole core genome are Ecotype Simulation's: another method has one.
                ("clusters only", med, f"{self.PANELS}, the whole core genome last. {self.BARS}{self.CLUSTERS}. "
                                       f"{self.DRAWN}"),
                # The whole core genome was run and gave no result: it has no panel to be the last.
                ("the whole core genome without a result",
                 replicates("1", [9, 9]) + replicates(ALL_GENES, [None, None]),
                 f"{self.PANELS}. {self.BARS}. {self.DRAWN} {self.SAME_INPUT}")):
            with self.subTest(what):
                self.assertEqual(paragraphs(self.shown(rows)["panel"])[1], said)

    def test_a_bar_of_one_run_among_a_hundred_is_drawn_tall_enough_to_be_seen(self):
        # A default run has 100 replicates: a bar of one of them would be under a pixel tall, and an edge in
        # another color would cover it.
        rows = replicates("1", [16] * 97 + [15, 17, 17]) + replicates(ALL_GENES, [16] * 100)
        bars = view_bars(self.shown(rows)["drawn"])
        heights = {(bar["label"], bar["number"]): bar["height"] for bar in bars}
        self.assertEqual(sorted(heights), [("1 gene", 15), ("1 gene", 16), ("1 gene", 17), (self.WHOLE, 16)])
        of_a_run = heights[(self.WHOLE, 16)] / 100
        self.assertLess(of_a_run, 1)
        self.assertGreaterEqual(heights[("1 gene", 15)], 2)  # one run
        self.assertGreaterEqual(heights[("1 gene", 17)], 2)  # two runs
        self.assertAlmostEqual(heights[("1 gene", 16)], 97 * of_a_run)  # the others are as tall as their runs
        self.assertLess(heights[("1 gene", 15)], 0.05 * heights[("1 gene", 16)])  # and it is still a short bar
        for bar in bars:
            self.assertEqual(bar["edge"], None, bar["says"])
        # It still says what it stands for.
        self.assertIn("1 gene: 1 of 100 replicates gave 15 ecotypes", [bar["says"] for bar in bars])

    def test_where_not_every_bar_is_named_the_most_frequent_number_of_each_panel_is(self):
        # 100 numbers of ecotypes: every third has room for its name. With one gene the most frequent number
        # stands at place 61, with all genes at place 82, and counting off every third bar comes to neither.
        distinct, with_one_gene, with_all = 100, 61, 82
        rows = (replicates("1", [1001 + place for place in range(distinct)] + [1001 + with_one_gene] * 2)
                + replicates(ALL_GENES, [1001 + with_all] * 3))
        named = [number - 1001 for number in names_under_the_bars(self.shown(rows)["drawn"])]
        self.assertLess(len(named), distinct)
        self.assertIn(with_one_gene, named)
        self.assertIn(with_all, named)
        every = min(b - a for a, b in zip(named, named[1:]))
        self.assertGreater(every, 1)
        # Their neighbours give way to them, and no two names stand nearer than the others do: the places are
        # those the figure names (the whole core genome's most frequent number before the other panels').
        self.assertNotIn(with_one_gene - 1, named)
        self.assertNotIn(with_all - 1, named)
        self.assertEqual(named, _bars_to_name(distinct, every, [with_all, with_one_gene]))
        # Where every bar has room, every bar is named.
        few = replicates("1", [5, 6, 7, 7]) + replicates(ALL_GENES, [9, 9])
        self.assertEqual(names_under_the_bars(self.shown(few)["drawn"]), [5, 6, 7, 9])

    def test_of_two_most_frequent_numbers_side_by_side_the_one_of_the_whole_core_genome_is_named(self):
        # Both cannot be named where a name needs the room of three bars: the last panel's stays, as in the figure.
        distinct, with_one_gene, with_all = 100, 61, 62
        rows = (replicates("1", [1001 + place for place in range(distinct)] + [1001 + with_one_gene] * 2)
                + replicates(ALL_GENES, [1001 + with_all] * 3))
        named = [number - 1001 for number in names_under_the_bars(self.shown(rows)["drawn"])]
        self.assertIn(with_all, named)
        self.assertNotIn(with_one_gene, named)
        self.assertEqual(named, _bars_to_name(distinct, 3, [with_all, with_one_gene]))

    def test_the_bars_the_page_names_are_those_the_figure_names(self):
        # The script's placesToName is the figure's _bars_to_name written again. Both are asked for the same
        # bars: with room for every name and for every second, third and seventh, and with most frequent
        # numbers at the ends, side by side, and the same in two panels.
        script = script_of(write_interactive_tree(self.folder).read_text())
        written_again = re.search(r"\nfunction placesToName\(.*?\n}\n", script, re.S).group(0)
        cases = [(count, every, first) for count in (1, 2, 9, 10, 31) for every in (1, 2, 3, 7)
                 for first in ([], [0], [count - 1], [count // 2, min(count // 2 + 1, count - 1)],
                               [count - 1, 0, count // 3, count // 3])]
        asked = (f"console.log(JSON.stringify({json.dumps(cases)}.map("
                 "of => placesToName(...of).sort((a, b) => a - b))));")
        done = subprocess.run([NODE, "-"], input=written_again + asked, capture_output=True, encoding="utf-8",
                              timeout=120)
        self.assertEqual(done.returncode, 0, done.stderr)
        self.assertEqual(json.loads(done.stdout), [_bars_to_name(*case) for case in cases])

    def test_the_panel_says_whose_demarcation_the_page_shows_only_when_a_replicate_was_chosen(self):
        rows = replicates("1", [9, 9]) + replicates(ALL_GENES, [4, 5, 4]) + replicates("1", [30, 40], method="med")
        chosen = [dict(r, chosen=(r["level"], r["trial"]) == (ALL_GENES, 3)) if r["method"] == "ecosim" else r
                  for r in rows]
        (told,) = self.panel_of(chosen)[1]
        self.assertTrue(told.startswith(self.PICKED.format(shown="4 ecotypes")), told)
        # Not for a table that marks none: with a tree per replicate, the result shown is the full core
        # genome's own run, and a table of another method's counts alone has no demarcation of this page's.
        for what, table in (("no replicate marked", rows), ("all marked False", [dict(r, chosen=False) for r in rows]),
                            ("a tree per replicate", replicates(ALL_GENES, [4], fit=OWN_TREE)),
                            ("clusters only", replicates("1", [30, 40], method="med"))):
            with self.subTest(what):
                self.assertEqual(self.panel_of(table)[1], [])

    def test_a_demarcation_of_one_ecotype_is_named_in_the_singular(self):
        (self.folder / FULL_CORE_XML).write_text(
            '<root><phylogeny><outgroup value="outgroup"/><tree value="(outgroup:0.5,(a:0.1,b:0.2):0.1);"/></phylogeny>'
            '<demarcation><ecotypes><ecotype number="1"><member name="a"/><member name="b"/></ecotype></ecotypes>'
            "</demarcation></root>")
        (told,) = self.panel_of([dict(r, chosen=r["trial"] == 1) for r in replicates(ALL_GENES, [1, 1, 2])])[1]
        self.assertTrue(told.startswith(self.PICKED.format(shown="1 ecotype")), told)

    def test_the_panel_says_how_the_replicates_of_ecotype_simulation_were_run(self):
        says = {"each": "fitted anew", "once": "one fit of the model", OWN_TREE: "a tree of its own"}
        self.assertEqual(set(says), {*FIT_MODES, OWN_TREE})
        for fit in says:
            with self.subTest(fit=fit):
                rows = replicates("1", [4, 4], fit=fit) + replicates(ALL_GENES, [4], fit=fit)
                said = " ".join(self.panel_of(rows)[0])
                self.assertEqual([other for other, phrase in says.items() if phrase in said], [fit])

    ON_ONE_TREE = ("Ecotype Simulation reads the tree and never the sequences, so on the one tree a gene subset "
                   "changes only the alignment length it is told.")
    KEPT_TOLERANCE = ("The fit's tolerance is kept, so at gene numbers too short for the model to match the tree at "
                      "that tolerance the demarcation splits the clades by size alone, and the replicates of such a "
                      "gene number all give about the same number, set by the one fit.")

    def test_under_ecotype_simulations_list_the_panel_says_what_a_replicate_is_for_it(self):
        med = replicates("1", [30, 40], method="med")
        for fit, how in (("each", "Every replicate ran on the same tree: the model was fitted anew and the ecotypes "
                                  f"demarcated. {self.ON_ONE_TREE}"),
                         ("once", "Every replicate ran on the same tree and with one fit of the model, made on the "
                                  "largest gene number: only the demarcation was run again, at the length of the gene "
                                  f"subset's alignment. {self.ON_ONE_TREE} {self.KEPT_TOLERANCE}"),
                         # With a tree of its own a replicate's genes make its tree: nothing of one tree is said.
                         (OWN_TREE, "Every replicate ran on a tree of its own, built from its genes.")):
            with self.subTest(fit=fit):
                said, _ = self.panel_of(replicates("1", [4, 4], fit=fit) + replicates(ALL_GENES, [4, 5], fit=fit) + med)
                # Right under its list, before the next method's name.
                self.assertEqual(said[said.index("Ecotype Simulation") + 2], how)
                self.assertGreater(said.index("Minimum Entropy Decomposition"), said.index("Ecotype Simulation") + 2)
                self.assertEqual(" ".join(said).count(self.ON_ONE_TREE), 0 if fit == OWN_TREE else 1)
                self.assertEqual(" ".join(said).count(self.KEPT_TOLERANCE), 1 if fit == "once" else 0)

    def test_the_demarcation_shown_is_explained_with_ecotype_simulation_and_before_the_next_method(self):
        rows = ([dict(r, chosen=r["trial"] == 2) for r in replicates(ALL_GENES, [4, 4, 5])]
                + replicates("1", [30, 40], method="med"))
        said, (told,) = self.panel_of(rows)
        self.assertEqual(said.index(told), said.index("Ecotype Simulation") + 3)  # its list, how it ran, and this
        self.assertLess(said.index(told), said.index("Minimum Entropy Decomposition"))
        self.assertEqual(said[-1], "Hover a bar for its numbers.")

    OWN_ANSWER = ("{name} gives its own answer on the alignment columns of each subset's genes: nothing in these "
                  "numbers comes from Ecotype Simulation.")
    ONE_RUN = "It has no random element, so the whole core genome is one run."
    CAN_RISE = ("More genes give it more variable sites to split on, so its number can keep rising with the gene "
                "number and need not settle as Ecotype Simulation's does.")

    def test_under_the_list_of_another_method_the_panel_says_what_its_numbers_are(self):
        rows = (self.ROWS + replicates("1", [8, 8], method="fastbaps") + replicates("7", [9, 9], method="fastbaps"))
        said = paragraphs(self.shown(rows)["panel"])
        med, fastbaps = "Minimum Entropy Decomposition", "fastbaps"
        self.assertEqual(said[said.index(med) + 2],
                         f"{self.OWN_ANSWER.format(name=med)} {self.ONE_RUN} {self.CAN_RISE}")
        # fastbaps was not run on the whole core genome here: nothing is said of a run it does not have.
        self.assertEqual(said[said.index(fastbaps) + 2], f"{self.OWN_ANSWER.format(name=fastbaps)} {self.CAN_RISE}")
        self.assertEqual(said[-1], "Hover a bar for its numbers.")
        # Ecotype Simulation's own list is followed by how its replicates were run, not by these sentences.
        self.assertEqual(" ".join(said).count("nothing in these numbers comes from Ecotype Simulation"), 2)
        self.assertNotIn("gives its own answer", said[said.index("Ecotype Simulation") + 2])
        # And where Ecotype Simulation alone was rarefied, they are not said at all.
        alone = " ".join(paragraphs(self.shown(replicates("1", [9, 9]) + replicates(ALL_GENES, [5, 5]))["panel"]))
        self.assertNotIn("gives its own answer", alone)
        self.assertNotIn("variable sites", alone)

    def test_without_a_counts_table_the_link_is_hidden_and_its_address_shows_the_ecotypes(self):
        for what, table in (("no table", None), ("a table with only its header", []),
                            ("a table that cannot be read", "gene_count,replicates\n500,3\n")):
            with self.subTest(what):
                if isinstance(table, str):
                    (self.folder / COUNTS_TABLE).write_text(table)
                    table = None
                with contextlib.redirect_stdout(io.StringIO()):  # the warning of a table that cannot be read
                    shown, without_address = self.shown(table), self.shown(at="")
                self.assertIs(shown["link_hidden"], True)
                # The page shows its ecotypes, as when it is opened without an address.
                self.assertEqual(shown, without_address)
                self.assertEqual(shown["current"], ["to-overview"])
                self.assertIn("E1", [text for text, _ in texts_of(shown["drawn"])])
        # With the counts the link is there, on every view, and leads to the Rarefaction view.
        self.assertEqual([self.shown(self.ROWS, at)["link_hidden"] for at in ("", "#all", "#E1")], [False] * 3)
        shown = self.shown(self.ROWS)
        self.assertIs(shown["link_hidden"], False)
        self.assertEqual(shown["current"], ["to-rarefaction"])
        self.assertEqual(paragraphs(shown["panel"])[0], "Rarefaction")

    def test_a_name_from_the_counts_table_is_shown_as_it_is_written_there(self):
        name = 'a<b>&"c</script><!--'
        shown = self.shown(replicates("1", [3, 3], method=name) + replicates(ALL_GENES, [3], method=name))
        self.assertIn(name, [text for text, _ in texts_of(shown["drawn"])])
        self.assertIn(name, paragraphs(shown["panel"]))
        self.assertEqual([bar["says"] for bar in view_bars(shown["drawn"])],
                         ["1 gene: 2 of 2 replicates gave 3 clusters",
                          f"{self.WHOLE}: 1 of 1 replicate gave 3 clusters"])


@unittest.skipUnless(NODE, "node is not on PATH, and the page's script is run with it")
class SupportColumnsShownTest(unittest.TestCase):
    """What the page says of the support columns beside its trees: a column for each gene number and, where
    step 9 wrote it, a last one for the other runs of the whole core genome. The page's own script is run."""

    WHOLE = "the other runs of the whole core genome"

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name) / "Listeria_monocytogenes" / "ecosim_output_x"
        self.folder.mkdir(parents=True)

    def shown(self, at, whole_core):
        write_run(self.folder, whole_core=whole_core)
        return show_page(write_interactive_tree(self.folder), at)

    def test_the_whole_core_genomes_column_stands_last_under_the_name_all(self):
        for at in ("", "#all", "#E1"):
            with self.subTest(view=at or "Ecotypes"):
                self.assertEqual(column_names(self.shown(at, whole_core=True)["drawn"]), ["1", "20", "all"])
                self.assertEqual(column_names(self.shown(at, whole_core=False)["drawn"]), ["1", "20"])

    def test_a_cell_of_that_column_says_that_it_is_of_the_other_runs_of_the_whole_core_genome(self):
        for at in ("", "#all"):
            with self.subTest(view=at or "Ecotypes"):
                notes = cell_notes(self.shown(at, whole_core=True)["drawn"])
                self.assertEqual(notes[:3], ["E1: recovered in 0% of 1-gene subsets",
                                             "E1: recovered in 25% of 20-gene subsets",
                                             f"E1: recovered in 75% of {self.WHOLE}"])
                self.assertIn(f"E2: recovered in 100% of {self.WHOLE}", notes)
                self.assertEqual(len(notes), 3 * 5)  # three columns beside each of the five clades
                # No cell calls the runs of the whole core genome gene subsets.
                self.assertEqual([note for note in notes if "all-gene" in note or "undefined" in note], [])

    def test_the_panel_of_an_ecotype_says_the_same_of_that_column(self):
        said = paragraphs(self.shown("#E1", whole_core=True)["panel"])
        self.assertIn(f"Recovered exactly in: 0% of 1-gene subsets, 25% of 20-gene subsets, 75% of {self.WHOLE}.", said)

    def test_a_table_without_that_column_is_shown_as_it_was(self):
        for at in ("", "#all"):
            with self.subTest(view=at or "Ecotypes"):
                notes = cell_notes(self.shown(at, whole_core=False)["drawn"])
                self.assertEqual(notes[:2], ["E1: recovered in 0% of 1-gene subsets",
                                             "E1: recovered in 25% of 20-gene subsets"])
                self.assertEqual(len(notes), 2 * 5)
                self.assertEqual([note for note in notes if "whole core genome" in note], [])
        said = paragraphs(self.shown("#E1", whole_core=False)["panel"])
        self.assertIn("Recovered exactly in: 0% of 1-gene subsets, 25% of 20-gene subsets.", said)


MEMBERSHIP_HEADER = "file,gene_count,trial,ecotype,ecotype_size,taxon,representative\n"


def write_method(path, method, groups):
    """A membership file as the delimitation steps write it: groups is {genome: group id}."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(MEMBERSHIP_HEADER + "".join(f"{method},,,{g},1,{taxon},{taxon}\n" for taxon, g in groups.items()))


class MethodTabsTest(unittest.TestCase):
    """EcoSim's ecotypes in the fixture: E1 = a, b; E2 = c; E3 = d, e; E4 = c2. Tips in tree order: a b c d c2 e."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name) / "Listeria_monocytogenes"
        self.folder = self.base / "ecosim_output_x"
        self.folder.mkdir(parents=True)
        write_run(self.folder)

    def data(self):
        with contextlib.redirect_stdout(io.StringIO()):
            return tree_data(self.folder)

    def method(self, key):
        return next(m for m in self.data()["methods"] if m["key"] == key)

    def test_ecosim_alone_is_one_method_and_nothing_fails(self):
        data = self.data()
        self.assertEqual([m["key"] for m in data["methods"]], ["ecosim"])
        ecosim = data["methods"][0]
        self.assertEqual((ecosim["n_groups"], ecosim["n_singletons"], ecosim["missing_tips"]), (4, 2, 0))
        self.assertEqual([g["label"] for g in ecosim["groups"]], ["E1", "E2", "E3", "E4"])
        self.assertEqual(ecosim["tip"], [0, 0, 1, 2, 3, 2])
        self.assertEqual(data["comparison"], {"ari": [[1.0]], "n": [[6]], "tips": 6})
        page = write_interactive_tree(self.folder).read_text()
        self.assertIn('id="tabs"', page)
        self.assertIn("No other delimitation method left results", page)

    def test_every_method_with_a_membership_file_gets_a_tab_in_a_fixed_order(self):
        same = dict(a=1, b=1, c=2, d=3, e=3, c2=4)
        for path, method in ((self.base / "delimitation" / "treecluster_t0.03_membership.csv", "treecluster_t0.03"),
                             (self.base / "delimitation" / "treecluster_t0.001_membership.csv", "treecluster_t0.001"),
                             (self.base / "delimitation" / "poppunk_membership.csv", "poppunk"),
                             (self.base / "delimitation" / "mptp_membership.csv", "mptp"),
                             (self.folder / "gmyc_membership.csv", "gmyc"),
                             (self.folder / "adaptml_membership.csv", "adaptml"),
                             (self.base / "med_output_x" / "ecotype_membership.csv", "med")):
            write_method(path, method, same)
        methods = self.data()["methods"]
        self.assertEqual([m["key"] for m in methods], ["ecosim", "gmyc", "med", "adaptml", "treecluster_t0.001",
                                                       "treecluster_t0.03", "mptp", "poppunk"])
        self.assertEqual([m["label"] for m in methods], ["EcoSim", "GMYC", "MED", "AdaptML", "TreeCluster 0.001",
                                                         "TreeCluster 0.03", "mPTP", "PopPUNK"])
        self.assertEqual(methods[2]["source"], "med_output_x/ecotype_membership.csv")

    def test_a_method_is_drawn_on_the_same_tree_with_the_tips_in_the_same_order(self):
        write_method(self.folder / "gmyc_membership.csv", "gmyc", dict(a=1, b=1, c=1, d=2, e=2, c2=2))
        data = self.data()
        gmyc = data["methods"][1]
        for per_node in ("c", "r", "h"):
            self.assertEqual(len(gmyc[per_node]), len(data["nodes"]))
        self.assertEqual(gmyc["tip"], [0, 0, 0, 1, 1, 1])  # one entry per tip of data["tips"], in its order
        self.assertEqual([(g["id"], g["unique"], g["genomes"]) for g in gmyc["groups"]], [("1", 3, 5), ("2", 3, 3)])
        self.assertEqual((gmyc["n_groups"], gmyc["n_singletons"]), (2, 0))
        # (a, b, c) is not a clade: its overview has a row for (a, b) and one for c, both of group 0.
        self.assertEqual([(r["eco"], r["first"], r["last"], r["split"]) for r in gmyc["rows"]],
                         [(0, 0, 1, True), (0, 2, 2, True), (1, 3, 5, False)])
        # EcoSim's own drawing is untouched by the other method's.
        self.assertEqual([r["eco"] for r in data["rows"]], [1, 2, 3, 4, 3])

    def test_adjusted_rand_index_with_ecosim_and_between_methods(self):
        # Against E1 = a, b; E2 = c; E3 = d, e; E4 = c2: 2 pairs together in both, 2 in EcoSim, 6 in the
        # method, 15 pairs in all: (2 - 2*6/15) / ((2 + 6)/2 - 2*6/15) = 0.375.
        write_method(self.folder / "gmyc_membership.csv", "gmyc", dict(a=1, b=1, c=1, d=2, e=2, c2=2))
        write_method(self.base / "med_output_x" / "ecotype_membership.csv", "med", dict(a=7, b=7, c=8, d=9, e=9, c2=5))
        comparison = self.data()["comparison"]
        self.assertEqual(comparison["ari"], [[1.0, 0.375, 1.0], [0.375, 1.0, 0.375], [1.0, 0.375, 1.0]])
        self.assertEqual(comparison["n"], [[6] * 3] * 3)

    def test_genomes_a_method_left_out_are_counted_and_not_compared(self):
        write_method(self.folder / "gmyc_membership.csv", "gmyc", dict(a=1, b=1, c=1, d=2, c2=2))  # no e
        data = self.data()
        gmyc = data["methods"][1]
        self.assertEqual((gmyc["missing_tips"], gmyc["missing_genomes"]), (1, 1))
        self.assertEqual(gmyc["tip"], [0, 0, 0, 1, 1, -1])
        self.assertEqual([r.get("missing", False) for r in gmyc["rows"]][-1], True)
        self.assertEqual(data["comparison"]["n"][0], [6, 5])
        # Over a, b, c, d, c2: 1 pair together in both, 1 in EcoSim, 4 in the method, 10 pairs in all.
        self.assertAlmostEqual(data["comparison"]["ari"][0][1], (1 - 0.4) / (2.5 - 0.4), places=4)

    def test_a_tip_stands_for_its_clones(self):
        # The tree methods write the clones with their tip's group (write_membership): nothing is mixed.
        with contextlib.redirect_stdout(io.StringIO()):
            write_membership(self.folder / "gmyc_membership.csv", "gmyc", dict(a="1", b="1", c="2", d="2", e="2", c2="2"),
                             clone_map=self.folder / "clone_groups.csv", outgroup="outgroup")
        gmyc = self.method("gmyc")
        self.assertEqual((gmyc["mixed_tips"], gmyc["missing_tips"], gmyc["extra_genomes"]), (0, 0, 0))
        self.assertEqual(gmyc["groups"][0]["genomes"], 4)  # a, its clones a2 and a3, and b
        # A genome method clusters every genome: a clone in another group is counted, the tip keeps its own.
        write_method(self.base / "delimitation" / "poppunk_membership.csv", "poppunk",
                     dict(a=1, a2=1, a3=9, b=1, c=2, d=2, e=2, c2=2))
        poppunk = self.method("poppunk")
        self.assertEqual((poppunk["mixed_tips"], poppunk["tip"][0], poppunk["n_groups"]), (1, 0, 2))

    def test_a_tip_whose_own_genome_is_left_out_takes_its_clones_group(self):
        write_method(self.base / "delimitation" / "poppunk_membership.csv", "poppunk",
                     dict(a2=5, a3=5, b=5, c=2, d=2, e=2, c2=2))
        poppunk = self.method("poppunk")
        self.assertEqual((poppunk["tip"][:2], poppunk["missing_tips"]), ([0, 0], 0))

    def test_group_ids_need_not_be_numbers(self):
        write_method(self.base / "delimitation" / "treecluster_t0.01_membership.csv", "treecluster_t0.01",
                     {"a": "PP1_A", "b": "PP1_A", "c": "singleton_c", "d": "0.0", "e": "0.0", "c2": "x"})
        groups = self.method("treecluster_t0.01")["groups"]
        self.assertEqual([(g["id"], g["label"]) for g in groups],
                         [("PP1_A", "#1"), ("singleton_c", "#2"), ("0.0", "0.0"), ("x", "x")])
        self.assertEqual([g["key"] for g in groups], [0, 1, 2, 3])

    def test_the_outgroup_and_genomes_not_in_the_tree_are_left_out(self):
        write_method(self.base / "delimitation" / "poppunk_membership.csv", "poppunk",
                     dict(outgroup=1, a=1, b=1, c=2, d=2, e=2, c2=2, zz=3, zy=3))
        poppunk = self.method("poppunk")
        self.assertEqual((poppunk["extra_genomes"], poppunk["n_groups"], len(poppunk["tip"])), (2, 2, 6))

    def test_a_group_takes_the_color_of_the_ecotype_it_matches_and_single_tips_are_gray(self):
        write_method(self.folder / "gmyc_membership.csv", "gmyc", dict(a=4, b=4, c=5, d=6, e=6, c2=6))
        data = self.data()
        ecosim, gmyc = data["methods"]
        color = {g["label"]: g["color"] for g in ecosim["groups"]}
        self.assertEqual([g["color"] for g in gmyc["groups"]], [color["E1"], SINGLETON_COLOR, color["E3"]])
        self.assertEqual(gmyc["n_singletons"], 1)

    def test_many_groups_get_distinct_colors(self):
        # 60 two-tip groups, more than the named palette holds, none of them an EcoSim ecotype's color.
        tips_of = {g: {f"t{g}a", f"t{g}b"} for g in range(60)}
        colors = _method_colors(tips_of, {1: {"a", "b"}}, {1: "#1f77b4"})
        self.assertEqual(len(set(colors.values())), 60)

    def test_a_file_that_names_no_genome_or_cannot_be_read_gives_no_tab(self):
        (self.folder / "gmyc_membership.csv").write_text(MEMBERSHIP_HEADER)
        (self.base / "delimitation").mkdir()
        (self.base / "delimitation" / "mptp_membership.csv").write_text("not,the,columns\n1,2,3\n")
        self.assertEqual([m["key"] for m in self.data()["methods"]], ["ecosim"])
        self.assertEqual(method_memberships(self.folder), [])

    def test_the_page_draws_the_tabs_and_the_compare_view_from_the_data(self):
        write_method(self.folder / "gmyc_membership.csv", "gmyc", dict(a=1, b=1, c=1, d=2, e=2, c2=2))
        with contextlib.redirect_stdout(io.StringIO()):
            page = write_interactive_tree(self.folder).read_text()
        for text in ('data-tab="compare"', "Adjusted Rand index", "Agreement with EcoSim", "const SUP = DATA.node_support"):
            self.assertIn(text, page)
        # Self-contained: no script, style sheet, image or font is fetched (the only URLs are links to NCBI).
        self.assertNotRegex(page, r"<(script|link|img|iframe)\b[^>]*\s(src|href)=|@import|url\([^#]")


RTAB = "Gene\toutgroup\tg1\tg2\tg3\nfam1\t1\t1\t1\t1\nfam2\t0\t1\t1\t0\nfam3\t0\t0\t1\t0\n"


def write_pangenome(base, core=2209, soft=153, rtab=True, ingroup=True):
    pangenome = base / "pangenome"
    pangenome.mkdir(parents=True, exist_ok=True)
    (pangenome / "summary_statistics.txt").write_text(
        f"Core genes\t(99% <= strains <= 100%)\t{core}\nSoft core genes\t(95% <= strains < 99%)\t{soft}\n"
        "Shell genes\t(15% <= strains < 95%)\t1338\nCloud genes\t(0% <= strains < 15%)\t7546\n"
        "Total genes\t(0% <= strains <= 100%)\t11246\n")
    if rtab:
        (pangenome / "gene_presence_absence.Rtab").write_text(RTAB)
    if ingroup:
        (pangenome / "core_gene_counts.csv").write_text(
            "ingroup_genomes,core_threshold,ingroup_core_genes,shared_with_outgroup,ingroup_only\n3,0.95,2367,240,2127\n")
    return pangenome


class DatasetSummaryTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name) / "Listeria_monocytogenes"
        self.folder = self.base / "ecosim_output_x"
        self.folder.mkdir(parents=True)

    def manifest(self, pool=237, genes=2362):
        (self.folder / "rarefaction_genes.csv").write_text(
            "file,gene_count,trial,alignment_bp,genes,sampled_from\n"
            f"sim_species_g1_t1,1,1,1035,g1.aln,{pool}\nsim_species_g20_t1,20,1,20000,g1.aln;g2.aln,{pool}\n"
            f"full_core_genome,{genes},,2443692,all,{genes}\n")

    def test_counts_come_from_the_files_the_run_left(self):
        write_pangenome(self.base)
        self.manifest()
        (self.base / "sampled_accessions.json").write_text('{"assemblies_listed": 308, "accessions": ["g1", "g2", "g3"]}')
        d = dataset_summary(self.folder, tree_genomes=3, unique_sequences=2, params={"outgroup": "Listeria innocua"})
        self.assertEqual(
            (d["pangenome_genomes"], d["all_genomes"], d["outgroup_in_pangenome"], d["downloaded"], d["assemblies_listed"]),
            (3, 4, True, 3, 308))
        self.assertEqual((d["gene_families"], d["core_genes"], d["core_threshold"]), (3, 2362, 0.95))
        self.assertEqual((d["ingroup_core_genes"], d["ingroup_core_threshold"]), (2367, 0.95))
        self.assertEqual((d["alignment_genes"], d["rarefaction_pool"], d["alignment_bp"]), (2362, 237, 2443692))
        self.assertIs(d["small_core"], False)
        text = dataset_html(d)
        for part in ("<b>3</b> genomes in the pangenome + outgroup (Listeria innocua)", "3 downloaded of the 308 NCBI listed",
                     "<b>3</b> genomes in the tree, <b>2</b> unique sequences after clone collapsing",
                     "<b>2,362</b> core genes", "in &ge; 95% of all 4 genomes, outgroup included",
                     "2,367 in &ge; 95% of the ingroup alone",
                     "<b>237</b> of the 2,362 genes in the core alignment usable for rarefaction",
                     "core alignment <b>2,443,692</b> bp"):
            self.assertIn(part, text)
        self.assertNotIn("Small core genome", text)
        self.assertNotIn("not recorded", text)

    def test_the_core_threshold_is_the_one_the_summary_file_states(self):
        pangenome = write_pangenome(self.base)
        stats = pangenome / "summary_statistics.txt"
        stats.write_text(stats.read_text().replace("(95% <= strains < 99%)", "(90% <= strains < 99%)"))
        d = dataset_summary(self.folder)
        self.assertEqual(d["core_threshold"], 0.9)
        self.assertIn("in &ge; 90% of all 4 genomes", dataset_html(d))

    def test_small_core_badge_on_both_sides_of_the_limit(self):
        self.assertEqual(SMALL_CORE_GENES, 1000)
        for core, small in ((SMALL_CORE_GENES - 1, True), (SMALL_CORE_GENES, False), (SMALL_CORE_GENES + 1, False)):
            write_pangenome(self.base, core=core - 100, soft=100)
            d = dataset_summary(self.folder)
            self.assertEqual((d["judged_core_genes"], d["small_core"]), (core, small))
            self.assertEqual("Small core genome" in dataset_html(d), small)
        self.assertIn("999 core genes, fewer than 1,000", dataset_html(dataset_summary(
            write_pangenome(self.base, core=899, soft=100).parent / "ecosim_output_x")))
        self.assertEqual((is_small_core(999), is_small_core(1000), is_small_core(None)), (True, False, None))

    def test_an_old_folder_says_not_recorded_and_shows_no_badge(self):
        d = dataset_summary(self.folder)
        self.assertEqual({d[k] for k in ("pangenome_genomes", "gene_families", "core_genes", "rarefaction_pool",
                                         "alignment_bp", "small_core")}, {None})
        text = dataset_html(d)
        self.assertEqual(text.count("not recorded"), 5)
        self.assertNotIn("Small core genome", text)
        # The whole page still builds, with the summary above the tabs.
        write_run(self.folder)
        page = write_interactive_tree(self.folder).read_text()
        self.assertLess(page.index('<section id="dataset"'), page.index('<div id="tabs"'))
        self.assertIn("<b>8</b> genomes in the tree, <b>6</b> unique sequences", page)

    def test_without_the_summary_file_the_alignment_s_gene_count_is_judged(self):
        self.manifest(pool=64, genes=640)
        d = dataset_summary(self.folder)
        self.assertEqual((d["core_genes"], d["judged_core_genes"], d["judged_core_is"], d["small_core"]),
                         (None, 640, "genes in the core alignment", True))
        text = dataset_html(d)
        self.assertIn("<b>640</b> core genes in the alignment", text)
        self.assertIn("core threshold not recorded", text)
        self.assertIn("640 genes in the core alignment, fewer than 1,000", text)

    def test_alignment_length_falls_back_to_the_full_core_xml(self):
        xml = self.folder / FULL_CORE_XML
        xml.write_text('<ecosim><phylogeny size="200" length="2443692"><outgroup value="outgroup"/></phylogeny></ecosim>')
        self.assertEqual(dataset_summary(self.folder, xml_path=xml)["alignment_bp"], 2443692)

    def test_step_3_prints_the_counts_and_saves_them_for_runs_that_discard_the_tables(self):
        results = write_pangenome(self.base / "output_roary", core=700, soft=65, ingroup=False)
        dest = write_pangenome(self.base, rtab=False)  # core_gene_counts.csv is what step 3 has just written there
        (dest / "summary_statistics.txt").unlink()   # ... and the run keeps no Panaroo table
        said = io.StringIO()
        with contextlib.redirect_stdout(said):
            counts = record_pangenome_counts(results, dest)
        self.assertEqual((counts["genomes"], counts["gene_families"], counts["core_genes"], counts["ingroup_core_genes"]),
                         (4, 3, 765, 2367))
        log = said.getvalue()
        self.assertIn("Dataset: 3 genomes in the pangenome (plus the outgroup); 3 gene families; "
                      "765 core genes (in >= 95% of all 4 genomes; 2,367 in >= 95% of the ingroup alone).", log)
        self.assertIn("WARNING: small core genome: 765 core genes, fewer than 1,000.", log)
        self.assertEqual(json.loads((dest / "dataset_counts.json").read_text()), counts)
        # The page reads the saved record where the tables are gone.
        d = dataset_summary(self.folder)
        self.assertEqual((d["pangenome_genomes"], d["gene_families"], d["core_genes"], d["small_core"]), (3, 3, 765, True))

    def test_tables_that_are_empty_or_not_text_record_nothing_and_do_not_stop_step_3(self):
        results = self.base / "output_roary"
        results.mkdir()
        for content in (b"", b"Gene\n", b"\xff\xfe\x00\x01"):
            (results / "gene_presence_absence.Rtab").write_bytes(content)
            (results / "summary_statistics.txt").write_bytes(content)
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(record_pangenome_counts(results, self.base / "pangenome"), {})
        self.assertIn("Genomes in the pangenome: <span class=\"muted\">not recorded</span>",
                      dataset_html(dataset_summary(self.folder)))

    def test_a_large_core_prints_no_warning(self):
        self.assertEqual(dataset_log({"genomes": 4, "outgroup": True, "gene_families": 9, "core_genes": 1000,
                                      "core_threshold": 0.95}),
                         ["Dataset: 3 genomes in the pangenome (plus the outgroup); 9 gene families; "
                          "1,000 core genes (in >= 95% of all 4 genomes)."])
        self.assertEqual(dataset_log({}), [])


NEW_SUPPORT = ("ecotype,size,support_g1,support_g20,split_g1,split_g20,lumped_g1,lumped_g20,mixed_g1,mixed_g20,"
               "pieces_g1,pieces_g20,jaccard_g1,jaccard_g20,members\n"
               "1,2,0.0000,0.2500,1.0000,0.5000,0.0000,0.2500,0,0,2,2.5,0.5,0.6,a;b\n"
               "2,1,0.5000,1.0000,0,0,0.5000,0,0,0,,,0.7,1,c\n3,2,0,0,1,1,0,0,0,0,2,2,0.5,0.5,d;e\n"
               "4,1,0,0,0,0,1,1,0,0,,,0.3,0.3,c2\n")


class ConfidenceOnThePageTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name) / "run" / "ecosim_output"
        self.folder.mkdir(parents=True)

    def row(self, data, eco):
        return next(r for r in data["rows"] if r["eco"] == eco)

    def test_banner_under_the_dataset_line_gives_the_level_and_the_reasons(self):
        write_run(self.folder)
        page = write_interactive_tree(self.folder).read_text()
        self.assertLess(page.index('<section id="dataset"'), page.index('<section id="confidence"'))
        self.assertLess(page.index('<section id="confidence"'), page.index('<div id="tabs"'))
        banner = page[page.index('<section id="confidence"'):page.index('<div id="tabs"')]
        # The fixture's result has no hill climb, which is a failed fit: the worst rule sets the level.
        self.assertIn('class="conf-low"', banner)
        self.assertIn('<span class="level">low</span>', banner)
        self.assertIn("fit of the full-core run failed", banner)
        self.assertIn("Not assessed by this run", banner)
        self.assertIn("SH-like local support, not bootstrap", write_interactive_tree_with_support(self.folder))
        data = tree_data(self.folder)
        self.assertEqual(data["confidence"]["level"], "low")
        self.assertIn("single EcoSim run", " ".join(data["confidence"]["reasons"]))

    def test_each_ecotype_row_has_a_level_and_a_note_for_its_panel(self):
        write_run(self.folder)
        data = tree_data(self.folder)
        first = self.row(data, 1)["conf"]
        self.assertEqual(first["level"], "low")  # the samples recover it in 0% and 25%
        self.assertIn("sample runs cut it the same way in 12%", first["note"])
        self.assertEqual(self.row(data, 2)["conf"]["level"], "moderate")  # one unique sequence, 75% recovered
        page = write_interactive_tree(self.folder).read_text()
        self.assertIn("Confidence in this ecotype as a unit", page)

    def test_methods_and_the_compare_tab_carry_a_note(self):
        write_run(self.folder)
        write_method(self.folder / "gmyc_membership.csv", "gmyc", dict(a=1, b=1, c=1, d=2, e=2, c2=2))
        with contextlib.redirect_stdout(io.StringIO()):
            data = tree_data(self.folder)
        ecosim, gmyc = data["methods"]
        self.assertIn("Confidence in these ecotypes as drawn: low", ecosim["conf"])
        self.assertIn("Confidence: cannot say.", gmyc["conf"])
        self.assertIn("the same rooted tree EcoSim was given, so agreement with EcoSim is partly built in", gmyc["conf"])
        self.assertIn("GMYC reads the same tree as EcoSim", data["confidence"]["compare"])

    def test_old_support_table_keeps_the_old_panel_sentence_and_has_no_outcomes(self):
        write_run(self.folder)
        data = tree_data(self.folder)
        self.assertIsNone(self.row(data, 1)["outcomes"])
        page = write_interactive_tree(self.folder).read_text()
        self.assertIn("Recovered exactly in: ", page)  # still there, for rows without outcomes

    def test_new_support_table_gives_the_outcomes_per_gene_count(self):
        write_run(self.folder)
        (self.folder / "ecotype_support.csv").write_text(NEW_SUPPORT)
        data = tree_data(self.folder)
        self.assertEqual(self.row(data, 1)["outcomes"],
                         {"split": [1.0, 0.5], "lumped": [0.0, 0.25], "mixed": [0.0, 0.0], "pieces": [2.0, 2.5]})
        self.assertEqual(self.row(data, 2)["outcomes"]["pieces"], [None, None])
        self.assertEqual(self.row(data, 1)["support"], [0.0, 0.25])
        page = write_interactive_tree(self.folder).read_text()
        for text in ("-gene subsets: ${outcomeParts(r, c).join", "same ecotype in ${pct(r.support[c])}",
                     "smaller ecotypes in ${pct(o.split[c])}", "merged into a larger ecotype in ${pct(o.lumped[c])}",
                     "if (o.split[c] > 0)", "if (o.lumped[c] > 0)",  # zero parts are left out
                     "Every subset's EcoSim run cuts the same full-core tree, so this measures how often a subset's "
                     "run cut the tree at the same place"):
            self.assertIn(text, page)
        self.assertIn("merged it into a larger ecotype in 12%", self.row(data, 1)["conf"]["note"])

    def test_a_page_is_still_written_when_the_assessment_fails(self):
        from unittest import mock
        write_run(self.folder)
        with mock.patch("steps.confidence.assess", side_effect=RuntimeError("boom")), \
                contextlib.redirect_stdout(io.StringIO()) as said:
            page = write_interactive_tree(self.folder).read_text()
        self.assertIn('"confidence": null', page)
        self.assertIn("could not assess confidence", said.getvalue())
        self.assertNotIn('<section id="confidence"', page)


def write_interactive_tree_with_support(folder):
    (folder / "full_core_tree_support.nwk").write_text(UNROOTED_SUPPORT_TREE)
    return write_interactive_tree(folder).read_text()


if __name__ == "__main__":
    unittest.main()
