"""Run from the repo root: python -m unittest steps.test_habitat_tree
Synthetic trees only; nothing is fetched from NCBI or sent to Claude."""
import contextlib
import csv
import io
import tempfile
import unittest
from io import StringIO
from pathlib import Path

from Bio import Phylo

from steps import habitat_tree
from steps.habitat_tree import analyse, corrected_v, run_habitat_tree, split_ecotypes
from steps.niche_metadata import association, run_niche_analysis

SIZE = 10  # genomes per ecotype


def clade(ecotype, length, size=SIZE):
    return "(" + ",".join(f"GCA_{ecotype}{i}.1:0.01" for i in range(size)) + f"):{length}"


# Ecotypes A and B are sisters, as are C and D. Node distances from the root: N2 (all four) 0.5,
# A+B 0.7, C+D 0.8, so C+D merge first (4 -> 3 groups), then A+B (-> 2 groups).
NEWICK = (f"(outgroup:1.0,(({clade('A', 0.05)},{clade('B', 0.05)}):0.2,"
          f"({clade('C', 0.05)},{clade('D', 0.05)}):0.3):0.5);")


def setup(newick=NEWICK):
    tree = Phylo.read(StringIO(newick), "newick")
    genomes_at = {t.name: [t.name] for t in tree.get_terminals() if t.name != "outgroup"}
    ecotype_of = {name: name[4] for name in genomes_at}
    return tree, genomes_at, ecotype_of


def habitats(ecotype_of, soil_of_ten):
    """soil_of_ten: {ecotype: how many of its ten genomes are 'soil'}; the others are 'water'."""
    return {g: "soil" if int(g[5]) < soil_of_ten[e] else "water" for g, e in ecotype_of.items()}


def node_by_ecotypes(nodes):
    return {row["child_ecotypes"]: row for row in nodes}


class DeepSplitTest(unittest.TestCase):
    """Habitat differs between (A,B) and (C,D), and sister ecotypes have the same composition."""

    def setUp(self):
        self.tree, self.genomes_at, self.ecotype_of = setup()
        self.habitat = habitats(self.ecotype_of, {"A": 8, "B": 8, "C": 2, "D": 2})
        self.levels, self.nodes, self.info = analyse(self.tree, self.genomes_at, self.ecotype_of, self.habitat)

    def test_levels_run_from_the_ecotypes_down_to_two_groups(self):
        self.assertEqual([(r["level"], r["groups"]) for r in self.levels], [(0, 4), (1, 3), (2, 2)])
        self.assertEqual(self.levels[0]["grouping"], "ecotypes")
        self.assertIn("ecotypes C;D", self.levels[1]["grouping"])  # the node furthest from the root merges first
        self.assertIn("ecotypes A;B", self.levels[2]["grouping"])
        self.assertEqual([r["cut_root_distance"] for r in self.levels], ["", 0.8, 0.7])
        self.assertEqual({r["genomes_with_data"] for r in self.levels}, {40})  # the outgroup is not counted

    def test_the_two_group_level_is_the_strongest(self):
        self.assertEqual([r["groups"] for r in self.levels if r["strongest"]], [2])
        # The plain V cannot tell the levels apart; the corrected one prefers the fewer groups.
        self.assertEqual({r["cramers_v"] for r in self.levels}, {0.6})
        corrected = [r["cramers_v_corrected"] for r in self.levels]
        self.assertEqual(corrected, sorted(corrected))
        self.assertLess(corrected[0], corrected[-1])
        self.assertTrue(all(r["q_bh"] <= 0.05 for r in self.levels))

    def test_only_the_deep_node_differs(self):
        nodes = node_by_ecotypes(self.nodes)
        deep = nodes["A;B | C;D"]
        self.assertEqual((deep["split"], deep["significant"], deep["merged_at_level"]), ("deeper", "yes", ""))
        self.assertEqual(deep["child_habitats"], "soil:16 water:4 | soil:4 water:16")
        for sisters, level in (("A | B", 2), ("C | D", 1)):
            row = nodes[sisters]
            self.assertEqual((row["split"], row["significant"], row["merged_at_level"]), ("sister ecotypes", "", level))
            self.assertEqual((row["chi2"], row["permutation_p"]), (0.0, 1.0))
        self.assertEqual(len(self.nodes), 3)

    def test_the_summary_names_the_higher_level(self):
        self.info.update(total=40, off_tree=0)
        text = "\n".join(habitat_tree.summarise("niche", self.levels, self.nodes, self.info))
        self.assertIn("A level above the ecotypes explains niche as well as the ecotypes do, with fewer groups", text)
        self.assertIn("No tested split between sister ecotypes differs", text)
        self.assertNotIn("adds little", text)  # not telling two levels apart is not evidence that they are the same
        self.assertIn("sister ecotypes: 0 of 2 tested", text)
        self.assertIn("(deeper nodes): 1 of 1 tested", text)
        self.assertIn("40 of 40 genomes", text)

    def test_the_same_seed_gives_the_same_p_values_and_level_0_is_the_niche_test(self):
        # Noisy labels, so that the p-values are not all at the floor.
        noisy = habitats(self.ecotype_of, {"A": 6, "B": 5, "C": 4, "D": 3})
        first = analyse(self.tree, self.genomes_at, self.ecotype_of, noisy, seed=7)
        again = analyse(*setup()[:2], self.ecotype_of, noisy, seed=7)
        self.assertEqual(first[:2], again[:2])
        self.assertTrue(any(0.001 < r["permutation_p"] < 1 for r in first[0] + first[1]))
        n, k, c, stat, v, p = association(self.ecotype_of, noisy, seed=7)
        level0 = first[0][0]
        self.assertEqual((level0["genomes_with_data"], level0["groups"], level0["categories"], level0["chi2"],
                          level0["cramers_v"], level0["permutation_p"]), (n, k, c, stat, v, p))


class SisterSplitTest(unittest.TestCase):
    """The reverse: sister ecotypes differ (A, C soil; B, D water), and (A,B) is like (C,D)."""

    def setUp(self):
        self.tree, self.genomes_at, self.ecotype_of = setup()
        self.habitat = habitats(self.ecotype_of, {"A": 10, "B": 0, "C": 10, "D": 0})
        self.levels, self.nodes, self.info = analyse(self.tree, self.genomes_at, self.ecotype_of, self.habitat)

    def test_the_ecotype_level_is_the_strongest(self):
        self.assertEqual([(r["level"], r["groups"]) for r in self.levels if r["strongest"]], [(0, 4)])
        self.assertEqual(self.levels[0]["cramers_v"], 1.0)
        self.assertEqual((self.levels[-1]["chi2"], self.levels[-1]["permutation_p"]), (0.0, 1.0))  # two groups: nothing
        self.assertGreater(self.levels[-1]["q_bh"], 0.05)

    def test_the_sister_nodes_differ_and_the_deep_node_does_not(self):
        nodes = node_by_ecotypes(self.nodes)
        self.assertEqual([nodes[s]["significant"] for s in ("A | B", "C | D", "A;B | C;D")], ["yes", "yes", ""])
        self.assertEqual(nodes["A | B"]["cramers_v"], 1.0)
        self.info.update(total=40, off_tree=0)
        text = "\n".join(habitat_tree.summarise("niche", self.levels, self.nodes, self.info))
        self.assertIn("The ecotypes explain niche best", text)
        self.assertNotIn("sit above the ecotype level", text)
        self.assertIn("sister ecotypes: 2 of 2 tested", text)


class AwkwardCasesTest(unittest.TestCase):
    def test_unlabelled_genomes_and_clones(self):
        tree, genomes_at, ecotype_of = setup()
        habitat = habitats(ecotype_of, {"A": 10, "B": 0, "C": 10, "D": 0})
        for g in ecotype_of:  # ecotype D has no label at all: it leaves the tree, and C is then A+B's sister
            if ecotype_of[g] == "D" or g == "GCA_A0.1":
                habitat[g] = "unknown"
        genomes_at["GCA_B0.1"] = ["GCA_B0.1", "GCA_B0clone.1"]  # a collapsed clone, with its own label
        ecotype_of["GCA_B0clone.1"], habitat["GCA_B0clone.1"] = "B", "water"
        levels, nodes, info = analyse(tree, genomes_at, ecotype_of, habitat)
        self.assertEqual((info["genomes"], info["ecotypes"]), (9 + 11 + 10, 3))
        self.assertEqual([(r["level"], r["groups"]) for r in levels], [(0, 3), (1, 2)])
        self.assertEqual(sorted(node_by_ecotypes(nodes)), ["A | B", "A;B | C"])
        self.assertEqual(node_by_ecotypes(nodes)["A | B"]["child_genomes"], "9 | 11")

    def test_a_small_clade_is_not_tested_and_says_so(self):
        tree, genomes_at, ecotype_of = setup()
        habitat = habitats(ecotype_of, {"A": 10, "B": 0, "C": 10, "D": 0})
        for g in ecotype_of:
            if ecotype_of[g] == "B" and int(g[5]) >= 4:
                habitat[g] = "unknown"  # four labelled genomes left in B
        levels, nodes, _ = analyse(tree, genomes_at, ecotype_of, habitat)
        row = node_by_ecotypes(nodes)["A | B"]
        self.assertTrue(row["tested"].startswith("no: fewer than two child clades with 5+"), row)
        self.assertNotIn("permutation_p", row)
        self.assertEqual(levels[0]["groups_below_min_size"], 1)
        self.assertEqual(levels[0]["smallest_group"], 4)
        self.assertEqual(node_by_ecotypes(analyse(tree, genomes_at, ecotype_of, habitat, min_size=4)[1])["A | B"]["tested"],
                         "yes")

    def test_an_ecotype_that_is_not_one_clade_is_split_into_its_clades(self):
        # Half of ecotype A sits beside B, the other half beside C.
        newick = (f"(outgroup:1.0,(({clade('A', 0.05, 5)},{clade('B', 0.05)}):0.2,"
                  f"((GCA_A5.1:0.01,GCA_A6.1:0.01,GCA_A7.1:0.01,GCA_A8.1:0.01,GCA_A9.1:0.01):0.05,{clade('C', 0.05)}):0.3):0.5);")
        tree, genomes_at, ecotype_of = setup(newick)
        self.assertEqual(split_ecotypes(tree, genomes_at, ecotype_of), {"A": 2})
        habitat = habitats(ecotype_of, {"A": 5, "B": 0, "C": 10})
        levels, nodes, info = analyse(tree, genomes_at, ecotype_of, habitat)
        self.assertEqual(info["split_ecotypes"], {"A": 2})
        self.assertEqual([(r["level"], r["groups"]) for r in levels], [(0, 3), (0, 4), (1, 3), (2, 2)])
        self.assertTrue(levels[1]["grouping"].startswith("ecotype clades"))
        self.assertEqual(sorted(node_by_ecotypes(nodes)), ["A#1 | B", "A#2 | C", "A;B | A;C"])

    def test_one_category_or_one_ecotype_gives_no_rows(self):
        tree, genomes_at, ecotype_of = setup()
        self.assertEqual(analyse(tree, genomes_at, ecotype_of, {g: "soil" for g in ecotype_of})[:2], ([], []))
        self.assertEqual(analyse(tree, genomes_at, {g: "1" for g in ecotype_of},
                                 habitats(ecotype_of, {"A": 10, "B": 0, "C": 10, "D": 0}))[:2], ([], []))

    def test_corrected_v(self):
        self.assertEqual(corrected_v(40, 40, 2, 2), round((1 - 1 / 39) ** 0.5 / (1 - 1 / 39) ** 0.5, 3))
        self.assertEqual(corrected_v(0, 40, 4, 2), 0.0)
        self.assertLess(corrected_v(40, 40, 20, 2), corrected_v(40, 40, 2, 2))


XML = '<ecosim><phylogeny><outgroup value="outgroup"/><tree value="{}"/></phylogeny></ecosim>'


class FolderTest(unittest.TestCase):
    """On an EcoSim output folder, alone and as the end of --niche."""

    def folder(self, d, ecotype=lambda name: name[4]):
        out = Path(d) / "ecosim_output_core_gene_alignment"
        out.mkdir()
        _, genomes_at, _ = setup()
        tips = sorted(genomes_at)
        (out / "full_core_genome_results.xml").write_text(XML.format(NEWICK))
        with open(out / "ecotype_membership.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["file", "gene_count", "trial", "ecotype", "ecotype_size", "taxon", "representative"])
            for tip in tips:
                writer.writerow(["full_core_genome_results.xml", "full", "", ecotype(tip), SIZE, tip, tip])
            writer.writerow(["full_core_genome_results.xml", "full", "", "A", SIZE, "GCA_Aclone.1", "GCA_A0.1"])
        with open(out / "clone_groups.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["representative", "member", "group_size"])
            writer.writerows([[tip, tip, 1] for tip in tips] + [["GCA_A0.1", "GCA_Aclone.1", 2], ["outgroup", "outgroup", 1]])
        return out, tips + ["GCA_Aclone.1"]

    @staticmethod
    def fetcher(accessions):
        return {a: {"isolation_source": "soil" if a[4] in "AB" else "lake water", "host": "missing"} for a in accessions}

    @staticmethod
    def labeler(species, keys):
        return {key: ("environment", "soil" if dict(key)["isolation_source"] == "soil" else "water") for key in keys}

    def test_niche_runs_it_and_a_second_run_gives_the_same_files(self):
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()) as log:
            out, genomes = self.folder(d)
            run_niche_analysis(out, "Test species", labeler=self.labeler, fetcher=self.fetcher)
            self.assertNotIn("Warning", log.getvalue())
            with open(out / "habitat_tree_levels.csv", newline="") as f:
                levels = list(csv.DictReader(f))
            self.assertEqual(list(levels[0]), list(habitat_tree.LEVEL_COLUMNS))
            niche = [r for r in levels if r["variable"] == "niche"]
            self.assertEqual([r["groups"] for r in niche], ["4", "3", "2"])
            self.assertEqual({r["genomes_with_data"] for r in niche}, {"41"})  # the clone counts, the outgroup does not
            self.assertEqual([r["groups"] for r in niche if r["strongest"]], ["2"])
            self.assertEqual([r for r in levels if r["variable"] == "host"], [])  # one host only: nothing to test
            # Level 0 is the row --niche wrote for the ecotypes.
            with open(out / "ecotype_niche_association.csv", newline="") as f:
                existing = {r["variable"]: r for r in csv.DictReader(f)}["niche"]
            self.assertEqual((niche[0]["chi2"], niche[0]["cramers_v"], niche[0]["permutation_p"]),
                             (existing["chi2"], existing["cramers_v"], existing["permutation_p"]))
            with open(out / "habitat_tree_nodes.csv", newline="") as f:
                nodes = {r["child_ecotypes"]: r for r in csv.DictReader(f) if r["variable"] == "niche"}
            self.assertEqual({k: r["significant"] for k, r in nodes.items()}, {"A;B | C;D": "yes", "A | B": "", "C | D": ""})
            self.assertEqual(nodes["A | B"]["tested"], "no: one habitat only below this node")
            named = Phylo.read(out / "habitat_tree_nodes.nwk", "newick")
            self.assertIn(nodes["A;B | C;D"]["node"], {c.name for c in named.get_nonterminals()})
            summary = (out / "habitat_tree_summary.md").read_text()
            self.assertIn("A level above the ecotypes explains niche as well as the ecotypes do", summary)
            self.assertIn("no sister-ecotype split could be tested", summary)
            self.assertIn("41 of 41 genomes", summary)
            self.assertIn("## host\n\nNot tested", summary)

            before = {name: (out / name).read_bytes() for name in habitat_tree.OUTPUTS}
            self.assertEqual(run_habitat_tree(out), out / "habitat_tree_summary.md")  # alone, on the folder
            self.assertEqual({name: (out / name).read_bytes() for name in habitat_tree.OUTPUTS}, before)

    def test_without_the_xml_the_rerooted_tree_is_used(self):
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()):
            out, genomes = self.folder(d)
            run_niche_analysis(out, "Test species", labeler=self.labeler, fetcher=self.fetcher)
            with open(out / "habitat_tree_levels.csv", newline="") as f:
                with_xml = f.read()
            (out / "full_core_genome_results.xml").unlink()
            self.assertIsNone(run_habitat_tree(out))
            self.assertEqual([name for name in habitat_tree.OUTPUTS if (out / name).exists()], [])
            (out.parent / "rerooted_trees").mkdir()
            (out.parent / "rerooted_trees" / "Test species.nwk").write_text(NEWICK)
            self.assertIsNotNone(run_habitat_tree(out))
            with open(out / "habitat_tree_levels.csv", newline="") as f:
                self.assertEqual(f.read(), with_xml)

    def test_genomes_missing_from_the_tree_are_warned_about_and_counted(self):
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()) as log:
            out, genomes = self.folder(d)
            run_niche_analysis(out, "Test species", labeler=self.labeler, fetcher=self.fetcher)
            other = Path(d) / "other.nwk"  # a tree without ecotype D
            other.write_text(f"(outgroup:1.0,(({clade('A', 0.05)},{clade('B', 0.05)}):0.2,{clade('C', 0.05)}):0.5);")
            self.assertIsNotNone(run_habitat_tree(out, tree_path=other))
            self.assertIn("Warning: 10 genome(s) have no tip on that tree", log.getvalue())
            summary = (out / "habitat_tree_summary.md").read_text()
            self.assertIn("31 of 41 genomes are on the tree", summary)
            self.assertIn("10 genome(s) are not on the tree", summary)
            self.assertIn("Related genomes are not independent observations", summary)

    def test_labels_of_other_ecotypes_are_not_used_and_niche_clears_the_old_files(self):
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()) as log:
            out, genomes = self.folder(d)
            run_niche_analysis(out, "Test species", labeler=self.labeler, fetcher=self.fetcher)
            # A rerun demarcates other ecotypes; genome_metadata.csv still has the first run's.
            with open(out / "ecotype_membership.csv", "w", newline="") as f:
                writer = csv.writer(f)
                writer.writerow(["file", "gene_count", "trial", "ecotype", "ecotype_size", "taxon", "representative"])
                writer.writerows(["full_core_genome_results.xml", "full", "", "1", 41, g, g] for g in genomes)
            self.assertIsNone(run_habitat_tree(out))
            self.assertIn("run --niche again", log.getvalue())
            self.assertEqual([name for name in habitat_tree.OUTPUTS if (out / name).exists()], [])

            (out / "habitat_tree_levels.csv").write_text("stale")

            def no_key(species, keys):
                raise RuntimeError("ANTHROPIC_API_KEY is not set")
            with self.assertRaises(RuntimeError):
                run_niche_analysis(out, "Test species", labeler=no_key, fetcher=self.fetcher)
            self.assertFalse((out / "habitat_tree_levels.csv").exists())


if __name__ == "__main__":
    unittest.main()
