"""Tests for steps/subtree_ecosim.py. EcoSim is replaced by a runner that writes result files."""
import contextlib
import csv
import io
import os
import sys
import tempfile
import unittest
from io import StringIO
from pathlib import Path

from Bio import Phylo

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from steps import subtree_ecosim as se
from steps.habitat_tree import name_nodes
from steps.parsing import FULL_CORE_XML, parse_ecosim_xml

A = "((a1:0.01,a2:0.01){s[0]}:0.01,(a3:0.01,a4:0.02){s[1]}:0.01){s[2]}:0.02"
A6 = "(" + A + ",(a5:0.01,a6:0.01){s[3]}:0.03){s[4]}:0.05"
B = "((b1:0.01,b2:0.01){s[5]}:0.01,(b3:0.01,b4:0.01){s[6]}:0.01){s[7]}:0.02"
B6 = "(" + B + ",(b5:0.01,b6:0.03){s[8]}:0.03){s[9]}:0.04"
SHAPE = "((" + A6 + "," + B6 + "):0.3,outgroup:0.0);"
#          a12   a34   A     a56   A6    b12   b34   B     b56   B6
SUPPORT = ("0.95", "0.99", "1.0", "0.92", "0.97", "0.99", "0.4", "0.8", "0.93", "0.91")
ROOTED = SHAPE.format(s=[""] * 10)
SUPPORTED = SHAPE.format(s=SUPPORT)
A_TIPS = frozenset(f"a{i}" for i in range(1, 5))
A6_TIPS = frozenset(f"a{i}" for i in range(1, 7))
B6_TIPS = frozenset(f"b{i}" for i in range(1, 7))
# The whole-tree run's ecotypes: three in the a-clade, two in the b-clade.
ECOTYPES = [["a1", "a2"], ["a3", "a4"], ["a5", "a6"], ["b1", "b2", "b3", "b4"], ["b5", "b6"]]


def write_xml(path, tree, ecotypes, outgroup="outgroup", length=1000, version="2.1.8", npop=3, ci=(2, 4),
              likelihood="0.5000", criterion="3"):
    interval = "" if ci is None else f'<npopCI><lower value="{ci[0]}"/><upper value="{ci[1]}"/></npopCI>'
    members = "".join(
        f'<ecotype number="{i}" size="{len(eco)}">' + "".join(f'<member name="{m}"/>' for m in eco) + "</ecotype>"
        for i, eco in enumerate(ecotypes, 1))
    Path(path).write_text(
        f'<?xml version="1.0" encoding="UTF-8"?><ecosim type="savefile" version="{version}">'
        f'<criterion value="{criterion}"/><phylogeny size="13" length="{length}"><outgroup value="{outgroup}"/>'
        f'<tree value="{tree.strip().rstrip(";")};"/></phylogeny>'
        '<binning><bins size="2"><bin crit="0.800000" value="1"/><bin crit="1.000000" value="4"/></bins></binning>'
        f'<hillclimb><result npop="{npop}" omega="0.1" sigma="0.2" likelihood="{likelihood}"/></hillclimb>{interval}'
        f'<demarcation><ecotypes size="{len(ecotypes)}">{members}</ecotypes></demarcation></ecosim>')


class FakeEcoSim:
    """Stands in for run_ecosim_batch: a result per FASTA in fasta_dir, its ecotypes the groups of `ecotypes`
    as far as they are in that run's tree. `fail` names runs that leave no result, `settings` gives a run
    other write_xml arguments."""

    def __init__(self, ecotypes=ECOTYPES, fail=(), settings=None, regroup=None):
        self.ecotypes, self.fail, self.settings, self.regroup = ecotypes, set(fail), settings or {}, regroup or {}
        self.calls, self.ran = [], []

    def __call__(self, fasta_dir, tree_dir, output_dir, on_timed=None, **kwargs):
        self.calls.append(kwargs)
        done = 0
        for fasta in sorted(Path(fasta_dir).glob("*.fasta")):
            stem = fasta.stem
            self.ran.append(stem)
            if on_timed:
                on_timed(fasta.name, 1.5)
            if stem in self.fail:
                continue
            text = fasta.read_text().splitlines()
            outgroup, length = text[0][1:], len(text[1])
            newick = (Path(tree_dir) / f"{stem}.nwk").read_text()
            tips = {t.name for t in Phylo.read(StringIO(newick), "newick").get_terminals()} - {outgroup}
            groups = [[m for m in eco if m in tips] for eco in self.regroup.get(stem, self.ecotypes)]
            write_xml(Path(output_dir) / f"{stem}_results.xml", newick, [g for g in groups if g], outgroup=outgroup,
                      length=length, **self.settings.get(stem, {}))
            done += 1
        return done, len(self.ran) - done


class Folder(unittest.TestCase):
    """A species folder with an EcoSim output folder holding a whole-tree run, as the pipeline leaves it."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.out = Path(self.tmp.name) / "ecosim_output_core_gene_alignment"
        self.out.mkdir()
        (self.out.parent / "rerooted_trees").mkdir()
        (self.out.parent / "rerooted_trees" / "Species name.nwk").write_text(ROOTED)
        (self.out / "full_core_tree_support.nwk").write_text(SUPPORTED)
        write_xml(self.out / FULL_CORE_XML, ROOTED, ECOTYPES)

    def run_step(self, runner=None, **kwargs):
        runner = runner or FakeEcoSim()
        kwargs.setdefault("min_tips", 4)
        kwargs.setdefault("refresh_baseline", "never")  # "auto" depends on the version of the jar in tools/
        with contextlib.redirect_stdout(io.StringIO()) as log:
            path = se.run_subtree_ecosim(self.out, runner=runner, **kwargs)
        self.log = log.getvalue()
        return path, runner

    def rows(self):
        with open(self.out / "subtree_ecosim_nodes.csv", newline="") as f:
            return {row["node"]: row for row in csv.DictReader(f)}


def tree_and_names():
    tree = Phylo.read(StringIO(ROOTED), "newick")
    names = name_nodes(tree)
    by_tips = {se._tips(clade): clade for clade in tree.get_nonterminals()}
    support = {by_tips[frozenset(tips)]: value for tips, value in (
        (A_TIPS, 1.0), (A6_TIPS, 0.97), (B6_TIPS, 0.91), ({"b1", "b2", "b3", "b4"}, 0.8), ({"a1", "a2"}, 0.95))}
    return tree, names, by_tips, support


class TestCandidates(unittest.TestCase):
    def test_support_and_size_decide_and_the_largest_come_first(self):
        tree, names, by_tips, support = tree_and_names()
        run, over, counts, near = se.select_candidates(tree, names, support, "outgroup", min_support=0.9, min_tips=4,
                                                       max_nodes=10)
        self.assertEqual([se._tips(c) for c in run], [B6_TIPS, A6_TIPS, A_TIPS])  # 6 and 6 (nearer the root first), 4
        self.assertEqual((over, near), ([], {}))
        # 10 internal nodes below the ingroup: 6 pairs are too small, the b-quartet has support 0.8.
        self.assertEqual((counts["internal"], counts["too_few_tips"], counts["low_support"]), (10, 6, 1))

    def test_root_and_whole_ingroup_are_never_candidates(self):
        tree, names, by_tips, support = tree_and_names()
        support = {clade: 1.0 for clade in tree.get_nonterminals()}
        run, _, counts, _ = se.select_candidates(tree, names, support, "outgroup", min_support=0, min_tips=2, max_nodes=None)
        self.assertEqual(counts["whole_tree"], 2)
        self.assertNotIn(tree.root, run)
        self.assertTrue(all(len(se._tips(c)) < 12 for c in run))
        self.assertEqual(len(run), 10)

    def test_cap_keeps_the_largest_and_reports_the_rest(self):
        tree, names, by_tips, support = tree_and_names()
        run, over, _, near = se.select_candidates(tree, names, support, "outgroup", 0.9, 4, max_nodes=2)
        self.assertEqual([se._tips(c) for c in run], [B6_TIPS, A6_TIPS])
        self.assertEqual([se._tips(c) for c in over], [A_TIPS])
        self.assertEqual(near, {})

    def test_node_without_a_support_value_needs_min_support_zero(self):
        tree, names, by_tips, _ = tree_and_names()
        run, _, counts, _ = se.select_candidates(tree, names, {}, "outgroup", 0.9, 4, None)
        self.assertEqual((run, counts["no_support_value"]), ([], 4))
        run, _, _, _ = se.select_candidates(tree, names, {}, "outgroup", 0, 4, None)
        self.assertEqual(len(run), 4)


def ladder(n):
    """A rooted tree whose ingroup is a ladder of n tips: nested clades of 2, 3 ... n tips, as the largest
    clades of a real tree are (each one tip smaller than the one above it)."""
    newick = "(t1:0.01,t2:0.01)"
    for i in range(3, n + 1):
        newick = f"({newick}:0.01,t{i}:0.01)"
    tree = Phylo.read(StringIO(f"({newick}:0.3,outgroup:0.0);"), "newick")
    return tree, name_nodes(tree), {clade: 1.0 for clade in tree.get_nonterminals()}


class TestDistinctBases(unittest.TestCase):
    """The capped set covers different sets of tips, not a nested chain of nearly the same clade."""

    def select(self, **kwargs):
        tree, names, support = ladder(30)
        run, over, _, near = se.select_candidates(tree, names, support, "outgroup", 0.9, 10, **kwargs)
        size = lambda clade: clade.count_terminals()  # noqa: E731
        return [size(c) for c in run], [size(c) for c in over], [(size(c), size(twin)) for c, twin in near.items()]

    def test_tip_overlap_is_the_jaccard_index(self):
        self.assertEqual(se.tip_overlap(frozenset("abcd"), frozenset("abc")), 0.75)
        self.assertEqual(se.tip_overlap(frozenset("abc"), frozenset("bcd")), 0.5)
        self.assertEqual(se.tip_overlap(frozenset("ab"), frozenset("cd")), 0.0)

    def test_near_duplicates_of_a_chosen_node_are_passed_over_and_do_not_use_the_cap(self):
        run, over, near = self.select(max_nodes=3)
        # 28 and 27 of the 29 tips are more than 90% of them, 26 are not; and so on down from 26 and from 23.
        self.assertEqual(run, [29, 26, 23])
        self.assertEqual(near, [(28, 29), (27, 29), (25, 26), (24, 26), (22, 23), (21, 23)])
        self.assertEqual(over, list(range(20, 9, -1)))  # not compared with nodes that were not chosen
        self.assertEqual(self.select(max_nodes=3), (run, over, near))  # the same every time

    def test_overlap_at_the_limit_is_kept(self):
        run, _, near = self.select(max_nodes=None)
        self.assertEqual(run, [29, 26, 23, 20, 18, 16, 14, 12, 10])  # 18 of 20 tips is 0.9, not more
        self.assertEqual(len(run) + len(near), 20)

    def test_limit_can_be_changed_or_switched_off(self):
        for off in (None, 1, 1.5):
            self.assertEqual(self.select(max_nodes=3, max_overlap=off), ([29, 28, 27], list(range(26, 9, -1)), []))
        run, _, near = self.select(max_nodes=3, max_overlap=0.5)
        self.assertEqual(run, [29, 14])  # 14 of 29 tips is under half; nothing of 10 tips or more is half of 14
        self.assertEqual(len(near), 18)
        tree, names, by_tips, support = tree_and_names()
        run, _, _, near = se.select_candidates(tree, names, support, "outgroup", 0.9, 4, 10, max_overlap=0)
        self.assertEqual([se._tips(c) for c in run], [B6_TIPS, A6_TIPS])  # no tip in common
        self.assertEqual({se._tips(c): se._tips(twin) for c, twin in near.items()}, {A_TIPS: A6_TIPS})


class TestNodeNames(unittest.TestCase):
    def test_names_follow_habitat_tree_whatever_the_child_order(self):
        xml_tree = Phylo.read(StringIO(ROOTED), "newick")
        # The same tree as the rooted file might hold it: the outgroup first, the b-clade before the a-clade.
        swapped = "(outgroup:0.0,(" + B6.format(s=[""] * 10) + "," + A6.format(s=[""] * 10) + "):0.3);"
        tree = Phylo.read(StringIO(swapped), "newick")
        names = se.name_like_habitat_tree(tree, xml_tree)
        expected = {se._tips(clade): name for clade, name in name_nodes(xml_tree).items()}
        self.assertEqual({se._tips(clade): name for clade, name in names.items()}, expected)
        self.assertEqual(expected[A6_TIPS], "N3")
        self.assertNotEqual(name_nodes(tree)[next(c for c in names if se._tips(c) == A6_TIPS)], "N3")

    def test_another_topology_is_refused(self):
        other = Phylo.read(StringIO("(((a1:1,a3:1):1,(a2:1,a4:1):1):1,outgroup:0);"), "newick")
        same_tips = Phylo.read(StringIO("(((a1:1,a2:1):1,(a3:1,a4:1):1):1,outgroup:0);"), "newick")
        self.assertIsNone(se.name_like_habitat_tree(other, same_tips))


class TestSubtree(unittest.TestCase):
    def test_original_outgroup_is_attached_at_its_distance_from_the_parent(self):
        tree, names, by_tips, _ = tree_and_names()
        before = tree.format("newick")
        subtree, outgroup = se.build_subtree(tree, by_tips[A_TIPS], se._parents(tree), "outgroup")
        self.assertEqual(outgroup, "outgroup")
        self.assertEqual(se._tips(subtree.root), A_TIPS | {"outgroup"})
        self.assertEqual(len(subtree.root.clades), 2)
        below, tip = subtree.root.clades
        self.assertAlmostEqual(below.branch_length, 0.02)           # the node keeps its own stem
        self.assertAlmostEqual(tip.branch_length, 0.05 + 0.3 + 0.0)  # A6's stem, the ingroup's, the outgroup's
        # Distances inside the subtree are the whole tree's.
        self.assertAlmostEqual(subtree.distance("a1", "a4"), tree.distance("a1", "a4"))
        self.assertEqual(tree.format("newick"), before)  # the tree it was cut from is left as it was

    def test_sister_outgroup_is_the_nearest_tip_of_the_sister_clade(self):
        tree, names, by_tips, _ = tree_and_names()
        parents = se._parents(tree)
        subtree, outgroup = se.build_subtree(tree, by_tips[A_TIPS], parents, "outgroup", "sister")
        self.assertIn(outgroup, ("a5", "a6"))
        self.assertAlmostEqual(subtree.root.clades[1].branch_length, 0.04)
        self.assertEqual(se._tips(subtree.root), A_TIPS | {outgroup})
        # b6 is further from B6's root than b5, but the a-clade's nearest tip to the ingroup root is 0.09 away.
        name, distance = se.sister_tip(tree, by_tips[A6_TIPS], parents, "outgroup")
        self.assertEqual((name, round(distance, 6)), ("b1", 0.08))

    def test_inputs_are_a_tree_and_a_one_record_fasta_and_are_not_rewritten(self):
        tree, names, by_tips, _ = tree_and_names()
        subtree, outgroup = se.build_subtree(tree, by_tips[A_TIPS], se._parents(tree), "outgroup")
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            se.write_inputs(tmp, "N4", subtree, outgroup, 1234)
            self.assertEqual((tmp / "N4.fasta").read_text(), ">outgroup\n" + "A" * 1234 + "\n")
            se.write_inputs(tmp, "N4_r2", subtree, outgroup, 1234)
            # One copy of the sequence on disk, under a name run_ecosim_batch does not take for an input.
            self.assertTrue(os.path.samefile(tmp / "N4.fasta", tmp / "N4_r2.fasta"))
            self.assertTrue(os.path.samefile(tmp / "N4.fasta", tmp / "sequence_outgroup.txt"))
            self.assertEqual(sorted(p.name for p in tmp.glob("*.fasta")), ["N4.fasta", "N4_r2.fasta"])
            written = Phylo.read(tmp / "N4.nwk", "newick")
            self.assertEqual(se._tips(written.root), A_TIPS | {"outgroup"})
            self.assertTrue(all(c.name is None for c in written.get_nonterminals()))
            for name in ("N4.fasta", "N4.nwk"):
                os.utime(tmp / name, (1, 1))
            se.write_inputs(tmp, "N4", subtree, outgroup, 1234)
            self.assertEqual([(tmp / n).stat().st_mtime for n in ("N4.fasta", "N4.nwk")], [1, 1])
            se.write_inputs(tmp, "N4", subtree, outgroup, 1300)  # another alignment length: a new FASTA
            self.assertGreater((tmp / "N4.fasta").stat().st_mtime, 1)
            self.assertEqual(len((tmp / "N4.fasta").read_text()), len(">outgroup\n") + 1301)
            self.assertEqual(len((tmp / "N4_r2.fasta").read_text()), len(">outgroup\n") + 1235)  # not written through
            self.assertEqual((tmp / "N4.nwk").stat().st_mtime, 1)


def result(ecotypes, **kwargs):
    with tempfile.TemporaryDirectory() as tmp:
        write_xml(Path(tmp) / "r.xml", ROOTED, ecotypes, **kwargs)
        return parse_ecosim_xml(Path(tmp) / "r.xml")




SAME = [["a1", "a2"], ["a3", "a4"], ["a5", "a6"]]
INGROUP = A6_TIPS | B6_TIPS


class TestScoring(unittest.TestCase):
    def setUp(self):
        self.baseline = result(ECOTYPES)

    def score(self, *runs, tips=A6_TIPS, support=0.97, baselines=None, **kwargs):
        """A node's row from runs with the given ecotypes (two identical runs when one is given)."""
        runs = runs * 2 if len(runs) == 1 else runs
        return se.score_node("N3", tips, support, 0.35, [result(run, **kwargs) for run in runs],
                             baselines or [self.baseline, self.baseline])

    def test_same_ecotypes_in_every_run_is_a_good_base(self):
        row = self.score(SAME)
        self.assertEqual((row["ecotype_count"], row["whole_tree_ecotypes_here"], row["whole_tree_ecotypes_cut"]), (3, 3, 0))
        self.assertEqual((row["adjusted_rand_index"], row["whole_tree_ecotypes_recovered"]), (1.0, 1.0))
        self.assertEqual((row["repeats"], row["repeat_ecotype_counts"], row["repeatability"]), (2, "3;3", 1.0))
        self.assertEqual(row["whole_tree_repeatability"], 1.0)
        self.assertAlmostEqual(row["npop_ci_share_of_tips"], 2 / 6)
        self.assertEqual(row["parent_run"], se.WHOLE_TREE)
        verdict, why = se.judge(row)
        self.assertEqual(verdict, "good")
        self.assertIn("same ecotypes as the whole-tree run", why)
        self.assertNotIn("Limits", why)

    def test_partial_agreement_is_usable_and_disagreement_poor(self):
        merged = [["a1", "a2", "a3", "a4"], ["a5", "a6"], ["b1", "b2", "b3", "b4"], ["b5", "b6"]]
        row = self.score(merged, tips=INGROUP, ci=(2, 6))  # two of the whole tree's five ecotypes as one
        self.assertAlmostEqual(row["whole_tree_ecotypes_recovered"], 3 / 5)
        self.assertAlmostEqual(row["adjusted_rand_index"], 0.7975, places=3)
        verdict, why = se.judge(row)
        self.assertEqual(verdict, "usable")
        self.assertIn("agree only partly with the whole-tree run", why)
        row = self.score([["a1", "a3", "a5"], ["a2", "a4", "a6"]])
        self.assertLess(row["adjusted_rand_index"], se.ARI_USABLE)
        verdict, why = se.judge(row)
        self.assertEqual(verdict, "poor")
        self.assertIn("depends on the base", why)

    def test_runs_that_disagree_with_each_other_are_poor(self):
        row = self.score(SAME, [["a1", "a3", "a5"], ["a2", "a4", "a6"]])
        self.assertEqual(row["repeat_ecotype_counts"], "3;2")
        self.assertLess(row["repeatability"], se.ARI_USABLE)
        verdict, why = se.judge(row)
        self.assertEqual(verdict, "poor")
        self.assertIn("no reproducible result", why)
        self.assertIn("ecotype counts 3, 2", why)

    def test_one_run_is_never_called_good(self):
        row = se.score_node("N3", A6_TIPS, 0.97, 0.35, [result(SAME)], [self.baseline])
        self.assertIsNone(row["repeatability"])
        verdict, why = se.judge(row)
        self.assertEqual(verdict, "usable")
        self.assertIn("run once", why)
        row = se.score_node("N3", A6_TIPS, 0.97, 0.35, [result(SAME)], [self.baseline], planned=2)
        self.assertIn("only one of the repeats gave a result", se.judge(row)[1])

    def test_no_fit_is_poor_and_no_result_is_poor(self):
        row = self.score(SAME, likelihood="-0.0000", criterion="1")
        self.assertIs(row["fit_ok"], False)
        self.assertEqual(se.judge(row)[0], "poor")
        # One repeat without a fit is enough.
        row = se.score_node("N3", A6_TIPS, 0.97, 0.35, [result(SAME), result(SAME, likelihood="-0.0000")], [self.baseline])
        self.assertIs(row["fit_ok"], False)
        row = se.score_node("N3", A6_TIPS, 0.97, 0.35, [], [self.baseline], planned=2)
        verdict, why = se.judge(row)
        self.assertEqual((verdict, row["repeats"]), ("poor", 2))
        self.assertIn("no result", why)

    def test_what_caps_a_fitted_agreeing_node_at_usable(self):
        for why, row in (("loosest tolerance", self.score(SAME, criterion="1")),
                         ("barely constrained", self.score(SAME, ci=(1, 6))),
                         ("no confidence interval", self.score(SAME, ci=None)),
                         ("has no width (3-3)", self.score(SAME, ci=(3, 3))),  # EcoSim's search stopped at once
                         ("but barely: likelihood 0.0002", self.score(SAME, likelihood="0.0002")),  # 2 of 10,000
                         ("at its ceiling", self.score(SAME, npop=6, ci=(5, 6))),
                         ("not well supported", self.score(SAME, support=0.75)),
                         ("no support value", self.score(SAME, support=None))):
            verdict, text = se.judge(row)
            self.assertEqual(verdict, "usable", why)
            self.assertIn(why, text)

    def test_node_inside_one_ecotype(self):
        tips = frozenset({"b1", "b2", "b3"})  # part of the whole tree's ecotype b1-b4
        row = self.score([["b1", "b2", "b3"]], tips=tips, ci=(1, 2))
        self.assertEqual((row["whole_tree_ecotypes_here"], row["whole_tree_ecotypes_cut"], row["adjusted_rand_index"]),
                         (1, 1, 1.0))
        verdict, why = se.judge(row)
        self.assertEqual(verdict, "usable")
        self.assertIn("nothing to demarcate", why)
        self.assertIn("reach outside this node", why)
        split = self.score([["b1"], ["b2"], ["b3"]], tips=tips, ci=(1, 2))
        self.assertEqual(se.judge(split)[0], "poor")  # one ecotype from the whole tree, three from here

    def test_whole_tree_run_without_a_fit_is_no_yardstick(self):
        row = self.score([["a1", "a3", "a5"], ["a2", "a4", "a6"]])
        verdict, why = se.judge(row, baseline_fit_ok=False)
        self.assertEqual(verdict, "usable")
        self.assertIn("not counted", why)

    def test_whole_tree_runs_that_disagree_are_no_yardstick(self):
        other = result([["a1", "a3", "a5"], ["a2", "a4", "a6"], ["b1", "b2", "b3", "b4", "b5", "b6"]])
        row = self.score(SAME, baselines=[self.baseline, other])
        self.assertLess(row["whole_tree_repeatability"], se.ARI_USABLE)
        self.assertLess(row["adjusted_rand_index"], se.ARI_USABLE)  # the mean over both whole-tree runs
        verdict, why = se.judge(row)
        self.assertEqual(verdict, "usable")
        self.assertIn("whole-tree runs disagree with each other about these tips", why)
        self.assertNotIn("Against", why)

    def test_agreement_is_read_against_the_whole_trees_own_repeatability(self):
        merged = [["a1", "a2", "a3", "a4"], ["a5", "a6"], ["b1", "b2", "b3", "b4"], ["b5", "b6"]]
        row = self.score(ECOTYPES, tips=INGROUP, ci=(2, 6), baselines=[self.baseline, result(merged)])
        self.assertAlmostEqual(row["whole_tree_repeatability"], 0.7975, places=3)
        self.assertGreater(row["adjusted_rand_index"], row["whole_tree_repeatability"])  # (1 + 0.80) / 2
        verdict, why = se.judge(row)
        self.assertEqual(verdict, "usable")
        self.assertIn("as well as those agree with each other", why)

    def pair(self, **second):
        """A node's row from two runs with the same ecotypes: the first fits well (npop 3, interval 2-4,
        1.50x, likelihood 0.5), the second differs as given."""
        return se.score_node("N3", A6_TIPS, 0.97, 0.35, [result(SAME), result(SAME, **second)], [self.baseline] * 2)

    def test_repeats_are_reported_as_an_envelope_with_every_runs_values(self):
        row = self.pair(npop=4, ci=(3, 5), criterion="2", likelihood="0.0200")
        self.assertEqual((row["npop"], row["npop_min"], row["npop_max"]), (3, 3, 4))  # npop stays the first run's
        self.assertEqual((row["npop_low"], row["npop_high"]), (2, 5))  # the lowest low, the highest high
        self.assertAlmostEqual(row["npop_ci_share_of_tips"], 3 / 6)
        self.assertEqual((row["criterion"], row["likelihood"]), ("2.00x", "0.0200"))  # the loosest, the lowest
        self.assertEqual((row["repeat_npop"], row["repeat_npop_low"], row["repeat_npop_high"]), ("3;4", "2;3", "4;5"))
        self.assertEqual((row["repeat_criterion"], row["repeat_likelihood"]), ("1.50x;2.00x", "0.5000;0.0200"))
        verdict, why = se.judge(row)
        self.assertEqual(verdict, "good")
        self.assertIn("fitted in every run (the runs gave 1.50x with likelihood 0.5000, 2.00x with likelihood 0.0200)", why)
        self.assertIn("npop interval 2-5 over the 2 runs' intervals (2-4, 3-5)", why)
        # The order of the runs does not change the envelope, only which run npop is taken from.
        swapped = se.score_node("N3", A6_TIPS, 0.97, 0.35, [result(SAME, npop=4, ci=(3, 5), criterion="2",
                                                                   likelihood="0.0200"), result(SAME)], [self.baseline])
        for name in ("npop_min", "npop_max", "npop_low", "npop_high", "criterion", "likelihood"):
            self.assertEqual(swapped[name], row[name], name)
        self.assertEqual((swapped["npop"], swapped["repeat_criterion"]), (4, "2.00x;1.50x"))

    def test_one_run_has_the_same_values_in_every_form(self):
        row = se.score_node("N3", A6_TIPS, 0.97, 0.35, [result(SAME)], [self.baseline])
        self.assertEqual((row["npop"], row["npop_min"], row["npop_max"], row["npop_low"], row["npop_high"]), (3, 3, 3, 2, 4))
        self.assertEqual((row["repeat_npop"], row["repeat_npop_low"], row["repeat_npop_high"]), ("3", "2", "4"))
        self.assertEqual((row["criterion"], row["repeat_criterion"], row["likelihood"], row["repeat_likelihood"]),
                         ("1.50x", "1.50x", "0.5000", "0.5000"))

    def test_the_worst_run_decides_not_the_first(self):
        # In each case the first run alone would be a good base.
        self.assertEqual(se.judge(self.pair())[0], "good")
        for why, second in (("loosest tolerance (5.00x) in at least one run", dict(criterion="1")),
                            ("barely in at least one run", dict(likelihood="0.0002")),
                            ("the lowest likelihood is 0.0002", dict(likelihood="0.0002")),
                            ("no confidence interval for npop in 1 of 2 runs", dict(ci=None)),
                            ("has no width (3-3) in 1 of 2 runs", dict(ci=(3, 3))),
                            ("barely constrained (interval 2-6 over the 2 runs' intervals (2-4, 5-6)", dict(ci=(5, 6))),
                            ("at its ceiling in at least one run (6 for 6 tips", dict(npop=6, ci=(3, 4)))):
            row = self.pair(**second)
            verdict, text = se.judge(row)
            self.assertEqual(verdict, "usable", why)
            self.assertIn(why, text)
            self.assertEqual(row["npop"], 3)
        row = self.pair(ci=None)
        self.assertEqual((row["npop_low"], row["npop_high"], row["repeat_npop_low"], row["repeat_npop_high"]),
                         (2, 4, "2;", "4;"))  # the run without an interval keeps its place in the lists
        row = self.pair(likelihood="-0.0000")
        self.assertEqual((row["fit_ok"], row["likelihood"], se.judge(row)[0]), (False, "-0.0000", "poor"))

    def test_loosest_tolerance_goes_by_the_factor(self):
        self.assertEqual(se._loosest(["1.50x", "5.00x", "2.00x"]), "5.00x")
        self.assertEqual(se._loosest(["1.05x", None, "1.10x"]), "1.10x")
        self.assertEqual(se._loosest([None, "7"]), "7")  # a value EcoSim's labels do not cover: as it is
        self.assertIsNone(se._loosest([None]))

    def test_parent_run_is_compared_too(self):
        mine = result([["a1", "a2"], ["a3", "a4"]])
        parent = result([["a1", "a2", "a3", "a4"], ["a5", "a6"]])
        row = se.score_node("N4", A_TIPS, 1.0, 0.4, [mine, mine], [self.baseline], "N3", [parent])
        self.assertEqual((row["parent_run"], row["parent_ecotypes_here"]), ("N3", 1))
        self.assertEqual(row["adjusted_rand_index"], 1.0)
        self.assertEqual(row["parent_adjusted_rand_index"], 0.0)
        verdict, why = se.judge(row)
        self.assertEqual(verdict, "poor")
        self.assertIn("the run at N3", why)


class TestRun(Folder):
    def test_outputs(self):
        path, runner = self.run_step()
        self.assertEqual(path, self.out / "subtree_ecosim_summary.md")
        self.assertEqual(sorted(runner.ran), ["N3", "N3_r2", "N4", "N4_r2", "N8", "N8_r2", "whole_tree_r2"])
        self.assertEqual(len(runner.calls), 1)
        rows = self.rows()
        self.assertEqual(list(rows), ["N8", "N3", "N4"])  # the largest first, of two as large the one nearer the root
        with open(self.out / "subtree_ecosim_nodes.csv", newline="") as f:
            self.assertEqual(tuple(next(csv.reader(f))), se.COLUMNS)
        n3 = rows["N3"]
        self.assertEqual((n3["support"], n3["tips"], n3["status"], n3["outgroup"]), ("0.970", "6", "run", "outgroup"))
        self.assertEqual((n3["npop"], n3["npop_low"], n3["npop_high"], n3["ecotype_count"]), ("3", "2", "4", "3"))
        self.assertEqual((n3["adjusted_rand_index"], n3["whole_tree_ecotypes_recovered"]), ("1.0000", "1.0000"))
        self.assertEqual((n3["repeats"], n3["repeat_ecotype_counts"], n3["repeatability"]), ("2", "3;3", "1.0000"))
        self.assertEqual(n3["whole_tree_repeatability"], "1.0000")
        self.assertEqual((n3["criterion"], n3["fit_ok"], n3["seconds"], n3["verdict"]), ("1.50x", "True", "1.5", "good"))
        self.assertEqual(n3["result_file"], "subtree_ecosim/N3_results.xml")
        self.assertEqual((rows["N4"]["parent_run"], rows["N3"]["parent_run"]), ("N3", "whole_tree"))
        # N8: the whole tree's ecotype b1-b4 and b5-b6, with an npop interval 2-4 of 6 tips.
        self.assertEqual((rows["N8"]["ecotype_count"], rows["N8"]["verdict"]), ("2", "good"))
        for stem in ("N3", "N3_r2", "N4", "N8", "whole_tree_r2"):
            self.assertTrue((self.out / "subtree_ecosim" / f"{stem}_results.xml").exists())
        # Nothing of the step sits beside the pipeline's own result files.
        self.assertEqual([p.name for p in self.out.glob("*.xml")], [FULL_CORE_XML])
        labelled = Phylo.read(self.out / "subtree_ecosim_nodes.nwk", "newick")
        named = {se._tips(c): c.name for c in labelled.get_nonterminals()}
        self.assertEqual((named[A6_TIPS], named[A_TIPS], named[B6_TIPS]), ("N3", "N4", "N8"))
        self.assertAlmostEqual(labelled.distance("a1", "b6"), Phylo.read(StringIO(ROOTED), "newick").distance("a1", "b6"))
        summary = path.read_text()
        for text in ("3 good, 0 usable, 0 poor", "| N3 |", "## Confidence", "Of 10 internal nodes",
                     "The 2 whole-tree runs gave 5, 5 ecotypes"):
            self.assertIn(text, summary)
        self.assertIn("7 EcoSim run(s) expected: 3 node(s) x 2 repeat(s), the whole tree 1 more time(s)", self.log)

    def test_each_run_gets_the_subtree_the_outgroup_and_the_alignment_length(self):
        self.run_step(repeats=1)
        inputs = self.out / "subtree_ecosim" / "inputs"
        self.assertEqual(sorted(p.name for p in inputs.iterdir()),
                         ["N3.fasta", "N3.nwk", "N4.fasta", "N4.nwk", "N8.fasta", "N8.nwk", "sequence_outgroup.txt"])
        self.assertEqual((inputs / "N4.fasta").read_text(), ">outgroup\n" + "A" * 1000 + "\n")
        self.assertEqual(se._tips(Phylo.read(inputs / "N4.nwk", "newick").root), A_TIPS | {"outgroup"})

    def test_one_run_each_is_never_good(self):
        _, runner = self.run_step(repeats=1)
        self.assertEqual(sorted(runner.ran), ["N3", "N4", "N8"])
        self.assertEqual({row["verdict"] for row in self.rows().values()}, {"usable"})
        self.assertIn("run once", self.rows()["N3"]["why"])

    def test_cap_and_failed_runs(self):
        path, runner = self.run_step(FakeEcoSim(fail={"N8", "N8_r2", "N3_r2"}), max_nodes=2)
        rows = self.rows()
        self.assertEqual(sorted(runner.ran), ["N3", "N3_r2", "N8", "N8_r2", "whole_tree_r2"])
        self.assertEqual(rows["N4"]["status"], "not run: over the cap of 2 nodes")
        self.assertEqual((rows["N4"]["verdict"], rows["N4"]["tips"], rows["N4"]["support"]), ("", "4", "1.000"))
        self.assertEqual((rows["N8"]["status"], rows["N8"]["verdict"], rows["N8"]["result_file"]), ("run", "poor", ""))
        self.assertIn("no result", rows["N8"]["why"])
        self.assertEqual((rows["N3"]["verdict"], rows["N3"]["repeat_ecotype_counts"]), ("usable", "3"))
        self.assertIn("only one of the repeats gave a result", rows["N3"]["why"])
        self.assertIn("Candidates not run", path.read_text())
        self.assertIn("N4 (4 tips)", path.read_text())

    def test_near_duplicate_is_listed_and_not_run(self):
        # N4 holds 4 of N3's 6 tips: a near-duplicate once the limit is below 0.67.
        path, runner = self.run_step(max_overlap=0.6)
        self.assertEqual(sorted(runner.ran), ["N3", "N3_r2", "N8", "N8_r2", "whole_tree_r2"])
        rows = self.rows()
        self.assertEqual(list(rows), ["N8", "N3", "N4"])
        self.assertEqual(rows["N4"]["status"], "not run: nearly the same tips as N3")
        self.assertEqual((rows["N4"]["verdict"], rows["N4"]["tips"], rows["N4"]["npop"]), ("", "4", ""))
        summary = path.read_text()
        for text in ("Near-duplicates not run (1): N4 (4 tips, 67% shared with N3)", "--max-overlap 1",
                     "not a finding that it would give the same result", "3 are candidates, 2 were run",
                     "shares more than 60% of its tips"):
            self.assertIn(text, summary)
        self.assertNotIn("over the cap of", summary)
        self.assertIn("1 passed over as nearly the same tips", self.log)
        self.assertIn("N4: 4 tips, not run: 67% of its tips shared with N3", self.log)
        # It does not take a place under the cap, and is not called over the cap either.
        _, runner = self.run_step(max_overlap=0.6, max_nodes=2, repeats=1)
        self.assertEqual(sorted(runner.ran), ["N3", "N8"])
        self.assertEqual(self.rows()["N4"]["status"], "not run: nearly the same tips as N3")
        # With N3 over the cap there is no chosen node that N4 repeats.
        path, _ = self.run_step(max_overlap=0.6, max_nodes=1, repeats=1)
        self.assertEqual({n: r["status"] for n, r in self.rows().items()},
                         {"N8": "run", "N3": "not run: over the cap of 1 nodes", "N4": "not run: over the cap of 1 nodes"})
        self.assertNotIn("Near-duplicates", path.read_text())
        # Switched off: every candidate is run, and the summary says nothing of a limit.
        for off in (1, None):
            path, runner = self.run_step(max_overlap=off, repeats=1)
            self.assertEqual(sorted(runner.ran), ["N3", "N4", "N8"])
            self.assertNotIn("passing over", path.read_text())

    def test_repeats_are_written_as_an_envelope_and_per_run(self):
        second = dict(npop=4, ci=(3, 5), criterion="2", likelihood="0.0200")
        path, _ = self.run_step(FakeEcoSim(settings={"N3_r2": second}))
        row = self.rows()["N3"]
        self.assertEqual((row["npop"], row["npop_min"], row["npop_max"], row["npop_low"], row["npop_high"]),
                         ("3", "3", "4", "2", "5"))
        self.assertEqual((row["criterion"], row["likelihood"], row["fit_ok"]), ("2.00x", "0.0200", "True"))
        self.assertEqual((row["repeat_npop"], row["repeat_npop_low"], row["repeat_npop_high"], row["repeat_criterion"],
                          row["repeat_likelihood"]), ("3;4", "2;3", "4;5", "1.50x;2.00x", "0.5000;0.0200"))
        self.assertEqual(row["result_file"], "subtree_ecosim/N3_results.xml")
        summary = path.read_text()
        self.assertIn("| 3, 4 (2-5) | 2.00x, likelihood 0.0200, fit_ok True |", summary)
        self.assertIn("by their worst case", summary)
        self.assertNotIn("first run's", summary)
        # The columns there were before are where they were; the new ones follow them.
        self.assertEqual(se.COLUMNS.index("result_file"), 32)
        self.assertEqual(se.COLUMNS[33:], ("npop_min", "npop_max", "repeat_npop", "repeat_npop_low", "repeat_npop_high",
                                           "repeat_criterion", "repeat_likelihood"))
        # A run that left no result has no entry: the lists go with repeat_ecotype_counts.
        (self.out / "subtree_ecosim" / "N3_results.xml").unlink()  # the first run's result is kept between calls
        self.run_step(FakeEcoSim(fail={"N3"}, settings={"N3_r2": second}))
        row = self.rows()["N3"]
        self.assertEqual((row["repeat_ecotype_counts"], row["repeat_npop"], row["npop"], row["criterion"]),
                         ("3", "4", "4", "2.00x"))

    def test_disagreeing_subtree_is_poor(self):
        odd = [["a1", "a3", "a5"], ["a2", "a4", "a6"]]
        self.run_step(FakeEcoSim(regroup={"N3": odd, "N3_r2": odd}))
        rows = self.rows()
        self.assertEqual((rows["N3"]["verdict"], rows["N8"]["verdict"]), ("poor", "good"))
        self.assertIn("depends on the base", rows["N3"]["why"])
        # N4 agrees with the whole tree but not with the runs at its parent N3.
        self.assertEqual((rows["N4"]["adjusted_rand_index"], rows["N4"]["verdict"]), ("1.0000", "poor"))
        self.assertIn("the run at N3", rows["N4"]["why"])

    def test_subtree_whose_repeats_disagree_is_poor(self):
        self.run_step(FakeEcoSim(regroup={"N3_r2": [["a1", "a3", "a5"], ["a2", "a4", "a6"]]}))
        row = self.rows()["N3"]
        self.assertEqual((row["verdict"], row["repeat_ecotype_counts"]), ("poor", "3;2"))
        self.assertIn("no reproducible result", row["why"])

    def test_whole_tree_that_is_not_reproducible_is_said(self):
        path, _ = self.run_step(FakeEcoSim(regroup={"whole_tree_r2": [sorted(INGROUP)]}))
        self.assertIn("The 2 whole-tree runs gave 5, 1 ecotypes", path.read_text())
        self.assertIn("itself not reproducible", path.read_text())
        row = self.rows()["N3"]
        self.assertEqual(row["verdict"], "usable")
        self.assertIn("was not counted", row["why"])

    def test_thresholds_can_be_changed(self):
        _, runner = self.run_step(min_support=0.75, max_nodes=None, repeats=1)
        self.assertEqual(sorted(runner.ran), ["N3", "N4", "N8", "N9"])
        self.assertIn("not well supported (0.80)", self.rows()["N9"]["why"])  # run, but never called good
        _, runner = self.run_step(min_tips=6, repeats=1)
        self.assertEqual(sorted(runner.ran), ["N3", "N8"])
        # What the wider run left for N4 and N9 is gone, so the next batch does not run them again.
        self.assertFalse(list((self.out / "subtree_ecosim").glob("N4*")) + list((self.out / "subtree_ecosim").glob("N9*")))
        self.assertFalse(list((self.out / "subtree_ecosim" / "inputs").glob("N4*")))

    def test_both_outgroups(self):
        _, runner = self.run_step(outgroup_mode="both", max_nodes=1)
        self.assertEqual(sorted(runner.ran), ["N8", "N8_r2", "N8_sister", "whole_tree_r2"])
        self.assertIn("4 EcoSim run(s) expected", self.log)
        row = self.rows()["N8"]
        self.assertEqual((row["outgroup"], row["sister_outgroup"]), ("outgroup", "a1"))
        self.assertEqual((row["sister_ecotype_count"], row["sister_adjusted_rand_index"], row["sister_same_binning"]),
                         ("2", "1.0000", "True"))
        fasta = self.out / "subtree_ecosim" / "inputs" / "N8_sister.fasta"
        self.assertTrue(fasta.read_text().startswith(">a1\n"))
        _, runner = self.run_step(outgroup_mode="sister", max_nodes=1, repeats=1)
        self.assertEqual(runner.ran, ["N8"])
        self.assertEqual(self.rows()["N8"]["outgroup"], "a1")

    def test_dry_run_runs_and_writes_nothing(self):
        path, runner = self.run_step(dry_run=True)
        self.assertIsNone(path)
        self.assertEqual(runner.calls, [])
        self.assertFalse((self.out / "subtree_ecosim").exists())
        self.assertFalse((self.out / "subtree_ecosim_nodes.csv").exists())
        self.assertIn("3 candidate node(s)", self.log)
        self.assertIn("7 EcoSim run(s) expected", self.log)

    def test_whole_tree_is_run_again_on_request_and_replaces_the_folders_result(self):
        # The folder's whole-tree result has other ecotypes than a new run will give.
        write_xml(self.out / FULL_CORE_XML, ROOTED, [[t] for eco in ECOTYPES for t in eco], version="2.1.7")
        path, runner = self.run_step(refresh_baseline="always", max_nodes=1)
        self.assertEqual(sorted(runner.ran), ["N8", "N8_r2", "whole_tree", "whole_tree_r2"])
        self.assertEqual(self.rows()["N8"]["adjusted_rand_index"], "1.0000")
        self.assertIn("subtree_ecosim/whole_tree_results.xml, subtree_ecosim/whole_tree_r2_results.xml", path.read_text())
        self.assertNotIn(f"Whole-tree run(s): {FULL_CORE_XML}", path.read_text())
        self.run_step(refresh_baseline="never", max_nodes=1, repeats=1)
        self.assertEqual(self.rows()["N8"]["whole_tree_ecotypes_here"], "6")

    def test_result_of_another_ecosim_version_is_replaced_by_default(self):
        jar_version = se._jar_version
        self.addCleanup(setattr, se, "_jar_version", jar_version)
        se._jar_version = lambda jar: "9.9"
        path, runner = self.run_step(refresh_baseline="auto", max_nodes=1, repeats=1, ecosim_jar=__file__)
        self.assertEqual(sorted(runner.ran), ["N8", "whole_tree"])
        self.assertIn("saved by EcoSim 2.1.8, and the subtrees are run with 9.9", path.read_text())
        se._jar_version = lambda jar: "2.1.8"
        _, runner = self.run_step(refresh_baseline="auto", max_nodes=1, repeats=1, ecosim_jar=__file__)
        self.assertEqual(runner.ran, ["N8"])

    def test_whole_tree_run_without_fit_is_said_and_not_counted(self):
        write_xml(self.out / FULL_CORE_XML, ROOTED, [[t] for eco in ECOTYPES for t in eco], likelihood="-0.0000")
        path, _ = self.run_step()
        self.assertEqual({row["verdict"] for row in self.rows().values()}, {"usable"})
        self.assertIn("found no fit", path.read_text())

    def test_without_support_values_nothing_qualifies_unless_asked(self):
        (self.out / "full_core_tree_support.nwk").unlink()
        path, runner = self.run_step()
        self.assertEqual(runner.calls, [])
        self.assertIn("No node was run", path.read_text())
        self.assertIn("--min-support 0", self.log)
        _, runner = self.run_step(min_support=0, repeats=1)
        self.assertEqual(sorted(runner.ran), ["N3", "N4", "N8", "N9"])
        self.assertEqual(self.rows()["N3"]["support"], "")

    def test_falls_back_to_the_tree_in_the_xml(self):
        (self.out.parent / "rerooted_trees" / "Species name.nwk").unlink()
        path, runner = self.run_step(repeats=1)
        self.assertEqual(sorted(runner.ran), ["N3", "N4", "N8"])
        self.assertIn("five decimals", path.read_text())
        # A rooted file that is another tree is not used either.
        (self.out.parent / "rerooted_trees" / "Species name.nwk").write_text("((a1:1,a2:1):1,outgroup:0);")
        path, runner = self.run_step(repeats=1)
        self.assertEqual(sorted(runner.ran), ["N3", "N4", "N8"])

    def test_skipped_without_the_whole_tree_run(self):
        (self.out / "subtree_ecosim_nodes.csv").write_text("from an earlier run")
        (self.out / FULL_CORE_XML).unlink()
        path, runner = self.run_step()
        self.assertIsNone(path)
        self.assertEqual(runner.calls, [])
        self.assertFalse((self.out / "subtree_ecosim_nodes.csv").exists())
        self.assertIn("skipped", self.log)

    def test_runner_gets_the_ecosim_settings_and_timings_are_passed_on(self):
        timed = []
        _, runner = self.run_step(ecosim_jar="x.jar", ecosim_dir="tools/intel", memory_gb=3, threads=2, repeats=1,
                                  on_timed=lambda name, seconds: timed.append((name, seconds)))
        self.assertEqual(runner.calls, [{"ecosim_jar": "x.jar", "ecosim_dir": "tools/intel", "memory_gb": 3, "threads": 2}])
        self.assertEqual(sorted(timed), [("N3.fasta", 1.5), ("N4.fasta", 1.5), ("N8.fasta", 1.5)])


if __name__ == "__main__":
    unittest.main()
