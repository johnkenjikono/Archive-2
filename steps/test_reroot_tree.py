"""Run from the repo root: python -m unittest steps.test_reroot_tree"""
import contextlib
import io
import tempfile
import unittest
from pathlib import Path

from Bio import Phylo

from steps.reroot_tree import map_branch_support, read_branch_support, reroot_tree_by_first_fasta

# As the tree builder writes it: unrooted, the outgroup three nodes in, each value on the node at the end of
# its branch that is away from the file's own root.
UNROOTED = ("((A:1,B:1)0.91:1,(C:1,D:1)0.82:1,"
            "((outgroup:1,E:1)0.73:1,(F:1,G:1)0.64:1)0.55:1);")


def support_by_tips(tree, mapped):
    return {"".join(sorted(t.name[0] for t in clade.get_terminals())): value for clade, value in mapped.items()}


class RootedTreeTest(unittest.TestCase):
    """Step 6 must hand EcoSim the branch lengths the tree was built with."""

    def test_the_rooted_tree_keeps_the_short_branches_of_a_double_precision_tree(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        folder = Path(tmp.name)
        (folder / "sorted.fasta").write_text(">outgroup\nACGT\n>a\nACGA\n>b\nACGC\n>c\nAGGA\n")
        (folder / "unrooted.nwk").write_text(
            "((a:0.000050287,b:0.000000005)0.916:0.000000006,c:0.000100550,outgroup:0.052583748);\n")
        with contextlib.redirect_stdout(io.StringIO()):
            rooted = reroot_tree_by_first_fasta(str(folder / "sorted.fasta"), str(folder / "unrooted.nwk"),
                                                str(folder / "rooted.nwk"))
        self.assertTrue(rooted)
        text = (folder / "rooted.nwk").read_text()
        # Five decimals would write the three shortest as 0.00005, 0.00000 and 0.00000.
        for length in ("0.0000502870", "0.0000000050", "0.0000000060", "0.0001005500"):
            self.assertIn(f":{length}", text)
        self.assertNotRegex(text, r"\d[eE]-?\d")  # no exponent notation, whatever the Biopython version
        leaves = {leaf.name: leaf.branch_length for leaf in Phylo.read(folder / "rooted.nwk", "newick").get_terminals()}
        self.assertEqual(leaves["b"], 5e-9)


class BranchSupportTest(unittest.TestCase):
    """A support value is its branch's, so it must follow the branch's split of the leaves through rerooting."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        (self.folder / "unrooted.nwk").write_text(UNROOTED + "\n")
        self.support_tree = Phylo.read(self.folder / "unrooted.nwk", "newick")

    def rerooted(self):
        (self.folder / "sorted.fasta").write_text(">outgroup\nACGT\n")
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertTrue(reroot_tree_by_first_fasta(str(self.folder / "sorted.fasta"),
                                                       str(self.folder / "unrooted.nwk"),
                                                       str(self.folder / "rooted.nwk")))
        return Phylo.read(self.folder / "rooted.nwk", "newick")

    def test_values_follow_their_branches_onto_the_tree_rooted_on_the_outgroup(self):
        tree = self.rerooted()
        # Rerooting turned the path from the file's root to the outgroup over: the nodes on it now have
        # other leaves below them, and come in another order.
        self.assertEqual([len(c.get_terminals()) for c in tree.get_nonterminals()], [8, 7, 6, 4, 2, 2, 2])
        self.assertEqual([len(c.get_terminals()) for c in self.support_tree.get_nonterminals()], [8, 2, 2, 4, 2, 2])
        self.assertEqual(support_by_tips(tree, map_branch_support(tree, self.support_tree)), {
            "AB": 0.91, "CD": 0.82, "FG": 0.64,
            # The branch that split {outgroup, E} from the rest, read from its other end.
            "ABCDFG": 0.73,
            # The file has 0.55 on the node above outgroup, E, F and G; below the new root that branch has
            # A, B, C and D under it.
            "ABCD": 0.55,
        })

    def test_the_root_and_the_outgroup_branch_have_no_value(self):
        tree = self.rerooted()
        mapped = map_branch_support(tree, self.support_tree)
        self.assertNotIn(tree.root, mapped)
        ingroup = next(c for c in tree.root.clades if not c.is_terminal())
        self.assertEqual(len(ingroup.get_terminals()), 7)
        self.assertNotIn(ingroup, mapped)  # its branch is the outgroup's own, which every tree has
        self.assertFalse(any(clade.is_terminal() for clade in mapped))

    def test_a_root_inside_a_branch_gives_both_halves_that_branch_s_value(self):
        tree = Phylo.read(io.StringIO("((outgroup:1,E:1):0.5,((F:1,G:1):1,((A:1,B:1):1,(C:1,D:1):1):1):0.5);"), "newick")
        mapped = support_by_tips(tree, map_branch_support(tree, self.support_tree))
        self.assertEqual(mapped, {"Eo": 0.73, "ABCDFG": 0.73, "FG": 0.64, "ABCD": 0.55, "AB": 0.91, "CD": 0.82})

    def test_a_branch_the_support_tree_does_not_have_gets_nothing(self):
        # (E,F) is not a clade of the support tree; the branches around it that both trees share keep theirs.
        tree = Phylo.read(io.StringIO("(outgroup:1,((E:1,F:1):1,(G:1,((A:1,B:1):1,(C:1,D:1):1):1):1):1);"), "newick")
        mapped = support_by_tips(tree, map_branch_support(tree, self.support_tree))
        self.assertEqual(mapped, {"AB": 0.91, "CD": 0.82, "ABCD": 0.55})
        self.assertEqual(read_branch_support(tree, self.folder / "unrooted.nwk", same_topology=True), {})

    def test_trees_with_other_leaves_are_not_matched(self):
        tree = Phylo.read(io.StringIO("(outgroup:1,((A:1,B:1):1,(C:1,D:1):1):1);"), "newick")
        self.assertEqual(map_branch_support(tree, self.support_tree), {})
        self.assertEqual(read_branch_support(tree, self.folder / "missing.nwk"), {})

    def test_node_labels_the_rooted_tree_carries_are_not_used(self):
        tree = Phylo.read(io.StringIO(
            "(outgroup:1,(E:1,((F:1,G:1)0.11:1,((A:1,B:1)0.22:1,(C:1,D:1)0.33:1)0.44:1)0.66:1)0.77:1);"), "newick")
        mapped = support_by_tips(tree, map_branch_support(tree, self.support_tree))
        self.assertEqual(mapped, {"FG": 0.64, "AB": 0.91, "CD": 0.82, "ABCD": 0.55, "ABCDFG": 0.73})

    def test_labels_that_are_not_proportions_are_not_shown_as_sh_like_support(self):
        # Bootstrap percentages from another program would be drawn as "91.00, strong" under an SH-like title.
        tree = self.rerooted()
        percent = UNROOTED.replace("0.91", "91").replace("0.82", "82").replace("0.73", "73")
        (self.folder / "percent.nwk").write_text(percent + "\n")
        with contextlib.redirect_stdout(io.StringIO()) as said:
            self.assertEqual(read_branch_support(tree, self.folder / "percent.nwk"), {})
        self.assertIn("outside 0-1", said.getvalue())
        self.assertEqual(len(read_branch_support(tree, self.folder / "unrooted.nwk")), 5)

    def test_a_leaf_name_used_twice_maps_nothing(self):
        # With two leaves called F, {F} and {F, F} are one set of names: (F,F) would take a split's value.
        twice = UNROOTED.replace("G:", "F:")
        tree = Phylo.read(io.StringIO("(outgroup:1,(E:1,((F:1,F:1):1,((A:1,B:1):1,(C:1,D:1):1):1):1):1);"), "newick")
        self.assertEqual(map_branch_support(tree, Phylo.read(io.StringIO(twice), "newick")), {})


if __name__ == "__main__":
    unittest.main()
