"""Run from the repo root: python -m unittest steps.test_reroot_tree"""
import contextlib
import io
import tempfile
import unittest
from pathlib import Path

from Bio import Phylo

from steps.reroot_tree import reroot_tree_by_first_fasta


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


if __name__ == "__main__":
    unittest.main()
