"""Run from the repo root: python -m unittest steps.test_run_trees
The first tests use a stand-in tree builder and need nothing installed. The last one builds a toy tree with
the real VeryFastTree/FastTree and skips when neither is installed."""
import contextlib
import io
import random
import tempfile
import unittest
from pathlib import Path

from Bio import Phylo

from steps.run_trees import find_fasttree_executable, make_trees_batch

# Stands in for FastTree. Of the options make_trees_batch may pass, these are the ones FastTree and
# VeryFastTree both list in their help; like the real programs, the stand-in exits on any other.
STAND_IN = """#!/bin/sh
for option in "$@"; do
  case "$option" in
    -nt|-gtr|-gamma|-nosupport|-fastest) ;;
    -*) echo "Unknown or incorrect use of option $option" >&2; exit 1 ;;
  esac
done
echo "(a:0.1,b:0.1,c:0.1);"
"""


def toy_alignment(genomes=9, length=400, seed=1):
    """Sequences that differ from a common ancestor at a growing number of sites."""
    rng = random.Random(seed)
    ancestor = [rng.choice("ACGT") for _ in range(length)]
    alignment = {}
    for i in range(genomes):
        sequence = list(ancestor)
        for site in rng.sample(range(length), 20 + 5 * i):
            sequence[site] = rng.choice("ACGT")
        alignment[f"g{i}"] = "".join(sequence)
    return alignment


class FastModeTest(unittest.TestCase):
    """make_trees_batch(stable_mode=False), which is `python steps/run_trees.py --fast`."""

    def build(self, alignment, builder=None, **mode):
        """One tree for alignment; returns (the tree file, what make_trees_batch printed)."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        folder = Path(tmp.name)
        (folder / "fastas").mkdir()
        (folder / "fastas" / "toy.fasta").write_text("".join(f">{name}\n{seq}\n" for name, seq in alignment.items()))
        if builder is None:
            builder = folder / "FastTree"
            builder.write_text(STAND_IN)
            builder.chmod(0o755)
        log = io.StringIO()
        with contextlib.redirect_stdout(log):
            make_trees_batch(final_folder=str(folder / "fastas"), tree_folder=str(folder / "trees"),
                             fasttree_exe=str(builder), threads=1, **mode)
        return folder / "trees" / "toy_tree.nwk", log.getvalue()

    def test_fast_mode_passes_only_options_the_builder_knows(self):
        tree, log = self.build({"a": "ACGT", "b": "ACGA", "c": "AGGA"}, stable_mode=False)
        self.assertTrue(tree.exists() and tree.stat().st_size > 0, log)

    def test_stable_mode_builds_a_tree(self):
        tree, log = self.build({"a": "ACGT", "b": "ACGA", "c": "AGGA"}, stable_mode=True)
        self.assertTrue(tree.exists() and tree.stat().st_size > 0, log)

    def test_fast_mode_builds_a_tree_with_the_installed_builder(self):
        try:
            builder = find_fasttree_executable()
        except FileNotFoundError:
            self.skipTest("neither VeryFastTree nor FastTree is installed")
        alignment = toy_alignment()
        tree, log = self.build(alignment, builder=builder, stable_mode=False)
        self.assertTrue(tree.exists() and tree.stat().st_size > 0, log)
        leaves = sorted(leaf.name for leaf in Phylo.read(tree, "newick").get_terminals())
        self.assertEqual(leaves, sorted(alignment))


if __name__ == "__main__":
    unittest.main()
