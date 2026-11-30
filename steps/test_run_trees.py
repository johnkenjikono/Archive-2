"""Run from the repo root: python -m unittest steps.test_run_trees
Most tests use a stand-in tree builder and need nothing installed. Two build a toy tree with the real
VeryFastTree/FastTree and skip when it is not installed."""
import contextlib
import io
import random
import tempfile
import unittest
from pathlib import Path

from Bio import Phylo

from steps.run_trees import double_precision_route, find_fasttree_executable, make_trees_batch, tree_precision

# Stands in for FastTree. Of the options make_trees_batch may pass, these are the ones FastTree and
# VeryFastTree both list in their help; like the real programs, the stand-in exits on any other. Asked for
# its help, it names itself as a FastTree compiled in double precision does, which is the build
# make_trees_batch wants unless told otherwise.
STAND_IN = """#!/bin/sh
for option in "$@"; do
  case "$option" in
    -help) echo "FastTree 2.1.11 Double precision (No SSE3):" >&2; exit 0 ;;
    -nt|-gtr|-gamma|-nosupport|-fastest) ;;
    -*) echo "Unknown or incorrect use of option $option" >&2; exit 1 ;;
  esac
done
echo "(a:0.1,b:0.1,c:0.1);"
"""
# The same program compiled in single precision, as a FastTree from bioconda is.
SINGLE_ONLY = STAND_IN.replace("Double precision (No SSE3)", "SSE3")
# Stands in for VeryFastTree: it also takes -threads and -double-precision, and writes down what it was given.
VERY = """#!/bin/sh
echo "$@" > "$(dirname "$0")/options.txt"
for option in "$@"; do
  case "$option" in
    -nt|-gtr|-gamma|-nosupport|-fastest|-threads|-double-precision) ;;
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


def close_relatives(length=20000, seed=1):
    """An outgroup and two clades of five genomes; each genome is one or two substitutions from its clade's
    ancestor, so its true branch is 0.00005 or 0.0001 substitutions per site."""
    rng = random.Random(seed)

    def mutated(sequence, substitutions):
        sequence = list(sequence)
        for site in rng.sample(range(length), substitutions):
            sequence[site] = rng.choice([base for base in "ACGT" if base != sequence[site]])
        return "".join(sequence)

    root = "".join(rng.choice("ACGT") for _ in range(length))
    alignment = {"outgroup": mutated(root, length // 20)}
    for clade in range(2):
        ancestor = mutated(root, length // 200)
        for genome in range(5):
            alignment[f"c{clade}_{genome}"] = mutated(ancestor, 1 + genome % 2)
    return alignment


class DoublePrecisionTest(unittest.TestCase):
    """Trees are built in double precision unless make_trees_batch is told otherwise."""

    def build(self, name, script, alignment=None, **mode):
        """One tree with a stand-in builder of this file name; returns (the tree file, the options the
        builder was given if it wrote them down, what make_trees_batch printed)."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        folder = Path(tmp.name)
        (folder / "fastas").mkdir()
        alignment = alignment or {"a": "ACGT", "b": "ACGA", "c": "AGGA"}
        (folder / "fastas" / "toy.fasta").write_text("".join(f">{n}\n{seq}\n" for n, seq in alignment.items()))
        builder = folder / name
        builder.write_text(script)
        builder.chmod(0o755)
        self.log = io.StringIO()
        with contextlib.redirect_stdout(self.log):
            make_trees_batch(final_folder=str(folder / "fastas"), tree_folder=str(folder / "trees"),
                             fasttree_exe=str(builder), threads=1, **mode)
        options = folder / "options.txt"
        return folder / "trees" / "toy_tree.nwk", options.read_text().split() if options.exists() else None

    def test_veryfasttree_is_asked_for_double_precision_by_default(self):
        tree, options = self.build("VeryFastTree", VERY)
        self.assertIn("-double-precision", options)
        self.assertTrue(tree.exists() and tree.stat().st_size > 0, self.log.getvalue())
        self.assertIn("double precision", self.log.getvalue())

    def test_single_precision_has_to_be_asked_for(self):
        tree, options = self.build("VeryFastTree", VERY, double_precision=False)
        self.assertNotIn("-double-precision", options)
        self.assertTrue(tree.exists() and tree.stat().st_size > 0, self.log.getvalue())
        self.assertIn("single precision", self.log.getvalue())

    def test_a_single_precision_fasttree_cannot_build_the_default_tree(self):
        with self.assertRaises(RuntimeError) as refused:
            self.build("FastTree", SINGLE_ONLY)
        self.assertIn("--no-double-precision", str(refused.exception))
        self.assertIn("VeryFastTree", str(refused.exception))

    def test_a_single_precision_fasttree_builds_the_tree_when_single_is_asked_for(self):
        tree, _ = self.build("FastTree", SINGLE_ONLY, double_precision=False)
        self.assertTrue(tree.exists() and tree.stat().st_size > 0, self.log.getvalue())

    def test_a_fasttree_compiled_in_double_precision_is_given_no_option_it_does_not_know(self):
        # EcoSim's own FastTree is such a build (tools/build_ecosim_linux.sh); it has no -double-precision.
        self.assertEqual(double_precision_route(str(self.stand_in("FastTree", STAND_IN))), "always")
        tree, _ = self.build("FastTree", STAND_IN)
        self.assertTrue(tree.exists() and tree.stat().st_size > 0, self.log.getvalue())

    def stand_in(self, name, script):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        builder = Path(tmp.name) / name
        builder.write_text(script)
        builder.chmod(0o755)
        return builder

    def test_the_route_to_double_precision_depends_on_the_builder(self):
        self.assertEqual(double_precision_route("/somewhere/VeryFastTree"), "flag")  # by its name: not run
        self.assertIsNone(double_precision_route(str(self.stand_in("FastTree", SINGLE_ONLY))))
        self.assertIsNone(double_precision_route("/nowhere/FastTree"))

    def test_a_tree_file_says_which_precision_wrote_it(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        tree = Path(tmp.name) / "tree.nwk"
        # As the two builds write a tree: nine decimals, or five; support values are no branch lengths.
        tree.write_text("((a:0.000050287,b:0.000000005)0.916:0.000000006,c:0.052583748);\n")
        self.assertEqual(tree_precision(tree), "double")
        tree.write_text("((a:0.00048,b:0.00048)0.090:0.00048,c:0.04637);\n")
        self.assertEqual(tree_precision(tree), "single")
        for other in ("(a:0.1,b:0.1,c:0.1);\n", "((a:0.0000502870,b:0.00048):0.1,c:1);\n", "(a,b,c);\n", ""):
            tree.write_text(other)
            self.assertIsNone(tree_precision(tree), other)
        self.assertIsNone(tree_precision(Path(tmp.name) / "no_such_tree.nwk"))

    def test_double_precision_keeps_the_branches_single_precision_lifts_to_its_floor(self):
        try:
            builder = find_fasttree_executable()
        except FileNotFoundError:
            self.skipTest("VeryFastTree is not installed")
        if double_precision_route(builder) != "flag":
            self.skipTest("the installed tree builder is not VeryFastTree, which builds in either precision")
        shortest = {}
        for double in (True, False):
            tmp = tempfile.TemporaryDirectory()
            self.addCleanup(tmp.cleanup)
            folder = Path(tmp.name)
            (folder / "fastas").mkdir()
            (folder / "fastas" / "toy.fasta").write_text(
                "".join(f">{name}\n{seq}\n" for name, seq in close_relatives().items()))
            log = io.StringIO()
            with contextlib.redirect_stdout(log):
                make_trees_batch(final_folder=str(folder / "fastas"), tree_folder=str(folder / "trees"),
                                 fasttree_exe=builder, threads=1, double_precision=double)
            tree = folder / "trees" / "toy_tree.nwk"
            self.assertTrue(tree.exists() and tree.stat().st_size > 0, log.getvalue())
            self.assertEqual(tree_precision(tree), "double" if double else "single")
            leaves = {leaf.name: leaf.branch_length for leaf in Phylo.read(tree, "newick").get_terminals()}
            shortest[double] = min(length for name, length in leaves.items() if name != "outgroup")
        # One substitution in 20,000 sites is 0.00005. Single precision cannot write a branch that short.
        self.assertAlmostEqual(shortest[True], 0.00005, delta=0.00002)
        self.assertGreaterEqual(shortest[False], 0.0001)
