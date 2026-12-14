"""Run from the repo root: python -m unittest steps.test_tree_precision
The pipeline builds its trees in double precision, and does not carry on with a tree of the other precision.
A stand-in for make_trees_batch writes each tree the way the builder writes that precision, so nothing here
needs VeryFastTree; steps/test_run_trees.py has the tests of the builder itself."""
import argparse
import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from Bio.SeqIO.FastaIO import SimpleFastaParser

import pipeline
from pipeline import run_tree_pipeline
from steps.run_trees import tree_precision
from steps.test_rarefaction_counts import fake_ecosim, write_manifest

SEQS = {"outgroup": "TTTTTTTTTT", "a": "ACGTACGTAC", "b": "AAGTACGTAC", "c": "ACCTACGTAC"}
ALIGNMENT = "".join(f">{name}\n{seq}\n" for name, seq in SEQS.items())
HEADER = ("FT   feature         1..4\nFT                   /label=geneA.aln\n"
          "FT   feature         5..10\nFT                   /label=geneB.aln\n")


class Builder:
    """Stands in for make_trees_batch: a star tree for every FASTA that has none yet, its branch lengths
    written with nine decimals for a double-precision build and five for a single-precision one, as
    VeryFastTree writes them. `asked` holds the precision of each call."""

    def __init__(self):
        self.asked = []

    def __call__(self, final_folder, tree_folder, double_precision=True, **_):
        self.asked.append("double" if double_precision else "single")
        Path(tree_folder).mkdir(parents=True, exist_ok=True)
        for fasta in sorted(Path(final_folder).glob("*.fasta")):
            tree = Path(tree_folder) / f"{fasta.stem}_tree.nwk"
            if tree.exists() and tree.stat().st_size:
                continue  # as make_trees_batch reuses a tree that is there
            with open(fasta) as handle:
                names = [title.split()[0] for title, _ in SimpleFastaParser(handle)]
            length = "0.000050000" if double_precision else "0.00048"
            tree.write_text("(" + ",".join(f"{name}:{length}" for name in names) + ");\n")


class TreePrecisionTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        pangenome = self.base / "pangenome"
        pangenome.mkdir()
        self.alignment = pangenome / "core_gene_alignment.aln"
        self.alignment.write_text(ALIGNMENT)
        (pangenome / "core_alignment_header.embl").write_text(HEADER)
        temp = self.base / "pipeline_temp_core_gene_alignment"
        self.unrooted = temp / "trees_final" / "core_gene_alignment_sorted_tree.nwk"
        self.draw_trees = temp / "rarefaction_trees_unrooted"
        self.rooted = self.base / "rerooted_trees" / "core_gene_alignment.nwk"
        self.out = self.base / "ecosim_output_core_gene_alignment"
        self.builder = Builder()
        patch = mock.patch.object(pipeline, "make_trees_batch", self.builder)
        patch.start()
        self.addCleanup(patch.stop)
        # VeryFastTree unless a test says otherwise, whatever builder this machine has.
        self.route = "flag"
        for name, stand_in in (("find_fasttree_executable", lambda **_: "/somewhere/builder"),
                               ("double_precision_route", lambda exe: self.route)):
            patch = mock.patch.object(pipeline, name, stand_in)
            patch.start()
            self.addCleanup(patch.stop)

    def run_steps(self, first, last, errors=None, **kwargs):
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(errors or io.StringIO()):
            run_tree_pipeline(str(self.alignment), first, "outgroup", str(self.base), threads=1,
                              stop_step=last, gene_counts=[1], replicates=1, **kwargs)

    def refused(self, first, last, **kwargs):
        """Asserts that the run exits with status 1; returns what it printed to stderr."""
        errors = io.StringIO()
        with self.assertRaises(SystemExit) as stopped:
            self.run_steps(first, last, errors=errors, **kwargs)
        self.assertEqual(stopped.exception.code, 1)
        return errors.getvalue()

    def test_the_tree_is_built_in_double_precision_unless_single_is_asked_for(self):
        self.run_steps(4, 5)
        self.assertEqual(self.builder.asked, ["double"])
        self.assertEqual(tree_precision(self.unrooted), "double")

    def test_no_double_precision_builds_the_tree_with_the_floor(self):
        self.run_steps(4, 5, double_precision=False)
        self.assertEqual(self.builder.asked, ["single"])
        self.assertEqual(tree_precision(self.unrooted), "single")

    def test_a_cached_tree_of_the_other_precision_is_built_again(self):
        # What a species folder holds after a run from before this option stopped at step 5.
        self.run_steps(4, 5, double_precision=False)
        self.run_steps(5, 5)
        self.assertEqual(self.builder.asked, ["single", "double"])
        self.assertEqual(tree_precision(self.unrooted), "double")
        self.assertEqual(tree_precision(self.out / "full_core_tree_support.nwk"), "double")

    def test_a_cached_tree_of_the_precision_asked_for_is_reused(self):
        self.run_steps(4, 5)
        built = self.unrooted.stat().st_mtime_ns
        self.run_steps(5, 5)
        self.assertEqual(self.builder.asked, ["double"])
        self.assertEqual(self.unrooted.stat().st_mtime_ns, built)

    def test_a_start_at_step_6_does_not_root_a_tree_of_the_other_precision(self):
        self.run_steps(4, 5, double_precision=False)
        message = self.refused(6, 6)
        self.assertIn("single precision", message)
        self.assertIn("Start at step 5", message)
        self.assertIn("pass --no-double-precision", message)
        self.assertFalse(self.rooted.exists())

    def test_a_start_at_step_6_with_single_precision_goes_on_with_the_single_precision_tree(self):
        self.run_steps(4, 5, double_precision=False)
        self.run_steps(6, 6, double_precision=False)
        self.assertTrue(self.rooted.exists())
        self.assertEqual(self.builder.asked, ["single"])

    def test_a_double_precision_tree_is_not_rooted_for_a_run_that_asks_for_single(self):
        self.run_steps(4, 5)
        message = self.refused(6, 6, double_precision=False)
        self.assertIn("double precision", message)
        self.assertIn("leave out --no-double-precision", message)

    def test_a_tree_the_builder_did_not_write_is_not_judged(self):
        # A tree from elsewhere (one decimal) says nothing about its precision, so the run goes on.
        self.run_steps(4, 5)
        self.unrooted.write_text("(outgroup:1,a:0.1,b:0.1,c:0.1);\n")
        self.run_steps(6, 6)
        self.assertTrue(self.rooted.exists())

    def test_the_rooted_tree_carries_the_double_precision_lengths(self):
        self.run_steps(4, 6)
        self.assertIn(":0.0000500000", self.rooted.read_text())

    def test_per_draw_trees_are_built_in_the_same_precision(self):
        self.run_steps(4, 7, shared_tree=False)
        self.assertEqual(self.builder.asked, ["double", "double"])
        draws = sorted(self.draw_trees.glob("*.nwk"))
        self.assertGreaterEqual(len(draws), 2)  # the full core genome's tree and a draw's
        self.assertEqual({tree_precision(tree) for tree in draws}, {"double"})

    def test_a_per_draw_tree_of_the_other_precision_is_not_reused(self):
        self.run_steps(4, 6)
        stale = self.draw_trees / "sim_species_g1_t1_tree.nwk"
        stale.parent.mkdir(parents=True)
        stale.write_text("(outgroup:0.00048,a:0.00048,b:0.00048,c:0.00048);\n")  # an interrupted single-precision run's
        self.run_steps(7, 7, shared_tree=False)
        self.assertEqual(tree_precision(stale), "double")

    def test_a_builder_with_no_single_precision_mode_keeps_its_trees_for_no_double_precision(self):
        # EcoSim's FastTree writes nine decimals however it is asked, so its trees are what such a run wants.
        self.run_steps(4, 7, shared_tree=False)
        draw = self.draw_trees / "sim_species_g1_t1_tree.nwk"
        built = (self.unrooted.stat().st_mtime_ns, draw.stat().st_mtime_ns)
        self.route = "always"
        self.run_steps(5, 7, shared_tree=False, double_precision=False)
        self.assertEqual((self.unrooted.stat().st_mtime_ns, draw.stat().st_mtime_ns), built)
        self.assertEqual(self.builder.asked, ["double", "double", "single"])  # 7b found every tree there

    def test_a_double_precision_tree_is_not_refused_when_the_builder_has_no_single_precision_mode(self):
        self.run_steps(4, 5)
        self.route = "always"
        self.run_steps(6, 6, double_precision=False)
        self.assertTrue(self.rooted.exists())

    def test_a_delimitation_method_at_step_6_leaves_the_per_draw_trees_of_the_right_precision(self):
        self.run_steps(4, 7, shared_tree=False)
        draw = self.draw_trees / "sim_species_g1_t1_tree.nwk"
        built = draw.stat().st_mtime_ns
        with mock.patch.object(pipeline, "run_mptp"):
            self.run_steps(6, 7, shared_tree=False, mptp=True)
        self.assertEqual(draw.stat().st_mtime_ns, built)

    def finished_single_precision_run(self):
        """A finished run from before this option: its rooted tree, the builder's own tree and the rarefaction
        inputs it kept, which were then a FASTA per replicate and the list of each replicate's genes."""
        self.rooted.parent.mkdir()
        self.rooted.write_text("(outgroup:1,(a:0.1,(b:0.1,c:0.1):0.1):0.1);\n")
        self.out.mkdir()
        (self.out / "full_core_tree_support.nwk").write_text("(outgroup:0.04637,a:0.00048,b:0.00048,c:0.00048);\n")
        write_manifest(self.out / "rarefaction_genes.csv", {1: [4]}, whole=(2, 10))
        fastas = self.base / "rarefaction_fastas_core_gene_alignment"
        fastas.mkdir()
        (fastas / "full_core_genome.fasta").write_text(ALIGNMENT)

    def test_step_8_says_when_the_tree_it_runs_on_is_single_precision(self):
        self.finished_single_precision_run()
        errors = io.StringIO()
        with mock.patch.object(pipeline, "ECOSIM_JAR", str(self.base / "no_such.jar")), \
                self.assertRaises(SystemExit):  # no jar: step 8 stops there, after it has said what the tree is
            self.run_steps(8, 8, errors=errors)
        self.assertIn("single precision", errors.getvalue())
        self.assertIn("Start at step 5", errors.getvalue())
        quiet = io.StringIO()
        with mock.patch.object(pipeline, "ECOSIM_JAR", str(self.base / "no_such.jar")), \
                self.assertRaises(SystemExit):
            self.run_steps(8, 8, errors=quiet, double_precision=False)
        self.assertEqual(quiet.getvalue(), "")

    def test_step_8_runs_ecosim_on_the_single_precision_tree_all_the_same(self):
        # Steps 6 and 7 refuse a tree of the other precision. Step 8 builds none: it says what the tree is
        # and goes on, here with EcoSim stood in for.
        self.finished_single_precision_run()
        jar = self.base / "ecosim.jar"  # step 8 looks for the jar first; not the machine's, which may have none
        jar.write_text("")
        errors = io.StringIO()
        with mock.patch.object(pipeline, "ECOSIM_JAR", str(jar)), fake_ecosim() as ecosim:
            self.run_steps(8, 8, errors=errors)
        self.assertIn("single precision", errors.getvalue())
        self.assertEqual([tree for _, tree in ecosim.prepared], [self.rooted])
        self.assertTrue((self.out / "full_core_genome_results.xml").exists())


class RunRecordTest(unittest.TestCase):
    """run_parameters.json says which precision the tree in the folder was built in."""

    def test_the_precision_is_a_setting_of_step_5(self):
        self.assertIn("double_precision", pipeline.STEP_SETTINGS[5])

    def test_a_resume_that_builds_the_tree_again_puts_its_precision_at_the_top(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        record = Path(tmp.name) / "run_parameters.json"
        record.write_text(json.dumps({"double_precision": False, "sample_size": 200,
                                      "invocations": [{"double_precision": True, "start_step": 5}]}))
        pipeline._record_step_settings(tmp.name, 5)
        saved = json.loads(record.read_text())
        self.assertIs(saved["double_precision"], True)
        self.assertEqual(saved["sample_size"], 200)


class OptionTest(unittest.TestCase):
    """--double-precision is the default; --no-double-precision turns it off."""

    def parsed(self, *argv):
        """The options pipeline.main() reads from this command line; main() is stopped before it parses."""
        class Built(Exception):
            pass

        def stop(parser, *args, **kwargs):
            raise Built(parser)

        with mock.patch.object(argparse.ArgumentParser, "parse_args", stop), self.assertRaises(Built) as built:
            pipeline.main()
        return built.exception.args[0].parse_args(list(argv))

    def test_double_precision_is_the_default(self):
        self.assertIs(self.parsed("--species", "X").double_precision, True)

    def test_no_double_precision_turns_it_off(self):
        self.assertIs(self.parsed("--species", "X", "--no-double-precision").double_precision, False)
        self.assertIs(self.parsed("--species", "X", "--double-precision").double_precision, True)


if __name__ == "__main__":
    unittest.main()
