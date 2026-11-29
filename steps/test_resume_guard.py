"""Run from the repo root: python -m unittest steps.test_resume_guard"""
import contextlib
import io
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pipeline
from pipeline import run_tree_pipeline

SEQS = {"outgroup": "TTTTTTTTTT", "a": "ACGTACGTAC", "b": "AAGTACGTAC", "c": "ACCTACGTAC"}
ALIGNMENT = "".join(f">{name}\n{seq}\n" for name, seq in SEQS.items())
HEADER = ("FT   feature         1..4\nFT                   /label=geneA.aln\n"
          "FT   feature         5..10\nFT                   /label=geneB.aln\n")
TREE = "(outgroup:1,(a:0.1,(b:0.1,c:0.1):0.1):0.1);\n"
TABLES = ("rarefaction_comparison.csv", "rarefaction_by_gene_count.csv", "ecotype_support.csv")


class ResumeGuardTest(unittest.TestCase):
    """Starting at a later step in a species folder whose run already finished."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        # What a finished run with --keep core_alignment leaves: the alignment, the rooted tree and the
        # results, but neither pipeline_temp_<alignment>/ nor the rarefaction FASTAs.
        pangenome = self.base / "pangenome"
        pangenome.mkdir()
        self.alignment = pangenome / "core_gene_alignment.aln"
        self.alignment.write_text(ALIGNMENT)
        (pangenome / "core_alignment_header.embl").write_text(HEADER)
        self.rooted = self.base / "rerooted_trees" / "core_gene_alignment.nwk"
        self.rooted.parent.mkdir()
        self.rooted.write_text(TREE)
        self.out = self.base / "ecosim_output_core_gene_alignment"
        self.out.mkdir()
        self.results = [self.out / "full_core_genome_results.xml", self.out / "sim_species_g1_t1_results.xml"]
        self.tables = [self.out / name for name in TABLES]
        for path in self.results + self.tables:
            path.write_text("<ecosim/>\n" if path.suffix == ".xml" else "from the finished run\n")
        temp = self.base / "pipeline_temp_core_gene_alignment"
        self.sorted_fasta = temp / "tree_rdy_fastas" / "core_gene_alignment_sorted.fasta"
        self.unrooted = temp / "trees_final" / "core_gene_alignment_sorted_tree.nwk"
        self.fastas = self.base / "rarefaction_fastas_core_gene_alignment"

    def put(self, path, text):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)

    def start_at(self, step, errors=None, **kwargs):
        """Runs from this step up to step 7 (a later step: that step alone), with stderr going to errors."""
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(errors or io.StringIO()):
            run_tree_pipeline(str(self.alignment), step, "outgroup", str(self.base), threads=1,
                              stop_step=max(step, 7), gene_counts=[1], replicates=1, **kwargs)

    def refused(self, step, **kwargs):
        """Asserts that starting at this step exits with status 1; returns what it printed to stderr."""
        errors = io.StringIO()
        with self.assertRaises(SystemExit) as stopped:
            self.start_at(step, errors=errors, **kwargs)
        self.assertEqual(stopped.exception.code, 1)
        return errors.getvalue()

    def assert_kept(self, paths):
        self.assertEqual([path.name for path in paths if not path.exists()], [])

    def test_step_5_without_the_sorted_alignment_says_to_start_at_step_4(self):
        self.assertIn("Start at step 4", self.refused(5))
        self.assert_kept(self.results)

    def test_step_6_without_the_sorted_alignment_stops_before_deleting_the_results(self):
        self.assertIn("Start at step 4", self.refused(6))
        self.assert_kept(self.results)

    def test_step_7_without_the_sorted_alignment_stops_before_deleting_the_results(self):
        self.assertIn("Start at step 4", self.refused(7))
        self.assert_kept(self.results)

    def test_step_6_without_the_unrooted_tree_stops_before_deleting_the_results(self):
        # The rooted tree an earlier run kept would otherwise pass for this run's.
        self.put(self.sorted_fasta, ALIGNMENT)
        self.assertIn("unrooted tree", self.refused(6))
        self.assert_kept(self.results)

    def test_step_7_without_the_rooted_tree_stops_before_deleting_the_results(self):
        self.put(self.sorted_fasta, ALIGNMENT)
        self.put(self.unrooted, TREE)
        self.rooted.unlink()
        self.assertIn("Start at step 6", self.refused(7))
        self.assert_kept(self.results)

    def test_step_7_with_per_replicate_trees_needs_the_unrooted_tree_too(self):
        # Step 7b copies it as the full core genome's tree, after step 7 has replaced the results.
        self.put(self.sorted_fasta, ALIGNMENT)
        with mock.patch.object(pipeline, "make_trees_batch") as tree_builder:
            self.assertIn("unrooted tree", self.refused(7, shared_tree=False))
        tree_builder.assert_not_called()
        self.assert_kept(self.results)

    def test_step_8_without_rarefaction_fastas_stops_before_deleting_the_comparison_tables(self):
        with mock.patch.object(pipeline, "run_ecosim_batch", return_value=(0, 1)) as ecosim:
            message = self.refused(8)
        ecosim.assert_not_called()
        self.assertIn("--keep rarefaction", message)
        self.assertIn("step 9", message)
        self.assert_kept(self.tables + self.results)

    def test_step_8_on_the_shared_tree_needs_the_rooted_tree(self):
        self.put(self.fastas / "full_core_genome.fasta", ALIGNMENT)
        self.rooted.unlink()
        with mock.patch.object(pipeline, "run_ecosim_batch", return_value=(0, 1)) as ecosim:
            self.assertIn("rooted tree", self.refused(8))
        ecosim.assert_not_called()
        self.assert_kept(self.tables)

    def test_step_7_that_fails_leaves_the_earlier_results(self):
        # A sorted alignment the gene coordinates do not fit (12 bp against a 10 bp header).
        self.put(self.sorted_fasta, "".join(f">{name}\n{seq}AA\n" for name, seq in SEQS.items()))
        self.put(self.unrooted, TREE)
        with self.assertRaises(ValueError):
            self.start_at(7)
        self.assert_kept(self.results)

    def test_step_7_with_its_inputs_in_place_replaces_the_earlier_results(self):
        self.put(self.sorted_fasta, ALIGNMENT)
        self.put(self.unrooted, TREE)
        self.start_at(7)
        self.assertEqual([path.name for path in self.results if path.exists()], [])
        self.assertEqual(sorted(path.name for path in self.fastas.glob("*.fasta")),
                         ["full_core_genome.fasta", "sim_species_g1_t1.fasta"])

    def test_step_9_needs_none_of_the_deleted_inputs(self):
        self.start_at(9)
        self.assertTrue((self.out / "ecotype_summary.csv").exists())
        self.assert_kept(self.tables + self.results)


if __name__ == "__main__":
    unittest.main()
