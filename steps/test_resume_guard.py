"""Run from the repo root: python -m unittest steps.test_resume_guard"""
import contextlib
import io
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pipeline
from pipeline import run_tree_pipeline
from steps.outputs import DEFAULT_KEEP
from steps.rarefaction import NAMES_FASTA
from steps.rarefaction_counts import ALL_GENES, COUNTS_TABLE, STORE, read_manifest, read_store, write_store
from steps.test_oversample import first_rows_tree
from steps.test_rarefaction_counts import fake_ecosim, row, write_manifest

SEQS = {"outgroup": "TTTTTTTTTT", "a": "ACGTACGTAC", "b": "AAGTACGTAC", "c": "ACCTACGTAC"}
ALIGNMENT = "".join(f">{name}\n{seq}\n" for name, seq in SEQS.items())
HEADER = ("FT   feature         1..4\nFT                   /label=geneA.aln\n"
          "FT   feature         5..10\nFT                   /label=geneB.aln\n")
TREE = "(outgroup:1,(a:0.1,(b:0.1,c:0.1):0.1):0.1);\n"
TABLES = ("rarefaction_comparison.csv", "rarefaction_by_gene_count.csv", "ecotype_support.csv")
# What step 7 leaves in the rarefaction folder for step 8. On the shared tree, the default, the genomes' names
# with the outgroup first:
NAMES = "".join(f">{name}\nA\n" for name in SEQS)
NAMES_ONLY = {NAMES_FASTA: NAMES}
# For a tree per replicate, and in every run from before the rarefaction ran on lengths alone, a FASTA per
# replicate: here one random gene (the first four sites) and the whole core genome.
FASTA_PER_REPLICATE = {"full_core_genome.fasta": ALIGNMENT,
                       "sim_species_g1_t1.fasta": "".join(f">{name}\n{seq[:4]}\n" for name, seq in SEQS.items())}
# The folders in which a start at step 8 runs on the shared tree, as (inputs, a tree for each of them, the
# start's own option): what step 7 leaves for it, what a run from before the rarefaction ran on lengths alone
# left, and what a run with --per-replicate-trees left, when --shared-tree is passed there.
ON_THE_SHARED_TREE = ((NAMES_ONLY, False, {}), (FASTA_PER_REPLICATE, False, {}),
                      (FASTA_PER_REPLICATE, True, {"shared_tree": True}))


class ResumeGuardTest(unittest.TestCase):
    """Starting at a later step in a species folder whose run already finished."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        # What a finished run with --keep core_alignment leaves: the alignment, the rooted tree and the
        # results, but neither pipeline_temp_<alignment>/ nor the rarefaction inputs.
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
        # The results: the species' own, a replicate's (a run with a tree per replicate leaves one for each)
        # and the table of the replicates' ecotype numbers, beside the comparison tables and a figure.
        self.results = [self.out / name for name in ("full_core_genome_results.xml", "sim_species_g1_t1_results.xml",
                                                      COUNTS_TABLE)]
        self.tables = [self.out / name for name in TABLES]
        self.plot = self.out / "ecotype_plots" / "full_core_genome_results_tree.png"
        for path in self.results + self.tables + [self.plot]:
            self.put(path, "<ecosim/>\n" if path.suffix == ".xml" else "from the finished run\n")
        # And, from a run on the shared tree, every replicate with its ecotypes.
        self.results.append(write_store(self.out / STORE, [row("1", 1, 2), row(ALL_GENES, 1, 2, chosen=True)]))
        # The list of the gene subsets that step 7 drew stays with the results.
        self.manifest = write_manifest(self.out / "rarefaction_genes.csv", {1: [4]}, whole=(2, 10))
        temp = self.base / "pipeline_temp_core_gene_alignment"
        self.sorted_fasta = temp / "tree_rdy_fastas" / "core_gene_alignment_sorted.fasta"
        self.unrooted = temp / "trees_final" / "core_gene_alignment_sorted_tree.nwk"
        self.fastas = self.base / "rarefaction_fastas_core_gene_alignment"
        self.names = self.fastas / NAMES_FASTA
        self.draw_trees = self.base / "rarefaction_trees_core_gene_alignment"
        # Step 8 looks for the jar before anything else: not the machine's, which may have none.
        jar = self.base / "ecosim.jar"
        jar.write_text("")
        patch = mock.patch.object(pipeline, "ECOSIM_JAR", str(jar))
        patch.start()
        self.addCleanup(patch.stop)

    def put(self, path, text):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)

    def lay_out(self, inputs, trees=False):
        """Puts these rarefaction inputs, and no others, where step 8 reads them. With trees, a rooted tree
        for each beside them, as step 7b builds for --per-replicate-trees."""
        for folder in (self.fastas, self.draw_trees):
            shutil.rmtree(folder, ignore_errors=True)
        for name, text in inputs.items():
            self.put(self.fastas / name, text)
            if trees:
                self.put(self.draw_trees / f"{Path(name).stem}_tree.nwk", TREE)

    def files(self):
        """Every file in the species folder with what it holds."""
        return {str(path.relative_to(self.base)): path.read_bytes() for path in self.base.rglob("*") if path.is_file()}

    def start_at(self, step, errors=None, said=None, **kwargs):
        """Runs from this step up to step 7 (a later step: that step alone), with stderr going to errors and
        stdout to said."""
        with contextlib.redirect_stdout(said or io.StringIO()), contextlib.redirect_stderr(errors or io.StringIO()):
            run_tree_pipeline(str(self.alignment), step, "outgroup", str(self.base), threads=1,
                              stop_step=max(step, 7), gene_counts=[1], replicates=1, **kwargs)

    def refused(self, step, **kwargs):
        """Asserts that starting at this step exits with status 1 and leaves every file of the folder as it
        was; returns what it printed to stderr."""
        errors, before = io.StringIO(), self.files()
        with self.assertRaises(SystemExit) as stopped:
            self.start_at(step, errors=errors, **kwargs)
        self.assertEqual(stopped.exception.code, 1)
        after = self.files()
        self.assertEqual(sorted(before.keys() - after.keys()), [], "deleted by a start that did not go on")
        self.assertEqual(sorted(name for name in before if after[name] != before[name]), [], "written over by it")
        return errors.getvalue()

    @contextlib.contextmanager
    def no_ecosim(self):
        """Asserts that the block starts EcoSim in neither of step 8's ways: the replicates on the shared
        tree, or the batch with a tree per replicate."""
        with mock.patch.object(pipeline, "run_rarefaction", return_value=([], None, None)) as on_the_shared_tree, \
                mock.patch.object(pipeline, "run_ecosim_batch", return_value=(0, 1)) as per_replicate:
            yield
        on_the_shared_tree.assert_not_called()
        per_replicate.assert_not_called()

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

    # Step 4 has written the sorted alignment again on another set of genomes, and the run ended before the
    # tree was built again: d is in the tree where c is in the alignment. Step 7 would draw from the alignment
    # as it is now and step 8 demarcate the genomes of the earlier tree.
    OTHER_GENOMES = (TREE.replace("c:", "d:"),                                         # another genome
                     "(outgroup:1,(a:0.1,(b:0.1,(c:0.1,d:0.1):0.1):0.1):0.1);\n",      # one too many
                     "(outgroup:1,(a:0.1,b:0.1):0.1);\n")                              # one too few
    SAME_GENOMES_IN_ANOTHER_ORDER = "(outgroup:1,((c:0.1,b:0.1):0.1,a:0.1):0.1);\n"
    CANNOT_BE_READ = "(outgroup:1,(a:0.1,(b:0.1,c:0.1"  # cut off: its brackets are never closed

    def test_step_7_is_refused_on_a_rooted_tree_of_other_genomes_than_the_sorted_alignment(self):
        self.put(self.sorted_fasta, ALIGNMENT)
        self.put(self.unrooted, TREE)
        for tree in self.OTHER_GENOMES:
            for mode in ({}, {"shared_tree": False}):
                with self.subTest(tree=tree, **mode):
                    self.rooted.write_text(tree)
                    with mock.patch.object(pipeline, "make_trees_batch") as tree_builder:
                        message = self.refused(7, **mode)
                    self.assertEqual(message,
                                     f"Error: cannot start at step 7: the rooted tree {self.rooted} holds other "
                                     f"genomes than the sorted alignment {self.sorted_fasta} (step 4 was run again "
                                     "and the tree was not built again). Start at step 5.\n")
                    tree_builder.assert_not_called()
                    self.assert_kept(self.tables + self.results)

    def test_step_6_is_refused_on_an_unrooted_tree_of_other_genomes_than_the_sorted_alignment(self):
        # It would root the earlier tree, and step 7 would then find a rooted tree of the same age.
        self.put(self.sorted_fasta, ALIGNMENT)
        for tree in self.OTHER_GENOMES:
            with self.subTest(tree=tree):
                self.put(self.unrooted, tree)
                self.assertEqual(self.refused(6),
                                 f"Error: cannot start at step 6: the unrooted tree {self.unrooted} holds other "
                                 f"genomes than the sorted alignment {self.sorted_fasta} (step 4 was run again and "
                                 "the tree was not built again). Start at step 5.\n")
                self.assert_kept(self.tables + self.results)

    def test_steps_6_and_7_take_a_tree_that_holds_the_same_genomes_in_another_order(self):
        # The alignment has its rows in name order, and a tree has its leaves in its own.
        self.put(self.sorted_fasta, ALIGNMENT)
        self.put(self.unrooted, self.SAME_GENOMES_IN_ANOTHER_ORDER)
        self.rooted.write_text(self.SAME_GENOMES_IN_ANOTHER_ORDER)
        for step in (7, 6, 7):  # the last one on the rooted tree that step 6 has just written
            with self.subTest(step=step):
                self.manifest.unlink(missing_ok=True)
                self.start_at(step)
                self.assertEqual([draw["file"] for draw in read_manifest(self.manifest)],
                                 ["sim_species_g1_t1", "full_core_genome"])  # step 7 has drawn

    def test_steps_6_and_7_take_an_alignment_above_the_tree_steps_limit_whose_tree_holds_every_genome(self):
        # A run that stops at step 6 or earlier keeps every genome, in the alignment and in its tree: the two
        # hold the same genomes, however many there are.
        self.put(self.sorted_fasta, ALIGNMENT)
        self.put(self.unrooted, TREE)
        with mock.patch.object(pipeline, "TREE_SEQ_CAP", 3):  # the four sequences of the alignment are above it
            for step in (7, 6):
                with self.subTest(step=step):
                    self.manifest.unlink(missing_ok=True)
                    self.start_at(step)
                    self.assertEqual(len(read_manifest(self.manifest)), 2)

    def test_an_alignment_whose_titles_say_more_than_the_name_is_taken_by_the_first_word(self):
        self.put(self.sorted_fasta, "".join(f">{name} from the type culture\n{seq}\n" for name, seq in SEQS.items()))
        self.put(self.unrooted, TREE)
        self.start_at(7)
        self.assertEqual(len(read_manifest(self.manifest)), 2)

    def test_a_tree_that_cannot_be_read_is_left_to_the_step_that_reads_it(self):
        self.put(self.sorted_fasta, ALIGNMENT)
        # Step 7 on the one tree does not read the rooted tree: it draws, and step 8 says what EcoSim could not read.
        self.put(self.unrooted, TREE)
        self.rooted.write_text(self.CANNOT_BE_READ)
        errors = io.StringIO()
        self.start_at(7, errors=errors)
        self.assertNotIn("cannot start at step 7", errors.getvalue())
        self.assertEqual(len(read_manifest(self.manifest)), 2)
        # Step 6 reads the unrooted tree to root it, and stops with its own words.
        self.put(self.unrooted, self.CANNOT_BE_READ)
        errors, said = io.StringIO(), io.StringIO()
        with self.assertRaises(SystemExit) as stopped:
            self.start_at(6, errors=errors, said=said)
        self.assertEqual(stopped.exception.code, 1)
        self.assertNotIn("cannot start at step 6", errors.getvalue())
        self.assertIn("Rerooting tree failed", said.getvalue())

    def test_step_8_without_rarefaction_inputs_stops_before_deleting_the_comparison_tables(self):
        # On the shared tree the input is the list of the genomes' names; with a tree per replicate, a FASTA each.
        for tree in ({}, {"shared_tree": True}, {"shared_tree": False}):
            with self.subTest(**tree):
                with self.no_ecosim():
                    message = self.refused(8, **tree)
                self.assertIn("--keep rarefaction", message)
                self.assertIn("step 9", message)
                self.assert_kept(self.tables + self.results)

    def test_step_8_on_the_shared_tree_needs_the_rooted_tree(self):
        self.rooted.unlink()
        for inputs, trees, asked in ON_THE_SHARED_TREE:
            with self.subTest(inputs=sorted(inputs), trees=trees):
                self.lay_out(inputs, trees)
                with self.no_ecosim():
                    self.assertIn("rooted tree", self.refused(8, **asked))
                self.assert_kept(self.tables + self.results)

    def test_step_8_on_the_shared_tree_needs_the_list_of_gene_subsets(self):
        # There a replicate is the alignment length that rarefaction_genes.csv states for it, and nothing else.
        for inputs, trees, asked in ON_THE_SHARED_TREE:
            for left in (None, ""):  # the list is gone, or was cut off before its first line
                with self.subTest(inputs=sorted(inputs), trees=trees, list_of_gene_subsets=left):
                    self.lay_out(inputs, trees)
                    self.manifest.unlink(missing_ok=True)
                    if left is not None:
                        self.manifest.write_text(left)
                    with self.no_ecosim():
                        message = self.refused(8, **asked)
                    self.assertIn("rarefaction_genes.csv", message)
                    self.assertIn("Start at step 7", message)
                    self.assert_kept(self.tables + self.results)

    def test_step_8_on_the_shared_tree_needs_inputs_that_were_set_up_for_the_genomes_of_the_rooted_tree(self):
        # Steps 4 to 6 have built the tree again on another set of genomes since step 7 set the rarefaction up:
        # d is in the tree where c was. EcoSim would be given the names of genomes that the tree does not hold.
        self.rooted.write_text(TREE.replace("c:", "d:"))
        for inputs, trees, asked in ON_THE_SHARED_TREE:
            with self.subTest(inputs=sorted(inputs), trees=trees):
                self.lay_out(inputs, trees)
                # The stand-in: a start that is wrongly let through must not look for Java on this machine.
                with self.no_ecosim(), fake_ecosim():
                    message = self.refused(8, **asked)
                self.assertEqual(message,
                                 f"Error: cannot start at step 8: the rarefaction inputs in {self.fastas} were set "
                                 f"up for other genomes than the rooted tree {self.rooted} holds (was the tree built "
                                 "again on another set of genomes?). Start at step 7, which sets the rarefaction up "
                                 "for this tree.\n")
                self.assert_kept(self.tables + self.results)

    def test_step_8_is_refused_for_a_genome_too_many_or_too_few_in_the_tree(self):
        for tree in ("(outgroup:1,(a:0.1,(b:0.1,(c:0.1,d:0.1):0.1):0.1):0.1);\n", "(outgroup:1,(a:0.1,b:0.1):0.1);\n"):
            with self.subTest(tree=tree):
                self.rooted.write_text(tree)
                self.lay_out(NAMES_ONLY)
                with self.no_ecosim(), fake_ecosim():
                    message = self.refused(8)
                self.assertIn("were set up for other genomes than the rooted tree", message)
                self.assertIn("Start at step 7", message)
                self.assert_kept(self.tables + self.results)

    def test_step_8_takes_a_tree_that_holds_the_same_genomes_in_another_order(self):
        # The names are listed in the alignment's order, and a tree has its leaves in its own.
        self.rooted.write_text("(outgroup:1,((c:0.1,b:0.1):0.1,a:0.1):0.1);\n")
        for inputs, trees, asked in ON_THE_SHARED_TREE:
            with self.subTest(inputs=sorted(inputs), trees=trees):
                self.lay_out(inputs, trees)
                with fake_ecosim() as ecosim:
                    self.start_at(8, keep=DEFAULT_KEEP | {"rarefaction"}, **asked)
                self.assertEqual(ecosim.prepared, [(self.names, self.rooted)])
                self.assertEqual([step for step, _, _ in ecosim.runs], ["fit", "fit", "intervals"])

    def test_step_8_with_a_tree_per_replicate_is_not_held_to_the_tree_of_the_whole_core_genome(self):
        # There each replicate is run on the tree beside it, and step 8 does not read the rooted tree.
        self.rooted.write_text(TREE.replace("c:", "d:"))
        for tree in ({"shared_tree": False}, {}):  # asked for, or found by a start that names neither kind
            with self.subTest(**tree):
                self.lay_out(FASTA_PER_REPLICATE, trees=True)
                with mock.patch.object(pipeline, "run_ecosim_batch", return_value=(2, 0)) as per_replicate, \
                        mock.patch.object(pipeline, "run_rarefaction") as on_the_shared_tree, \
                        fake_ecosim() as ecosim:
                    self.start_at(8, keep=DEFAULT_KEEP | {"rarefaction"}, **tree)
                per_replicate.assert_called_once()
                on_the_shared_tree.assert_not_called()
                self.assertEqual(ecosim.prepared, [])

    def test_step_8_with_a_tree_per_replicate_does_not_need_that_list(self):
        # EcoSim's own command line is given each replicate's FASTA and tree, which hold all that it reads.
        for tree in ({"shared_tree": False}, {}):  # asked for, or found by a start that names neither kind
            with self.subTest(**tree):
                self.lay_out(FASTA_PER_REPLICATE, trees=True)
                self.manifest.unlink(missing_ok=True)
                with mock.patch.object(pipeline, "run_ecosim_batch", return_value=(2, 0)) as per_replicate, \
                        mock.patch.object(pipeline, "run_rarefaction") as on_the_shared_tree:
                    self.start_at(8, **tree)
                per_replicate.assert_called_once()
                on_the_shared_tree.assert_not_called()

    def test_step_8_asked_for_a_tree_per_replicate_stops_where_there_are_none(self):
        # In a folder that step 7 made for the shared tree, or one from before the shared tree ran on lengths.
        for inputs in (NAMES_ONLY, FASTA_PER_REPLICATE):
            with self.subTest(inputs=sorted(inputs)):
                self.lay_out(inputs)
                with self.no_ecosim():
                    message = self.refused(8, shared_tree=False)
                self.assertIn("Start at step 7", message)  # the step that builds them
                self.assertIn("--per-replicate-trees", message)  # or go on without that option
                self.assert_kept(self.tables + self.results)

    def test_step_8_without_the_ecosim_jar_stops_before_deleting_the_results(self):
        for inputs, trees, asked in (*ON_THE_SHARED_TREE, (FASTA_PER_REPLICATE, True, {"shared_tree": False})):
            with self.subTest(inputs=sorted(inputs), trees=trees, **asked):
                self.lay_out(inputs, trees)
                said = io.StringIO()
                with mock.patch.object(pipeline, "ECOSIM_JAR", str(self.base / "no_such.jar")), self.no_ecosim():
                    self.refused(8, said=said, **asked)
                self.assertIn("ECOSIM_JAR", said.getvalue())
                self.assert_kept(self.tables + self.results)

    def test_step_8_without_the_java_compiler_stops_before_deleting_the_results(self):
        # The check before the run leaves a start at step 8 with neither tree option to step 8, which may find
        # per-replicate trees and then needs no compiler. On the shared tree it cannot run a replicate
        # without one, so it has nothing to put in the place of the earlier results.
        self.lay_out(NAMES_ONLY)

        def only_java(program, *_, **__):
            return None if program == "javac" else f"/stand-in/{program}"

        with mock.patch("shutil.which", only_java), \
                mock.patch("subprocess.run", side_effect=AssertionError("a program was started")):
            self.assertIn("javac", self.refused(8))

    def test_step_8_takes_a_folder_with_a_fasta_per_replicate(self):
        # What step 7 left before the rarefaction ran on lengths alone. On the shared tree only the genomes'
        # names are read from the FASTAs; each replicate is run at the length the list of gene subsets states.
        self.lay_out(FASTA_PER_REPLICATE)
        with fake_ecosim() as ecosim:
            self.start_at(8, keep=DEFAULT_KEEP | {"rarefaction"})
        self.assertEqual(self.names.read_text(), NAMES)
        self.assertEqual(ecosim.prepared, [(self.names, self.rooted)])
        self.assertEqual(ecosim.runs, [("fit", "sim_species_g1_t1_project.xml", 4),
                                       ("fit", "full_core_genome_t1_project.xml", 10),
                                       ("intervals", "full_core_genome_t1_results.xml", 10)])
        # The earlier results are replaced by this run's: the species' result and every replicate's ecotypes.
        self.assertEqual(sorted(path.name for path in self.out.glob("*_results.xml")), ["full_core_genome_results.xml"])
        self.assertEqual([(replicate["file"], replicate["ecotypes"]) for replicate in read_store(self.out / STORE)],
                         [("sim_species_g1_t1", [["a"], ["b", "c"]]), ("full_core_genome_t1", [["a"], ["b", "c"]])])

    def test_step_8_with_shared_tree_takes_the_fastas_a_run_with_per_replicate_trees_left(self):
        self.lay_out(FASTA_PER_REPLICATE, trees=True)
        with fake_ecosim() as ecosim, mock.patch.object(pipeline, "run_ecosim_batch") as per_replicate:
            self.start_at(8, shared_tree=True, keep=DEFAULT_KEEP | {"rarefaction"})
        per_replicate.assert_not_called()
        self.assertEqual(self.names.read_text(), NAMES)
        self.assertEqual(ecosim.prepared, [(self.names, self.rooted)])
        self.assertEqual([length for step, _, length in ecosim.runs if step == "fit"], [4, 10])
        self.assertFalse(self.draw_trees.exists())  # no tree of a replicate's own is left for a later start to take up

    def test_step_7_that_fails_leaves_the_earlier_results(self):
        # A sorted alignment the gene coordinates do not fit (12 bp against a 10 bp header).
        self.put(self.sorted_fasta, "".join(f">{name}\n{seq}AA\n" for name, seq in SEQS.items()))
        self.put(self.unrooted, TREE)
        made = self.made_of_the_earlier_results()
        with self.assertRaises(ValueError):
            self.start_at(7)
        self.assert_kept(self.results + made)

    def made_of_the_earlier_results(self):
        """The summary step 9 made of the finished run's results, beside its comparison tables and its figure:
        what a start at step 9 takes for the sign of a run that has finished."""
        summary = self.out / "ecotype_summary.csv"
        self.put(summary, "from the finished run\n")
        return [summary, *self.tables, self.plot]

    def test_step_7_with_its_inputs_in_place_replaces_the_earlier_results(self):
        self.put(self.sorted_fasta, ALIGNMENT)
        self.put(self.unrooted, TREE)
        made = self.made_of_the_earlier_results()
        self.start_at(7)
        self.assertEqual([path.name for path in self.results if path.exists()], [])
        # Nor is anything left that was made of them: they are not the results of the draws that are there now.
        self.assertEqual([path.name for path in made if path.exists()], [])
        self.assertFalse(self.plot.parent.exists())
        # On the shared tree a replicate is a row of the list of gene subsets, and no FASTA is written for it.
        self.assertEqual(sorted(path.name for path in self.fastas.iterdir()), [NAMES_FASTA])
        self.assertEqual(self.names.read_text(), NAMES)
        self.assertEqual([draw["file"] for draw in read_manifest(self.manifest)],
                         ["sim_species_g1_t1", "full_core_genome"])

    def test_step_7_with_per_replicate_trees_replaces_them_too_and_writes_a_fasta_for_each_replicate(self):
        self.put(self.sorted_fasta, ALIGNMENT)
        self.put(self.unrooted, TREE)
        made = self.made_of_the_earlier_results()
        with mock.patch.object(pipeline, "make_trees_batch", side_effect=first_rows_tree):
            self.start_at(7, shared_tree=False)
        self.assertEqual([path.name for path in self.results + made if path.exists()], [])
        self.assertEqual(sorted(path.name for path in self.fastas.glob("*.fasta")),
                         ["full_core_genome.fasta", "sim_species_g1_t1.fasta"])

    def test_step_9_needs_none_of_the_deleted_inputs(self):
        self.start_at(9)
        self.assertTrue((self.out / "ecotype_summary.csv").exists())
        self.assert_kept(self.tables + self.results)


if __name__ == "__main__":
    unittest.main()
