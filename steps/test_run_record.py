"""Run from the repo root: python -m unittest steps.test_run_record"""
import collections
import contextlib
import io
import json
import os
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pipeline
from steps.download_outgroup import outgroup_label
from steps.parsing import FULL_CORE_XML
from steps.test_oversample import first_rows_tree
from steps.test_rarefaction_counts import fake_ecosim, two_ecotypes

OUTGROUP = "GCF_900000009.1"

# Stands in for NCBI's `datasets`: a list of 30 assemblies, and a download with one tiny genome per accession asked for.
FAKE_DATASETS = """
import json, os, sys, zipfile
args = sys.argv[1:]
if args[0] == "summary":
    for i in range(30):
        print(json.dumps({"accession": f"GCA_{i:09d}.1"}))
elif os.environ.get("FAKE_DATASETS_DOWNLOAD_FAILS"):
    sys.exit(1)
else:
    accessions = open(args[args.index("--inputfile") + 1]).read().split()
    with zipfile.ZipFile(args[args.index("--filename") + 1], "w") as z:
        z.writestr("ncbi_dataset/data/assembly_data_report.jsonl",
                   json.dumps({"accession": accessions[0], "organism": {"organismName": "Other species"}}) + "\\n")
        for accession in accessions:
            z.writestr(f"ncbi_dataset/data/{accession}/{accession}_genomic.fna", f">{accession}\\nACGT\\n")
"""

# Stands in for what EcoSim saves for the full core genome: a tree rooted on the downloaded outgroup, one ecotype.
ECOSIM_RESULT = ('<root><phylogeny><outgroup value="outgroup"/><tree value="(outgroup:1,(a:1,b:1):1);"/></phylogeny>'
                 '<demarcation><ecotypes><ecotype number="1"><member name="a"/><member name="b"/></ecotype></ecotypes>'
                 "</demarcation></root>")


def fake_bakta(fasta, bakta_dir, *_):
    """Stands in for run_bakta: the annotation file it returns, empty."""
    gff = bakta_dir / fasta.stem / f"{fasta.stem}.gff3"
    gff.parent.mkdir(parents=True, exist_ok=True)
    gff.write_text("")
    return gff


class RunRecordTest(unittest.TestCase):
    """pipeline.py's own main() on toy input, up to step 2 and resumed. Stand-ins only for the outside tools:
    NCBI's datasets, the fastANI outgroup choice, Bakta and the version probes."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.folder = self.work / "Test_species"
        self.said = io.StringIO()  # what the pipeline prints, kept out of the test report
        bin_dir = self.work / "bin"
        bin_dir.mkdir()
        (bin_dir / "fake_datasets.py").write_text(FAKE_DATASETS)
        fake = bin_dir / "datasets"
        fake.write_text(f'#!/bin/sh\nexec "{sys.executable}" -I -B "{bin_dir / "fake_datasets.py"}" "$@"\n')
        fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
        cwd = os.getcwd()
        os.chdir(self.work)  # step 1 unpacks its download into the current directory
        self.addCleanup(os.chdir, cwd)
        for patch in (
                mock.patch.dict(os.environ, {"PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}"}),
                mock.patch.object(pipeline, "select_outgroup", return_value=(
                    OUTGROUP, "Other species", {"chosen_max_ani": 90.0, "ingroup_min_ani": 99.0})),
                mock.patch.object(pipeline, "run_bakta", side_effect=fake_bakta),
                mock.patch.object(pipeline, "find_fasttree_executable", return_value="veryfasttree"),
                mock.patch.object(pipeline, "double_precision_route", return_value="flag"),
                mock.patch.object(pipeline, "collect_provenance", return_value={})):
            patch.start()
            self.addCleanup(patch.stop)

    def pipeline(self, *flags):
        work = str(self.work)  # also given as the Bakta database: the stand-in never opens it
        with mock.patch.object(sys, "argv", ["pipeline.py", "--species", "Test species", "--workdir", work,
                                             "--db", work, *flags]), \
                contextlib.redirect_stdout(self.said), contextlib.redirect_stderr(self.said):
            pipeline.main()

    def replot(self, *flags, result=ECOSIM_RESULT):
        """A resume at step 10 with an EcoSim result to draw; returns the interactive tree it writes."""
        ecosim = self.folder / "ecosim_output_core_gene_alignment"
        ecosim.mkdir(exist_ok=True)
        (ecosim / FULL_CORE_XML).write_text(result)
        self.pipeline("--start-step", "10", "--outgroup-id", "outgroup", *flags)
        return ecosim / "ecotype_plots" / f"{Path(FULL_CORE_XML).stem}_interactive.html"

    def record(self):
        return json.loads((self.folder / "run_parameters.json").read_text())

    def resume_at_step_4(self, *flags):
        """A resume at step 4 on the alignment a Panaroo run of the folder would have left: the downloaded
        outgroup and three genomes, two genes. Stand-ins for the tree builder and for Gubbins."""
        results = self.folder / "output_roary" / "results"
        results.mkdir(parents=True, exist_ok=True)
        seqs = {"outgroup": "TTTTTTTTTT", "GCA_1.1": "ACGTACGTAC", "GCA_2.1": "AAGTACGTAC", "GCA_3.1": "ACCTACGTAC"}
        (results / "core_gene_alignment.aln").write_text("".join(f">{name}\n{seq}\n" for name, seq in seqs.items()))
        (results / "core_alignment_header.embl").write_text(
            "FT   feature         1..4\nFT                   /label=geneA.aln\n"
            "FT   feature         5..10\nFT                   /label=geneB.aln\n")
        (results / "gene_presence_absence.csv").write_text(f"Gene,{','.join(seqs)}\n")
        with mock.patch.object(pipeline, "make_trees_batch", side_effect=first_rows_tree), \
                mock.patch.object(pipeline, "gubbins_command", return_value=["run_gubbins.py"]), \
                mock.patch.object(pipeline, "mask_recombinant_regions", return_value={"blocks": 0}):
            self.pipeline("--start-step", "4", *flags)

    def step_8(self, *flags, ecotypes=two_ecotypes):
        """A resume at step 8 alone, on what steps 4 to 7 left, with EcoSim stood in for; returns the stand-in,
        which is self.ecosim too for a resume that does not return.
        ecotypes: what it finds for a replicate (see FakeEcoSimSteps), None for an EcoSim run that fails."""
        helpers = self.work / "ecosim"  # a run through step 8 is refused where EcoSim's helpers are not built
        (helpers / "bin").mkdir(parents=True, exist_ok=True)
        jar = self.work / "ecosim.jar"  # step 8 looks for the jar: not the machine's, which may have none
        jar.write_text("")
        # A run through step 8 is refused without Java and, on the shared tree, without its compiler: both
        # count as installed, whatever this machine has.
        which = shutil.which
        with mock.patch.object(pipeline, "ECOSIM_DIR", str(helpers)), \
                mock.patch.object(pipeline, "ECOSIM_JAR", str(jar)), fake_ecosim(ecotypes) as self.ecosim, \
                mock.patch.object(pipeline.shutil, "which", side_effect=lambda name, *a, **kw:
                                  f"/stand-in/{name}" if name in ("java", "javac") else which(name, *a, **kw)):
            self.pipeline("--start-step", "8", "--stop-step", "8", *flags)
        return self.ecosim

    def test_automatically_chosen_outgroup_is_recorded(self):
        self.pipeline("--stop-step", "2")
        self.assertEqual(self.record()["outgroup"], OUTGROUP)

    def test_resume_is_added_to_the_record_instead_of_replacing_it(self):
        self.pipeline("--sample-size", "6", "--seed", "7", "--clone-threshold", "0", "--stop-step", "2")
        self.replot()
        record = self.record()
        # At the top: the run that drew and annotated the genomes. steps/interactive_tree.py reads species and
        # outgroup there.
        self.assertEqual([record[key] for key in ("species", "outgroup", "sample_size", "seed", "clone_threshold",
                                                  "start_step")], ["Test species", OUTGROUP, 6, 7, 0.0, 1])
        self.assertEqual([(run["start_step"], run["sample_size"], run["outgroup_id"]) for run in record["invocations"]],
                         [(10, 200, "outgroup")])

    def test_interactive_tree_still_names_the_outgroup_after_a_resume(self):
        self.pipeline("--stop-step", "2")
        self.assertIn(f"Rooted with outgroup {OUTGROUP};", self.replot().read_text())

    def test_interactive_tree_names_the_genome_a_resume_rooted_the_tree_on(self):
        # The README's resume form, --start-step 4 --outgroup-id <genome>, after a run with a downloaded outgroup.
        # The record still names that outgroup, but EcoSim's tree is rooted on the genome and holds the
        # downloaded one as an ingroup leaf.
        self.pipeline("--stop-step", "2")
        rooted_on_a_genome = (
            '<root><phylogeny><outgroup value="GCA_000000005.1"/><tree value="(GCA_000000005.1:1,(outgroup:1,b:1):1);"/>'
            '</phylogeny><demarcation><ecotypes><ecotype number="1"><member name="outgroup"/><member name="b"/>'
            "</ecotype></ecotypes></demarcation></root>")
        page = self.replot("--outgroup-id", "GCA_000000005.1", result=rooted_on_a_genome).read_text()
        self.assertEqual(self.record()["outgroup"], OUTGROUP)
        self.assertIn("Rooted with outgroup GCA_000000005.1;", page)
        self.assertNotIn(f"Rooted with outgroup {OUTGROUP}", page)

    def test_failed_resume_leaves_the_original_settings(self):
        self.pipeline("--sample-size", "6", "--stop-step", "2")
        with self.assertRaises(SystemExit):  # there is no alignment to start step 4 from
            # Step 4 only: a run through step 8 is refused before it starts where EcoSim's helpers are not built
            # or, on the shared tree, there is no Java compiler.
            self.pipeline("--start-step", "4", "--stop-step", "4", "--sample-size", "999", "--clone-threshold", "0.5")
        record = self.record()
        self.assertEqual((record["sample_size"], record["clone_threshold"]), (6, 1e-05))
        self.assertEqual([(run["start_step"], run["sample_size"]) for run in record["invocations"]], [(4, 999)])

    def test_a_resume_that_reruns_a_step_puts_that_steps_settings_at_the_top(self):
        # The rerun the pipeline's own warning recommends for a run that was not masked. Every result then
        # comes from the masked run, and the top went on saying mask_recombination false, 1e-05 and 100.
        self.pipeline("--sample-size", "6", "--seed", "7", "--stop-step", "2")
        self.resume_at_step_4("--stop-step", "7", "--mask-recombination", "--clone-threshold", "0", "--replicates", "5",
                              "--gene-counts", "1")
        record = self.record()
        self.assertEqual([record[key] for key in ("mask_recombination", "clone_threshold", "replicates", "gene_counts")],
                         [True, 0.0, 5, [1]])
        # Step 1 was not run again, so what it worked from stays: the resume's own defaults are 200 and 42.
        self.assertEqual([record[key] for key in ("sample_size", "seed", "start_step")], [6, 7, 1])
        self.assertEqual([(run["start_step"], run["sample_size"], run["replicates"]) for run in record["invocations"]],
                         [(4, 200, 5)])

    def test_a_resume_changes_nothing_at_the_top_for_a_step_it_stops_short_of(self):
        self.pipeline("--stop-step", "2")
        self.resume_at_step_4("--stop-step", "4", "--clone-threshold", "0", "--replicates", "5",
                              "--rarefaction-fit", "once")
        record = self.record()
        # Steps 7 and 8 did not run: theirs are still the settings of the first run, which gave neither option.
        self.assertEqual((record["clone_threshold"], record["replicates"], record["rarefaction_fit"]),
                         (0.0, 100, "each"))
        self.assertEqual([(run["replicates"], run["rarefaction_fit"]) for run in record["invocations"]], [(5, "once")])

    def test_the_record_states_how_the_rarefaction_replicates_are_fitted(self):
        self.pipeline("--stop-step", "2")
        self.assertEqual(self.record()["rarefaction_fit"], "each")  # the default
        self.pipeline("--stop-step", "2", "--rarefaction-fit", "once")  # from step 1: the record starts anew
        self.assertEqual(self.record()["rarefaction_fit"], "once")

    def test_a_resume_that_runs_step_8_again_puts_its_fit_at_the_top(self):
        # --rarefaction-fit is a setting of step 8, which runs the replicates: every count in the folder is
        # then from one fit, and the top went on saying each.
        self.pipeline("--stop-step", "2")
        self.resume_at_step_4("--stop-step", "7", "--gene-counts", "1", "--replicates", "2")
        ecosim = self.step_8("--rarefaction-fit", "once", "--replicates", "2")
        record = self.record()
        self.assertEqual(record["rarefaction_fit"], "once")
        self.assertEqual([(run["start_step"], run["rarefaction_fit"]) for run in record["invocations"]],
                         [(4, "each"), (8, "once")])
        # And it is what step 8 did with the two random genes and the two runs of the whole core genome:
        # one fit, the demarcation alone for the three others, and the intervals of the result it chose.
        self.assertEqual(collections.Counter(step for step, _, _ in ecosim.runs),
                         {"fit": 1, "demarcation": 3, "intervals": 1})

    def test_a_step_8_that_ends_without_a_result_leaves_the_fit_at_the_top(self):
        self.pipeline("--stop-step", "2")
        self.resume_at_step_4("--stop-step", "7", "--gene-counts", "1", "--replicates", "2")
        with self.assertRaises(SystemExit) as stopped:
            self.step_8("--rarefaction-fit", "once", "--replicates", "2", ecotypes=lambda length, names: None)
        self.assertEqual(stopped.exception.code, 1, self.said.getvalue())
        self.assertTrue(self.ecosim.runs, self.said.getvalue())  # step 8 did run EcoSim, which gave it nothing
        record = self.record()
        self.assertEqual(record["rarefaction_fit"], "each")  # no count in the folder is from one fit
        self.assertEqual(record["invocations"][-1]["rarefaction_fit"], "once")  # what was asked stays on record

    def a_tree_per_replicate_through_step_7(self):
        """A run through step 7 with --per-replicate-trees: a FASTA and a tree of its own for two replicates of
        one random gene and for the whole core genome. The top of the record then says so."""
        self.pipeline("--stop-step", "2")
        self.resume_at_step_4("--stop-step", "7", "--per-replicate-trees", "--gene-counts", "1", "--replicates", "2")
        self.trees = self.folder / "rarefaction_trees_core_gene_alignment"
        self.assertEqual(sorted(path.name for path in self.trees.iterdir()),
                         ["full_core_genome_tree.nwk", "sim_species_g1_t1_tree.nwk", "sim_species_g1_t2_tree.nwk"])
        self.assertIs(self.record()["shared_tree"], False)

    def test_a_step_8_on_the_one_tree_after_a_step_7_with_a_tree_per_replicate_says_so_at_the_top(self):
        # --shared-tree is a setting of step 7, which sets the replicates up. But a step 8 that is given it in
        # a folder of per-replicate trees runs every replicate again on the full core-genome tree: every count
        # in the folder is then from the one tree, and the top went on saying false.
        self.a_tree_per_replicate_through_step_7()
        with mock.patch.object(pipeline, "run_ecosim_batch") as stock:  # the runner for a tree per replicate
            ecosim = self.step_8("--shared-tree", "--replicates", "2")
        stock.assert_not_called()
        record = self.record()
        self.assertIs(record["shared_tree"], True)
        self.assertEqual([(run["start_step"], run["shared_tree"]) for run in record["invocations"]],
                         [(4, False), (8, True)])
        # And it is what step 8 did: EcoSim read the one rooted tree, and ran the two random genes and two runs
        # of the whole core genome on it.
        self.assertEqual([tree.name for _, tree in ecosim.prepared], ["Test species.nwk"])
        self.assertEqual(collections.Counter(step for step, _, _ in ecosim.runs), {"fit": 4, "intervals": 1})
        self.assertFalse(self.trees.exists())

    def test_a_step_8_that_takes_up_the_per_replicate_trees_leaves_the_top_as_step_7_set_it(self):
        # A start at step 8 that names neither kind goes on with the trees that are there.
        self.a_tree_per_replicate_through_step_7()
        with mock.patch.object(pipeline, "run_ecosim_batch", return_value=(3, 0)) as stock:
            ecosim = self.step_8("--replicates", "2")
        stock.assert_called_once()
        self.assertEqual(stock.call_args.kwargs["tree_dir"], str(self.trees.resolve()))
        self.assertEqual((ecosim.prepared, ecosim.runs), ([], []))  # no replicate on the one tree
        record = self.record()
        self.assertIs(record["shared_tree"], False)
        # The start was given neither option, and its own entry says which kind of tree it found and ran on:
        # it said null before, and nothing in the record told what the counts of that start were made on.
        self.assertEqual([(run["start_step"], run["shared_tree"]) for run in record["invocations"]],
                         [(4, False), (8, False)])

    def test_a_step_8_on_the_one_tree_that_ends_without_a_result_leaves_the_top_as_it_was(self):
        self.a_tree_per_replicate_through_step_7()
        with mock.patch.object(pipeline, "run_ecosim_batch") as stock, self.assertRaises(SystemExit) as stopped:
            self.step_8("--shared-tree", "--replicates", "2", ecotypes=lambda length, names: None)
        self.assertEqual(stopped.exception.code, 1, self.said.getvalue())
        stock.assert_not_called()
        self.assertTrue(self.ecosim.runs, self.said.getvalue())  # step 8 did run EcoSim, which gave it nothing
        record = self.record()
        self.assertIs(record["shared_tree"], False)  # no count in the folder is from the one tree
        self.assertIs(record["invocations"][-1]["shared_tree"], True)  # what was asked stays on record

    def test_the_rerun_of_a_step_8_on_the_one_tree_says_so_at_the_top_without_being_given_the_option_again(self):
        # The step 8 above removed the per-replicate trees before it ran, and what it printed names
        # --start-step 8 as the way on. That rerun finds no tree of a replicate's own, so it runs on the one
        # tree like the run it goes on from: every count in the folder is then from the one tree.
        self.a_tree_per_replicate_through_step_7()
        with mock.patch.object(pipeline, "run_ecosim_batch") as stock:
            with self.assertRaises(SystemExit):
                self.step_8("--shared-tree", "--replicates", "2", ecotypes=lambda length, names: None)
            self.assertIn("The inputs and the replicates that did finish are kept: --start-step 8 goes on from them, "
                          "and runs every replicate again if EcoSim or its helper programs were changed in between.\n",
                          self.said.getvalue())
            self.assertFalse(self.trees.exists())
            ecosim = self.step_8("--replicates", "2")
        stock.assert_not_called()
        self.assertEqual([tree.name for _, tree in ecosim.prepared], ["Test species.nwk"])
        self.assertEqual(collections.Counter(step for step, _, _ in ecosim.runs), {"fit": 4, "intervals": 1})
        record = self.record()
        self.assertIs(record["shared_tree"], True)
        # The rerun's own entry says it too, though the option was not given to it.
        self.assertEqual([(run["start_step"], run["shared_tree"]) for run in record["invocations"]],
                         [(4, False), (8, True), (8, True)])

    def test_a_step_8_given_neither_tree_option_says_at_the_top_that_it_ran_on_the_one_tree(self):
        # The default: neither option at step 7 or at step 8, and the record said null in every place.
        self.pipeline("--stop-step", "2")
        self.resume_at_step_4("--stop-step", "7", "--gene-counts", "1", "--replicates", "2")
        self.assertIsNone(self.record()["shared_tree"])
        self.step_8("--replicates", "2")
        record = self.record()
        self.assertIs(record["shared_tree"], True)
        self.assertEqual([(run["start_step"], run["shared_tree"]) for run in record["invocations"]],
                         [(4, None), (8, True)])

    def test_the_run_that_started_the_record_is_told_at_the_top_which_tree_its_step_8_ran_on(self):
        # No resume is on record: the top is that invocation's own settings, where the tree option it was not
        # given says null. Its step 8 says there what it ran on.
        self.pipeline("--stop-step", "2")
        before = self.record()
        self.assertNotIn("invocations", before)
        self.assertIsNone(before["shared_tree"])
        pipeline._record_step_settings(self.folder, 8, shared_tree=True)  # as run_tree_pipeline's step 8 does
        self.assertEqual(self.record(), {**before, "shared_tree": True})

    def test_a_step_8_that_is_given_the_tree_option_keeps_it_in_its_own_entry(self):
        self.pipeline("--stop-step", "2")
        self.resume_at_step_4("--stop-step", "7", "--gene-counts", "1", "--replicates", "2")
        self.step_8("--shared-tree", "--replicates", "2")
        record = self.record()
        self.assertEqual((record["shared_tree"], record["invocations"][-1]["shared_tree"]), (True, True))

    def with_fastbaps_counted(self):
        """For a step 8 with --fastbaps on a machine without R: the check before the run finds R, and fastbaps
        gives one cluster for every gene subset it is asked about."""
        stack = contextlib.ExitStack()
        stack.enter_context(mock.patch.object(pipeline, "_delimitation_unavailable", return_value=[]))
        self.fastbaps_asked = stack.enter_context(mock.patch.object(
            pipeline, "fastbaps_rarefaction", side_effect=lambda fasta, columns, *_, **__: [1] * len(columns)))
        return stack

    def test_a_step_8_that_stores_fastbaps_numbers_says_fastbaps_at_the_top(self):
        # --fastbaps is a setting of step 6, where fastbaps itself runs. Given to a start at step 8 for the
        # first time, it has step 8 count fastbaps on the gene subsets: the folder then holds numbers of
        # fastbaps, and the top went on saying false.
        self.pipeline("--stop-step", "2")
        self.resume_at_step_4("--stop-step", "7", "--gene-counts", "1", "--replicates", "2")
        self.assertIs(self.record()["fastbaps"], False)
        with self.with_fastbaps_counted():
            self.step_8("--fastbaps", "--replicates", "2")
        self.fastbaps_asked.assert_called_once()
        record = self.record()
        self.assertIs(record["fastbaps"], True)
        self.assertEqual([(run["start_step"], run["fastbaps"]) for run in record["invocations"]],
                         [(4, False), (8, True)])
        counts = self.folder / "ecosim_output_core_gene_alignment" / "rarefaction_replicates.jsonl.gz"
        self.assertTrue(counts.exists())

    def test_a_step_8_whose_rarefaction_of_fastbaps_fails_leaves_fastbaps_at_the_top_as_it_was(self):
        self.pipeline("--stop-step", "2")
        self.resume_at_step_4("--stop-step", "7", "--gene-counts", "1", "--replicates", "2")
        with mock.patch.object(pipeline, "_delimitation_unavailable", return_value=[]), \
                mock.patch.object(pipeline, "fastbaps_rarefaction", side_effect=RuntimeError("R stopped")):
            self.step_8("--fastbaps", "--replicates", "2")
        self.assertIn("Warning: the rarefaction of fastbaps failed: R stopped\n", self.said.getvalue())
        record = self.record()
        self.assertIs(record["fastbaps"], False)  # no number of fastbaps is in the folder
        self.assertIs(record["invocations"][-1]["fastbaps"], True)  # what was asked stays on record

    def test_a_step_8_without_fastbaps_leaves_what_step_6_recorded(self):
        # Step 6 ran fastbaps (here it warns: there is no R), and a later step 8 without the option does not
        # take that off the record.
        self.pipeline("--stop-step", "2")
        with mock.patch.object(pipeline, "_delimitation_unavailable", return_value=[]):
            self.resume_at_step_4("--stop-step", "7", "--gene-counts", "1", "--replicates", "2", "--fastbaps")
        self.assertIs(self.record()["fastbaps"], True)
        self.step_8("--replicates", "2")
        record = self.record()
        self.assertIs(record["fastbaps"], True)
        self.assertIs(record["invocations"][-1]["fastbaps"], False)

    def test_replicates_at_the_top_is_step_8s_number_where_step_7_drew_no_random_subset(self):
        # --replicates is a setting of step 7, which draws so many subsets for a gene number. Here the one
        # gene number asked for is above the two genes there are, so the list holds the whole core genome
        # alone, and how often that is run is the number the start at step 8 is given.
        self.pipeline("--stop-step", "2")
        self.resume_at_step_4("--stop-step", "7", "--gene-counts", "500", "--replicates", "2")
        self.assertEqual(self.record()["replicates"], 2)
        ecosim = self.step_8("--replicates", "5")
        self.assertEqual(collections.Counter(step for step, _, _ in ecosim.runs), {"fit": 5, "intervals": 1})
        record = self.record()
        self.assertEqual(record["replicates"], 5)
        self.assertEqual([(run["start_step"], run["replicates"]) for run in record["invocations"]], [(4, 2), (8, 5)])

    def test_so_it_is_where_step_7_ran_every_gene_once_and_drew_no_other_subset(self):
        # --each-gene: each of the two genes once at the one-gene level, which is no number of random subsets.
        self.pipeline("--stop-step", "2")
        self.resume_at_step_4("--stop-step", "7", "--gene-counts", "1", "--each-gene", "--replicates", "2")
        ecosim = self.step_8("--replicates", "3")
        # The two genes, and the whole core genome three times.
        self.assertEqual(collections.Counter(step for step, _, _ in ecosim.runs), {"fit": 5, "intervals": 1})
        record = self.record()
        self.assertEqual((record["replicates"], record["each_gene"]), (3, True))

    def test_replicates_at_the_top_stays_step_7s_number_where_it_drew_random_subsets(self):
        # The whole core genome is then run as often as step 7 drew subsets, whatever step 8 is given.
        self.pipeline("--stop-step", "2")
        self.resume_at_step_4("--stop-step", "7", "--gene-counts", "1", "--replicates", "2")
        ecosim = self.step_8("--replicates", "5")
        self.assertEqual(collections.Counter(step for step, _, _ in ecosim.runs), {"fit": 4, "intervals": 1})
        record = self.record()
        self.assertEqual(record["replicates"], 2)
        self.assertEqual([(run["start_step"], run["replicates"]) for run in record["invocations"]], [(4, 2), (8, 5)])

    def test_a_step_8_that_stops_before_it_is_done_changes_none_of_these_at_the_top(self):
        # The tree mode, fastbaps and the number of runs of the whole core genome are put there as step 8
        # finishes, like its own settings: a step 8 that gave no result has made no count with them.
        self.a_tree_per_replicate_through_step_7()
        before = {name: self.record()[name] for name in ("shared_tree", "fastbaps", "replicates", "rarefaction_fit")}
        self.assertEqual(before, {"shared_tree": False, "fastbaps": False, "replicates": 2, "rarefaction_fit": "each"})
        with self.with_fastbaps_counted(), mock.patch.object(pipeline, "run_ecosim_batch"), \
                self.assertRaises(SystemExit) as stopped:
            self.step_8("--shared-tree", "--fastbaps", "--replicates", "5", "--rarefaction-fit", "once",
                        ecotypes=lambda length, names: None)
        self.assertEqual(stopped.exception.code, 1, self.said.getvalue())
        self.fastbaps_asked.assert_not_called()
        record = self.record()
        self.assertEqual({name: record[name] for name in before}, before)
        latest = record["invocations"][-1]  # what was asked stays on record
        self.assertEqual({name: latest[name] for name in before},
                         {"shared_tree": True, "fastbaps": True, "replicates": 5, "rarefaction_fit": "once"})

    def test_a_resume_at_step_8_without_the_fit_records_the_fit_it_went_on_with(self):
        # A step 8 with one fit is cut short; the start that completes it does not repeat the option and goes on
        # in that way: its counts are from one fit, and its entry says so although the option was not given.
        self.pipeline("--stop-step", "2")
        self.resume_at_step_4("--stop-step", "7", "--gene-counts", "1", "--replicates", "2")
        runs = []

        def cut_short(length, names):
            runs.append(length)
            if len(runs) == 3:
                raise KeyboardInterrupt
            return two_ecotypes(length, names)
        with self.assertRaises(KeyboardInterrupt):
            self.step_8("--rarefaction-fit", "once", ecotypes=cut_short)
        self.step_8()
        record = self.record()
        self.assertEqual(record["rarefaction_fit"], "once")
        self.assertEqual([(run["start_step"], run["rarefaction_fit"]) for run in record["invocations"]],
                         [(4, "each"), (8, "once"), (8, "once")])

    def test_a_resume_after_step_8_records_the_fit_in_its_own_entry_only(self):
        self.pipeline("--stop-step", "2")
        self.replot("--rarefaction-fit", "once")  # step 10 runs no replicate
        record = self.record()
        self.assertEqual(record["rarefaction_fit"], "each")
        self.assertEqual([run["rarefaction_fit"] for run in record["invocations"]], ["once"])

    def test_a_start_at_step_2_on_genomes_step_1_did_not_draw_begins_a_new_record(self):
        # The window's Local genome folder mode copies genomes into input/ and starts at step 2. A second such
        # run, on other genomes, was filed as a resume of the first one.
        self.pipeline("--sample-size", "6", "--seed", "7", "--stop-step", "2")  # deletes input/ after annotating
        (self.folder / "input").mkdir()
        for name in ("isolate_1", "isolate_2"):
            (self.folder / "input" / f"{name}.fna").write_text(f">{name}\nACGT\n")
        self.pipeline("--start-step", "2", "--stop-step", "2", "--clone-threshold", "0")
        record = self.record()
        self.assertEqual((record["start_step"], record["clone_threshold"], record["seed"]), (2, 0.0, 42))
        self.assertNotIn("invocations", record)

    def test_a_start_at_step_2_without_genomes_does_not_begin_a_new_record(self):
        self.pipeline("--sample-size", "6", "--stop-step", "2")  # deletes input/ after annotating
        with self.assertRaises(SystemExit):  # no FASTA files to annotate
            self.pipeline("--start-step", "2", "--stop-step", "2", "--sample-size", "999", "--no-auto-outgroup")
        record = self.record()
        self.assertEqual(record["sample_size"], 6)
        self.assertEqual([run["sample_size"] for run in record["invocations"]], [999])

    def test_resume_at_step_2_names_the_outgroup_it_chooses(self):
        self.pipeline("--sample-size", "6", "--seed", "7", "--stop-step", "1")
        self.assertEqual((self.record()["sample_size"], self.record()["outgroup"]), (6, None))
        self.pipeline("--start-step", "2", "--stop-step", "2")
        record = self.record()
        self.assertEqual((record["sample_size"], record["seed"], record["outgroup"]), (6, 7, OUTGROUP))
        self.assertEqual([(run["start_step"], run["outgroup"]) for run in record["invocations"]], [(2, OUTGROUP)])

    def test_rerun_that_cannot_download_leaves_the_earlier_record(self):
        self.pipeline("--sample-size", "6", "--stop-step", "2")
        record = self.record()
        with mock.patch.dict(os.environ, {"FAKE_DATASETS_DOWNLOAD_FAILS": "1"}), self.assertRaises(SystemExit):
            self.pipeline("--sample-size", "9", "--stop-step", "2")
        self.assertEqual(self.record(), record)
        drawn = json.loads((self.folder / "sampled_accessions.json").read_text())
        self.assertEqual(len(drawn["accessions"]), 7)  # still the first run's 6 plus 15%, not the 11 asked for now

    def test_run_that_cannot_choose_an_outgroup_still_records_what_it_drew(self):
        with mock.patch.object(pipeline, "select_outgroup", side_effect=RuntimeError("no candidate")), \
                self.assertRaises(SystemExit):
            self.pipeline("--sample-size", "6", "--stop-step", "2")
        self.assertEqual((self.record()["sample_size"], self.record()["outgroup"]), (6, None))

    def test_unreadable_record_does_not_stop_a_resume(self):
        self.pipeline("--stop-step", "2")
        (self.folder / "run_parameters.json").write_text("{")
        self.replot()
        self.assertEqual(self.record()["start_step"], 10)

    def test_readme_resume_flags_keep_outgroup_json(self):
        self.pipeline("--stop-step", "2")
        self.replot("--no-auto-outgroup")
        self.assertTrue((self.folder / "outgroup.json").exists())
        # The name step 10 and a later re-plot put on the root.
        self.assertEqual(outgroup_label(self.folder / "outgroup.json"), f"Other species ({OUTGROUP})")
        self.assertEqual(self.record()["outgroup"], OUTGROUP)

    def test_annotating_without_an_outgroup_still_removes_an_earlier_outgroup_json(self):
        self.pipeline("--stop-step", "1")
        (self.folder / "outgroup.json").write_text(json.dumps({"accession": OUTGROUP}))  # left by an earlier run
        self.pipeline("--start-step", "2", "--stop-step", "2", "--no-auto-outgroup")
        self.assertFalse((self.folder / "outgroup.json").exists())

    def test_step_1_saves_the_accessions_it_drew(self):
        self.pipeline("--sample-size", "5", "--stop-step", "1")
        saved = self.folder / "sampled_accessions.json"
        self.assertTrue(saved.exists())
        drawn = json.loads(saved.read_text())
        self.assertEqual(drawn["assemblies_listed"], 30)
        self.assertEqual(len(drawn["accessions"]), 6)  # 5 plus the default 15% oversampling, rounded up
        self.assertEqual(sorted(drawn["accessions"]), sorted(p.stem for p in (self.folder / "input").glob("*.fna")))


class ToolVersionTest(unittest.TestCase):
    def test_bakta_panaroo_and_mafft_are_probed_where_the_steps_run_them(self):
        # A machine that still has the old bakta_env and panaroo_env, holding other versions than PATH does.
        def fake_run(cmd, **_):
            if cmd[:3] == ["conda", "run", "-n"]:
                return subprocess.CompletedProcess(cmd, 0, stdout=f"{cmd[4]} 9.9.9 from {cmd[3]}\n", stderr="")
            if cmd[0] in ("bakta", "panaroo", "mafft"):
                return subprocess.CompletedProcess(cmd, 0, stdout=f"{cmd[0]} 1.0.0\n", stderr="")
            return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="")

        with mock.patch.object(pipeline.subprocess, "run", side_effect=fake_run):
            software = pipeline.collect_provenance(None)
        # run_bakta calls bare `bakta`, and Panaroo (which calls mafft) runs under the pipeline's own interpreter.
        self.assertEqual([software[tool] for tool in ("bakta", "panaroo", "mafft")],
                         ["bakta 1.0.0", "panaroo 1.0.0", "mafft 1.0.0"])
        # Gubbins is the one tool the pipeline runs through `conda run`, so its environment is still asked first.
        self.assertEqual(software["gubbins"], "run_gubbins.py 9.9.9 from gubbins")


if __name__ == "__main__":
    unittest.main()
