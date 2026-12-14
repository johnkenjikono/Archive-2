"""Run from the repo root: python -m unittest steps.test_rarefaction_trees"""
import contextlib
import csv
import io
import os
import shutil
import subprocess
import tempfile
import time
import unittest
from pathlib import Path
from unittest import mock

import pipeline
from pipeline import run_tree_pipeline
from steps import run_ecosim
from steps.parsing import FULL_CORE_XML, parse_ecosim_xml
from steps.rarefaction import NAMES_FASTA
from steps.rarefaction_counts import COUNTS_TABLE, STORE, read_store
from steps.test_rarefaction_counts import fake_ecosim, two_ecotypes

SEQS = {"outgroup": "TTTTTTTTTT", "a": "ACGTACGTAC", "b": "AAGTACGTAC", "c": "ACCTACGTAC"}
TREE = "(outgroup:1,(a:0.1,(b:0.1,c:0.1):0.1):0.1);\n"
# The alignment columns of each core gene in the header that RarefactionTreeModeTest writes.
GENE_BP = {"geneA.aln": 4, "geneB.aln": 6}
# The genomes as step 7 lists them for EcoSim on the shared tree, the outgroup first.
NAMES = ">outgroup\nA\n>a\nA\n>b\nA\n>c\nA\n"
# The least an EcoSim result file needs for step 8 to count the run as done.
RESULT = "<ecosim><hillclimb><result/></hillclimb><demarcation><ecotypes><ecotype/></ecotypes></demarcation></ecosim>"


def fake_make_trees(final_folder, tree_folder, **_):
    """Stands in for VeryFastTree: one tree per FASTA, named as make_trees_batch names them."""
    Path(tree_folder).mkdir(parents=True, exist_ok=True)
    for fasta in Path(final_folder).glob("*.fasta"):
        (Path(tree_folder) / f"{fasta.stem}_tree.nwk").write_text(TREE)


def fake_reroot(fasta, unrooted, rooted, outgroup_name=None):
    shutil.copy(unrooted, rooted)
    return True


def not_the_whole_core_genome(length, names):
    """For run_steps(ecotypes=...): EcoSim fails on the whole core genome, 10 columns, and on no gene subset."""
    return None if length == 10 else two_ecotypes(length, names)


def only_the_whole_core_genome(length, names):
    """For run_steps(ecotypes=...): EcoSim fails on every gene subset, and not on the whole core genome."""
    return two_ecotypes(length, names) if length == 10 else None


def star_tree(seqs):
    return "(" + ",".join(f"{name}:{seq.count('A')}" for name, seq in seqs.items()) + ");\n"


def sequence_trees(final_folder, tree_folder, **_):
    """Stands in for VeryFastTree: a star tree per FASTA whose branch lengths come from the sequences."""
    Path(tree_folder).mkdir(parents=True, exist_ok=True)
    for fasta in Path(final_folder).glob("*.fasta"):
        seqs = dict(record.split() for record in fasta.read_text().split(">")[1:])
        (Path(tree_folder) / f"{fasta.stem}_tree.nwk").write_text(star_tree(seqs))


class TreeCacheTest(unittest.TestCase):
    """Step 5 reuses a cached tree only for the sorted FASTA it was built from."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        results = self.base / "output_roary" / "results"
        results.mkdir(parents=True)
        self.alignment = results / "core_gene_alignment.aln"
        (results / "core_alignment_header.embl").write_text("")
        self.draw_trees = [self.base / "pipeline_temp_core_gene_alignment" / "rarefaction_trees_unrooted",
                           self.base / "rarefaction_trees_core_gene_alignment"]

    def run_to_step_5(self, seqs):
        """Steps 4-5 on seqs. Returns how many times the tree builder ran and the tree step 5 saved."""
        self.alignment.write_text("".join(f">{n}\n{s}\n" for n, s in seqs.items()))
        with mock.patch.object(pipeline, "make_trees_batch", side_effect=sequence_trees) as make_trees, \
                contextlib.redirect_stdout(io.StringIO()):
            run_tree_pipeline(str(self.alignment), 4, "outgroup", str(self.base), threads=1, stop_step=5)
        saved = self.base / "ecosim_output_core_gene_alignment" / "full_core_tree_support.nwk"
        return make_trees.call_count, saved.read_text()

    def test_same_names_with_other_sequences_rebuild_the_tree(self):
        first = {"outgroup": "TTTTTTTT", "a": "ACGTACGT", "b": "AAGTACGT", "c": "ACCTACGT"}
        # Another outgroup genome is still named outgroup, so the leaf names say nothing.
        second = {**first, "outgroup": "TTTTAAAA"}
        self.assertEqual(self.run_to_step_5(first), (1, star_tree(first)))
        for folder in self.draw_trees:  # per-draw trees an earlier --per-replicate-trees run built on first
            folder.mkdir()
            (folder / "sim_species_g1_t1_tree.nwk").write_text(star_tree(first))
        self.assertEqual(self.run_to_step_5(second), (1, star_tree(second)))
        self.assertEqual([folder for folder in self.draw_trees if folder.exists()], [])

    def test_the_same_sequences_keep_the_cached_trees(self):
        seqs = {"outgroup": "TTTTTTTT", "a": "ACGTACGT", "b": "AAGTACGT", "c": "ACCTACGT"}
        self.run_to_step_5(seqs)
        for folder in self.draw_trees:
            folder.mkdir()
        self.assertEqual(self.run_to_step_5(seqs), (0, star_tree(seqs)))
        self.assertEqual([folder for folder in self.draw_trees if not folder.exists()], [])


class RarefactionTreeModeTest(unittest.TestCase):
    """Steps 7-8 with tree building and EcoSim mocked out."""
    folder = ""  # the species folder, under the temporary directory

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name) / self.folder
        results = self.base / "output_roary" / "results"
        results.mkdir(parents=True)
        self.alignment = results / "core_gene_alignment.aln"
        self.alignment.write_text("".join(f">{n}\n{s}\n" for n, s in SEQS.items()))
        (results / "core_alignment_header.embl").write_text(
            "FT   feature         1..4\nFT                   /label=geneA.aln\n"
            "FT   feature         5..10\nFT                   /label=geneB.aln\n")
        # What steps 4-6 leave behind.
        temp = self.base / "pipeline_temp_core_gene_alignment"
        (temp / "tree_rdy_fastas").mkdir(parents=True)
        self.sorted_fasta = temp / "tree_rdy_fastas" / "core_gene_alignment_sorted.fasta"
        self.sorted_fasta.write_text(self.alignment.read_text())
        (temp / "trees_final").mkdir()
        self.unrooted = temp / "trees_final" / "core_gene_alignment_sorted_tree.nwk"
        self.unrooted.write_text(TREE)
        self.rooted = self.base / "rerooted_trees" / "core_gene_alignment.nwk"
        self.rooted.parent.mkdir()
        self.rooted.write_text(TREE)
        self.inputs = self.base / "rarefaction_fastas_core_gene_alignment"
        self.draw_trees = self.base / "rarefaction_trees_core_gene_alignment"
        self.out = self.base / "ecosim_output_core_gene_alignment"
        jar = self.base / "ecosim.jar"
        jar.write_text("")
        self.patches = [mock.patch.object(pipeline, "ECOSIM_JAR", str(jar)),
                        mock.patch.object(pipeline, "make_trees_batch", side_effect=fake_make_trees),
                        mock.patch.object(pipeline, "reroot_tree_by_first_fasta", side_effect=fake_reroot),
                        mock.patch.object(pipeline, "run_ecosim_batch", return_value=(1, 0))]

    def run_steps(self, start_step=7, ecotypes=two_ecotypes, **kwargs):
        """Runs the steps from start_step to step 8 (stop_step: to an earlier one). Returns the mock of the tree
        builder, the mock of the stock EcoSim runner, which only a run with a tree per replicate calls, and
        the stand-in for EcoSim on the shared tree, which notes what the default run had EcoSim do
        (steps.test_rarefaction_counts.FakeEcoSimSteps; ecotypes is its answer to a run). What the run
        printed, errors too, is kept in self.log."""
        settings = {"stop_step": 8, "gene_counts": [1], "replicates": 2, "keep": {"rarefaction", "rerooted_tree"},
                    **kwargs}
        log = io.StringIO()
        try:
            with self.patches[0], self.patches[1] as make_trees, self.patches[2], self.patches[3] as batch, \
                    fake_ecosim(ecotypes) as ecosim, contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
                run_tree_pipeline(str(self.alignment), start_step, "outgroup", str(self.base), threads=1, **settings)
        finally:
            self.log = log.getvalue()
        return make_trees, batch, ecosim

    def assert_ran_on_the_full_tree(self, batch, ecosim):
        """Step 8 ran on the one rooted tree: EcoSim read it once, with the genomes' names, and fitted every
        gene subset of rarefaction_genes.csv and the whole core genome, as often as a gene number has
        subsets, each at its own alignment length. The stock runner, which takes a FASTA and a tree per
        run, was not called."""
        batch.assert_not_called()
        self.assertEqual(ecosim.prepared, [(self.inputs / NAMES_FASTA, self.rooted)])
        with open(self.out / "rarefaction_genes.csv", newline="") as handle:
            length = {row["file"]: int(row["alignment_bp"]) for row in csv.DictReader(handle)}
        replicates = [(name, length[name]) for name in ("sim_species_g1_t1", "sim_species_g1_t2")] \
            + [(f"full_core_genome_t{trial}", length["full_core_genome"]) for trial in (1, 2)]
        self.assertEqual(sorted(run for run in ecosim.runs if run[0] == "fit"),
                         sorted(("fit", f"{name}_project.xml", bp) for name, bp in replicates))

    def test_per_replicate_trees_builds_one_tree_per_draw(self):
        make_trees, batch, ecosim = self.run_steps(shared_tree=False)
        make_trees.assert_called_once()
        kwargs = batch.call_args.kwargs
        self.assertEqual(kwargs["tree_dir"], str(self.draw_trees))
        self.assertIsNone(kwargs["full_tree_path"])  # no tree for a draw to fall back on
        self.assertEqual(sorted(p.name for p in self.draw_trees.glob("*.nwk")),
                         ["full_core_genome_tree.nwk", "sim_species_g1_t1_tree.nwk", "sim_species_g1_t2_tree.nwk"])
        self.assertEqual(len(list((self.base / "rarefaction_fastas_core_gene_alignment").glob("*.fasta"))), 3)
        self.assertEqual(ecosim.prepared, [])  # EcoSim's single steps on the one tree are the other mode's

    def test_a_draw_without_its_own_tree_is_not_run_on_the_full_tree(self):
        # The tree builder fails on one draw. On the full tree that draw would repeat the full core genome's
        # binning and be averaged as a replicate: what step 8 refuses when every per-draw tree is missing.
        def no_tree_for_one_draw(final_folder, tree_folder, **_):
            fake_make_trees(final_folder, tree_folder)
            (Path(tree_folder) / "sim_species_g1_t2_tree.nwk").unlink()

        tree_of = {}

        def fake_java(cmd, **_):
            """Stands in for EcoSim: notes the tree each FASTA was run on and saves a result."""
            args = dict(arg.split("=", 1) for arg in cmd if arg[:3] in ("-s=", "-p=", "-o="))
            tree_of[Path(args["-s"]).stem] = Path(args["-p"])
            Path(args["-o"]).write_text(RESULT)
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

        with self.patches[0], self.patches[2], \
                mock.patch.object(pipeline, "make_trees_batch", side_effect=no_tree_for_one_draw), \
                mock.patch.object(run_ecosim.shutil, "which", return_value="/usr/bin/java"), \
                mock.patch.object(run_ecosim.subprocess, "run", side_effect=fake_java), \
                contextlib.redirect_stdout(io.StringIO()), self.assertRaises(SystemExit) as stopped:
            run_tree_pipeline(str(self.alignment), 7, "outgroup", str(self.base), threads=1, stop_step=8,
                              gene_counts=[1], replicates=2, shared_tree=False)
        self.assertEqual(tree_of, {stem: (self.draw_trees / f"{stem}_tree.nwk").resolve()
                                   for stem in ("full_core_genome", "sim_species_g1_t1")})
        self.assertEqual(sorted(p.name for p in self.out.glob("*_results.xml")),
                         ["full_core_genome_results.xml", "sim_species_g1_t1_results.xml"])
        # The draw is counted as a failed run: step 8 stops, and keeps its inputs, instead of going on as a
        # success with one replicate fewer.
        self.assertEqual(stopped.exception.code, 1)
        self.assertEqual(sorted(p.name for p in (self.base / "rarefaction_fastas_core_gene_alignment").glob("*.fasta")),
                         ["full_core_genome.fasta", "sim_species_g1_t1.fasta", "sim_species_g1_t2.fasta"])

    def test_the_stop_for_a_draw_without_a_tree_says_that_step_8_cannot_build_it(self):
        # Step 8 builds no trees, so "--start-step 8, which repeats only the failed run(s)" ended in the same
        # stop each time, and step 7b's own line for the draw read as a skip.
        def no_tree_for_one_draw(final_folder, tree_folder, **_):
            fake_make_trees(final_folder, tree_folder)
            (Path(tree_folder) / "sim_species_g1_t2_tree.nwk").unlink()

        def fake_java(cmd, **_):
            Path(next(arg[3:] for arg in cmd if arg.startswith("-o="))).write_text(RESULT)
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

        def stopped_run(start_step):
            log = io.StringIO()
            with self.patches[0], self.patches[2], \
                    mock.patch.object(pipeline, "make_trees_batch", side_effect=no_tree_for_one_draw), \
                    mock.patch.object(run_ecosim.shutil, "which", return_value="/usr/bin/java"), \
                    mock.patch.object(run_ecosim.subprocess, "run", side_effect=fake_java), \
                    contextlib.redirect_stdout(log), self.assertRaises(SystemExit):
                run_tree_pipeline(str(self.alignment), start_step, "outgroup", str(self.base), threads=1, stop_step=8,
                                  gene_counts=[1], replicates=2, shared_tree=False)
            return log.getvalue()

        first = stopped_run(7)
        built = next(line for line in first.splitlines() if "sim_species_g1_t2: no tree was built" in line)
        self.assertIn("step 8 will stop", built)
        for said in (first, stopped_run(8)):  # the rerun at step 8 ends the same way, and says the same
            stop = said[said.index("EcoSim failed on 1 of 3 run(s)"):]
            self.assertIn("sim_species_g1_t2", stop)
            self.assertIn("Step 8 builds no trees", stop)
            self.assertIn("start at step 7", stop)
            self.assertIn("--start-step 9", stop)

    def test_default_runs_every_draw_against_the_full_tree(self):
        make_trees, batch, ecosim = self.run_steps()
        make_trees.assert_not_called()
        self.assertFalse(self.draw_trees.exists())
        self.assert_ran_on_the_full_tree(batch, ecosim)
        # On that tree a draw is the length of its genes and nothing more, so no FASTA is written for it.
        self.assertEqual([path.name for path in self.inputs.glob("*.fasta")], [NAMES_FASTA])

    def test_default_step_7_writes_the_genome_names_and_no_fasta_per_draw(self):
        # Not in name order: EcoSim takes the first genome for the outgroup, so the alignment's order is kept.
        order = ["outgroup", "c", "a", "b"]
        self.sorted_fasta.write_text("".join(f">{name}\n{SEQS[name]}\n" for name in order))
        self.run_steps(stop_step=7)
        self.assertEqual([path.name for path in self.inputs.iterdir()], [NAMES_FASTA])
        self.assertEqual((self.inputs / NAMES_FASTA).read_text(), "".join(f">{name}\nA\n" for name in order))
        # What stands for a draw is in the table of the draws: the length of its genes' alignment.
        with open(self.out / "rarefaction_genes.csv", newline="") as handle:
            draws = list(csv.DictReader(handle))
        self.assertEqual([(draw["file"], draw["gene_count"], draw["trial"]) for draw in draws],
                         [("sim_species_g1_t1", "1", "1"), ("sim_species_g1_t2", "1", "2"),
                          ("full_core_genome", "2", "")])
        self.assertEqual([int(draw["alignment_bp"]) for draw in draws],
                         [GENE_BP[draws[0]["genes"]], GENE_BP[draws[1]["genes"]], 10])

    def test_both_tree_modes_draw_the_same_gene_subsets_for_a_seed(self):
        def drawn(**settings):
            self.run_steps(stop_step=7, replicates=16, **settings)
            return (self.out / "rarefaction_genes.csv").read_text()

        on_the_shared_tree = drawn(seed=1)
        # So the modes can be compared: between their replicates the tree is all that differs.
        self.assertEqual(drawn(seed=1, shared_tree=False), on_the_shared_tree)
        self.assertNotEqual(drawn(seed=2), on_the_shared_tree)  # the seed of the run, not a fixed one

    def test_each_gene_on_the_shared_tree_runs_every_gene_at_its_own_length(self):
        # One draw per core gene, in name order, so the lengths are known: 4 and 6 columns. The whole core
        # genome is run as often as --replicates says all the same.
        _, batch, ecosim = self.run_steps(each_gene=True, replicates=3)
        batch.assert_not_called()
        self.assertEqual(sorted(run for run in ecosim.runs if run[0] == "fit"),
                         sorted([("fit", "sim_species_g1_t1_project.xml", 4),
                                 ("fit", "sim_species_g1_t2_project.xml", 6)]
                                + [("fit", f"full_core_genome_t{trial}_project.xml", 10) for trial in (1, 2, 3)]))

    def test_default_step_8_leaves_the_species_result_and_every_replicate_and_removes_its_work_files(self):
        _, _, ecosim = self.run_steps()
        stored = read_store(self.out / STORE)
        self.assertEqual([(row["file"], row["level"], row["ecotype_count"]) for row in stored],
                         [("sim_species_g1_t1", "1", 2), ("sim_species_g1_t2", "1", 2),
                          ("full_core_genome_t1", "all", 2), ("full_core_genome_t2", "all", 2)])
        chosen = [row for row in stored if row["chosen"]]
        self.assertEqual([(row["level"], row["ecotypes"]) for row in chosen], [("all", [["a"], ["b", "c"]])])
        # The one result file is that replicate's, under the full core genome's name and with its intervals.
        self.assertEqual([path.name for path in self.out.glob("*.xml")], [FULL_CORE_XML])
        result = parse_ecosim_xml(self.out / FULL_CORE_XML)
        self.assertEqual([ecotype["members"] for ecotype in result["ecotypes"]], [["a"], ["b", "c"]])
        self.assertEqual(result["npop_ci"], ("1", "9"))
        self.assertEqual(ecosim.runs[-1], ("intervals", f"{chosen[0]['file']}_results.xml", 10))
        self.assertIn(f"The species' demarcation: {chosen[0]['file']}, picked at random (seed 42)", self.log)
        self.assertIn(f"Saved with its confidence intervals as {FULL_CORE_XML}.", self.log)
        # EcoSim's work files, ecosim_runs/, are not left for a later start at step 8 to take as an interrupted run's.
        self.assertEqual([path.name for path in self.inputs.iterdir()], [NAMES_FASTA])

    def test_default_step_8_removes_its_inputs_and_the_rooted_tree_unless_they_are_kept(self):
        self.run_steps()  # run_steps asks for both to be kept
        self.assertEqual([path.name for path in (self.inputs / NAMES_FASTA, self.rooted) if not path.exists()], [])
        self.run_steps(start_step=8, keep=set())
        self.assertEqual([path.name for path in (self.inputs, self.rooted) if path.exists()], [])
        self.assertEqual([name for name in (FULL_CORE_XML, STORE) if not (self.out / name).exists()], [])

    def test_without_the_full_core_genome_the_species_result_keeps_the_chosen_replicates_name(self):
        self.run_steps(full_core=False)
        stored = read_store(self.out / STORE)
        self.assertEqual([row["file"] for row in stored], ["sim_species_g1_t1", "sim_species_g1_t2"])
        chosen = [row["file"] for row in stored if row["chosen"]]
        self.assertEqual(len(chosen), 1)
        # Its own name, and no full_core_genome_results.xml: the result is not the whole core genome's.
        self.assertEqual([path.name for path in self.out.glob("*.xml")], [f"{chosen[0]}_results.xml"])
        self.assertEqual(parse_ecosim_xml(self.out / f"{chosen[0]}_results.xml")["npop_ci"], ("1", "9"))
        self.assertIn(f"Saved with its confidence intervals as {chosen[0]}_results.xml.", self.log)

    def test_rarefaction_fit_once_fits_one_whole_core_replicate_and_reruns_only_the_demarcation(self):
        _, _, ecosim = self.run_steps(rarefaction_fit="once")
        self.assertEqual(ecosim.runs[0], ("fit", "full_core_genome_t1_project.xml", 10))
        self.assertEqual([step for step, _, _ in ecosim.runs[1:]], ["demarcation"] * 3 + ["intervals"])
        self.assertEqual({row["fit"] for row in read_store(self.out / STORE)}, {"once"})

    def test_default_step_8_goes_on_without_the_replicates_that_gave_no_result(self):
        # With a tree per replicate a run that fails stops step 8. On the shared tree a replicate is one of
        # many counts, and only the largest gene number, which the species' result is from, has to give one.
        _, _, ecosim = self.run_steps(ecotypes=only_the_whole_core_genome)
        self.assertEqual([name for _, name, length in ecosim.runs if length != 10],
                         [f"sim_species_g1_t{trial}_project.xml" for trial in (1, 2) for _ in range(3)])
        self.assertIn("Warning: 2 of 4 replicates gave no result in 3 tries each.", self.log)
        self.assertEqual([(row["file"], row["ecotype_count"]) for row in read_store(self.out / STORE)],
                         [("sim_species_g1_t1", None), ("sim_species_g1_t2", None),
                          ("full_core_genome_t1", 2), ("full_core_genome_t2", 2)])
        self.assertTrue((self.out / FULL_CORE_XML).exists())

    def test_default_step_8_without_a_result_for_the_largest_gene_number_keeps_its_inputs_for_a_rerun(self):
        with self.assertRaises(SystemExit) as stopped:
            self.run_steps(ecotypes=not_the_whole_core_genome, keep=set())
        self.assertEqual(stopped.exception.code, 1)
        self.assertIn("Error: EcoSim gave no result for the largest gene number, which the species' demarcation is "
                      "chosen from (the lines above say why). The inputs and the replicates that did finish are "
                      "kept: --start-step 8 goes on from them, and runs every replicate again if EcoSim or its "
                      "helper programs were changed in between.\n", self.log)
        self.assertNotIn("keeping inputs for a rerun", self.log)
        # Nothing in the results folder passes for a result, and the inputs stay although none is asked for.
        self.assertEqual([path.name for path in (*self.out.glob("*.xml"), self.out / STORE) if path.exists()], [])
        self.assertEqual([path.name for path in (self.inputs / NAMES_FASTA, self.rooted) if not path.exists()], [])
        # The rerun goes on from the replicates that did give a result, and then removes what was kept for it.
        _, _, ecosim = self.run_steps(start_step=8, keep=set())
        self.assertIn("Going on from an interrupted run: 2 replicate(s) are already done.", self.log)
        self.assertEqual([run for run in ecosim.runs if run[0] == "fit"],
                         [("fit", f"full_core_genome_t{trial}_project.xml", 10) for trial in (1, 2)])
        self.assertEqual([row["ecotype_count"] for row in read_store(self.out / STORE)], [2, 2, 2, 2])
        self.assertTrue((self.out / FULL_CORE_XML).exists())
        self.assertEqual([path.name for path in (self.inputs, self.rooted) if path.exists()], [])

    def test_a_rerun_at_step_8_runs_every_replicate_again_once_the_tree_has_been_built_again(self):
        # An interrupted step 8 keeps the replicates it finished for its rerun. Once steps 5-6 have built
        # another tree in between, those are the old tree's: the stock runner does not reuse a result that is
        # older than its tree, and here they would be counted beside the new tree's replicates.
        with self.assertRaises(SystemExit):
            self.run_steps(ecotypes=not_the_whole_core_genome)

        def another_tree(final_folder, tree_folder, **_):
            self.unrooted.write_text("(outgroup:1,(c:0.1,(b:0.1,a:0.1):0.1):0.1);\n")  # c branches off first, not a

        self.patches[1] = mock.patch.object(pipeline, "make_trees_batch", side_effect=another_tree)
        make_trees, _, _ = self.run_steps(start_step=5, stop_step=6)
        make_trees.assert_called_once()
        os.utime(self.rooted, (time.time() + 60,) * 2)  # later than the kept replicates on any file system
        _, batch, ecosim = self.run_steps(start_step=8)
        # The run says why it does not go on from the two replicates that were done.
        self.assertIn("An interrupted run left replicates here that were made from another tree, other gene subsets "
                      "or another EcoSim than this run's, or with the other --rarefaction-fit. None of them is used: "
                      "every replicate is run.\n", self.log)
        self.assertNotIn("Going on from an interrupted run", self.log)
        self.assertEqual([row["ecotypes"] for row in read_store(self.out / STORE)], [[["c"], ["a", "b"]]] * 4)
        self.assert_ran_on_the_full_tree(batch, ecosim)

    def test_shared_tree_step_7_removes_per_draw_trees_from_an_earlier_run(self):
        self.run_steps(shared_tree=False)
        self.assertTrue(any(self.draw_trees.glob("*.nwk")))
        # Step 7 by itself: a start at step 8 with neither tree option would go by these trees, for which
        # this step 7 has written no FASTAs.
        self.run_steps(stop_step=7, shared_tree=True)
        self.assertFalse(self.draw_trees.exists())
        _, batch, ecosim = self.run_steps(start_step=8)
        self.assert_ran_on_the_full_tree(batch, ecosim)

    def test_step_8_removes_niche_tables_of_an_earlier_run(self):
        # Only --niche rewrites them, so a rerun without it would leave tests of ecotypes that no longer exist.
        tables = ("ecotype_niche_association.csv", "ecotype_x_host.csv", "ecotype_x_niche.csv",
                  "ecotype_x_country.csv", "method_niche_association.csv", "method_niche_crosstab.csv")
        self.out.mkdir()
        for name in (*tables, "genome_metadata.csv"):
            (self.out / name).write_text("old")
        self.run_steps()
        self.assertEqual([name for name in tables if (self.out / name).exists()], [])
        # The labels are per genome, whatever its ecotype, and the interactive tree shows them.
        self.assertTrue((self.out / "genome_metadata.csv").exists())

    def test_step_8_med_without_its_alignment_leaves_no_earlier_membership(self):
        self.run_steps()
        membership = self.base / "med_output_core_gene_alignment" / "ecotype_membership.csv"
        membership.parent.mkdir()
        membership.write_text("old")

        def and_the_alignment_goes(length, names):
            # While EcoSim runs the replicates: a start at step 8 that finds it gone is refused (see below).
            shutil.rmtree(self.base / "pipeline_temp_core_gene_alignment", ignore_errors=True)
            return two_ecotypes(length, names)

        self.run_steps(start_step=8, med=True, ecotypes=and_the_alignment_goes)
        self.assertFalse(membership.exists())  # the niche tests would read it as this run's
        self.assertIn("Warning: MED failed", self.log)
        self.assertIn("is gone; start at step 4 or earlier with --med", self.log)
        self.assertTrue((self.out / FULL_CORE_XML).exists())  # EcoSim's result is saved by then: MED only warns

    def files(self):
        """Every file in the species folder with what it holds."""
        return {str(path.relative_to(self.base)): path.read_bytes() for path in self.base.rglob("*") if path.is_file()}

    def assert_step_8_is_refused_for_the_sorted_alignment(self, reads, **settings):
        """Asserts that a start at step 8 with these settings stops with exit status 1 because the sorted
        alignment is missing, which `reads` names the reader of, before it has run EcoSim or changed a file."""
        before = self.files()
        with self.assertRaises(SystemExit) as stopped:
            self.run_steps(start_step=8, **settings)
        self.assertEqual(stopped.exception.code, 1)
        self.assertIn(f"Error: cannot start at step 8: the sorted alignment {self.sorted_fasta} is missing (a run "
                      f"that finishes deletes pipeline_temp_core_gene_alignment/), and {reads} it. Start at step 4, "
                      "or leave the option out to run step 8 without it.\n", self.log)
        self.assertNotIn("--- 8. Running EcoSim ---", self.log)
        self.assertEqual(self.files(), before)

    def test_step_8_with_med_is_refused_at_the_start_when_the_sorted_alignment_is_gone(self):
        # A finished run deletes pipeline_temp_*/, and with it the sorted FASTA that MED reads. Found out in
        # step 8, that came after the results of the run before were removed and every replicate had run again.
        self.run_steps()
        shutil.rmtree(self.base / "pipeline_temp_core_gene_alignment")
        self.assert_step_8_is_refused_for_the_sorted_alignment("--med reads", med=True)
        self.assert_step_8_is_refused_for_the_sorted_alignment("--fastbaps reads", fastbaps=True)

    def test_with_a_tree_per_replicate_med_is_refused_for_it_too_and_fastbaps_is_not(self):
        # MED itself reads the alignment whatever tree the replicates are run on. fastbaps reads it in step 8
        # only for its rarefaction, which is not run with a tree per replicate.
        self.run_steps(shared_tree=False)
        shutil.rmtree(self.base / "pipeline_temp_core_gene_alignment")
        for tree in ({"shared_tree": False}, {}):  # asked for, or found by a start that names neither kind
            with self.subTest(**tree):
                self.assert_step_8_is_refused_for_the_sorted_alignment("--med reads", med=True, **tree)
                _, batch, ecosim = self.run_steps(start_step=8, fastbaps=True, **tree)
                batch.assert_called_once()
                self.assertEqual(ecosim.prepared, [])
                self.assertNotIn("cannot start at step 8", self.log)

    def test_with_a_tree_per_replicate_neither_is_refused_for_the_gene_coordinates(self):
        # Only the rarefaction of the two cuts the gene subsets out of the alignment by the gene coordinates,
        # and with a tree per replicate it is not run. MED itself reads the sorted alignment, which is there.
        self.run_steps(shared_tree=False)
        self.alignment.with_name("core_alignment_header.embl").unlink()
        for tree in ({"shared_tree": False}, {}):  # asked for, or found by a start that names neither kind
            with self.subTest(**tree):
                _, batch, ecosim = self.run_steps(start_step=8, med=True, fastbaps=True, **tree)
                batch.assert_called_once()
                self.assertEqual(ecosim.prepared, [])
                self.assertNotIn("cannot start at step 8", self.log)
                for method in ("MED", "fastbaps"):  # step 8 got as far as to say what it does not run
                    self.assertEqual(self.log.count(self.NOT_RAREFIED.format(method)), 1, self.log)
        # On the one tree the two are counted on the gene subsets: there the same start, in the same folder, is
        # refused for the gene coordinates before it runs EcoSim or changes a file.
        before = self.files()
        with self.assertRaises(SystemExit) as stopped:
            self.run_steps(start_step=8, med=True, fastbaps=True, shared_tree=True)
        self.assertEqual(stopped.exception.code, 1)
        self.assertIn(f"Error: cannot start at step 8: the gene coordinates (core_alignment_header.embl beside "
                      f"{self.alignment}) are missing", self.log)
        self.assertNotIn("--- 8. Running EcoSim ---", self.log)
        self.assertEqual(self.files(), before)

    NOT_RAREFIED = ("With a tree per replicate the rarefaction is EcoSim's alone: {} is not counted on the gene "
                    "subsets. For that, run the rarefaction with --shared-tree, on the full core-genome tree "
                    "(every replicate is then run again there).\n")

    def test_with_a_tree_per_replicate_step_8_says_that_med_and_fastbaps_are_not_counted_on_the_gene_subsets(self):
        # Neither is run on the gene subsets there, and before the step said nothing of it.
        self.run_steps(shared_tree=False, stop_step=7)
        for tree in ({"shared_tree": False}, {}):  # asked for, or found by a start that names neither kind
            with self.subTest(**tree), mock.patch.object(pipeline, "med_rarefaction_counts") as med, \
                    mock.patch.object(pipeline, "fastbaps_rarefaction") as fastbaps:
                self.run_steps(start_step=8, med=True, fastbaps=True, **tree)
                med.assert_not_called()
                fastbaps.assert_not_called()
                for method in ("MED", "fastbaps"):
                    self.assertEqual(self.log.count(self.NOT_RAREFIED.format(method)), 1, self.log)
                # MED's line comes once MED itself is over (three genomes are too few for it: it has warned).
                self.assertLess(self.log.index("--- Minimum Entropy Decomposition on the core alignment ---"),
                                self.log.index(self.NOT_RAREFIED.format("MED")))

    def test_a_method_that_was_not_asked_for_is_not_named_and_on_the_one_tree_neither_is(self):
        self.run_steps(shared_tree=False, stop_step=7)
        self.run_steps(start_step=8, med=True)
        self.assertIn(self.NOT_RAREFIED.format("MED"), self.log)
        self.assertNotIn("fastbaps is not counted", self.log)
        self.run_steps(start_step=8, fastbaps=True)
        self.assertIn(self.NOT_RAREFIED.format("fastbaps"), self.log)
        self.assertNotIn("MED is not counted", self.log)
        self.run_steps(start_step=8)
        self.assertNotIn("is not counted on the gene subsets", self.log)
        with mock.patch.object(pipeline, "fastbaps_rarefaction", side_effect=lambda fasta, columns, *_: [1] * len(columns)):
            self.run_steps(med=True, fastbaps=True)  # steps 7 and 8 on the one tree
        self.assertIn("fastbaps on the same gene subsets:\n", self.log)
        self.assertNotIn("is not counted on the gene subsets", self.log)

    def test_step_8_removes_plots_from_an_earlier_run(self):
        # Figures are named after the XML they draw; without the full core genome this run draws none of these.
        plots = self.out / "ecotype_plots"
        plots.mkdir(parents=True)
        old = [plots / "full_core_genome_results.png", plots / "full_core_genome_results_interactive.html"]
        for figure in old:
            figure.write_text("old")
        self.run_steps(full_core=False)
        self.assertEqual([figure.name for figure in old if figure.exists()], [])

    def test_a_replot_keeps_the_plots_it_cannot_redraw(self):
        # After --discard ecosim_xml there is no XML to draw from, so step 10 must not clear the folder. The
        # summary, which is always kept, says that the run had finished.
        figure = self.out / "ecotype_plots" / "full_core_genome_results.png"
        figure.parent.mkdir(parents=True)
        figure.write_text("old")
        (self.out / "ecotype_summary.csv").write_text("file,ecotype_count\nfull_core_genome_results.xml,3\n")
        with contextlib.redirect_stdout(io.StringIO()):
            run_tree_pipeline(str(self.alignment), 10, "outgroup", str(self.base), threads=1)
        self.assertTrue(figure.exists())

    def test_shared_tree_resume_at_step_8_reruns_results_made_on_per_draw_trees(self):
        self.run_steps(shared_tree=False)
        self.out.mkdir(exist_ok=True)
        stale = self.out / "sim_species_g1_t1_results.xml"
        stale.write_text("<xml/>")
        _, batch, ecosim = self.run_steps(start_step=8, shared_tree=True)
        self.assertFalse(stale.exists())
        self.assertFalse(self.draw_trees.exists())
        # Step 7 left a FASTA per draw for the trees and no list of the genomes. Step 8 reads their names off
        # one of the FASTAs and runs each draw at the length that the table of the draws states for it.
        self.assertEqual((self.inputs / NAMES_FASTA).read_text(), NAMES)
        self.assertIn("The rarefaction inputs in this folder are a FASTA per replicate.", self.log)
        self.assert_ran_on_the_full_tree(batch, ecosim)

    def test_per_replicate_trees_resume_at_step_8_without_per_draw_trees_refuses(self):
        # Falling back to the full tree for every draw would make the rarefaction vacuous.
        self.run_steps()
        with self.assertRaises(SystemExit) as stopped:
            self.run_steps(start_step=8, shared_tree=False)
        self.assertEqual(stopped.exception.code, 1)
        self.assertIn("no per-draw rarefaction trees found", self.log)
        # A start that is refused has replaced nothing, so the results of the run on the shared tree stay.
        self.assertEqual([name for name in (FULL_CORE_XML, STORE) if not (self.out / name).exists()], [])

    def test_default_resume_at_step_8_without_per_draw_trees_uses_the_full_tree(self):
        self.run_steps()
        _, batch, ecosim = self.run_steps(start_step=8)
        # Every replicate again: a step 8 that got through leaves no work files for the next to go on from.
        self.assert_ran_on_the_full_tree(batch, ecosim)
        self.assertNotIn("Going on from an interrupted run", self.log)

    def test_default_resume_at_step_8_in_a_folder_with_a_fasta_per_draw_runs_them_on_the_full_tree(self):
        # The folder of a run from before a draw was its length alone: step 7 wrote a FASTA per draw, and on
        # the shared tree, the default then too, no tree for any of them.
        self.run_steps(stop_step=7, shared_tree=False)
        shutil.rmtree(self.draw_trees)
        stale = self.out / "sim_species_g1_t1_results.xml"  # of the EcoSim runs that such a step 8 saved
        stale.write_text("<xml/>")
        _, batch, ecosim = self.run_steps(start_step=8)
        self.assertEqual((self.inputs / NAMES_FASTA).read_text(), NAMES)
        self.assert_ran_on_the_full_tree(batch, ecosim)
        self.assertEqual([path.name for path in self.out.glob("*.xml")], [FULL_CORE_XML])

    def test_default_resume_at_step_8_keeps_an_earlier_per_draw_run(self):
        # A run from when per-draw trees were the default must not lose its finished results.
        self.run_steps(shared_tree=False)
        self.out.mkdir(exist_ok=True)
        done = self.out / "sim_species_g1_t1_results.xml"
        done.write_text("<xml/>")
        _, batch, ecosim = self.run_steps(start_step=8)
        self.assertEqual(batch.call_args.kwargs["tree_dir"], str(self.draw_trees))
        self.assertTrue(done.exists())
        self.assertIn("Per-draw trees from an earlier run found; using them", self.log)
        self.assertEqual(ecosim.prepared, [])  # not on the one tree, where step 8 begins by removing every result

    # What step 9 makes of the result files, and what the analyses after step 10 make of the ecotypes.
    OF_THE_RESULTS = ("ecotype_summary.csv", "ecotype_membership.csv", "ecotype_tree_support.csv")
    OF_THE_ECOTYPES = ("rarefaction_comparison.csv", "rarefaction_by_gene_count.csv", "ecotype_support.csv",
                       "ecotype_niche_association.csv", "ecotype_x_host.csv", "method_niche_crosstab.csv",
                       "ecotype_ani.csv", "gene_ecotype_association.csv", "ecotype_unique_genes.csv")

    def test_step_8_with_a_tree_per_replicate_keeps_the_results_and_their_summary_and_removes_the_other_tables(self):
        # It repeats only the runs that have no result file, so the files of the others stay this run's own,
        # and with them the three tables step 9 made of them. The tables that are made of the ecotypes go, as
        # on the one tree: those of the comparison, of --niche and of the analyses after step 10, and the plots.
        self.run_steps(shared_tree=False)
        done = [self.out / "sim_species_g1_t1_results.xml", *(self.out / name for name in self.OF_THE_RESULTS)]
        stale = [self.out / name for name in (*self.OF_THE_ECOTYPES, COUNTS_TABLE, STORE)]
        stale.append(self.out / "ecotype_plots" / "full_core_genome_results.png")
        stays = [self.out / "genome_metadata.csv", self.base / "fastani.tsv"]
        (self.out / "ecotype_plots").mkdir(parents=True)
        for path in done + stale + stays:
            path.write_text("<xml/>")
        for tree in ({"shared_tree": False}, {}):  # asked for, or found by a start that names neither kind
            with self.subTest(**tree):
                _, batch, _ = self.run_steps(start_step=8, **tree)
                batch.assert_called_once()
                self.assertEqual([path.name for path in done + stays if not path.exists()], [])
                self.assertEqual([path.name for path in stale if path.exists()], [])

    def test_step_7_removes_what_was_made_of_the_results_of_an_earlier_run_too(self):
        # The summary, the tables and the plots of the draws before: with the summary left, a start at step 9
        # would take the folder for that of a run that has finished.
        for shared_tree in (None, False):  # the default, and a tree per replicate
            with self.subTest(shared_tree=shared_tree):
                made = [self.out / name for name in (*self.OF_THE_RESULTS, *self.OF_THE_ECOTYPES)]
                made.append(self.out / "ecotype_plots" / "full_core_genome_results.png")
                stays = [self.out / "genome_metadata.csv", self.base / "fastani.tsv"]
                (self.out / "ecotype_plots").mkdir(parents=True, exist_ok=True)
                for path in made + stays:
                    path.write_text("old")
                self.run_steps(stop_step=7, shared_tree=shared_tree)
                self.assertEqual([path.name for path in made if path.exists()], [])
                self.assertEqual([path.name for path in stays if not path.exists()], [])

    def test_step_7_removes_results_of_draws_from_an_earlier_run(self):
        # A run with other gene counts: step 9 would tabulate its results beside the new ones, and take the
        # ecotype numbers of its replicates from their store and their table.
        stale = [self.out / name for name in ("sim_species_g9_t1_results.xml", STORE, COUNTS_TABLE)]
        for shared_tree in (None, False):  # the default, and a tree per replicate
            with self.subTest(shared_tree=shared_tree):
                self.out.mkdir(exist_ok=True)
                for path in stale:
                    path.write_text("<xml/>")
                # Step 7 by itself: on the shared tree step 8 clears the folder of results as well.
                self.run_steps(stop_step=7, shared_tree=shared_tree)
                self.assertEqual([path.name for path in stale if path.exists()], [])

    def test_per_replicate_trees_drops_cached_trees_built_on_other_genomes(self):
        self.run_steps(shared_tree=False)
        unrooted = self.base / "pipeline_temp_core_gene_alignment" / "rarefaction_trees_unrooted"
        stale = [unrooted / "sim_species_g1_t1_tree.nwk", self.draw_trees / "sim_species_g1_t2_tree.nwk"]
        for tree in stale:
            tree.write_text(TREE.replace("c:", "x:"))
        left = []
        # make_trees_batch reuses any tree already in its folder, so a stale one must be gone by then.
        self.patches[1] = mock.patch.object(pipeline, "make_trees_batch",
                                            side_effect=lambda **_: left.extend(t.exists() for t in stale))
        self.run_steps(shared_tree=False)
        self.assertEqual(left, [False, False])


class BracketedFolderTest(RarefactionTreeModeTest):
    """The same steps in the folder of a species NCBI names with brackets, such as
    "[Clostridium] scindens": glob reads an unescaped "[...]" in a path as a set of characters."""
    folder = "[Clostridium]_scindens"


if __name__ == "__main__":
    unittest.main()
