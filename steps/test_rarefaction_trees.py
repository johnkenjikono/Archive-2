"""Run from the repo root: python -m unittest steps.test_rarefaction_trees"""
import contextlib
import io
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pipeline
from pipeline import run_tree_pipeline
from steps import run_ecosim

SEQS = {"outgroup": "TTTTTTTTTT", "a": "ACGTACGTAC", "b": "AAGTACGTAC", "c": "ACCTACGTAC"}
TREE = "(outgroup:1,(a:0.1,(b:0.1,c:0.1):0.1):0.1);\n"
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
        with mock.patch.object(pipeline, "make_trees_batch", side_effect=sequence_trees) as make_trees:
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
        (temp / "tree_rdy_fastas" / "core_gene_alignment_sorted.fasta").write_text(self.alignment.read_text())
        (temp / "trees_final").mkdir()
        (temp / "trees_final" / "core_gene_alignment_sorted_tree.nwk").write_text(TREE)
        self.rooted = self.base / "rerooted_trees" / "core_gene_alignment.nwk"
        self.rooted.parent.mkdir()
        self.rooted.write_text(TREE)
        self.draw_trees = self.base / "rarefaction_trees_core_gene_alignment"
        self.out = self.base / "ecosim_output_core_gene_alignment"
        jar = self.base / "ecosim.jar"
        jar.write_text("")
        self.patches = [mock.patch.object(pipeline, "ECOSIM_JAR", str(jar)),
                        mock.patch.object(pipeline, "make_trees_batch", side_effect=fake_make_trees),
                        mock.patch.object(pipeline, "reroot_tree_by_first_fasta", side_effect=fake_reroot),
                        mock.patch.object(pipeline, "run_ecosim_batch", return_value=(1, 0))]

    def run_steps(self, start_step=7, **kwargs):
        with self.patches[0], self.patches[1] as make_trees, self.patches[2], self.patches[3] as ecosim:
            run_tree_pipeline(str(self.alignment), start_step, "outgroup", str(self.base), threads=1, stop_step=8,
                              gene_counts=[1], replicates=2, keep={"rarefaction", "rerooted_tree"}, **kwargs)
        return make_trees, ecosim

    def test_per_replicate_trees_builds_one_tree_per_draw(self):
        make_trees, ecosim = self.run_steps(shared_tree=False)
        make_trees.assert_called_once()
        kwargs = ecosim.call_args.kwargs
        self.assertEqual(kwargs["tree_dir"], str(self.draw_trees))
        self.assertIsNone(kwargs["full_tree_path"])  # no tree for a draw to fall back on
        self.assertEqual(sorted(p.name for p in self.draw_trees.glob("*.nwk")),
                         ["full_core_genome_tree.nwk", "sim_species_g1_t1_tree.nwk", "sim_species_g1_t2_tree.nwk"])
        self.assertEqual(len(list((self.base / "rarefaction_fastas_core_gene_alignment").glob("*.fasta"))), 3)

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
                self.assertRaises(SystemExit) as stopped:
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
        make_trees, ecosim = self.run_steps()
        make_trees.assert_not_called()
        kwargs = ecosim.call_args.kwargs
        self.assertIsNone(kwargs["tree_dir"])
        self.assertEqual(kwargs["full_tree_path"], str(self.rooted))
        self.assertFalse(self.draw_trees.exists())
        self.assertEqual(len(list((self.base / "rarefaction_fastas_core_gene_alignment").glob("*.fasta"))), 3)

    def test_shared_tree_step_7_removes_per_draw_trees_from_an_earlier_run(self):
        self.run_steps(shared_tree=False)
        self.run_steps(shared_tree=True)
        self.assertFalse(self.draw_trees.exists())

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
        # A finished run deletes pipeline_temp_*/, and with it the sorted FASTA that MED reads.
        shutil.rmtree(self.base / "pipeline_temp_core_gene_alignment")
        self.run_steps(start_step=8, med=True)
        self.assertFalse(membership.exists())  # the niche tests would read it as this run's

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
        # After --discard ecosim_xml there is no XML to draw from, so step 10 must not clear the folder.
        figure = self.out / "ecotype_plots" / "full_core_genome_results.png"
        figure.parent.mkdir(parents=True)
        figure.write_text("old")
        run_tree_pipeline(str(self.alignment), 10, "outgroup", str(self.base), threads=1)
        self.assertTrue(figure.exists())

    def test_shared_tree_resume_at_step_8_reruns_results_made_on_per_draw_trees(self):
        self.run_steps(shared_tree=False)
        self.out.mkdir(exist_ok=True)
        stale = self.out / "sim_species_g1_t1_results.xml"
        stale.write_text("<xml/>")
        _, ecosim = self.run_steps(start_step=8, shared_tree=True)
        self.assertIsNone(ecosim.call_args.kwargs["tree_dir"])
        self.assertFalse(stale.exists())
        self.assertFalse(self.draw_trees.exists())

    def test_per_replicate_trees_resume_at_step_8_without_per_draw_trees_refuses(self):
        # Falling back to the full tree for every draw would make the rarefaction vacuous.
        self.run_steps()
        with self.assertRaises(SystemExit):
            self.run_steps(start_step=8, shared_tree=False)

    def test_default_resume_at_step_8_without_per_draw_trees_uses_the_full_tree(self):
        self.run_steps()
        _, ecosim = self.run_steps(start_step=8)
        self.assertIsNone(ecosim.call_args.kwargs["tree_dir"])

    def test_default_resume_at_step_8_keeps_an_earlier_per_draw_run(self):
        # A run from when per-draw trees were the default must not lose its finished results.
        self.run_steps(shared_tree=False)
        self.out.mkdir(exist_ok=True)
        done = self.out / "sim_species_g1_t1_results.xml"
        done.write_text("<xml/>")
        _, ecosim = self.run_steps(start_step=8)
        self.assertEqual(ecosim.call_args.kwargs["tree_dir"], str(self.draw_trees))
        self.assertTrue(done.exists())

    def test_step_7_removes_results_of_draws_from_an_earlier_run(self):
        # A run with other gene counts: step 9 would tabulate its results beside the new ones.
        self.out.mkdir()
        stale = self.out / "sim_species_g9_t1_results.xml"
        stale.write_text("<xml/>")
        self.run_steps()
        self.assertFalse(stale.exists())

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
