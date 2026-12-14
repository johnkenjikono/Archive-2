"""Run from the repo root: python -m unittest steps.test_oversample"""
import contextlib
import csv
import io
import os
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from Bio import Phylo

import pipeline
from pipeline import oversampled_size, run_tree_pipeline
from steps.dedup_clones import trim_representatives
from steps.test_rarefaction_counts import fake_ecosim, two_ecotypes

CLONE_MAP_HEADER = ["representative", "member", "group_size", "differences", "divergence"]


def write_fasta(path, ids):
    Path(path).write_text("".join(f">{i}\nACGT\n" for i in ids))


def fasta_ids(path):
    return [line[1:] for line in Path(path).read_text().splitlines() if line.startswith(">")]


def write_clone_map(path, groups):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(CLONE_MAP_HEADER)
        for rep, members in groups.items():
            for member in members:
                writer.writerow([rep, member, len(members), 0, "0.00e+00"])


def clone_map_members(path):
    with open(path, newline="") as handle:
        return {row["member"]: row["representative"] for row in csv.DictReader(handle)}


class OversampledSizeTest(unittest.TestCase):
    def test_sizes(self):
        for sample_size, percent, want in [(200, 15, 230), (10, 15, 12), (200, 0, 200), (1, 15, 2)]:
            self.assertEqual(oversampled_size(sample_size, percent), want)


class TrimRepresentativesTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.fasta = Path(tmp.name) / "sorted.fasta"
        self.clone_map = Path(tmp.name) / "clone_groups.csv"

    def test_keeps_root_plus_sample_size_in_input_order(self):
        ids = ["outgroup", "a", "b", "c", "d", "e"]
        write_fasta(self.fasta, ids)
        write_clone_map(self.clone_map, {i: [i] for i in ids})

        trim_representatives(self.fasta, self.clone_map, 3, "outgroup")

        kept = fasta_ids(self.fasta)
        self.assertEqual(len(kept), 4)
        self.assertEqual(kept[0], "outgroup")
        self.assertEqual(kept, [i for i in ids if i in kept])

    def test_dropping_a_representative_drops_its_clones_from_the_map(self):
        groups = {"outgroup": ["outgroup"], "a": ["a", "a2", "a3"], "b": ["b", "b2"], "c": ["c"]}
        write_fasta(self.fasta, list(groups))
        write_clone_map(self.clone_map, groups)

        trim_representatives(self.fasta, self.clone_map, 2, "outgroup")

        members = clone_map_members(self.clone_map)
        kept = set(fasta_ids(self.fasta))
        self.assertEqual(set(members.values()), kept)
        want = {m for rep in kept for m in groups[rep]}
        self.assertEqual(set(members), want)

    def test_nothing_changes_at_or_under_the_limit(self):
        ids = ["outgroup", "a", "b"]
        write_fasta(self.fasta, ids)
        write_clone_map(self.clone_map, {i: [i] for i in ids})

        trim_representatives(self.fasta, self.clone_map, 2, "outgroup")

        self.assertEqual(fasta_ids(self.fasta), ids)
        self.assertEqual(len(clone_map_members(self.clone_map)), 3)

    def test_same_seed_same_genomes_and_seeds_differ(self):
        ids = ["outgroup"] + [f"g{i}" for i in range(30)]

        def kept(seed):
            write_fasta(self.fasta, ids)
            write_clone_map(self.clone_map, {i: [i] for i in ids})
            trim_representatives(self.fasta, self.clone_map, 10, "outgroup", seed=seed)
            return fasta_ids(self.fasta)

        self.assertEqual(kept(1), kept(1))
        self.assertNotEqual(kept(1), kept(2))

    def test_first_record_is_root_without_an_outgroup_id(self):
        ids = ["first", "a", "b", "c"]
        write_fasta(self.fasta, ids)
        write_clone_map(self.clone_map, {i: [i] for i in ids})

        trim_representatives(self.fasta, self.clone_map, 1, None)

        kept = fasta_ids(self.fasta)
        self.assertEqual(len(kept), 2)
        self.assertEqual(kept[0], "first")


class Step4Test(unittest.TestCase):
    """Real steps 4 and 4b: 5 genomes, 2 of them clones, so 4 distinct sequences remain."""

    def run_step_4(self, sample_size, dedup=True):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        base = Path(tmp.name)
        alignment = base / "core_gene_alignment.aln"
        alignment.write_text(">outgroup\nAAAAAAAA\n>a\nCCCCCCCC\n>a2\nCCCCCCCC\n>b\nGGGGGGGG\n>c\nTTTTTTTT\n")
        (base / "core_alignment_header.embl").write_text("")
        run_tree_pipeline(str(alignment), 4, "outgroup", str(base), threads=1, dedup=dedup, stop_step=4,
                          sample_size=sample_size)
        folder = base / "pipeline_temp_core_gene_alignment" / "tree_rdy_fastas"
        return fasta_ids(folder / "core_gene_alignment_sorted.fasta"), base

    def test_trims_after_collapsing_clones(self):
        kept, base = self.run_step_4(sample_size=2)
        self.assertEqual(len(kept), 3)
        self.assertEqual(kept[0], "outgroup")
        clone_map = base / "ecosim_output_core_gene_alignment" / "clone_groups.csv"
        self.assertEqual(set(clone_map_members(clone_map).values()), set(kept))

    def test_clones_do_not_count_towards_the_sample(self):
        kept, _ = self.run_step_4(sample_size=3)
        self.assertEqual(sorted(kept), ["a", "b", "c", "outgroup"])

    def test_no_sample_size_keeps_every_representative(self):
        kept, _ = self.run_step_4(sample_size=None)
        self.assertEqual(sorted(kept), ["a", "b", "c", "outgroup"])


class RowOrderTest(unittest.TestCase):
    """Panaroo writes the alignment rows in a different order on each run (it iterates a Python set)."""

    # g6 is a clone of g2 and g7 of g1: whichever row comes first becomes the group's representative.
    SEQS = {"outgroup": "AAAAAAAA", "g1": "CCCCCCCC", "g2": "GGGGGGGG", "g3": "TTTTTTTT", "g4": "ACACACAC",
            "g5": "CACACACA", "g6": "GGGGGGGG", "g7": "CCCCCCCC"}

    def run_step_4(self, row_order):
        """Real steps 4, 4b and 4c (5 representatives trimmed to 3); returns the sorted FASTA and the clone map."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        base = Path(tmp.name)
        alignment = base / "core_gene_alignment.aln"
        alignment.write_text("".join(f">{name}\n{self.SEQS[name]}\n" for name in row_order))
        (base / "core_alignment_header.embl").write_text("")
        run_tree_pipeline(str(alignment), 4, "outgroup", str(base), threads=1, stop_step=4, sample_size=3)
        sorted_fasta = base / "pipeline_temp_core_gene_alignment" / "tree_rdy_fastas" / "core_gene_alignment_sorted.fasta"
        clone_map = base / "ecosim_output_core_gene_alignment" / "clone_groups.csv"
        return sorted_fasta.read_text(), clone_map.read_text()

    def test_same_genomes_in_another_row_order_give_the_same_sample(self):
        names = sorted(self.SEQS)
        self.assertEqual(self.run_step_4(names), self.run_step_4(names[::-1]))


def first_rows_tree(final_folder, tree_folder, max_sequences_per_run=300, **_):
    """Stands in for make_trees_batch, VeryFastTree left out: a star tree per FASTA on its first
    max_sequences_per_run rows, which is all the real one builds on."""
    Path(tree_folder).mkdir(parents=True, exist_ok=True)
    for fasta in Path(final_folder).glob("*.fasta"):
        tree = "(" + ",".join(f"{name}:1" for name in fasta_ids(fasta)[:max_sequences_per_run]) + ");\n"
        (Path(tree_folder) / f"{fasta.stem}_tree.nwk").write_text(tree)


def tree_leaves(path):
    return sorted(leaf.name for leaf in Phylo.read(path, "newick").get_terminals())


class TreeLimitTest(unittest.TestCase):
    """The tree builder takes the first TREE_SEQ_CAP rows of the sorted FASTA and no more, while steps 7-9
    went on with every row. The genomes past the limit stayed in what step 7 wrote for EcoSim and in the
    clone map and got no ecotype, and since step 4 puts the rows in name order they were the highest
    accessions."""

    # Eight distinct genomes and a clone of the first, against a limit of 5 sequences (the root and 4 others).
    SEQS = {"outgroup": "AAAAAAAAAA", **{f"GCA_00000000{i}.1": f"{i:04b}".replace("0", "CA").replace("1", "GT") + "TT"
                                         for i in range(1, 9)}}
    SEQS["GCA_000000009.1"] = SEQS["GCA_000000001.1"]
    HEADER = ("FT   feature         1..4\nFT                   /label=geneA.aln\n"
              "FT   feature         5..10\nFT                   /label=geneB.aln\n")

    def run_steps(self, stop_step=8, start_step=4, base=None, **settings):
        """Real steps start_step to stop_step with the tree limit at 5, in a new folder or in the folder base
        of an earlier call; returns that folder. In step 8 EcoSim is stood in for, and its inputs are kept
        for the tests to read: self.ecosim notes what the step gave EcoSim on the shared tree, and
        self.stock_runner what it gave the stock runner, which only a run with a tree per replicate calls."""
        if base is None:
            tmp = tempfile.TemporaryDirectory()
            self.addCleanup(tmp.cleanup)
            base = Path(tmp.name)
            (base / "core_gene_alignment.aln").write_text("".join(f">{name}\n{seq}\n" for name, seq in self.SEQS.items()))
            (base / "core_alignment_header.embl").write_text(self.HEADER)
            (base / "ecosim.jar").write_text("")  # step 8 looks for the jar; neither stand-in opens it
        with mock.patch.object(pipeline, "TREE_SEQ_CAP", 5), \
                mock.patch.object(pipeline, "make_trees_batch", side_effect=first_rows_tree), \
                mock.patch.object(pipeline, "ECOSIM_JAR", str(base / "ecosim.jar")), \
                mock.patch.object(pipeline, "run_ecosim_batch", return_value=(2, 0)) as self.stock_runner, \
                fake_ecosim() as self.ecosim, \
                contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            run_tree_pipeline(str(base / "core_gene_alignment.aln"), start_step, "outgroup", str(base), threads=1,
                              stop_step=stop_step, gene_counts=[1], replicates=1,
                              keep={"rarefaction", "rerooted_tree"}, **settings)
        return base

    def genomes_in(self, base):
        """The genomes in the rooted tree, in the genome list that step 8 gave EcoSim with that tree, and in
        the clone map (None without one)."""
        (names, tree), = self.ecosim.prepared  # EcoSim is given the tree once, for every replicate
        self.assertEqual(tree, base / "rerooted_trees" / "core_gene_alignment.nwk")
        clone_map = base / "ecosim_output_core_gene_alignment" / "clone_groups.csv"
        return (tree_leaves(tree), sorted(fasta_ids(names)),
                sorted(set(clone_map_members(clone_map).values())) if clone_map.exists() else None)

    def test_a_run_that_goes_on_to_ecosim_is_cut_to_the_limit_before_the_tree(self):
        tree, given, representatives = self.genomes_in(self.run_steps())
        self.assertEqual(len(tree), 5)
        self.assertIn("outgroup", tree)
        self.assertEqual(given, tree)  # EcoSim was given all nine, four of them without a leaf in the tree
        self.assertEqual(representatives, tree)

    def test_with_a_tree_per_replicate_every_fasta_for_ecosim_holds_the_genomes_of_its_tree(self):
        # In this mode step 7 still writes a FASTA for each replicate and for the full core genome, all from
        # the sorted FASTA that step 4 cut, and step 7b builds a tree on each.
        base = self.run_steps(shared_tree=False)
        given = self.stock_runner.call_args.kwargs
        rooted = tree_leaves(base / "rerooted_trees" / "core_gene_alignment.nwk")
        self.assertEqual(len(rooted), 5)
        fastas = sorted(Path(given["fasta_dir"]).glob("*.fasta"))
        self.assertEqual([fasta.stem for fasta in fastas], ["full_core_genome", "sim_species_g1_t1"])
        for fasta in fastas:
            with self.subTest(fasta=fasta.stem):
                self.assertEqual(sorted(fasta_ids(fasta)), rooted)
                self.assertEqual(tree_leaves(Path(given["tree_dir"]) / f"{fasta.stem}_tree.nwk"), rooted)
        representatives = clone_map_members(base / "ecosim_output_core_gene_alignment" / "clone_groups.csv").values()
        self.assertEqual(sorted(set(representatives)), rooted)
        self.assertEqual(self.ecosim.prepared, [])  # and nothing was run on the one tree

    def test_the_cut_is_the_seeded_pick_and_not_the_first_rows_by_name(self):
        picks = {seed: self.genomes_in(self.run_steps(seed=seed))[0] for seed in range(1, 7)}
        self.assertEqual(self.genomes_in(self.run_steps(seed=1))[0], picks[1])
        self.assertGreater(len({tuple(pick) for pick in picks.values()}), 1)

    def test_a_dropped_representative_takes_its_clones_out_of_the_clone_map(self):
        base = self.run_steps()
        members = clone_map_members(base / "ecosim_output_core_gene_alignment" / "clone_groups.csv")
        tree = tree_leaves(base / "rerooted_trees" / "core_gene_alignment.nwk")
        self.assertEqual(sorted(set(members.values())), tree)
        self.assertEqual("GCA_000000009.1" in members, "GCA_000000001.1" in tree)

    def test_without_dedup_the_run_is_cut_to_the_limit_too(self):
        # --no-dedup leaves no clone map for the pick to rewrite.
        tree, given, representatives = self.genomes_in(self.run_steps(dedup=False))
        self.assertEqual((len(tree), given, representatives), (5, tree, None))

    def test_a_run_that_stops_at_the_tree_keeps_every_genome(self):
        base = self.run_steps(stop_step=6)
        self.assertEqual(tree_leaves(base / "rerooted_trees" / "core_gene_alignment.nwk"),
                         sorted(set(self.SEQS) - {"GCA_000000009.1"}))

    def test_a_resume_that_would_build_the_tree_on_part_of_an_uncut_set_is_refused(self):
        # A run that stops at step 6 or earlier keeps every genome. Resumed at step 5 to go on to EcoSim, the
        # tree builder took the first rows by name and the rest stayed in EcoSim's inputs without a leaf.
        base = self.run_steps(stop_step=4)
        with self.assertRaises(SystemExit) as stopped:
            self.run_steps(base=base, start_step=5)
        self.assertEqual(stopped.exception.code, 1)
        tree, given, representatives = self.genomes_in(self.run_steps(base=base))  # at step 4, as the stop says
        self.assertEqual((len(tree), given, representatives), (5, tree, tree))

    def test_per_draw_trees_on_part_of_an_uncut_set_are_refused_too(self):
        base = self.run_steps(stop_step=6)
        with self.assertRaises(SystemExit) as stopped:
            self.run_steps(base=base, start_step=7, shared_tree=False)
        self.assertEqual(stopped.exception.code, 1)

    def test_a_resume_that_builds_no_tree_goes_on_with_every_genome(self):
        # --stop-step 6, then --start-step 7 on the shared tree: the tree of every genome is already built,
        # and the genome list for EcoSim and the clone map hold the same nine.
        base = self.run_steps(stop_step=6)
        tree, given, representatives = self.genomes_in(self.run_steps(base=base, start_step=7))
        self.assertEqual((len(tree), given, representatives), (9, tree, tree))


class CommandLineTest(unittest.TestCase):
    """pipeline.py as a user runs it: which flags switch the trim and the extra download on."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)

    def pipeline(self, *flags, env=None):
        repo = Path(__file__).resolve().parent.parent
        subprocess.run([sys.executable, str(repo / "pipeline.py"), "--species", "Test species", "--workdir", str(self.work),
                        *flags], check=True, capture_output=True, text=True, env=env)

    def run_from_step_4(self, *flags):
        results = self.work / "Test_species" / "output_roary" / "results"
        results.mkdir(parents=True)
        alignment = results / "core_gene_alignment.aln"
        alignment.write_text(">outgroup\nAAAA\n>a\nCCCC\n>b\nGGGG\n>c\nTTTT\n")
        (results / "core_alignment_header.embl").write_text("")
        self.pipeline("--start-step", "4", "--stop-step", "4", "--no-auto-outgroup", "--outgroup-id", "outgroup",
                      "--sample-size", "1", *flags)
        return fasta_ids(self.work / "Test_species" / "pipeline_temp_core_gene_alignment" / "tree_rdy_fastas"
                         / "core_gene_alignment_sorted.fasta")

    def test_resume_at_step_4_keeps_every_genome(self):
        # Step 1 did not run here, so nothing was oversampled and there is nothing to trim back.
        self.assertEqual(len(self.run_from_step_4()), 4)

    def test_oversample_zero_keeps_every_genome(self):
        self.assertEqual(len(self.run_from_step_4("--oversample", "0")), 4)

    def test_no_dedup_keeps_every_genome(self):
        self.assertEqual(len(self.run_from_step_4("--no-dedup")), 4)

    def test_input_fasta_is_not_trimmed(self):
        own = self.work / "own"
        own.mkdir()
        (own / "core_gene_alignment.aln").write_text(">outgroup\nAAAA\n>a\nCCCC\n>b\nGGGG\n>c\nTTTT\n")
        (own / "core_alignment_header.embl").write_text("")
        kept = self.run_from_step_4("--input-fasta", str(own / "core_gene_alignment.aln"))
        self.assertEqual(len(kept), 4)

    def downloaded_count(self, *flags):
        """Step 1 against a fake `datasets` CLI listing 300 assemblies; returns how many were requested."""
        bin_dir = self.work / "bin"
        bin_dir.mkdir()
        fake = bin_dir / "datasets"
        record = self.work / "requested.txt"
        fake.write_text(f"""#!/bin/sh
if [ "$1" = summary ]; then
  i=0; while [ $i -lt 300 ]; do echo '{{"accession":"GCA_'$i'.1"}}'; i=$((i+1)); done
else
  while [ $# -gt 0 ]; do [ "$1" = --inputfile ] && cp "$2" "{record}"; shift; done
  exit 1
fi
""")
        fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
        env = {**os.environ, "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}"}
        with self.assertRaises(subprocess.CalledProcessError):  # the fake download fails, after recording the list
            self.pipeline("--stop-step", "1", "--sample-size", "200", *flags, env=env)
        return len(record.read_text().split())

    def test_step_1_requests_the_oversampled_count(self):
        self.assertEqual(self.downloaded_count(), 230)

    def test_no_dedup_requests_only_the_sample_size(self):
        self.assertEqual(self.downloaded_count("--no-dedup"), 200)


class PanarooOutputTest(unittest.TestCase):
    """main() with Panaroo, the tree builder and EcoSim faked: what a run saves in pangenome/, and when
    intermediate_bakta/ and output_roary/ go."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.species = self.work / "Test_species"
        (self.work / "ecosim.jar").write_text("")
        # main() refuses a run through step 8 without EcoSim's helper folder, which not every machine has,
        # and on the shared tree without the Java compiler, which not every machine has either.
        (self.work / "ecosim" / "bin").mkdir(parents=True)
        javac = mock.patch.object(pipeline.shutil, "which", return_value="javac")
        javac.start()
        self.addCleanup(javac.stop)

    def main(self, *flags, panaroo=None, ecotypes=two_ecotypes):
        """With panaroo, runs from step 3: {file name: text} that the fake Panaroo leaves in
        output_roary/results. Without it, flags say where to resume. ecotypes: what the stand-in for EcoSim
        answers each of its runs with (steps.test_rarefaction_counts.fake_ecosim). Step 10's figures, which
        take most of a run's time and are not looked at here, are not drawn. What the run printed is kept in
        self.log."""
        def fake_panaroo(gff_files, roary_dir, threads, error_log=None):
            shutil.rmtree(roary_dir / "results", ignore_errors=True)  # as run_panaroo does
            (roary_dir / "results").mkdir(parents=True)
            for name, text in panaroo.items():
                (roary_dir / "results" / name).write_text(text)

        def fake_trees(final_folder, tree_folder, **_):  # stands in for VeryFastTree
            Path(tree_folder).mkdir(parents=True, exist_ok=True)
            for fasta in Path(final_folder).glob("*.fasta"):
                tree = "(" + ",".join(f"{name}:1" for name in fasta_ids(fasta)) + ");\n"
                (Path(tree_folder) / f"{fasta.stem}_tree.nwk").write_text(tree)

        if panaroo is not None:
            gff = self.species / "intermediate_bakta" / "g1" / "g1.gff3"  # what steps 1-2 of this run left
            gff.parent.mkdir(parents=True, exist_ok=True)
            gff.write_text("")
            flags = ("--start-step", "3", *flags)
        argv = ["pipeline.py", "--species", "Test species", "--workdir", str(self.work), "--no-auto-outgroup",
                "--outgroup-id", "outgroup", "--gene-counts", "1", "--replicates", "1", *flags]
        log = io.StringIO()
        try:
            with mock.patch.object(sys, "argv", argv), \
                    mock.patch.object(pipeline, "run_panaroo", side_effect=fake_panaroo), \
                    mock.patch.object(pipeline, "collect_provenance", return_value={}), \
                    mock.patch.object(pipeline, "make_trees_batch", side_effect=fake_trees), \
                    mock.patch.object(pipeline, "find_fasttree_executable", return_value="veryfasttree"), \
                    mock.patch.object(pipeline, "double_precision_route", return_value="flag"), \
                    mock.patch.object(pipeline, "ECOSIM_JAR", str(self.work / "ecosim.jar")), \
                    mock.patch.object(pipeline, "ECOSIM_DIR", str(self.work / "ecosim")), \
                    mock.patch.object(pipeline, "run_ecosim_batch", side_effect=AssertionError("not on one tree")), \
                    mock.patch.object(pipeline, "plot_folder", return_value=0), \
                    fake_ecosim(ecotypes) as ecosim, contextlib.redirect_stdout(log):
                pipeline.main()
        finally:
            self.log = log.getvalue()
        # A run that includes step 8 has got to EcoSim, and no other has: it is at the end of that step that
        # the Panaroo folder goes or is left.
        steps = dict(zip(flags, flags[1:]))  # each flag with what follows it
        includes_step_8 = int(steps.get("--start-step", 1)) <= 8 <= int(steps.get("--stop-step", 10))
        self.assertEqual(len(ecosim.prepared), int(includes_step_8), self.log)

    @staticmethod
    def results(tag):
        """Two core genes in the outgroup and three genomes named after tag."""
        seqs = {"outgroup": "TTTTTTTTTT", f"{tag}1": "ACGTACGTAC", f"{tag}2": "AAGTACGTAC", f"{tag}3": "ACCTACGTAC"}
        return {"core_gene_alignment.aln": "".join(f">{name}\n{seq}\n" for name, seq in seqs.items()),
                "core_alignment_header.embl": "FT   feature         1..4\nFT                   /label=geneA.aln\n"
                                              "FT   feature         5..10\nFT                   /label=geneB.aln\n",
                "gene_presence_absence.csv": f"Gene,{','.join(seqs)}\n", "summary_statistics.txt": tag}

    def saved(self):
        return sorted(p.name for p in (self.species / "pangenome").iterdir())

    def test_step_3_removes_the_alignment_an_earlier_run_saved(self):
        self.main("--stop-step", "3", "--keep", "core_alignment", panaroo=self.results("first"))
        self.assertIn("core_gene_alignment.aln", self.saved())
        # Other genomes, and this run does not keep its alignment: a later --start-step 4 falls back
        # to pangenome/, where it would find the first run's beside this run's gene table.
        self.main("--stop-step", "3", panaroo=self.results("second"))
        self.assertEqual(self.saved(), ["gene_presence_absence.csv", "summary_statistics.txt"])
        self.assertIn("second", (self.species / "pangenome" / "gene_presence_absence.csv").read_text())

    def test_step_3_without_an_alignment_removes_the_one_an_earlier_run_saved(self):
        self.main("--stop-step", "3", "--keep", "core_alignment", panaroo=self.results("first"))
        # No core genes this time, so Panaroo writes no alignment and no header.
        self.main("--stop-step", "3", "--keep", "core_alignment", panaroo={"summary_statistics.txt": "second"})
        self.assertEqual(self.saved(), ["summary_statistics.txt"])

    def test_keeping_annotations_is_not_reported_as_a_missing_alignment(self):
        gff = self.species / "intermediate_bakta" / "g1" / "g1.gff3"
        no_alignment = {"summary_statistics.txt": "no core genes"}
        for flags, panaroo, reported, annotations_kept in (
                (("--keep", "annotations"), self.results("first"), False, True),
                (("--keep", "all"), self.results("first"), False, True),
                ((), self.results("first"), False, False),
                ((), no_alignment, True, True)):  # kept so that a rerun needn't redo Bakta
            log = io.StringIO()
            with self.subTest(flags=flags, alignment=panaroo is not no_alignment), contextlib.redirect_stderr(log):
                self.main("--stop-step", "3", *flags, panaroo=panaroo)
                self.assertEqual("No core gene alignment produced" in log.getvalue(), reported)
                self.assertEqual(gff.exists(), annotations_kept)

    def test_a_run_resumed_at_step_8_deletes_the_panaroo_folder(self):
        self.main("--stop-step", "7", panaroo=self.results("first"))
        self.assertTrue((self.species / "output_roary" / "results" / "core_gene_alignment.aln").exists())
        self.main("--start-step", "8")
        self.assertFalse((self.species / "output_roary").exists())
        self.assertEqual(self.saved(), ["gene_presence_absence.csv", "summary_statistics.txt"])

    def test_a_run_that_step_8_stops_leaves_the_panaroo_folder_for_the_rerun_to_delete(self):
        # EcoSim gives no result, so the run has not got through step 8. It may yet have to go back to
        # steps 4-7, which read the alignment, and with the annotations deleted only Bakta could make it again.
        said = io.StringIO()  # a step that stops says why on stderr
        with self.assertRaises(SystemExit) as stopped, contextlib.redirect_stderr(said):
            self.main(panaroo=self.results("first"), ecotypes=lambda length, names: None)
        self.assertEqual(stopped.exception.code, 1)
        self.assertIn("--start-step 8", said.getvalue())
        self.assertTrue((self.species / "output_roary" / "results" / "core_gene_alignment.aln").exists())
        self.main("--start-step", "8")  # the rerun that the stop names
        self.assertFalse((self.species / "output_roary").exists())
        self.assertEqual(self.saved(), ["gene_presence_absence.csv", "summary_statistics.txt"])

    def test_a_resumed_run_saves_the_alignment_it_keeps_before_the_folder_goes(self):
        self.main("--stop-step", "3", panaroo=self.results("first"))
        self.assertNotIn("core_gene_alignment.aln", self.saved())
        self.main("--start-step", "4", "--keep", "core_alignment")
        self.assertFalse((self.species / "output_roary").exists())
        self.assertEqual((self.species / "pangenome" / "core_gene_alignment.aln").read_text(),
                         self.results("first")["core_gene_alignment.aln"])
        self.assertIn("core_alignment_header.embl", self.saved())

    def test_a_resumed_run_leaves_what_an_earlier_run_saved_in_pangenome(self):
        # Saved by step 3 under that run's --keep. This run keeps no alignment and has no Panaroo folder to save from.
        self.main("--keep", "core_alignment", panaroo=self.results("first"))
        saved = self.saved()
        self.assertIn("core_gene_alignment.aln", saved)
        self.main("--start-step", "4")
        self.assertEqual(self.saved(), saved)

    def test_a_resumed_run_saves_nothing_from_a_panaroo_run_that_did_not_finish(self):
        self.main("--keep", "core_alignment", panaroo=self.results("first"))
        # A later Panaroo run died after its gene table and before its alignment, so the resume below
        # falls back to the first run's saved alignment. The table must not be copied beside it.
        partial = self.species / "output_roary" / "results" / "gene_presence_absence.csv"
        partial.parent.mkdir(parents=True)
        partial.write_text(self.results("second")["gene_presence_absence.csv"])
        self.main("--start-step", "4")
        self.assertIn("first1", (self.species / "pangenome" / "gene_presence_absence.csv").read_text())
        self.assertFalse((self.species / "output_roary").exists())

    def test_a_resumed_run_keeps_the_panaroo_folder_when_asked(self):
        self.main("--stop-step", "3", panaroo=self.results("first"))
        self.main("--start-step", "4", "--keep", "panaroo")
        self.assertTrue((self.species / "output_roary" / "results" / "core_gene_alignment.aln").exists())

    def test_a_resume_leaves_the_panaroo_folder_an_earlier_run_was_told_to_keep(self):
        # --keep holds for one invocation, and annotations are deleted by default: without this folder the
        # alignment a resume at step 4 starts from can only be made again by Bakta and Panaroo.
        alignment = self.species / "output_roary" / "results" / "core_gene_alignment.aln"
        self.main("--keep", "panaroo", panaroo=self.results("first"))
        self.main("--start-step", "4", "--no-dedup")
        self.assertTrue(alignment.exists())
        self.main("--start-step", "4", "--clone-threshold", "0")  # stopped at "Could not find core gene alignment file"
        self.assertTrue(alignment.exists())

    def test_a_resume_still_saves_what_it_keeps_from_a_panaroo_folder_that_stays(self):
        self.main("--keep", "panaroo", panaroo=self.results("first"))
        self.assertNotIn("core_gene_alignment.aln", self.saved())
        self.main("--start-step", "4", "--keep", "core_alignment")
        self.assertIn("core_gene_alignment.aln", self.saved())
        self.assertTrue((self.species / "output_roary" / "results" / "core_gene_alignment.aln").exists())

    def test_a_new_panaroo_run_that_does_not_keep_its_folder_has_it_deleted(self):
        # The run that makes the folder decides by its own --keep, whatever an earlier run asked for.
        self.main("--keep", "panaroo", panaroo=self.results("first"))
        self.main(panaroo=self.results("second"))
        self.assertFalse((self.species / "output_roary").exists())

    def test_a_replot_leaves_the_panaroo_folder_as_it_found_it(self):
        # Like the rarefaction files and the rooted tree, it goes in the run that gets through step 8.
        self.main("--keep", "panaroo", panaroo=self.results("first"))
        self.main("--start-step", "10")
        self.assertTrue((self.species / "output_roary" / "results" / "core_gene_alignment.aln").exists())


if __name__ == "__main__":
    unittest.main()
