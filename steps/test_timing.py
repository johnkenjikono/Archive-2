"""Run from the repo root: python -m unittest steps.test_timing"""
import subprocess
import tempfile
import unittest
from datetime import datetime, timedelta
from pathlib import Path
from unittest import mock

import pipeline
from steps.rarefaction import create_rarefaction_fastas
from steps.test_oversample import first_rows_tree
from steps.test_pipeline import FakeTools, run_main
from steps.timing import (COMPLETED, FAILED, FIELDS, RESUMED, RUNNING, SKIPPED, TIMINGS_FILE, StepTimer,
                          format_duration, gene_count_group, merge_timings, read_timings, timing_line, timing_table)


class Clock:
    """A clock the test moves by hand: no test here sleeps. Stands in for both of the timer's clocks."""

    def __init__(self, start=datetime(2026, 1, 2, 9, 0, 0)):
        self.wall = start
        self.seconds = 1000.0

    def tick(self, seconds):
        self.seconds += seconds
        self.wall += timedelta(seconds=seconds)

    def monotonic(self):
        return self.seconds

    def now(self):
        return self.wall


def timer_on(clock, path=None, **kwargs):
    lines = []
    timer = StepTimer(path, clock=clock.monotonic, now=clock.now, out=lines.append, **kwargs)
    return timer, lines


def by_step(rows):
    return {row["step"]: row for row in rows}


class FormatTest(unittest.TestCase):
    def test_durations(self):
        for seconds, text in ((0.04, "0.0s"), (3.21, "3.2s"), (9.96, "10s"), (42.4, "42s"), (59.6, "1m 00s"),
                              (724, "12m 04s"), (3723, "1h 02m 03s"), (90061, "25h 01m 01s")):
            self.assertEqual(format_duration(seconds), text)
        self.assertEqual(format_duration(None), "")
        self.assertEqual(format_duration("724.000"), "12m 04s")  # as read back from the CSV

    def test_the_line_of_a_step_and_of_a_gene_count_under_it(self):
        row = {"step": "5", "label": "Build full core tree", "seconds": "724.0", "status": COMPLETED}
        self.assertEqual(timing_line(row), "⏱  Step 5 (Build full core tree) took 12m 04s")
        self.assertEqual(timing_line({**row, "status": FAILED}), "⏱  Step 5 (Build full core tree) failed after 12m 04s")
        detail = {"step": "8/g20", "label": "EcoSim, 20 genes", "seconds": "600", "status": COMPLETED,
                  "runs": "20", "mean_seconds": "30"}
        self.assertEqual(timing_line(detail), "⏱  Step 8/g20 (EcoSim, 20 genes) took 10m 00s [20 runs, mean 30s]")

    def test_files_are_grouped_by_gene_count(self):
        self.assertEqual(gene_count_group("sim_species_g20_t3.fasta")[:2], ("g20", "20 genes"))
        self.assertEqual(gene_count_group("/x/sim_species_g1_t12_tree.nwk")[:2], ("g1", "1 gene"))
        self.assertEqual(gene_count_group("sim_species_g100_t1")[0], "g100")
        self.assertEqual(gene_count_group("full_core_genome.fasta")[:2], ("full_core", "full core"))
        self.assertEqual(gene_count_group("something_else.fasta")[0], "other")
        order = sorted(["full_core_genome", "sim_species_g100_t1", "sim_species_g3_t1", "sim_species_g20_t1"],
                       key=lambda name: gene_count_group(name)[2])
        self.assertEqual(order, ["sim_species_g3_t1", "sim_species_g20_t1", "sim_species_g100_t1", "full_core_genome"])


class StepTimerTest(unittest.TestCase):
    def test_a_step_ends_where_the_next_one_starts(self):
        clock = Clock()
        timer, lines = timer_on(clock)
        timer.start("4")
        clock.tick(2.5)
        timer.start("5")
        clock.tick(724)
        timer.stop()
        self.assertEqual(lines, ["⏱  Step 4 (Place outgroup at the top) took 2.5s",
                                 "⏱  Step 5 (Build full core tree) took 12m 04s"])
        four, five = timer.rows
        self.assertEqual((four["seconds"], four["status"]), ("2.500", COMPLETED))
        self.assertEqual((five["start"], five["end"]), ("2026-01-02T09:00:02", "2026-01-02T09:12:06"))
        self.assertEqual(five["seconds"], "724.000")

    def test_time_between_steps_belongs_to_no_step(self):
        clock = Clock()
        timer, _ = timer_on(clock)
        timer.start("1")
        clock.tick(10)
        timer.stop()
        clock.tick(99)  # nothing is running
        timer.start("2")
        clock.tick(5)
        timer.stop()
        self.assertEqual([row["seconds"] for row in timer.rows], ["10.000", "5.000"])
        self.assertIsNone(timer.stop())  # and stopping again records nothing
        self.assertEqual(len(timer.rows), 2)

    def test_starting_the_step_that_is_running_goes_on_with_it(self):
        clock = Clock()
        timer, lines = timer_on(clock)
        timer.start("outgroup")
        clock.tick(30)
        timer.start("outgroup")
        clock.tick(12)
        timer.stop()
        self.assertEqual(lines, ["⏱  Step outgroup (Choose and download the outgroup) took 42s"])

    def test_a_step_that_fails_records_the_time_it_ran(self):
        clock = Clock()
        timer, lines = timer_on(clock)
        timer.start("8")
        clock.tick(3723)
        timer.fail()
        self.assertEqual(lines, ["⏱  Step 8 (EcoSim) failed after 1h 02m 03s"])
        self.assertEqual((timer.rows[0]["status"], timer.rows[0]["seconds"]), (FAILED, "3723.000"))

    def test_an_add_on_that_only_warns_is_recorded_as_failed_and_the_run_goes_on(self):
        clock = Clock()
        timer, lines = timer_on(clock)
        timer.start("niche")
        clock.tick(4)
        timer.set_status(FAILED)
        timer.start("papers")
        clock.tick(6)
        timer.stop()
        self.assertEqual([(row["step"], row["status"]) for row in timer.rows], [("niche", FAILED), ("papers", COMPLETED)])
        self.assertIn("failed after 4.0s", lines[0])

    def test_files_of_a_step_are_summed_per_gene_count(self):
        clock = Clock()
        timer, lines = timer_on(clock)
        timer.start("8")
        record = timer.items("EcoSim")
        for name, seconds in (("sim_species_g1_t1.fasta", 10), ("sim_species_g20_t1.fasta", 40),
                              ("sim_species_g1_t2.fasta", 20), ("full_core_genome.fasta", 600),
                              ("sim_species_g20_t2.fasta", 50)):
            clock.tick(seconds)
            record(name, seconds)
        timer.stop()
        rows = by_step(timer.rows)
        self.assertEqual(list(rows), ["8", "8/g1", "8/g20", "8/full_core"])  # the step, then by gene count
        self.assertEqual(rows["8"]["seconds"], "720.000")
        self.assertEqual((rows["8/g1"]["seconds"], rows["8/g1"]["runs"], rows["8/g1"]["mean_seconds"]),
                         ("30.000", "2", "15.000"))
        self.assertEqual((rows["8/g20"]["label"], rows["8/g20"]["parent"]), ("EcoSim, 20 genes", "8"))
        self.assertEqual(rows["8/full_core"]["mean_seconds"], "600.000")
        self.assertEqual((rows["8/g1"]["start"], rows["8/g1"]["end"]), ("2026-01-02T09:00:00", "2026-01-02T09:01:10"))
        self.assertEqual(lines[1], "⏱  Step 8/g1 (EcoSim, 1 gene) took 30s [2 runs, mean 15s]")
        self.assertEqual(lines[3], "⏱  Step 8/full_core (EcoSim, full core) took 10m 00s [1 run, mean 10m 00s]")

    def test_a_quiet_timer_prints_and_writes_nothing(self):
        with tempfile.TemporaryDirectory() as tmp:
            clock = Clock()
            timer, lines = timer_on(clock, Path(tmp) / TIMINGS_FILE, quiet=True)
            timer.start("4")
            timer.items("x")("sim_species_g1_t1", 1)
            timer.finish()
            self.assertEqual(lines, [])
            self.assertEqual(list(Path(tmp).iterdir()), [])

    def test_the_table_gives_each_step_its_share_and_leaves_gene_count_rows_out_of_the_total(self):
        clock = Clock()
        timer, lines = timer_on(clock)
        timer.start("7")
        clock.tick(25)
        timer.start("8")
        timer.items("EcoSim")("sim_species_g3_t1.fasta", 60)
        clock.tick(75)
        timer.skip("10")
        rows = timer.finish("Step timings for Test species")
        table = timing_table(rows, "Step timings for Test species").splitlines()
        self.assertEqual(table[0], "⏱  Step timings for Test species")
        cells = {line.split()[0]: line.split() for line in table[2:]}
        self.assertEqual((cells["7"][-3:]), ["25s", "25.0%", COMPLETED])
        self.assertEqual(cells["8"][-4:], ["1m", "15s", "75.0%", COMPLETED])
        self.assertNotIn("%", " ".join(cells["8/g3"]))
        self.assertEqual(cells["10"][-3:], ["-", "-", SKIPPED])
        self.assertIn("1m 40s", table[-1])
        self.assertIn("100.0%", table[-1])
        self.assertEqual(lines[-2], "\n".join(table))  # finish printed it


class TimingsFileTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / TIMINGS_FILE
        self.clock = Clock()

    def run_steps(self, steps, fail_last=False, **kwargs):
        """One run: (step, seconds) pairs one after another; the clock has moved an hour since the last run."""
        self.clock.tick(3600)
        timer, _ = timer_on(self.clock, self.path, **kwargs)
        for step, seconds in steps:
            timer.start(step)
            self.clock.tick(seconds)
        if fail_last:
            timer.fail()
        timer.finish()
        return timer

    def test_the_file_has_a_row_per_step_with_its_timestamps(self):
        self.run_steps([("1", 60), ("2", 600)])
        text = self.path.read_text().splitlines()
        self.assertEqual(text[0], ",".join(FIELDS))
        self.assertEqual(text[0].split(",")[:6], ["step", "label", "start", "end", "seconds", "status"])
        rows = read_timings(self.path)
        self.assertEqual([(r["step"], r["label"], r["seconds"], r["status"]) for r in rows],
                         [("1", "Download genomes", "60.000", COMPLETED),
                          ("2", "Annotate genomes (Bakta)", "600.000", COMPLETED)])
        self.assertEqual((rows[1]["start"], rows[1]["end"]), ("2026-01-02T10:01:00", "2026-01-02T10:11:00"))

    def test_the_file_is_written_as_each_step_starts_and_ends(self):
        self.clock.tick(3600)
        timer, _ = timer_on(self.clock, self.path)
        timer.start("1")
        self.clock.tick(60)
        timer.start("2")
        # A run killed now leaves step 1's time and the start of step 2.
        rows = by_step(read_timings(self.path))
        self.assertEqual((rows["1"]["seconds"], rows["1"]["status"]), ("60.000", COMPLETED))
        self.assertEqual((rows["2"]["start"], rows["2"]["end"], rows["2"]["status"]),
                         ("2026-01-02T10:01:00", "", RUNNING))
        self.clock.tick(5)
        timer.finish()
        self.assertEqual(by_step(read_timings(self.path))["2"]["status"], COMPLETED)
        self.assertEqual(len(read_timings(self.path)), 2)  # the run's own earlier saves are not kept beside it

    def test_a_resume_keeps_the_times_of_the_steps_it_does_not_rerun(self):
        first = self.run_steps([("1", 60), ("2", 600), ("3", 300), ("8", 5000)])
        resume = self.run_steps([("8", 4000), ("9", 2)])
        rows = by_step(read_timings(self.path))
        self.assertEqual(list(rows), ["1", "2", "3", "8", "9"])
        for step, seconds in (("1", "60.000"), ("2", "600.000"), ("3", "300.000")):
            self.assertEqual((rows[step]["seconds"], rows[step]["status"], rows[step]["run_started"]),
                             (seconds, RESUMED, first.run_started))
        self.assertEqual((rows["8"]["seconds"], rows["8"]["status"], rows["8"]["run_started"]),
                         ("4000.000", COMPLETED, resume.run_started))
        self.assertEqual(rows["2"]["start"], "2026-01-02T10:01:00")  # timestamps as the first run wrote them

    def test_a_rerun_step_replaces_its_gene_count_rows_too(self):
        self.clock.tick(3600)
        timer, _ = timer_on(self.clock, self.path)
        timer.start("8")
        timer.items("EcoSim")("sim_species_g1_t1.fasta", 5)
        timer.items("EcoSim")("sim_species_g4_t1.fasta", 5)
        timer.finish()
        self.clock.tick(3600)
        timer, _ = timer_on(self.clock, self.path)
        timer.start("8")
        timer.items("EcoSim")("sim_species_g1_t1.fasta", 7)
        timer.finish()
        self.assertEqual([row["step"] for row in read_timings(self.path)], ["8", "8/g1"])
        self.assertEqual(by_step(read_timings(self.path))["8/g1"]["seconds"], "7.000")

    def test_a_step_skipped_or_taken_over_does_not_replace_a_time_an_earlier_run_measured(self):
        self.run_steps([("5", 724), ("10", 30)])
        self.clock.tick(3600)
        timer, _ = timer_on(self.clock, self.path)
        timer.skip("1", status=RESUMED)  # the placeholder a resume writes for the steps before its start step
        timer.start("5")
        timer.set_status(RESUMED)  # the cached tree was found: this "step 5" took no time worth recording
        self.clock.tick(0.2)
        timer.skip("10")
        timer.finish()
        rows = by_step(read_timings(self.path))
        self.assertEqual((rows["5"]["seconds"], rows["5"]["status"]), ("724.000", RESUMED))
        self.assertEqual((rows["10"]["seconds"], rows["10"]["status"]), ("30.000", RESUMED))
        self.assertEqual((rows["1"]["seconds"], rows["1"]["status"]), ("", RESUMED))  # no earlier time: the placeholder
        # A third run's placeholder does not pile up beside the second's.
        self.clock.tick(3600)
        timer, _ = timer_on(self.clock, self.path)
        timer.skip("1", status=RESUMED)
        timer.finish()
        self.assertEqual([row["step"] for row in read_timings(self.path)], ["1", "5", "10"])

    def test_a_failed_step_is_kept_with_its_time_until_it_is_run_again(self):
        self.run_steps([("7", 20), ("8", 900)], fail_last=True)
        rows = by_step(read_timings(self.path))
        self.assertEqual((rows["8"]["seconds"], rows["8"]["status"]), ("900.000", FAILED))
        self.run_steps([("9", 3)])  # goes on without rerunning step 8
        rows = by_step(read_timings(self.path))
        self.assertEqual((rows["8"]["seconds"], rows["8"]["status"]), ("900.000", FAILED))
        self.assertEqual(rows["7"]["status"], RESUMED)
        self.run_steps([("8", 800)])
        self.assertEqual(by_step(read_timings(self.path))["8"]["status"], COMPLETED)

    def test_a_step_left_running_by_a_killed_run_is_marked_failed(self):
        self.clock.tick(3600)
        killed, _ = timer_on(self.clock, self.path)
        killed.start("2")  # and the process dies here
        self.run_steps([("3", 10)])
        rows = by_step(read_timings(self.path))
        self.assertEqual((rows["2"]["status"], rows["2"]["seconds"], rows["2"]["end"]), (FAILED, "", ""))

    def test_a_run_that_starts_the_folder_again_drops_the_earlier_timings(self):
        self.run_steps([("1", 60), ("niche", 40)])
        self.run_steps([("1", 70)], fresh=True)
        self.assertEqual([(r["step"], r["seconds"]) for r in read_timings(self.path)], [("1", "70.000")])

    def test_rows_come_out_in_pipeline_order(self):
        self.run_steps([("niche", 5), ("9", 1)])
        self.run_steps([("4", 1), ("4b", 2), ("outgroup", 3)])
        self.assertEqual([row["step"] for row in read_timings(self.path)], ["outgroup", "4", "4b", "9", "niche"])

    def test_no_species_folder_no_file(self):
        timer, lines = timer_on(self.clock, self.path.parent / "not_made" / TIMINGS_FILE)
        timer.start("1")
        timer.fail()
        timer.finish()
        self.assertFalse((self.path.parent / "not_made").exists())
        self.assertIn("failed after", lines[0])

    def test_merge_leaves_its_arguments_alone(self):
        earlier = [{**dict.fromkeys(FIELDS, ""), "step": "1", "seconds": "5.000", "status": COMPLETED, "run_started": "a"}]
        merged = merge_timings(earlier, [])
        self.assertEqual(merged[0]["status"], RESUMED)
        self.assertEqual(earlier[0]["status"], COMPLETED)

    def test_a_damaged_file_does_not_stop_the_run_that_reads_it(self):
        # finish() runs as the species ends: a time that is not a number once raised there, after a good run.
        self.path.write_text(",".join(FIELDS) + "\n1,Download genomes,,,abc,completed,,,,\n"
                             "3,Core genes (Panaroo),,,12.5,completed,,,,\n8,EcoSim,,,nan,completed,,,,\n"
                             "8/g20,\"EcoSim, 20 genes\",,,50,completed,8,2,zz,\n,,,,,,,,,\njunk\n")
        rows = by_step(read_timings(self.path))
        self.assertEqual(list(rows), ["1", "3", "8", "8/g20", "junk"])
        self.assertEqual([rows[step]["seconds"] for step in rows], ["", "12.5", "", "50", ""])
        self.assertEqual((rows["8/g20"]["runs"], rows["8/g20"]["mean_seconds"]), ("", ""))
        timer = self.run_steps([("5", 10)])
        table = timing_table(timer.finish())
        self.assertIn("12s", table)  # step 3's 12.5 seconds, kept
        self.assertEqual(by_step(read_timings(self.path))["5"]["seconds"], "10.000")

    def test_timestamps_carry_the_utc_offset(self):
        timer = StepTimer(self.path, out=lambda line: None)
        timer.start("1")
        timer.finish()
        row = read_timings(self.path)[0]
        for stamp in (row["start"], row["end"], row["run_started"]):
            self.assertIsNotNone(datetime.fromisoformat(stamp).utcoffset(), stamp)


class StepCallbackTest(unittest.TestCase):
    def test_rarefaction_reports_every_file_it_writes(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            (base / "core.aln").write_text(">a\nACGTACGTACGT\n>b\nACGAACGAACGA\n")
            (base / "core_alignment_header.embl").write_text(
                "".join(f"FT   feature         {4 * i + 1}..{4 * i + 4}\nFT                   /label=gene{i}.aln\n"
                        for i in range(3)))
            timed = []
            with mock.patch("builtins.print"):
                create_rarefaction_fastas(str(base / "core.aln"), output_folder=str(base / "draws"),
                                          gene_header=str(base / "core_alignment_header.embl"), gene_counts=[1, 2],
                                          trials_per_count=2, on_timed=lambda name, seconds: timed.append((name, seconds)))
            self.assertEqual([name for name, _ in timed],
                             ["sim_species_g1_t1", "sim_species_g1_t2", "sim_species_g2_t1", "sim_species_g2_t2",
                              "full_core_genome"])
            self.assertTrue(all(seconds >= 0 for _, seconds in timed))

    def test_the_tree_builder_reports_the_trees_it_builds_and_not_the_ones_it_finds(self):
        from steps.run_trees import make_trees_batch
        from steps.test_run_trees import STAND_IN
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder / "fastas").mkdir()
            (folder / "trees").mkdir()
            for name in ("sim_species_g1_t1", "sim_species_g1_t2", "full_core_genome"):
                (folder / "fastas" / f"{name}.fasta").write_text(">a\nACGT\n>b\nACGA\n>c\nAGGA\n")
            (folder / "trees" / "full_core_genome_tree.nwk").write_text("(a:1,b:1,c:1);\n")  # step 5's tree
            builder = folder / "FastTree"
            builder.write_text(STAND_IN)
            builder.chmod(0o755)
            timed = []
            with mock.patch("builtins.print"):
                make_trees_batch(final_folder=str(folder / "fastas"), tree_folder=str(folder / "trees"),
                                 fasttree_exe=str(builder), threads=1,
                                 on_timed=lambda name, seconds: timed.append(name))
            self.assertEqual(timed, ["sim_species_g1_t1.fasta", "sim_species_g1_t2.fasta"])

    def test_ecosim_reports_the_runs_it_starts_failed_ones_too_and_not_the_results_it_reuses(self):
        from steps import run_ecosim
        from steps.test_run_ecosim import FASTA, RESULT, TREE, fake_java
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            (base / "fastas").mkdir()
            for name in ("sim_species_g1_t1", "sim_species_g3_t1", "full_core_genome"):
                (base / "fastas" / f"{name}.fasta").write_text(FASTA)
            (base / "rooted.nwk").write_text(TREE)
            (base / "ecosim.jar").write_text("")

            def batch(java):
                timed = []
                with mock.patch.object(run_ecosim.shutil, "which", return_value="/usr/bin/java"), \
                        mock.patch.object(run_ecosim.subprocess, "run", side_effect=java), \
                        mock.patch("builtins.print"):
                    counts = run_ecosim.run_ecosim_batch(
                        base / "fastas", output_dir=base / "out", ecosim_jar=str(base / "ecosim.jar"),
                        full_tree_path=base / "rooted.nwk", on_timed=lambda name, seconds: timed.append(name))
                return counts, timed

            # The 3-gene draw writes no result: a failed run, and its time is still reported.
            counts, timed = batch(fake_java(lambda name: None if "g3" in name else RESULT))
            self.assertEqual(counts, (2, 1))
            self.assertEqual(timed, ["full_core_genome.fasta", "sim_species_g1_t1.fasta", "sim_species_g3_t1.fasta"])
            # The rerun starts only the failed draw.
            counts, timed = batch(fake_java())
            self.assertEqual(counts, (3, 0))
            self.assertEqual(timed, ["sim_species_g3_t1.fasta"])


class PipelineTimingTest(unittest.TestCase):
    """pipeline.main() with the external programs stubbed (steps/test_pipeline.py's FakeTools), from a genome
    folder through Bakta, Panaroo, the tree and the rarefaction draws."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.species = self.work / "Test_species"
        self.genomes = [f"GCA_{i:09d}.1" for i in range(1, 7)]
        self.tools = FakeTools()
        for patcher in (mock.patch.object(subprocess, "run", self.tools),
                        mock.patch.object(pipeline.shutil, "which", return_value="datasets"),
                        mock.patch.object(pipeline, "make_trees_batch", side_effect=first_rows_tree)):
            patcher.start()
            self.addCleanup(patcher.stop)
        (self.species / "input").mkdir(parents=True)
        for name in self.genomes:
            (self.species / "input" / f"{name}.fna").write_text(f">{name}\nACGT\n")

    def run_pipeline(self, *flags):
        return run_main("--species", "Test species", "--workdir", self.work, "--no-auto-outgroup",
                        "--outgroup-id", self.genomes[0], "--gene-counts", 1, "--replicates", 2,
                        "--keep", "annotations,genomes,core_alignment,pangenome", *flags)

    def timings(self):
        return by_step(read_timings(self.species / TIMINGS_FILE))

    def test_every_step_of_a_run_is_timed_printed_and_saved(self):
        code, out = self.run_pipeline("--start-step", 2, "--stop-step", 7, "--db", self.work)
        self.assertEqual(code, 0, out)
        rows = self.timings()
        # 3b: the gene-content grouping, which every run with step 3 does (steps/gene_content_split.py).
        # Step 7 on the one tree writes no file per replicate (only their genes' list), so it has no rows per gene count.
        self.assertEqual(list(rows), ["1", "2", "3", "3b", "4", "4b", "4c", "5", "6", "7", "7b"])
        self.assertEqual((rows["1"]["status"], rows["1"]["seconds"]), (RESUMED, ""))  # not run, and never timed here
        for step in ("2", "3", "4", "4b", "4c", "5", "6", "7"):
            self.assertEqual(rows[step]["status"], COMPLETED, step)
            self.assertGreaterEqual(float(rows[step]["seconds"]), 0)
            self.assertLessEqual(rows[step]["start"], rows[step]["end"])
            self.assertIn(f"⏱  Step {step} ({rows[step]['label']}) took ", out)
        self.assertEqual(rows["7b"]["status"], SKIPPED)  # the shared tree: no per-draw trees
        self.assertIn("⏱  Step timings for Test species", out)
        self.assertIn("total (timed steps)", out)
        self.assertLess(out.index("--stop-step 7: stopping here"), out.index("⏱  Step timings for Test species"))

    def test_a_resume_times_its_own_steps_and_keeps_the_others(self):
        code, out = self.run_pipeline("--start-step", 2, "--stop-step", 5, "--db", self.work)
        self.assertEqual(code, 0, out)
        before = self.timings()
        code, out = self.run_pipeline("--start-step", 6, "--stop-step", 7, "--per-replicate-trees")
        self.assertEqual(code, 0, out)
        rows = self.timings()
        for step in ("2", "3", "4", "4b", "5"):
            self.assertEqual(rows[step]["status"], RESUMED, step)
            for field in ("start", "end", "seconds", "run_started"):
                self.assertEqual(rows[step][field], before[step][field], (step, field))
        self.assertNotIn("⏱  Step 5 ", out)
        for step in ("6", "7", "7b"):
            self.assertEqual(rows[step]["status"], COMPLETED, step)
            self.assertNotEqual(rows[step]["run_started"], "")
        self.assertIn("⏱  Step 7b (Per-draw trees) took ", out)

    def test_a_step_that_stops_the_run_is_recorded_as_failed(self):
        self.tools.bakta_failures = set(self.genomes)
        code, out = self.run_pipeline("--start-step", 2, "--stop-step", 7, "--db", self.work)
        self.assertEqual(code, 1, out)
        rows = self.timings()
        self.assertEqual(rows["2"]["status"], FAILED)
        self.assertNotEqual(rows["2"]["seconds"], "")
        # Saved, not printed: the run's error is the last line of its log.
        self.assertNotIn("⏱  Step 2 (Annotate genomes (Bakta)) failed after ", out)
        self.assertNotIn("3", rows)

    def test_a_batch_keeps_a_file_per_species(self):
        other = self.work / "Other_species" / "input"
        other.mkdir(parents=True)
        for name in self.genomes:
            (other / f"{name}.fna").write_text(f">{name}\nACGT\n")
        batch = self.work / "batch.csv"
        batch.write_text("Species,Outgroup\nTest species,\nOther species,\n")
        code, out = run_main("--csv-file", batch, "--workdir", self.work, "--no-auto-outgroup", "--start-step", 2,
                             "--stop-step", 3, "--db", self.work)
        self.assertEqual(code, 0, out)
        for folder in ("Test_species", "Other_species"):
            rows = by_step(read_timings(self.work / folder / TIMINGS_FILE))
            self.assertEqual((rows["2"]["status"], rows["3"]["status"]), (COMPLETED, COMPLETED), folder)
        self.assertIn("⏱  Step timings for Test species", out)
        self.assertIn("⏱  Step timings for Other species", out)


if __name__ == "__main__":
    unittest.main()
