"""Run from the repo root: python -m unittest steps.test_run_ecosim"""
import contextlib
import csv
import io
import os
import subprocess
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest import mock

import pipeline
from pipeline import run_tree_pipeline
from steps import run_ecosim
from steps.outputs import DEFAULT_KEEP
from steps.rarefaction_counts import COUNTS_TABLE, STORE
from steps.run_ecosim import _finished_result, _jar_version, run_ecosim_batch
from steps.test_rarefaction_counts import write_manifest

FASTA = ">outgroup\nTTTTTTTTTT\n>a\nACGTACGTAC\n>b\nAAGTACGTAC\n>c\nACCTACGTAC\n"
TREE = "(outgroup:1,(a:0.1,(b:0.1,c:0.1):0.1):0.1);\n"
VERSION = "2.1.7+48b2499"
HILLCLIMB = """  <hillclimb>
    <result npop="2" omega="0.00747" sigma="0.15709" likelihood="0.017800"/>
  </hillclimb>
"""
DEMARCATION = """  <demarcation>
    <ecotypes size="2">
      <ecotype number="1" size="1">
        <member name="a"/>
      </ecotype>
      <ecotype number="2" size="2">
        <member name="b"/>
        <member name="c"/>
      </ecotype>
    </ecotypes>
  </demarcation>
"""
# A result as EcoSim 2.1.7 saves it, cut down to the elements the pipeline reads.
RESULT = f"""<?xml version="1.0" encoding="UTF-8"?>
<ecosim type="savefile" version="{VERSION}">
  <criterion value="3"/>
  <phylogeny size="4" length="10">
    <outgroup value="outgroup"/>
    <tree value="{TREE.strip()}"/>
  </phylogeny>
{HILLCLIMB}{DEMARCATION}</ecosim>
"""
# EcoSim saves each stage only if it ran: this is its file when the hill climb did not, and it still exits 0.
NO_HILLCLIMB = RESULT.replace(HILLCLIMB, "")


def fake_java(result_for=lambda fasta_name: RESULT, stdout="", stderr="", exit_status=0):
    """Stands in for `java -jar ecosim.jar`. Like EcoSim it exits 0 whether or not it saved a result:
    result_for(FASTA name) is the text written to the -o path, or None for a run that writes nothing.
    The FASTAs it was started on are listed in .started, and .tree_of has the tree each was given.
    exit_status: another one than 0 for a java that ends with an error (or, below 0, is killed by that
    signal) after it wrote what result_for gives; it is reported as subprocess.run(check=True) reports it."""
    def run(cmd, **_):
        args = dict(arg.split("=", 1) for arg in cmd if arg[:3] in ("-s=", "-p=", "-o="))
        run.started.append(Path(args["-s"]).name)
        run.tree_of[Path(args["-s"]).name] = Path(args["-p"])
        text = result_for(Path(args["-s"]).name)
        if text is not None:
            Path(args["-o"]).write_text(text)
        if exit_status:
            raise subprocess.CalledProcessError(exit_status, cmd, output=stdout, stderr=stderr)
        return subprocess.CompletedProcess(cmd, 0, stdout=stdout, stderr=stderr)
    run.started, run.tree_of = [], {}
    return run


def only(fasta_name):
    """For fake_java: a result for this FASTA and nothing for any other."""
    return lambda name: RESULT if name == fasta_name else None


def write_jar(path, version=None):
    """An ecosim.jar stand-in whose manifest states its version the way the real jar's does."""
    with zipfile.ZipFile(path, "w") as jar:
        jar.writestr("META-INF/MANIFEST.MF", "Manifest-Version: 1.0\r\nMain-Class: ecosim.EcotypeSimulation\r\n"
                     + (f"Implementation-Version: {version}\r\n" if version else "") + "\r\n")


class FinishedResultTest(unittest.TestCase):
    """Which result files a run resumed at step 8 may reuse."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.fasta = Path(tmp.name) / "full_core_genome.fasta"
        self.fasta.write_text(FASTA)
        self.tree = Path(tmp.name) / "rooted.nwk"
        self.tree.write_text(TREE)
        self.xml = Path(tmp.name) / "full_core_genome_results.xml"

    def finished(self, text, **kwargs):
        self.xml.write_text(text)
        return _finished_result(self.xml, self.fasta, self.tree, **kwargs)

    def test_a_complete_result_newer_than_its_inputs_is_finished(self):
        self.assertTrue(self.finished(RESULT))

    def test_a_result_saved_after_a_stage_failed_is_not_finished(self):
        cases = {
            "no hill-climb result": NO_HILLCLIMB,
            "no demarcated ecotypes": RESULT.replace(DEMARCATION, ""),
            "nothing but the criterion": f'<ecosim type="savefile" version="{VERSION}"><criterion value="1"/></ecosim>',
            "an empty root": "<ecosim/>",
            "another root element": RESULT.replace("<ecosim ", "<project ").replace("</ecosim>", "</project>"),
            "not an EcoSim file": "<html/>",
        }
        for case, text in cases.items():
            with self.subTest(case):
                self.assertFalse(self.finished(text))

    def test_a_cut_off_or_empty_file_is_not_finished(self):
        self.assertFalse(self.finished(RESULT[:400]))
        self.assertFalse(self.finished(""))

    def test_a_result_older_than_one_of_its_inputs_is_not_finished(self):
        self.xml.write_text(RESULT)
        before = self.fasta.stat().st_mtime - 10
        os.utime(self.xml, (before, before))
        self.assertFalse(_finished_result(self.xml, self.fasta, self.tree))

    def test_a_result_saved_by_another_ecosim_version_is_not_finished(self):
        self.assertTrue(self.finished(RESULT, version=VERSION))
        self.assertFalse(self.finished(RESULT, version="2.1.8+0000000"))


class JarVersionTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.jar = Path(tmp.name) / "ecosim.jar"

    def test_reads_the_version_ecosim_writes_into_its_results(self):
        write_jar(self.jar, VERSION)
        self.assertEqual(_jar_version(self.jar), VERSION)

    def test_a_jar_that_states_no_version_gives_none(self):
        write_jar(self.jar)
        self.assertIsNone(_jar_version(self.jar))
        self.jar.write_text("")  # not a zip archive at all
        self.assertIsNone(_jar_version(self.jar))
        self.assertIsNone(_jar_version(self.jar.with_name("missing.jar")))

    def test_the_bundled_jar_states_its_version(self):
        # Without it a resumed step 8 cannot tell an older version's results from this one's.
        self.assertTrue(_jar_version(Path(__file__).resolve().parent.parent / "tools" / "ecosim.jar"))


class RunEcosimBatchTest(unittest.TestCase):
    """run_ecosim_batch with only the java call replaced."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.fastas = self.base / "fastas"
        self.fastas.mkdir()
        (self.fastas / "full_core_genome.fasta").write_text(FASTA)
        self.tree = self.base / "rooted.nwk"
        self.tree.write_text(TREE)
        self.jar = self.base / "ecosim.jar"
        self.jar.write_text("")
        self.out = self.base / "out"
        self.xml = self.out / "full_core_genome_results.xml"

    def run_batch(self, java, **trees):
        """Returns (what run_ecosim_batch returned, what it printed). trees: tree_dir, for per-draw trees in
        place of the one tree for every FASTA."""
        log = io.StringIO()
        with mock.patch.object(run_ecosim.shutil, "which", return_value="/usr/bin/java"), \
                mock.patch.object(run_ecosim.subprocess, "run", side_effect=java), \
                contextlib.redirect_stdout(log):
            result = run_ecosim_batch(self.fastas, output_dir=self.out, ecosim_jar=str(self.jar),
                                      **(trees or {"full_tree_path": self.tree}))
        return result, log.getvalue()

    def test_exit_0_without_a_result_file_is_a_failure(self):
        # What EcoSim does when a helper in bin/ cannot start: a line on stdout, a stack trace, exit status 0.
        java = fake_java(lambda name: None, stdout="Program hillclimb is not executable or was not found!",
                         stderr='Exception in thread "Thread-0" java.lang.NullPointerException')
        counts, log = self.run_batch(java)
        self.assertEqual(counts, (0, 1))
        self.assertIn("Failed: 1", log)
        self.assertIn("NullPointerException", log)
        self.assertNotIn("EcoSim output saved", log)

    def test_exit_0_with_a_complete_result_is_a_success(self):
        counts, log = self.run_batch(fake_java())
        self.assertEqual(counts, (1, 0))
        self.assertIn("Failed: 0", log)
        self.assertEqual(self.xml.read_text(), RESULT)

    def test_a_complete_result_counts_even_if_an_input_carries_a_later_timestamp(self):
        # A FASTA copied from a machine whose clock runs ahead: the result just saved is still this run's.
        ahead = self.tree.stat().st_mtime + 3600
        os.utime(self.fastas / "full_core_genome.fasta", (ahead, ahead))
        _, log = self.run_batch(fake_java())
        self.assertIn("Failed: 0", log)
        self.assertTrue(self.xml.exists())

    def test_a_result_cut_off_mid_write_is_a_failure_and_is_not_left_for_step_9(self):
        counts, _ = self.run_batch(fake_java(lambda name: RESULT[:200]))
        self.assertEqual(counts, (0, 1))
        self.assertFalse(self.xml.exists())

    def test_returns_how_many_runs_succeeded_and_how_many_failed(self):
        (self.fastas / "sim_species_g1_t1.fasta").write_text(FASTA)
        counts, _ = self.run_batch(fake_java(only("sim_species_g1_t1.fasta")))
        self.assertEqual(counts, (1, 1))

    def test_a_fasta_without_its_own_tree_is_a_failure_when_no_other_tree_is_given(self):
        # --per-replicate-trees: one of two trees was not built, and step 8 passes no tree to fall back on.
        (self.fastas / "sim_species_g1_t1.fasta").write_text(FASTA)
        trees = self.base / "trees"
        trees.mkdir()
        (trees / "full_core_genome_tree.nwk").write_text(TREE)
        java = fake_java()
        counts, log = self.run_batch(java, tree_dir=trees)
        self.assertEqual(counts, (1, 1))  # not (1, 0): the draw would vanish from the tally and the run go on
        self.assertEqual(java.started, ["full_core_genome.fasta"])
        self.assertIn("No tree found for sim_species_g1_t1.fasta", log)

    def test_a_run_that_saved_a_result_without_a_hill_climb_is_a_failure(self):
        counts, _ = self.run_batch(fake_java(lambda name: NO_HILLCLIMB))
        self.assertEqual(counts, (0, 1))
        self.assertFalse(self.xml.exists())

    def test_a_complete_result_saved_after_a_helper_failed_is_a_failure(self):
        # When its demarcation helper exits or cannot start, EcoSim still exits 0 and saves a complete file,
        # with every genome as its own ecotype. Only its stdout says that the helper left nothing to read.
        for said in ("Error reading the output file.", "Program demarcation is not executable or was not found!"):
            with self.subTest(said):
                java = fake_java(stdout=f"Running demarcation...\n{said}\nThe result from demarcation:\n")
                counts, log = self.run_batch(java)
                self.assertEqual(counts, (0, 1))
                self.assertIn(said, log)
                self.assertNotIn("EcoSim output saved", log)
                self.assertFalse(self.xml.exists())  # not left for step 9 to parse, nor for a rerun to reuse

    def test_a_failed_interval_helper_costs_the_interval_and_not_the_result(self):
        # EcoSim's own log when its npopCI helper exits 1: the file then has no <npopCI>, and the ecotypes
        # are the ones a clean run demarcates. Failing the run would stop step 8 on every rerun.
        java = fake_java(stdout="Running hillclimbing...\nThe result from hillclimb:\n"
                                "Running npop confidence interval...\nError reading the output file.\n"
                                "  Error running the npop confidence interval program!\n"
                                "Running omega confidence interval...\nThe result from omegaCI:\n"
                                "Running demarcation...\nThe result from demarcation:\n")
        counts, log = self.run_batch(java)
        self.assertEqual(counts, (1, 0))
        self.assertTrue(self.xml.exists())
        self.assertIn("lacks a confidence interval", log)

    def test_a_helper_failure_in_a_log_without_stage_lines_fails_the_run(self):
        # Another EcoSim's wording: the stage cannot be told, so the line is not assumed to be harmless.
        counts, _ = self.run_batch(fake_java(stdout="Error reading the output file.\n"))
        self.assertEqual(counts, (0, 1))
        self.assertFalse(self.xml.exists())

    def test_the_error_lines_of_a_good_run_do_not_fail_it(self):
        # With working helpers EcoSim prints these when it cannot narrow a confidence interval.
        java = fake_java(stdout="Running omega confidence interval...\n"
                                "  Error running the omega confidence interval program!\n"
                                "Error, the precision can not be reduced.\n")
        counts, _ = self.run_batch(java)
        self.assertEqual(counts, (1, 0))
        self.assertTrue(self.xml.exists())

    def test_a_finished_result_is_reused(self):
        self.run_batch(fake_java())
        java = fake_java()
        counts, _ = self.run_batch(java)
        self.assertEqual((counts, java.started), ((1, 0), []))

    def test_an_incomplete_result_left_by_an_earlier_run_is_run_again(self):
        self.out.mkdir()
        self.xml.write_text(NO_HILLCLIMB)
        java = fake_java()
        counts, _ = self.run_batch(java)
        self.assertEqual((counts, java.started), ((1, 0), ["full_core_genome.fasta"]))
        self.assertEqual(self.xml.read_text(), RESULT)

    def test_a_result_saved_by_the_jar_in_use_is_reused(self):
        write_jar(self.jar, VERSION)
        self.run_batch(fake_java())
        java = fake_java()
        self.run_batch(java)
        self.assertEqual(java.started, [])

    def test_a_result_saved_by_another_ecosim_version_is_run_again(self):
        self.run_batch(fake_java())  # saved as version VERSION
        write_jar(self.jar, "2.1.8+0000000")  # the jar is upgraded before the run is resumed
        java = fake_java()
        counts, _ = self.run_batch(java)
        self.assertEqual((counts, java.started), ((1, 0), ["full_core_genome.fasta"]))

    def test_a_run_that_ends_with_an_error_leaves_no_result_for_a_rerun_to_reuse(self):
        # java ends with an error when it runs out of memory, is killed, or cannot read its jar. What it had
        # written by then is no result, whole as the file may be: a rerun that took it for a finished one
        # would never run that FASTA again, and step 9 would count its ecotypes.
        # What the run had written, its exit status, what java said of it, and what the log then names.
        cases = {"killed while it wrote its result": (RESULT[:200], -9, "", "SIGKILL"),
                 "an error after the result was saved": (RESULT, 1, "java.lang.OutOfMemoryError: Java heap space",
                                                         "OutOfMemoryError"),
                 "an error before anything was saved": (None, 1, "Error: Invalid or corrupt jarfile", "corrupt jar"),
                 "an error that says nothing": (None, 3, "", "exit status 3")}
        for case, (written, status, stderr, said) in cases.items():
            with self.subTest(case):
                self.xml.unlink(missing_ok=True)  # the rerun of the case before saved one
                java = fake_java(lambda name, written=written: written, stdout="Running hillclimbing...\n",
                                 stderr=stderr, exit_status=status)
                counts, log = self.run_batch(java)
                self.assertEqual((counts, java.started), ((0, 1), ["full_core_genome.fasta"]))
                self.assertEqual(list(self.out.iterdir()), [])  # neither the result nor a part of it
                complaint, = [line for line in log.splitlines() if "EcoSim error for" in line]
                self.assertIn("full_core_genome.fasta", complaint)
                self.assertIn(said, complaint)
                self.assertIn("Running hillclimbing...", log)  # what EcoSim had printed until then
                self.assertIn("Failed: 1", log)
                self.assertNotIn("EcoSim output saved", log)
                rerun = fake_java()
                counts, _ = self.run_batch(rerun)
                self.assertEqual((counts, rerun.started), ((1, 0), ["full_core_genome.fasta"]))
                self.assertEqual(self.xml.read_text(), RESULT)


class BatchJarTest(unittest.TestCase):
    """The jar run_ecosim_batch starts EcoSim from. EcoSim takes the helper programs beside its jar before
    those of the folder it is started in, so a jar beside other helpers than that folder's is run from a copy
    with none beside it (jar_beside_the_right_helpers, which steps/test_ecosim_steps.py tests by itself)."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name).resolve()
        # The repository's layout: the jar beside the Apple-silicon helpers, those for Linux in their own folder.
        self.tools = self.base / "tools"
        (self.tools / "bin").mkdir(parents=True)
        (self.tools / "linux" / "bin").mkdir(parents=True)
        self.jar = self.tools / "ecosim.jar"
        self.jar.write_text("the jar")
        self.fastas = self.base / "fastas"
        self.fastas.mkdir()
        for name in ("full_core_genome", "sim_species_g1_t1"):
            (self.fastas / f"{name}.fasta").write_text(FASTA)
        self.tree = self.base / "rooted.nwk"
        self.tree.write_text(TREE)
        self.out = self.base / "out"

    def run_batch(self, java, **where):
        """Runs the batch on the two FASTAs; where: ecosim_dir, the folder to start EcoSim in. Returns (what
        run_ecosim_batch returned, [(the jar a run was started from, the folder it was started in, what the
        jar held at that moment, whether a bin/ stood beside it), ...] in the order of the runs, what it
        printed)."""
        runs, log = [], io.StringIO()

        def noting_the_jar(cmd, **kwargs):
            jar = Path(cmd[cmd.index("-jar") + 1])
            runs.append((jar, kwargs.get("cwd"), jar.read_text() if jar.is_file() else None,
                         (jar.parent / "bin").exists()))
            return java(cmd, **kwargs)

        with mock.patch.object(run_ecosim.shutil, "which", return_value="/usr/bin/java"), \
                mock.patch.object(run_ecosim.subprocess, "run", side_effect=noting_the_jar), \
                contextlib.redirect_stdout(log):
            counts = run_ecosim_batch(self.fastas, full_tree_path=self.tree, output_dir=self.out,
                                      ecosim_jar=str(self.jar), **where)
        return counts, runs, log.getvalue()

    def test_the_copy_of_the_jar_is_gone_once_the_batch_is_done(self):
        counts, runs, log = self.run_batch(fake_java(), ecosim_dir=self.tools / "linux")
        self.assertEqual(counts, (2, 0))
        copy = runs[0][0]
        # One copy for the whole batch, which held the jar and had no helpers beside it while EcoSim ran.
        self.assertEqual(runs, [(copy, str(self.tools / "linux"), "the jar", False)] * 2)
        self.assertFalse(copy.parent.exists())  # the folder that was made for it, and the copy with it
        self.assertEqual(self.jar.read_text(), "the jar")
        self.assertEqual(sorted(path.name for path in self.out.iterdir()),
                         ["full_core_genome_results.xml", "sim_species_g1_t1_results.xml"])
        # The log names the jar that was asked for: the path of the copy leads nowhere once the batch is done.
        self.assertIn(f"Using EcoSim jar: {self.jar}", log)
        self.assertNotIn(str(copy.parent), log)

    def test_the_copy_is_gone_after_a_batch_whose_runs_failed_as_well(self):
        def exits_1(cmd, **_):
            raise subprocess.CalledProcessError(1, cmd, output="", stderr="Error: Invalid or corrupt jarfile")

        for case, java in {"no result was saved": fake_java(lambda name: None), "java exits 1": exits_1}.items():
            with self.subTest(case):
                counts, runs, _ = self.run_batch(java, ecosim_dir=self.tools / "linux")
                self.assertEqual(counts, (0, 2))
                self.assertEqual([(jar.name, jar.parent.exists()) for jar, *_ in runs], [("ecosim.jar", False)] * 2)

    def test_a_jar_beside_the_helpers_of_the_folder_ecosim_is_started_in_is_run_as_it_is(self):
        # The layout on an Apple-silicon Mac, where nothing needs copying.
        _, runs, _ = self.run_batch(fake_java(), ecosim_dir=self.tools)
        self.assertEqual(runs, [(self.jar, str(self.tools), "the jar", True)] * 2)

    def test_without_a_folder_to_start_ecosim_in_the_jar_is_run_as_it_is(self):
        # EcoSim is then started in the caller's folder, and the helpers beside its jar are the ones to use.
        _, runs, _ = self.run_batch(fake_java())
        self.assertEqual(runs, [(self.jar, None, "the jar", True)] * 2)


class Step8Test(unittest.TestCase):
    """Step 8 of run_tree_pipeline on a tree per replicate, with only the java call replaced.

    That is the mode of --per-replicate-trees, and of a start at step 8 that finds per-draw trees: EcoSim's
    own command line is run once for every replicate's FASTA and tree (run_ecosim_batch), and one run that
    fails stops the step. On the one shared tree, the default, step 8 is steps/rarefaction_counts.py, where a
    replicate without a result stops nothing; none of these tests is about that mode."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        # What steps 4-7 leave for step 8 with a tree per replicate: a FASTA and a rooted tree of its own for
        # each (steps 7 and 7b), and the rooted full core-genome tree of step 6. The list of the gene subsets
        # (rarefaction_genes.csv) is left out: in this mode step 8 does not read it.
        self.fastas = self.base / "rarefaction_fastas_core_gene_alignment"
        self.fastas.mkdir()
        self.trees = self.base / "rarefaction_trees_core_gene_alignment"
        self.trees.mkdir()
        for name in ("full_core_genome", "sim_species_g1_t1"):
            (self.fastas / f"{name}.fasta").write_text(FASTA)
            (self.trees / f"{name}_tree.nwk").write_text(TREE)
        rooted = self.base / "rerooted_trees" / "core_gene_alignment.nwk"
        rooted.parent.mkdir()
        rooted.write_text(TREE)
        self.out = self.base / "ecosim_output_core_gene_alignment"
        self.jar = self.base / "ecosim.jar"
        self.jar.write_text("")

    def run_step_8(self, java, jar=None, **kwargs):
        """Step 8 alone, with neither tree option: it goes on with the per-draw trees it finds. Returns what
        it printed, which is also in self.log when the step stops. jar: another EcoSim jar than setUp's."""
        # From step 8 on the alignment path only names the folders, so it need not exist.
        alignment = self.base / "output_roary" / "results" / "core_gene_alignment.aln"
        self.log = io.StringIO()
        with mock.patch.object(pipeline, "ECOSIM_JAR", str(jar or self.jar)), \
                mock.patch.object(run_ecosim.shutil, "which", return_value="/usr/bin/java"), \
                mock.patch.object(run_ecosim.subprocess, "run", side_effect=java), \
                contextlib.redirect_stdout(self.log), contextlib.redirect_stderr(self.log):
            run_tree_pipeline(str(alignment), 8, "outgroup", str(self.base), threads=1, stop_step=8, **kwargs)
        return self.log.getvalue()

    def run_step_9(self, **kwargs):
        """Step 9 alone, on whatever step 8 left; returns what it printed."""
        alignment = self.base / "output_roary" / "results" / "core_gene_alignment.aln"
        log = io.StringIO()
        with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
            run_tree_pipeline(str(alignment), 9, "outgroup", str(self.base), threads=1, stop_step=9, **kwargs)
        return log.getvalue()

    def failed_step_8(self, java, **kwargs):
        """A step 8 that stops on a failed run; returns what it printed."""
        with self.assertRaises(SystemExit):
            self.run_step_8(java, **kwargs)
        return self.log.getvalue()

    def draw_trees(self):
        """The per-draw trees that are left, by name."""
        return sorted(path.name for path in self.trees.glob("*.nwk"))

    def test_a_start_with_neither_tree_option_runs_each_replicate_on_the_tree_of_its_own(self):
        # What every test of this class rests on. Per-draw trees in the folder say that the run was set up
        # with a tree per replicate, so a start at step 8 goes on with them, as --per-replicate-trees does,
        # and keeps the runs that are finished. On the full core-genome tree it would do them all again.
        java = fake_java()
        log = self.run_step_8(java)
        self.assertIn("Per-draw trees from an earlier run found; using them", log)
        self.assertEqual(java.tree_of, {f"{name}.fasta": (self.trees / f"{name}_tree.nwk").resolve()
                                        for name in ("full_core_genome", "sim_species_g1_t1")})

    def test_stops_and_keeps_the_inputs_when_ecosim_exits_0_without_results(self):
        with self.assertRaises(SystemExit) as stopped:
            self.run_step_8(fake_java(lambda name: None))
        self.assertEqual(stopped.exception.code, 1)
        self.assertEqual(len(list(self.fastas.glob("*.fasta"))), 2)
        self.assertEqual(len(self.draw_trees()), 2)  # a rerun at step 8 needs them as much as the FASTAs
        self.assertEqual(list(self.out.glob("*.xml")), [])

    def test_removes_the_rarefaction_fastas_once_every_run_has_a_result(self):
        self.run_step_8(fake_java())
        self.assertFalse(self.fastas.exists())
        self.assertFalse(self.trees.exists())
        self.assertEqual(len(list(self.out.glob("*_results.xml"))), 2)

    def test_stops_and_keeps_the_inputs_when_one_run_failed(self):
        # One surviving result used to be enough: the FASTAs were deleted and the run reported success.
        with self.assertRaises(SystemExit) as stopped:
            self.run_step_8(fake_java(only("sim_species_g1_t1.fasta")))
        self.assertEqual(stopped.exception.code, 1)
        self.assertEqual(len(list(self.fastas.glob("*.fasta"))), 2)
        self.assertEqual(len(self.draw_trees()), 2)
        self.assertEqual([path.name for path in self.out.glob("*_results.xml")], ["sim_species_g1_t1_results.xml"])

    def test_the_stop_names_step_9_as_the_way_on_when_a_run_keeps_failing(self):
        # A run that fails the same way each time (EcoSim's exception on some small trees, a draw without a
        # tree) made every --start-step 8 end in the same stop, and that was the only step the stop named.
        java = fake_java(only("full_core_genome.fasta"))
        self.assertIn("--start-step 9", self.failed_step_8(java))
        self.assertIn("--start-step 9", self.failed_step_8(java))  # the rerun it advises first fails again
        self.run_step_9()
        self.assertTrue((self.out / "ecotype_summary.csv").exists())

    def test_starting_at_step_9_after_the_stop_removes_the_inputs_step_8_kept(self):
        # Step 8 deletes them once every run has a result. Kept for a rerun, they were never deleted.
        self.failed_step_8(fake_java(only("full_core_genome.fasta")), keep=DEFAULT_KEEP - {"rerooted_tree"})
        self.run_step_9(keep=DEFAULT_KEEP - {"rerooted_tree"})
        self.assertFalse(self.fastas.exists())
        self.assertFalse(self.trees.exists())
        self.assertFalse((self.base / "rerooted_trees" / "core_gene_alignment.nwk").exists())

    def test_a_step_9_that_stops_leaves_the_inputs_for_the_rerun_it_asks_for(self):
        # The full core genome's run is the one that failed, and step 7 had set it up: step 9 stops.
        (self.out).mkdir()
        (self.out / "rarefaction_genes.csv").write_text("file,gene_count,trial,genes\nfull_core_genome,2,,a;b\n")
        self.failed_step_8(fake_java(only("sim_species_g1_t1.fasta")))
        with self.assertRaises(SystemExit):
            self.run_step_9()
        self.assertEqual(len(list(self.fastas.glob("*.fasta"))), 2)
        self.assertEqual(len(self.draw_trees()), 2)

    def test_a_replot_leaves_rarefaction_fastas_that_an_earlier_run_kept_on_request(self):
        self.run_step_8(fake_java(), keep=DEFAULT_KEEP | {"rarefaction"})
        self.run_step_9()
        self.assertEqual(len(list(self.fastas.glob("*.fasta"))), 2)
        self.assertEqual(len(self.draw_trees()), 2)

    def test_fastas_kept_on_request_stay_when_step_9_follows_a_failed_step_8(self):
        self.failed_step_8(fake_java(only("full_core_genome.fasta")), keep=DEFAULT_KEEP | {"rarefaction"})
        self.run_step_9()
        self.assertEqual(len(list(self.fastas.glob("*.fasta"))), 2)
        self.assertEqual(len(self.draw_trees()), 2)

    def test_a_step_8_that_succeeds_on_the_rerun_leaves_no_trace_of_the_stop(self):
        self.failed_step_8(fake_java(only("full_core_genome.fasta")))
        self.run_step_8(fake_java(), keep=DEFAULT_KEEP | {"rarefaction"})  # this time told to keep the FASTAs
        self.run_step_9()
        self.assertEqual(sorted(path.name for path in self.fastas.iterdir()),
                         ["full_core_genome.fasta", "sim_species_g1_t1.fasta"])
        self.assertEqual(self.draw_trees(), ["full_core_genome_tree.nwk", "sim_species_g1_t1_tree.nwk"])

    def test_gmyc_and_med_run_although_an_ecosim_run_failed(self):
        # Neither reads EcoSim's results, and both run in step 8 only: after the stop for a failed run no
        # later start ever got to them.
        sorted_fasta = (self.base / "pipeline_temp_core_gene_alignment" / "tree_rdy_fastas"
                        / "core_gene_alignment_sorted.fasta")
        sorted_fasta.parent.mkdir(parents=True)
        sorted_fasta.write_text(FASTA)
        with mock.patch.object(pipeline, "run_gmyc") as gmyc, mock.patch.object(pipeline, "run_med") as med:
            self.failed_step_8(fake_java(only("full_core_genome.fasta")), gmyc=True, med=True)
        gmyc.assert_called_once()
        med.assert_called_once()

    def test_the_stop_says_so_when_the_failed_run_is_the_full_core_genomes(self):
        # "--start-step 9 goes on without it" does not hold for this run: step 9 stops without its result.
        log = self.failed_step_8(fake_java(only("sim_species_g1_t1.fasta")))
        self.assertIn("full core genome run is among the failed", log)

    def test_the_stop_does_not_say_so_when_only_a_replicate_failed(self):
        log = self.failed_step_8(fake_java(only("full_core_genome.fasta")))
        self.assertNotIn("full core genome run is among the failed", log)

    def test_a_start_that_is_refused_deletes_nothing_of_the_earlier_run(self):
        # The earlier run's figures and its niche tables (which cost a Claude request to make again) went
        # before the refusals, although a refused step 8 replaces no EcoSim result. Nor does it replace the
        # replicates' numbers of ecotypes: the table, and the store a run on the shared tree makes it from.
        self.out.mkdir()
        kept = [self.out / "ecotype_plots" / "full_core_genome_results.png", self.out / "ecotype_niche_association.csv",
                self.out / "ecotype_support.csv", self.out / COUNTS_TABLE, self.out / STORE]
        kept[0].parent.mkdir()
        for path in kept:
            path.write_text("from the earlier run")
        # With what each one says: it is that refusal which is meant here, and not a stop further on.
        refusals = {"no jar": (dict(jar=self.base / "missing.jar"), "EcoSim jar not found"),
                    "no per-draw trees": (dict(shared_tree=False), "no per-draw rarefaction trees found")}
        set_aside = self.base / "per_draw_trees_set_aside"
        for case, (setting, said) in refusals.items():
            with self.subTest(case):
                if case == "no per-draw trees":
                    # A tree per replicate is asked for where none is left. Step 8 builds no trees, and on
                    # the full core-genome tree the run would not be the one that was asked for.
                    self.trees.rename(set_aside)
                java = fake_java()
                with self.assertRaises(SystemExit):
                    self.run_step_8(java, **setting)
                self.assertIn(said, self.log.getvalue())
                self.assertEqual(java.started, [])
                self.assertEqual([path.exists() for path in kept], [True, True, True, True, True])
        set_aside.rename(self.trees)
        self.run_step_8(fake_java())  # and a step 8 that does run EcoSim still clears them
        self.assertEqual([path.exists() for path in kept], [False, False, False, False, False])

    def test_a_rerun_at_step_8_repeats_only_the_run_that_failed(self):
        with self.assertRaises(SystemExit):
            self.run_step_8(fake_java(only("sim_species_g1_t1.fasta")))
        java = fake_java()
        self.run_step_8(java)
        self.assertEqual(java.started, ["full_core_genome.fasta"])
        self.assertEqual(len(list(self.out.glob("*_results.xml"))), 2)
        self.assertFalse(self.fastas.exists())
        self.assertFalse(self.trees.exists())

    def test_step_9_takes_each_replicates_number_of_ecotypes_from_its_result_file(self):
        # With a tree per replicate step 8 stores no replicates: each one is a result file in the folder, and
        # the table that the rarefaction figure is drawn from is made from those files.
        self.out.mkdir()
        write_manifest(self.out / "rarefaction_genes.csv", {1: [4]}, whole=(2, 10))  # as step 7 leaves it
        # Each result holds the tree EcoSim was given, and a replicate's own tree is not that of another.
        own = RESULT.replace("(b:0.1,c:0.1)", "(c:0.1,b:0.1)")
        self.assertNotEqual(own, RESULT)
        self.run_step_8(fake_java(lambda name: RESULT if name == "full_core_genome.fasta" else own))
        self.assertFalse((self.out / STORE).exists())
        log = self.run_step_9()
        with open(self.out / COUNTS_TABLE, newline="") as handle:
            table = list(csv.DictReader(handle))
        self.assertEqual([(row["file"], row["level"], row["gene_count"], row["trial"], row["ecotype_count"], row["fit"])
                          for row in table],
                         [("full_core_genome", "all", "2", "1", "2", "own_tree"),
                          ("sim_species_g1_t1", "1", "1", "1", "2", "own_tree")])
        self.assertIn("Ecotype numbers of 2 rarefaction replicate(s) saved to", log)


if __name__ == "__main__":
    unittest.main()
