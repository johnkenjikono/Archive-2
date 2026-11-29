"""Run from the repo root: python -m unittest steps.test_run_ecosim"""
import contextlib
import io
import os
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pipeline
from pipeline import run_tree_pipeline
from steps import run_ecosim
from steps.run_ecosim import run_ecosim_batch

FASTA = ">outgroup\nTTTTTTTTTT\n>a\nACGTACGTAC\n>b\nAAGTACGTAC\n>c\nACCTACGTAC\n"
TREE = "(outgroup:1,(a:0.1,(b:0.1,c:0.1):0.1):0.1);\n"
# A result as EcoSim 2.1.7 saves it, cut down to the elements the pipeline reads.
RESULT = f"""<?xml version="1.0" encoding="UTF-8"?>
<ecosim type="savefile" version="2.1.7+48b2499">
  <criterion value="3"/>
  <phylogeny size="4" length="10">
    <outgroup value="outgroup"/>
    <tree value="{TREE.strip()}"/>
  </phylogeny>
  <hillclimb>
    <result npop="2" omega="0.00747" sigma="0.15709" likelihood="0.017800"/>
  </hillclimb>
  <demarcation>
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
</ecosim>
"""


def fake_java(result_for=lambda fasta_name: RESULT, stdout="", stderr=""):
    """Stands in for `java -jar ecosim.jar`. Like EcoSim it exits 0 whether or not it saved a result:
    result_for(FASTA name) is the text written to the -o path, or None for a run that writes nothing."""
    def run(cmd, **_):
        args = dict(arg.split("=", 1) for arg in cmd if arg[:3] in ("-s=", "-p=", "-o="))
        text = result_for(Path(args["-s"]).name)
        if text is not None:
            Path(args["-o"]).write_text(text)
        return subprocess.CompletedProcess(cmd, 0, stdout=stdout, stderr=stderr)
    return run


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

    def run_batch(self, java):
        """Returns (what run_ecosim_batch returned, what it printed)."""
        log = io.StringIO()
        with mock.patch.object(run_ecosim.shutil, "which", return_value="/usr/bin/java"), \
                mock.patch.object(run_ecosim.subprocess, "run", side_effect=java), \
                contextlib.redirect_stdout(log):
            result = run_ecosim_batch(self.fastas, full_tree_path=self.tree, output_dir=self.out,
                                      ecosim_jar=str(self.jar))
        return result, log.getvalue()

    def test_exit_0_without_a_result_file_is_a_failure(self):
        # What EcoSim does when a helper in bin/ cannot start: a line on stdout, a stack trace, exit status 0.
        java = fake_java(lambda name: None, stdout="Program hillclimb is not executable or was not found!",
                         stderr='Exception in thread "Thread-0" java.lang.NullPointerException')
        succeeded, log = self.run_batch(java)
        self.assertEqual(succeeded, 0)
        self.assertIn("Failed: 1", log)
        self.assertIn("NullPointerException", log)
        self.assertNotIn("EcoSim output saved", log)

    def test_exit_0_with_a_complete_result_is_a_success(self):
        succeeded, log = self.run_batch(fake_java())
        self.assertEqual(succeeded, 1)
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
        succeeded, _ = self.run_batch(fake_java(lambda name: RESULT[:200]))
        self.assertEqual(succeeded, 0)
        self.assertFalse(self.xml.exists())


class Step8Test(unittest.TestCase):
    """Step 8 of run_tree_pipeline with only the java call replaced."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        # What steps 4-7 leave for step 8 in the default shared-tree mode.
        self.fastas = self.base / "rarefaction_fastas_core_gene_alignment"
        self.fastas.mkdir()
        for name in ("full_core_genome", "sim_species_g1_t1"):
            (self.fastas / f"{name}.fasta").write_text(FASTA)
        rooted = self.base / "rerooted_trees" / "core_gene_alignment.nwk"
        rooted.parent.mkdir()
        rooted.write_text(TREE)
        self.out = self.base / "ecosim_output_core_gene_alignment"
        self.jar = self.base / "ecosim.jar"
        self.jar.write_text("")

    def run_step_8(self, java):
        # From step 8 on the alignment path only names the folders, so it need not exist.
        alignment = self.base / "output_roary" / "results" / "core_gene_alignment.aln"
        with mock.patch.object(pipeline, "ECOSIM_JAR", str(self.jar)), \
                mock.patch.object(run_ecosim.shutil, "which", return_value="/usr/bin/java"), \
                mock.patch.object(run_ecosim.subprocess, "run", side_effect=java):
            run_tree_pipeline(str(alignment), 8, "outgroup", str(self.base), threads=1, stop_step=8)

    def test_stops_and_keeps_the_inputs_when_ecosim_exits_0_without_results(self):
        with self.assertRaises(SystemExit) as stopped:
            self.run_step_8(fake_java(lambda name: None))
        self.assertEqual(stopped.exception.code, 1)
        self.assertEqual(len(list(self.fastas.glob("*.fasta"))), 2)
        self.assertEqual(list(self.out.glob("*.xml")), [])

    def test_removes_the_rarefaction_fastas_once_every_run_has_a_result(self):
        self.run_step_8(fake_java())
        self.assertFalse(self.fastas.exists())
        self.assertEqual(len(list(self.out.glob("*_results.xml"))), 2)


if __name__ == "__main__":
    unittest.main()
