"""Run from the repo root: python -m unittest steps.test_run_record"""
import json
import os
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
                mock.patch.object(pipeline, "collect_provenance", return_value={})):
            patch.start()
            self.addCleanup(patch.stop)

    def pipeline(self, *flags):
        work = str(self.work)  # also given as the Bakta database: the stand-in never opens it
        with mock.patch.object(sys, "argv", ["pipeline.py", "--species", "Test species", "--workdir", work,
                                             "--db", work, *flags]):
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
            # Step 4 only: a run through step 8 is refused before it starts where EcoSim's helpers are not built.
            self.pipeline("--start-step", "4", "--stop-step", "4", "--sample-size", "999")
        record = self.record()
        self.assertEqual(record["sample_size"], 6)
        self.assertEqual([(run["start_step"], run["sample_size"]) for run in record["invocations"]], [(4, 999)])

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
