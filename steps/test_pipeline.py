"""Run from the repo root: python -m unittest steps.test_pipeline"""
import contextlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import unittest
import zipfile
from pathlib import Path
from unittest import mock

import pipeline
from steps.test_oversample import clone_map_members, fasta_ids, first_rows_tree, tree_leaves
from steps.test_rarefaction_counts import fake_ecosim

ALPHA = ["GCA_000000001.1", "GCA_000000002.1", "GCA_000000003.1"]
BETA = ["GCA_900000001.1", "GCA_900000002.1"]
RATE_LIMITED = "Error: [gateway] 429 Too Many Requests"


class FakeTools:
    """Stands in for the external programs behind subprocess.run, so that none of them is started.

    `datasets summary` lists the assemblies given here for a taxon (with --reference, its reference genome
    if `references` names one), and `datasets download` writes a zip laid out like NCBI's for the accessions
    it is asked for. `bakta` writes an empty .gff3 for its genome,
    and Panaroo (run through steps/panaroo_patched.py) writes a core alignment of two genes with one row
    per .gff3, no two rows alike, and the genes' coordinates beside it. Every other program is "not installed".
    """

    def __init__(self, assemblies=None):
        self.assemblies = assemblies or {}  # {taxon: [accession, ...]}
        self.references = {}                # {taxon: the accession of its RefSeq reference genome}
        self.lookup_failures = []           # stderr of `datasets summary` calls that exit 1, one per call
        self.lookups = 0                    # `datasets summary` calls made
        self.corrupt = set()                # accessions whose genome is damaged inside the zip
        self.withheld = set()               # requested accessions the zip leaves out
        self.filed_as = {}                  # requested accession -> the accession the zip files it under
        self.bakta_failures = set()         # genomes Bakta exits 1 on
        self.annotated = []                 # genomes Bakta was run on
        self.panaroo_genomes = None         # genomes Panaroo was given, in order

    def __call__(self, cmd, check=False, cwd=None, **kwargs):
        cmd = [str(part) for part in cmd]
        if cmd[0] == "datasets":
            code, out, err = self.summary(cmd) if cmd[1] == "summary" else self.download(cmd)
        elif cmd[0] == "bakta":
            code, out, err = self.bakta(cmd)
        elif cmd[1:2] and cmd[1].endswith("panaroo_patched.py"):
            code, out, err = self.panaroo(cmd, cwd)
        else:
            raise FileNotFoundError(cmd[0])
        if check and code:
            raise subprocess.CalledProcessError(code, cmd, output=out, stderr=err)
        return subprocess.CompletedProcess(cmd, code, out, err)

    def bakta(self, cmd):
        prefix = cmd[cmd.index("--prefix") + 1]
        self.annotated.append(prefix)
        if prefix in self.bakta_failures:
            return 1, "", ""
        (Path(cmd[cmd.index("--output") + 1]) / f"{prefix}.gff3").write_text("")
        return 0, "", ""

    def panaroo(self, cmd, cwd):
        self.panaroo_genomes = [Path(gff).stem for gff in cmd[cmd.index("-i") + 1:cmd.index("-o")]]
        results = Path(cwd or ".") / cmd[cmd.index("-o") + 1]
        rows = ((genome, "".join("ACGT"[i >> shift & 3] for shift in range(0, 12, 2)) * 2)  # i in base 4, twice
                for i, genome in enumerate(self.panaroo_genomes))
        (results / "core_gene_alignment.aln").write_text("".join(f">{genome}\n{seq}\n" for genome, seq in rows))
        (results / "core_alignment_header.embl").write_text(
            "FT   feature         1..6\nFT                   /label=geneA.aln\n"
            "FT   feature         7..12\nFT                   /label=geneB.aln\n")
        return 0, "", ""

    def summary(self, cmd):
        self.lookups += 1
        if self.lookup_failures:
            return 1, "", self.lookup_failures.pop(0)
        taxon = cmd[cmd.index("taxon") + 1]
        if "--reference" in cmd and taxon in self.references:
            return 0, json.dumps({"accession": self.references[taxon], "organism": {"organism_name": taxon},
                                  "assembly_info": {"refseq_category": "reference genome"}}) + "\n", ""
        return 0, "".join(json.dumps({"accession": a}) + "\n" for a in self.assemblies.get(taxon, [])), ""

    def download(self, cmd):
        zip_path = Path(cmd[cmd.index("--filename") + 1])
        requested = Path(cmd[cmd.index("--inputfile") + 1]).read_text().split()
        with zipfile.ZipFile(zip_path, "w") as archive:
            for accession in (self.filed_as.get(a, a) for a in requested if a not in self.withheld):
                archive.writestr(f"ncbi_dataset/data/{accession}/{accession}_ASM1v1_genomic.fna",
                                 f">{accession}\nACGT\n")
        for accession in self.corrupt:  # one changed base, so the genome no longer matches its checksum
            zip_path.write_bytes(zip_path.read_bytes().replace(f">{accession}\nACGT".encode(),
                                                               f">{accession}\nACGA".encode(), 1))
        return 0, "", ""


def run_main(*argv):
    """pipeline.main() as the command line runs it; returns (exit status, everything it printed).
    The tool-version probes behind run_parameters.json are skipped, so no external program is started."""
    out = io.StringIO()
    with mock.patch.object(sys, "argv", ["pipeline.py", *map(str, argv)]), \
            mock.patch.object(pipeline, "collect_provenance", return_value={}), \
            mock.patch.object(pipeline, "find_fasttree_executable", return_value="veryfasttree"), \
            mock.patch.object(pipeline, "double_precision_route", return_value="flag"), \
            contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        try:
            pipeline.main()
            code = 0
        except SystemExit as exc:
            code = exc.code if isinstance(exc.code, int) else int(exc.code is not None)
    return code, out.getvalue()


class CsvBatchTest(unittest.TestCase):
    """--csv-file: every row is attempted, and the exit status says whether all of them ran."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.csv = self.work / "species.csv"
        self.csv.write_text("Species Name,Genomes,Notes,Outgroup\nFake alpha,,,\nFake beta,,,\n")

    def batch(self, *flags):
        return run_main("--csv-file", self.csv, "--workdir", self.work, *flags)

    def test_failed_rows_give_a_nonzero_exit_status(self):
        # Step 3 in an empty species folder stops at "No GFF3 files": a real failed row, without NCBI or Bakta.
        # Step 3 only: a run through step 8 is refused before any row where EcoSim's helpers are not built.
        code, out = self.batch("--start-step", 3, "--stop-step", 3)
        self.assertIn("Succeeded: 0, Failed: 2", out)
        self.assertEqual(code, 1)

    def test_one_failed_row_is_enough_and_the_other_rows_still_run(self):
        (self.work / "Fake_alpha").write_text("")  # a file where the species folder belongs: that row raises
        code, out = self.batch("--setup-only")
        self.assertIn("Succeeded: 1, Failed: 1", out)
        self.assertTrue((self.work / "Fake_beta" / "input").is_dir())
        self.assertEqual(code, 1)

    def test_a_batch_without_failures_exits_zero(self):
        code, out = self.batch("--setup-only")
        self.assertIn("Succeeded: 2, Failed: 0", out)
        self.assertEqual(code, 0)


class DownloadScratchTest(unittest.TestCase):
    """Step 1 unpacks NCBI's zip where no other run, finished or not, can leave or find genomes."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name) / "work"
        # The window starts pipeline.py in the repository folder whatever the working directory is,
        # so every species used to be unpacked in that one folder.
        self.launch_dir = Path(tmp.name) / "launch_dir"
        self.launch_dir.mkdir()
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(self.launch_dir)
        self.tools = FakeTools({"Fake alpha": ALPHA, "Fake beta": BETA})
        patcher = mock.patch.object(subprocess, "run", self.tools)
        patcher.start()
        self.addCleanup(patcher.stop)

    def download(self, species):
        """Real step 1 for one species; returns the genome files its input/ then holds."""
        input_dir = self.work / species.replace(" ", "_") / "input"
        with contextlib.redirect_stdout(io.StringIO()):
            pipeline.process_species_genome(species, 10, str(input_dir))
        return sorted(path.name for path in input_dir.iterdir())

    def test_a_leftover_in_the_launch_folder_is_not_taken_as_this_species(self):
        # What a run killed during extraction used to leave behind.
        leftover = self.launch_dir / "temp_ext" / "ncbi_dataset" / "data" / ALPHA[0] / f"{ALPHA[0]}_ASM1v1_genomic.fna"
        leftover.parent.mkdir(parents=True)
        leftover.write_text(f">{ALPHA[0]}\nACGT\n")
        self.assertEqual(self.download("Fake beta"), [f"{a}.fna" for a in BETA])
        self.assertTrue(leftover.exists())
        self.assertEqual(os.listdir(self.launch_dir), ["temp_ext"])  # and no zip beside it

    def test_a_download_folder_left_by_a_stopped_run_is_removed(self):
        # A run ended by a signal (the window's Stop button, a preempted container) never removes its own,
        # and on Modal the species folder is the results volume.
        species = self.work / "Fake_alpha"
        left = species / "download_abc12345"
        (left / "temp_ext").mkdir(parents=True)
        (left / "genomes.zip").write_text("partial")
        not_ours = species / "download_notes"  # holds something this step never writes, so it is left alone
        not_ours.mkdir()
        (not_ours / "readme.txt").write_text("someone's own")
        self.download("Fake alpha")
        self.assertFalse(left.exists())
        self.assertTrue((not_ours / "readme.txt").exists())

    def test_a_failed_extraction_leaves_nothing_for_the_next_species(self):
        self.tools.corrupt = {ALPHA[2]}  # extraction stops at the damaged genome, after the first two
        with self.assertRaises(zipfile.BadZipFile):
            self.download("Fake alpha")
        self.assertEqual(self.download("Fake beta"), [f"{a}.fna" for a in BETA])
        self.assertEqual(os.listdir(self.launch_dir), [])
        folders = [path.name for path in (self.work / "Fake_alpha").iterdir() if path.is_dir()]
        self.assertEqual(folders, ["input"])  # the folder it unpacked in is gone


class DownloadCheckTest(unittest.TestCase):
    """Step 1 compares the genomes NCBI's zip held with the assemblies it asked for."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.input = Path(tmp.name) / "Fake_alpha" / "input"
        self.tools = FakeTools({"Fake alpha": ALPHA})
        patcher = mock.patch.object(subprocess, "run", self.tools)
        patcher.start()
        self.addCleanup(patcher.stop)

    def download(self):
        """Real step 1; returns what it printed."""
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
            pipeline.process_species_genome("Fake alpha", 10, str(self.input))
        return out.getvalue()

    def test_assemblies_missing_from_the_download_are_named(self):
        self.tools.withheld = {ALPHA[1]}
        self.assertIn(f"1 of the 3 requested assemblies did not arrive: {ALPHA[1]}", self.download())
        self.assertEqual(sorted(path.name for path in self.input.iterdir()), [f"{ALPHA[0]}.fna", f"{ALPHA[2]}.fna"])

    def test_a_download_with_none_of_the_assemblies_stops_the_run(self):
        self.tools.withheld = set(ALPHA)
        with self.assertRaises(SystemExit) as stop:
            self.download()
        self.assertEqual(stop.exception.code, 1)

    def test_the_refseq_copy_of_a_requested_assembly_is_not_missing(self):
        self.tools.filed_as = {ALPHA[0]: "GCF_" + ALPHA[0][4:]}  # GCA_x and GCF_x are one assembly
        self.assertNotIn("did not arrive", self.download())


class GenomeCapTest(unittest.TestCase):
    """The cap on genomes annotated and clustered is this run's own download count (230 + the outgroup
    by default), so it binds only a run that downloads. A local genome folder, or a resume that does not
    repeat --sample-size, used to lose every genome past the first 231 by file name."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.species = self.work / "Test_species"
        self.genomes = [f"GCA_{i:09d}.1" for i in range(1, 241)]
        self.tools = FakeTools({"Test species": ["GCA_900000001.1", "GCA_900000002.1"]})
        for patcher in (mock.patch.object(subprocess, "run", self.tools),
                        mock.patch.object(pipeline.shutil, "which", return_value="datasets")):
            patcher.start()
            self.addCleanup(patcher.stop)

    def pipeline(self, *flags):
        code, out = run_main("--species", "Test species", "--workdir", self.work, "--no-auto-outgroup", *flags)
        self.assertEqual(code, 0, out)

    def seed_input(self):
        (self.species / "input").mkdir(parents=True)
        for name in self.genomes:
            (self.species / "input" / f"{name}.fna").write_text(f">{name}\nACGT\n")

    def test_start_at_step_2_annotates_every_genome_present(self):
        self.seed_input()
        self.pipeline("--start-step", 2, "--stop-step", 2, "--db", self.work)
        self.assertEqual(sorted(self.tools.annotated), self.genomes)

    def test_start_at_step_3_gives_panaroo_every_annotation(self):
        for name in self.genomes:
            (self.species / "intermediate_bakta" / name).mkdir(parents=True)
            (self.species / "intermediate_bakta" / name / f"{name}.gff3").write_text("")
        self.pipeline("--start-step", 3, "--stop-step", 3)
        self.assertEqual(self.tools.panaroo_genomes, self.genomes)

    def test_a_run_that_downloads_keeps_its_cap(self):
        self.seed_input()  # genomes an earlier run left in input/, beside the two this run downloads
        self.pipeline("--sample-size", 2, "--oversample", 0, "--stop-step", 2, "--db", self.work)
        self.assertEqual(len(self.tools.annotated), pipeline.MAX_GFF_FILES)  # the cap itself, not a smaller cut

    def past_the_tree_limit(self, *flags):
        """Steps 2 to 8 on a folder of 301 genomes, one more than the tree builder takes, with EcoSim stood in
        for. Returns the two stand-ins: the first notes what step 8 gave EcoSim on the one tree, the second
        what it gave the stock runner, which only a run with a tree per replicate calls."""
        self.genomes = [f"GCA_{i:09d}.1" for i in range(1, 302)]
        self.seed_input()
        # A run through step 8 is refused without EcoSim's helper folder and its jar, which not every machine has.
        (self.work / "ecosim" / "bin").mkdir(parents=True)
        (self.work / "ecosim.jar").write_text("")
        with mock.patch.object(pipeline, "make_trees_batch", side_effect=first_rows_tree), \
                mock.patch.object(pipeline, "ECOSIM_JAR", str(self.work / "ecosim.jar")), \
                mock.patch.object(pipeline, "ECOSIM_DIR", str(self.work / "ecosim")), \
                mock.patch.object(pipeline, "run_ecosim_batch", return_value=(2, 0)) as stock_runner, \
                fake_ecosim() as ecosim:
            # --keep rarefaction: step 8 then leaves what it gave EcoSim, for the tests to read.
            self.pipeline("--start-step", 2, "--stop-step", 8, "--db", self.work, "--outgroup-id", self.genomes[0],
                          "--gene-counts", 1, "--replicates", 1, "--keep", "rarefaction", *flags)
        self.assertEqual(self.tools.panaroo_genomes, self.genomes)  # every genome is still annotated and clustered
        return ecosim, stock_runner

    def test_a_genome_folder_past_the_tree_limit_gives_ecosim_the_genomes_in_its_tree(self):
        # Without the cap of 231 such a folder reaches the tree builder, which takes the first 300 rows. The
        # 301st genome stayed in EcoSim's inputs and in the clone map, and would have got no ecotype.
        ecosim, stock_runner = self.past_the_tree_limit()
        (names, rooted), = ecosim.prepared  # what step 8 gave EcoSim: the genome list, and the tree once
        self.assertTrue(rooted.samefile(self.species / "rerooted_trees" / "Test species.nwk"))
        tree = tree_leaves(rooted)
        self.assertEqual(len(tree), pipeline.TREE_SEQ_CAP)
        self.assertIn(self.genomes[0], tree)
        self.assertEqual(sorted(fasta_ids(names)), tree)
        clone_map = self.species / "ecosim_output_core_gene_alignment" / "clone_groups.csv"
        self.assertEqual(sorted(clone_map_members(clone_map)), tree)
        stock_runner.assert_not_called()

    def test_with_a_tree_per_replicate_a_folder_past_the_tree_limit_gives_ecosim_the_genomes_in_its_trees(self):
        # In this mode step 7 still writes the FASTAs for EcoSim, the full core genome's among them, and step 7b
        # builds a tree on each: the 301st genome stayed in every one of those FASTAs and was in no tree.
        ecosim, stock_runner = self.past_the_tree_limit("--per-replicate-trees")
        given = stock_runner.call_args.kwargs  # the folders of FASTAs and of trees that step 8 hands the runner
        tree = tree_leaves(self.species / "rerooted_trees" / "Test species.nwk")
        self.assertEqual(len(tree), pipeline.TREE_SEQ_CAP)
        self.assertIn(self.genomes[0], tree)
        fastas = sorted(Path(given["fasta_dir"]).glob("*.fasta"))
        self.assertEqual([fasta.stem for fasta in fastas], ["full_core_genome", "sim_species_g1_t1"])
        for fasta in fastas:
            with self.subTest(fasta=fasta.stem):
                self.assertEqual(sorted(fasta_ids(fasta)), tree)
                self.assertEqual(tree_leaves(Path(given["tree_dir"]) / f"{fasta.stem}_tree.nwk"), tree)
        clone_map = self.species / "ecosim_output_core_gene_alignment" / "clone_groups.csv"
        self.assertEqual(sorted(clone_map_members(clone_map)), tree)
        self.assertEqual(ecosim.prepared, [])  # and nothing was run on the one tree


class AnnotationFailureTest(unittest.TestCase):
    """Step 2 stops, with the genomes still on disk, when Bakta fails on the outgroup or on every genome.
    Any other failed genomes are named and the run goes on without them, as the oversample allows for."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.input = self.work / "Fake_alpha" / "input"
        self.input.mkdir(parents=True)
        self.genomes = [f"GCA_{i:09d}.1" for i in range(1, 21)]
        for name in self.genomes:
            (self.input / f"{name}.fna").write_text(f">{name}\nACGT\n")
        self.tools = FakeTools()
        patcher = mock.patch.object(subprocess, "run", self.tools)
        patcher.start()
        self.addCleanup(patcher.stop)

    def pipeline(self, *flags):
        return run_main("--species", "Fake alpha", "--workdir", self.work, "--start-step", 2, "--db", self.work, *flags)

    def genomes_on_disk(self):
        return sorted(path.name for path in self.input.iterdir()) if self.input.exists() else []

    def test_a_failed_outgroup_stops_step_2_and_the_rerun_annotates_only_the_outgroup(self):
        flags = ("--outgroup", "GCF_900000001.1", "--stop-step", 3)
        self.tools.bakta_failures = {"outgroup"}
        code, out = self.pipeline(*flags)
        self.assertEqual(code, 1, out)
        self.assertIsNone(self.tools.panaroo_genomes)  # it used to surface at step 6, after Panaroo and the tree
        self.assertEqual(self.genomes_on_disk(), [*(f"{g}.fna" for g in self.genomes), "outgroup.fna"])

        self.tools.bakta_failures, self.tools.annotated = set(), []
        code, out = self.pipeline(*flags)
        self.assertEqual(code, 0, out)
        self.assertEqual(self.tools.annotated, ["outgroup"])
        self.assertEqual(self.tools.panaroo_genomes, ["outgroup", *self.genomes])

    def test_the_stop_says_how_to_go_on_when_the_outgroup_cannot_be_annotated_at_all(self):
        # Fixing the cause is not always possible, and the genome stays in input/: the same start at step 2
        # then ends in the same stop each time, with or without --no-auto-outgroup.
        self.tools.bakta_failures = {"outgroup"}
        code, out = self.pipeline("--outgroup", "GCF_900000001.1", "--stop-step", 3)
        self.assertEqual(code, 1, out)
        self.assertIn("another with --outgroup", out)
        self.assertIn("--no-auto-outgroup", out)
        code, out = self.pipeline("--no-auto-outgroup", "--stop-step", 3)
        self.assertEqual(code, 1, out)
        # The way on without an outgroup that the message gives.
        self.assertIn(str(self.input / "outgroup.fna"), out)
        (self.input / "outgroup.fna").unlink()
        code, out = self.pipeline("--no-auto-outgroup", "--stop-step", 3)
        self.assertEqual(code, 0, out)
        self.assertEqual(self.tools.panaroo_genomes, self.genomes)

    def test_the_rerun_the_stop_advises_does_not_draw_the_sample_again(self):
        # The advice was to rerun the same command. That repeats step 1, whose draw changes with NCBI's list,
        # and a new draw joins the genomes this stop keeps in input/: Panaroo was then given both.
        shutil.rmtree(self.input)  # this run downloads its own sample
        listed = [f"GCA_{i:09d}.1" for i in range(101, 131)]
        self.tools.assemblies = {"Fake alpha": listed}
        command = ("--species", "Fake alpha", "--workdir", self.work, "--db", self.work, "--sample-size", 6,
                   "--oversample", 0, "--outgroup", "GCF_900000001.1", "--stop-step", 3)
        self.tools.bakta_failures = {"outgroup"}
        with mock.patch.object(pipeline.shutil, "which", return_value="datasets"):
            code, out = run_main(*command)
        self.assertEqual(code, 1, out)
        drawn = sorted(path.stem for path in self.input.glob("GCA_*.fna"))
        self.assertEqual(len(drawn), 6)
        self.assertIn("--start-step 2", out)
        self.assertNotIn("rerun the same command", out)

        self.tools.assemblies["Fake alpha"] = ["GCA_000000001.1", *listed]  # one more assembly is listed by now
        self.tools.bakta_failures, lookups = set(), self.tools.lookups
        code, out = run_main(*command, "--start-step", 2)
        self.assertEqual(code, 0, out)
        self.assertEqual(self.tools.lookups, lookups)  # NCBI's list was not read again
        self.assertEqual(self.tools.panaroo_genomes, ["outgroup", *drawn])

    def test_every_genome_failing_stops_with_the_genomes_kept(self):
        # What a wrong --db does. The downloads used to be deleted before the run noticed.
        self.tools.bakta_failures = set(self.genomes)
        code, out = self.pipeline("--no-auto-outgroup", "--stop-step", 2)
        self.assertEqual(code, 1, out)
        self.assertEqual(self.genomes_on_disk(), [f"{g}.fna" for g in self.genomes])

    def test_a_failed_genome_is_named_and_the_run_goes_on(self):
        self.tools.bakta_failures = {self.genomes[6]}
        code, out = self.pipeline("--no-auto-outgroup", "--stop-step", 2)
        self.assertEqual(code, 0, out)
        self.assertIn(f"Bakta failed on 1/20 genome(s): {self.genomes[6]}.fna", out)

    def test_one_failed_genome_does_not_stop_a_small_run(self):
        # A share of the genomes as the limit ended a run of nine or fewer on its first failed annotation,
        # and a genome Bakta cannot annotate at all then stopped every rerun the same way.
        for count in (7, 9):
            with self.subTest(genomes=count):
                shutil.rmtree(self.input, ignore_errors=True)  # a run that gets past step 2 deletes it
                self.input.mkdir()
                for name in self.genomes[:count]:
                    (self.input / f"{name}.fna").write_text(f">{name}\nACGT\n")
                self.tools.bakta_failures, self.tools.panaroo_genomes = {self.genomes[2]}, None
                code, out = self.pipeline("--no-auto-outgroup", "--stop-step", 3)
                self.assertEqual(code, 0, out)
                self.assertEqual(self.tools.panaroo_genomes, [g for g in self.genomes[:count] if g != self.genomes[2]])

    def test_several_failed_genomes_are_named_and_the_run_goes_on(self):
        # How many failed genomes are too many is not settled; only the outgroup and a total failure stop the run.
        failing = self.genomes[:5]
        self.tools.bakta_failures = set(failing)
        code, out = self.pipeline("--no-auto-outgroup", "--stop-step", 3)
        self.assertEqual(code, 0, out)
        self.assertIn(f"Bakta failed on 5/20 genome(s): {', '.join(f'{g}.fna' for g in failing)}", out)
        self.assertEqual(self.tools.panaroo_genomes, self.genomes[5:])


class LookupFailureTest(unittest.TestCase):
    """When NCBI cannot be asked, the run says so instead of acting on "nothing found"."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.tools = FakeTools({"Fake alpha": ALPHA})
        for patcher in (mock.patch.object(subprocess, "run", self.tools),
                        mock.patch.object(pipeline.shutil, "which", return_value="datasets"),
                        mock.patch.object(time, "sleep")):  # the waits between attempts
            patcher.start()
            self.addCleanup(patcher.stop)

    def pipeline(self, *flags):
        return run_main("--species", "Fake alpha", "--workdir", self.work, *flags)

    def seed_alignment(self):
        """A core alignment for step 4; returns where step 4 writes it with the root first."""
        results = self.work / "Fake_alpha" / "output_roary" / "results"
        results.mkdir(parents=True)
        (results / "core_gene_alignment.aln").write_text(
            "".join(f">{name}\n{seq}\n" for name, seq in zip(ALPHA, ("AAAAAAAA", "CCCCCCCC", "GGGGGGGG"))))
        (results / "core_alignment_header.embl").write_text("")
        return (self.work / "Fake_alpha" / "pipeline_temp_core_gene_alignment" / "tree_rdy_fastas"
                / "core_gene_alignment_sorted.fasta")

    def test_step_1_reports_a_failed_lookup_and_not_a_species_without_assemblies(self):
        self.tools.lookup_failures = [RATE_LIMITED] * 10
        code, out = self.pipeline("--stop-step", 1)
        self.assertEqual(code, 1)
        self.assertIn("429 Too Many Requests", out)
        self.assertNotIn("No chromosome/complete assemblies found", out)

    def test_step_1_tries_a_failed_lookup_again(self):
        self.tools.lookup_failures = [RATE_LIMITED]
        code, out = self.pipeline("--stop-step", 1)
        self.assertEqual(code, 0, out)
        self.assertEqual(sorted(path.name for path in (self.work / "Fake_alpha" / "input").iterdir()),
                         [f"{a}.fna" for a in ALPHA])

    def test_step_1_still_reports_a_name_ncbi_does_not_know_as_no_assemblies(self):
        self.tools.lookup_failures = ["Error: The taxonomy name 'Fake alpha' is not a recognized NCBI Taxonomy name."]
        code, out = self.pipeline("--stop-step", 1)
        self.assertEqual(code, 1)
        self.assertIn("No chromosome/complete assemblies found for Fake alpha", out)
        self.assertEqual(self.tools.lookups, 1)

    def test_a_failed_type_strain_lookup_stops_before_step_4_roots_on_another_genome(self):
        sorted_fasta = self.seed_alignment()
        self.tools.lookup_failures = [RATE_LIMITED] * 10
        code, out = self.pipeline("--start-step", 4, "--stop-step", 4, "--no-auto-outgroup")
        self.assertEqual(code, 1, out)
        self.assertIn("429 Too Many Requests", out)
        self.assertFalse(sorted_fasta.exists())

    def test_a_species_without_a_reference_genome_still_roots_on_the_largest_accession(self):
        sorted_fasta = self.seed_alignment()
        self.tools.assemblies = {}  # the lookup works and finds nothing
        code, out = self.pipeline("--start-step", 4, "--stop-step", 4, "--no-auto-outgroup")
        self.assertEqual(code, 0, out)
        self.assertEqual(sorted_fasta.read_text().split()[0], f">{ALPHA[-1]}")

    def test_a_failed_type_strain_lookup_does_not_stop_a_resume_after_step_4(self):
        # From step 5 on the root is the record step 4 already put first, so the run can go on.
        self.tools.lookup_failures = [RATE_LIMITED] * 10
        code, out = self.pipeline("--start-step", 9, "--stop-step", 9, "--no-auto-outgroup")
        self.assertIn("429 Too Many Requests", out)
        self.assertIn("Starting Tree Pipeline", out)

    def test_a_resume_without_the_alignment_still_takes_the_type_strain_as_the_root(self):
        # Steps 8 to 10 run without the alignment, which a finished run deletes. The reference genome cannot
        # be looked for among its rows then, and opening it all the same ended the run in FileNotFoundError.
        self.tools.references = {"Fake alpha": ALPHA[0]}
        # The summary is all that such a run leaves of EcoSim's results once they are discarded; step 9 does
        # not go on in a folder with neither a result nor its summary (step 8 has not finished there).
        finished = self.work / "Fake_alpha" / "ecosim_output_core_gene_alignment"
        finished.mkdir(parents=True)
        (finished / "ecotype_summary.csv").write_text("file,ecotype_count\nfull_core_genome_results.xml,2\n")
        for step in (9, 10):
            with self.subTest(start_step=step):
                code, out = self.pipeline("--start-step", step, "--stop-step", step, "--no-auto-outgroup")
                self.assertEqual(code, 0, out)
                self.assertIn(f"using typestrain Fake alpha ({ALPHA[0]})", out)

    def test_a_failed_lookup_of_an_outgroup_species_is_reported(self):
        self.tools.lookup_failures = [RATE_LIMITED] * 10
        code, out = self.pipeline("--start-step", 2, "--stop-step", 2, "--outgroup", "Fake beta", "--db", self.work)
        self.assertEqual(code, 1)
        self.assertIn("429 Too Many Requests", out)


if __name__ == "__main__":
    unittest.main()
