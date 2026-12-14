"""Run from the repo root: python -m unittest steps.test_readme
What README.md and the scripts' usage notes tell people to do, checked against the code they describe.
The modal package, java, EcoSim and the NCBI datasets tool are replaced by stand-ins, so nothing here needs them.
One test runs the interactive page's script under Node and is skipped where Node is not installed."""
import argparse
import contextlib
import csv
import hashlib
import importlib
import importlib.util
import inspect
import io
import json
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
import types
import unittest
import zipfile
from pathlib import Path
from unittest import mock

import pipeline  # (modal_app's batch entrypoint imports it too; loaded here so the modal stand-in never unloads it)
from steps import rarefaction, rarefaction_counts, visualize_ecotypes
from steps.ecosim_steps import DRIVER, EcoSimSteps, EcoSimStepsError
from steps.interactive_tree import write_interactive_tree
from steps.outputs import ALWAYS_KEPT, DEFAULT_KEEP, KEEP_ITEMS
from steps.parsing import FULL_CORE_XML, WHOLE_CORE_SUPPORT
from steps.rarefaction import DEFAULT_GENE_COUNTS, DEFAULT_REPLICATES, FULL_CORE_NAME, NAMES_FASTA, plan_rarefaction
from steps.rarefaction_counts import (ALL_GENES, COUNT_COLUMNS, COUNTS_TABLE, EXTRA_TRIES, HELPER_PROGRAMS, MADE_FROM,
                                      STORE, helper_not_started, marks_a_chosen_replicate, read_manifest, read_store,
                                      replicate_plan)
from steps.test_preflight import RWithoutFastbaps, Tools, refusal, run_main, run_with_java, step_7_outputs
from steps.test_rarefaction_counts import FakeEcoSimSteps, two_ecotypes
from steps.visualize_ecotypes import (COUNTS_FIGURE, COUNTS_FIGURE_MAX_WIDTH, METHOD_NAMES, load_rarefaction_counts,
                                      plot_rarefaction_counts)

REPO = Path(__file__).resolve().parent.parent
README = (REPO / "README.md").read_text(encoding="utf-8")
QUICKSTART = (REPO / "QUICKSTART.md").read_text(encoding="utf-8")
# The tables step 9 makes by comparing every replicate with the species' result.
COMPARISON_TABLES = ("rarefaction_comparison.csv", "rarefaction_by_gene_count.csv", "ecotype_support.csv")


def saved_by_a_spreadsheet_program(table):
    """The bytes of a table of the pipeline as a spreadsheet program saves it again as UTF-8 CSV: with a
    byte-order mark before the first column's name, and TRUE and FALSE for True and False."""
    return b"\xef\xbb\xbf" + table.replace(b"True", b"TRUE").replace(b"False", b"FALSE")


def section(heading):
    """The README text under one heading, up to the next heading of the same or a higher level."""
    level = len(heading) - len(heading.lstrip("#"))
    lines = README.splitlines()
    start = lines.index(heading)
    end, fenced = start + 1, False
    while end < len(lines):
        if lines[end].startswith("```"):
            fenced = not fenced  # a "# comment" inside a code block is not a heading
        elif not fenced and re.match(rf"#{{1,{level}}} ", lines[end]):
            break
        end += 1
    return "\n".join(lines[start:end]) + "\n"


def documented_command(script):
    """The arguments the README gives a standalone script under "Running steps on their own", [optional] ones included."""
    lines = section("## Running steps on their own").splitlines()
    at = next(i for i, line in enumerate(lines) if line.startswith(f"python {script} "))
    command = lines[at]
    while command.endswith("\\"):
        at += 1
        command = command[:-1] + lines[at]
    return command.replace("[", " ").replace("]", " ").split()[2:]


def option_entry(option):
    """What the README's option list says of one option: its line and the indented lines that continue it."""
    lines = section("### All options").splitlines()
    at = next(i for i, line in enumerate(lines) if re.match(rf"\s+(?:-\w, )?{re.escape(option)}(?!\S)", line))
    end = at + 1
    while end < len(lines) and re.match(r" {10,}\S", lines[end]):
        end += 1
    return " ".join(line.strip() for line in lines[at:end])


def step_row(step):
    """The row of one step in the README's table of steps."""
    return next(line for line in section("## How the pipeline works").splitlines() if line.startswith(f"| {step} | "))


def troubleshooting_row(mark):
    """(the messages quoted in its first cell, the whole row) of the troubleshooting row that holds `mark`."""
    row = next(line for line in section("## Troubleshooting").splitlines() if line.startswith("| ") and mark in line)
    return re.findall(r"`([^`]+)`", row.split("|")[1]), row


def toy_core_alignment(folder, name="sorted.fasta", genomes=None):
    """A core alignment of two genes (in three genomes, unless others are given as {name: ten bases}), and
    Panaroo's gene coordinates for it. Returns both paths."""
    genomes = genomes or {"outgroup": "TTTTTTTTTT", "a": "ACGTACGTAC", "b": "AAGTACGTAC"}
    alignment, header = Path(folder, name), Path(folder, "core_alignment_header.embl")
    alignment.write_text("".join(f">{genome}\n{sequence}\n" for genome, sequence in genomes.items()))
    header.write_text("FT   feature         1..4\nFT                   /label=geneA.aln\n"
                      "FT   feature         5..10\nFT                   /label=geneB.aln\n")
    return alignment, header


def no_result(length, names):
    """An answer for FakeEcoSimSteps: EcoSim fails on every run."""
    return None


def no_result_for_the_whole_core_genome(length, names):
    """An answer for FakeEcoSimSteps: EcoSim fails on the toy species' whole core genome (ten bases) only."""
    return None if length == 10 else two_ecotypes(length, names)


class UnreadableTree(FakeEcoSimSteps):
    """A stand-in for an EcoSim that cannot read the tree it is given, so that it runs no replicate."""

    def prepare(self, fasta, tree, output, threads=1, timeout=None):
        return False, "EcoSimSteps failed: the tree could not be read\n"


class Saying(FakeEcoSimSteps):
    """A stand-in for an EcoSim that gives no result for the replicates whose file name `failing` (a regular
    expression) is found in, and that printed `said` on each such run. `said` may be an exception instead,
    which the run then ends in (KeyboardInterrupt: Ctrl-C while that replicate is in EcoSim). The other
    replicates are answered as FakeEcoSimSteps answers them."""

    def __init__(self, failing, said):
        super().__init__()
        self.failing, self.said = failing, said

    def run(self, mode, project, output, threads=1, timeout=None):
        if not re.search(self.failing, Path(project).name):
            return super().run(mode, project, output, threads, timeout)
        self.runs.append((mode, Path(project).name, None))
        if isinstance(self.said, BaseException):
            raise self.said
        return False, self.said


# What EcoSim prints for a run whose hill-climb program is not in its bin/ folder, or may not be executed.
HELPER_NOT_STARTED = "Running hillclimbing...\nProgram /tools/bin/hillclimb is not executable or was not found!\n"


def toy_helper_programs(folder):
    """A folder for ECOSIM_DIR whose bin/ holds a stand-in for each helper program that step 8 starts, and
    one file that it does not start. Returns the folder."""
    ecosim_dir = Path(folder) / "ecosim"
    (ecosim_dir / "bin").mkdir(parents=True)
    for name in (*HELPER_PROGRAMS, "fasttree"):
        (ecosim_dir / "bin" / name).write_text(f"stand-in for {name}\n")
    return ecosim_dir


class ToySpecies:
    """A species folder as steps 4 to 6 leave it, for a core genome of two genes in five genomes and an
    outgroup, and steps 7 to 10 of the pipeline on it with a stand-in for EcoSim (FakeEcoSimSteps). By default
    the rarefaction draws two subsets of one gene and runs the whole core genome twice."""

    GENOMES = {"outgroup": "TTTTTTTTTT", "a": "ACGTACGTAC", "b": "AAGTACGTAC", "c": "ACGTACGTAA",
               "d": "ACGAACGTAC", "e": "ACGTCCGTAC"}
    TREE = "(outgroup:1,(a:0.1,(b:0.1,(c:0.1,(d:0.1,e:0.1):0.1):0.1):0.1):0.1);\n"

    def __init__(self, folder):
        self.base = Path(folder) / "Toy_species"
        panaroo = self.base / "output_roary" / "results"
        panaroo.mkdir(parents=True)
        self.alignment, self.header = toy_core_alignment(panaroo, "core_gene_alignment.aln", self.GENOMES)
        self.temp = self.base / "pipeline_temp_core_gene_alignment"  # what steps 4 and 5 leave for the next steps
        self.sorted_fasta = self.temp / "tree_rdy_fastas" / "core_gene_alignment_sorted.fasta"
        self.sorted_fasta.parent.mkdir(parents=True)
        self.sorted_fasta.write_text(self.alignment.read_text())
        self.tree = self.base / "rerooted_trees" / "core_gene_alignment.nwk"
        self.tree.parent.mkdir()
        self.tree.write_text(self.TREE)
        self.jar = Path(folder) / "ecosim.jar"  # step 8 only looks whether it is there
        self.jar.write_text("")
        self.results = self.base / "ecosim_output_core_gene_alignment"
        self.inputs = self.base / "rarefaction_fastas_core_gene_alignment"

    def run(self, start, stop, ecosim=None, **options):
        """Steps `start` to `stop` of the pipeline. ecosim: the FakeEcoSimSteps that stands in for EcoSim, or
        an EcoSimStepsError for an EcoSim that cannot be started. options: run_tree_pipeline's.
        Returns (the exit status, None for a run that got to its end; everything printed; the stand-in)."""
        ecosim = ecosim or FakeEcoSimSteps()
        started = {"side_effect": ecosim} if isinstance(ecosim, Exception) else {"return_value": ecosim}
        options = {"gene_counts": [1], "replicates": 2, "threads": 1, **options}
        printed, status = io.StringIO(), None
        with mock.patch.object(rarefaction_counts, "EcoSimSteps", **started), \
                mock.patch.object(pipeline, "ECOSIM_JAR", str(self.jar)), \
                contextlib.redirect_stdout(printed), contextlib.redirect_stderr(printed):
            try:
                pipeline.run_tree_pipeline(str(self.alignment), start, "outgroup", str(self.base), stop_step=stop,
                                           **options)
            except SystemExit as stopped:
                status = stopped.code
        return status, printed.getvalue(), ecosim

    def files(self, folder=None):
        """{path: a checksum of its content} of every file in the folder (by default the whole species folder)."""
        folder = folder or self.base
        return {str(path.relative_to(folder)): hashlib.sha256(path.read_bytes()).hexdigest()
                for path in sorted(folder.rglob("*")) if path.is_file()}

    def counts(self):
        """The rows of rarefaction_counts.csv."""
        with open(self.results / COUNTS_TABLE, newline="") as handle:
            return list(csv.DictReader(handle))


def pipeline_parser():
    """The argument parser pipeline.main() builds; main() is stopped when it asks the parser to parse."""
    class Built(Exception):
        pass

    def stop(parser, *args, **kwargs):
        raise Built(parser)

    with mock.patch.object(argparse.ArgumentParser, "parse_args", stop):
        try:
            pipeline.main()
        except Built as built:
            return built.args[0]


def parser_help(option):
    """What `python pipeline.py --help` says of one option."""
    return next(action.help for action in pipeline_parser()._actions if option in action.option_strings)


def load_window():
    """ui/ui.py as a module: the ui folder is not a package and need not be on the import path."""
    spec = importlib.util.spec_from_file_location("ecotype_window", REPO / "ui" / "ui.py")
    window = importlib.util.module_from_spec(spec)
    with mock.patch.dict(sys.modules, {spec.name: window}), mock.patch.object(sys, "path", list(sys.path)):
        spec.loader.exec_module(window)  # in sys.modules meanwhile: dataclasses look their module up
    return window


def fake_modal(launches):
    """Stands in for the modal package. Decorators hand back what they wrap, except that a function gets the
    launch methods of a Modal function; each only adds its own name to `launches`."""
    class Function:
        def __init__(self, raw_function):
            self.raw_function = raw_function

        def remote(self, *args, **kwargs):
            launches.append("remote")

        def map(self, *iterators, **kwargs):
            launches.append("map")
            return [None for _ in zip(*iterators)]

        def starmap(self, inputs, **kwargs):
            launches.append("starmap")
            return [None for _ in inputs]

        def for_each(self, *iterators, **kwargs):
            launches.append("for_each")

        def spawn(self, *args, **kwargs):
            launches.append("spawn")
            return types.SimpleNamespace(object_id="fc-stand-in")

        def spawn_map(self, *iterators, **kwargs):
            launches.append("spawn_map")

    class App:
        def __init__(self, *args, **kwargs):
            pass

        def function(self, **kwargs):
            return Function

        def local_entrypoint(self):
            return lambda function: function

    modal = types.ModuleType("modal")
    modal.App, modal.Image, modal.Volume, modal.Secret = App, mock.MagicMock(), mock.MagicMock(), mock.MagicMock()
    return modal


def launch_modal_batch():
    """`modal run modal_app.py --csv-file` on a two-row CSV against the stand-in. Returns (the launch methods
    used, the modules the command imported on this computer, the Batch entry of modal_app.py's usage notes)."""
    launches, imported = [], []
    real_import = __import__

    def noting_import(name, *args, **kwargs):
        imported.append(name)
        return real_import(name, *args, **kwargs)

    with tempfile.TemporaryDirectory() as d, mock.patch.dict(sys.modules, {"modal": fake_modal(launches)}):
        sys.modules.pop("modal_app", None)
        modal_app = importlib.import_module("modal_app")
        csv_path = Path(d) / "species.csv"
        csv_path.write_text("Species Name,Genomes,Notes,Outgroup\nFake alpha,,,\nFake beta,,,GCF_1.1\n")
        with contextlib.redirect_stdout(io.StringIO()), mock.patch("builtins.__import__", noting_import):
            modal_app.main(csv_file=str(csv_path))
        usage = re.search(r"^Batch:.*(?:\n[ \t]+.*)*", modal_app.__doc__, re.M).group(0)
    return launches, imported, usage


# Launches whose caller waits for the result. Modal cancels them when that caller goes away.
WAITING = {"remote", "map", "starmap", "for_each"}
# "(default: X)" after an option in the README's option list
OPTION_DEFAULT = re.compile(r"^\s+(?:-\w, )?(--[\w-]+)\b.*?\(default: ([^;,)]+)", re.M)


class ModalDocsTest(unittest.TestCase):
    """What the docs say about `modal run modal_app.py --csv-file` has to fit how the batch is launched."""

    def test_batch_docs_fit_how_the_batch_is_launched(self):
        launches, _, batch_usage = launch_modal_batch()
        self.assertTrue(launches, "the batch launched nothing")
        for where, text in (("modal_app.py", batch_usage), ("README", section("### On Modal (cloud Linux)"))):
            with self.subTest(where=where):
                commands = [line for line in text.splitlines() if "modal run" in line and "--csv-file" in line]
                self.assertTrue(commands, "no batch command is documented")
                if WAITING & set(launches):
                    # The command waits for every species, so it has to stay connected until the last one ends.
                    self.assertIn("stays attached", text)
                    self.assertIn("disconnect", text)
                else:
                    # Nothing waits: only `modal run --detach` keeps such runs alive once the command returns.
                    for command in commands:
                        self.assertIn("--detach", command)

    def test_readme_names_the_environment_the_batch_command_needs(self):
        _, imported, _ = launch_modal_batch()
        if "pipeline" in imported:
            # It reads the CSV with pipeline.py, so `modal` has to run where the pipeline's own packages are;
            # with modal installed anywhere else the command stops at "No module named 'matplotlib'".
            self.assertIn("conda activate ecotype", section("### On Modal (cloud Linux)"))

    def test_readme_says_how_the_drive_export_copies(self):
        # Read, not run: the script needs Modal and a Drive of its own.
        script = (REPO / "drive_export.py").read_text(encoding="utf-8")
        said = section("### On Modal (cloud Linux)")
        command = re.search(r"`(modal run [^`]*drive_export\.py)`", said).group(1)
        self.assertIn(command, script)  # as the script's own header gives it
        # It copies and then compares the two sides. Neither removes a file that is on Drive and no longer
        # in the volume, as `rclone sync` would.
        started = re.findall(r'subprocess\.run\(\["rclone", "--config", conf, "(\w+)"', script)
        self.assertEqual(started, ["copy", "check"])
        self.assertIn("It copies with `rclone copy`, which adds files and overwrites those that changed and never "
                      "deletes one", said)
        # The folder the result files of an earlier run's replicates are in is one that it copies.
        self.assertIn('"ecosim_output_core_gene_alignment/**"', script)
        self.assertIn("(`sim_species_*_results.xml`) on Drive beside the tables of its rerun", said)
        self.assertIn("Remove the species' folder on Drive before you export a rerun, or ignore those files", said)


class OptionsTest(unittest.TestCase):
    """The options and defaults the README gives are the ones pipeline.py and the window have."""

    def test_defaults_in_the_option_list_are_the_parsers(self):
        defaults = {option: action.default for action in pipeline_parser()._actions for option in action.option_strings}
        checked = 0
        for option, said in OPTION_DEFAULT.findall(section("### All options")):
            default = defaults[option]
            if default is None:
                continue  # worked out during the run, e.g. --bakta-jobs from --threads
            checked += 1
            with self.subTest(option=option):
                if isinstance(default, list):
                    self.assertEqual(said.split(), [str(value) for value in default])
                elif isinstance(default, (int, float)):
                    self.assertEqual(float(said), default)
                else:
                    self.assertEqual(said, default)
        self.assertGreaterEqual(checked, 8, "the option list was not found")

    def test_option_list_has_every_option_of_the_parser(self):
        listed = section("### All options")
        checked = 0
        for action in pipeline_parser()._actions:
            options = [option for option in action.option_strings if option.startswith("--") and option != "--help"]
            if not options:
                continue
            checked += 1
            with self.subTest(option=options[0]):
                # Either form of a yes/no option will do: argparse makes --no-x of --x, and the list names
                # the one that changes the default.
                self.assertTrue(any(re.search(rf"^\s+(?:-\w, )?{re.escape(option)}(?!\S)", listed, re.M)
                                    for option in options), f"{' / '.join(options)} is not in the option list")
        self.assertGreaterEqual(checked, 30, "the parser's options were not found")

    def test_option_list_gives_the_values_an_option_is_held_to(self):
        checked = 0
        for action in pipeline_parser()._actions:
            if not action.choices:
                continue
            checked += 1
            option = action.option_strings[-1]
            # A run of whole numbers is written {first..last}; other values are named, as argparse names them.
            if isinstance(action.choices, range):
                values = f"{{{action.choices[0]}..{action.choices[-1]}}}"
            else:
                values = "{" + ",".join(map(str, action.choices)) + "}"
            with self.subTest(option=option):
                self.assertIn(f"{option} {values}", option_entry(option))
        self.assertGreaterEqual(checked, 3, "no option that is held to a set of values was found")

    def test_option_list_says_which_tree_mode_refuses_one_fit_for_every_replicate(self):
        with tempfile.TemporaryDirectory() as d:
            code, out = run_main("--species", "Toy species", "--workdir", d, "--start-step", 9,
                                 "--rarefaction-fit", "once", "--per-replicate-trees")
        self.assertEqual(code, 2, out)
        self.assertIn("--rarefaction-fit once", out.rpartition("error: ")[2])
        self.assertIn("Not with --per-replicate-trees", option_entry("--rarefaction-fit"))

    def test_option_list_gives_the_uses_of_the_seed_that_the_parser_gives(self):
        # Four uses: the genome sample, the trim to the sample size, the gene subsets, the pick of the demarcation.
        said = next(action.help for action in pipeline_parser()._actions if "--seed" in action.option_strings)
        self.assertIn(said, option_entry("--seed"))

    def test_option_list_says_of_the_rarefactions_options_what_the_parser_says(self):
        # The list words an option more briefly than the parser's help. These are the parts both have to give:
        # what a number given twice or a number given at step 8 comes to, the caveat of one fit for every
        # replicate, the tables no --discard removes, and what the rarefaction of MED and of fastbaps needs.
        for option, parts in (
                ("--gene-counts", ("without replacement", "given twice is drawn once")),
                ("--replicates", ("counts there only when step 7 drew no random subsets",)),
                ("--rarefaction-fit", ("the one fit's tolerance is kept, so at gene numbers too short for the model to "
                                       "match the tree at that tolerance the count is EcoSim's rule by clade size",)),
                ("--discard", ALWAYS_KEPT),
                ("--med", ("not with --per-replicate-trees", "Needs the sorted alignment that step 4 writes "
                           "(pipeline_temp_<alignment>/, which a run that finishes deletes)")),
                ("--fastbaps", ("not with --per-replicate-trees", "R with the fastbaps package"))):
            by_the_parser, listed = parser_help(option), option_entry(option)
            for part in parts:
                with self.subTest(option=option, part=part):
                    self.assertIn(part.lower(), by_the_parser.lower())
                    self.assertIn(part.lower(), listed.lower())

    def test_readme_explains_what_the_help_of_one_fit_sends_the_reader_to_it_for(self):
        self.assertIn("EcoSim's rule by clade size (see the README)", parser_help("--rarefaction-fit"))
        self.assertIn("EcoSim's rule by clade size (see step 8)", option_entry("--rarefaction-fit"))
        # Step 8's row says what the rule is and what it does to the figure; the other places point to it.
        row = step_row(8)
        self.assertIn("The fit's tolerance (EcoSim's precision, the `criterion` column) is kept for every replicate",
                      row)
        self.assertIn("splits the clades by size alone (the fit's `npop` times the clade's share of the genomes)", row)
        self.assertIn("there the figure shows EcoSim's size rule, set by the one fit, and not a test of the model", row)
        what_a_replicate_is = next(line for line in section("## How the pipeline works").splitlines()
                                   if line.startswith("**What a rarefaction replicate is.**"))
        for where, text in (("what a replicate is", what_a_replicate_is),
                            ("Performance tuning", section("## Performance tuning"))):
            with self.subTest(where=where):
                self.assertRegex(text, r"at that tolerance [^.]*by (?:clade )?size[^.]*\(see step 8\)")

    def test_all_options_quote_what_a_run_with_fastbaps_is_refused_for(self):
        said = section("### All options").replace("\n", " ")
        without_the_package = re.search(r"\(`(--fastbaps needs R [^`]+)`; see the `PATH` line below\)", said).group(1)
        with_a_tree_per_replicate = re.search(r"because the option would do nothing \(`([^`]+)`\)", said).group(1)

        def refused(*flags, r):
            """(exit status, what the command line was refused for) of a run with --fastbaps on a machine that
            has Java, its compiler and this R, each found as /stand-in/<program>."""
            with tempfile.TemporaryDirectory() as d, \
                    mock.patch("shutil.which", lambda program, *_, **__: f"/stand-in/{program}"):
                work = Path(d)
                (work / "ecosim" / "bin").mkdir(parents=True)  # without the helpers' folder the run is refused for that
                with mock.patch.object(pipeline, "ECOSIM_DIR", str(work / "ecosim")):
                    code, out = run_main("--species", "Toy species", "--workdir", work, "--no-auto-outgroup",
                                         "--outgroup-id", "outgroup", "--fastbaps", *flags, tools=r)
            return code, refusal(out)

        # An R that is there and lacks the package: refused before the run, from step 6 as from step 8.
        for start in (6, 8):
            with self.subTest(start_step=start):
                code, why = refused("--start-step", start, r=RWithoutFastbaps())
                self.assertEqual(code, 2, why)
                self.assertIn(without_the_package, why)
                self.assertIn("(/stand-in/Rscript)", why)  # "with the path of the `Rscript` it found"
                self.assertIn("put that environment's bin folder before any other R on PATH", why)
        self.assertIn("Put the fastbaps environment's `bin` folder before any other R on `PATH` then, as the message "
                      "says", said)
        # The README's own line puts that environment behind every folder that is on PATH already, so an R
        # that is installed elsewhere is the one the pipeline starts.
        added = next(line for line in section("### All options").splitlines() if line.startswith("export PATH="))
        self.assertRegex(added, r'^export PATH="\$PATH:\S*/envs/fastbaps/bin"$')
        self.assertIn("Another R that is installed comes before the `fastbaps` environment in the line above", said)
        # With a tree per replicate only step 6 has something for fastbaps to do.
        with_r = Tools("Rscript", "java", "javac")
        code, why = refused("--start-step", 8, "--per-replicate-trees", r=with_r)
        self.assertEqual(code, 2, why)
        self.assertIn(with_a_tree_per_replicate, why)
        code, why = refused("--start-step", 6, "--per-replicate-trees", r=with_r)
        self.assertNotEqual(code, 2, why)

    def test_all_options_say_which_runs_are_refused_without_java(self):
        refusal = "needs Java, which was not found"
        with tempfile.TemporaryDirectory() as d, mock.patch("shutil.which", return_value=None):
            work = Path(d)
            (work / "ecosim" / "bin").mkdir(parents=True)  # without the helpers' folder the run is refused for that
            with mock.patch.object(pipeline, "ECOSIM_DIR", str(work / "ecosim")):
                # EcoSim is a Java program whichever way step 8 runs it.
                for tree_mode in ("--shared-tree", "--per-replicate-trees"):
                    with self.subTest(tree_mode=tree_mode):
                        code, out = run_main("--species", "Toy species", "--workdir", work, "--start-step", 8,
                                             tree_mode)
                        self.assertEqual(code, 2, out)
                        self.assertIn(refusal, out.rpartition("error: ")[2])
                # A run that ends before step 8 is not asked for it.
                code, out = run_main("--species", "Toy species", "--workdir", work, "--start-step", 7,
                                     "--stop-step", 7)
        self.assertNotIn(refusal, out)
        self.assertIn("stops at once without `java`, whichever tree mode it uses", section("### All options"))
        quoted, _ = troubleshooting_row("needs Java")
        self.assertIn(refusal, quoted)

    def test_all_options_say_which_start_at_step_8_is_asked_for_the_compiler_before_the_run(self):
        # A machine with a Java runtime and no compiler. Only step 8 looks for the trees of an earlier run's
        # replicates, so the check before the run cannot tell what a start at step 8 with neither tree option
        # will go on with.
        refused = {}
        for tree_mode in ((), ("--shared-tree",), ("--per-replicate-trees",)):
            with tempfile.TemporaryDirectory() as d:
                code, out, started = run_with_java(Path(d), "--start-step", 8, *tree_mode, javac=False)
            self.assertEqual(started, [], out)  # no run got as far as starting a program
            refused[tree_mode] = code == 2 and "needs the Java compiler, javac" in out.rpartition("error: ")[2]
        self.assertEqual(refused, {(): False, ("--shared-tree",): True, ("--per-replicate-trees",): False})
        said = section("### All options")
        self.assertIn("and one on the shared tree also without the compiler, `javac`", said)
        self.assertIn("A start at step 8 with neither tree option may find per-replicate trees to go on with, so it "
                      "is not asked for the compiler until step 8", said)

    def test_the_forms_own_threads_default_is_the_parsers(self):
        threads = next(a.default for a in pipeline_parser()._actions if "--threads" in a.option_strings)
        self.assertEqual(load_window().FormValues(mode="species").threads, threads)

    def test_the_forms_own_replicates_default_is_the_parsers(self):
        # The window leaves --replicates out when its field holds its own default, so the two have to agree.
        replicates = next(a.default for a in pipeline_parser()._actions if "--replicates" in a.option_strings)
        window = load_window()
        form = window.FormValues(mode="species", species="X", db="db")
        self.assertEqual(form.replicates, replicates)
        self.assertNotIn("--replicates", window.build_command(form, "python", REPO / "pipeline.py"))

    def window_table(self):
        """{first cell: rest of the row} of the README table that maps window fields to options."""
        table = section("### Graphical interface")
        rows = table[table.index("| Window field | Same as |"):].split("\n\n")[0].splitlines()[2:]
        return {row.split("|")[1].strip(): row.split("|", 2)[2] for row in rows}

    def test_window_table_names_fields_and_boxes_the_window_has(self):
        source = (REPO / "ui" / "ui.py").read_text(encoding="utf-8")
        fields = [re.sub(r"\*\*(.+)\*\* box", r"\1", cell) for cell in self.window_table()]
        self.assertGreaterEqual(len(fields), 10, "the table was not found")
        for field in fields:
            with self.subTest(field=field):
                self.assertIn(f'"{field}', source)  # a label or box title in ui.py begins with this name

    def window_options(self, window):
        """Every option the window can put on pipeline.py's command line, over its three start modes."""
        everything = dict(species="X", outgroup="Y", csv_path="species.csv", local_folder="genomes", db="db",
                          bakta_jobs=1, stop_step=9, input_fasta="core.aln", outgroup_id="outgroup", setup_only=True,
                          keep=frozenset({"genomes"}), full_core=False, each_gene=True, double_precision=False,
                          replicates=5,
                          clone_threshold=0.5, ani=True, papers=True, niche=True,
                          **dict.fromkeys(window.DELIMITATION, True))
        options = set()
        for mode in ("species", "csv", "local"):
            argv = window.build_command(window.FormValues(mode=mode, **everything), "python", REPO / "pipeline.py")
            options.update(arg for arg in argv if arg.startswith("--"))
        return options

    def test_options_the_window_lacks_are_listed_as_command_line_only(self):
        every = {option for action in pipeline_parser()._actions for option in action.option_strings
                 if option.startswith("--")} - {"--help"}
        missing = every - self.window_options(load_window())
        text = section("### Graphical interface")
        if missing:
            self.assertNotIn("the same options as `pipeline.py`", text)
        for option in sorted(missing):
            with self.subTest(option=option):
                self.assertIn(f"`{option}`", text)

    def test_window_table_lists_the_delimitation_checkboxes(self):
        text = "\n".join(self.window_table().values())
        for name in load_window().DELIMITATION:
            with self.subTest(option=f"--{name}"):
                self.assertIn(f"`--{name}`", text)


class CommandsTest(unittest.TestCase):
    """Commands copied from the README do what the text around them says."""

    def test_first_run_uses_the_database_folder_its_download_creates(self):
        start = section("## Getting started, step by step")
        download = re.search(r"^bakta_db download --output (\S+)(.*)$", start, re.M)
        # Bakta's own naming: `--type light` unpacks into db-light, the full database into db.
        created = f"{download.group(1)}/{'db-light' if '--type light' in download.group(2) else 'db'}"
        used = re.findall(r"--db (\S+)", start)
        self.assertTrue(used, "no --db in the first-run commands")
        for path in used:
            self.assertEqual(path, created)

    def test_rarefaction_command_runs(self):
        arguments = documented_command("steps/rarefaction.py")
        with tempfile.TemporaryDirectory() as d:
            # What the command names, in the folder it is run from: an alignment and Panaroo's gene coordinates.
            Path(d, "sorted.fasta").write_text(">outgroup\nTTTTTTTTTT\n>a\nACGTACGTAC\n>b\nAAGTACGTAC\n")
            Path(d, "core_alignment_header.embl").write_text(
                "FT   feature         1..4\nFT                   /label=geneA.aln\n"
                "FT   feature         5..10\nFT                   /label=geneB.aln\n")
            done = subprocess.run([sys.executable, "-B", str(REPO / "steps" / "rarefaction.py"), *arguments],
                                  cwd=d, capture_output=True, text=True)
            written = sorted(path.name for path in Path(d).rglob("sim_species_g1_t*.fasta"))
        self.assertEqual(done.returncode, 0, done.stderr[-2000:])
        # The toy alignment has two genes, so of the default gene numbers only the 1-gene level can be drawn.
        self.assertEqual(len(written), DEFAULT_REPLICATES, written)
        # It says how much it writes, in the words Performance tuning quotes ("..." for what differs from run
        # to run), and before the line that says it is done.
        tuning = section("## Performance tuning")
        quote = re.search(r"says how much before it writes \(`([^`]+)`\)", tuning).group(1)
        how_much = re.search(".*".join(map(re.escape, quote.split("..."))), done.stdout)
        self.assertIsNotNone(how_much, done.stdout[-2000:])
        self.assertLess(how_much.start(), done.stdout.index("Done."))
        self.assertIn("It says how much it is about to write before it writes",
                      section("## Running steps on their own"))

    def test_size_given_for_the_sub_alignments_of_a_tree_per_replicate_follows_the_defaults(self):
        # Every replicate of a gene number is that many genes for every genome.
        copies = DEFAULT_REPLICATES * sum(DEFAULT_GENE_COUNTS)
        how_many = f"{copies:,} copies of a gene for every genome"
        counted = f"({DEFAULT_REPLICATES} × ({' + '.join(map(str, DEFAULT_GENE_COUNTS))}))"
        # In the words step 7 itself has for that many bytes: a base is a byte.
        example = f"{rarefaction._size(200 * copies * 1000)} for 200 genomes and genes of 1,000 bp on average"
        tuning = section("## Performance tuning")
        self.assertIn(f"{how_many} {counted}, so they take about {copies:,} × the mean gene length × the number of "
                      "genomes", tuning)
        for where, text in (("Performance tuning", tuning),
                            ("the stand-alone command", section("## Running steps on their own").replace("\n# ", " ")),
                            ("the quick start", QUICKSTART)):
            with self.subTest(where=where):
                self.assertIn(how_many, text)
                self.assertRegex(text, rf"by (?:that )?estimate {re.escape(example)}")

    def test_parsing_command_makes_the_comparison_tables_again_from_the_stored_replicates(self):
        arguments = documented_command("steps/parsing.py")
        self.assertEqual(len(arguments), 1, arguments)  # the results folder of a species
        with tempfile.TemporaryDirectory() as d:
            toy = ToySpecies(d)
            status, printed, _ = toy.run(7, 9)
            self.assertIsNone(status, printed)
            made = (*COMPARISON_TABLES, "ecotype_membership.csv")
            by_step_9 = {name: (toy.results / name).read_bytes() for name in made}
            for name in made:
                (toy.results / name).unlink()
            # On the shared tree the folder holds no result file per replicate: only the store has them.
            self.assertEqual([path.name for path in toy.results.glob("*.xml")], [FULL_CORE_XML])
            done = subprocess.run([sys.executable, "-B", str(REPO / "steps" / "parsing.py"), str(toy.results)],
                                  cwd=d, capture_output=True, text=True)
            self.assertEqual(done.returncode, 0, done.stderr[-2000:])
            again = {name: (toy.results / name).read_bytes() for name in made if (toy.results / name).exists()}
        self.assertEqual(again, by_step_9)
        said = section("## Running steps on their own").replace("\n# ", " ")  # a comment that runs over lines
        self.assertIn("writes ecotype_membership.csv there", said)
        self.assertIn(f"the three comparison tables again, from the stored replicates ({STORE})", said)

    def test_parsing_command_says_what_it_does_where_no_replicate_can_be_read_from_the_store(self):
        with tempfile.TemporaryDirectory() as d:
            toy = ToySpecies(d)
            status, printed, _ = toy.run(7, 9)
            self.assertIsNone(status, printed)
            by_step_9 = {name: (toy.results / name).read_bytes() for name in COMPARISON_TABLES}
            (toy.results / STORE).write_bytes(b"not the replicates that step 8 stored")

            def command():
                done = subprocess.run([sys.executable, "-B", str(REPO / "steps" / "parsing.py"), str(toy.results)],
                                      cwd=d, capture_output=True, text=True)
                self.assertEqual(done.returncode, 0, done.stderr[-2000:])
                return done.stdout, {name: (toy.results / name).read_bytes() for name in COMPARISON_TABLES}

            # The folder of a run on the shared tree has no result file per replicate to compare instead.
            without_files, tables = command()
            self.assertIn(f"No replicate can be read from the stored replicates ({STORE})", without_files)
            self.assertIn("the rarefaction's tables are left as they are", without_files)
            self.assertEqual(tables, by_step_9)
            # With one, as a run with a tree per replicate leaves them, the tables are made of the files.
            (toy.results / "sim_species_g1_t1_results.xml").write_bytes((toy.results / FULL_CORE_XML).read_bytes())
            with_files, tables = command()
            self.assertIn(f"No replicate can be read from the stored replicates ({STORE})", with_files)
            self.assertIn("the replicates' result files in this folder are compared instead", with_files)
            self.assertNotEqual(tables, by_step_9)
        said = section("## Running steps on their own").replace("\n# ", " ")
        self.assertIn("Where no replicate can be read from that file it says so and compares the replicates' result "
                      "files in the folder instead; where the folder has none of those either, it leaves the tables as "
                      "they are", said)
        self.assertIn("from the replicates' result files where none can be read from the store", QUICKSTART)

    def test_ecosim_command_starts_ecosim_where_its_helpers_are(self):
        arguments = documented_command("steps/run_ecosim.py")
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            (d / "rarefaction_fastas").mkdir()
            (d / "rarefaction_fastas" / "toy.fasta").write_text(">outgroup\nACGT\n>a\nACGA\n")
            (d / "rooted.nwk").write_text("(outgroup:1,a:1);\n")
            # Stands in for java: it only notes the folder it was started in, where EcoSim looks for bin/.
            java = d / "bin" / "java"
            java.parent.mkdir()
            java.write_text(f'#!/bin/sh\npwd > "{d}/started_in"\n')
            java.chmod(0o755)
            here = {"rarefaction_fastas/": str(d / "rarefaction_fastas"), "rooted.nwk": str(d / "rooted.nwk"),
                    "ecosim_results": str(d / "ecosim_results")}  # the reader's own files; the rest is as written
            env = {name: value for name, value in os.environ.items() if name not in ("ECOSIM_JAR", "ECOSIM_DIR")}
            env["PATH"] = f"{java.parent}{os.pathsep}{env.get('PATH', '')}"
            done = subprocess.run([sys.executable, "-B", str(REPO / "steps" / "run_ecosim.py"),
                                   *(here.get(argument, argument) for argument in arguments)],
                                  cwd=REPO, env=env, capture_output=True, text=True)  # README commands run from the repo
            self.assertTrue((d / "started_in").exists(), done.stdout[-2000:] + done.stderr[-2000:])
            started_in = Path((d / "started_in").read_text().strip())
        self.assertTrue((started_in / "bin" / "hillclimb").exists(),
                        f"EcoSim was started in {started_in}, which has no bin/hillclimb for it to run")


class StepsTest(unittest.TestCase):
    """What the README says a step does is what it does."""

    def test_outgroup_row_says_what_happens_when_none_can_be_chosen(self):
        with tempfile.TemporaryDirectory() as d:
            work = Path(d)
            genomes = work / "Toy_species" / "input"
            genomes.mkdir(parents=True)
            for name in ("GCA_1.1", "GCA_2.1"):
                (genomes / f"{name}.fna").write_text(f">{name}\nACGT\n")
            # datasets answers every lookup with nothing: NCBI has no type strain of another species in the genus.
            code, out = run_main("--species", "Toy species", "--workdir", work, "--start-step", 2, "--stop-step", 2,
                                 "--db", work, tools=Tools("datasets"))
        self.assertEqual(code, 1, out)  # the run stops: the outgroup is measured or not chosen at all
        self.assertIn("could not choose an outgroup", out)
        row = next(line for line in section("## How the pipeline works").splitlines()
                   if line.startswith("| – | **Outgroup**"))
        self.assertNotIn("falling back", row)
        self.assertIn("stops", row)
        for way_on in ("`--outgroup`", "`--no-auto-outgroup`"):  # the two the error message gives
            self.assertIn(way_on, row)

    def test_installation_tells_linux_to_build_the_ecosim_helpers(self):
        with mock.patch.object(sys, "platform", "linux"):
            helpers = pipeline._default_ecosim_dir()
        # Not in the repository: tools/build_ecosim_linux.sh builds it, and step 8 cannot run without it.
        self.assertEqual(helpers, REPO / "tools" / "linux")
        installation = section("### 1. Environment and dependencies")
        self.assertIn("bash tools/build_ecosim_linux.sh", installation)
        # Until it has been built, a run that includes step 8 is refused before it starts, with that command.
        quote = re.search(r"is refused at the start \(`([^`]+)`\)", installation).group(1)
        with tempfile.TemporaryDirectory() as d:
            with mock.patch.object(pipeline, "ECOSIM_DIR", str(Path(d, "tools", "linux"))):
                code, out = run_main("--species", "Toy species", "--workdir", d, "--start-step", 8)
        self.assertEqual(code, 2, out)
        self.assertIn(quote, refusal(out))
        self.assertIn("bash tools/build_ecosim_linux.sh", refusal(out))

    def test_troubleshooting_names_the_folder_the_helpers_of_an_intel_mac_are_taken_from(self):
        built = REPO / "tools" / "intel" / "bin"
        is_dir = Path.is_dir

        def helpers(apple_silicon, built_there):
            """Where the pipeline takes EcoSim's helper programs from on a Mac with that processor, with or
            without a tools/intel/bin (ECOSIM_DIR not set)."""
            processor = subprocess.CompletedProcess(["sysctl"], 0, "1\n" if apple_silicon else "0\n", "")
            with mock.patch.object(sys, "platform", "darwin"), mock.patch("subprocess.run", return_value=processor), \
                    mock.patch.object(Path, "is_dir", lambda path: built_there if path == built else is_dir(path)):
                return pipeline._default_ecosim_dir()

        self.assertEqual(helpers(apple_silicon=False, built_there=True), REPO / "tools" / "intel")
        # Until they are built there, and on Apple Silicon whatever is there: the bundled ones.
        self.assertEqual(helpers(apple_silicon=False, built_there=False), REPO / "tools")
        self.assertEqual(helpers(apple_silicon=True, built_there=True), REPO / "tools")
        _, row = troubleshooting_row("Intel Macs")
        self.assertIn("or build them into `tools/intel/`, which the pipeline then uses on an Intel Mac", row)
        # The command that builds them there is in the header of the script, where the row sends the reader.
        script = "tools/build_ecosim_linux.sh"
        header = (REPO / script).read_text(encoding="utf-8").partition("\nset -e")[0]
        self.assertIn(f"bash {script} tools/intel", header)
        self.assertIn(f"(the header of `{script}` gives the command)", row)

    def test_requirements_give_the_version_the_bundled_jar_states(self):
        with zipfile.ZipFile(REPO / "tools" / "ecosim.jar") as jar:
            manifest = jar.read("META-INF/MANIFEST.MF").decode("utf-8", "replace")
        version = re.search(r"^Implementation-Version:\s*(\S+)", manifest, re.M).group(1)
        self.assertIn(f"gives its version as {version}", section("## Requirements"))


class LinksTest(unittest.TestCase):
    """A link to another part of the README has a heading to land on."""

    def test_links_into_the_readme_lead_to_a_heading(self):
        headings, fenced = set(), False
        for line in README.splitlines():
            if line.startswith("```"):
                fenced = not fenced  # a "# comment" inside a code block is not a heading
            elif not fenced and re.match(r"#{1,6} ", line):
                # As GitHub names a heading's anchor: lower case, punctuation dropped, a hyphen for each space.
                headings.add(re.sub(r"[^\w\- ]", "", line.lstrip("#").strip().lower()).replace(" ", "-"))
        links = set(re.findall(r"\]\(#([^)]+)\)", README)) | set(re.findall(r"\]\(README\.md#([^)]+)\)", QUICKSTART))
        self.assertGreaterEqual(len(links), 10, "the links were not found")
        self.assertEqual(sorted(links - headings), [])


class RarefactionDocsTest(unittest.TestCase):
    """What the README says of the rarefaction (steps 7 to 10) is what the code draws, runs and writes."""

    def test_outputs_name_every_file_the_rarefaction_writes(self):
        outputs = section("## Outputs")
        # One figure for Ecotype Simulation, and one named after it for each other method that is rarefied.
        figures = [f"{COUNTS_FIGURE}{'' if method == 'ecosim' else '_' + method}.png" for method in METHOD_NAMES]
        for name in (NAMES_FASTA, STORE, COUNTS_TABLE, FULL_CORE_XML, *figures):
            with self.subTest(file=name):
                self.assertIn(name, outputs)

    def test_output_tree_gives_the_columns_of_the_counts_table(self):
        self.assertIn(",".join(COUNT_COLUMNS), section("## Outputs"))

    def test_first_results_and_the_quick_start_name_the_counts_table_and_the_figure(self):
        for where, text in (("README", section("### 6. Read the results")), ("QUICKSTART", QUICKSTART)):
            for name in (COUNTS_TABLE, f"{COUNTS_FIGURE}.png"):
                with self.subTest(where=where, file=name):
                    self.assertIn(name, text)

    def test_keep_table_has_every_item_with_its_default(self):
        outputs = section("## Outputs")
        rows = {cells[1].strip(" `"): cells[2] for cells in
                (line.split("|") for line in outputs.splitlines() if line.startswith("| `"))}
        self.assertEqual(sorted(rows), sorted(KEEP_ITEMS))
        for name, (kept, _) in KEEP_ITEMS.items():
            with self.subTest(item=name):
                self.assertEqual("**kept**" in rows[name], kept)
        # Step 9 writes the counts table whatever is kept, and nothing deletes it afterwards.
        always = next(line for line in outputs.splitlines() if "are always kept" in line)
        self.assertIn(f"`{COUNTS_TABLE}`", always.partition("are always kept")[0])

    def test_outputs_say_which_settings_of_steps_7_and_8_a_resume_puts_at_the_top_of_the_record(self):
        record = next(line for line in section("## Outputs").splitlines() if line.startswith("A resume ("))
        named = {"gene_counts": "gene counts", "replicates": "replicates", "shared_tree": "tree mode"}
        for step in (7, 8):
            for setting in pipeline.STEP_SETTINGS[step]:
                with self.subTest(step=step, setting=setting):
                    self.assertIn(named.get(setting, f"`--{setting.replace('_', '-')}`"), record)
        # The seed draws the gene subsets and picks the species' demarcation, so the text says where a
        # resume's seed is recorded, whichever way the code has it.
        at_the_top = {setting for settings in pipeline.STEP_SETTINGS.values() for setting in settings}
        self.assertEqual("does not put its `--seed` at the top" in record, "seed" not in at_the_top)

    def test_default_gene_numbers_and_replicates_in_the_text_are_the_codes(self):
        numbers = ", ".join(map(str, DEFAULT_GENE_COUNTS[:-1])) + f" and {DEFAULT_GENE_COUNTS[-1]}"
        idea = section("## The idea in plain language")
        for where, text, said in (
                ("the idea", idea, f"{numbers} genes at a time"),
                ("the idea", idea, f"({DEFAULT_REPLICATES} by default)"),
                ("step 7", step_row(7), f"{DEFAULT_REPLICATES} random subsets at each of {numbers} core genes"),
                ("step 8", step_row(8), f"({DEFAULT_REPLICATES} by default)"),
                ("the stand-alone command", section("## Running steps on their own"),
                 f"{DEFAULT_REPLICATES} at each of {numbers} genes")):
            with self.subTest(where=where, said=said):
                self.assertIn(said, text)

    def test_cost_given_for_a_tree_per_replicate_follows_the_defaults(self):
        # A tree for every drawn subset (the whole core genome's is the step-5 tree), and a full EcoSim run
        # for every subset and one for the whole core genome.
        trees = len(DEFAULT_GENE_COUNTS) * DEFAULT_REPLICATES
        for where, text in (("the option list", option_entry("--per-replicate-trees")),
                            ("Performance tuning", section("## Performance tuning"))):
            with self.subTest(where=where):
                self.assertIn(f"up to {trees} trees and {trees + 1} ", text)

    def test_performance_tuning_counts_the_replicates_of_the_default_rarefaction(self):
        # A replicate for every subset of every gene number, and as many of the whole core genome as of one number.
        replicates = (len(DEFAULT_GENE_COUNTS) + 1) * DEFAULT_REPLICATES
        self.assertIn(f"{replicates} replicates with the defaults", section("## Performance tuning"))

    def test_a_gene_number_given_twice_is_drawn_once(self):
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()):
            alignment, header = toy_core_alignment(d)
            drawn = plan_rarefaction(str(alignment), output_folder=str(Path(d, "inputs")), gene_header=str(header),
                                     gene_counts=[1, 1], trials_per_count=2)
        self.assertEqual([entry[0] for entry in drawn], ["sim_species_g1_t1", "sim_species_g1_t2", FULL_CORE_NAME])
        for where, text in (("the option list", option_entry("--gene-counts")), ("step 7", step_row(7))):
            with self.subTest(where=where):
                self.assertIn("one given twice is drawn once", text)

    def test_outputs_quote_what_a_run_that_discards_everything_says_it_keeps(self):
        with tempfile.TemporaryDirectory() as d:
            code, out = run_main("--species", "Toy species", "--workdir", d, "--setup-only", "--discard", "all")
        self.assertEqual(code, 0, out)
        said = f"Keeping: only the tables that are always kept ({', '.join(ALWAYS_KEPT)})"
        self.assertIn(said, out.splitlines())
        always = next(line for line in section("## Outputs").splitlines() if "are always kept" in line)
        self.assertIn(f"`{said}`", always)
        # The sentence that names them names these and no other.
        self.assertEqual(re.findall(r"`([^`]+)`", always.partition("are always kept")[0]), list(ALWAYS_KEPT))
        self.assertIn("leaves the tables that are always kept", option_entry("--discard"))

    def figure_of(self, *gene_numbers):
        """The rarefaction figure drawn from a counts table of these gene numbers, the fewest genes first. Each
        is given as the {number of ecotypes: replicates that gave it} of its replicates; {} stands for a gene
        number with two replicates, neither of which gave a result."""
        with tempfile.TemporaryDirectory() as d:
            with open(Path(d, COUNTS_TABLE), "w", newline="") as handle:
                table = csv.DictWriter(handle, fieldnames=list(COUNT_COLUMNS), restval="")
                table.writeheader()
                for genes, counts in enumerate(gene_numbers, start=1):
                    gave = [number for number, replicates in counts.items() for _ in range(replicates)]
                    for number in gave or ["", ""]:
                        table.writerow({"method": "ecosim", "level": str(genes), "gene_count": genes,
                                        "ecotype_count": number, "fit": "each", "chosen": "False"})
            (of_ecosim,) = load_rarefaction_counts(d)
            # The figure is closed once it is saved: it is caught there, and closed when the test is over.
            with mock.patch.object(visualize_ecotypes.plt, "close") as closed:
                self.assertTrue(plot_rarefaction_counts(of_ecosim, str(Path(d, f"{COUNTS_FIGURE}.png"))))
        figure = closed.call_args.args[0]
        self.addCleanup(visualize_ecotypes.plt.close, figure)
        return figure

    def test_step_10_row_gives_the_width_the_rarefaction_figure_is_held_to(self):
        # A hundred different numbers of ecotypes: with a bar's width for each, the figure would be 44 inches wide.
        # The gene number before it gave no result at all.
        figure = self.figure_of({}, dict.fromkeys(range(1, 101), 1))
        row = step_row(10)
        self.assertEqual(figure.get_figwidth(), COUNTS_FIGURE_MAX_WIDTH)
        self.assertIn(f"at most {COUNTS_FIGURE_MAX_WIDTH:g} inches wide", row)
        self.assertEqual(len(figure.axes), 1)
        self.assertIn("A gene number of which no replicate gave a result has no panel", row)

    def test_step_10_row_says_which_bars_of_the_rarefaction_figure_have_their_number_under_them(self):
        def named(counts):
            """(the numbers written under the bars, the angle they are written at, the heights that are marked)
            in the figure for one gene number whose replicates gave these numbers of ecotypes."""
            axis = self.figure_of(counts).axes[-1]
            written = axis.get_xticklabels()
            return ([int(name.get_text()) for name in written], {name.get_rotation() for name in written},
                    [float(height) for height in axis.get_yticks()])

        row = step_row(10)
        # Twelve numbers of ecotypes have room side by side.
        few = dict.fromkeys(range(1, 13), 1)
        numbers, angle, heights = named(few)
        self.assertEqual((numbers, angle), (sorted(few), {0.0}))
        self.assertIn("Every bar has its number of ecotypes under it where there is room", row)
        # A bar is as tall as a number of runs. No bar of these is taller than 1, and no height below it is marked.
        self.assertTrue(all(height.is_integer() for height in heights), heights)
        self.assertIn("The heights are marked in whole numbers", row)
        # A hundred four-figure numbers have no room, in a figure that is no wider for them. On their side they have.
        many = dict.fromkeys(range(1000, 1100), 1)
        numbers, angle, _ = named(many)
        self.assertEqual((numbers, angle), (sorted(many), {90.0}))
        self.assertIn("where there is not, the numbers are turned on their side", row)
        # Four hundred run into one another even so. The most frequent of them is one that counting off every
        # second, third ... bar from the first would pass over (it stands 157 places on, a prime number).
        most_frequent = 158
        too_many = {**dict.fromkeys(range(1, 401), 1), most_frequent: 5}
        numbers, angle, _ = named(too_many)
        self.assertEqual(angle, {90.0})
        self.assertGreaterEqual(min(after - before for before, after in zip(numbers, numbers[1:])), 2)
        self.assertIn(most_frequent, numbers)
        self.assertIn("if they still run into one another only every few bars are named, starting with each panel's "
                      "most frequent number", row)

    def test_the_text_on_the_rarefaction_figure_says_how_tall_its_bars_are(self):
        # One run among five hundred. As tall as its one run, its bar would be a fraction of a point.
        figure = self.figure_of({5: 499, 9: 1})
        panel = figure.axes[0]
        of_499_runs, of_one_run = (bar.get_height() for bar in panel.containers[0])
        self.assertEqual(of_499_runs, 499)
        self.assertGreater(of_one_run, 1)
        top, foot = (panel.transData.transform((0, height))[1] for height in (of_one_run, 0))
        on_the_page = (top - foot) * 72 / figure.dpi  # in points: the figure's dots are 1/dpi inch, a point 1/72
        self.assertEqual(visualize_ecotypes.LEAST_BAR_HEIGHT, 1)  # "one point"
        self.assertAlmostEqual(on_the_page, visualize_ecotypes.LEAST_BAR_HEIGHT, places=2)
        for where, text in (("step 10", step_row(10)), ("the first results", section("### 6. Read the results"))):
            with self.subTest(where=where):
                self.assertIn("as tall as the number of replicates that gave it", text)
                self.assertIn("no bar is drawn lower than one point of the page, so that a single run among hundreds "
                              "still shows", text)
                self.assertIn(f"the exact numbers are in `{COUNTS_TABLE}`", text)

    def test_step_10_row_quotes_what_stands_over_the_panel_of_a_gene_number_with_a_single_run(self):
        example = re.search(r"names that run's number above the panel as well \(`([^`]+)`\)", step_row(10)).group(1)
        shape = re.fullmatch(r"Whole core genome \(([\d,]+) genes\): (\d+) \(one run\)", example)
        self.assertIsNotNone(shape, example)
        genes, number = (int(figure.replace(",", "")) for figure in shape.groups())
        with tempfile.TemporaryDirectory() as d:
            with open(Path(d, COUNTS_TABLE), "w", newline="") as handle:
                table = csv.DictWriter(handle, fieldnames=list(COUNT_COLUMNS), restval="")
                table.writeheader()
                # As MED's numbers are: one for each subset of a gene number, and one for the whole core genome.
                for level, gene_count, count in (("1", 1, 3), ("1", 1, 4), (ALL_GENES, genes, number)):
                    table.writerow({"method": "med", "level": level, "gene_count": gene_count, "ecotype_count": count})
            (of_med,) = load_rarefaction_counts(d)
            with mock.patch.object(visualize_ecotypes.plt, "close") as closed:
                self.assertTrue(plot_rarefaction_counts(of_med, str(Path(d, f"{COUNTS_FIGURE}_med.png"))))
        figure = closed.call_args.args[0]
        self.addCleanup(visualize_ecotypes.plt.close, figure)
        of_one_gene, of_the_whole_core_genome = ([text.get_text() for text in panel.texts] for panel in figure.axes)
        self.assertEqual(of_the_whole_core_genome, [example])
        self.assertEqual(of_one_gene, ["1 gene"])  # two runs: the gene number alone

    def test_quick_start_commands_are_ones_the_parser_takes(self):
        parser = pipeline_parser()
        commands = [line for line in QUICKSTART.replace("\\\n", " ").splitlines()
                    if line.startswith("python pipeline.py ") and "--help" not in line]
        self.assertGreaterEqual(len(commands), 4, "the commands were not found")
        for command in commands:
            with self.subTest(command=command), contextlib.redirect_stderr(io.StringIO()) as complaint:
                try:
                    parser.parse_args(shlex.split(command)[2:])
                except SystemExit:  # how argparse refuses an option it does not have
                    self.fail(complaint.getvalue())
        # The command for an EcoSim step that stopped starts where the README says such a run goes on.
        self.assertTrue(any("--start-step 8" in command for command in commands), commands)

    def test_quick_start_quotes_messages_that_the_readme_quotes_too(self):
        # What the README's troubleshooting table quotes is held to what the pipeline prints by the tests of
        # those rows; the quick start's shorter quotes have to be part of them.
        quoted = [quote for line in section("## Troubleshooting").splitlines() if line.startswith("| ")
                  for quote in re.findall(r"`([^`]+)`", line.split("|")[1])]
        rows = [line for line in QUICKSTART.splitlines() if line.startswith("| `") and "`--start-step 8`" in line]
        self.assertEqual(len(rows), 2, rows)
        for row in rows:
            for message in re.findall(r"`([^`]+)`", row.split("|")[1]):
                with self.subTest(message=message):
                    self.assertTrue(any(message in quote for quote in quoted),
                                    f"the README does not quote it: {quoted}")

    def test_resuming_gives_the_tries_a_replicate_without_a_result_gets(self):
        again = {1: "once", 2: "twice"}.get(EXTRA_TRIES, f"{EXTRA_TRIES} times")
        for where, text in (("Resuming", section("### Resuming")), ("step 8", step_row(8))):
            with self.subTest(where=where):
                self.assertIn(f"is tried {again} more", text)

    def test_troubleshooting_quotes_the_note_for_a_gene_number_that_is_left_out(self):
        (quote,), _ = troubleshooting_row("Skipping g=")
        too_many = int(re.search(r"g=(\d+)", quote).group(1))
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()) as said:
            alignment, header = toy_core_alignment(d)
            drawn = plan_rarefaction(str(alignment), output_folder=str(Path(d, "inputs")), gene_header=str(header),
                                     gene_counts=[1, too_many], trials_per_count=2)
        # "..." in the quote stands for what differs from one run to the next.
        self.assertRegex(said.getvalue(), ".*".join(map(re.escape, quote.split("..."))))
        # "Not an error", as the row says: the level is left out and the others are drawn.
        self.assertEqual([entry[0] for entry in drawn], ["sim_species_g1_t1", "sim_species_g1_t2", FULL_CORE_NAME])

    def test_step_8_row_says_what_is_run_for_a_gene_number_that_takes_every_core_gene(self):
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()):
            alignment, header = toy_core_alignment(d)  # two genes, so a subset of 2 is the whole core genome
            for full_core, run in ((True, {"1", ALL_GENES}), (False, {"1", "2"})):
                genes = Path(d, f"genes_{full_core}.csv")
                plan_rarefaction(str(alignment), output_folder=str(Path(d, "inputs")), gene_header=str(header),
                                 gene_counts=[1, 2], trials_per_count=2, include_full=full_core,
                                 manifest_path=str(genes))
                with self.subTest(full_core=full_core):
                    self.assertEqual({spec["level"] for spec in replicate_plan(read_manifest(genes), 2)}, run)
        row = step_row(8)
        self.assertIn("takes every core gene of the alignment is the whole core genome", row)
        self.assertIn("(with `--no-full-core` they are)", row)

    def test_requirements_and_troubleshooting_name_the_compiler_step_8_needs(self):
        def only_java(program, *_, **__):
            return "/stand-in/java" if program == "java" else None

        with tempfile.TemporaryDirectory() as d, mock.patch("shutil.which", only_java):
            work = Path(d)
            (work / "ecosim" / "bin").mkdir(parents=True)  # without the helpers' folder the run is refused for that
            with mock.patch.object(pipeline, "ECOSIM_DIR", str(work / "ecosim")):
                code, out = run_main("--species", "Toy species", "--workdir", work, "--start-step", 7)
            # Step 8 says it for itself where the check before the run cannot tell: a start at step 8 with
            # neither tree option. No program is installed, so nothing is compiled or started here.
            with mock.patch("subprocess.run", Tools()), self.assertRaises(EcoSimStepsError) as at_step_8:
                EcoSimSteps(REPO / "tools" / "ecosim.jar", REPO / "tools", work / "scratch")
        # And where the check before the run is passed by a compiler that is found and does not run: the javac
        # of a Mac without a JDK, which only says that none is installed.
        no_jdk = subprocess.CompletedProcess(["javac"], 1, "", "Unable to locate a Java Runtime.\n")
        with tempfile.TemporaryDirectory() as d, mock.patch("shutil.which", lambda program, *_, **__: program), \
                mock.patch("subprocess.run", return_value=no_jdk), self.assertRaises(EcoSimStepsError) as not_run:
            EcoSimSteps(REPO / "tools" / "ecosim.jar", REPO / "tools", Path(d, "scratch"))
        self.assertEqual(code, 2, out)
        before_the_run = out.rpartition("error: ")[2]
        self.assertIn("`javac`", section("## Requirements"))
        quoted, row = troubleshooting_row("javac")
        said = {"before the run": before_the_run, "at step 8, without a compiler": str(at_step_8.exception),
                "at step 8, with a compiler that does not run": str(not_run.exception)}
        self.assertEqual(len(quoted), len(said), row)
        for when, text in said.items():
            with self.subTest(when=when):
                # Each refusal is quoted, by a message of its own that the other two do not hold.
                mine = [message for message in quoted if message in text]
                self.assertEqual(len(mine), 1, f"{quoted}\n{text}")
                self.assertFalse(any(mine[0] in other for other in said.values() if other is not text))
        # The way on that the refusal itself gives.
        self.assertIn("--per-replicate-trees", before_the_run)
        self.assertIn("`--per-replicate-trees`", row)

    def test_troubleshooting_quotes_what_step_8_prints_when_it_stops(self):
        quoted, row = troubleshooting_row("`--start-step 8`")
        self.assertTrue(quoted, row)
        steps_4_to_10 = inspect.getsource(pipeline.run_tree_pipeline)
        for message in quoted:
            with self.subTest(message=message):
                self.assertIn(message, steps_4_to_10)

    def layout(self):
        """{folder ("" for the repository's own): the files and folders the README's layout lists in it}."""
        listed, folder = {}, ""
        for line in section("## Repository layout").splitlines():
            entry = re.match(r"( {2})?([\w.-]+/?(?:, [\w.-]+/?)*) {2,}\S", line)
            if not entry:
                continue  # the fence, a blank line, or a description that runs on
            names = entry.group(2).split(", ")
            if entry.group(1) is None and names[0].endswith("/"):
                folder = names[0]
            listed.setdefault(folder if entry.group(1) else "", []).extend(names)
        return listed

    def test_repository_layout_lists_files_that_exist(self):
        listed = self.layout()
        self.assertGreaterEqual(sum(map(len, listed.values())), 20, "the layout was not found")
        for folder, names in listed.items():
            for name in names:
                with self.subTest(path=folder + name):
                    self.assertTrue((REPO / folder / name).exists())

    def test_repository_layout_lists_what_steps_7_and_8_run(self):
        # The functions the two steps call, in either tree mode, and the Java program step 8 compiles.
        called = (pipeline.plan_rarefaction, pipeline.create_rarefaction_fastas, pipeline.run_rarefaction,
                  pipeline.run_ecosim_batch, EcoSimSteps)
        needed = {Path(inspect.getsourcefile(function)).name for function in called} | {DRIVER.name}
        self.assertEqual(sorted(needed - set(self.layout()["steps/"])), [])


class RarefactionRunsTest(unittest.TestCase):
    """What the README says steps 7 to 10 do when a run is repeated, stops or cannot go on, held to runs of
    those steps on a toy species with a stand-in for EcoSim."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.toy = ToySpecies(tmp.name)
        self.keeping_the_inputs = DEFAULT_KEEP | {"rarefaction"}

    def test_step_7_that_can_draw_nothing_leaves_the_earlier_run_as_it_was(self):
        status, printed, _ = self.toy.run(7, 9, keep=self.keeping_the_inputs)
        self.assertIsNone(status, printed)
        earlier = self.toy.files()
        # The toy species has two core genes, and the whole core genome is left out.
        status, printed, _ = self.toy.run(7, 9, gene_counts=[5], full_core=False)
        self.assertEqual(status, 1, printed)
        (quote,), row = troubleshooting_row("(step 7)")
        self.assertIn(quote, printed)
        self.assertEqual(self.toy.files(), earlier)
        self.assertIn("step 7 stops with an error before it removes anything", step_row(7))
        for way_on in ("--gene-counts", "--no-full-core"):  # the two the error message gives
            with self.subTest(way_on=way_on):
                self.assertIn(way_on, printed.rpartition("Error: ")[2])
                self.assertIn(f"`{way_on}`", row.split("|")[2])

    def earlier_run(self, toy):
        """A run of steps 7 to 9 that keeps its inputs, and in its results folder what the steps after step 9
        and the analyses of --niche, --ani and --gene-content would have added: the clade-support table, those
        analyses' tables and a figure. Returns (the files of the results folder that are made of the run's
        ecotypes, the plots folder)."""
        status, printed, _ = toy.run(7, 9, keep=self.keeping_the_inputs)
        self.assertIsNone(status, printed)
        added = ("ecotype_tree_support.csv", *pipeline.NICHE_TABLES, *pipeline.ADD_ON_TABLES)
        for name in added:
            (toy.results / name).write_text("a table of the earlier run\n")
        plots = toy.results / "ecotype_plots"
        plots.mkdir()
        (plots / "full_core_genome_results.png").write_text("a figure of the earlier run")
        made_of_them = (FULL_CORE_XML, STORE, COUNTS_TABLE, *COMPARISON_TABLES, "ecotype_summary.csv",
                        "ecotype_membership.csv", *added)
        self.assertEqual([name for name in made_of_them if not (toy.results / name).exists()], [])
        return made_of_them, plots

    def test_step_7_removes_the_results_of_the_subsets_it_replaces(self):
        made_of_them, plots = self.earlier_run(self.toy)
        status, printed, _ = self.toy.run(7, 7)
        self.assertIsNone(status, printed)
        self.assertEqual([name for name in made_of_them if (self.toy.results / name).exists()], [])
        self.assertFalse(plots.exists())
        row = step_row(7)
        self.assertIn(f"removes that run's EcoSim results, stored replicates and `{COUNTS_TABLE}`", row)
        self.assertIn("and with them everything else that step 8 removes of an earlier run (see step 8): the summary, "
                      "the membership and the other tables made of those results, and the plots", row)
        # Nothing is left that step 9 could take for the results of the step 8 that has not run yet.
        status, printed, _ = self.toy.run(9, 10)
        self.assertEqual(status, 1, printed)
        (quote,), of_step_9 = troubleshooting_row("(step 9 or 10)")
        self.assertIn(quote, printed.rpartition("Error: ")[2])
        (in_the_quick_start,) = [line for line in QUICKSTART.splitlines() if line.startswith(f"| `{quote}`")]
        for where, text, said in (
                ("step 7", row, "so a start at step 9 straight after such a step 7 stops and says that step 8 has "
                                "not finished"),
                ("step 9", step_row(9), "and the one a step 7 leaves once it has drawn the gene subsets anew"),
                ("Resuming", section("### Resuming"), "It says the same after a step 7 that drew the gene subsets "
                                                      "anew and no step 8"),
                ("Outputs", section("## Outputs"), "and so does a step 7 that draws the gene subsets anew"),
                ("Troubleshooting", of_step_9, "or because step 7 drew the gene subsets anew"),
                ("the quick start", in_the_quick_start, "or step 7 drew the gene subsets again since it ran")):
            with self.subTest(where=where):
                self.assertIn(said, text)

    def test_on_the_shared_tree_ecosim_is_given_the_genomes_names_and_no_alignment(self):
        status, printed, _ = self.toy.run(7, 7)
        self.assertIsNone(status, printed)
        # What step 7 leaves for step 8 to hand to EcoSim: the names, with no sequence of the alignment.
        self.assertEqual([path.name for path in self.toy.inputs.iterdir()], [NAMES_FASTA])
        names = (self.toy.inputs / NAMES_FASTA).read_text()
        self.assertEqual(sorted(re.findall(r"^>(\S+)$", names, re.M)), sorted(ToySpecies.GENOMES))
        self.assertEqual([sequence for sequence in ToySpecies.GENOMES.values() if sequence in names], [])
        status, printed, ecosim = self.toy.run(8, 9)
        self.assertIsNone(status, printed)
        self.assertEqual([(read.name, tree.name) for read, tree in ecosim.prepared],
                         [(NAMES_FASTA, self.toy.tree.name)])
        self.assertIn("step 7 writes only the list of genome names that EcoSim reads", step_row(7))
        self.assertIn("On the shared tree step 8 no longer gives EcoSim an alignment to read, only the genomes' names",
                      section("## Requirements"))

    def test_troubleshooting_quotes_what_a_run_says_without_java_or_the_jar(self):
        quoted, row = troubleshooting_row("needs Java")
        with tempfile.TemporaryDirectory() as d, mock.patch("shutil.which", return_value=None):
            # Before the run, on a machine without Java ...
            (Path(d) / "ecosim" / "bin").mkdir(parents=True)  # without the helpers' folder the run is refused for that
            with mock.patch.object(pipeline, "ECOSIM_DIR", str(Path(d) / "ecosim")):
                code, before_the_run = run_main("--species", "Toy species", "--workdir", d, "--start-step", 8)
            # ... and at step 8, should Java have gone since:
            with self.assertRaises(EcoSimStepsError) as without_java:
                EcoSimSteps(REPO / "tools" / "ecosim.jar", REPO / "tools", Path(d, "scratch"))
        self.assertEqual(code, 2, before_the_run)
        # ... or the jar. Step 8 looks for it before anything else, and removes nothing of the earlier run.
        self.toy.run(7, 9, keep=self.keeping_the_inputs)
        earlier = self.toy.files()
        self.toy.jar.unlink()
        status, without_the_jar, ecosim = self.toy.run(8, 9)
        self.assertEqual((status, ecosim.runs), (1, []), without_the_jar)
        self.assertEqual(self.toy.files(), earlier)
        said = {"before the run": before_the_run.rpartition("error: ")[2],
                "at step 8, without java": str(without_java.exception), "at step 8, without the jar": without_the_jar}
        self.assertEqual(len(quoted), len(said), row)
        for when, text in said.items():
            with self.subTest(when=when):
                # Each is quoted, by a message of its own that the other two do not hold.
                mine = [message for message in quoted if message in text]
                self.assertEqual(len(mine), 1, f"{quoted}\n{text}")
                self.assertFalse(any(mine[0] in other for other in said.values() if other is not text))
        # The way on that the message for the jar gives.
        self.assertIn("ECOSIM_JAR", without_the_jar)
        self.assertIn("`ECOSIM_JAR`", row)

    def test_resuming_quotes_the_refusal_of_inputs_set_up_for_other_genomes(self):
        self.toy.run(7, 7)
        self.toy.tree.write_text(self.toy.TREE.replace("e:", "a_genome_step_7_did_not_see:"))
        status, printed, ecosim = self.toy.run(8, 9)
        self.assertEqual(status, 1, printed)
        self.assertEqual(ecosim.runs, [])
        resuming = section("### Resuming")
        refusal = "were set up for other genomes than the rooted tree"
        self.assertIn(refusal, printed)
        self.assertIn(f"`{refusal}`", resuming)
        (quote,), row = troubleshooting_row("were set up for other genomes")
        # "..." in the quote stands for what differs from one run to the next.
        self.assertRegex(printed, ".*".join(map(re.escape, quote.split("..."))))
        # The way on is the one the refusal gives.
        self.assertIn("Start at step 7", printed.rpartition("Error: ")[2])
        self.assertIn("Start at step 7", resuming)
        self.assertIn("`--start-step 7`", row)

    def test_resuming_says_which_replicates_a_start_at_step_8_takes_over(self):
        resuming = section("### Resuming")
        ecosim_dir = toy_helper_programs(self.toy.base.parent)
        with mock.patch.object(pipeline, "ECOSIM_DIR", str(ecosim_dir)):
            # A step 8 that stops for want of a result at the largest gene number keeps the replicates that were done.
            status, printed, _ = self.toy.run(7, 8, FakeEcoSimSteps(no_result_for_the_whole_core_genome))
            self.assertEqual(status, 1, printed)
            # With them it keeps how they were fitted and a checksum of each file that a start at step 8 reads:
            # of EcoSim its jar and the helper programs that step 8 starts.
            read = (self.toy.tree, self.toy.inputs / NAMES_FASTA, self.toy.results / "rarefaction_genes.csv",
                    self.toy.jar, *(ecosim_dir / "bin" / name for name in HELPER_PROGRAMS))
            made_from = json.loads((self.toy.inputs / "ecosim_runs" / MADE_FROM).read_text())
            self.assertEqual(made_from.pop("fit"), "each")
            self.assertEqual(sorted(made_from.values()),
                             sorted(hashlib.sha256(file.read_bytes()).hexdigest() for file in read))
            # Started again at step 8, it says how many there are and runs only the others: here the whole core
            # genome's. Another file of the helpers' folder that has changed since is nothing to it.
            (ecosim_dir / "bin" / "fasttree").write_text("built again\n")
            status, printed, ecosim = self.toy.run(8, 8, FakeEcoSimSteps(no_result_for_the_whole_core_genome))
            self.assertEqual(status, 1, printed)
            self.assertIn("2 replicate(s) are already done", printed)
            self.assertEqual({length for _, _, length in ecosim.runs}, {10})
        self.assertIn("A replicate is taken over only by a run that starts at step 8 with the same "
                      "`--rarefaction-fit`, and only if it was made from what that run reads: the same rooted tree, "
                      "genome names, gene subsets, EcoSim jar and helper programs", resuming)
        self.assertIn(f"`{MADE_FROM}` in that folder holds the `--rarefaction-fit` and a checksum of each of those "
                      "files", resuming)
        names = ", ".join(f"`{name}`" for name in HELPER_PROGRAMS[:-1]) + f" and `{HELPER_PROGRAMS[-1]}`"
        self.assertEqual(len(HELPER_PROGRAMS), 5)
        self.assertIn(f"they are the five that step 8 starts ({names} in the `bin/` folder of `ECOSIM_DIR`), and no "
                      "other file of that folder", resuming)
        self.assertIn("it says how many there are and runs only the others", resuming)
        # Not after the tree was built again, nor with another EcoSim (its jar or one of those programs), nor
        # with the other way of fitting: the replicates that were done are not this run's, and every replicate
        # is run.
        made_from_another = ("made from another tree, other gene subsets or another EcoSim than this run's, or with "
                             "the other ")
        self.assertIn(made_from_another + "`--rarefaction-fit`", resuming)
        for changed in ("the rooted tree", "the EcoSim jar", *HELPER_PROGRAMS, "the --rarefaction-fit"):
            with self.subTest(changed=changed), tempfile.TemporaryDirectory() as d:
                toy, ecosim_dir = ToySpecies(d), toy_helper_programs(d)
                with mock.patch.object(pipeline, "ECOSIM_DIR", str(ecosim_dir)):
                    toy.run(7, 8, FakeEcoSimSteps(no_result_for_the_whole_core_genome))
                    if changed == "the rooted tree":
                        toy.tree.write_text(toy.TREE.replace("a:0.1", "a:0.2"))
                    elif changed == "the EcoSim jar":
                        toy.jar.write_text("another build")
                    elif changed in HELPER_PROGRAMS:
                        (ecosim_dir / "bin" / changed).write_text("another build")
                    fit = "once" if changed == "the --rarefaction-fit" else "each"
                    status, printed, ecosim = toy.run(8, 9, rarefaction_fit=fit)
                self.assertIsNone(status, printed)
                self.assertIn(made_from_another + "--rarefaction-fit", printed)
                self.assertNotIn("already done", printed)
                self.assertEqual(sum(step in ("fit", "demarcation") for step, _, _ in ecosim.runs), len(toy.counts()))

    def test_resuming_says_which_way_a_start_at_step_8_without_the_option_runs_its_replicates(self):
        resuming = section("### Resuming")

        def interrupted(toy):
            """A step 8 with one fit for every replicate, interrupted when three of its four replicates are done."""
            with self.assertRaises(KeyboardInterrupt):
                toy.run(7, 9, Saying("genome_t2", KeyboardInterrupt()), rarefaction_fit="once")
            self.assertEqual(json.loads((toy.inputs / "ecosim_runs" / MADE_FROM).read_text())["fit"], "once")

        # The record of the folder: begun by a run that fitted every replicate, then the resume that was
        # interrupted, then the entry of a start at step 8 that is not given the option (it says the default).
        record = self.toy.base / "run_parameters.json"
        record.write_text(json.dumps({"rarefaction_fit": "each", "invocations": [
            {"start_step": 7, "rarefaction_fit": "once"}, {"start_step": 8, "rarefaction_fit": "each"}]}))
        interrupted(self.toy)
        # Started again at step 8 without the option, the run goes on with the one fit and says so.
        status, printed, ecosim = self.toy.run(8, 9, step_done=lambda step, **settled: pipeline._record_step_settings(
            str(self.toy.base), step, **settled))
        self.assertIsNone(status, printed)
        quote = re.search(r"the run says that it goes on that way \(`([^`]+)`\)", resuming).group(1)
        (said,) = [line for line in printed.splitlines() if quote in line]
        self.assertIn("were run with --rarefaction-fit once", said)
        self.assertIn("3 replicate(s) are already done", printed)
        self.assertEqual([run[:2] for run in ecosim.runs if run[0] != "intervals"],
                         [("demarcation", "full_core_genome_t2_project.xml")])
        self.assertEqual({row["fit"] for row in self.toy.counts()}, {"once"})
        self.assertIn("A start at step 8 that leaves `--rarefaction-fit` out runs its replicates the way the ones it "
                      "finds were run, so `once` need not be given again", resuming)
        self.assertIn("A start at step 8 without the option goes on the way the replicates of an interrupted step 8 "
                      "were run", option_entry("--rarefaction-fit"))
        # Step 8 puts that way at the top of the record, and into the entry of the start that took it over.
        top = json.loads(record.read_text())
        self.assertEqual((top["rarefaction_fit"], top["invocations"][-1]["rarefaction_fit"]), ("once", "once"))
        self.assertIn("and the way it ran the replicates on the shared tree (`rarefaction_fit`, also in the entry of a "
                      "start that left the option out and went on the way an interrupted run's replicates were run)",
                      section("## Outputs"))
        # Given the other value, the start runs every replicate anew, as the message itself says.
        self.assertIn("--rarefaction-fit each runs every replicate anew", said)
        with tempfile.TemporaryDirectory() as d:
            toy = ToySpecies(d)
            interrupted(toy)
            status, printed, ecosim = toy.run(8, 9, rarefaction_fit="each")
            self.assertIsNone(status, printed)
            self.assertNotIn("already done", printed)
            self.assertEqual(sum(step == "fit" for step, _, _ in ecosim.runs), len(toy.counts()))
            self.assertEqual({row["fit"] for row in toy.counts()}, {"each"})
            self.assertIn("Given the other value, it runs every replicate anew", resuming)
        with tempfile.TemporaryDirectory() as d:
            # Without the option and without such replicates, every replicate is fitted anew: the default.
            toy = ToySpecies(d)
            status, printed, _ = toy.run(7, 9)
            self.assertIsNone(status, printed)
            self.assertEqual({row["fit"] for row in toy.counts()}, {"each"})
            self.assertNotIn(quote, printed)
        for where, text in (("the parser", parser_help("--rarefaction-fit")),
                            ("the option list", option_entry("--rarefaction-fit"))):
            with self.subTest(where=where):
                self.assertIn("(default: each)", text)

    def test_a_start_at_step_8_runs_the_whole_core_genome_as_often_as_step_7_drew(self):
        self.toy.run(7, 7, replicates=3)
        status, printed, ecosim = self.toy.run(8, 9, replicates=5)
        self.assertIsNone(status, printed)
        self.assertEqual([row["level"] for row in self.toy.counts()], ["1"] * 3 + [ALL_GENES] * 3)
        self.assertIn("not 5", printed)  # "it says so when the two differ"
        said = "as often as step 7 drew subsets for a gene number"
        resuming = section("### Resuming")
        for where, text in (("Resuming", resuming), ("step 8", step_row(8))):
            with self.subTest(where=where):
                self.assertIn(said, text)
        self.assertIn("a start at step 8 keeps it", option_entry("--replicates"))
        # Where step 7 drew no subset (the one gene number asked for is above the toy species' two genes),
        # it left no number to keep, and the whole core genome is run as often as the rerun says.
        with tempfile.TemporaryDirectory() as d:
            toy = ToySpecies(d)
            toy.run(7, 7, gene_counts=[5])
            status, printed, _ = toy.run(8, 9, replicates=3)
            self.assertIsNone(status, printed)
            self.assertEqual([row["level"] for row in toy.counts()], [ALL_GENES] * 3)
        self.assertIn("Only where step 7 drew no random subsets at all does the rerun's own `--replicates` count",
                      resuming)

    def test_resuming_says_what_a_step_8_that_stops_keeps_and_what_it_has_removed(self):
        quoted, _ = troubleshooting_row("`--start-step 8`")
        resuming = section("### Resuming")
        how_many = ["no", "one", "two", "three", "four"][len(quoted)]
        self.assertIn(f"Step 8 stops, with a non-zero exit status, in {how_many} cases", resuming)
        cases = (("EcoSim could not be started", EcoSimStepsError("no Java compiler")),
                 ("no replicate was run", UnreadableTree()),
                 ("EcoSim gave no result for the largest gene number", FakeEcoSimSteps(no_result)),
                 # A helper program that can no longer be started when one run of the whole core genome is done.
                 ("step 8 did not run every replicate", Saying("genome_t2", HELPER_NOT_STARTED)))
        self.assertEqual(sorted(quoted), sorted(message for message, _ in cases))
        for message, ecosim in cases:
            with self.subTest(message=message), tempfile.TemporaryDirectory() as d:
                toy = ToySpecies(d)
                toy.run(7, 9, keep=self.keeping_the_inputs)  # an earlier run, whose inputs are still there
                earlier = toy.files(toy.results)
                status, printed, _ = toy.run(8, 9, ecosim)
                self.assertEqual(status, 1, printed)
                self.assertIn(message, printed)
                # Kept, though this run was not told to keep them.
                self.assertTrue((toy.inputs / NAMES_FASTA).exists())
                self.assertTrue(toy.tree.exists())
                if isinstance(ecosim, Exception):
                    # "Step 8 compiles that program before it removes anything"
                    self.assertEqual(toy.files(toy.results), earlier)
                else:
                    # "In the last three the results of an earlier run are gone"
                    self.assertEqual(sorted(set(toy.files(toy.results)) - {"rarefaction_genes.csv"}), [])
        self.assertIn("Step 8 compiles that program before it removes anything", resuming)
        self.assertIn(f"In all {how_many} cases the rarefaction inputs and the rooted tree are **kept**, and so are "
                      "the replicates that did finish", resuming)
        self.assertIn("In the last three the results of an earlier run are gone", resuming)

    def test_resuming_quotes_what_the_log_gives_for_the_first_replicate_without_a_result(self):
        resuming = section("### Resuming")
        quote = re.search(r"`(gave no result in (\d+) tries\. [^`]+)`", resuming)
        self.assertEqual(int(quote.group(2)), 1 + EXTRA_TRIES)
        # Neither replicate of one gene gives a result, nor does the second run of the whole core genome, and
        # EcoSim ends each of those runs with the same lines.
        lines = [f"line {n} of what EcoSim printed" for n in range(1, 5)]
        status, printed, ecosim = self.toy.run(7, 9, Saying("_g1_|genome_t2", "\n".join(lines) + "\n"))
        self.assertIsNone(status, printed)  # "the run prints a warning and goes on"
        said = f"    sim_species_g1_t1 {quote.group(1)}\n" + "".join(f"      {line}\n" for line in lines)
        self.assertIn(said, printed)
        # "while the other replicates of the gene number are still running": before the first is counted as done.
        self.assertLess(printed.index(said), printed.index("1 of 4 replicates done"))
        # Said once: not for the second replicate of the gene number, and not "again at the next gene number".
        self.assertEqual(printed.count(quote.group(1)), 1)
        self.assertEqual(sum(name.startswith("full_core_genome_t2") for _, name, _ in ecosim.runs), 1 + EXTRA_TRIES)
        self.assertIn("The same reason is not printed again at the next gene number", resuming)
        # The replicates without a result are blank in the table, and the warning at the end counts them.
        self.assertEqual([row["ecotype_count"] for row in self.toy.counts()], ["", "", "2", ""])
        self.assertIn("Warning: 3 of 4 replicates gave no result", printed)
        self.assertIn(f"the replicate's `ecotype_count` is blank in `{COUNTS_TABLE}`", resuming)
        # Where EcoSim reported a helper program that failed, its report is what is shown, however much EcoSim
        # printed after it.
        with tempfile.TemporaryDirectory() as d:
            failed = "Running demarcation...\n" + "Error reading the output file.\n" * 112 + "\n".join(lines) + "\n"
            status, printed, _ = ToySpecies(d).run(7, 9, Saying("_g1_", failed))
        self.assertIsNone(status, printed)
        self.assertIn("      Running demarcation...\n      Error reading the output file. (112 times)\n", printed)
        self.assertNotIn(lines[-1], printed)
        self.assertIn("Where EcoSim reported a helper program that failed, the lines are the stage it was in and that "
                      "report, each once with how often it came", resuming)
        # Step 8's row and the troubleshooting row send the reader to those lines.
        self.assertIn("the log gives EcoSim's last lines for the first such replicate of a gene number", step_row(8))
        _, of_the_stops = troubleshooting_row("`--start-step 8`")
        self.assertIn(f"`gave no result in {1 + EXTRA_TRIES} tries`", of_the_stops)

    def test_resuming_says_what_step_8_does_when_ecosim_cannot_start_a_helper_program(self):
        resuming = section("### Resuming")
        said = "EcoSim could not start one of its helper programs"
        # At the first replicate, as on a machine whose helper programs are built for another.
        status, printed, ecosim = self.toy.run(7, 9, Saying("", HELPER_NOT_STARTED))
        self.assertEqual(status, 1, printed)
        self.assertEqual([name for _, name, _ in ecosim.runs], ["sim_species_g1_t1_project.xml"])
        self.assertIn("the replicate that met it is not tried again and no other is started", resuming)
        # The run says so, with EcoSim's own line on the program, and every place that names the message has it.
        self.assertIn(said, printed)
        self.assertIn("is not executable or was not found", printed.partition(said)[2])
        for where, text in (("Resuming", resuming), ("Installation", section("### 1. Environment and dependencies")),
                            ("Troubleshooting", troubleshooting_row("`--start-step 8`")[1]),
                            ("the quick start", QUICKSTART)):
            with self.subTest(where=where):
                self.assertIn(f"`{said}`", text)
        # No replicate of the largest gene number was done, so the step ends as in the third case.
        self.assertIn("EcoSim gave no result for the largest gene number", printed.rpartition("Error: ")[2])
        self.assertIn("where none has, its last line is the third case's", resuming)
        at_the_first = "step 8 stops at its first replicate"
        for where, text, stops in (("Requirements", section("## Requirements"), at_the_first),
                                   ("Configuration", section("### Configuration"), at_the_first),
                                   ("step 8", step_row(8), "step 8 stops without running the rest")):
            with self.subTest(where=where):
                self.assertIn(stops, text)
        # With one fit for every replicate it is that fit which meets the program.
        with tempfile.TemporaryDirectory() as d:
            status, printed, ecosim = ToySpecies(d).run(7, 9, Saying("", HELPER_NOT_STARTED), rarefaction_fit="once")
        self.assertEqual(status, 1, printed)
        self.assertEqual([run[:2] for run in ecosim.runs], [("fit", "full_core_genome_t1_project.xml")])
        self.assertIn("is not executable or was not found", printed)
        self.assertIn("EcoSim gave no result for the largest gene number", printed.rpartition("Error: ")[2])
        self.assertIn("With `--rarefaction-fit once` it is the one fit that meets such a program: the step stops as in "
                      "the third case, and the lines above its error give what EcoSim said of the program", resuming)
        # On a Mac whose helper programs are built for another processor it is Java that reports the program.
        (by_java,), of_intel_macs = troubleshooting_row("Intel Macs")
        self.assertTrue(helper_not_started(
            f'java.io.IOException: Cannot run program "/tools/bin/hillclimb": error=86, {by_java}'))
        self.assertIn("`ECOSIM_DIR`", of_intel_macs)
        self.assertIn("`--start-step 8`", of_intel_macs)

    def test_a_helper_program_that_cannot_be_started_chooses_no_demarcation_from_an_earlier_starts_replicates(self):
        resuming = section("### Resuming")
        # An earlier start was interrupted when it had run the whole core genome once ...
        with self.assertRaises(KeyboardInterrupt):
            self.toy.run(7, 9, Saying("genome_t2", KeyboardInterrupt()))
        # ... and in this one EcoSim cannot start its helper programs.
        status, printed, ecosim = self.toy.run(8, 9, Saying("", HELPER_NOT_STARTED))
        self.assertEqual(status, 1, printed)
        self.assertIn("3 replicate(s) are already done", printed)
        self.assertEqual([name for _, name, _ in ecosim.runs], ["full_core_genome_t2_project.xml"])
        quoted, _ = troubleshooting_row("`--start-step 8`")
        (message,) = [quote for quote in quoted if quote in printed.rpartition("Error: ")[2]]
        self.assertEqual(message, "step 8 did not run every replicate")
        self.assertIn("chooses no demarcation, not even where replicates of the largest gene number have a result, as "
                      f"they do after an earlier start that was interrupted (`{message}`)", resuming)
        self.assertEqual([name for name in (FULL_CORE_XML, STORE, COUNTS_TABLE)
                          if (self.toy.results / name).exists()], [])
        # The replicates that did finish are kept, and --start-step 8 goes on from them once the programs start.
        kept = read_store(self.toy.inputs / "ecosim_runs" / "replicates_so_far.jsonl.gz")
        self.assertEqual([row["ecotype_count"] for row in kept], [2, 2, 2])
        status, printed, ecosim = self.toy.run(8, 9)
        self.assertIsNone(status, printed)
        self.assertIn("3 replicate(s) are already done", printed)
        self.assertEqual([name for step, name, _ in ecosim.runs if step == "fit"], ["full_core_genome_t2_project.xml"])

    def test_resuming_says_what_ctrl_c_does_to_step_8(self):
        # Ctrl-C reaches EcoSim as well as the pipeline: the runs in flight end as failed ones, and a moment
        # later the pipeline sees the interrupt. Here it does so as it is about to save its progress for the
        # first time: one replicate has finished, and nothing is saved yet.
        ended, save = threading.Event(), rarefaction_counts.write_store

        class Killed(FakeEcoSimSteps):
            def run(self, mode, project, output, threads=1, timeout=None):
                if Path(project).name == "sim_species_g1_t1_project.xml":
                    return super().run(mode, project, output, threads, timeout)
                self.runs.append((mode, Path(project).name, None))
                ended.wait(5)  # in EcoSim until the interrupt has come
                return False, ""

        def interrupted_before_the_first_save(path, rows):
            if not ended.is_set():
                ended.set()
                time.sleep(0.05)  # EcoSim's runs have ended before the interrupt is seen here
                raise KeyboardInterrupt
            save(path, rows)  # the save on the way out of the step, and every later one

        # Four replicates of the one gene number, two at a time, so that one of them waits to be started. The
        # pause before a replicate is tried again is long enough for the interrupt to be seen, as the module's is.
        ecosim = Killed()
        with mock.patch.object(rarefaction_counts, "RETRY_PAUSE", 2), \
                mock.patch.object(rarefaction_counts, "write_store", interrupted_before_the_first_save), \
                self.assertRaises(KeyboardInterrupt):
            self.toy.run(7, 9, ecosim, replicates=4, threads=2)
        started = [name for _, name, _ in ecosim.runs]
        self.assertEqual(len(started), len(set(started)), started)  # none was tried again
        self.assertLessEqual(len(started), 3, started)  # the one that was done and the two in flight
        self.assertEqual([name for name in started if name.startswith("full_core_genome")], [])
        saved = read_store(self.toy.inputs / "ecosim_runs" / "replicates_so_far.jsonl.gz")
        self.assertEqual([(row["file"], row["ecotype_count"]) for row in saved], [("sim_species_g1_t1", 2)])
        resuming = section("### Resuming")
        self.assertIn("Interrupted with Ctrl-C, it ends at once: the replicates that were in EcoSim are not tried "
                      "again, none that was waiting is started, and those that had finished are saved", resuming)
        # --start-step 8 goes on from them.
        status, printed, again = self.toy.run(8, 9)
        self.assertIsNone(status, printed)
        self.assertIn("1 replicate(s) are already done", printed)
        self.assertNotIn("sim_species_g1_t1_project.xml", [name for _, name, _ in again.runs])
        self.assertIn("The same holds for a step 8 that was interrupted", resuming)

    def test_resuming_says_how_often_step_8_saves_its_progress(self):
        # A hundred replicates: fifty subsets of one gene and fifty runs of the whole core genome.
        with mock.patch.object(rarefaction_counts, "write_store", wraps=rarefaction_counts.write_store) as saved:
            status, printed, _ = self.toy.run(7, 8, replicates=50)
        self.assertIsNone(status, printed)
        progress = [call for call in saved.call_args_list if Path(call.args[0]).name == "replicates_so_far.jsonl.gz"]
        self.assertEqual(Path(progress[0].args[0]).parent, self.toy.inputs / "ecosim_runs")
        self.assertEqual(len(progress), 20 + 2)  # twenty times on the way, and after each of the two gene numbers
        self.assertEqual(printed.count("of 100 replicates done"), 20)
        self.assertIn("Step 8 also saves its progress in `rarefaction_fastas_<alignment>/ecosim_runs/` as it goes, "
                      "about twenty times during the run, at least once a minute while replicates finish, and after "
                      "every gene number", section("### Resuming"))
        self.assertEqual(rarefaction_counts.CHECKPOINT_SECONDS, 60)

    def test_resuming_says_that_the_windows_stop_leaves_step_8_no_chance_of_a_last_save(self):
        window = load_window()
        runner = window.PipelineRunner()
        runner._proc = mock.Mock(pid=4242, **{"poll.side_effect": [None, 0]})  # running, and ended by the signal
        with mock.patch.object(window.os, "killpg") as sent, mock.patch.object(window.os, "getpgid", return_value=4242):
            runner.stop()
        self.assertEqual([call.args for call in sent.call_args_list], [(4242, signal.SIGTERM)])
        # Python ends at that signal without running the lines that save on the way out of step 8, which are
        # for Ctrl-C and for errors. Neither the pipeline nor the replicates' runner asks to be told of it.
        for module in (pipeline, rarefaction_counts):
            with self.subTest(module=module.__name__):
                self.assertNotIn("SIGTERM", inspect.getsource(module))
        self.assertIn("A run that is ended without the chance of that last save (the window's **Stop** ends it so, as "
                      "does a machine that goes down) therefore runs again only the replicates that finished after the "
                      "last save", section("### Resuming"))

    def test_the_outputs_name_the_ecotype_bootstraps_columns_and_its_gene_number(self):
        outputs = section("## Outputs")
        self.assertIn(f"├── {rarefaction_counts.BOOTSTRAP_TABLE}", outputs)
        self.assertIn("# " + ",".join(rarefaction_counts.BOOTSTRAP_COLUMNS) + ":", outputs)
        self.assertEqual(rarefaction_counts.BOOTSTRAP_GENES, 500)
        self.assertIn("one ecotype in a run of 500 genes", outputs)

    def test_a_start_at_step_10_after_a_step_7_without_its_step_8_is_refused_as_the_readme_says(self):
        status, printed, _ = self.toy.run(7, 7)
        self.assertIsNone(status, printed)
        before = self.toy.files()
        status, printed, _ = self.toy.run(10, 10)
        quote = re.search(r"before it removes anything \(`([^`]+)`\)", section("### Resuming")).group(1)
        self.assertEqual(status, 1, printed)
        self.assertIn(quote, printed)
        self.assertEqual(self.toy.files(), before)  # the sorted alignment, which steps 7 and 8 read, among them

    def test_resuming_quotes_the_refusal_of_a_tree_of_other_genomes_than_the_sorted_alignment(self):
        resuming = section("### Resuming")
        quote = re.search(r"without the tree being built again \(`([^`]+)`\): start at step 5", resuming).group(1)
        of_other_genomes = self.toy.TREE.replace("e:", "a_genome_step_4_has_left_out:")
        unrooted = self.toy.temp / "trees_final" / "core_gene_alignment_sorted_tree.nwk"
        unrooted.parent.mkdir()
        for step, tree in ((6, unrooted), (7, self.toy.tree)):
            with self.subTest(start_step=step):
                tree.write_text(of_other_genomes)
                before = self.toy.files()
                status, printed, _ = self.toy.run(step, 9)
                self.assertEqual(status, 1, printed)
                refused = printed.rpartition("Error: ")[2]
                self.assertIn(f"cannot start at step {step}", refused)
                self.assertIn(quote, refused)
                self.assertIn("Start at step 5", refused)
                self.assertEqual(self.toy.files(), before)

    def test_resuming_quotes_the_refusals_of_a_start_at_step_8_that_reads_more_than_ecosim_does(self):
        resuming = section("### Resuming")
        without_the_alignment, without_the_coordinates = re.search(
            r"the start is refused \(`([^`]+)`, or `([^`]+)`\)", resuming).groups()
        status, printed, _ = self.toy.run(7, 7)
        self.assertIsNone(status, printed)

        def refused(quote, **options):
            """What a start at step 8 with these options is refused for, which the quote has to give ("..."
            stands for what differs from one run to the next). It has run and removed nothing."""
            before = self.toy.files()
            status, printed, ecosim = self.toy.run(8, 9, **options)
            self.assertEqual((status, ecosim.runs), (1, []), printed)
            self.assertEqual(self.toy.files(), before)
            said = printed.rpartition("Error: ")[2]
            self.assertRegex(said, ".*".join(map(re.escape, quote.split("..."))))
            return said

        # The sorted alignment, which MED reads and by which the two methods' rarefactions are cut out.
        aligned = self.toy.sorted_fasta.read_text()
        self.toy.sorted_fasta.unlink()
        self.assertIn("Start at step 4", refused(without_the_alignment, med=True))
        self.assertIn("Start at step 4", refused(without_the_alignment.replace("--med", "--fastbaps"), fastbaps=True))
        self.toy.sorted_fasta.write_text(aligned)
        # Panaroo's gene coordinates: step 3 makes them again from the annotations, and without those an earlier
        # step has to run.
        self.toy.header.unlink()
        self.assertIn("Start at step 2 or earlier", refused(without_the_coordinates, med=True))
        annotation = self.toy.base / "intermediate_bakta" / "GCA_1" / "GCA_1.gff3"
        annotation.parent.mkdir(parents=True)
        annotation.write_text("##gff-version 3\n")
        self.assertIn("Start at step 3,", refused(without_the_coordinates, med=True))
        self.assertIn("with the step to start at instead: step 4 for the sorted alignment and step 3 for the gene "
                      "coordinates, or an earlier one where what that step reads is gone as well", resuming)
        # "Leaving the option out runs step 8 without the method."
        status, printed, _ = self.toy.run(8, 9)
        self.assertIsNone(status, printed)
        self.assertEqual({row["method"] for row in self.toy.counts()}, {"ecosim"})
        self.assertIn("Leaving the option out runs step 8 without the method", resuming)

    def test_a_step_8_that_was_stopped_after_it_saved_the_result_is_warned_of_and_completed_at_step_8(self):
        resuming = section("### Resuming")
        # Stopped while MED's numbers for the gene subsets were counted: the species' result is saved by then.
        with mock.patch.object(pipeline, "med_rarefaction_counts", side_effect=KeyboardInterrupt), \
                self.assertRaises(KeyboardInterrupt):
            self.toy.run(7, 10, med=True)
        self.assertTrue((self.toy.results / FULL_CORE_XML).exists())
        # A start at step 9 goes on with that result and warns; the run that ends there keeps the sorted alignment.
        status, printed, _ = self.toy.run(9, 10)
        self.assertIsNone(status, printed)
        warning = re.search(r"goes on with it, with a warning \(`([^`]+)`\)", resuming).group(1)
        self.assertIn(f"Warning: {warning}", printed)
        kept = re.search(r"\(`(Kept: [^`]+)`\)", resuming).group(1)
        self.assertIn(kept.replace("<alignment>", "core_gene_alignment"), printed)
        self.assertTrue(self.toy.sorted_fasta.exists())
        self.assertIn("goes on with that result and warns that step 8 did not finish", step_row(9))
        for where, text in (("Resuming", resuming), ("Outputs", section("## Outputs"))):
            with self.subTest(where=where):
                self.assertRegex(text, r"(?:unless|except while) a step 8 of the folder is unfinished")
        # The start at step 8 that completes it goes on from the replicates that are done and reads the sorted
        # alignment for MED. With step 8 complete, the run that finishes deletes the folder as any other does.
        status, printed, ecosim = self.toy.run(8, 10, med=True)
        self.assertIsNone(status, printed)
        self.assertIn("4 replicate(s) are already done", printed)
        self.assertEqual([step for step, _, _ in ecosim.runs], ["intervals"])
        self.assertEqual({row["method"] for row in self.toy.counts()}, {"ecosim", "med"})
        self.assertFalse(self.toy.temp.exists())
        self.assertIn("once step 8 is complete a run that finishes deletes the folder as any other does", resuming)

    def test_step_8_row_names_what_it_removes_of_an_earlier_run(self):
        there, plots = self.earlier_run(self.toy)
        removed = step_row(8).partition("only then removes")[2].split(". ")[0]
        named = re.findall(r"`([^`]+\.csv)`", removed)
        self.assertEqual(named, ["ecotype_summary.csv", "ecotype_membership.csv", "ecotype_tree_support.csv"])
        self.assertEqual(sorted(set(named) - set(there)), [])
        # The other analyses' tables are named by their options, and the figures by their folder.
        self.assertIn("the rarefaction's tables and stored replicates, the tables of `--niche`, `--ani` and "
                      f"`--gene-content`, and the `{plots.name}/` folder", removed)
        for name in pipeline.ADD_ON_TABLES:
            self.assertTrue(any(name in parser_help(option) for option in ("--ani", "--gene-content")), name)
        # A step 8 that then ends without a result has put nothing in their place.
        status, printed, _ = self.toy.run(8, 8, FakeEcoSimSteps(no_result))
        self.assertEqual(status, 1, printed)
        self.assertEqual([name for name in there if (self.toy.results / name).exists()], [])
        self.assertFalse(plots.exists())
        # Two of them are tables that no --discard removes, which the text on those says too.
        always = next(line for line in section("## Outputs").splitlines() if "are always kept" in line)
        self.assertIn(f"step 8, for one, removes the earlier run's `ecotype_summary.csv` and `{COUNTS_TABLE}` "
                      "before it runs the replicates", always)

    def test_resuming_says_what_one_fit_that_cannot_be_used_does_to_the_step(self):
        for case, ecosim in (("no result", FakeEcoSimSteps(no_result)),
                             ("a likelihood that is no number", FakeEcoSimSteps(likelihood="NaN"))):
            with self.subTest(case=case), tempfile.TemporaryDirectory() as d:
                toy = ToySpecies(d)
                status, printed, _ = toy.run(7, 9, ecosim, rarefaction_fit="once")
                self.assertEqual(status, 1, printed)
                # Only the one fit was asked of EcoSim, and no replicate has a number of ecotypes.
                self.assertEqual({run[:2] for run in ecosim.runs}, {("fit", "full_core_genome_t1_project.xml")})
                self.assertEqual([name for name in (STORE, COUNTS_TABLE, FULL_CORE_XML)
                                  if (toy.results / name).exists()], [])
                self.assertTrue((toy.inputs / NAMES_FASTA).exists())
        self.assertIn("or a fit whose rates or likelihood are not finite numbers, no replicate has a number of "
                      "ecotypes and the step stops", section("### Resuming"))

    def test_step_9_stops_where_step_8_has_not_finished(self):
        status, printed, _ = self.toy.run(7, 8, FakeEcoSimSteps(no_result))
        self.assertEqual(status, 1, printed)
        status, printed, _ = self.toy.run(9, 10)
        self.assertEqual(status, 1, printed)
        (quote,), row = troubleshooting_row("(step 9 or 10)")
        self.assertIn(quote, printed.rpartition("Error: ")[2])
        self.assertIn("says that step 8 has not finished", section("### Resuming"))
        self.assertIn("neither an EcoSim result nor an `ecotype_summary.csv`", step_row(9))
        # The way on is the one the error gives.
        self.assertIn("--start-step 8", printed.rpartition("Error: ")[2])
        self.assertIn("`--start-step 8`", row)

    def compared(self, toy, name):
        """The rows of one of the tables step 9 makes by comparing the replicates with the species' result."""
        with open(toy.results / name, newline="") as handle:
            return list(csv.DictReader(handle))

    def test_step_9_row_says_which_runs_of_the_whole_core_genome_the_species_result_is_compared_with(self):
        # Three runs of the whole core genome. Two give the same two ecotypes, so one of those two is the
        # species' result; the third puts every genome in an ecotype of its own.
        answers = iter([two_ecotypes, two_ecotypes, lambda length, names: [[name] for name in names]])

        def in_turn(length, names):
            return next(answers)(length, names) if length == 10 else two_ecotypes(length, names)

        status, printed, _ = self.toy.run(7, 9, FakeEcoSimSteps(in_turn), replicates=3)
        self.assertIsNone(status, printed)
        row = step_row(9)
        # The runs of the whole core genome are the last level, in the first two tables under the number of
        # its genes (the toy species has two). The result keeps its row there and is counted with the others ...
        per_replicate = self.compared(self.toy, "rarefaction_comparison.csv")
        self.assertEqual([(run["gene_count"], run["ecotype_count"]) for run in per_replicate[-3:]],
                         [("2", "2"), ("2", "2"), ("2", "5")])
        self.assertTrue(all(run["file"].startswith(FULL_CORE_NAME) for run in per_replicate[-3:]), per_replicate)
        per_gene_number = self.compared(self.toy, "rarefaction_by_gene_count.csv")
        self.assertEqual([level["gene_count"] for level in per_gene_number], ["1", "2"])
        whole = per_gene_number[-1]
        self.assertEqual([whole[column] for column in ("replicates", "min_ecotypes", "max_ecotypes", "modal_ecotypes",
                                                       "modal_replicates")], ["3", "2", "5", "2", "2"])
        self.assertIn("The runs of the whole core genome are the last level of these three tables: the first two list "
                      "them under the number of its genes", row)
        self.assertIn("It keeps its row in `rarefaction_comparison.csv` and is counted among its level's replicates "
                      "and numbers of ecotypes in `rarefaction_by_gene_count.csv`", row)
        for where, text in (("the first results", section("### 6. Read the results")),
                            ("Outputs", section("## Outputs"))):
            with self.subTest(where=where):
                self.assertRegex(text, r"(?:The whole core genome is the last row, under the number of its genes"
                                       r"|the same per gene number, the whole core genome last)")
        # ... but it is not compared with itself. Of the two other runs one is the same demarcation, and the
        # other recovers one of its two ecotypes (the genome that is alone in both).
        averages = ("mean_adjusted_rand_index", "mean_full_core_ecotypes_recovered")
        self.assertEqual([whole[column] for column in averages], ["0.5000", "0.7500"])
        support = self.compared(self.toy, "ecotype_support.csv")
        self.assertEqual(list(support[0]), ["ecotype", "size", "support_g1", WHOLE_CORE_SUPPORT, "members"])
        self.assertEqual({ecotype["members"]: ecotype[WHOLE_CORE_SUPPORT] for ecotype in support},
                         {"a": "1.0000", "b;c;d;e": "0.5000"})
        self.assertIn(f"in `ecotype_support.csv` their column is `{WHOLE_CORE_SUPPORT}` (a gene number's is "
                      "`support_g<genes>`)", row)
        self.assertIn("but a result is not compared with itself: that level's "
                      + " and ".join(f"`{column}`" for column in averages)
                      + f", and `{WHOLE_CORE_SUPPORT}`, are those of the other runs of the whole core genome", row)
        self.assertIn(f"and of the other runs of the whole core genome ({WHOLE_CORE_SUPPORT})", section("## Outputs"))
        # The two support figures and the page take the column from the table, as their last, under the name
        # "all", and the figures' header says what it is in the words the row has for it.
        for_the_figures = visualize_ecotypes.load_rarefaction_support(str(self.toy.results))
        self.assertEqual(for_the_figures["gene_counts"], [1, "all"])
        the_other_runs = "the other runs of the whole core genome"
        self.assertIn(f"all = {the_other_runs}", visualize_ecotypes._support_header(for_the_figures))
        # The page shows the one column of the ecotype bootstrap where step 9 wrote it, and else those columns.
        with contextlib.redirect_stdout(io.StringIO()):
            page = write_interactive_tree(self.toy.results).read_text(encoding="utf-8")
        self.assertEqual(json.loads(re.search(r"const DATA = (.*);\n", page).group(1))["gene_counts"], ["bootstrap"])
        (self.toy.results / "ecotype_bootstrap.csv").unlink()
        with contextlib.redirect_stdout(io.StringIO()):
            page = write_interactive_tree(self.toy.results).read_text(encoding="utf-8")
        self.assertEqual(json.loads(re.search(r"const DATA = (.*);\n", page).group(1))["gene_counts"], [1, "all"])
        self.assertIn(f'"{the_other_runs}"', page)  # what the page says a share in that column is a share of
        self.assertIn(f"Their last column, `all`, is the support among {the_other_runs} (`{WHOLE_CORE_SUPPORT}`), as "
                      "their header says; the interactive page shows the same column beside its ecotypes", step_row(10))
        # Where the species' result is the only run of the whole core genome, there is no other to compare it with.
        with tempfile.TemporaryDirectory() as d:
            toy = ToySpecies(d)
            status, printed, _ = toy.run(7, 9, replicates=1)
            self.assertIsNone(status, printed)
            whole = self.compared(toy, "rarefaction_by_gene_count.csv")[-1]
            self.assertEqual([whole[column] for column in ("replicates", *averages)], ["1", "", ""])
            self.assertEqual(list(self.compared(toy, "ecotype_support.csv")[0]),
                             ["ecotype", "size", "support_g1", "members"])
        self.assertIn("Where there is no other run the two averages are blank and the column is absent", row)

    def test_step_9_leaves_the_tables_of_a_folder_whose_stored_replicates_are_gone(self):
        self.toy.run(7, 9)
        tables = (COUNTS_TABLE, *COMPARISON_TABLES, "ecotype_summary.csv", "ecotype_membership.csv")
        by_the_run = {name: (self.toy.results / name).read_bytes() for name in tables}
        row = step_row(9)
        # The species' result without the replicates it was chosen from.
        (self.toy.results / STORE).unlink()
        status, printed, _ = self.toy.run(9, 9)
        self.assertIsNone(status, printed)
        self.assertIn("the rarefaction's tables are left as they are", printed)
        self.assertIn("it says so and leaves the rarefaction's tables as they are", row)
        self.assertEqual({name: (self.toy.results / name).read_bytes() for name in tables}, by_the_run)
        # Step 9 knows such a folder by the mark of the chosen replicate in the counts table, also where a
        # spreadsheet program has saved the table again: with a byte-order mark, and TRUE for True.
        counts = self.toy.results / COUNTS_TABLE
        saved_again = saved_by_a_spreadsheet_program(by_the_run[COUNTS_TABLE])
        self.assertNotIn(b"True", saved_again)
        counts.write_bytes(saved_again)
        self.assertTrue(marks_a_chosen_replicate(counts))
        status, printed, _ = self.toy.run(9, 9)
        self.assertIsNone(status, printed)
        self.assertIn("the rarefaction's tables are left as they are", printed)
        self.assertEqual(counts.read_bytes(), saved_again)
        self.assertIn(f"It knows such a folder by the `chosen` mark in `{COUNTS_TABLE}`, which it reads whatever its "
                      "case, so a table that a spreadsheet program saved again (`TRUE`) keeps its mark", row)
        # A file of that name that is no table has no mark to go by.
        with tempfile.TemporaryDirectory() as d:
            for case, content in (("no text", b"\xff\xfe\x00 not a table"),
                                  ("another table", b"this,is,not\nthe,table,at all\n")):
                with self.subTest(case=case):
                    Path(d, COUNTS_TABLE).write_bytes(content)
                    self.assertFalse(marks_a_chosen_replicate(Path(d, COUNTS_TABLE)))
            self.assertFalse(marks_a_chosen_replicate(Path(d, "no such file.csv")))
        self.assertIn("a file of that name that cannot be read as a table counts as one without a mark", row)
        counts.write_bytes(by_the_run[COUNTS_TABLE])
        # As --discard ecosim_xml leaves a folder: neither the result nor the replicates.
        (self.toy.results / FULL_CORE_XML).unlink()
        status, printed, _ = self.toy.run(9, 9)
        self.assertIsNone(status, printed)
        self.assertEqual({name: (self.toy.results / name).read_bytes() for name in tables}, by_the_run)
        self.assertIn("(`--discard ecosim_xml`), it finds nothing to parse and leaves every table as it is", row)
        quote = re.search(r"leaves every table as it is, and says so \(`([^`]+)`\)", row).group(1)
        self.assertRegex(printed, ".*".join(map(re.escape, quote.split("..."))))

    def test_med_is_counted_on_the_gene_subsets_from_the_alignment_alone(self):
        def med_rows(ecosim):
            with tempfile.TemporaryDirectory() as d:
                toy = ToySpecies(d)
                status, printed, _ = toy.run(7, 9, ecosim, med=True)
                self.assertIsNone(status, printed)
                return [(row["level"], row["file"], row["ecotype_count"]) for row in toy.counts()
                        if row["method"] == "med"]

        counted = med_rows(FakeEcoSimSteps())
        # "once each, and once on the whole core genome"
        self.assertEqual([level for level, _, _ in counted], ["1", "1", ALL_GENES])
        self.assertTrue(all(count.isdigit() for _, _, count in counted), counted)
        # "nothing from EcoSim's results": the same numbers when EcoSim puts every genome in an ecotype of its own.
        self.assertEqual(med_rows(FakeEcoSimSteps(lambda length, names: [[name] for name in names])), counted)
        row = step_row(8)
        self.assertIn("once each, and once on the whole core genome", row)
        self.assertIn("They take the gene subsets from the rarefaction and nothing from EcoSim's results", row)

    def test_step_8_row_quotes_the_warning_for_a_rarefaction_of_another_method_that_fails(self):
        with mock.patch.object(pipeline, "med_rarefaction_counts", side_effect=RuntimeError("no answer")), \
                mock.patch.object(pipeline, "fastbaps_rarefaction", side_effect=RuntimeError("no answer")):
            status, printed, _ = self.toy.run(7, 9, med=True, fastbaps=True)
        self.assertIsNone(status, printed)  # "and goes on"
        row = step_row(8)
        for method in ("MED", "fastbaps"):
            with self.subTest(method=method):
                self.assertIn(f"Warning: the rarefaction of {method} failed: no answer", printed)
                self.assertIn(f"`the rarefaction of {method} failed`", row)
        # "the method's own result is kept", and EcoSim's replicates are counted as in any run.
        self.assertTrue((self.toy.base / "med_output_core_gene_alignment" / "ecotype_membership.csv").exists())
        self.assertEqual({row["method"] for row in self.toy.counts()}, {"ecosim"})

    def test_step_9_row_says_what_is_warned_of_replicates_without_a_fit(self):
        # A hill climb that ends at zero likelihood has found no fit. EcoSim demarcates ecotypes all the same.
        status, printed, _ = self.toy.run(7, 9, FakeEcoSimSteps(likelihood="0"))
        self.assertIsNone(status, printed)
        replicates = self.toy.counts()
        self.assertEqual({row["fit_ok"] for row in replicates}, {"False"})
        self.assertEqual({row["ecotype_count"] for row in replicates}, {"2"})  # counted, not left out
        warnings = [line for line in printed.splitlines() if line.startswith("Warning: ") and "fit_ok is False" in line]
        self.assertEqual(len(warnings), 2, printed)
        of_the_result_file, of_the_replicates = warnings
        self.assertIn("ecotype_summary.csv", of_the_result_file)
        self.assertIn(COUNTS_TABLE, of_the_replicates)
        self.assertIn(f"no fit for {len(replicates)} of the {len(replicates)} rarefaction replicates",
                      of_the_replicates)
        self.assertIn("step 9 prints a warning when a result file in the folder is such a run, and another that says "
                      "for how many of the rarefaction replicates EcoSim found no fit", step_row(9))

    @unittest.skipUnless(shutil.which("node"), "node is not on PATH, and the page's script is run with it")
    def test_step_10_row_says_what_the_pages_rarefaction_view_says_beside_its_panels(self):
        from steps.test_interactive_tree import paragraphs, show_page  # they run a page's script under Node

        def beside_the_panels():
            """What the page of the toy species says beside its Rarefaction view, line by line."""
            with contextlib.redirect_stdout(io.StringIO()):
                page = write_interactive_tree(self.toy.results)
            return [line for text in paragraphs(show_page(page, "#rarefaction")["panel"]) for line in text.splitlines()]

        # No replicate of the 1-gene level gives a result; the whole core genome's two give two ecotypes each.
        status, printed, _ = self.toy.run(7, 9, FakeEcoSimSteps(
            lambda length, names: two_ecotypes(length, names) if length == 10 else None))
        self.assertIsNone(status, printed)
        said = beside_the_panels()
        row = step_row(10)
        whole = [line for line in said if line.startswith("Whole core genome")]
        self.assertRegex(" ".join(whole), r"most often 2\b")
        self.assertIn("names the most frequent number at each gene number", row)
        without = [line for line in said if line.startswith("1 gene:")]
        self.assertRegex(" ".join(without), r"no result from 2 replicate runs")
        self.assertIn("lists a gene number that gave no result", row)
        on_one_tree = [line for line in said if line.startswith("Every replicate ran on the same tree")]
        self.assertEqual(len(on_one_tree), 1, said)
        one_replicate = "is that of one replicate"
        self.assertEqual(len([line for line in said if one_replicate in line]), 1, said)
        self.assertIn("says how the replicates were run and, for a run on the shared tree, that the demarcation the "
                      f"page shows {one_replicate}", row)
        # The table of a run with a tree per replicate marks no replicate as chosen: the species' result is the
        # whole core genome's own run there, and the page does not say otherwise.
        with open(self.toy.results / COUNTS_TABLE, newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual({(row["fit"], row["chosen"]) for row in rows}, {("each", "False"), ("each", "True")})
        with open(self.toy.results / COUNTS_TABLE, "w", newline="") as handle:
            table = csv.DictWriter(handle, fieldnames=list(rows[0]))
            table.writeheader()
            table.writerows({**row, "fit": "own_tree", "chosen": "False"} for row in rows)
        said = beside_the_panels()
        self.assertEqual([line for line in said if one_replicate in line], [])
        self.assertEqual(len([line for line in said if line.startswith("Every replicate ran on a tree of its own")]), 1,
                         said)

    @unittest.skipUnless(shutil.which("node"), "node is not on PATH, and the page's script is run with it")
    def test_step_10_row_says_what_the_pages_rarefaction_view_says_of_the_numbers_of_med_and_fastbaps(self):
        from steps.test_interactive_tree import paragraphs, show_page  # they run a page's script under Node

        # fastbaps needs R: its answers are stood in for, the same number of clusters for every gene subset.
        with mock.patch.object(pipeline, "fastbaps_rarefaction",
                               side_effect=lambda fasta, columns, *_, **__: [2] * len(columns)):
            status, printed, _ = self.toy.run(7, 9, med=True, fastbaps=True)
        self.assertIsNone(status, printed)
        with contextlib.redirect_stdout(io.StringIO()):
            page = write_interactive_tree(self.toy.results)
        said = paragraphs(show_page(page, "#rarefaction")["panel"])
        row = step_row(10)
        for method in ("med", "fastbaps"):
            with self.subTest(method=method):
                name = METHOD_NAMES[method]
                numbers, under_them = said[said.index(name) + 1:said.index(name) + 3]
                # Two subsets of one gene, and one answer for the whole core genome: that run's number is
                # named, and no most frequent one.
                of_one_gene, of_the_whole_core_genome = numbers.splitlines()
                self.assertRegex(of_one_gene, r"^1 gene: most often \d+ \(\d of 2\)$")
                self.assertRegex(of_the_whole_core_genome, r"^Whole core genome \(2 genes\): \d+ \(one run\)$")
                self.assertTrue(under_them.startswith(f"{name} gives its own answer on the alignment columns of each "
                                                      "subset's genes"), under_them)
                self.assertIn("need not settle as Ecotype Simulation's does", under_them)
        self.assertIn("names the most frequent number at each gene number (for a gene number with a single run, that "
                      "run's number)", row)
        self.assertIn("Under the numbers of MED and of fastbaps it says that they are the method's own answer on the "
                      "columns of each subset's genes and need not settle as Ecotype Simulation's do", row)

    def test_step_8_row_quotes_what_the_log_says_of_the_genes_that_are_in_no_gene_subset(self):
        # A core genome of three genes, two of which one genome lacks in part: step 7 draws from the first alone.
        genomes = {**ToySpecies.GENOMES, "e": "ACGT------"}
        aligned = "".join(f">{name}\n{sequence}\n" for name, sequence in genomes.items())
        self.toy.alignment.write_text(aligned)
        self.toy.sorted_fasta.write_text(aligned)
        self.toy.header.write_text("".join(
            f"FT   feature         {start}..{end}\nFT                   /label={gene}.aln\n"
            for gene, start, end in (("geneA", 1, 4), ("geneB", 5, 7), ("geneC", 8, 10))))
        # fastbaps needs R. Its answers are stood in for: one cluster where a subset has no site that it takes
        # as one, no number where it has exactly one such site, and three clusters on the whole core genome.
        with mock.patch.object(pipeline, "fastbaps_rarefaction",
                               side_effect=lambda fasta, columns, *_, **__: [1, None, 3][:len(columns)]) as asked:
            status, printed, _ = self.toy.run(7, 9, med=True, fastbaps=True)
        self.assertIsNone(status, printed)
        self.assertEqual({row["sampled_from"] for row in read_manifest(self.toy.results / "rarefaction_genes.csv")
                          if row["file"] != FULL_CORE_NAME}, {"1"})
        row = step_row(8)
        quote = re.search(r"The log says how many genes that is \(`([^`]+)`\)", row).group(1)
        for method in ("MED", "fastbaps"):
            with self.subTest(method=method):
                (said,) = [line for line in printed.splitlines() if quote in line and f"{method} reads them" in line]
                self.assertTrue(said.startswith("  2 of the whole core genome's 3 genes "), said)
                self.assertIn("step 7 draws only genes that no genome lacks", said)
        self.assertIn("it holds the genes that some genome lacks, which step 7 never draws, and both methods read them "
                      "there", row)
        # Both methods were given every column for that level, and the columns of its one gene for a subset.
        self.assertEqual(asked.call_args.args[1], [[(0, 4)], [(0, 4)], None])
        # A subset for which fastbaps gives no number is a blank in the counts table.
        self.assertEqual([(row["level"], row["ecotype_count"]) for row in self.toy.counts()
                          if row["method"] == "fastbaps"], [("1", "1"), ("1", ""), (ALL_GENES, "3")])
        said = "fastbaps takes as a site only a variant that two or more genomes share"
        self.assertIn(said, " ".join(pipeline.fastbaps_rarefaction.__doc__.split()))
        self.assertIn(f"{said}: for a gene subset without such a site its number is 1, and for one with exactly one "
                      f"such site it gives no number, which leaves blanks in `{COUNTS_TABLE}`", row)

    def test_step_8_row_quotes_what_is_said_of_med_and_fastbaps_with_a_tree_per_replicate(self):
        row = step_row(8)
        quote = re.search(r"neither are MED and fastbaps: step 8 says so \(`([^`]+)`\)", row).group(1)
        for method in ("MED", "fastbaps"):
            with self.subTest(method=method):
                self.assertTrue(pipeline._not_rarefied(method).startswith(f"{quote}: {method} is not counted"))
        # Said by step 8 where every replicate has a tree of its own (the two places that print it).
        self.assertEqual(inspect.getsource(pipeline.run_tree_pipeline).count("print(_not_rarefied("), 2)

    def test_outputs_say_what_step_8_puts_at_the_top_of_the_record_that_the_options_do_not_say(self):
        said = next(line for line in section("## Outputs").splitlines() if line.startswith("A resume ("))
        record = self.toy.base / "run_parameters.json"
        # The record of a folder whose run was given neither tree option and no --fastbaps.
        record.write_text(json.dumps({"shared_tree": None, "fastbaps": False, "replicates": 2, "invocations": []}))

        def resume(**given):
            """Adds the entry of a resume that was given these options, as main() does before the steps run."""
            top = json.loads(record.read_text())
            top["invocations"].append({"shared_tree": None, "fastbaps": False, "replicates": 2, **given})
            record.write_text(json.dumps(top))

        def recorded():
            """(the top of the record, the entry of the last resume)."""
            top = json.loads(record.read_text())
            return top, top["invocations"][-1]

        def step_done(step, **settled):  # as main() has the record brought up to date when a step has finished
            pipeline._record_step_settings(str(self.toy.base), step, **settled)

        def run(start, stop, **options):
            """These steps as a resume of the folder runs them, the inputs of step 8 kept for the next one."""
            status, printed, ecosim = self.toy.run(start, stop, keep=self.keeping_the_inputs, step_done=step_done,
                                                   **options)
            self.assertIsNone(status, printed)
            return ecosim

        # The tree mode step 8 ran in: at the top, and in the entry of the start that was given neither option.
        resume()
        run(7, 8)
        top, entry = recorded()
        self.assertEqual((top["shared_tree"], entry["shared_tree"], top["fastbaps"], top["replicates"]),
                         (True, True, False, 2))
        self.assertIn("the tree mode it ran in (`shared_tree` is true or false after step 8, also in the entry of a "
                      "start that was given neither tree option)", said)
        # fastbaps, once its numbers for the gene subsets are stored, and not before: step 6 was not run again.
        resume(fastbaps=True)
        with mock.patch.object(pipeline, "fastbaps_rarefaction", side_effect=RuntimeError("no answer")):
            run(8, 8, fastbaps=True)
        self.assertIs(recorded()[0]["fastbaps"], False)
        with mock.patch.object(pipeline, "fastbaps_rarefaction",
                               side_effect=lambda fasta, columns, *_, **__: [2] * len(columns)):
            run(8, 8, fastbaps=True)
        self.assertIs(recorded()[0]["fastbaps"], True)
        self.assertIn("`fastbaps` once it has stored fastbaps's numbers for the gene subsets", said)
        # The number of replicates is step 7's: a start at step 8 that is given another keeps the one step 7
        # drew with, and the top goes on saying that one.
        resume(replicates=3)
        ecosim = run(8, 8, replicates=3)
        self.assertEqual(sum(step == "fit" for step, _, _ in ecosim.runs), 2 + 2)
        self.assertEqual(recorded()[0]["replicates"], 2)
        # Unless the list holds no random subsets (here no gene number can be drawn): then the number given
        # at step 8 sets how often the whole core genome is run, and step 8 puts it at the top.
        resume(gene_counts=[5])
        run(7, 7, gene_counts=[5])
        resume(replicates=3)
        ecosim = run(8, 8, replicates=3)
        self.assertEqual([name for step, name, _ in ecosim.runs if step == "fit"],
                         [f"{FULL_CORE_NAME}_t{n}_project.xml" for n in (1, 2, 3)])
        self.assertEqual(recorded()[0]["replicates"], 3)
        self.assertIn("its own `replicates` where the list of gene subsets holds no random subsets, so that this "
                      "number set how often the whole core genome was run", said)

    def test_requirements_say_where_a_mac_without_a_jdk_is_stopped(self):
        class WithoutAJdk(Tools):
            """java and javac as a Mac without a JDK has them in /usr/bin: both are found, and all that either
            does when it is started is say that no Java is installed."""

            def __init__(self):
                super().__init__("java", "javac")

            def __call__(self, cmd, *args, **kwargs):
                done = super().__call__(cmd, *args, **kwargs)
                done.returncode, done.stderr = 1, "Unable to locate a Java Runtime.\n"
                return done

        said = section("## Requirements")
        quote = re.search(r"the check before the run passes there, and step 8 stops with `([^`]+)` before it removes "
                          r"anything", said).group(1)
        work = self.toy.base.parent / "work"
        species = work / "Toy_species"
        step_7_outputs(species)  # the folder as steps 6 and 7 leave it for step 8 ...
        results = species / "ecosim_output_core_gene_alignment"
        earlier = {name: f"{name} of an earlier run\n" for name in ("ecotype_summary.csv", FULL_CORE_XML, COUNTS_TABLE)}
        for name, text in earlier.items():  # ... with the results of an earlier run
            (results / name).write_text(text)
        (work / "ecosim" / "bin").mkdir(parents=True)  # without the helpers' folder the run is refused for that
        programs = WithoutAJdk()
        with mock.patch("shutil.which", lambda program, *_, **__: f"/usr/bin/{program}"), \
                mock.patch.object(pipeline, "ECOSIM_DIR", str(work / "ecosim")), \
                mock.patch.object(pipeline, "ECOSIM_JAR", str(self.toy.jar)):
            code, out = run_main("--species", "Toy species", "--workdir", work, "--no-auto-outgroup", "--outgroup-id",
                                 "outgroup", "--start-step", 8, "--stop-step", 8, "--shared-tree", tools=programs)
        # Not refused before the run (that ends with status 2 and no step): step 8 was reached, and stopped.
        self.assertEqual(code, 1, out)
        self.assertIn("--- 8. Running EcoSim ---", out)
        self.assertIn(f"Error: {quote}", out)
        self.assertEqual([Path(command[0]).name for command in programs.started], ["javac"])
        self.assertEqual({name: (results / name).read_text() for name in earlier if (results / name).exists()}, earlier)
        # The message is one of those that the troubleshooting table quotes for a step 8 that stops.
        self.assertIn(quote, troubleshooting_row("`--start-step 8`")[0])

    def test_step_10_row_says_what_is_made_of_a_counts_table_that_cannot_be_read(self):
        status, printed, _ = self.toy.run(7, 10)
        self.assertIsNone(status, printed)
        figure = self.toy.results / "ecotype_plots" / f"{COUNTS_FIGURE}.png"
        self.assertTrue(figure.exists(), printed)  # drawn from the table step 9 wrote
        figure.unlink()
        by_step_9 = (self.toy.results / COUNTS_TABLE).read_bytes()
        (self.toy.results / COUNTS_TABLE).write_text("this,is,not\nthe,table,at all\n")
        status, printed, _ = self.toy.run(10, 10)
        self.assertIsNone(status, printed)
        said = io.StringIO()
        with contextlib.redirect_stdout(said):
            page = write_interactive_tree(self.toy.results)
        (quote,), row = troubleshooting_row("(step 10)")
        # Step 10 says it for the figure, and the page for its view.
        self.assertIn(quote, printed)
        self.assertFalse(figure.exists())
        self.assertIn(quote, said.getvalue())
        self.assertIn("The page is written without its Rarefaction view", said.getvalue())
        self.assertTrue(Path(page).exists())
        self.assertIn("the interactive page is written without its Rarefaction view", row)
        self.assertIn("the figure is not drawn, the page is written without that view, and the log says so",
                      step_row(10))
        # The way on is the one the message gives: the table is made again from what step 8 left, if it is there.
        self.assertIn(f"a start at step 9 writes it again from the replicates step 8 stored ({STORE}) or from the "
                      "replicates' result files, and where those are gone step 8 has to be run again", printed)
        self.assertIn(f"`--start-step 9` writes the table again from the replicates step 8 stored (`{STORE}`) or from "
                      "the replicates' result files; where those are gone, step 8 has to be run again", row)
        status, printed, _ = self.toy.run(9, 9)
        self.assertIsNone(status, printed)
        self.assertEqual((self.toy.results / COUNTS_TABLE).read_bytes(), by_step_9)
        # A table that a spreadsheet program saved again is one that can be read: the figure is drawn from it,
        # and the page has its view.
        (self.toy.results / COUNTS_TABLE).write_bytes(saved_by_a_spreadsheet_program(by_step_9))
        status, printed, _ = self.toy.run(10, 10)
        self.assertIsNone(status, printed)
        self.assertNotIn(quote, printed)
        self.assertTrue(figure.exists(), printed)
        said = io.StringIO()
        with contextlib.redirect_stdout(said):
            page = write_interactive_tree(self.toy.results).read_text(encoding="utf-8")
        self.assertNotIn(quote, said.getvalue())
        (of_ecosim,) = json.loads(re.search(r"const DATA = (.*);\n", page).group(1))["rarefaction"]
        self.assertEqual([level["replicates"] for level in of_ecosim["levels"]], [2, 2])
        self.assertIn("A table that a spreadsheet program saved again is still read (with a byte-order mark before its "
                      "first column, or `TRUE` for `True`)", step_row(10))


if __name__ == "__main__":
    unittest.main()
