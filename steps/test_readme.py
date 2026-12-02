"""Run from the repo root: python -m unittest steps.test_readme
What README.md and the scripts' usage notes tell people to do, checked against the code they describe.
The modal package, java and the NCBI datasets tool are replaced by stand-ins, so nothing here needs them."""
import argparse
import contextlib
import importlib
import importlib.util
import io
import os
import re
import subprocess
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

import pipeline  # (modal_app's batch entrypoint imports it too; loaded here so the modal stand-in never unloads it)
from steps.test_preflight import Tools, run_main

REPO = Path(__file__).resolve().parent.parent
README = (REPO / "README.md").read_text(encoding="utf-8")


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

    def test_the_forms_own_threads_default_is_the_parsers(self):
        threads = next(a.default for a in pipeline_parser()._actions if "--threads" in a.option_strings)
        self.assertEqual(load_window().FormValues(mode="species").threads, threads)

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
        self.assertEqual(len(written), 20, written)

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
        self.assertIn("bash tools/build_ecosim_linux.sh", section("### 1. Environment and dependencies"))


if __name__ == "__main__":
    unittest.main()
