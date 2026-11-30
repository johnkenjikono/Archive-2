"""Run from the repo root: python -m unittest steps.test_dotenv"""
import contextlib
import functools
import io
import os
import runpy
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from steps import dotenv
from steps.dotenv import load_dotenv

REPO = Path(__file__).resolve().parent.parent


def loaded(content, shell=None):
    """The ENVTEST_* variables after load_dotenv has read a .env holding content (bytes), with the
    variables in shell already set. The real environment is put back afterwards."""
    with tempfile.TemporaryDirectory() as d, mock.patch.dict(os.environ, shell or {}):
        env_file = Path(d) / ".env"
        env_file.write_bytes(content)
        load_dotenv(env_file)
        return {k: v for k, v in os.environ.items() if "ENVTEST_" in k}


class ParserTest(unittest.TestCase):
    def test_plain_export_quoted_spaced_and_crlf_lines(self):
        content = (b"# keys\r\nENVTEST_A=abc123\r\nexport ENVTEST_B=two\r\nENVTEST_C = 'three'\r\n\r\n"
                   b"ENVTEST_D=\"four 4\"\r\nnot a variable\r\n")
        self.assertEqual(loaded(content),
                         {"ENVTEST_A": "abc123", "ENVTEST_B": "two", "ENVTEST_C": "three", "ENVTEST_D": "four 4"})

    def test_the_shell_wins_over_the_file(self):
        self.assertEqual(loaded(b"ENVTEST_A=from_file\n", shell={"ENVTEST_A": "from_shell"}),
                         {"ENVTEST_A": "from_shell"})

    def test_a_comment_after_the_value_is_not_part_of_it(self):
        """`KEY=abc123 # my key` gave the key 'abc123 # my key', which the API then refuses."""
        content = b"ENVTEST_A=abc123 # my key\nENVTEST_B=\"abc123\" # my key\nENVTEST_C='abc123'\t# my key\n"
        self.assertEqual(loaded(content), {"ENVTEST_A": "abc123", "ENVTEST_B": "abc123", "ENVTEST_C": "abc123"})

    def test_a_hash_inside_the_value_stays(self):
        content = b"ENVTEST_A=abc#123\nENVTEST_B=\"abc # 123\"\nENVTEST_C='abc #1' # the comment\n"
        self.assertEqual(loaded(content), {"ENVTEST_A": "abc#123", "ENVTEST_B": "abc # 123", "ENVTEST_C": "abc #1"})

    def test_a_byte_order_mark_does_not_hide_the_first_variable(self):
        """Windows editors save UTF-8 with a BOM, which became part of the first line's name."""
        self.assertEqual(loaded(b"\xef\xbb\xbfENVTEST_A=abc123\nENVTEST_B=two\n"),
                         {"ENVTEST_A": "abc123", "ENVTEST_B": "two"})


class EntryPointTest(unittest.TestCase):
    """Every command reads .env before it uses what .env can set."""

    def run_main(self, script, argv, env_file):
        """Run script as `python script argv`, its load_dotenv() reading env_file in place of the repo's .env.
        Returns the script's globals."""
        with mock.patch.object(dotenv, "load_dotenv", functools.partial(load_dotenv, env_file)), \
                mock.patch.object(sys, "argv", [script, *argv]), contextlib.redirect_stdout(io.StringIO()):
            return runpy.run_path(str(REPO / script), run_name="__main__")

    def test_pipeline_takes_ecosim_jar_and_dir_from_dotenv(self):
        """Both were resolved when pipeline.py was imported, before load_dotenv() ran, so the bundled
        jar ran whatever .env said."""
        with tempfile.TemporaryDirectory() as d, mock.patch.dict(os.environ):
            for name in ("ECOSIM_JAR", "ECOSIM_DIR"):
                os.environ.pop(name, None)
            jar, tools, env_file = Path(d) / "my_ecosim.jar", Path(d) / "my_tools", Path(d) / ".env"
            jar.write_text("not the bundled jar")
            env_file.write_text(f"ECOSIM_JAR={jar}\nECOSIM_DIR={tools}\n")
            run = self.run_main("pipeline.py", ["--species", "Test species", "--workdir", d, "--setup-only"], env_file)
            self.assertEqual(run["ECOSIM_JAR"], str(jar.resolve()))
            self.assertEqual(run["_ecosim_jar_info"]()["path"], str(jar.resolve()))  # as run_parameters.json records it
            self.assertEqual(run["ECOSIM_DIR"], str(tools))

    def test_a_home_relative_ecosim_dir_from_dotenv_is_expanded(self):
        """No shell reads .env, so a "~" in it stays as written unless the pipeline expands it."""
        with tempfile.TemporaryDirectory() as d, mock.patch.dict(os.environ, {"HOME": d}):
            os.environ.pop("ECOSIM_DIR", None)
            env_file = Path(d) / ".env"
            env_file.write_text("ECOSIM_DIR=~/my_ecosim\n")
            run = self.run_main("pipeline.py", ["--species", "Test species", "--workdir", d, "--setup-only"], env_file)
            self.assertEqual(run["ECOSIM_DIR"], str(Path(d) / "my_ecosim"))

    def test_the_standalone_niche_and_papers_commands_load_dotenv(self):
        """The README gives both as the same as pipeline.py --niche / --papers, which do load .env."""
        for script in ("steps/niche_metadata.py", "steps/papers.py"):
            with self.subTest(script), tempfile.TemporaryDirectory() as d, mock.patch.dict(os.environ):
                env_file = Path(d) / ".env"
                env_file.write_text("ENVTEST_KEY=from_file\n")
                # A folder with no ecotype_membership.csv: the command stops before it asks NCBI or Claude.
                (Path(d) / "ecosim_output_x").mkdir()
                self.run_main(script, [str(Path(d) / "ecosim_output_x"), "Test species"], env_file)
                self.assertEqual(os.environ.get("ENVTEST_KEY"), "from_file")

    def test_the_standalone_commands_start_the_way_the_readme_gives_them(self):
        """`python steps/niche_metadata.py <folder> <species>` puts steps/ itself on the import path and not
        the repository, so the script takes load_dotenv from its `from dotenv import` fallback. In this
        process the steps package can always be imported, and run_main above never reaches that line."""
        for script in ("niche_metadata.py", "papers.py"):
            with self.subTest(script), tempfile.TemporaryDirectory() as d:
                # A copy of steps/ with a .env of its own beside it: the developer's .env is not read.
                copy = Path(d) / "repo"
                shutil.copytree(REPO / "steps", copy / "steps", ignore=shutil.ignore_patterns("__pycache__", "test_*"))
                (copy / ".env").write_text("ENVTEST_KEY=from_file\n")
                # A folder with no ecotype_membership.csv: the command stops before it asks NCBI or Claude.
                (Path(d) / "ecosim_output_x").mkdir()
                env = {name: value for name, value in os.environ.items() if name not in ("PYTHONPATH", "PYTHONSAFEPATH")}
                done = subprocess.run([sys.executable, "-B", f"steps/{script}", str(Path(d) / "ecosim_output_x"),
                                       "Test species"], cwd=copy, env=env, capture_output=True, text=True)
                self.assertEqual(done.returncode, 0, done.stderr[-2000:])
                self.assertIn("No ecotype_membership.csv", done.stdout)


if __name__ == "__main__":
    unittest.main()
