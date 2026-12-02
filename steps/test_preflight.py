"""Run from the repo root: python -m unittest steps.test_preflight
What pipeline.main() checks before a run starts. The Anthropic SDK and the programs behind subprocess.run
are replaced by stand-ins, so nothing here needs a key, the network or any of the pipeline's tools."""
import contextlib
import errno
import io
import os
import subprocess
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

import pipeline


def fake_anthropic(**found):
    """Stands in for the anthropic package. Anthropic() gives a client with the fields the real one fills
    from its surroundings: api_key, auth_token, and credentials for an `ant auth login` profile."""
    def client():
        return types.SimpleNamespace(**{"api_key": None, "auth_token": None, "credentials": None, **found})
    module = types.ModuleType("anthropic")
    module.Anthropic = client
    return module


def never_asked():
    raise AssertionError("the Anthropic SDK was consulted")


class Tools:
    """Stands in for subprocess.run. The programs named in `installed` succeed without doing anything and are
    kept in `started`; any other program is not installed. A script run by Python goes by its file name."""

    def __init__(self, *installed):
        self.installed = installed
        self.started = []

    def __call__(self, cmd, *args, cwd=None, **kwargs):
        cmd = [str(part) for part in cmd]
        if Path(cmd[1] if cmd[0] == sys.executable else cmd[0]).name not in self.installed:
            raise FileNotFoundError(cmd[0])
        if cwd is not None and not Path(cwd).is_dir():  # as subprocess itself answers a missing working directory
            raise FileNotFoundError(errno.ENOENT, os.strerror(errno.ENOENT), str(cwd))
        self.started.append(cmd)
        return subprocess.CompletedProcess(cmd, 0, "", "")


class Bakta(Tools):
    """Tools with only bakta installed. Like the real one, it exits when its --db is not a folder."""

    def __init__(self):
        super().__init__("bakta")

    def __call__(self, cmd, *args, check=False, **kwargs):
        done = super().__call__(cmd, *args, **kwargs)
        if "--db" in done.args and not Path(done.args[done.args.index("--db") + 1]).is_dir():
            done.returncode = 1
            if check:
                raise subprocess.CalledProcessError(1, done.args)
        return done

    def annotated(self):
        return sorted(cmd[cmd.index("--prefix") + 1] for cmd in self.started if "--prefix" in cmd)


def run_main(*argv, anthropic=None, tools=None, tree_builder=None, double_precision="flag"):
    """pipeline.main() as the command line runs it; returns (exit status, everything it printed).
    anthropic: the module `import anthropic` finds; None means the package is not installed.
    tools: the Tools that stand in for subprocess.run; by default no program is installed.
    tree_builder: the tree builder the pipeline finds, whatever this machine has; by default none.
    double_precision: how that builder gets to double precision (steps.run_trees.double_precision_route):
    "flag" as VeryFastTree, or None for a single-precision FastTree, which cannot."""
    out = io.StringIO()
    found = {"return_value": tree_builder} if tree_builder else {"side_effect": FileNotFoundError("no tree builder")}
    with mock.patch.object(sys, "argv", ["pipeline.py", *map(str, argv)]), \
            mock.patch.dict(sys.modules, {"anthropic": anthropic}), \
            mock.patch("subprocess.run", tools or Tools()), \
            mock.patch.object(pipeline, "find_fasttree_executable", **found), \
            mock.patch.object(pipeline, "double_precision_route", return_value=double_precision), \
            contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        try:
            pipeline.main()
            code = 0
        except SystemExit as exc:
            code = exc.code
    return code, out.getvalue()


class ClaudeCredentialTest(unittest.TestCase):
    """--niche, --adaptml and --papers call Claude after step 10. Whether they can is settled before step 1."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)

    def run_pipeline(self, *flags, anthropic, steps=(10, 10)):
        # Steps 9 and 10 in an empty species folder need no tool, and a run that includes step 10 goes on to the
        # steps that call Claude (they find no ecotypes there and skip, so no request is ever made).
        return run_main("--species", "Toy species", "--workdir", self.work, "--no-auto-outgroup",
                        "--outgroup-id", "outgroup", "--discard", "all",
                        "--start-step", steps[0], "--stop-step", steps[1], *flags, anthropic=anthropic)

    def started(self):
        return (self.work / "Toy_species").exists()

    def test_niche_without_a_credential_is_refused_before_the_run(self):
        code, out = self.run_pipeline("--niche", anthropic=fake_anthropic())
        self.assertEqual(code, 2, out)
        self.assertIn("ANTHROPIC_API_KEY", out)
        self.assertFalse(self.started())

    def test_adaptml_uses_the_niche_labels_so_it_is_refused_too(self):
        code, out = self.run_pipeline("--adaptml", anthropic=fake_anthropic())
        self.assertEqual(code, 2, out)
        self.assertFalse(self.started())

    def test_niche_without_the_sdk_is_refused_before_the_run(self):
        code, out = self.run_pipeline("--niche", anthropic=None)
        self.assertEqual(code, 2, out)
        self.assertIn("anthropic package is not installed", out)
        self.assertFalse(self.started())

    def test_niche_with_a_key_runs_and_the_key_is_not_printed(self):
        code, out = self.run_pipeline("--niche", anthropic=fake_anthropic(api_key="sk-ant-toy-key-0001"))
        self.assertNotEqual(code, 2, out)
        self.assertIn("skipping niche analysis", out)  # the step was reached
        self.assertNotIn("sk-ant-toy-key-0001", out)

    def test_a_token_or_a_login_profile_counts_as_a_credential(self):
        # The SDK also takes ANTHROPIC_AUTH_TOKEN and `ant auth login` profiles, so the key variable alone is not the test.
        for found in ({"auth_token": "toy-token"}, {"credentials": object()}):
            with self.subTest(found=list(found)):
                code, out = self.run_pipeline("--niche", anthropic=fake_anthropic(**found))
                self.assertNotEqual(code, 2, out)
                self.assertIn("skipping niche analysis", out)

    def test_papers_without_a_credential_warns_first_and_still_runs(self):
        # Its BioProject and paper tables need no key; only the summaries do (see steps/papers.py).
        code, out = self.run_pipeline("--papers", anthropic=fake_anthropic())
        self.assertNotEqual(code, 2, out)
        self.assertIn("Warning: --papers", out)
        self.assertLess(out.index("Warning: --papers"), out.index("Keeping:"))  # said before the run, not after it
        self.assertIn("skipping the paper lookup", out)

    def test_papers_with_a_key_gets_no_warning(self):
        code, out = self.run_pipeline("--papers", anthropic=fake_anthropic(api_key="sk-ant-toy-key-0001"))
        self.assertNotEqual(code, 2, out)
        self.assertNotIn("Warning: --papers", out)

    def test_no_credential_is_needed_when_the_claude_steps_will_not_run(self):
        asked = types.ModuleType("anthropic")
        asked.Anthropic = never_asked
        code, out = self.run_pipeline("--niche", "--papers", anthropic=asked, steps=(9, 9))
        self.assertNotEqual(code, 2, out)
        self.assertTrue(self.started())
        code, out = run_main("--species", "Other species", "--workdir", self.work, "--setup-only", "--niche",
                             anthropic=asked)
        self.assertEqual(code, 0, out)
        self.assertTrue((self.work / "Other_species" / "input").is_dir())


POPCOGENT_SETUP = dict.fromkeys(("POPCOGENT_DIR", "MUGSY_PATH", "MUGSY_ENV", "INFOMAP_PATH"), "/not/used")


class DelimitationToolTest(unittest.TestCase):
    """The other delimitation methods only warn when their tool is missing, at the step that runs it: after
    the annotation, and for PopPUNK and PopCOGenT just before the genomes they need are deleted. Whether a
    method can run is settled before step 1."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        (self.work / "ecosim" / "bin").mkdir(parents=True)  # a run through step 8 is refused without EcoSim's helpers

    def run_pipeline(self, *flags, steps, installed=(), variables=None):
        """main() with only the programs in `installed` on PATH and the PopCOGenT variables in `variables` set."""
        environment = {name: value for name, value in os.environ.items() if name not in POPCOGENT_SETUP}
        with mock.patch("shutil.which", lambda program, *_, **__: f"/stand-in/{program}" if program in installed else None), \
                mock.patch.dict(os.environ, {**environment, **(variables or {})}, clear=True), \
                mock.patch.object(pipeline, "ECOSIM_DIR", str(self.work / "ecosim")):
            return run_main("--species", "Toy species", "--workdir", self.work, "--no-auto-outgroup",
                            "--outgroup-id", "outgroup", "--start-step", steps[0], "--stop-step", steps[1], *flags,
                            tools=Tools(*installed))

    def started(self):
        return (self.work / "Toy_species").exists()

    def test_a_method_whose_program_is_missing_is_refused_before_the_run(self):
        for flag, program, steps in (("--treecluster", "TreeCluster.py", (6, 6)), ("--mptp", "mptp", (6, 6)),
                                     ("--fastbaps", "Rscript", (6, 6)), ("--poppunk", "poppunk", (2, 2)),
                                     ("--gmyc", "Rscript", (8, 8))):
            with self.subTest(flag):
                code, out = self.run_pipeline(flag, steps=steps)
                self.assertEqual(code, 2, out)
                self.assertIn(flag, out)
                self.assertIn(program, out)
                self.assertFalse(self.started())

    def test_popcogent_without_its_variables_is_refused_before_the_run(self):
        code, out = self.run_pipeline("--popcogent", steps=(2, 2), variables={"POPCOGENT_DIR": "/not/used"})
        self.assertEqual(code, 2, out)
        for unset in ("MUGSY_PATH", "MUGSY_ENV", "INFOMAP_PATH"):
            self.assertIn(unset, out)
        self.assertFalse(self.started())

    def test_a_method_whose_program_is_there_starts_the_run(self):
        # Each run then stops at its first step for want of input, which is after the check.
        for flag, program, steps in (("--treecluster", "TreeCluster.py", (6, 6)), ("--mptp", "mptp", (6, 6)),
                                     ("--fastbaps", "Rscript", (6, 6)), ("--poppunk", "poppunk", (2, 2)),
                                     ("--gmyc", "Rscript", (8, 8))):
            with self.subTest(flag):
                code, out = self.run_pipeline(flag, steps=steps, installed=(program,))
                self.assertNotEqual(code, 2, out)
                self.assertTrue(self.started())
        code, out = self.run_pipeline("--popcogent", steps=(2, 2), variables=POPCOGENT_SETUP)
        self.assertNotEqual(code, 2, out)

    def test_a_method_is_not_checked_when_its_step_is_not_in_the_run(self):
        code, out = self.run_pipeline("--gmyc", steps=(9, 9))  # GMYC runs in step 8
        self.assertNotEqual(code, 2, out)
        code, out = self.run_pipeline("--poppunk", "--popcogent", steps=(1, 1))  # they run in step 2
        self.assertNotEqual(code, 2, out)
        code, out = run_main("--species", "Other species", "--workdir", self.work, "--setup-only", "--mptp", "--gmyc")
        self.assertEqual(code, 0, out)


class WorkdirPathTest(unittest.TestCase):
    """Panaroo runs cd-hit and MAFFT through unquoted shell commands, so it fails under a path with a space."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name).resolve()
        if any(c.isspace() for c in str(self.tmp)):
            self.skipTest("the temporary folder's own path has a space")

    def panaroo_step(self, workdir):
        """Step 3 alone on one toy annotation; returns (exit status, output, the Panaroo commands started)."""
        gff = workdir / "Toy_species" / "intermediate_bakta" / "g1" / "g1.gff3"
        gff.parent.mkdir(parents=True)
        gff.write_text("")
        tools = Tools("panaroo_patched.py")
        code, out = run_main("--species", "Toy species", "--workdir", workdir, "--no-auto-outgroup",
                             "--start-step", 3, "--stop-step", 3, tools=tools)
        return code, out, tools.started

    def test_a_workdir_with_a_space_is_refused_before_panaroo_is_started(self):
        code, out, panaroo = self.panaroo_step(self.tmp / "has space")
        self.assertEqual(panaroo, [])  # it was started with -o <...>/has space/Toy_species/output_roary/results
        self.assertEqual(code, 2, out)
        self.assertIn("space", out)

    def test_the_default_workdir_is_refused_inside_a_folder_with_a_space(self):
        # The commonest case: pipeline.py started in a folder whose path has a space, with --workdir left at
        # its default or given as ".". Panaroo gets the resolved path, so that is the one to check.
        here = self.tmp / "has space"
        gff = here / "Toy_species" / "intermediate_bakta" / "g1" / "g1.gff3"
        gff.parent.mkdir(parents=True)
        gff.write_text("")
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(here)
        for workdir in ((), ("--workdir", ".")):
            with self.subTest(workdir=workdir):
                tools = Tools("panaroo_patched.py")
                code, out = run_main("--species", "Toy species", *workdir, "--no-auto-outgroup",
                                     "--start-step", 3, "--stop-step", 3, tools=tools)
                self.assertEqual(tools.started, [])  # Panaroo was started with -o <...>/has space/Toy_species/...
                self.assertEqual(code, 2, out)
                self.assertIn("space", out)

    def test_a_workdir_without_a_space_still_runs_panaroo(self):
        code, out, panaroo = self.panaroo_step(self.tmp / "no_space")
        self.assertNotEqual(code, 2, out)
        self.assertEqual(len(panaroo), 1, out)

    def test_a_space_is_no_obstacle_when_panaroo_is_not_in_the_run(self):
        # e.g. the later steps on an alignment or on results that sit in a folder with a space in its name
        code, out = run_main("--species", "Toy species", "--workdir", self.tmp / "has space", "--no-auto-outgroup",
                             "--outgroup-id", "outgroup", "--start-step", 9, "--stop-step", 9)
        self.assertNotEqual(code, 2, out)
        self.assertTrue((self.tmp / "has space" / "Toy_species").is_dir())


class BaktaDatabaseTest(unittest.TestCase):
    """Bakta exits on every genome when --db is not a folder, and the pipeline then deleted the genomes."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.genomes = self.work / "Toy_species" / "input"
        self.genomes.mkdir(parents=True)
        for name in ("GCA_1.1", "GCA_2.1"):
            (self.genomes / f"{name}.fna").write_text(f">{name}\nACGT\n")

    def annotate(self, db):
        """Step 2 alone on the two genomes; returns (exit status, output, the genomes Bakta was run on)."""
        bakta = Bakta()
        code, out = run_main("--species", "Toy species", "--workdir", self.work, "--no-auto-outgroup",
                             "--start-step", 2, "--stop-step", 2, "--db", db, tools=bakta)
        return code, out, bakta.annotated()

    def test_a_db_path_that_is_not_a_folder_is_refused_before_the_genomes_are_touched(self):
        # README's first command once named ~/bakta_db/db after a download that creates ~/bakta_db/db-light.
        code, out, annotated = self.annotate(self.work / "bakta_db" / "db")
        self.assertEqual(sorted(p.name for p in self.genomes.glob("*.fna")), ["GCA_1.1.fna", "GCA_2.1.fna"], out)
        self.assertEqual(annotated, [])
        self.assertEqual(code, 2, out)
        self.assertIn("--db", out)

    def test_a_db_folder_that_exists_is_used(self):
        (self.work / "bakta_db" / "db-light").mkdir(parents=True)
        code, out, annotated = self.annotate(self.work / "bakta_db" / "db-light")
        self.assertNotEqual(code, 2, out)
        self.assertEqual(annotated, ["GCA_1.1", "GCA_2.1"])


class EcosimHelpersTest(unittest.TestCase):
    """EcoSim runs in ECOSIM_DIR and looks for its helper programs in the bin/ folder there. On Linux that
    folder is tools/linux, which only exists once tools/build_ecosim_linux.sh has been run."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        species = self.work / "Toy_species"  # as steps 6 and 7 leave it
        (species / "rarefaction_fastas_core_gene_alignment").mkdir(parents=True)
        (species / "rarefaction_fastas_core_gene_alignment" / "full_core_genome.fasta").write_text(
            ">outgroup\nACGT\n>a\nACGA\n")
        (species / "rerooted_trees").mkdir()
        (species / "rerooted_trees" / "Toy species.nwk").write_text("(outgroup:1,a:1);\n")

    def step_8(self, ecosim_dir):
        """Step 8 alone with java stood in for; returns (exit status, output, whether EcoSim was started)."""
        tools = Tools("java")
        jar = self.work / "ecosim.jar"  # not the machine's: an exported ECOSIM_JAR must not decide this test
        jar.write_text("")
        with mock.patch.object(pipeline, "ECOSIM_DIR", str(ecosim_dir)), \
                mock.patch.object(pipeline, "ECOSIM_JAR", str(jar)), \
                mock.patch("shutil.which", lambda program: f"/stand-in/{program}"):
            try:
                code, out = run_main("--species", "Toy species", "--workdir", self.work, "--no-auto-outgroup",
                                     "--outgroup-id", "outgroup", "--start-step", 8, "--stop-step", 8, tools=tools)
            except FileNotFoundError as crash:
                code, out = f"crashed at step 8: {crash}", ""
        return code, out, any(cmd[0] == "java" for cmd in tools.started)

    def test_a_missing_helper_folder_is_refused_at_the_start_with_the_build_command(self):
        code, out, started = self.step_8(self.work / "tools" / "linux")
        self.assertEqual(code, 2, out)
        self.assertIn("tools/build_ecosim_linux.sh", out)
        self.assertFalse(started)

    def test_a_home_relative_ecosim_dir_is_expanded_before_it_is_checked(self):
        # ECOSIM_DIR=~/my_ecosim in .env reaches the pipeline as written, with no shell to expand the "~".
        # Step 8 expands it and runs EcoSim there, so the check before the run must not refuse it.
        (self.work / "home" / "my_ecosim" / "bin").mkdir(parents=True)
        with mock.patch.dict(os.environ, {"HOME": str(self.work / "home")}):
            code, out, started = self.step_8("~/my_ecosim")
        self.assertNotEqual(code, 2, out)
        self.assertTrue(started, out)

    def test_a_folder_with_bin_runs_ecosim(self):
        (self.work / "ecosim" / "bin").mkdir(parents=True)
        code, out, started = self.step_8(self.work / "ecosim")
        self.assertNotEqual(code, 2, out)
        self.assertTrue(started, out)


if __name__ == "__main__":
    unittest.main()


class TreeBuilderTest(unittest.TestCase):
    """Trees are built in double precision, which a single-precision FastTree cannot do. Found at the tree
    step, that would be after the hours of annotation."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name).resolve()

    def run_steps(self, first, last, *flags, **builder):
        return run_main("--species", "Toy species", "--workdir", self.tmp, "--no-auto-outgroup",
                        "--outgroup-id", "outgroup", "--start-step", first, "--stop-step", last, *flags, **builder)

    def test_a_single_precision_fasttree_is_refused_before_the_run(self):
        code, out = self.run_steps(4, 6, tree_builder="/somewhere/FastTree", double_precision=None)
        self.assertEqual(code, 2, out)
        self.assertIn("/somewhere/FastTree", out)
        self.assertIn("VeryFastTree", out)
        self.assertIn("--no-double-precision", out)
        self.assertFalse((self.tmp / "Toy_species").exists())  # refused before anything was made

    def test_per_draw_trees_need_the_builder_too(self):
        code, out = self.run_steps(7, 7, "--per-replicate-trees", tree_builder="/somewhere/FastTree",
                                   double_precision=None)
        self.assertEqual(code, 2, out)
        self.assertIn("--no-double-precision", out)

    def test_single_precision_can_be_asked_of_that_builder(self):
        code, out = self.run_steps(4, 6, "--no-double-precision", tree_builder="/somewhere/FastTree",
                                   double_precision=None)
        self.assertNotEqual(code, 2, out)

    def test_a_builder_that_can_is_not_refused(self):
        for route in ("flag", "always"):  # VeryFastTree; a FastTree compiled in double precision
            with self.subTest(route=route):
                code, out = self.run_steps(4, 6, tree_builder="/somewhere/builder", double_precision=route)
                self.assertNotEqual(code, 2, out)

    def test_the_builder_is_not_checked_when_the_run_builds_no_tree(self):
        code, out = self.run_steps(9, 9, tree_builder="/somewhere/FastTree", double_precision=None)
        self.assertNotEqual(code, 2, out)
        code, out = self.run_steps(7, 7, tree_builder="/somewhere/FastTree", double_precision=None)  # the shared tree
        self.assertNotEqual(code, 2, out)
