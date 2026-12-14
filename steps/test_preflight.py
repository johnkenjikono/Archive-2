"""Run from the repo root: python -m unittest steps.test_preflight
What pipeline.main() checks before a run starts. The Anthropic SDK and the programs behind subprocess.run
are replaced by stand-ins, so nothing here needs a key, the network or any of the pipeline's tools."""
import argparse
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
from steps.outputs import ALWAYS_KEPT, DEFAULT_KEEP
from steps.rarefaction import NAMES_FASTA
from steps.rarefaction_counts import COUNTS_TABLE
from steps.test_rarefaction_counts import write_manifest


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


class Jdk(Tools):
    """Tools with java installed and, unless compiler is False, javac. Like the real compiler, javac leaves
    the class file of the program it is given in its -d folder. java does nothing, so a step 8 that gets as
    far as starting EcoSim ends without a result. `ran_in` holds the folder each java was started in."""

    def __init__(self, compiler=True):
        super().__init__("java", *(["javac"] if compiler else []))
        self.ran_in = []

    def __call__(self, cmd, *args, cwd=None, **kwargs):
        done = super().__call__(cmd, *args, cwd=cwd, **kwargs)
        if done.args[0] == "javac":
            (Path(done.args[done.args.index("-d") + 1]) / f"{Path(done.args[-1]).stem}.class").write_text("")
        else:
            self.ran_in.append(cwd)
        return done


class RWithoutFastbaps(Tools):
    """Tools with Java and an R that has no fastbaps package. A command that asks this R for fastbaps, in the
    script it is given or after it, ends as R ends library(fastbaps) without the package: with exit status 1."""

    def __init__(self):
        super().__init__("Rscript", "java", "javac")

    def __call__(self, cmd, *args, check=False, **kwargs):
        done = super().__call__(cmd, *args, **kwargs)
        if Path(done.args[0]).name == "Rscript" and any("fastbaps" in part for part in done.args[1:]):
            done.returncode = 1
            done.stderr = "Error in library(fastbaps) : there is no package called 'fastbaps'\nExecution halted\n"
            if check:
                raise subprocess.CalledProcessError(1, done.args, done.stdout, done.stderr)
        return done


def step_7_outputs(species, per_replicate_trees=False):
    """Lays out a species folder as steps 6 and 7 leave it for step 8, for one random gene and the whole core
    genome of two: the rooted tree, the list of the gene subsets and, on the shared tree, the genomes' names.
    With per_replicate_trees (--per-replicate-trees) a FASTA and a tree for each replicate take the names'
    place. Returns the folder of those rarefaction inputs."""
    genomes = {"outgroup": "ACGT", "a": "ACGA"}
    tree = "(outgroup:1,a:1);\n"
    inputs, results = species / "rarefaction_fastas_core_gene_alignment", species / "ecosim_output_core_gene_alignment"
    for folder in (species / "rerooted_trees", results, inputs):
        folder.mkdir(parents=True)
    (species / "rerooted_trees" / "Toy species.nwk").write_text(tree)
    write_manifest(results / "rarefaction_genes.csv", {1: [2]}, whole=(2, 4))
    if not per_replicate_trees:
        (inputs / NAMES_FASTA).write_text("".join(f">{name}\nA\n" for name in genomes))
        return inputs
    trees = species / "rarefaction_trees_core_gene_alignment"
    trees.mkdir()
    for replicate, length in (("sim_species_g1_t1", 2), ("full_core_genome", 4)):
        rows = "".join(f">{name}\n{sequence[:length]}\n" for name, sequence in genomes.items())
        (inputs / f"{replicate}.fasta").write_text(rows)
        (trees / f"{replicate}_tree.nwk").write_text(tree)
    return inputs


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
        # GMYC runs in step 8, which is refused without Java whatever the method (see JavaTest): there the
        # machine has Java, and it is the method's own program that is missing.
        for flag, program, steps, there in (("--treecluster", "TreeCluster.py", (6, 6), ()),
                                            ("--mptp", "mptp", (6, 6), ()), ("--fastbaps", "Rscript", (6, 6), ()),
                                            ("--poppunk", "poppunk", (2, 2), ()),
                                            ("--gmyc", "Rscript", (8, 8), ("java",))):
            with self.subTest(flag):
                code, out = self.run_pipeline(flag, steps=steps, installed=there)
                self.assertEqual(code, 2, out)
                self.assertIn(flag, refusal(out))
                self.assertIn(program, refusal(out))
                self.assertFalse(self.started())

    def test_popcogent_without_its_variables_is_refused_before_the_run(self):
        code, out = self.run_pipeline("--popcogent", steps=(2, 2), variables={"POPCOGENT_DIR": "/not/used"})
        self.assertEqual(code, 2, out)
        for unset in ("MUGSY_PATH", "MUGSY_ENV", "INFOMAP_PATH"):
            self.assertIn(unset, out)
        self.assertFalse(self.started())

    def test_a_method_whose_program_is_there_starts_the_run(self):
        # Each run then stops at its first step for want of input, which is after the check.
        for flag, program, steps, also in (("--treecluster", "TreeCluster.py", (6, 6), ()),
                                           ("--mptp", "mptp", (6, 6), ()), ("--fastbaps", "Rscript", (6, 6), ()),
                                           ("--poppunk", "poppunk", (2, 2), ()),
                                           ("--gmyc", "Rscript", (8, 8), ("java",))):  # step 8 needs Java as well
            with self.subTest(flag):
                code, out = self.run_pipeline(flag, steps=steps, installed=(program, *also))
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


class FastbapsToolTest(unittest.TestCase):
    """--fastbaps has R cluster the core alignment after step 6 and, in step 8, count its clusters on the gene
    subsets of the rarefaction. A missing R only warns at either step, in step 8 once EcoSim has run every
    replicate, so a run that includes one of the two steps asks for R before it starts."""

    # Runs in which fastbaps itself does not run, only its rarefaction: step 8 without step 6.
    RAREFACTION_ONLY = (((8, 8), ()), ((8, 10), ()), ((7, 8), ()), ((8, 8), ("--shared-tree",)))

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)

    def run_steps(self, first, last, *flags, tools):
        """main() for steps first to last with --fastbaps, in a working directory of the run's own, on a machine
        whose only programs are those of `tools`. Returns (exit status, output, that working directory)."""
        work = Path(tempfile.mkdtemp(dir=self.tmp))
        (work / "ecosim" / "bin").mkdir(parents=True)  # a run through step 8 is refused without EcoSim's helpers

        def on_path(program, *_, **__):
            return f"/stand-in/{program}" if program in tools.installed else None

        with mock.patch("shutil.which", on_path), mock.patch.object(pipeline, "ECOSIM_DIR", str(work / "ecosim")):
            code, out = run_main("--species", "Toy species", "--workdir", work, "--no-auto-outgroup",
                                 "--outgroup-id", "outgroup", "--fastbaps", "--start-step", first, "--stop-step", last,
                                 *flags, tools=tools)
        return code, out, work

    def test_a_run_with_only_the_rarefaction_of_fastbaps_is_refused_without_rscript(self):
        # Java and its compiler are there, so it is R the run is refused for.
        for steps, flags in self.RAREFACTION_ONLY:
            with self.subTest(steps=steps, flags=flags):
                code, out, work = self.run_steps(*steps, *flags, tools=Tools("java", "javac"))
                self.assertEqual(code, 2, out)
                self.assertIn("--fastbaps needs Rscript, which is not on PATH", refusal(out))
                self.assertIn("Install what is missing or leave the option out", refusal(out))
                self.assertFalse((work / "Toy_species").exists())  # refused before anything was made

    def test_with_rscript_such_a_run_starts(self):
        # Without input it then stops at its first step, which is after the check.
        for steps, flags in self.RAREFACTION_ONLY:
            with self.subTest(steps=steps, flags=flags):
                code, out, work = self.run_steps(*steps, *flags, tools=Tools("Rscript", "java", "javac"))
                self.assertNotEqual(code, 2, out)
                self.assertTrue((work / "Toy_species").is_dir(), out)

    @staticmethod
    def problems(first, last, shared_tree=None, r=None):
        """What pipeline._delimitation_unavailable finds for --fastbaps alone in a run of steps first to last.
        shared_tree: True for --shared-tree, False for --per-replicate-trees, None for neither.
        r: the stand-in for subprocess.run on a machine whose PATH has an Rscript; None for a machine without R."""
        args = argparse.Namespace(start_step=first, stop_step=last, fastbaps=True, poppunk=False, popcogent=False,
                                  treecluster=None, mptp=False, gmyc=False, shared_tree=shared_tree)
        with mock.patch("shutil.which", return_value="/stand-in/Rscript" if r else None), \
                mock.patch("subprocess.run", r or mock.Mock(side_effect=AssertionError("a program was started"))):
            return pipeline._delimitation_unavailable(args)

    def test_rscript_is_asked_for_only_when_step_6_or_step_8_is_in_the_run(self):
        for steps in ((6, 6), (8, 8), (1, 10), (4, 7), (6, 8), (7, 8), (8, 10)):
            with self.subTest(steps=steps):
                self.assertEqual(self.problems(*steps), ["--fastbaps needs Rscript, which is not on PATH"])
        # A run that stops before step 8 without step 6 in it, or starts after step 8, has nothing for R to do.
        for steps in ((7, 7), (9, 10), (1, 5), (9, 9), (10, 10)):
            with self.subTest(steps=steps):
                self.assertEqual(self.problems(*steps), [])

    def test_with_a_tree_per_replicate_asked_for_step_8_has_nothing_for_r_to_do(self):
        # fastbaps is counted on the gene subsets only beside EcoSim's rarefaction on the one tree. A run that
        # is told to give every replicate a tree needs R for step 6 alone.
        for steps in ((8, 8), (7, 8), (8, 10), (7, 10)):
            with self.subTest(steps=steps):
                self.assertEqual(self.problems(*steps, shared_tree=False), [])
                self.assertEqual(self.problems(*steps, shared_tree=True),
                                 ["--fastbaps needs Rscript, which is not on PATH"])
        for steps in ((6, 6), (6, 8), (1, 10)):
            with self.subTest(steps=steps):
                self.assertEqual(self.problems(*steps, shared_tree=False),
                                 ["--fastbaps needs Rscript, which is not on PATH"])

    def test_fastbaps_with_a_tree_per_replicate_and_without_step_6_is_refused_because_it_would_do_nothing(self):
        # Step 8 is in the run and step 6 is not. Accepted, such a run would ask for R, run every replicate
        # and then leave fastbaps out without a word.
        for steps in ((8, 8), (7, 8), (8, 10), (7, 10)):
            for tools in (Tools(), Tools("Rscript", "java", "javac")):
                with self.subTest(steps=steps, installed=tools.installed):
                    code, out, work = self.run_steps(*steps, "--per-replicate-trees", tools=tools)
                    self.assertEqual(code, 2, out)
                    self.assertEqual(refusal(out),
                                     "--fastbaps runs after step 6, and its rarefaction in step 8 is not run with "
                                     "--per-replicate-trees: include step 6 in the run, or leave out one of the two "
                                     "options\n")
                    self.assertEqual(tools.started, [])  # R was not asked for anything
                    self.assertFalse((work / "Toy_species").exists())
        # With neither step in the run it is still the steps that the run is told of.
        for steps in ((7, 7), (9, 10)):
            with self.subTest(steps=steps):
                code, out, _ = self.run_steps(*steps, "--per-replicate-trees", tools=Tools("Rscript", "java", "javac"))
                self.assertEqual(code, 2, out)
                self.assertIn("include one of them in the run", refusal(out))

    def test_fastbaps_with_a_tree_per_replicate_is_still_accepted_from_step_6(self):
        # Step 6 runs fastbaps itself, whatever tree the replicates are given later. Without input the run then
        # stops at its first step, which is after the check.
        for steps in ((6, 6), (6, 8), (4, 10)):
            with self.subTest(steps=steps):
                code, out, work = self.run_steps(*steps, "--per-replicate-trees", tools=Tools("Rscript", "java", "javac"))
                self.assertNotEqual(code, 2, out)
                self.assertTrue((work / "Toy_species").is_dir(), out)
                code, out, work = self.run_steps(*steps, "--per-replicate-trees", tools=Tools("java", "javac"))
                self.assertEqual(code, 2, out)
                self.assertIn("--fastbaps needs Rscript, which is not on PATH", refusal(out))

    def test_a_run_with_neither_step_is_told_so_whatever_the_machine_has(self):
        # main() refuses --fastbaps there because it would do nothing, with or without R.
        for steps in ((7, 7), (9, 10), (9, 9)):
            for tools in (Tools(), Tools("Rscript", "java", "javac")):
                with self.subTest(steps=steps, installed=tools.installed):
                    code, out, work = self.run_steps(*steps, tools=tools)
                    self.assertEqual(code, 2, out)
                    self.assertIn("--fastbaps runs after step 6, and its rarefaction in step 8: include one of them "
                                  "in the run", refusal(out))
                    self.assertNotIn("Rscript", refusal(out))
                    self.assertFalse((work / "Toy_species").exists())

    def test_setup_only_asks_for_neither_r_nor_java(self):
        code, out, work = self.run_steps(8, 8, "--setup-only", tools=Tools())  # it makes the folders and runs no step
        self.assertEqual(code, 0, out)
        self.assertTrue((work / "Toy_species" / "input").is_dir())

    def test_an_r_without_the_fastbaps_package_is_refused_too(self):
        # What --fastbaps needs is R with fastbaps, and many machines have an R without it: the README puts the
        # fastbaps environment's folder at the end of PATH, behind any other R. Such an R must not pass for the
        # one that is needed: step 8 would only warn that the rarefaction of fastbaps failed, once EcoSim has
        # run every replicate. (--gmyc is asked for its R packages before the run in the same way.)
        code, out, work = self.run_steps(8, 8, tools=RWithoutFastbaps())
        self.assertEqual(code, 2, out)
        self.assertIn("--fastbaps", refusal(out))
        self.assertFalse((work / "Toy_species").exists())  # refused before anything was made

    def test_that_refusal_names_the_package_and_how_the_readme_installs_it(self):
        self.assertEqual(self.problems(8, 8, r=RWithoutFastbaps()),
                         ["--fastbaps needs R with the fastbaps package, and the Rscript on PATH (/stand-in/Rscript) "
                          "does not have it. The README installs it in a conda environment of its own (fastbaps): "
                          "put that environment's bin folder before any other R on PATH"])
        code, out, _ = self.run_steps(6, 6, tools=RWithoutFastbaps())  # step 6, where fastbaps itself runs
        self.assertEqual(code, 2, out)
        self.assertIn("put that environment's bin folder before any other R on PATH. Install what is missing or "
                      "leave the option out", refusal(out))

    def test_r_is_asked_for_the_package_by_its_exit_status_and_only_when_the_run_needs_r(self):
        r = Tools("Rscript")  # an R with the package: asked for it, it ends with exit status 0 and prints nothing
        self.assertEqual(self.problems(8, 8, r=r), [])
        self.assertEqual(r.started, [["Rscript", "-e", pipeline.HAS_FASTBAPS_R]])
        # Neither step in the run, or a step 8 that is told to give every replicate a tree: R is not started.
        for steps, shared_tree in (((9, 10), None), ((7, 7), None), ((8, 8), False)):
            with self.subTest(steps=steps, shared_tree=shared_tree):
                r = RWithoutFastbaps()
                self.assertEqual(self.problems(*steps, shared_tree=shared_tree, r=r), [])
                self.assertEqual(r.started, [])

    def test_an_r_that_does_not_answer_or_cannot_be_started_is_refused_too(self):
        def hangs(cmd, *args, **kwargs):
            raise subprocess.TimeoutExpired(cmd, kwargs["timeout"])  # the question is asked with a time limit

        def broken(cmd, *args, **kwargs):
            raise OSError(errno.ENOEXEC, os.strerror(errno.ENOEXEC), cmd[0])

        for r, answer in ((hangs, "gave no answer when asked for it"), (broken, "could not be started")):
            with self.subTest(answer=answer):
                problem, = self.problems(8, 8, r=r)
                self.assertIn("--fastbaps needs R with the fastbaps package, and the Rscript on PATH "
                              f"(/stand-in/Rscript) {answer}", problem)
                self.assertIn("put that environment's bin folder before any other R on PATH", problem)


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
    folder is tools/linux, which only exists once tools/build_ecosim_linux.sh has been run.

    Here step 8 runs on the shared tree, the default: it compiles a small program of its own first and starts
    EcoSim through that. EcosimHelpersWithPerReplicateTreesTest runs the same tests the other way."""

    per_replicate_trees = False
    programs = ["javac", "java"]  # what step 8 starts, in the order it first starts each
    java_is_given = "EcoSimSteps"  # the program that step 8 compiled from steps/EcoSimSteps.java

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        step_7_outputs(self.work / "Toy_species", self.per_replicate_trees)

    def step_8(self, ecosim_dir):
        """Step 8 alone with java and javac stood in for; returns (exit status, output, the stand-in)."""
        jdk = Jdk()
        jar = self.work / "ecosim.jar"  # not the machine's: an exported ECOSIM_JAR must not decide this test
        jar.write_text("")
        with mock.patch.object(pipeline, "ECOSIM_DIR", str(ecosim_dir)), \
                mock.patch.object(pipeline, "ECOSIM_JAR", str(jar)), \
                mock.patch("shutil.which", lambda program, *_, **__: f"/stand-in/{program}"):
            try:
                code, out = run_main("--species", "Toy species", "--workdir", self.work, "--no-auto-outgroup",
                                     "--outgroup-id", "outgroup", "--start-step", 8, "--stop-step", 8, tools=jdk)
            except FileNotFoundError as crash:
                code, out = f"crashed at step 8: {crash}", ""
        return code, out, jdk

    def assert_ecosim_ran_in(self, folder, code, out, jdk):
        """Asserts that the check before the run let step 8 through and that step 8 started EcoSim in folder."""
        said = f"exit status: {code}\n{out}"
        self.assertNotEqual(code, 2, out)
        self.assertEqual(list(dict.fromkeys(cmd[0] for cmd in jdk.started)), self.programs, said)
        self.assertTrue(all(self.java_is_given in cmd for cmd in jdk.started if cmd[0] == "java"), jdk.started)
        self.assertEqual({Path(where).resolve() for where in jdk.ran_in}, {folder.resolve()}, said)

    def test_a_missing_helper_folder_is_refused_at_the_start_with_the_build_command(self):
        code, out, jdk = self.step_8(self.work / "tools" / "linux")
        self.assertEqual(code, 2, out)
        self.assertIn("tools/build_ecosim_linux.sh", out)
        self.assertEqual(jdk.started, [])  # neither the compiler nor EcoSim

    def test_a_home_relative_ecosim_dir_is_expanded_before_it_is_checked(self):
        # ECOSIM_DIR=~/my_ecosim in .env reaches the pipeline as written, with no shell to expand the "~".
        # Step 8 expands it and runs EcoSim there, so the check before the run must not refuse it.
        (self.work / "home" / "my_ecosim" / "bin").mkdir(parents=True)
        with mock.patch.dict(os.environ, {"HOME": str(self.work / "home")}):
            code, out, jdk = self.step_8("~/my_ecosim")
        self.assert_ecosim_ran_in(self.work / "home" / "my_ecosim", code, out, jdk)

    def test_a_folder_with_bin_runs_ecosim(self):
        (self.work / "ecosim" / "bin").mkdir(parents=True)
        code, out, jdk = self.step_8(self.work / "ecosim")
        self.assert_ecosim_ran_in(self.work / "ecosim", code, out, jdk)


class EcosimHelpersWithPerReplicateTreesTest(EcosimHelpersTest):
    """The same three tests in a folder with a tree per replicate (--per-replicate-trees), where step 8
    compiles nothing and starts EcoSim's own command line for each replicate."""

    per_replicate_trees = True
    programs = ["java"]
    java_is_given = "-jar"  # EcoSim's jar itself


def run_with_java(work, *flags, javac=True):
    """main() for "Toy species" in work on a machine whose only programs are java and, unless javac is False,
    javac, with EcoSim's jar and helper folder in place. Returns (exit status, output, the commands started)."""
    jdk = Jdk(compiler=javac)
    (work / "ecosim" / "bin").mkdir(parents=True, exist_ok=True)  # a run through step 8 is refused without it
    jar = work / "ecosim.jar"  # not the machine's: an exported ECOSIM_JAR must not decide these tests
    jar.write_text("")

    def on_path(program, *_, **__):
        return f"/stand-in/{program}" if program in jdk.installed else None

    with mock.patch("shutil.which", on_path), mock.patch.object(pipeline, "ECOSIM_DIR", str(work / "ecosim")), \
            mock.patch.object(pipeline, "ECOSIM_JAR", str(jar)):
        code, out = run_main("--species", "Toy species", "--workdir", work, "--no-auto-outgroup",
                             "--outgroup-id", "outgroup", *flags, tools=jdk)
    return code, out, jdk.started


def refusal(out):
    """What argparse refused the command line for: its last line, without the usage summary above it, which
    names every option whatever the error."""
    return out.rpartition("error: ")[2]


class JavaCompilerTest(unittest.TestCase):
    """On the shared tree step 8 runs EcoSim's steps one by one through a small Java program that it compiles
    first, so it needs the javac of a JDK and not only the java that EcoSim's own command line runs on.
    Found at step 8, a missing compiler would stop the run after the hours of annotation."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)

    def new_workdir(self):
        """A working directory of a run's own, so that what is in it afterwards is what that run made."""
        return Path(tempfile.mkdtemp(dir=self.tmp))

    def assert_refused(self, *flags):
        work = self.new_workdir()
        code, out, started = run_with_java(work, *flags, javac=False)
        self.assertEqual(code, 2, out)
        self.assertIn("javac", refusal(out))
        self.assertIn("--per-replicate-trees", refusal(out))  # the way on with the Java runtime that is there
        self.assertEqual(started, [])
        self.assertFalse((work / "Toy_species").exists())  # refused before anything was made

    def assert_not_refused(self, *flags, javac=False):
        """Asserts that the run got past the checks. Without input it then stops at its first step."""
        work = self.new_workdir()
        code, out, _ = run_with_java(work, *flags, javac=javac)
        self.assertNotEqual(code, 2, out)
        self.assertNotIn("javac", out)
        self.assertTrue((work / "Toy_species").is_dir(), out)

    def test_a_run_through_step_8_on_the_shared_tree_is_refused_without_javac(self):
        for flags in (("--start-step", 4), ("--start-step", 7, "--stop-step", 8), ("--start-step", 5, "--shared-tree"),
                      ("--start-step", 8, "--stop-step", 8, "--shared-tree")):
            with self.subTest(flags=flags):
                self.assert_refused(*flags)

    def test_a_whole_run_is_refused_without_javac(self):
        if any(c.isspace() for c in str(self.tmp.resolve())):
            self.skipTest("the temporary folder's own path has a space, which a run with step 3 is refused for first")
        self.assert_refused()  # steps 1 to 10: the case the check is for

    def test_with_javac_the_run_starts(self):
        for flags in (("--start-step", 4), ("--start-step", 7, "--stop-step", 8),
                      ("--start-step", 8, "--stop-step", 8, "--shared-tree")):
            with self.subTest(flags=flags):
                self.assert_not_refused(*flags, javac=True)

    def test_a_tree_per_replicate_needs_no_compiler(self):
        # EcoSim's own command line runs each replicate there, and a Java runtime is enough for that.
        for steps in ((4, 10), (7, 8), (8, 8)):
            with self.subTest(steps=steps):
                self.assert_not_refused("--start-step", steps[0], "--stop-step", steps[1], "--per-replicate-trees")

    def test_the_compiler_is_not_checked_when_step_8_is_not_in_the_run(self):
        for steps in ((4, 7), (7, 7), (9, 10)):
            with self.subTest(steps=steps):
                self.assert_not_refused("--start-step", steps[0], "--stop-step", steps[1])
        with self.subTest("--setup-only"):  # it makes the folders and runs no step
            work = self.new_workdir()
            code, out, _ = run_with_java(work, "--start-step", 4, "--setup-only", javac=False)
            self.assertEqual(code, 0, out)
            self.assertTrue((work / "Toy_species" / "input").is_dir())

    def test_step_8_alone_goes_on_with_the_per_replicate_trees_it_finds(self):
        # With neither tree option a start at step 8 takes the trees an earlier run built for its replicates,
        # which only step 8 looks for. They need no compiler, so the check before the run leaves this start alone.
        work = self.new_workdir()
        step_7_outputs(work / "Toy_species", per_replicate_trees=True)
        code, out, started = run_with_java(work, "--start-step", 8, "--stop-step", 8, javac=False)
        self.assertNotEqual(code, 2, out)
        self.assertNotIn("javac", out)
        self.assertEqual([(cmd[0], "-jar" in cmd) for cmd in started], [("java", True)] * 2, out)  # each replicate

    def test_step_8_alone_on_the_shared_tree_says_itself_that_the_compiler_is_missing(self):
        # The same command line in a folder without such trees: the check before the run cannot tell the two apart.
        work = self.new_workdir()
        species = work / "Toy_species"
        inputs = step_7_outputs(species)
        code, out, started = run_with_java(work, "--start-step", 8, "--stop-step", 8, javac=False)
        self.assertEqual(code, 1, out)  # step 8's own refusal: the check before the run exits with 2
        self.assertIn("javac", out)
        self.assertEqual(started, [])
        # What a start at step 8 reads is still there for the one that follows once a JDK is installed.
        kept = (inputs / NAMES_FASTA, species / "ecosim_output_core_gene_alignment" / "rarefaction_genes.csv",
                species / "rerooted_trees" / "Toy species.nwk")
        self.assertEqual([path.name for path in kept if not path.exists()], [])


class JavaTest(unittest.TestCase):
    """EcoSim is a Java program, and step 8 runs it with either kind of tree. Found at step 8, a missing Java
    would stop the run after the hours of annotation, and after the step has removed an earlier run's results."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        (self.work / "ecosim" / "bin").mkdir(parents=True)  # a run through step 8 is refused without EcoSim's helpers

    def run_steps(self, first, last, *flags, installed=()):
        """main() for steps first to last on a machine whose only programs are those in `installed`."""
        def on_path(program, *_, **__):
            return f"/stand-in/{program}" if program in installed else None

        with mock.patch("shutil.which", on_path), mock.patch.object(pipeline, "ECOSIM_DIR", str(self.work / "ecosim")):
            return run_main("--species", "Toy species", "--workdir", self.work, "--no-auto-outgroup",
                            "--outgroup-id", "outgroup", "--start-step", first, "--stop-step", last, *flags,
                            tools=Tools(*installed))

    def test_a_run_through_step_8_is_refused_without_java(self):
        for steps, flags in (((4, 10), ()), ((7, 8), ("--per-replicate-trees",)), ((8, 8), ()),
                             ((8, 9), ("--shared-tree",)), ((8, 8), ("--gmyc",))):
            with self.subTest(steps=steps, flags=flags):
                code, out = self.run_steps(*steps, *flags)
                self.assertEqual(code, 2, out)
                self.assertIn("needs Java, which was not found", refusal(out))
                # Not the advice for a missing compiler: a tree per replicate needs Java just the same.
                self.assertNotIn("--per-replicate-trees", refusal(out))
                self.assertFalse((self.work / "Toy_species").exists())  # refused before anything was made

    def test_java_is_not_asked_for_when_step_8_is_not_in_the_run(self):
        for steps in ((4, 7), (9, 10)):
            with self.subTest(steps=steps):
                code, out = self.run_steps(*steps)
                self.assertNotEqual(code, 2, out)
        with self.subTest("--setup-only"):  # it makes the folders and runs no step
            code, out = self.run_steps(4, 10, "--setup-only")
            self.assertEqual(code, 0, out)

    def test_with_java_the_run_starts(self):
        # Without a compiler, so with a tree per replicate. Without input it then stops at its first step.
        code, out = self.run_steps(8, 8, "--per-replicate-trees", installed=("java",))
        self.assertNotEqual(code, 2, out)
        self.assertTrue((self.work / "Toy_species").is_dir(), out)


class RarefactionFitTest(unittest.TestCase):
    """--rarefaction-fit once fits the largest gene number once and reruns only the demarcation for every
    other replicate. That is a rarefaction on one tree: with a tree per replicate, each has a fit of its own."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)

    def run_steps(self, first, last, *flags):
        return run_with_java(self.work, "--start-step", first, "--stop-step", last, *flags)

    def test_one_fit_is_refused_with_a_tree_per_replicate(self):
        for steps in ((4, 10), (7, 8), (8, 8)):
            with self.subTest(steps=steps):
                code, out, started = self.run_steps(*steps, "--rarefaction-fit", "once", "--per-replicate-trees")
                self.assertEqual(code, 2, out)
                self.assertIn("--rarefaction-fit", refusal(out))
                self.assertIn("--per-replicate-trees", refusal(out))
                self.assertEqual(started, [])
                self.assertFalse((self.work / "Toy_species").exists())  # refused before anything was made

    def test_one_fit_asked_at_step_8_alone_does_not_become_a_fit_for_each_tree_found_there(self):
        # With neither tree option a start at step 8 goes on with the per-replicate trees it finds, and EcoSim's
        # own command line then fits every replicate on its own tree. Asked for one fit, it has to refuse those
        # trees as --per-replicate-trees is refused, or take the shared tree: not run a fit for each without a
        # word about it, under a run record that says once.
        step_7_outputs(self.work / "Toy_species", per_replicate_trees=True)
        _, _, started = self.run_steps(8, 8, "--rarefaction-fit", "once")
        fitted_on_trees_of_their_own = [cmd for cmd in started if "-jar" in cmd]
        self.assertEqual(len(fitted_on_trees_of_their_own), 0, "replicates that EcoSim's own command line was given")

    def test_one_fit_is_accepted_on_the_shared_tree(self):
        for tree in ((), ("--shared-tree",)):
            with self.subTest(tree=tree):
                code, out, _ = self.run_steps(7, 8, "--rarefaction-fit", "once", *tree)
                self.assertNotEqual(code, 2, out)

    def test_a_fit_for_each_replicate_is_accepted_with_either_kind_of_tree(self):
        for tree in ((), ("--shared-tree",), ("--per-replicate-trees",)):
            with self.subTest(tree=tree):
                code, out, _ = self.run_steps(7, 8, "--rarefaction-fit", "each", *tree)
                self.assertNotEqual(code, 2, out)

    def test_any_other_word_is_refused(self):
        code, out, _ = self.run_steps(7, 8, "--rarefaction-fit", "twice")
        self.assertEqual(code, 2, out)
        self.assertIn("--rarefaction-fit", refusal(out))
        self.assertIn("twice", refusal(out))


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


class KeptOutputsTest(unittest.TestCase):
    """Before a run starts, main() says which outputs it will keep (--keep, --discard)."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)

    def keeping(self, *flags):
        """The line main() prints about the outputs a run with these options keeps."""
        code, out = run_main("--species", "Toy species", "--workdir", self.work, "--no-auto-outgroup",
                             "--outgroup-id", "outgroup", "--start-step", 9, "--stop-step", 9, *flags)
        self.assertNotEqual(code, 2, out)
        lines = [line for line in out.splitlines() if line.startswith("Keeping:")]
        self.assertEqual(len(lines), 1, out)
        return lines[0]

    def test_discard_all_names_the_tables_that_are_always_kept(self):
        # Not "nothing", and not the summary alone: no --discard removes these tables of the EcoSim output
        # folder, the number of ecotypes of every rarefaction replicate among them.
        said = self.keeping("--discard", "all")
        self.assertEqual(said, f"Keeping: only the tables that are always kept ({', '.join(ALWAYS_KEPT)})")
        for table in ("ecotype_summary.csv", COUNTS_TABLE):
            self.assertIn(table, said)

    def test_the_outputs_that_are_kept_are_named_instead(self):
        self.assertEqual(self.keeping("--discard", "all", "--keep", "rerooted_tree"), "Keeping: rerooted_tree")
        self.assertEqual(self.keeping(), "Keeping: " + ", ".join(sorted(DEFAULT_KEEP)))


class OptionHelpTest(unittest.TestCase):
    """What --help says of the options whose effect depends on the step a run starts at or on the tree the
    replicates are run on."""

    def help(self):
        """The text of --help as one line. (argparse fits it to the terminal's width, and breaks a line inside
        an option's name too: the width here is one that nothing is broken at.)"""
        with mock.patch.dict(os.environ, {"COLUMNS": "100000"}):
            code, out = run_main("--help")
        self.assertEqual(code, 0, out)
        return " ".join(out.split())

    def test_the_help_of_the_rarefaction_and_of_the_other_methods_says_what_holds(self):
        said = self.help()
        for option, statement in (
                ("--gene-counts", "a number given twice is drawn once"),
                # The number of replicates is step 7's, not that of the step 8 it is given to.
                ("--replicates", "Step 7 draws the subsets, so a run that starts at step 8 runs those and the whole "
                                 "core genome as often, whatever is given here (the number given counts there only "
                                 "when step 7 drew no random subsets)"),
                ("--rarefaction-fit", "the one fit's tolerance is kept, so at gene numbers too short for the model "
                                      "to match the tree at that tolerance the count is EcoSim's rule by clade size "
                                      "(see the README)"),
                ("--discard", f"The tables that are always kept ({', '.join(ALWAYS_KEPT)}) stay whatever is "
                              "discarded, and --keep wins over --discard."),
                ("--med", "in step 8 on the full core-genome tree count its nodes on the rarefaction's gene subsets "
                          "(not with --per-replicate-trees)"),
                ("--med", "Needs the sorted alignment that step 4 writes (pipeline_temp_<alignment>/, which a run "
                          "that finishes deletes)"),
                ("--fastbaps", "in step 8 count its clusters on the rarefaction's gene subsets (not with "
                               "--per-replicate-trees). Needs R with the fastbaps package.")):
            with self.subTest(option=option, statement=statement):
                self.assertIn(statement, said)

    def test_the_help_no_longer_says_what_does_not_hold(self):
        said = self.help()
        # With --rarefaction-fit once a replicate is a demarcation alone.
        self.assertNotIn("Each one is an EcoSim fit and demarcation", said)
        # MED runs in a start at step 8 too, as long as the sorted alignment of step 4 is still there.
        self.assertNotIn("Needs a run that includes step 4", said)
        # "all" does not discard the tables that are always kept.
        self.assertNotIn("Don't keep these default outputs ('all' for everything)", said)
        self.assertIn("Don't keep these default outputs ('all' for every item).", said)


if __name__ == "__main__":
    unittest.main()
