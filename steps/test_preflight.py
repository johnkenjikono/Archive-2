"""Run from the repo root: python -m unittest steps.test_preflight
What pipeline.main() checks before a run starts. The Anthropic SDK and the programs behind subprocess.run
are replaced by stand-ins, so nothing here needs a key, the network or any of the pipeline's tools."""
import contextlib
import io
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


def no_tools(cmd, *args, **kwargs):
    """Stands in for subprocess.run on a machine with none of the pipeline's programs installed."""
    raise FileNotFoundError(cmd[0])


def run_main(*argv, anthropic=None):
    """pipeline.main() as the command line runs it; returns (exit status, everything it printed).
    anthropic: the module `import anthropic` finds; None means the package is not installed."""
    out = io.StringIO()
    with mock.patch.object(sys, "argv", ["pipeline.py", *map(str, argv)]), \
            mock.patch.dict(sys.modules, {"anthropic": anthropic}), \
            mock.patch("subprocess.run", no_tools), \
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


if __name__ == "__main__":
    unittest.main()
