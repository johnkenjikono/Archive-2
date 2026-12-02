"""Run from the repo root: python -m unittest steps.test_modal_app
The modal package is replaced by a stand-in, so nothing here needs Modal or reaches it."""
import contextlib
import importlib
import io
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

import pipeline  # noqa: F401  (modal_app's batch entrypoint imports it; loaded here so the stand-in below never unloads it)


def fake_modal(spawned):
    """Stands in for the modal package. Decorators hand back the function they wrap, and
    run_species.spawn only records its arguments in `spawned`."""
    class Function:
        def __init__(self, raw_function):
            self.raw_function = raw_function

        def spawn(self, *args):
            spawned.append(args)
            return types.SimpleNamespace(object_id=f"fc-{len(spawned)}")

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


class BatchTest(unittest.TestCase):
    """modal run --detach modal_app.py --csv-file: every row is handed to Modal, and nothing waits for it."""

    def test_every_row_is_spawned_with_its_outgroup_and_the_extra_arguments(self):
        spawned, out = [], io.StringIO()
        with tempfile.TemporaryDirectory() as d, mock.patch.dict(sys.modules, {"modal": fake_modal(spawned)}):
            sys.modules.pop("modal_app", None)
            modal_app = importlib.import_module("modal_app")
            csv_path = Path(d) / "species.csv"
            csv_path.write_text("Species Name,Genomes,Notes,Outgroup\nFake alpha,,,\nFake beta,,,GCF_1.1\n")
            with contextlib.redirect_stdout(out):
                modal_app.main(csv_file=str(csv_path), db="db-light", extra="--niche")
        self.assertEqual([(sp, og, db, extra) for sp, og, db, extra in spawned],
                         [("Fake alpha", spawned[0][1], "db-light", "--niche"), ("Fake beta", "GCF_1.1", "db-light", "--niche")])
        self.assertFalse(spawned[0][1])  # no outgroup given: the pipeline picks one
        self.assertIn("Row 2 Fake alpha: started as fc-1", out.getvalue())
        self.assertIn("Row 3 Fake beta: started as fc-2", out.getvalue())


class RunSpeciesTest(unittest.TestCase):
    def setUp(self):
        with mock.patch.dict(sys.modules, {"modal": fake_modal([])}):
            sys.modules.pop("modal_app", None)
            self.modal_app = importlib.import_module("modal_app")
        sys.modules.pop("modal_app", None)

    def run_species(self, outcome, status_dir):
        """run_species for "Fake alpha" with subprocess.run doing outcome; the status files it leaves."""
        with mock.patch.object(self.modal_app.subprocess, "run", side_effect=outcome), \
                mock.patch.object(self.modal_app, "results"), \
                mock.patch.object(self.modal_app, "STATUS_DIR", status_dir), contextlib.redirect_stderr(io.StringIO()):
            self.modal_app.run_species.raw_function("Fake alpha")
        return {p.name: p.read_text() for p in status_dir.iterdir()}

    def test_a_pipeline_failure_is_recorded_and_not_raised_for_modal_to_retry(self):
        import subprocess
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(self.run_species(None, Path(d)), {"Fake_alpha.ok": "exit 0\n"})
            # A rerun that fails replaces the earlier run's outcome.
            failed = subprocess.CalledProcessError(2, "pipeline.py")
            self.assertEqual(self.run_species(failed, Path(d)), {"Fake_alpha.failed": "exit 2\n"})

    def test_only_the_api_keys_are_sent_from_the_env_file(self):
        with tempfile.TemporaryDirectory() as d:
            (Path(d) / ".env").write_text("ANTHROPIC_API_KEY=a\nECOSIM_DIR=/Users/me/ecosim\nECOSIM_JAR=/x.jar\n")
            with mock.patch.object(self.modal_app, "HERE", Path(d)):
                self.assertEqual(self.modal_app._api_keys(), {"ANTHROPIC_API_KEY": "a"})


if __name__ == "__main__":
    unittest.main()
