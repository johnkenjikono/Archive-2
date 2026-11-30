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


def fake_modal(outcomes):
    """Stands in for the modal package. Decorators hand back the function they wrap, and
    run_species.starmap yields `outcomes` once, in row order, as Modal does with return_exceptions=True."""
    class Function:
        def __init__(self, raw_function):
            self.raw_function = raw_function

        def starmap(self, inputs, return_exceptions=False):
            return iter(outcomes)

    class App:
        def __init__(self, *args, **kwargs):
            pass

        def function(self, **kwargs):
            return Function

        def local_entrypoint(self):
            return lambda function: function

    modal = types.ModuleType("modal")
    modal.App, modal.Image, modal.Volume = App, mock.MagicMock(), mock.MagicMock()
    return modal


class BatchTest(unittest.TestCase):
    """modal run modal_app.py --csv-file: the exit status says whether every row ran."""

    def batch(self, outcomes):
        out = io.StringIO()
        with tempfile.TemporaryDirectory() as d, mock.patch.dict(sys.modules, {"modal": fake_modal(outcomes)}):
            sys.modules.pop("modal_app", None)
            modal_app = importlib.import_module("modal_app")
            csv_path = Path(d) / "species.csv"
            csv_path.write_text("Species Name,Genomes,Notes,Outgroup\nFake alpha,,,\nFake beta,,,GCF_1.1\n")
            with contextlib.redirect_stdout(out):
                try:
                    modal_app.main(csv_file=str(csv_path))
                    code = 0
                except SystemExit as exc:
                    code = exc.code if isinstance(exc.code, int) else int(exc.code is not None)
        return code, out.getvalue()

    def test_a_failed_row_gives_a_nonzero_exit_status(self):
        code, out = self.batch([None, RuntimeError("container exited with status 1")])
        self.assertIn("Row 2 Fake alpha: ok", out)
        self.assertIn("Row 3 Fake beta: failed: container exited with status 1", out)
        self.assertEqual(code, 1)

    def test_a_batch_without_failures_exits_zero(self):
        code, out = self.batch([None, None])
        self.assertIn("Row 3 Fake beta: ok", out)
        self.assertEqual(code, 0)


if __name__ == "__main__":
    unittest.main()
