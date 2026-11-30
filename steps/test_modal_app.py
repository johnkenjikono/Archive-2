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


if __name__ == "__main__":
    unittest.main()
