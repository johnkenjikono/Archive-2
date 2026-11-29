"""Run from the repo root: python -m unittest steps.test_readme
What README.md and the scripts' usage notes tell people to do, checked against the code they describe.
The modal package is replaced by a stand-in, so nothing here needs Modal or reaches it."""
import contextlib
import importlib
import io
import re
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

import pipeline  # noqa: F401  (modal_app's batch entrypoint imports it; loaded here so the stand-in never unloads it)

REPO = Path(__file__).resolve().parent.parent
README = (REPO / "README.md").read_text(encoding="utf-8")


def section(heading):
    """The README text under one heading, up to the next heading of the same or a higher level."""
    level = len(heading) - len(heading.lstrip("#"))
    start = README.index(f"\n{heading}\n") + 1
    body = start + len(heading)
    following = re.search(rf"^#{{1,{level}}} ", README[body:], re.M)
    return README[start:body + following.start()] if following else README[start:]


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
    modal.App, modal.Image, modal.Volume = App, mock.MagicMock(), mock.MagicMock()
    return modal


@contextlib.contextmanager
def modal_app_with(modal):
    """modal_app.py imported afresh against the given stand-in."""
    with mock.patch.dict(sys.modules, {"modal": modal}):
        sys.modules.pop("modal_app", None)
        yield importlib.import_module("modal_app")


# Launches whose caller waits for the result. Modal cancels them when that caller goes away.
WAITING = {"remote", "map", "starmap", "for_each"}


class ModalBatchDocsTest(unittest.TestCase):
    """What the docs say about `modal run modal_app.py --csv-file` has to fit how the batch is launched."""

    def test_batch_docs_fit_how_the_batch_is_launched(self):
        launches = []
        with tempfile.TemporaryDirectory() as d, modal_app_with(fake_modal(launches)) as modal_app:
            csv_path = Path(d) / "species.csv"
            csv_path.write_text("Species Name,Genomes,Notes,Outgroup\nFake alpha,,,\nFake beta,,,GCF_1.1\n")
            with contextlib.redirect_stdout(io.StringIO()):
                modal_app.main(csv_file=str(csv_path))
            batch_usage = re.search(r"^Batch:.*(?:\n[ \t]+.*)*", modal_app.__doc__, re.M).group(0)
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


if __name__ == "__main__":
    unittest.main()
