"""Run from the repo root: python -m unittest steps.test_pipeline"""
import contextlib
import io
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pipeline


def run_main(*argv):
    """pipeline.main() as the command line runs it; returns (exit status, everything it printed).
    The tool-version probes behind run_parameters.json are skipped, so no external program is started."""
    out = io.StringIO()
    with mock.patch.object(sys, "argv", ["pipeline.py", *map(str, argv)]), \
            mock.patch.object(pipeline, "collect_provenance", return_value={}), \
            contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        try:
            pipeline.main()
            code = 0
        except SystemExit as exc:
            code = exc.code if isinstance(exc.code, int) else int(exc.code is not None)
    return code, out.getvalue()


class CsvBatchTest(unittest.TestCase):
    """--csv-file: every row is attempted, and the exit status says whether all of them ran."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.csv = self.work / "species.csv"
        self.csv.write_text("Species Name,Genomes,Notes,Outgroup\nFake alpha,,,\nFake beta,,,\n")

    def batch(self, *flags):
        return run_main("--csv-file", self.csv, "--workdir", self.work, *flags)

    def test_failed_rows_give_a_nonzero_exit_status(self):
        # Step 3 in an empty species folder stops at "No GFF3 files": a real failed row, without NCBI or Bakta.
        code, out = self.batch("--start-step", 3)
        self.assertIn("Succeeded: 0, Failed: 2", out)
        self.assertEqual(code, 1)

    def test_one_failed_row_is_enough_and_the_other_rows_still_run(self):
        (self.work / "Fake_alpha").write_text("")  # a file where the species folder belongs: that row raises
        code, out = self.batch("--setup-only")
        self.assertIn("Succeeded: 1, Failed: 1", out)
        self.assertTrue((self.work / "Fake_beta" / "input").is_dir())
        self.assertEqual(code, 1)

    def test_a_batch_without_failures_exits_zero(self):
        code, out = self.batch("--setup-only")
        self.assertIn("Succeeded: 2, Failed: 0", out)
        self.assertEqual(code, 0)


if __name__ == "__main__":
    unittest.main()
