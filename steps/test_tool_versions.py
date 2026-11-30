"""Run from the repo root: python -m unittest steps.test_tool_versions
Stand-ins on PATH answer the version probes. Only the last test starts a real tool: R, where it is installed."""
import argparse
import json
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pipeline

# What each stand-in (a sh script) prints for the probe the pipeline makes of the tool.
# Rscript -e <script> <package>...: R's version, then each package's. git -C <folder> rev-parse HEAD: its commit.
TOOLS = {
    "TreeCluster.py": '[ "$1" = --version ] && echo "TreeCluster version 1.0.5"',
    "mptp": '[ "$1" = --version ] && echo "mptp 0.2.5_macos_x86_64, 16GB RAM, 8 cores"',
    "poppunk": '[ "$1" = --version ] && echo "poppunk 2.7.8"',
    "Rscript": ('shift 2; line="R version 4.5.3 (2026-03-11)"; for p in "$@"; do line="$line; $p 1.0.8"; done; '
                'echo "$line"'),
    "git": '[ "$3 $4" = "rev-parse HEAD" ] && echo "commit of $2"',
}
METHODS = ("treecluster", "mptp", "fastbaps", "poppunk", "popcogent", "gmyc")
NOT_ASKED = dict(treecluster=None, mptp=False, fastbaps=False, poppunk=False, popcogent=False, gmyc=False)


class ToolVersionTest(unittest.TestCase):
    """run_parameters.json names the version of each delimitation tool a run asked for. It recorded the flags
    alone, so a table could not be traced to the TreeCluster, mPTP, PopPUNK or fastbaps that made it."""

    def software(self, tools=tuple(TOOLS), popcogent_dir="/opt/PopCOGenT/src/PopCOGenT", **flags):
        """The "software" block of the run_parameters.json written for a run with flags, with only the
        stand-ins named in tools on PATH."""
        with tempfile.TemporaryDirectory() as d, mock.patch.dict(os.environ):
            bin_dir = Path(d) / "bin"
            bin_dir.mkdir()
            for name in tools:
                (bin_dir / name).write_text(f"#!/bin/sh\n{TOOLS[name]}\n")
                (bin_dir / name).chmod(0o755)
            os.environ["PATH"] = str(bin_dir)
            os.environ.pop("POPCOGENT_DIR", None)
            if popcogent_dir:
                os.environ["POPCOGENT_DIR"] = popcogent_dir
            args = argparse.Namespace(keep=set(), db=None, start_step=1, stop_step=10, **{**NOT_ASKED, **flags})
            with mock.patch.object(pipeline, "_probe_version", wraps=pipeline._probe_version) as self.probe:
                pipeline.write_run_parameters(d, "Test species", None, args)
            return json.loads((Path(d) / "run_parameters.json").read_text())["software"]

    def test_the_tools_a_run_asked_for_are_recorded(self):
        software = self.software(treecluster=[], mptp=True, fastbaps=True, poppunk=True, popcogent=True, gmyc=True)
        self.assertEqual({method: software.get(method) for method in METHODS}, {
            "treecluster": "TreeCluster version 1.0.5",
            "mptp": "mptp 0.2.5_macos_x86_64, 16GB RAM, 8 cores",
            "fastbaps": "R version 4.5.3 (2026-03-11); fastbaps 1.0.8",
            "poppunk": "poppunk 2.7.8",
            "popcogent": "commit of /opt/PopCOGenT/src/PopCOGenT",  # run from a checkout, so that checkout's commit
            "gmyc": "R version 4.5.3 (2026-03-11); ape 1.0.8; splits 1.0.8",
        })

    def test_a_run_without_them_probes_and_lists_none(self):
        def probed():
            return sorted({call.args[0][0] for call in self.probe.call_args_list} & set(TOOLS))

        self.software(mptp=True)
        self.assertEqual(probed(), ["mptp"])  # the method asked for, and no other
        software = self.software()
        self.assertEqual(sorted(set(software) & set(METHODS)), [])
        self.assertEqual(probed(), [])  # a default run is not slowed by tools it never starts

    def test_a_tool_that_cannot_be_run_is_recorded_as_missing(self):
        software = self.software(tools=("TreeCluster.py",), treecluster=[0.01], mptp=True)
        self.assertEqual((software["treecluster"], software["mptp"]), ("TreeCluster version 1.0.5", None))

    def test_popcogent_without_its_folder_is_missing_not_the_current_folders_commit(self):
        self.assertIsNone(self.software(popcogent_dir=None, popcogent=True)["popcogent"])

    @unittest.skipUnless(shutil.which("Rscript"), "Rscript not on PATH")
    def test_the_r_probe_names_r_and_each_package(self):
        line = pipeline._probe_version(["Rscript", "-e", pipeline.R_VERSIONS, "stats", "utils"])
        self.assertRegex(line, r"^R version \d\S* .*; stats \d\S*; utils \d\S*$")


if __name__ == "__main__":
    unittest.main()
