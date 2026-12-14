"""Run from the repo root: python -m unittest steps.test_gene_counts"""
import contextlib
import csv
import io
import tempfile
import unittest
from pathlib import Path

from steps.rarefaction import DEFAULT_GENE_COUNTS, FULL_CORE_NAME, create_rarefaction_fastas
from steps.test_readme import pipeline_parser


def write_alignment(folder, n_genes, gene_bp=4):
    """An alignment of n_genes core genes for an outgroup and three genomes, with Panaroo's gene header."""
    alignment, header = folder / "core_gene_alignment.aln", folder / "core_alignment_header.embl"
    alignment.write_text("".join(f">{name}\n{base * gene_bp * n_genes}\n"
                                 for name, base in (("outgroup", "T"), ("a", "A"), ("b", "C"), ("c", "G"))))
    header.write_text("".join(f"FT   feature         {i * gene_bp + 1}..{(i + 1) * gene_bp}\n"
                              f"FT                   /label=gene{i:03d}.aln\n" for i in range(n_genes)))
    return alignment, header


class DefaultGeneCountsTest(unittest.TestCase):
    def test_the_default_is_1_3_7_20_100_500_in_the_pipeline_and_the_step(self):
        self.assertEqual(DEFAULT_GENE_COUNTS, (1, 3, 7, 20, 100, 500))
        parser = pipeline_parser()
        action = next(a for a in parser._actions if "--gene-counts" in a.option_strings)
        self.assertEqual(action.default, [1, 3, 7, 20, 100, 500])
        # The full core genome ("everything") is run unless it is turned off.
        self.assertFalse(next(a for a in parser._actions if "--no-full-core" in a.option_strings).default)


class DrawsTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)

    def draw(self, n_genes, **kwargs):
        alignment, header = write_alignment(self.base, n_genes)
        said = io.StringIO()
        with contextlib.redirect_stdout(said):
            create_rarefaction_fastas(str(alignment), output_folder=str(self.base / "draws"),
                                      gene_header=str(header), trials_per_count=2, **kwargs)
        with open(self.base / "draws" / "rarefaction_genes.csv", newline="") as f:
            return list(csv.DictReader(f)), said.getvalue()

    def test_default_draws_every_level_and_ends_on_the_full_core_genome(self):
        manifest, _ = self.draw(120)
        self.assertEqual([(row["file"], row["gene_count"]) for row in manifest],
                         [(f"sim_species_g{n}_t{t}", str(n)) for n in (1, 3, 7, 20, 100) for t in (1, 2)]
                         + [(FULL_CORE_NAME, "120")])
        self.assertEqual(manifest[-1]["genes"], "all")
        for row in manifest[:-1]:  # drawn without replacement
            self.assertEqual(len(set(row["genes"].split(";"))), int(row["gene_count"]))

    def test_a_level_above_the_number_of_core_genes_is_skipped_and_said(self):
        manifest, said = self.draw(8)
        self.assertEqual(sorted({int(row["gene_count"]) for row in manifest if row["trial"]}), [1, 3, 7])
        self.assertEqual(manifest[-1]["file"], FULL_CORE_NAME)
        self.assertIn("Skipping g=20: only 8 core genes available", said)
        self.assertIn("Skipping g=100: only 8 core genes available", said)
        self.assertEqual(sorted(path.name for path in (self.base / "draws").glob("*_g20_*")), [])


if __name__ == "__main__":
    unittest.main()
