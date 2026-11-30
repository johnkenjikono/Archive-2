"""Run from the repo root: python -m unittest steps.test_gene_content"""
import csv
import tempfile
import unittest
from pathlib import Path

from steps.gene_content import run_gene_content
from steps.parsing import FULL_CORE_XML

TAXA = [f"GCA_{i}.1" for i in range(12)]
OUTPUTS = ("gene_ecotype_association.csv", "ecotype_unique_genes.csv")


def write_run(folder, ecotype_of, genes):
    """ecotype_membership.csv and a Panaroo gene_presence_absence.csv in folder, and tables an earlier run
    left there. genes: {gene: the taxa that carry it}. Returns the presence/absence path."""
    with open(folder / "ecotype_membership.csv", "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["file", "gene_count", "trial", "ecotype", "ecotype_size", "taxon", "representative"])
        writer.writerows([FULL_CORE_XML, "full", "", ecotype, 0, taxon, taxon] for taxon, ecotype in ecotype_of.items())
    presence = folder / "gene_presence_absence.csv"
    with open(presence, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["Gene", "Non-unique Gene name", "Annotation", *ecotype_of, "outgroup"])
        for gene, carriers in genes.items():
            writer.writerow([gene, "", "a product", *(gene if taxon in carriers else "" for taxon in ecotype_of), gene])
    for name in OUTPUTS:
        (folder / name).write_text("STALE\n")
    return presence


class OneEcotypeTest(unittest.TestCase):
    """EcoSim can put every genome in one ecotype. No gene can then go with one ecotype more than another;
    the step used to stop on a TypeError from the p-values it did not have."""

    def one_ecotype(self, genes):
        """(what run_gene_content returns, the output tables in the folder afterwards) for one ecotype of 12."""
        with tempfile.TemporaryDirectory() as d:
            presence = write_run(Path(d), {taxon: "1" for taxon in TAXA}, genes)
            return run_gene_content(d, presence), [name for name in OUTPUTS if (Path(d) / name).exists()]

    def test_accessory_genes_are_not_tested_and_no_earlier_table_is_left(self):
        # '<' not supported between instances of 'NoneType' and 'NoneType', from sorting the p-values
        genes = {"in_five": set(TAXA[:5]), "in_odd": set(TAXA[1::2]), "core": set(TAXA)}
        self.assertEqual(self.one_ecotype(genes), (None, []))

    def test_one_accessory_gene(self):
        # unsupported operand type(s) for *: 'NoneType' and 'int', from the one p-value
        self.assertEqual(self.one_ecotype({"in_five": set(TAXA[:5]), "core": set(TAXA)}), (None, []))

    def test_core_genes_are_not_listed_as_specific_to_the_only_ecotype(self):
        # No error here, but ecotype_unique_genes.csv named every core gene: in all of ecotype 1, in none outside it.
        self.assertEqual(self.one_ecotype({"core": set(TAXA)}), (None, []))

    def test_two_ecotypes_are_tested_as_before(self):
        with tempfile.TemporaryDirectory() as d:
            ecotype_of = {taxon: "1" if i < 6 else "2" for i, taxon in enumerate(TAXA)}
            presence = write_run(Path(d), ecotype_of, {"in_ecotype_1": set(TAXA[:6]), "core": set(TAXA)})
            association, unique = run_gene_content(d, presence)
            with open(association, newline="") as f:
                rows = list(csv.DictReader(f))
            self.assertEqual([(r["gene"], r["present_by_ecotype"]) for r in rows], [("in_ecotype_1", "1:6/6 2:0/6")])
            self.assertLess(float(rows[0]["q_bh"]), 0.01)
            with open(unique, newline="") as f:
                self.assertEqual([(r["ecotype"], r["gene"]) for r in csv.DictReader(f)], [("1", "in_ecotype_1")])


if __name__ == "__main__":
    unittest.main()
