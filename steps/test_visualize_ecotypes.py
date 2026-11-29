"""Run from the repo root: python -m unittest steps.test_visualize_ecotypes"""
import tempfile
import unittest
from pathlib import Path

from steps.parsing import FULL_CORE_XML
from steps.visualize_ecotypes import plot_folder


def write_xml(path, sizes):
    """An EcoSim result: an outgroup and one clade per ecotype, with these numbers of tips."""
    members = [[f"e{n}_{i}" for i in range(size)] for n, size in enumerate(sizes, start=1)]
    clades = ",".join(f"{group[0]}:0.02" if len(group) == 1
                      else "(" + ",".join(f"{m}:0.01" for m in group) + "):0.01" for group in members)
    ecotypes = "".join(
        f'<ecotype number="{n}">' + "".join(f'<member name="{m}"/>' for m in group) + "</ecotype>"
        for n, group in enumerate(members, start=1))
    path.write_text(
        f'<root><phylogeny><outgroup value="outgroup"/><tree value="(outgroup:0.5,({clades}):0.1);"/></phylogeny>'
        f"<demarcation><ecotypes>{ecotypes}</ecotypes></demarcation></root>")


class PlotFolderTest(unittest.TestCase):
    def test_results_are_plotted_in_a_folder_named_with_brackets(self):
        # NCBI writes some species as "[Haemophilus] ducreyi", and the run folder takes that name.
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d) / "[Haemophilus]_ducreyi" / "ecosim_output_x"
            folder.mkdir(parents=True)
            for name in (FULL_CORE_XML, "sim_species_g100_t1_results.xml"):
                write_xml(folder / name, [2, 2])
            plots = folder / "ecotype_plots"
            self.assertEqual(plot_folder(str(folder), str(plots), pies=False, summary=False, tracks=False), 1)
            # The full core genome result alone, as in any other folder that also holds replicates.
            self.assertEqual([p.name for p in plots.glob("*.png")], ["full_core_genome_results.png"])


if __name__ == "__main__":
    unittest.main()
