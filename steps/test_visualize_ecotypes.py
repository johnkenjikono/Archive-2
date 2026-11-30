"""Run from the repo root: python -m unittest steps.test_visualize_ecotypes"""
import re
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from matplotlib.figure import Figure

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


def tracks_figure(test, sizes):
    """The figure plot_folder saves as *_tracks.png for a full-core result with ecotypes of these sizes."""
    tmp = tempfile.TemporaryDirectory()
    test.addCleanup(tmp.cleanup)
    folder = Path(tmp.name)
    write_xml(folder / FULL_CORE_XML, sizes)
    # Neighbouring ecotypes get opposite support, as step 9 would write it.
    (folder / "ecotype_support.csv").write_text("ecotype,size,support_g1,support_g20,members\n" + "".join(
        f"{n},{size},{n % 2:.4f},{1 - n % 2:.4f},\n" for n, size in enumerate(sizes, start=1)))
    with mock.patch.object(Figure, "savefig", autospec=True, side_effect=Figure.savefig) as savefig:
        test.assertEqual(plot_folder(str(folder), str(folder / "ecotype_plots"), trees=False, pies=False,
                                     summary=False), 1)
    return savefig.call_args.args[0]


class TracksFigureTest(unittest.TestCase):
    def test_support_cells_are_drawn_level_with_their_ecotype(self):
        fig = tracks_figure(self, [6] * 10)
        strip, grid, bar = fig.axes[1], fig.axes[4], fig.axes[5]
        columns = len(grid.patches) // len(strip.patches)
        for k, block in enumerate(strip.patches):
            for cell in grid.patches[k * columns:(k + 1) * columns]:
                for edge in ("y0", "y1"):
                    self.assertAlmostEqual(getattr(cell.get_window_extent(), edge),
                                           getattr(block.get_window_extent(), edge), places=6, msg=f"E{k + 1}")
        # The color bar and its labels sit under the support columns, on the page.
        self.assertLess(bar.get_tightbbox().y1, grid.get_window_extent().y0)
        self.assertGreater(bar.get_tightbbox().y0, 0)

    def test_every_ecotype_label_has_a_line_of_its_own_beside_the_tips(self):
        sizes = [2] * 10 + [1] * 20  # 30 ecotypes on 40 tips: more labels than a 6 inch figure has lines for
        fig = tracks_figure(self, sizes)
        track = fig.axes[2]
        rows = [text.get_position()[1] for text in track.texts if re.fullmatch(r"E\d+", text.get_text())]
        self.assertEqual(len(rows), len(sizes))
        self.assertGreaterEqual(min(rows), 0)
        self.assertLessEqual(max(rows), sum(sizes) + 1)
        # In ecotype order down the page, each at least a text line (0.135 inch) below the one before.
        inches = [track.transData.transform((0, row))[1] / fig.dpi for row in rows]
        for upper, lower in zip(inches, inches[1:]):
            self.assertGreaterEqual(round(upper - lower, 6), 0.135)

    def test_a_figure_with_room_for_its_labels_keeps_its_height(self):
        fig = tracks_figure(self, [30, 25, 20, 20, 18, 15, 12, 10, 9, 8, 8, 7, 4, 3])  # 189 tips
        self.assertAlmostEqual(fig.get_figheight(), 1.8 + 0.55 + 0.035 * 189)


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
