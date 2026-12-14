"""Run from the repo root: python -m unittest steps.test_visualize_ecotypes"""
import codecs
import contextlib
import io
import random
import re
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.image import imread
from matplotlib.text import Text

from steps import visualize_ecotypes
from steps.parsing import FULL_CORE_XML
from steps.rarefaction_counts import (ALL_GENES, COUNTS_TABLE, STORE, level_order, modal_count, other_method_rows,
                                      rows_from_result_files, write_counts_table)
from steps.test_rarefaction_counts import row, write_manifest
from steps.visualize_ecotypes import (COUNTS_FIGURE, COUNTS_FIGURE_MAX_WIDTH, LEAST_BAR_GAP, LEAST_BAR_HEIGHT,
                                      _bar_width, _bars_to_name, _support_header, _support_ticks,
                                      load_rarefaction_counts, load_rarefaction_support, plot_folder,
                                      plot_rarefaction_counts)

# The resolution step 10 saves its figures at, in dots per inch.
SAVED_DPI = 150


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


def write_support(folder, sizes, columns=("support_g1", "support_g20")):
    """ecotype_support.csv for ecotypes of these sizes, with these support columns. Neighbouring ecotypes get
    opposite support, as step 9 would write it, and each column the opposite of the column before it."""
    (folder / "ecotype_support.csv").write_text("ecotype,size," + ",".join(columns) + ",members\n" + "".join(
        f"{n},{size}," + ",".join(f"{(n + k) % 2:.4f}" for k in range(len(columns))) + ",\n"
        for n, size in enumerate(sizes, start=1)))


def write_sampling(folder, replicates=(), pool=None):
    """What the support figures' header is made from, beside the support table: the rows of
    rarefaction_by_gene_count.csv, as (gene number, replicates), and in the list of gene subsets how many
    genes they were drawn from (pool)."""
    if replicates:
        (folder / "rarefaction_by_gene_count.csv").write_text(
            "gene_count,replicates\n" + "".join(f"{genes},{runs}\n" for genes, runs in replicates))
    if pool:
        write_manifest(folder / "rarefaction_genes.csv", {1: [10], 20: [200]}, (500, 5000), sampled_from=pool)


def support_figure(test, sizes, which="tracks", columns=("support_g1", "support_g20"), replicates=(), pool=None,
                   outgroup_label=None):
    """The figure plot_folder saves as *_tracks.png (or as *_summary.png) for a full-core result with ecotypes
    of these sizes, whose support table has these columns. replicates, pool: see write_sampling."""
    tmp = tempfile.TemporaryDirectory()
    test.addCleanup(tmp.cleanup)
    folder = Path(tmp.name)
    write_xml(folder / FULL_CORE_XML, sizes)
    write_support(folder, sizes, columns)
    write_sampling(folder, replicates, pool)
    with mock.patch.object(Figure, "savefig", autospec=True, side_effect=Figure.savefig) as savefig:
        test.assertEqual(plot_folder(str(folder), str(folder / "ecotype_plots"), trees=False, pies=False,
                                     summary=which == "summary", tracks=which == "tracks",
                                     outgroup_label=outgroup_label), 1)
    return savefig.call_args.args[0]


def support_header(fig):
    """(the support columns the header of a support figure stands over, the header's text as it is drawn):
    the tracks figure writes it as the title of its support columns, the summary as their label."""
    said = "recovered this exact ecotype"
    (grid,) = [ax for ax in fig.axes if said in ax.get_title() + ax.get_xlabel()]
    return grid, grid.title if said in grid.get_title() else grid.xaxis.label


def tracks_figure(test, sizes):
    """The figure plot_folder saves as *_tracks.png for a full-core result with ecotypes of these sizes."""
    return support_figure(test, sizes)


def replicates(level, counts, method="ecosim", **more):
    """Rows of the replicate store for one gene number ("all": the whole core genome): a replicate for each
    entry of counts, None for one that gave no result. For a method other than "ecosim" (MED, fastbaps) they
    are the rows the pipeline stores for a method that counts clusters on the same gene subsets."""
    rows = [row(level, trial, count, **{"fit": "each", **more}) for trial, count in enumerate(counts, start=1)]
    if method == "ecosim":
        return rows
    plan = [{key: r[key] for key in ("file", "level", "gene_count", "trial", "alignment_bp")} for r in rows]
    return other_method_rows(method, zip(plan, counts))


def write_table(folder, rows):
    """rarefaction_counts.csv in a folder, as step 9 writes it from the rows of the replicate store."""
    return write_counts_table(Path(folder) / COUNTS_TABLE, rows)


def saved_figures(draw):
    """(what draw() returns, {file name: figure} of every figure it saved). The files are written as well.
    plot_folder saves the rarefaction figures before those of the results, so a figure is taken by its name."""
    with mock.patch.object(Figure, "savefig", autospec=True, side_effect=Figure.savefig) as savefig:
        returned = draw()
    return returned, {Path(call.args[1]).name: call.args[0] for call in savefig.call_args_list}


def saved_counts_figure(test, rows, method="ecosim", title=None):
    """(the figure plot_rarefaction_counts saves for one method of a counts table with these rows, the file it
    was saved as, which is there until the test ends)."""
    tmp = tempfile.TemporaryDirectory()
    test.addCleanup(tmp.cleanup)
    folder = Path(tmp.name)
    write_table(folder, rows)
    counts = next(m for m in load_rarefaction_counts(str(folder)) if m["method"] == method)
    png = folder / "ecotype_plots" / "figure.png"  # a folder that is not there yet, as step 10's is not
    written, figures = saved_figures(lambda: plot_rarefaction_counts(counts, str(png), title=title))
    test.assertTrue(written)
    test.assertTrue(png.exists())
    return figures[png.name], png


def counts_figure(test, rows, method="ecosim", title=None):
    """The figure plot_rarefaction_counts saves for one method of a counts table with these rows."""
    return saved_counts_figure(test, rows, method, title)[0]


def plotted_counts_figure(test, rows, method="ecosim"):
    """(the rarefaction figure of one method as plot_folder, which is step 10, draws it for a counts table
    with these rows, under the title it gives it; the picture it saved, as saved_picture reads one)."""
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        write_table(folder, rows)
        plots = folder / "ecotype_plots"
        _, figures = saved_figures(lambda: plot_folder(str(folder), str(plots)))
        png = plots / (COUNTS_FIGURE + ("" if method == "ecosim" else f"_{method}") + ".png")
        picture = saved_picture(png)
    fig = figures[png.name]
    test.assertTrue([text for text in fig.texts if text.get_text().startswith("Rarefaction of the number of ")])
    test.assertEqual(picture.shape[1], round(fig.get_figwidth() * SAVED_DPI))
    return fig, picture


def saved_picture(png):
    """A saved figure as the brightness of each of its pixels, from 0 (black) to 1 (white), in rows from the
    top of the page down."""
    return imread(str(png))[:, :, :3].mean(axis=2)


def pixel_of(picture, fig, ax, place, runs):
    """(column, row) of the pixel of a saved picture at which a panel draws a point of its two axes: the
    column the point is in, and the first row under it. The figure gives the point in the pixels of its own
    resolution, counted from the bottom of the page; the picture has SAVED_DPI of them to the inch, and is
    cut to whole pixels at its top."""
    across, up = ax.transData.transform((place, runs))
    scale = SAVED_DPI / fig.dpi
    return int(across * scale), picture.shape[0] - round(up * scale)


def dark_at_the_floor(picture, fig, ax, place):
    """How many pixels of the saved picture are dark in a line up the page through a bar's place in a panel,
    from 4 pixels under the panel's floor to 8 over it. Where no bar stands, those are the pixels of the axis
    line alone. The line runs a quarter of a bar's width from the bar's left side, clear of the tick mark and
    the grid line at its middle."""
    column, row = pixel_of(picture, fig, ax, place - 0.45 + 0.9 / 4, 0)
    return int((picture[row - 8:row + 4, column] < 0.5).sum())


def lightest_between(picture, fig, ax, place, runs):
    """The brightness of the lightest pixel of the saved picture between the middle of the bar at a place and
    the middle of the next bar, at the height of this number of runs."""
    left, row = pixel_of(picture, fig, ax, place, runs)
    right, _ = pixel_of(picture, fig, ax, place + 1, runs)
    return float(picture[row, left:right + 1].max())


def a_point(ax):
    """What one point (1/72 inch) of the page is on the two axes of a panel: (places across, runs up)."""
    left, right = ax.get_xlim()
    floor, ceiling = ax.get_ylim()
    box = ax.get_position()  # the share of the page the panel takes
    width, height = ax.figure.get_size_inches()
    return (right - left) / (box.width * width * 72), (ceiling - floor) / (box.height * height * 72)


def panels(fig):
    """The panels of a rarefaction figure from the top of the page down."""
    return sorted(fig.axes, key=lambda ax: -ax.get_position().y0)


def bars(ax):
    """{place on the x axis: height} of the bars in one panel."""
    return {round(float(bar.get_x() + bar.get_width() / 2)): float(bar.get_height()) for bar in ax.containers[0]}


def named_places(fig):
    """{place on the x axis: the number written under it}. Only the bottom panel names the places."""
    bottom = panels(fig)[-1]
    return {int(place): int(name.get_text()) for place, name in zip(bottom.get_xticks(), bottom.get_xticklabels())}


def drawn(fig):
    """What a rarefaction figure says: for each panel from the top, the text of its strip and
    {number of ecotypes: height of its bar}. For a figure that names every place on its x axis."""
    names = named_places(fig)
    return [(ax.texts[0].get_text(), {names[place]: height for place, height in bars(ax).items()})
            for ax in panels(fig)]


def height_label_of(fig):
    """The label of the height axis, which the panels share."""
    (label,) = [text for text in fig.findobj(Text) if text.get_text().startswith("Number of replicate runs")]
    return label


def height_label(fig):
    """What that label says, as one line: beside few panels it is broken in two to fit."""
    return " ".join(height_label_of(fig).get_text().split())


def strip_of(ax):
    """The band over a panel that holds its gene number."""
    (strip,) = [patch for patch in ax.patches if patch not in ax.containers[0]]
    return strip


def tick_labels(axis):
    """The labels that are drawn along an axis: those of the ticks within its limits."""
    low, high = sorted(axis.get_view_interval())
    return [tick.label1 for tick in axis.get_major_ticks() if low <= tick.get_loc() <= high]


def within(box, frame):
    """Whether a box (of a text, a strip) lies wholly inside another."""
    return frame.x0 <= box.x0 and box.x1 <= frame.x1 and frame.y0 <= box.y0 and box.y1 <= frame.y1


def bar_names(fig):
    """The numbers written under the bars, from the left, as the texts they are drawn as. The figure is drawn
    once more for them, at its own resolution: a text is measured as it was last drawn, and savefig drew it
    at another."""
    FigureCanvasAgg(fig).draw()
    return tick_labels(panels(fig)[-1].xaxis)


def bars_apart(fig):
    """How far the middles of two neighbouring bars are apart, in the pixels a drawn name is measured in."""
    bottom = panels(fig)[-1]
    return float(bottom.transData.transform((1, 0))[0] - bottom.transData.transform((0, 0))[0])


def run_together(names):
    """The pairs of neighbouring names (their texts) of which the left one reaches the right one."""
    boxes = [(name.get_text(), name.get_window_extent()) for name in names]
    return [(text, following) for (text, box), (following, next_box) in zip(boxes, boxes[1:]) if box.x1 >= next_box.x0]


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


class SupportColumnsTest(unittest.TestCase):
    """load_rarefaction_support, and what the two support figures write over their columns: a column for each
    gene number and, where the whole core genome was run more than once, a last one for its other runs."""

    SIZES = [3, 2, 2]
    WITH_ALL = ("support_g1", "support_g20", "support_all")

    def folder(self, columns, replicates=(), pool=None):
        """An EcoSim output folder with step 9's support table of these columns. replicates: the rows of
        rarefaction_by_gene_count.csv, as (gene number, replicates); pool: how many genes the list of gene
        subsets says they were drawn from."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        folder = Path(tmp.name)
        write_support(folder, self.SIZES, columns)
        write_sampling(folder, replicates, pool)
        return str(folder)

    def test_the_whole_core_genomes_column_is_read_as_the_last_one(self):
        # The table by gene number lists the whole core genome under the number of its genes (500), last.
        support = load_rarefaction_support(self.folder(self.WITH_ALL, [(1, 5), (20, 5), (500, 5)], pool=9))
        self.assertEqual(support["gene_counts"], [1, 20, "all"])
        self.assertEqual(support["support"], {1: {1: 1.0, 20: 0.0, "all": 1.0}, 2: {1: 0.0, 20: 1.0, "all": 0.0},
                                              3: {1: 1.0, 20: 0.0, "all": 1.0}})
        self.assertEqual(support["replicates"], {1: 5, 20: 5, 500: 5})
        self.assertEqual(support["pool"], 9)

    def test_the_column_is_named_all_and_the_header_says_what_it_is(self):
        support = load_rarefaction_support(self.folder(self.WITH_ALL, [(1, 5), (20, 5), (500, 5)], pool=9))
        self.assertEqual(_support_ticks(support), ["1", "20", "all"])
        # How many genes the samples were drawn from stands on a line of its own.
        self.assertEqual(_support_header(support),
                         "% of 5 random gene samples that\nrecovered this exact ecotype\n"
                         "(columns: genes per sample,\ndrawn from 9 core genes;\n"
                         "all = the other runs of the whole core genome)")
        # Without the list of gene subsets the header names no number of genes they were drawn from.
        support = load_rarefaction_support(self.folder(self.WITH_ALL, [(1, 5), (20, 5), (500, 5)]))
        self.assertEqual(_support_header(support),
                         "% of 5 random gene samples that\nrecovered this exact ecotype\n"
                         "(columns: genes per sample;\nall = the other runs of the whole core genome)")

    def test_the_runs_of_the_whole_core_genome_are_not_counted_as_gene_samples(self):
        # Three runs of the whole core genome beside five samples of each gene number: the header still says
        # how many samples a gene number has, and no column gets its own number written under it.
        support = load_rarefaction_support(self.folder(self.WITH_ALL, [(1, 5), (20, 5), (500, 3)]))
        self.assertTrue(_support_header(support).startswith("% of 5 random gene samples that\n"))
        self.assertEqual(_support_ticks(support), ["1", "20", "all"])
        # Nor where the whole core genome has as many genes as a gene number that was drawn: its row is the
        # table's last, and the 20 genes that were drawn keep the number of their own samples.
        support = load_rarefaction_support(self.folder(self.WITH_ALL, [(1, 5), (20, 5), (20, 3)]))
        self.assertEqual(support["replicates"], {1: 5, 20: 5})
        self.assertTrue(_support_header(support).startswith("% of 5 random gene samples that\n"))

    def test_gene_numbers_that_differ_in_their_samples_have_them_written_under_and_all_has_none(self):
        # As with --each-gene, where one gene has a sample for every gene.
        support = load_rarefaction_support(self.folder(self.WITH_ALL, [(1, 9), (20, 5), (500, 5)]))
        self.assertEqual(_support_ticks(support), ["1\nn=9", "20\nn=5", "all"])
        self.assertEqual(_support_header(support),
                         "% of gene samples that\nrecovered this exact ecotype\n"
                         "(columns: genes per sample;\nall = the other runs of the whole core genome)")

    def test_a_table_without_the_whole_core_genomes_column_is_read_as_it_was(self):
        # A run with a tree per replicate, a single run of the whole core genome, and every table written
        # before the column was: gene numbers only, and no word of the whole core genome over them.
        for replicates, ticks, header in (
                ([(1, 5), (20, 5)], ["1", "20"], "% of 5 random gene samples that\nrecovered this exact ecotype\n"
                                                 "(columns: genes per sample,\ndrawn from 9 core genes)"),
                # The whole core genome's one run, the species' result, has its row all the same.
                ([(1, 5), (20, 5), (500, 1)], ["1", "20"],
                 "% of 5 random gene samples that\nrecovered this exact ecotype\n"
                 "(columns: genes per sample,\ndrawn from 9 core genes)"),
                ([(1, 9), (20, 5)], ["1\nn=9", "20\nn=5"], "% of gene samples that\nrecovered this exact ecotype\n"
                                                           "(columns: genes per sample,\ndrawn from 9 core genes)")):
            with self.subTest(replicates=replicates):
                support = load_rarefaction_support(self.folder(("support_g1", "support_g20"), replicates, pool=9))
                self.assertEqual(support["gene_counts"], [1, 20])
                self.assertEqual(support["support"], {1: {1: 1.0, 20: 0.0}, 2: {1: 0.0, 20: 1.0},
                                                      3: {1: 1.0, 20: 0.0}})
                self.assertEqual(_support_ticks(support), ticks)
                self.assertEqual(_support_header(support), header)

    def test_both_figures_draw_the_whole_core_genomes_column_last_under_all(self):
        said = "all = the other runs of the whole core genome)"
        tracks = support_figure(self, self.SIZES, "tracks", self.WITH_ALL)
        strip, grid = tracks.axes[1], tracks.axes[4]
        self.assertEqual([name.get_text() for name in grid.get_xticklabels()], ["1", "20", "all"])
        self.assertTrue(grid.get_title().endswith(";\n" + said), grid.get_title())
        self.assertEqual(len(grid.patches), 3 * len(strip.patches))  # a cell for each column beside each ecotype
        summary = support_figure(self, self.SIZES, "summary", self.WITH_ALL)
        (grid,) = [ax for ax in summary.axes if ax.get_xlabel()]
        self.assertEqual([name.get_text() for name in grid.get_xticklabels()], ["1", "20", "all"])
        self.assertTrue(grid.get_xlabel().endswith(";\n" + said), grid.get_xlabel())
        self.assertEqual(len(grid.patches), 3 * len(self.SIZES))
        # In the summary a cell says its share: the first ecotype's are 100%, 0% and, under all, 100%.
        self.assertEqual([text.get_text() for text in grid.texts[:3]], ["100%", "0%", "100%"])

    def test_a_share_on_a_half_percent_is_written_as_the_page_writes_it(self):
        # The page rounds halves up (Math.round); the summary's cells say the same for the same table.
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        folder = Path(tmp.name)
        write_xml(folder / FULL_CORE_XML, [3, 2])
        (folder / "ecotype_support.csv").write_text("ecotype,size,support_g1,support_g20,members\n"
                                                    "1,3,0.1250,0.6250,\n2,2,0.0050,0.9950,\n")
        with mock.patch.object(Figure, "savefig", autospec=True, side_effect=Figure.savefig) as savefig:
            plot_folder(str(folder), str(folder / "ecotype_plots"), trees=False, pies=False, summary=True, tracks=False)
        (grid,) = [ax for ax in savefig.call_args.args[0].axes if ax.get_xlabel()]
        self.assertEqual([text.get_text() for text in grid.texts], ["13%", "63%", "1%", "100%"])

    def test_figures_of_a_table_without_the_column_have_the_gene_numbers_alone(self):
        for which in ("tracks", "summary"):
            with self.subTest(which):
                fig = support_figure(self, self.SIZES, which)
                (grid,) = [ax for ax in fig.axes if "recovered this exact ecotype" in ax.get_title() + ax.get_xlabel()]
                self.assertEqual([name.get_text() for name in grid.get_xticklabels()], ["1", "20"])
                self.assertEqual(grid.get_title() + grid.get_xlabel(),
                                 "% of gene samples that\nrecovered this exact ecotype\n(columns: genes per sample)")

    def test_the_header_lies_inside_the_saved_figure(self):
        # The header stands over the support columns, which are at the right edge of the page. In one line
        # with "(columns: genes per sample", the number of genes the samples were drawn from made that line
        # wider than the room over the columns of the tracks figure, and its end was cut off at the edge.
        # (The figure is saved as the whole page, so what lies inside the page is in the picture.)
        for pool in (880, 12345):
            for columns in (self.WITH_ALL, self.WITH_ALL[:-1]):
                for which in ("tracks", "summary"):
                    with self.subTest(drawn_from=pool, columns=columns, figure=which):
                        fig = support_figure(self, [6] * 10, which, columns, [(1, 100), (20, 100), (pool, 100)], pool)
                        FigureCanvasAgg(fig).draw()  # at the figure's own resolution, as the texts are measured
                        _, header = support_header(fig)
                        box = header.get_window_extent()
                        self.assertTrue(within(box, fig.bbox),
                                        f"the header reaches from {box.x0:.0f} to {box.x1:.0f} across and from "
                                        f"{box.y0:.0f} to {box.y1:.0f} up a page of {fig.bbox.width:.0f} by "
                                        f"{fig.bbox.height:.0f} pixels")
                        # In the tracks figure the track to the left has a title of its own.
                        for ax in fig.axes:
                            if ax.get_title().startswith("Clones collapsed"):
                                self.assertGreater(box.x0, ax.title.get_window_extent().x1)
                        # The number of genes has a line of its own, in both figures.
                        lines = header.get_text().split("\n")
                        self.assertEqual(lines[2:4], ["(columns: genes per sample,",
                                                      f"drawn from {pool:,} core genes" + (";" if lines[4:] else ")")])

    def test_the_header_stays_under_the_lines_of_the_figures_title(self):
        # The line under the title names the outgroup, and with a long name it reaches as far to the right as
        # the header: the header must not rise to its height. It is at its tallest with every line it can
        # have and the numbers of samples under the gene numbers (which differ in them here, as they do when
        # a replicate gave no result).
        outgroup = "Bacillus subtilis subsp. subtilis str. 168 (GCF_000009045.1)"
        for which in ("tracks", "summary"):
            with self.subTest(figure=which):
                fig = support_figure(self, [6] * 10, which, self.WITH_ALL, [(1, 100), (20, 98), (880, 100)], 880,
                                     outgroup_label=outgroup)
                FigureCanvasAgg(fig).draw()
                grid, header = support_header(fig)
                self.assertEqual(len(header.get_text().split("\n")), 5)
                self.assertEqual([name.get_text() for name in grid.get_xticklabels()], ["1\nn=100", "20\nn=98", "all"])
                title, under_it = fig.texts
                self.assertIn(outgroup, under_it.get_text())
                self.assertLess(header.get_window_extent().y1, under_it.get_window_extent().y0)
                self.assertTrue(within(header.get_window_extent(), fig.bbox))


class RarefactionCountsTest(unittest.TestCase):
    """load_rarefaction_counts: step 9's table of the replicates, as the figure and the interactive page take it."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)

    def load(self, rows):
        write_table(self.folder, rows)
        return load_rarefaction_counts(str(self.folder))

    def test_each_gene_number_has_its_replicates_by_the_number_of_ecotypes_they_gave(self):
        methods = self.load(replicates("1", [9, 12, 9, 7]) + replicates(ALL_GENES, [5, 4, 5], gene_count=2345))
        self.assertEqual(methods, [{
            "method": "ecosim", "name": "Ecotype Simulation", "fit": "each", "chosen": False,
            "levels": [{"level": "1", "genes": 1, "label": "1 gene", "replicates": 4, "without_result": 0,
                        "counts": {7: 1, 9: 2, 12: 1}, "mode": 9},
                       {"level": "all", "genes": 2345, "label": "Whole core genome (2,345 genes)", "replicates": 3,
                        "without_result": 0, "counts": {4: 1, 5: 2}, "mode": 5}]}])
        # From the smallest number of ecotypes up, as the bars stand in the figure.
        self.assertEqual(list(methods[0]["levels"][0]["counts"]), [7, 9, 12])

    def test_gene_numbers_run_from_the_fewest_genes_to_the_whole_core_genome(self):
        # Whatever their order in the table, and by number: read as text, "1000" would come before "20" and "7".
        rows = [r for level in ("100", ALL_GENES, "7", "1000", "20", "1") for r in replicates(level, [3])]
        (ecosim,) = self.load(rows)
        self.assertEqual([level["level"] for level in ecosim["levels"]], ["1", "7", "20", "100", "1000", "all"])
        self.assertEqual([level["level"] for level in ecosim["levels"]], level_order(rows))  # as the pipeline has them
        self.assertEqual([level["label"] for level in ecosim["levels"]],
                         ["1 gene", "7 genes", "20 genes", "100 genes", "1,000 genes", "Whole core genome (500 genes)"])

    def test_ecotype_simulation_comes_first_and_the_other_methods_after_it(self):
        rows = (replicates("1", [30, 40], method="med") + replicates("1", [8], method="fastbaps")
                + replicates("1", [2], method="another") + replicates("1", [9, 9], fit="once"))
        methods = self.load(rows)
        # Before a method whose name the alphabet puts first, too. One this module has no name for goes by its own.
        self.assertEqual([(m["method"], m["name"]) for m in methods],
                         [("ecosim", "Ecotype Simulation"), ("another", "another"), ("fastbaps", "fastbaps"),
                          ("med", "Minimum Entropy Decomposition")])
        # How EcoSim's replicates were run is the table's fit column; a method that has no fit has none.
        self.assertEqual([m["fit"] for m in methods], ["once", "", "", ""])
        self.assertEqual([m["levels"][0]["counts"] for m in methods], [{9: 2}, {2: 1}, {8: 1}, {30: 1, 40: 1}])

    def test_a_replicate_without_a_result_is_counted_apart(self):
        (ecosim,) = self.load(replicates("1", [9, None, 9, 7, None]))
        (level,) = ecosim["levels"]
        self.assertEqual((level["replicates"], level["without_result"]), (3, 2))
        self.assertEqual((level["counts"], level["mode"]), ({7: 1, 9: 2}, 9))

    def test_a_gene_number_where_no_replicate_has_a_result_has_no_counts_and_no_mode(self):
        (ecosim,) = self.load(replicates("1", [9, 7]) + replicates("3", [None, None]) + replicates(ALL_GENES, [5]))
        self.assertEqual([level["label"] for level in ecosim["levels"]],
                         ["1 gene", "3 genes", "Whole core genome (500 genes)"])
        self.assertEqual(ecosim["levels"][1], {"level": "3", "genes": 3, "label": "3 genes", "replicates": 0,
                                               "without_result": 2, "counts": {}, "mode": None})

    def test_the_mode_is_the_number_the_species_result_is_chosen_by(self):
        # Of several numbers that are as frequent, step 8 takes the smallest and picks the species' result
        # among its replicates: the figure and the page must not name another.
        counts = [9, 6, 9, 6, 7]
        (level,) = self.load(replicates(ALL_GENES, counts))[0]["levels"]
        self.assertEqual(level["mode"], 6)
        self.assertEqual(level["mode"], modal_count(counts)[0])

    def test_a_folder_without_the_table_has_no_counts(self):
        self.assertEqual(load_rarefaction_counts(str(self.folder)), [])

    def test_a_table_with_only_its_header_has_no_counts(self):
        self.assertEqual(self.load([]), [])
        self.assertEqual(len((self.folder / COUNTS_TABLE).read_text().splitlines()), 1)  # it was there to be read

    def test_replicates_with_a_tree_of_their_own_are_counted_from_their_result_files(self):
        # --per-replicate-trees keeps every replicate as a result file, and has one run of the full core genome.
        results = self.folder / "results"
        results.mkdir()
        for name, sizes in (("sim_species_g1_t1", [1, 1, 1]), ("sim_species_g1_t2", [2, 1]),
                            ("sim_species_g1_t3", [2, 1]), ("sim_species_g20_t1", [3]), ("full_core_genome", [2, 1])):
            write_xml(results / f"{name}_results.xml", sizes)
        manifest = write_manifest(self.folder / "rarefaction_genes.csv", {1: [10, 12, 9], 20: [500]}, (9, 999))
        (ecosim,) = self.load(rows_from_result_files(results, manifest))
        self.assertEqual(ecosim["fit"], "own_tree")
        self.assertEqual([(level["label"], level["replicates"], level["counts"], level["mode"])
                          for level in ecosim["levels"]],
                         [("1 gene", 3, {2: 2, 3: 1}, 2), ("20 genes", 1, {1: 1}, 1),
                          ("Whole core genome (9 genes)", 1, {2: 1}, 2)])
        # Without the manifest the table has no number of genes for the full core genome.
        whole = self.load(rows_from_result_files(results))[0]["levels"][-1]
        self.assertEqual((whole["level"], whole["genes"], whole["label"], whole["counts"]),
                         ("all", None, "Whole core genome", {2: 1}))

    def test_chosen_says_whether_the_table_marks_a_replicate_of_that_method_as_the_chosen_one(self):
        # Step 8 on the one tree marks every replicate of Ecotype Simulation: the one whose demarcation is the
        # species' with True, the others with False. A method that only counts clusters has no such mark.
        ecosim = replicates("1", [9, 9]) + replicates(ALL_GENES, [5, 4, 5])
        med = replicates("1", [30, 40], method="med") + replicates(ALL_GENES, [12], method="med")
        marked = [dict(r, chosen=(r["level"], r["trial"]) == (ALL_GENES, 3)) for r in ecosim]
        self.assertEqual([(m["method"], m["chosen"]) for m in self.load(marked + med)],
                         [("ecosim", True), ("med", False)])
        # Replicates that are all marked False are none of them the chosen one, as in a table without the marks.
        unmarked = [dict(r, chosen=False) for r in ecosim]
        self.assertEqual([m["chosen"] for m in self.load(unmarked + med)], [False, False])
        self.assertEqual([m["chosen"] for m in self.load(ecosim + med)], [False, False])

    def test_a_table_saved_with_a_byte_order_mark_is_read(self):
        # A program that saves the table again as "UTF-8 with BOM" puts the mark before the header line, where
        # it would be taken for the first letter of the first column's name.
        rows = ([dict(r, chosen=r["trial"] == 2) for r in replicates(ALL_GENES, [5, 4, 5])]
                + replicates("1", [9, 12, 9]) + replicates("1", [30, 40], method="med"))
        as_written = self.load(rows)
        self.assertEqual([(m["method"], m["chosen"], len(m["levels"])) for m in as_written],
                         [("ecosim", True, 2), ("med", False, 1)])
        table = self.folder / COUNTS_TABLE
        table.write_bytes(codecs.BOM_UTF8 + table.read_bytes())
        self.assertEqual(load_rarefaction_counts(str(self.folder)), as_written)

    def refused(self, table_bytes):
        """What load_rarefaction_counts says of a folder whose counts table is these bytes: the message of
        the ValueError it raises, or None when it reads the table."""
        (self.folder / COUNTS_TABLE).write_bytes(table_bytes)
        try:
            load_rarefaction_counts(str(self.folder))
        except ValueError as problem:
            return str(problem)
        return None

    def test_a_file_that_is_not_the_table_step_9_writes_is_refused_by_its_name(self):
        self.load(replicates("1", [9, 12, 9]) + replicates(ALL_GENES, [5, 4, 5]))
        header, *lines = (self.folder / COUNTS_TABLE).read_bytes().splitlines(keepends=True)
        self.assertIn(b",10,9,", lines[0])  # the first replicate: an alignment of 10 bp that gave 9 ecotypes
        for what, table in (
                # As rarefaction_by_gene_count.csv is, saved under this table's name.
                ("a table with other columns", b"gene_count,replicates,modal_ecotypes,modal_replicates\r\n1,3,9,2\r\n"),
                ("the table without its header line", b"".join(lines)),
                ("a number of ecotypes in words", header + lines[0].replace(b",10,9,", b",10,nine,")),
                ("a file that is not text", bytes(range(256))),
                ("a file of one endless line", b"x" * 140_000)):
            with self.subTest(what):
                said = self.refused(table)
                self.assertIsNotNone(said, "it was read as the table")
                self.assertIn(COUNTS_TABLE, said)

    def test_a_table_cut_off_before_a_number_of_ecotypes_is_refused_by_its_name(self):
        # As a copy leaves it that was stopped: the last line ends where the copying did, and without the
        # columns after that place.
        self.load(replicates("1", [9, 12, 9]) + replicates(ALL_GENES, [5, 4, 14]))
        *before, last = (self.folder / COUNTS_TABLE).read_bytes().splitlines(keepends=True)
        up_to_the_number = b"ecosim,all,500,3,full_core_genome_t3,5000"
        self.assertTrue(last.startswith(up_to_the_number + b",14,"))
        for end in range(1, len(up_to_the_number) + 1):
            with self.subTest(last_line=last[:end]):
                said = self.refused(b"".join(before) + last[:end])
                self.assertIsNotNone(said, "it was read as the table")
                self.assertIn(COUNTS_TABLE, said)

    def test_a_table_cut_off_at_a_number_of_ecotypes_is_refused_as_well(self):
        # The line then has a column for the number all the same. Cut off right before the number, the column
        # is empty, which is how the table writes a replicate without a result; cut off inside the number, it
        # holds another number. Neither is what the replicate gave, and both lines are shorter than the header.
        gave = [5, 4, 14]
        self.load(replicates("1", [9, 12, 9]) + replicates(ALL_GENES, gave))
        *before, last = (self.folder / COUNTS_TABLE).read_bytes().splitlines(keepends=True)
        for cut_off in (b"ecosim,all,500,3,full_core_genome_t3,5000,", b"ecosim,all,500,3,full_core_genome_t3,5000,1"):
            with self.subTest(last_line=cut_off):
                self.assertTrue(last.startswith(cut_off))
                (self.folder / COUNTS_TABLE).write_bytes(b"".join(before) + cut_off)
                try:
                    whole = load_rarefaction_counts(str(self.folder))[0]["levels"][-1]
                except ValueError as problem:
                    self.assertIn(COUNTS_TABLE, str(problem))
                else:
                    self.fail(f"The whole core genome's replicates gave {gave}, and the table was read as "
                              f"{whole['counts']} with {whole['without_result']} replicate(s) without a result")

    def test_a_table_saved_again_from_a_spreadsheet_program_still_marks_its_chosen_replicate(self):
        # Excel, Numbers and Google Sheets take True and False for truth values and write them back in capital
        # letters, as R's write.csv does; Excel's "CSV UTF-8" also puts a byte-order mark first.
        as_written = self.load([dict(r, chosen=r["trial"] == 2) for r in replicates(ALL_GENES, [5, 4, 5])])
        self.assertTrue(as_written[0]["chosen"])
        table = self.folder / COUNTS_TABLE
        table.write_bytes(codecs.BOM_UTF8 + table.read_bytes().replace(b"True", b"TRUE").replace(b"False", b"FALSE"))
        self.assertEqual(load_rarefaction_counts(str(self.folder)), as_written)

    def test_a_row_a_spreadsheet_program_left_empty_is_no_replicate(self):
        as_written = self.load([dict(r, chosen=r["trial"] == 2) for r in replicates(ALL_GENES, [5, 4, 5])])
        table = self.folder / COUNTS_TABLE
        lines = table.read_bytes().split(b"\r\n")
        empty = b"," * lines[0].count(b",")
        for name, text in (("at the end", b"\r\n".join(lines[:-1] + [empty, b""])),
                           ("at the end, without a line break", b"\r\n".join(lines[:-1] + [empty])),
                           ("between two rows", b"\r\n".join(lines[:2] + [empty] + lines[2:])),
                           ("with blanks and a cell more", b"\r\n".join(lines[:2] + [b" " + empty + b", "] + lines[2:]))):
            with self.subTest(name):
                table.write_bytes(text)
                self.assertEqual(load_rarefaction_counts(str(self.folder)), as_written)

    def test_the_mark_of_the_chosen_replicate_is_read_whatever_its_case_and_the_blanks_around_it(self):
        self.load([dict(r, chosen=r["trial"] == 2) for r in replicates(ALL_GENES, [5, 4, 5])])
        table = self.folder / COUNTS_TABLE
        as_written = table.read_bytes()
        self.assertEqual(as_written.count(b",True\r\n"), 1)  # the mark is the last cell of its line
        for mark, chosen in ((b"TRUE", True), (b"true", True), (b" True", True), (b"True ", True), (b"\tTRUE ", True),
                             # Only the word says so: no other word, and no line without one.
                             (b"FALSE", False), (b"", False), (b"untrue", False), (b"1", False)):
            with self.subTest(mark=mark):
                table.write_bytes(as_written.replace(b",True\r\n", b"," + mark + b"\r\n"))
                self.assertEqual([m["chosen"] for m in load_rarefaction_counts(str(self.folder))], [chosen])

    def test_a_table_saved_without_the_empty_cells_at_the_end_of_its_lines_is_read_as_it_was_written(self):
        # A spreadsheet program can leave out the empty cells at the end of a line when it saves the table
        # again (Excel does so in the lines after the sixteenth). The lines of a method that only counts
        # clusters end in empty cells: they have no fit and no mark, and those without a result no number.
        rows = ([dict(r, chosen=r["trial"] == 2) for r in replicates(ALL_GENES, [5, 4, 5])]
                + replicates("1", [9, None, 9]) + replicates("1", [30, None, 30], method="med")
                + replicates(ALL_GENES, [12], method="med"))
        as_written = self.load(rows)
        self.assertEqual([(m["method"], [(level["counts"], level["without_result"]) for level in m["levels"]])
                          for m in as_written],
                         [("ecosim", [({9: 2}, 1), ({4: 1, 5: 2}, 0)]), ("med", [({30: 2}, 1), ({12: 1}, 0)])])
        table = self.folder / COUNTS_TABLE
        header, *lines = table.read_bytes().splitlines(keepends=True)
        shorter = [line.rstrip(b"\r\n").rstrip(b",") + b"\r\n" for line in lines]
        self.assertLess(sum(map(len, shorter)), sum(map(len, lines)))  # cells were left out
        self.assertTrue(any(line.endswith(b",10\r\n") for line in shorter))  # all after a line's alignment length
        table.write_bytes(header + b"".join(shorter))
        self.assertEqual(load_rarefaction_counts(str(self.folder)), as_written)

    def test_a_table_cut_off_in_its_last_line_is_said_to_be_cut_off(self):
        self.load(replicates("1", [9, 12, 9]) + replicates(ALL_GENES, [5, 4, 14]))
        whole = (self.folder / COUNTS_TABLE).read_bytes()
        said = self.refused(whole[:whole.rindex(b"full_core_genome_t3") + len(b"full_core")])
        self.assertIn("its last line is cut off", said)
        # A last line that only lacks its line break is a whole line, and the table is read.
        self.assertIsNone(self.refused(whole.rstrip(b"\r\n")))

    def test_a_table_cut_off_inside_the_mark_of_its_last_line_is_refused_as_well(self):
        # The mark of the chosen replicate is the last cell of a line, so a line that ends inside the mark
        # has every column. What is left of a True is no mark: read as the table, the species' demarcation
        # would count as a replicate like any other, and the page would not say that one was chosen.
        whole_core = [dict(r, chosen=r["trial"] == 3) for r in replicates(ALL_GENES, [5, 4, 14])]
        as_written = self.load(replicates("1", [9, 12, 9]) + whole_core)
        self.assertTrue(as_written[0]["chosen"])
        whole = (self.folder / COUNTS_TABLE).read_bytes()
        self.assertTrue(whole.endswith(b",each,True\r\n"))  # the chosen replicate is the table's last line
        before_the_mark = whole[:-len(b"True\r\n")]
        for left in (b"T", b"Tr", b"Tru", b"TRU", b" tr", b"F", b"Fal", b"Fals"):
            with self.subTest(what_is_left_of_the_mark=left):
                said = self.refused(before_the_mark + left)
                self.assertIsNotNone(said, "it was read as the table")
                self.assertIn(COUNTS_TABLE, said)
                self.assertIn("its last line is cut off", said)
        # A whole mark is read, however a program wrote it and without a line break after it.
        for mark, chosen in ((b"True", True), (b"TRUE", True), (b" true ", True), (b"False", False),
                             (b"FALSE", False)):
            with self.subTest(mark=mark):
                self.assertIsNone(self.refused(before_the_mark + mark))
                self.assertEqual(load_rarefaction_counts(str(self.folder))[0]["chosen"], chosen)
        # A line that ends right before its mark cannot be told from one that has none, and is read; and a
        # line break after it says that the line is whole, whatever stands in its last cell.
        for end in (b"", b"Tr\r\n"):
            with self.subTest(end=end):
                self.assertIsNone(self.refused(before_the_mark + end))
                self.assertEqual(load_rarefaction_counts(str(self.folder))[0]["levels"], as_written[0]["levels"])

    def test_a_table_that_is_refused_says_what_step_9_can_write_it_again_from(self):
        # Step 9 makes the table from the replicates step 8 stored or, of a run with a tree per replicate, from
        # the replicates' result files. In a folder that holds neither any more, a start at step 9 cannot
        # write it: the message must not promise more than that.
        said = self.refused(b"gene_count,replicates,modal_ecotypes,modal_replicates\r\n1,3,9,2\r\n")
        self.assertEqual(said, f"{COUNTS_TABLE} is not the table step 9 writes (KeyError: 'method'); a start at "
                               f"step 9 writes it again from the replicates step 8 stored ({STORE}) or from the "
                               "replicates' result files, and where those are gone step 8 has to be run again")
        self.assertEqual(visualize_ecotypes.REPLICATES_STORE, STORE)  # the file it names is the one step 8 writes


class BarsToNameTest(unittest.TestCase):
    """_bars_to_name: which places on the x axis get their number written, where only every few have room."""

    def test_every_place_is_named_where_each_has_room(self):
        self.assertEqual(_bars_to_name(5, 1), [0, 1, 2, 3, 4])
        self.assertEqual(_bars_to_name(1, 1), [0])
        # Whatever is to be named first: nothing is left out for it.
        self.assertEqual(_bars_to_name(5, 1, first=[3, 1]), [0, 1, 2, 3, 4])

    def test_every_few_places_are_named_from_the_first_place_on(self):
        self.assertEqual(_bars_to_name(10, 3), [0, 3, 6, 9])
        self.assertEqual(_bars_to_name(10, 5), [0, 5])
        self.assertEqual(_bars_to_name(9, 4), [0, 4, 8])
        self.assertEqual(_bars_to_name(3, 7), [0])  # fewer places than there are from one name to the next

    def test_a_place_to_name_first_is_named_and_the_places_too_near_it_are_left_out(self):
        # Of every third place from the first on, 3 and 6 are nearer to 4 than three places.
        self.assertEqual(_bars_to_name(10, 3, first=[4]), [0, 4, 9])
        self.assertEqual(_bars_to_name(10, 3, first=[9]), [0, 3, 6, 9])  # one that would be named anyway
        self.assertEqual(_bars_to_name(10, 3, first=[1]), [1, 6, 9])  # the first place gives way like any other

    def test_of_two_places_to_name_first_the_earlier_one_is_named_where_both_have_no_room(self):
        self.assertEqual(_bars_to_name(10, 3, first=[4, 5]), [0, 4, 9])
        self.assertEqual(_bars_to_name(10, 3, first=[5, 4]), [0, 5, 9])
        self.assertEqual(_bars_to_name(10, 3, first=[4, 6, 2]), [0, 4, 9])  # 6 gives way to 4, and so does 2
        # Both are named where they are far enough apart, in whichever order they are given.
        self.assertEqual(_bars_to_name(10, 3, first=[4, 7]), [0, 4, 7])
        self.assertEqual(_bars_to_name(10, 3, first=[7, 4]), [0, 4, 7])
        # Two panels with the same most frequent number give its place twice.
        self.assertEqual(_bars_to_name(10, 3, first=[4, 4]), [0, 4, 9])

    def test_no_two_names_are_nearer_than_asked_and_no_place_is_left_out_that_had_room(self):
        pick = random.Random(1)
        for count in range(1, 41):
            for every in range(1, 9):
                for first in ([], *([pick.randrange(count) for _ in range(several)] for several in (1, 2, 3, 7))):
                    with self.subTest(count=count, every=every, first=first):
                        named = _bars_to_name(count, every, first)
                        self.assertEqual(named, sorted(set(named)))  # from the left, each once
                        self.assertTrue(all(0 <= place < count for place in named))
                        self.assertTrue(all(b - a >= every for a, b in zip(named, named[1:])))
                        if first:
                            self.assertIn(first[0], named)
                        # Every place the names are counted off to has its name, or stands too near to one.
                        for place in range(0, count, every):
                            self.assertTrue(any(abs(place - taken) < every for taken in named), place)
                        if every == 1:
                            self.assertEqual(named, list(range(count)))


class BarWidthTest(unittest.TestCase):
    """_bar_width: how much of its place on the x axis a bar takes, where a point of the page (1/72 inch) is
    this much of a place."""

    def test_a_bar_is_nine_tenths_of_its_place_where_that_leaves_white_enough_to_the_next(self):
        self.assertEqual(LEAST_BAR_GAP, 0.75)
        self.assertEqual(_bar_width(1 / 30), 0.9)  # a place of 30 points: 3 points of white
        self.assertEqual(_bar_width(1 / 8), 0.9)  # of 8 points: 0.8 point
        self.assertAlmostEqual(_bar_width(1 / 7.5), 0.9)  # and of 7.5 points: the least there may be

    def test_it_is_narrower_where_a_tenth_of_the_place_is_less_than_the_least_white(self):
        for place in (7, 5, 3, 2, 1.6):  # in points
            with self.subTest(points_a_place=place):
                width = _bar_width(1 / place)
                self.assertLess(width, 0.9)
                self.assertAlmostEqual((1 - width) * place, LEAST_BAR_GAP)  # the white between two bars
                self.assertGreater(width * place, LEAST_BAR_GAP)  # and the bar is the wider of the two

    def test_it_is_never_narrower_than_the_least_white_itself(self):
        # A place of less than 1.5 points has no room for a bar and the white beside it. The white gives way
        # and not the bar: a bar thinner than a pixel of the saved picture may not be drawn at all.
        self.assertAlmostEqual(_bar_width(1 / 1.5), 0.5)
        for place in (1.4, 1.0, 0.75, 0.5):
            with self.subTest(points_a_place=place):
                self.assertAlmostEqual(_bar_width(1 / place) * place, LEAST_BAR_GAP)
        # In a place that is itself narrower than the least white, the bar reaches into the places beside it.
        self.assertGreater(_bar_width(1 / 0.5), 1)


class RarefactionFigureTest(unittest.TestCase):
    """plot_rarefaction_counts: a panel for each gene number, in it a black bar for each number of ecotypes."""

    ROWS = replicates("1", [9, 7, 9, 12]) + replicates("20", [5, 5, 7, 5]) + replicates(ALL_GENES, [5, 4, 4, 5])
    # The longest title plot_folder writes.
    LONG_TITLE = "Rarefaction of the number of clusters: Minimum Entropy Decomposition"

    def test_each_gene_number_is_a_panel_of_black_bars_as_tall_as_the_replicates_that_gave_each_number(self):
        fig = counts_figure(self, self.ROWS)
        # From the top of the page down: the fewest genes first, the whole core genome last.
        self.assertEqual(drawn(fig), [("1 gene", {7: 1, 9: 2, 12: 1}), ("20 genes", {5: 3, 7: 1}),
                                      ("Whole core genome (500 genes)", {4: 2, 5: 2})])
        for ax in fig.axes:
            self.assertEqual({bar.get_facecolor() for bar in ax.containers[0]}, {(0.0, 0.0, 0.0, 1.0)})
            # And nothing but the bar: no edge is drawn around it, which would make it wider and taller.
            self.assertEqual({bar.get_linewidth() for bar in ax.containers[0]}, {0})

    def test_every_panel_has_the_same_numbers_of_ecotypes_and_the_same_height_scale(self):
        fig = counts_figure(self, self.ROWS)
        top, middle, bottom = panels(fig)
        # Categories, not a number line: each number that occurred at any gene number, side by side.
        self.assertEqual(named_places(fig), {0: 4, 1: 5, 2: 7, 3: 9, 4: 12})
        for ax in (top, middle):
            self.assertEqual(ax.get_xlim(), bottom.get_xlim())
            self.assertEqual(ax.get_ylim(), bottom.get_ylim())
            self.assertEqual(ax.get_xticklabels(), [])  # the numbers are written once, under the bottom panel
        self.assertEqual([ax.get_xlabel() for ax in (top, middle, bottom)], ["", "", "Number of ecotypes"])
        # Every bar is inside its panel: those at either end, and the tallest of all (the middle panel's, of 3
        # replicates), which sets the height of every panel.
        left, right = bottom.get_xlim()
        floor, ceiling = bottom.get_ylim()
        self.assertEqual(floor, 0)
        for ax in (top, middle, bottom):
            for bar in ax.containers[0]:
                self.assertLessEqual(left, bar.get_x())
                self.assertLessEqual(bar.get_x() + bar.get_width(), right)
                self.assertLessEqual(bar.get_height(), ceiling)

    def test_the_height_label_says_out_of_how_many_runs_when_every_gene_number_has_as_many(self):
        self.assertEqual(height_label(counts_figure(self, self.ROWS)), "Number of replicate runs (out of 4)")
        # A replicate that gave no result is one of the runs all the same.
        rows = replicates("1", [9, None, 9, None]) + replicates("20", [5] * 4) + replicates(ALL_GENES, [5] * 4)
        fig = counts_figure(self, rows)
        self.assertEqual(height_label(fig), "Number of replicate runs (out of 4)")
        self.assertEqual(drawn(fig)[0], ("1 gene", {9: 2}))

    def test_the_height_label_names_no_number_when_the_gene_numbers_differ_in_their_runs(self):
        # As for MED, which has one answer for the whole core genome, and for a run with a tree per replicate.
        rows = replicates("1", [30, 40, 30], method="med") + replicates(ALL_GENES, [12], method="med")
        self.assertEqual(height_label(counts_figure(self, rows, method="med")), "Number of replicate runs")

    def test_ecotype_simulation_counts_ecotypes_and_another_method_clusters(self):
        rows = self.ROWS + replicates("1", [30, 40], method="med") + replicates("1", [8, 8], method="fastbaps")
        self.assertEqual(panels(counts_figure(self, rows))[-1].get_xlabel(), "Number of ecotypes")
        for method, counts in (("med", {30: 1, 40: 1}), ("fastbaps", {8: 2})):
            fig = counts_figure(self, rows, method=method)
            self.assertEqual(panels(fig)[-1].get_xlabel(), "Number of clusters")
            self.assertEqual(drawn(fig), [("1 gene", counts)])  # and each method's figure has its own replicates

    def test_a_gene_number_where_no_replicate_gave_a_result_has_no_panel(self):
        rows = replicates("1", [9, 7]) + replicates("3", [None, None]) + replicates(ALL_GENES, [5, 5])
        self.assertEqual(drawn(counts_figure(self, rows)),
                         [("1 gene", {7: 1, 9: 1}), ("Whole core genome (500 genes)", {5: 2})])

    def test_a_method_without_any_result_gets_no_figure(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        folder = Path(tmp.name)
        write_table(folder, replicates("1", [None, None]) + replicates(ALL_GENES, [None]))
        (ecosim,) = load_rarefaction_counts(str(folder))
        written, figures = saved_figures(lambda: plot_rarefaction_counts(ecosim, str(folder / "figure.png")))
        self.assertFalse(written)
        self.assertEqual((figures, list(folder.glob("*.png"))), ({}, []))

    def test_one_gene_number_with_one_number_of_ecotypes_is_one_panel_with_one_bar(self):
        fig = counts_figure(self, replicates(ALL_GENES, [4, 4, 4]))
        self.assertEqual(drawn(fig), [("Whole core genome (500 genes)", {4: 3})])
        (panel,) = fig.axes
        (bar,) = panel.containers[0]
        self.assertTrue(panel.get_xlim()[0] <= bar.get_x() and bar.get_x() + bar.get_width() <= panel.get_xlim()[1])
        self.assertEqual(height_label(fig), "Number of replicate runs (out of 3)")

    def test_a_run_with_a_tree_per_replicate_has_one_bar_for_its_one_full_core_result(self):
        # The full core genome is then one run of its own, and without the manifest its gene number is not known.
        rows = replicates("1", [3, 2, 3], fit="own_tree") + replicates(ALL_GENES, [2], fit="own_tree", gene_count=None)
        fig = counts_figure(self, rows)
        self.assertEqual(drawn(fig), [("1 gene", {2: 1, 3: 2}), ("Whole core genome: 2 (one run)", {2: 1})])
        self.assertEqual(height_label(fig), "Number of replicate runs")

    def test_a_name_under_a_bar_is_the_number_of_that_bar_however_many_numbers_there_are(self):
        for distinct in (24, 25, 48, 49, 120):
            with self.subTest(numbers_of_ecotypes=distinct):
                # 1001 ecotypes once, 1002 twice and so on: a bar's height tells which number it stands for.
                counts = [1000 + k for k in range(1, distinct + 1) for _ in range(k)]
                fig = counts_figure(self, replicates(ALL_GENES, counts))
                names, heights = named_places(fig), bars(fig.axes[0])
                self.assertEqual(sorted(heights), list(range(distinct)))
                self.assertIn(0, names)
                for place, number in names.items():
                    self.assertEqual(heights[place], number - 1000)
                # And no name runs into the next one.
                FigureCanvasAgg(fig).draw()
                written = [name.get_window_extent() for name in tick_labels(fig.axes[0].xaxis)]
                for name, following in zip(written, written[1:]):
                    self.assertLess(name.x1, following.x0)

    def test_every_number_of_ecotypes_is_named_where_the_names_have_room(self):
        # The numbers are categories, each number that occurred beside the next: nothing tells the number of a
        # bar that stands between two named ones. The figure is made wider for every number more, but only up
        # to COUNTS_FIGURE_MAX_WIDTH (42 numbers); from there on the bars stand closer for every number more,
        # and names that have no room level are turned on their side. So every bar has its name for as long
        # as a name on its side is narrower than the bars are apart: with the 120 numbers here it still is.
        for distinct in (24, 25, 49, 60, 120):
            with self.subTest(numbers_of_ecotypes=distinct):
                fig = counts_figure(self, replicates(ALL_GENES, range(1001, 1001 + distinct)))
                names, apart = bar_names(fig), bars_apart(fig)
                # The least room a name can do with is its narrower side, whichever way it is written.
                narrow = max(min(box.width, box.height) for box in (name.get_window_extent() for name in names))
                self.assertLess(narrow, apart, "the names have no room here: no case for this test")
                self.assertEqual(len(names), distinct,
                                 f"{len(names)} of {distinct} numbers are named, though the bars are {apart:.0f} px "
                                 f"apart and a name can do with {narrow:.0f} px")

    def test_title_strips_and_labels_have_room_on_the_page(self):
        for gene_numbers in (["all"], ["1", "all"], ["1", "3", "all"], ["1", "3", "7", "20", "100", "500", "all"]):
            with self.subTest(panels=len(gene_numbers)):
                rows = [r for k, level in enumerate(gene_numbers[:-1]) for r in replicates(level, [3 + k] * 100)]
                fig = counts_figure(self, rows + replicates(ALL_GENES, [9] * 100, gene_count=2345),
                                    title=self.LONG_TITLE)
                # Drawn once more, at the figure's own resolution: a text is measured as it was last drawn,
                # and savefig drew it at another.
                FigureCanvasAgg(fig).draw()
                page, grid = fig.bbox, panels(fig)
                (title,) = [text.get_window_extent() for text in fig.texts if text.get_text() == self.LONG_TITLE]
                label = height_label_of(fig).get_window_extent()
                strips = [strip_of(ax).get_window_extent() for ax in grid]
                self.assertTrue(within(title, page))
                self.assertTrue(within(label, page))
                self.assertGreaterEqual(title.y0, strips[0].y1)  # the title is clear of the top panel's strip
                self.assertGreaterEqual(title.y0, label.y1)  # and of the height label, which runs up the page
                for ax, strip in zip(grid, strips):
                    self.assertTrue(within(ax.texts[0].get_window_extent(), strip))
                    # The height label is clear of the numbers on the height axis.
                    self.assertLess(label.x1, min(name.get_window_extent().x0 for name in tick_labels(ax.yaxis)))
                for above, strip in zip(grid, strips[1:]):
                    self.assertLessEqual(strip.y1, above.get_tightbbox().y0)  # no strip reaches the panel over it
                names = [name.get_window_extent() for name in tick_labels(grid[-1].xaxis)]
                below = grid[-1].xaxis.label.get_window_extent()
                self.assertLessEqual(below.y1, min(name.y0 for name in names))
                self.assertGreaterEqual(below.y0, page.y0)

    def test_the_height_axis_counts_whole_replicate_runs(self):
        # A bar is as tall as a number of runs, so a tick at 0.5 names nothing. The tallest bar is short in a
        # trial run with one or two replicates.
        for gene_numbers, tallest in ((["all"], 1), (["all"], 2), (["all"], 3), (["1", "20", "all"], 1),
                                      (["1", "20", "all"], 2), (["1", "20", "all"], 5), (["1", "20", "all"], 100)):
            with self.subTest(panels=len(gene_numbers), tallest_bar=tallest):
                fig = counts_figure(self, [r for level in gene_numbers for r in replicates(level, [4] * tallest)])
                for ax in fig.axes:
                    floor, ceiling = ax.get_ylim()
                    ticks = [float(tick) for tick in ax.get_yticks() if floor <= tick <= ceiling]
                    self.assertEqual([tick for tick in ticks if not tick.is_integer()], [])

    def test_the_panels_run_from_the_fewest_genes_down_to_the_whole_core_genome(self):
        # Whatever the order of the table's rows, and by number: as text, 1000 would come before 20 and 7.
        # Each gene number gave another number of ecotypes here, so its panel is known by its bar.
        gave = {"100": 3, ALL_GENES: 4, "7": 5, "1000": 6, "20": 7, "1": 8}
        fig = counts_figure(self, [r for level, count in gave.items() for r in replicates(level, [count])])
        # A single run at each: its strip names the number it gave as well.
        self.assertEqual(drawn(fig), [("1 gene: 8 (one run)", {8: 1}), ("7 genes: 5 (one run)", {5: 1}),
                                      ("20 genes: 7 (one run)", {7: 1}), ("100 genes: 3 (one run)", {3: 1}),
                                      ("1,000 genes: 6 (one run)", {6: 1}),
                                      ("Whole core genome (500 genes): 4 (one run)", {4: 1})])

    def test_a_gene_number_with_a_single_run_has_its_number_in_its_strip(self):
        # MED and fastbaps have no random element, so the whole core genome is one run for them: one bar of
        # one run, on a height scale that the panels of the gene numbers fill with a hundred. The scale stays
        # the one of every panel, and the strip says what the bar is too short to show.
        rows = (replicates("1", [30] * 60 + [40] * 40, method="med")
                + replicates(ALL_GENES, [16], method="med", gene_count=880))
        fig = counts_figure(self, rows, method="med")
        self.assertEqual(drawn(fig), [("1 gene", {30: 60, 40: 40}),
                                      ("Whole core genome (880 genes): 16 (one run)", {16: 1})])
        top, bottom = panels(fig)
        self.assertEqual(top.get_ylim(), bottom.get_ylim())
        # Any gene number of which exactly one run gave a result, and none of which two did.
        rows = replicates("3", [None, 7, None]) + replicates("20", [5, 5]) + replicates("100", [5, 6])
        self.assertEqual(drawn(counts_figure(self, rows)),
                         [("3 genes: 7 (one run)", {7: 1}), ("20 genes", {5: 2}), ("100 genes", {5: 1, 6: 1})])

    def test_the_strip_has_room_for_the_number_of_a_single_run(self):
        # In the narrowest figure there is (6 inches, here for two numbers of clusters), and with long numbers.
        rows = (replicates("1", [1234] * 100, method="med")
                + replicates(ALL_GENES, [1235], method="med", gene_count=12345))
        fig = counts_figure(self, rows, method="med", title=self.LONG_TITLE)
        self.assertEqual(fig.get_figwidth(), 6.0)
        FigureCanvasAgg(fig).draw()
        bottom = panels(fig)[-1]
        self.assertEqual(bottom.texts[0].get_text(), "Whole core genome (12,345 genes): 1235 (one run)")
        self.assertTrue(within(bottom.texts[0].get_window_extent(), strip_of(bottom).get_window_extent()))

    def test_a_bar_of_one_run_shows_in_the_saved_figure_however_many_runs_the_tallest_bar_has(self):
        # At each gene number all runs but one gave 16 ecotypes, and one gave a number that no run of another
        # gene number gave, so its bar stands where the other panels have none. On a height scale of 100 runs
        # one run is about a pixel of the picture step 10 saves, and on one of 500 runs a quarter of a pixel:
        # no more than the axis line it stands on. The bar must still be there to see, in every panel, with
        # two to nine of them: more is dark at its place than the axis line alone.
        gene_numbers = ["1", "3", "7", "20", "100", "500", "1000", "2000"]
        for tallest in (100, 150, 200, 500):
            for count in range(2, 10):
                levels = gene_numbers[:count - 1] + [ALL_GENES]
                fig, picture = plotted_counts_figure(self, [r for k, level in enumerate(levels)
                                                            for r in replicates(level, [16] * tallest + [20 + k])])
                self.assertEqual(len(panels(fig)), count)
                for k, ax in enumerate(panels(fig)):
                    with self.subTest(runs_on_the_tallest_bar=tallest, panels=count, panel=levels[k]):
                        of_one_run = k + 1  # 16 stands at the first place, 20 at the next and so on
                        heights = bars(ax)
                        self.assertEqual((sorted(heights), heights[0]), ([0, of_one_run], tallest))
                        without_a_bar = 2 if of_one_run == 1 else 1
                        self.assertGreater(dark_at_the_floor(picture, fig, ax, of_one_run),
                                           dark_at_the_floor(picture, fig, ax, without_a_bar),
                                           "nothing of the bar of one run is to be seen over the axis line")

    def test_a_bar_is_as_tall_as_its_runs_and_never_lower_than_a_point(self):
        # Seven gene numbers, at each of which 500 runs gave 16 ecotypes. With one gene, other numbers were
        # given by 1, 2, 5, 9, 10, 20 and 100 runs. A point of the page (1/72 inch, two pixels of the saved
        # picture) is between 9 and 10 runs here: the bars of fewer runs are drawn a point tall, so that they
        # show, and every taller bar has exactly its number of runs as its height.
        others = [1, 2, 5, 9, 10, 20, 100]
        levels = ["1", "3", "7", "20", "100", "500", ALL_GENES]
        rows = [r for level in levels for r in replicates(level, [16] * 500)]
        rows += replicates("1", [20 + k for k, runs in enumerate(others) for _ in range(runs)])
        fig, picture = plotted_counts_figure(self, rows)
        top = panels(fig)[0]
        point = LEAST_BAR_HEIGHT * a_point(top)[1]
        self.assertEqual(LEAST_BAR_HEIGHT, 1)
        self.assertTrue(9 < point < 10, point)
        heights = bars(top)
        self.assertEqual(heights[0], 500)
        for place, runs in enumerate(others, start=1):
            with self.subTest(runs=runs):
                if runs > point:
                    self.assertEqual(heights[place], runs)
                else:
                    self.assertAlmostEqual(heights[place], point)
                # In the picture the bar is black from the floor up, for two pixels at the least and as far as
                # its runs reach, and no further.
                column, floor = pixel_of(picture, fig, top, place, 0)
                _, top_of_bar = pixel_of(picture, fig, top, place, max(runs, point))
                self.assertGreaterEqual(floor - top_of_bar, 2)
                self.assertTrue((picture[top_of_bar:floor, column] < 0.1).all(), picture[top_of_bar:floor, column])
                self.assertGreater(picture[top_of_bar - 2, column], 0.5)
        # A panel is as high as its tallest bar and a little more, whatever the least height of a bar: the
        # scale is the one of every panel.
        self.assertEqual({ax.get_ylim() for ax in panels(fig)}, {(0.0, 500 * 1.08)})

    def test_neighbouring_bars_stand_apart_in_the_saved_figure_however_many_numbers_there_are(self):
        # A bar is 0.9 of its place wide. From 42 numbers on the figure grows no wider and the places get
        # narrower: with 150 numbers the tenth of a place between two bars is still more than LEAST_BAR_GAP
        # (0.75 point, a pixel and a half of the saved picture), and with 300 it would be less. The bars are
        # then made narrower, so that as much is left between them. Something light stands between any two
        # neighbours in the picture: without it they run together into one black band.
        self.assertEqual(LEAST_BAR_GAP, 0.75)
        for distinct, narrower in ((40, False), (150, False), (300, True)):
            with self.subTest(numbers_of_ecotypes=distinct):
                # Every number was given by three runs, so every place has a bar and all are as tall.
                counts = [1000 + place for place in range(distinct) for _ in range(3)]
                fig, picture = plotted_counts_figure(self, replicates(ALL_GENES, counts))
                (panel,) = panels(fig)
                self.assertEqual(sorted(bars(panel)), list(range(distinct)))
                (width,) = {round(float(bar.get_width()), 9) for bar in panel.containers[0]}
                gap = (1 - width) / a_point(panel)[0]  # the white between two bars, in points
                if narrower:
                    self.assertLess(width, 0.9)
                    self.assertAlmostEqual(gap, LEAST_BAR_GAP)
                else:
                    self.assertEqual(width, 0.9)
                    self.assertGreaterEqual(gap, LEAST_BAR_GAP)
                closed = [place for place in range(distinct - 1)
                          if lightest_between(picture, fig, panel, place, 1.5) < 0.5]
                self.assertEqual(closed, [], "nothing light is left between the bars at these places and the next")

    def test_the_numbers_on_the_height_axis_stand_clear_of_one_another_beside_seven_panels(self):
        # Seven panels share the page's height, and each has little room for the numbers of its height axis.
        levels = ["1", "3", "7", "20", "100", "500", ALL_GENES]
        fig = counts_figure(self, [r for level in levels for r in replicates(level, [16] * 99 + [17])],
                            title=self.LONG_TITLE)
        FigureCanvasAgg(fig).draw()  # at the figure's own resolution, as the texts are measured
        for level, ax in zip(levels, panels(fig)):
            with self.subTest(panel=level):
                names = sorted((name.get_window_extent() for name in tick_labels(ax.yaxis)), key=lambda box: box.y0)
                self.assertGreater(len(names), 1)  # the axis still says how tall the bars are
                for lower, upper in zip(names, names[1:]):
                    self.assertLess(lower.y1, upper.y0)

    def test_the_figure_is_wider_for_every_number_of_ecotypes_more_up_to_twenty_inches(self):
        # 0.42 inch for each number that occurred and 2.4 inches around them, in no less than 6 inches. A method
        # whose replicates nearly all give another number would get a figure that no screen or page holds, so
        # from 42 numbers on the figure stays as wide, however many there are.
        self.assertEqual(COUNTS_FIGURE_MAX_WIDTH, 20)
        for distinct, inches in ((1, 6.0), (8, 6.0), (9, 6.18), (41, 19.62), (42, 20.0), (150, 20.0)):
            with self.subTest(numbers_of_ecotypes=distinct):
                fig = counts_figure(self, replicates(ALL_GENES, range(1, distinct + 1)))
                self.assertAlmostEqual(fig.get_figwidth(), inches)
        # The numbers of every panel stand on the one axis: 1 to 10 with one gene and 6 to 15 with all are 15.
        fig = counts_figure(self, replicates("1", range(1, 11)) + replicates(ALL_GENES, range(6, 16)))
        self.assertAlmostEqual(fig.get_figwidth(), 0.42 * 15 + 2.4)

    def test_names_that_have_room_stand_level_under_every_bar(self):
        distinct = 30
        fig = counts_figure(self, replicates(ALL_GENES, range(1001, 1001 + distinct)))
        names = bar_names(fig)
        self.assertEqual(len(names), distinct)
        self.assertEqual({name.get_rotation() for name in names}, {0.0})
        self.assertEqual(run_together(names), [])

    def test_names_with_no_room_level_are_turned_on_their_side_under_every_bar(self):
        distinct = 100
        fig = counts_figure(self, replicates(ALL_GENES, range(1001, 1001 + distinct)))
        names, apart = bar_names(fig), bars_apart(fig)
        self.assertEqual(fig.get_figwidth(), COUNTS_FIGURE_MAX_WIDTH)  # no wider figure gives them more room
        self.assertEqual({name.get_rotation() for name in names}, {90.0})
        # A name is longer than the bars are apart: level, each would have run into the next.
        self.assertGreater(min(name.get_window_extent().height for name in names), apart)
        self.assertEqual(len(names), distinct)  # on their side they all have room
        self.assertEqual(run_together(names), [])
        # On their side they reach further down: what the axis counts is still written under them, on the page.
        below = panels(fig)[-1].xaxis.label.get_window_extent()
        self.assertLessEqual(below.y1, min(name.get_window_extent().y0 for name in names))
        self.assertTrue(within(below, fig.bbox))

    def test_where_names_on_their_side_have_no_room_either_only_every_few_bars_are_named(self):
        for distinct in (200, 400):
            with self.subTest(numbers_of_ecotypes=distinct):
                # Five replicates gave the first number, four the next and so on to one, and again from five:
                # a bar's height tells which number it stands for, and the first number is the most frequent.
                counts = [1001 + place for place in range(distinct) for _ in range(5 - place % 5)]
                fig = counts_figure(self, replicates(ALL_GENES, counts))
                names, apart = bar_names(fig), bars_apart(fig)
                self.assertEqual(fig.get_figwidth(), COUNTS_FIGURE_MAX_WIDTH)
                self.assertEqual({name.get_rotation() for name in names}, {90.0})
                widest = max(name.get_window_extent().width for name in names)
                self.assertGreaterEqual(widest, apart)  # under every bar they would run into one another
                written, heights = named_places(fig), bars(fig.axes[0])
                self.assertEqual(sorted(heights), list(range(distinct)))
                places = sorted(written)
                step = places[1] - places[0]
                self.assertGreater(step, 1)
                self.assertEqual(places, list(range(0, distinct, step)))  # every second, third ... from the first
                # As many as have room: one bar nearer to each other, the names would run into one another.
                self.assertGreaterEqual(widest, (step - 1) * apart)
                self.assertLess(widest, step * apart)
                self.assertEqual(run_together(names), [])
                # And each is the number of the bar it stands under.
                for place, number in written.items():
                    self.assertEqual(number, 1001 + place)
                    self.assertEqual(heights[place], 5 - (number - 1001) % 5)

    def test_the_most_frequent_number_of_each_panel_is_named_where_not_every_bar_is(self):
        # With one gene, place 61 on the axis is the most frequent number; with all genes, place 181. Neither
        # is a place that counting off every second to every sixth bar comes to.
        distinct, with_one_gene, with_all = 200, 61, 181
        every_number = [1001 + place for place in range(distinct)]
        fig = counts_figure(self, replicates("1", every_number + [1001 + with_one_gene] * 2)
                            + replicates(ALL_GENES, [1001 + with_all] * 2))
        names, written = bar_names(fig), named_places(fig)
        self.assertLess(len(written), distinct)  # not every bar has room for its name
        for ax, place in zip(panels(fig), (with_one_gene, with_all)):
            heights = bars(ax)
            self.assertEqual(max(heights, key=heights.get), place)  # the panel's tallest bar
            self.assertEqual(written.get(place), 1001 + place)  # has its number under it
        # They are named before the others: the bars too near them go without a name, and no names collide.
        self.assertEqual(run_together(names), [])
        places = sorted(written)
        step = min(b - a for a, b in zip(places, places[1:]))
        self.assertEqual(places, _bars_to_name(distinct, step, [with_all, with_one_gene]))

    def test_the_whole_core_genomes_most_frequent_number_is_named_before_those_of_the_other_panels(self):
        # The most frequent numbers with 1 gene and with 20 genes stand right beside the whole core genome's,
        # where only one of the three has room for its name.
        distinct, with_all = 200, 121
        every_number = [1001 + place for place in range(distinct)]
        fig = counts_figure(self, replicates("1", every_number + [1001 + with_all + 1] * 2)
                            + replicates("20", [1001 + with_all - 1] * 2)
                            + replicates(ALL_GENES, [1001 + with_all] * 2))
        names, written = bar_names(fig), named_places(fig)
        self.assertLess(len(written), distinct)
        tallest = [max(bars(ax), key=bars(ax).get) for ax in panels(fig)]
        self.assertEqual(tallest, [with_all + 1, with_all - 1, with_all])
        self.assertEqual(written.get(with_all), 1001 + with_all)
        self.assertNotIn(with_all + 1, written)
        self.assertNotIn(with_all - 1, written)
        self.assertEqual(run_together(names), [])


class ResultTitlesTest(unittest.TestCase):
    """What the figures of a result call its number of ecotypes: a result of one ecotype has "1 ecotype"."""

    def figure(self, which, sizes):
        """One of the figures step 10 draws of a full-core result with ecotypes of these sizes: its tree
        ("trees"), its pie chart ("pies"), or one of the two with the rarefaction support ("summary", "tracks")."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        folder = Path(tmp.name)
        write_xml(folder / FULL_CORE_XML, sizes)
        write_support(folder, sizes)
        only = {kind: kind == which for kind in ("trees", "pies", "summary", "tracks")}
        plotted, figures = saved_figures(lambda: plot_folder(str(folder), str(folder / "ecotype_plots"), **only))
        self.assertEqual(plotted, 1)
        (fig,) = figures.values()
        return fig

    def test_the_tree_names_a_single_ecotype_in_the_singular(self):
        (tree,) = self.figure("trees", [3]).axes
        self.assertEqual(tree.get_title(), "full_core_genome_results.xml: 1 ecotype (npop=None), 4 leaves")
        (tree,) = self.figure("trees", [3, 2]).axes
        self.assertEqual(tree.get_title(), "full_core_genome_results.xml: 2 ecotypes (npop=None), 6 leaves")

    def test_the_pie_chart_names_a_single_ecotype_in_the_singular(self):
        (pie,) = self.figure("pies", [3]).axes
        self.assertEqual(pie.get_title(), "full_core_genome_results.xml: 1 ecotype, 3 genomes")
        (pie,) = self.figure("pies", [3, 2]).axes
        self.assertEqual(pie.get_title(), "full_core_genome_results.xml: 2 ecotypes, 5 genomes")

    def test_the_pie_chart_names_a_single_ecotype_of_one_member_in_the_singular(self):
        # The ecotypes of a single sequence share one slice, which the legend names by how many they are.
        def slices(sizes):
            (pie,) = self.figure("pies", sizes).axes
            return [entry.get_text() for entry in pie.get_legend().get_texts()]

        self.assertEqual(slices([3, 2, 1]), ["E1 (3)", "E2 (2)", "1 single-member ecotype (1)"])
        self.assertEqual(slices([3, 1, 1]), ["E1 (3)", "2 single-member ecotypes (2)"])

    def test_the_summary_figure_names_a_single_ecotype_in_the_singular(self):
        self.assertEqual(self.figure("summary", [3]).texts[0].get_text(), "1 ecotype, 3 genomes (full core genome)")
        self.assertEqual(self.figure("summary", [3, 2]).texts[0].get_text(),
                         "2 ecotypes, 5 genomes (full core genome)")

    def test_the_tracks_figure_names_a_single_ecotype_in_the_singular(self):
        self.assertEqual(self.figure("tracks", [3]).texts[0].get_text(), "1 ecotype, 3 genomes (full core genome)")
        self.assertEqual(self.figure("tracks", [3, 2]).texts[0].get_text(),
                         "2 ecotypes, 5 genomes (full core genome)")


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

    def results(self, rows, xml=(FULL_CORE_XML,)):
        """An EcoSim output folder with these result files and the counts table of these rows. Returns it and
        the folder step 10 plots into, which is not there yet. In a species folder named with brackets, as above."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        folder = Path(tmp.name) / "[Haemophilus]_ducreyi" / "ecosim_output_x"
        folder.mkdir(parents=True)
        for name in xml:
            write_xml(folder / name, [2, 2])
        write_table(folder, rows)
        return folder, folder / "ecotype_plots"

    def test_the_rarefaction_of_each_method_is_drawn_with_the_tree_plots(self):
        rows = (replicates("1", [9, 7, 9]) + replicates(ALL_GENES, [5, 5, 4])
                + replicates("1", [30, 40, 30], method="med") + replicates(ALL_GENES, [12], method="med"))
        folder, plots = self.results(rows)
        plotted, figures = saved_figures(
            lambda: plot_folder(str(folder), str(plots), pies=False, summary=False, tracks=False))
        self.assertEqual(plotted, 1)  # the results plotted, as before: a rarefaction figure is not one
        self.assertEqual(sorted(p.name for p in plots.glob("*.png")),
                         ["full_core_genome_results.png", "rarefaction_ecotype_counts.png",
                          "rarefaction_ecotype_counts_med.png"])
        ecosim, med = figures["rarefaction_ecotype_counts.png"], figures["rarefaction_ecotype_counts_med.png"]
        self.assertEqual(drawn(ecosim), [("1 gene", {7: 1, 9: 2}), ("Whole core genome (500 genes)", {4: 1, 5: 2})])
        self.assertEqual(drawn(med), [("1 gene", {30: 2, 40: 1}),
                                      ("Whole core genome (500 genes): 12 (one run)", {12: 1})])
        # Each is titled with what it counts and by which method.
        self.assertIn("Rarefaction of the number of ecotypes: Ecotype Simulation",
                      [text.get_text() for text in ecosim.texts])
        self.assertIn("Rarefaction of the number of clusters: Minimum Entropy Decomposition",
                      [text.get_text() for text in med.texts])

    def test_a_default_run_gets_the_rarefaction_figure_beside_those_of_its_result(self):
        folder, plots = self.results(replicates("1", [3, 2, 3]) + replicates(ALL_GENES, [2, 2, 2]))
        (folder / "ecotype_support.csv").write_text(
            "ecotype,size,support_g1,support_g500,members\n1,2,0.0000,1.0000,\n2,2,0.3333,1.0000,\n")
        self.assertEqual(plot_folder(str(folder), str(plots)), 1)
        self.assertEqual(sorted(p.name for p in plots.glob("*.png")),
                         ["full_core_genome_results.png", "full_core_genome_results_pie.png",
                          "full_core_genome_results_summary.png", "full_core_genome_results_tracks.png",
                          "rarefaction_ecotype_counts.png"])

    def test_the_rarefaction_figure_needs_only_the_counts_table(self):
        # After --discard ecosim_xml a folder holds no result to plot again, and the table is still there.
        folder, plots = self.results(replicates(ALL_GENES, [5, 5, 4]), xml=())
        self.assertEqual(plot_folder(str(folder), str(plots)), 0)
        self.assertEqual([p.name for p in plots.iterdir()], ["rarefaction_ecotype_counts.png"])

    def test_no_rarefaction_figure_is_drawn_when_the_tree_plots_are_not_made(self):
        folder, plots = self.results(replicates(ALL_GENES, [5, 5, 4]))
        self.assertEqual(plot_folder(str(folder), str(plots), trees=False, summary=False, tracks=False), 1)
        self.assertEqual([p.name for p in plots.iterdir()], ["full_core_genome_results_pie.png"])

    def test_a_counts_table_with_only_its_header_gives_no_rarefaction_figure(self):
        folder, plots = self.results([])
        self.assertEqual(plot_folder(str(folder), str(plots), pies=False, summary=False, tracks=False), 1)
        self.assertEqual([p.name for p in plots.glob("*.png")], ["full_core_genome_results.png"])

    def test_a_method_without_any_result_gets_no_figure_and_the_others_get_theirs(self):
        folder, plots = self.results(replicates(ALL_GENES, [5, 5, 4])
                                     + replicates("1", [None, None], method="fastbaps"))
        self.assertEqual(plot_folder(str(folder), str(plots), pies=False, summary=False, tracks=False), 1)
        self.assertEqual(sorted(p.name for p in plots.glob("*.png")),
                         ["full_core_genome_results.png", "rarefaction_ecotype_counts.png"])

    def test_a_rarefaction_figure_that_cannot_be_drawn_does_not_stop_the_other_plots(self):
        folder, plots = self.results(replicates(ALL_GENES, [5, 5, 4]) + replicates(ALL_GENES, [12], method="med"))
        draw = visualize_ecotypes.plot_rarefaction_counts

        def no_ecosim(method, out_png, title=None):
            if method["method"] == "ecosim":
                raise RuntimeError("no room on the page")
            return draw(method, out_png, title=title)

        said = io.StringIO()
        with mock.patch.object(visualize_ecotypes, "plot_rarefaction_counts", side_effect=no_ecosim), \
                contextlib.redirect_stdout(said):
            plotted = plot_folder(str(folder), str(plots), pies=False, summary=False, tracks=False)
        self.assertEqual(plotted, 1)
        self.assertEqual(sorted(p.name for p in plots.glob("*.png")),
                         ["full_core_genome_results.png", "rarefaction_ecotype_counts_med.png"])
        self.assertIn("rarefaction counts of ecosim: no room on the page", said.getvalue())

    def test_a_counts_table_that_cannot_be_read_is_reported_and_the_other_figures_are_drawn(self):
        def another_table(table):
            table.write_text("gene_count,replicates,modal_ecotypes,modal_replicates\n500,3,5,2\n")

        def cut_off(table):
            whole = table.read_bytes()
            table.write_bytes(whole[:whole.rindex(b"full_core_genome_t3") + len(b"full_core")])  # in its last line

        def a_folder(table):  # it cannot be opened at all
            table.unlink()
            table.mkdir()

        for spoil in (another_table, cut_off, a_folder):
            with self.subTest(spoil.__name__):
                folder, plots = self.results(replicates(ALL_GENES, [5, 5, 4]))
                spoil(folder / COUNTS_TABLE)
                said = io.StringIO()
                with contextlib.redirect_stdout(said):
                    plotted = plot_folder(str(folder), str(plots), summary=False, tracks=False)
                self.assertEqual(plotted, 1)
                self.assertEqual(sorted(p.name for p in plots.glob("*.png")),
                                 ["full_core_genome_results.png", "full_core_genome_results_pie.png"])
                (line,) = said.getvalue().splitlines()
                self.assertTrue(line.startswith("\N{CROSS MARK} Failed to plot the rarefaction counts: "), line)
                self.assertIn(COUNTS_TABLE, line)


def figure_text(fig):
    """Every text drawn on a figure, in one line."""
    return " ".join(text.get_text() for text in fig.findobj(lambda artist: hasattr(artist, "get_text"))).replace("\n", " ")


class NodeSupportOnTheTreeFigureTest(unittest.TestCase):
    def test_values_are_written_at_their_own_nodes(self):
        from Bio import Phylo
        from matplotlib.text import Annotation
        from steps.reroot_tree import map_branch_support
        from steps.visualize_ecotypes import _draw_node_support, plt

        tree = Phylo.read(io.StringIO("(outgroup:0.5,((a:0.1,b:0.2):0.1,(c:0.3,(d:0.1,e:0.2):0.1):0.1):0.1);"), "newick")
        support = Phylo.read(io.StringIO(
            "(c:0.3,(d:0.1,e:0.2)0.420:0.1,((a:0.1,b:0.2)0.950:0.1,outgroup:0.6)0.810:0.1);"), "newick")
        fig, ax = plt.subplots(figsize=(8, 4))
        self.addCleanup(plt.close, fig)
        Phylo.draw(tree, axes=ax, do_show=False)
        self.assertEqual(_draw_node_support(ax, tree, map_branch_support(tree, support)), 3)
        at = {a.get_text(): tuple(round(v, 6) for v in a.xy) for a in ax.get_children() if isinstance(a, Annotation)}
        # x is the node's distance from the root, y its row: tips are rows 1 to 6, a node is midway
        # between its first and last child.
        self.assertEqual(at, {"0.95": (0.2, 2.5), "0.42": (0.3, 5.5), "0.81": (0.2, 4.75)})


class ConfidenceCaptionTest(unittest.TestCase):
    def test_every_figure_carries_one_confidence_line_and_stores_it_in_the_png(self):
        from steps import confidence
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        folder = Path(tmp.name)
        write_xml(folder / FULL_CORE_XML, [3, 1])
        (folder / "ecotype_support.csv").write_text("ecotype,size,support_g1,members\n1,3,0.2500,\n2,1,0.5000,\n")
        with mock.patch.object(Figure, "savefig", autospec=True, side_effect=Figure.savefig) as savefig:
            self.assertEqual(plot_folder(str(folder), str(folder / "ecotype_plots")), 1)
        captions, assessed = confidence.figure_captions(folder)
        self.assertEqual(assessed, FULL_CORE_XML)
        self.assertEqual(len(savefig.call_args_list), 4)  # tree, pie, summary, tracks
        for call in savefig.call_args_list:
            text = figure_text(call.args[0])
            self.assertEqual(text.count("Confidence in the 2 ecotypes as drawn: low"), 1, call.args[1])
            self.assertIn("See CONFIDENCE.md.", text)
        for kind, name in (("tree", ""), ("pie", "_pie"), ("summary", "_summary"), ("tracks", "_tracks")):
            png = folder / "ecotype_plots" / f"full_core_genome_results{name}.png"
            self.assertEqual(confidence._png_caption(png), captions[kind])

    def test_a_single_sample_s_figure_says_confidence_is_not_assessed_for_it(self):
        from steps import confidence
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        folder = Path(tmp.name)
        write_xml(folder / FULL_CORE_XML, [3, 1])
        write_xml(folder / "sim_species_g1_t1_results.xml", [2, 2])
        with mock.patch.object(Figure, "savefig", autospec=True, side_effect=Figure.savefig) as savefig:
            self.assertEqual(plot_folder(str(folder), str(folder / "ecotype_plots"), gene_count=1, trees=False), 1)
        self.assertIn(confidence.REPLICATE_CAPTION, figure_text(savefig.call_args.args[0]))


if __name__ == "__main__":
    unittest.main()
