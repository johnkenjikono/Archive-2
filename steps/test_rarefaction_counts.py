"""Run from the repo root: python -m unittest steps.test_rarefaction_counts

FakeEcoSimSteps and fake_ecosim, below, stand in for EcoSim in the tests of the pipeline's step 8 as well."""
import contextlib
import csv
import errno
import gzip
import io
import random
import re
import shutil
import tempfile
import threading
import time
import unittest
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
from unittest import mock

from Bio import Phylo

from steps import rarefaction_counts
from steps.ecosim_steps import EcoSimStepsError, project_length
from steps.parsing import FULL_CORE_XML, parse_ecosim_xml
from steps.rarefaction import (NAMES_FASTA, NothingToDraw, check_genes_tile, create_rarefaction_fastas,
                               genome_names_from_replicates, load_gene_coordinates, plan_rarefaction,
                               rarefaction_genome_names)
from steps.rarefaction_counts import (ALL_GENES, COUNT_COLUMNS, COUNTS_TABLE, EXTRA_TRIES, FIT_MODES, MADE_FROM,
                                      OWN_TREE, STORE, choose_modal, describe_level, level_order,
                                      marks_a_chosen_replicate, modal_count, other_method_rows, read_store,
                                      replicate_plan, rows_from_result_files, run_ecosim_replicates, run_rarefaction,
                                      start_ecosim, whole_core_runs, write_counts_table, write_store,
                                      BOOTSTRAP_COLUMNS, bootstrap_level, ecotype_bootstrap, read_bootstrap_table,
                                      write_bootstrap_table)

# The pause before EcoSim is tried again on a replicate is there for Ctrl-C (see RETRY_PAUSE). No test waits
# for it, here or in a module that takes the stand-in for EcoSim from this one; the tests of an interrupted
# run set their own, and one of them runs with the pause as the module has it.
SHIPPED_PAUSE = rarefaction_counts.RETRY_PAUSE
rarefaction_counts.RETRY_PAUSE = 0

TREE = "(outgroup:1,(a:0.1,(b:0.1,(c:0.1,d:0.1):0.1):0.1):0.1);"
NAMES = ["outgroup", "a", "b", "c", "d"]
FIT = '    <result npop="{npop}" omega="0.5" sigma="0.25" likelihood="{likelihood}"/>\n'


def two_ecotypes(length, names):
    """The default answer of FakeEcoSimSteps: the first genome alone, the others together."""
    return [names[:1], names[1:]]


def by_length(length, names):
    """An answer that depends on the alignment length, as EcoSim's does: every genome its own ecotype on a
    short alignment, two ecotypes on a long one."""
    return [[name] for name in names] if length < 100 else two_ecotypes(length, names)


class FakeEcoSimSteps:
    """Stands in for steps.ecosim_steps.EcoSimSteps, which needs Java and EcoSim's helper programs.

    ecotypes(length, names) gives the ecotypes of a run on an alignment of that length, as lists of genome
    names, or None for a run that fails. likelihood is the fit's (0 for a hill climb that found no fit).
    Every run is noted in .runs as (step, project file name, alignment length), and what prepare was given
    in .prepared. Hand it to the code under test with
        mock.patch.object(rarefaction_counts, "EcoSimSteps", return_value=FakeEcoSimSteps())"""

    def __init__(self, ecotypes=two_ecotypes, likelihood="0.0150"):
        self.ecotypes, self.likelihood = ecotypes, likelihood
        self.runs, self.prepared = [], []

    def prepare(self, fasta, tree, output, threads=1, timeout=None):
        names = [line[1:].split()[0] for line in Path(fasta).read_text().splitlines() if line.startswith(">")]
        self.prepared.append((Path(fasta), Path(tree)))
        Path(output).write_text(
            '<?xml version="1.0" encoding="UTF-8"?>\n<ecosim type="savefile" version="fake">\n'
            '  <criterion value="3"/>\n'
            f'  <phylogeny size="{len(names) - 1}" length="1">\n    <outgroup value="{names[0]}"/>\n'
            f'    <tree value="{Path(tree).read_text().strip()}"/>\n  </phylogeny>\n'
            '  <binning>\n    <bins size="1">\n      <bin crit="1.000000" value="1"/>\n    </bins>\n  </binning>\n'
            '</ecosim>\n')
        return True, "prepared"

    def run(self, mode, project, output, threads=1, timeout=None):
        text = Path(project).read_text()
        root = ET.fromstring(text)
        length = project_length(text)
        self.runs.append((mode, Path(project).name, length))
        outgroup = root.find("phylogeny/outgroup").get("value")
        tree = Phylo.read(io.StringIO(root.find("phylogeny/tree").get("value")), "newick")
        names = [leaf.name for leaf in tree.get_terminals() if leaf.name != outgroup]
        fitted = root.find("hillclimb/result") is not None
        if mode == "fit":
            ecotypes = self.ecotypes(length, names)
        elif mode == "demarcation":
            ecotypes = self.ecotypes(length, names) if fitted else None
        else:  # intervals: of the fit that is there, and the demarcation stays as it is
            ecotypes = [] if fitted else None
        if ecotypes is None:
            Path(output).unlink(missing_ok=True)
            return False, "EcoSim failed"
        added = ""
        if mode == "fit":
            added += "  <hillclimb>\n" + FIT.format(npop=len(ecotypes), likelihood=self.likelihood) + "  </hillclimb>\n"
        if mode == "intervals":
            added += '  <npopCI>\n    <lower value="1" likelihood="0.005"/>\n    <upper value="9" likelihood="0.005"/>\n  </npopCI>\n'
        else:
            text = re.sub(r"\s*<demarcation>.*?</demarcation>", "", text, flags=re.S)
            added += "  <demarcation>\n    <ecotypes size=\"%d\">\n" % len(ecotypes) + "".join(
                f'      <ecotype number="{number}" size="{len(members)}">\n'
                + "".join(f'        <member name="{name}"/>\n' for name in members) + "      </ecotype>\n"
                for number, members in enumerate(ecotypes, start=1)) + "    </ecotypes>\n  </demarcation>\n"
        Path(output).write_text(text.replace("</ecosim>", added + "</ecosim>"))
        return True, "done"


@contextlib.contextmanager
def fake_ecosim(ecotypes=two_ecotypes, likelihood="0.0150"):
    """Run a block with EcoSim replaced by a FakeEcoSimSteps, which the block is given:

        with fake_ecosim() as ecosim:
            pipeline.run_tree_pipeline(...)   # step 8 on the shared tree: every replicate "runs"
        ecosim.runs                           # [(step, project file name, alignment length), ...]

    For any test that takes the pipeline through step 8 in its default mode, where the real EcoSim would
    need Java, ecosim.jar and its helper programs."""
    steps = FakeEcoSimSteps(ecotypes, likelihood)
    with mock.patch.object(rarefaction_counts, "EcoSimSteps", return_value=steps):
        yield steps


def write_manifest(path, levels, whole=None, sampled_from=9, genes=None):
    """rarefaction_genes.csv as step 7 writes it. levels: {gene number: [alignment length of each replicate]};
    whole: (number of genes, alignment length) of the whole core genome, or None to leave it out;
    sampled_from: how many genes the subsets were drawn from. A replicate's genes are the next ones in turn,
    so the subsets of one gene are different genes for as long as there are genes to draw from; genes:
    {gene number: [the genes of each replicate, "a;b"]} names them for a level where they matter."""
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["file", "gene_count", "trial", "alignment_bp", "genes", "sampled_from"])
        for gene_count, lengths in levels.items():
            for trial, length in enumerate(lengths, start=1):
                drawn = (genes or {}).get(gene_count) or [
                    ";".join(f"gene{(turn + k) % sampled_from + 1}" for k in range(gene_count))
                    for turn in range(len(lengths))]
                writer.writerow([f"sim_species_g{gene_count}_t{trial}", gene_count, trial, length,
                                 drawn[trial - 1], sampled_from])
        if whole:
            writer.writerow(["full_core_genome", whole[0], "", whole[1], "all", whole[0]])
    return path


def row(level, trial, count, **more):
    gene_count = 500 if level == ALL_GENES else int(level)
    name = f"full_core_genome_t{trial}" if level == ALL_GENES else f"sim_species_g{level}_t{trial}"
    return {"method": "ecosim", "file": name, "level": level, "gene_count": gene_count, "trial": trial,
            "alignment_bp": 10 * gene_count, "ecotype_count": count, "fit_ok": True, **more}


class PlanTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)

    def manifest(self, levels, whole, **more):
        return rarefaction_counts.read_manifest(write_manifest(self.folder / "m.csv", levels, whole, **more))

    def plan(self, levels, whole, replicates):
        return replicate_plan(self.manifest(levels, whole), replicates)

    def test_the_whole_core_genome_is_run_as_often_as_the_largest_gene_number_has_subsets(self):
        # Whatever number a start at step 8 is given: step 7 set the number of replicates when it drew them.
        self.assertEqual(whole_core_runs(self.manifest({1: [10, 12, 14], 7: [70, 71]}, (9, 99)), 100), 2)
        self.assertEqual(whole_core_runs(self.manifest({7: [70, 71], 1: [10, 12, 14]}, None), 100), 2)

    def test_a_level_of_every_gene_once_does_not_say_how_often(self):
        # --each-gene: the 1-gene level has a replicate per gene (9 drawn from 9), however many were asked for.
        self.assertEqual(whole_core_runs(self.manifest({1: [10] * 9, 3: [30, 31, 32, 33]}, (9, 99)), 100), 4)
        self.assertEqual(whole_core_runs(self.manifest({1: [10] * 9}, (9, 99)), 100), 100)
        # --each-gene and --replicates 9 on nine genes: the nine subsets of three genes are as many as there are
        # genes and all different, and still a gene number like any other (only a 1-gene level is every gene once).
        self.assertEqual(whole_core_runs(self.manifest({1: [10] * 9, 3: [30] * 9}, (9, 99)), 100), 9)

    def test_without_a_drawn_gene_number_the_whole_core_genome_is_run_as_often_as_asked(self):
        self.assertEqual(whole_core_runs(self.manifest({}, (9, 99)), 5), 5)

    def test_a_one_gene_level_of_some_of_the_genes_says_how_often_as_any_gene_number_does(self):
        # Three of the nine genes, drawn at random: no level of every gene once, and the only number to go by.
        self.assertEqual(whole_core_runs(self.manifest({1: [10, 12, 14]}, (9, 99)), 100), 3)
        # Nine subsets of one gene are every gene once only where nine genes could be drawn from.
        self.assertEqual(whole_core_runs(self.manifest({1: [10] * 9}, (500, 9999), sampled_from=500), 100), 9)
        # It is the genes that could be drawn that count (those no genome lacks), not all the alignment has.
        self.assertEqual(whole_core_runs(self.manifest({1: [10] * 9}, (500, 9999), sampled_from=9), 100), 100)

    def test_nine_random_subsets_of_one_gene_are_not_every_gene_once_when_a_gene_is_drawn_twice(self):
        # --replicates 9 on a species with nine genes to draw from: as many subsets as genes, but drawn at
        # random, so some gene comes twice. That is a gene number like any other, and says how often.
        drawn = {1: ["gene1", "gene1", *(f"gene{n}" for n in range(2, 9))]}
        self.assertEqual(whole_core_runs(self.manifest({1: [10] * 9}, (9, 99), genes=drawn), 100), 9)
        # Nine different genes are every gene once, whichever way they were drawn.
        self.assertEqual(whole_core_runs(self.manifest({1: [10] * 9}, (9, 99)), 100), 100)

    def test_a_manifest_without_a_row_plans_nothing(self):
        manifest = self.manifest({}, None)  # the column names and no row
        self.assertEqual(manifest, [])
        self.assertEqual(replicate_plan(manifest, 5), [])
        self.assertEqual(whole_core_runs(manifest, 5), 5)  # nothing was drawn to go by
        self.assertEqual(level_order(replicate_plan(manifest, 5)), [])

    def test_every_drawn_subset_is_a_replicate_and_the_whole_core_genome_is_run_as_often(self):
        plan = self.plan({1: [10, 12], 3: [30, 33]}, (9, 99), replicates=3)
        self.assertEqual([spec["file"] for spec in plan],
                         ["sim_species_g1_t1", "sim_species_g1_t2", "sim_species_g3_t1", "sim_species_g3_t2",
                          "full_core_genome_t1", "full_core_genome_t2", "full_core_genome_t3"])
        self.assertEqual([spec["level"] for spec in plan], ["1", "1", "3", "3", ALL_GENES, ALL_GENES, ALL_GENES])
        self.assertEqual(plan[1], {"file": "sim_species_g1_t2", "level": "1", "gene_count": 1, "trial": 2,
                                   "alignment_bp": 12})
        self.assertEqual(plan[-1], {"file": "full_core_genome_t3", "level": ALL_GENES, "gene_count": 9, "trial": 3,
                                    "alignment_bp": 99})

    def test_without_the_whole_core_genome_the_plan_is_the_drawn_subsets(self):
        self.assertEqual([spec["level"] for spec in self.plan({1: [10], 3: [30]}, None, replicates=5)], ["1", "3"])

    def test_a_drawn_level_of_every_gene_is_left_to_the_whole_core_genome(self):
        # Drawing all 9 genes without replacement is the whole core genome each time: one level, not two.
        plan = self.plan({1: [10], 9: [99, 99]}, (9, 99), replicates=2)
        self.assertEqual([spec["file"] for spec in plan],
                         ["sim_species_g1_t1", "full_core_genome_t1", "full_core_genome_t2"])

    def test_a_drawn_level_of_every_gene_stays_where_the_whole_core_genome_is_not_run(self):
        # --no-full-core: nothing else runs every gene then, and the number of replicates asked for is not used.
        plan = self.plan({1: [10], 9: [99, 99]}, None, replicates=7)
        self.assertEqual([(spec["file"], spec["level"], spec["alignment_bp"]) for spec in plan],
                         [("sim_species_g1_t1", "1", 10), ("sim_species_g9_t1", "9", 99),
                          ("sim_species_g9_t2", "9", 99)])

    def test_a_level_of_every_gene_once_is_planned_gene_by_gene(self):
        # --each-gene: a replicate for each of the nine genes, at that gene's length, and the whole core genome
        # as often as it is to be run (which such a level does not say: see whole_core_runs).
        lengths = [300, 310, 320, 330, 340, 350, 360, 370, 380]
        plan = self.plan({1: lengths}, (9, 3060), replicates=2)
        self.assertEqual([(spec["file"], spec["level"], spec["gene_count"], spec["trial"], spec["alignment_bp"])
                          for spec in plan],
                         [(f"sim_species_g1_t{trial}", "1", 1, trial, length)
                          for trial, length in enumerate(lengths, start=1)]
                         + [(f"full_core_genome_t{trial}", ALL_GENES, 9, trial, 3060) for trial in (1, 2)])

    def test_levels_run_from_the_fewest_genes_to_the_whole_core_genome(self):
        rows = [row(level, 1, 2) for level in ("100", ALL_GENES, "7", "20")]
        self.assertEqual(level_order(rows), ["7", "20", "100", ALL_GENES])
        self.assertEqual(level_order([row("3", 1, 2), row("1", 1, 2)]), ["1", "3"])

    def test_a_level_is_listed_once_however_many_replicates_it_has(self):
        rows = [row("20", 2, 2), row("3", 1, 2), row(ALL_GENES, 1, 2), row("20", 1, 2), row(ALL_GENES, 2, 2)]
        self.assertEqual(level_order(rows), ["3", "20", ALL_GENES])
        # The replicates of a plan are ordered as the rows they become.
        self.assertEqual(level_order(self.plan({20: [200, 210], 3: [30, 31]}, (99, 999), replicates=2)),
                         ["3", "20", ALL_GENES])
        self.assertEqual(level_order([]), [])


class ModalChoiceTest(unittest.TestCase):
    def test_the_mode_is_the_most_frequent_number_and_of_a_tie_the_smallest(self):
        self.assertEqual(modal_count([5, 6, 5, 9, 5, 6]), (5, 3))
        self.assertEqual(modal_count([9, 6, 9, 6, 7]), (6, 2))
        self.assertIsNone(modal_count([]))

    def test_the_choice_is_a_modal_replicate_of_the_largest_gene_number(self):
        rows = ([row("1", t, 9) for t in range(1, 6)]  # most replicates of all say 9, at one gene
                + [row(ALL_GENES, t, count) for t, count in enumerate([5, 6, 5, 9, 5, 6], start=1)])
        for seed in range(20):
            chosen = choose_modal(rows, seed)
            self.assertEqual((chosen["level"], chosen["ecotype_count"]), (ALL_GENES, 5))
            self.assertIn(chosen["trial"], (1, 3, 5))

    def test_the_choice_is_random_among_the_modal_replicates_and_the_seed_repeats_it(self):
        rows = [row(ALL_GENES, t, 5) for t in range(1, 41)]
        picks = {choose_modal(rows, seed)["trial"] for seed in range(30)}
        self.assertGreater(len(picks), 5)
        self.assertEqual(choose_modal(rows, 7)["trial"], choose_modal(list(reversed(rows)), 7)["trial"])

    def test_without_the_whole_core_genome_the_largest_drawn_gene_number_is_chosen_from(self):
        rows = [row("20", 1, 4), row("100", 1, 6), row("100", 2, 6), row("100", 3, 7)]
        self.assertEqual(choose_modal(rows)["file"][:-1], "sim_species_g100_t")
        self.assertEqual(choose_modal(rows)["ecotype_count"], 6)

    def test_a_modal_replicate_with_a_fit_is_preferred_to_one_without(self):
        rows = [row(ALL_GENES, 1, 5, fit_ok=False), row(ALL_GENES, 2, 5, fit_ok=False), row(ALL_GENES, 3, 5),
                row(ALL_GENES, 4, 8)]
        self.assertEqual({choose_modal(rows, seed)["trial"] for seed in range(10)}, {3})
        # Not one of another number of ecotypes, though: the mode is the mode of every replicate.
        unfitted = [row(ALL_GENES, t, 5, fit_ok=False) for t in (1, 2)] + [row(ALL_GENES, 3, 8)]
        self.assertEqual(choose_modal(unfitted)["ecotype_count"], 5)

    def test_replicates_without_a_result_do_not_count_and_none_at_the_top_gives_no_choice(self):
        rows = [row("1", 1, 3), row(ALL_GENES, 1, None), row(ALL_GENES, 2, 7), row(ALL_GENES, 3, None)]
        self.assertEqual(choose_modal(rows)["trial"], 2)
        # The level that the choice is made at is the plan's largest, with or without results.
        self.assertIsNone(choose_modal([row("1", 1, 3), row(ALL_GENES, 1, None)]))
        self.assertIsNone(choose_modal([]))

    def test_another_methods_rows_are_not_chosen_from(self):
        rows = [row(ALL_GENES, 1, 5), {**row(ALL_GENES, 2, 9), "method": "med"}, {**row(ALL_GENES, 3, 9), "method": "med"}]
        self.assertEqual(choose_modal(rows)["trial"], 1)

    def test_of_numbers_that_tie_at_the_largest_gene_number_the_smallest_is_chosen(self):
        # 9 and 6 ecotypes twice each at the whole core genome. Every replicate at one gene says 9, which
        # settles nothing: the tie is the largest gene number's own.
        rows = ([row("1", t, 9) for t in range(1, 6)]
                + [row(ALL_GENES, t, count) for t, count in enumerate([9, 6, 9, 6, 7], start=1)])
        picks = {choose_modal(rows, seed)["file"] for seed in range(40)}
        self.assertEqual(picks, {"full_core_genome_t2", "full_core_genome_t4"})

    def test_every_modal_replicate_is_as_likely_to_be_picked(self):
        # Five of the ten whole-core replicates gave the modal number, 4. Over 1,000 seeds each of the five
        # is picked about 200 times: within 4 standard deviations (the seeds are fixed, and so is the outcome).
        counts = [4, 7, 4, 4, 9, 4, 7, None, 4, 2]
        rows = [row(ALL_GENES, t, count) for t, count in enumerate(counts, start=1)]
        picked = Counter(choose_modal(rows, seed)["trial"] for seed in range(1000))
        self.assertEqual(sorted(picked), [1, 3, 4, 6, 9])
        self.assertTrue(all(150 <= times <= 250 for times in picked.values()), picked)

    def test_a_seed_picks_the_same_replicate_whatever_order_the_rows_come_in(self):
        rows = ([row("1", t, 5) for t in range(1, 4)]
                + [row(ALL_GENES, t, 8 if t % 3 == 0 else 5) for t in range(1, 31)])
        for seed in range(10):
            pick = choose_modal(rows, seed)["file"]
            self.assertEqual(choose_modal(rows, seed)["file"], pick)  # asked again
            for order in range(5):
                shuffled = list(rows)
                random.Random(order).shuffle(shuffled)
                self.assertEqual(choose_modal(shuffled, seed)["file"], pick, (seed, order))

    def test_no_replicate_of_another_gene_number_or_without_a_number_is_ever_picked(self):
        # At one gene and at 100 every replicate gave the whole core genome's modal number, and most of the
        # whole core genome's own replicates gave no number at all.
        rows = ([row("1", t, 4) for t in range(1, 31)] + [row("100", t, 4) for t in range(1, 31)]
                + [row(ALL_GENES, t, count) for t, count in enumerate([None, 4, None, 4, None, 7, None], start=1)])
        picks = {choose_modal(rows, seed)["file"] for seed in range(200)}
        self.assertEqual(picks, {"full_core_genome_t2", "full_core_genome_t4"})

    def test_the_choice_is_one_of_the_rows_themselves(self):
        # Step 8 marks the chosen replicate in the rows it stores by finding this very row among them.
        rows = [row(ALL_GENES, t, 5) for t in range(1, 6)]
        chosen = choose_modal(rows, 3)
        self.assertEqual(sum(each is chosen for each in rows), 1)


class ReplicatesTest(unittest.TestCase):
    """run_ecosim_replicates with EcoSim's steps replaced."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.runs = self.folder / "runs"
        names = self.folder / "names.fasta"
        names.write_text("".join(f">{name}\nA\n" for name in NAMES))
        tree = self.folder / "tree.nwk"
        tree.write_text(TREE)
        FakeEcoSimSteps().prepare(names, tree, self.folder / "base.xml")
        self.base = (self.folder / "base.xml").read_text()
        manifest = write_manifest(self.folder / "m.csv", {1: [10, 12], 3: [30, 33]}, (9, 999))
        self.plan = replicate_plan(rarefaction_counts.read_manifest(manifest), 3)

    def run_plan(self, steps, **kwargs):
        said = []
        rows = run_ecosim_replicates(steps, self.base, self.plan, self.runs, say=said.append, **kwargs)
        return rows, said

    def test_every_replicate_is_fitted_at_its_own_alignment_length(self):
        steps = FakeEcoSimSteps(by_length)
        rows, _ = self.run_plan(steps)
        self.assertEqual([r["file"] for r in rows], [spec["file"] for spec in self.plan])
        self.assertEqual(sorted(steps.runs), sorted(
            ("fit", f"{spec['file']}_project.xml", spec["alignment_bp"]) for spec in self.plan))
        self.assertEqual([r["ecotype_count"] for r in rows], [4, 4, 4, 4, 2, 2, 2])
        self.assertEqual(rows[0]["ecotypes"], [["a"], ["b"], ["c"], ["d"]])
        self.assertEqual(rows[-1]["ecotypes"], [["a"], ["b", "c", "d"]])
        self.assertEqual((rows[0]["fit"], rows[0]["fit_ok"], rows[0]["criterion"], rows[0]["npop"]),
                         ("each", True, "1.50x", "4"))

    def test_only_the_largest_gene_numbers_results_are_kept_as_files(self):
        self.run_plan(FakeEcoSimSteps())
        self.assertEqual(sorted(path.name for path in self.runs.iterdir()),
                         [f"full_core_genome_t{t}_results.xml" for t in (1, 2, 3)])

    def test_fit_once_fits_one_replicate_and_reruns_the_demarcation_for_the_others(self):
        steps = FakeEcoSimSteps(by_length)
        rows, said = self.run_plan(steps, fit_mode="once")
        self.assertEqual([mode for mode, _, _ in steps.runs].count("fit"), 1)
        self.assertEqual(steps.runs[0], ("fit", "full_core_genome_t1_project.xml", 999))
        self.assertEqual(sorted(steps.runs[1:]), sorted(
            ("demarcation", f"{spec['file']}_project.xml", spec["alignment_bp"])
            for spec in self.plan if spec["file"] != "full_core_genome_t1"))
        self.assertEqual([r["ecotype_count"] for r in rows], [4, 4, 4, 4, 2, 2, 2])
        self.assertTrue(all(r["fit"] == "once" for r in rows))
        self.assertIn("One fit for every replicate (full_core_genome_t1)", said[0])

    def test_fit_once_gives_every_replicate_the_fit_converted_to_its_length(self):
        seen = {}

        class Reads(FakeEcoSimSteps):
            def run(self, mode, project, output, threads=1, timeout=None):
                if mode == "demarcation":
                    result = ET.parse(project).getroot().find("hillclimb/result")
                    seen[Path(project).name] = (float(result.get("omega")), float(result.get("sigma")))
                return super().run(mode, project, output, threads, timeout)

        self.run_plan(Reads(), fit_mode="once")
        # Fitted at 999 columns with omega 0.5 and sigma 0.25: rates per whole sequence, so 99.9 times as
        # large on an alignment of 10 columns, and unchanged on another of 999.
        self.assertAlmostEqual(seen["sim_species_g1_t1_project.xml"][0], 0.5 * 99.9)
        self.assertAlmostEqual(seen["sim_species_g1_t1_project.xml"][1], 0.25 * 99.9)
        self.assertEqual(seen["full_core_genome_t2_project.xml"], (0.5, 0.25))

    def test_fit_once_runs_nothing_when_its_one_fit_fails(self):
        steps = FakeEcoSimSteps(lambda length, names: None)
        rows, said = self.run_plan(steps, fit_mode="once")
        self.assertEqual({mode for mode, _, _ in steps.runs}, {"fit"})
        self.assertEqual([r["ecotype_count"] for r in rows], [None] * 7)
        self.assertIn("no replicate was run", said[-1])

    def test_fit_once_runs_nothing_when_its_one_fit_cannot_be_used(self):
        # EcoSim saves a hill climb whose likelihood is not a number and demarcates with it all the same:
        # the step succeeds and its result holds ecotypes, but the fit cannot be handed to another replicate.
        saved = []

        class Notes(FakeEcoSimSteps):
            def run(self, mode, project, output, threads=1, timeout=None):
                ok, log = super().run(mode, project, output, threads, timeout)
                saved.append((ok, parse_ecosim_xml(output)))
                return ok, log

        steps = Notes(likelihood="NaN")
        rows, said = self.run_plan(steps, fit_mode="once")
        self.assertEqual(steps.runs, [("fit", "full_core_genome_t1_project.xml", 999)])  # once, and nothing after
        (ok, result), = saved
        self.assertEqual((ok, len(result["ecotypes"]), result["likelihood"]), (True, 2, "NaN"))
        # No replicate has a number of ecotypes, the fitted one included: its number alone would stand as
        # the species' result.
        self.assertEqual([(r["file"], r["ecotype_count"], r["ecotypes"]) for r in rows],
                         [(spec["file"], None, None) for spec in self.plan])
        self.assertEqual(list(self.runs.iterdir()), [])  # the fitted replicate's result file is removed
        self.assertTrue(said[-1].endswith("no replicate was run."), said)
        self.assertIn("full_core_genome_t1", said[-1])

    def test_a_rerun_after_a_fit_that_could_not_be_used_fits_again(self):
        rows, _ = self.run_plan(FakeEcoSimSteps(likelihood="NaN"), fit_mode="once")
        # Handed the rows of that run, as a rerun at step 8 is handed what the run before it left.
        again = FakeEcoSimSteps()
        rerun, said = self.run_plan(again, fit_mode="once", done=rows)
        self.assertEqual([step for step, _, _ in again.runs], ["fit"] + ["demarcation"] * 6)
        self.assertEqual(again.runs[0], ("fit", "full_core_genome_t1_project.xml", 999))
        self.assertEqual([r["ecotype_count"] for r in rerun], [2] * 7)
        self.assertFalse(any("Going on" in line for line in said), said)  # there was nothing to go on from

    def test_fitted_each_for_itself_a_replicate_without_a_fit_keeps_its_number(self):
        # The same result where every replicate is fitted for itself: EcoSim demarcated, so the number
        # counts, and the row says that no fit was found for it.
        rows, said = self.run_plan(FakeEcoSimSteps(likelihood="NaN"))
        self.assertEqual([(r["ecotype_count"], r["fit_ok"]) for r in rows], [(2, False)] * 7)
        self.assertTrue(said[-1].endswith("mode 2; no fit found for 3"), said[-1])

    def test_an_empty_plan_runs_nothing(self):
        for fit_mode in FIT_MODES:
            with self.subTest(fit_mode):
                steps, said = FakeEcoSimSteps(), []
                self.assertEqual(run_ecosim_replicates(steps, self.base, [], self.runs, fit_mode=fit_mode,
                                                       say=said.append), [])
                self.assertEqual((steps.runs, said), ([], []))

    def test_a_replicate_that_fails_is_tried_again_and_then_given_up(self):
        tries = {}

        def flaky(length, names):
            tries[length] = tries.get(length, 0) + 1
            if length == 10:
                return None  # every time
            if length == 12 and tries[length] < 3:
                return None  # the third try succeeds
            return two_ecotypes(length, names)

        rows, said = self.run_plan(FakeEcoSimSteps(flaky))
        self.assertEqual((tries[10], tries[12], tries[30]), (3, 3, 1))
        self.assertEqual([r["ecotype_count"] for r in rows], [None, 2, 2, 2, 2, 2, 2])
        self.assertEqual(rows[0]["ecotypes"], None)
        self.assertTrue(any("1 gene: 1 replicate, ecotypes 2 x1; mode 2; 1 without a result" in line for line in said))

    class Says(FakeEcoSimSteps):
        """A stand-in that prints what the real EcoSim does: said(length) is the log of a run that fails."""

        def __init__(self, ecotypes, said):
            super().__init__(ecotypes)
            self.said, self.threads = said, []

        def run(self, mode, project, output, threads=1, timeout=None):
            ok, log = super().run(mode, project, output, threads, timeout)
            self.threads.append((mode, threads))
            return ok, log if ok else self.said(self.runs[-1][2])

    NO_FIT = ("Running hillclimbing...\nEcoSimSteps failed: java.lang.IllegalStateException: there is no fit to "
              "work from\n")

    def fails_below(self, length, said):
        return self.Says(lambda columns, names: None if columns < length else two_ecotypes(columns, names), said)

    def test_it_says_what_ecosim_printed_for_the_first_replicate_of_a_gene_number_that_failed(self):
        rows, said = self.run_plan(self.fails_below(20, lambda length: self.NO_FIT))
        self.assertEqual([r["ecotype_count"] for r in rows], [None, None, 2, 2, 2, 2, 2])
        (told,) = [line for line in said if "gave no result" in line]
        self.assertEqual(told.splitlines(),
                         ["    sim_species_g1_t1 gave no result in 3 tries. The last lines EcoSim printed for it:",
                          "      Running hillclimbing...",
                          "      EcoSimSteps failed: java.lang.IllegalStateException: there is no fit to work from"])
        # As soon as that replicate is through, before the others of its gene number (which may take hours and
        # are likely to end the same way): the line of the gene number, which counts them, comes after it.
        level = next(n for n, line in enumerate(said) if "1 gene: no replicate of 2 gave a result" in line)
        self.assertLess(said.index(told), level)

    def test_the_reason_is_said_before_the_other_replicates_of_the_gene_number_have_run(self):
        seen, told = [], threading.Event()

        class Watches(self.Says):
            def run(inner, mode, project, output, threads=1, timeout=None):
                if Path(project).name != "sim_species_g1_t1_project.xml":
                    told.wait(5)  # in EcoSim for a while, as the real one is: the reason is to come meanwhile
                seen.append(("run", Path(project).name))
                return super().run(mode, project, output, threads, timeout)

        def say(line):
            seen.append(("said", line))
            if "gave no result" in line:
                told.set()

        steps = Watches(lambda columns, names: None if columns < 20 else two_ecotypes(columns, names),
                        lambda length: self.NO_FIT)
        run_ecosim_replicates(steps, self.base, self.plan, self.runs, threads=1, say=say)
        first = next(n for n, (kind, what) in enumerate(seen) if kind == "said" and "gave no result" in what)
        self.assertEqual([what for kind, what in seen[:first] if kind == "run"],
                         ["sim_species_g1_t1_project.xml"] * 3)  # its three tries, and no other replicate yet

    def test_the_same_failure_at_the_next_gene_number_is_not_said_again_and_another_one_is(self):
        _, said = self.run_plan(self.fails_below(100, lambda length: self.NO_FIT))
        self.assertEqual(len([line for line in said if "gave no result" in line]), 1)
        # Every log of EcoSim begins alike; it is the end that tells one failure from another.
        _, said = self.run_plan(self.fails_below(
            100, lambda length: self.NO_FIT if length < 20 else "Running hillclimbing...\nout of memory\n"))
        told = [line for line in said if "gave no result" in line]
        self.assertEqual([line.split()[0] for line in told], ["sim_species_g1_t1", "sim_species_g3_t1"])
        self.assertIn("out of memory", told[1])

    def test_of_a_gene_number_only_the_first_replicate_without_a_result_is_said_whatever_the_others_printed(self):
        _, said = self.run_plan(self.fails_below(20, lambda length: f"Running hillclimbing...\nfailed at {length}\n"))
        self.assertEqual([line.split()[0] for line in said if "gave no result" in line], ["sim_species_g1_t1"])

    def test_a_helper_program_that_fails_in_another_stage_at_the_next_gene_number_is_said_too(self):
        _, said = self.run_plan(self.fails_below(100, lambda length: (
            f"Running {'hillclimbing' if length < 20 else 'demarcation'}...\nError reading the output file.\n")))
        self.assertEqual([line.splitlines()[1].strip() for line in said if "gave no result" in line],
                         ["Running hillclimbing...", "Running demarcation..."])

    def test_what_is_said_is_what_ecosim_printed_on_the_last_try(self):
        tries = iter(range(1, 100))
        _, said = self.run_plan(self.fails_below(11, lambda length: f"try {next(tries)}\n"))
        (told,) = [line for line in said if "gave no result" in line]
        self.assertEqual(told.splitlines()[1:], ["      try 3"])

    def test_of_a_long_log_only_the_last_lines_are_said_and_a_run_that_printed_nothing_is_said_so(self):
        long = "".join(f"line {n}\n\n" for n in range(1, 31))
        _, said = self.run_plan(self.fails_below(20, lambda length: long))
        (told,) = [line for line in said if "gave no result" in line]
        self.assertEqual(told.splitlines()[1:], [f"      line {n}" for n in range(23, 31)])
        _, said = self.run_plan(self.fails_below(20, lambda length: ""))
        (told,) = [line for line in said if "gave no result" in line]
        self.assertEqual(told.splitlines()[1:], ["      (it printed nothing)"])

    @staticmethod
    def helper_failed(name):
        """EcoSim's log when its demarcation program fails, as the real one prints it: it asks the program
        again for every clade, then prints every genome as an ecotype of its own and saves that."""
        return ("Running hillclimbing...\nThe result from hillclimb:\n  npop:        47\n\nRunning demarcation...\n"
                + "Error reading the output file.\n" * 113 + "The result from demarcation:\n"
                + "".join(f"  Ecotype {n:4d}: [genome_{n}]\n" for n in range(1, 113))
                + f"\n\nSaving to: {name}_results.xml\n")

    def test_of_a_helper_program_that_failed_it_says_what_ecosim_said_of_it_and_not_the_end_of_the_log(self):
        # The end of such a log is the list of the genomes, each as an ecotype, which says nothing.
        names = iter(spec["file"] for spec in self.plan for _ in range(1 + EXTRA_TRIES))
        steps = self.fails_below(20, lambda length: self.helper_failed(next(names)))
        rows, said = self.run_plan(steps, threads=1)
        self.assertEqual([r["ecotype_count"] for r in rows], [None, None, 2, 2, 2, 2, 2])
        (told,) = [line for line in said if "gave no result" in line]
        self.assertEqual(told.splitlines(),
                         ["    sim_species_g1_t1 gave no result in 3 tries. A helper program of EcoSim (one of those "
                          "in the bin/ folder of ECOSIM_DIR) failed. EcoSim said:",
                          "      Running demarcation...",
                          "      Error reading the output file. (113 times)"])

    def test_a_helper_program_that_fails_at_every_gene_number_is_said_once(self):
        # EcoSim's last line names the replicate's own file; the failure is the same one all the same.
        names = iter(spec["file"] for spec in self.plan for _ in range(1 + EXTRA_TRIES))
        steps = self.fails_below(10 ** 6, lambda length: self.helper_failed(next(names)))
        _, said = self.run_plan(steps, threads=1)
        self.assertEqual(len([line for line in said if "gave no result" in line]), 1, said)
        self.assertEqual(len([line for line in said if "no replicate of" in line]),
                         len(level_order(self.plan)))  # every gene number's own line is still said
        # Nor is a last line that differs only in the replicate's name another reason.
        tail = iter(f"EcoSim stopped.\nSaving to: {spec['file']}_results.xml\n"
                    for spec in self.plan for _ in range(1 + EXTRA_TRIES))
        _, said = self.run_plan(self.fails_below(10 ** 6, lambda length: next(tail)), threads=1)
        self.assertEqual(len([line for line in said if "gave no result" in line]), 1, said)

    def test_fit_once_says_which_stage_a_failed_helper_program_was_in(self):
        log = "Running hillclimbing...\nError reading the output file.\nThe result from hillclimb:\n  npop: 0\n"
        _, said = self.run_plan(self.fails_below(10 ** 6, lambda length: log), fit_mode="once")
        self.assertTrue(said[-1].endswith("no replicate was run. A helper program of EcoSim (one of those in the bin/ "
                                          "folder of ECOSIM_DIR) failed. EcoSim said:\n      Running hillclimbing...\n"
                                          "      Error reading the output file."), said[-1])

    def test_a_replicate_that_gives_a_result_on_a_later_try_is_not_reported(self):
        tries = {}

        def second_time(length, names):
            tries[length] = tries.get(length, 0) + 1
            return None if length == 10 and tries[length] == 1 else two_ecotypes(length, names)

        rows, said = self.run_plan(self.Says(second_time, lambda length: self.NO_FIT))
        self.assertEqual([r["ecotype_count"] for r in rows], [2] * 7)
        self.assertFalse(any("gave no result" in line for line in said), said)

    def test_fit_once_says_what_ecosim_printed_when_its_one_fit_fails(self):
        _, said = self.run_plan(self.fails_below(10 ** 6, lambda length: self.NO_FIT), fit_mode="once")
        self.assertIn("no replicate was run. The last lines EcoSim printed:\n", said[-1])
        self.assertIn("there is no fit to work from", said[-1])

    def test_a_helper_program_that_cannot_be_started_ends_the_replicates_at_once(self):
        # EcoSim's own words for a helper that is not there, and for one built for another machine. Neither
        # gets better on another try, and no other replicate can end otherwise.
        for case, line in {"not there": "Program /tools/bin/hillclimb is not executable or was not found!",
                           "another machine": "Program /tools/bin/hillclimb is not built for your current "
                                              "architecture (linux amd64)!"}.items():
            with self.subTest(case):
                steps = self.fails_below(10 ** 6, lambda length: f"Running hillclimbing...\n{line}\nError reading "
                                                                 "the output file.\n")
                rows, said = self.run_plan(steps)
                self.assertEqual(steps.runs, [("fit", "sim_species_g1_t1_project.xml", 10)])  # one try of one replicate
                self.assertEqual([(r["file"], r["ecotype_count"]) for r in rows],
                                 [(spec["file"], None) for spec in self.plan])
                self.assertEqual(len(said), 1, said)  # no line per gene number, no progress: the one reason
                self.assertIn("EcoSim could not start one of its helper programs", said[0])
                self.assertIn(f"      {line}", said[0].splitlines())
                self.assertIn("ECOSIM_DIR", said[0])
                self.assertEqual(list(self.runs.iterdir()), [])

    # What the real EcoSim printed on a Mac for a hillclimb built for another processor (the path shortened).
    # EcoSim itself says nothing of the kind there: the line that tells is Java's.
    REFUSED = 'java.io.IOException: Cannot run program "/tools/bin/hillclimb": error=86, Bad CPU type in executable'
    MAC_LOG = ('Running hillclimbing...\nStarting with precision: 1.50x\nError reading the output file.\n'
               'EcoSimSteps failed: java.lang.NullPointerException: Cannot invoke "java.lang.Long.longValue()" '
               'because the return value of "ecosim.ParameterSet.getNpop()" is null\n'
               + REFUSED + '\n'
               '\tat java.base/java.lang.ProcessBuilder.start(ProcessBuilder.java:1170)\n'
               '\tat ecosim.Execs.runApplication(Execs.java:318)\n'
               'Caused by: java.io.IOException: error=86, Bad CPU type in executable\n'
               '\tat java.base/java.lang.ProcessImpl.forkAndExec(Native Method)\n')

    def test_a_helper_program_the_system_refuses_to_start_ends_the_replicates_at_once_too(self):
        steps = self.fails_below(10 ** 6, lambda length: self.MAC_LOG)
        rows, said = self.run_plan(steps)
        self.assertEqual(steps.runs, [("fit", "sim_species_g1_t1_project.xml", 10)])  # one try of one replicate
        self.assertEqual([r["ecotype_count"] for r in rows], [None] * 7)
        self.assertEqual(len(said), 1, said)
        self.assertIn("EcoSim could not start one of its helper programs", said[0])
        self.assertEqual([line for line in said[0].splitlines() if line.startswith("      ")], [f"      {self.REFUSED}"])
        # So for a file that is no program of this system, one whose loader is missing, one that may not be run.
        for refusal in ("error=8, Exec format error", "error=2, No such file or directory",
                        "error=13, Permission denied"):
            with self.subTest(refusal):
                steps = self.fails_below(10 ** 6, lambda length: self.MAC_LOG.replace(
                    "error=86, Bad CPU type in executable", refusal))
                self.run_plan(steps)
                self.assertEqual(len(steps.runs), 1)

    def test_a_shortage_that_passes_is_not_taken_for_a_helper_program_that_cannot_be_started(self):
        # Java words it alike: no memory or no process to be had for the helper at that moment. Such a
        # replicate is tried again like any other, and the others are run.
        for shortage in ("error=12, Cannot allocate memory", "error=11, Resource temporarily unavailable",
                         "error=35, Resource temporarily unavailable", "error=24, Too many open files"):
            with self.subTest(shortage):
                steps = self.fails_below(20, lambda length: self.MAC_LOG.replace(
                    "error=86, Bad CPU type in executable", shortage))
                rows, said = self.run_plan(steps)
                self.assertEqual([r["ecotype_count"] for r in rows], [None, None, 2, 2, 2, 2, 2])
                self.assertEqual(len(steps.runs), 2 * (1 + EXTRA_TRIES) + 5)
                self.assertFalse(any("could not start" in line for line in said), said)

    def test_fit_once_names_the_helper_program_that_could_not_be_started(self):
        for line in ("Program /tools/bin/hillclimb is not executable or was not found!",
                     "Program /tools/bin/hillclimb is not built for your current architecture (linux amd64)!",
                     self.REFUSED):
            with self.subTest(line):
                steps = self.fails_below(10 ** 6, lambda length: f"{line}\nEcoSimSteps failed: no fit\n")
                _, said = self.run_plan(steps, fit_mode="once")
                self.assertEqual(steps.runs, [("fit", "full_core_genome_t1_project.xml", 999)])  # not tried again
                self.assertTrue(said[-1].endswith(
                    "no replicate was run. A helper program of EcoSim (one of those in the "
                    f"bin/ folder of ECOSIM_DIR) failed. EcoSim said:\n      {line}"), said[-1])

    def test_a_helper_program_that_goes_missing_saves_the_replicates_that_had_finished(self):
        # As when the tools folder goes away while the step runs: what had finished is there for the rerun,
        # as after Ctrl-C. A plan of forty replicates: a smaller one is saved after every replicate anyway.
        line = "Program /tools/bin/hillclimb is not executable or was not found!"
        manifest = write_manifest(self.folder / "forty.csv", {1: [10] + [5] * 19}, (9, 999), sampled_from=100)
        plan = replicate_plan(rarefaction_counts.read_manifest(manifest), 20)
        self.assertEqual(len(plan), 40)
        steps = self.fails_below(10, lambda length: f"Running hillclimbing...\n{line}\n")
        saved, cut_short = [], threading.Event()
        rows = run_ecosim_replicates(steps, self.base, plan, self.runs, say=lambda said: None, cut_short=cut_short,
                                     checkpoint=lambda so_far: saved.append([r["file"] for r in so_far]))
        self.assertEqual([r["file"] for r in rows if r["ecotype_count"] is not None], ["sim_species_g1_t1"])
        self.assertEqual(len(steps.runs), 2)  # the one that finished and the one that could not start
        self.assertEqual(saved[-1:], [["sim_species_g1_t1"]])
        self.assertTrue(cut_short.is_set())  # the caller is told that replicates were left

    def saved_after_each(self, seconds):
        """The rows each checkpoint held, on a plan of forty replicates run one at a time (a progress line every
        two), with the checkpoint also written after `seconds`."""
        manifest = write_manifest(self.folder / "forty.csv", {1: [10] + [5] * 19}, (9, 999), sampled_from=100)
        plan = replicate_plan(rarefaction_counts.read_manifest(manifest), 20)
        saved = []
        with mock.patch.object(rarefaction_counts, "CHECKPOINT_SECONDS", seconds):
            run_ecosim_replicates(FakeEcoSimSteps(), self.base, plan, self.runs, say=lambda said: None,
                                  checkpoint=lambda so_far: saved.append(len(so_far)))
        return saved

    def test_the_replicates_done_are_saved_by_time_as_well_as_by_number(self):
        # What a run ended by a signal keeps (the window's Stop sends SIGTERM, which Python does not turn into
        # an exception): the replicates done by the last checkpoint.
        self.assertEqual(sorted(set(self.saved_after_each(0))), list(range(1, 41)))
        by_number = self.saved_after_each(3600)
        self.assertNotIn(1, by_number)  # in a quick run only the progress lines and the gene numbers save
        self.assertEqual(sorted(set(by_number)), [2 * n for n in range(1, 21)])

    def test_a_run_that_runs_every_replicate_is_not_said_to_be_cut_short(self):
        for steps in (FakeEcoSimSteps(), self.fails_below(20, lambda length: self.NO_FIT)):
            cut_short = threading.Event()
            self.run_plan(steps, cut_short=cut_short)
            self.assertFalse(cut_short.is_set())

    def helper_gone_beside(self, first_ends=None):
        """Two replicates at a time. The second finds a helper program gone while the first is in EcoSim; the
        first ends when the second is through: with a result, or as first_ends, an (ok, log), says.
        Returns (the stand-in, the rows, what was said, the checkpoints)."""
        line = "Program /tools/bin/hillclimb is not executable or was not found!"
        reported, saved = threading.Event(), []

        class Vanishes(FakeEcoSimSteps):
            def run(self, mode, project, output, threads=1, timeout=None):
                if Path(project).name != "sim_species_g1_t1_project.xml":
                    self.runs.append((mode, Path(project).name, 0))
                    reported.set()
                    return False, f"Running hillclimbing...\n{line}\nError reading the output file.\n"
                # In EcoSim until the other replicate is through, the helper gone: its project file goes then.
                reported.wait(5)
                other, until = Path(project).with_name("sim_species_g1_t2_project.xml"), time.monotonic() + 5
                while other.exists() and time.monotonic() < until:
                    time.sleep(0.01)
                if first_ends is None:
                    return super().run(mode, project, output, threads, timeout)
                self.runs.append((mode, Path(project).name, 0))
                return first_ends

        steps = Vanishes()
        rows, said = self.run_plan(steps, threads=2,
                                   checkpoint=lambda so_far: saved.append([r["file"] for r in so_far]))
        self.assertIn("EcoSim could not start one of its helper programs", said[-1])
        self.assertIn(f"      {line}", said[-1].splitlines())
        return steps, rows, said, saved

    def test_a_replicate_that_ends_with_a_count_after_a_helper_could_not_be_started_is_kept(self):
        steps, rows, said, saved = self.helper_gone_beside()
        self.assertEqual([r["ecotype_count"] for r in rows], [2] + [None] * 6)
        self.assertEqual(saved[-1], ["sim_species_g1_t1"])  # so a rerun does not run it again
        self.assertEqual(sorted(name for _, name, _ in steps.runs),
                         ["sim_species_g1_t1_project.xml", "sim_species_g1_t2_project.xml"])  # and nothing after

    def test_the_message_quotes_the_helper_line_when_the_first_replicate_through_failed_otherwise(self):
        steps, rows, said, _ = self.helper_gone_beside((False, "java.lang.OutOfMemoryError: Java heap space\n"))
        self.assertEqual([r["ecotype_count"] for r in rows], [None] * 7)
        self.assertEqual(len(steps.runs), 2)  # the first replicate is not tried again either

    def test_fit_once_gives_its_one_fit_the_steps_threads_and_each_demarcation_one(self):
        # Nothing runs beside the one fit, which is the longest run of the step.
        steps = self.Says(two_ecotypes, lambda length: "")
        self.run_plan(steps, fit_mode="once", threads=4)
        self.assertEqual(steps.threads[0], ("fit", 4))
        self.assertEqual(set(steps.threads[1:]), {("demarcation", 1)})
        each = self.Says(two_ecotypes, lambda length: "")
        self.run_plan(each, threads=4)
        self.assertEqual(set(each.threads), {("fit", 1)})  # four replicates at a time, one thread each

    def interrupted_run(self, threads, pause=2, late=0.2):
        """A run of eight replicates of one gene number that Ctrl-C ends while the first is done and others
        are in EcoSim: the interrupt reaches EcoSim, whose runs then end as failed ones, and `late` seconds
        after that this program (raised where the first replicate's progress is said). pause: the pause before
        a replicate is tried again. Returns (the stand-in, the checkpoints)."""
        ended, saved = threading.Event(), []
        # More replicates of the gene number than run at a time, so that some of them wait to be started.
        manifest = write_manifest(self.folder / "waiting.csv", {1: [10] * 8})
        plan = replicate_plan(rarefaction_counts.read_manifest(manifest), 0)

        class Killed(FakeEcoSimSteps):
            def run(self, mode, project, output, threads=1, timeout=None):
                if Path(project).name == "sim_species_g1_t1_project.xml":
                    return super().run(mode, project, output, threads, timeout)
                self.runs.append((mode, Path(project).name, 0))
                ended.wait(5)  # in EcoSim until the interrupt has come
                return False, ""

        def say(line):
            if "replicates done" in line:
                ended.set()
                time.sleep(late)  # EcoSim's runs have ended before the interrupt is seen here
                raise KeyboardInterrupt

        steps = Killed()
        with mock.patch.object(rarefaction_counts, "RETRY_PAUSE", pause), self.assertRaises(KeyboardInterrupt):
            run_ecosim_replicates(steps, self.base, plan, self.runs, threads=threads, say=say,
                                  checkpoint=lambda so_far: saved.append([r["file"] for r in so_far]))
        return steps, saved

    def test_a_run_that_is_interrupted_tries_no_replicate_again_and_starts_no_other(self):
        for threads in (2, 3):
            with self.subTest(threads=threads):
                steps, _ = self.interrupted_run(threads)
                names = [name for _, name, _ in steps.runs]
                # Each replicate that was in EcoSim was run once: not again after the interrupt ended it.
                self.assertEqual(len(names), len(set(names)), names)
                # And of the eight replicates only those that had been started: the first and the ones in flight.
                self.assertLessEqual(len(names), 1 + threads, names)
                self.assertEqual(list(self.runs.glob("*_project.xml")), [])

    def test_a_run_that_is_interrupted_saves_the_replicates_it_had_finished(self):
        _, saved = self.interrupted_run(2)
        self.assertEqual(saved[-1], ["sim_species_g1_t1"])

    def test_the_pause_as_the_module_has_it_outlasts_an_interrupt_seen_a_moment_after_ecosims_runs_ended(self):
        # No test above waits for the pause itself. Here it is the module's own, and the interrupt is seen
        # 20 ms after it ended EcoSim's runs: none of them is tried again in that time.
        self.assertGreaterEqual(SHIPPED_PAUSE, 0.1)
        steps, _ = self.interrupted_run(2, pause=SHIPPED_PAUSE, late=0.02)
        names = [name for _, name, _ in steps.runs]
        self.assertEqual(len(names), len(set(names)), names)

    def test_an_interrupt_whose_last_checkpoint_cannot_be_written_reaches_the_caller_as_the_interrupt(self):
        def say(line):
            if "replicates done" in line:
                raise KeyboardInterrupt

        def full_disk(so_far):
            raise OSError(errno.ENOSPC, "No space left on device")

        with self.assertRaises(KeyboardInterrupt):
            run_ecosim_replicates(FakeEcoSimSteps(), self.base, self.plan, self.runs, say=say, checkpoint=full_disk)

    def test_an_error_in_one_replicate_ends_the_step_and_the_others_are_not_tried_again(self):
        class Breaks(FakeEcoSimSteps):
            def run(self, mode, project, output, threads=1, timeout=None):
                self.runs.append((mode, Path(project).name, 0))
                if Path(project).name == "sim_species_g1_t1_project.xml":
                    raise OSError(errno.ENOSPC, "No space left on device")
                return False, "EcoSim failed"

        steps = Breaks()
        with mock.patch.object(rarefaction_counts, "RETRY_PAUSE", 1), self.assertRaises(OSError):
            run_ecosim_replicates(steps, self.base, self.plan, self.runs, threads=2, say=lambda line: None)
        names = [name for _, name, _ in steps.runs]
        self.assertEqual(len(names), len(set(names)), names)
        self.assertEqual(list(self.runs.iterdir()), [])  # nor is the project file of the one that broke left

    def test_a_result_without_ecotypes_is_no_result(self):
        rows, _ = self.run_plan(FakeEcoSimSteps(lambda length, names: [] if length == 999 else two_ecotypes(length, names)))
        self.assertEqual([r["ecotype_count"] for r in rows], [2, 2, 2, 2, None, None, None])
        self.assertEqual(list(self.runs.glob("*.xml")), [])  # nothing left that would be taken for a result

    def test_it_says_how_far_it_is_and_what_each_gene_number_gave(self):
        _, said = self.run_plan(FakeEcoSimSteps(by_length))
        self.assertEqual([line.strip() for line in said if "replicates done" in line],
                         [f"{n} of 7 replicates done" for n in range(1, 8)])
        summaries = [line.strip() for line in said if "replicates done" not in line]
        self.assertEqual(summaries, ["1 gene: 2 replicates, ecotypes 4 x2; mode 4",
                                     "3 genes: 2 replicates, ecotypes 4 x2; mode 4",
                                     "whole core genome (9 genes): 3 replicates, ecotypes 2 x3; mode 2"])

    def test_an_interrupted_run_goes_on_from_the_replicates_it_had_finished(self):
        saved = []
        first = FakeEcoSimSteps(by_length)
        rows, _ = self.run_plan(first, checkpoint=lambda so_far: saved.append([dict(r) for r in so_far]))
        self.assertEqual(saved[-1], rows)
        # As if stopped after the two gene numbers and one whole-core replicate.
        done = [r for r in rows if r["file"] != "full_core_genome_t2" and r["file"] != "full_core_genome_t3"]
        for name in ("full_core_genome_t2", "full_core_genome_t3"):
            (self.runs / f"{name}_results.xml").unlink()
        again = FakeEcoSimSteps(by_length)
        resumed, _ = self.run_plan(again, done=done)
        self.assertEqual(sorted(name for _, name, _ in again.runs),
                         ["full_core_genome_t2_project.xml", "full_core_genome_t3_project.xml"])
        self.assertEqual(resumed, rows)

    def test_a_finished_replicate_of_the_largest_gene_number_is_run_again_without_its_result_file(self):
        # The species' result is copied from that file, so a row alone is not enough there.
        rows, _ = self.run_plan(FakeEcoSimSteps())
        (self.runs / "full_core_genome_t1_results.xml").unlink()
        again = FakeEcoSimSteps()
        self.run_plan(again, done=rows)
        self.assertEqual([name for _, name, _ in again.runs], ["full_core_genome_t1_project.xml"])

    def test_replicates_of_the_other_fit_mode_or_without_a_result_are_not_reused(self):
        rows, _ = self.run_plan(FakeEcoSimSteps())
        rows[0]["ecotype_count"] = None
        again = FakeEcoSimSteps()
        self.run_plan(again, done=rows)
        self.assertEqual([name for _, name, _ in again.runs], ["sim_species_g1_t1_project.xml"])
        other = FakeEcoSimSteps()
        self.run_plan(other, done=rows, fit_mode="once")
        self.assertEqual(len(other.runs), 7)

    def test_fit_once_keeps_no_replicate_of_an_interrupted_run_when_it_has_to_fit_again(self):
        # Each was demarcated with the fit that was made then. Without that fit's result file the fit is
        # made anew, and a replicate kept from before would stand beside those of another fit.
        rows, _ = self.run_plan(FakeEcoSimSteps(), fit_mode="once")
        again = FakeEcoSimSteps()
        self.run_plan(again, done=rows, fit_mode="once")
        self.assertEqual(again.runs, [])  # the fit's file is there: nothing is run again
        (self.runs / "full_core_genome_t1_results.xml").unlink()
        self.run_plan(again, done=rows, fit_mode="once")
        self.assertEqual([step for step, _, _ in again.runs], ["fit"] + ["demarcation"] * 6)
        self.assertEqual(sorted(name for _, name, _ in again.runs),
                         sorted(f"{spec['file']}_project.xml" for spec in self.plan))

    def test_rows_of_an_earlier_run_that_are_not_of_this_plan_do_not_count_as_done(self):
        rows, said = self.run_plan(FakeEcoSimSteps())
        self.assertFalse(any("Going on" in line for line in said))  # nothing to go on from
        # A fourth run of the whole core genome, where this plan has three, and a replicate of the plan's
        # name at another alignment length: neither is this plan's.
        fourth = dict(rows[-1], file="full_core_genome_t4", trial=4)
        (self.runs / "full_core_genome_t4_results.xml").write_text(
            (self.runs / "full_core_genome_t3_results.xml").read_text())
        again = FakeEcoSimSteps()
        resumed, said = self.run_plan(again, done=[dict(rows[0], alignment_bp=11), *rows[1:], fourth])
        self.assertEqual(again.runs, [("fit", "sim_species_g1_t1_project.xml", 10)])
        self.assertEqual([r["file"] for r in resumed], [spec["file"] for spec in self.plan])
        self.assertIn("Going on from an interrupted run: 6 replicate(s) are already done.", said)
        self.assertEqual([line.strip() for line in said if "replicates done" in line], ["7 of 7 replicates done"])

    def test_it_does_not_say_it_goes_on_when_it_keeps_no_replicate(self):
        rows, _ = self.run_plan(FakeEcoSimSteps())
        _, said = self.run_plan(FakeEcoSimSteps(), done=rows, fit_mode="once")  # fitted each for itself: none kept
        self.assertFalse(any("Going on" in line for line in said))

    def test_an_unknown_fit_mode_is_refused(self):
        with self.assertRaises(ValueError):
            self.run_plan(FakeEcoSimSteps(), fit_mode="twice")


class TablesTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.rows = [row("1", 1, 9, ecotypes=[["a"], ["b"]]), row("1", 2, 7), row("1", 3, None), row("1", 4, 9),
                     row(ALL_GENES, 1, 5, chosen=True), row(ALL_GENES, 2, 5, chosen=False),
                     *other_method_rows("med", [({"file": "sim_species_g1_t1", "level": "1", "gene_count": 1,
                                                  "trial": 1, "alignment_bp": 10}, 3)])]

    def test_the_store_gives_back_what_it_was_given(self):
        path = write_store(self.folder / "deep" / STORE, self.rows)
        self.assertEqual(read_store(path), self.rows)
        with gzip.open(path, "rt") as handle:
            self.assertEqual(len(handle.read().splitlines()), len(self.rows))

    def test_a_store_that_is_missing_or_cut_off_reads_as_empty(self):
        self.assertEqual(read_store(self.folder / "none.jsonl.gz"), [])
        path = write_store(self.folder / STORE, self.rows)
        path.write_bytes(path.read_bytes()[:40])
        self.assertEqual(read_store(path), [])
        path.write_text("not gzip")
        self.assertEqual(read_store(path), [])

    def test_a_store_reads_as_empty_wherever_it_is_cut_off_and_whatever_else_is_in_its_place(self):
        path = write_store(self.folder / STORE, self.rows * 20)
        whole = path.read_bytes()
        self.assertEqual(len(read_store(path)), 20 * len(self.rows))
        cases = {f"the first {size} of its {len(whole)} bytes": whole[:size]
                 for size in (0, 1, 5, 12, len(whole) // 2, len(whole) - 9, len(whole) - 8, len(whole) - 1)}
        cases["lines that are not JSON"] = gzip.compress(b'{"method": "ecosim"}\nnot json\n')
        cases["bytes that are not text"] = gzip.compress(b"\xff\xfe\xfd\n")
        other_sum = bytes(byte ^ 0xFF for byte in whole[-8:-4])  # gzip ends with the data's check sum and its size
        cases["a check sum that is not its data's"] = whole[:-8] + other_sum + whole[-4:]
        for case, data in cases.items():
            with self.subTest(case):
                path.write_bytes(data)
                self.assertEqual(read_store(path), [])
        path.unlink()
        path.mkdir()
        self.assertEqual(read_store(path), [])  # a folder of the store's name

    def test_a_store_whose_data_is_damaged_reads_as_empty(self):
        # Not cut off: one byte of the compressed data is other than it was written (a copy that went wrong,
        # a failing disk). Wherever that byte is, the store cannot be read and read_store gives no rows; it
        # does not raise, whichever kind of error the damage is to the code that unpacks the file.
        path = write_store(self.folder / STORE, self.rows * 20)
        whole = path.read_bytes()
        for position in range(len(whole) // 2, len(whole), 5):  # in the data and its check sum, past the header
            damaged = bytearray(whole)
            damaged[position] ^= 0xFF
            path.write_bytes(bytes(damaged))
            self.assertEqual(read_store(path), [], f"byte {position} of {len(whole)} damaged")

    @staticmethod
    def stopped(rows, after, problem):
        """These rows up to the one at index `after`, in whose place problem is raised: handed to a write,
        that write fails part-way."""
        for index, each in enumerate(rows):
            if index == after:
                raise problem
            yield each

    def test_the_store_is_written_beside_itself_and_put_in_place_in_one_step(self):
        path = write_store(self.folder / STORE, self.rows[:2])
        beside, seen = self.folder / f"{STORE}.tmp", []

        def watched():
            for each in self.rows:
                # While the new store is written, the one in place is still the earlier one, whole.
                seen.append((read_store(path) == self.rows[:2], sorted(p.name for p in self.folder.iterdir()),
                             beside.stat().st_ino))
                yield each

        self.assertEqual(write_store(path, watched()), path)
        self.assertEqual([(same, names) for same, names, _ in seen], [(True, [STORE, f"{STORE}.tmp"])] * len(self.rows))
        # In one step: the file that was written beside the store is the store now, not a copy of it, and
        # nothing is left under the other name.
        self.assertEqual({inode for _, _, inode in seen}, {path.stat().st_ino})
        self.assertEqual([p.name for p in self.folder.iterdir()], [STORE])
        self.assertEqual(read_store(path), self.rows)

    def test_a_write_of_the_store_that_fails_leaves_the_earlier_store_as_it_was(self):
        path = write_store(self.folder / STORE, self.rows[:3])
        earlier = path.read_bytes()
        full_disk = OSError(errno.ENOSPC, "No space left on device")
        no_json = {"method": "ecosim", "ecotypes": {"a", "b"}}  # a set, which JSON has no way to write
        failures = {"a full disk": (self.stopped(self.rows, 5, full_disk), OSError),
                    "a run that is stopped": (self.stopped(self.rows, 5, KeyboardInterrupt()), KeyboardInterrupt),
                    "a row that cannot be written": ([*self.rows, no_json], TypeError)}
        for case, (rows, problem) in failures.items():
            with self.subTest(case):
                with self.assertRaises(problem):
                    write_store(path, rows)
                self.assertEqual(path.read_bytes(), earlier)
                self.assertEqual(read_store(path), self.rows[:3])
                # Nothing of the new one is left beside it.
                self.assertEqual([p.name for p in self.folder.iterdir()], [STORE])
        # It is not in the way of the next write, which leaves nothing of it.
        write_store(path, self.rows)
        self.assertEqual([p.name for p in self.folder.iterdir()], [STORE])
        self.assertEqual(read_store(path), self.rows)

    def test_a_first_write_of_the_store_that_fails_leaves_no_store(self):
        # The first checkpoint of a run's replicates: a rerun must not find part of one under the store's name.
        path = self.folder / "ecosim_runs" / "replicates_so_far.jsonl.gz"
        with self.assertRaises(OSError):
            write_store(path, self.stopped(self.rows, 2, OSError(errno.ENOSPC, "No space left on device")))
        self.assertFalse(path.exists())
        self.assertEqual(read_store(path), [])
        self.assertEqual(list(path.parent.iterdir()), [])  # nor is anything left under another name

    def test_the_counts_table_has_a_row_per_replicate_and_blanks_for_what_is_not_known(self):
        path = write_counts_table(self.folder / "counts.csv", self.rows)
        with open(path, newline="") as handle:
            table = list(csv.DictReader(handle))
        self.assertEqual(list(table[0]), COUNT_COLUMNS)
        self.assertEqual([(r["method"], r["level"], r["trial"], r["ecotype_count"], r["chosen"]) for r in table],
                         [("ecosim", "1", "1", "9", ""), ("ecosim", "1", "2", "7", ""), ("ecosim", "1", "3", "", ""),
                          ("ecosim", "1", "4", "9", ""), ("ecosim", "all", "1", "5", "True"),
                          ("ecosim", "all", "2", "5", "False"), ("med", "1", "1", "3", "")])
        self.assertNotIn("ecotypes", table[0])  # the members are in the store, not in the table

    def numbers_in(self, table):
        with open(table, newline="") as handle:
            return [each["ecotype_count"] for each in csv.DictReader(handle)]

    def test_the_counts_table_is_written_beside_itself_and_put_in_place_in_one_step(self):
        path = self.folder / COUNTS_TABLE
        write_counts_table(path, self.rows[:2])
        earlier, beside, seen = path.read_bytes(), self.folder / f"{COUNTS_TABLE}.tmp", []

        def watched():
            for each in self.rows:
                # While the new table is written, the one in place is still the earlier one, whole.
                seen.append((path.read_bytes() == earlier, sorted(p.name for p in self.folder.iterdir()),
                             beside.stat().st_ino))
                yield each

        self.assertEqual(write_counts_table(path, watched()), path)
        self.assertEqual([(same, names) for same, names, _ in seen],
                         [(True, [COUNTS_TABLE, f"{COUNTS_TABLE}.tmp"])] * len(self.rows))
        # In one step: the file that was written beside the table is the table now, not a copy of it, and
        # nothing is left under the other name.
        self.assertEqual({inode for _, _, inode in seen}, {path.stat().st_ino})
        self.assertEqual([p.name for p in self.folder.iterdir()], [COUNTS_TABLE])
        self.assertEqual(self.numbers_in(path), ["9", "7", "", "9", "5", "5", "3"])

    def test_a_write_of_the_counts_table_that_fails_leaves_the_earlier_table_as_it_was(self):
        path = self.folder / COUNTS_TABLE
        write_counts_table(path, self.rows)
        earlier = path.read_bytes()
        later = [dict(each, ecotype_count=1) for each in self.rows]
        # A full disk, and a run that is stopped while the table is written (step 10 reads the table).
        for problem in (OSError(errno.ENOSPC, "No space left on device"), KeyboardInterrupt()):
            with self.subTest(type(problem).__name__):
                with self.assertRaises(type(problem)):
                    write_counts_table(path, self.stopped(later, 4, problem))
                self.assertEqual(path.read_bytes(), earlier)
                # Nothing of the new one is left beside it.
                self.assertEqual([p.name for p in self.folder.iterdir()], [COUNTS_TABLE])
        # It is not in the way of the next write, which leaves nothing of it.
        write_counts_table(path, later)
        self.assertEqual([p.name for p in self.folder.iterdir()], [COUNTS_TABLE])
        self.assertEqual(self.numbers_in(path), ["1"] * len(self.rows))

    def test_a_write_of_the_counts_table_that_fails_leaves_nothing_beside_it(self):
        path = write_counts_table(self.folder / COUNTS_TABLE, self.rows[:2])
        for problem in (OSError(errno.ENOSPC, "No space left on device"), KeyboardInterrupt()):
            with self.subTest(type(problem).__name__), self.assertRaises(type(problem)):
                write_counts_table(path, self.stopped(self.rows, 3, problem))
            self.assertEqual([p.name for p in self.folder.iterdir()], [COUNTS_TABLE])

    def test_the_same_replicates_are_stored_as_the_same_bytes(self):
        # A checkpoint written again with nothing new is no change to the folder, whenever it is written.
        path = self.folder / "store.jsonl.gz"
        write_store(path, self.rows)
        first = path.read_bytes()
        with mock.patch("time.time", return_value=4_000_000_000):
            write_store(path, self.rows)
        self.assertEqual(path.read_bytes(), first)
        self.assertEqual(read_store(path), self.rows)

    def test_a_first_write_of_the_counts_table_that_fails_leaves_no_table(self):
        path = self.folder / COUNTS_TABLE
        with self.assertRaises(OSError):
            write_counts_table(path, self.stopped(self.rows, 2, OSError(errno.ENOSPC, "No space left on device")))
        self.assertFalse(path.exists())  # no part of a table for step 10 to draw the figure from
        self.assertFalse(marks_a_chosen_replicate(path))
        self.assertEqual(list(self.folder.iterdir()), [])  # nor is anything left under another name

    def test_a_level_is_described_in_one_line(self):
        self.assertEqual(describe_level("1", self.rows[:4]),
                         "1 gene: 3 replicates, ecotypes 9 x2, 7 x1; mode 9; 1 without a result")
        self.assertEqual(describe_level(ALL_GENES, self.rows[4:6]),
                         "whole core genome (500 genes): 2 replicates, ecotypes 5 x2; mode 5")
        self.assertEqual(describe_level("1", [row("1", 1, None)]), "1 gene: no replicate of 1 gave a result")

    def test_a_level_says_for_how_many_of_its_numbers_no_fit_was_found(self):
        # EcoSim demarcates all the same when its hill climb finds no fit: the number counts, and it is said.
        rows = [row("1", 1, 9), row("1", 2, 9, fit_ok=False), row("1", 3, None, fit_ok=None),
                row("1", 4, 7, fit_ok=False)]
        self.assertEqual(describe_level("1", rows), "1 gene: 3 replicates, ecotypes 9 x2, 7 x1; mode 9; "
                                                    "1 without a result; no fit found for 2")
        # Another method's numbers have no fit to be found.
        self.assertNotIn("no fit", describe_level("1", self.rows[6:]))

    def test_a_level_names_its_six_most_frequent_numbers_and_says_how_many_more_there_are(self):
        # Eight different numbers. The most frequent come first, of two as frequent the smaller, which is
        # also the mode of a tie.
        numbers = [5] * 4 + [3] * 4 + [8] * 2 + [1, 2, 4, 6, 7]
        self.assertEqual(describe_level("1500", [row("1500", t, number) for t, number in enumerate(numbers, start=1)]),
                         "1,500 genes: 15 replicates, ecotypes 3 x4, 5 x4, 8 x2, 1 x1, 2 x1, 4 x1 and 2 more; mode 3")
        whole = [row(ALL_GENES, t, number, gene_count=2345) for t, number in enumerate([7, 9, 9, 7, 3], start=1)]
        self.assertEqual(describe_level(ALL_GENES, whole),
                         "whole core genome (2,345 genes): 5 replicates, ecotypes 7 x2, 9 x2, 3 x1; mode 7")

    def test_a_level_without_a_result_says_how_many_replicates_it_had(self):
        self.assertEqual(describe_level(ALL_GENES, [row(ALL_GENES, 1, None), row(ALL_GENES, 2, None)]),
                         "whole core genome (500 genes): no replicate of 2 gave a result")
        self.assertEqual(describe_level("3", [row("3", t, None) for t in (1, 2, 3)]),
                         "3 genes: no replicate of 3 gave a result")
        self.assertEqual(describe_level("3", [row("3", 1, 2)]), "3 genes: 1 replicate, ecotypes 2 x1; mode 2")

    def test_a_table_that_marks_a_chosen_replicate_is_step_8s_on_the_one_tree(self):
        path = write_counts_table(self.folder / "counts.csv", self.rows)
        self.assertTrue(marks_a_chosen_replicate(path))
        write_counts_table(path, [dict(r, chosen=None) for r in self.rows])  # as made from result files
        self.assertFalse(marks_a_chosen_replicate(path))
        self.assertFalse(marks_a_chosen_replicate(self.folder / "none.csv"))

    def test_the_mark_is_read_as_a_spreadsheet_program_saves_it_again(self):
        path = write_counts_table(self.folder / "counts.csv", self.rows)
        written = path.read_text()
        self.assertEqual(written.count("True"), 1 + written.count(",True,"))  # fit_ok's, and the one mark
        self.assertIn(",True\n", written)  # the mark, in the last column
        for case, text in {"upper case": written.replace("True", "TRUE").replace("False", "FALSE"),
                           "lower case": written.replace("True", "true"),
                           "a byte-order mark": "\ufeff" + written,
                           "the line ends of another system": written.replace("\n", "\r"),
                           "blanks": written.replace("True", " True ")}.items():
            with self.subTest(case):
                with open(path, "w", encoding="utf-8", newline="") as handle:
                    handle.write(text)
                self.assertTrue(marks_a_chosen_replicate(path))
        path.write_text(written.replace(",True\n", ",False\n"))  # fit_ok is True in some rows; no replicate is marked
        self.assertFalse(marks_a_chosen_replicate(path))

    def test_a_table_that_cannot_be_read_marks_no_replicate(self):
        # Step 9 asks this of whatever is in the folder under the table's name, and must not end on it.
        path = self.folder / "counts.csv"
        for case, data in {"not text": b"\xff\xfe\x00chosen\x00\xd8\x00", "a spreadsheet file": b"PK\x03\x04\x00\x9c\xff",
                           "a line break inside a field": b'method,chosen\n"ecosim,True\n',
                           "a field longer than csv takes": b"x" * 200_000 + b"\n",
                           "empty": b"", "the column names alone": b"method,chosen\n"}.items():
            with self.subTest(case):
                path.write_bytes(data)
                self.assertFalse(marks_a_chosen_replicate(path))
        folder = self.folder / "a_folder.csv"
        folder.mkdir()
        self.assertFalse(marks_a_chosen_replicate(folder))

    def test_a_store_that_holds_something_else_than_rows_reads_as_empty(self):
        path = self.folder / STORE
        for case, lines in {"a list": "[1, 2]\n", "a number among the rows": '{"method": "ecosim"}\n3\n',
                            "a word": '"rows"\n'}.items():
            with self.subTest(case):
                with gzip.open(path, "wt", encoding="utf-8") as handle:
                    handle.write(lines)
                self.assertEqual(read_store(path), [])


class RunRarefactionTest(unittest.TestCase):
    """run_rarefaction, the whole of step 8 on one tree, with EcoSim's steps replaced."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.names = self.folder / "inputs" / "genome_names.fasta"
        self.names.parent.mkdir()
        self.names.write_text("".join(f">{name}\nA\n" for name in NAMES))
        self.tree = self.folder / "rooted.nwk"
        self.tree.write_text(TREE)
        self.out = self.folder / "out"
        self.out.mkdir()
        self.work = self.folder / "inputs" / "ecosim_runs"

    def rarefy(self, steps, levels=None, whole=(9, 999), jar="ecosim.jar", handed=None, **kwargs):
        """Step 8 with EcoSim stood in for by steps. Unless told otherwise: two subsets of 1 gene, two of 3
        genes and so two runs of the whole core genome, six replicates. handed: a runner started beforehand."""
        manifest = write_manifest(self.out / "rarefaction_genes.csv", levels or {1: [10, 12], 3: [30, 33]}, whole)
        said = []
        with mock.patch.object(rarefaction_counts, "EcoSimSteps", return_value=steps) as made:
            result = run_rarefaction(self.names, self.tree, manifest, self.out, self.work, jar,
                                     kwargs.pop("ecosim_dir", "ecosim_dir"),
                                     replicates=kwargs.pop("replicates", 2), say=said.append, steps=handed, **kwargs)
        self.made = made
        return (*result, said)

    def interrupted(self, **kwargs):
        """A run that ends without a result for the whole core genome: its four gene subsets stay for a rerun."""
        rows, chosen, _, _ = self.rarefy(
            FakeEcoSimSteps(lambda length, names: None if length == 999 else two_ecotypes(length, names)), **kwargs)
        self.assertIsNone(chosen)
        self.assertEqual(len(read_store(self.work / "replicates_so_far.jsonl.gz")), len(rows))

    def assert_runs_every_replicate_again(self, **kwargs):
        again = FakeEcoSimSteps()
        rows, _, _, said = self.rarefy(again, **kwargs)
        self.assertEqual(sorted(name for mode, name, _ in again.runs if mode == "fit"),
                         sorted(f"{r['file']}_project.xml" for r in rows))
        self.assertTrue(any("None of them is used: every replicate is run." in line for line in said), said)
        self.assertFalse(any("Going on from an interrupted run" in line for line in said))
        return rows

    def test_the_species_result_is_a_modal_whole_core_replicate_with_its_intervals(self):
        steps = FakeEcoSimSteps(by_length)
        rows, chosen, result, _ = self.rarefy(steps)
        self.assertEqual(result, self.out / FULL_CORE_XML)
        self.assertEqual((chosen["level"], chosen["ecotype_count"]), (ALL_GENES, 2))
        saved = parse_ecosim_xml(result)
        self.assertEqual([eco["members"] for eco in saved["ecotypes"]], chosen["ecotypes"])
        self.assertEqual(saved["npop_ci"], ("1", "9"))
        self.assertEqual(steps.runs[-1], ("intervals", f"{chosen['file']}_results.xml", 999))
        self.assertEqual([path.name for path in self.out.glob("*.xml")], [FULL_CORE_XML])  # and no replicate's

    def test_the_tree_and_the_names_are_read_once_by_ecosim_itself(self):
        steps = FakeEcoSimSteps()
        self.rarefy(steps)
        self.assertEqual(steps.prepared, [(self.names, self.tree)])
        self.made.assert_called_once_with("ecosim.jar", "ecosim_dir", self.work / "program")

    def test_every_replicate_is_stored_with_the_chosen_one_marked(self):
        rows, chosen, _, _ = self.rarefy(FakeEcoSimSteps(by_length))
        stored = read_store(self.out / STORE)
        self.assertEqual(stored, rows)
        self.assertEqual(len(stored), 6)
        self.assertEqual([r["file"] for r in stored if r["chosen"]], [chosen["file"]])
        self.assertEqual({r["chosen"] for r in stored}, {True, False})

    def test_without_the_whole_core_genome_the_result_keeps_the_chosen_replicates_name(self):
        rows, chosen, result, _ = self.rarefy(FakeEcoSimSteps(), whole=None)
        self.assertEqual(chosen["level"], "3")
        self.assertEqual(result, self.out / f"{chosen['file']}_results.xml")
        self.assertTrue(result.exists())
        self.assertFalse((self.out / FULL_CORE_XML).exists())

    def test_a_result_whose_intervals_fail_is_saved_without_them(self):
        class NoIntervals(FakeEcoSimSteps):
            def run(self, mode, project, output, threads=1, timeout=None):
                if mode == "intervals":
                    return False, "the interval helper failed"
                return super().run(mode, project, output, threads, timeout)

        rows, chosen, result, said = self.rarefy(NoIntervals())
        saved = parse_ecosim_xml(result)
        self.assertEqual([eco["members"] for eco in saved["ecotypes"]], chosen["ecotypes"])
        self.assertEqual(saved["npop_ci"], (None, None))
        self.assertTrue(any("confidence intervals could not be computed" in line for line in said))

    def test_a_result_whose_intervals_step_changed_the_ecotypes_is_not_used(self):
        class Changes(FakeEcoSimSteps):
            def run(self, mode, project, output, threads=1, timeout=None):
                ok, log = super().run(mode, project, output, threads, timeout)
                if mode == "intervals":
                    Path(output).write_text(Path(output).read_text().replace('<member name="b"/>\n', "", 1))
                return ok, log

        rows, chosen, result, _ = self.rarefy(Changes())
        self.assertEqual([eco["members"] for eco in parse_ecosim_xml(result)["ecotypes"]], chosen["ecotypes"])

    def test_no_result_at_the_largest_gene_number_gives_no_choice_and_saves_no_result(self):
        steps = FakeEcoSimSteps(lambda length, names: None if length == 999 else two_ecotypes(length, names))
        rows, chosen, result, _ = self.rarefy(steps)
        self.assertEqual((chosen, result), (None, None))
        self.assertEqual([r["ecotype_count"] for r in rows], [2, 2, 2, 2, None, None])
        self.assertEqual(list(self.out.glob("*.xml")), [])
        self.assertFalse((self.out / STORE).exists())

    def test_a_rerun_after_that_goes_on_from_the_replicates_that_were_done(self):
        self.rarefy(FakeEcoSimSteps(lambda length, names: None if length == 999 else two_ecotypes(length, names)))
        again = FakeEcoSimSteps()
        rows, chosen, result, said = self.rarefy(again)
        self.assertEqual(sorted({name for mode, name, _ in again.runs if mode == "fit"}),
                         [f"full_core_genome_t{t}_project.xml" for t in (1, 2)])
        self.assertTrue(any("Going on from an interrupted run: 4 replicate(s) are already done" in line for line in said))
        self.assertEqual([r["ecotype_count"] for r in rows], [2] * 6)

    def test_replicates_of_an_interrupted_run_are_not_used_on_another_tree(self):
        # Steps 5 and 6 may have built the tree again in between: the replicates kept are then the old tree's.
        self.interrupted()
        self.tree.write_text("(outgroup:1,(d:0.1,(c:0.1,(b:0.1,a:0.1):0.1):0.1):0.1);")
        rows = self.assert_runs_every_replicate_again()
        self.assertTrue(all(["d"] in r["ecotypes"] for r in rows), rows)  # d alone: the new tree's first leaf

    def test_nor_with_other_gene_subsets(self):
        self.interrupted()
        self.assert_runs_every_replicate_again(levels={1: [10, 13], 3: [30, 33]})  # one subset of another length

    def test_nor_for_other_genomes(self):
        self.interrupted()
        self.names.write_text(self.names.read_text() + ">e\nA\n")
        self.assert_runs_every_replicate_again()

    def test_nor_with_another_ecosim(self):
        jar = self.folder / "ecosim.jar"
        jar.write_text("one build")
        self.interrupted(jar=jar)
        jar.write_text("another build")
        self.assert_runs_every_replicate_again(jar=jar)

    def test_nor_without_the_note_of_what_they_were_made_from(self):
        self.interrupted()
        (self.work / MADE_FROM).unlink()
        self.assert_runs_every_replicate_again()

    def test_nor_with_the_other_way_of_fitting(self):
        # Its rows could not be used anyway, and its result files of the largest gene number would be in
        # the way: after a switch and a switch back, one of them could be paired with another run's row.
        self.interrupted()
        left = sorted(path.name for path in (self.work / "results").iterdir())
        again = FakeEcoSimSteps()
        _, _, _, said = self.rarefy(again, fit_mode="once")
        self.assertTrue(any("or with the other --rarefaction-fit. None of them is used" in line for line in said), said)
        self.assertEqual([mode for mode, _, _ in again.runs][:7], ["fit"] + ["demarcation"] * 5 + ["intervals"])
        self.assertEqual(left, [])  # (the interrupted run had no result at the largest gene number)

    def test_a_switch_of_the_way_of_fitting_leaves_no_result_file_of_the_other_way(self):
        # A run fitted each replicate and was stopped with the whole core genome's results in the work
        # folder. A run with one fit then starts anew, and none of those files is left for it to take.
        stopped = FakeEcoSimSteps()
        with mock.patch.object(rarefaction_counts, "choose_modal", side_effect=KeyboardInterrupt), \
                self.assertRaises(KeyboardInterrupt):
            self.rarefy(stopped)
        results = self.work / "results"
        self.assertEqual(sorted(path.name for path in results.iterdir()),
                         ["full_core_genome_t1_results.xml", "full_core_genome_t2_results.xml"])
        seen = []

        class Looks(FakeEcoSimSteps):
            def run(self, mode, project, output, threads=1, timeout=None):
                if not seen:
                    seen.append(sorted(path.name for path in results.glob("*_results.xml")))
                return super().run(mode, project, output, threads, timeout)

        self.rarefy(Looks(), fit_mode="once")
        self.assertEqual(seen, [[]])

    def test_nor_with_other_helper_programs(self):
        # EcoSim is its jar and the helper programs of the folder it is run in (ECOSIM_DIR/bin).
        helpers = self.folder / "tools" / "bin"
        helpers.mkdir(parents=True)
        (helpers / "demarcation").write_text("one build")
        (helpers / "hillclimb").write_text("one build")
        self.interrupted(ecosim_dir=helpers.parent)
        again = FakeEcoSimSteps()
        _, _, _, said = self.rarefy(again, ecosim_dir=helpers.parent)
        self.assertTrue(any("Going on from an interrupted run" in line for line in said), said)  # the same helpers
        for change in (lambda: (helpers / "demarcation").write_text("another build"),
                       lambda: (helpers / "npopCI").write_text("one more program"),
                       lambda: (helpers / "hillclimb").unlink()):
            shutil.rmtree(self.work)  # as the pipeline leaves it after a run that finished
            self.interrupted(ecosim_dir=helpers.parent)
            change()
            self.assert_runs_every_replicate_again(ecosim_dir=helpers.parent)

    def test_other_files_in_the_helper_folder_are_no_part_of_ecosim(self):
        # A .DS_Store that Finder leaves in bin/, or a fasttree put beside the helpers, which step 8 never
        # starts: the replicates of the interrupted run are still this EcoSim's.
        helpers = self.folder / "tools" / "bin"
        helpers.mkdir(parents=True)
        for name in ("hillclimb", "demarcation", "npopCI", "omegaCI", "sigmaCI", "fasttree"):
            (helpers / name).write_text("one build")
        self.interrupted(ecosim_dir=helpers.parent)
        (helpers / ".DS_Store").write_bytes(b"\x00\x00\x00\x01Bud1")
        (helpers / "fasttree").write_text("another build")
        (helpers / "README.txt").write_text("notes")
        again = FakeEcoSimSteps()
        _, _, _, said = self.rarefy(again, ecosim_dir=helpers.parent)
        self.assertTrue(any("Going on from an interrupted run: 4 replicate(s) are already done" in line
                            for line in said), said)
        self.assertEqual(sorted(name for mode, name, _ in again.runs if mode == "fit"),
                         [f"full_core_genome_t{t}_project.xml" for t in (1, 2)])
        # Each of the five that EcoSim starts is a part of it.
        for name in ("hillclimb", "demarcation", "npopCI", "omegaCI", "sigmaCI"):
            with self.subTest(name):
                shutil.rmtree(self.work)
                for path in self.out.glob("*"):
                    path.unlink()
                self.interrupted(ecosim_dir=helpers.parent)
                (helpers / name).write_text(f"another build of {name}")
                self.assert_runs_every_replicate_again(ecosim_dir=helpers.parent)

    def stopped_with_a_whole_core_replicate_done(self, fit_mode):
        """A run that Ctrl-C ends while the second run of the whole core genome is in EcoSim: the first, with
        its result file, and the four gene subsets are there for the rerun."""
        class Stopped(FakeEcoSimSteps):
            def run(self, mode, project, output, threads=1, timeout=None):
                if Path(project).name == "full_core_genome_t2_project.xml":
                    raise KeyboardInterrupt
                return super().run(mode, project, output, threads, timeout)

        with self.assertRaises(KeyboardInterrupt):
            self.rarefy(Stopped(), fit_mode=fit_mode)
        self.assertEqual(len(read_store(self.work / "replicates_so_far.jsonl.gz")), 5)
        self.assertTrue((self.work / "results" / "full_core_genome_t1_results.xml").exists())

    def test_no_result_is_chosen_from_an_earlier_runs_replicates_when_the_rest_could_not_be_run(self):
        # The rerun of an interrupted run finds that EcoSim cannot start a helper program (the tools folder
        # is gone, or it is another machine's). The replicate that is left is not run, and the species'
        # demarcation is not chosen among the ones the earlier run happened to finish.
        class NoHelper(FakeEcoSimSteps):
            def run(self, mode, project, output, threads=1, timeout=None):
                self.runs.append((mode, Path(project).name, 0))
                return False, "Running demarcation...\nProgram /tools/bin/demarcation is not executable or was not found!\n"

        for fit_mode in FIT_MODES:
            with self.subTest(fit_mode):
                shutil.rmtree(self.work, ignore_errors=True)
                for path in self.out.glob("*"):
                    path.unlink()
                self.stopped_with_a_whole_core_replicate_done(fit_mode)
                kept = sorted(path.name for path in self.work.rglob("*") if path.is_file())
                steps = NoHelper()
                rows, chosen, result, said = self.rarefy(steps, fit_mode=fit_mode)
                self.assertEqual((chosen, result), (None, None))
                self.assertEqual([r["ecotype_count"] for r in rows], [2] * 5 + [None])
                self.assertEqual(len(steps.runs), 1)  # the replicate that was left, once; no intervals of a choice
                self.assertIn("EcoSim could not start one of its helper programs", said[-1])
                self.assertEqual([path.name for path in self.out.iterdir()], ["rarefaction_genes.csv"])
                # The work folder is as the interrupted run left it, for the rerun to go on from.
                self.assertEqual(sorted(path.name for path in self.work.rglob("*") if path.is_file()), kept)
                again = FakeEcoSimSteps()
                rows, chosen, result, said = self.rarefy(again, fit_mode=fit_mode)
                self.assertTrue(any("Going on from an interrupted run: 5 replicate(s) are already done" in line
                                    for line in said), said)
                self.assertEqual([name for mode, name, _ in again.runs if mode != "intervals"],
                                 ["full_core_genome_t2_project.xml"])
                self.assertEqual([r["ecotype_count"] for r in rows], [2] * 6)
                self.assertEqual(result, self.out / FULL_CORE_XML)
                self.assertEqual(len(read_store(self.out / STORE)), 6)

    def test_the_whole_core_genome_is_run_as_often_as_step_7_drew_subsets(self):
        # A start at step 8 that is given no number of replicates has the default, 100.
        rows, _, _, said = self.rarefy(FakeEcoSimSteps(), replicates=100)
        self.assertEqual([r["file"] for r in rows if r["level"] == ALL_GENES],
                         ["full_core_genome_t1", "full_core_genome_t2"])
        self.assertTrue(any(line.startswith("The whole core genome is run 2 times") and "not 100" in line
                            for line in said), said)

    def test_nothing_is_said_of_that_where_the_numbers_agree_or_the_whole_core_genome_is_not_run(self):
        for options in ({}, {"whole": None, "replicates": 100}):
            with self.subTest(options):
                for path in self.out.glob("*"):
                    path.unlink()
                said = self.rarefy(FakeEcoSimSteps(), **options)[3]
                self.assertFalse(any("The whole core genome is run" in line for line in said), said)

    def test_a_runner_that_is_handed_in_is_used(self):
        handed = FakeEcoSimSteps()
        rows, chosen, _, _ = self.rarefy(FakeEcoSimSteps(lambda length, names: None), handed=handed)
        self.made.assert_not_called()  # none is started here
        self.assertEqual(len(handed.prepared), 1)
        self.assertEqual(len(handed.runs), 7)  # the six replicates and the intervals of the chosen one
        self.assertIsNotNone(chosen)

    def test_a_tree_ecosim_cannot_read_stops_before_any_replicate(self):
        class Unreadable(FakeEcoSimSteps):
            def prepare(self, fasta, tree, output, threads=1, timeout=None):
                return False, "line one\nthe tree could not be read"

        steps = Unreadable()
        rows, chosen, result, said = self.rarefy(steps)
        self.assertEqual((rows, chosen, result, steps.runs), ([], None, None, []))
        self.assertIn("the tree could not be read", said[0])

    def test_the_seed_picks_the_same_replicate_again(self):
        thirty = {3: list(range(30, 60))}  # thirty subsets, so thirty runs of the whole core genome to pick from
        first = self.rarefy(FakeEcoSimSteps(), levels=thirty, seed=5)[1]["file"]
        for path in self.out.glob("*"):
            path.unlink()
        self.assertEqual(self.rarefy(FakeEcoSimSteps(), levels=thirty, seed=5)[1]["file"], first)
        self.assertEqual(len(read_store(self.out / STORE)), 60)


class BootstrapTest(unittest.TestCase):
    """The ecotype bootstrap: how often each group of genomes was one ecotype in the runs of 500 genes."""

    AB, CD, ABCD = ["a", "b"], ["c", "d"], ["a", "b", "c", "d"]

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        # Four runs of 500 genes: twice AB and CD, once all four together, once no result; the whole core
        # genome's run (the species' result) and a run of one gene are no part of it.
        self.rows = [row("500", 1, 2, ecotypes=[self.AB, self.CD]), row("500", 2, 2, ecotypes=[self.CD, self.AB]),
                     row("500", 3, 1, ecotypes=[self.ABCD]), row("500", 4, None),
                     row("1", 1, 4, ecotypes=[["a"], ["b"], ["c"], ["d"]]),
                     row(ALL_GENES, 1, 2, ecotypes=[self.AB, self.CD], chosen=True)]

    def test_the_level_is_500_genes_where_drawn_else_the_largest_gene_number_drawn(self):
        self.assertEqual(bootstrap_level(self.rows), 500)
        self.assertEqual(bootstrap_level([row("1", 1, 3), row("700", 1, 3), row("500", 1, 3)]), 500)  # not the largest
        self.assertEqual(bootstrap_level([row("1", 1, 3), row("20", 1, 3), row("7", 1, 3), row(ALL_GENES, 1, 3)]), 20)
        self.assertIsNone(bootstrap_level([row(ALL_GENES, 1, 3)]))  # the whole core genome is no sample of genes
        self.assertIsNone(bootstrap_level([dict(row("500", 1, 3), method="med")]))  # Ecotype Simulation's runs only

    def test_each_group_is_counted_in_the_runs_with_a_result_whatever_its_order(self):
        level, runs, times = ecotype_bootstrap(self.rows)
        self.assertEqual((level, runs), (500, 3))
        self.assertEqual(times, {frozenset(self.AB): 2, frozenset(self.CD): 2, frozenset(self.ABCD): 1})

    def test_a_run_that_is_the_species_result_is_not_counted(self):
        # With --no-full-core the result is one of these runs, and a result is not compared with itself.
        level, runs, times = ecotype_bootstrap(self.rows, leave_out="sim_species_g500_t3")
        self.assertEqual((runs, times[frozenset(self.AB)]), (2, 2))
        self.assertNotIn(frozenset(self.ABCD), times)

    def test_the_table_lists_the_results_ecotypes_first_and_every_other_group_found(self):
        path = self.folder / "ecotype_bootstrap.csv"
        self.assertEqual(write_bootstrap_table(path, self.rows, [self.CD, self.AB, ["e"]]), (500, 3))
        with open(path, newline="") as handle:
            lines = list(csv.reader(handle))
        self.assertEqual(lines, [BOOTSTRAP_COLUMNS,
                                 ["c;d", "2", "2", "3", "0.6667", "500", "True"],
                                 ["a;b", "2", "2", "3", "0.6667", "500", "True"],
                                 ["e", "1", "0", "3", "0.0000", "500", "True"],  # an ecotype no run had
                                 ["a;b;c;d", "4", "1", "3", "0.3333", "500", "False"]])
        self.assertEqual(read_bootstrap_table(path),
                         (500, 3, {frozenset(self.CD): 2, frozenset(self.AB): 2, frozenset(["e"]): 0,
                                   frozenset(self.ABCD): 1}))

    def test_without_runs_of_a_gene_number_no_table_is_written_and_one_of_an_earlier_run_goes(self):
        path = self.folder / "ecotype_bootstrap.csv"
        path.write_text("an earlier run's table\n")
        self.assertIsNone(write_bootstrap_table(path, [row(ALL_GENES, 1, 2, ecotypes=[self.AB])], [self.AB]))
        self.assertFalse(path.exists())
        self.assertEqual(list(self.folder.iterdir()), [])

    def test_a_table_that_cannot_be_read_as_one_is_none(self):
        path = self.folder / "ecotype_bootstrap.csv"
        for text in ("", "members,size\na;b,2\n", "members,size,runs_as_ecotype,runs,share,gene_count,in_result\n"
                     "a;b,2,1,3,0.3,500,True\nc,1,1,4,0.25,500,True\n"):  # two different numbers of runs
            with self.subTest(text=text[:20]):
                path.write_text(text)
                self.assertIsNone(read_bootstrap_table(path))
        self.assertIsNone(read_bootstrap_table(self.folder / "none.csv"))


class StartEcoSimTest(unittest.TestCase):
    """start_ecosim: EcoSim's program built for a work folder, before step 8 removes anything."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name) / "inputs" / "ecosim_runs"
        self.work.parent.mkdir()

    @staticmethod
    def cannot_build(jar, ecosim_dir, scratch):
        Path(scratch).mkdir(parents=True)
        (Path(scratch) / "half_built").write_text("x")
        raise EcoSimStepsError("EcoSimSteps.java does not compile")

    def test_the_program_is_built_in_the_work_folder(self):
        with mock.patch.object(rarefaction_counts, "EcoSimSteps", return_value="the runner") as made:
            self.assertEqual(start_ecosim("ecosim.jar", "ecosim_dir", self.work), "the runner")
        made.assert_called_once_with("ecosim.jar", "ecosim_dir", self.work / "program")

    def test_a_start_that_fails_leaves_no_work_folder_of_its_own(self):
        with mock.patch.object(rarefaction_counts, "EcoSimSteps", side_effect=self.cannot_build), \
                self.assertRaisesRegex(EcoSimStepsError, "does not compile"):
            start_ecosim("ecosim.jar", "ecosim_dir", self.work)
        self.assertEqual(list(self.work.parent.iterdir()), [])

    def test_a_start_that_fails_leaves_what_an_interrupted_run_kept(self):
        self.work.mkdir()
        (self.work / "replicates_so_far.jsonl.gz").write_text("kept")
        with mock.patch.object(rarefaction_counts, "EcoSimSteps", side_effect=self.cannot_build), \
                self.assertRaises(EcoSimStepsError):
            start_ecosim("ecosim.jar", "ecosim_dir", self.work)
        self.assertEqual([path.name for path in self.work.iterdir()], ["replicates_so_far.jsonl.gz"])

    def test_ctrl_c_while_the_program_compiles_leaves_the_work_folder_as_it_was(self):
        # Beside a finished run whose inputs were kept, a work folder holding only the half-built program would
        # pass for one of a step 8 that did not finish.
        def interrupted(jar, ecosim_dir, scratch):
            Path(scratch).mkdir(parents=True)
            raise KeyboardInterrupt
        for kept in (False, True):
            with self.subTest(kept=kept):
                if kept:
                    self.work.mkdir()
                    (self.work / "replicates_so_far.jsonl.gz").write_text("kept")
                with mock.patch.object(rarefaction_counts, "EcoSimSteps", side_effect=interrupted), \
                        self.assertRaises(KeyboardInterrupt):
                    start_ecosim("ecosim.jar", "ecosim_dir", self.work)
                self.assertEqual(sorted(path.name for path in self.work.parent.rglob("*")),
                                 ["ecosim_runs", "replicates_so_far.jsonl.gz"] if kept else [])


class GenomeNamesTest(unittest.TestCase):
    """Step 8 on the shared tree in a folder whose step 7 wrote a FASTA per replicate."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)

    def test_the_names_are_those_of_a_replicate_fasta_in_its_order(self):
        (self.folder / "full_core_genome.fasta").write_text(">out longer title\nACGTACGT\n>b\nACGAACGT\n>a\nACGTACGA\n")
        (self.folder / "sim_species_g1_t1.fasta").write_text(">out\nACGT\n>b\nACGA\n>a\nACGT\n")
        written = genome_names_from_replicates(self.folder)
        self.assertEqual(Path(written), self.folder / NAMES_FASTA)
        self.assertEqual(Path(written).read_text(), ">out\nA\n>b\nA\n>a\nA\n")  # the outgroup stays first

    def test_a_folder_in_brackets_is_read_as_it_is_named(self):
        folder = self.folder / "[Clostridium]_scindens"
        folder.mkdir()
        (folder / "sim_species_g1_t1.fasta").write_text(">out\nACGT\n>a\nACGA\n")
        self.assertEqual(Path(genome_names_from_replicates(folder)).read_text(), ">out\nA\n>a\nA\n")

    def test_a_folder_without_a_replicate_fasta_gets_no_names(self):
        (self.folder / "empty.fasta").write_text("")
        self.assertIsNone(genome_names_from_replicates(self.folder))
        self.assertFalse((self.folder / NAMES_FASTA).exists())

    def test_names_that_are_there_are_not_read_as_a_replicate(self):
        (self.folder / NAMES_FASTA).write_text(">x\nA\n")
        self.assertIsNone(genome_names_from_replicates(self.folder))

    def test_the_genomes_a_folder_was_set_up_for_are_its_listed_names_or_else_a_replicates(self):
        self.assertIsNone(rarefaction_genome_names(self.folder))
        (self.folder / "sim_species_g1_t1.fasta").write_text(">out title\nACGT\n>b\nACGA\n")
        self.assertEqual(rarefaction_genome_names(self.folder), ["out", "b"])
        (self.folder / NAMES_FASTA).write_text(">out\nA\n>c\nA\n")
        self.assertEqual(rarefaction_genome_names(self.folder), ["out", "c"])
        self.assertIsNone(rarefaction_genome_names(self.folder / "missing"))


class DrawingTest(unittest.TestCase):
    """What step 7 refuses, and what it draws once, before it writes anything (steps/rarefaction.py)."""

    HEADER = "".join(f"FT   feature         {start}..{start + 3}\nFT                   /label=gene{name}.aln\n"
                     for name, start in (("A", 1), ("B", 5), ("C", 9)))

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.alignment = self.folder / "core.fasta"
        self.alignment.write_text(">outgroup\nTTTTTTTTTTTT\n>a\nACGTACGTACGT\n>b\nACGAACGTACGT\n")
        self.header = self.folder / "core_alignment_header.embl"
        self.header.write_text(self.HEADER)
        self.manifest = self.folder / "rarefaction_genes.csv"
        self.inputs = self.folder / "inputs"

    def draw(self, drawing=plan_rarefaction, **options):
        with contextlib.redirect_stdout(io.StringIO()):
            return drawing(input_fasta=str(self.alignment), output_folder=str(self.inputs),
                           gene_header=str(self.header), manifest_path=str(self.manifest), **options)

    def test_a_gene_number_given_twice_is_drawn_once(self):
        manifest = self.draw(gene_counts=[2, 1, 2], trials_per_count=3)
        self.assertEqual([(name, genes) for name, genes, *_ in manifest],
                         [("sim_species_g2_t1", 2), ("sim_species_g2_t2", 2), ("sim_species_g2_t3", 2),
                          ("sim_species_g1_t1", 1), ("sim_species_g1_t2", 1), ("sim_species_g1_t3", 1),
                          ("full_core_genome", 3)])
        self.assertEqual(manifest, self.draw(gene_counts=[2, 1], trials_per_count=3))  # the same subsets, too

    def test_nothing_to_run_is_refused_before_anything_is_written(self):
        self.manifest.write_text("the list of an earlier run")
        for drawing in (plan_rarefaction, create_rarefaction_fastas):
            with self.subTest(drawing.__name__):
                cleared = []
                with self.assertRaisesRegex(NothingToDraw, r"nothing for the rarefaction to run.*\(4, 5\).*3 core "
                                                           r"genes.*--no-full-core"):
                    self.draw(drawing, gene_counts=[4, 5, 4], include_full=False,
                              before_writing=lambda: cleared.append(True))
                self.assertEqual(self.manifest.read_text(), "the list of an earlier run")
                self.assertFalse(self.inputs.exists())
                self.assertEqual(cleared, [])  # and the caller was not told to make room for new draws

    def test_the_caller_is_told_to_make_room_once_the_draws_are_settled_and_before_any_is_written(self):
        for drawing in (plan_rarefaction, create_rarefaction_fastas):
            with self.subTest(drawing.__name__):
                self.inputs.mkdir()
                (self.inputs / "of_the_run_before.fasta").write_text(">a\nA\n")
                seen = []

                def make_room():
                    seen.append((sorted(path.name for path in self.inputs.iterdir()), self.manifest.exists()))
                    shutil.rmtree(self.inputs)

                self.draw(drawing, gene_counts=[1], trials_per_count=2, before_writing=make_room)
                self.assertEqual(seen, [(["of_the_run_before.fasta"], False)])
                written = sorted(path.name for path in self.inputs.iterdir())
                self.assertNotIn("of_the_run_before.fasta", written)
                self.assertIn(NAMES_FASTA if drawing is plan_rarefaction else "sim_species_g1_t1.fasta", written)
                shutil.rmtree(self.inputs)
                self.manifest.unlink()

    def test_a_missing_header_stops_the_draw_before_the_caller_makes_room(self):
        self.header.unlink()
        cleared = []
        with self.assertRaises(FileNotFoundError):
            self.draw(gene_counts=[1], before_writing=lambda: cleared.append(True))
        self.assertEqual(cleared, [])

    def test_the_whole_core_genome_alone_is_something_to_run(self):
        self.assertEqual([row[0] for row in self.draw(gene_counts=[4, 5])], ["full_core_genome"])

    def test_the_list_of_gene_subsets_is_written_whole_or_not_at_all(self):
        # Step 8 runs what the list holds: a step 7 that is stopped while it writes must leave the list of
        # the run before, or none, and never the first part of the new one.
        self.draw(gene_counts=[1], trials_per_count=2)
        earlier = self.manifest.read_text()
        for drawing in (plan_rarefaction, create_rarefaction_fastas):
            for problem in (OSError(errno.ENOSPC, "No space left on device"), KeyboardInterrupt()):
                with self.subTest(drawing.__name__, problem=type(problem).__name__):
                    real, lines = csv.writer, []

                    def stops(handle, *args, **kwargs):
                        writer = real(handle, *args, **kwargs)

                        class Stops:
                            def writerow(self, row):
                                writer.writerow(row)

                            def writerows(self, rows):
                                writer.writerow(rows[0])
                                handle.flush()
                                lines.append(Path(handle.name).read_text())
                                raise problem

                        return Stops()

                    with mock.patch("steps.rarefaction.csv.writer", side_effect=stops), \
                            self.assertRaises(type(problem)):
                        self.draw(drawing, gene_counts=[2], trials_per_count=3)
                    self.assertEqual(len(lines[0].splitlines()), 2)  # it had written the names and one subset
                    self.assertEqual(self.manifest.read_text(), earlier)
                    self.assertEqual([path.name for path in self.folder.glob("rarefaction_genes.csv*")],
                                     ["rarefaction_genes.csv"])
        self.manifest.unlink()
        with mock.patch("steps.rarefaction.os.replace", side_effect=OSError("no")), self.assertRaises(OSError):
            self.draw(gene_counts=[1], trials_per_count=2)
        self.assertEqual(list(self.folder.glob("rarefaction_genes.csv*")), [])  # a first write that fails: no list

    def test_a_fasta_per_replicate_says_how_much_it_is_about_to_write(self):
        # With a tree per replicate every subset is a copy of its genes for every genome. The default gene
        # numbers and replicates make that many times the alignment, and it is said before it is written.
        said = io.StringIO()
        with contextlib.redirect_stdout(said):
            create_rarefaction_fastas(input_fasta=str(self.alignment), output_folder=str(self.inputs),
                                      gene_header=str(self.header), manifest_path=str(self.manifest),
                                      gene_counts=[1, 2], trials_per_count=3)
        lines = said.getvalue().splitlines()
        (told,) = [line for line in lines if line.startswith("Writing ")]
        self.assertEqual(told, "Writing 7 FASTA files, under 1 MB in all (fewer replicates or gene numbers make it less).")
        self.assertLess(lines.index(told), len(lines) - 1)  # before the line that says it is done
        self.assertEqual(len(list(self.inputs.glob("*.fasta"))), 7)
        from steps.rarefaction import _size
        self.assertEqual([_size(count) for count in (0, 999_999, 1_000_000, 480_000_000, 480_600_000, 999_400_000,
                                                     999_600_000, 12_052_000_000)],
                         ["under 1 MB", "under 1 MB", "about 1 MB", "about 480 MB", "about 481 MB", "about 999 MB",
                          "about 1.0 GB", "about 12.1 GB"])

    def test_one_file_is_said_as_one_file(self):
        said = io.StringIO()
        with contextlib.redirect_stdout(said):
            create_rarefaction_fastas(input_fasta=str(self.alignment), output_folder=str(self.inputs),
                                      gene_header=str(self.header), manifest_path=str(self.manifest),
                                      gene_counts=[2], trials_per_count=1, include_full=False)
        (told,) = [line for line in said.getvalue().splitlines() if line.startswith("Writing ")]
        self.assertEqual(told, "Writing 1 FASTA file, under 1 MB in all (fewer replicates or gene numbers make it less).")
        self.assertEqual(len(list(self.inputs.glob("*.fasta"))), 1)

    def said_and_written(self, **options):
        """(the line that says what is about to be written, with the number it is given in place of its
        size in words; the sequence letters in the FASTA files that were written)."""
        said = io.StringIO()
        with mock.patch("steps.rarefaction._size", lambda count: f"{count} letters"), \
                contextlib.redirect_stdout(said):
            create_rarefaction_fastas(input_fasta=str(self.alignment), output_folder=str(self.inputs),
                                      gene_header=str(self.header), manifest_path=str(self.manifest),
                                      gene_counts=[1, 2], trials_per_count=3, **options)
        (told,) = [line for line in said.getvalue().splitlines() if line.startswith("Writing ")]
        written = 0
        for path in self.inputs.glob("*.fasta"):
            written += sum(len(line.strip()) for line in path.read_text().splitlines() if not line.startswith(">"))
        return told, written

    def test_the_size_it_says_is_that_of_the_sequences_it_writes(self):
        # Four genomes over three genes, so that the one number cannot stand in for the other.
        with open(self.alignment, "a") as handle:
            handle.write(">c\nACGAACGAACGT\n")
        told, written = self.said_and_written()
        self.assertEqual(written, 4 * (3 * 4 + 3 * 8 + 12))  # 4 genomes x (3 subsets of one gene, 3 of two, the whole)
        self.assertEqual(told, "Writing 7 FASTA files, 192 letters in all (fewer replicates or gene numbers make it less).")

    def test_without_the_whole_core_genome_its_file_is_not_in_the_size(self):
        with open(self.alignment, "a") as handle:
            handle.write(">c\nACGAACGAACGT\n")
        told, written = self.said_and_written(include_full=False)
        self.assertEqual(written, 4 * (3 * 4 + 3 * 8))
        self.assertEqual(told, "Writing 6 FASTA files, 144 letters in all (fewer replicates or gene numbers make it less).")

    def test_a_header_whose_genes_do_not_tile_the_alignment_is_refused(self):
        genes = load_gene_coordinates(self.header)
        check_genes_tile(genes, 12, self.header)  # this one does
        for wrong in (genes, 11), (genes, 13), (genes[1:], 12), (genes[:1] + genes[2:], 12), ([], 12):
            with self.subTest(wrong), self.assertRaisesRegex(ValueError, "do not tile the"):
                check_genes_tile(*wrong, self.header)


class ResultFilesTest(unittest.TestCase):
    """The same rows from a run that gave every replicate its own tree and so kept each as a result file."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        names = self.folder / "names.fasta"
        names.write_text("".join(f">{name}\nA\n" for name in NAMES))
        tree = self.folder / "tree.nwk"
        tree.write_text(TREE)
        steps = FakeEcoSimSteps(by_length)
        steps.prepare(names, tree, self.folder / "base.xml")
        for name, length in (("sim_species_g1_t1", 10), ("sim_species_g1_t2", 12), ("sim_species_g20_t1", 500),
                             ("full_core_genome", 999)):
            project = self.folder / "project.xml"
            project.write_text((self.folder / "base.xml").read_text().replace('length="1"', f'length="{length}"'))
            steps.run("fit", project, self.folder / f"{name}_results.xml")
        (self.folder / "base.xml").unlink()
        (self.folder / "project.xml").unlink()

    def test_each_result_file_is_a_replicate_and_the_full_core_genome_is_its_own_level(self):
        manifest = write_manifest(self.folder / "rarefaction_genes.csv", {1: [10, 12], 20: [500]}, (9, 999))
        rows = rows_from_result_files(self.folder, manifest)
        self.assertEqual([(r["file"], r["level"], r["gene_count"], r["trial"], r["ecotype_count"]) for r in rows],
                         [("full_core_genome", ALL_GENES, 9, 1, 2), ("sim_species_g1_t1", "1", 1, 1, 4),
                          ("sim_species_g1_t2", "1", 1, 2, 4), ("sim_species_g20_t1", "20", 20, 1, 2)])
        self.assertEqual(level_order(rows), ["1", "20", ALL_GENES])
        self.assertEqual({r["method"] for r in rows}, {"ecosim"})

    def test_without_the_manifest_the_full_core_genome_has_no_gene_number(self):
        rows = rows_from_result_files(self.folder)
        self.assertEqual((rows[0]["file"], rows[0]["gene_count"]), ("full_core_genome", None))
        write_counts_table(self.folder / "counts.csv", rows)  # and the table can still be written

    def test_a_folder_without_results_gives_no_rows(self):
        self.assertEqual(rows_from_result_files(self.folder / "missing"), [])

    def test_results_that_all_hold_one_tree_shared_it_and_were_each_fitted(self):
        # As a run from before the replicates were stored left them: EcoSim's own command line for each
        # replicate, all on the full core-genome tree. (The fixture's four results hold the one tree.)
        self.assertEqual({r["fit"] for r in rows_from_result_files(self.folder)}, {"each"})

    def test_results_that_hold_a_tree_each_are_marked_so(self):
        path = self.folder / "sim_species_g1_t2_results.xml"
        path.write_text(path.read_text().replace("(c:0.1,d:0.1)", "(d:0.1,c:0.1)"))
        self.assertEqual({r["fit"] for r in rows_from_result_files(self.folder)}, {OWN_TREE})

    def test_a_result_whose_tree_cannot_be_read_leaves_it_at_a_tree_each(self):
        path = self.folder / "sim_species_g1_t2_results.xml"
        path.write_text(re.sub(r"\s*<tree value=[^>]*>", "", path.read_text()))
        self.assertEqual({r["fit"] for r in rows_from_result_files(self.folder)}, {OWN_TREE})

    def test_a_run_known_to_have_given_each_replicate_its_tree_is_taken_at_its_word(self):
        self.assertEqual({r["fit"] for r in rows_from_result_files(self.folder, own_trees=True)}, {OWN_TREE})
        self.assertEqual({r["fit"] for r in rows_from_result_files(self.folder, own_trees=False)}, {"each"})

    def test_one_result_alone_says_nothing_of_a_shared_tree(self):
        for path in self.folder.glob("sim_species_*"):
            path.unlink()
        self.assertEqual([r["fit"] for r in rows_from_result_files(self.folder)], [OWN_TREE])

    def test_two_results_that_hold_one_tree_are_enough_to_say_they_shared_it(self):
        for name in ("sim_species_g1_t2", "sim_species_g20_t1"):
            (self.folder / f"{name}_results.xml").unlink()
        self.assertEqual([r["fit"] for r in rows_from_result_files(self.folder)], ["each", "each"])

    def test_what_is_known_of_the_trees_goes_before_what_the_results_hold(self):
        def fits(own_trees):
            return {r["fit"] for r in rows_from_result_files(self.folder, own_trees=own_trees)}

        # Left to the results (None), known to be a tree per replicate (True), known to be one tree (False).
        with self.subTest("four results that hold one tree"):
            self.assertEqual((fits(None), fits(True), fits(False)), ({"each"}, {OWN_TREE}, {"each"}))
        path = self.folder / "sim_species_g1_t2_results.xml"
        path.write_text(path.read_text().replace("(c:0.1,d:0.1)", "(d:0.1,c:0.1)"))
        with self.subTest("one of the four holds another tree"):
            self.assertEqual((fits(None), fits(True), fits(False)), ({OWN_TREE}, {OWN_TREE}, {"each"}))
        for path in self.folder.glob("sim_species_*"):
            path.unlink()
        with self.subTest("one result alone"):
            self.assertEqual((fits(None), fits(True), fits(False)), ({OWN_TREE}, {OWN_TREE}, {"each"}))

    def test_a_result_file_of_another_name_is_no_replicate_and_its_tree_says_nothing(self):
        other = (self.folder / FULL_CORE_XML).read_text().replace("(c:0.1,d:0.1)", "(d:0.1,c:0.1)")
        self.assertNotEqual(other, (self.folder / FULL_CORE_XML).read_text())
        (self.folder / "of_another_run_results.xml").write_text(other)
        rows = rows_from_result_files(self.folder)
        self.assertEqual(sorted(r["file"] for r in rows),
                         ["full_core_genome", "sim_species_g1_t1", "sim_species_g1_t2", "sim_species_g20_t1"])
        self.assertEqual({r["fit"] for r in rows}, {"each"})

    def test_a_replicates_alignment_length_is_the_one_the_manifest_states(self):
        manifest = write_manifest(self.folder / "rarefaction_genes.csv", {1: [10, 12], 20: [500]}, (9, 999))
        self.assertEqual([r["alignment_bp"] for r in rows_from_result_files(self.folder, manifest)],
                         [999, 10, 12, 500])
        self.assertEqual([r["alignment_bp"] for r in rows_from_result_files(self.folder)], [None] * 4)


if __name__ == "__main__":
    unittest.main()
