"""Run from the repo root: python -m unittest steps.test_confidence"""
import contextlib
import csv
import io
import json
import tempfile
import unittest
from pathlib import Path

from steps import confidence
from steps.confidence import (assess, write_confidence, clear_confidence, note_confidence, HIGH, MODERATE, LOW,
                              CANNOT_SAY, RECORD, REPORT_MD, NOTES_CSV)
from steps.parsing import FULL_CORE_XML
from steps.rarefaction_counts import write_counts_table, BOOTSTRAP_COLUMNS, COUNTS_TABLE

GENE_COUNTS = (1, 20)
WHOLE_CORE_GENES = 3000


def clades(sizes):
    """[[tip names]] for ecotypes of these sizes."""
    return [[f"e{n}_{i}" for i in range(size)] for n, size in enumerate(sizes, start=1)]


def newick(groups, support=None):
    """The groups as sister clades beside an outgroup; with support, that value on every internal branch."""
    label = "" if support is None else f"{support:.3f}"

    def ladder(names):  # a caterpillar, so that a clade of n tips has n - 2 internal branches of its own
        text = f"{names[0]}:0.010000000"
        for name in names[1:]:
            text = f"({text},{name}:0.010000000){label}:0.010000000"
        return text
    return f"(outgroup:0.500000000,({','.join(ladder(g) for g in groups)}){label}:0.100000000);"


def result_xml(groups, criterion="3", likelihood="0.5", npop=None, ci=None, outgroup="outgroup", hillclimb=True,
               version="2.1.8"):
    npop = len(groups) if npop is None else npop
    low, high = ci if ci is not None else (npop, npop + 1)
    ecotypes = "".join(f'<ecotype number="{n}">' + "".join(f'<member name="{m}"/>' for m in group) + "</ecotype>"
                       for n, group in enumerate(groups, start=1))
    fit = (f'<hillclimb><result npop="{npop}" omega="0.1" sigma="0.2" likelihood="{likelihood}"/></hillclimb>'
           f'<npopCI><lower value="{low}"/><upper value="{high}"/></npopCI>') if hillclimb else ""
    tree = newick(groups).replace("outgroup", outgroup)
    return (f'<ecosim type="savefile" version="{version}"><criterion value="{criterion}"/>'
            f'<phylogeny size="{sum(map(len, groups)) + 1}" length="1000000"><outgroup value="{outgroup}"/>'
            f'<tree value="{tree}"/></phylogeny>{fit}'
            f"<demarcation><ecotypes>{ecotypes}</ecotypes></demarcation></ecosim>")


def counts_rows(n_full, draw_counts, top_counts, mode, fit, draw_fit):
    """The rows of rarefaction_counts.csv (steps/rarefaction_counts.COUNT_COLUMNS) as step 9 writes them.
    mode "picked": step 8 on the one tree, the species' result one of the whole core genome's runs (the first,
    marked chosen); "own_tree": --per-replicate-trees, the full core genome run one row of its own;
    "unknown": a table whose fit column says nothing."""
    fit = {"picked": fit or "each", "own_tree": "own_tree", "unknown": ""}[mode]
    rows = []
    for g in GENE_COUNTS:
        for trial, count in enumerate(draw_counts, start=1):
            rows.append({"method": "ecosim", "level": str(g), "gene_count": g, "trial": trial,
                         "file": f"sim_species_g{g}_t{trial}", "alignment_bp": 900 * g, "ecotype_count": count,
                         "criterion": "1.50x", "likelihood": 0.5, "fit_ok": draw_fit, "fit": fit,
                         "chosen": False if mode == "picked" else None})
    for trial, count in enumerate(top_counts if mode == "picked" else [n_full], start=1):
        rows.append({"method": "ecosim", "level": "all", "gene_count": WHOLE_CORE_GENES, "trial": trial,
                     "file": f"full_core_genome_t{trial}" if mode == "picked" else "full_core_genome",
                     "alignment_bp": 900 * WHOLE_CORE_GENES, "ecotype_count": count, "criterion": "1.50x",
                     "likelihood": 0.5, "fit_ok": draw_fit if trial > 1 else True, "fit": fit,
                     "chosen": trial == 1 if mode == "picked" else None})
    rows.append({"method": "med", "level": "20", "gene_count": 20, "trial": 1, "file": "sim_species_g20_t1",
                 "ecotype_count": 99})  # another method's count: not EcoSim's
    return rows


def make_run(folder, sizes=(15, 15, 15, 15), draw_counts=None, top_counts=None, shares=None, support=0.95,
             outcomes=False, draw_fit=True, tables=True, mode="picked", fit=None, bootstrap=None, **xml):
    """An EcoSim output folder as steps 8 and 9 leave it. draw_counts: the ecotype counts of the runs at each
    drawn gene number, top_counts those of the whole core genome's runs in mode "picked" (default: the
    result's count every time; the first is the result). shares: {ecotype: (exact, split, lumped)} at every
    gene number in ecotype_support.csv (default: always exact); the split and lumped columns are written only
    with outcomes (a table of an earlier local step 9). bootstrap: {ecotype: runs as one ecotype} of 100 runs
    of 500 genes, for ecotype_bootstrap.csv."""
    folder.mkdir(parents=True, exist_ok=True)
    groups = clades(sizes)
    (folder / FULL_CORE_XML).write_text(result_xml(groups, **xml))
    if support is not None:
        (folder / "full_core_tree_support.nwk").write_text(newick(groups, support))
        with open(folder / "ecotype_tree_support.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["ecotype", "size", "is_clade", "sh_support"])
            for n, group in enumerate(groups, start=1):
                writer.writerow([n, len(group), "" if len(group) == 1 else True, "" if len(group) == 1 else f"{support:.3f}"])
    if not tables:
        return groups
    draw_counts = draw_counts or [len(groups)] * 20
    top_counts = top_counts or [len(groups)] * 20
    write_counts_table(folder / COUNTS_TABLE, counts_rows(len(groups), draw_counts, top_counts, mode, fit, draw_fit))
    # compare_to_full_core's two other tables (steps/parsing.py), in brief: only their presence is read here
    (folder / "rarefaction_comparison.csv").write_text("file,gene_count,trial,ecotype_count\n")
    (folder / "rarefaction_by_gene_count.csv").write_text("gene_count,replicates,modal_ecotypes,modal_replicates\n")
    shares = shares or {}
    levels = [f"g{g}" for g in GENE_COUNTS] + (["all"] if mode == "picked" else [])
    with open(folder / "ecotype_support.csv", "w", newline="") as f:
        writer = csv.writer(f)
        kinds = ("split", "lumped", "mixed", "pieces") if outcomes else ()
        writer.writerow(["ecotype", "size"] + [f"support_{level}" for level in levels]
                        + [f"{kind}_g{g}" for kind in kinds for g in GENE_COUNTS] + ["members"])
        for n, group in enumerate(groups, start=1):
            exact, split, lumped = shares.get(n, (1.0, 0.0, 0.0))
            values = {"split": split, "lumped": lumped, "mixed": 0.0, "pieces": 3 if split else ""}
            writer.writerow([n, len(group)] + [exact for _ in levels]
                            + [values[kind] for kind in kinds for _ in GENE_COUNTS] + [";".join(group)])
    if bootstrap is not None:
        with open(folder / "ecotype_bootstrap.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(BOOTSTRAP_COLUMNS)
            for n, group in enumerate(groups, start=1):
                runs = bootstrap.get(n, 100)
                writer.writerow([";".join(sorted(group)), len(group), runs, 100, f"{runs / 100:.4f}", 500, True])
            writer.writerow(["e1_0;e1_1", 2, 40, 100, "0.4000", 500, False])  # a group that is no ecotype of the result
    return groups


def read_rows(path):
    with open(path, newline="") as f:
        return list(csv.reader(f))


def repeat_run(folder, groups, name="whole_tree_r2"):
    (folder / "subtree_ecosim").mkdir(exist_ok=True)
    (folder / "subtree_ecosim" / f"{name}_results.xml").write_text(result_xml(groups))


class Case(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name) / "Species_name"
        self.folder = self.base / "ecosim_output_core_gene_alignment"

    def good_run(self, **options):
        """A run no rule lowers: with enough whole-tree repeats (MIN_REPEATS runs in all) that agree."""
        groups = make_run(self.folder, **options)
        for number in range(2, confidence.MIN_REPEATS + 1):
            repeat_run(self.folder, groups, name=f"whole_tree_r{number}")
        return groups

    def reasons(self, verdict):
        return " ".join(verdict.reasons)


class RunLevelRulesTest(Case):
    def test_high_needs_every_rule_to_pass(self):
        self.good_run()
        found = assess(self.folder)
        self.assertEqual(found["run"].level, HIGH)
        self.assertEqual(found["run"].reasons, [])
        self.assertIn("EcoSim fitted at its starting tolerance (1.50x, likelihood 0.5)", found["run"].favour)
        self.assertIn("5 times on identical input (4, 4, 4, 4 and 4 ecotypes; adjusted Rand index between them 1.00)",
                      " ".join(found["run"].favour))

    def test_the_result_is_one_of_the_whole_core_genome_runs_picked_among_the_modal_ones(self):
        make_run(self.folder)  # no --subtree-ecosim repeats: the whole core genome's runs are repeats themselves
        found = assess(self.folder)
        self.assertEqual(found["run"].level, HIGH)
        self.assertIn("the ecotypes shown are those of one rarefaction run, picked at random among the 20 of 20 runs "
                      "of the whole core genome (3,000 genes) (runs on identical input) that found the modal number "
                      "of ecotypes (4)", found["run"].favour)
        self.assertNotIn("single EcoSim run", self.reasons(found["run"]))
        self.assertEqual(found["facts"]["draws"]["n"], 60)  # the whole core genome's runs counted, MED's not

    def test_a_mode_found_by_fewer_than_half_the_runs_is_moderate(self):
        make_run(self.folder, top_counts=[4] * 8 + [5] * 6 + [6] * 6)
        run = assess(self.folder)["run"]
        self.assertEqual(run.level, MODERATE)
        self.assertIn("picked at random among the 8 of 20 runs", self.reasons(run))
        self.assertIn("fewer than half the runs found that number (they ranged from 4 to 6)", self.reasons(run))
        self.assertEqual(len(run.reasons), 1)  # the mode is 4 at every gene number

    def test_a_mode_that_differs_between_gene_numbers_is_moderate(self):
        make_run(self.folder, draw_counts=[2] * 20)
        run = assess(self.folder)["run"]
        self.assertEqual(run.level, MODERATE)
        self.assertIn("the modal number of ecotypes has not settled across the gene numbers (2 at 1 gene, 2 at 20 "
                      "genes, 4 at the whole core genome)", self.reasons(run))

    def test_runs_that_share_one_fit_are_not_independent(self):
        self.good_run(fit="once")
        found = assess(self.folder)
        self.assertEqual(found["run"].level, MODERATE)
        self.assertIn("the 60 rarefaction runs share one fit (--rarefaction-fit once)", self.reasons(found["run"]))
        self.assertIn("they are not fits of their own", self.reasons(found["rarefaction"]))
        self.assertTrue(all(e["level"] == MODERATE for e in found["ecotypes"]))
        self.assertIn("No higher than moderate because the rarefaction runs share one fit", found["ecotypes"][0]["note"])

    def test_two_runs_that_agree_are_too_few_to_be_high(self):
        # --subtree-ecosim's default is one repeat: on real data two runs can agree and the next ones not.
        repeat_run(self.folder, make_run(self.folder))
        run = assess(self.folder)["run"]
        self.assertEqual(run.level, MODERATE)
        self.assertEqual(len(run.reasons), 1)
        self.assertIn("they agree, but 2 runs are too few", run.reasons[0])
        self.assertEqual(run.short(), "only 2 EcoSim runs, which agree")

    def test_a_zero_width_npop_interval_is_not_precision(self):
        make_run(self.folder, npop=7, ci=(7, 7))  # one run: no repeat's interval to set beside it
        run = assess(self.folder)["run"]
        self.assertEqual(run.level, MODERATE)
        self.assertIn("An interval of zero width is not precision", self.reasons(run))
        self.assertIn("It does not contain the 4 ecotypes demarcated", self.reasons(run))
        self.assertNotIn("npop", " ".join(run.favour))

    def test_npop_intervals_that_differ_between_repeats_are_judged_together(self):
        groups = self.good_run(ci=(4, 5))
        self.assertEqual(assess(self.folder)["run"].level, HIGH)
        (self.folder / "subtree_ecosim" / "whole_tree_r2_results.xml").write_text(result_xml(groups, ci=(2, 44)))
        run = assess(self.folder)["run"]
        self.assertEqual(run.level, LOW)
        self.assertIn("differed between the 5 whole-tree runs on identical input (4 to 5, 2 to 44, 4 to 5, 4 to 5 and "
                      "4 to 5), 2 to 44 taken together", self.reasons(run))

    def test_a_narrow_npop_interval_is_listed_with_its_caveat(self):
        self.good_run(ci=(4, 5))
        self.assertIn("a narrow interval was not taken as evidence for the count", " ".join(assess(self.folder)["run"].favour))

    def test_a_single_run_is_moderate_at_best(self):
        make_run(self.folder, mode="own_tree")  # a full core genome run of its own, and no repeat of it
        run = assess(self.folder)["run"]
        self.assertEqual(run.level, MODERATE)
        self.assertEqual(len(run.reasons), 1)
        self.assertIn("single EcoSim run", run.reasons[0])
        self.assertIn("no repeat was made here", run.reasons[0])

    def test_failed_fit_is_low(self):
        self.good_run(likelihood="-0.0000", criterion="1")
        run = assess(self.folder)["run"]
        self.assertEqual(run.level, LOW)
        self.assertIn("fit of the full-core run failed (likelihood 0 at the 5.00x tolerance)", run.reasons[0])

    def test_a_result_without_a_hill_climb_is_a_failed_fit(self):
        self.good_run(hillclimb=False)
        self.assertEqual(assess(self.folder)["run"].level, LOW)

    def test_fit_found_only_at_a_looser_tolerance_is_moderate(self):
        for criterion, label in (("2", "2.00x"), ("1", "5.00x, the loosest it has")):
            self.good_run(criterion=criterion)
            run = assess(self.folder)["run"]
            self.assertEqual(run.level, MODERATE)
            self.assertIn(f"loosening its tolerance from 1.50x to {label}", self.reasons(run))

    def test_npop_interval_is_judged_against_the_ecotype_count(self):
        for ci, level in (((4, 6), HIGH), ((3, 6), MODERATE), ((2, 11), LOW)):  # widths 0.5, 0.75 and 2.25 x 4
            self.good_run(ci=ci)
            run = assess(self.folder)["run"]
            self.assertEqual(run.level, level, ci)
            if level != HIGH:
                self.assertIn(f"(npop) is {ci[0]} to {ci[1]}; the run demarcated 4", self.reasons(run))

    def test_full_core_run_outside_its_own_sample_runs_is_low(self):
        # --per-replicate-trees: the full core genome run is one of its own, set beside the sample runs
        self.good_run(draw_counts=[9] * 20, mode="own_tree")
        found = assess(self.folder)
        self.assertEqual(found["run"].level, LOW)
        self.assertIn("40 of this run's 40 sample runs gave more ecotypes than the full-core run's 4 "
                      "(median 9, range 9 to 9): the full-core cut is unusually coarse", self.reasons(found["run"]))
        self.assertEqual(found["rarefaction"].level, LOW)
        self.good_run(sizes=(10,) * 6, draw_counts=[3] * 20, mode="own_tree")
        self.assertIn("unusually fine", self.reasons(assess(self.folder)["run"]))

    def test_sample_runs_that_range_widely_make_it_moderate(self):
        self.good_run(draw_counts=[3, 4, 4, 4, 4, 6] * 4, mode="own_tree")  # 4 is inside, but 3 to 6 is over half of 4
        run = assess(self.folder)["run"]
        self.assertEqual(run.level, MODERATE)
        self.assertIn("ranged from 3 to 6 across this run's 48 sample runs", self.reasons(run))

    def test_too_few_sample_runs_do_not_call_the_full_core_run_an_outlier(self):
        self.good_run(draw_counts=[5] * 4, mode="own_tree")  # 8 runs in all
        self.assertEqual(assess(self.folder)["run"].level, HIGH)

    def test_repeats_that_disagree_are_low(self):
        groups = make_run(self.folder)
        repeat_run(self.folder, [g[:5] for g in groups] + [g[5:10] for g in groups] + [g[10:] for g in groups])
        run = assess(self.folder)["run"]
        self.assertEqual(run.level, LOW)
        self.assertIn("(4 and 12 ecotypes;", self.reasons(run))
        self.assertIn("not reproducible from run to run", self.reasons(run))

    def test_few_unique_sequences(self):
        for sizes, level in (((10, 10, 10, 10), MODERATE), ((4, 4, 4, 4), LOW)):
            self.good_run(sizes=sizes)
            run = assess(self.folder)["run"]
            self.assertEqual(run.level, level)
            self.assertIn(f"only {sum(sizes)} unique sequences went into EcoSim", self.reasons(run))

    def test_a_root_that_is_not_a_downloaded_outgroup_is_moderate(self):
        self.good_run(outgroup="GCA_000000001.1")
        run = assess(self.folder)["run"]
        self.assertEqual(run.level, MODERATE)
        self.assertIn("rooted on GCA_000000001.1, a sequence of the alignment itself", self.reasons(run))

    def test_small_core_genome_is_moderate(self):
        self.good_run()
        (self.base / "pangenome").mkdir()
        (self.base / "pangenome" / "summary_statistics.txt").write_text(
            "Core genes\t(99% <= strains <= 100%)\t300\nSoft core genes\t(95% <= strains < 99%)\t20\n")
        found = assess(self.folder)
        self.assertEqual(found["run"].level, MODERATE)
        self.assertIn("small core genome: 320 core genes, fewer than 1,000", self.reasons(found["run"]))
        self.assertEqual(found["tree"].level, MODERATE)

    def test_no_full_core_result_is_judged_as_a_replicate_and_gets_no_ecotype_notes(self):
        self.folder.mkdir(parents=True)
        (self.folder / "sim_species_g20_t1_results.xml").write_text(result_xml(clades((15, 15, 15, 15))))
        found = assess(self.folder)
        self.assertEqual(found["run"].level, MODERATE)
        self.assertIn("there is no full core genome result", self.reasons(found["run"]))
        self.assertEqual(found["ecotypes"], [])
        self.assertEqual(found["rarefaction"].level, CANNOT_SAY)
        self.assertEqual(found["tree"].level, CANNOT_SAY)

    def test_without_the_full_core_genome_the_chosen_replicate_is_the_result(self):
        # --no-full-core on the one tree: the result is the chosen replicate of the largest drawn gene number
        self.folder.mkdir(parents=True)
        rows = [r for r in counts_rows(4, [4] * 20, [], "picked", None, True) if r["level"] != "all"]
        for row in rows:
            row["chosen"] = row["file"] == "sim_species_g20_t3"
        write_counts_table(self.folder / COUNTS_TABLE, rows)
        (self.folder / "sim_species_g20_t3_results.xml").write_text(result_xml(clades((15, 15, 15, 15))))
        (self.folder / "sim_species_g1_t9_results.xml").write_text(result_xml(clades((60,))))  # not the result
        found = assess(self.folder)
        self.assertEqual(found["facts"]["reference"], "sim_species_g20_t3_results.xml")
        self.assertIn("there is no full core genome result", self.reasons(found["run"]))
        self.assertIn("picked at random among the 20 of 20 runs of 20 genes that found the modal number",
                      " ".join(found["run"].favour))
        self.assertEqual(found["rarefaction"].level, MODERATE)
        report = write_confidence(self.folder).read_text()
        self.assertIn("- `sim_species_g20_t3_results.xml`: the species' result (there is no full core genome result)",
                      report)


class TreeAndRarefactionRulesTest(Case):
    def test_tree_levels_follow_the_share_of_supported_branches(self):
        for support, level in ((0.95, HIGH), (0.8, MODERATE), (0.5, LOW)):
            make_run(self.folder, support=support)
            tree = assess(self.folder)["tree"]
            self.assertEqual(tree.level, level)
            self.assertIn("SH-like local support", " ".join(tree.reasons or tree.favour))

    def test_no_support_tree_cannot_be_judged(self):
        make_run(self.folder, support=None)
        tree = assess(self.folder)["tree"]
        self.assertEqual(tree.level, CANNOT_SAY)
        self.assertIn("full_core_tree_support.nwk", tree.reasons[0])

    def test_runs_on_the_one_tree_cap_the_support_values_at_moderate(self):
        make_run(self.folder)
        rarefaction = assess(self.folder)["rarefaction"]
        self.assertEqual(rarefaction.level, MODERATE)
        self.assertEqual(len(rarefaction.reasons), 1)
        self.assertIn("every run was made on the one full core-genome tree, and EcoSim takes from a gene subset only "
                      "its sequence length", self.reasons(rarefaction))
        self.assertEqual(rarefaction.short(), "samples share one tree")

    def test_failed_fits_among_the_runs_on_the_one_tree_lower_it(self):
        make_run(self.folder, draw_fit=False)
        rarefaction = assess(self.folder)["rarefaction"]
        self.assertEqual(rarefaction.level, LOW)
        self.assertIn("59 of the 60 rarefaction runs found no fit", self.reasons(rarefaction))

    def test_few_runs_per_gene_number(self):
        make_run(self.folder, draw_counts=[4] * 5)
        rarefaction = assess(self.folder)["rarefaction"]
        self.assertIn("fewer than 10 runs at 1 gene and 20 genes, too few for a mode", self.reasons(rarefaction))

    def test_sample_runs_with_their_own_trees_can_be_high(self):
        make_run(self.folder, mode="own_tree")
        self.assertEqual(assess(self.folder)["rarefaction"].level, HIGH)

    def test_failed_sample_fits_lower_it(self):
        make_run(self.folder, mode="own_tree", draw_fit=False)
        rarefaction = assess(self.folder)["rarefaction"]
        self.assertEqual(rarefaction.level, LOW)
        self.assertIn("40 of the 40 sample runs found no fit", self.reasons(rarefaction))

    def test_a_small_gene_pool_matters_when_samples_have_their_own_trees(self):
        make_run(self.folder, mode="own_tree")
        (self.folder / "rarefaction_genes.csv").write_text(
            "file,gene_count,trial,alignment_bp,genes,sampled_from\nsim_species_g20_t1,20,1,900,a.aln,60\n")
        rarefaction = assess(self.folder)["rarefaction"]
        self.assertEqual(rarefaction.level, MODERATE)
        self.assertIn("samples of 20 genes each take over 25% of the 60 genes that could be drawn", self.reasons(rarefaction))

    def test_tables_that_do_not_say_whether_the_tree_was_shared(self):
        make_run(self.folder, mode="unknown")
        self.assertIn("nothing in the folder records whether the sample runs shared",
                      self.reasons(assess(self.folder)["rarefaction"]))
        self.base.joinpath("run_parameters.json").write_text(json.dumps({"shared_tree": None, "start_step": 1}))
        self.assertIn("per the run's settings", self.reasons(assess(self.folder)["rarefaction"]))

    def test_failed_reference_fit_makes_the_support_values_low(self):
        make_run(self.folder, likelihood="0", mode="own_tree")
        self.assertEqual(assess(self.folder)["rarefaction"].level, LOW)


class EcotypeRulesTest(Case):
    def note(self, number, **options):
        make_run(self.folder, **options)
        return next(e for e in assess(self.folder)["ecotypes"] if e["number"] == number)

    def test_well_supported_clade_cut_the_same_way_is_high(self):
        eco = self.note(1)
        self.assertEqual(eco["level"], HIGH)
        self.assertEqual(eco["note"], "Ecotype 1 (15 genomes): clade support 0.95 (SH-like, strong); sample runs cut it "
                                      "the same way in 100%. In short: a stable unit in this run's cuts.")

    def test_the_ecotype_bootstrap_is_read_when_step_9_wrote_it(self):
        make_run(self.folder, bootstrap={1: 90, 2: 60, 3: 20})
        ecotypes = {e["number"]: e for e in assess(self.folder)["ecotypes"]}
        self.assertEqual(ecotypes[1]["level"], HIGH)
        self.assertEqual(ecotypes[1]["note"], "Ecotype 1 (15 genomes): clade support 0.95 (SH-like, strong); demarcated "
                                              "as one ecotype in 90 of the 100 runs of 500 genes (90%). In short: the "
                                              "runs of 500 genes nearly always demarcate it.")
        self.assertEqual(ecotypes[2]["level"], MODERATE)
        self.assertIn("demarcated by most runs of 500 genes, not by the rest", ecotypes[2]["note"])
        self.assertEqual(ecotypes[3]["level"], LOW)
        self.assertIn("only 20% of the runs of 500 genes demarcated it", " ".join(ecotypes[3]["reasons"]))
        report = write_confidence(self.folder).read_text()
        self.assertIn("at least 80% of the rarefaction's runs of 500 genes demarcated as one ecotype", report)
        self.assertIn("- `ecotype_bootstrap.csv`: the ecotype bootstrap: for each group of genomes, in how many of the "
                      "rarefaction's runs of 500 genes on the one tree", report)
        self.assertNotIn("with replacement", report)

    def test_the_whole_core_genome_s_other_runs_count_with_the_gene_numbers(self):
        make_run(self.folder, shares={2: (0.7, 0.0, 0.0)})
        facts = assess(self.folder)["facts"]
        self.assertEqual(facts["support"]["2"]["gene_counts"], [1, 20, "all"])
        eco = next(e for e in assess(self.folder)["ecotypes"] if e["number"] == 2)
        self.assertEqual(eco["level"], MODERATE)
        self.assertIn("sample runs cut it the same way in 70%", eco["note"])

    def test_an_ecotype_the_samples_only_split_is_low_and_says_what_holds(self):
        # A support table of an earlier local step 9, with what the other runs did: still read
        eco = self.note(2, shares={2: (0.0, 1.0, 0.0)}, outcomes=True)
        self.assertEqual(eco["level"], LOW)
        self.assertIn("sample runs cut it the same way in 0%, split it into 3 smaller ecotypes in 100%", eco["note"])
        self.assertIn("its genomes stay together and were never grouped with outsiders, but whether it is one ecotype "
                      "or several is unsettled", eco["note"])

    def test_an_ecotype_mostly_merged_and_one_in_between(self):
        eco = self.note(3, shares={3: (0.2, 0.0, 0.8), 4: (0.6, 0.4, 0.0)}, outcomes=True)
        self.assertEqual(eco["level"], LOW)
        self.assertIn("merged it into a larger ecotype in 80%", eco["note"])
        self.assertIn("whether it is distinct from its neighbours is unsettled", eco["note"])
        other = next(e for e in assess(self.folder)["ecotypes"] if e["number"] == 4)
        self.assertEqual(other["level"], MODERATE)
        self.assertIn("kept as drawn by most runs, split by the rest", other["note"])

    def test_clade_support_caps_the_level(self):
        self.assertEqual(self.note(1, support=0.8)["level"], MODERATE)
        eco = self.note(1, support=0.5)
        self.assertEqual(eco["level"], LOW)
        self.assertIn("clade support 0.50 (SH-like, weak)", eco["note"])

    def test_a_single_unique_sequence_is_moderate_at_best(self):
        eco = self.note(5, sizes=(15, 15, 15, 15, 1))
        self.assertEqual(eco["level"], MODERATE)
        self.assertIn("one unique sequence, so it has no branch of its own", eco["note"])

    def test_not_a_clade_is_low(self):
        make_run(self.folder)
        table = self.folder / "ecotype_tree_support.csv"
        table.write_text(table.read_text().replace("1,15,True,0.950", "1,15,False,"))
        eco = assess(self.folder)["ecotypes"][0]
        self.assertEqual(eco["level"], LOW)
        self.assertIn("not a single clade in the tree", eco["note"])

    def test_without_rarefaction_the_cut_is_untested_and_without_anything_it_cannot_be_judged(self):
        eco = self.note(1, tables=False)
        self.assertEqual(eco["level"], MODERATE)
        self.assertIn("no sample runs to say whether another run would cut it the same way", eco["note"])
        (self.folder / "ecotype_tree_support.csv").unlink()
        eco = assess(self.folder)["ecotypes"][0]
        self.assertEqual(eco["level"], CANNOT_SAY)
        self.assertIn("nothing in the folder says how well supported it is", eco["note"])

    def test_support_table_without_the_outcomes(self):
        eco = self.note(1, shares={1: (0.3, 0.7, 0.0)})
        self.assertEqual(eco["level"], LOW)
        self.assertIn("sample runs cut it the same way in 30%. In short: most runs cut it differently", eco["note"])

    def test_rows_of_an_earlier_run_with_other_members_are_not_used(self):
        make_run(self.folder)
        table = self.folder / "ecotype_support.csv"
        table.write_text(table.read_text().replace("e1_0;", "other;"))
        eco = assess(self.folder)["ecotypes"][0]
        self.assertIn("no sample runs to say", eco["note"])

    def test_failed_full_core_fit_caps_every_ecotype(self):
        make_run(self.folder, likelihood="0")
        ecotypes = assess(self.folder)["ecotypes"]
        self.assertEqual({e["level"] for e in ecotypes}, {MODERATE})
        for eco in ecotypes:  # nothing else in the line would explain the level
            self.assertTrue(eco["note"].endswith("In short: a stable unit in this run's cuts. No higher than moderate "
                                                 "because the full-core EcoSim fit that drew it failed."), eco["note"])

    def test_an_ecotype_kept_by_exactly_half_the_runs_is_not_said_to_be_kept_by_most(self):
        eco = self.note(2, shares={2: (0.5, 0.5, 0.0)})
        self.assertEqual(eco["level"], MODERATE)
        self.assertIn("kept as drawn by about half the runs, cut differently by the rest", eco["note"])
        self.assertNotIn("No higher than", eco["note"])  # the fit did not fail: the line already shows why

    def test_clones_are_counted_as_genomes(self):
        make_run(self.folder)
        (self.folder / "clone_groups.csv").write_text(
            "representative,member,group_size\ne1_0,e1_0,3\ne1_0,x1,3\ne1_0,x2,3\n")
        self.assertIn("Ecotype 1 (17 genomes, 15 unique):", assess(self.folder)["ecotypes"][0]["note"])


class NicheRulesTest(Case):
    def write_labels(self, groups, known):
        """known: share of the genomes with a niche label."""
        tips = [t for group in groups for t in group]
        with open(self.folder / "genome_metadata.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["accession", "ecotype", "host", "niche", "country", "year"])
            for i, tip in enumerate(tips):
                writer.writerow([tip, 1, "human", "water" if i < known * len(tips) else "unknown", "USA", "2020"])
        (self.folder / "ecotype_niche_association.csv").write_text(
            "variable,ecotype_file,genomes_with_data,ecotypes,categories,chi2,cramers_v,permutation_p\n"
            f"niche,{FULL_CORE_XML},{int(known * len(tips))},4,2,10,0.5,0.01\n")

    def entry(self, found, name):
        return next(e for e in found["files"] if any(p.name == name for p in e["paths"]))

    def test_levels_follow_the_share_of_labelled_genomes(self):
        groups = self.good_run()
        for known, level, text in ((1.0, MODERATE, "not checked by hand"), (0.6, MODERATE, "(60%): under 70%"),
                                   (0.3, LOW, "(30%): under 50%")):
            self.write_labels(groups, known)
            verdict = self.entry(assess(self.folder), "ecotype_niche_association.csv")["verdict"]
            self.assertEqual(verdict.level, level, known)
            self.assertIn(text, self.reasons(verdict))

    def test_a_thin_table_is_said_to_inflate_cramers_v(self):
        groups = self.good_run()
        self.write_labels(groups, 0.5)  # 30 genomes over 4 x 2 cells
        verdict = self.entry(assess(self.folder), "ecotype_niche_association.csv")["verdict"]
        self.assertIn("niche: 30 labelled genomes over 4 ecotypes x 2 categories, 3.8 per cell", self.reasons(verdict))

    def test_niche_tables_are_no_better_than_the_ecotypes(self):
        groups = make_run(self.folder, likelihood="0")
        self.write_labels(groups, 1.0)
        verdict = self.entry(assess(self.folder), "ecotype_niche_association.csv")["verdict"]
        self.assertEqual(verdict.level, LOW)
        self.assertIn("the ecotypes being compared are themselves low confidence", verdict.reasons[0])

    def test_tables_without_the_labels_cannot_be_judged(self):
        self.good_run()
        (self.folder / "habitat_tree_summary.md").write_text("x")
        found = assess(self.folder)
        self.assertEqual(self.entry(found, "habitat_tree_summary.md")["verdict"].level, CANNOT_SAY)
        self.assertIn("whether the ecotypes differ in habitat (no --niche labels in the folder)", found["not_assessed"])


class MissingFilesTest(Case):
    def test_an_empty_folder_says_cannot_say_and_still_writes_its_files(self):
        self.folder.mkdir(parents=True)
        found = assess(self.folder)
        for part in ("run", "tree", "rarefaction"):
            self.assertEqual(found[part].level, CANNOT_SAY, part)
        self.assertEqual(found["ecotypes"], [])
        report = write_confidence(self.folder).read_text()
        self.assertIn("**The ecotypes as drawn: cannot say.** No EcoSim result with ecotypes was found", report)
        self.assertIn("Nothing can be said about the ecotypes from this folder as it is.", report)

    def membership_only(self, summary):
        """The folder without the result XML: its ecotypes from ecotype_membership.csv, its fit from summary."""
        groups = make_run(self.folder, mode="own_tree")
        (self.folder / FULL_CORE_XML).unlink()
        with open(self.folder / "ecotype_membership.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["file", "gene_count", "trial", "ecotype", "ecotype_size", "taxon", "representative"])
            for n, group in enumerate(groups, start=1):
                writer.writerows([FULL_CORE_XML, "full", "", n, len(group), tip, tip] for tip in group)
        (self.folder / "ecotype_summary.csv").write_text(summary)

    def test_without_the_xml_the_tables_are_used(self):
        self.membership_only("file,ecotype_count,npop,npop_ci_lower,npop_ci_upper,criterion,likelihood,fit_ok\n"
                             f"{FULL_CORE_XML},4,4,4,5,1.50x,0.5,True\n")
        found = assess(self.folder)
        self.assertEqual(found["run"].level, MODERATE)  # everything passes but the single run
        self.assertEqual(len(found["run"].reasons), 1)
        self.assertEqual([e["level"] for e in found["ecotypes"]], [HIGH] * 4)

    def test_an_old_summary_without_the_fit_columns_cannot_say_how_well_ecosim_fitted(self):
        self.membership_only(f"file,ecotype_count,npop\n{FULL_CORE_XML},4,4\n")
        run = assess(self.folder)["run"]
        self.assertEqual(run.level, CANNOT_SAY)
        self.assertIn("how well EcoSim fitted is not recorded here", run.reasons[0])

    def test_unreadable_tables_do_not_stop_the_assessment(self):
        make_run(self.folder)
        (self.folder / COUNTS_TABLE).write_bytes(b"\xff\xfe\x00not a table")
        (self.folder / "ecotype_support.csv").write_text("")
        (self.folder / "full_core_tree_support.nwk").write_text("not a tree")
        (self.base / "run_parameters.json").write_text("{broken")
        found = assess(self.folder)
        self.assertEqual(found["rarefaction"].level, CANNOT_SAY)
        self.assertEqual(found["tree"].level, CANNOT_SAY)
        self.assertEqual(found["run"].level, MODERATE)

    def test_what_was_not_assessed_is_said(self):
        make_run(self.folder)
        self.base.joinpath("run_parameters.json").write_text(json.dumps({"mask_recombination": False}))
        missing = " | ".join(assess(self.folder)["not_assessed"])
        for text in ("no repeat was made", "recombination: it was not masked", "how well the genomes represent the species",
                     "whether different sets of genes give the same ecotypes", "no --niche labels"):
            self.assertIn(text, missing)


class WrittenFilesTest(Case):
    def test_report_has_the_run_then_the_files_then_the_ecotypes(self):
        self.good_run(shares={2: (0.0, 1.0, 0.0)})
        report = write_confidence(self.folder).read_text()
        self.assertEqual(report.splitlines()[0], "# How far to trust these results: Species name")
        order = [report.index(text) for text in ("## In brief", "- **The ecotypes as drawn (4): high** (no rule lowered it).",
                                                 "- **The tree: high**", "- **The rarefaction support values: moderate** "
                                                 "(samples share one tree).", "Of the 4 ecotypes, 3 are high",
                                                 "## The run as a whole", "**The ecotypes as drawn (4 ecotypes",
                                                 "**The tree (which genomes group together): high.**",
                                                 "**The rarefaction support values (what the sample runs did",
                                                 "**Not assessed by this run:**", "## Each output file",
                                                 f"- `{FULL_CORE_XML}`:", "## Each ecotype", "- **low**. Ecotype 2 (15 genomes)")]
        self.assertEqual(order, sorted(order))
        # SH-like support is never presented as bootstrap.
        self.assertIn("SH-like local support values, not bootstrap percentages", report)
        self.assertNotRegex(report, r"bootstrap support|\d+% bootstrap")
        self.assertIn("`ecotype_support.csv`, `rarefaction_by_gene_count.csv`, `rarefaction_comparison.csv`", report)
        self.assertIn(f"- `{FULL_CORE_XML}`: EcoSim's result for the full core genome: the ecotypes every table and "
                      "figure shows. **high**, as for the ecotypes as drawn above (no rule lowered it). One of the 20 "
                      "runs of the whole core genome (3,000 genes) on the one tree, picked at random", report)
        self.assertIn(f"- `{COUNTS_TABLE}`: the rarefaction: the number of ecotypes of every replicate", report)

    def test_the_rarefaction_figures_get_their_entry_and_are_no_sample_figures(self):
        make_run(self.folder)
        plots = self.folder / "ecotype_plots"
        plots.mkdir()
        for name in ("rarefaction_ecotype_counts.png", "rarefaction_ecotype_counts_med.png"):
            (plots / name).write_bytes(b"")
        (plots / "full_core_genome_results_pie.png").write_bytes(b"")
        report = write_confidence(self.folder).read_text()
        self.assertIn("- `ecotype_plots/rarefaction_ecotype_counts.png`, `ecotype_plots/rarefaction_ecotype_counts_med.png`: "
                      "the rarefaction figure", report)
        self.assertNotIn("figures of single rarefaction samples", report)
        self.assertNotIn("rarefaction.png", report)

    def test_notes_csv_has_a_row_per_judgement_file_and_ecotype(self):
        self.good_run()
        (self.base / "run_parameters.json").write_text(json.dumps({"species": "Species name"}))
        write_confidence(self.folder)
        with open(self.folder / NOTES_CSV, newline="") as f:
            reader = csv.DictReader(f)
            self.assertEqual(tuple(reader.fieldnames), ("item", "kind", "level", "reasons", "note"))
            rows = list(reader)
        by_item = {row["item"]: row for row in rows}
        self.assertEqual([row["item"] for row in rows[:4]],
                         ["ecotypes as drawn", "tree", "rarefaction support", "not assessed"])
        self.assertEqual(by_item["ecotypes as drawn"]["level"], HIGH)
        self.assertEqual((by_item[FULL_CORE_XML]["kind"], by_item[FULL_CORE_XML]["level"]), ("file", HIGH))
        self.assertEqual(by_item["ecotype_support.csv"]["level"], MODERATE)
        self.assertEqual(by_item[COUNTS_TABLE]["level"], MODERATE)
        self.assertEqual(by_item["../run_parameters.json"]["level"], RECORD)
        self.assertEqual([row["item"] for row in rows if row["kind"] == "ecotype"], [f"ecotype {n}" for n in range(1, 5)])
        self.assertTrue(all(row["level"] in (*confidence.LEVELS, RECORD) for row in rows))
        self.assertIn("Ecotype 1 (15 genomes)", by_item["ecotype 1"]["note"])

    def test_per_ecotype_tables_get_the_two_columns_and_keep_the_rest(self):
        make_run(self.folder, shares={2: (0.0, 1.0, 0.0)})
        before = {name: read_rows(self.folder / name) for name in confidence.ECOTYPE_TABLES}
        write_confidence(self.folder)
        write_confidence(self.folder)  # a second call replaces the columns, it does not add them again
        for name, old in before.items():
            new = read_rows(self.folder / name)
            self.assertEqual(new[0], old[0] + ["confidence", "confidence_note"], name)
            self.assertEqual([row[:len(old[0])] for row in new], old, name)
            self.assertEqual([row[-2] for row in new[1:]], [HIGH, LOW, HIGH, HIGH], name)
            self.assertTrue(new[2][-1].startswith("Ecotype 2 (15 genomes): "), name)

    def test_the_tables_readers_still_read_them(self):
        from steps.visualize_ecotypes import load_rarefaction_support
        from steps.interactive_tree import write_interactive_tree
        make_run(self.folder, shares={2: (0.0, 1.0, 0.0)})
        write_confidence(self.folder)
        loaded = load_rarefaction_support(str(self.folder))
        self.assertEqual(loaded["gene_counts"], [1, 20, "all"])
        self.assertEqual(loaded["support"][2], {1: 0.0, 20: 0.0, "all": 0.0})
        page = write_interactive_tree(self.folder).read_text()
        data = json.loads(page[page.index("const DATA = ") + 13:page.index(";\n", page.index("const DATA = "))])
        row = next(r for r in data["rows"] if r["eco"] == 2)
        self.assertEqual((row["support"], row["sh"]), ([0.0, 0.0, 0.0], "0.950"))
        self.assertEqual(data["gene_counts"], [1, 20, "all"])

    def test_clearing_removes_the_files_and_the_columns(self):
        make_run(self.folder)
        before = {name: (self.folder / name).read_text() for name in confidence.ECOTYPE_TABLES}
        write_confidence(self.folder)
        clear_confidence(self.folder)
        self.assertFalse((self.folder / REPORT_MD).exists())
        self.assertFalse((self.folder / NOTES_CSV).exists())
        for name, text in before.items():
            self.assertEqual((self.folder / name).read_text().replace("\r\n", "\n"), text.replace("\r\n", "\n"), name)
        clear_confidence(self.folder)  # nothing to clear: nothing happens
        clear_confidence(self.folder / "missing")

    def test_a_table_row_of_another_run_gets_blanks_not_another_ecotype_s_note(self):
        make_run(self.folder)
        with open(self.folder / "ecotype_tree_support.csv", "a", newline="") as f:
            f.write("9,2,True,1.000\r\n")
        write_confidence(self.folder)
        rows = read_rows(self.folder / "ecotype_tree_support.csv")
        self.assertEqual(rows[0][-2:], ["confidence", "confidence_note"])
        self.assertEqual((rows[-1][0], rows[-1][-2:]), ("9", ["", ""]))

    def test_the_pipeline_s_call_warns_instead_of_failing(self):
        from unittest import mock
        make_run(self.folder)
        with contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(note_confidence(self.folder), self.folder.resolve() / REPORT_MD)
            self.assertIsNone(note_confidence(self.folder / "missing"))
        self.assertIn("Confidence notes saved to", out.getvalue())
        with mock.patch("steps.confidence.write_confidence", side_effect=RuntimeError("boom")), \
                contextlib.redirect_stderr(io.StringIO()) as err:
            self.assertIsNone(note_confidence(self.folder))
        self.assertIn("could not write CONFIDENCE.md (boom)", err.getvalue())

    def test_figure_captions_never_raise_and_say_nothing_when_they_cannot_assess(self):
        from unittest import mock
        make_run(self.folder)
        captions, reference = confidence.figure_captions(self.folder)
        self.assertEqual(reference, FULL_CORE_XML)
        self.assertEqual(set(captions), {"tree", "pie", "summary", "tracks"})
        with mock.patch("steps.confidence.assess", side_effect=RuntimeError("boom")), \
                contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(confidence.figure_captions(self.folder), ({}, None))
        self.assertEqual(out.getvalue(), "")

    def test_files_the_module_does_not_know_are_named_as_not_judged(self):
        make_run(self.folder)
        (self.folder / "something_new.csv").write_text("a\n")
        report = write_confidence(self.folder).read_text()
        self.assertIn("does not know and did not judge: `something_new.csv`", report)
        self.assertNotIn("`CONFIDENCE.md`", report.split("did not judge")[1])

    def summary_csv(self, rows):
        with open(self.folder / "ecotype_summary.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["file", "ecotype_count", "npop", "npop_ci_lower", "npop_ci_upper", "criterion", "likelihood",
                             "fit_ok"])
            writer.writerows(rows)

    def summary_entry(self):
        report = write_confidence(self.folder).read_text()
        return next(line for line in report.splitlines() if line.startswith("- `ecotype_summary.csv`"))

    def test_the_summary_table_s_entry_says_which_fits_failed(self):
        make_run(self.folder, likelihood="0")
        draw = ["sim_species_g1_t1_results.xml", 4, 4, 4, 5, "1.50x", 0.5, True]
        self.summary_csv([[FULL_CORE_XML, 4, 4, 4, 5, "5.00x", 0, False], draw])
        self.assertIn("1 of its 2 runs has fit_ok False (EcoSim found no fit): it is the full-core run itself, the one "
                      "every table and figure shows; it is in the table like any other.", self.summary_entry())
        self.summary_csv([[FULL_CORE_XML, 4, 4, 4, 5, "5.00x", 0, False], draw[:7] + [False], draw])
        self.assertIn("2 of its 3 runs have fit_ok False (EcoSim found no fit), the full-core run itself among them; "
                      "they are in the table like any other.", self.summary_entry())
        self.summary_csv([[FULL_CORE_XML, 4, 4, 4, 5, "1.50x", 0.5, True], draw[:7] + [False]])
        self.assertIn("1 of its 2 runs has fit_ok False (EcoSim found no fit); it is in the table", self.summary_entry())
        self.summary_csv([[FULL_CORE_XML, 4, 4, 4, 5, "1.50x", 0.5, True], draw[:7] + [""]])
        self.assertIn("1 of its 2 runs have fit_ok True and none has False. 1 row of an EcoSim run state no fit_ok.",
                      self.summary_entry())

    def test_outputs_outside_the_ecosim_folder_get_an_entry(self):
        make_run(self.folder)
        # Step 3 writes the gene-content files into the species folder itself (steps/gene_content_split.py).
        (self.base / "gene_content_note.txt").write_text("Threshold: 0.9\n\nConfidence: low. The grouping changes "
                                                         "between thresholds.\n")
        (self.base / "gene_content_groups.csv").write_text("genome,group\n")
        (self.base / "fastani.tsv").write_text("a\tb\t99\n")
        (self.base / "step_timings.csv").write_text("step,seconds\n")
        (self.folder / "recombination_masking.csv").write_text("genome,blocks\n")
        (self.folder / "gmyc_summary.csv").write_text("a\n")
        (self.folder / "rarefaction_replicates.jsonl.gz").write_bytes(b"")
        (self.folder / "ecotype_plots").mkdir()
        (self.folder / "ecotype_plots" / "sim_species_g1_t1_results_pie.png").write_bytes(b"")
        report = write_confidence(self.folder).read_text()
        for text in ("- `../gene_content_groups.csv`, `../gene_content_note.txt`: grouping of the genomes by gene content, "
                     "from Panaroo's gene table: which genomes stand apart from the main group. **low**: The grouping "
                     "changes between thresholds.",
                     "- `../fastani.tsv`: ", "- `../step_timings.csv`: ",
                     f"- `{COUNTS_TABLE}`, `rarefaction_replicates.jsonl.gz`: the rarefaction",
                     "- `recombination_masking.csv`: the recombination Gubbins predicted and step 4 masked "
                     "(--mask-recombination). **cannot say**",
                     "- `gmyc_summary.csv`: ", "- `ecotype_plots/sim_*` (1 files): figures of single rarefaction samples"):
            self.assertIn(text, report)
        self.assertNotIn("does not know and did not judge", report)

    def test_a_table_row_with_more_cells_than_its_header_does_not_stop_the_report(self):
        make_run(self.folder)
        path = self.folder / "ecotype_support.csv"
        lines = path.read_text().splitlines()
        lines[1] += ",extra,cells"
        path.write_text("\n".join(lines) + "\n")
        found = assess(self.folder)
        self.assertEqual(len(found["ecotypes"]), 4)
        self.assertEqual(found["ecotypes"][0]["level"], HIGH)


class FigureCaptionStateTest(Case):
    def test_a_figure_drawn_without_the_line_is_reported_and_redrawn_on_request(self):
        from steps.visualize_ecotypes import plot_ecotype_pie
        make_run(self.folder, sizes=(3, 2))
        png = self.folder / "ecotype_plots" / "full_core_genome_results_pie.png"
        plot_ecotype_pie(str(self.folder / FULL_CORE_XML), str(png))  # as a run before this module drew it
        self.assertEqual(confidence._png_caption(png), "")
        report = write_confidence(self.folder).read_text()
        self.assertIn("The confidence line printed on full_core_genome_results_pie.png is missing or out of date", report)
        report = write_confidence(self.folder, replot=True).read_text()
        self.assertNotIn("missing or out of date", report)
        self.assertEqual(confidence._png_caption(png), assess(self.folder)["captions"]["pie"])
        self.assertFalse((self.folder / "ecotype_plots" / "full_core_genome_results.png").exists())  # only what was there

    def test_a_line_that_no_longer_matches_the_folder_is_stale(self):
        from steps.visualize_ecotypes import plot_folder
        groups = make_run(self.folder, sizes=(15, 15, 15, 15), mode="own_tree")
        plot_folder(str(self.folder), str(self.folder / "ecotype_plots"), trees=False, summary=False, tracks=False)
        self.assertNotIn("out of date", write_confidence(self.folder).read_text())
        repeat_run(self.folder, groups)  # --subtree-ecosim repeats the run: the level changes
        self.assertIn("missing or out of date", write_confidence(self.folder).read_text())
        self.assertNotIn("missing or out of date", write_confidence(self.folder, replot=True).read_text())


if __name__ == "__main__":
    unittest.main()
