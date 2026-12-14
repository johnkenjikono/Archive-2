"""Run from the repo root: python -m unittest steps.test_gene_content_split"""
import argparse
import csv
import gzip
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pipeline
from steps import gene_content_split as gcs
from steps.test_pipeline import FakeTools, run_main


def write_rtab(path, genomes):
    """genomes: {name: set of gene names}. Written as Panaroo writes its Rtab."""
    names = list(genomes)
    genes = sorted(set().union(*genomes.values()))
    with open(path, "w") as handle:
        handle.write("Gene\t" + "\t".join(names) + "\n")
        for gene in genes:
            handle.write(gene + "\t" + "\t".join("1" if gene in genomes[n] else "0" for n in names) + "\n")
    return path


def genes(prefix, n, start=0):
    return {f"{prefix}{i}" for i in range(start, start + n)}


def two_groups(own=1):
    """Eight genomes with 100 genes in common, and five that carry 60 of those and 40 of their group's.
    own: genes each genome has to itself (accessory genes; a real genome has hundreds)."""
    table = {f"A{i}": genes("core", 100) | genes(f"a{i}_", own) for i in range(8)}
    table.update({f"B{i}": genes("core", 60) | genes("other", 40) | genes(f"b{i}_", own) for i in range(5)})
    return table


def chain(n=6, step=5, size=100):
    """Each genome shares 95% of its genes with the next, 90% with the one after, 85% with the third."""
    return {f"C{i}": genes("g", size, start=i * step) for i in range(n)}


class GroupingTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)

    def analyse(self, table, **settings):
        return gcs.analyse(write_rtab(self.dir / "table.Rtab", table), **settings)

    def test_two_clear_groups_part_by_every_measure(self):
        for measure in gcs.MEASURES:
            with self.subTest(measure=measure):
                groups = self.analyse(two_groups(), measure=measure)["groups"]
                self.assertEqual(groups["main"], [f"A{i}" for i in range(8)])
                self.assertEqual(groups["split_1"], [f"B{i}" for i in range(5)])
                self.assertEqual(list(groups), ["main", "split_1"])

    def test_the_rows_say_what_happens_to_each_group(self):
        table = two_groups()
        table["lone"] = genes("core", 50) | genes("alone", 50)
        rows = {row["genome"]: row for row in self.analyse(table)["rows"]}
        self.assertEqual(rows["A0"]["fate"], "main run")
        self.assertEqual(rows["B0"]["fate"], "own run")
        self.assertEqual(rows["lone"]["fate"], f"not run: fewer than {gcs.MIN_SPLIT_GENOMES} genomes")
        self.assertEqual(rows["B0"]["core_share_of_main"], 0.6)
        self.assertIn("under the threshold 0.9", rows["B0"]["reason"])
        self.assertEqual(rows["A0"]["nearest_overlap"], 0.9901)  # 100 of its 101 genes are in every other A

    def test_the_outgroup_is_not_grouped(self):
        table = two_groups()
        table["outgroup"] = genes("far", 100)
        result = self.analyse(table)
        self.assertNotIn("outgroup", result["genomes"])
        self.assertEqual(len(result["groups"]["main"]), 8)

    def test_a_fragmented_assembly_is_flagged_and_splits_nothing(self):
        table = {f"G{i}": genes("core", 100) | genes(f"acc{i % 3}_", 5) for i in range(10)}
        table["fragment"] = genes("core", 60)
        result = self.analyse(table)
        self.assertEqual(result["low_gene_count"], ["fragment"])
        self.assertEqual(result["groups"], {"main": [f"G{i}" for i in range(10)], "low_quality": ["fragment"]})
        row = next(row for row in result["rows"] if row["genome"] == "fragment")
        self.assertEqual(row["flag"], "low_gene_count")
        self.assertEqual(row["fate"], "not run: likely low-quality assembly")
        self.assertIn("60 genes", row["reason"])

    def test_a_fragment_whose_genes_are_all_shared_stays_in_the_main_group_by_overlap(self):
        # Overlap divides by the smaller genome, so losing genes costs nothing. The flag still says so.
        table = {f"G{i}": genes("core", 100) for i in range(10)}
        table["fragment"] = genes("core", 60)
        result = self.analyse(table, measure="overlap")
        self.assertEqual(list(result["groups"]), ["main"])
        self.assertIn("fragment", result["groups"]["main"])
        self.assertEqual(result["low_gene_count"], ["fragment"])

    def test_a_fragment_does_not_shape_the_groups_of_the_other_genomes(self):
        # Half of each group's genes: by Jaccard it would sit between the two groups and far from both.
        table = two_groups()
        table["fragment"] = genes("core", 30) | genes("other", 20)
        for measure in gcs.MEASURES:
            with self.subTest(measure=measure):
                groups = self.analyse(table, measure=measure)["groups"]
                self.assertEqual(groups["main"], [f"A{i}" for i in range(8)])
                self.assertEqual([g for g in groups["split_1"] if g != "fragment"], [f"B{i}" for i in range(5)])

    def test_everything_above_the_threshold_is_one_group(self):
        table = {f"G{i}": genes("core", 100) | genes(f"acc{i}_", 4) for i in range(9)}
        for measure in ("core", "overlap"):
            with self.subTest(measure=measure):
                result = self.analyse(table, measure=measure)
                self.assertEqual(list(result["groups"]), ["main"])
                self.assertEqual(len(result["groups"]["main"]), 9)
        self.assertEqual(gcs.confidence(self.analyse(table))[0], "high")

    def test_a_chain_is_one_group_by_single_linkage_and_several_by_complete(self):
        single = self.analyse(chain(), measure="overlap", linkage="single")["groups"]
        self.assertEqual(list(single), ["main"])
        complete = self.analyse(chain(), measure="overlap", linkage="complete")["groups"]
        self.assertGreater(len(complete), 1)
        sims, _ = gcs.pairwise(gcs.load_rtab(self.dir / "table.Rtab")[1])
        names = sorted(chain())
        for members in complete.values():  # complete linkage: every pair of a group is at the threshold
            for a in members:
                for b in members:
                    self.assertGreaterEqual(sims["overlap"][names.index(a), names.index(b)], 0.9 - 1e-6)
        average = self.analyse(chain(), measure="overlap", linkage="average")["groups"]
        self.assertGreater(len(average), len(single))

    def test_the_core_measure_ignores_accessory_genes_that_split_pairwise_measures(self):
        # Every genome has the 100 core genes and 30 of its own: pairs share 77% of their genes.
        table = {f"G{i}": genes("core", 100) | genes(f"own{i}_", 30) for i in range(8)}
        self.assertEqual(list(self.analyse(table, measure="core")["groups"]), ["main"])
        self.assertEqual(len(self.analyse(table, measure="overlap")["groups"]), 8)

    def test_a_sample_that_is_mostly_one_clone_does_not_send_the_other_strains_away(self):
        # The clone's genomes share their 30 accessory genes, so their own "core" is 130 genes, of which
        # the other strains carry 77%. The clone carries every core gene of the others.
        table = {f"clone{i}": genes("core", 100) | genes("clade", 30) for i in range(20)}
        table.update({f"strain{i}": genes("core", 100) | genes(f"own{i}_", 30) for i in range(8)})
        self.assertEqual(list(self.analyse(table)["groups"]), ["main"])
        # Too few other strains to have a core of their own: they do leave, and the note says not to trust it.
        for i in range(2, 8):
            del table[f"strain{i}"]
        result = self.analyse(table)
        self.assertEqual(len(result["groups"]["main"]), 20)
        word, why = gcs.confidence(result)
        self.assertEqual(word, "low")
        self.assertIn("mostly one clone", why)

    def test_the_threshold_decides(self):
        table = two_groups()  # the B genomes carry 0.6 of the A core
        self.assertEqual(list(self.analyse(table, threshold=0.5)["groups"]), ["main"])
        self.assertEqual(list(self.analyse(table, threshold=0.9)["groups"]), ["main", "split_1"])

    def test_sensitivity_and_confidence(self):
        result = self.analyse(two_groups(own=20))
        own = {row["threshold"]: row["outside_main"] for row in result["sensitivity"] if row["measure"] == "core"}
        self.assertEqual(own, {0.85: 5, 0.9: 5, 0.95: 5})
        self.assertEqual({row["measure"] for row in result["sensitivity"] if row["threshold"] == 0.9},
                         set(gcs.MEASURES))
        self.assertEqual(gcs.confidence(result)[0], "high")
        # Genomes missing 7 or 12 of the 100 core genes: in at 0.85, one out at 0.90, both out at 0.95.
        table = {f"G{i}": genes("core", 100) | genes(f"own{i}_", 20) for i in range(40)}
        table["near"], table["nearer"] = genes("core", 88) | genes("n", 20), genes("core", 93) | genes("m", 20)
        result = self.analyse(table)
        own = {row["threshold"]: row["outside_main"] for row in result["sensitivity"] if row["measure"] == "core"}
        self.assertEqual(own, {0.85: 0, 0.9: 1, 0.95: 2})
        self.assertEqual(gcs.confidence(result)[0], "moderate")

    def reduced_lineage(self):
        """120 genomes with 100 genes in common, five of a lineage that lost 20 of those (the main group
        carries all it has left and they have nothing else in common, so they are no branch of the tree
        and leave one at a time, each short of the main group's core; five in 127 is under the 5% of
        genomes a core gene may be missing from),
        and two genomes that each have half of the 100 and nothing else in common with anyone."""
        table = {f"G{i:03d}": genes("core", 100) | genes(f"own{i}_", 20) for i in range(120)}
        table.update({f"R{i}": genes("core", 80) | genes(f"r{i}_", 20) for i in range(5)})
        table["U1"] = genes("core", 50) | genes("u1_", 60)
        table["U2"] = genes("core", 50, start=50) | genes("u2_", 60)
        return table

    def test_genomes_taken_out_of_a_group_one_by_one_are_grouped_among_themselves(self):
        result = self.analyse(self.reduced_lineage())
        groups = result["groups"]
        self.assertEqual(len(groups["main"]), 120)
        self.assertEqual(groups["split_1"], [f"R{i}" for i in range(5)])
        self.assertEqual(sorted(groups[name] for name in ("split_2", "split_3")), [["U1"], ["U2"]])
        self.assertEqual(list(groups), ["main", "split_1", "split_2", "split_3"])
        rows = {row["genome"]: row for row in result["rows"]}
        self.assertEqual(rows["R0"]["fate"], "own run")  # and not five times "fewer than 4 genomes"
        self.assertEqual(rows["U1"]["fate"], f"not run: fewer than {gcs.MIN_SPLIT_GENOMES} genomes")

    def test_a_branch_that_only_lost_genes_is_taken_out_and_stays_one_group(self):
        # As above, but the lineage is a branch of the tree (four genes of its own). The fork holds, since
        # the main group carries 80 of its 84 core genes; its genomes are then each short of the group's core.
        table = self.reduced_lineage()
        for i in range(5):
            table[f"R{i}"] = genes("core", 80) | genes("lineage", 4) | genes(f"r{i}_", 14)
        groups = self.analyse(table)["groups"]
        self.assertEqual(len(groups["main"]), 120)
        self.assertEqual(groups["split_1"], [f"R{i}" for i in range(5)])
        self.assertEqual(sorted(groups[name] for name in ("split_2", "split_3")), [["U1"], ["U2"]])

    def test_the_groups_do_not_depend_on_the_order_of_the_columns(self):
        table = self.reduced_lineage()
        expected = self.analyse(table)["groups"]
        names = list(table)
        for order in (names[::-1], names[1::2] + names[::2], sorted(names, key=lambda name: name[::-1])):
            self.assertEqual(self.analyse({name: table[name] for name in order})["groups"], expected)

    def test_two_genomes_taken_out_stay_together_only_if_one_carries_the_others_genes(self):
        table = {f"G{i:02d}": genes("core", 100) | genes(f"own{i}_", 20) for i in range(40)}
        table["P1"] = genes("core", 80) | genes("p", 30)
        table["P2"] = genes("core", 80) | genes("p", 27) | genes("p2_", 3)  # 107 of P1's 110 genes
        table["Q"] = genes("core", 80) | genes("q", 30)                     # 80 of them
        groups = self.analyse(table)["groups"]
        self.assertEqual(groups["split_1"], ["P1", "P2"])
        self.assertEqual(groups["split_2"], ["Q"])
        # The rule for the genomes taken out, asked directly of those three (and of a set that only ends
        # because a side of one genome may part: the same three, twice over, would otherwise be one group).
        names, matrix = gcs.load_rtab(self.dir / "table.Rtab")
        sims, _ = gcs.pairwise(matrix)
        three = [names.index(name) for name in ("P1", "P2", "Q")]
        again = gcs._group_eligible(matrix, sims, three, 0.9, "core", "average", min_core=1)
        self.assertEqual(sorted(again), sorted([[names.index("P1"), names.index("P2")], [names.index("Q")]]))

    def test_a_flagged_genome_follows_the_genome_it_all_but_equals(self):
        # median 120 genes, so under 96 is flagged. P1 and P2 are a pair outside the main group; "twin" is
        # P1 less three genes (95), "piece" is half of P1: every gene of both is in P1, only the twin is P1.
        table = {f"G{i:02d}": genes("core", 100) | genes(f"own{i}_", 20) for i in range(40)}
        table["P1"] = genes("core", 80) | genes("p", 18)
        table["P2"] = table["P1"] | genes("p2_", 2)
        table["twin"] = genes("core", 80) | genes("p", 15)
        table["piece"] = genes("core", 40) | genes("p", 9)
        result = self.analyse(table)
        self.assertEqual(result["low_gene_count"], ["piece", "twin"])
        self.assertEqual(result["groups"]["split_1"], ["P1", "P2", "twin"])
        self.assertEqual(result["groups"]["low_quality"], ["piece"])
        self.assertEqual(result["twins"], {"twin": "P1"})
        row = next(row for row in result["rows"] if row["genome"] == "twin")
        self.assertEqual(row["flag"], "low_gene_count")
        self.assertIn("with P1, which it all but equals (Jaccard 0.969)", row["reason"])
        self.assertIn("twin with P1", gcs.note_text(result))
        # Not into the main group, which a genome is in by the threshold alone.
        table = {f"G{i:02d}": genes("core", 100) | genes(f"own{i}_", 20) for i in range(40)}
        table["G00"] = genes("core", 91) | genes("z", 8)
        table["twin"] = genes("core", 87) | genes("z", 8)  # 95 of G00's 99 genes, 87% of the core
        result = self.analyse(table)
        self.assertIn("G00", result["groups"]["main"])
        self.assertEqual(result["groups"]["low_quality"], ["twin"])
        self.assertEqual(result["twins"], {})

    def test_the_core_share_reported_is_the_one_the_grouping_counts(self):
        # Two pairs, one genome without 8 of the 100 genes. No fork parts two pairs, and the group's core is
        # what all four carry (95% of 4 is all of them), so that genome carries all of it and stays; against
        # the core of the other three alone it would be at 0.92, a number the grouping never asks for.
        table = {"G0": genes("core", 100) | genes("x", 10), "G1": genes("core", 100) | genes("x", 10),
                 "G2": genes("core", 100) | genes("y", 10), "G3": genes("core", 92) | genes("y", 10)}
        result = self.analyse(table, threshold=0.95)
        self.assertEqual(list(result["groups"]), ["main"])
        rows = {row["genome"]: row for row in result["rows"]}
        self.assertEqual(rows["G3"]["core_share_of_main"], 1.0)
        self.assertIn("main group: 1.000 of the main group's core genes carried", rows["G3"]["reason"])
        self.assertIn("the genome itself included", gcs.note_text(result))
        # A genome outside the main group is measured against the main group's core, as before.
        self.assertEqual({row["genome"]: row["core_share_of_main"] for row in self.analyse(two_groups())["rows"]
                          if row["genome"].startswith("B")}, {f"B{i}": 0.6 for i in range(5)})

    def test_reports(self):
        result = self.analyse(two_groups(own=20))
        paths = gcs.write_reports(result, self.dir / "out")
        self.assertEqual([p.name for p in paths], [gcs.SIMILARITY_CSV, gcs.GROUPS_CSV, gcs.NOTE_TXT])
        with open(paths[1], newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual([row["group"] for row in rows], ["main"] * 8 + ["split_1"] * 5)
        self.assertEqual(set(rows[0]), {"genome", "group", "fate", "reason"})
        with open(paths[0], newline="") as handle:
            first = next(csv.DictReader(handle))
        for column in ("genes", "flag", "nearest_neighbour", "nearest_overlap", "nearest_jaccard",
                       "core_share_of_main", "mean_overlap_to_main", "mean_jaccard_to_main"):
            self.assertIn(column, first)
        note = paths[2].read_text()
        for text in ("Measure: core", "Threshold: 0.9", "Outside it: 5 genome(s) in 1 group(s)", "split_1: 5 genome(s), own run",
                     "core     0.85", "core     0.95", "overlap  0.90", "jaccard  0.90", "Confidence: high",
                     "not given --split-gene-content"):
            self.assertIn(text, note)


# --- the pipeline, with the external programs stubbed ---

MAIN = [f"GCA_00000000{i}.1" for i in range(1, 9)]
DIVERGENT = [f"GCA_90000000{i}.1" for i in range(1, 6)]
LONE = "GCA_800000001.1"


def gene_content(genome):
    if genome in DIVERGENT:
        return genes("core", 60) | genes("divergent", 40)
    if genome == LONE:
        return genes("core", 50) | genes("lone", 50)
    if genome == "outgroup":
        return genes("core", 30)
    return genes("core", 100)


class TableTools(FakeTools):
    """FakeTools whose Panaroo also writes the gene presence/absence table, and remembers every run."""

    def __init__(self):
        super().__init__()
        self.panaroo_runs = []  # (species folder, [genomes]) of each Panaroo run

    def panaroo(self, cmd, cwd):
        status = super().panaroo(cmd, cwd)
        results = Path(cmd[cmd.index("-o") + 1])
        self.panaroo_runs.append((results.parent.parent.name, sorted(self.panaroo_genomes)))
        write_rtab(results / "gene_presence_absence.Rtab", {g: gene_content(g) for g in self.panaroo_genomes})
        return status


class SplitRunTest(unittest.TestCase):
    """--split-gene-content: the main run goes on with the main group, each divergent group of at least
    four genomes is run in its own folder, and a rerun keeps to the split."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.species = self.work / "Test_species"
        self.child = self.work / "Test_species__split_1"
        self.annotate(MAIN + DIVERGENT + [LONE, "outgroup"])
        (self.species / "outgroup.json").write_text(json.dumps({"accession": "GCF_123456789.1"}))
        self.tools = TableTools()
        patcher = mock.patch.object(subprocess, "run", self.tools)
        patcher.start()
        self.addCleanup(patcher.stop)

    def annotate(self, genomes):
        for name in genomes:
            (self.species / "intermediate_bakta" / name).mkdir(parents=True, exist_ok=True)
            (self.species / "intermediate_bakta" / name / f"{name}.gff3").write_text("")

    def pipeline(self, *flags, expect=0):
        code, out = run_main("--species", "Test species", "--workdir", self.work, "--start-step", 3,
                             "--stop-step", 3, *flags)
        self.assertEqual(code, expect, out)
        return out

    def state(self, folder=None):
        return json.loads(((folder or self.species) / gcs.STATE_JSON).read_text())

    def groups(self):
        with open(self.species / gcs.GROUPS_CSV, newline="") as handle:
            return {row["genome"]: row["group"] for row in csv.DictReader(handle)}

    def test_without_the_option_the_groups_are_reported_and_nothing_changes(self):
        out = self.pipeline()
        self.assertEqual(self.tools.panaroo_runs, [("Test_species", sorted(MAIN + DIVERGENT + [LONE, "outgroup"]))])
        self.assertIn("6 of 14 genomes are outside the main group at 0.9 (core), in 2 group(s)", out)
        self.assertIn("Warning: 6 genome(s) share under 0.9", out)
        self.assertEqual(self.groups(), {**dict.fromkeys(MAIN, "main"), **dict.fromkeys(DIVERGENT, "split_1"),
                                         LONE: "split_2"})
        self.assertIn("not given --split-gene-content", (self.species / gcs.NOTE_TXT).read_text())
        self.assertFalse((self.species / gcs.STATE_JSON).exists())
        self.assertFalse(self.child.exists())
        record = json.loads((self.species / "run_parameters.json").read_text())
        self.assertEqual(record["gene_content_split"]["outside_main"], 6)
        self.assertFalse(record["gene_content_split"]["applied"])
        self.assertIsNone(record["split_gene_content"])

    def test_the_main_group_and_each_large_enough_group_get_their_own_panaroo_run(self):
        out = self.pipeline("--split-gene-content", "--keep", "annotations")
        self.assertEqual(self.tools.panaroo_runs, [
            ("Test_species", sorted(MAIN + DIVERGENT + [LONE, "outgroup"])),  # every genome: the table to group
            ("Test_species", sorted(MAIN + ["outgroup"])),                    # the main group alone
            ("Test_species__split_1", sorted(DIVERGENT + ["outgroup"])),      # the divergent group, in its folder
        ])
        self.assertIn("Running Panaroo again on the 8 genomes of the main group", out)
        self.assertFalse((self.work / "Test_species__split_2").exists())  # one genome: reported, not run

        decision = self.state()["decision"]
        self.assertEqual(decision["main"], MAIN)
        self.assertEqual(decision["children"]["split_1"]["genomes"], DIVERGENT)
        self.assertEqual(decision["children"]["split_1"]["status"], "completed")
        self.assertEqual(decision["not_run"]["split_2"]["genomes"], [LONE])
        self.assertEqual(decision["main_group_check"]["outside_main"], 0)
        # The reports are the split's own, not those of the main group's second table.
        self.assertEqual(self.groups()[DIVERGENT[0]], "split_1")
        self.assertIn("Applied (", (self.species / gcs.NOTE_TXT).read_text())
        with gzip.open(self.species / gcs.MATRIX_BEFORE_SPLIT, "rt") as handle:
            self.assertIn(DIVERGENT[0], handle.readline())

        parent = json.loads((self.species / "run_parameters.json").read_text())
        self.assertTrue(parent["gene_content_split"]["applied"])
        self.assertEqual(parent["split_gene_content"], 0.9)
        child = json.loads((self.child / "run_parameters.json").read_text())
        self.assertEqual(child["species"], "Test species__split_1")
        self.assertEqual(child["start_step"], 3)
        origin = child["split_from"]
        self.assertEqual((origin["parent_species"], origin["group"], origin["depth"]), ("Test species", "split_1", 1))
        self.assertEqual(origin["parent_folder"], str(self.species.resolve()))
        self.assertEqual(origin["genomes"], DIVERGENT)
        self.assertIn("under the threshold 0.9", origin["reason"])
        # Same outgroup, and the child's own grouping found nothing more to split.
        self.assertEqual(json.loads((self.child / "outgroup.json").read_text())["accession"], "GCF_123456789.1")
        self.assertNotIn("decision", self.state(self.child))
        self.assertTrue((self.child / "step_timings.csv").exists())
        steps = (self.species / "step_timings.csv").read_text()
        self.assertIn("3b,Gene-content groups", steps)
        self.assertIn("3c,Core genes of the main group (Panaroo again)", steps)

    def test_the_split_runs_do_not_need_the_parent_to_keep_its_annotations(self):
        self.pipeline("--split-gene-content")
        self.assertFalse((self.species / "intermediate_bakta").exists())  # deleted after Panaroo, as always
        self.assertEqual(self.tools.panaroo_runs[-1], ("Test_species__split_1", sorted(DIVERGENT + ["outgroup"])))
        self.assertEqual(self.state()["decision"]["children"]["split_1"]["status"], "completed")

    def test_a_rerun_keeps_to_the_split_and_does_not_split_or_launch_again(self):
        self.pipeline("--split-gene-content", "--keep", "annotations")
        before = self.state()["decision"]["decided"]
        self.tools.panaroo_runs.clear()
        out = self.pipeline("--split-gene-content", "--keep", "annotations")
        self.assertEqual(self.tools.panaroo_runs, [("Test_species", sorted(MAIN + ["outgroup"]))])
        self.assertIn("Panaroo runs on the 8 genomes of its main group, not on the 6 taken out then", out)
        self.assertEqual(self.state()["decision"]["decided"], before)
        self.assertEqual(self.groups()[LONE], "split_2")  # the split's reports are untouched
        # And without the option: the recorded split still decides which genomes this folder runs on.
        self.tools.panaroo_runs.clear()
        self.pipeline("--keep", "annotations")
        self.assertEqual(self.tools.panaroo_runs, [("Test_species", sorted(MAIN + ["outgroup"]))])

    def test_a_split_folder_refuses_another_set_of_genomes(self):
        self.pipeline("--split-gene-content", "--keep", "annotations")
        self.annotate(["GCA_000000099.1"])
        self.tools.panaroo_runs.clear()
        out = self.pipeline("--split-gene-content", "--keep", "annotations", expect=1)
        self.assertIn("was split by gene content", out)
        self.assertIn("Test_species__split_1", out)
        self.assertEqual(self.tools.panaroo_runs, [])

    def test_a_folder_that_is_someone_elses_is_not_taken_for_a_split_run(self):
        self.child.mkdir()
        (self.child / "notes.txt").write_text("another run")
        out = self.pipeline("--split-gene-content", expect=1)
        self.assertIn("already exists and is not the run of these genomes", out)
        self.assertFalse((self.species / gcs.STATE_JSON).exists())
        self.assertEqual(len(self.tools.panaroo_runs), 1)  # stopped before Panaroo ran on the main group

    def test_a_split_run_that_failed_is_started_again_and_one_that_cannot_be_is_named(self):
        runs = []

        def failing(species, outgroup, args):
            runs.append((species, args.start_step))
            raise SystemExit(1)

        self.pipeline("--keep", "annotations")  # Panaroo's table; nothing split yet
        args = argparse.Namespace(split_gene_content=0.9, setup_only=False, outgroup_id=None, start_step=3,
                                  input_fasta=None, csv_file=None, species="Test species")
        gffs = sorted((self.species / "intermediate_bakta").glob("*/*.gff3"))
        results = self.species / "output_roary" / "results"
        self.assertEqual(len(gcs.split_by_gene_content(self.species, results, gffs, args, "Test species",
                                                       out=lambda text: None)), 9)
        with self.assertRaises(SystemExit):
            gcs.launch_split_runs(self.species, "Test species", None, args, failing, out=lambda text: None)
        self.assertEqual(runs, [("Test species__split_1", 3)])
        self.assertEqual(self.state()["decision"]["children"]["split_1"]["status"], "failed")
        self.assertEqual(args.start_step, 3)  # the parent's own settings are not the child's
        said = []
        done = []
        gcs.launch_split_runs(self.species, "Test species", None, args, lambda *a: done.append(a[0]), out=said.append)
        self.assertEqual(done, ["Test species__split_1"])  # its annotations are still there: tried again
        self.assertEqual(self.state()["decision"]["children"]["split_1"]["status"], "completed")
        gcs.launch_split_runs(self.species, "Test species", None, args, lambda *a: done.append(a[0]), out=said.append)
        self.assertEqual(len(done), 1)  # completed: never again

    def test_a_split_run_that_cannot_be_resumed_from_here_is_named_once_for_each_failure(self):
        self.pipeline("--keep", "annotations")
        args = argparse.Namespace(split_gene_content=0.9, setup_only=False, outgroup_id=None, start_step=3,
                                  input_fasta=None, csv_file=None, species="Test species")
        gffs = sorted((self.species / "intermediate_bakta").glob("*/*.gff3"))
        gcs.split_by_gene_content(self.species, self.species / "output_roary" / "results", gffs, args,
                                  "Test species", out=lambda text: None)

        def failing(species, outgroup, child_args):  # fails after its step 3 deleted the annotations
            shutil.rmtree(self.child / "intermediate_bakta")
            raise SystemExit(1)

        with self.assertRaises(SystemExit):
            gcs.launch_split_runs(self.species, "Test species", None, args, failing, out=lambda text: None)
        said, started = [], []
        for _ in range(3):  # three later runs of the parent
            gcs.launch_split_runs(self.species, "Test species", None, args, lambda *a: started.append(a), out=said.append)
        self.assertEqual(started, [])
        self.assertEqual(len(said), 1, said)
        self.assertIn("Test_species__split_1 (failed) no longer has its annotations", said[0])
        self.assertIn("--start-step 4", said[0])
        child = self.state()["decision"]["children"]["split_1"]
        self.assertEqual(child["status"], "failed")  # still on record as failed
        # Nor does a run without the option ask for the option to run it: it could not.
        args.split_gene_content = None
        gcs.launch_split_runs(self.species, "Test species", None, args, lambda *a: started.append(a), out=said.append)
        self.assertEqual(len(said), 1, said)
        # Another failure (a later time) is another message.
        state = self.state()
        state["decision"]["children"]["split_1"]["finished"] = "2099-01-01T00:00:00"
        (self.species / gcs.STATE_JSON).write_text(json.dumps(state))
        for _ in range(2):
            gcs.launch_split_runs(self.species, "Test species", None, args, lambda *a: started.append(a), out=said.append)
        self.assertEqual(len(said), 2, said)

    def test_a_run_that_stops_before_step_3_starts_no_split_run(self):
        self.pipeline("--split-gene-content", "--keep", "annotations")
        state = self.state()
        state["decision"]["children"]["split_1"]["status"] = "failed"
        (self.species / gcs.STATE_JSON).write_text(json.dumps(state))
        args = argparse.Namespace(split_gene_content=0.9, setup_only=False, outgroup_id=None, start_step=2,
                                  stop_step=2, input_fasta=None, csv_file=None, species="Test species")
        started = []
        gcs.launch_split_runs(self.species, "Test species", None, args, lambda *a: started.append(a), out=lambda t: None)
        self.assertEqual(started, [])

    def test_the_option_says_so_when_it_can_do_nothing_in_this_run(self):
        def said(**settings):
            lines = []
            gcs.check_split_request(self.species, argparse.Namespace(**settings), restarts=False, out=lines.append)
            return lines

        late = said(split_gene_content=0.9, start_step=4, stop_step=10)
        self.assertEqual(len(late), 1)
        self.assertIn("--split-gene-content does nothing in this run", late[0])
        self.assertIn("--start-step 4 skips", late[0])
        self.assertNotIn("\n", late[0])
        early = said(split_gene_content=0.9, start_step=1, stop_step=2)
        self.assertEqual(len(early), 1)
        self.assertIn("the run stops after step 2", early[0])
        self.assertEqual(said(split_gene_content=0.9, start_step=3, stop_step=10), [])
        self.assertEqual(said(split_gene_content=0.9, start_step=1, stop_step=3), [])
        self.assertEqual(said(split_gene_content=None, start_step=4, stop_step=10), [])
        self.assertEqual(said(split_gene_content=0.9, start_step=4, stop_step=10, setup_only=True), [])
        # With a split on record, a later start has the split runs still waiting to start: not "nothing".
        self.pipeline("--split-gene-content", "--keep", "annotations")
        self.assertEqual(said(split_gene_content=0.9, start_step=4, stop_step=10), [])
        self.assertEqual(len(said(split_gene_content=0.9, start_step=1, stop_step=2)), 1)

    def new_genomes_run(self, *flags, expect=0):
        """A run of the folder from step 2 on genomes put into input/ for it, which step 1 did not draw: it
        starts the folder's record again, as a run from step 1 does."""
        (self.species / "input").mkdir(exist_ok=True)
        for name in ("GCA_700000001.1", "GCA_700000002.1"):
            (self.species / "input" / f"{name}.fna").write_text(f">{name}\nACGT\n")
        with mock.patch.object(pipeline.shutil, "which", return_value="datasets"):
            code, out = run_main("--species", "Test species", "--workdir", self.work, "--no-auto-outgroup",
                                 "--start-step", 2, "--db", self.work, *flags)
        self.assertEqual(code, expect, out)
        return out

    def test_a_run_that_starts_the_folder_again_does_not_keep_to_the_earlier_split(self):
        self.pipeline("--split-gene-content", "--keep", "annotations")
        earlier = self.state()["decision"]
        self.tools.panaroo_runs.clear()
        out = self.new_genomes_run("--stop-step", 3, "--keep", "annotations")
        self.assertNotIn("was split by gene content", out)  # used to stop here, after the annotation
        self.assertIn(f"the split recorded there on {earlier['decided']} (for 14 genomes) no longer holds", out)
        self.assertIn("not deleted and are no longer runs of this folder", out)
        self.assertIn(str(self.child), out)
        self.assertLess(out.index("no longer holds"), out.index("FASTA files to process"))  # before the annotation
        self.assertEqual(sorted(self.tools.annotated), ["GCA_700000001.1", "GCA_700000002.1"])
        # Panaroo ran once, on every genome there is: the earlier decision took none of them out.
        everything = sorted(MAIN + DIVERGENT + [LONE, "outgroup", "GCA_700000001.1", "GCA_700000002.1"])
        self.assertEqual(self.tools.panaroo_runs, [("Test_species", everything)])
        state = self.state()
        self.assertNotIn("decision", state)
        self.assertEqual(state["superseded"][0]["decided"], earlier["decided"])
        self.assertEqual(state["superseded"][0]["split_runs"], [str(self.child.resolve())])
        self.assertTrue((self.child / "run_parameters.json").exists())  # the split run's folder is untouched
        self.assertEqual(self.state(self.child)["split_from"]["genomes"], DIVERGENT)
        self.assertEqual(self.groups()["GCA_700000001.1"], "main")  # grouped afresh, and only reported

    def test_a_resume_still_keeps_to_the_split(self):
        self.pipeline("--split-gene-content", "--keep", "annotations")
        said = []
        gcs.check_split_request(self.species, argparse.Namespace(split_gene_content=0.9, start_step=3, stop_step=10),
                                restarts=False, out=said.append)
        self.assertEqual(said, [])
        self.assertIn("decision", self.state())

    def test_starting_again_with_the_option_stops_at_once_while_the_earlier_split_runs_hold_the_folders(self):
        self.pipeline("--split-gene-content", "--keep", "annotations")
        self.tools.panaroo_runs.clear()
        out = self.new_genomes_run("--split-gene-content", "--keep", "annotations", expect=1)
        self.assertIn("Move or rename those folders", out)
        self.assertIn(str(self.child), out)
        self.assertEqual(self.tools.annotated, [])  # stopped before any annotation
        self.assertEqual(self.tools.panaroo_runs, [])
        self.assertIn("decision", self.state())  # and nothing was forgotten
        # With that folder moved away the run goes through and splits its own genomes.
        self.child.rename(self.work / "earlier_split_1")
        out = self.new_genomes_run("--split-gene-content", "--stop-step", 3, "--keep", "annotations")
        self.assertIn("no longer holds", out)
        decision = self.state()["decision"]
        self.assertEqual(len(decision["all_genomes"]), 16)
        self.assertEqual(len(decision["main"]), 10)
        self.assertEqual(decision["children"]["split_1"]["status"], "completed")
        self.assertTrue((self.work / "earlier_split_1" / "run_parameters.json").exists())

    def test_a_split_of_a_split_is_not_split_further(self):
        self.pipeline("--keep", "annotations")  # Panaroo's table, with its two groups under the threshold
        (self.species / gcs.STATE_JSON).write_text(json.dumps({"depth": gcs.MAX_SPLIT_DEPTH}))
        args = argparse.Namespace(split_gene_content=0.9)
        gffs = sorted((self.species / "intermediate_bakta").glob("*/*.gff3"))
        again = gcs.split_by_gene_content(self.species, self.species / "output_roary" / "results", gffs, args,
                                          "Test species", out=lambda text: None)
        self.assertIsNone(again)
        self.assertNotIn("decision", self.state())
        self.assertFalse(self.child.exists())
        self.assertIn("Not applied although --split-gene-content was given", (self.species / gcs.NOTE_TXT).read_text())

    def test_without_the_annotations_nothing_is_split(self):
        self.pipeline()  # the annotations are deleted after Panaroo
        again = gcs.split_by_gene_content(self.species, self.species / "output_roary" / "results", [],
                                          argparse.Namespace(split_gene_content=0.9), "Test species",
                                          out=lambda text: None)
        self.assertIsNone(again)
        self.assertFalse((self.species / gcs.STATE_JSON).exists())
        self.assertIn("have no annotation in this folder", (self.species / gcs.NOTE_TXT).read_text())

    def test_a_split_run_one_level_down_may_split_once_more(self):
        self.pipeline("--keep", "annotations")
        (self.species / gcs.STATE_JSON).write_text(json.dumps({"depth": 1}))
        args = argparse.Namespace(split_gene_content=0.9)
        gffs = sorted((self.species / "intermediate_bakta").glob("*/*.gff3"))
        main = gcs.split_by_gene_content(self.species, self.species / "output_roary" / "results", gffs, args,
                                         "Test species", out=lambda text: None)
        self.assertEqual(sorted(p.stem for p in main), sorted(MAIN + ["outgroup"]))
        self.assertEqual(self.state(self.child)["depth"], 2)

    def test_the_split_run_goes_on_past_step_3_rooted_on_the_same_outgroup(self):
        code, out = run_main("--species", "Test species", "--workdir", self.work, "--start-step", 3,
                             "--stop-step", 4, "--no-dedup", "--split-gene-content", "--keep", "all")
        self.assertEqual(code, 0, out)
        for folder, genomes in ((self.species, MAIN), (self.child, DIVERGENT)):
            with open(folder / "pipeline_temp_core_gene_alignment" / "tree_rdy_fastas"
                      / "core_gene_alignment_sorted.fasta") as handle:
                ids = [line[1:].strip() for line in handle if line.startswith(">")]
            self.assertEqual(ids, ["outgroup"] + genomes)

    def test_the_threshold_must_be_a_share(self):
        out = self.pipeline("--split-gene-content", 90, expect=2)
        self.assertIn("--split-gene-content takes a share between 0 and 1", out)


if __name__ == "__main__":
    unittest.main()
